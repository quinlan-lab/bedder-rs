use crate::chrom_ordering::Chromosome;
use crate::report::Report;
use crate::report_options::ReportOptions;
use crate::string::String;
use hashbrown::HashMap;
use parking_lot::Mutex;
use std::cmp::Ordering;
use std::collections::{vec_deque::VecDeque, BinaryHeap};
use std::io;
use std::io::Error;
use std::sync::Arc;

use crate::position::{Position, PositionedIterator};

const COMPACTION_THRESHOLD: usize = 4_096;

/// Immutable A coordinates, resolved once for the current iterator step.
#[derive(Clone, Copy)]
struct IntervalCoordinates {
    chrom_index: usize,
    start: u64,
    stop: u64,
}

/// An iterator that returns the intersection of multiple iterators.
pub struct IntersectionIterator<'a> {
    base_iterator: Box<dyn PositionedIterator>,
    other_iterators: Vec<Box<dyn PositionedIterator>>,
    min_heap: BinaryHeap<ReverseOrderPosition>,
    chromosome_order: &'a HashMap<String, Chromosome>,
    // because multiple intervals from each stream can overlap a single base interval
    // and each interval from others may overlap many base intervals, we must keep a cache (Q)
    // Entries are start-sorted, so expired prefixes can be removed with pop_front.
    // Nested intervals can trap expired entries behind a live one; plain overlap
    // enumeration counts these entries and periodically compacts the cache.
    dequeue: VecDeque<QueueEntry>,

    // Used only in closest/max-distance modes: intervals on the base chromosome
    // that end at or before the base start, sorted by stop (nearest last).
    // Base starts never decrease, so an interval that is behind stays behind,
    // and only the last `n_closest` / those within `max_distance` are kept.
    behind: VecDeque<QueueEntry>,

    // (chromosome index, largest stop) over base intervals seen on that chromosome.
    // Seeking the base stream to before this could replay a returned interval.
    max_base_stop: (usize, u64),

    // this is only kept for error checking so we can track if intervals are out of order.
    previous_interval: Option<Arc<Mutex<Position>>>,

    // this tracks which iterators have been called with Some(Positioned) for a given interval
    // so that calls after the first are called with None.
    called: Vec<bool>,

    // Indexed queries are chromosome-scoped. A stream that returns None after
    // a seek is parked until the base advances to a later chromosome.
    parked_chroms: Vec<Option<usize>>,
    min_parked_chrom: usize,

    // we call this on the first iteration of pull_through_heap
    heap_initialized: bool,

    /// max_distance is the maximum distance from the base interval that we will consider.
    /// This takes precedence over n_closest.
    max_distance: i64,

    /// n_closest is the number of closest intervals to return. they may not all be overlapping.
    n_closest: i64,

    /// Whether we can skip ahead when no overlaps are expected.
    /// This is true when we don't need to report every query interval (e.g. when a_piece is None or Piece).
    can_skip_ahead: bool,
}

/// An Intersection wraps the Positioned that was intersected with a unique identifier.
/// The u32 identifier matches the index of the database that was intersected.
#[derive(Debug)]
pub struct Intersection {
    /// the Positioned that was intersected
    pub interval: Arc<Mutex<Position>>,
    /// a unique identifier indicating the source of this interval.
    pub id: u32,
}

impl Clone for Intersection {
    fn clone(&self) -> Self {
        Intersection {
            interval: Arc::clone(&self.interval),
            id: self.id,
        }
    }
}

/// Cached report keyed by report options.
pub(crate) type CachedReport = Arc<Mutex<Option<(ReportOptions, Arc<Report>)>>>;

/// An Intersections wraps the base interval and a vector of overlapping intervals.
#[derive(Debug, Clone)]
pub struct Intersections {
    pub base_interval: Arc<Mutex<Position>>,
    pub overlapping: Vec<Intersection>,

    // report cache, keyed by report_options. Use Arc Mutex for interior mutability.
    pub(crate) cached_report: CachedReport,
}

#[derive(Debug)]
struct QueueEntry {
    // Keep cheap, immutable sort/filter keys alongside the shared interval handle.
    // This avoids repeated lock+chrom-order lookups while scanning the queue in
    // closest/max-distance modes and lets us prune stale entries aggressively.
    intersection: Intersection,
    chrom_index: usize,
    start: u64,
    stop: u64,
}

struct ReverseOrderPosition {
    position: Position,
    chromosome_index: usize, // index order of chrom.
    id: usize,               // file_index
}

impl PartialEq for ReverseOrderPosition {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.position.start() == other.position.start()
            && self.position.stop() == other.position.stop()
            && self.chromosome_index == other.chromosome_index
    }
}

impl Eq for ReverseOrderPosition {}

impl PartialOrd for ReverseOrderPosition {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for ReverseOrderPosition {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        if self.chromosome_index != other.chromosome_index {
            return self.chromosome_index.cmp(&other.chromosome_index).reverse();
        }

        let so = self.position.start().cmp(&other.position.start()).reverse();
        match so {
            Ordering::Equal => self.position.stop().cmp(&other.position.stop()).reverse(),
            _ => so,
        }
    }
}

fn region_str(p: &Position) -> std::string::String {
    format!("{}:{}-{}", p.chrom(), p.start() + 1, p.stop())
}

/// An iterator that returns the intersection of multiple iterators for each query interval
impl Iterator for IntersectionIterator<'_> {
    type Item = io::Result<Intersections>;

    fn next(&mut self) -> Option<Self::Item> {
        // Determine if we should skip ahead in the base iterator
        let skip_position = self.should_skip_ahead();

        let bi = self.base_iterator.next_position(skip_position.as_ref())?;

        // if bi is an error return the Result here
        let base_interval = match bi {
            Err(e) => return Some(Err(e)),
            Ok(p) => p,
        };
        let base_start = base_interval.start();
        let base_stop = base_interval.stop();
        let base_chrom_idx = if let Some(chrom) = self.chromosome_order.get(base_interval.chrom()) {
            if let Some(chrom_len) = chrom.length {
                if base_stop > chrom_len as u64 {
                    let msg = format!(
                        "interval beyond end of chromosome: {}",
                        region_str(&base_interval)
                    );
                    return Some(Err(Error::other(msg)));
                }
            }
            chrom.index
        } else {
            let msg = format!("invalid chromosome: {}", region_str(&base_interval));
            return Some(Err(Error::other(msg)));
        };
        let base = IntervalCoordinates {
            chrom_index: base_chrom_idx,
            start: base_start,
            stop: base_stop,
        };

        if self.out_of_order(&base_interval, base) {
            let p = self
                .previous_interval
                .as_ref()
                .expect("we know previous interval is_some from out_of_order");
            let msg = format!(
                "intervals from {} out of order {} should be before {}",
                self.base_iterator.name(),
                region_str(&p.try_lock().expect("failed to lock previous interval")),
                region_str(&base_interval),
            );
            return Some(Err(Error::other(msg)));
        }
        // drop intervals from Q that are strictly before the base interval.
        self.pop_front(base);
        self.max_base_stop = if self.max_base_stop.0 == base_chrom_idx {
            (base_chrom_idx, self.max_base_stop.1.max(base_stop))
        } else {
            (base_chrom_idx, base_stop)
        };

        let base_interval = Arc::new(Mutex::new(base_interval));
        self.previous_interval = Some(base_interval.clone());

        // pull intervals through the min-heap until the base interval is strictly less than the
        // last pulled interval.
        // we want all intervals to pass through the min_heap so that they are ordered across files
        if let Err(e) = self.pull_through_heap(base_interval.clone(), base) {
            return Some(Err(e));
        }
        let mut overlapping_positions = Vec::new();
        // de-Q contains all intervals that can overlap with the base interval.
        // de-Q is sorted.
        // We iterate through (again) and add those to overlapping positions.
        if !self.keeps_nearby() {
            let mut stale_count = 0;
            for q in self.dequeue.iter() {
                if q.chrom_index < base_chrom_idx
                    || (q.chrom_index == base_chrom_idx && q.stop <= base_start)
                {
                    stale_count += 1;
                    continue;
                }
                if q.chrom_index > base_chrom_idx || q.start >= base_stop {
                    break;
                }
                overlapping_positions.push(q.intersection.clone());
            }
            // Reuse the required overlap scan to detect trapped expired entries.
            // Reclaim only when at least half the queue is stale, so the cleanup
            // cost is proportional to the number removed, even for large queues.
            if stale_count >= COMPACTION_THRESHOLD
                && stale_count >= self.dequeue.len() - stale_count
            {
                self.dequeue.retain(|q| {
                    q.chrom_index > base_chrom_idx
                        || (q.chrom_index == base_chrom_idx && q.stop > base_start)
                });
            }
        } else {
            self.collect_nearby(base, &mut overlapping_positions);
        }
        if !overlapping_positions.is_empty() {
            log::trace!("overlapping_positions: {:?}", overlapping_positions);
        }

        // If we can skip ahead and there are no overlapping intervals,
        // and we used skipping, continue to the next iteration
        if self.can_skip_ahead && overlapping_positions.is_empty() && skip_position.is_some() {
            log::debug!("Skipping query interval with no overlaps");
            return self.next();
        }

        Some(Ok(Intersections {
            base_interval: Arc::clone(&base_interval),
            overlapping: overlapping_positions,
            cached_report: Arc::new(Mutex::new(None)),
        }))
    }
}

/// The region used to seek a database stream for `base`. Plain overlap mode
/// queries at the base itself; distance and closest modes must also see
/// records before it, so they query from `start - max_distance` or from the
/// chromosome start. The synthetic region is built at most once per pull.
fn seek_query<'q>(
    base: &'q Position,
    synthetic: &'q mut Option<Position>,
    max_distance: i64,
    n_closest: i64,
) -> &'q Position {
    if max_distance <= 0 && n_closest <= 0 {
        return base;
    }
    synthetic.get_or_insert_with(|| {
        let start = if max_distance > 0 {
            base.start().saturating_sub(max_distance as u64)
        } else {
            0
        };
        Position::Interval(crate::interval::Interval {
            chrom: base.chrom().to_string(),
            start,
            stop: u64::MAX,
            ..Default::default()
        })
    })
}

/// Create a new IntersectionIterator given a query (base) and a vector of other positioned iterators.
impl<'a> IntersectionIterator<'a> {
    pub fn new(
        base_iterator: Box<dyn PositionedIterator>,
        other_iterators: Vec<Box<dyn PositionedIterator>>,
        chromosome_order: &'a HashMap<String, Chromosome>,
        max_distance: i64,
        n_closest: i64,
        can_skip_ahead: bool,
    ) -> io::Result<Self> {
        let min_heap = BinaryHeap::new();
        let called = vec![false; other_iterators.len()];
        let parked_chroms = vec![None; other_iterators.len()];
        Ok(IntersectionIterator {
            base_iterator,
            other_iterators,
            min_heap,
            chromosome_order,
            dequeue: VecDeque::new(),
            behind: VecDeque::new(),
            max_base_stop: (0, 0),
            previous_interval: None,
            called,
            parked_chroms,
            min_parked_chrom: usize::MAX,
            heap_initialized: false,
            max_distance,
            n_closest,
            can_skip_ahead,
        })
    }

    /// Peek at the next position from the min heap without consuming it.
    /// Returns None if a parked stream could still have records on an earlier
    /// chromosome; this is the same condition used by `pull_through_heap`.
    #[inline]
    fn peek_next_heap_position(&self) -> Option<&Position> {
        self.min_heap
            .peek()
            .filter(|rop| rop.chromosome_index <= self.min_parked_chrom)
            .map(|rop| &rop.position)
    }

    /// Determine if we should skip ahead in the base iterator based on the next heap position
    fn should_skip_ahead(&self) -> Option<Position> {
        if !self.can_skip_ahead {
            return None;
        }

        // We need a current position to calculate skip position
        let current_pos = if let Some(ref prev) = self.previous_interval {
            match prev.try_lock() {
                Some(guard) => guard.clone(), // Clone the position instead of borrowing
                None => {
                    log::info!("failed to acquire lock for previous interval in should_skip_ahead");
                    return None; // Failed to acquire lock
                }
            }
        } else {
            return None;
        };

        // Later base intervals may still be near intervals that were already pulled.
        if !self.behind.is_empty() {
            return None;
        }
        // The queue precedes the heap, so its front is the next database interval.
        let skip = if let Some(next) = self.dequeue.front() {
            let next_pos = next.intersection.interval.try_lock()?;
            self.calculate_skip_position(&current_pos, &next_pos)
        } else {
            self.calculate_skip_position(&current_pos, self.peek_next_heap_position()?)
        }?;
        // An indexed seek returns every interval that reaches the region, so it must
        // not reach back to one that was already returned (readers seek to start - 1).
        if skip.chrom() == current_pos.chrom() && skip.start() <= self.max_base_stop.1 + 1 {
            return None;
        }
        Some(skip)
    }

    /// Calculate where to skip to based on current and next positions.
    ///
    /// # Parameters
    /// * `current_pos` - Previous base/query interval from the base iterator (query file)  
    /// * `next_pos` - Next interval from other iterators (database files) via min_heap
    ///
    /// Note: These positions are from DIFFERENT files - current_pos is from query file,
    /// next_pos is from database files.
    fn calculate_skip_position(
        &self,
        current_pos: &Position,
        next_pos: &Position,
    ) -> Option<Position> {
        // Different chromosome - skip to the next chromosome
        if current_pos.chrom() != next_pos.chrom() {
            let current_chrom_idx = self.chromosome_order.get(current_pos.chrom())?.index;
            let next_chrom_idx = self.chromosome_order.get(next_pos.chrom())?.index;

            if next_chrom_idx > current_chrom_idx {
                // Skip to the start of the next chromosome where database intervals exist
                // Create a generic interval to avoid mixing file-specific Position metadata
                // Query intervals before the database interval can still be near it.
                let start = if self.max_distance > 0 {
                    next_pos
                        .start()
                        .saturating_sub(self.max_distance as u64 + 100)
                } else if self.n_closest > 0 {
                    0
                } else {
                    next_pos.start()
                };
                let skip_pos = Position::Interval(crate::interval::Interval {
                    chrom: next_pos.chrom().to_string(),
                    start,
                    stop: usize::MAX as u64,
                    ..Default::default()
                });
                return Some(skip_pos);
            }
        }

        // Same chromosome - check distance between query and database intervals
        if current_pos.chrom() == next_pos.chrom() {
            let distance = next_pos.start().saturating_sub(current_pos.stop());

            // Determine when it's safe to skip ahead
            let (can_skip, skip_target) = if self.max_distance > 0 {
                let max_dist = self.max_distance as u64;
                // We can skip if the distance is greater than max_distance
                // Any query interval ending before (next_pos.start - max_distance)
                // cannot be within max_distance of the database interval
                if distance > max_dist {
                    let skip_to = next_pos.start().saturating_sub(max_dist + 100); // +100 for safety margin
                    (true, skip_to)
                } else {
                    (false, 0)
                }
            } else {
                // No max_distance constraint set by user (max_distance <= 0)
                if self.n_closest > 0 {
                    // Looking for closest intervals - cannot skip safely because we need to
                    // consider all query intervals to find the truly closest ones
                    (false, 0)
                } else {
                    // Only looking for overlaps (distance = 0)
                    //
                    // We can skip ahead because next_position(Some(query)) should find any
                    // query intervals that overlap the skip position, even if they start
                    // before it. This handles the case where long query intervals might
                    // extend from before the skip position to overlap the database interval.
                    //
                    // Note: Current BED implementation doesn't use indexed querying yet
                    // (the query code is commented out), but this optimization will become
                    // more effective once indexed querying is properly implemented.

                    // Skip when there's a large gap since we only care about overlaps
                    // And we don't want to hit the index too much because it will be expensive.
                    if distance > 100_000 {
                        // Skip to just before the database interval
                        // The query mechanism will find any overlapping query intervals
                        let skip_to = next_pos.start().saturating_sub(1);
                        (true, skip_to)
                    } else {
                        (false, 0)
                    }
                }
            };

            if can_skip {
                // Create a generic interval for skipping rather than cloning from current_pos
                // to avoid mixing file-specific Position metadata
                let skip_pos = Position::Interval(crate::interval::Interval {
                    chrom: current_pos.chrom().to_string(),
                    start: skip_target,
                    //stop: skip_target + 1,
                    stop: u64::MAX,
                    ..Default::default()
                });
                return Some(skip_pos);
            }
        }

        None
    }

    fn chrom_index(&self, position: &Position, file_index: usize) -> io::Result<usize> {
        self.chromosome_order
            .get(position.chrom())
            .map(|chromosome| chromosome.index)
            .ok_or_else(|| {
                Error::other(format!(
                    "invalid chromosome: {} in iterator {}",
                    region_str(position),
                    self.other_iterators[file_index].name()
                ))
            })
    }

    fn park_stream(&mut self, file_index: usize, chromosome_index: usize) {
        self.parked_chroms[file_index] = Some(chromosome_index);
        self.min_parked_chrom = self.min_parked_chrom.min(chromosome_index);
    }

    fn seek_stream(
        &mut self,
        file_index: usize,
        query: &Position,
        query_chrom_idx: usize,
    ) -> io::Result<()> {
        self.called[file_index] = true;
        self.parked_chroms[file_index] = None;
        let Some(position) = self.other_iterators[file_index].next_position(Some(query)) else {
            self.park_stream(file_index, query_chrom_idx);
            return Ok(());
        };
        let position = position?;
        let chromosome_index = self.chrom_index(&position, file_index)?;
        self.min_heap.push(ReverseOrderPosition {
            position,
            chromosome_index,
            id: file_index,
        });
        Ok(())
    }

    /// Seek every stream on the first call (the first base interval is the
    /// initial query region), and afterwards only streams parked on a
    /// chromosome before the base.
    fn seek_parked_streams(&mut self, query: &Position, base_chrom_idx: usize) -> io::Result<()> {
        for file_index in 0..self.other_iterators.len() {
            let parked_before_base =
                matches!(self.parked_chroms[file_index], Some(parked) if parked < base_chrom_idx);
            if self.heap_initialized && !parked_before_base {
                continue;
            }
            self.seek_stream(file_index, query, base_chrom_idx)?;
        }
        self.heap_initialized = true;
        self.min_parked_chrom = self
            .parked_chroms
            .iter()
            .flatten()
            .copied()
            .min()
            .unwrap_or(usize::MAX);
        Ok(())
    }

    /// True in closest/max-distance modes, where non-overlapping intervals can be reported.
    #[inline]
    fn keeps_nearby(&self) -> bool {
        self.n_closest > 0 || self.max_distance > 0
    }

    /// Whether `distance` is allowed by `max_distance` (no limit if it is unset).
    #[inline]
    fn within_max_distance(&self, distance: u64) -> bool {
        self.max_distance <= 0 || distance <= self.max_distance as u64
    }

    /// Remember an interval that ends at or before the base start, keeping only
    /// those that can still be reported for this or a later base interval.
    fn push_behind(&mut self, entry: QueueEntry, base: IntervalCoordinates) {
        if !self.within_max_distance(base.start - entry.stop) {
            return;
        }
        // Newly expired intervals nearly always belong at the end.
        let at = if self.behind.back().is_none_or(|b| b.stop <= entry.stop) {
            self.behind.len()
        } else {
            self.behind.partition_point(|b| b.stop <= entry.stop)
        };
        self.behind.insert(at, entry);
        if self.n_closest > 0 && self.behind.len() > self.n_closest as usize {
            self.behind.pop_front();
        }
    }

    /// Drop intervals that cannot be reported for this or any later base interval.
    ///
    /// For plain overlap mode, that is any prefix of Q ending at/before base.start.
    ///
    /// In closest/max-distance modes, every interval in Q ending at/before
    /// base.start is moved to `behind`, including those that follow a longer
    /// interval that is still live. Q then holds only overlapping and later intervals.
    fn pop_front(&mut self, base: IntervalCoordinates) {
        let is_behind = |q: &QueueEntry| q.stop <= base.start;
        while self.dequeue.front().is_some_and(|q| {
            q.chrom_index < base.chrom_index
                || (!self.keeps_nearby() && q.chrom_index == base.chrom_index && is_behind(q))
        }) {
            self.dequeue.pop_front();
        }
        if !self.keeps_nearby() {
            return;
        }

        if self
            .behind
            .front()
            .is_some_and(|q| q.chrom_index != base.chrom_index)
        {
            self.behind.clear();
        }
        while self
            .behind
            .front()
            .is_some_and(|q| !self.within_max_distance(base.start - q.stop))
        {
            self.behind.pop_front();
        }

        // Q is start-sorted, so only this prefix can have ended. Whatever stays
        // in it spans base.start, so rescanning it is bounded by the overlaps.
        let started = |q: &QueueEntry| q.chrom_index == base.chrom_index && q.start <= base.start;
        if !self
            .dequeue
            .iter()
            .take_while(|q| started(q))
            .any(is_behind)
        {
            return;
        }
        let mut live = Vec::new();
        while self.dequeue.front().is_some_and(started) {
            let entry = self.dequeue.pop_front().expect("front was just checked");
            if is_behind(&entry) {
                self.push_behind(entry, base);
            } else {
                live.push(entry);
            }
        }
        for entry in live.into_iter().rev() {
            self.dequeue.push_front(entry);
        }
    }

    /// Collect the intervals to report in closest/max-distance modes: overlaps
    /// first, then the rest by increasing distance (closest) or those before
    /// followed by those after (max-distance only).
    fn collect_nearby(&self, base: IntervalCoordinates, out: &mut Vec<Intersection>) {
        let limit = if self.n_closest > 0 {
            self.n_closest as usize
        } else {
            usize::MAX
        };
        // pop_front left only intervals on this or later chromosomes that end after base.start.
        let mut queued = self
            .dequeue
            .iter()
            .take_while(|q| q.chrom_index == base.chrom_index)
            .peekable();
        while out.len() < limit {
            let Some(q) = queued.next_if(|q| q.start < base.stop) else {
                break;
            };
            out.push(q.intersection.clone());
        }

        let mut before = self
            .behind
            .iter()
            .rev()
            .map(|q| (base.start - q.stop, q))
            .peekable();
        let mut after = queued
            .map(|q| (q.start.saturating_sub(base.stop), q))
            .take_while(|(distance, _)| self.within_max_distance(*distance))
            .peekable();
        while out.len() < limit {
            let take_before = match (before.peek(), after.peek()) {
                (Some((b, _)), Some((a, _))) => self.n_closest <= 0 || b <= a,
                (Some(_), None) => true,
                (None, Some(_)) => false,
                (None, None) => break,
            };
            let next = if take_before {
                before.next()
            } else {
                after.next()
            };
            out.extend(next.map(|(_, q)| q.intersection.clone()));
        }
    }

    /// Given the coordinates of the last interval pulled, and the number of
    /// intervals pulled that start after the base, return true if no later
    /// interval can be reported for this base.
    #[inline]
    fn pulled_enough(
        &self,
        chrom_index: usize,
        start: u64,
        after_count: usize,
        base: IntervalCoordinates,
    ) -> bool {
        if chrom_index != base.chrom_index {
            return chrom_index > base.chrom_index;
        }
        if start < base.stop {
            return false;
        }
        if !self.keeps_nearby() {
            return true;
        }
        (self.n_closest > 0 && after_count >= self.n_closest as usize)
            || !self.within_max_distance(start - base.stop)
    }

    fn out_of_order(&self, interval: &Position, base: IntervalCoordinates) -> bool {
        match &self.previous_interval {
            None => false, // first interval in file.
            Some(previous_interval) => {
                let previous_interval = previous_interval
                    .try_lock()
                    .expect("failed to lock previous interval");
                if previous_interval.chrom() != interval.chrom() {
                    let pci = self.chromosome_order[previous_interval.chrom()].index;
                    pci > base.chrom_index
                } else {
                    previous_interval.start() > base.start
                        || (previous_interval.start() == base.start
                            && previous_interval.stop() > base.stop)
                }
            }
        }
    }
    // reset the array that tracks which iterators have been called with Some(Positioned)
    #[inline]
    fn zero_called(&mut self) {
        self.called.fill(false);
    }

    fn pull_through_heap(
        &mut self,
        base_interval: Arc<Mutex<Position>>,
        base: IntervalCoordinates,
    ) -> io::Result<()> {
        let base_chrom_idx = base.chrom_index;
        let base_start = base.start;
        let base_stop = base.stop;
        let needs_reactivation = !self.heap_initialized || self.min_parked_chrom < base_chrom_idx;

        // A queued lookahead proves that all B records that could overlap this
        // A have already passed through the start-ordered heap. Reuse it until
        // A catches up, including when a wide A is followed by a narrower one.
        let mut after_count = 0;
        if let Some(last) = self.dequeue.back() {
            if self.n_closest > 0 && last.chrom_index == base_chrom_idx {
                // Q is sorted and has nothing past this chromosome.
                after_count = self.dequeue.len()
                    - self.dequeue.partition_point(|q| {
                        (q.chrom_index, q.start) < (base_chrom_idx, base_stop)
                    });
            }
            if !needs_reactivation
                && self.pulled_enough(last.chrom_index, last.start, after_count, base)
            {
                return Ok(());
            }
        }
        let base_locked = base_interval
            .try_lock()
            .expect("failed to lock base_interval");
        let (max_distance, n_closest) = (self.max_distance, self.n_closest);
        let mut synthetic_query = None;
        self.zero_called();
        if needs_reactivation {
            let query = seek_query(&base_locked, &mut synthetic_query, max_distance, n_closest);
            self.seek_parked_streams(query, base_chrom_idx)?;
        }

        // A parked stream may still have records on an intervening chromosome.
        // Keep later-chromosome lookahead in the heap until the base advances
        // and the parked stream can be reactivated.
        while self
            .min_heap
            .peek()
            .is_some_and(|entry| entry.chromosome_index <= self.min_parked_chrom)
        {
            let ReverseOrderPosition {
                position,
                chromosome_index,
                id: file_index,
                ..
            } = self
                .min_heap
                .pop()
                .expect("heap was just checked as non-empty");
            // must always pull into the heap.
            // Re-seeking within a chromosome can replay long or otherwise
            // overlapping records that precede `position`, breaking the
            // sorted-stream contract. Only seek when the target stream is on
            // an earlier chromosome; within a chromosome, continue forward
            // from the existing lookahead.
            let arg: Option<&Position> = if !self.called[file_index] {
                self.called[file_index] = true;
                if chromosome_index < base_chrom_idx {
                    Some(seek_query(
                        &base_locked,
                        &mut synthetic_query,
                        max_distance,
                        n_closest,
                    ))
                } else {
                    None
                }
            } else {
                None
            };
            match self.other_iterators[file_index].next_position(arg) {
                Some(next_position) => {
                    let next_position = next_position?;
                    let next_chromosome_index = self.chrom_index(&next_position, file_index)?;

                    // check that intervals within a file are in order.
                    if !(position.start() <= next_position.start()
                        || chromosome_index < next_chromosome_index)
                    {
                        let msg = format!(
                            "database intervals out of order ({} -> {}) in iterator: {}",
                            region_str(&position),
                            region_str(&next_position),
                            self.other_iterators[file_index].name()
                        );
                        return Err(Error::other(msg));
                    }
                    self.min_heap.push(ReverseOrderPosition {
                        position: next_position,
                        chromosome_index: next_chromosome_index,
                        id: file_index,
                    });
                }
                None => {
                    // Whether this stream was just queried for the base
                    // chromosome or ignored the query and read to EOF, it has
                    // nothing left through the base chromosome. Parking it on an
                    // earlier chromosome would block other streams' records.
                    self.park_stream(file_index, chromosome_index.max(base_chrom_idx));
                }
            }

            // An interval strictly before the current base cannot overlap this or
            // any later sorted base interval. This matters when a query starts on
            // a later chromosome: otherwise all preceding database records are
            // materialized in the queue before next() gets another chance to call
            // pop_front(). Closest/max-distance modes keep the few that are near.
            let position_start = position.start();
            let position_stop = position.stop();
            let strictly_before_base = chromosome_index < base_chrom_idx
                || (chromosome_index == base_chrom_idx && position_stop <= base_start);
            let keep_behind = self.keeps_nearby() && chromosome_index == base_chrom_idx;
            if keep_behind || !strictly_before_base {
                let entry = QueueEntry {
                    intersection: Intersection {
                        interval: Arc::new(Mutex::new(position)),
                        id: file_index as u32,
                    },
                    chrom_index: chromosome_index,
                    start: position_start,
                    stop: position_stop,
                };
                if strictly_before_base {
                    self.push_behind(entry, base);
                } else {
                    if chromosome_index == base_chrom_idx && position_start >= base_stop {
                        after_count += 1;
                    }
                    self.dequeue.push_back(entry);
                }
            }

            if self.pulled_enough(chromosome_index, position_start, after_count, base) {
                break;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chrom_ordering::parse_genome;
    use crate::interval::Interval;
    use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

    struct Intervals {
        i: usize,
        name: String,
        ivs: Vec<Position>,
    }

    impl Intervals {
        fn new(name: String, ivs: Vec<Interval>) -> Self {
            Intervals {
                i: 0,
                name,
                ivs: ivs
                    .into_iter()
                    .map(Position::Interval)
                    .collect::<Vec<Position>>(),
            }
        }
        fn add(&mut self, iv: Interval) {
            self.ivs.push(Position::Interval(iv));
        }
    }
    impl PositionedIterator for Intervals {
        fn name(&self) -> String {
            format!("{}:{}", self.name, self.i)
        }

        fn next_position(&mut self, _o: Option<&Position>) -> Option<io::Result<Position>> {
            if self.i >= self.ivs.len() {
                return None;
            }
            let p = self.ivs.remove(0);
            Some(Ok(p))
        }
    }

    struct ReplayingIndexedIntervals {
        records: Vec<Position>,
        next: usize,
        seeks: Arc<AtomicUsize>,
    }

    impl PositionedIterator for ReplayingIndexedIntervals {
        fn name(&self) -> String {
            String::from("replaying-index")
        }

        fn next_position(&mut self, query: Option<&Position>) -> Option<io::Result<Position>> {
            if query.is_some() {
                let seek = self.seeks.fetch_add(1, AtomicOrdering::Relaxed);
                if seek > 0 {
                    // Model an indexed region query replaying an earlier
                    // overlapping record after a second seek on the same
                    // chromosome.
                    return Some(Ok(self.records[0].clone()));
                }
            }
            let record = self.records.get(self.next)?.clone();
            self.next += 1;
            Some(Ok(record))
        }
    }

    #[test]
    fn same_chromosome_lookahead_does_not_reseek_index() {
        let chrom_order = parse_genome("chr19\n".as_bytes()).unwrap();
        let interval = |start, stop| Interval {
            chrom: String::from("chr19"),
            start,
            stop,
            ..Default::default()
        };
        let queries = vec![interval(100, 110), interval(200, 210)];
        let seeks = Arc::new(AtomicUsize::new(0));
        let targets = ReplayingIndexedIntervals {
            records: vec![
                Position::Interval(interval(100, 105)),
                Position::Interval(interval(150, 160)),
                Position::Interval(interval(205, 206)),
            ],
            next: 0,
            seeks: Arc::clone(&seeks),
        };
        let iter = IntersectionIterator::new(
            Box::new(Intervals::new(String::from("A"), queries)),
            vec![Box::new(targets)],
            &chrom_order,
            0,
            0,
            false,
        )
        .unwrap();

        let overlap_counts: Vec<_> = iter
            .map(|result| result.unwrap().overlapping.len())
            .collect();
        assert_eq!(overlap_counts, vec![1, 1]);
        assert_eq!(seeks.load(AtomicOrdering::Relaxed), 1);
    }

    struct ChromosomeScopedIntervals {
        records: Vec<Position>,
        active: std::collections::VecDeque<Position>,
        queries: Arc<Mutex<Vec<(String, u64)>>>,
    }

    impl PositionedIterator for ChromosomeScopedIntervals {
        fn name(&self) -> String {
            String::from("chromosome-scoped-index")
        }

        fn next_position(&mut self, query: Option<&Position>) -> Option<io::Result<Position>> {
            if let Some(query) = query {
                self.queries
                    .lock()
                    .push((String::from(query.chrom()), query.start()));
                self.active = self
                    .records
                    .iter()
                    .filter(|record| {
                        // Readers seek to start - 1, so bookended records are returned.
                        record.chrom() == query.chrom() && record.stop() >= query.start()
                    })
                    .cloned()
                    .collect();
            }
            self.active.pop_front().map(Ok)
        }
    }

    #[test]
    fn parked_indexed_stream_is_reactivated_on_later_chromosomes() {
        let chrom_order = parse_genome("chr1\nchr2\nchr3\n".as_bytes()).unwrap();
        let interval = |chrom: &str| Interval {
            chrom: String::from(chrom),
            start: 10,
            stop: 20,
            ..Default::default()
        };
        let queries = vec![interval("chr1"), interval("chr2"), interval("chr3")];
        let query_log = Arc::new(Mutex::new(Vec::new()));
        let scoped = ChromosomeScopedIntervals {
            records: vec![
                Position::Interval(interval("chr1")),
                Position::Interval(interval("chr2")),
                Position::Interval(interval("chr3")),
            ],
            active: std::collections::VecDeque::new(),
            queries: Arc::clone(&query_log),
        };
        // This stream's chr3 lookahead ensures reactivation happens before the
        // dequeue early-return and preserves cross-stream ordering.
        let later = Intervals::new(String::from("later"), vec![interval("chr3")]);
        let iter = IntersectionIterator::new(
            Box::new(Intervals::new(String::from("A"), queries)),
            vec![Box::new(scoped), Box::new(later)],
            &chrom_order,
            0,
            0,
            false,
        )
        .unwrap();

        let overlap_counts: Vec<_> = iter
            .map(|result| result.unwrap().overlapping.len())
            .collect();
        assert_eq!(overlap_counts, vec![1, 1, 2]);
        assert_eq!(query_log.lock().len(), 3);
    }

    #[test]
    fn skipping_does_not_pass_chromosomes_of_parked_streams() {
        let chrom_order = parse_genome("chr1\nchr2\nchr3\n".as_bytes()).unwrap();
        let interval = |chrom: &str| Interval {
            chrom: String::from(chrom),
            start: 100,
            stop: 200,
            ..Default::default()
        };
        // Nothing on chr1, so this parks there with its chr2 record unseen.
        let scoped = ChromosomeScopedIntervals {
            records: vec![Position::Interval(interval("chr2"))],
            active: std::collections::VecDeque::new(),
            queries: Arc::new(Mutex::new(Vec::new())),
        };
        let later = Intervals::new(String::from("later"), vec![interval("chr3")]);
        let iter = IntersectionIterator::new(
            Box::new(SeekableIntervals {
                records: vec![interval("chr1"), interval("chr2"), interval("chr3")],
                next: 0,
                region: None,
            }),
            vec![Box::new(later), Box::new(scoped)],
            &chrom_order,
            0,
            0,
            true,
        )
        .unwrap();
        let hits: Vec<_> = iter
            .flat_map(|result| result.unwrap().overlapping)
            .map(|hit| (hit.id, hit.interval.lock().chrom().to_string()))
            .collect();
        assert_eq!(hits, vec![(1, "chr2".to_string()), (0, "chr3".to_string())]);
    }

    #[test]
    fn parked_indexed_stream_skips_unqueried_chromosomes() {
        let chrom_order = parse_genome("chr1\nchr2\nchr3\n".as_bytes()).unwrap();
        let interval = |chrom: &str| Interval {
            chrom: String::from(chrom),
            start: 10,
            stop: 20,
            ..Default::default()
        };
        let query_log = Arc::new(Mutex::new(Vec::new()));
        let scoped = ChromosomeScopedIntervals {
            records: vec![
                Position::Interval(interval("chr2")),
                Position::Interval(interval("chr3")),
            ],
            active: std::collections::VecDeque::new(),
            queries: Arc::clone(&query_log),
        };
        let iter = IntersectionIterator::new(
            Box::new(Intervals::new(
                String::from("A"),
                vec![interval("chr1"), interval("chr3")],
            )),
            vec![Box::new(scoped)],
            &chrom_order,
            0,
            0,
            false,
        )
        .unwrap();

        let results: Vec<_> = iter.map(|result| result.unwrap()).collect();
        assert_eq!(results[0].overlapping.len(), 0);
        assert_eq!(results[1].overlapping.len(), 1);
        assert_eq!(results[1].overlapping[0].interval.lock().chrom(), "chr3");
        let queried_chromosomes: Vec<_> = query_log
            .lock()
            .iter()
            .map(|(chrom, _)| chrom.clone())
            .collect();
        assert_eq!(
            queried_chromosomes,
            vec![String::from("chr1"), String::from("chr3")]
        );
    }

    #[test]
    fn indexed_closest_and_distance_seek_far_enough_back() {
        let chrom_order = parse_genome("chr1\nchr2\n".as_bytes()).unwrap();
        let interval = |chrom: &str, start, stop| Interval {
            chrom: String::from(chrom),
            start,
            stop,
            ..Default::default()
        };
        for (max_distance, n_closest, target_start, target_stop, expected_seek) in
            [(0, 1, 10, 20, 0), (200, 0, 850, 860, 800)]
        {
            let base_intervals = vec![interval("chr1", 1000, 1010), interval("chr2", 1000, 1010)];
            let query_log = Arc::new(Mutex::new(Vec::new()));
            let scoped = ChromosomeScopedIntervals {
                records: vec![Position::Interval(interval(
                    "chr2",
                    target_start,
                    target_stop,
                ))],
                active: std::collections::VecDeque::new(),
                queries: Arc::clone(&query_log),
            };
            let iter = IntersectionIterator::new(
                Box::new(Intervals::new(String::from("A"), base_intervals)),
                vec![Box::new(scoped)],
                &chrom_order,
                max_distance,
                n_closest,
                false,
            )
            .unwrap();

            let overlap_counts: Vec<_> = iter
                .map(|result| result.unwrap().overlapping.len())
                .collect();
            assert_eq!(overlap_counts, vec![0, 1]);
            let query_starts: Vec<_> = query_log.lock().iter().map(|(_, start)| *start).collect();
            assert_eq!(query_starts, vec![expected_seek; 2]);
        }
    }

    #[test]
    fn unindexed_stream_eof_on_earlier_chrom_does_not_block_others() {
        let chrom_order = parse_genome("chr1\nchr2\nchr3\n".as_bytes()).unwrap();
        let interval = |chrom: &str, start, stop| Interval {
            chrom: String::from(chrom),
            start,
            stop,
            ..Default::default()
        };
        // b1 ignores index queries and reaches EOF on chr1 while the base is on
        // chr3; it must not hold back b2's chr3 record.
        let iter = IntersectionIterator::new(
            Box::new(Intervals::new(
                String::from("A"),
                vec![interval("chr3", 10, 20)],
            )),
            vec![
                Box::new(Intervals::new(
                    String::from("b1"),
                    vec![interval("chr1", 5, 6)],
                )),
                Box::new(Intervals::new(
                    String::from("b2"),
                    vec![interval("chr3", 10, 20)],
                )),
            ],
            &chrom_order,
            0,
            0,
            false,
        )
        .unwrap();

        let overlap_counts: Vec<_> = iter
            .map(|result| result.unwrap().overlapping.len())
            .collect();
        assert_eq!(overlap_counts, vec![1]);
    }

    #[test]
    fn many_intervals() {
        let chrom_order = HashMap::from([
            (
                String::from("chr1"),
                Chromosome {
                    index: 0,
                    length: None,
                },
            ),
            (
                String::from("chr2"),
                Chromosome {
                    index: 1,
                    length: None,
                },
            ),
        ]);
        let mut a_ivs = Intervals::new(String::from("A"), Vec::new());
        let mut b_ivs = Intervals::new(String::from("B"), Vec::new());
        let n_intervals = 100;
        let times = 3;
        for i in 0..n_intervals {
            let iv = Interval {
                chrom: String::from("chr1"),
                start: i,
                stop: i + 1,
                ..Default::default()
            };
            a_ivs.add(iv);
            for _ in 0..times {
                let iv = Interval {
                    chrom: String::from("chr1"),
                    start: i,
                    stop: i + 1,
                    ..Default::default()
                };
                b_ivs.add(iv);
            }
        }

        b_ivs.ivs.sort_by_key(|a| a.start());

        //let a_ivs: Box<dyn PositionedIterator> = Box::new(a_ivs);

        let mut iter = IntersectionIterator::new(
            Box::new(a_ivs),
            vec![Box::new(b_ivs)],
            &chrom_order,
            0,
            0,
            false,
        )
        .expect("error getting iterator");
        let mut n = 0;
        assert!(iter.all(|intersection| {
            let intersection = intersection.expect("error getting intersection");
            n += 1;
            assert!(intersection.overlapping.iter().all(|p| p
                .interval
                .try_lock()
                .expect("failed to lock interval")
                .start()
                == intersection
                    .base_interval
                    .try_lock()
                    .expect("failed to lock base_interval")
                    .start()));
            intersection.overlapping.len() == times
        }));
        assert_eq!(n, n_intervals)
    }

    #[test]
    fn bookend_and_chrom() {
        let genome_str = "chr1\nchr2\nchr3\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();
        let chrom = String::from("chr1");
        let a_ivs = Intervals::new(
            String::from("A"),
            vec![
                Interval {
                    chrom: chrom.clone(),
                    start: 0,
                    stop: 10,
                    ..Default::default()
                },
                Interval {
                    chrom: chrom.clone(),
                    start: 0,
                    stop: 10,
                    ..Default::default()
                },
            ],
        );

        let b_ivs = Intervals::new(
            String::from("B"),
            vec![
                Interval {
                    chrom: chrom.clone(),
                    start: 0,
                    stop: 5,
                    ..Default::default()
                },
                Interval {
                    chrom: chrom.clone(),
                    start: 0,
                    stop: 10,
                    ..Default::default()
                },
                Interval {
                    // this interval should not overlap.
                    chrom: chrom.clone(),
                    start: 10,
                    stop: 20,
                    ..Default::default()
                },
                Interval {
                    // this interval should not overlap.
                    chrom: String::from("chr2"),
                    start: 1,
                    stop: 20,
                    ..Default::default()
                },
            ],
        );

        let iter = IntersectionIterator::new(
            Box::new(a_ivs),
            vec![Box::new(b_ivs)],
            &chrom_order,
            0,
            0,
            false,
        )
        .expect("error getting iterator");
        iter.for_each(|intersection| {
            let intersection = intersection.expect("intersection");
            assert_eq!(intersection.overlapping.len(), 2);
            assert!(intersection.overlapping.iter().all(|p| {
                p.interval
                    .try_lock()
                    .expect("failed to lock interval")
                    .start()
                    == 0
            }));
        })
    }

    #[test]
    fn interval_beyond_end_of_chrom() {
        let genome_str = "chr1\t22\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();
        let a_ivs = Intervals::new(
            String::from("A"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 10,
                    stop: 22,
                    ..Default::default()
                },
                Interval {
                    chrom: String::from("chr1"),
                    start: 1,
                    stop: 23,
                    ..Default::default()
                },
            ],
        );
        let mut iter =
            IntersectionIterator::new(Box::new(a_ivs), vec![], &chrom_order, 0, 0, false)
                .expect("error getting iterator");

        let e = iter.nth(1).expect("error getting next");
        assert!(e.is_err());
        let e = e.err().unwrap();
        assert!(e.to_string().contains("beyond end of chromosome"));
    }

    #[test]
    fn ordering_error() {
        let genome_str = "chr1\nchr2\nchr3\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();
        let a_ivs = Intervals::new(
            String::from("A"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 10,
                    stop: 1,
                    ..Default::default()
                },
                Interval {
                    chrom: String::from("chr1"),
                    start: 1,
                    stop: 2,
                    ..Default::default()
                },
            ],
        );
        let mut iter =
            IntersectionIterator::new(Box::new(a_ivs), vec![], &chrom_order, 0, 0, false)
                .expect("error getting iterator");

        let e = iter.nth(1).expect("error getting next");
        assert!(e.is_err());
        let e = e.err().unwrap();
        assert!(e.to_string().contains("out of order"));

        // now repeat with database out of order.
        let a_ivs = Intervals::new(
            String::from("A"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 1,
                    stop: 2,
                    ..Default::default()
                },
                Interval {
                    chrom: String::from("chr1"),
                    start: 1,
                    stop: 2,
                    ..Default::default()
                },
            ],
        );
        // now repeat with database out of order.
        let b_ivs = Intervals::new(
            String::from("B"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 1,
                    stop: 2,
                    ..Default::default()
                },
                Interval {
                    chrom: String::from("chr1"),
                    start: 0,
                    stop: 2,
                    ..Default::default()
                },
            ],
        );

        let mut iter = IntersectionIterator::new(
            Box::new(a_ivs),
            vec![Box::new(b_ivs)],
            &chrom_order,
            0,
            0,
            false,
        )
        .expect("error getting iterator");
        let e = iter.next().expect("error getting next");
        assert!(e.is_err());
        let e = e.err().unwrap();
        assert!(e.to_string().contains("out of order"));
    }

    #[test]
    fn multiple_sources() {
        let genome_str = "chr1\nchr2\nchr3\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();
        let a_ivs = Intervals::new(
            String::from("A"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 0,
                stop: 1,
                ..Default::default()
            }],
        );
        let b_ivs = Intervals::new(
            String::from("B"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 0,
                stop: 1,
                ..Default::default()
            }],
        );
        let c_ivs = Intervals::new(
            String::from("c"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 0,
                stop: 1,
                ..Default::default()
            }],
        );
        let iter = IntersectionIterator::new(
            Box::new(a_ivs),
            vec![Box::new(b_ivs), Box::new(c_ivs)],
            &chrom_order,
            0,
            0,
            false,
        )
        .expect("error getting iterator");
        let c = iter
            .map(|intersection| {
                let intersection = intersection.expect("error getting intersection");
                dbg!(&intersection.overlapping);
                assert_eq!(intersection.overlapping.len(), 2);
                // check that we got from source 1 and source 2.
                assert_ne!(
                    intersection.overlapping[0].id,
                    intersection.overlapping[1].id
                );
                1
            })
            .sum::<usize>();
        assert_eq!(c, 1);
    }

    #[test]
    #[ignore]
    fn zero_length() {
        let genome_str = "chr1\nchr2\nchr3\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();
        let a_ivs = Intervals::new(
            String::from("A"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 1,
                stop: 1,
                ..Default::default()
            }],
        );
        let b_ivs = Intervals::new(
            String::from("B"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 1,
                stop: 1,
                ..Default::default()
            }],
        );
        let iter = IntersectionIterator::new(
            Box::new(a_ivs),
            vec![Box::new(b_ivs)],
            &chrom_order,
            0,
            0,
            false,
        )
        .expect("error getting iterator");
        // check that it overlapped by asserting that the loop ran and also that there was an overlap within the loop.
        let c = iter
            .map(|intersection| {
                let intersection = intersection.expect("error getting intersection");
                assert!(intersection.overlapping.len() == 1);
                1
            })
            .sum::<usize>();
        // NOTE this fails as we likely need to fix the lt function.
        assert_eq!(c, 1);
    }

    #[test]
    fn test_pop_front_with_distance() {
        let genome_str = "chr1\nchr2\nchr3\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();
        let a_ivs = Intervals::new(String::from("A"), vec![]);

        let max_distance = 50;
        let n_closest = 5;

        let mut iter = IntersectionIterator::new(
            Box::new(a_ivs),
            vec![],
            &chrom_order,
            max_distance,
            n_closest,
            false,
        )
        .expect("error getting iterator");

        // Scenario 1: same chromosome, check distance
        let intervals_to_add = vec![
            Interval {
                chrom: String::from("chr1"),
                start: 100,
                stop: 110,
                ..Default::default()
            }, // dist=90 > 50, pop
            Interval {
                chrom: String::from("chr1"),
                start: 149,
                stop: 150,
                ..Default::default()
            }, // dist=50 <= 50, keep
            Interval {
                chrom: String::from("chr1"),
                start: 160,
                stop: 170,
                ..Default::default()
            }, // dist=30 <= 50, keep
        ];
        for iv in intervals_to_add {
            let p = Position::Interval(iv);
            let chrom_index = iter.chromosome_order[p.chrom()].index;
            let start = p.start();
            let stop = p.stop();
            iter.dequeue.push_back(QueueEntry {
                intersection: Intersection {
                    interval: Arc::new(Mutex::new(p)),
                    id: 0,
                },
                chrom_index,
                start,
                stop,
            });
        }

        let base_interval1 = Position::Interval(Interval {
            chrom: String::from("chr1"),
            start: 200,
            stop: 201,
            ..Default::default()
        });
        iter.pop_front(IntervalCoordinates {
            chrom_index: iter.chromosome_order[base_interval1.chrom()].index,
            start: base_interval1.start(),
            stop: base_interval1.stop(),
        });
        assert_eq!(iter.behind.len() + iter.dequeue.len(), 2);
        let starts: Vec<u64> = iter
            .behind
            .iter()
            .chain(iter.dequeue.iter())
            .map(|i| {
                i.intersection
                    .interval
                    .try_lock()
                    .expect("failed to lock interval")
                    .start()
            })
            .collect();
        assert_eq!(starts, vec![149, 160]);

        // Scenario 2: different chromosomes
        iter.dequeue.clear();
        iter.behind.clear();
        let intervals_to_add = vec![
            Interval {
                chrom: String::from("chr1"),
                start: 100,
                stop: 110,
                ..Default::default()
            }, // chr1 < chr2, pop
            Interval {
                chrom: String::from("chr2"),
                start: 1,
                stop: 5,
                ..Default::default()
            }, // same chrom, dist=5, keep
            Interval {
                chrom: String::from("chr3"),
                start: 1,
                stop: 5,
                ..Default::default()
            }, // chr3 > chr2, keep
        ];
        for iv in intervals_to_add {
            let p = Position::Interval(iv);
            let chrom_index = iter.chromosome_order[p.chrom()].index;
            let start = p.start();
            let stop = p.stop();
            iter.dequeue.push_back(QueueEntry {
                intersection: Intersection {
                    interval: Arc::new(Mutex::new(p)),
                    id: 0,
                },
                chrom_index,
                start,
                stop,
            });
        }
        let base_interval2 = Position::Interval(Interval {
            chrom: String::from("chr2"),
            start: 10,
            stop: 11,
            ..Default::default()
        });
        iter.pop_front(IntervalCoordinates {
            chrom_index: iter.chromosome_order[base_interval2.chrom()].index,
            start: base_interval2.start(),
            stop: base_interval2.stop(),
        });
        assert_eq!(iter.behind.len() + iter.dequeue.len(), 2);
        let chroms: Vec<String> = iter
            .behind
            .iter()
            .chain(iter.dequeue.iter())
            .map(|i| {
                i.intersection
                    .interval
                    .try_lock()
                    .expect("failed to lock interval")
                    .chrom()
                    .to_string()
            })
            .collect();
        let chroms_str: Vec<&str> = chroms.iter().map(|s| s.as_ref()).collect();
        assert_eq!(chroms_str, vec!["chr2", "chr3"]);
    }

    #[test]
    fn test_closest_and_distance() {
        let genome_str = "chr1\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();

        let base_ivs = Intervals::new(
            String::from("A"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 100,
                stop: 110,
                ..Default::default()
            }],
        );

        let db_ivs = Intervals::new(
            String::from("B"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 50,
                    stop: 60,
                    ..Default::default()
                }, // dist 40
                Interval {
                    chrom: String::from("chr1"),
                    start: 80,
                    stop: 90,
                    ..Default::default()
                }, // dist 10
                Interval {
                    chrom: String::from("chr1"),
                    start: 95,
                    stop: 105,
                    ..Default::default()
                }, // overlap 0
                Interval {
                    chrom: String::from("chr1"),
                    start: 108,
                    stop: 115,
                    ..Default::default()
                }, // overlap 0
                Interval {
                    chrom: String::from("chr1"),
                    start: 120,
                    stop: 130,
                    ..Default::default()
                }, // dist 10
                Interval {
                    chrom: String::from("chr1"),
                    start: 150,
                    stop: 160,
                    ..Default::default()
                }, // dist 40
                Interval {
                    chrom: String::from("chr1"),
                    start: 200,
                    stop: 210,
                    ..Default::default()
                }, // dist 90
            ],
        );

        let n_closest = 5;
        let max_distance = 50;

        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            max_distance,
            n_closest,
            false,
        )
        .expect("error getting iterator");

        let first = iter.next().unwrap().unwrap();
        assert_eq!(first.overlapping.len(), 5);

        // check that the distances are as expected.
        let base_interval_locked = first.base_interval.try_lock().unwrap();
        let mut distances: Vec<u64> = first
            .overlapping
            .iter()
            .map(|o| {
                let interval = o.interval.try_lock().unwrap();
                if interval.stop() > base_interval_locked.start()
                    && base_interval_locked.stop() > interval.start()
                {
                    0
                } else if interval.stop() <= base_interval_locked.start() {
                    base_interval_locked.start() - interval.stop()
                } else {
                    interval.start() - base_interval_locked.stop()
                }
            })
            .collect();
        distances.sort();

        assert_eq!(distances, vec![0, 0, 10, 10, 40]);
    }

    struct ClosestTestCase {
        name: &'static str,
        base_ivs: Vec<Interval>,
        db_ivs: Vec<Interval>,
        n_closest: i64,
        max_distance: i64,
        expected_overlapping_count: usize,
        expected_distances: Vec<u64>,
    }
    #[test]
    fn test_closest_logic() {
        let genome_str = "chr1\nchr2\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();

        let base_interval_spec = Interval {
            chrom: String::from("chr1"),
            start: 100,
            stop: 110,
            ..Default::default()
        };

        // base is chr1:100-110
        // distances from base: 40, 10, 0, 0, 10, 40, 90
        // sorted distances: 0, 0, 10, 10, 40, 40, 90
        let db_ivs_template = vec![
            Interval {
                chrom: String::from("chr1"),
                start: 50,
                stop: 60,
                ..Default::default()
            }, // dist 40
            Interval {
                chrom: String::from("chr1"),
                start: 80,
                stop: 90,
                ..Default::default()
            }, // dist 10
            Interval {
                chrom: String::from("chr1"),
                start: 95,
                stop: 105,
                ..Default::default()
            }, // overlap 0
            Interval {
                chrom: String::from("chr1"),
                start: 108,
                stop: 115,
                ..Default::default()
            }, // overlap 0
            Interval {
                chrom: String::from("chr1"),
                start: 120,
                stop: 130,
                ..Default::default()
            }, // dist 10
            Interval {
                chrom: String::from("chr1"),
                start: 150,
                stop: 160,
                ..Default::default()
            }, // dist 40
            Interval {
                chrom: String::from("chr1"),
                start: 200,
                stop: 210,
                ..Default::default()
            }, // dist 90
        ];

        let test_cases = vec![
            ClosestTestCase {
                name: "n_closest only, no max_distance",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: db_ivs_template.clone(),
                n_closest: 5,
                max_distance: 0,
                expected_overlapping_count: 5,
                expected_distances: vec![0, 0, 10, 10, 40],
            },
            ClosestTestCase {
                name: "max_distance only, no n_closest",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: db_ivs_template.clone(),
                n_closest: 0,
                max_distance: 30,
                expected_overlapping_count: 4,
                expected_distances: vec![0, 0, 10, 10],
            },
            ClosestTestCase {
                name: "n_closest and max_distance, n_closest is restrictive",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: db_ivs_template.clone(),
                n_closest: 3,
                max_distance: 50,
                expected_overlapping_count: 3,
                expected_distances: vec![0, 0, 10],
            },
            ClosestTestCase {
                name: "n_closest and max_distance, max_distance is restrictive",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: db_ivs_template.clone(),
                n_closest: 5,
                max_distance: 30,
                expected_overlapping_count: 4,
                expected_distances: vec![0, 0, 10, 10],
            },
            ClosestTestCase {
                name: "no overlapping intervals, n_closest",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: vec![
                    Interval {
                        chrom: String::from("chr1"),
                        start: 50,
                        stop: 60,
                        ..Default::default()
                    }, // dist 40
                    Interval {
                        chrom: String::from("chr1"),
                        start: 80,
                        stop: 90,
                        ..Default::default()
                    }, // dist 10
                ],
                n_closest: 1,
                max_distance: 0,
                expected_overlapping_count: 1,
                expected_distances: vec![10],
            },
            ClosestTestCase {
                name: "n_closest with different chromosome",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: vec![
                    Interval {
                        chrom: String::from("chr1"),
                        start: 80,
                        stop: 90,
                        ..Default::default()
                    }, // dist 10
                    Interval {
                        chrom: String::from("chr2"),
                        start: 80,
                        stop: 90,
                        ..Default::default()
                    }, // different chrom
                ],
                n_closest: 2,
                max_distance: 0,
                expected_overlapping_count: 1,
                expected_distances: vec![10],
            },
            ClosestTestCase {
                name: "max_distance with different chromosome",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: vec![
                    Interval {
                        chrom: String::from("chr1"),
                        start: 80,
                        stop: 90,
                        ..Default::default()
                    }, // dist 10
                    Interval {
                        chrom: String::from("chr2"),
                        start: 80,
                        stop: 90,
                        ..Default::default()
                    }, // different chrom
                ],
                n_closest: 0,
                max_distance: 100,
                expected_overlapping_count: 1,
                expected_distances: vec![10],
            },
            ClosestTestCase {
                name: "no matches for n_closest",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: vec![],
                n_closest: 5,
                max_distance: 0,
                expected_overlapping_count: 0,
                expected_distances: vec![],
            },
            ClosestTestCase {
                name: "no matches for max_distance",
                base_ivs: vec![base_interval_spec.clone()],
                db_ivs: vec![Interval {
                    chrom: String::from("chr1"),
                    start: 0,
                    stop: 1,
                    ..Default::default()
                }],
                n_closest: 0,
                max_distance: 10,
                expected_overlapping_count: 0,
                expected_distances: vec![],
            },
        ];

        for case in test_cases {
            let base_ivs = Intervals::new(String::from("A"), case.base_ivs);
            let db_ivs = Intervals::new(String::from("B"), case.db_ivs);

            let mut iter = IntersectionIterator::new(
                Box::new(base_ivs),
                vec![Box::new(db_ivs)],
                &chrom_order,
                case.max_distance,
                case.n_closest,
                false,
            )
            .expect("error getting iterator");

            let first = iter.next().unwrap().unwrap();
            assert_eq!(
                first.overlapping.len(),
                case.expected_overlapping_count,
                "failed test '{}': expected count {} but got {}",
                case.name,
                case.expected_overlapping_count,
                first.overlapping.len()
            );

            let base_interval_locked = first.base_interval.try_lock().unwrap();
            let mut distances: Vec<u64> = first
                .overlapping
                .iter()
                .map(|o| {
                    let interval = o.interval.try_lock().unwrap();
                    if interval.stop() > base_interval_locked.start()
                        && base_interval_locked.stop() > interval.start()
                    {
                        0
                    } else if interval.stop() <= base_interval_locked.start() {
                        base_interval_locked.start() - interval.stop()
                    } else {
                        interval.start() - base_interval_locked.stop()
                    }
                })
                .collect();
            distances.sort();
            assert_eq!(
                distances, case.expected_distances,
                "failed test '{}': incorrect distances",
                case.name
            );
        }
    }

    #[test]
    fn test_closest_multiple_queries() {
        // User-reported scenario:
        // Query: chr1:10-20 and chr1:50-60
        // Target: chr1:30-40 and chr1:70-80
        // n_closest=2
        // Expected for chr1:10-20: chr1:30-40 (dist 10) and chr1:70-80 (dist 50)
        // Expected for chr1:50-60: chr1:30-40 (dist 10) and chr1:70-80 (dist 10)
        let genome_str = "chr1\t1000\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();

        let base_ivs = Intervals::new(
            String::from("query"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 10,
                    stop: 20,
                    ..Default::default()
                },
                Interval {
                    chrom: String::from("chr1"),
                    start: 50,
                    stop: 60,
                    ..Default::default()
                },
            ],
        );

        let db_ivs = Intervals::new(
            String::from("target"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 30,
                    stop: 40,
                    ..Default::default()
                },
                Interval {
                    chrom: String::from("chr1"),
                    start: 70,
                    stop: 80,
                    ..Default::default()
                },
            ],
        );

        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            0, // max_distance
            2, // n_closest
            false,
        )
        .expect("error getting iterator");

        // First query: chr1:10-20
        let first = iter.next().unwrap().unwrap();
        assert_eq!(
            first.overlapping.len(),
            2,
            "first query should have 2 closest intervals, got {}",
            first.overlapping.len()
        );

        // Second query: chr1:50-60
        let second = iter.next().unwrap().unwrap();
        assert_eq!(
            second.overlapping.len(),
            2,
            "second query should have 2 closest intervals, got {}",
            second.overlapping.len()
        );

        // Verify no more results
        assert!(iter.next().is_none(), "should have no more results");
    }

    #[test]
    fn test_closest_at_chromosome_boundary() {
        // Query at end of chr1, targets on chr1 and chr2
        // Should only return chr1 intervals for chr1 query
        let genome_str = "chr1\t1000\nchr2\t1000\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();

        let base_ivs = Intervals::new(
            String::from("query"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 900,
                stop: 950,
                ..Default::default()
            }],
        );

        let db_ivs = Intervals::new(
            String::from("target"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 800,
                    stop: 850,
                    ..Default::default()
                }, // before query, dist 50
                Interval {
                    chrom: String::from("chr2"),
                    start: 10,
                    stop: 20,
                    ..Default::default()
                }, // different chrom - should not be included
                Interval {
                    chrom: String::from("chr2"),
                    start: 100,
                    stop: 110,
                    ..Default::default()
                }, // different chrom - should not be included
            ],
        );

        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            0, // max_distance
            2, // n_closest - asking for 2, but only 1 on same chrom
            false,
        )
        .expect("error getting iterator");

        let first = iter.next().unwrap().unwrap();
        // Should only get 1 interval (the chr1 one), not chr2 intervals
        assert_eq!(
            first.overlapping.len(),
            1,
            "should only get 1 interval (same chrom), got {}",
            first.overlapping.len()
        );

        // Verify it's the chr1 interval
        let interval = first.overlapping[0].interval.try_lock().unwrap();
        assert_eq!(interval.chrom(), "chr1");
    }

    #[test]
    fn test_closest_not_enough_intervals() {
        // Query wants n_closest=3 but only 1 target exists
        let genome_str = "chr1\t1000\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();

        let base_ivs = Intervals::new(
            String::from("query"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 10,
                stop: 20,
                ..Default::default()
            }],
        );

        let db_ivs = Intervals::new(
            String::from("target"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 50,
                stop: 60,
                ..Default::default()
            }],
        );

        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            0, // max_distance
            3, // n_closest - asking for 3, but only 1 exists
            false,
        )
        .expect("error getting iterator");

        let first = iter.next().unwrap().unwrap();
        // Should get 1 interval (all that exists)
        assert_eq!(
            first.overlapping.len(),
            1,
            "should get 1 interval (all available), got {}",
            first.overlapping.len()
        );
    }

    #[test]
    fn test_closest_all_intervals_before() {
        // All target intervals are before the query
        let genome_str = "chr1\t1000\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();

        let base_ivs = Intervals::new(
            String::from("query"),
            vec![Interval {
                chrom: String::from("chr1"),
                start: 500,
                stop: 510,
                ..Default::default()
            }],
        );

        let db_ivs = Intervals::new(
            String::from("target"),
            vec![
                Interval {
                    chrom: String::from("chr1"),
                    start: 100,
                    stop: 110,
                    ..Default::default()
                }, // dist 390
                Interval {
                    chrom: String::from("chr1"),
                    start: 200,
                    stop: 210,
                    ..Default::default()
                }, // dist 290
                Interval {
                    chrom: String::from("chr1"),
                    start: 300,
                    stop: 310,
                    ..Default::default()
                }, // dist 190
            ],
        );

        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            0, // max_distance
            2, // n_closest
            false,
        )
        .expect("error getting iterator");

        let first = iter.next().unwrap().unwrap();
        // Should get 2 closest (the ones at 200-210 and 300-310)
        assert_eq!(
            first.overlapping.len(),
            2,
            "should get 2 closest intervals, got {}",
            first.overlapping.len()
        );

        // Verify distances - should be 190 and 290 (closest two)
        let base_start = 500u64;
        let mut distances: Vec<u64> = first
            .overlapping
            .iter()
            .map(|o| {
                let interval = o.interval.try_lock().unwrap();
                base_start - interval.stop()
            })
            .collect();
        distances.sort();
        assert_eq!(distances, vec![190, 290]);
    }

    #[test]
    fn test_queue_stays_small_in_overlap_only_mode() {
        let genome_str = "chr1\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();

        let mut base_vec = Vec::new();
        let mut db_vec = Vec::new();
        for i in 0..200u64 {
            let base_start = i * 100;
            base_vec.push(Interval {
                chrom: String::from("chr1"),
                start: base_start,
                stop: base_start + 10,
                ..Default::default()
            });
            db_vec.push(Interval {
                chrom: String::from("chr1"),
                start: base_start + 30,
                stop: base_start + 40,
                ..Default::default()
            });
        }

        let base_ivs = Intervals::new(String::from("base"), base_vec);
        let db_ivs = Intervals::new(String::from("db"), db_vec);

        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            0,
            0,
            false,
        )
        .expect("error getting iterator");

        let mut seen = 0usize;
        let mut max_queue_len = 0usize;
        while let Some(res) = iter.next() {
            let intersections = res.expect("intersection error");
            seen += 1;
            max_queue_len = max_queue_len.max(iter.dequeue.len());

            let base = intersections.base_interval.try_lock().unwrap();
            let base_start = base.start();
            for q in iter.dequeue.iter() {
                let iv = q.intersection.interval.try_lock().unwrap();
                assert!(
                    iv.stop() > base_start,
                    "stale queue interval retained: base_start={}, interval={:?}",
                    base_start,
                    &*iv
                );
            }
        }
        assert_eq!(seen, 200);
        assert!(
            max_queue_len <= 1,
            "queue grew larger than expected in overlap-only mode: {}",
            max_queue_len
        );
    }

    #[test]
    fn test_long_b_interval_does_not_pin_expired_entries() {
        let genome_str = "chr1\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();
        let record_count = 5_000u64;

        let base_vec = (1..=record_count)
            .map(|i| {
                let start = i * 10;
                Interval {
                    chrom: String::from("chr1"),
                    start,
                    stop: start + 1,
                    ..Default::default()
                }
            })
            .collect();

        let mut db_vec = vec![Interval {
            chrom: String::from("chr1"),
            start: 0,
            stop: 1_000_000,
            ..Default::default()
        }];
        db_vec.extend((1..=record_count).map(|i| {
            let start = i * 10;
            Interval {
                chrom: String::from("chr1"),
                start,
                stop: start + 1,
                ..Default::default()
            }
        }));

        let base_ivs = Intervals::new(String::from("base"), base_vec);
        let db_ivs = Intervals::new(String::from("db"), db_vec);
        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            0,
            0,
            false,
        )
        .expect("error creating intersection iterator");

        let mut max_queue_len = 0usize;
        let mut max_stale = 0usize;
        while let Some(result) = iter.next() {
            let intersections = result.expect("intersection error");

            // The long B interval and the corresponding short B interval.
            assert_eq!(intersections.overlapping.len(), 2);

            let base_start = intersections.base_interval.try_lock().unwrap().start();
            max_queue_len = max_queue_len.max(iter.dequeue.len());
            max_stale = max_stale.max(
                iter.dequeue
                    .iter()
                    .filter(|entry| entry.stop <= base_start)
                    .count(),
            );
        }

        assert!(
            max_queue_len <= COMPACTION_THRESHOLD + 2,
            "queue grew without periodic compaction: {max_queue_len}"
        );
        assert!(
            max_stale <= COMPACTION_THRESHOLD,
            "too many expired entries retained behind the long interval: {max_stale}"
        );
    }

    #[test]
    fn test_compaction_after_wide_query_preserves_lookahead_and_order() {
        let chrom_order = parse_genome("chr1\nchr2\n".as_bytes()).unwrap();
        let interval = |chrom: &str, start, stop| Interval {
            chrom: String::from(chrom),
            start,
            stop,
            ..Default::default()
        };
        // The first wide A loads the short records while they are all live.
        // The next A expires them without requiring any queue growth trigger.
        let base = vec![
            interval("chr1", 0, 50_001),
            interval("chr1", 50_000, 50_001),
            interval("chr1", 60_000, 60_001),
            interval("chr2", 5, 6),
        ];
        let mut db = vec![interval("chr1", 0, 1_000_000)];
        db.extend((1..=5_000).map(|i| interval("chr1", i * 10, i * 10 + 1)));
        db.push(interval("chr1", 60_000, 60_001));
        db.push(interval("chr2", 5, 6));
        let mut iter = IntersectionIterator::new(
            Box::new(Intervals::new(String::from("base"), base)),
            vec![Box::new(Intervals::new(String::from("db"), db))],
            &chrom_order,
            0,
            0,
            false,
        )
        .unwrap();

        // Hold the first result across cleanup to check shared records survive.
        let first = iter.next().unwrap().unwrap();
        assert_eq!(first.overlapping.len(), 5_001);
        assert_eq!(iter.dequeue.len(), 5_002);
        for expected_starts in [vec![0, 50_000], vec![0, 60_000], vec![5]] {
            let result = iter.next().unwrap().unwrap();
            let starts: Vec<_> = result
                .overlapping
                .iter()
                .map(|o| o.interval.try_lock().unwrap().start())
                .collect();
            assert_eq!(starts, expected_starts);
            assert!(iter.dequeue.len() <= 4);
        }
        assert!(iter.next().is_none());
        assert_eq!(
            first.overlapping[1].interval.try_lock().unwrap().start(),
            10
        );
    }

    #[test]
    fn test_strictly_before_database_intervals_are_never_enqueued() {
        let genome_str = "chr1\nchr2\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();

        let base_ivs = Intervals::new(
            String::from("base"),
            vec![Interval {
                chrom: String::from("chr2"),
                start: 500,
                stop: 510,
                ..Default::default()
            }],
        );

        let mut db_vec = Vec::new();
        for i in 0..100u64 {
            db_vec.push(Interval {
                chrom: String::from("chr1"),
                start: i * 10,
                stop: i * 10 + 5,
                ..Default::default()
            });
        }
        for i in 0..50u64 {
            db_vec.push(Interval {
                chrom: String::from("chr2"),
                start: i * 10,
                stop: i * 10 + 5,
                ..Default::default()
            });
        }
        db_vec.push(Interval {
            chrom: String::from("chr2"),
            start: 505,
            stop: 507,
            ..Default::default()
        });
        db_vec.push(Interval {
            chrom: String::from("chr2"),
            start: 520,
            stop: 530,
            ..Default::default()
        });

        let db_ivs = Intervals::new(String::from("db"), db_vec);
        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            0,
            0,
            false,
        )
        .expect("error getting iterator");

        let intersections = iter.next().unwrap().unwrap();
        assert_eq!(intersections.overlapping.len(), 1);
        assert_eq!(
            iter.dequeue.len(),
            2,
            "only the overlap and lookahead belong in Q"
        );
        assert!(iter
            .dequeue
            .iter()
            .all(|entry| { entry.chrom_index == chrom_order["chr2"].index && entry.stop > 500 }));
    }

    #[test]
    fn test_dense_queries_reuse_future_database_lookahead() {
        use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

        struct CountingIntervals {
            inner: Intervals,
            reads: Arc<AtomicUsize>,
        }
        impl PositionedIterator for CountingIntervals {
            fn name(&self) -> String {
                self.inner.name()
            }
            fn next_position(&mut self, query: Option<&Position>) -> Option<io::Result<Position>> {
                let result = self.inner.next_position(query);
                if result.is_some() {
                    self.reads.fetch_add(1, AtomicOrdering::Relaxed);
                }
                result
            }
        }

        let chrom_order = parse_genome("chr1\nchr2\n".as_bytes()).unwrap();
        for target_chrom in ["chr1", "chr2"] {
            let interval = |chrom: &str, start| Interval {
                chrom: String::from(chrom),
                start,
                stop: start + 1,
                ..Default::default()
            };
            let mut base: Vec<_> = (0..1_000).map(|i| interval("chr1", i)).collect();
            base.extend([
                interval(target_chrom, 10_000),
                interval(target_chrom, 10_005),
            ]);
            let reads = Arc::new(AtomicUsize::new(0));
            let databases: Vec<Box<dyn PositionedIterator>> = (0..2)
                .map(|stream| {
                    let records = (0..1_000)
                        .map(|i| interval(target_chrom, 10_000 + i * 10 + stream * 5))
                        .collect();
                    Box::new(CountingIntervals {
                        inner: Intervals::new(String::from("db"), records),
                        reads: reads.clone(),
                    }) as Box<dyn PositionedIterator>
                })
                .collect();
            let mut iter = IntersectionIterator::new(
                Box::new(Intervals::new(String::from("base"), base)),
                databases,
                &chrom_order,
                0,
                0,
                false,
            )
            .unwrap();
            for _ in 0..1_000 {
                assert!(iter.next().unwrap().unwrap().overlapping.is_empty());
            }
            assert_eq!(
                reads.load(AtomicOrdering::Relaxed),
                3,
                "only one queued lookahead plus one heap entry per B stream should be read"
            );
            assert_eq!(iter.dequeue.len(), 1);
            for expected_id in [0, 1] {
                let result = iter.next().unwrap().unwrap();
                assert_eq!(result.overlapping.len(), 1);
                assert_eq!(result.overlapping[0].id, expected_id);
            }
            assert!(iter.next().is_none());
        }
    }

    #[test]
    fn test_base_coordinates_refresh_for_nested_queries_and_chromosomes() {
        // Chromosome order is deliberately non-lexical. A's stop decreases
        // between the first two queries; no cached field may leak across steps.
        let chrom_order = parse_genome("chr2\nchr1\n".as_bytes()).unwrap();
        let interval = |chrom: &str, start, stop| Interval {
            chrom: String::from(chrom),
            start,
            stop,
            ..Default::default()
        };
        let queries = vec![
            interval("chr2", 10, 100),
            interval("chr2", 20, 21),
            interval("chr1", 0, 10),
        ];
        let targets = vec![
            interval("chr2", 15, 16),
            interval("chr2", 20, 21),
            interval("chr2", 80, 81),
            interval("chr1", 1, 2),
        ];
        let iter = IntersectionIterator::new(
            Box::new(Intervals::new(String::from("A"), queries)),
            vec![Box::new(Intervals::new(String::from("B"), targets))],
            &chrom_order,
            0,
            0,
            false,
        )
        .unwrap();
        let starts: Vec<Vec<u64>> = iter
            .map(|result| {
                result
                    .unwrap()
                    .overlapping
                    .iter()
                    .map(|hit| hit.interval.try_lock().unwrap().start())
                    .collect()
            })
            .collect();
        assert_eq!(starts, vec![vec![15, 20, 80], vec![20], vec![1]]);
    }

    #[test]
    fn test_cached_coordinates_match_brute_force_overlaps() {
        let chromosomes = ["chrZ", "chr2", "chr10"];
        let chrom_order = parse_genome("chrZ\nchr2\nchr10\n".as_bytes()).unwrap();
        for seed in 0..32_u64 {
            let mut state = seed + 1;
            let mut random = || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                state >> 32
            };
            let mut make_intervals = |count| {
                let mut intervals: Vec<_> = (0..count)
                    .map(|_| {
                        let chrom = chromosomes[(random() % 3) as usize];
                        let start = random() % 1_000;
                        Interval {
                            chrom: String::from(chrom),
                            start,
                            stop: start + 1 + random() % 500,
                            ..Default::default()
                        }
                    })
                    .collect();
                // Force nesting and duplicate coordinates in every generated set.
                intervals.extend([
                    Interval {
                        chrom: String::from("chrZ"),
                        start: 0,
                        stop: 2_000,
                        ..Default::default()
                    },
                    Interval {
                        chrom: String::from("chrZ"),
                        start: 20,
                        stop: 21,
                        ..Default::default()
                    },
                    Interval {
                        chrom: String::from("chrZ"),
                        start: 20,
                        stop: 21,
                        ..Default::default()
                    },
                ]);
                intervals.sort_by_key(|iv| (chrom_order[&iv.chrom].index, iv.start, iv.stop));
                intervals
            };
            let queries = make_intervals(120);
            let databases = [make_intervals(80), vec![], make_intervals(80)];
            let iter = IntersectionIterator::new(
                Box::new(Intervals::new(String::from("A"), queries.clone())),
                databases
                    .iter()
                    .map(|records| {
                        Box::new(Intervals::new(String::from("B"), records.clone()))
                            as Box<dyn PositionedIterator>
                    })
                    .collect(),
                &chrom_order,
                0,
                0,
                false,
            )
            .unwrap();
            let results: Vec<_> = iter.collect::<io::Result<_>>().unwrap();
            assert_eq!(results.len(), queries.len());
            for (query, result) in queries.iter().zip(results) {
                let mut expected = Vec::new();
                for (id, records) in databases.iter().enumerate() {
                    for target in records {
                        if target.chrom == query.chrom
                            && target.start < query.stop
                            && query.start < target.stop
                        {
                            expected.push((id as u32, target.start, target.stop));
                        }
                    }
                }
                let mut actual: Vec<_> = result
                    .overlapping
                    .iter()
                    .map(|hit| {
                        let position = hit.interval.try_lock().unwrap();
                        assert_eq!(position.chrom(), query.chrom.as_str());
                        (hit.id, position.start(), position.stop())
                    })
                    .collect();
                expected.sort_unstable();
                actual.sort_unstable();
                assert_eq!(actual, expected, "seed={seed}, query={query:?}");
            }
        }
    }

    /// Returns every overlap with a seek region, like an indexed reader.
    struct SeekableIntervals {
        records: Vec<Interval>,
        next: usize,
        region: Option<(String, u64)>,
    }

    impl PositionedIterator for SeekableIntervals {
        fn name(&self) -> String {
            String::from("seekable")
        }

        fn next_position(&mut self, query: Option<&Position>) -> Option<io::Result<Position>> {
            if let Some(q) = query {
                self.region = Some((String::from(q.chrom()), q.start().saturating_sub(1)));
                self.next = 0;
            }
            while let Some(record) = self.records.get(self.next) {
                self.next += 1;
                // Unlike a real region query, continue past the region's chromosome.
                if let Some((chrom, start)) = &self.region {
                    if record.chrom < *chrom || (record.chrom == *chrom && record.stop <= *start) {
                        continue;
                    }
                }
                return Some(Ok(Position::Interval(record.clone())));
            }
            None
        }
    }

    #[test]
    fn test_nearby_modes_match_brute_force() {
        let chrom_order = parse_genome("chr1\nchr2\nchr3\n".as_bytes()).unwrap();
        for seed in 0..400_u64 {
            let mut state = seed + 1;
            let mut random = || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                state >> 32
            };
            // Vary density; stretched coordinates exercise long skips.
            let span = [200, 1_000, 3_000_000][(seed % 3) as usize];
            let mut make_intervals = |count| {
                let mut ivs: Vec<_> = (0..count)
                    .map(|_| {
                        let start = random() % span;
                        // mix short, long and zero-length intervals.
                        let length = match random() % 10 {
                            0 => 0,
                            1 => random() % span,
                            _ => 1 + random() % 20,
                        };
                        Interval {
                            chrom: format!("chr{}", 1 + random() % 3).into(),
                            start,
                            stop: start + length,
                            ..Default::default()
                        }
                    })
                    .collect();
                ivs.sort_by_key(|iv| (chrom_order[&iv.chrom].index, iv.start, iv.stop));
                ivs
            };
            let queries = make_intervals(40);
            let databases = [make_intervals(30), make_intervals(5), vec![]];

            for (max_distance, n_closest) in [
                (0, 1),
                (0, 3),
                (0, 100),
                (15, 0),
                (300, 0),
                (15, 2),
                (300, 1),
                (0, 0),
            ] {
                // Bit i of `indexed` makes database i park at the end of each chromosome.
                for (can_skip_ahead, indexed) in [false, true]
                    .into_iter()
                    .flat_map(|s| (0..4).map(move |i| (s, i)))
                {
                    let context =
                        format!("seed={seed} d={max_distance} n={n_closest} skip={can_skip_ahead} indexed={indexed}");
                    let iter = IntersectionIterator::new(
                        Box::new(SeekableIntervals {
                            records: queries.clone(),
                            next: 0,
                            region: None,
                        }),
                        databases
                            .iter()
                            .enumerate()
                            .map(|(i, records)| -> Box<dyn PositionedIterator> {
                                if indexed & (1 << i) == 0 {
                                    return Box::new(Intervals::new(
                                        String::from("B"),
                                        records.clone(),
                                    ));
                                }
                                Box::new(ChromosomeScopedIntervals {
                                    records: records
                                        .iter()
                                        .cloned()
                                        .map(Position::Interval)
                                        .collect(),
                                    active: std::collections::VecDeque::new(),
                                    queries: Arc::new(Mutex::new(Vec::new())),
                                })
                            })
                            .collect(),
                        &chrom_order,
                        max_distance,
                        n_closest,
                        can_skip_ahead,
                    )
                    .unwrap();
                    let mut results = iter
                        .map(|r| r.unwrap_or_else(|e| panic!("{context}: {e}")))
                        .peekable();

                    for query in &queries {
                        let mut expected: Vec<u64> = databases
                            .iter()
                            .flatten()
                            .filter(|b| b.chrom == query.chrom)
                            .filter_map(|b| {
                                if b.stop <= query.start {
                                    Some((query.start - b.stop, true))
                                } else if b.start >= query.stop {
                                    Some((b.start - query.stop, true))
                                } else {
                                    Some((0, false))
                                }
                            })
                            .filter(|(distance, apart)| {
                                !apart
                                    || (n_closest > 0 && max_distance == 0)
                                    || (max_distance > 0 && *distance <= max_distance as u64)
                            })
                            .map(|(distance, _)| distance)
                            .collect();
                        expected.sort_unstable();
                        if n_closest > 0 {
                            expected.truncate(n_closest as usize);
                        }

                        let matches_query = results.peek().is_some_and(|r| {
                            let a = r.base_interval.try_lock().unwrap();
                            (a.chrom(), a.start(), a.stop())
                                == (query.chrom.as_str(), query.start, query.stop)
                        });
                        if !matches_query {
                            assert!(
                                can_skip_ahead && expected.is_empty(),
                                "{context}: missing {query:?}, expected {expected:?}"
                            );
                            continue;
                        }
                        let result = results.next().unwrap();
                        let mut actual: Vec<u64> = result
                            .overlapping
                            .iter()
                            .map(|hit| {
                                let b = hit.interval.try_lock().unwrap();
                                assert_eq!(b.chrom(), query.chrom.as_str());
                                query
                                    .start
                                    .saturating_sub(b.stop())
                                    .max(b.start().saturating_sub(query.stop))
                            })
                            .collect();
                        if n_closest > 0 {
                            assert!(actual.is_sorted(), "{context}: {actual:?}");
                        }
                        actual.sort_unstable();
                        assert_eq!(actual, expected, "{context} query={query:?}");
                    }
                    assert!(results.next().is_none(), "{context}: extra results");
                }
            }
        }
    }

    #[test]
    fn test_closest_with_nested_intervals() {
        // Expected hits are (start, stop) in reported order.
        #[allow(clippy::type_complexity)]
        let cases: [(&str, (u64, u64), &[(u64, u64)], i64, i64, &[(u64, u64)]); 3] = [
            (
                "nearest starts first",
                (100, 110),
                &[(0, 90), (10, 20)],
                0,
                1,
                &[(0, 90)],
            ),
            (
                "ended intervals behind a live one",
                (500, 510),
                &[(0, 1000), (10, 20), (480, 490)],
                5,
                0,
                &[(0, 1000)],
            ),
            (
                "several after the query within max-distance",
                (100, 110),
                &[(120, 130), (125, 135), (200, 210)],
                30,
                0,
                &[(120, 130), (125, 135)],
            ),
        ];
        let chrom_order = parse_genome("chr1\n".as_bytes()).unwrap();
        let interval = |&(start, stop): &(u64, u64)| Interval {
            chrom: String::from("chr1"),
            start,
            stop,
            ..Default::default()
        };
        for (name, a, b, max_distance, n_closest, expected) in cases {
            let mut iter = IntersectionIterator::new(
                Box::new(Intervals::new(String::from("A"), vec![interval(&a)])),
                vec![Box::new(Intervals::new(
                    String::from("B"),
                    b.iter().map(interval).collect(),
                ))],
                &chrom_order,
                max_distance,
                n_closest,
                false,
            )
            .unwrap();
            let actual: Vec<_> = iter
                .next()
                .unwrap()
                .unwrap()
                .overlapping
                .iter()
                .map(|o| {
                    let p = o.interval.try_lock().unwrap();
                    (p.start(), p.stop())
                })
                .collect();
            assert_eq!(actual, expected, "{name}");
        }
    }

    #[test]
    fn test_closest_queue_stays_small() {
        let chrom_order = parse_genome("chr1\nchr2\n".as_bytes()).unwrap();
        let interval = |chrom: &str, start, stop| Interval {
            chrom: String::from(chrom),
            start,
            stop,
            ..Default::default()
        };
        // One long interval stays live, so ended intervals are always behind it.
        let mut b = vec![interval("chr1", 0, 1_000_000)];
        b.extend((1..2_000).map(|i| interval("chr1", i * 10, i * 10 + 5)));
        b.extend((1..2_000).map(|i| interval("chr2", i * 10, i * 10 + 5)));
        // The last query has nothing after it on chr1; chr2 must not be buffered.
        let a = (1..2_100)
            .map(|i| interval("chr1", i * 10, i * 10 + 5))
            .collect();
        let mut iter = IntersectionIterator::new(
            Box::new(Intervals::new(String::from("A"), a)),
            vec![Box::new(Intervals::new(String::from("B"), b))],
            &chrom_order,
            0,
            3,
            false,
        )
        .unwrap();
        while let Some(result) = iter.next() {
            assert_eq!(result.unwrap().overlapping.len(), 3);
            assert!(iter.behind.len() <= 3);
            assert!(iter.dequeue.len() <= 5, "{}", iter.dequeue.len());
        }
    }

    #[test]
    fn test_cached_coordinates_preserve_shared_previous_record_order_check() {
        let chrom_order = parse_genome("chr1\n".as_bytes()).unwrap();
        let queries = [10, 30]
            .into_iter()
            .map(|start| Interval {
                chrom: String::from("chr1"),
                start,
                stop: start + 10,
                ..Default::default()
            })
            .collect();
        let mut iter = IntersectionIterator::new(
            Box::new(Intervals::new(String::from("A"), queries)),
            vec![],
            &chrom_order,
            0,
            0,
            false,
        )
        .unwrap();
        let first = iter.next().unwrap().unwrap();
        {
            let mut previous = first.base_interval.try_lock().unwrap();
            previous.set_start(40);
            previous.set_stop(50);
        }
        // The cache is local to one step, not a stale replacement for the
        // externally shared previous record used in input-order validation.
        let error = iter.next().unwrap().unwrap_err();
        assert!(error.to_string().contains("out of order"));
    }

    #[test]
    fn test_queue_respects_max_distance_window_during_iteration() {
        let genome_str = "chr1\n";
        let chrom_order = parse_genome(genome_str.as_bytes()).unwrap();
        let max_distance = 25i64;

        let mut base_vec = Vec::new();
        let mut db_vec = Vec::new();
        for i in 0..150u64 {
            let base_start = i * 50 + 1000;
            base_vec.push(Interval {
                chrom: String::from("chr1"),
                start: base_start,
                stop: base_start + 10,
                ..Default::default()
            });
            db_vec.push(Interval {
                chrom: String::from("chr1"),
                start: base_start.saturating_sub(20),
                stop: base_start.saturating_sub(10),
                ..Default::default()
            });
            db_vec.push(Interval {
                chrom: String::from("chr1"),
                start: base_start.saturating_sub(80),
                stop: base_start.saturating_sub(70),
                ..Default::default()
            });
        }
        db_vec.sort_by_key(|iv| iv.start);

        let base_ivs = Intervals::new(String::from("base"), base_vec);
        let db_ivs = Intervals::new(String::from("db"), db_vec);

        let mut iter = IntersectionIterator::new(
            Box::new(base_ivs),
            vec![Box::new(db_ivs)],
            &chrom_order,
            max_distance,
            0,
            false,
        )
        .expect("error getting iterator");

        while let Some(res) = iter.next() {
            let intersections = res.expect("intersection error");
            let base = intersections.base_interval.try_lock().unwrap();
            let base_start = base.start();

            for q in iter.behind.iter().chain(iter.dequeue.iter()) {
                let iv = q.intersection.interval.try_lock().unwrap();
                if iv.stop() <= base_start {
                    let dist = base_start - iv.stop();
                    assert!(
                        dist <= max_distance as u64,
                        "queue retained entry beyond max_distance: dist={}, max_distance={}, base_start={}, interval={:?}",
                        dist,
                        max_distance,
                        base_start,
                        &*iv
                    );
                }
            }
        }
    }

    #[cfg(test)]
    mod calculate_skip_position_tests {
        use super::*;
        use crate::chrom_ordering::Chromosome;
        use crate::interval::Interval;
        use crate::position::Position;
        use hashbrown::HashMap;
        use linear_map::LinearMap;
        use std::collections::BinaryHeap;
        use std::collections::VecDeque;

        /// Create a mock IntersectionIterator for testing calculate_skip_position
        fn create_mock_intersector(
            max_distance: i64,
            n_closest: i64,
        ) -> IntersectionIterator<'static> {
            let mut chromosome_order = HashMap::new();
            chromosome_order.insert(
                "chr1".to_string(),
                Chromosome {
                    index: 0,
                    length: Some(250_000_000),
                },
            );
            chromosome_order.insert(
                "chr2".to_string(),
                Chromosome {
                    index: 1,
                    length: Some(200_000_000),
                },
            );
            chromosome_order.insert(
                "chr3".to_string(),
                Chromosome {
                    index: 2,
                    length: Some(180_000_000),
                },
            );

            // We need to leak this HashMap to get a 'static reference for testing
            let static_chromosome_order: &'static HashMap<String, Chromosome> =
                Box::leak(Box::new(chromosome_order));

            IntersectionIterator {
                base_iterator: Box::new(DummyIterator),
                other_iterators: vec![],
                min_heap: BinaryHeap::new(),
                chromosome_order: static_chromosome_order,
                dequeue: VecDeque::new(),
                behind: VecDeque::new(),
                max_base_stop: (0, 0),
                previous_interval: None,
                called: vec![],
                parked_chroms: vec![],
                min_parked_chrom: usize::MAX,
                heap_initialized: false,
                max_distance,
                n_closest,
                can_skip_ahead: true,
            }
        }

        /// Create a test Position from simple parameters
        fn create_position(chrom: &str, start: u64, stop: u64) -> Position {
            Position::Interval(Interval {
                chrom: chrom.to_string(),
                start,
                stop,
                fields: LinearMap::new(),
            })
        }

        // Dummy iterator for testing
        struct DummyIterator;
        impl PositionedIterator for DummyIterator {
            fn next_position(&mut self, _query: Option<&Position>) -> Option<io::Result<Position>> {
                None
            }
            fn name(&self) -> String {
                "dummy".to_string()
            }
        }

        #[test]
        fn test_calculate_skip_position_different_chromosomes() {
            let intersector = create_mock_intersector(0, 0);

            // Current position on chr1, next position on chr2
            let current_pos = create_position("chr1", 1000, 2000);
            let next_pos = create_position("chr2", 5000, 6000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_some());
            let skip_pos = skip_pos.unwrap();
            assert_eq!(skip_pos.chrom(), "chr2");
            assert_eq!(skip_pos.start(), 5000);
            assert_eq!(skip_pos.stop(), usize::MAX as u64);
        }

        #[test]
        fn test_calculate_skip_position_different_chromosomes_reverse_order() {
            let intersector = create_mock_intersector(0, 0);

            // Current position on chr2, next position on chr1 (reverse order - should not skip)
            let current_pos = create_position("chr2", 1000, 2000);
            let next_pos = create_position("chr1", 5000, 6000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_none());
        }

        #[test]
        fn test_calculate_skip_position_same_chromosome_with_max_distance_skip() {
            let intersector = create_mock_intersector(1000, 0); // max_distance = 1000

            // Current position ends at 2000, next position starts at 5000
            // Distance = 5000 - 2000 = 3000, which is > max_distance (1000)
            let current_pos = create_position("chr1", 1000, 2000);
            let next_pos = create_position("chr1", 5000, 6000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_some());
            let skip_pos = skip_pos.unwrap();
            assert_eq!(skip_pos.chrom(), "chr1");
            // Should skip to next_pos.start - max_distance - 100 = 5000 - 1000 - 100 = 3900
            assert_eq!(skip_pos.start(), 3900);
            assert_eq!(skip_pos.stop(), u64::MAX);
        }

        #[test]
        fn test_calculate_skip_position_same_chromosome_with_max_distance_no_skip() {
            let intersector = create_mock_intersector(5000, 0); // max_distance = 5000

            // Current position ends at 2000, next position starts at 5000
            // Distance = 5000 - 2000 = 3000, which is <= max_distance (5000)
            let current_pos = create_position("chr1", 1000, 2000);
            let next_pos = create_position("chr1", 5000, 6000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_none());
        }

        #[test]
        fn test_calculate_skip_position_overlap_only_large_gap() {
            let intersector = create_mock_intersector(0, 0); // max_distance = 0, n_closest = 0

            // Current position ends at 2000, next position starts at 200000
            // Distance = 200000 - 2000 = 198000, which is > 100,000 threshold
            let current_pos = create_position("chr1", 1000, 2000);
            let next_pos = create_position("chr1", 200000, 210000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_some());
            let skip_pos = skip_pos.unwrap();
            assert_eq!(skip_pos.chrom(), "chr1");
            // Should skip to next_pos.start - 1 = 200000 - 1 = 199999
            assert_eq!(skip_pos.start(), 199999);
            assert_eq!(skip_pos.stop(), u64::MAX);
        }

        #[test]
        fn test_calculate_skip_position_overlap_only_small_gap() {
            let intersector = create_mock_intersector(0, 0); // max_distance = 0, n_closest = 0

            // Current position ends at 2000, next position starts at 50000
            // Distance = 50000 - 2000 = 48000, which is <= 100,000 threshold
            let current_pos = create_position("chr1", 1000, 2000);
            let next_pos = create_position("chr1", 50000, 60000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_none());
        }

        #[test]
        fn test_calculate_skip_position_n_closest_no_skip() {
            let intersector = create_mock_intersector(0, 5); // max_distance = 0, n_closest = 5

            // With n_closest > 0, should never skip regardless of distance
            let current_pos = create_position("chr1", 1000, 2000);
            let next_pos = create_position("chr1", 500000, 600000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_none());
        }

        #[test]
        fn test_calculate_skip_position_edge_case_adjacent_intervals() {
            let intersector = create_mock_intersector(0, 0);

            // Adjacent intervals - current ends at 2000, next starts at 2000
            // Distance = 2000 - 2000 = 0, should not skip
            let current_pos = create_position("chr1", 1000, 2000);
            let next_pos = create_position("chr1", 2000, 3000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_none());
        }

        #[test]
        fn test_calculate_skip_position_overlapping_intervals() {
            let intersector = create_mock_intersector(0, 0);

            // Overlapping intervals - next starts before current ends
            // This should result in distance = 0 (due to saturating_sub), so no skip
            let current_pos = create_position("chr1", 1000, 3000);
            let next_pos = create_position("chr1", 2000, 4000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_none());
        }

        #[test]
        fn test_calculate_skip_position_max_distance_with_safety_margin() {
            let intersector = create_mock_intersector(1000, 0);

            // Test the safety margin calculation
            let current_pos = create_position("chr1", 1000, 2000);
            let next_pos = create_position("chr1", 10000, 11000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            assert!(skip_pos.is_some());
            let skip_pos = skip_pos.unwrap();
            // Skip position should be: 10000 - 1000 - 100 = 8900
            assert_eq!(skip_pos.start(), 8900);
        }

        #[test]
        fn test_calculate_skip_position_invalid_chromosome() {
            let intersector = create_mock_intersector(0, 0);

            // Test with a chromosome not in the ordering
            let current_pos = create_position("chrX", 1000, 2000);
            let next_pos = create_position("chr1", 5000, 6000);

            let skip_pos = intersector.calculate_skip_position(&current_pos, &next_pos);

            // Should return None when chromosome is not found
            assert!(skip_pos.is_none());
        }
    }
}
