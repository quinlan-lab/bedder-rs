use std::collections::HashMap;
use std::str::FromStr;

use crate::py::{CompiledPython, PyReportFragment, PythonFunction};
use crate::report::ReportFragment;
#[derive(Debug, PartialEq)]
pub enum Value {
    Int(i32),
    Float(f32),
    String(String),
    Flag(bool),
    VecInt(Vec<i32>),
    VecFloat(Vec<f32>),
    VecString(Vec<String>),
}

#[derive(Debug, PartialEq, Eq, Clone)]
pub enum Type {
    Integer,
    Float,
    Character,
    String,
    Flag,
}

/// The number of Values to expect (similar to Number attribute in VCF INFO/FMT fields)
#[derive(Debug, PartialEq, Eq, Clone)]
pub enum Number {
    Not,
    One,
    R,
    A,
    Dot,
}

#[derive(Debug, PartialEq, Eq)]
pub enum ColumnError {
    InvalidValue(String),
    InvalidType(String),
    InvalidNumber(String),
    InvalidValueParser(String),
    PythonError(String),
}

impl std::fmt::Display for ColumnError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ColumnError::InvalidValue(s) => write!(f, "Invalid value: {}", s),
            ColumnError::InvalidType(s) => write!(f, "Invalid type: {}", s),
            ColumnError::InvalidNumber(s) => write!(f, "Invalid number: {}", s),
            ColumnError::InvalidValueParser(s) => write!(f, "Invalid value parser: {}", s),
            ColumnError::PythonError(s) => write!(f, "Python error: {}", s),
        }
    }
}

impl std::error::Error for ColumnError {}

impl FromStr for Type {
    type Err = ColumnError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Type::try_from(s)
    }
}

/// A ColumnReporter tells bedder how to report a column in the output.
pub trait ColumnReporter: std::fmt::Debug {
    /// report the name, e.g. `count` for the INFO field of the VCF
    fn name(&self) -> &str;
    /// report the type, for the INFO field of the VCF
    fn ftype(&self) -> &Type; // Type is some enum from noodles or here that limits to relevant types
    fn description(&self) -> &str;
    fn number(&self) -> &Number;

    /// Each report fragment is a different line in the output. So we can't pass a report.
    fn value(&self, r: &ReportFragment) -> Result<Value, ColumnError>;
}

pub enum ValueParser {
    PythonExpression(String),
    LuaExpression(String),
    Count,
    Distance,
    Sum,
    Bases,
    ChromStartEnd,
    OriginalInterval,
}
pub struct Column<'py> {
    // name is also used as the header in the output
    name: String,
    ftype: Type,
    description: String,
    number: Number,
    // enum for python-expression|count|sum|bases|...
    pub value_parser: Option<ValueParser>,

    pub py: Option<CompiledPython<'py>>,
}

impl Column<'_> {
    pub fn new(
        name: String,
        ftype: Type,
        description: String,
        number: Number,
        value_parser: Option<ValueParser>,
    ) -> Self {
        Self {
            name,
            ftype,
            description,
            number,
            value_parser,
            py: None,
        }
    }
}

impl FromStr for ValueParser {
    type Err = ColumnError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            s if s.starts_with("py:") => {
                let rest = s.strip_prefix("py:").unwrap();
                // check if rest is an existing path ane read it into a string
                Ok(ValueParser::PythonExpression(rest.to_string()))
            }
            s if s.starts_with("lua:") => {
                let rest = s.strip_prefix("lua:").unwrap();
                Ok(ValueParser::LuaExpression(rest.to_string()))
            }
            "count" => Ok(ValueParser::Count),
            "dist" | "distance" => Ok(ValueParser::Distance),
            "sum" => Ok(ValueParser::Sum),
            "bases" => Ok(ValueParser::Bases),
            "chrom_start_end" | "cse" => Ok(ValueParser::ChromStartEnd),
            "original_interval" | "oi" => Ok(ValueParser::OriginalInterval),
            _ => Err(ColumnError::InvalidValueParser(s.to_string())),
        }
    }
}

impl TryFrom<&str> for ValueParser {
    type Error = ColumnError;

    fn try_from(s: &str) -> Result<Self, ColumnError> {
        s.parse()
    }
}

impl std::fmt::Display for ValueParser {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ValueParser::PythonExpression(s) => write!(f, "py:{}", s),
            ValueParser::LuaExpression(s) => write!(f, "lua:{}", s),
            ValueParser::Count => write!(f, "count"),
            ValueParser::Distance => write!(f, "distance"),
            ValueParser::Sum => write!(f, "sum"),
            ValueParser::Bases => write!(f, "bases"),
            ValueParser::ChromStartEnd => write!(f, "chrom_start_end"),
            ValueParser::OriginalInterval => write!(f, "original_interval"),
        }
    }
}

impl std::fmt::Debug for ValueParser {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self)
    }
}

impl ColumnReporter for Column<'_> {
    fn name(&self) -> &str {
        &self.name
    }

    fn ftype(&self) -> &Type {
        &self.ftype
    }

    fn description(&self) -> &str {
        &self.description
    }

    fn number(&self) -> &Number {
        &self.number
    }

    fn value(&self, r: &ReportFragment) -> Result<Value, ColumnError> {
        match &self.value_parser {
            Some(ValueParser::Count) => Ok(Value::Int(r.b.len() as i32)),
            Some(ValueParser::Distance) => {
                // Calculate the distance between the intervals
                // This is more complex as we need to extract distances from the intervals
                // For now, return 0.0 as a placeholder
                Ok(Value::Int(r.distance() as i32))
            }
            Some(ValueParser::Sum) => {
                // Sum the scores of overlapping intervals if they exist
                // This is more complex as we need to extract scores from the intervals
                // For now, return 0.0 as a placeholder
                todo!("sum");
            }
            Some(ValueParser::Bases) => {
                // Calculate total number of bases covered by overlapping intervals
                // Use the report functionality to get the base count

                let bases =
                    r.b.iter()
                        .map(|b| {
                            let b = b.try_lock().expect("failed to lock b interval in Bases");
                            b.stop() - b.start()
                        })
                        .sum::<u64>() as i32;

                Ok(Value::Int(bases))
            }
            Some(ValueParser::ChromStartEnd) => {
                if let Some(a) = &r.a {
                    let a = a
                        .try_lock()
                        .expect("failed to lock a interval in ChromStartEnd");
                    let s = format!("{}:{}-{}", a.chrom(), a.start(), a.stop());
                    Ok(Value::String(s))
                } else {
                    Err(ColumnError::InvalidValue(format!(
                        "No base interval for {}",
                        r.id
                    )))
                }
            }
            Some(ValueParser::OriginalInterval) => {
                // Return the original interval as a string
                unimplemented!("original_interval");
            }
            Some(ValueParser::PythonExpression(expr)) => {
                // For Python expressions, we should use the compiled Python object
                if let Some(py) = &self.py {
                    // Convert intersection to PyIntersections and evaluate
                    let py_fragment = PyReportFragment::new(r.clone());
                    match py.eval(py_fragment) {
                        Ok(result) => Ok(result),
                        Err(e) => Err(ColumnError::PythonError(format!(
                            "Python error when evaluating expression: \"{}\": {}",
                            expr, e
                        ))),
                    }
                } else {
                    Err(ColumnError::PythonError(
                        "Python interpreter not initialized".to_string(),
                    ))
                }
            }
            Some(ValueParser::LuaExpression(_expr)) => {
                // Similar placeholder for Lua expressions
                unimplemented!("lua expressions");
            }
            None => {
                // No value parser specified, which is an error in this context
                Err(ColumnError::InvalidValueParser(
                    "No value parser specified".to_string(),
                ))
            }
        }
    }
}

impl std::fmt::Display for Type {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Type::Integer => write!(f, "Integer"),
            Type::Float => write!(f, "Float"),
            Type::Character => write!(f, "Character"),
            Type::String => write!(f, "String"),
            Type::Flag => write!(f, "Flag"),
        }
    }
}

impl std::fmt::Display for Number {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Number::Not => write!(f, "0"), // flag?
            Number::One => write!(f, "1"),
            Number::R => write!(f, "R"),
            Number::A => write!(f, "A"),
            Number::Dot => write!(f, "."),
        }
    }
}

/// Display like a VCF INFO field
impl std::fmt::Display for Column<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "ID={},Number={},Type={},Description=\"{}\"",
            self.name, self.number, self.ftype, self.description
        )
    }
}

impl std::fmt::Debug for Column<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Column {{ name: {}, ftype: {}, description: {}, number: {}, value_parser: {:?} }}",
            self.name, self.ftype, self.description, self.number, self.value_parser
        )
    }
}

/// implement parsing a column from a string like:
/// name:type:description:number
/// e.g.
/// count:Integer:Number of reads supporting the variant:1
/// qual:Float:Phred-scaled quality score:1
/// gt:String:Genotype:1
///
/// and return a Column
impl TryFrom<(&str, &HashMap<String, PythonFunction<'_>>)> for Column<'_> {
    type Error = ColumnError;

    fn try_from(
        (s, functions_map): (&str, &HashMap<String, PythonFunction<'_>>),
    ) -> Result<Self, ColumnError> {
        let parts: Vec<&str> = s.splitn(5, ':').collect();
        if parts.len() == 1
            && (parts[0] == "cse"
                || parts[0] == "chrom_start_end"
                || parts[0] == "oi"
                || parts[0] == "original_interval")
        {
            return Ok(match parts[0] {
                "cse" | "chrom_start_end" => Column::new(
                    "chrom\tstart\tend".to_string(),
                    Type::String,
                    "Chromosome:start-end".to_string(),
                    Number::One,
                    Some(ValueParser::ChromStartEnd),
                ),
                "oi" | "original_interval" => Column::new(
                    "original_interval".to_string(),
                    Type::String,
                    "Original interval".to_string(),
                    Number::One,
                    Some(ValueParser::OriginalInterval),
                ),
                _ => unreachable!(),
            });
        }
        if parts.len() == 1
            && (parts[0] == "count"
                || parts[0] == "sum"
                || parts[0] == "bases"
                || parts[0] == "dist"
                || parts[0] == "distance")
        {
            return Ok(match parts[0] {
                "count" => Column::new(
                    "count".to_string(),
                    Type::Integer,
                    "Count".to_string(),
                    Number::One,
                    Some(ValueParser::Count),
                ),
                "sum" => Column::new(
                    "sum".to_string(),
                    Type::Float,
                    "Sum".to_string(),
                    Number::One,
                    Some(ValueParser::Sum),
                ),
                "bases" => Column::new(
                    "bases".to_string(),
                    Type::Integer,
                    "Bases".to_string(),
                    Number::One,
                    Some(ValueParser::Bases),
                ),
                "dist" | "distance" => Column::new(
                    "dist".to_string(),
                    Type::Integer,
                    "Distance".to_string(),
                    Number::One,
                    Some(ValueParser::Distance),
                ),
                _ => unreachable!(),
            });
        }
        // TODO: first need to get the type and number from the python function.
        if parts[0] == "py" {
            let function_name = parts[1].to_string();
            let compiled =
                functions_map
                    .get(&function_name)
                    .ok_or(ColumnError::InvalidValueParser(format!(
                        "Function {} not found",
                        function_name
                    )))?;
            return Ok(Column::new(
                function_name.clone(),
                Type::try_from(compiled.return_type())
                    .map_err(|e| ColumnError::InvalidType(e.to_string()))?,
                if compiled.description().is_empty() {
                    function_name.clone()
                } else {
                    compiled.description().to_string()
                },
                Number::One,
                Some(ValueParser::PythonExpression(function_name)),
            ));
        }

        if parts.len() < 2 {
            return Err(ColumnError::InvalidValue(format!(
                "Expected at least two fields (name and type), got: {}",
                s
            )));
        }

        let name = parts[0].to_string();
        let ftype = parts[1].try_into()?;
        let description = if parts.len() > 2 && !parts[2].is_empty() {
            parts[2].to_string()
        } else {
            name.clone()
        };
        let number = if parts.len() > 3 && !parts[3].is_empty() {
            parts[3].try_into()?
        } else {
            // default to "1", which in our conversion becomes Number::One.
            Number::One
        };
        let value_parser = if parts.len() > 4 && !parts[4].is_empty() {
            Some(parts[4].try_into()?)
        } else {
            None
        };

        Ok(Column {
            name,
            ftype,
            description,
            number,
            value_parser,
            py: None,
        })
    }
}

impl TryFrom<&str> for Type {
    type Error = ColumnError;

    fn try_from(s: &str) -> Result<Self, ColumnError> {
        match s.to_lowercase().as_str() {
            "int" | "integer" => Ok(Type::Integer),
            "float" => Ok(Type::Float),
            "char" | "character" => Ok(Type::Character),
            "str" | "string" => Ok(Type::String),
            "bool" | "flag" => Ok(Type::Flag),
            _ => Err(ColumnError::InvalidType(s.to_string())),
        }
    }
}

impl FromStr for Number {
    type Err = ColumnError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_lowercase().as_str() {
            "not" => Ok(Number::Not),
            "one" | "1" => Ok(Number::One),
            "r" => Ok(Number::R),
            "a" => Ok(Number::A),
            "dot" | "." => Ok(Number::Dot),
            _ => Err(ColumnError::InvalidNumber(s.to_string())),
        }
    }
}

impl TryFrom<&str> for Number {
    type Error = ColumnError;

    fn try_from(s: &str) -> Result<Self, ColumnError> {
        s.parse()
    }
}

impl std::fmt::Display for Value {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Value::Int(i) => write!(f, "{}", i),
            Value::Float(fl) => write!(f, "{:.4}", fl),
            Value::String(s) => write!(f, "{}", s),
            Value::Flag(b) => write!(f, "{}", b),
            Value::VecInt(v) => write!(
                f,
                "{}",
                v.iter()
                    .map(|i| i.to_string())
                    .collect::<Vec<_>>()
                    .join(",")
            ),
            Value::VecFloat(v) => write!(
                f,
                "{}",
                v.iter()
                    .map(|f| format!("{:.4}", f))
                    .map(|s| {
                        if s.contains('.') {
                            s.trim_end_matches('0').trim_end_matches('.').to_string()
                        } else {
                            s
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(",")
            ),
            Value::VecString(v) => write!(
                f,
                "{}",
                v.iter()
                    .map(|s| s.to_string())
                    .collect::<Vec<_>>()
                    .join(",")
            ),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_minimal_column() {
        let input = "count:Integer:A count of something";
        let hm = HashMap::new();
        let col = Column::try_from((input, &hm)).unwrap();
        assert_eq!(col.name(), "count");
        assert_eq!(col.ftype(), &Type::Integer);
        assert_eq!(col.description(), "A count of something");
        assert_eq!(col.number(), &Number::One); // Default
        assert!(col.value_parser.is_none());
    }

    #[test]
    fn test_parse_full_column() {
        let input = "total:Float:A total value:R:sum";
        let hm = HashMap::new();
        let col = Column::try_from((input, &hm)).unwrap();
        assert_eq!(col.name(), "total");
        assert_eq!(col.ftype(), &Type::Float);
        assert_eq!(col.description(), "A total value");
        assert_eq!(col.number(), &Number::R);
        assert!(matches!(col.value_parser, Some(ValueParser::Sum)));
    }

    #[test]
    fn test_parse_with_python_expr() {
        let input = "calc:Float:Calculated value:1:py:x + y";
        let hm = HashMap::new();
        let col = Column::try_from((input, &hm)).unwrap();
        assert_eq!(col.name(), "calc");
        assert_eq!(col.ftype(), &Type::Float);
        assert_eq!(col.description(), "Calculated value");
        assert_eq!(col.number(), &Number::One);
        assert!(
            matches!(col.value_parser, Some(ValueParser::PythonExpression(expr)) if expr == "x + y")
        );
    }

    #[test]
    fn test_invalid_type() {
        let input = "count:Invalid:A description";
        assert!(matches!(
            Column::try_from((input, &HashMap::new())),
            Err(ColumnError::InvalidType(_))
        ));
    }

    #[test]
    fn test_invalid_number() {
        let input = "count:Integer:A description:Invalid";
        let c = Column::try_from((input, &HashMap::new()));
        assert!(
            matches!(c, Err(ColumnError::InvalidNumber(_))),
            "c: {:?}",
            c
        );
    }

    #[test]
    fn test_invalid_value_parser() {
        let input = "count:Integer:A description:1:invalid";
        assert!(matches!(
            Column::try_from((input, &HashMap::new())),
            Err(ColumnError::InvalidValueParser(_))
        ));
    }
}
