//! One reader for the two lexical forms of ACIS record fields.
//!
//! A binary (SAB) field carries a type tag. A text (SAT) field is a word whose
//! type follows from its place in the record: a logical is `forward` or
//! `reversed`, a range bound is `I` or `F` and a value, a position is three
//! numbers, and a subtype scope is delimited by `{` and `}`. The record
//! layouts are the same in both forms, so the layout code reads either one
//! through this cursor. The text spellings are listed in docs/sat-support.md.
use crate::{AcisValue, EntityRef, ParameterRange, Vec3};

/// Lexical form of the values of a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Form {
    Text,
    Binary,
}

pub(crate) const TRUE_TAG: u8 = 10;
pub(crate) const FALSE_TAG: u8 = 11;
pub(crate) const OPEN_TAG: u8 = 15;
pub(crate) const CLOSE_TAG: u8 = 16;
pub(crate) const POSITION_TAG: u8 = 19;
pub(crate) const VECTOR_TAG: u8 = 20;

pub(crate) fn tag(value: &AcisValue, expected: u8) -> bool {
    matches!(value, AcisValue::Bytes(bytes) if bytes == &[expected])
}

/// A bare word: a binary identifier or a text word. Counted strings are data.
pub(crate) fn word(value: Option<&AcisValue>) -> Option<&str> {
    match value {
        Some(AcisValue::String(text)) => Some(text),
        _ => None,
    }
}

/// The opening delimiter of a subtype scope in either form.
pub(crate) fn is_open(value: &AcisValue) -> bool {
    tag(value, OPEN_TAG) || matches!(value, AcisValue::String(text) if text == "{")
}

/// The closing delimiter of a subtype scope in either form.
pub(crate) fn is_close(value: &AcisValue) -> bool {
    tag(value, CLOSE_TAG) || matches!(value, AcisValue::String(text) if text == "}")
}

/// A logical in either form: the binary tags, or the two words of its slot.
pub(crate) fn logical(value: &AcisValue, off: &str, on: &str) -> Option<bool> {
    match value {
        AcisValue::Bytes(bytes) if bytes == &[FALSE_TAG] => Some(false),
        AcisValue::Bytes(bytes) if bytes == &[TRUE_TAG] => Some(true),
        AcisValue::String(text) if text == off => Some(false),
        AcisValue::String(text) if text == on => Some(true),
        _ => None,
    }
}

/// The record-level sense of a curve or surface: `true` is reversed.
pub(crate) fn sense(value: &AcisValue) -> Option<bool> {
    logical(value, "forward", "reversed")
}

fn finite(value: f64) -> Option<f64> {
    value.is_finite().then_some(value)
}

/// A number in either form. Text writes an integral double without a decimal
/// point, so an integer token is a number there; a binary field is typed.
pub(crate) fn number(value: &AcisValue, form: Form) -> Option<f64> {
    match value {
        AcisValue::Float(v) => finite(*v),
        AcisValue::Integer(v) if form == Form::Text => v.to_string().parse().ok().and_then(finite),
        _ => None,
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Cursor<'a> {
    pub(crate) values: &'a [AcisValue],
    pub(crate) pos: usize,
    pub(crate) form: Form,
}

impl<'a> Cursor<'a> {
    pub(crate) fn new(values: &'a [AcisValue], form: Form) -> Self {
        Self {
            values,
            pos: 0,
            form,
        }
    }

    pub(crate) fn take(&mut self) -> Result<&'a AcisValue, String> {
        let value = self.values.get(self.pos).ok_or("missing entity field")?;
        self.pos += 1;
        Ok(value)
    }

    pub(crate) fn peek(&self) -> Option<&'a AcisValue> {
        self.values.get(self.pos)
    }

    pub(crate) fn remaining(&self) -> usize {
        self.values.len().saturating_sub(self.pos)
    }

    pub(crate) fn reference(&mut self) -> Result<EntityRef, String> {
        match self.take()? {
            AcisValue::Reference(value) => Ok(*value),
            _ => Err("expected reference".into()),
        }
    }

    pub(crate) fn integer(&mut self) -> Result<i64, String> {
        match self.take()? {
            AcisValue::Integer(value) => value
                .to_string()
                .parse()
                .map_err(|_| "integer is outside the supported range".into()),
            _ => Err("expected integer".into()),
        }
    }

    pub(crate) fn number(&mut self) -> Result<f64, String> {
        let form = self.form;
        number(self.take()?, form).ok_or_else(|| match form {
            Form::Binary => "expected finite double".into(),
            Form::Text => "expected finite number".into(),
        })
    }

    /// A number, or `None` for a binary NaN: ACIS data before 500 saves no
    /// edge parameters, and a writer that converts it to the binary layout
    /// fills their slots with NaN. The caller computes them from the vertices.
    pub(crate) fn optional_number(&mut self) -> Result<Option<f64>, String> {
        if self.form == Form::Binary {
            if let Some(AcisValue::Float(value)) = self.peek() {
                if value.is_nan() {
                    self.pos += 1;
                    return Ok(None);
                }
            }
        }
        self.number().map(Some).map_err(|_| match self.form {
            Form::Binary => "expected finite double or NaN".into(),
            Form::Text => "expected finite number".into(),
        })
    }

    pub(crate) fn next_is_number(&self) -> bool {
        self.peek()
            .is_some_and(|value| number(value, self.form).is_some())
    }

    /// A position or vector: one tagged field in binary, three numbers in text.
    pub(crate) fn vector(&mut self) -> Result<Vec3, String> {
        match self.form {
            Form::Binary => match self.take()? {
                AcisValue::Bytes(bytes)
                    if bytes.len() == 25 && matches!(bytes[0], POSITION_TAG | VECTOR_TAG) =>
                {
                    let mut xyz = [0.0; 3];
                    for (value, chunk) in xyz.iter_mut().zip(bytes[1..].chunks_exact(8)) {
                        *value = f64::from_le_bytes(chunk.try_into().unwrap());
                    }
                    if xyz.iter().all(|value| value.is_finite()) {
                        Ok((xyz[0], xyz[1], xyz[2]).into())
                    } else {
                        Err("expected finite vector".into())
                    }
                }
                _ => Err("expected finite vector".into()),
            },
            Form::Text => Ok((self.number()?, self.number()?, self.number()?).into()),
        }
    }

    /// A logical with the two words of its text slot. `numeric` also admits
    /// the numbers 0 and 1, which the oldest text save formats write.
    pub(crate) fn logical(&mut self, off: &str, on: &str, numeric: bool) -> Result<bool, String> {
        let form = self.form;
        let value = self.take()?;
        match (form, value) {
            (Form::Binary, AcisValue::Bytes(bytes)) if bytes == &[FALSE_TAG] => Ok(false),
            (Form::Binary, AcisValue::Bytes(bytes)) if bytes == &[TRUE_TAG] => Ok(true),
            (Form::Binary, _) => Err("expected Boolean".into()),
            (Form::Text, AcisValue::String(text)) if text == off => Ok(false),
            (Form::Text, AcisValue::String(text)) if text == on => Ok(true),
            (Form::Text, AcisValue::CountedString(text)) if text.value == off => Ok(false),
            (Form::Text, AcisValue::CountedString(text)) if text.value == on => Ok(true),
            (Form::Text, AcisValue::Integer(number)) if numeric && *number == 0.into() => Ok(false),
            (Form::Text, AcisValue::Integer(number)) if numeric && *number == 1.into() => Ok(true),
            (Form::Text, _) => Err(format!("expected '{on}'/'{off}'")),
        }
    }

    /// One bound of a range: absent, or present with its value.
    pub(crate) fn bound(&mut self) -> Result<Option<f64>, String> {
        let present = match self.form {
            Form::Binary => self.logical("I", "F", false)?,
            Form::Text => match self.take()? {
                AcisValue::String(text) if text == "I" => false,
                AcisValue::String(text) if text == "F" => true,
                _ => return Err("expected interval marker 'I' or 'F'".into()),
            },
        };
        if present {
            self.number().map(Some)
        } else {
            Ok(None)
        }
    }

    pub(crate) fn range(&mut self) -> Result<ParameterRange, String> {
        Ok(ParameterRange {
            lower: self.bound()?,
            upper: self.bound()?,
        })
    }

    /// A string value. Text marks it with `@` from save format 700 on and
    /// writes a bare byte count and one word before that.
    pub(crate) fn text(&mut self) -> Result<String, String> {
        let form = self.form;
        match (form, self.take()?) {
            (Form::Binary, AcisValue::String(text)) => Ok(text.clone()),
            (Form::Binary, _) => Err("expected string".into()),
            (Form::Text, AcisValue::CountedString(text)) => Ok(text.value.clone()),
            (Form::Text, AcisValue::Integer(length)) => {
                if *length == 0.into() {
                    return Ok(String::new());
                }
                // A text word holds one character per input byte.
                match self.take()? {
                    AcisValue::String(text) if *length == text.chars().count().into() => {
                        Ok(text.clone())
                    }
                    AcisValue::String(_) => Err("string length mismatch".into()),
                    _ => Err("expected string value".into()),
                }
            }
            (Form::Text, _) => Err("expected string length".into()),
        }
    }

    pub(crate) fn finish(&self) -> Result<(), String> {
        match self.remaining() {
            0 => Ok(()),
            count => Err(format!("{count} unconsumed entity fields")),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use AcisValue::{Bytes as B, Float as F, Integer as I, String as S};

    fn vector_bytes(tag: u8, xyz: [f64; 3]) -> AcisValue {
        let mut bytes = vec![tag];
        for value in xyz {
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        B(bytes)
    }

    #[test]
    fn the_same_fields_are_read_from_both_forms() {
        let binary = [
            vector_bytes(POSITION_TAG, [1., 2., 3.]),
            B(vec![TRUE_TAG]),
            B(vec![TRUE_TAG]),
            F(0.5),
            B(vec![FALSE_TAG]),
            S("tangent".into()),
        ];
        let text = [
            I(1.into()),
            F(2.),
            I(3.into()),
            S("reversed".into()),
            S("F".into()),
            F(0.5),
            S("I".into()),
            AcisValue::CountedString(crate::CountedString {
                value: "tangent".into(),
                declared_length: 7,
            }),
        ];
        for (values, form) in [(&binary[..], Form::Binary), (&text[..], Form::Text)] {
            let mut cursor = Cursor::new(values, form);
            assert_eq!(cursor.vector().unwrap(), Vec3::from((1., 2., 3.)));
            assert!(cursor.logical("forward", "reversed", false).unwrap());
            assert_eq!(
                cursor.range().unwrap(),
                ParameterRange {
                    lower: Some(0.5),
                    upper: None
                }
            );
            assert_eq!(cursor.text().unwrap(), "tangent");
            cursor.finish().unwrap();
        }
    }

    #[test]
    fn a_form_never_accepts_the_spelling_of_the_other() {
        // A binary double is typed: an integer is not a number there.
        assert!(Cursor::new(&[I(1.into())], Form::Binary).number().is_err());
        assert_eq!(Cursor::new(&[I(1.into())], Form::Text).number(), Ok(1.));
        // Words are not binary logicals, and tags are not text logicals.
        let word = [S("reversed".into())];
        assert!(Cursor::new(&word, Form::Binary)
            .logical("forward", "reversed", false)
            .is_err());
        let tagged = [B(vec![TRUE_TAG])];
        assert!(Cursor::new(&tagged, Form::Text)
            .logical("forward", "reversed", false)
            .is_err());
        // The numbers 0 and 1 are logicals only where the layout says so.
        let one = [I(1.into())];
        assert!(Cursor::new(&one, Form::Text)
            .logical("forward", "reversed", false)
            .is_err());
        assert_eq!(
            Cursor::new(&one, Form::Text).logical("forward", "reversed", true),
            Ok(true)
        );
        let two = [I(2.into())];
        assert!(Cursor::new(&two, Form::Text)
            .logical("forward", "reversed", true)
            .is_err());
    }

    #[test]
    fn bare_counted_strings_check_their_length_and_nonfinite_numbers_fail() {
        let bare = [I(7.into()), S("unknown".into())];
        assert_eq!(Cursor::new(&bare, Form::Text).text().unwrap(), "unknown");
        let short = [I(6.into()), S("unknown".into())];
        assert!(Cursor::new(&short, Form::Text).text().is_err());
        let empty = [I(0.into())];
        assert_eq!(Cursor::new(&empty, Form::Text).text().unwrap(), "");
        for bad in [f64::NAN, f64::INFINITY] {
            assert!(Cursor::new(&[F(bad)], Form::Text).number().is_err());
            assert!(Cursor::new(&[F(bad)], Form::Binary).number().is_err());
            assert!(
                Cursor::new(&[vector_bytes(VECTOR_TAG, [0., bad, 0.])], Form::Binary)
                    .vector()
                    .is_err()
            );
        }
        assert!(Cursor::new(&[], Form::Text).take().is_err());
        assert!(Cursor::new(&[F(1.)], Form::Text).finish().is_err());
    }

    #[test]
    fn scope_delimiters_and_senses_are_recognised_in_both_forms() {
        assert!(is_open(&B(vec![OPEN_TAG])) && is_open(&S("{".into())));
        assert!(is_close(&B(vec![CLOSE_TAG])) && is_close(&S("}".into())));
        assert!(!is_open(&S("}".into())) && !is_close(&B(vec![OPEN_TAG])));
        assert_eq!(sense(&S("reversed".into())), Some(true));
        assert_eq!(sense(&B(vec![FALSE_TAG])), Some(false));
        assert_eq!(sense(&S("F".into())), None);
    }
}
