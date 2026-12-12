//! Text (SAT, SMT) reader: header, record framing, tokens and typed records.
//!
//! The grammar is the ACIS save-file text form: one header line, and three
//! from save format 200 on; records that end with a standalone `#`; `$n`
//! references, `@n` counted strings and `{ }` subtype scopes. The layouts of
//! the records are those of the binary form and are read by the same code
//! ([`crate::schema`]); the save formats and their gates are in
//! [`crate::dialect`]. Sources are cited in docs/sat-support.md.
//!
//! Bytes outside ASCII are kept one to one (as Latin-1 characters), so every
//! offset and every counted length is a byte count of the input.
use crate::{dialect::Dialect, nurbs, schema, *};
use std::{error::Error, fmt};

/// Which stage refused the input. The stages are those of the Python API:
/// framing (`SatParseError`), the record graph (`SatGraphError`) and the
/// fields of a supported record (`EntityDecodeError`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SatErrorKind {
    Framing,
    Graph,
    Decode,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SatError {
    pub kind: SatErrorKind,
    pub message: String,
}
impl fmt::Display for SatError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}
impl Error for SatError {}
type Result<T> = std::result::Result<T, SatError>;
fn framing(message: impl Into<String>) -> SatError {
    SatError {
        kind: SatErrorKind::Framing,
        message: message.into(),
    }
}
fn graph(message: impl Into<String>) -> SatError {
    SatError {
        kind: SatErrorKind::Graph,
        message: message.into(),
    }
}
fn decode(message: impl Into<String>) -> SatError {
    SatError {
        kind: SatErrorKind::Decode,
        message: message.into(),
    }
}

#[derive(Debug, Clone)]
pub struct SatLimits {
    pub max_bytes: usize,
    pub max_records: usize,
    pub max_tokens: usize,
    pub max_string_bytes: usize,
    pub max_depth: usize,
}
impl Default for SatLimits {
    fn default() -> Self {
        Self {
            max_bytes: 256 * 1024 * 1024,
            max_records: 4_000_000,
            max_tokens: 64_000_000,
            max_string_bytes: 16 * 1024 * 1024,
            max_depth: 64,
        }
    }
}

/// The header of a text stream. Save formats below 200 store the first line
/// only, so every other field is absent there.
#[derive(Debug, Clone, PartialEq)]
pub struct SatHeader {
    pub save_version: i64,
    pub record_count: i64,
    pub entity_count: i64,
    pub flags: i64,
    pub product_id: Option<String>,
    pub modeler_version: Option<String>,
    pub creation_date: Option<String>,
    /// The stored length unit in millimetres. The value -1 means that the
    /// writer set no unit; see [`SatHeader::units_mm`].
    pub scale: Option<f64>,
    pub resabs: Option<f64>,
    pub resnor: Option<f64>,
    /// The string of the header extension line (`T @n text`), when present.
    pub extension: Option<String>,
    pub line_count: usize,
    /// Byte offset of the first record.
    pub data_offset: usize,
}

impl SatHeader {
    /// Millimetres per length unit, or `None` when the header stores no unit
    /// (formats below 200) or declares it unset (-1).
    pub fn units_mm(&self) -> Option<f64> {
        self.scale.filter(|scale| scale.is_finite() && *scale > 0.0)
    }
}

/// The records of a text stream without their fields decoded.
#[derive(Debug, Clone, PartialEq)]
pub struct SatFraming {
    pub header: SatHeader,
    pub records: Vec<SatRecord>,
    pub has_end_marker: bool,
    /// The history section; it is not decoded.
    pub history: Option<SourceSpan>,
    /// What the header and the framing say about the stream; see [`parse_sat`].
    pub diagnostics: Vec<AcisDiagnostic>,
}

#[derive(Debug, Clone)]
pub struct SatDocument {
    pub header: SatHeader,
    pub model: AcisModel,
    pub has_end_marker: bool,
    pub history: Option<SourceSpan>,
}

const BINARY_SIGNATURES: [&[u8]; 2] = [b"ACIS BinaryFile", b"ASM BinaryFile"];
const END_MARKERS: [&[u8]; 2] = [b"End-of-ACIS-data", b"End-of-ASM-data"];
const HISTORY_MARKERS: [&[u8]; 2] = [b"Begin-of-ACIS-History-Data", b"Begin-of-ASM-History-Data"];

fn is_space(byte: u8) -> bool {
    matches!(byte, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c)
}
fn latin1(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| *byte as char).collect()
}
fn ascii(bytes: &[u8]) -> Option<&str> {
    std::str::from_utf8(bytes)
        .ok()
        .filter(|text| text.is_ascii())
}
fn is_integer(word: &[u8]) -> bool {
    let digits = match word.first() {
        Some(b'+' | b'-') => &word[1..],
        _ => word,
    };
    !digits.is_empty() && digits.iter().all(u8::is_ascii_digit)
}
/// `[+-]? (digits [. digits*] | . digits+) ([eE] [+-]? digits+)?`
fn is_float(word: &[u8]) -> bool {
    let mut rest = match word.first() {
        Some(b'+' | b'-') => &word[1..],
        _ => word,
    };
    let whole = rest.iter().take_while(|b| b.is_ascii_digit()).count();
    rest = &rest[whole..];
    let mut fraction = 0;
    if rest.first() == Some(&b'.') {
        fraction = rest[1..].iter().take_while(|b| b.is_ascii_digit()).count();
        rest = &rest[1 + fraction..];
    }
    if whole == 0 && fraction == 0 {
        return false;
    }
    if let Some(b'e' | b'E') = rest.first() {
        let exponent = match rest.get(1) {
            Some(b'+' | b'-') => &rest[2..],
            _ => &rest[1..],
        };
        return !exponent.is_empty() && exponent.iter().all(u8::is_ascii_digit);
    }
    rest.is_empty()
}

fn starts_with_at(data: &[u8], position: usize, prefix: &[u8]) -> bool {
    data.get(position..)
        .is_some_and(|rest| rest.starts_with(prefix))
}

/// The four integers of the first line, and the offset after that line.
fn first_line(data: &[u8]) -> Result<([i64; 4], usize)> {
    let invalid = || framing("data does not start with a recognized SAT/SAB header");
    // Blank lines in front of the header are skipped.
    let start = data
        .iter()
        .position(|byte| !is_space(*byte))
        .unwrap_or(data.len());
    let end = data[start..]
        .iter()
        .position(|byte| *byte == b'\n')
        .map_or(data.len(), |offset| start + offset);
    let line = &data[start..end];
    let mut words = line
        .split(|byte| matches!(byte, b' ' | b'\t' | b'\r'))
        .filter(|word| !word.is_empty());
    let mut numbers = [0_i64; 4];
    for (index, number) in numbers.iter_mut().enumerate() {
        let word = words.next().ok_or_else(invalid)?;
        let text = ascii(word).ok_or_else(invalid)?;
        // The save format has no sign; the other three words may be negative.
        let digits = if index == 0 {
            text
        } else {
            text.strip_prefix('-').unwrap_or(text)
        };
        if digits.is_empty() || !digits.bytes().all(|byte| byte.is_ascii_digit()) {
            return Err(invalid());
        }
        *number = text.parse().map_err(|_| invalid())?;
    }
    Ok((numbers, (end + 1).min(data.len())))
}

struct HeaderReader<'a> {
    data: &'a [u8],
    position: usize,
}
impl<'a> HeaderReader<'a> {
    fn truncated() -> SatError {
        framing("three-line SAT header is truncated")
    }
    fn skip_space(&mut self) {
        while self.data.get(self.position).is_some_and(|b| is_space(*b)) {
            self.position += 1;
        }
    }
    /// A counted string; the `@` prefix of the record grammar is optional here.
    fn string(&mut self, limits: &SatLimits) -> Result<String> {
        self.skip_space();
        if self.data.get(self.position) == Some(&b'@') {
            self.position += 1;
        }
        let start = self.position;
        while self.data.get(self.position).is_some_and(u8::is_ascii_digit) {
            self.position += 1;
        }
        if start == self.position {
            return Err(if self.position >= self.data.len() {
                Self::truncated()
            } else {
                framing("expected a counted string length in SAT header")
            });
        }
        let length: usize = ascii(&self.data[start..self.position])
            .and_then(|text| text.parse().ok())
            .filter(|length| *length <= limits.max_string_bytes)
            .ok_or_else(|| framing("counted SAT header string exceeds its limit"))?;
        match self.data.get(self.position) {
            None => return Err(Self::truncated()),
            Some(byte) if !is_space(*byte) => {
                return Err(framing(
                    "missing separator before a counted SAT header string",
                ))
            }
            Some(_) => self.position += 1,
        }
        let end = self.position + length;
        let bytes = self
            .data
            .get(self.position..end)
            .ok_or_else(|| framing("counted SAT header string exceeds its input"))?;
        self.position = end;
        Ok(latin1(bytes))
    }
    fn word(&mut self) -> &'a [u8] {
        self.skip_space();
        let start = self.position;
        while self.data.get(self.position).is_some_and(|b| !is_space(*b)) {
            self.position += 1;
        }
        &self.data[start..self.position]
    }
    fn number(&mut self) -> Result<f64> {
        let word = self.word();
        if word.is_empty() {
            return Err(Self::truncated());
        }
        ascii(word)
            .filter(|_| is_float(word))
            .and_then(|text| text.parse::<f64>().ok())
            .filter(|value| value.is_finite())
            .ok_or_else(|| framing("invalid number in SAT tolerance header"))
    }
    /// Move past the end of the current line when only blanks remain on it.
    fn end_line(&mut self) -> bool {
        let mut probe = self.position;
        while matches!(self.data.get(probe), Some(b' ' | b'\t' | b'\r')) {
            probe += 1;
        }
        match self.data.get(probe) {
            None => {
                self.position = probe;
                true
            }
            Some(b'\n') => {
                self.position = probe + 1;
                true
            }
            Some(_) => false,
        }
    }
}

fn header_with_limits(data: &[u8], limits: &SatLimits) -> Result<SatHeader> {
    if BINARY_SIGNATURES.iter().any(|sig| data.starts_with(sig)) {
        return Err(framing("binary SAB data cannot be parsed as ASCII SAT"));
    }
    let ([save_version, record_count, entity_count, flags], position) = first_line(data)?;
    let mut header = SatHeader {
        save_version,
        record_count,
        entity_count,
        flags,
        product_id: None,
        modeler_version: None,
        creation_date: None,
        scale: None,
        resabs: None,
        resnor: None,
        extension: None,
        line_count: 1,
        data_offset: position,
    };
    if save_version < 200 {
        return Ok(header);
    }
    let mut reader = HeaderReader { data, position };
    header.product_id = Some(reader.string(limits)?);
    header.modeler_version = Some(reader.string(limits)?);
    header.creation_date = Some(reader.string(limits)?);
    header.scale = Some(reader.number()?);
    header.resabs = Some(reader.number()?);
    header.resnor = Some(reader.number()?);
    reader.end_line();
    // The header extension: `T @n text`, or `F` alone on its line. No record
    // name is a bare logical word.
    let mut probe = HeaderReader {
        data,
        position: reader.position,
    };
    match probe.word() {
        b"T" => {
            probe.skip_space();
            if data.get(probe.position) == Some(&b'@') {
                header.extension = Some(probe.string(limits)?);
                probe.end_line();
                reader.position = probe.position;
            }
        }
        // `F` alone on its line; an `F` in front of other words is not this line.
        b"F" if probe.end_line() => reader.position = probe.position,
        _ => {}
    }
    header.data_offset = reader.position;
    header.line_count = data[..reader.position]
        .iter()
        .filter(|byte| **byte == b'\n')
        .count()
        .max(1);
    // A header whose last line has no line end still counts that line.
    if reader.position == data.len() && data.last() != Some(&b'\n') {
        header.line_count += 1;
    }
    Ok(header)
}

/// Parse the header of a text stream.
pub fn parse_sat_header(data: &[u8]) -> Result<SatHeader> {
    header_with_limits(data, &SatLimits::default())
}

#[derive(Debug, Clone, Copy)]
enum Lexeme<'a> {
    Word(&'a [u8]),
    /// The bytes of a counted string.
    Counted(&'a [u8]),
    Open,
    Close,
}
#[derive(Debug, Clone, Copy)]
struct Token<'a> {
    offset: usize,
    /// One past the last byte of the token; a counted string ends with its
    /// bytes, whatever they are.
    end: usize,
    lexeme: Lexeme<'a>,
}

/// One framed record: its byte range including the terminator, and its tokens.
struct Framed<'t, 'a> {
    start: usize,
    end: usize,
    tokens: &'t [Token<'a>],
}

struct Scan {
    has_end_marker: bool,
    history: Option<(usize, usize)>,
    trailing: Option<(usize, usize)>,
}

enum Lexed<'a> {
    /// The end of the input.
    End,
    /// A `#` that stands alone.
    Terminator,
    Token(Token<'a>),
}

/// Read the next token. A `#` is a terminator only where it stands alone:
/// inside a word, in front of one or in a counted string it is data. Braces
/// delimit tokens without whitespace.
fn lex<'a>(data: &'a [u8], position: &mut usize, limits: &SatLimits) -> Result<Lexed<'a>> {
    while data.get(*position).is_some_and(|b| is_space(*b)) {
        *position += 1;
    }
    let offset = *position;
    let Some(&byte) = data.get(offset) else {
        return Ok(Lexed::End);
    };
    let lexeme = match byte {
        // A terminator stands alone; `#` in front of other characters starts
        // a word.
        b'#' if data.get(offset + 1).is_none_or(|b| is_space(*b)) => {
            *position += 1;
            return Ok(Lexed::Terminator);
        }
        b'{' => {
            *position += 1;
            Lexeme::Open
        }
        b'}' => {
            *position += 1;
            Lexeme::Close
        }
        b'@' => {
            let digits = offset + 1;
            let mut cursor = digits;
            while data.get(cursor).is_some_and(u8::is_ascii_digit) {
                cursor += 1;
            }
            if cursor == digits {
                return Err(framing(format!(
                    "missing counted string length at offset {offset}"
                )));
            }
            // An empty string that ends the input needs no separator.
            if cursor == data.len() && data[digits..cursor].iter().all(|b| *b == b'0') {
                *position = cursor;
                return Ok(Lexed::Token(Token {
                    offset,
                    end: cursor,
                    lexeme: Lexeme::Counted(&data[cursor..]),
                }));
            }
            if !data.get(cursor).is_some_and(|b| is_space(*b)) {
                return Err(framing(format!(
                    "missing counted string separator at offset {offset}"
                )));
            }
            let length: usize = ascii(&data[digits..cursor])
                .and_then(|text| text.parse().ok())
                .filter(|length| *length <= limits.max_string_bytes)
                .ok_or_else(|| {
                    framing(format!(
                        "counted string at offset {offset} exceeds its limit"
                    ))
                })?;
            let begin = cursor + 1;
            let bytes = data.get(begin..begin + length).ok_or_else(|| {
                framing(format!(
                    "counted string at offset {offset} exceeds SAT input"
                ))
            })?;
            *position = begin + length;
            Lexeme::Counted(bytes)
        }
        _ => {
            while data
                .get(*position)
                .is_some_and(|b| !is_space(*b) && !matches!(b, b'{' | b'}'))
            {
                *position += 1;
            }
            Lexeme::Word(&data[offset..*position])
        }
    };
    Ok(Lexed::Token(Token {
        offset,
        end: *position,
        lexeme,
    }))
}

/// Frame every record from `start` on and hand it to `visit`.
fn scan_records<'a>(
    data: &'a [u8],
    start: usize,
    limits: &SatLimits,
    mut visit: impl FnMut(Framed<'_, 'a>) -> Result<()>,
) -> Result<Scan> {
    let mut position = start;
    let mut tokens: Vec<Token<'a>> = Vec::new();
    let mut total_tokens = 0usize;
    let mut records = 0usize;
    let mut result = Scan {
        has_end_marker: false,
        history: None,
        trailing: None,
    };
    loop {
        while data.get(position).is_some_and(|b| is_space(*b)) {
            position += 1;
        }
        if position >= data.len() {
            return Ok(result);
        }
        if let Some(marker) = END_MARKERS
            .iter()
            .find(|marker| starts_with_at(data, position, marker))
        {
            result.has_end_marker = true;
            let mut rest = position + marker.len();
            while data.get(rest).is_some_and(|b| is_space(*b) || *b == 0) {
                rest += 1;
            }
            if rest < data.len() {
                result.trailing = Some((rest, data.len()));
            }
            return Ok(result);
        }
        if HISTORY_MARKERS
            .iter()
            .any(|marker| starts_with_at(data, position, marker))
        {
            result.history = Some((position, data.len()));
            return Ok(result);
        }
        let record_start = position;
        tokens.clear();
        let mut depth = 0usize;
        loop {
            let token = match lex(data, &mut position, limits)? {
                Lexed::End => {
                    return Err(framing(format!(
                        "unterminated SAT record at offset {record_start}"
                    )))
                }
                Lexed::Terminator => break,
                Lexed::Token(token) => token,
            };
            match token.lexeme {
                Lexeme::Open => {
                    depth += 1;
                    if depth > limits.max_depth {
                        return Err(framing(format!(
                            "subtype depth limit exceeded at offset {}",
                            token.offset
                        )));
                    }
                }
                Lexeme::Close => depth = depth.saturating_sub(1),
                _ => {}
            }
            total_tokens += 1;
            if total_tokens > limits.max_tokens {
                return Err(framing(format!(
                    "token limit exceeded at offset {}",
                    token.offset
                )));
            }
            tokens.push(token);
        }
        if tokens.is_empty() {
            return Err(framing(format!(
                "empty SAT record at offset {record_start}"
            )));
        }
        records += 1;
        if records > limits.max_records {
            return Err(framing(format!(
                "record limit exceeded at offset {record_start}"
            )));
        }
        visit(Framed {
            start: record_start,
            end: position,
            tokens: &tokens,
        })?;
    }
}

/// The sequence number (`-n`), the type name and the tokens after them.
fn identity<'t, 'a>(
    framed: &Framed<'t, 'a>,
) -> Result<(Option<BigInt>, &'a [u8], &'t [Token<'a>])> {
    let word = |token: &Token<'a>| match token.lexeme {
        Lexeme::Word(word) => Some(word),
        _ => None,
    };
    let first = word(&framed.tokens[0]);
    let sequence = first
        .filter(|word| word.first() == Some(&b'-') && is_integer(word))
        .and_then(|word| ascii(&word[1..]))
        .and_then(|text| text.parse::<BigInt>().ok());
    let rest = if sequence.is_some() {
        &framed.tokens[1..]
    } else {
        framed.tokens
    };
    let Some(name) = rest.first() else {
        return Err(framing(
            "SAT sequence number is not followed by an entity type",
        ));
    };
    let name = word(name)
        .filter(|word| word.first() != Some(&b'$') && !is_integer(word) && !is_float(word))
        .ok_or_else(|| {
            graph(format!(
                "record at offset {} has a non-string entity type",
                framed.start
            ))
        })?;
    Ok((sequence, name, &rest[1..]))
}

fn record_of(data: &[u8], framed: &Framed<'_, '_>) -> Result<SatRecord> {
    let (sequence_number, name, _) = identity(framed)?;
    // The text ends with the last token, so that a counted string which ends
    // the record keeps its separator and its trailing blanks.
    let end = framed.tokens.last().map_or(framed.start, |token| token.end);
    Ok(SatRecord {
        entity_type: latin1(name),
        text: latin1(&data[framed.start..end]),
        sequence_number,
        start_offset: framed.start,
        end_offset: framed.end,
    })
}

fn value(token: &Token<'_>) -> Result<AcisValue> {
    let word = match token.lexeme {
        Lexeme::Open => return Ok(AcisValue::String("{".into())),
        Lexeme::Close => return Ok(AcisValue::String("}".into())),
        Lexeme::Counted(bytes) => {
            return Ok(AcisValue::CountedString(CountedString {
                value: latin1(bytes),
                declared_length: bytes.len(),
            }))
        }
        Lexeme::Word(word) => word,
    };
    if word.first() == Some(&b'$') {
        let digits = &word[1..];
        let index = ascii(digits)
            .filter(|text| is_integer(digits) && !text.starts_with('+'))
            .and_then(|text| text.parse::<i64>().ok())
            .ok_or_else(|| {
                framing(format!(
                    "invalid SAT reference '{}' at offset {}",
                    latin1(word),
                    token.offset
                ))
            })?;
        if index < -1 {
            return Err(framing(format!(
                "invalid negative SAT reference '{}' at offset {}",
                latin1(word),
                token.offset
            )));
        }
        return Ok(AcisValue::Reference(EntityRef(index)));
    }
    if let Some(text) = ascii(word) {
        if is_integer(word) {
            let digits = text.strip_prefix('+').unwrap_or(text);
            if let Ok(integer) = digits.parse::<BigInt>() {
                return Ok(AcisValue::Integer(integer));
            }
        } else if is_float(word) {
            if let Ok(number) = text.parse::<f64>() {
                return Ok(AcisValue::Float(number));
            }
        }
    }
    Ok(AcisValue::String(latin1(word)))
}

/// Tokenize the text of one record (without its terminator) into values,
/// starting with the sequence number and the type name when present.
pub fn tokenize_record(text: &str) -> Result<Vec<AcisValue>> {
    // The text of a record is Latin-1: one character per input byte.
    let bytes = text
        .chars()
        .map(|c| u8::try_from(u32::from(c)).unwrap_or(b'?'))
        .collect::<Vec<u8>>();
    let limits = SatLimits::default();
    let mut values = Vec::new();
    let mut position = 0;
    loop {
        match lex(&bytes, &mut position, &limits)? {
            Lexed::End => return Ok(values),
            // Outside a stream nothing ends a record.
            Lexed::Terminator => values.push(AcisValue::String("#".into())),
            Lexed::Token(token) => values.push(value(&token)?),
        }
    }
}

/// What the header and the framing of a stream say about it: a save format
/// that was not read from a file before, an unset length unit, a history
/// section and data after the end marker.
fn framing_diagnostics(
    header: &SatHeader,
    scan: &Scan,
    source_id: &str,
) -> (Vec<AcisDiagnostic>, Option<SourceSpan>) {
    let mut diagnostics = Vec::new();
    let mut note = |code: &str, message: String, source: Option<SourceSpan>| {
        diagnostics.push(AcisDiagnostic {
            code: code.into(),
            message,
            entity_index: None,
            source,
        })
    };
    if let Ok(dialect) = Dialect::text(header.save_version) {
        if !dialect.verified {
            note("version.unverified", dialect.unverified_message(), None);
        }
    }
    if header.scale.is_some() && header.units_mm().is_none() {
        note(
            "units.unset",
            "The header declares no length unit; lengths are read as stored".into(),
            None,
        );
    }
    let span = |range: (usize, usize)| SourceSpan {
        source_id: source_id.into(),
        start_offset: range.0,
        end_offset: range.1,
    };
    let history = scan.history.map(span);
    if let Some(source) = &history {
        note(
            "sat.history_opaque",
            "History section is not decoded; only the preceding records are read".into(),
            Some(source.clone()),
        );
    }
    if let Some(range) = scan.trailing {
        note(
            "sat.trailing_data",
            "Data after the end marker is not decoded".into(),
            Some(span(range)),
        );
    }
    (diagnostics, history)
}

fn check_input(data: &[u8], source_id: &str, limits: &SatLimits) -> Result<()> {
    if data.len() > limits.max_bytes {
        return Err(framing("input exceeds byte limit"));
    }
    if source_id.is_empty() {
        return Err(framing("source domain must not be empty"));
    }
    Ok(())
}

/// Frame the records of a text stream without decoding their fields. Every
/// save format is framed; [`raw_entity`] and [`parse_sat`] refuse the ones
/// outside the bands of [`Dialect::text`].
pub fn frame_sat(data: &[u8], source_id: &str, limits: &SatLimits) -> Result<SatFraming> {
    check_input(data, source_id, limits)?;
    let header = header_with_limits(data, limits)?;
    let mut records = Vec::new();
    let scan = scan_records(data, header.data_offset, limits, |framed| {
        records.push(record_of(data, &framed)?);
        Ok(())
    })?;
    let (diagnostics, history) = framing_diagnostics(&header, &scan, source_id);
    Ok(SatFraming {
        header,
        records,
        has_end_marker: scan.has_end_marker,
        history,
        diagnostics,
    })
}

/// Build the raw entity of one framed record: its attribute reference, its
/// entity id from save format 700 on, and the values after them.
fn raw_from_values(
    index: usize,
    record: SatRecord,
    mut values: Vec<AcisValue>,
    dialect: &Dialect,
) -> Result<RawEntity> {
    if let Some(sequence) = &record.sequence_number {
        if *sequence != index.into() {
            return Err(graph(format!(
                "record {index} declares sequence {sequence}"
            )));
        }
    }
    // `values` starts after the sequence number and the type name.
    let mut fields = values.drain(..);
    let attributes = match fields.next() {
        None => {
            return Err(graph(format!(
                "record {index} is missing its attribute pointer"
            )))
        }
        Some(AcisValue::Reference(reference)) => reference,
        Some(_) => return Err(graph(format!("record {index} has no attribute reference"))),
    };
    let entity_id = if dialect.has_entity_id() {
        match fields.next() {
            Some(AcisValue::Integer(id)) => Some(id),
            _ => return Err(graph(format!("record {index} has no integer entity ID"))),
        }
    } else {
        None
    };
    let values = fields.collect();
    Ok(RawEntity {
        index,
        type_name: record.entity_type.clone(),
        attributes,
        entity_id,
        values,
        record: Some(record),
        source: None,
        raw_data: None,
    })
}

/// Build the raw entity of the record at `index` from its framed text.
pub fn raw_entity(record: &SatRecord, index: usize, save_version: i64) -> Result<RawEntity> {
    let dialect = Dialect::text(save_version).map_err(|error| framing(error.to_string()))?;
    let mut values = tokenize_record(&record.text)?;
    let mut skip = usize::from(record.sequence_number.is_some());
    if record.sequence_number.is_some() && !matches!(values.first(), Some(AcisValue::Integer(_))) {
        return Err(graph(format!("record {index} has no sequence token")));
    }
    match values.get(skip) {
        Some(AcisValue::String(name)) if *name == record.entity_type => skip += 1,
        Some(AcisValue::String(name)) => {
            return Err(graph(format!(
                "record {index} type mismatch: '{name}' != '{}'",
                record.entity_type
            )))
        }
        Some(_) => {
            return Err(graph(format!(
                "record {index} has a non-string entity type"
            )))
        }
        None => {
            return Err(graph(format!(
                "record {index} is missing its attribute pointer"
            )))
        }
    }
    values.drain(..skip);
    raw_from_values(index, record.clone(), values, &dialect)
}

/// Decode the fields of one raw text record of a supported type.
///
/// Records of other types, and spline records outside the explicit profile
/// of [`nurbs::decode_sat_exactsur`], are returned raw.
pub fn decode_entity(raw: RawEntity, save_version: i64) -> Result<Entity> {
    let dialect = Dialect::text(save_version).map_err(|error| framing(error.to_string()))?;
    typed(raw, &dialect)
}

fn typed(raw: RawEntity, dialect: &Dialect) -> Result<Entity> {
    match schema::decode(&raw, dialect) {
        Ok(Some(entity)) => Ok(entity),
        Ok(None) if raw.type_name == "spline-surface" => {
            match nurbs::decode_sat_exactsur(&raw, dialect.save_version) {
                Ok(Some(surface)) => Ok(Entity::BSplineSurface(surface)),
                Ok(None) => Ok(Entity::Raw(raw)),
                Err(error) => Err(decode(format!("record {}: {error}", raw.index))),
            }
        }
        Ok(None) => Ok(Entity::Raw(raw)),
        Err(error) => Err(decode(format!(
            "record {} ({}) token {}: {}",
            raw.index,
            raw.type_name,
            error.position + 1,
            error.message
        ))),
    }
}

/// Read a text stream into the shared model.
///
/// The save format must lie in a band of [`Dialect::text`]; a format that was
/// not read from a file before adds a `version.unverified` diagnostic. A
/// supported record whose fields do not match its save format is an error.
/// A history section and data after the end marker are not decoded.
pub fn parse_sat(data: &[u8], source_id: &str, limits: &SatLimits) -> Result<SatDocument> {
    check_input(data, source_id, limits)?;
    let header = header_with_limits(data, limits)?;
    let dialect = Dialect::text(header.save_version).map_err(|error| framing(error.to_string()))?;
    let mut entities: Vec<Entity> = Vec::new();
    let scan = scan_records(data, header.data_offset, limits, |framed| {
        let index = entities.len();
        let record = record_of(data, &framed)?;
        let (_, _, fields) = identity(&framed)?;
        let values = fields.iter().map(value).collect::<Result<Vec<_>>>()?;
        let raw = raw_from_values(index, record, values, &dialect)?;
        entities.push(typed(raw, &dialect)?);
        Ok(())
    })?;
    let (diagnostics, history) = framing_diagnostics(&header, &scan, source_id);
    let metadata = AcisMetadata {
        units_mm: header.units_mm(),
        resabs: header.resabs,
        resnor: header.resnor,
        container: Some(AcisContainer::Sat),
        save_version: Some(header.save_version.into()),
        product_id: header.product_id.clone(),
        modeler_version: header.modeler_version.clone(),
        creation_date: header.creation_date.clone(),
        dialect: None,
    };
    let count = entities.len();
    let model = AcisModel::new(metadata, entities, diagnostics).map_err(|error| match error {
        ModelError::InvalidReference { index, .. } => graph(format!(
            "SAT reference ${index} is outside 0..{}",
            count as i64 - 1
        )),
        other => graph(other.to_string()),
    })?;
    Ok(SatDocument {
        header,
        model,
        has_end_marker: scan.has_end_marker,
        history,
    })
}

#[cfg(test)]
#[path = "sat_tests.rs"]
mod tests;
