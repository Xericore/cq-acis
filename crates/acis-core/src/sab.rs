//! Bounded SAB/ASM active-record decoder. No SAT serialization is involved.
//! Tag grammar: ezdxf (MIT) and cadmpeg format notes (CC-BY-4.0), cited in
//! docs/sab-support.md. History remains an explicit opaque source attachment.
//! The record layouts are shared with the text reader ([`crate::schema`]) and
//! the admitted save formats are those of [`crate::dialect`].
use crate::{dialect::Dialect, schema, *};
use std::{error::Error, fmt};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SabError {
    pub offset: usize,
    pub message: String,
}
impl fmt::Display for SabError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "SAB byte {}: {}", self.offset, self.message)
    }
}
impl Error for SabError {}
type Result<T> = std::result::Result<T, SabError>;
fn error(offset: usize, message: impl Into<String>) -> SabError {
    SabError {
        offset,
        message: message.into(),
    }
}

#[derive(Debug, Clone)]
pub struct SabLimits {
    pub max_bytes: usize,
    pub max_records: usize,
    pub max_tokens: usize,
    pub max_string_bytes: usize,
    pub max_depth: usize,
}
impl Default for SabLimits {
    fn default() -> Self {
        Self {
            max_bytes: 64 * 1024 * 1024,
            max_records: 500_000,
            max_tokens: 4_000_000,
            max_string_bytes: 4 * 1024 * 1024,
            max_depth: 64,
        }
    }
}
#[derive(Debug, Clone, PartialEq)]
pub struct SabHeader {
    pub container: AcisContainer,
    pub integer_width: u8,
    pub save_version: u32,
    pub record_count: u64,
    pub entity_count: u64,
    pub flags: u64,
    pub product_id: String,
    pub modeler_version: String,
    pub creation_date: String,
    pub scale: f64,
    pub resabs: f64,
    pub resnor: f64,
    pub data_offset: usize,
}
#[derive(Debug, Clone)]
pub struct SabDocument {
    pub header: SabHeader,
    pub model: AcisModel,
    pub history: Option<SourceSpan>,
}

#[derive(Debug, Clone)]
enum Value {
    Int(i64),
    Float(f64),
    Ref(EntityRef),
    Text(String),
    /// A field that the model keeps as its bytes: a logical, a position or
    /// vector, a scope delimiter, and a string that is not UTF-8. The record
    /// layouts read these bytes ([`crate::values::Cursor`]).
    Opaque,
}
#[derive(Debug, Clone)]
struct Token {
    value: Value,
    start: usize,
    end: usize,
}
struct Cursor<'a> {
    data: &'a [u8],
    pos: usize,
    width: usize,
    limits: &'a SabLimits,
    tokens: usize,
    /// String values whose bytes are not UTF-8 (kept as their token bytes).
    undecoded_strings: usize,
}
impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self
            .pos
            .checked_add(n)
            .ok_or_else(|| error(self.pos, "length overflow"))?;
        let data = self
            .data
            .get(self.pos..end)
            .ok_or_else(|| error(self.pos, "truncated payload"))?;
        self.pos = end;
        Ok(data)
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn word(&mut self) -> Result<i64> {
        if self.width == 8 {
            Ok(i64::from_le_bytes(self.take(8)?.try_into().unwrap()))
        } else {
            Ok(self.u32()? as i32 as i64)
        }
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    /// A record or subtype identifier. These are always UTF-8.
    fn text(&mut self, length: usize) -> Result<String> {
        let start = self.pos;
        self.string_value(length)?
            .ok_or_else(|| error(start, "invalid UTF-8"))
    }
    /// A string value. The writer stores it in the code page of the machine
    /// that saved the file, so the bytes need not be UTF-8. `None` leaves the
    /// decision to the caller; no encoding is guessed here.
    fn string_value(&mut self, length: usize) -> Result<Option<String>> {
        if length > self.limits.max_string_bytes {
            return Err(error(self.pos, "string exceeds limit"));
        }
        Ok(std::str::from_utf8(self.take(length)?)
            .ok()
            .map(str::to_owned))
    }
    fn name(&mut self) -> Result<String> {
        let mut names = Vec::new();
        loop {
            let tag = self.u8()?;
            if tag != 13 && tag != 14 {
                return Err(error(self.pos - 1, "expected record identifier"));
            }
            let len = self.u8()? as usize;
            names.push(self.text(len)?);
            if names.len() > 32 {
                return Err(error(self.pos, "identifier lineage exceeds limit"));
            }
            if tag == 13 {
                return Ok(names.join("-"));
            }
        }
    }
    fn token(&mut self) -> Result<(u8, Token)> {
        self.tokens += 1;
        if self.tokens > self.limits.max_tokens {
            return Err(error(self.pos, "token limit exceeded"));
        }
        let start = self.pos;
        let tag = self.u8()?;
        let value = match tag {
            2 => Value::Int(self.u8()? as i64),
            3 => Value::Int(i16::from_le_bytes(self.take(2)?.try_into().unwrap()) as i64),
            4 | 21 => Value::Int(self.word()?),
            5 => Value::Float(f32::from_le_bytes(self.take(4)?.try_into().unwrap()) as f64),
            6 => Value::Float(self.f64()?),
            7 | 8 | 9 | 18 => {
                let len = match tag {
                    7 => self.u8()? as i64,
                    8 => u16::from_le_bytes(self.take(2)?.try_into().unwrap()) as i64,
                    _ => self.word()?,
                };
                let len =
                    usize::try_from(len).map_err(|_| error(start, "negative string length"))?;
                match self.string_value(len)? {
                    Some(text) => Value::Text(text),
                    None => {
                        // Kept as the token's bytes: lossless, and never
                        // mistaken for one of the format's own keywords.
                        self.undecoded_strings += 1;
                        Value::Opaque
                    }
                }
            }
            10 | 11 => Value::Opaque,
            12 => Value::Ref(EntityRef(self.word()?)),
            13 | 14 => {
                let len = self.u8()? as usize;
                Value::Text(self.text(len)?)
            }
            15..=17 => Value::Opaque,
            19 | 20 => {
                self.take(24)?;
                Value::Opaque
            }
            22 => {
                self.take(16)?;
                Value::Opaque
            }
            23 => {
                self.take(8)?;
                Value::Opaque
            }
            _ => return Err(error(start, format!("unknown tag 0x{tag:02x}"))),
        };
        Ok((
            tag,
            Token {
                value,
                start,
                end: self.pos,
            },
        ))
    }
    /// A header string. A writer stores it in the code page of its machine;
    /// bytes that are not UTF-8 are kept one to one (as Latin-1 characters)
    /// and counted with the other undecoded strings.
    fn header_string(&mut self) -> Result<String> {
        let (tag, t) = self.token()?;
        match (tag, t.value) {
            (7, Value::Text(s)) => Ok(s),
            (7, Value::Opaque) => Ok(self.data[t.start + 2..t.end]
                .iter()
                .map(|byte| *byte as char)
                .collect()),
            _ => Err(error(t.start, "expected header string tag 7")),
        }
    }
    fn header_float(&mut self) -> Result<f64> {
        let (tag, t) = self.token()?;
        match (tag, t.value) {
            (6, Value::Float(v)) if v.is_finite() => Ok(v),
            _ => Err(error(t.start, "expected finite header double")),
        }
    }
}

/// ASM save versions that were read from files. [`parse_sab`] also admits the
/// other numbers of the band (see [`Dialect::binary`]) and marks the model
/// with a `version.unverified` diagnostic.
pub const ASM_SAVE_VERSIONS: [i64; 12] = [
    22000, 22200, 22300, 22400, 22500, 22600, 22700, 22800, 22900, 23000, 23100, 23200,
];

/// Save versions of the `ACIS BinaryFile` container that were read from
/// files. AutoCAD stores 20800 in drawings of the 2004 format, 21200 in the
/// 2007 format, 21500 in the 2010 format and 21800 in the 2013 format; 400
/// and 700 are the formats of ACIS 4.0 and 7.0.
pub const SAB_SAVE_VERSIONS: [i64; 6] = [400, 700, 20800, 21200, 21500, 21800];

/// Read the save formats of [`Dialect::binary`]; individual entity schemas
/// must also consume their complete field sequence. Unknown entities remain
/// raw.
pub fn parse_sab(data: &[u8], source_id: &str, limits: &SabLimits) -> Result<SabDocument> {
    if data.len() > limits.max_bytes {
        return Err(error(0, "input exceeds byte limit"));
    }
    if source_id.is_empty() {
        return Err(error(0, "source domain must not be empty"));
    }
    let (container, width) = if data.starts_with(b"ACIS BinaryFile") {
        (AcisContainer::Sab, 4)
    } else if data.starts_with(b"ASM BinaryFile4") {
        (AcisContainer::AsmSab, 4)
    } else if data.starts_with(b"ASM BinaryFile8") {
        (AcisContainer::AsmSab, 8)
    } else {
        return Err(error(0, "unrecognized binary signature"));
    };
    let mut c = Cursor {
        data,
        pos: 15,
        width,
        limits,
        tokens: 0,
        undecoded_strings: 0,
    };
    let version = c.word()?;
    let dialect = Dialect::binary(container, version).map_err(|e| error(15, e.to_string()))?;
    let record_count = c.word()?;
    let entity_count = c.word()?;
    let flags = c.word()?;
    if record_count < 0 || entity_count < 0 || !(0..=255).contains(&flags) {
        return Err(error(15, "invalid header counts/flags"));
    }
    let product_id = c.header_string()?;
    let modeler_version = c.header_string()?;
    let creation_date = c.header_string()?;
    let scale = c.header_float()?;
    let resabs = c.header_float()?;
    let resnor = c.header_float()?;
    let header = SabHeader {
        container,
        integer_width: width as u8,
        save_version: version as u32,
        record_count: record_count as u64,
        entity_count: entity_count as u64,
        flags: flags as u64,
        product_id,
        modeler_version,
        creation_date,
        scale,
        resabs,
        resnor,
        data_offset: c.pos,
    };
    let mut entities: Vec<Entity> = Vec::new();
    let mut diagnostics = Vec::new();
    if !dialect.verified {
        diagnostics.push(AcisDiagnostic {
            code: "version.unverified".into(),
            message: dialect.unverified_message(),
            entity_index: None,
            source: None,
        });
    }
    // A unit of -1 means that the writer set none.
    let units_mm = (header.scale > 0.0).then_some(header.scale);
    if units_mm.is_none() {
        diagnostics.push(AcisDiagnostic {
            code: "units.unset".into(),
            message: "The header declares no length unit; lengths are read as stored".into(),
            entity_index: None,
            source: None,
        });
    }
    let mut history = None;
    let mut ended = false;
    let mut opaque_count = 0;
    while c.pos < data.len() {
        let start = c.pos;
        let name = c.name()?;
        if name == "End-of-ASM-data" || name == "End-of-ACIS-data" {
            if c.data.get(c.pos) == Some(&17) {
                c.pos += 1;
            }
            if c.pos != data.len() {
                return Err(error(c.pos, "data after end marker"));
            }
            ended = true;
            break;
        }
        if entities.len() >= limits.max_records {
            return Err(error(start, "record limit exceeded"));
        }
        if name == "delta_state"
            || name == "Begin-of-ASM-History-Data"
            || name == "Begin-of-ACIS-History-Data"
        {
            if flags & 1 == 0 {
                return Err(error(start, "history without header flag"));
            }
            let source = SourceSpan {
                source_id: source_id.into(),
                start_offset: start,
                end_offset: data.len(),
            };
            let mut raw = RawEntity::new(entities.len(), "__opaque_sab_history__");
            raw.source = Some(source.clone());
            raw.raw_data = Some(data[start..].to_vec());
            diagnostics.push(AcisDiagnostic {
                code: "sab.history_opaque".into(),
                message:
                    "History suffix retained; only the preceding solved record table is decoded"
                        .into(),
                entity_index: Some(raw.index),
                source: Some(source.clone()),
            });
            for entity in &entities {
                for reference in entity.references() {
                    resolve_index(reference, entities.len())
                        .map_err(|e| error(start, e.to_string()))?;
                }
            }
            entities.push(Entity::Raw(raw));
            history = Some(source);
            ended = true;
            break;
        }
        let mut tokens = Vec::new();
        let mut depth = 0usize;
        loop {
            let (tag, t) = c.token()?;
            match tag {
                15 => {
                    depth += 1;
                    if depth > limits.max_depth {
                        return Err(error(t.start, "subtype depth limit exceeded"));
                    }
                }
                16 => {
                    depth = depth
                        .checked_sub(1)
                        .ok_or_else(|| error(t.start, "unmatched subtype close"))?;
                }
                17 => {
                    if depth != 0 {
                        return Err(error(t.start, "record ends inside subtype"));
                    }
                    break;
                }
                _ => {}
            }
            tokens.push(t);
        }
        let index = entities.len();
        // The record starts with its attribute reference and, from save
        // format 700 on, its entity id.
        let attributes = match tokens.first().map(|t| &t.value) {
            Some(Value::Ref(reference)) => *reference,
            Some(_) => return Err(error(start, "expected reference")),
            None => return Err(error(start, "missing entity field")),
        };
        let (entity_id, head) = if dialect.has_entity_id() {
            match tokens.get(1).map(|t| &t.value) {
                Some(Value::Int(id)) => (Some((*id).into()), 2),
                Some(_) => return Err(error(start, "expected integer")),
                None => return Err(error(start, "missing entity field")),
            }
        } else {
            (None, 1)
        };
        let source = SourceSpan {
            source_id: source_id.into(),
            start_offset: start,
            end_offset: c.pos,
        };
        let values = tokens[head..]
            .iter()
            .map(|t| match &t.value {
                Value::Ref(v) => AcisValue::Reference(*v),
                Value::Int(v) => AcisValue::Integer((*v).into()),
                Value::Float(v) => AcisValue::Float(*v),
                Value::Text(v) => AcisValue::String(v.clone()),
                _ => AcisValue::Bytes(data[t.start..t.end].to_vec()),
            })
            .collect();
        let raw = RawEntity {
            index,
            type_name: name,
            attributes,
            entity_id,
            values,
            record: None,
            source: Some(source.clone()),
            raw_data: Some(data[start..c.pos].to_vec()),
        };
        let entity = match crate::asm_nurbs::decode(&raw, header.save_version)
            .map_err(|message| error(start, message))
            .and_then(|decoded| match decoded {
                Some(entity) => Ok(Some(entity)),
                None => schema::decode(&raw, &dialect).map_err(|e| error(start, e.message)),
            }) {
            Ok(Some(entity)) => entity,
            Ok(None) => {
                opaque_count += 1;
                if matches!(
                    raw.type_name.as_str(),
                    "spline-surface"
                        | "intcurve-curve"
                        | "pcurve"
                        | "tolerant-edge"
                        | "tolerant-vertex"
                        | "tolerant-coedge"
                        | "tvertex-vertex"
                        | "tedge-edge"
                        | "tcoedge-coedge"
                ) {
                    let subtype = raw
                        .values
                        .iter()
                        .find_map(|v| match v {
                            AcisValue::String(s) => Some(s.as_str()),
                            _ => None,
                        })
                        .unwrap_or("no named subtype");
                    diagnostics.push(AcisDiagnostic {
                        code: "sab.geometry_subtype_unsupported".into(),
                        message: format!(
                            "{}: {subtype}; source subtype/chart/topology is not qualified",
                            raw.type_name
                        ),
                        entity_index: Some(index),
                        source: Some(source.clone()),
                    });
                }
                Entity::Raw(raw)
            }
            Err(e) => {
                diagnostics.push(AcisDiagnostic {
                    code: "sab.entity_schema_unsupported".into(),
                    message: e.to_string(),
                    entity_index: Some(index),
                    source: Some(source),
                });
                Entity::Raw(raw)
            }
        };
        entities.push(entity);
    }
    if !ended {
        return Err(error(c.pos, "missing end marker"));
    }
    if dialect.has_asmheader()
        && entities.first().map(|e| e.raw().type_name.as_str()) != Some("asmheader")
    {
        return Err(error(header.data_offset, "expected asmheader record zero"));
    }
    if c.undecoded_strings > 0 {
        let count = c.undecoded_strings;
        diagnostics.push(AcisDiagnostic {
            code: "sab.string_not_utf8".into(),
            message: format!(
                "{count} string value{} not UTF-8; the original bytes are retained",
                if count == 1 { " is" } else { "s are" }
            ),
            entity_index: None,
            source: None,
        });
    }
    if opaque_count > 0 {
        diagnostics.push(AcisDiagnostic {
            code: "sab.raw_entities".into(),
            message: format!("{opaque_count} records retained without semantic decoding"),
            entity_index: None,
            source: None,
        });
    }
    let metadata = AcisMetadata {
        units_mm,
        resabs: Some(resabs),
        resnor: Some(resnor),
        container: Some(container),
        save_version: Some(version.into()),
        product_id: Some(header.product_id.clone()),
        modeler_version: Some(header.modeler_version.clone()),
        creation_date: Some(header.creation_date.clone()),
        dialect: Some(dialect.label(Some(width))),
    };
    let model =
        AcisModel::new(metadata, entities, diagnostics).map_err(|e| error(c.pos, e.to_string()))?;
    Ok(SabDocument {
        header,
        model,
        history,
    })
}

#[cfg(test)]
#[path = "sab_tests.rs"]
mod tests;
