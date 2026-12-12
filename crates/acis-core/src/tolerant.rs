//! Partial views of the tolerant topology records.
//!
//! [`decode`] is the qualified ASM 22700 profile of the binary form.
//! [`boundary_with`] reads the record layout of every save format that has
//! one (see [`TolerantLayout`]), in text and binary, and qualifies no inline
//! curve. The original entities remain raw. In particular, the saved scalar
//! fields are not a license to enlarge a geometric tolerance or discard
//! inline geometry: a consumer has to check them against measured geometry.
use crate::{
    dialect::{Dialect, Lineage, TolerantLayout},
    schema,
    values::{self, Cursor, Form},
    AcisValue, CoedgeEntity, EdgeEntity, EntityRef, RawEntity, VertexEntity,
};

#[derive(Debug, Clone, PartialEq)]
pub struct TolerantVertex {
    pub vertex: VertexEntity,
    pub source_flag: i64,
    /// Three saved doubles, in source order. A value of -1 is unspecified.
    /// The meanings of the fields are not vendor-qualified.
    pub saved_scalars: [f64; 3],
}

#[derive(Debug, Clone, PartialEq)]
pub struct TolerantEdge {
    pub edge: EdgeEntity,
    pub saved_scalar: f64,
    pub embedded_version: i64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TolerantCoedge {
    pub coedge: CoedgeEntity,
    pub parameter_interval: [f64; 2],
    /// Uninterpreted attachment. [`decode`] admits only the null attachment;
    /// [`boundary`] also keeps a reference to a separate curve record.
    pub attachment: EntityRef,
    pub inline_curve: Option<Box<crate::supported_curve::SupportedCurve>>,
    /// Why an inline curve is present without a qualified view. Only
    /// [`boundary`] sets it; the curve stays in the raw record.
    pub inline_unqualified: Option<String>,
    /// The trailing integer of the record, a change counter that is not
    /// interpreted. It is 0 for the layouts without that field.
    pub extension: i64,
}

#[derive(Debug, Clone, PartialEq)]
pub enum TolerantTopology {
    Vertex(TolerantVertex),
    Edge(TolerantEdge),
    Coedge(TolerantCoedge),
}

fn zero(cursor: &mut Cursor<'_>) -> Result<(), String> {
    if cursor.integer()? == 0 {
        Ok(())
    } else {
        Err("unqualified topology extension".into())
    }
}

/// The integer that ends a record from ASM 22500 on: a per-entity change
/// counter, 0 for an entity that was not rewritten. It is not interpreted.
fn counter(cursor: &mut Cursor<'_>) -> Result<i64, String> {
    match cursor.integer()? {
        value @ 0.. => Ok(value),
        _ => Err("unqualified topology extension".into()),
    }
}

fn identifier(cursor: &mut Cursor<'_>) -> Result<String, String> {
    match cursor.take()? {
        AcisValue::String(text) => Ok(text.clone()),
        _ => Err("expected string".into()),
    }
}

/// Decode an additive partial view, without changing the model's entity kinds.
/// `None` means a different entity/version; `Err` means an unqualified layout.
pub fn decode(raw: &RawEntity, save_version: u32) -> Result<Option<TolerantTopology>, String> {
    if save_version != 22700 {
        return Ok(None);
    }
    let mut r = Cursor::new(&raw.values, Form::Binary);
    let view = match raw.type_name.as_str() {
        "tvertex-vertex" => {
            let pattern = r.reference()?;
            let edge = r.reference()?;
            let source_flag = r.integer()?;
            if !matches!(source_flag, 0 | 1) {
                return Err("unqualified vertex flag".into());
            }
            let point = r.reference()?;
            let saved_scalars = [r.number()?, r.number()?, r.number()?];
            if !(saved_scalars[0] == -1.0 || saved_scalars[0] >= 0.0)
                || saved_scalars[1..].iter().any(|v| *v < 0.0)
            {
                return Err("invalid saved vertex scalar".into());
            }
            zero(&mut r)?;
            TolerantTopology::Vertex(TolerantVertex {
                vertex: VertexEntity {
                    raw: raw.clone(),
                    pattern,
                    edge,
                    point,
                },
                source_flag,
                saved_scalars,
            })
        }
        "tedge-edge" => {
            let edge = EdgeEntity {
                raw: raw.clone(),
                pattern: r.reference()?,
                start_vertex: r.reference()?,
                start_parameter: Some(r.number()?),
                end_vertex: r.reference()?,
                end_parameter: Some(r.number()?),
                coedge: r.reference()?,
                curve: r.reference()?,
                reversed: r.logical("forward", "reversed", false)?,
                convexity: Some(r.text()?),
            };
            let saved_scalar = r.number()?;
            let embedded_version = r.integer()?;
            if saved_scalar < 0.0 || embedded_version != 22601 {
                return Err("unqualified tolerant edge profile".into());
            }
            zero(&mut r)?;
            TolerantTopology::Edge(TolerantEdge {
                edge,
                saved_scalar,
                embedded_version,
            })
        }
        "tcoedge-coedge" => {
            let pattern = r.reference()?;
            let next_coedge = r.reference()?;
            let previous_coedge = r.reference()?;
            let partner_coedge = r.reference()?;
            let edge = r.reference()?;
            let reversed = r.logical("forward", "reversed", false)?;
            let loop_ref = r.reference()?;
            zero(&mut r)?;
            let pcurve = r.reference()?;
            let parameter_interval = [r.number()?, r.number()?];
            if parameter_interval[0] > parameter_interval[1] {
                return Err("reversed tolerant coedge interval".into());
            }
            let attachment = r.reference()?;
            if attachment.0 != -1 {
                return Err("unqualified tolerant coedge attachment".into());
            }
            let inline_curve = match r.integer()? {
                0 => {
                    if identifier(&mut r)? != "null_curve" {
                        return Err("unqualified null coedge curve".into());
                    }
                    None
                }
                1 => {
                    if identifier(&mut r)? != "intcurve" {
                        return Err("unqualified inline coedge curve".into());
                    }
                    let view = crate::supported_curve::decode(raw, r.pos, None)?;
                    if view.curve.knots.first() != Some(&parameter_interval[0])
                        || view.curve.knots.last() != Some(&parameter_interval[1])
                    {
                        return Err("inline curve and coedge intervals differ".into());
                    }
                    r.pos = view.value_end;
                    Some(Box::new(view))
                }
                _ => return Err("unqualified topology extension".into()),
            };
            zero(&mut r)?;
            TolerantTopology::Coedge(TolerantCoedge {
                coedge: CoedgeEntity {
                    raw: raw.clone(),
                    pattern,
                    next_coedge,
                    previous_coedge,
                    partner_coedge,
                    edge,
                    reversed,
                    loop_ref,
                    pcurve,
                },
                parameter_interval,
                attachment,
                inline_curve,
                inline_unqualified: None,
                extension: 0,
            })
        }
        _ => return Ok(None),
    };
    if r.pos != r.values.len() {
        return Err("unconsumed tolerant topology fields".into());
    }
    Ok(Some(view))
}

/// Step over an inline curve that has no qualified view: its sense, one
/// balanced subtype scope and the two bounds of its interval.
fn skip_inline_curve(cursor: &mut Cursor<'_>) -> Result<(), String> {
    let values = cursor.values;
    let start = cursor.pos;
    let sensed = values
        .get(start)
        .is_some_and(|v| values::sense(v).is_some());
    let opens = values.get(start + 1).is_some_and(values::is_open);
    if !(sensed && opens) {
        return Err("unqualified inline coedge curve".into());
    }
    let mut depth = 0usize;
    let mut pos = start + 1;
    loop {
        let Some(value) = values.get(pos) else {
            return Err("unclosed inline coedge curve".into());
        };
        if values::is_open(value) {
            depth += 1;
        } else if values::is_close(value) {
            depth -= 1;
            if depth == 0 {
                break;
            }
        }
        pos += 1;
    }
    cursor.pos = pos + 1;
    for _ in 0..2 {
        cursor
            .bound()
            .map_err(|_| "unqualified inline coedge curve interval".to_string())?;
    }
    Ok(())
}

/// Step over the `null_curve` words that can end a tolerant coedge.
fn null_curves(cursor: &mut Cursor<'_>) {
    while values::word(cursor.peek()) == Some("null_curve") {
        cursor.pos += 1;
    }
}

/// Read the record layout of the binary form of `save_version`.
///
/// See [`boundary_with`]; `None` means a different entity or a save format
/// without a known layout.
pub fn boundary(raw: &RawEntity, save_version: u32) -> Result<Option<TolerantTopology>, String> {
    match Dialect::of(None, Some(save_version.into())) {
        Some(dialect) => boundary_with(raw, &dialect),
        None => Ok(None),
    }
}

/// Read the record layout of a tolerant vertex, edge or coedge.
///
/// The layouts are those of [`TolerantLayout`]. The oldest one stores a
/// single vertex tolerance, which is returned as the last of the three saved
/// scalars with the other two unset (-1), an edge tolerance without a
/// serializer stamp (`embedded_version` is 0) and a coedge without an
/// attachment (ASM 21500 to 21700 may store one). From ASM 21800 on the
/// vertex flag may be 0 to 2 and each of its scalars may be -1, the edge
/// carries any embedded version up to the save version, and a coedge may
/// reference a separate curve record and carry an inline curve without a
/// qualified view. From 22500 on each record ends with a change counter,
/// which is any non-negative integer. Nothing is interpreted beyond the
/// layout: the caller has to check every saved scalar against measured
/// geometry before relying on it. `None` means a different entity or a save
/// format without a known layout; `Err` means another layout.
pub fn boundary_with(
    raw: &RawEntity,
    dialect: &Dialect,
) -> Result<Option<TolerantTopology>, String> {
    let Some(layout) = dialect.tolerant_layout() else {
        return Ok(None);
    };
    let mut r = Cursor::new(&raw.values, dialect.form);
    let view = match raw.type_name.as_str() {
        "tvertex-vertex" => {
            let (vertex, source_flag) = schema::vertex_fields(&mut r, dialect, raw)?;
            if !matches!(source_flag, 0..=2) {
                return Err("unqualified vertex flag".into());
            }
            let saved_scalars = match layout {
                TolerantLayout::Single => [-1.0, -1.0, r.number()?],
                _ => [r.number()?, r.number()?, r.number()?],
            };
            if saved_scalars.iter().any(|v| !(*v == -1.0 || *v >= 0.0)) {
                return Err("invalid saved vertex scalar".into());
            }
            if layout == TolerantLayout::Extended {
                counter(&mut r)?;
            }
            TolerantTopology::Vertex(TolerantVertex {
                vertex,
                source_flag,
                saved_scalars,
            })
        }
        "tedge-edge" => {
            let edge = schema::edge_fields(&mut r, dialect, raw)?;
            if edge.start_parameter.is_none() || edge.convexity.is_none() {
                return Err("unqualified tolerant edge profile".into());
            }
            // The tail of the edge class comes before the fields of the
            // tolerant class.
            if dialect.has_tails() {
                schema::bounding_box(&mut r)?;
            }
            let saved_scalar = r.number()?;
            let embedded_version = match layout {
                TolerantLayout::Single => 0,
                _ => r.integer()?,
            };
            // The embedded version (22100 to 23100 observed) never exceeds
            // the save version of its container.
            if saved_scalar < 0.0
                || (layout != TolerantLayout::Single
                    && !(20000..=i64::from(dialect.save_version)).contains(&embedded_version))
            {
                return Err("unqualified tolerant edge profile".into());
            }
            if layout == TolerantLayout::Extended {
                counter(&mut r)?;
            }
            TolerantTopology::Edge(TolerantEdge {
                edge,
                saved_scalar,
                embedded_version,
            })
        }
        "tcoedge-coedge" => {
            let coedge = schema::coedge_fields(&mut r, dialect, raw)?;
            let parameter_interval = [r.number()?, r.number()?];
            if parameter_interval[0] > parameter_interval[1] {
                return Err("reversed tolerant coedge interval".into());
            }
            let (attachment, inline_curve, inline_unqualified, extension) = match layout {
                TolerantLayout::Single => {
                    // ACIS 2200 and 2400 text write one logical here; it was
                    // false in every file that was read.
                    if dialect.has_tails()
                        && r.remaining() > 0
                        && values::word(r.peek()) != Some("null_curve")
                        && r.logical("F", "T", false)?
                    {
                        return Err("unqualified topology extension".into());
                    }
                    // ShapeManager stores a reference to a separate curve
                    // record here before it stores a selector (21800).
                    let attachment = if dialect.lineage == Lineage::Asm
                        && dialect.save_version >= 21500
                        && matches!(r.peek(), Some(AcisValue::Reference(_)))
                    {
                        r.reference()?
                    } else {
                        EntityRef(-1)
                    };
                    null_curves(&mut r);
                    (attachment, None, None, 0)
                }
                TolerantLayout::Plain | TolerantLayout::Extended => {
                    let attachment = r.reference()?;
                    let (inline_curve, inline_unqualified) = match r.integer()? {
                        0 => {
                            if identifier(&mut r)? != "null_curve" {
                                return Err("unqualified null coedge curve".into());
                            }
                            (None, None)
                        }
                        1 => {
                            if identifier(&mut r)? != "intcurve" {
                                return Err("unqualified inline coedge curve".into());
                            }
                            let qualified = match dialect.form {
                                Form::Binary => crate::supported_curve::decode(raw, r.pos, None),
                                Form::Text => {
                                    Err("text inline curves have no qualified view".into())
                                }
                            };
                            match qualified {
                                Ok(view)
                                    if view.curve.knots.first() == Some(&parameter_interval[0])
                                        && view.curve.knots.last()
                                            == Some(&parameter_interval[1]) =>
                                {
                                    r.pos = view.value_end;
                                    (Some(Box::new(view)), None)
                                }
                                Ok(_) => {
                                    skip_inline_curve(&mut r)?;
                                    (
                                        None,
                                        Some(
                                            "inline curve and coedge intervals differ".to_string(),
                                        ),
                                    )
                                }
                                Err(reason) => {
                                    skip_inline_curve(&mut r)?;
                                    (None, Some(reason))
                                }
                            }
                        }
                        _ => return Err("unqualified topology extension".into()),
                    };
                    let extension = match layout {
                        TolerantLayout::Extended => counter(&mut r)?,
                        _ => {
                            null_curves(&mut r);
                            0
                        }
                    };
                    (attachment, inline_curve, inline_unqualified, extension)
                }
            };
            TolerantTopology::Coedge(TolerantCoedge {
                coedge,
                parameter_interval,
                attachment,
                inline_curve,
                inline_unqualified,
                extension,
            })
        }
        _ => return Ok(None),
    };
    if r.pos != r.values.len() {
        return Err("unconsumed tolerant topology fields".into());
    }
    Ok(Some(view))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn vertex_profile_is_bounded_and_lossless() {
        let mut raw = RawEntity::new(0, "tvertex-vertex");
        raw.values = vec![
            AcisValue::Reference(EntityRef(-1)),
            AcisValue::Reference(EntityRef(2)),
            AcisValue::Integer(1.into()),
            AcisValue::Reference(EntityRef(3)),
            AcisValue::Float(-1.0),
            AcisValue::Float(0.001),
            AcisValue::Float(0.002),
            AcisValue::Integer(0.into()),
        ];
        let Some(TolerantTopology::Vertex(v)) = decode(&raw, 22700).unwrap() else {
            panic!()
        };
        assert_eq!(v.vertex.raw, raw);
        assert_eq!(v.saved_scalars, [-1.0, 0.001, 0.002]);
        assert!(decode(&raw, 22600).unwrap().is_none());
        for len in 0..raw.values.len() {
            let mut truncated = raw.clone();
            truncated.values.truncate(len);
            assert!(decode(&truncated, 22700).is_err());
        }
        for bad in [-2.0, f64::NAN, f64::INFINITY] {
            let mut invalid = raw.clone();
            invalid.values[5] = AcisValue::Float(bad);
            assert!(decode(&invalid, 22700).is_err());
        }
        raw.values.push(AcisValue::Integer(0.into()));
        assert!(decode(&raw, 22700).is_err());
    }

    fn tag(value: u8) -> AcisValue {
        AcisValue::Bytes(vec![value])
    }

    fn coedge(tail: Vec<AcisValue>) -> RawEntity {
        let null = || AcisValue::Reference(EntityRef(-1));
        let mut raw = RawEntity::new(0, "tcoedge-coedge");
        raw.values = vec![
            null(),
            null(),
            null(),
            null(),
            null(),
            tag(11),
            null(),
            AcisValue::Integer(0.into()),
            null(),
            AcisValue::Float(0.0),
            AcisValue::Float(1.0),
            AcisValue::Reference(EntityRef(7)),
        ];
        raw.values.extend(tail);
        raw
    }

    #[test]
    fn boundary_layout_follows_the_save_version() {
        let mut vertex = RawEntity::new(0, "tvertex-vertex");
        vertex.values = vec![
            AcisValue::Reference(EntityRef(-1)),
            AcisValue::Reference(EntityRef(2)),
            AcisValue::Integer(2.into()),
            AcisValue::Reference(EntityRef(3)),
            AcisValue::Float(-1.0),
            AcisValue::Float(-1.0),
            AcisValue::Float(0.002),
            AcisValue::Integer(0.into()),
        ];
        // The qualified view does not know flag 2; the layout does.
        assert!(decode(&vertex, 22700).is_err());
        for version in [22500, 22700, 23200] {
            let Some(TolerantTopology::Vertex(v)) = boundary(&vertex, version).unwrap() else {
                panic!()
            };
            assert_eq!(v.source_flag, 2);
            assert_eq!(v.saved_scalars, [-1.0, -1.0, 0.002]);
            assert_eq!(v.vertex.raw, vertex);
        }
        // A later format of the band is read with the same layout; formats
        // without a tolerant layout or outside every band have no view.
        assert!(boundary(&vertex, 23300).unwrap().is_some());
        assert!(boundary(&vertex, 400).unwrap().is_none());
        assert!(boundary(&vertex, 1100).unwrap().is_none());
        // ASM 21800 to 22400 have no trailing field.
        let mut plain = vertex.clone();
        plain.values.pop();
        for version in [21800, 22300, 22400] {
            assert!(boundary(&vertex, version).is_err());
            assert!(boundary(&plain, version).unwrap().is_some());
        }
        assert!(boundary(&plain, 22500).is_err());
        for bad in [-2.0, f64::NAN, f64::INFINITY] {
            let mut invalid = vertex.clone();
            invalid.values[6] = AcisValue::Float(bad);
            assert!(boundary(&invalid, 23200).is_err());
        }
    }

    #[test]
    fn the_oldest_layout_stores_one_tolerance_and_no_attachment() {
        use crate::dialect::Dialect;
        use AcisValue::{Float as F, Integer as I, Reference as R, String as S};
        let counted = |text: &str| {
            AcisValue::CountedString(crate::CountedString {
                value: text.into(),
                declared_length: text.len(),
            })
        };
        let word = |text: &str| S(text.to_string());
        let seven = Dialect::text(700).unwrap();
        // tvertex: pattern, edge, point, tolerance.
        let mut vertex = RawEntity::new(0, "tvertex-vertex");
        vertex.values = vec![R(EntityRef(-1)), R(EntityRef(2)), R(EntityRef(3)), F(0.002)];
        let Some(TolerantTopology::Vertex(v)) = boundary_with(&vertex, &seven).unwrap() else {
            panic!()
        };
        assert_eq!((v.source_flag, v.saved_scalars), (0, [-1.0, -1.0, 0.002]));
        assert_eq!(v.vertex.point, EntityRef(3));
        // An integral tolerance is written without a decimal point in text.
        vertex.values[3] = I(0.into());
        assert!(boundary_with(&vertex, &seven).unwrap().is_some());
        vertex.values[3] = F(-0.5);
        assert!(boundary_with(&vertex, &seven).is_err());
        // The binary form of 20800 has the same fields with typed values.
        let binary = Dialect::binary(crate::AcisContainer::Sab, 20800).unwrap();
        assert!(boundary_with(&vertex, &binary).is_err());
        vertex.values[3] = F(0.002);
        assert!(boundary_with(&vertex, &binary).unwrap().is_some());

        // tedge: the edge fields and one tolerance; ACIS 2200 writes the
        // bounding box of the edge class in between.
        let edge = |tail: Vec<AcisValue>, prefix: Vec<AcisValue>| {
            let mut raw = RawEntity::new(0, "tedge-edge");
            raw.values = prefix;
            raw.values.extend([
                R(EntityRef(-1)),
                R(EntityRef(1)),
                I(0.into()),
                R(EntityRef(2)),
                F(1.5),
                R(EntityRef(3)),
                R(EntityRef(4)),
                word("forward"),
                counted("unknown"),
            ]);
            raw.values.extend(tail);
            raw
        };
        let Some(TolerantTopology::Edge(e)) =
            boundary_with(&edge(vec![F(0.01)], vec![]), &seven).unwrap()
        else {
            panic!()
        };
        assert_eq!((e.saved_scalar, e.embedded_version), (0.01, 0));
        assert_eq!(
            (e.edge.start_parameter, e.edge.end_parameter),
            (Some(0.), Some(1.5))
        );
        let later = Dialect::text(2200).unwrap();
        let ext = vec![I(4.into())];
        assert!(
            boundary_with(&edge(vec![word("F"), F(0.01)], ext.clone()), &later)
                .unwrap()
                .is_some()
        );
        let mut boxed = vec![word("T")];
        boxed.extend((0..6).map(|i| F(i as f64)));
        boxed.push(F(0.01));
        let Some(TolerantTopology::Edge(e)) =
            boundary_with(&edge(boxed, ext.clone()), &later).unwrap()
        else {
            panic!()
        };
        assert_eq!(e.saved_scalar, 0.01);
        assert!(boundary_with(&edge(vec![F(0.01)], ext), &later).is_err());

        // tcoedge: the coedge fields and two parameters; some writers end
        // the record with `null_curve` words, ACIS 2200 with one logical.
        let coedge = |tail: Vec<AcisValue>, prefix: Vec<AcisValue>| {
            let mut raw = RawEntity::new(0, "tcoedge-coedge");
            raw.values = prefix;
            raw.values.extend((0..5).map(|i| R(EntityRef(i))));
            raw.values
                .extend([word("reversed"), R(EntityRef(5)), R(EntityRef(-1))]);
            raw.values.extend([F(-1.5), I(0.into())]);
            raw.values.extend(tail);
            raw
        };
        let Some(TolerantTopology::Coedge(c)) =
            boundary_with(&coedge(vec![], vec![]), &seven).unwrap()
        else {
            panic!()
        };
        assert_eq!(c.parameter_interval, [-1.5, 0.]);
        assert_eq!((c.attachment, c.extension), (EntityRef(-1), 0));
        assert!(c.coedge.reversed && c.inline_curve.is_none() && c.inline_unqualified.is_none());
        let nulls = vec![word("null_curve"), word("null_curve")];
        assert!(boundary_with(&coedge(nulls, vec![]), &seven)
            .unwrap()
            .is_some());
        assert!(boundary_with(&coedge(vec![word("F")], vec![]), &seven).is_err());
        let ext = vec![I(4.into())];
        assert!(boundary_with(&coedge(vec![word("F")], ext.clone()), &later)
            .unwrap()
            .is_some());
        assert!(boundary_with(&coedge(vec![word("T")], ext), &later).is_err());
        // Format 400 has no tolerant layout.
        assert!(
            boundary_with(&coedge(vec![], vec![]), &Dialect::text(400).unwrap())
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn text_records_of_the_shapemanager_layouts_are_read_like_binary_ones() {
        use crate::dialect::Dialect;
        use AcisValue::{Float as F, Integer as I, Reference as R, String as S};
        let word = |text: &str| S(text.to_string());
        let dialect = Dialect::text(22100).unwrap();
        // tvertex: pattern, edge, flag, point and three scalars.
        let mut vertex = RawEntity::new(0, "tvertex-vertex");
        vertex.values = vec![
            R(EntityRef(-1)),
            R(EntityRef(2)),
            I(1.into()),
            R(EntityRef(3)),
            I((-1).into()),
            F(0.001),
            F(0.002),
        ];
        let Some(TolerantTopology::Vertex(v)) = boundary_with(&vertex, &dialect).unwrap() else {
            panic!()
        };
        assert_eq!((v.source_flag, v.saved_scalars), (1, [-1.0, 0.001, 0.002]));
        // From 22500 on the record ends with a change counter.
        assert!(boundary_with(&vertex, &Dialect::text(22500).unwrap()).is_err());
        for count in [0, 1, 7] {
            let mut counted = vertex.clone();
            counted.values.push(I(count.into()));
            assert!(boundary_with(&counted, &Dialect::text(22500).unwrap())
                .unwrap()
                .is_some());
        }
        vertex.values.push(I((-1).into()));
        assert!(boundary_with(&vertex, &Dialect::text(22500).unwrap()).is_err());
        // The qualified view keeps its own profile: a counter of zero.
        let mut binary = RawEntity::new(0, "tvertex-vertex");
        binary.values = vec![
            R(EntityRef(-1)),
            R(EntityRef(2)),
            I(1.into()),
            R(EntityRef(3)),
            F(-1.0),
            F(0.001),
            F(0.002),
            I(1.into()),
        ];
        assert!(decode(&binary, 22700).is_err());
        assert!(boundary(&binary, 22700).unwrap().is_some());

        // ShapeManager 21500: a coedge may name a separate curve record
        // after its two parameters; 20800 and the ACIS formats do not.
        let mut attached = RawEntity::new(0, "tcoedge-coedge");
        attached.values = (0..5).map(|i| R(EntityRef(i))).collect();
        attached.values.extend([
            word("forward"),
            R(EntityRef(5)),
            R(EntityRef(-1)),
            F(0.),
            F(1.),
            R(EntityRef(9)),
        ]);
        let Some(TolerantTopology::Coedge(c)) =
            boundary_with(&attached, &Dialect::text(21500).unwrap()).unwrap()
        else {
            panic!()
        };
        assert_eq!(c.attachment, EntityRef(9));
        assert!(boundary_with(&attached, &Dialect::text(20800).unwrap()).is_err());
        assert!(boundary_with(&attached, &Dialect::text(700).unwrap()).is_err());

        // tcoedge with an inline curve: the scope is stepped over, not qualified.
        let mut coedge = RawEntity::new(0, "tcoedge-coedge");
        coedge.values = (0..5).map(|i| R(EntityRef(i))).collect();
        coedge.values.extend([
            word("forward"),
            R(EntityRef(5)),
            I(0.into()),
            R(EntityRef(-1)),
            I(0.into()),
            F(1.25),
            R(EntityRef(-1)),
            I(1.into()),
            word("intcurve"),
            word("forward"),
            word("{"),
            word("par_int_cur"),
            word("{"),
            F(1.0),
            word("}"),
            word("}"),
            word("I"),
            word("F"),
            F(2.0),
        ]);
        let Some(TolerantTopology::Coedge(c)) = boundary_with(&coedge, &dialect).unwrap() else {
            panic!()
        };
        assert_eq!(c.parameter_interval, [0., 1.25]);
        assert!(c.inline_curve.is_none() && c.inline_unqualified.is_some());
        // A selector without a curve ends with `null_curve` words.
        coedge.values.truncate(12);
        coedge
            .values
            .extend([I(0.into()), word("null_curve"), word("null_curve")]);
        let Some(TolerantTopology::Coedge(c)) = boundary_with(&coedge, &dialect).unwrap() else {
            panic!()
        };
        assert!(c.inline_unqualified.is_none());
        coedge.values.push(word("intcurve"));
        assert!(boundary_with(&coedge, &dialect).is_err());
    }

    #[test]
    fn boundary_steps_over_an_inline_curve_without_a_view() {
        let inline = vec![
            AcisValue::Integer(1.into()),
            AcisValue::String("intcurve".into()),
            tag(11),
            tag(15),
            AcisValue::String("some_int_cur".into()),
            tag(15),
            AcisValue::Float(1.0),
            tag(16),
            tag(16),
            tag(10),
            AcisValue::Float(0.0),
            tag(11),
        ];
        let mut tail = inline.clone();
        tail.push(AcisValue::Integer(3.into()));
        let raw = coedge(tail);
        let Some(TolerantTopology::Coedge(c)) = boundary(&raw, 23100).unwrap() else {
            panic!()
        };
        assert_eq!(c.attachment, EntityRef(7));
        assert!(c.inline_curve.is_none());
        assert!(c.inline_unqualified.is_some());
        assert_eq!(c.extension, 3);
        assert_eq!(c.coedge.raw, raw);
        // The qualified view admits neither the attachment nor this curve.
        assert!(decode(&raw, 22700).is_err());
        // An unclosed scope, a missing counter and a negative one.
        let mut unclosed = inline.clone();
        unclosed.remove(8);
        unclosed.push(AcisValue::Integer(3.into()));
        assert!(boundary(&coedge(unclosed), 23100).is_err());
        assert!(boundary(&coedge(inline.clone()), 23100).is_err());
        let mut counted = inline.clone();
        counted.push(AcisValue::Integer(12.into()));
        let Some(TolerantTopology::Coedge(c)) = boundary(&coedge(counted), 23100).unwrap() else {
            panic!()
        };
        assert_eq!(c.extension, 12);
        let mut negative = inline;
        negative.push(AcisValue::Integer((-1).into()));
        assert!(boundary(&coedge(negative), 23100).is_err());
    }
}
