//! Record layouts of topology and analytic geometry, shared by the text and
//! binary readers. The fields of a record are the same in both forms; the
//! [`Dialect`] says which fields a save format has and [`Cursor`] reads them
//! from either lexical form. Every admitted record must consume its complete
//! field sequence, except for the class-specific tails of ACIS 1100 and later.
use crate::{
    dialect::Dialect,
    values::{Cursor, Form},
    *,
};

/// A record that does not match the layout of its save format.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SchemaError {
    /// Index of the value at which reading stopped.
    pub(crate) position: usize,
    pub(crate) message: String,
}

/// The fields in front of the class fields of topology and geometry records:
/// the extension integer of ACIS 1100 and later, and the pattern reference.
pub(crate) fn pattern(cursor: &mut Cursor<'_>, dialect: &Dialect) -> Result<EntityRef, String> {
    if !dialect.has_entity_id() {
        return Ok(NULL_REF);
    }
    if dialect.has_extension_integer() {
        cursor.integer()?;
    }
    cursor.reference()
}

/// The bounding box that ACIS 1100 and later append to several records: a
/// logical, and two positions when it is set.
pub(crate) fn bounding_box(cursor: &mut Cursor<'_>) -> Result<(), String> {
    if cursor.logical("F", "T", false)? {
        cursor.vector()?;
        cursor.vector()?;
    }
    Ok(())
}

fn orientation(cursor: &mut Cursor<'_>, dialect: &Dialect) -> Result<bool, String> {
    cursor.logical("forward", "reversed", dialect.numeric_logicals())
}

fn chart_sense(cursor: &mut Cursor<'_>, dialect: &Dialect) -> Result<bool, String> {
    cursor.logical("forward_v", "reverse_v", dialect.numeric_logicals())
}

fn range(cursor: &mut Cursor<'_>, dialect: &Dialect) -> Result<Option<ParameterRange>, String> {
    if dialect.has_ranges() {
        cursor.range().map(Some)
    } else {
        Ok(None)
    }
}

/// End of a record. Records of ACIS 1100 and later that carry a tail keep it
/// in their raw values; every other record must be consumed completely.
fn finish(cursor: &Cursor<'_>, dialect: &Dialect, tail: bool) -> Result<(), String> {
    if tail && dialect.has_tails() {
        Ok(())
    } else {
        cursor.finish()
    }
}

/// The fields of an edge up to its convexity, shared with tolerant edges.
pub(crate) fn edge_fields(
    cursor: &mut Cursor<'_>,
    dialect: &Dialect,
    raw: &RawEntity,
) -> Result<EdgeEntity, String> {
    let pattern = pattern(cursor, dialect)?;
    let start_vertex = cursor.reference()?;
    let start_parameter = if dialect.edge_has_parameters() {
        cursor.optional_number()?
    } else {
        None
    };
    let end_vertex = cursor.reference()?;
    let end_parameter = if dialect.edge_has_parameters() {
        cursor.optional_number()?
    } else {
        None
    };
    let coedge = cursor.reference()?;
    let curve = cursor.reference()?;
    let reversed = orientation(cursor, dialect)?;
    // Format 500 may end after the sense; later formats store the convexity.
    let convexity = if dialect.edge_has_convexity()
        && (dialect.save_version >= 600 || cursor.remaining() > 0)
    {
        Some(cursor.text()?)
    } else {
        None
    };
    Ok(EdgeEntity {
        raw: raw.clone(),
        pattern,
        start_vertex,
        start_parameter,
        end_vertex,
        end_parameter,
        coedge,
        curve,
        reversed,
        convexity,
    })
}

/// The fields of a coedge, shared with tolerant coedges.
pub(crate) fn coedge_fields(
    cursor: &mut Cursor<'_>,
    dialect: &Dialect,
    raw: &RawEntity,
) -> Result<CoedgeEntity, String> {
    let pattern = pattern(cursor, dialect)?;
    let next_coedge = cursor.reference()?;
    let previous_coedge = cursor.reference()?;
    let partner_coedge = cursor.reference()?;
    let edge = cursor.reference()?;
    let reversed = orientation(cursor, dialect)?;
    let loop_ref = cursor.reference()?;
    if dialect.coedge_has_selector() && cursor.integer()? != 0 {
        return Err("unsupported coedge selector".into());
    }
    let pcurve = cursor.reference()?;
    Ok(CoedgeEntity {
        raw: raw.clone(),
        pattern,
        next_coedge,
        previous_coedge,
        partner_coedge,
        edge,
        reversed,
        loop_ref,
        pcurve,
    })
}

/// The fields of a vertex, shared with tolerant vertices. The second value is
/// the flag that ShapeManager stores from 21200 on (0 where it is absent).
pub(crate) fn vertex_fields(
    cursor: &mut Cursor<'_>,
    dialect: &Dialect,
    raw: &RawEntity,
) -> Result<(VertexEntity, i64), String> {
    let pattern = pattern(cursor, dialect)?;
    let edge = cursor.reference()?;
    let flag = if dialect.vertex_has_flag() {
        cursor.integer()?
    } else {
        0
    };
    let point = cursor.reference()?;
    Ok((
        VertexEntity {
            raw: raw.clone(),
            pattern,
            edge,
            point,
        },
        flag,
    ))
}

fn transform(cursor: &mut Cursor<'_>, raw: &RawEntity) -> Result<Entity, String> {
    let flags = |cursor: &mut Cursor<'_>| -> Result<[bool; 3], String> {
        Ok([
            cursor.logical("no_rotate", "rotate", true)?,
            cursor.logical("no_reflect", "reflect", true)?,
            cursor.logical("no_shear", "shear", true)?,
        ])
    };
    let (matrix_values, scale, [rotated, reflected, sheared]) = match (cursor.form, cursor.peek()) {
        (Form::Binary, Some(AcisValue::String(text))) => {
            // A binary record can hold the text form in one string: 16
            // whitespace-separated fields.
            cursor.pos += 1;
            let words = text.split_whitespace().collect::<Vec<_>>();
            if words.len() != 16 {
                return Err("transform requires 16 fields".into());
            }
            let numbers = words[..13]
                .iter()
                .map(|word| {
                    word.parse::<f64>()
                        .map_err(|_| "invalid transform number".to_string())
                })
                .collect::<Result<Vec<_>, _>>()?;
            if !numbers.iter().all(|x| x.is_finite()) {
                return Err("nonfinite transform".into());
            }
            let flag = |index: usize, on: &str, off: &str| {
                if words[index] == on {
                    Ok(true)
                } else if words[index] == off {
                    Ok(false)
                } else {
                    Err("invalid transform flag".to_string())
                }
            };
            (
                <[f64; 12]>::try_from(&numbers[..12]).unwrap(),
                numbers[12],
                [
                    flag(13, "rotate", "no_rotate")?,
                    flag(14, "reflect", "no_reflect")?,
                    flag(15, "shear", "no_shear")?,
                ],
            )
        }
        (Form::Binary, _) => {
            // Three row vectors and the translation as tagged vectors.
            let mut matrix_values = [0.0; 12];
            for row in matrix_values.chunks_exact_mut(3) {
                let v = cursor.vector()?;
                row.copy_from_slice(&[v.x, v.y, v.z]);
            }
            (matrix_values, cursor.number()?, flags(cursor)?)
        }
        (Form::Text, _) => {
            let mut matrix_values = [0.0; 12];
            for value in &mut matrix_values {
                *value = cursor.number()?;
            }
            (matrix_values, cursor.number()?, flags(cursor)?)
        }
    };
    Ok(Entity::Transform(TransformEntity {
        raw: raw.clone(),
        matrix_values,
        scale,
        rotated,
        reflected,
        sheared,
    }))
}

fn cone(cursor: &mut Cursor<'_>, dialect: &Dialect, raw: &RawEntity) -> Result<Entity, String> {
    let pattern = pattern(cursor, dialect)?;
    let center = cursor.vector()?;
    let axis = cursor.vector()?;
    let major_axis = cursor.vector()?;
    let ratio = cursor.number()?;
    let profile_range = range(cursor, dialect)?;
    let sin_half_angle = cursor.number()?;
    let cos_half_angle = cursor.number()?;
    let radius = major_axis.magnitude();
    // The scale is the magnitude of the major axis where it is not stored.
    // Some text writers of format 400 leave it out.
    let stored = match cursor.form {
        Form::Binary => dialect.cone_has_scale(),
        Form::Text => dialect.cone_has_scale() && cursor.next_is_number(),
    };
    let parameter_scale = if stored { cursor.number()? } else { radius };
    let reversed = orientation(cursor, dialect)?;
    let u_range = range(cursor, dialect)?;
    let v_range = range(cursor, dialect)?;
    if cursor.form == Form::Binary
        && (radius <= 0.0
            || parameter_scale <= 0.0
            || ratio == 0.0
            || cos_half_angle.abs() <= 1e-12
            || (sin_half_angle * sin_half_angle + cos_half_angle * cos_half_angle - 1.0).abs()
                > 1e-9)
    {
        return Err("invalid cone frame/angle/scale".into());
    }
    Ok(Entity::ConeSurface(ConeSurfaceEntity {
        raw: raw.clone(),
        pattern,
        center,
        axis,
        major_axis,
        ratio,
        profile_range,
        sin_half_angle,
        cos_half_angle,
        reference_radius: radius,
        parameter_scale,
        reversed,
        u_range,
        v_range,
    }))
}

fn read(
    cursor: &mut Cursor<'_>,
    dialect: &Dialect,
    raw: &RawEntity,
) -> Result<Option<Entity>, String> {
    let entity = match raw.type_name.as_str() {
        "body" => {
            let pattern = pattern(cursor, dialect)?;
            if dialect.body_has_integer() {
                cursor.integer()?;
            }
            let entity = Entity::Body(BodyEntity {
                raw: raw.clone(),
                pattern,
                lump: cursor.reference()?,
                wire: cursor.reference()?,
                transform: cursor.reference()?,
            });
            finish(cursor, dialect, true)?;
            entity
        }
        "lump" => {
            let entity = Entity::Lump(LumpEntity {
                raw: raw.clone(),
                pattern: pattern(cursor, dialect)?,
                next_lump: cursor.reference()?,
                shell: cursor.reference()?,
                body: cursor.reference()?,
            });
            finish(cursor, dialect, true)?;
            entity
        }
        "shell" => {
            let pattern = pattern(cursor, dialect)?;
            let next_shell = cursor.reference()?;
            let subshell = cursor.reference()?;
            let face = cursor.reference()?;
            let wire = if dialect.shell_has_wire() {
                cursor.reference()?
            } else {
                NULL_REF
            };
            let lump = cursor.reference()?;
            finish(cursor, dialect, true)?;
            Entity::Shell(ShellEntity {
                raw: raw.clone(),
                pattern,
                next_shell,
                subshell,
                face,
                wire,
                lump,
            })
        }
        "face" => {
            let pattern = pattern(cursor, dialect)?;
            let next_face = cursor.reference()?;
            let loop_ref = cursor.reference()?;
            let shell = cursor.reference()?;
            let subshell = cursor.reference()?;
            let surface = cursor.reference()?;
            let reversed = cursor.logical("forward", "reversed", false)?;
            let double_sided = cursor.logical("single", "double", false)?;
            let containment_in = if double_sided {
                Some(cursor.logical("out", "in", false)?)
            } else {
                None
            };
            finish(cursor, dialect, true)?;
            Entity::Face(FaceEntity {
                raw: raw.clone(),
                pattern,
                next_face,
                loop_ref,
                shell,
                subshell,
                surface,
                reversed,
                double_sided,
                containment_in,
            })
        }
        "loop" => {
            let entity = Entity::Loop(LoopEntity {
                raw: raw.clone(),
                pattern: pattern(cursor, dialect)?,
                next_loop: cursor.reference()?,
                coedge: cursor.reference()?,
                face: cursor.reference()?,
            });
            finish(cursor, dialect, true)?;
            entity
        }
        "coedge" => {
            let entity = Entity::Coedge(coedge_fields(cursor, dialect, raw)?);
            cursor.finish()?;
            entity
        }
        "edge" => {
            let entity = Entity::Edge(edge_fields(cursor, dialect, raw)?);
            finish(cursor, dialect, true)?;
            entity
        }
        "vertex" => {
            let entity = Entity::Vertex(vertex_fields(cursor, dialect, raw)?.0);
            cursor.finish()?;
            entity
        }
        "point" => {
            let entity = Entity::Point(PointEntity {
                raw: raw.clone(),
                pattern: pattern(cursor, dialect)?,
                location: cursor.vector()?,
            });
            cursor.finish()?;
            entity
        }
        "straight-curve" => {
            let entity = Entity::StraightCurve(StraightCurveEntity {
                raw: raw.clone(),
                pattern: pattern(cursor, dialect)?,
                origin: cursor.vector()?,
                direction: cursor.vector()?,
                parameter_range: range(cursor, dialect)?,
            });
            cursor.finish()?;
            entity
        }
        "ellipse-curve" => {
            let entity = Entity::EllipseCurve(EllipseCurveEntity {
                raw: raw.clone(),
                pattern: pattern(cursor, dialect)?,
                center: cursor.vector()?,
                normal: cursor.vector()?,
                major_axis: cursor.vector()?,
                ratio: cursor.number()?,
                parameter_range: range(cursor, dialect)?,
            });
            cursor.finish()?;
            entity
        }
        "plane-surface" => {
            let entity = Entity::PlaneSurface(PlaneSurfaceEntity {
                raw: raw.clone(),
                pattern: pattern(cursor, dialect)?,
                origin: cursor.vector()?,
                normal: cursor.vector()?,
                u_direction: cursor.vector()?,
                reverse_v: chart_sense(cursor, dialect)?,
                u_range: range(cursor, dialect)?,
                v_range: range(cursor, dialect)?,
            });
            cursor.finish()?;
            entity
        }
        "cone-surface" => {
            let entity = cone(cursor, dialect, raw)?;
            cursor.finish()?;
            entity
        }
        "sphere-surface" => {
            let pattern = pattern(cursor, dialect)?;
            let center = cursor.vector()?;
            let radius = cursor.number()?;
            let u_direction = cursor.vector()?;
            let pole = cursor.vector()?;
            let entity = Entity::SphereSurface(SphereSurfaceEntity {
                raw: raw.clone(),
                pattern,
                center,
                radius,
                pole,
                u_direction,
                reversed: chart_sense(cursor, dialect)?,
                u_range: range(cursor, dialect)?,
                v_range: range(cursor, dialect)?,
            });
            cursor.finish()?;
            entity
        }
        "torus-surface" => {
            let entity = Entity::TorusSurface(TorusSurfaceEntity {
                raw: raw.clone(),
                pattern: pattern(cursor, dialect)?,
                center: cursor.vector()?,
                axis: cursor.vector()?,
                major_radius: cursor.number()?,
                minor_radius: cursor.number()?,
                u_direction: cursor.vector()?,
                reversed: chart_sense(cursor, dialect)?,
                u_range: range(cursor, dialect)?,
                v_range: range(cursor, dialect)?,
            });
            cursor.finish()?;
            entity
        }
        "transform" => {
            let entity = transform(cursor, raw)?;
            cursor.finish()?;
            entity
        }
        _ => return Ok(None),
    };
    Ok(Some(entity))
}

/// The record types that [`decode`] reads.
pub const SUPPORTED_ENTITY_TYPES: [&str; 16] = [
    "body",
    "lump",
    "shell",
    "face",
    "loop",
    "coedge",
    "edge",
    "vertex",
    "point",
    "straight-curve",
    "ellipse-curve",
    "plane-surface",
    "cone-surface",
    "sphere-surface",
    "torus-surface",
    "transform",
];

/// Decode one record of a supported type. `Ok(None)` is another type; an
/// error is a supported type whose fields do not match its save format.
pub(crate) fn decode(raw: &RawEntity, dialect: &Dialect) -> Result<Option<Entity>, SchemaError> {
    let mut cursor = Cursor::new(&raw.values, dialect.form);
    read(&mut cursor, dialect, raw).map_err(|message| SchemaError {
        // The value that was refused is the one before the cursor.
        position: cursor.pos.saturating_sub(1),
        message,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::AcisValue::{Float as F, Integer as I, Reference as R, String as S};

    fn raw(type_name: &str, values: Vec<AcisValue>) -> RawEntity {
        RawEntity {
            values,
            ..RawEntity::new(0, type_name)
        }
    }
    fn text(version: i64) -> Dialect {
        Dialect::text(version).unwrap()
    }
    fn refs(indices: &[i64]) -> Vec<AcisValue> {
        indices.iter().map(|i| R(EntityRef(*i))).collect()
    }
    fn word(value: &str) -> AcisValue {
        S(value.into())
    }
    fn int(value: i64) -> AcisValue {
        I(value.into())
    }

    #[test]
    fn topology_prefixes_follow_the_save_format() {
        // 400: no id and no pattern. 700: a pattern. 1100: an integer and a
        // pattern, and a tail. 2700: one more integer in a body.
        let old = raw("body", refs(&[1, -1, -1]));
        let Some(Entity::Body(body)) = decode(&old, &text(400)).unwrap() else {
            panic!()
        };
        assert_eq!((body.pattern, body.lump), (NULL_REF, EntityRef(1)));
        let mut values = refs(&[-1, 1, -1, -1]);
        let seven = raw("body", values.clone());
        let Some(Entity::Body(body)) = decode(&seven, &text(700)).unwrap() else {
            panic!()
        };
        assert_eq!(body.lump, EntityRef(1));
        assert!(decode(&seven, &text(400)).is_err());
        values.insert(0, int(4));
        values.push(word("F"));
        let later = raw("body", values.clone());
        assert!(decode(&later, &text(1100)).unwrap().is_some());
        assert!(decode(&later, &text(700)).is_err());
        values.insert(2, int(0));
        let latest = raw("body", values);
        let Some(Entity::Body(body)) = decode(&latest, &text(2700)).unwrap() else {
            panic!()
        };
        assert_eq!(body.lump, EntityRef(1));
        assert!(decode(&latest, &text(2600)).is_err());
    }

    #[test]
    fn shell_edge_and_face_fields_follow_the_save_format() {
        let Some(Entity::Shell(shell)) =
            decode(&raw("shell", refs(&[-1, -1, 3, 1])), &text(106)).unwrap()
        else {
            panic!()
        };
        assert_eq!((shell.wire, shell.lump), (NULL_REF, EntityRef(1)));
        let Some(Entity::Shell(shell)) =
            decode(&raw("shell", refs(&[-1, -1, 3, 4, 1])), &text(400)).unwrap()
        else {
            panic!()
        };
        assert_eq!((shell.wire, shell.lump), (EntityRef(4), EntityRef(1)));

        // 105: a numeric sense. 400: a word. 500: parameters and a bare
        // counted convexity. 700: an `@` string.
        let mut values = refs(&[1, 2, 3, 4]);
        values.push(int(1));
        let Some(Entity::Edge(edge)) = decode(&raw("edge", values), &text(105)).unwrap() else {
            panic!()
        };
        assert!(edge.reversed && edge.start_parameter.is_none() && edge.convexity.is_none());
        let five = vec![
            R(EntityRef(1)),
            int(0),
            R(EntityRef(2)),
            F(1.5),
            R(EntityRef(3)),
            R(EntityRef(4)),
            word("forward"),
            int(7),
            word("unknown"),
        ];
        let Some(Entity::Edge(edge)) = decode(&raw("edge", five.clone()), &text(500)).unwrap()
        else {
            panic!()
        };
        assert_eq!(
            (
                edge.start_parameter,
                edge.end_parameter,
                edge.convexity.as_deref()
            ),
            (Some(0.), Some(1.5), Some("unknown"))
        );
        // A binary NaN parameter is absent (data before 500 in the binary
        // layout); an infinity is refused, and text has no NaN.
        let binary = Dialect::binary(AcisContainer::Sab, 600).unwrap();
        let edge_values = |start: f64, end: f64| {
            vec![
                R(EntityRef(1)),
                F(start),
                R(EntityRef(2)),
                F(end),
                R(EntityRef(3)),
                R(EntityRef(4)),
                AcisValue::Bytes(vec![crate::values::FALSE_TAG]),
                word("unknown"),
            ]
        };
        let Some(Entity::Edge(edge)) =
            decode(&raw("edge", edge_values(f64::NAN, f64::NAN)), &binary).unwrap()
        else {
            panic!()
        };
        assert_eq!((edge.start_parameter, edge.end_parameter), (None, None));
        let Some(Entity::Edge(edge)) =
            decode(&raw("edge", edge_values(0., 1.5)), &binary).unwrap()
        else {
            panic!()
        };
        assert_eq!((edge.start_parameter, edge.end_parameter), (Some(0.), Some(1.5)));
        assert!(decode(&raw("edge", edge_values(f64::NAN, f64::INFINITY)), &binary).is_err());
        let mut text_nan = five.clone();
        text_nan[3] = F(f64::NAN);
        assert!(decode(&raw("edge", text_nan), &text(700)).is_err());
        // Format 500 may end after the sense; format 600 may not.
        let short = raw("edge", five[..7].to_vec());
        assert!(decode(&short, &text(500)).unwrap().is_some());
        assert!(decode(&short, &text(600)).is_err());

        let mut face = refs(&[-1, 2, 3, -1, 5]);
        face.extend([word("reversed"), word("double"), word("in")]);
        let Some(Entity::Face(entity)) = decode(&raw("face", face.clone()), &text(400)).unwrap()
        else {
            panic!()
        };
        assert_eq!(
            (entity.reversed, entity.double_sided, entity.containment_in),
            (true, true, Some(true))
        );
        // A tail is kept only where the family writes one.
        face.extend([word("F"), word("F")]);
        assert!(decode(&raw("face", face), &text(400)).is_err());
    }

    #[test]
    fn vertex_and_coedge_gates_belong_to_the_shapemanager_family() {
        let coedge = |selector: Option<i64>| {
            let mut values = refs(&[-1, 1, 2, 3, 4]);
            values.push(word("forward"));
            values.push(R(EntityRef(5)));
            values.extend(selector.map(int));
            values.push(R(EntityRef(-1)));
            raw("coedge", values)
        };
        assert!(decode(&coedge(None), &text(21500)).unwrap().is_some());
        assert!(decode(&coedge(None), &text(21800)).is_err());
        assert!(decode(&coedge(Some(0)), &text(21800)).unwrap().is_some());
        let error = decode(&coedge(Some(1)), &text(22700)).unwrap_err();
        assert_eq!(error.message, "unsupported coedge selector");
        // ACIS 3100 text has neither field: its numbers are above 21800 only
        // in the other family.
        let mut later = coedge(None);
        later.values.insert(0, int(0));
        assert!(decode(&later, &text(3100)).unwrap().is_some());

        let vertex = |flag: Option<i64>| {
            let mut values = refs(&[-1, 1]);
            values.extend(flag.map(int));
            values.push(R(EntityRef(2)));
            raw("vertex", values)
        };
        assert!(decode(&vertex(None), &text(20800)).unwrap().is_some());
        assert!(decode(&vertex(Some(1)), &text(21200)).unwrap().is_some());
        let error = decode(&vertex(None), &text(21200)).unwrap_err();
        assert_eq!(
            (error.position, error.message.as_str()),
            (2, "expected integer")
        );
    }

    #[test]
    fn analytic_geometry_reads_ranges_and_numeric_flags_by_format() {
        let numbers = |values: &[f64]| values.iter().map(|v| F(*v)).collect::<Vec<_>>();
        // 105: no range and a numeric chart flag. 106: ranges.
        let mut plane = numbers(&[0., 0., 0., 0., 0., 1., 1., 0., 0.]);
        plane.push(int(1));
        let Some(Entity::PlaneSurface(entity)) =
            decode(&raw("plane-surface", plane.clone()), &text(105)).unwrap()
        else {
            panic!()
        };
        assert!(entity.reverse_v && entity.u_range.is_none());
        plane.extend([word("I"), word("I"), word("F"), F(2.), word("I")]);
        let Some(Entity::PlaneSurface(entity)) =
            decode(&raw("plane-surface", plane), &text(106)).unwrap()
        else {
            panic!()
        };
        assert_eq!(
            entity.v_range,
            Some(ParameterRange {
                lower: Some(2.),
                upper: None
            })
        );
        // A cone without the scale takes the magnitude of its major axis.
        let mut cone = numbers(&[0., 0., 0., 0., 0., 1., 2., 0., 0., 1.]);
        cone.extend([word("I"), word("I"), F(0.), F(1.), word("forward")]);
        cone.extend((0..4).map(|_| word("I")));
        let Some(Entity::ConeSurface(entity)) =
            decode(&raw("cone-surface", cone.clone()), &text(400)).unwrap()
        else {
            panic!()
        };
        assert_eq!((entity.parameter_scale, entity.reference_radius), (2., 2.));
        cone.insert(14, F(3.));
        let Some(Entity::ConeSurface(entity)) =
            decode(&raw("cone-surface", cone), &text(600)).unwrap()
        else {
            panic!()
        };
        assert_eq!((entity.parameter_scale, entity.reference_radius), (3., 2.));
        // A transform has no pattern, and its flags may be numbers.
        let mut transform = vec![int(1), int(0), int(0), int(0), int(1), int(0)];
        transform.extend([int(0), int(0), int(1), int(10), int(20), int(30), int(1)]);
        transform.extend([word("rotate"), int(0), word("no_shear")]);
        let Some(Entity::Transform(entity)) =
            decode(&raw("transform", transform), &text(1600)).unwrap()
        else {
            panic!()
        };
        assert_eq!(
            (
                entity.rotated,
                entity.reflected,
                entity.sheared,
                entity.scale
            ),
            (true, false, false, 1.)
        );
        assert_eq!(entity.matrix_values[9..], [10., 20., 30.]);
        assert_eq!(decode(&raw("future", vec![]), &text(700)).unwrap(), None);
    }
}
