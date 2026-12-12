use super::*;

fn word(out: &mut Vec<u8>, value: i64, width: usize) {
    out.extend_from_slice(&value.to_le_bytes()[..width]);
}
fn name(out: &mut Vec<u8>, value: &str) {
    out.extend_from_slice(&[13, value.len() as u8]);
    out.extend_from_slice(value.as_bytes());
}
fn fixture(width: usize, flags: i64, extra: Option<(&str, Vec<u8>)>) -> Vec<u8> {
    let mut out = if width == 4 {
        b"ASM BinaryFile4".to_vec()
    } else {
        b"ASM BinaryFile8".to_vec()
    };
    for n in [23200, 0, 0, flags] {
        word(&mut out, n, width);
    }
    for text in ["test", "ASM", "date"] {
        out.extend_from_slice(&[7, text.len() as u8]);
        out.extend_from_slice(text.as_bytes());
    }
    for n in [1.0_f64, 1e-6, 1e-10] {
        out.push(6);
        out.extend_from_slice(&n.to_le_bytes());
    }
    name(&mut out, "asmheader");
    out.push(12);
    word(&mut out, -1, width);
    out.push(4);
    word(&mut out, -1, width);
    out.push(17);
    if let Some((kind, fields)) = extra {
        name(&mut out, kind);
        out.push(12);
        word(&mut out, -1, width);
        out.push(4);
        word(&mut out, -1, width);
        out.extend(fields);
        out.push(17);
    }
    name(&mut out, "End-of-ASM-data");
    out
}
fn parse(data: &[u8]) -> Result<SabDocument> {
    parse_sab(data, "test-domain", &SabLimits::default())
}

#[test]
fn four_and_eight_byte_words_preserve_source_and_signed_values() {
    for width in [4, 8] {
        let value = if width == 8 {
            i64::MIN + 7
        } else {
            i32::MIN as i64 + 7
        };
        let mut fields = vec![4];
        word(&mut fields, value, width);
        fields.push(12);
        word(&mut fields, 0, width);
        let data = fixture(width, 0, Some(("future-attribute", fields)));
        let doc = parse(&data).unwrap();
        assert_eq!(doc.header.integer_width, width as u8);
        let raw = doc.model.entities()[1].raw();
        let span = raw.source.as_ref().unwrap();
        assert_eq!(
            raw.raw_data.as_deref(),
            Some(&data[span.start_offset..span.end_offset])
        );
        assert_eq!(
            raw.values,
            vec![
                AcisValue::Integer(value.into()),
                AcisValue::Reference(EntityRef(0))
            ]
        );
        assert!(raw.record.is_none());
    }
}
#[test]
fn every_truncation_without_history_is_rejected() {
    let data = fixture(4, 0, None);
    for end in 0..data.len() {
        assert!(parse(&data[..end]).is_err(), "accepted prefix {end}");
    }
    let mut trailing = data.clone();
    trailing.push(0);
    assert!(parse(&trailing).is_err());
    let mut unknown = data;
    unknown[15..19].copy_from_slice(&30000i32.to_le_bytes());
    assert!(parse(&unknown).unwrap_err().message.contains("unsupported"));
}
#[test]
fn asm_save_versions_form_a_band_and_unseen_ones_are_marked() {
    let data = fixture(4, 0, None);
    let unverified = |document: &SabDocument| {
        document
            .model
            .diagnostics()
            .iter()
            .filter(|d| d.code == "version.unverified")
            .count()
    };
    for version in ASM_SAVE_VERSIONS {
        let mut admitted = data.clone();
        admitted[15..19].copy_from_slice(&(version as i32).to_le_bytes());
        let document = parse(&admitted).unwrap();
        assert_eq!(document.header.save_version as i64, version);
        assert_eq!(unverified(&document), 0, "{version}");
    }
    assert_eq!(
        ASM_SAVE_VERSIONS,
        [22000, 22200, 22300, 22400, 22500, 22600, 22700, 22800, 22900, 23000, 23100, 23200]
    );
    // A number of the band that was not read from a file is read with the
    // layouts of its neighbours, and the model says so.
    for version in [22100_i32, 22801, 23001, 23300, 29999] {
        let mut marked = data.clone();
        marked[15..19].copy_from_slice(&version.to_le_bytes());
        let document = parse(&marked).unwrap();
        assert_eq!(unverified(&document), 1, "{version}");
        assert!(document.model.diagnostics()[0]
            .message
            .contains(&version.to_string()));
    }
    // The other container's numbers and numbers outside the band are refused.
    for version in [-1_i32, 700, 20800, 21900, 30000] {
        let mut refused = data.clone();
        refused[15..19].copy_from_slice(&version.to_le_bytes());
        let message = parse(&refused).unwrap_err().message;
        assert!(
            message.contains(&format!("unsupported SAB save version {version}")),
            "{message}"
        );
    }
}
#[test]
fn acis_binaryfile_save_versions_form_two_bands() {
    assert_eq!(SAB_SAVE_VERSIONS, [400, 700, 20800, 21200, 21500, 21800]);
    let mut data = fixture(4, 0, None);
    data[..15].copy_from_slice(b"ACIS BinaryFile");
    let unverified = |data: &[u8]| {
        parse(data)
            .unwrap()
            .model
            .diagnostics()
            .iter()
            .filter(|d| d.code == "version.unverified")
            .count()
    };
    for version in [20800_i32, 21200, 21500, 21800] {
        data[15..19].copy_from_slice(&version.to_le_bytes());
        assert_eq!(parse(&data).unwrap().header.save_version, version as u32);
        assert_eq!(unverified(&data), 0, "{version}");
    }
    for version in [20900_i32, 21300, 21700, 21900] {
        data[15..19].copy_from_slice(&version.to_le_bytes());
        assert_eq!(unverified(&data), 1, "{version}");
    }
    // ASM numbers belong to the other container; the binary form of ACIS
    // 1100 and later, and formats before 400, are not read.
    for version in [105_i32, 1100, 3100, 20700, 22000, 22300] {
        data[15..19].copy_from_slice(&version.to_le_bytes());
        let message = parse(&data).unwrap_err().message;
        assert!(
            message.contains(&format!("unsupported SAB save version {version}")),
            "{message}"
        );
    }
}
#[test]
fn formats_before_the_shapemanager_branch_have_no_header_record() {
    // ACIS 4.0 and 7.0: no asmheader record; an entity id and a pattern from
    // 7.0 on. The stream may hold nothing but its end marker.
    let stream = |version: i32, records: &[(&str, Vec<u8>)]| {
        let mut out = b"ACIS BinaryFile".to_vec();
        for n in [version as i64, 0, 0, 0] {
            word(&mut out, n, 4);
        }
        for text in ["test", "ACIS", "date"] {
            out.extend_from_slice(&[7, text.len() as u8]);
            out.extend_from_slice(text.as_bytes());
        }
        for n in [25.4_f64, 1e-6, 1e-10] {
            out.push(6);
            out.extend_from_slice(&n.to_le_bytes());
        }
        for (kind, fields) in records {
            name(&mut out, kind);
            out.extend(fields);
            out.push(17);
        }
        for part in ["End", "of", "ACIS"] {
            out.extend_from_slice(&[14, part.len() as u8]);
            out.extend_from_slice(part.as_bytes());
        }
        name(&mut out, "data");
        out
    };
    let reference = |out: &mut Vec<u8>, index: i64| {
        out.push(12);
        word(out, index, 4);
    };
    for version in [400, 700] {
        let empty = parse(&stream(version, &[])).unwrap();
        assert!(empty.model.is_empty());
        assert_eq!(empty.model.metadata().units_mm, Some(25.4));
        assert!(empty.model.diagnostics().is_empty());
    }
    // A unit of -1 is no unit: the header keeps the number, the model has
    // none and says so.
    let mut unset = stream(400, &[]);
    let at = unset
        .windows(8)
        .position(|w| w == 25.4_f64.to_le_bytes())
        .unwrap();
    unset[at..at + 8].copy_from_slice(&(-1.0_f64).to_le_bytes());
    let document = parse(&unset).unwrap();
    assert_eq!(document.header.scale, -1.0);
    assert_eq!(document.model.metadata().units_mm, None);
    assert_eq!(document.model.diagnostics()[0].code, "units.unset");
    // 400: attribute, lump, wire, transform.
    let mut body = Vec::new();
    for index in [-1, 1, -1, -1] {
        reference(&mut body, index);
    }
    let mut lump = Vec::new();
    for index in [-1, -1, -1, 0] {
        reference(&mut lump, index);
    }
    let old = parse(&stream(
        400,
        &[("body", body.clone()), ("lump", lump.clone())],
    ))
    .unwrap();
    let Entity::Body(entity) = &old.model.entities()[0] else {
        panic!()
    };
    assert_eq!((entity.lump, entity.pattern), (EntityRef(1), NULL_REF));
    assert!(entity.raw.entity_id.is_none());
    assert!(matches!(old.model.entities()[1], Entity::Lump(_)));
    // 700: attribute, id, pattern, lump, wire, transform.
    let with_id = |fields: &[u8]| {
        let mut out = fields[..5].to_vec();
        out.push(4);
        word(&mut out, 7, 4);
        reference(&mut out, -1);
        out.extend_from_slice(&fields[5..]);
        out
    };
    let seven = parse(&stream(
        700,
        &[("body", with_id(&body)), ("lump", with_id(&lump))],
    ))
    .unwrap();
    let Entity::Body(entity) = &seven.model.entities()[0] else {
        panic!()
    };
    assert_eq!(
        (entity.lump, entity.raw.entity_id.clone()),
        (EntityRef(1), Some(7.into()))
    );
    // The 400 records are not the 700 layout: the id is missing.
    assert!(parse(&stream(700, &[("body", body)])).is_err());
    // A ShapeManager stream still needs its header record.
    assert!(parse(&stream(20800, &[]))
        .unwrap_err()
        .message
        .contains("asmheader"));
}
#[test]
fn vertex_and_coedge_fields_follow_the_save_version() {
    // vertex: pattern, edge, [flag from 21200 on], point.
    // coedge: pattern, next, previous, partner, edge, sense, loop,
    //         [selector from 21800 on], pcurve.
    let reference = |out: &mut Vec<u8>| {
        out.push(12);
        word(out, -1, 4);
    };
    let integer = |out: &mut Vec<u8>| {
        out.push(4);
        word(out, 0, 4);
    };
    let vertex = |with_flag: bool| {
        let mut fields = Vec::new();
        reference(&mut fields);
        reference(&mut fields);
        if with_flag {
            integer(&mut fields);
        }
        reference(&mut fields);
        fields
    };
    let coedge = |with_selector: bool| {
        let mut fields = Vec::new();
        for _ in 0..5 {
            reference(&mut fields);
        }
        fields.push(11);
        reference(&mut fields);
        if with_selector {
            integer(&mut fields);
        }
        reference(&mut fields);
        fields
    };
    let typed = |version: i64, kind: &str, fields: Vec<u8>| {
        let mut data = fixture(4, 0, Some((kind, fields)));
        data[..15].copy_from_slice(b"ACIS BinaryFile");
        data[15..19].copy_from_slice(&(version as i32).to_le_bytes());
        let document = parse(&data).unwrap();
        !matches!(document.model.entities()[1], Entity::Raw(_))
    };
    for (version, flag, selector) in [
        (20800, false, false),
        (21200, true, false),
        (21500, true, false),
        (21800, true, true),
    ] {
        assert!(typed(version, "vertex", vertex(flag)), "vertex {version}");
        assert!(!typed(version, "vertex", vertex(!flag)), "vertex {version}");
        assert!(
            typed(version, "coedge", coedge(selector)),
            "coedge {version}"
        );
        assert!(
            !typed(version, "coedge", coedge(!selector)),
            "coedge {version}"
        );
    }
}
#[test]
fn unknown_tags_bad_lengths_and_unbalanced_scopes_fail() {
    for fields in [
        vec![255],
        vec![16],
        vec![15],
        vec![9, 255, 255, 255, 255],
        vec![7, 3, 255, 255],
    ] {
        assert!(parse(&fixture(4, 0, Some(("future", fields)))).is_err());
    }
}
#[test]
fn string_values_outside_utf8_keep_their_bytes() {
    // A note typed on a machine whose code page is not UTF-8: the two high
    // bytes are one character in code page 932 and no character in UTF-8.
    let note = [b'M', 0x82, 0xcb];
    for width in [4, 8] {
        let mut fields = vec![7, 3];
        fields.extend(note);
        fields.extend([8, 3, 0]);
        fields.extend(note);
        for tag in [9, 18] {
            fields.push(tag);
            word(&mut fields, 3, width);
            fields.extend(note);
        }
        fields.extend([7, 2, b'o', b'k']);
        let data = fixture(width, 0, Some(("future-attrib", fields.clone())));
        let doc = parse(&data).unwrap();
        let raw = doc.model.entities()[1].raw();
        // Each undecoded value is its whole token, so the record can be put
        // back together from its values; the decodable neighbour is a string.
        let tokens: Vec<u8> = raw.values[..4]
            .iter()
            .flat_map(|value| match value {
                AcisValue::Bytes(bytes) => bytes.clone(),
                other => panic!("expected the token bytes, got {other:?}"),
            })
            .collect();
        assert_eq!(tokens, fields[..fields.len() - 4]);
        assert_eq!(raw.values[4], AcisValue::String("ok".into()));
        assert_eq!(raw.values.len(), 5);
        let span = raw.source.as_ref().unwrap();
        assert_eq!(
            raw.raw_data.as_deref(),
            Some(&data[span.start_offset..span.end_offset])
        );
        let found: Vec<_> = doc
            .model
            .diagnostics()
            .iter()
            .filter(|d| d.code == "sab.string_not_utf8")
            .collect();
        assert_eq!(found.len(), 1);
        assert!(
            found[0]
                .message
                .starts_with("4 string values are not UTF-8"),
            "{}",
            found[0].message
        );
    }
    let one = fixture(4, 0, Some(("future-attrib", vec![7, 2, 0x82, 0xcb])));
    let doc = parse(&one).unwrap();
    assert!(doc
        .model
        .diagnostics()
        .iter()
        .any(|d| d.message.starts_with("1 string value is not UTF-8")));
    // Plain files say nothing.
    let plain = parse(&fixture(
        4,
        0,
        Some(("future-attrib", vec![7, 2, b'o', b'k'])),
    ))
    .unwrap();
    assert!(plain
        .model
        .diagnostics()
        .iter()
        .all(|d| d.code != "sab.string_not_utf8"));
}
#[test]
fn identifiers_must_be_utf8_and_header_strings_keep_their_bytes() {
    let data = fixture(4, 0, Some(("future", vec![])));
    let at = |needle: &[u8]| {
        data.windows(needle.len())
            .position(|w| w == needle)
            .unwrap()
    };
    // Record identifier.
    let mut record = data.clone();
    record[at(b"future")] = 0xff;
    assert!(parse(&record)
        .unwrap_err()
        .message
        .contains("invalid UTF-8"));
    // Header string (the product name): a writer stores it in its own code
    // page. The bytes are kept one to one and the model says so.
    let mut header = data.clone();
    header[at(b"test")] = 0xff;
    let document = parse(&header).unwrap();
    assert_eq!(document.header.product_id, "\u{ff}est");
    assert!(document
        .model
        .diagnostics()
        .iter()
        .any(|d| d.code == "sab.string_not_utf8"));
    // The size limit applies to a value whatever its bytes are.
    let limits = SabLimits {
        max_string_bytes: 2,
        ..SabLimits::default()
    };
    let long = fixture(4, 0, Some(("future", vec![7, 3, 0x82, 0xcb, 0x82])));
    let message = parse_sab(&long, "test-domain", &limits)
        .unwrap_err()
        .message;
    assert!(message.contains("string exceeds limit"), "{message}");
}
#[test]
fn references_cannot_resolve_into_opaque_history() {
    let mut ref_one = vec![12];
    word(&mut ref_one, 2, 4);
    let mut data = fixture(4, 1, Some(("future", ref_one)));
    let end = data.len() - 17;
    data.truncate(end);
    name(&mut data, "delta_state");
    data.extend_from_slice(b"opaque history");
    assert!(parse(&data).is_err());
    let mut data = fixture(4, 1, None);
    data.truncate(data.len() - 17);
    name(&mut data, "delta_state");
    data.extend_from_slice(b"opaque history");
    let doc = parse(&data).unwrap();
    assert!(doc.history.is_some());
    assert_eq!(doc.model.entities().len(), 2);
    data[27..31].copy_from_slice(&0u32.to_le_bytes());
    assert!(parse(&data).is_err());
}
#[test]
fn byte_record_token_string_and_depth_limits_are_enforced() {
    let data = fixture(4, 0, None);
    for limits in [
        SabLimits {
            max_bytes: data.len() - 1,
            ..Default::default()
        },
        SabLimits {
            max_records: 0,
            ..Default::default()
        },
        SabLimits {
            max_tokens: 1,
            ..Default::default()
        },
        SabLimits {
            max_string_bytes: 1,
            ..Default::default()
        },
    ] {
        assert!(parse_sab(&data, "test", &limits).is_err());
    }
    let deep = fixture(4, 0, Some(("future", vec![15, 15, 16, 16])));
    assert!(parse_sab(
        &deep,
        "test",
        &SabLimits {
            max_depth: 1,
            ..Default::default()
        }
    )
    .is_err());
    assert!(parse_sab(
        &data,
        "test",
        &SabLimits {
            max_records: 1,
            ..Default::default()
        }
    )
    .is_ok());
}
#[test]
fn schema_extensions_remain_raw_instead_of_being_silently_ignored() {
    let mut fields = vec![12];
    word(&mut fields, -1, 4);
    fields.push(19);
    for n in [1.0_f64, 2.0, 3.0] {
        fields.extend_from_slice(&n.to_le_bytes());
    }
    let doc = parse(&fixture(4, 0, Some(("point", fields.clone())))).unwrap();
    assert!(matches!(doc.model.entities()[1], Entity::Point(_)));
    fields.push(11);
    let doc = parse(&fixture(4, 0, Some(("point", fields)))).unwrap();
    assert!(matches!(doc.model.entities()[1], Entity::Raw(_)));
    assert!(doc
        .model
        .diagnostics()
        .iter()
        .any(|d| d.code == "sab.entity_schema_unsupported"));
}

fn real(fields: &mut Vec<u8>, x: f64) {
    fields.push(6);
    fields.extend_from_slice(&x.to_le_bytes());
}
fn vector(fields: &mut Vec<u8>, xyz: [f64; 3]) {
    fields.push(19);
    for x in xyz {
        fields.extend_from_slice(&x.to_le_bytes());
    }
}
#[test]
fn analytic_sab_fields_preserve_scale_signed_radius_and_all_bytes() {
    for width in [4, 8] {
        let mut prefix = vec![12];
        word(&mut prefix, -1, width);
        let mut cone = prefix.clone();
        for v in [[0., 0., 0.], [0., 0., 1.], [4., 0., 0.]] {
            vector(&mut cone, v);
        }
        real(&mut cone, 0.5);
        cone.extend([11, 11]);
        for x in [0.6, -0.8, 13.] {
            real(&mut cone, x);
        }
        cone.extend([11; 5]);
        let parsed = parse(&fixture(width, 0, Some(("cone-surface", cone.clone())))).unwrap();
        let Entity::ConeSurface(e) = &parsed.model.entities()[1] else {
            panic!("cone not decoded")
        };
        assert_eq!(
            (e.reference_radius, e.parameter_scale, e.cos_half_angle),
            (4., 13., -0.8)
        );
        assert_eq!(e.evaluate(0., 5.).unwrap(), Vec3::from((7., 0., -4.)));
        cone.push(11);
        assert!(matches!(
            parse(&fixture(width, 0, Some(("cone-surface", cone))))
                .unwrap()
                .model
                .entities()[1],
            Entity::Raw(_)
        ));
        let mut sphere = prefix.clone();
        vector(&mut sphere, [1., 2., 3.]);
        real(&mut sphere, -2.);
        vector(&mut sphere, [1., 0., 0.]);
        vector(&mut sphere, [0., 0., 1.]);
        sphere.extend([11; 5]);
        let doc = parse(&fixture(width, 0, Some(("sphere-surface", sphere)))).unwrap();
        let Entity::SphereSurface(e) = &doc.model.entities()[1] else {
            panic!("sphere not decoded")
        };
        assert_eq!(e.radius, -2.);
        assert_eq!(e.pole, Vec3::from((0., 0., 1.)));
        assert_eq!(e.evaluate(0., 0.).unwrap(), Vec3::from((3., 2., 3.)));
        let mut torus = prefix;
        vector(&mut torus, [0., 0., 0.]);
        vector(&mut torus, [0., 0., 1.]);
        real(&mut torus, 4.);
        real(&mut torus, -1.);
        vector(&mut torus, [1., 0., 0.]);
        torus.extend([11; 5]);
        let doc = parse(&fixture(width, 0, Some(("torus-surface", torus)))).unwrap();
        let Entity::TorusSurface(e) = &doc.model.entities()[1] else {
            panic!("torus not decoded")
        };
        assert_eq!(e.minor_radius, -1.);
        assert_eq!(e.evaluate(0., 0.).unwrap(), Vec3::from((5., 0., 0.)));
    }
}

// Independently specified quadratic rational quarter-circle, embedded profile
// 22601. These are synthetic wire-format tests, not native vendor oracles.
fn explicit_curve_values() -> Vec<AcisValue> {
    use AcisValue::{Bytes as B, Float as F, Integer as I, Reference as R, String as S};
    vec![
        R(EntityRef(-1)),
        B(vec![11]),
        B(vec![15]),
        S("exact_int_cur".into()),
        I(22601.into()),
        I(0.into()),
        S("nurbs".into()),
        I(2.into()),
        I(0.into()),
        I(2.into()),
        F(0.),
        I(2.into()),
        F(1.),
        I(2.into()),
        F(1.),
        F(0.),
        F(0.),
        F(1.),
        F(1.),
        F(1.),
        F(0.),
        F(0.5_f64.sqrt()),
        F(0.),
        F(1.),
        F(0.),
        F(1.),
        F(0.),
        S("null_surface".into()),
        S("null_surface".into()),
        S("nullbs".into()),
        S("nullbs".into()),
        B(vec![11]),
        B(vec![11]),
        I(0.into()),
        I(0.into()),
        I(0.into()),
        I(0.into()),
        B(vec![10]),
        F(1.),
        B(vec![10]),
        F(0.),
        I(0.into()),
        I(0.into()),
        B(vec![16]),
        B(vec![10]),
        F(0.),
        B(vec![10]),
        F(1.),
    ]
}

#[test]
fn subtype_alias_uses_nested_definition_and_its_own_envelope() {
    use AcisValue::{Bytes as B, Float as F, Integer as I, Reference as R, String as S};
    let direct = explicit_curve_values();
    let end = direct.iter().position(|v| *v == B(vec![16])).unwrap() + 1;
    let mut owner = RawEntity::new(0, "pcurve");
    owner.values = vec![
        R(EntityRef(-1)),
        I(0.into()),
        B(vec![11]),
        B(vec![15]),
        S("exp_par_cur".into()),
    ];
    owner.values.extend_from_slice(&direct[2..end]);
    owner.values.push(B(vec![16]));
    let mut alias = RawEntity::new(1, "intcurve-curve");
    alias.values = vec![
        R(EntityRef(-1)),
        B(vec![11]),
        B(vec![15]),
        S("ref".into()),
        I(1.into()),
        B(vec![16]),
        B(vec![10]),
        F(0.2),
        B(vec![10]),
        F(0.8),
    ];
    alias.raw_data = Some(vec![1, 2, 3]);
    let model = AcisModel::new(
        AcisMetadata {
            save_version: Some(22700.into()),
            ..Default::default()
        },
        vec![Entity::Raw(owner), Entity::Raw(alias.clone())],
        vec![],
    )
    .unwrap();
    let resolved = crate::subtypes::SubtypeResolver::new(std::sync::Arc::new(model.clone()))
        .resolve(alias.index)
        .unwrap()
        .unwrap();
    assert_eq!(resolved.definition.index, 1);
    assert_eq!(resolved.definition.parent, Some(0));
    let Entity::BSplineCurve(curve) = resolved.geometry else {
        panic!()
    };
    assert_eq!(curve.raw, alias);
    assert_eq!(curve.parameter_range.unwrap().lower, Some(0.2));
    let p = curve.evaluate(0.5).unwrap();
    assert!((p.x - 0.5_f64.sqrt()).abs() < 1e-12);
    assert!((p.y - 0.5_f64.sqrt()).abs() < 1e-12);
    let mut reversed = alias.clone();
    reversed.values[1] = B(vec![10]);
    let mut wrong_kind = alias.clone();
    wrong_kind.type_name = "spline-surface".into();
    let mut wrong_target = alias;
    wrong_target.values[4] = I(0.into());
    for bad in [reversed, wrong_kind, wrong_target] {
        let bad_model = AcisModel::new(
            model.metadata().clone(),
            vec![model.entities()[0].clone(), Entity::Raw(bad)],
            vec![],
        )
        .unwrap();
        assert!(
            crate::subtypes::SubtypeResolver::new(std::sync::Arc::new(bad_model))
                .resolve(1)
                .is_err()
        );
    }
}
fn encode_values(values: &[AcisValue], width: usize) -> Vec<u8> {
    let mut bytes = Vec::new();
    for value in values {
        match value {
            AcisValue::Reference(v) => {
                bytes.push(12);
                word(&mut bytes, v.0, width);
            }
            AcisValue::Integer(v) => {
                bytes.push(4);
                word(&mut bytes, v.to_string().parse().unwrap(), width);
            }
            AcisValue::Float(v) => {
                bytes.push(6);
                bytes.extend_from_slice(&v.to_le_bytes());
            }
            AcisValue::String(s) => {
                bytes.extend_from_slice(&[7, s.len() as u8]);
                bytes.extend_from_slice(s.as_bytes());
            }
            AcisValue::Bytes(b) => bytes.extend_from_slice(b),
            _ => panic!("unsupported test value"),
        }
    }
    bytes
}
fn explicit_fixture(values: &[AcisValue], width: usize, version: i64) -> Vec<u8> {
    let mut data = fixture(
        width,
        0,
        Some(("intcurve-curve", encode_values(values, width))),
    );
    data[15..15 + width].copy_from_slice(&version.to_le_bytes()[..width]);
    data
}
#[test]
fn explicit_asm_curve_preserves_bytes_and_matches_rational_circle() {
    for width in [4, 8] {
        let values = explicit_curve_values();
        let data = explicit_fixture(&values, width, 22700);
        let model = parse(&data).unwrap().model;
        let Entity::BSplineCurve(curve) = &model.entities()[1] else {
            panic!("not decoded")
        };
        assert_eq!(curve.raw.values, values);
        let span = curve.raw.source.as_ref().unwrap();
        assert_eq!(
            curve.raw.raw_data.as_deref(),
            Some(&data[span.start_offset..span.end_offset])
        );
        for t in [0., 0.1, 0.5, 0.9, 1.] {
            let p = curve.evaluate(t).unwrap();
            assert!((p.x.hypot(p.y) - 1.).abs() < 1e-12);
        }
        assert!((curve.evaluate(0.5).unwrap().x - 0.5_f64.sqrt()).abs() < 1e-12);
        assert_eq!(curve.multiplicities, vec![3, 3]);
        assert!(curve.evaluate(-0.1).is_err());
        assert!(curve.evaluate(f64::NAN).is_err());
    }
}
#[test]
fn unqualified_explicit_spline_records_stay_raw_with_source_diagnostics() {
    let base = explicit_curve_values();
    let mut cases = vec![];
    for (index, value) in [
        (1, AcisValue::Bytes(vec![10])),
        // An embedded subtype version above the container's save version.
        (4, AcisValue::Integer(22701.into())),
        (5, AcisValue::Integer(1.into())),
        (7, AcisValue::Integer(usize::MAX.into())),
        (8, AcisValue::Integer(2.into())),
        (9, AcisValue::Integer(4097.into())),
        (11, AcisValue::Integer(1000000.into())),
        (21, AcisValue::Float(-1.)),
        (26, AcisValue::Float(0.001)),
        (27, AcisValue::String("plane".into())),
        (41, AcisValue::Integer(1.into())),
    ] {
        let mut v = base.clone();
        v[index] = value;
        cases.push(v);
    }
    // Negative degree instead of usize::MAX is serializable in both word sizes.
    cases[3][7] = AcisValue::Integer((-1).into());
    let mut trailing = base.clone();
    trailing.push(AcisValue::Integer(1.into()));
    cases.push(trailing);
    for values in cases {
        let model = parse(&explicit_fixture(&values, 8, 22700)).unwrap().model;
        assert!(matches!(&model.entities()[1],Entity::Raw(raw) if raw.values==values));
        assert!(model
            .diagnostics()
            .iter()
            .any(|d| d.code == "sab.entity_schema_unsupported"));
    }
    // Embedded 22601 exceeds an older container's save version: raw, not an error.
    let old = parse(&explicit_fixture(&base, 4, 22600)).unwrap();
    assert!(matches!(old.model.entities()[1], Entity::Raw(_)));
    // The same explicit grammar decodes in every accepted container when the
    // embedded version fits (Inventor's ASM 22000 writes exact_int_cur 22000).
    let mut early = base.clone();
    early[4] = AcisValue::Integer(22000.into());
    let early = parse(&explicit_fixture(&early, 4, 22000)).unwrap();
    assert!(matches!(early.model.entities()[1], Entity::BSplineCurve(_)));
    for length in 0..base.len() {
        let raw = RawEntity {
            values: base[..length].to_vec(),
            ..RawEntity::new(0, "intcurve-curve")
        };
        assert!(
            !matches!(crate::asm_nurbs::decode(&raw, 22700), Ok(Some(_))),
            "accepted prefix {length}"
        );
    }
}

#[test]
fn explicit_asm_surface_decodes_tensor_order_and_refuses_trailer_changes() {
    use AcisValue::{Bytes as B, Float as F, Integer as I, Reference as R, String as S};
    let mut values = vec![
        R(EntityRef(-1)),
        B(vec![11]),
        B(vec![15]),
        S("exact_spl_sur".into()),
        I(22601.into()),
        I(0.into()),
        S("nurbs".into()),
        I(1.into()),
        I(1.into()),
        I(0.into()),
        I(0.into()),
        I(0.into()),
        I(0.into()),
        I(2.into()),
        I(2.into()),
    ];
    for _ in 0..2 {
        values.extend([F(0.), I(1.into()), F(1.), I(1.into())]);
    }
    for p in [
        [0., 0., 0., 1.],
        [2., 0., 0., 2.],
        [0., 3., 0., 1.],
        [2., 3., 4., 2.],
    ] {
        values.extend(p.map(F));
    }
    values.push(F(0.));
    for _ in 0..6 {
        values.push(I(0.into()));
    }
    values.push(B(vec![11]));
    for _ in 0..2 {
        values.extend([B(vec![10]), F(1.), B(vec![10]), F(0.)]);
    }
    values.extend([
        I(0.into()),
        B(vec![16]),
        B(vec![11]),
        B(vec![11]),
        B(vec![11]),
        B(vec![11]),
    ]);
    for width in [4, 8] {
        let mut data = fixture(
            width,
            0,
            Some(("spline-surface", encode_values(&values, width))),
        );
        data[15..15 + width].copy_from_slice(&22700_i64.to_le_bytes()[..width]);
        let doc = parse(&data).unwrap();
        let Entity::BSplineSurface(s) = &doc.model.entities()[1] else {
            panic!("not decoded")
        };
        assert_eq!(s.raw.values, values);
        for (u, v) in [(0., 0.), (1., 1.), (0.2, 0.7)] {
            let p = s.evaluate(u, v).unwrap();
            let a = 2. * u / (1. + u);
            assert!(
                (p.x - 2. * a).abs() < 1e-12
                    && (p.y - 3. * v).abs() < 1e-12
                    && (p.z - 4. * a * v).abs() < 1e-12
            );
        }
    }
    let raw = RawEntity {
        values: values.clone(),
        ..RawEntity::new(0, "spline-surface")
    };
    for length in 0..values.len() {
        let mut truncated = raw.clone();
        truncated.values.truncate(length);
        assert!(!matches!(
            crate::asm_nurbs::decode(&truncated, 22700),
            Ok(Some(_))
        ));
    }
    let mut future = raw.clone();
    future.values.push(I(1.into()));
    assert!(crate::asm_nurbs::decode(&future, 22700).is_err());
    let mut finite = raw.clone();
    let index = finite.values.len() - 4;
    finite.values.splice(index..index + 1, [B(vec![10]), F(0.)]);
    let Some(Entity::BSplineSurface(surface)) = crate::asm_nurbs::decode(&finite, 22700).unwrap()
    else {
        panic!("finite chart not decoded")
    };
    assert_eq!(surface.u_range.unwrap().lower, Some(0.));
    finite.values[index + 1] = F(-0.1);
    assert!(crate::asm_nurbs::decode(&finite, 22700).is_err());
    let mut periodic = raw;
    periodic.values[9] = I(2.into());
    assert!(crate::asm_nurbs::decode(&periodic, 22700).is_err());
}

#[test]
fn transform_records_decode_in_text_and_binary_forms() {
    fn vector(out: &mut Vec<u8>, x: f64, y: f64, z: f64) {
        out.push(20);
        for v in [x, y, z] {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    // ASM binary form: three row vectors, the translation, the scale and the
    // rotate / reflect / shear flags (Inventor's embedded ASM 22000 writes this).
    let mut binary = Vec::new();
    vector(&mut binary, 1., 0., 0.);
    vector(&mut binary, 0., 1., 0.);
    vector(&mut binary, 0., 0., 1.);
    vector(&mut binary, 5., 6., 7.);
    binary.push(6);
    binary.extend_from_slice(&2.0_f64.to_le_bytes());
    binary.extend_from_slice(&[11, 10, 11]);
    // SAT-style text form with the same values.
    let words = b"1 0 0 0 1 0 0 0 1 5 6 7 2 no_rotate reflect no_shear";
    let mut text = vec![7, words.len() as u8];
    text.extend_from_slice(words);
    for fields in [binary.clone(), text] {
        let doc = parse(&fixture(4, 0, Some(("transform", fields)))).unwrap();
        let Entity::Transform(t) = &doc.model.entities()[1] else {
            panic!("transform not decoded")
        };
        assert_eq!(
            t.matrix_values,
            [1., 0., 0., 0., 1., 0., 0., 0., 1., 5., 6., 7.]
        );
        assert_eq!(t.scale, 2.);
        assert_eq!((t.rotated, t.reflected, t.sheared), (false, true, false));
        let p = t.transform_point((1., 1., 1.).into());
        assert_eq!((p.x, p.y, p.z), (7., 8., 9.));
        assert!(!doc
            .model
            .diagnostics()
            .iter()
            .any(|d| d.code == "sab.entity_schema_unsupported"));
    }
    // A short binary record stays raw with a schema diagnostic; the parse succeeds.
    let truncated = binary[..binary.len() - 1].to_vec();
    let doc = parse(&fixture(4, 0, Some(("transform", truncated)))).unwrap();
    assert!(matches!(doc.model.entities()[1], Entity::Raw(_)));
    assert!(doc
        .model
        .diagnostics()
        .iter()
        .any(|d| d.code == "sab.entity_schema_unsupported"));
}
