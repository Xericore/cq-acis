use super::*;

const HEADER_700: &str =
    "700 0 1 0\n@4 Tool @8 ACIS 7.0 @24 Sat Apr 23 14:32:04 2022\n1 1e-06 1e-10\n";

fn parse(text: &str) -> Result<SatDocument> {
    parse_sat(text.as_bytes(), "test-domain", &SatLimits::default())
}
fn kinds(error: &SatError) -> (SatErrorKind, &str) {
    (error.kind, error.message.as_str())
}

#[test]
fn headers_of_every_family_are_read_by_fields_not_by_lines() {
    // Formats below 200: the first line only.
    let header = parse_sat_header(b"105 128 1 0\nbody $-1 #").unwrap();
    assert_eq!(
        (
            header.save_version,
            header.record_count,
            header.entity_count,
            header.flags
        ),
        (105, 128, 1, 0)
    );
    assert_eq!((header.line_count, header.data_offset), (1, 12));
    // Blank lines in front of the header and words after its four numbers
    // are skipped.
    let header = parse_sat_header(b"\r\n  105 128 1 0 extra\nbody $-1 #").unwrap();
    assert_eq!((header.save_version, header.data_offset), (105, 22));
    assert!(header.product_id.is_none() && header.scale.is_none() && header.units_mm().is_none());

    // `@` strings, CR LF line ends.
    let text = "700 0 1 0\r\n@4 Tool @8 ACIS 7.0 @24 Sat Apr 23 14:32:04 2022\r\n1 1e-6 1e-10\r\nbody $-1 #\r\n";
    let header = parse_sat_header(text.as_bytes()).unwrap();
    assert_eq!(header.product_id.as_deref(), Some("Tool"));
    assert_eq!(header.modeler_version.as_deref(), Some("ACIS 7.0"));
    assert_eq!(
        header.creation_date.as_deref(),
        Some("Sat Apr 23 14:32:04 2022")
    );
    assert_eq!(
        (header.scale, header.resabs, header.resnor),
        (Some(1.), Some(1e-6), Some(1e-10))
    );
    assert_eq!(header.line_count, 3);
    assert!(text[header.data_offset..].starts_with("body"));

    // Plain counted strings, and a unit that the writer left unset.
    let text = "400 0 1 0\n4 Tool 8 ACIS 4.0 24 Sat Apr 23 14:32:04 2022\n-1 9.9999999999999995e-07 1e-10\nbody $-1 #\n";
    let header = parse_sat_header(text.as_bytes()).unwrap();
    assert_eq!(header.modeler_version.as_deref(), Some("ACIS 4.0"));
    assert_eq!((header.scale, header.units_mm()), (Some(-1.), None));

    // The header extension of later ACIS formats: `T @n text`, or `F`.
    for (line, extension) in [("T @5 12 34\n", Some("12 34")), ("F\n", None), ("", None)] {
        let text = format!("2700 0 1 0\n4 Tool 8 ACIS 27. 4 date\n1000 1e-06 1e-10\n{line}body $-1 -1 1 $-1 0 $-1 $-1 $-1 F #\n");
        let header = parse_sat_header(text.as_bytes()).unwrap();
        assert_eq!(header.extension.as_deref(), extension, "{line:?}");
        assert!(text[header.data_offset..].starts_with("body"), "{line:?}");
        assert_eq!(header.line_count, 3 + usize::from(!line.is_empty()));
        assert_eq!(header.units_mm(), Some(1000.));
    }

    // The strings and numbers may be spread over lines in another way; the
    // records start after the third tolerance.
    let text = "700 0 1 0\n@1 a\n@1 b @1 c\n25.4 1e-06\n1e-10\nbody $-1 -1 $-1 $-1 $-1 $-1 #\n";
    let header = parse_sat_header(text.as_bytes()).unwrap();
    assert_eq!(header.creation_date.as_deref(), Some("c"));
    assert_eq!((header.scale, header.resnor), (Some(25.4), Some(1e-10)));
    assert!(text[header.data_offset..].starts_with("body"));
    assert_eq!(header.line_count, 5);
}

#[test]
fn malformed_headers_and_other_containers_are_refused() {
    for (data, message) in [
        (&b"700 0 1 0\n"[..], "three-line SAT header is truncated"),
        (
            b"700 0 1 0\n@4 Tool @8",
            "three-line SAT header is truncated",
        ),
        (
            b"700 0 1 0\n@4 Tool @3 abc @1 d\n1 1e-6",
            "three-line SAT header is truncated",
        ),
        (
            b"700 0 1 0\nTool 8 x\n",
            "expected a counted string length in SAT header",
        ),
        (
            b"700 0 1 0\n@4Tool\n",
            "missing separator before a counted SAT header string",
        ),
        (
            b"700 0 1 0\n@9 Tool",
            "counted SAT header string exceeds its input",
        ),
        (
            b"700 0 1 0\n@1 a @1 b @1 c\n1 x 1e-10\n",
            "invalid number in SAT tolerance header",
        ),
        (
            b"700 0 1 0\n@1 a @1 b @1 c\n1 inf 1e-10\n",
            "invalid number in SAT tolerance header",
        ),
        (
            b"not an ACIS file",
            "data does not start with a recognized SAT/SAB header",
        ),
        (
            b"-700 0 1 0\n",
            "data does not start with a recognized SAT/SAB header",
        ),
        (
            b"700 0 1\n",
            "data does not start with a recognized SAT/SAB header",
        ),
        (b"", "data does not start with a recognized SAT/SAB header"),
        (
            b"ACIS BinaryFile\x00\x01",
            "binary SAB data cannot be parsed as ASCII SAT",
        ),
        (
            b"ASM BinaryFile4\x00",
            "binary SAB data cannot be parsed as ASCII SAT",
        ),
    ] {
        let error = parse_sat_header(data).unwrap_err();
        assert_eq!(kinds(&error), (SatErrorKind::Framing, message), "{data:?}");
    }
    // The save format must lie in a band.
    for version in [100, 104, 10000, 20700, 30000] {
        let text = format!("{version} 0 1 0\n@1 a @1 b @1 c\n1 1e-06 1e-10\n");
        let error = parse(&text).unwrap_err();
        assert_eq!(
            kinds(&error),
            (
                SatErrorKind::Framing,
                format!("unsupported SAT save version {version}").as_str()
            )
        );
    }
}

#[test]
fn records_end_with_a_standalone_terminator_and_strings_are_data() {
    let text = format!(
        "{HEADER_700}body $-1 5 $-1 $-1 $-1 $-1 #\n-1 name_attrib-gen-attrib $-1 -1 $-1 $-1 $0 @5 a#b c  @3 # }} @0  #ff00ff x#y #\nEnd-of-ACIS-data\n"
    );
    let framing = frame_sat(text.as_bytes(), "test-domain", &SatLimits::default()).unwrap();
    assert!(framing.has_end_marker && framing.history.is_none() && framing.diagnostics.is_empty());
    assert_eq!(framing.records.len(), 2);
    let record = &framing.records[1];
    assert_eq!(record.entity_type, "name_attrib-gen-attrib");
    assert_eq!(record.sequence_number, Some(1.into()));
    assert!(record.text.starts_with("-1 name_attrib") && record.text.ends_with("x#y"));
    assert_eq!(
        &text[record.start_offset..record.end_offset],
        format!("{} #", record.text)
    );
    let document = parse(&text).unwrap();
    let raw = document.model.entities()[1].raw();
    assert_eq!(raw.attributes, NULL_REF);
    assert_eq!(raw.entity_id, Some((-1).into()));
    let counted = |value: &str| {
        AcisValue::CountedString(CountedString {
            value: value.into(),
            declared_length: value.len(),
        })
    };
    assert_eq!(
        raw.values,
        vec![
            AcisValue::Reference(NULL_REF),
            AcisValue::Reference(NULL_REF),
            AcisValue::Reference(EntityRef(0)),
            counted("a#b c"),
            counted("# }"),
            counted(""),
            AcisValue::String("#ff00ff".into()),
            AcisValue::String("x#y".into()),
        ]
    );
    assert_eq!(raw.record.as_ref(), Some(record));
    assert!(raw.source.is_none() && raw.raw_data.is_none());
    // The end marker is optional; without it the stream ends with its records.
    let open = format!("{HEADER_700}body $-1 5 $-1 $-1 $-1 $-1 #\n");
    assert!(
        !frame_sat(open.as_bytes(), "test-domain", &SatLimits::default())
            .unwrap()
            .has_end_marker
    );
    assert!(parse(&open).unwrap().model.diagnostics().is_empty());
}

#[test]
fn a_counted_string_that_ends_a_record_keeps_its_bytes() {
    // The text of a record ends with its last token: an empty string keeps
    // its separator and a string of blanks its blanks, so that the text can
    // be tokenized again on its own.
    let text = format!("{HEADER_700}note $-1 -1 @0 #\nnote $-1 -1 @2    #\nnote $-1 -1 x   #\n");
    let framing = frame_sat(text.as_bytes(), "test-domain", &SatLimits::default()).unwrap();
    let texts = framing
        .records
        .iter()
        .map(|record| record.text.as_str())
        .collect::<Vec<_>>();
    assert_eq!(
        texts,
        ["note $-1 -1 @0 ", "note $-1 -1 @2   ", "note $-1 -1 x"]
    );
    let document = parse(&text).unwrap();
    for (index, record) in framing.records.iter().enumerate() {
        let raw = raw_entity(record, index, 700).unwrap();
        assert_eq!(&raw, document.model.entities()[index].raw());
    }
    let counted = |value: &str| {
        AcisValue::CountedString(CountedString {
            value: value.into(),
            declared_length: value.len(),
        })
    };
    assert_eq!(document.model.entities()[0].raw().values, vec![counted("")]);
    assert_eq!(
        document.model.entities()[1].raw().values,
        vec![counted("  ")]
    );
}

#[test]
fn tokens_are_classified_like_the_save_file_grammar() {
    let values =
        tokenize_record("edge $2 -7 +3 1.25 -2e-3 .5 1. 1e 0x1 inf nan {ref 4}x @5 a#b c").unwrap();
    let word = |text: &str| AcisValue::String(text.into());
    assert_eq!(
        values,
        vec![
            word("edge"),
            AcisValue::Reference(EntityRef(2)),
            AcisValue::Integer((-7).into()),
            AcisValue::Integer(3.into()),
            AcisValue::Float(1.25),
            AcisValue::Float(-0.002),
            AcisValue::Float(0.5),
            AcisValue::Float(1.0),
            word("1e"),
            word("0x1"),
            word("inf"),
            word("nan"),
            word("{"),
            word("ref"),
            AcisValue::Integer(4.into()),
            word("}"),
            word("x"),
            AcisValue::CountedString(CountedString {
                value: "a#b c".into(),
                declared_length: 5
            }),
        ]
    );
    // Integers keep every digit.
    assert_eq!(
        tokenize_record("123456789012345678901234567890").unwrap(),
        vec![AcisValue::Integer(
            "123456789012345678901234567890".parse().unwrap()
        )]
    );
    assert!(tokenize_record("  ").unwrap().is_empty());
    // Outside a stream nothing ends a record, and an empty string may end
    // the text without its separator.
    assert_eq!(
        tokenize_record("a # b @0").unwrap(),
        vec![
            word("a"),
            word("#"),
            word("b"),
            AcisValue::CountedString(CountedString {
                value: String::new(),
                declared_length: 0
            }),
        ]
    );
    for (text, message) in [
        ("body $x", "invalid SAT reference '$x' at offset 5"),
        ("body $", "invalid SAT reference '$' at offset 5"),
        ("body $+1", "invalid SAT reference '$+1' at offset 5"),
        (
            "body $-2",
            "invalid negative SAT reference '$-2' at offset 5",
        ),
        ("body @x", "missing counted string length at offset 5"),
        ("body @5x", "missing counted string separator at offset 5"),
        (
            "body @9 short",
            "counted string at offset 5 exceeds SAT input",
        ),
    ] {
        let error = tokenize_record(text).unwrap_err();
        assert_eq!(kinds(&error), (SatErrorKind::Framing, message), "{text}");
    }
}

#[test]
fn the_record_graph_is_checked_before_fields_are_decoded() {
    let body = "body $-1 42 $-1 $1 $-1 $-1 #\n";
    let lump = "lump $-1 43 $-1 $-1 $-1 $0 #\n";
    let document = parse(&format!("{HEADER_700}-0 {body}-1 {lump}End-of-ACIS-data\n")).unwrap();
    assert_eq!(document.model.len(), 2);
    let Entity::Body(entity) = &document.model.entities()[0] else {
        panic!()
    };
    assert_eq!(
        (entity.lump, entity.raw.entity_id.clone()),
        (EntityRef(1), Some(42.into()))
    );
    assert_eq!(
        document.model.metadata().container,
        Some(AcisContainer::Sat)
    );
    assert_eq!(document.model.metadata().dialect, None);
    for (records, kind, message) in [
        (
            "-1 body $-1 42 $-1 $-1 $-1 $-1 #\n",
            SatErrorKind::Graph,
            "record 0 declares sequence 1",
        ),
        (
            "body 42 $-1 #\n",
            SatErrorKind::Graph,
            "record 0 has no attribute reference",
        ),
        (
            "body #\n",
            SatErrorKind::Graph,
            "record 0 is missing its attribute pointer",
        ),
        (
            "body $-1 x #\n",
            SatErrorKind::Graph,
            "record 0 has no integer entity ID",
        ),
        (
            "body $-1 1.5 #\n",
            SatErrorKind::Graph,
            "record 0 has no integer entity ID",
        ),
        (
            "body $-1 42 $-1 $9 $-1 $-1 #\n",
            SatErrorKind::Graph,
            "SAT reference $9 is outside 0..0",
        ),
        (
            "future $7 42 #\n",
            SatErrorKind::Graph,
            "SAT reference $7 is outside 0..0",
        ),
        (
            "-0 #\n",
            SatErrorKind::Framing,
            "SAT sequence number is not followed by an entity type",
        ),
        (
            "42 $-1 #\n",
            SatErrorKind::Graph,
            "record at offset 73 has a non-string entity type",
        ),
        (
            "body $-1 42\n",
            SatErrorKind::Framing,
            "unterminated SAT record at offset 73",
        ),
        (
            "#\n",
            SatErrorKind::Framing,
            "empty SAT record at offset 73",
        ),
    ] {
        let error = parse(&format!("{HEADER_700}{records}")).unwrap_err();
        assert_eq!(kinds(&error), (kind, message), "{records}");
    }
    // A supported record that does not match its save format names the record.
    let error = parse(&format!("{HEADER_700}body $-1 42 $-1 $-1 $-1 #\n")).unwrap_err();
    assert_eq!(
        kinds(&error),
        (
            SatErrorKind::Decode,
            "record 0 (body) token 3: missing entity field"
        )
    );
    let error = parse(&format!("{HEADER_700}point $-1 42 $-1 1 2 x #\n")).unwrap_err();
    assert_eq!(
        kinds(&error),
        (
            SatErrorKind::Decode,
            "record 0 (point) token 4: expected finite number"
        )
    );
}

#[test]
fn layouts_of_each_family_decode_into_the_same_entities() {
    // 105: no ranges, numeric senses and chart flags, no shell wire.
    let old = parse(concat!(
        "105 6 1 0\n",
        "body $-1 $1 $-1 $-1 #\n",
        "lump $-1 $-1 $2 $0 #\n",
        "shell $-1 $-1 $-1 $-1 $1 #\n",
        "plane-surface $-1 0 0 0 0 0 1 1 0 0 0 #\n",
        "edge $-1 $-1 $-1 $-1 $5 1 #\n",
        "straight-curve $-1 0 0 0 1 0 0 #\n",
    ))
    .unwrap();
    let Entity::Shell(shell) = &old.model.entities()[2] else {
        panic!()
    };
    assert_eq!((shell.wire, shell.lump), (NULL_REF, EntityRef(1)));
    let Entity::Edge(edge) = &old.model.entities()[4] else {
        panic!()
    };
    assert!(edge.reversed && edge.start_parameter.is_none() && edge.raw.entity_id.is_none());
    assert!(old.model.diagnostics().is_empty() && !old.has_end_marker);

    // 106: ranges on curves and surfaces.
    let ranged = parse("106 2 1 0\nplane-surface $-1 0 0 0 0 0 1 1 0 0 0 I I F -1 F 2 #\nstraight-curve $-1 0 0 0 1 0 0 F 0 I #\n").unwrap();
    let Entity::PlaneSurface(plane) = &ranged.model.entities()[0] else {
        panic!()
    };
    assert_eq!(
        plane.v_range,
        Some(ParameterRange {
            lower: Some(-1.),
            upper: Some(2.)
        })
    );

    // ACIS 2700: an integer in front of the pattern, one more in a body, and
    // class-specific tails that stay in the raw values.
    let later = parse(concat!(
        "2700 0 1 0\n4 Tool 9 ACIS 27.0 4 date\n1 1e-06 1e-10\nT @3 abc\n",
        "body $-1 -1 3 $-1 0 $1 $-1 $-1 T 0 0 0 1 1 1 #\n",
        "lump $-1 -1 3 $-1 $-1 $-1 $0 F #\n",
        "face $-1 -1 3 $-1 $-1 $3 $-1 $-1 $-1 forward double out F T 0 1 0 1 #\n",
        "loop $-1 -1 3 $-1 $-1 $-1 $2 T 0 0 0 1 1 1 periphery $-1 F #\n",
        "edge $-1 -1 3 $-1 $-1 0 $-1 1 $-1 $-1 forward @7 unknown T 0 0 0 1 0 0 #\n",
        "vertex $-1 -1 3 $-1 $4 $6 #\n",
        "point $-1 -1 3 $-1 1 2 3 #\n",
        "transform $-1 -1 1 0 0 0 1 0 0 0 1 0 0 0 1 no_rotate no_reflect no_shear #\n",
        "End-of-ACIS-data\n",
    ))
    .unwrap();
    assert_eq!(later.header.extension.as_deref(), Some("abc"));
    let Entity::Body(body) = &later.model.entities()[0] else {
        panic!()
    };
    assert_eq!(body.lump, EntityRef(1));
    let Entity::Face(face) = &later.model.entities()[2] else {
        panic!()
    };
    assert_eq!(
        (face.double_sided, face.containment_in),
        (true, Some(false))
    );
    // The tail is retained, references included.
    assert_eq!(face.raw.values.len(), 16);
    let Entity::Edge(edge) = &later.model.entities()[4] else {
        panic!()
    };
    assert_eq!(edge.convexity.as_deref(), Some("unknown"));
    assert!(matches!(later.model.entities()[7], Entity::Transform(_)));
    assert!(later.model.diagnostics().is_empty());

    // ShapeManager text: an asmheader, a vertex flag from 21200 and a coedge
    // selector from 21800, and its own end marker.
    let asm = parse(concat!(
        "22700 0 1 0\n4 Tool 8 ASM 227. 4 date\n10 1e-06 1e-10\n",
        "asmheader $-1 -1 @12 227.0.0.1234 #\n",
        "vertex $-1 -1 $-1 $-1 1 $2 #\n",
        "point $-1 -1 $-1 1 2 3 #\n",
        "coedge $-1 -1 $-1 $3 $3 $-1 $-1 reversed $-1 0 $-1 #\n",
        "End-of-ASM-data\n",
    ))
    .unwrap();
    assert!(asm.has_end_marker);
    assert_eq!(asm.model.metadata().units_mm, Some(10.));
    assert!(matches!(asm.model.entities()[0], Entity::Raw(_)));
    assert!(matches!(asm.model.entities()[1], Entity::Vertex(_)));
    let Entity::Coedge(coedge) = &asm.model.entities()[3] else {
        panic!()
    };
    assert!(coedge.reversed && coedge.pcurve == NULL_REF);
}

#[test]
fn unverified_formats_unset_units_history_and_trailing_data_are_reported() {
    let text = "800 0 1 0\n@1 a @1 b @1 c\n-1 1e-06 1e-10\npoint $-1 -1 $-1 1 2 3 #\nEnd-of-ACIS-data\nmore\n";
    let document = parse(text).unwrap();
    let codes = document
        .model
        .diagnostics()
        .iter()
        .map(|d| d.code.as_str())
        .collect::<Vec<_>>();
    assert_eq!(
        codes,
        ["version.unverified", "units.unset", "sat.trailing_data"]
    );
    assert!(document.model.diagnostics()[0].message.contains("800"));
    assert_eq!(document.model.metadata().units_mm, None);
    let trailing = document.model.diagnostics()[2].source.as_ref().unwrap();
    assert_eq!(&text[trailing.start_offset..trailing.end_offset], "more\n");
    assert_eq!(trailing.source_id, "test-domain");
    // Framing alone reports the same facts, and frames any save format.
    let framed = frame_sat(text.as_bytes(), "test-domain", &SatLimits::default()).unwrap();
    assert_eq!(framed.diagnostics, document.model.diagnostics());
    let other = text
        .replacen("800", "104", 1)
        .replacen("@1 a @1 b @1 c\n-1 1e-06 1e-10\n", "", 1);
    let framed = frame_sat(other.as_bytes(), "test-domain", &SatLimits::default()).unwrap();
    assert_eq!(framed.records.len(), 1);
    assert_eq!(framed.diagnostics.len(), 1);
    assert_eq!(
        parse(&other).unwrap_err().message,
        "unsupported SAT save version 104"
    );

    let text = format!("{HEADER_700}-0 point $-1 -1 $-1 1 2 3 #\nBegin-of-ACIS-History-Data 1 #\n-0 point $-1 -1 $-1 9 9 9 #\n");
    let document = parse(&text).unwrap();
    assert_eq!(document.model.len(), 1);
    assert!(!document.has_end_marker);
    let history = document.history.as_ref().unwrap();
    assert!(text[history.start_offset..].starts_with("Begin-of-ACIS-History-Data"));
    assert_eq!(history.end_offset, text.len());
    assert_eq!(document.model.diagnostics()[0].code, "sat.history_opaque");
    assert!(parse_sat(text.as_bytes(), "", &SatLimits::default()).is_err());
}

#[test]
fn bytes_outside_ascii_are_kept_one_to_one() {
    let mut data =
        b"400 0 1 0\n4 T\xe9\x81l 1 b 1 c\n1 1e-06 1e-10\nname $-1 3 \x93\xfa\x96 @2 \xff# #\n"
            .to_vec();
    data.extend_from_slice(b"End-of-ACIS-data\n");
    let document = parse_sat(&data, "bytes", &SatLimits::default()).unwrap();
    assert_eq!(
        document.header.product_id.as_deref(),
        Some("T\u{e9}\u{81}l")
    );
    let raw = document.model.entities()[0].raw();
    assert_eq!(
        raw.values,
        vec![
            AcisValue::Integer(3.into()),
            AcisValue::String("\u{93}\u{fa}\u{96}".into()),
            AcisValue::CountedString(CountedString {
                value: "\u{ff}#".into(),
                declared_length: 2
            }),
        ]
    );
    let record = raw.record.as_ref().unwrap();
    assert_eq!(
        record.text.chars().count(),
        record.end_offset - record.start_offset - 2
    );
}

#[test]
fn byte_record_token_string_and_depth_limits_are_enforced() {
    let long = "x".repeat(30);
    let text =
        format!("{HEADER_700}point $-1 -1 $-1 1 2 3 #\nname $-1 -1 @30 {long} {{ {{ }} }} #\n");
    let default = SatLimits::default();
    assert!(parse_sat(text.as_bytes(), "x", &default).is_ok());
    for (limits, message) in [
        (
            SatLimits {
                max_bytes: text.len() - 1,
                ..default.clone()
            },
            "input exceeds byte limit",
        ),
        (
            SatLimits {
                max_records: 1,
                ..default.clone()
            },
            "record limit exceeded at offset 98",
        ),
        (
            SatLimits {
                max_tokens: 7,
                ..default.clone()
            },
            "token limit exceeded at offset 98",
        ),
        // The longest header string has 24 bytes.
        (
            SatLimits {
                max_string_bytes: 29,
                ..default.clone()
            },
            "counted string at offset 110 exceeds its limit",
        ),
        (
            SatLimits {
                max_depth: 1,
                ..default.clone()
            },
            "subtype depth limit exceeded at offset 147",
        ),
    ] {
        let error = parse_sat(text.as_bytes(), "x", &limits).unwrap_err();
        assert_eq!(kinds(&error), (SatErrorKind::Framing, message));
    }
}

#[test]
fn single_records_can_be_framed_and_decoded_on_their_own() {
    let record = SatRecord {
        entity_type: "point".into(),
        text: "-3 point $-1 9 $-1 1 2 3".into(),
        sequence_number: Some(3.into()),
        start_offset: 10,
        end_offset: 36,
    };
    let raw = raw_entity(&record, 3, 700).unwrap();
    assert_eq!((raw.index, raw.entity_id.clone()), (3, Some(9.into())));
    assert_eq!(raw.record.as_ref(), Some(&record));
    let Entity::Point(point) = decode_entity(raw.clone(), 700).unwrap() else {
        panic!()
    };
    assert_eq!(point.location, Vec3::from((1., 2., 3.)));
    assert_eq!(
        raw_entity(&record, 2, 700).unwrap_err().message,
        "record 2 declares sequence 3"
    );
    let other = SatRecord {
        entity_type: "lump".into(),
        ..record.clone()
    };
    assert_eq!(
        raw_entity(&other, 3, 700).unwrap_err().message,
        "record 3 type mismatch: 'point' != 'lump'"
    );
    // Without an id before 700; the same text is then another layout.
    let old = raw_entity(&record, 3, 400).unwrap();
    assert!(old.entity_id.is_none() && old.values.len() == 5);
    assert_eq!(
        decode_entity(old, 400).unwrap_err().kind,
        SatErrorKind::Decode
    );
    assert_eq!(
        raw_entity(&record, 3, 99).unwrap_err().message,
        "unsupported SAT save version 99"
    );
}
