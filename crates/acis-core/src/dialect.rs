//! The save formats that are read, for text and binary alike.
//!
//! A save format is a number (`major * 100 + minor`) that selects the record
//! layouts of a file. Two families share the numbers up to 700: ACIS itself
//! (105 to 3400 and later) and Autodesk ShapeManager, which branched from
//! ACIS 7.0 and counts from 20800. The gates below are the layout
//! differences seen in files and described in the public format notes cited
//! in docs/sat-support.md.
//!
//! A format is admitted when it lies in a band of formats that share their
//! layouts. Inside a band, the formats that were read from real files are
//! listed as verified; the other numbers are read with the layouts of their
//! band and the model says so with a `version.unverified` diagnostic.
use crate::{values::Form, AcisContainer, AcisModel};

/// The family a save format belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lineage {
    /// ACIS, including the formats older than the ShapeManager branch.
    Acis,
    /// Autodesk ShapeManager (ASM).
    Asm,
}

/// Text save formats that were read from files.
pub const VERIFIED_TEXT_VERSIONS: [u32; 37] = [
    105, 106, 400, 500, 600, 700, 1100, 1300, 1400, 1600, 1700, 1900, 2000, 2100, 2200, 2400, 2500,
    2600, 2700, 2800, 3000, 3100, 20800, 21200, 21500, 21900, 22100, 22200, 22300, 22400, 22500,
    22600, 22700, 22800, 22900, 23000, 23200,
];

/// Save formats of the `ACIS BinaryFile` container that were read from files.
pub const VERIFIED_SAB_VERSIONS: [u32; 6] = [400, 700, 20800, 21200, 21500, 21800];

/// Save formats of the `ASM BinaryFile` containers that were read from files.
pub const VERIFIED_ASM_VERSIONS: [u32; 12] = [
    22000, 22200, 22300, 22400, 22500, 22600, 22700, 22800, 22900, 23000, 23100, 23200,
];

/// Layout of the three tolerant topology records.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TolerantLayout {
    /// One tolerance after the vertex and edge fields; a coedge adds its two
    /// parameters. Read from formats 500 and 700, from ACIS 2200 and 2400
    /// text, and from the vertices of binary 20800.
    Single,
    /// Three vertex scalars, an edge tolerance with a serializer stamp, and a
    /// coedge with an attachment and an optional inline curve (21800 to 22400).
    Plain,
    /// The plain layout followed by one integer per record (from 22500 on).
    Extended,
}

/// The layout rules of one save format in one lexical form.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Dialect {
    pub form: Form,
    pub save_version: u32,
    pub lineage: Lineage,
    /// Whether files of exactly this format and form were read.
    pub verified: bool,
}

/// Why a save format is not read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnsupportedVersion {
    pub form: Form,
    pub save_version: i64,
}

impl std::fmt::Display for UnsupportedVersion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.form {
            Form::Text => write!(f, "unsupported SAT save version {}", self.save_version),
            Form::Binary => write!(f, "unsupported SAB save version {}", self.save_version),
        }
    }
}
impl std::error::Error for UnsupportedVersion {}

impl Dialect {
    /// The dialect of a text (SAT, SMT) stream.
    ///
    /// Formats before 105 write references and planes differently and are
    /// refused, as are the numbers between the two families.
    pub fn text(save_version: i64) -> Result<Self, UnsupportedVersion> {
        let refused = UnsupportedVersion {
            form: Form::Text,
            save_version,
        };
        let version = u32::try_from(save_version).map_err(|_| refused.clone())?;
        let lineage = match version {
            105..=9999 => Lineage::Acis,
            20800..=29999 => Lineage::Asm,
            _ => return Err(refused),
        };
        Ok(Self {
            form: Form::Text,
            save_version: version,
            lineage,
            verified: VERIFIED_TEXT_VERSIONS.contains(&version),
        })
    }

    /// The dialect of a binary (SAB) stream in the given container.
    ///
    /// `ACIS BinaryFile` holds the formats up to 1099 and the ShapeManager
    /// formats 20800 to 21999; the binary form of ACIS 1100 and later frames
    /// its names differently and is refused. `ASM BinaryFile` starts at 22000.
    pub fn binary(container: AcisContainer, save_version: i64) -> Result<Self, UnsupportedVersion> {
        let refused = UnsupportedVersion {
            form: Form::Binary,
            save_version,
        };
        let version = u32::try_from(save_version).map_err(|_| refused.clone())?;
        let (lineage, verified) = match (container, version) {
            (AcisContainer::Sab, 400..=1099) => {
                (Lineage::Acis, VERIFIED_SAB_VERSIONS.contains(&version))
            }
            (AcisContainer::Sab, 20800..=21999) => {
                (Lineage::Asm, VERIFIED_SAB_VERSIONS.contains(&version))
            }
            (AcisContainer::AsmSab, 22000..=29999) => {
                (Lineage::Asm, VERIFIED_ASM_VERSIONS.contains(&version))
            }
            _ => return Err(refused),
        };
        Ok(Self {
            form: Form::Binary,
            save_version: version,
            lineage,
            verified,
        })
    }

    /// The dialect of a decoded model, from its container and save format.
    /// Every model that is not text is read as binary by its save format
    /// alone, which is what adapters that build models in memory produce.
    pub fn of(container: Option<AcisContainer>, save_version: Option<i64>) -> Option<Self> {
        let version = save_version?;
        match container {
            Some(AcisContainer::Sat) => Self::text(version).ok(),
            _ => Self::binary(AcisContainer::AsmSab, version)
                .or_else(|_| Self::binary(AcisContainer::Sab, version))
                .ok(),
        }
    }

    /// The dialect of a model, when its save format is one that is read.
    pub fn of_model(model: &AcisModel) -> Option<Self> {
        let metadata = model.metadata();
        let version = metadata
            .save_version
            .as_ref()
            .and_then(|version| i64::try_from(version).ok());
        Self::of(metadata.container, version)
    }

    fn acis(&self) -> bool {
        self.lineage == Lineage::Acis
    }
    fn asm(&self) -> bool {
        self.lineage == Lineage::Asm
    }

    /// Records carry an entity id, and topology and geometry a pattern reference.
    pub fn has_entity_id(&self) -> bool {
        self.save_version >= 700
    }
    /// ACIS 1100 and later write one more integer in front of the pattern.
    pub fn has_extension_integer(&self) -> bool {
        self.acis() && self.save_version >= 1100
    }
    /// ACIS 1100 and later append class-specific fields (a bounding box and
    /// more) to body, lump, shell, face, loop, wire and edge records.
    pub fn has_tails(&self) -> bool {
        self.acis() && self.save_version >= 1100
    }
    /// ACIS 2700 and later write an integer between the pattern and the lump.
    pub fn body_has_integer(&self) -> bool {
        self.acis() && self.save_version >= 2700
    }
    /// A stream of the ShapeManager family starts with an `asmheader` record.
    pub fn has_asmheader(&self) -> bool {
        self.asm()
    }
    /// The shell stores its first wire.
    pub fn shell_has_wire(&self) -> bool {
        self.save_version >= 107
    }
    /// Senses and chart flags may be the numbers 0 and 1 instead of words.
    pub fn numeric_logicals(&self) -> bool {
        self.save_version < 400
    }
    /// Curves and surfaces store their parameter ranges.
    pub fn has_ranges(&self) -> bool {
        self.save_version >= 106
    }
    /// The cone stores its parameter scale (some 400 writers leave it out).
    pub fn cone_has_scale(&self) -> bool {
        self.save_version >= 400
    }
    /// The edge stores the parameters of its two ends.
    pub fn edge_has_parameters(&self) -> bool {
        self.save_version >= 500
    }
    /// The edge stores its convexity; format 500 may leave it out.
    pub fn edge_has_convexity(&self) -> bool {
        self.save_version >= 500
    }
    /// The vertex stores a flag in front of its point.
    pub fn vertex_has_flag(&self) -> bool {
        self.asm() && self.save_version >= 21200
    }
    /// The coedge stores a selector in front of its pcurve.
    pub fn coedge_has_selector(&self) -> bool {
        self.asm() && self.save_version >= 21800
    }
    /// Subtypes use the long names (`exact_int_cur`) and store their own
    /// serializer version.
    pub fn modern_subtype_names(&self) -> bool {
        self.asm()
    }

    /// The layout of tolerant vertices, edges and coedges, when one was read.
    pub fn tolerant_layout(&self) -> Option<TolerantLayout> {
        match (self.lineage, self.save_version) {
            (Lineage::Acis, 500..) => Some(TolerantLayout::Single),
            (Lineage::Asm, 20800..=21799) => Some(TolerantLayout::Single),
            (Lineage::Asm, 21800..=22499) => Some(TolerantLayout::Plain),
            (Lineage::Asm, 22500..) => Some(TolerantLayout::Extended),
            _ => None,
        }
    }

    /// The label stored as `AcisMetadata::dialect`.
    pub fn label(&self, integer_width: Option<usize>) -> String {
        match (self.form, integer_width) {
            (Form::Text, _) => format!("sat/{}", self.save_version),
            (Form::Binary, Some(width)) => format!("sab/{}/{}-byte", self.save_version, width),
            (Form::Binary, None) => format!("sab/{}", self.save_version),
        }
    }

    /// The diagnostic message of a format that is read without having been
    /// seen in a file.
    pub fn unverified_message(&self) -> String {
        let form = match self.form {
            Form::Text => "text",
            Form::Binary => "binary",
        };
        format!(
            "save format {} was not read from a {form} file before; it is read with the layouts of its neighbours",
            self.save_version
        )
    }
}

/// Whether the qualified profiles apply to a model: they were established on
/// the binary form of ASM 22700 and read its typed fields, so a text model of
/// the same save format is left to the layout readers.
pub(crate) fn is_qualified_binary(model: &AcisModel) -> bool {
    let metadata = model.metadata();
    metadata.container != Some(AcisContainer::Sat) && metadata.save_version == Some(22700.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bands_admit_unseen_formats_and_mark_them() {
        for version in VERIFIED_TEXT_VERSIONS {
            assert!(Dialect::text(version.into()).unwrap().verified, "{version}");
        }
        for (version, lineage) in [
            (200, Lineage::Acis),
            (800, Lineage::Acis),
            (1200, Lineage::Acis),
            (3400, Lineage::Acis),
            (21800, Lineage::Asm),
            (23100, Lineage::Asm),
            (23300, Lineage::Asm),
        ] {
            let dialect = Dialect::text(version).unwrap();
            assert_eq!((dialect.lineage, dialect.verified), (lineage, false));
            assert!(dialect.unverified_message().contains(&version.to_string()));
        }
        for version in [-1, 0, 100, 104, 10000, 20700, 30000, i64::MAX] {
            let error = Dialect::text(version).unwrap_err();
            assert_eq!(
                error.to_string(),
                format!("unsupported SAT save version {version}")
            );
        }
    }

    #[test]
    fn binary_bands_follow_the_container() {
        for version in VERIFIED_SAB_VERSIONS {
            assert!(
                Dialect::binary(AcisContainer::Sab, version.into())
                    .unwrap()
                    .verified
            );
        }
        for version in VERIFIED_ASM_VERSIONS {
            assert!(
                Dialect::binary(AcisContainer::AsmSab, version.into())
                    .unwrap()
                    .verified
            );
        }
        for (container, version) in [
            (AcisContainer::Sab, 500),
            (AcisContainer::Sab, 20900),
            (AcisContainer::Sab, 21900),
            (AcisContainer::AsmSab, 22100),
            (AcisContainer::AsmSab, 23300),
        ] {
            assert!(!Dialect::binary(container, version).unwrap().verified);
        }
        // Each container has its own formats, and the binary form of ACIS
        // 1100 and later is not read.
        for (container, version) in [
            (AcisContainer::Sab, 105),
            (AcisContainer::Sab, 1100),
            (AcisContainer::Sab, 3100),
            (AcisContainer::Sab, 22300),
            (AcisContainer::AsmSab, 700),
            (AcisContainer::AsmSab, 20800),
            (AcisContainer::AsmSab, 21800),
            (AcisContainer::Sat, 700),
        ] {
            let error = Dialect::binary(container, version).unwrap_err();
            assert_eq!(
                error.to_string(),
                format!("unsupported SAB save version {version}")
            );
        }
    }

    #[test]
    fn gates_follow_the_family_and_the_format() {
        let text = |version| Dialect::text(version).unwrap();
        assert!(!text(600).has_entity_id() && text(700).has_entity_id());
        assert!(!text(700).has_extension_integer() && text(1100).has_extension_integer());
        assert!(!text(22700).has_extension_integer() && !text(22700).has_tails());
        assert!(!text(2600).body_has_integer() && text(2700).body_has_integer());
        assert!(!text(106).shell_has_wire() && text(400).shell_has_wire());
        assert!(text(106).numeric_logicals() && !text(400).numeric_logicals());
        assert!(!text(105).has_ranges() && text(106).has_ranges());
        assert!(!text(400).edge_has_parameters() && text(500).edge_has_parameters());
        assert!(!text(20800).vertex_has_flag() && text(21200).vertex_has_flag());
        assert!(!text(3100).vertex_has_flag() && !text(3100).coedge_has_selector());
        assert!(!text(21500).coedge_has_selector() && text(21800).coedge_has_selector());
        assert!(!text(700).has_asmheader() && text(20800).has_asmheader());
        assert!(!text(3100).modern_subtype_names() && text(22700).modern_subtype_names());
        assert_eq!(text(400).tolerant_layout(), None);
        assert_eq!(text(700).tolerant_layout(), Some(TolerantLayout::Single));
        assert_eq!(text(2200).tolerant_layout(), Some(TolerantLayout::Single));
        assert_eq!(text(20800).tolerant_layout(), Some(TolerantLayout::Single));
        assert_eq!(text(22100).tolerant_layout(), Some(TolerantLayout::Plain));
        assert_eq!(
            text(22500).tolerant_layout(),
            Some(TolerantLayout::Extended)
        );
        let binary = Dialect::binary(AcisContainer::AsmSab, 23200).unwrap();
        assert_eq!(binary.tolerant_layout(), Some(TolerantLayout::Extended));
        assert_eq!(binary.label(Some(8)), "sab/23200/8-byte");
        assert_eq!(text(700).label(None), "sat/700");
    }

    #[test]
    fn qualified_profiles_belong_to_the_binary_form() {
        let model = |container, version: i64| {
            let metadata = crate::AcisMetadata {
                container,
                save_version: Some(version.into()),
                ..Default::default()
            };
            AcisModel::new(metadata, vec![], vec![]).unwrap()
        };
        assert!(is_qualified_binary(&model(None, 22700)));
        assert!(is_qualified_binary(&model(
            Some(AcisContainer::AsmSab),
            22700
        )));
        assert!(!is_qualified_binary(&model(
            Some(AcisContainer::Sat),
            22700
        )));
        assert!(!is_qualified_binary(&model(
            Some(AcisContainer::AsmSab),
            22800
        )));
        let text = Dialect::of_model(&model(Some(AcisContainer::Sat), 22700)).unwrap();
        assert_eq!((text.form, text.save_version), (Form::Text, 22700));
        assert!(Dialect::of_model(&model(Some(AcisContainer::Sat), 99)).is_none());
    }

    #[test]
    fn a_model_without_a_container_is_read_as_binary() {
        assert_eq!(Dialect::of(None, Some(22700)).unwrap().form, Form::Binary);
        assert_eq!(Dialect::of(None, Some(20800)).unwrap().form, Form::Binary);
        assert_eq!(
            Dialect::of(Some(AcisContainer::Sat), Some(700))
                .unwrap()
                .form,
            Form::Text
        );
        // The save format decides, whatever binary container an adapter names.
        assert_eq!(
            Dialect::of(Some(AcisContainer::Sab), Some(22700))
                .unwrap()
                .save_version,
            22700
        );
        assert!(Dialect::of(Some(AcisContainer::AsmSab), Some(1100)).is_none());
        assert!(Dialect::of(None, None).is_none());
        assert!(Dialect::of(Some(AcisContainer::Sat), Some(99)).is_none());
    }
}
