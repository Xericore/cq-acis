# Format references

The SAB reader in `crates/acis-core/src/sab.rs` and the text reader in
`crates/acis-core/src/sat.rs` were written for cq-acis. Their bounded token
grammar, the entity layouts they share (`schema.rs`, `tolerant.rs`) and the
table of save formats (`dialect.rs`) were informed by:

- The cadmpeg project, commit `faa73bfdaa29a7b4fb5c6998c1bdedfec8fac9d7`:
  [ASM format notes](https://github.com/cadmpeg/cadmpeg/blob/faa73bfdaa29a7b4fb5c6998c1bdedfec8fac9d7/docs/formats/asm.md)
  licensed CC-BY-4.0 (https://creativecommons.org/licenses/by/4.0/).
  Attribution: the cadmpeg project. The implementation and support documents here
  are adaptations to a smaller shared model: version gates, opaque history,
  source spans, and rejection of unsupported analytic charts. They do not imply
  endorsement or implement the complete cadmpeg format model.
  The fields of tolerant records by save format, read since 0.4.8, follow the
  [same notes](https://github.com/cadmpeg/cadmpeg/blob/2b3082fc7eb0a77212758ff64a9121defe073ce5/docs/formats/asm.md)
  at commit `2b3082fc7eb0a77212758ff64a9121defe073ce5`, under the same license.
  Its Apache-2.0 Rust reference source was also consulted; a copy of the license
  is included at `licenses/cadmpeg-Apache-2.0.txt`.
- ezdxf by Manfred Moitzi: https://github.com/mozman/ezdxf, MIT.
  SAB tag grammar and the two public cube fixtures provide an independent
  framing/geometry regression. License: `licenses/ezdxf-MIT.txt`.

Existing corpus files retain their separate upstream notices in `corpus/` and
are excluded from distribution artifacts. InventorLoader source is not used.

Test fixtures taken from the sample drawings of ACadSharp
(https://github.com/DomCR/ACadSharp, MIT) are listed in
`tests/fixtures/README.md` with their notice; they are excluded from
distribution artifacts as well.
