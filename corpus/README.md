# ACIS test corpus

This directory contains the pinned data, provenance, licensing information,
and integrity metadata used for parser and CadQuery regression tests.

## Managed files

- `sources.lock.json`: upstream repositories, commits, Git blob hashes, and
  extraction instructions
- `manifest.jsonl`: SHA-256 hashes, sizes, SAT headers, and entity statistics
  generated after fetching the artifacts
- `licenses/`: license and redistribution notices copied from the pinned
  upstream revisions
- `data/`: downloaded SAT/SAB test artifacts
- `bench.jsonl`: the recorded reading and conversion results of every
  artifact; see [Bench](#bench)

`manifest.jsonl` and `data/` can be regenerated deterministically with
`python scripts/fetch_corpus.py`.

## Included sources

### NIST Engineering Design Models

The corpus includes the ACIS SAT files under
`models/ACIS/NIST`. Several models are represented in raw, healed,
feature-added, and healed-plus-feature-added forms. These variants exercise
legacy SAT versions, producer-specific attributes, and healing differences.

The NIST notice is preserved in
[`licenses/NIST-engineering-design-models-LICENSE.md`](licenses/NIST-engineering-design-models-LICENSE.md).
The notice describes NIST-created material as generally public domain in the
United States, while warning that third-party material may be present. Check
the full notice and upstream history before redistribution.

### ezdxf

The ezdxf test sources provide these fixtures:

- SAT save version 400 cube
- SAT save version 700 cube
- SAT save version 700 prism
- Autodesk ShapeManager SAB version 21800 cube
- Autodesk ShapeManager SAB version 22300 cube

ezdxf is distributed under the MIT License. The notice is preserved in
[`licenses/ezdxf-LICENSE`](licenses/ezdxf-LICENSE).

### Public samples

Text files that the reference models above do not cover: format 5.0, ACIS 19
to 28 and Autodesk ShapeManager text (`.smt`), and files of formats 4.0 to 7.0
from other writers. They come from public repositories
whose own license is MIT, Apache-2.0 or the Unlicense, and are stored under
`data/public/<owner>-<repository>/` with the license file of each repository
in `licenses/<owner>-<repository>-LICENSE`. A repository that carries a
`NOTICE` file (lkraider/vwx-rosetta) has it beside its license as
`licenses/<owner>-<repository>-NOTICE`; the lock names it as `attribution`.

| Repository | License | Files | Save formats |
| --- | --- | --- | --- |
| [adafruit/Adafruit_CAD_Parts](https://github.com/adafruit/Adafruit_CAD_Parts/tree/9f2a89f3d5c3491886d58cb7fe83385417563cf4) | MIT | 2 | 22400 |
| [Adrian-Amoddio/wildlife-detection-camera-system](https://github.com/Adrian-Amoddio/wildlife-detection-camera-system/tree/4e3b064b87c3ac75f2380077e099e57d5ff0caa2) | MIT | 1 | 700 |
| [Ahmedgito/CNC_Analysis](https://github.com/Ahmedgito/CNC_Analysis/tree/b40ba269dd88feb60683b4800bc9db061afc55f2) | MIT | 1 | 700 |
| [ansys/pymapdl](https://github.com/ansys/pymapdl/tree/c53e157c919f9a1eac63b4d4e7d1c59c199db1b8) | MIT | 1 | 2700 |
| [ASM-FAU/Haptic-Feedback-Armband](https://github.com/ASM-FAU/Haptic-Feedback-Armband/tree/d6c09b33e8a8faa93fea0990995ec09bfb43c036) | MIT | 3 | 700 |
| [dimven/SpringNodes](https://github.com/dimven/SpringNodes/tree/b3ce8c28c0f1badc6e81e1277a8a01e57d6ad817) | MIT | 1 | 700 |
| [Ding-zhenke/TPC](https://github.com/Ding-zhenke/TPC/tree/51e4a63d302f0deea58d2a2df349892087dbdfe7) | MIT | 1 | 1900 |
| [dprg/Robie-Big-Robot](https://github.com/dprg/Robie-Big-Robot/tree/92d4c7683d38fb4e5f285d16c9773731059cd6ba) | Apache-2.0 | 2 | 600 |
| [DynamoDS/Dynamo](https://github.com/DynamoDS/Dynamo/tree/e06b57488bffdd242b75f9b775cf4a8f044a1ecf) | Apache-2.0 | 2 | 400, 700 |
| [edanko/dxf](https://github.com/edanko/dxf/tree/d0af7d38f9a5c56ce29112d31f768e743fb64ecb) | MIT | 1 | 700 |
| [FoniksFox/Hyperloop_TC_ProyectoA](https://github.com/FoniksFox/Hyperloop_TC_ProyectoA/tree/738b513d7bf83457b85ca17bee580fbb3a510a20) | MIT | 1 | 2800 |
| [jeremytammik/tbc](https://github.com/jeremytammik/tbc/tree/58a944c168a49dfd7878445a75d3127c6ada1b8a) | MIT | 1 | 700 |
| [KnutAM/AbaqusRolloverSimulation](https://github.com/KnutAM/AbaqusRolloverSimulation/tree/ff00ecc3c4c1a588d4310ecc2336be0c06282bc0) | MIT | 1 | 2000 |
| [leomrocha/3d-cad-modeling](https://github.com/leomrocha/3d-cad-modeling/tree/811c14ecb10347fabc67739bd8de1b5aa51b3a73) | MIT | 1 | 700 |
| [lkraider/vwx-rosetta](https://github.com/lkraider/vwx-rosetta/tree/2ed31f0ec838c689a0c6832294eaedc7c799870a) | Apache-2.0 | 5 | 500 |
| [opendesk/opendesk-on-demand](https://github.com/opendesk/opendesk-on-demand/tree/73e6bbf91b2e92bb8ef974dc2e07a1049ccadeec) | Unlicense | 2 | 700, 22200 |
| [TryUniCAD/Kit](https://github.com/TryUniCAD/Kit/tree/218701b09e38ac8832d59273a0183dc17b3a5c55) | MIT | 3 | 23200 |
| [VervaekeLab/AHV-cells](https://github.com/VervaekeLab/AHV-cells/tree/7477c2a35d023ffe497735fa24a65f12c3772ca9) | MIT | 1 | 700 |
| [yechong316/propellant](https://github.com/yechong316/propellant/tree/41223679acf47f25dddda8aad8b7f5e0687abb49) | Apache-2.0 | 1 | 2000 |

Not every one of these files converts: a sample whose bodies are sheets or
wires, or that needs geometry outside the [supported scope](../docs/geometry-support.md),
is kept on purpose, so that the bench shows when it starts to convert.

## Bench

`python scripts/corpus_bench.py` reads every artifact, converts its bodies and
prints, per family of save formats, the files, the files that are read, the
files whose bodies all become solids, the bodies and the solids. It compares
the results with `bench.jsonl`, which records for each artifact whether it is
read, its bodies, the solids among them and their total volume in mm^3.

- The record is a floor. A change that reads less, builds fewer solids or
  changes a volume is a regression: the script exits with 1, and
  `tests/test_corpus_bench.py` fails.
- A change that does better passes. Record the gains with
  `python scripts/corpus_bench.py --update` in the same change.
- `python scripts/corpus_bench.py --folder DIR --out results.jsonl` scores any
  local folder of `.sat`, `.sab`, `.smt` and `.smb` files in the same way,
  without comparing. Use it for samples that cannot be redistributed.

## Operating rules

- Fetch pinned commits from `sources.lock.json`, never an upstream branch tip.
- Verify the upstream Git blob SHA-1 before storing a downloaded file.
- Verify manifest SHA-256 values and sizes in CI.
- Do not vendor external samples with unclear redistribution terms; record the
  URL and local hash separately until licensing is resolved.
- Build corruption fixtures from redistributable or self-generated data.
