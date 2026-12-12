#!/usr/bin/env python3
"""Score the readers and the converter on the pinned corpus.

    python scripts/corpus_bench.py              # compare with corpus/bench.jsonl
    python scripts/corpus_bench.py --update     # record the current results
    python scripts/corpus_bench.py --folder DIR [--out results.jsonl]

For each artifact the bench records whether it is read, the number of bodies,
how many of them become valid solids, and their total volume in mm^3.  The
recorded results in ``corpus/bench.jsonl`` are the floor: a change that reads
less, builds fewer solids or changes a volume is a regression and the exit
code is 1.  A change that does better prints the gains; record them with
``--update`` so that they become the new floor.

``--folder`` scores any local folder of ``.sat``, ``.sab``, ``.smt`` and
``.smb`` files in the same way without comparing, which is how a larger set of
samples that cannot be redistributed is measured.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[1]
MANIFEST_PATH = ROOT / "corpus" / "manifest.jsonl"
BENCH_PATH = ROOT / "corpus" / "bench.jsonl"
EXTENSIONS = {".sat", ".sab", ".smt", ".smb"}
#: Volumes are compared to this relative difference.
VOLUME_TOLERANCE = 1e-6


def family(container: str, save_version: int | None) -> str:
    """The band of save formats a file belongs to, as the score table groups them."""

    if save_version is None:
        return "unread"
    if container != "sat":
        return "binary"
    if save_version < 700:
        return "text 105-600"
    if save_version == 700:
        return "text 700"
    if save_version < 20000:
        return "text ACIS 1100+"
    return "text ASM"


def score(data: bytes) -> dict[str, Any]:
    """Read one artifact and convert its bodies; never raises for bad data."""

    import cq_acis
    from cq_acis import CadQueryConversionError, CadQueryConverter

    row: dict[str, Any] = {"read": False, "bodies": 0, "solids": 0, "volume_mm3": 0.0}
    try:
        container = cq_acis.detect_container(data)
        row["container"] = container.value
        if container is cq_acis.AcisContainer.SAT:
            model = cq_acis.parse_sat_model(data)
        else:
            model = cq_acis.parse_sab_model(data)
    except ValueError as error:
        row["error"] = type(error).__name__
        return row
    row["read"] = True
    row["save_version"] = int(model.metadata.save_version)
    codes = sorted({diagnostic.code for diagnostic in model.diagnostics})
    if codes:
        row["diagnostics"] = codes
    bodies = model.bodies()
    row["bodies"] = len(bodies)
    converter = CadQueryConverter(model, backend="occt")
    failures: Counter[str] = Counter()
    volume = 0.0
    for body in bodies:
        try:
            shape = converter.convert_body(body)
        except CadQueryConversionError as error:
            failures[error.code] += 1
            continue
        except Exception as error:  # noqa: BLE001 - an exception of the kernel
            failures[f"exception.{type(error).__name__}"] += 1
            continue
        row["solids"] += 1
        volume += _volume(shape.wrapped)
    row["volume_mm3"] = float(f"{volume:.9g}")
    if failures:
        row["failures"] = dict(sorted(failures.items()))
    return row


def _volume(shape) -> float:
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps

    properties = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, properties)
    return properties.Mass()


def compare(expected: dict[str, Any], actual: dict[str, Any]) -> tuple[str, str]:
    """``(verdict, detail)``; the verdict is ``same``, ``better`` or ``worse``."""

    if expected["read"] and not actual["read"]:
        return "worse", f"no longer read ({actual.get('error')})"
    if actual["solids"] < expected["solids"]:
        return "worse", f"solids {expected['solids']} -> {actual['solids']}"
    if actual["bodies"] != expected["bodies"] and expected["read"]:
        return "worse", f"bodies {expected['bodies']} -> {actual['bodies']}"
    if actual["solids"] == expected["solids"]:
        reference = max(abs(expected["volume_mm3"]), 1e-9)
        if abs(actual["volume_mm3"] - expected["volume_mm3"]) > VOLUME_TOLERANCE * reference:
            return "worse", f"volume {expected['volume_mm3']} -> {actual['volume_mm3']}"
    if (actual["read"], actual["solids"]) != (expected["read"], expected["solids"]):
        return "better", f"solids {expected['solids']} -> {actual['solids']}"
    return "same", ""


def load_jsonl(path: Path) -> list[dict[str, Any]]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def corpus_artifacts() -> list[tuple[str, Path]]:
    return [(record["id"], ROOT / record["path"]) for record in load_jsonl(MANIFEST_PATH)]


def folder_artifacts(folder: Path) -> list[tuple[str, Path]]:
    paths = sorted(path for path in folder.rglob("*") if path.suffix.lower() in EXTENSIONS)
    return [(str(path.relative_to(folder)), path) for path in paths]


def run(artifacts: Iterable[tuple[str, Path]]) -> list[dict[str, Any]]:
    rows = []
    for identifier, path in artifacts:
        rows.append({"id": identifier, **score(path.read_bytes())})
    return rows


def table(rows: list[dict[str, Any]]) -> str:
    """Files, read files, files whose bodies are all solids, bodies and solids per band."""

    groups: dict[str, Counter[str]] = {}
    for row in rows:
        counts = groups.setdefault(family(row.get("container", ""), row.get("save_version")), Counter())
        counts["files"] += 1
        counts["read"] += row["read"]
        counts["all solid"] += bool(row["bodies"]) and row["solids"] == row["bodies"]
        counts["bodies"] += row["bodies"]
        counts["solids"] += row["solids"]
    columns = ("files", "read", "all solid", "bodies", "solids")
    total: Counter[str] = Counter()
    for counts in groups.values():
        total.update(counts)
    lines = [f"{'save formats':<18}" + "".join(f"{name:>11}" for name in columns)]
    for name, counts in sorted(groups.items()) + [("total", total)]:
        lines.append(f"{name:<18}" + "".join(f"{counts[column]:>11}" for column in columns))
    return "\n".join(lines)


def write_jsonl(path: Path, rows: list[dict[str, Any]]) -> None:
    path.write_text(
        "".join(json.dumps(row, sort_keys=True, ensure_ascii=False) + "\n" for row in rows),
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--update", action="store_true", help="record the current results as the floor")
    parser.add_argument("--folder", type=Path, help="score a local folder instead of the corpus")
    parser.add_argument("--out", type=Path, help="write the results of --folder as JSON lines")
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)

    if args.folder is not None:
        rows = run(folder_artifacts(args.folder))
        if args.out is not None:
            write_jsonl(args.out, rows)
        print(table(rows))
        return 0

    rows = run(corpus_artifacts())
    print(table(rows))
    if args.update:
        write_jsonl(BENCH_PATH, rows)
        print(f"recorded {len(rows)} results in {BENCH_PATH.relative_to(ROOT)}")
        return 0
    expected = {row["id"]: row for row in load_jsonl(BENCH_PATH)}
    missing = sorted(set(expected) ^ {row["id"] for row in rows})
    if missing:
        print(f"error: the bench and the manifest name different artifacts: {missing}", file=sys.stderr)
        return 1
    verdicts: Counter[str] = Counter()
    for row in rows:
        verdict, detail = compare(expected[row["id"]], row)
        verdicts[verdict] += 1
        if verdict != "same":
            print(f"{verdict}: {row['id']}: {detail}")
    print(f"same {verdicts['same']}, better {verdicts['better']}, worse {verdicts['worse']}")
    if verdicts["better"] and not verdicts["worse"]:
        print("record the gains with --update")
    return 1 if verdicts["worse"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
