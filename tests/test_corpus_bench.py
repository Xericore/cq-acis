"""The corpus bench: reading and conversion results that must not get worse.

``corpus/bench.jsonl`` records, for every artifact of the corpus, whether it
is read, its bodies, how many of them become solids and their volume.  The
record is a floor (see ``scripts/corpus_bench.py``): a change that does better
passes here and is recorded with ``python scripts/corpus_bench.py --update``.
"""

from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

if not (ROOT / "scripts" / "corpus_bench.py").is_file():
    import pytest

    pytest.skip("scripts/corpus_bench.py is not beside tests/ in this layout", allow_module_level=True)

import corpus_bench  # noqa: E402

OCP_AVAILABLE = importlib.util.find_spec("OCP") is not None


class TestBenchRules(unittest.TestCase):
    ROW = {"read": True, "bodies": 3, "solids": 2, "volume_mm3": 1000.0}

    def verdict(self, **changes):
        return corpus_bench.compare(self.ROW, {**self.ROW, **changes})[0]

    def test_a_result_is_the_same_better_or_worse(self) -> None:
        self.assertEqual(self.verdict(), "same")
        self.assertEqual(self.verdict(volume_mm3=1000.0 * (1 + 1e-9)), "same")
        self.assertEqual(self.verdict(solids=3, volume_mm3=1500.0), "better")
        self.assertEqual(self.verdict(solids=1, volume_mm3=400.0), "worse")
        self.assertEqual(self.verdict(volume_mm3=1001.0), "worse")
        self.assertEqual(self.verdict(bodies=2), "worse")
        self.assertEqual(self.verdict(read=False, bodies=0, solids=0, volume_mm3=0.0), "worse")
        unread = {"read": False, "bodies": 0, "solids": 0, "volume_mm3": 0.0}
        self.assertEqual(corpus_bench.compare(unread, self.ROW)[0], "better")
        self.assertEqual(corpus_bench.compare(unread, unread)[0], "same")

    def test_the_table_groups_files_by_their_save_formats(self) -> None:
        self.assertEqual(
            [corpus_bench.family("sat", version) for version in (105, 600, 700, 1100, 3100, 20800, 23200)],
            ["text 105-600", "text 105-600", "text 700", "text ACIS 1100+", "text ACIS 1100+",
             "text ASM", "text ASM"],
        )
        self.assertEqual(corpus_bench.family("asm_sab", 22300), "binary")
        self.assertEqual(corpus_bench.family("", None), "unread")
        table = corpus_bench.table([
            {**self.ROW, "container": "sat", "save_version": 700},
            {"read": True, "bodies": 1, "solids": 1, "volume_mm3": 8.0, "container": "sat", "save_version": 700},
            {"read": False, "bodies": 0, "solids": 0, "volume_mm3": 0.0},
        ])
        lines = table.splitlines()
        self.assertEqual(lines[1].split(), ["text", "700", "2", "2", "1", "4", "3"])
        self.assertEqual(lines[-1].split(), ["total", "3", "2", "1", "4", "3"])

    def test_data_that_is_not_acis_is_scored_as_unread(self) -> None:
        self.assertEqual(
            corpus_bench.score(b"not an ACIS file"),
            {"read": False, "bodies": 0, "solids": 0, "volume_mm3": 0.0, "error": "SatParseError"},
        )


@unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
class TestCorpusBench(unittest.TestCase):
    def test_no_artifact_does_worse_than_recorded(self) -> None:
        expected = {row["id"]: row for row in corpus_bench.load_jsonl(corpus_bench.BENCH_PATH)}
        artifacts = corpus_bench.corpus_artifacts()
        self.assertEqual(sorted(expected), sorted(identifier for identifier, _ in artifacts))
        for identifier, path in artifacts:
            with self.subTest(artifact=identifier):
                verdict, detail = corpus_bench.compare(
                    expected[identifier], corpus_bench.score(path.read_bytes()))
                self.assertNotEqual(verdict, "worse", detail)

    def test_the_record_covers_every_family_of_save_formats(self) -> None:
        rows = corpus_bench.load_jsonl(corpus_bench.BENCH_PATH)
        families = {corpus_bench.family(row.get("container", ""), row.get("save_version")) for row in rows}
        self.assertEqual(
            families, {"binary", "text 105-600", "text 700", "text ACIS 1100+", "text ASM"})
        self.assertTrue(all(row["read"] for row in rows))


if __name__ == "__main__":
    unittest.main()
