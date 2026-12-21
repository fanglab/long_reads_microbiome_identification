"""Regression checks for the demo verifier. No database or pandas required."""

import gzip
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


HERE = Path(__file__).resolve().parent


class VerifyDemo(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.script = shutil.copy(HERE / "verify_baseline.sh", root)
        self.expected = root / "expected/demo"
        self.run_dir = root / "results/demo"
        for dest in (self.expected, self.run_dir):
            shutil.copytree(HERE / "expected/demo", dest)

    def verify(self, code, message):
        result = subprocess.run(
            ["bash", self.script, str(self.run_dir) + "/"],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        self.assertEqual(result.returncode, code, result.stdout)
        self.assertIn(message, result.stdout)

    def test_reordered_calls_and_missing_optional_baselines(self):
        calls = self.run_dir / "demo.blast.microbiome.txt"
        lines = calls.read_text().splitlines(keepends=True)
        calls.write_text("".join(reversed(lines)))
        self.verify(0, "passed 4, failed 0, skipped 2")
        calls.write_text(calls.read_text() + lines[0])
        self.verify(1, "blast.microbiome.txt: differs")

    def test_each_core_reference_is_required(self):
        for ref in sorted(self.expected.glob("demo.*")):
            with self.subTest(name=ref.name):
                ref.unlink()
                self.verify(1, "required baseline")
                ref.touch()
                self.verify(1, "required baseline")
                shutil.copy(self.run_dir / ref.name, ref)

    def test_missing_run_output(self):
        (self.run_dir / "demo.median_l_adj.txt").unlink()
        self.verify(1, "median_l_adj.txt: not produced")

    def test_gzip_counts_and_truncated_stream(self):
        fasta = self.run_dir / "reads.fa.gz"
        fasta.write_bytes(gzip.compress(b">one\nAC\nGT\n>two\nAC\n"))
        (self.run_dir / "stats.txt.gz").write_bytes(gzip.compress(b"RL\t2\t1\nRL\t4\t1\n"))
        (self.expected / "record_counts.tsv").write_text(
            "file\tcount\nreads.fa.gz\t2\nstats.txt.gz\t2\n"
        )
        self.verify(0, "passed 6, failed 0")
        # The decompressor may emit both headers before it detects a missing trailer.
        fasta.write_bytes(fasta.read_bytes()[:-5])
        self.verify(1, "reads.fa.gz: could not count")


if __name__ == "__main__":
    unittest.main()
