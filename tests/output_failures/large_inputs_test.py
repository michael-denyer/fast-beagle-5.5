"""Inputs whose size alone once ended a run."""

import gzip
import os
import tempfile
import unittest
from pathlib import Path

from harness import run


class LargeInputs(unittest.TestCase):
    def test_many_samples_with_the_same_genotypes(self):
        if "TSAN_OPTIONS" in os.environ:
            self.skipTest("takes over a minute under ThreadSanitizer")
        # As in an F1 cross. A list of every pair of these samples needs a capacity past INT_MAX.
        n_samples = 24000
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            samples = "\t".join(f"S{j}" for j in range(n_samples))
            genotypes = "\t".join(["0/1"] * n_samples)
            # IBS2 discovery needs more than 50 markers at least 0.02 cM apart.
            target.write_text(
                "##fileformat=VCFv4.2\n"
                f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
                + "".join(f"1\t{100000 + 20100 * j}\t.\tA\tC\t.\t.\t.\tGT\t{genotypes}\n" for j in range(60))
            )
            proc = run({"gt": target, "out": root / "result", "burnin": 1, "iterations": 1}, timeout=120)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with gzip.open(root / "result.vcf.gz", "rt") as f:
                rows = [line for line in f if not line.startswith("#")]
            self.assertEqual(len(rows), 60)
            for row in rows:
                calls = row.split()[9:]
                self.assertEqual(calls.count("0|1") + calls.count("1|0"), n_samples)


if __name__ == "__main__":
    unittest.main()
