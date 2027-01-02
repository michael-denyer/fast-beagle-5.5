"""Unusual names, numbers and phase in the input of a run."""

import gzip
import tempfile
import unittest
from pathlib import Path

from harness import VCF, run


class InputValues(unittest.TestCase):
    def test_chromosome_whitespace(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            for char in ("\u1680", "\u2003", "\u2028", "\u3000", "\u00a0", "\u2007", "\u202f", "\U0001f9ec"):
                with self.subTest(char=hex(ord(char))):
                    chrom = f"chr{char}1"
                    target.write_text(VCF.replace("\n1\t", f"\n{chrom}\t"))
                    proc = run({"gt": target, "out": root / "result"})
                    if char in "\u1680\u2003\u2028\u3000":
                        self.assertEqual(proc.returncode, 1, proc.stderr)
                        self.assertIn("CHROM field contains whitespace", proc.stderr)
                    else:
                        self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_reserved_plink_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(VCF.replace("S1", "0"))
            args = {"gt": target, "out": root / "result"}
            proc = run({**args, "bgen": "plink2"})
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertIn("sample ID cannot be '0'", proc.stderr)
            for suffix in (".bgen", ".sample", ".info"):
                self.assertFalse((root / ("result" + suffix)).exists())
            exclude = root / "exclude.txt"
            exclude.write_text("0\n")
            proc = run({**args, "bgen": "plink2", "excludesamples": exclude})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            proc = run({**args, "bgen": "phased"})
            self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_sample_id_with_space_and_bgen(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(VCF.replace("\tS1\t", "\tS 1\t"))
            args = {"gt": target, "out": root / "result"}
            for mode in ("plink2", "phased"):
                with self.subTest(mode=mode):
                    proc = run({**args, "bgen": mode})
                    self.assertEqual(proc.returncode, 1, proc.stderr)
                    self.assertIn("sample ID 'S 1' contains whitespace", proc.stderr)
                    for suffix in (".bgen", ".sample", ".info"):
                        self.assertFalse((root / ("result" + suffix)).exists())
            proc = run(args)
            self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_nul_in_sample_id_or_chromosome(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            for old, new, message in (
                ("\tS2\t", "\tS\0002\t", "the #CHROM line contains a NUL byte (target.vcf)"),
                ("\n1\t200", "\n1\0x\t200", "CHROM field contains a NUL byte at position 200"),
            ):
                with self.subTest(message):
                    target.write_text(VCF.replace(old, new))
                    proc = run({"gt": target, "out": root / "result"})
                    self.assertEqual(proc.returncode, 1, proc.stderr)
                    self.assertIn(message, proc.stderr)

    def test_large_population_size(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
                "1\t10\t.\tA\tC\t.\t.\t.\tGT\t0/0\t0/0\n"
                "1\t20\t.\tA\tC\t.\t.\t.\tGT\t0/0\t0/0\n"
            )
            proc = run({"gt": target, "out": root / "result", "ne": "1e20", "burnin": 1, "iterations": 1})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("9223372036854775807", (root / "result.log").read_text())
            self.assertNotIn("runtime error:", proc.stderr)
            self.assertNotIn("Sanitizer", proc.stderr)

    def test_supplied_then_estimated_phase_with_and_without_trace(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(
                VCF + "".join("2" + row[1:].replace("|", "/") for row in VCF.splitlines(True) if row[0] == "1")
            )
            outputs = []
            for name, options in (("plain", {}), ("traced", {"trace": root})):
                proc = run({"gt": target, "out": root / name, **options})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn("Window 2 [", proc.stdout)
                with gzip.open(root / f"{name}.vcf.gz", "rt") as f:
                    outputs.append([line for line in f if not line.startswith("##")])
            self.assertEqual(outputs[0], outputs[1])
            self.assertEqual(sum(s.startswith("pd\t") for s in (root / "T3b1.txt").read_text().splitlines()), 2)
