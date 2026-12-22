"""Which error a failed run reports, and which outputs it leaves."""

import gzip
import tempfile
import unittest
from pathlib import Path

from harness import OPTIONAL_SUFFIXES, PROGRAM, ROOT, VCF, run


class RunErrors(unittest.TestCase):
    def test_preflight_error_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "result"
            target = Path(str(prefix) + ".vcf.gz")
            target.write_bytes(gzip.compress(VCF.encode()))
            args = {"gt": target, "out": prefix, "window": 1, "overlap": 2}
            proc = run(args)
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertEqual(proc.stderr.strip(), f"ERROR: VCF output file equals input file: {target}")
            proc = run({**args, "unknown": 1})
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertEqual(proc.stderr.strip(), "Error: unrecognized parameter: unknown=1")
            self.assertEqual(gzip.decompress(target.read_bytes()).decode(), VCF)
            self.assertFalse(Path(str(prefix) + ".log").exists())

    def test_partial_output_lifecycle(self):
        for mode in ("phased", "plink2"):
            for blocked in (".info", ".vcf.gz", ".sample"):
                with self.subTest(mode=mode, blocked=blocked), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    target = root / "target.vcf"
                    target.write_text(VCF)
                    prefix = root / "result"
                    Path(str(prefix) + blocked).mkdir()
                    sample = Path(str(prefix) + ".sample")
                    index = Path(str(prefix) + ".vcf.gz.tbi")
                    if blocked != ".sample":
                        sample.write_text("untouched sample\n")
                    index.write_text("untouched index\n")
                    proc = run({"gt": target, "out": prefix, "bgen": mode, "tbi": "true"})
                    self.assertEqual(proc.returncode, 1, proc.stderr)
                    self.assertEqual(proc.stderr.strip(), f"Error opening {prefix}{blocked}")
                    self.assertEqual(Path(str(prefix) + ".log").read_text().splitlines()[-1], proc.stderr.strip())
                    self.assertFalse(Path(str(prefix) + ".bgen").exists())
                    if blocked != ".info":
                        self.assertFalse(Path(str(prefix) + ".info").exists())
                    if blocked == ".sample":
                        self.assertTrue(sample.is_dir())
                        self.assertTrue(Path(str(prefix) + ".vcf.gz").is_file())
                        self.assertNotEqual(index.read_bytes(), b"untouched index\n")
                    else:
                        self.assertEqual(sample.read_text(), "untouched sample\n")
                        self.assertEqual(index.read_text(), "untouched index\n")

    def test_read_ahead_bgen_error_order(self):
        header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"

        def rec(chrom, pos, last="1|0"):
            return f"{chrom}\t{pos}\t.\tA\tC\t.\t.\t.\tGT\t0|1\t{last}\n"

        for source in ("target", "reference"):
            for mode in ("phased", "plink2"):
                with self.subTest(source=source, mode=mode), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    target = root / "target.vcf"
                    target.write_text(
                        header + rec(1, 100) + rec(2, 100) + rec(2, 200, "1|x" if source == "target" else "1|0")
                    )
                    prefix = root / "result"
                    sample = Path(str(prefix) + ".sample")
                    sample.write_text("untouched sample\n")
                    trace = root / "trace"
                    trace.mkdir()
                    args = {"gt": target, "out": prefix, "bgen": mode, "tbi": "true", "trace": trace}
                    if source == "reference":
                        reference = root / "reference.vcf"
                        reference.write_text(
                            header
                            + rec(1, 100)
                            + "".join(rec(2, pos) for pos in range(100, 100000, 100))
                            + "".join(rec(3, pos, "1|x" if pos == 5000 else "1|0") for pos in range(100, 10100, 100))
                        )
                        args["ref"] = reference
                    proc = run(args)
                    error = "java.lang.IllegalArgumentException: Window has only one position: CHROM=1 POS=100"
                    self.assertEqual(proc.returncode, 1, proc.stderr)
                    self.assertEqual(proc.stderr.strip(), error)
                    self.assertEqual(Path(str(prefix) + ".log").read_text().splitlines()[-1], error)
                    self.assertFalse(Path(str(prefix) + ".bgen").exists())
                    self.assertFalse(Path(str(prefix) + ".info").exists())
                    self.assertEqual(sample.read_text(), "untouched sample\n")

    def test_late_reference_read_error(self):
        # The first two chromosomes fit in the first reference block. An
        # unreadable trailer in a later block must wait for its consumer.
        header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"

        def record(chrom, pos):
            return f"{chrom}\t{pos}\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1|0\n"

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gt, ref = root / "target.vcf", root / "ref.vcf.gz"
            prefix = root / "result"
            first = header + record(1, 100) + record(2, 100) + record(2, 200)
            gt.write_text(first)
            data = first + "".join(record(3, pos) for pos in range(100, 310100, 100))
            ref.write_bytes(gzip.compress(data.encode())[:-8])
            proc = run({"gt": gt, "ref": ref, "out": prefix, "bgen": "phased", "tbi": "true"})
            error = "java.lang.IllegalArgumentException: Window has only one position: CHROM=1 POS=100"
            self.assertEqual(proc.returncode, 1)
            self.assertEqual(proc.stderr.strip().splitlines()[-1], error)
            self.assertEqual(prefix.with_suffix(".log").read_text().splitlines()[-1], error)

    def test_nonfinite_phased_probabilities(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "result"
            proc = run(
                {
                    "gt": ROOT / "data/target.thin.vcf.gz",
                    "ref": ROOT / "data/ref.vcf.gz",
                    "out": prefix,
                    "err": 0,
                    "bgen": "phased",
                }
            )
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertIn(f"{PROGRAM}: bgen=phased: cannot encode a non-finite allele probability", proc.stderr)
            self.assertNotIn("runtime error:", proc.stderr)
            self.assertNotIn("Sanitizer", proc.stderr)
            for suffix in (".bgen", ".info", ".sample"):
                self.assertFalse(Path(str(prefix) + suffix).exists(), f"partial {suffix}")

    @unittest.skipUnless(Path("/dev/full").exists(), "requires Linux /dev/full")
    def test_completed_bgen_survives_log_close_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            prefix = root / "result"
            Path(str(prefix) + ".log").symlink_to("/dev/full")
            for chrom in ("1", "2"):
                target.write_text(VCF.replace("\n1\t", f"\n{chrom}\t"))
                proc = run({"gt": target, "out": prefix, "bgen": "phased", "tbi": "true"})
                self.assertEqual(proc.returncode, 1, proc.stderr)
                self.assertEqual(proc.stderr.strip(), f"Error writing {prefix}.log")
                for suffix in (".vcf.gz", *OPTIONAL_SUFFIXES):
                    self.assertGreater(prefix.with_suffix(suffix).stat().st_size, 0, suffix)
                with gzip.open(prefix.with_suffix(".vcf.gz"), "rt") as f:
                    self.assertEqual([row.split("\t")[0] for row in f if not row.startswith("#")], [chrom, chrom])
                self.assertFalse(list(root.glob("result.tmp.*")))
