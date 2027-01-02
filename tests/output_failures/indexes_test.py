"""The tabix index of a run, and the indexes an earlier run left."""

import gzip
import os
import tempfile
import unittest
from pathlib import Path

from harness import VCF, run


class Indexes(unittest.TestCase):
    def test_old_csi_index_is_removed(self):
        # tabix reads a .csi before a .tbi, so an old one would hide the new records.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target, prefix = root / "target.vcf", root / "result"
            vcf, csi = root / "result.vcf.gz", root / "result.vcf.gz.csi"
            target.write_text(VCF)
            first = run({"gt": target, "out": prefix})
            self.assertEqual(first.returncode, 0, first.stderr)
            for in_place in (False, True):
                if in_place:
                    vcf.rename(root / "linked.vcf.gz")
                    vcf.symlink_to(root / "linked.vcf.gz")
                for tbi in ("false", "true"):
                    with self.subTest(in_place=in_place, tbi=tbi):
                        csi.write_bytes(gzip.compress(b"CSI\1" + bytes(32)))
                        proc = run({"gt": target, "out": prefix, "tbi": tbi})
                        self.assertEqual(proc.returncode, 0, proc.stderr)
                        self.assertFalse(csi.exists())
                        self.assertFalse(list(root.glob("result.tmp.*")))
            csi.write_text("not an index")
            proc = run({"gt": target, "out": prefix})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(csi.read_text(), "not an index")

    def test_position_past_index_limit_keeps_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target, prefix, index = root / "target.vcf", root / "result", root / "result.vcf.gz.tbi"
            args = {"gt": target, "out": prefix, "tbi": "true", "bgen": "phased"}
            for rerun in (False, True):
                with self.subTest(rerun=rerun):
                    if rerun:
                        target.write_text(VCF)
                        proc = run(args)
                        self.assertEqual(proc.returncode, 0, proc.stderr)
                        self.assertTrue(index.is_file())
                    target.write_text(VCF.replace("\t100\t", "\t600000000\t").replace("\t200\t", "\t600000100\t"))
                    proc = run(args)
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    warning = (
                        f"Warning: no tabix index for {prefix}.vcf.gz: the record at 1:600000000 ends at 600000000"
                    )
                    self.assertIn(warning, proc.stderr)
                    self.assertIn(warning, (root / "result.log").read_text())
                    self.assertFalse(index.exists())
                    with gzip.open(root / "result.vcf.gz", "rt") as f:
                        positions = [line.split("\t")[1] for line in f if not line.startswith("#")]
                    self.assertEqual(positions, ["600000000", "600000100"])
                    for suffix in (".bgen", ".info", ".sample"):
                        self.assertGreater((root / f"result{suffix}").stat().st_size, 0)

    def test_named_pipe_output_cannot_be_indexed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target, pipe = root / "target.vcf", root / "result.vcf.gz"
            target.write_text(VCF)
            os.mkfifo(pipe)
            proc = run({"gt": target, "out": root / "result", "tbi": "true"})
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertIn(f"tbi=true cannot index {pipe}, which is not a regular file", proc.stderr)
            self.assertFalse((root / "result.log").exists())


if __name__ == "__main__":
    unittest.main()
