"""A run whose standard output closes early, or whose output passes the file size limit."""

import gzip
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

from harness import BEAGLE, ROOT, VCF, run


class WriteSignals(unittest.TestCase):
    def test_closed_standard_output_does_not_end_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(VCF)
            read_end, write_end = os.pipe()
            os.close(read_end)
            try:
                proc = subprocess.run(
                    [str(BEAGLE), f"gt={target}", f"out={root / 'result'}"],
                    check=False,
                    stdout=write_end,
                    stderr=subprocess.PIPE,
                    text=True,
                    timeout=60,
                )
            finally:
                os.close(write_end)
            self.assertEqual((proc.returncode, proc.stderr), (0, ""))
            with gzip.open(root / "result.vcf.gz", "rt") as f:
                self.assertEqual(sum(not line.startswith("#") for line in f), 2)
            self.assertIn("finished", (root / "result.log").read_text())

    def test_file_size_limit_reports_write_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "result"
            limit = ("bash", "-c", 'ulimit -f 16 || exit 2; exec "$@"', "limited")
            proc = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix}, wrapper=limit)
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertIn(f"Error writing {prefix}.vcf.gz", proc.stderr)


if __name__ == "__main__":
    unittest.main()
