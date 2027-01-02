"""How a run reads compressed input files."""

import gzip
import os
import struct
import tempfile
import threading
import unittest
import zlib
from pathlib import Path

from harness import VCF, run


def bgzip(data):
    """One BGZF block that holds data, and the empty block that ends a BGZF file."""
    blocks = b""
    for text in (data, b""):
        deflate = zlib.compressobj(wbits=-15)
        body = deflate.compress(text) + deflate.flush()
        header = struct.pack("<4BI2BH2B2H", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(body) + 25)
        blocks += header + body + struct.pack("<2I", zlib.crc32(text), len(text))
    return blocks


def records(vcf):
    with gzip.open(vcf, "rt") as f:
        return [line for line in f if not line.startswith("##")]


class InputFiles(unittest.TestCase):
    def test_last_line_of_bgzipped_side_files(self):
        # Beagle reads these files as plain gzip, which keeps a last line that has no newline and splits at a lone CR.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(VCF)
            args = {"gt": target, "out": root / "result"}
            side = root / "side.gz"
            for text in (b"S2\nS3", b"S2\rS3\r"):
                with self.subTest(excludesamples=text):
                    side.write_bytes(bgzip(text))
                    proc = run({**args, "excludesamples": side})
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    header = records(root / "result.vcf.gz")[0]
                    self.assertEqual(header.split()[9:], ["S1"])
            side.write_bytes(bgzip(b"v1"))
            proc = run({**args, "excludemarkers": side, "window": 1, "overlap": 0.1})
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertIn("Window has only one position: CHROM=1 POS=200", proc.stderr)
            # Without its last line the map has one position, which is refused.
            side.write_bytes(bgzip(b"1 . 0.1 50\n1 . 0.2 5000"))
            proc = run({**args, "map": side})
            self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_compressed_target_from_named_pipe(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(VCF)
            proc = run({"gt": target, "out": root / "expected"})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            for name, data in (("gzip", gzip.compress(VCF.encode())), ("bgzf", bgzip(VCF.encode()))):
                with self.subTest(name):
                    pipe = root / f"{name}.vcf.gz"
                    os.mkfifo(pipe)
                    # A daemon, so that a run that never opens the pipe cannot hold up the tests.
                    threading.Thread(target=pipe.write_bytes, args=(data,), daemon=True).start()
                    proc = run({"gt": pipe, "out": root / f"{name}-result"})
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    self.assertEqual(records(root / f"{name}-result.vcf.gz"), records(root / "expected.vcf.gz"))


if __name__ == "__main__":
    unittest.main()
