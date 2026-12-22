"""Outputs that name an input, a trace file or each other."""

import gzip
import os
import tempfile
import unittest
from pathlib import Path

from harness import OPTIONAL_SUFFIXES, PROGRAM, SUFFIXES, VCF, run

INPUTS = {
    "gt": VCF,
    "ref": VCF,
    "map": "1 v1 0 100\n1 v2 1 200\n",
    "excludesamples": "S3\n",
    "excludemarkers": "absent-marker\n",
    "truth": VCF,
    "ped": "",
}


class OutputCollisions(unittest.TestCase):
    def collision(self, field, suffix, mode, alias="direct"):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(VCF)
            prefix = root / "result"
            dest = Path(str(prefix) + suffix)
            contents = INPUTS[field].encode()
            if suffix == ".vcf.gz":
                contents = gzip.compress(contents)
            source = dest
            if alias in ("symlink", "hardlink"):
                source = root / "source"
            source.write_bytes(contents)
            if alias == "symlink":
                dest.symlink_to(source)
            elif alias == "hardlink":
                os.link(source, dest)
            elif alias == "relative":
                (root / "sub").mkdir()
                prefix = root / "sub" / ".." / "result"
            args = {"gt": target, "out": prefix, field: source, "tbi": "true"}
            if mode is not None:
                args["bgen"] = mode
            proc = run(args)
            self.assertEqual(proc.returncode, 1, proc.stderr)
            # Beagle refuses only a VCF path that equals the gt= or ref= path.
            if suffix == ".vcf.gz" and field in ("gt", "ref") and alias == "direct":
                self.assertIn(f"ERROR: VCF output file equals input file: {source}", proc.stderr)
            else:
                self.assertIn(f"{PROGRAM}: output file {prefix}{suffix} equals input file ", proc.stderr)
            self.assertEqual(source.read_bytes(), contents, "input was overwritten")
            if alias == "symlink":
                self.assertTrue(dest.is_symlink(), "input link was removed")
            for ext in SUFFIXES:
                if ext != suffix:
                    self.assertFalse(Path(str(prefix) + ext).exists(), f"unexpected {ext}")

    def test_input_collisions(self):
        for mode in ("phased", "plink2"):
            for field in INPUTS:
                for suffix in SUFFIXES:
                    with self.subTest(mode=mode, field=field, suffix=suffix):
                        self.collision(field, suffix, mode)

    def test_alias_collisions(self):
        for alias in ("relative", "symlink", "hardlink"):
            for suffix in SUFFIXES:
                with self.subTest(alias=alias, suffix=suffix):
                    self.collision("gt", suffix, "phased", alias)

    def test_log_collision_without_bgen(self):
        self.collision("gt", ".log", None)

    def test_output_alias_collisions(self):
        pairs = [(a, b) for j, a in enumerate(SUFFIXES) for b in SUFFIXES[j + 1 :]]
        for alias in ("symlink", "hardlink"):
            for first, second in pairs:
                with self.subTest(alias=alias, first=first, second=second), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    target = root / "target.vcf"
                    target.write_text(VCF)
                    prefix = root / "result"
                    kept, linked = Path(str(prefix) + first), Path(str(prefix) + second)
                    kept.write_text("untouched\n")
                    if alias == "symlink":
                        linked.symlink_to(kept)
                    else:
                        os.link(kept, linked)
                    proc = run({"gt": target, "out": prefix, "bgen": "phased", "tbi": "true"})
                    self.assertEqual(proc.returncode, 1, proc.stderr)
                    self.assertEqual(
                        proc.stderr.strip(),
                        f"{PROGRAM}: output file {prefix}{first} equals output file {prefix}{second}",
                    )
                    self.assertEqual(kept.read_text(), "untouched\n", "output was overwritten")
                    for ext in SUFFIXES:
                        if ext not in (first, second):
                            self.assertFalse(Path(str(prefix) + ext).exists(), f"unexpected {ext}")

    def test_dangling_output_aliases(self):
        for suffix in (".vcf.gz", ".info", ".sample"):
            with self.subTest(suffix=suffix), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                target = root / "input.vcf"
                target.write_text(VCF)
                prefix = root / "result"
                shared = root / "shared"
                (root / "result.log").symlink_to("shared")
                Path(str(prefix) + suffix).symlink_to("result.log")
                args = {"gt": target, "out": prefix, "bgen": "phased"}
                proc = run(args)
                self.assertEqual(proc.returncode, 1, proc.stderr)
                self.assertIn("result.log", proc.stderr)
                self.assertIn("result" + suffix, proc.stderr)
                self.assertTrue((root / "result.log").is_symlink())
                self.assertFalse(shared.exists() and shared.stat().st_size > 0)
                Path(str(prefix) + suffix).unlink()
                proc = run(args)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn("finished", shared.read_text())

    def test_trace_preserves_inputs(self):
        for kind in ("direct", "hardlink", "symlink"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                seam = root / "T2.txt"
                target = seam if kind == "direct" else root / "target.vcf"
                target.write_text(VCF)
                if kind == "hardlink":
                    os.link(target, seam)
                elif kind == "symlink":
                    seam.symlink_to(target)
                proc = run({"gt": target, "out": root / "result", "trace": root})
                self.assertEqual(proc.returncode, 1, proc.stderr)
                self.assertIn(str(seam), proc.stderr)
                self.assertEqual(target.read_text(), VCF)

    def test_outputs_may_share_a_device(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(VCF)
            prefix = root / "result"
            for suffix in (".info", ".sample"):
                Path(str(prefix) + suffix).symlink_to("/dev/null")
            proc = run({"gt": target, "out": prefix, "bgen": "phased"})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(gzip.decompress(Path(str(prefix) + ".vcf.gz").read_bytes()).count(b"\n1\t"), 2)

    def test_disabled_outputs_do_not_collide(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.vcf"
            target.write_text(VCF)
            for suffix in OPTIONAL_SUFFIXES:
                with self.subTest(suffix=suffix):
                    prefix = root / suffix[1:]
                    exclude = Path(str(prefix) + suffix)
                    exclude.write_text("S3\n")
                    proc = run({"gt": target, "out": prefix, "excludesamples": exclude})
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    self.assertEqual(exclude.read_text(), "S3\n")
