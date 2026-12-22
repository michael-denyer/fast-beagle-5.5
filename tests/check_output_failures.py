#!/usr/bin/env python3
"""Check output/input collisions and numeric output boundaries."""

import fcntl
import gzip
import os
import pwd
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BEAGLE = Path(sys.argv.pop(1)).resolve() if len(sys.argv) > 1 else ROOT / "build/beagle"
PROGRAM = "fast-beagle"
OPTIONAL_SUFFIXES = (".bgen", ".info", ".sample", ".vcf.gz.tbi")
SUFFIXES = (".vcf.gz", ".log", *OPTIONAL_SUFFIXES)
VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
    "1\t100\tv1\tA\tC\t.\t.\t.\tGT\t0|1\t1|0\t0|0\n"
    "1\t200\tv2\tA\tC\t.\t.\t.\tGT\t0|1\t1|0\t0|0\n"
)
INPUTS = {
    "gt": VCF,
    "ref": VCF,
    "map": "1 v1 0 100\n1 v2 1 200\n",
    "excludesamples": "S3\n",
    "excludemarkers": "absent-marker\n",
    "truth": VCF,
    "ped": "",
}


def run(args, *, wrapper=(), env=None):
    return subprocess.run(
        [*wrapper, str(BEAGLE), "nthreads=2", "seed=-99999", *[f"{k}={v}" for k, v in args.items()]],
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )


def interposer(path, code, *originals):
    """Build a macOS dylib in which code's static function replacement_<name> stands in for each original name."""
    entries = ", ".join(f"{{(const void *)replacement_{name}, (const void *){name}}}" for name in originals)
    source = (
        code + "__attribute__((used)) static struct { const void *r, *o; } interpose[]\n"
        f'    __attribute__((section("__DATA,__interpose"))) = {{{entries}}};\n'
    )
    subprocess.run(["cc", "-dynamiclib", "-o", path, "-x", "c", "-"], input=source, text=True, check=True)
    return {**os.environ, "DYLD_INSERT_LIBRARIES": str(path)}


class OutputFailures(unittest.TestCase):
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

    def test_vcf_replacement_invalidates_index(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target, index = root / "target.vcf", root / "result.vcf.gz.tbi"
            target.write_text(VCF)
            args = {"gt": target, "out": root / "result"}
            proc = run({**args, "tbi": "true"})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            old_index = index.read_bytes()
            target.write_text(VCF.replace("\n1\t", "\n2\t"))
            # Even when index generation is disabled, a declared input is protected.
            proc = run({**args, "truth": index})
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertEqual(index.read_bytes(), old_index)
            proc = run(args)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertFalse(index.exists())
            with gzip.open(root / "result.vcf.gz", "rt") as f:
                self.assertEqual([row.split("\t")[0] for row in f if not row.startswith("#")], ["2", "2"])

    def test_failed_rerun_keeps_last_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "result"
            args = {"out": prefix, "bgen": "phased", "tbi": "true"}
            first = run({**args, "gt": ROOT / "data/ref.vcf.gz"})
            self.assertEqual(first.returncode, 0, first.stderr)
            vcf = prefix.with_suffix(".vcf.gz")
            vcf.chmod(0o600)
            previous = {
                prefix.with_suffix(s): prefix.with_suffix(s).read_bytes() for s in (".vcf.gz", *OPTIONAL_SUFFIXES)
            }
            log = prefix.with_suffix(".log")
            old_log = log.read_bytes()
            refused = run({**args, "gt": vcf})
            self.assertEqual(refused.returncode, 1, refused.stderr)
            self.assertIn("VCF output file equals input file", refused.stderr)
            self.assertEqual(log.read_bytes(), old_log)
            self.assertEqual({p: p.read_bytes() for p in previous}, previous)

            # A file size limit makes the staged VCF fail during compression.
            # Ignore SIGXFSZ in the child so the writer receives a write error.
            limit = ("bash", "-c", 'trap "" XFSZ; ulimit -f 16 || exit 2; exec "$@"', "limited")
            broken = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix}, wrapper=limit)
            self.assertEqual(broken.returncode, 1, broken.stderr)
            self.assertIn(f"Error writing {vcf}", broken.stderr)
            self.assertEqual({p: p.read_bytes() for p in previous}, previous)
            self.assertFalse(list(Path(tmp).glob("result.tmp.*")))

            failed = run({**args, "gt": ROOT / "data/target.nan.vcf.gz", "ref": ROOT / "data/ref.nan.vcf.gz", "err": 0})
            self.assertEqual(failed.returncode, 1, failed.stderr)
            self.assertIn("cannot encode a non-finite allele probability", failed.stderr)
            self.assertIn(failed.stderr.strip(), log.read_text())
            self.assertEqual({p: p.read_bytes() for p in previous}, previous)
            self.assertFalse(list(Path(tmp).glob("result.tmp.*")))

            target = Path(tmp) / "target.vcf"
            target.write_text(VCF)
            completed = run({**args, "gt": target})
            self.assertEqual(completed.returncode, 0, completed.stderr)
            for path, old in previous.items():
                self.assertNotEqual(path.read_bytes(), old, path)
            self.assertEqual(vcf.stat().st_mode & 0o777, 0o600)
            self.assertFalse(list(Path(tmp).glob("result.tmp.*")))

    def test_rerun_keeps_group(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "result"
            target = Path(tmp) / "target.vcf"
            target.write_text(VCF)
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix, "bgen": "phased"})
            self.assertEqual(first.returncode, 0, first.stderr)
            vcf = prefix.with_suffix(".vcf.gz")
            others = [g for g in os.getgroups() if g != vcf.stat().st_gid]
            if not others:
                self.skipTest("needs membership of a second group")
            data = [prefix.with_suffix(s) for s in (".vcf.gz", ".bgen", ".info", ".sample")]
            for path in data:
                os.chown(path, -1, others[0])
            old = vcf.read_bytes()
            rerun = run({"gt": target, "out": prefix, "bgen": "phased"})
            self.assertEqual(rerun.returncode, 0, rerun.stderr)
            self.assertNotEqual(vcf.read_bytes(), old)
            self.assertEqual({p: p.stat().st_gid for p in data}, {p: others[0] for p in data})

    def test_rerun_without_directory_write_access(self):
        if os.geteuid() == 0:
            self.skipTest("root ignores directory permissions")
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "out"
            out_dir.mkdir()
            prefix = out_dir / "result"
            target = Path(tmp) / "target.vcf"
            target.write_text(VCF)
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix})
            self.assertEqual(first.returncode, 0, first.stderr)
            vcf = prefix.with_suffix(".vcf.gz")
            old, inode = vcf.read_bytes(), vcf.stat().st_ino
            out_dir.chmod(0o555)
            try:
                rerun = run({"gt": target, "out": prefix})
            finally:
                out_dir.chmod(0o755)
            self.assertEqual(rerun.returncode, 0, rerun.stderr)
            self.assertNotEqual(vcf.read_bytes(), old)
            self.assertEqual(vcf.stat().st_ino, inode)

            # A new index needs a directory entry, so refuse before rewriting the VCF.
            rewritten = vcf.read_bytes()
            out_dir.chmod(0o555)
            try:
                indexed = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix, "tbi": "true"})
            finally:
                out_dir.chmod(0o755)
            self.assertEqual(indexed.returncode, 1, indexed.stderr)
            self.assertIn(f"Error staging {prefix}: ", indexed.stderr)
            self.assertEqual(vcf.read_bytes(), rewritten)

    def test_rerun_where_only_subdirectories_are_denied(self):
        if sys.platform != "darwin" or os.geteuid() == 0:
            self.skipTest("needs a macOS access control entry that applies to this user")
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "out"
            out_dir.mkdir()
            prefix = out_dir / "result"
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix})
            self.assertEqual(first.returncode, 0, first.stderr)
            deny = f"{pwd.getpwuid(os.getuid()).pw_name} deny add_subdirectory"
            subprocess.run(["chmod", "+a", deny, out_dir], check=True)
            try:
                rerun = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix, "tbi": "true"})
            finally:
                subprocess.run(["chmod", "-N", out_dir], check=True)
            self.assertEqual(rerun.returncode, 0, rerun.stderr)
            self.assertTrue(Path(f"{prefix}.vcf.gz.tbi").is_file())

    def test_interrupted_rerun_removes_staged_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "result"
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix, "bgen": "phased"})
            self.assertEqual(first.returncode, 0, first.stderr)
            previous = {prefix.with_suffix(s): prefix.with_suffix(s).read_bytes() for s in (".vcf.gz", ".bgen")}
            fifo = root / "target.vcf"
            os.mkfifo(fifo)
            # An inherited SIG_IGN, as nohup leaves for SIGHUP, must survive staging.
            ignore_hup = ("bash", "-c", 'trap "" HUP; exec "$@"', "ignore-hup")
            proc = subprocess.Popen(
                [*ignore_hup, str(BEAGLE), "nthreads=2", "seed=-99999", f"gt={fifo}", f"out={prefix}", "bgen=phased"],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            try:
                with open(fifo, "w") as feed:
                    # Several 64 KiB reads of whole 40 cM windows reach the
                    # staged VCF. The last partial read then stalls.
                    header = "".join(VCF.splitlines(keepends=True)[:2])
                    record = "1\t{}\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1|0\t0|0\n"
                    feed.write(header + "".join(record.format(100 + 100000 * j) for j in range(5000)))
                    feed.flush()
                    deadline = time.monotonic() + 20
                    while not list(root.glob("result.tmp.*/new.vcf.gz")):
                        self.assertIsNone(proc.poll(), "exited before writing the staged VCF")
                        self.assertLess(time.monotonic(), deadline, "staged VCF never appeared")
                        time.sleep(0.05)
                    proc.send_signal(signal.SIGHUP)
                    time.sleep(0.3)
                    self.assertIsNone(proc.poll(), "an ignored SIGHUP ended the run")
                    proc.send_signal(signal.SIGTERM)
                    self.assertEqual(proc.wait(timeout=20), -signal.SIGTERM)
            finally:
                proc.kill()
                proc.wait()
            self.assertFalse(list(root.glob("result.tmp.*")))
            self.assertEqual({p: p.read_bytes() for p in previous}, previous)

    def test_interrupted_fresh_run_removes_partial_bgen(self):
        for mode in ("phased", "plink2"):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                fifo = root / "target.vcf"
                os.mkfifo(fifo)
                proc = subprocess.Popen(
                    [str(BEAGLE), "nthreads=2", "seed=-99999", f"gt={fifo}", f"out={root / 'result'}", f"bgen={mode}"],
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                try:
                    with open(fifo, "w") as feed:
                        # Whole 40 cM windows reach the BGEN files. The last partial read then stalls.
                        header = "".join(VCF.splitlines(keepends=True)[:2])
                        record = "1\t{}\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1|0\t0|0\n"
                        feed.write(header + "".join(record.format(100 + 100000 * j) for j in range(5000)))
                        feed.flush()
                        deadline = time.monotonic() + 20
                        partial = [root / "result.bgen", root / "result.info"]
                        while not all(p.exists() and p.stat().st_size > 0 for p in partial):
                            self.assertIsNone(proc.poll(), "exited before writing the BGEN files")
                            self.assertLess(time.monotonic(), deadline, "the BGEN files never filled")
                            time.sleep(0.05)
                        proc.send_signal(signal.SIGTERM)
                        self.assertEqual(proc.wait(timeout=20), -signal.SIGTERM)
                        self.assertEqual(proc.stderr.read(), "")
                finally:
                    proc.kill()
                    proc.wait()
                    proc.stderr.close()
                self.assertEqual({p.name for p in root.iterdir()}, {"target.vcf", "result.log", "result.vcf.gz"})

    def test_interrupt_while_creating_bgen_removes_it(self):
        if sys.platform != "darwin":
            self.skipTest("interrupts the run around open with a macOS interposer")
        # The pause on either side of the creation lets the interrupt end the run there, if nothing holds it off.
        # If the lock does, main stops in fdopen, before it writes, so it cannot complete the BGEN files first.
        interrupt_around_open = (
            "#define _DARWIN_C_SOURCE\n"  # names the same fdopen as run_outputs.c does
            "#include <fcntl.h>\n#include <signal.h>\n#include <stdarg.h>\n#include <stdio.h>\n#include <stdlib.h>\n"
            "#include <string.h>\n#include <unistd.h>\nstatic int interrupted;\n"
            "static FILE *replacement_fdopen(int fd, const char *mode) {\n"
            "    while (interrupted) pause();\n    return fdopen(fd, mode);\n}\n"
            "static void interrupt_at(const char *path, const char *side) {\n"
            '    if (!strstr(path, getenv("INTERRUPT_AT")) || strcmp(side, getenv("INTERRUPT_SIDE"))) return;\n'
            "    interrupted = 1;\n    kill(getpid(), SIGTERM);\n    usleep(300000);\n}\n"
            "static int replacement_open(const char *path, int flags, ...) {\n"
            "    va_list ap;\n    va_start(ap, flags);\n"
            "    int mode = flags & O_CREAT ? va_arg(ap, int) : 0;\n    va_end(ap);\n"
            '    interrupt_at(path, "before");\n    int fd = open(path, flags, mode);\n'
            '    interrupt_at(path, "after");\n    return fd;\n}\n'
        )
        with tempfile.TemporaryDirectory() as build:
            env = interposer(Path(build) / "open.dylib", interrupt_around_open, "open", "fdopen")
            for suffix in (".bgen", ".info", ".sample"):
                for side in ("before", "after"):
                    with self.subTest(suffix=suffix, side=side), tempfile.TemporaryDirectory() as tmp:
                        root = Path(tmp)
                        proc = run(
                            {"gt": ROOT / "data/ref.vcf.gz", "out": root / "result", "bgen": "phased"},
                            env={**env, "INTERRUPT_AT": "/result" + suffix, "INTERRUPT_SIDE": side},
                        )
                        self.assertEqual(proc.returncode, -signal.SIGTERM, proc.stderr)
                        self.assertEqual(proc.stderr, "")
                        self.assertLessEqual({p.name for p in root.iterdir()}, {"result.log", "result.vcf.gz"})

    def test_interrupt_after_bgen_completion_keeps_it(self):
        if sys.platform != "darwin":
            self.skipTest("interrupts the run in fclose with a macOS interposer")
        # Main closes the log after it completes the BGEN files, and stops there.
        interrupt_at_log_close = (
            "#include <fcntl.h>\n#include <signal.h>\n#include <stdio.h>\n#include <string.h>\n#include <sys/param.h>\n"
            "#include <unistd.h>\n"
            "static int replacement_fclose(FILE *f) {\n"
            '    char path[MAXPATHLEN] = "";\n    fcntl(fileno(f), F_GETPATH, path);\n'
            '    if (strstr(path, "/result.log")) {\n'
            "        kill(getpid(), SIGTERM);\n        for (;;) pause();\n    }\n"
            "    return fclose(f);\n}\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            env = interposer(Path(tmp) / "fclose.dylib", interrupt_at_log_close, "fclose")
            files = {}
            for name, run_env, status in (("whole", None, 0), ("interrupted", env, -signal.SIGTERM)):
                out = Path(tmp) / name / "result"
                out.parent.mkdir()
                proc = run({"gt": ROOT / "data/ref.vcf.gz", "out": out, "bgen": "phased"}, env=run_env)
                self.assertEqual(proc.returncode, status, proc.stderr)
                files[name] = [out.with_suffix(suffix).read_bytes() for suffix in (".bgen", ".info", ".sample")]
            self.assertEqual(files["interrupted"], files["whole"])

    def test_early_end_spares_bgen_with_old_contents(self):
        if sys.platform != "darwin" or os.geteuid() == 0:
            self.skipTest("needs a macOS interposer and an access control entry that applies to this user")
        # The pause in ftruncate lets the interrupt end the run there, if nothing holds it off. If the
        # lock does, main stops in fdopen, the next call, before anything is written.
        end_around_ftruncate = (
            "#define _DARWIN_C_SOURCE\n"  # names the same fdopen as run_outputs.c does
            "#include <errno.h>\n#include <fcntl.h>\n#include <signal.h>\n#include <stdio.h>\n#include <stdlib.h>\n"
            "#include <string.h>\n#include <sys/param.h>\n#include <unistd.h>\nstatic int interrupted;\n"
            "static void interrupt(void) { interrupted = 1; kill(getpid(), SIGTERM); usleep(300000); }\n"
            "static FILE *replacement_fdopen(int fd, const char *mode) {\n"
            "    while (interrupted) pause();\n    return fdopen(fd, mode);\n}\n"
            "static int replacement_ftruncate(int fd, off_t size) {\n"
            '    char path[MAXPATHLEN], *suffix = NULL, *end = getenv("END");\n'
            "    if (fcntl(fd, F_GETPATH, path) == 0) suffix = strrchr(path, '.');\n"
            '    if (!suffix || strcmp(suffix, getenv("END_AT"))) return ftruncate(fd, size);\n'
            '    if (!strcmp(end, "error")) { errno = EIO; return -1; }\n'
            '    if (!strcmp(end, "before")) interrupt();\n    int rc = ftruncate(fd, size);\n'
            '    if (!strcmp(end, "after")) interrupt();\n    return rc;\n}\n'
        )
        with tempfile.TemporaryDirectory() as build:
            env = interposer(Path(build) / "ftruncate.dylib", end_around_ftruncate, "ftruncate", "fdopen")
            deny = f"{pwd.getpwuid(os.getuid()).pw_name} deny add_subdirectory"
            for old_file in ("symlink", "hardlink", "only name"):
                for suffix in (".bgen", ".info", ".sample"):
                    for end in ("before", "after", "error"):
                        with (
                            self.subTest(old_file=old_file, suffix=suffix, end=end),
                            tempfile.TemporaryDirectory() as tmp,
                        ):
                            dest = Path(tmp) / f"result{suffix}"
                            old = dest if old_file == "only name" else Path(tmp) / f"old{suffix}"
                            old.write_text("old\n")
                            if old_file == "only name":
                                # The run cannot make its staging directory, so it writes over the file.
                                subprocess.run(["chmod", "+a", deny, tmp], check=True)
                            else:
                                (os.symlink if old_file == "symlink" else os.link)(old, dest)
                            # Held open, the old file can be read after its last name is gone.
                            with old.open() as held:
                                proc = run(
                                    {"gt": ROOT / "data/ref.vcf.gz", "out": Path(tmp) / "result", "bgen": "phased"},
                                    env={**env, "END_AT": suffix, "END": end},
                                )
                                found = (os.path.lexists(dest), held.read())
                            self.assertEqual(proc.returncode, 1 if end == "error" else -signal.SIGTERM, proc.stderr)
                            # The run empties the file unless ftruncate fails, and removes only an emptied one.
                            self.assertEqual(found, (True, "old\n") if end == "error" else (False, ""))

    def test_failed_truncation_keeps_linked_bgen(self):
        if sys.platform != "linux":
            self.skipTest("seals a Linux memory file against truncation")
        for suffix in (".bgen", ".info", ".sample"):
            # The run without a seal succeeds, so only the seal can fail the other one.
            for sealed in (False, True):
                with self.subTest(suffix=suffix, sealed=sealed), tempfile.TemporaryDirectory() as tmp:
                    old = os.memfd_create("old", os.MFD_ALLOW_SEALING)
                    try:
                        os.write(old, b"old\n")
                        if sealed:
                            fcntl.fcntl(old, fcntl.F_ADD_SEALS, fcntl.F_SEAL_SHRINK)
                        dest = Path(tmp) / f"result{suffix}"
                        dest.symlink_to(f"/proc/{os.getpid()}/fd/{old}")
                        proc = run({"gt": ROOT / "data/ref.vcf.gz", "out": Path(tmp) / "result", "bgen": "phased"})
                        self.assertEqual(proc.returncode, int(sealed), proc.stderr)
                        self.assertTrue(dest.is_symlink(), "the link went although its file is whole")
                        self.assertEqual(os.pread(old, 16, 0) == b"old\n", sealed)
                        if sealed:
                            self.assertIn(str(dest), proc.stderr)
                    finally:
                        os.close(old)

    def test_interrupt_while_opening_bgen_fifo_ends_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Nothing reads this FIFO, so main blocks where it opens the BGEN file.
            os.mkfifo(root / "result.bgen")
            proc = subprocess.Popen(
                [str(BEAGLE), "nthreads=2", f"gt={ROOT / 'data/ref.vcf.gz'}", f"out={root / 'result'}", "bgen=phased"],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            try:
                time.sleep(1)
                self.assertIsNone(proc.poll(), "the run did not wait for a reader")
                proc.send_signal(signal.SIGTERM)
                self.assertEqual(proc.wait(timeout=20), -signal.SIGTERM)
            finally:
                proc.kill()
                proc.wait()
            self.assertFalse((root / "result.info").exists())
            self.assertFalse((root / "result.vcf.gz").exists())

    def test_second_interrupt_waits_for_cleanup(self):
        if sys.platform != "darwin":
            self.skipTest("slows unlink with a macOS interposer")
        slow_unlink = (
            "#include <string.h>\n#include <unistd.h>\n"
            'static int slow(const char *p) { if (strstr(p, "/new.")) usleep(500000); return unlink(p); }\n'
            "__attribute__((used)) static struct { const void *r, *o; } interpose[]\n"
            '    __attribute__((section("__DATA,__interpose"))) = {{(const void *)slow, (const void *)unlink}};\n'
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "result"
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix, "bgen": "phased"})
            self.assertEqual(first.returncode, 0, first.stderr)
            dylib = root / "slow_unlink.dylib"
            subprocess.run(["cc", "-dynamiclib", "-o", dylib, "-x", "c", "-"], input=slow_unlink, text=True, check=True)
            fifo = root / "target.vcf"
            os.mkfifo(fifo)
            proc = subprocess.Popen(
                [str(BEAGLE), "nthreads=2", "seed=-99999", f"gt={fifo}", f"out={prefix}", "bgen=phased"],
                env={**os.environ, "DYLD_INSERT_LIBRARIES": str(dylib)},
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            try:
                with open(fifo, "w") as feed:
                    header = "".join(VCF.splitlines(keepends=True)[:2])
                    record = "1\t{}\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1|0\t0|0\n"
                    feed.write(header + "".join(record.format(100 + 100000 * j) for j in range(5000)))
                    feed.flush()
                    deadline = time.monotonic() + 20
                    while not list(root.glob("result.tmp.*/new.vcf.gz")):
                        self.assertIsNone(proc.poll(), "exited before writing the staged VCF")
                        self.assertLess(time.monotonic(), deadline, "staged VCF never appeared")
                        time.sleep(0.05)
                    # The second arrives while the first is removing files.
                    proc.send_signal(signal.SIGTERM)
                    time.sleep(0.2)
                    proc.send_signal(signal.SIGTERM)
                    self.assertEqual(proc.wait(timeout=20), -signal.SIGTERM)
            finally:
                proc.kill()
                proc.wait()
            self.assertFalse(list(root.glob("result.tmp.*")))

    def test_interrupt_while_staging_removes_private_directory(self):
        if sys.platform != "darwin":
            self.skipTest("slows mkdtemp with a macOS interposer")
        slow_mkdtemp = (
            "#include <stdlib.h>\n#include <string.h>\n#include <unistd.h>\n"
            "static char *replacement_mkdtemp(char *t) {\n"
            '    char *d = mkdtemp(t);\n    if (d && strstr(t, ".tmp.")) usleep(1000000);\n    return d;\n}\n'
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "result"
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix})
            self.assertEqual(first.returncode, 0, first.stderr)
            # Bytes no rerun writes, so the checks below tell the old file from a new one.
            previous = b"previous run\n"
            prefix.with_suffix(".vcf.gz").write_bytes(previous)
            proc = subprocess.Popen(
                [str(BEAGLE), "nthreads=2", "seed=-99999", f"gt={ROOT / 'data/ref.vcf.gz'}", f"out={prefix}"],
                env=interposer(root / "slow_mkdtemp.dylib", slow_mkdtemp, "mkdtemp"),
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            try:
                deadline = time.monotonic() + 20
                while not list(root.glob("result.tmp.*")):
                    self.assertIsNone(proc.poll(), "exited before staging")
                    self.assertLess(time.monotonic(), deadline, "private directory never appeared")
                    time.sleep(0.01)
                # mkdtemp has returned and nothing takes interrupts yet.
                proc.send_signal(signal.SIGTERM)
                self.assertEqual(proc.wait(timeout=20), -signal.SIGTERM)
            finally:
                proc.kill()
                proc.wait()
            self.assertFalse(list(root.glob("result.tmp.*")))
            self.assertEqual(prefix.with_suffix(".vcf.gz").read_bytes(), previous)

    def test_interrupt_during_error_cleanup_removes_private_directory(self):
        if sys.platform != "darwin":
            self.skipTest("slows unlink with a macOS interposer")
        slow_unlink = (
            "#include <string.h>\n#include <unistd.h>\n"
            'static int replacement_unlink(const char *p) { if (strstr(p, "/new.")) usleep(1000000); return unlink(p); }\n'
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "result"
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix})
            self.assertEqual(first.returncode, 0, first.stderr)
            # Bytes no rerun writes, so the checks below tell the old file from a new one.
            previous = b"previous run\n"
            prefix.with_suffix(".vcf.gz").write_bytes(previous)
            target = root / "target.vcf"
            target.write_text(VCF + "1\t300\tv3\tA\n")
            proc = subprocess.Popen(
                [str(BEAGLE), "nthreads=2", "seed=-99999", f"gt={target}", f"out={prefix}"],
                env=interposer(root / "slow_unlink.dylib", slow_unlink, "unlink"),
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
            )
            try:
                # util_exit prints before exit() runs the cleanup, whose first unlink sleeps.
                self.assertIn("does not contain 8 tabs", proc.stderr.readline())
                proc.send_signal(signal.SIGTERM)
                self.assertIn(proc.wait(timeout=20), (1, -signal.SIGTERM))
            finally:
                proc.kill()
                proc.wait()
                proc.stderr.close()
            self.assertFalse(list(root.glob("result.tmp.*")))
            self.assertEqual(prefix.with_suffix(".vcf.gz").read_bytes(), previous)

    def test_interrupt_while_creating_index_removes_private_directory(self):
        if sys.platform != "darwin":
            self.skipTest("slows open and unlink with a macOS interposer")
        # Main creates the staged index after the cleanup's unlink of it and before its rmdir.
        create_during_cleanup = (
            "#include <fcntl.h>\n#include <signal.h>\n#include <stdarg.h>\n#include <string.h>\n#include <unistd.h>\n"
            "static int replacement_open(const char *path, int flags, ...) {\n"
            "    va_list ap;\n    va_start(ap, flags);\n"
            "    int mode = flags & O_CREAT ? va_arg(ap, int) : 0;\n    va_end(ap);\n"
            '    if (strstr(path, "/new.vcf.gz.tbi")) {\n'
            "        kill(getpid(), SIGTERM);\n        usleep(300000);\n    }\n"
            "    return open(path, flags, mode);\n}\n"
            "static int replacement_unlink(const char *path) {\n"
            "    int r = unlink(path);\n"
            '    if (strstr(path, "/new.vcf.gz.tbi")) usleep(600000);\n'
            "    return r;\n}\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "result"
            # Bytes no rerun writes, so the checks below tell the old file from a new one.
            previous = b"previous run\n"
            prefix.with_suffix(".vcf.gz").write_bytes(previous)
            rerun = run(
                {"gt": ROOT / "data/ref.vcf.gz", "out": prefix, "tbi": "true"},
                env=interposer(root / "create.dylib", create_during_cleanup, "open", "unlink"),
            )
            self.assertEqual(rerun.returncode, -signal.SIGTERM, rerun.stderr)
            self.assertFalse(list(root.glob("result.tmp.*")))
            self.assertEqual(prefix.with_suffix(".vcf.gz").read_bytes(), previous)

    def test_interrupt_before_publication_reports_no_error(self):
        if sys.platform != "darwin":
            self.skipTest("interrupts the run inside chmod with a macOS interposer")
        # Main finds its staged file gone while the interrupt thread is still removing the directory.
        interrupt_in_chmod = (
            "#include <signal.h>\n#include <sys/stat.h>\n#include <unistd.h>\n"
            "static int replacement_chmod(const char *path, mode_t mode) {\n"
            "    kill(getpid(), SIGTERM);\n    usleep(300000);\n    return chmod(path, mode);\n}\n"
            "static int replacement_rmdir(const char *path) { usleep(1000000); return rmdir(path); }\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            vcf = root / "result.vcf.gz"
            vcf.write_bytes(b"previous run\n")
            rerun = run(
                {"gt": ROOT / "data/ref.vcf.gz", "out": root / "result"},
                env=interposer(root / "interrupt.dylib", interrupt_in_chmod, "chmod", "rmdir"),
            )
            self.assertEqual(rerun.returncode, -signal.SIGTERM, rerun.stderr)
            self.assertEqual(rerun.stderr, "")
            self.assertEqual(vcf.read_bytes(), b"previous run\n")
            self.assertFalse(list(root.glob("result.tmp.*")))

    def test_exit_or_interrupt_during_publication_waits_for_it(self):
        if sys.platform != "darwin":
            self.skipTest("ends the run inside rename with a macOS interposer")
        # Main is still in rename, with the old VCF set aside, when the run is told to end.
        # Main then stops where it joins the reader threads, so it cannot finish the run first.
        end_after_backup = (
            "#include <dlfcn.h>\n#include <pthread.h>\n#include <signal.h>\n#include <stdio.h>\n#include <stdlib.h>\n"
            "#include <string.h>\n#include <unistd.h>\n"
            "static int ending;\n"
            "static void *report(void *arg) {\n"
            '    ((void (*)(const char *, ...))dlsym(RTLD_DEFAULT, "util_exit"))("injected error");\n'
            "    return arg;\n}\n"
            "static int replacement_rename(const char *from, const char *to) {\n"
            "    int r = rename(from, to);\n"
            '    if (r == 0 && strstr(to, "/old.")) {\n'
            "        pthread_t t;\n        ending = 1;\n"
            '        if (getenv("END_BY_SIGNAL")) kill(getpid(), SIGTERM);\n'
            "        else pthread_create(&t, NULL, report, NULL);\n"
            "        usleep(500000);\n    }\n"
            "    return r;\n}\n"
            "static int replacement_pthread_join(pthread_t t, void **result) {\n"
            "    while (ending) pause();\n    return pthread_join(t, result);\n}\n"
        )
        for extra, status in (({}, 1), ({"END_BY_SIGNAL": "1"}, -signal.SIGTERM)):
            with self.subTest(status=status), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                vcf = root / "result.vcf.gz"
                vcf.write_bytes(b"previous run\n")
                rerun = run(
                    {"gt": ROOT / "data/ref.vcf.gz", "out": root / "result"},
                    env={**interposer(root / "end.dylib", end_after_backup, "rename", "pthread_join"), **extra},
                )
                self.assertEqual(rerun.returncode, status, rerun.stderr)
                self.assertTrue(gzip.decompress(vcf.read_bytes()).startswith(b"##fileformat=VCF"))
                self.assertFalse(list(root.glob("result.tmp.*")))

    def test_error_on_another_thread_at_publication_removes_private_directory(self):
        if sys.platform != "darwin":
            self.skipTest("reports an error from a second thread with a macOS interposer")
        # The last check before publication starts a thread that calls util_exit and
        # waits until it has passed util_exit's report check. That thread then
        # sleeps in its fflush, so main takes the lock before its exit() discards.
        report_at_publication = (
            "#include <dlfcn.h>\n#include <pthread.h>\n#include <stdbool.h>\n#include <stdio.h>\n"
            "#include <string.h>\n#include <sys/stat.h>\n#include <unistd.h>\n"
            "static __thread bool reporter;\n"
            "static void *report(void *arg) {\n"
            "    (void)arg;\n    reporter = true;\n"
            '    ((void (*)(const char *, ...))dlsym(RTLD_DEFAULT, "util_exit"))("injected error");\n'
            "    return NULL;\n}\n"
            "static int replacement_chmod(const char *path, mode_t mode) {\n"
            "    static bool started;\n"
            '    if (!started && strstr(path, "/new.")) {\n'
            '        bool (*exiting)(void) = (bool (*)(void))dlsym(RTLD_DEFAULT, "util_exiting");\n'
            "        pthread_t t;\n        started = true;\n        pthread_create(&t, NULL, report, NULL);\n"
            "        while (!exiting()) usleep(1000);\n    }\n"
            "    return chmod(path, mode);\n}\n"
            "static int replacement_fflush(FILE *f) {\n"
            "    if (reporter) sleep(1);\n    return fflush(f);\n}\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "result"
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix})
            self.assertEqual(first.returncode, 0, first.stderr)
            # Bytes no rerun writes, so the checks below tell the old file from a new one.
            previous = b"previous run\n"
            prefix.with_suffix(".vcf.gz").write_bytes(previous)
            rerun = run(
                {"gt": ROOT / "data/ref.vcf.gz", "out": prefix},
                env=interposer(root / "report.dylib", report_at_publication, "chmod", "fflush"),
            )
            self.assertEqual(rerun.returncode, 1, rerun.stderr)
            self.assertIn("injected error", rerun.stderr)
            self.assertEqual(prefix.with_suffix(".vcf.gz").read_bytes(), previous)
            self.assertFalse(list(root.glob("result.tmp.*")))

    def test_failed_restoration_keeps_new_files(self):
        if sys.platform != "darwin":
            self.skipTest("fails renames with a macOS interposer")
        fail_install_and_restore = (
            "#include <errno.h>\n#include <stdio.h>\n#include <string.h>\n"
            "static int replacement_rename(const char *from, const char *to) {\n"
            '    if (strstr(from, "/new.") || strstr(from, "/old.")) { errno = EACCES; return -1; }\n'
            "    return rename(from, to);\n}\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "result"
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix})
            self.assertEqual(first.returncode, 0, first.stderr)
            # Bytes no rerun writes, so the checks below tell the old file from a new one.
            previous = b"previous run\n"
            prefix.with_suffix(".vcf.gz").write_bytes(previous)
            rerun = run(
                {"gt": ROOT / "data/ref.vcf.gz", "out": prefix},
                env=interposer(root / "fail_rename.dylib", fail_install_and_restore, "rename"),
            )
            self.assertEqual(rerun.returncode, 1, rerun.stderr)
            self.assertIn("Previous output preserved at", rerun.stderr)
            (staged,) = root.glob("result.tmp.*")
            self.assertEqual((staged / "old.vcf.gz").read_bytes(), previous)
            self.assertTrue((staged / "new.vcf.gz").is_file())

    def test_signal_during_later_exit_work_ends_run(self):
        if sys.platform != "darwin":
            self.skipTest("adds a slow atexit hook with a macOS dylib")
        # Registered before main, so exit() runs it after discard_work.
        late_exit = (
            "#include <fcntl.h>\n#include <stdlib.h>\n#include <unistd.h>\n"
            "static void late(void) {\n"
            '    close(open(getenv("LATE_MARKER"), O_WRONLY | O_CREAT, 0644));\n    sleep(3);\n}\n'
            "__attribute__((constructor)) static void setup(void) { atexit(late); }\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "result"
            first = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix})
            self.assertEqual(first.returncode, 0, first.stderr)
            dylib = root / "late_exit.dylib"
            subprocess.run(["cc", "-dynamiclib", "-o", dylib, "-x", "c", "-"], input=late_exit, text=True, check=True)
            marker = root / "in-exit"
            proc = subprocess.Popen(
                [str(BEAGLE), "nthreads=2", "seed=-99999", f"gt={ROOT / 'data/ref.vcf.gz'}", f"out={prefix}"],
                env={**os.environ, "DYLD_INSERT_LIBRARIES": str(dylib), "LATE_MARKER": str(marker)},
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            try:
                deadline = time.monotonic() + 20
                while not marker.exists():
                    self.assertIsNone(proc.poll(), "exited before the late atexit hook")
                    self.assertLess(time.monotonic(), deadline, "the late atexit hook never ran")
                    time.sleep(0.01)
                sent = time.monotonic()
                proc.send_signal(signal.SIGTERM)
                self.assertEqual(proc.wait(timeout=20), -signal.SIGTERM)
                self.assertLess(time.monotonic() - sent, 2)
            finally:
                proc.kill()
                proc.wait()

    def test_late_sample_open_failure_preserves_previous_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "result"
            sample = prefix.with_suffix(".sample")
            sample.mkdir()
            previous = {prefix.with_suffix(s): s.encode() for s in (".vcf.gz", ".vcf.gz.tbi", ".bgen", ".info")}
            for path, data in previous.items():
                path.write_bytes(data)
            proc = run({"gt": ROOT / "data/ref.vcf.gz", "out": prefix, "bgen": "phased", "tbi": "true"})
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertEqual(proc.stderr.strip(), f"Error opening {sample}")
            self.assertTrue(sample.is_dir())
            self.assertEqual({p: p.read_bytes() for p in previous}, previous)
            self.assertFalse(list(Path(tmp).glob("result.tmp.*")))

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

    def test_log_collision_without_bgen(self):
        self.collision("gt", ".log", None)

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


if __name__ == "__main__":
    unittest.main()
