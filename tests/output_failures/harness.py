"""The Beagle binary under test, a small target VCF and the ways to run the binary on it."""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BEAGLE = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "build/beagle"
PROGRAM = "fast-beagle"
OPTIONAL_SUFFIXES = (".bgen", ".info", ".sample", ".vcf.gz.tbi")
SUFFIXES = (".vcf.gz", ".log", *OPTIONAL_SUFFIXES)
VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
    "1\t100\tv1\tA\tC\t.\t.\t.\tGT\t0|1\t1|0\t0|0\n"
    "1\t200\tv2\tA\tC\t.\t.\t.\tGT\t0|1\t1|0\t0|0\n"
)


def run(args, *, wrapper=(), env=None, timeout=30):
    return subprocess.run(
        [*wrapper, str(BEAGLE), "nthreads=2", "seed=-99999", *[f"{k}={v}" for k, v in args.items()]],
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def preload(path, source):
    """Build a macOS dylib from C source and return an environment that loads it into a run."""
    subprocess.run(["cc", "-dynamiclib", "-o", path, "-x", "c", "-"], input=source, text=True, check=True)
    return {**os.environ, "DYLD_INSERT_LIBRARIES": str(path)}


def interposer(path, code, *originals):
    """Preload a dylib in which code's static function replacement_<name> stands in for each original name."""
    entries = ", ".join(f"{{(const void *)replacement_{name}, (const void *){name}}}" for name in originals)
    return preload(
        path,
        code + "__attribute__((used)) static struct { const void *r, *o; } interpose[]\n"
        f'    __attribute__((section("__DATA,__interpose"))) = {{{entries}}};\n',
    )
