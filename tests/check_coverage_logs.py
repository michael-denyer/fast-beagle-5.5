"""Checks that a failed tests/check-coverage.sh prints its checks' logs.

It removes build/, and the logs with it, when it ends. Runs the script on stub
checks, without a compiler or gcovr.

Usage: python3 tests/check_coverage_logs.py
"""

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILING_CHECKS = """#!/bin/bash
mkdir -p build/obj
touch build/obj/instrumented.o
echo "why $GATE_GROUP failed" > "build/check-c-$GATE_GROUP.log"
exit 1
"""


def write_script(path, text):
    path.parent.mkdir(exist_ok=True)
    path.write_text(text)
    path.chmod(0o755)


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    write_script(root / "tests/gate-steps.sh", FAILING_CHECKS)
    write_script(root / "bin/uv", "#!/bin/bash\n")
    shutil.copy(ROOT / "tests/check-coverage.sh", root / "tests")
    shutil.copy(ROOT / "Makefile", root)
    env = {**os.environ, "PATH": f"{root / 'bin'}:{os.environ['PATH']}"}
    script = root / "tests/check-coverage.sh"
    proc = subprocess.run([script], env=env, capture_output=True, text=True, check=False)
    cleaned = not (root / "build").exists()

missing = [group for group in ("core", "bgen") if f"why {group} failed" not in proc.stdout]
if proc.returncode != 1 or missing or not cleaned:
    print(f"FAIL exit {proc.returncode}, logs not printed: {missing}, build/ removed: {cleaned}")
    print(proc.stdout + proc.stderr)
    sys.exit(1)
print("PASS a failed coverage run prints its logs and removes the instrumented build")
