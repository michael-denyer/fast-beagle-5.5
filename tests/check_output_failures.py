#!/usr/bin/env python3
"""Check what runs of a Beagle binary report and which files they leave.

Runs every tests/output_failures/<name>_test.py, so a new part needs only its
file. unittest skips a file whose <name> is not a Python identifier.

Usage: tests/check_output_failures.py [beagle [unittest options]]
The default binary is build/beagle. -k selects tests by file, class or test
name: -k collisions runs one part.
"""

import sys
import unittest
from pathlib import Path

sys.dont_write_bytecode = True  # .gitignore does not cover the parts' __pycache__


def load_tests(loader, _tests, _pattern):
    return loader.discover(Path(__file__).resolve().parent / "output_failures", pattern="*_test.py")


if __name__ == "__main__":
    # The harness reads the binary from sys.argv[1].
    unittest.main(argv=[sys.argv[0], *sys.argv[2:]])
