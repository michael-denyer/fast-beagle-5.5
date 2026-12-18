# /// script
# requires-python = ">=3.10,<3.13"
# dependencies = ["hypothesis==6.168.1"]
# [tool.uv]
# exclude-newer = "2026-09-26T00:00:00Z"
# ///
"""Stateful test of the composite-haplotype tracker against a reference model.

Usage: uv run --python 3.12 --script tests/check_tracker_model.py LIBRARY [--examples N] [--random]

Hypothesis sends comp_hap_tracker in src/beagleutil/comp_hap_queue.c random
sequences of observations and clears, through the wrapper
tests/beagleutil/tracker_ffi.c built as LIBRARY, with 6 haplotypes,
max_states=3 and min_steps=3. Steps never decrease and restart at 0 after a
clear, as they do in the callers. A model written from the header's contract
predicts each observation's change: a tracked haplotype moves no segment; an
untracked one retires the segment whose haplotype has the least last-observed
step when the tracker is full or that step is min_steps or more behind, and
otherwise adds a segment. A retired segment reports its start and the midpoint
of the two steps as its end. The tracker's haplotype in each slot must match the
model's after every call. Among haplotypes with equal steps, any may be
retired: tests/beagleutil/tracker_test.c fixes the order Java's heap gives.
A failure is shrunk to the shortest sequence of calls and printed as Python.

Without --random the examples are the same on every run (the gate's mode).
"""

import argparse
import ctypes

from hypothesis import settings
from hypothesis import strategies as st
from hypothesis.stateful import RuleBasedStateMachine, invariant, rule, run_state_machine_as_test

N_HAPS = 6
MAX_STATES = 3
MIN_STEPS = 3

lib = None  # the wrapper library, set by load()


def load(path):
    global lib
    lib = ctypes.CDLL(path)
    lib.chq_new.argtypes = [ctypes.c_int, ctypes.c_int]
    lib.chq_new.restype = ctypes.c_void_p
    lib.chq_free.argtypes = [ctypes.c_void_p]
    lib.chq_free.restype = None
    lib.chq_observe.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int)]
    lib.chq_observe.restype = None
    lib.chq_clear.argtypes = [ctypes.c_void_p]
    lib.chq_clear.restype = None
    lib.chq_size.argtypes = [ctypes.c_void_p]
    lib.chq_hap.argtypes = [ctypes.c_void_p, ctypes.c_int]


class Tracker(RuleBasedStateMachine):
    def __init__(self):
        super().__init__()
        self.t = lib.chq_new(MAX_STATES, N_HAPS)
        self.step = 0
        self.slots = []  # [hap, start step] for each composite haplotype index
        self.last = {}  # each tracked haplotype's last observed step

    def teardown(self):
        lib.chq_free(self.t)

    @rule(hap=st.integers(0, N_HAPS - 1), advance=st.integers(0, 2))
    def observe(self, hap, advance):
        self.step += advance
        out = (ctypes.c_int * 4)()
        lib.chq_observe(self.t, hap, self.step, MIN_STEPS, out)
        index, old_hap, start, end = out
        if hap in self.last:
            assert (index, old_hap) == (-1, -1), f"tracked haplotype {hap} changed slot {index}"
        else:
            least = min(self.last.values(), default=None)
            full = len(self.slots) == MAX_STATES
            stale = least is not None and self.step - least >= MIN_STEPS
            if full or stale:
                assert old_hap in self.last and self.last[old_hap] == least, (
                    f"retired {old_hap}, but the least last-observed step is {least}: {self.last}"
                )
                mid = (least + self.step) // 2
                assert (index, start, end) == (self.slot_of(old_hap), self.slots[index][1], mid), (
                    f"retired slot {index} [{start}, {end}), model has {self.slots}, end {mid}"
                )
                del self.last[old_hap]
                self.slots[index] = [hap, mid]
            else:
                assert (index, old_hap) == (len(self.slots), -1), f"added slot {index} retiring {old_hap}"
                self.slots.append([hap, 0])
        self.last[hap] = self.step

    @rule()
    def clear(self):
        lib.chq_clear(self.t)
        self.step = 0
        self.slots = []
        self.last = {}

    def slot_of(self, hap):
        return next(i for i, (h, _) in enumerate(self.slots) if h == hap)

    @invariant()
    def slots_match(self):
        haps = [lib.chq_hap(self.t, i) for i in range(lib.chq_size(self.t))]
        assert haps == [h for h, _ in self.slots], f"tracker holds {haps}, model {self.slots}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("library", help="the shared library built from tests/beagleutil/tracker_ffi.c")
    ap.add_argument("--examples", type=int, default=200)
    ap.add_argument("--random", action="store_true", help="new examples on every run")
    a = ap.parse_args()
    load(a.library)
    run_state_machine_as_test(
        Tracker,
        settings=settings(
            max_examples=a.examples,
            stateful_step_count=20,
            derandomize=not a.random,
            database=None,
            deadline=None,
            print_blob=True,
        ),
    )
    print(f"PASS tracker model: {a.examples} examples")


if __name__ == "__main__":
    main()
