# add_haploid — breeze lane: no bug found in the encoding, under assumptions

For every marker (n ≥ 1, ALT `.` included) and every `ap`/`gp` setting, one haploid sample's text lines up with the record's FORMAT column: each value sits in its key's subfield, GT, DS and AP1 get their `Number=` counts, and AP2 and GP are dropped as trailing subfields.

## What was checked

- **Property**: `bad = 0` (no value printed outside its FORMAT key's subfield in `GT:DS[:AP1:AP2][:GP]`), `cGT = 1`, `cDS = n − 1`, `cAP1 = ap·(n − 1)`, `cAP2 = 0`, `cGP = 0`. Sources: `window_writer_rec_begin` (FORMAT), the `##FORMAT` lines in `window_writer_open` (`Number=`), VCF 4.2 §1.4.2 positional subfields and "Trailing fields can be dropped", read in the spec PDF (`INPUT.md`). Upstream Beagle 5.5's haploid path (`java/src/imp/ImputedRecBuilder.java:194-213`) has the same shape: GT, DS, AP1 when `ap`, no AP2 or GP. The same layout is pinned by `tests/check_records.py` for n = 1, 2, 3 with `ap` and `gp` on.
- **Inputs**: n ≥ 1 (unbounded above), `ap`, `gp` ∈ {0, 1}. `add_haploid` has no value-dependent branch that prints text, so the probabilities are not an input.
- **Not checked**: termination; the printed values (probability scaling, `ds()` rounding and formatting, `max_index` ties); whether AP2 and GP should print `.` instead of being dropped (VCF allows either); mixed haploid and diploid samples in one record beyond each sample's own text; INFO (`DR2`, `AF`); BGEN; BGZF and index writing; the threaded output pipeline; allocation failure (the process exits).
- **Native-run check**: `difftest/run.sh`, one haploid sample through the public `window_writer` API, driver with ASan/UBSan, on n = 1..7 × `ap` × `gp`: 28 agreed, 0 disagreed, 0 failed to run; all 28 satisfy the spec on both sides. The native side is judged by `observe.py` (VCF `Number=` counts, trailing subfields may be absent), independently of `spec`.
- **Approximations**: values abstracted to one token each; `scale`, `max_index`, dose sums, trace and BGEN omitted because none writes the sample text; `under` for allocation failure. Details in `LEDGER.md`.

## Evidence

`Verify.lean`, theorem `add_haploid_ok : Holds spec prog`, a WP proof: `emitGT_wp`, `dsLoop_wp` and `ap1Loop_wp` (the two loops, for n ≥ 1, with the column after each split on n = 1 versus n ≥ 2), `apWhen_wp`, `haploid_wp`, chained with `WpD.seq_ok`. `breeze_check.py`: `PASS add_haploid_ok (wp proof)`. Axioms: `propext`, `Classical.choice`, `Quot.sound`. Freeze hash `27c24360…6a2c29`; the first freeze `6b83c2d1…f21103d` was taken before the `## Proof` header existed and so covered the closing `end` line, and the region's text above the header is byte-identical to it (`LEDGER.md`, Frozen). Lean compiles: 4 of 25, counting the differential runner as `proof-recipes.md` does (runner, clean; spec only, clean; proof, one `simp made no progress`; proof, clean). Also: one axiom-print build of a scratch copy, and three `breeze_check.py` runs (`FAIL frozen` before the re-freeze was recorded in `LEDGER.md`, then `PASS`, then `PASS` again after the INPUT/LEDGER/REPORT source notes were added). `preflight.sh --lane breeze --semantics wp`: `PREFLIGHT OK` (run this session, before this run).

## Trust

| what | basis |
|---|---|
| the encoding | agent-written; correspondence, restrictions and spec mapping in `LEDGER.md`; native check agreed on 28/28 inputs |
| the theorem | kernel-checked; says nothing about termination or about the omitted value computations |
