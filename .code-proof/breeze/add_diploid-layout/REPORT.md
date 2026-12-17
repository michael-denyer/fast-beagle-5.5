# add_diploid — breeze lane: bug confirmed (identical in upstream Beagle 5.5)

- Call: `window_writer_rec_probs(r, a1, a2)` for a diploid sample of an imputed record at a marker whose ALT is `.` (n = 1), with `gp=true`; any probabilities (`a1 = {0.5}, a2 = {0.25}` in `replay.c`).
- Claimed violation: the sample prints `0|0:1` under FORMAT `GT:DS:GP` (or `GT:DS:AP1:AP2:GP` with `ap=true`). DS has no values for n = 1 (`Number=A`), so the GP value `1` sits in the subfield FORMAT assigns to DS; a positional VCF reader takes it as DS = 1 and finds no GP. Both the shortcut and the general path do this.
- Legality: ALT `.` is accepted by the marker parser (`src/vcf/marker.c:115`, n = 1); `put_info` has an explicit n = 1 branch; the project's own fixture prints such a record (`tests/output/record_fixture.c`, record `mono`) and `tests/check_records.py:45` asserts `0|0:1`. Reached through the public API.
- Replay: `breeze_replay.py` reported **ERROR**: it compiles every `.c` in the run folder with bare `gcc` and no include paths, so `window_writer.c` cannot find `main/window_writer.h`; valgrind is not installed here either. The same `replay.c`, built against the project's objects with `cc -O0 -g -fsanitize=address,undefined`, printed `GT:DS:GP	0|0:1` and exited 42. Source `src/main/window_writer.c` at `3b89226`, sha256 `d0ceea0e…4f12b`.
- Original-project reproduction: `repro_original.sh` (log in `repro_original.log`) builds `build/beagle` with the Makefile, compiles upstream Beagle 5.5 from the repo's `java/src`, and runs both on `tests/fuzz-regressions/window-stall` with one ALT `.` marker added to the reference panel, `gp=true ap=true seed=1 nthreads=1`. C: `chr7 199000 mmono A . . PASS IMP GT:DS:AP1:AP2:GP 0|0:1 …`, 21 of 21 samples with a value in the DS subfield; exit 42. The Java record is byte-identical, and so is the whole VCF apart from `##filedate`.
- Execution boundary: local builds and runs only, inputs copied from the repo's fixtures, outputs under `/tmp/breeze-scratch`; no network, no credentials, no writes to the source tree (`git status` checked by the script).
- Remaining uncertainty: none about the bytes. Whether this counts as a defect for fast-beagle is a project decision: the output is Beagle's, and the repo's contract is byte identity with Beagle.

## What was checked

- **Property**: every value a diploid sample prints sits in the subfield of its FORMAT key, and each key gets its `Number=` count (GT 1, DS n − 1, AP1/AP2 n − 1 each with `ap`, GP n(n + 1)/2 with `gp`). Sources in `INPUT.md`.
- **Inputs**: n ≥ 1, `ap`, `gp` ∈ {0, 1}, the shortcut test free (`cert`).
- **Not checked**: termination; the printed values themselves (probability scaling, `ds()` rounding, float formatting); `add_haploid`; INFO (`DR2`, `AF`); BGEN; BGZF and index writing; the threaded output pipeline; allocation failure.
- **Native-run check**: `difftest/run.sh`, 56 inputs (n = 1..7 × `ap` × `gp` × `cert`), public API, driver at `-O0 -g` with ASan/UBSan, project objects with the Makefile's flags (`-O2 -ffp-contract=off -fno-fast-math -fwrapv`). Compared colon count, value count and spec verdict: 56 agreed, 0 disagreed, 0 failed to run. Both sides reject exactly the four n = 1, `gp` = 1 inputs.
- **Approximations**: the shortcut's float test is over-approximated by a free input; values are abstracted to "one value" (each `kputw`/`ds()` prints one token without `:` `,` `|`); `scale`, `max_index`, dose sums, trace and BGEN are omitted because none writes the sample text. Details in `LEDGER.md`.

## Evidence

`Verify.lean`, theorem `add_diploid_not_ok : ¬ Holds spec prog`, by one reference-interpreter run from n = 1, `ap` = 0, `gp` = 1, `cert` = 0 (`bad = 1`). `breeze_check.py`: `PASS add_diploid_not_ok (wp refutation)`. Axioms: `propext`, `Classical.choice`, `Quot.sound`. Freeze hash `d0ee7701…13ebc8b`, after two form/audit corrections that left `prog` and `spec` unchanged (`LEDGER.md`, Frozen). Lean compiles of `Verify.lean`: 6 of 25. Outside that budget: a sanity build with a deliberately wrong expected value (failed `decide`, as it should), two bisect builds of a scratch copy for the `sparseCasesOnExt` audit failure, axiom-print builds, and repeat `breeze_check.py` runs; the exact scratch count was not recorded. The refutation was first compiled before the first freeze; later re-freezes moved `open` and the `result` helper only, and `prog` and `spec` text is unchanged. `preflight.sh --lane breeze --semantics wp`: `PREFLIGHT OK`. `difftest/run.sh` re-run against the final frozen file: 56 agreed, 0 disagreed, 0 failed to run.

## Trust

| what | basis |
|---|---|
| the encoding | agent-written; correspondence, restrictions and spec mapping in `LEDGER.md` |
| the witness | reproduced natively through the public API and end to end in `build/beagle`; matches upstream Java byte for byte |

## Suggested fix (not applied, outside the proof)

Print `.` for a key with no values when a later key follows, e.g. `0|0:.:1` (or `0|0:.:.:.:1` with `ap`), in both `add_diploid` and `hom_ref_fields`. This diverges from Beagle's bytes, so it would need an entry in `docs/beagle-divergences.md` and a new expected string in `tests/check_records.py:45`.
