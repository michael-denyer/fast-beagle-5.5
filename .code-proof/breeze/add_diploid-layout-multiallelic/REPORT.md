# add_diploid — breeze lane: no bug found in the encoding, under assumptions

For every marker with at least one ALT allele (n ≥ 2), every `ap`/`gp` setting, and both the certain-hom-ref shortcut and the general path, one diploid sample's text lines up with the record's FORMAT column: each value sits in its key's subfield, and the keys get exactly their `Number=` counts.

## What was checked

- **Property**: `bad = 0` (no value printed outside its FORMAT key's subfield in `GT:DS[:AP1:AP2][:GP]`), `cGT = 1`, `cDS = n − 1`, `cAP1 = cAP2 = ap·(n − 1)`, `2·cGP = gp·n(n + 1)`. Sources: `window_writer_rec_begin` (FORMAT), the `##FORMAT` lines in `window_writer_open` (`Number=`), VCF 4.2 positional subfields (`INPUT.md`).
- **Inputs**: n ≥ 2 (unbounded above), `ap`, `gp` ∈ {0, 1}, the shortcut test free (`cert`), so both paths are covered for every n < 5 and the general path for every n.
- **Not checked**: termination; n = 1 (refuted in `../add_diploid-layout`); the printed values (probability scaling, `ds()` rounding and formatting, `max_index` ties); `add_haploid`; INFO (`DR2`, `AF`); BGEN; BGZF and index writing; the threaded output pipeline; allocation failure (the process exits).
- **Native-run check**: shared with `../add_diploid-layout` (the Encoding sections are byte-identical, checked with `diff`): 56 inputs through the public API with ASan/UBSan, 56 agreed, 0 disagreed, 0 failed to run; all 48 inputs with n ≥ 2 satisfy the spec natively.
- **Approximations**: `over` for the shortcut's float test (a free input); values abstracted to one token each; `scale`, `max_index`, dose sums, trace and BGEN omitted because none writes the sample text; `under` for allocation failure. Details in `LEDGER.md`.

## Evidence

`Verify.lean`, theorem `add_diploid_ok : Holds spec prog`, a WP proof: one lemma per loop or block (`dsLoop_wp`, `ap1Loop_wp`, `ap2Loop_wp`, `gpInner_wp`/`gpOuter_wp` for the general path, `homApInner_wp`/`homApOuter_wp`/`homGpInner_wp`/`homGpOuter_wp` for `hom_ref`), chained with `WpD.seq_ok`. `breeze_check.py`: `PASS add_diploid_ok (wp proof)`. Axioms: `propext`, `Classical.choice`, `Quot.sound`. Freeze hash `22dab9a9…735791`, unchanged from before the first proof compile. Lean compiles of `Verify.lean`: at most 7 of 25. Outside that budget: axiom-print builds and repeat `breeze_check.py` runs; the exact scratch count was not recorded. `preflight.sh --lane breeze --semantics wp`: `PREFLIGHT OK`.

## Trust

| what | basis |
|---|---|
| the encoding | agent-written; correspondence, restrictions and spec mapping in `LEDGER.md`; same text as the run whose native check agreed on 56/56 inputs |
| the theorem | kernel-checked; says nothing about termination or about the omitted value computations |
