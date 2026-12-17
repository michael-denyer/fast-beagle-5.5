# window_writer_rec_gt — breeze lane: no bug found in the encoding, under assumptions

For every sample count and every mix of haploid and diploid samples, one phased record built by `phased_build` through `window_writer_rec_gt` prints one GT field per sample, `a1|a2` exactly for the diploid samples and a bare `a1` for the haploid ones, and passes `encode`'s `n_samples`/`hap_cnt` check, so the "inconsistent data" exit never fires.

## What was checked

- **Property**: no fault (the `encode` check `n_samples != samples->n || hap_cnt != n_haps` is modeled as `FAIL`, and no `is_diploid` read is out of range); `bad = 0` (sample `s` prints `|a2` exactly when `phased_build` passed a real `a2`, i.e. when `is_diploid[s]`); `nTab = ns`; `nSamp = ns`; `hc = nh`. Sources: `rec_begin`'s `OUT_PHASED` branch, `encode`, `phased_build`, VCF 4.2 §1.4.2 phased GT (`INPUT.md`). The point the C port adds over upstream: `rec_gt` picks the ploidy by `is_diploid[r->n_samples]` while the caller picks `a2` by its own `s` (upstream Beagle has the caller pick, `VcfRecBuilder.java:87-113`); the proof shows the two indexes stay equal.
- **Inputs**: `ns ≥ 0` (unbounded), every `is_diploid` array of length `ns` over {0, 1}.
- **Not checked**: termination; allele values (`phased_allele`, their range); the INFO and fixed columns; BGEN (`bgen_rec_set_gt`); the threaded `window_writer_print_records` pipeline and the 50-record tasks; more than one marker per task (each record restarts at `rec_begin`, which the model includes); allocation failure (the process exits).
- **Native-run check**: `difftest/run.sh`, through the public `window_writer_open` / `rec_begin` / `rec_gt` API with ASan/UBSan, on every ploidy pattern for ns = 0..4 and four at ns = 6: 35 agreed, 0 disagreed, 0 failed to run; all 35 satisfy the spec on both sides. The native side is judged by `observe.py` (fields text, `hap_cnt`, `n_haps`, `n_samples`), independently of `spec`. The driver calls `rec_gt` itself because `phased_build` and `encode` are `static`, so the native check does not run `phased_build`'s `a2` choice or `encode`'s check; those two rest on the source. `tests/check_records.py`, which does run the real pipeline (1013 phased rows, samples diploid, haploid, diploid, 1 and 4 threads), passes on this worktree.
- **Approximations**: allele values not modeled; BGEN omitted; `under` for allocation failure. Details in `LEDGER.md`.

## Evidence

`Verify.lean`, theorem `rec_gt_ok : Holds spec prog`, a WP proof over `main`: `wp_while` on the `n_haps` loop (invariant `nh = hp dip j`) and on the sample loop (invariant `nSamp = nTab = s`, `hc = hp dip s`, `bad = 0`), with `hp l k` the haplotype count of the first `k` samples and `hp_step` its one-step unfolding. `breeze_check.py`: `PASS rec_gt_ok (wp proof)`. Axioms: `propext`, `Classical.choice`, `Quot.sound`. Freeze hash `37af9e4e…39d5dc2`, taken with the `## Proof` header already in place and unchanged through every proof compile. Lean compiles: 5 of 25 (runner, failed on `List` vs `Array`; runner, clean; spec only, clean; proof, `omega` on `Int.toNat` and an unfolded `recGt`; proof, clean), plus one axiom-print build of a scratch copy and one `breeze_check.py` run.

## Trust

| what | basis |
|---|---|
| the encoding | agent-written; correspondence, restrictions and spec mapping in `LEDGER.md`; native check agreed on 35/35 inputs |
| the theorem | kernel-checked; says nothing about termination or about the allele values |
