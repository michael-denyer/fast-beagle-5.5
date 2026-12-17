# add_diploid after the ALT `.` fix: breeze lane, no bug found in the encoding, under assumptions

For every marker (n ≥ 1, including ALT `.`), every `ap`/`gp` setting, and both the certain-hom-ref shortcut and the general path, one diploid sample's text lines up with the record's FORMAT column. Each entry sits in its key's subfield, and each key gets its `Number=` count of values. At n = 1 with `gp=true`, the empty DS, AP1 and AP2 keys each hold exactly one entry, and GP sits in its own subfield. This is the claim `../add_diploid-layout` refuted on the unfixed source. The theorem counts that entry but does not see its text, because values are abstracted. The entry is `.`: `put_missing_allele_fields` prints only `:.` (`window_writer.c:80-82`, read), and the 8 native n = 1 cases and the end-to-end run below show it.

## What was checked

- **Property**: `bad = 0` (no entry printed outside its FORMAT key's subfield in `GT:DS[:AP1:AP2][:GP]`), `cGT = 1`, `cDS = n − 1 + miss`, `cAP1 = cAP2 = ap·(n − 1 + miss)`, `2·cGP = gp·n(n + 1)`, where `miss` is 1 when n = 1 and `gp`, else 0: the `.` that VCF 4.2 §1.4.2 requires for a missing field that is not trailing. Sources: `window_writer_rec_begin` (FORMAT), the `##FORMAT` lines in `window_writer_open` (`Number=`), VCF 4.2 §1.4.2 (`INPUT.md`).
- **Inputs**: n ≥ 1 (unbounded above), `ap`, `gp` ∈ {0, 1}, the shortcut test free (`cert`), so both paths are covered for every n < 5 and the general path for every n.
- **Not checked**: termination; the printed values (probability scaling, `ds()` rounding and formatting, `max_index` ties); `add_haploid` (`../add_haploid-layout`); INFO (`DR2`, `AF`); BGEN; BGZF and index writing; the threaded output pipeline; allocation failure (the process exits).
- **Native-run check**: `difftest/run.sh`, 56 inputs (n = 1..7 × `ap` × `gp` × `cert`) through the public API of the fixed source with ASan/UBSan: 56 agreed, 0 disagreed, 0 failed to run; all 56 satisfy the layout check on both sides. At n = 1 the native output is `0|0:.:1` (`ap=false`) and `0|0:.:.:.:1` (`ap=true`) when `gp=true`, and `0|0` when `gp=false`.
- **End-to-end run** (`/tmp/breeze-scratch/e2e/`, not kept in the repo): `data/ref.vcf.gz` with marker `22:20004100` rewritten to ALT `.` and all `0|0`, target `data/target.thin.vcf.gz`, `ap=true gp=true nthreads=1`.
  - The Beagle 5.5 jar and fast-beagle `origin/main` (`3b89226`) give identical VCF bodies.
  - The fixed build differs from them on 1 of 1357 lines: that marker's sample fields, `0|0:1` becomes `0|0:.:.:.:1`.
  - The fixed build's `bgen=plink2` `.bgen` and `.sample` are byte-identical to `plink2 v2.0.0-a.7.8 --vcf <out>.vcf.gz dosage=DS --export bgen-1.2 bits=8` on its own VCF.
  - On `origin/main` they are not: plink2 reads the misplaced GP `1` as DS, and the files differ at byte 3604.
- **Approximations**: `over` for the shortcut's float test (a free input); values abstracted to one entry each; `scale`, `max_index`, dose sums, trace and BGEN omitted because none writes the sample text; `under` for allocation failure. Details in `LEDGER.md`.

## Evidence

`Verify.lean`, theorem `add_diploid_ok : Holds spec prog`, a WP proof split on n = 1 and n ≥ 2.

- n ≥ 2: `general2_wp` and `homRef2_wp`, built from `../add_diploid-layout-multiallelic`'s loop lemmas (`dsLoop_wp`, `apWhen_wp`, `homApWhen_wp`, `gpInner_wp`, `homGpInner_wp`). The new `missing` blocks are skipped.
- n = 1: `general1_wp` and `homRef1_wp`. Every DS and AP loop is skipped (`skipA_wp`, `apWhen1_wp`, `homApWhen1_wp`). `missing_wp` covers the `.` entries.
- Both cases end in `genTail_wp` and `homGpWhenF_wp`, whose GP loops (`gpOuterG_wp`, `homGpOuterG_wp`) are generalized over the DS and AP counts.

Results:

- `breeze_check.py`: `PASS add_diploid_ok (wp proof)`, which includes the audit gate: no axiom beyond `propext`, `Classical.choice` and `Quot.sound`.
- Freeze hash `1fa6c5f2…2074f35`, taken with the `## Proof` header in place and unchanged through every proof compile.
- Lean compiles: 4 of 25 (spec only, clean; difftest runner, clean; proof, 4 errors; proof, clean), plus one `breeze_check.py` run.
- `preflight.sh --lane breeze --semantics wp`: `PREFLIGHT OK`.

## Trust

| what | basis |
|---|---|
| the encoding | agent-written; correspondence, restrictions and spec mapping in `LEDGER.md`; native check agreed on 56/56 inputs |
| the theorem | kernel-checked; says nothing about termination or about the omitted value computations |
| the spec's `.` rule | VCF 4.2 §1.4.2, read from the specification PDF |
| the entry's text is `.` | not in the theorem; source reading of `window_writer.c:80-82`, 8 native n = 1 cases, one end-to-end run |
| runs 3 and 4 (`add_haploid`, `rec_gt`) | pinned to the pre-fix sha; the fix's 3 hunks (`:77-83`, `:125`, `:241`) touch neither function |
