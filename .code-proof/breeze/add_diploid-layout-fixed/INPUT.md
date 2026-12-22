# Input

- Source: `src/main/window_writer.c` of fast-beagle 5.5 on branch `prove-vcf-writer`: `origin/main` at `3b892268ebccbf2e8f2a060cdde15383c0a79119` plus the uncommitted ALT `.` fix (`put_missing_allele_fields`), sha256 `68245688b9d0a5f1e995f4149529cf87347b3e5a511ad8ff3321333d3247e454`. Commit `726ec2f56a907a60304c9cda7b928968b77e18fb` holds the same bytes; `git show 726ec2f56a907a60304c9cda7b928968b77e18fb:src/main/window_writer.c` prints them.
- Entry: `add_diploid` (static), reached through the public `window_writer_rec_probs` for a diploid sample of a dosage record (`OUT_GENOTYPED` or `OUT_IMPUTED`). Callees: `scale`, `max_index`, `ds`, `put_sep`, `put_missing_allele_fields`, `fold_probs` (trace only), `bgen_rec_set_*` (BGEN output only), and the strings `ww->hom_ref[n]` built once by `hom_ref_fields` in `window_writer_open`.
- Question: for every marker (n ≥ 1), does one diploid sample's text in the VCF sample column line up with the record's FORMAT column? On the unfixed source, `../add_diploid-layout` refutes this at n = 1 and `../add_diploid-layout-multiallelic` proves it for n ≥ 2.

## Informal spec

- `window_writer_rec_begin`: every dosage record's FORMAT column is `GT:DS`, then `:AP1:AP2` when `ap=true`, then `:GP` when `gp=true`.
- `window_writer_open` writes `##FORMAT=<ID=GT,Number=1,...>`, `##FORMAT=<ID=DS,Number=A,...>`, `##FORMAT=<ID=AP1,Number=A,...>`, `##FORMAT=<ID=AP2,Number=A,...>`, `##FORMAT=<ID=GP,Number=G,...>`.
- VCF 4.2 §1.4.2 (read from the specification PDF): the sample subfields follow the FORMAT keys in order; "If any of the fields is missing, it is replaced with the missing value"; "Trailing fields can be dropped (with the exception of the GT field...)". `Number=A` is one value per ALT allele (n − 1 for n alleles); `Number=G` is one value per genotype, n(n + 1)/2 for a diploid sample.
- The fix's comment (`window_writer.c:77-79`): a marker with no ALT allele has no DS, AP1 or AP2 values, and they print as missing before GP.

Reading adopted: every entry the sample prints lands in the subfield of the FORMAT key it belongs to. Each key gets its `Number=` count of values (GT 1, DS n − 1, AP1 and AP2 n − 1 each when `ap`, GP n(n + 1)/2 when `gp`). A key with 0 values is either dropped as a trailing subfield or, when GP follows it, holds the single entry `.`.

## Tests

- `tests/check_records.py:45` (driver `tests/output/record_fixture.c`, `ap=true`, `gp=true`): the single-allele record `mono` (ALT `.`, n = 1) is asserted to print `0|0:.:.:.:1` for both diploid samples. Before the fix it printed `0|0:1`, and the test fails on that output.
- `tests/check_records.py` also covers the `imputed` (n = 2) and `five` (n = 5) records; their expected strings are recomputed in Python.

## Domain

- `n = marker_n_alleles(mk) ≥ 1`; `n = 1` when ALT is `.` (`src/vcf/marker.c:115`).
- `ap`, `gp`: C `bool`, so 0 or 1.
- `a1`, `a2`: `n` finite non-negative floats (Java's `addSampleData` contract). Whether the shortcut fires depends only on them.
