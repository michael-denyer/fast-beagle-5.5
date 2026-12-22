# Input

- Source: `src/main/window_writer.c` of fast-beagle 5.5, commit `3b892268ebccbf2e8f2a060cdde15383c0a79119` (`origin/main`, 2026-12-16), sha256 `d0ceea0e53904e4e5052776be56d028f32e98f203d8b19931784ab2c3dd4f12b`. `git show 3b892268ebccbf2e8f2a060cdde15383c0a79119:src/main/window_writer.c` prints it.
- Entry: `add_haploid` (static, `window_writer.c:131-158`), reached through the public `window_writer_rec_probs` for a haploid sample (`!samples->is_diploid[i]`) of a dosage record (`OUT_GENOTYPED` or `OUT_IMPUTED`). Callees: `scale`, `max_index`, `ds`, `put_sep`, `fold_probs` (trace only), `bgen_rec_set_probs` (BGEN output only).
- Question: for every marker (n ≥ 1, ALT `.` included), does one haploid sample's text in the VCF sample column line up with the record's FORMAT column?

## Informal spec

The spec comes from the header and FORMAT lines the same file writes, and from VCF 4.2:

- `window_writer_rec_begin`: every dosage record's FORMAT column is `GT:DS`, then `:AP1:AP2` when `ap=true`, then `:GP` when `gp=true`. It is one column for the whole record, shared by haploid and diploid samples.
- `window_writer_open` writes `##FORMAT=<ID=GT,Number=1,...>`, `##FORMAT=<ID=DS,Number=A,...>`, `##FORMAT=<ID=AP1,Number=A,...>`, `##FORMAT=<ID=AP2,Number=A,...>`, `##FORMAT=<ID=GP,Number=G,...>`.
- VCF 4.2 §1.4.2 "Genotype fields" (read in `https://samtools.github.io/hts-specs/VCFv4.2.pdf` with `pdftotext`): the sample's colon-separated data corresponds to the types in FORMAT, in order; a missing field "is replaced with the missing value"; "Trailing fields can be dropped (with the exception of the GT field ...)". `Number=A` is one value per ALT allele (n − 1).
- AP1 and AP2 are the ALT dose probabilities of the first and second haplotype (`##FORMAT` descriptions). A haploid sample has one haplotype, so AP2 has nothing to print. Upstream Beagle 5.5's haploid path, `addSampleData(float[] a1)` (`java/src/imp/ImputedRecBuilder.java:194-213`, called from `ImputedVcfWriter.java:138`), prints GT, the DS loop and the AP loop when `ap`, and no AP2 or GP: the same shape as `add_haploid`.

Reading adopted: every value the sample prints lands in the subfield of the FORMAT key it belongs to; GT gets 1 value, DS n − 1, AP1 n − 1 when `ap`; AP2 and GP are dropped as trailing subfields (0 values each).

## Tests

- `tests/check_records.py` (driver `tests/output/record_fixture.c`, sample 2 haploid, `ap=true`, `gp=true`, FORMAT `GT:DS:AP1:AP2:GP`) pins the haploid sample at three allele counts: `imputed[10]` (n = 2) `0:0.25:0.25`, `observed[10]` (n = 3) `1:1,0:1,0`, `mono[10]` (n = 1, ALT `.`) `0`. Each is GT, DS, AP1 with AP2 and GP dropped, matching the reading above.

## Domain

- `n = marker_n_alleles(mk) ≥ 1`; `n = 1` when ALT is `.` (`src/vcf/marker.c:115`).
- `ap`, `gp`: C `bool`, so 0 or 1.
- `a1`: `n` finite non-negative floats. `add_haploid` has no value-dependent branch that prints text.

## Open

- Whether a haploid sample should print `.` placeholders for AP2 and GP instead of dropping them. VCF allows dropping trailing subfields, so the reading above accepts it.
