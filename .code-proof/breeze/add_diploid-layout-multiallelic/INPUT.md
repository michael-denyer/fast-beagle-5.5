# Input

- Source: `src/main/window_writer.c` of fast-beagle 5.5, commit `3b892268ebccbf2e8f2a060cdde15383c0a79119` (`origin/main`, 2026-12-16), sha256 `d0ceea0e53904e4e5052776be56d028f32e98f203d8b19931784ab2c3dd4f12b`. `git show 3b892268ebccbf2e8f2a060cdde15383c0a79119:src/main/window_writer.c` prints it.
- Entry: `add_diploid` (static), reached through the public `window_writer_rec_probs` for a diploid sample of a dosage record (`OUT_GENOTYPED` or `OUT_IMPUTED`). Callees: `scale`, `max_index`, `ds`, `put_sep`, `fold_probs` (trace only), `bgen_rec_set_*` (BGEN output only), and the strings `ww->hom_ref[n]` built once by `hom_ref_fields` in `window_writer_open`.
- Question: for markers with at least one ALT allele (n ≥ 2), does one diploid sample's text in the VCF sample column line up with the record's FORMAT column? The run `add_diploid-layout` refutes the same question at n = 1.

## Informal spec

There is no single comment that states it. The spec is assembled from the header and FORMAT lines the same file writes, and from the VCF 4.2 meaning of `Number=`:

- `window_writer_rec_begin`: every dosage record's FORMAT column is `GT:DS`, then `:AP1:AP2` when `ap=true`, then `:GP` when `gp=true`.
- `window_writer_open` writes `##FORMAT=<ID=GT,Number=1,...>`, `##FORMAT=<ID=DS,Number=A,...>`, `##FORMAT=<ID=AP1,Number=A,...>`, `##FORMAT=<ID=AP2,Number=A,...>`, `##FORMAT=<ID=GP,Number=G,...>`.
- VCF 4.2: a sample's `:`-separated subfields are positional, the k-th holding the values of the k-th FORMAT key; `Number=A` is one value per ALT allele (n − 1 for n alleles); `Number=G` is one value per genotype, n(n + 1)/2 for a diploid sample.
- `add_diploid`'s comment: "returns what its fields printed, with a1 and a2 scaled to sum to 1 unless they were certain". The shortcut for certain hom-ref samples (`a1[0] == 1.0f && a2[0] == 1.0f && n < 5`) prints `hom_ref[n]` and must say the same thing as the general path.

Reading adopted: every value the sample prints lands in the subfield of the FORMAT key it belongs to, and each key gets its `Number=` count of values (GT 1, DS n − 1, AP1 and AP2 n − 1 each when `ap`, GP n(n + 1)/2 when `gp`).

## Tests

- `tests/check_records.py:45` (driver `tests/output/record_fixture.c`, `ap=true`, `gp=true`): the single-allele record `mono` (ALT `.`, n = 1) is asserted to print `0|0:1` for both diploid samples.
- `tests/check_records.py` also covers the `imputed` (n = 2) and `five` (n = 5) records; their expected strings are recomputed in Python.

## Domain

- `n = marker_n_alleles(mk) ≥ 1`; `n = 1` when ALT is `.` (`src/vcf/marker.c:115`).
- `ap`, `gp`: C `bool`, so 0 or 1.
- `a1`, `a2`: `n` finite non-negative floats (Java's `addSampleData` contract). Whether the shortcut fires depends only on them.

## Left open by the spec

- What a key with zero values (DS, AP1, AP2 when n = 1) should print. VCF has no empty-list form; `.` (missing) is the usual choice. The reading above only requires that no other key's values move into that subfield.
- Trailing subfields may be dropped in VCF; this sample path never drops one, so the question does not arise here.
