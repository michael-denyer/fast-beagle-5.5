# Input

- Source: `src/main/window_writer.c` of fast-beagle 5.5, commit `3b892268ebccbf2e8f2a060cdde15383c0a79119` (`origin/main`, 2026-12-16), sha256 `d0ceea0e53904e4e5052776be56d028f32e98f203d8b19931784ab2c3dd4f12b`. `git show 3b892268ebccbf2e8f2a060cdde15383c0a79119:src/main/window_writer.c` prints it.
- Entry: the phased-record path for one marker: `window_writer_open`'s `n_haps` loop (`window_writer.c:260-261`), `window_writer_rec_begin(..., OUT_PHASED)` (`:321-345`), `phased_build`'s sample loop (`:487-492`) calling the public `window_writer_rec_gt` (`:356-367`), and the consistency check at the top of `encode` (`:379-380`).
- Question: does each sample print its GT with exactly its ploidy (`a1|a2` when diploid, `a1` when haploid), one field per sample, and does the record pass `encode`'s `n_samples`/`hap_cnt` check?

## Informal spec

- `window_writer_rec_begin`, `OUT_PHASED`: FORMAT is `GT` only; `n_samples = hap_cnt = 0`.
- `encode`: "checks the sample count"; `r->n_samples != samples->n || r->hap_cnt != n_haps` exits with `java.lang.IllegalStateException: inconsistent data`.
- `phased_build`: for sample `s`, `a1` is haplotype `2s`, and `a2` is haplotype `2s+1` only when `is_diploid[s]`, else the placeholder 0.
- `window_writer_rec_gt` chooses whether to print `|a2` by `is_diploid[r->n_samples]`, not by the caller's `s`. Upstream Beagle 5.5 has the caller choose instead: `VcfRecBuilder.addSampleData(a1, a2)` prints `\ta1|a2`, `addSampleData(a1)` prints `\ta1` (`java/src/vcf/VcfRecBuilder.java:87-113`), called by `isDiploid(s)` (`java/src/vcf/VcfWriter.java:192-205`). So the C port is right only if `n_samples` equals `s` at every call.
- VCF 4.2 §1.4.2, GT bullet (read in the spec PDF with `pdftotext`): allele values "separated by either of / or |", with the separators' meanings listed below it (`|` phased); "For haploid calls ... only one allele value should be given".

Reading adopted: `encode`'s check passes; one sample field per sample; a sample prints `|a2` exactly when the caller passed a real `a2`, which is exactly when it is diploid.

## Tests

- `tests/check_records.py`: `phased[6:] == [".", ".", "GT", "0|1", "1", "0|1"]` for samples diploid, haploid, diploid (`tests/output/record_fixture.c:68`), and `PHASED_MARKERS = 1013` phased rows asserted as `["GT", "a0|a1", "a2", "a4|a5"]` at 1 and 4 threads (`check_records.py:57-63`). Run on the worktree at `3b89226`: `PASS 1013 phased rows in marker order at 1 and 4 threads`, exit 0.

## Domain

- `ns = samples->n ≥ 0`; `is_diploid[s]` a C `bool`.
- The allele values (`phased_allele`) are not modeled: their range is the phasing code's responsibility.
