# rec_gt layout: ledger

## Approximations

| source | encoding | class | evidence |
|---|---|---|---|
| `samples->n`, `samples->is_diploid` | global `ns`, global array `dip` of length `ns`; `pre`: `ns ≥ 0`, each `dip` entry 0 or 1 | exact | `samples.h`; `is_diploid` is `bool *`; the same array is read by `window_writer_open`, `phased_build` and `rec_gt` |
| `ww->n_haps` loop (`window_writer.c:260-261`) | first `WHILE` into local `nh` | exact | `+= is_diploid[j] ? 2 : 1` |
| `rec_begin(OUT_PHASED)` (`:321-345`) | `nSamp ::= 0`, `hc ::= 0`; FORMAT `GT` not modeled | exact for the observation | `r->n_samples = r->hap_cnt = 0`; `kputs("GT", &r->fields)`; the INFO span copy and BGEN setup write no sample text |
| `phased_build` loop for one marker (`:487-492`) | second `WHILE` over `s`; `real2 ::= 1` when `dip[s] ≠ 0` | exact | `a2` is read from haplotype `h1 \| 1` only when `is_diploid[s]`, else stays 0 |
| `window_writer_rec_gt` (`:356-367`) | `recGt`, inlined | exact for the observation | tab and `a1` always (`nTab + 1`); `hap_cnt += is_diploid[n_samples] ? 2 : 1`; `\|` and `a2` when `is_diploid[n_samples]` (`used2 ::= 1`); `++n_samples`. Both reads of `is_diploid[n_samples]` are modeled as array reads, so an out-of-range `n_samples` would fault |
| allele values `a1`, `a2` (`kputw`) | not modeled | exact for the observation | `kputw` prints one integer with no tab or `\|` |
| `bgen_rec_set_gt` | omitted | exact for the observation | writes only `r->bgen` |
| `encode` check (`:379-380`) | `WHEN (nSamp ≠ ns ∨ hc ≠ nh) FAIL` | exact | `util_exit` ends the process |
| allocation failure (`util_oom`) | not modeled | under | the process exits |
| ghost locals `nTab`, `real2`, `used2`, `bad` | instrumentation only | — | not in the source |

## Spec

| conjunct | source |
|---|---|
| `pre`: `0 ≤ ns`, `dip` entries in {0, 1} | `samples->n`, C `bool` |
| no fault | `encode`'s check must pass for the record to be written |
| `post`: `bad = 0` | VCF 4.2 §1.4.2 GT bullet (PDF read with `pdftotext`): `\|` separates phased alleles, haploid calls give one allele; `phased_build` passes a real `a2` only for diploid samples |
| `post`: `nTab = ns`, `nSamp = ns` | one sample field per sample; `encode`'s `n_samples` check |
| `post`: `hc = nh` | `encode`'s `hap_cnt == n_haps` check |

## Native-run check

`difftest/run.sh`: `driver.c` opens a writer for each ploidy pattern, begins an `OUT_PHASED` record and calls the public `window_writer_rec_gt` once per sample as `phased_build` does (a1 = 1, a2 = 0), built from the project's objects with the driver at `-O0 -g` with ASan/UBSan; `observe.py` judges the printed fields, `hap_cnt`, `n_haps` and `n_samples` independently of `spec`. Inputs: every ploidy pattern for ns = 0..4 (31) and four patterns at ns = 6. Result: 35 agreed, 0 disagreed, 0 failed to run; all 35 `ok=1` on both sides. The driver calls `window_writer_rec_gt` itself, with `a2 = 0`, because `phased_build` and `encode` are `static`: the native check covers `recGt`, the `n_haps` loop and `rec_begin`, while the encoding of `phased_build`'s `a2` choice and of `encode`'s check rests on the source lines cited above. The real pipeline through both is exercised by `tests/check_records.py` (1013 phased rows, samples diploid, haploid, diploid, 1 and 4 threads): PASS on this worktree. Compiles: the runner (2, the first failed on `List` vs `Array` arrays).

## Frozen

Frozen after compile 3 (encoding and spec, with the `## Proof` header already in place, clean) and the native-run check, before any proof was written:

frozen: 37af9e4efef355195577a2967596bcd55cd742149ec755589ce4aa00439d5dc2
