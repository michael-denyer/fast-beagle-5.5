# add_diploid layout after the ALT `.` fix, n ≥ 1: ledger

Source: `src/main/window_writer.c` on branch `prove-vcf-writer`, working tree on `3b89226` with the fix, sha256 `68245688b9d0a5f1e995f4149529cf87347b3e5a511ad8ff3321333d3247e454` (the same bytes as `src/main/window_writer.c` at commit `726ec2f56a907a60304c9cda7b928968b77e18fb`).

## Approximations

| source | encoding | class | evidence |
|---|---|---|---|
| `add_diploid` called from `window_writer_rec_probs` | inlined into the harness `main`; no recursion, no other caller | exact | `window_writer.c:378-383`, the only call site |
| `n = rb->n_alleles`, `ap`, `gp` | global inputs `n`, `ap`, `gp`; `pre`: `n ≥ 1`, `ap, gp ∈ {0, 1}` | exact | `marker_n_alleles` ≥ 1; `ww->ap`, `ww->gp` are C `bool` |
| shortcut test `a1[0] == 1.0f && a2[0] == 1.0f && n < 5` | `cert != 0 && n < 5`, `cert` unconstrained | over | `cert` lets both branches run for every `n < 5`; the source takes a subset of them |
| `scale`, `max_index`, the dose sums (`sum_al_probs*`), `fold_probs`, `bgen_rec_set_*` | omitted | exact for the observation | none of them writes `rb->fields` (`window_writer.c:54-70`, `87-137`) |
| float values printed (`kputw(allele)`, `kputs(ds(x))`) | one `emitVal` per value, value itself not modeled | exact for the observation | each call prints exactly one value with no `:` `,` `\|` inside: `kputw` prints an integer; `ds()` returns one of `ds_vals[0..200]` (`window_writer.c:40-45`), each `jnum_format_hash2` of j/100 (`window_writer.c:32`), which is `snprintf("%.2f")` of a finite value with trailing `0`s and `.` stripped (`src/jcompat/jnum.c:44-58`, read) |
| `put_missing_allele_fields(s, ap)` (`window_writer.c:80-82`) | `missing`: `:` then one `emitVal` at DS's slot, and when `ap` the same at AP1's and AP2's slots | exact for the observation | `kputs(ap ? ":.:.:." : ":.")`; called at `:125` (general path, `gp && n == 1`, after the AP block) and `:241` (`hom_ref_fields`, inside `if (gp)` for `n_al == 1`, before GP's `:`) |
| `kputs(hom_ref[n].s)` | `homRef`: the strings `hom_ref_fields` builds, as a loop over the same pieces | exact for `n ≤ 4` | `hom_ref_fields` (`window_writer.c:223-252`). Native check: 28 `cert=1` cases agree, including n = 1..4 where the shortcut fires |
| `put_sep(s, first)` | `sep`: `col + 1` on `:`, nothing on `,` | exact for the observation | `window_writer.c:73-75` |
| allocation failure (`util_oom`) | not modeled | under | the process exits; no text is written |
| ghost locals `col`, `bad`, `c*` | instrumentation only | — | not in the source; they record which FORMAT key each printed entry belongs to, judged by the loop or block that prints it |

## Spec

| conjunct | source |
|---|---|
| `pre`: `1 ≤ n` | every marker, ALT `.` included (`src/vcf/marker.c:115`) |
| `pre`: `ap, gp ∈ {0, 1}` | C `bool` |
| `post`: `bad = 0` | VCF 4.2 §1.4.2 (PDF read with `pdftotext`): subfields correspond to the FORMAT keys in order; FORMAT is `GT:DS[:AP1:AP2][:GP]` (`window_writer_rec_begin`) |
| `post`: `cGT = 1`, `cDS = n − 1 + miss`, `cAP1 = cAP2 = ap·(n − 1 + miss)` | `##FORMAT` lines: GT `Number=1`, DS/AP1/AP2 `Number=A`; `miss` = 1 when n = 1 and GP follows, the one `.` entry: VCF 4.2 §1.4.2 "If any of the fields is missing, it is replaced with the missing value" and "Trailing fields can be dropped" |
| `post`: `2·cGP = gp·n(n + 1)` | `##FORMAT=<ID=GP,Number=G>`, n(n + 1)/2 genotypes for a diploid sample |

## Native-run check

`difftest/run.sh`: run 1's driver and 56 cases (n = 1..7 × `ap` × `gp` × `cert`) against the fixed source through the public API, ASan/UBSan; `observe.py` now accepts a subfield that is exactly `.` when its key has 0 values. Result: 56 agreed, 0 disagreed, 0 failed to run; all 56 `ok=1` on both sides (run 1, on the unfixed source, had 4 rejected on both sides).

## Frozen

Frozen after compile 1 (encoding and spec, `## Proof` header in place, clean) and the native-run check, before any proof was written:

frozen: 1fa6c5f28b51739209408123f6d4d74e2e831e8e0a8c721c55097b09d2074f35
