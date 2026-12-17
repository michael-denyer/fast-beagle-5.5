# add_haploid layout: ledger

## Approximations

| source | encoding | class | evidence |
|---|---|---|---|
| `add_haploid` called from `window_writer_rec_probs` | inlined into the harness `main`; no recursion, no other caller | exact | `window_writer.c:369-374`, the only call site |
| `n = rb->n_alleles`, `ap`, `gp` | global inputs `n`, `ap`, `gp`; `pre`: `n ≥ 1`, `ap, gp ∈ {0, 1}` | exact | `marker_n_alleles` ≥ 1; `ww->ap`, `ww->gp` are C `bool`; `add_haploid` never reads `gp` (`window_writer.c:131-158`), it only shapes the FORMAT column (`window_writer_rec_begin`) |
| `scale`, `max_index`, the dose sums (`sum_al_probs*`), `fold_probs`, `bgen_rec_set_probs` | omitted | exact for the observation | none of them writes `rb->fields`; they read and write only `a1`, `rb->sum_al_probs*`, `rb->digest`, `rb->bgen` (`window_writer.c:54-70`, `131-158`) |
| float values printed (`kputw(allele1)`, `kputs(ds(x))`) | one `emitVal` per value, value itself not modeled | exact for the observation | each call prints exactly one value with no `:` `,` inside: `kputw` prints an integer; `ds()` returns one of `ds_vals[0..200]`, clamped (`window_writer.c:40-45`), each `jnum_format_hash2` of j/100 (`window_writer.c:32`), which is `snprintf("%.2f")` of a finite value with trailing `0`s and `.` stripped (`src/jcompat/jnum.c:44-58`, read): digits and at most one `.` |
| `put_sep(s, first)` | `sep`: `col + 1` on `:`, nothing on `,` | exact for the observation | `window_writer.c:73-75` |
| `kputs`/`kputc` allocation failure (`util_oom`, process exit) | not modeled | under | out of scope: the process exits; no text is written |
| ghost locals `col`, `bad`, `c*` | instrumentation only | — | not in the source; they record which FORMAT key each printed value belongs to, judged by the loop that prints it (DS loop, AP loop) |

## Spec

| conjunct | source |
|---|---|
| `pre`: `1 ≤ n` | every marker, ALT `.` included (`src/vcf/marker.c:115`) |
| `pre`: `ap, gp ∈ {0, 1}` | C `bool` |
| `post`: `bad = 0` | VCF 4.2: subfields are positional, so each value belongs in the subfield of its FORMAT key; FORMAT is `GT:DS[:AP1:AP2][:GP]` (`window_writer_rec_begin`) |
| `post`: `cGT = 1`, `cDS = n − 1`, `cAP1 = ap·(n − 1)` | `##FORMAT` lines: GT `Number=1`, DS/AP1 `Number=A` |
| `post`: `cAP2 = 0`, `cGP = 0` | VCF 4.2 §1.4.2 "Genotype fields" (PDF read with `pdftotext`): "Trailing fields can be dropped"; upstream `ImputedRecBuilder.java:194-213` prints neither; AP2 is the second haplotype's dose probabilities, which a haploid sample lacks; matches `tests/check_records.py` (`0:0.25:0.25`, `1:1,0:1,0`, `0`) |

## Native-run check

`difftest/run.sh`: `driver.c` runs one haploid sample through the public `window_writer_open` / `window_writer_rec_begin` / `window_writer_rec_probs` API, built from the project's own objects with the driver at `-O0 -g` with ASan/UBSan; `observe.py` (copied unchanged from `add_diploid-layout`) judges each native line by the VCF reading, independently of `spec`; the Lean side runs `prog` in the reference interpreter and judges it by `spec.post`. Inputs: n = 1..7 × `ap` × `gp`, 28 cases. Result: 28 agreed, 0 disagreed, 0 failed to run; all 28 are `ok=1` on both sides.

## Frozen

Frozen after compile 1 (encoding and spec only, clean) and the native-run check, before any proof was written:

frozen: 6b83c2d14754092e2541464714e3c393ee9acc8843abdac2881585498f21103d

Re-frozen when the `## Proof` section was added (compile 2). The first freeze had no section after `Specification`, so `frozen_region` hashed the whole file, the closing `end Breeze.FastBeagle.AddHaploidLayout` line included; with a `## Proof` header the region ends at that header, without the `end` line. Nothing above it changed: the new region with `end Breeze.FastBeagle.AddHaploidLayout` appended after one blank line hashes to `6b83c2d1…f21103d` again (checked with `hashlib.sha256`), so `prog` and `spec` are byte-identical to the first freeze. Every proof compile ran against this region:

frozen: 27c2436080a8b57a2d77cf8dedc672ec0652374b9eaef7ec7c8106016d6a2c29
