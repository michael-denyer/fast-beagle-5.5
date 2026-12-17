# add_diploid layout: ledger

## Approximations

| source | encoding | class | evidence |
|---|---|---|---|
| `add_diploid` called from `window_writer_rec_probs` | inlined into the harness `main`; no recursion, no other caller | exact | `window_writer.c:369-374`, the only call site |
| `n = rb->n_alleles`, `ap`, `gp` | global inputs `n`, `ap`, `gp`; `pre`: `n ≥ 1`, `ap, gp ∈ {0, 1}` | exact | `marker_n_alleles` ≥ 1; `ww->ap`, `ww->gp` are C `bool` |
| shortcut test `a1[0] == 1.0f && a2[0] == 1.0f && n < 5` | `cert != 0 && n < 5`, `cert` unconstrained | over | `cert` lets both branches run for every `n < 5`; the source takes a subset of them |
| `scale`, `max_index`, the dose sums (`sum_al_probs*`), `fold_probs`, `bgen_rec_set_*` | omitted | exact for the observation | none of them writes `rb->fields`; they read and write only `a1`, `a2`, `rb->sum_al_probs*`, `rb->digest`, `rb->bgen` (`window_writer.c:54-70`, `80-136`). The observation is the sample text's subfield structure, which none of them touches |
| float values printed (`kputw(allele)`, `kputs(ds(x))`) | one `emitVal` per value, value itself not modeled | exact for the observation | each call prints exactly one value with no `:` `,` `\|` inside: `kputw` prints an integer; `ds()` returns one of `ds_vals[0..200]`, clamped since `0188c7b`/`623c89f` (`window_writer.c:40-45`), each `jnum_format_hash2` of j/100 (`window_writer.c:32`), which is `snprintf("%.2f")` of a finite value with trailing `0`s and `.` stripped (`src/jcompat/jnum.c:44-58`, read): digits and at most one `.` |
| `kputs(hom_ref[n].s)` | `homRef`: the strings `hom_ref_fields` builds, as a loop over the same pieces | exact for `n ≤ 4` | `hom_ref_fields` (`window_writer.c:210-238`): `fields[2] = "\t0\|0:0"`, `fields[j] = fields[j-1] + ",0"` for j = 3, 4, i.e. `:0` then `,0` up to n − 1 DS values; the AP and GP blocks are its own loops. Native check: 28 `cert=1` cases agree, including n = 1..4 where the shortcut fires |
| `put_sep(s, first)` | `sep`: `col + 1` on `:`, nothing on `,` | exact for the observation | `window_writer.c:73-75` |
| `kputs`/`kputc` allocation failure (`util_oom`, process exit) | not modeled | under | out of scope: the process exits; no text is written |
| ghost locals `col`, `bad`, `c*` | instrumentation only | — | not in the source; they record which FORMAT key each printed value belongs to, judged by the loop that prints it (`DS` loop, `AP` loops, `rep` 0/1 in `hom_ref_fields`, `GP` loops) |

## Spec

| conjunct | source |
|---|---|
| `pre`: `1 ≤ n` | a marker has REF plus 0 or more ALT alleles; ALT `.` gives `n = 1` (`marker.c:115`) |
| `pre`: `ap, gp ∈ {0, 1}` | C `bool` |
| `post`: `bad = 0` | VCF 4.2: subfields are positional, so each value belongs in the subfield of its FORMAT key; FORMAT is `GT:DS[:AP1:AP2][:GP]` (`window_writer_rec_begin`) |
| `post`: `cGT = 1`, `cDS = n − 1`, `cAP1 = cAP2 = ap·(n − 1)` | `##FORMAT` lines: GT `Number=1`, DS/AP1/AP2 `Number=A` |
| `post`: `2·cGP = gp·n(n + 1)` | `##FORMAT=<ID=GP,Number=G>`, n(n + 1)/2 genotypes for a diploid sample |

Left open by the spec and not constrained: the text of a zero-value key (n = 1).

## Native-run check

`difftest/run.sh`: 56 inputs (n = 1..7, `ap`, `gp`, `cert` each 0/1), native side through the public `window_writer_rec_begin` + `window_writer_rec_probs`, compared on the colon count, the value count and the spec verdict. 56 agreed, 0 disagreed, 0 failed to run. Both sides reject exactly the four `n = 1, gp = 1` inputs.

## Decisions (autonomous mode)

- Lane breeze, sequential semantics (`wp`), autonomous: chosen by the user.
- Entry `add_diploid`, not `add_haploid`: the diploid path is the one with the shortcut and GP. `add_haploid` is not checked.
- Values abstracted to "one value": the question is layout; the table lookups are clamped in the source, so the values cannot fault.
- The ghost `col` was exported to a global after the first two compiles, before freezing, so the native check can compare it.

## Frozen

Frozen after the native-run check. The refutation in `## Refutation` was first compiled (compile 2) before this freeze; the frozen region has not changed since except for exporting `col` (compile 3, the native check), so the refutation was not fitted to a moved spec.

frozen: b975a61757e988326ca35ee27cf9cd0b59e8d29f2bdb18a93b2db1de3f6314e3

`breeze_check.py` rejected `open LHL LHL.Interp` above the `namespace` line (form rule). Moved it below; `prog` and `spec` unchanged:

frozen: 20a17fb2f407d8034b54ddd500c6bf60d21f519de9488e36c064256d5036005a

The audit rejected the frozen region because the helper `result` (a `match` on the interpreter's result) registered `Lean.sparseCasesOnExt`. Moved `result` and its run checks below the frozen region, into `## Refutation`; `prog`, `spec` and the `post` checks unchanged:

frozen: d0ee770169708e4de2fdd522795b690416a7b4a6fafee3dff1ea601bc13ebc8b
