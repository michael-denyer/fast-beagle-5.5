# Proof records

This folder is a historical record. It holds five Lean proof runs from December 2026 on the sample text that `src/main/window_writer.c` prints. No gate step reruns them. Each run covers the file at the commit in the table and no later version, so do not read a theorem here as a statement about the current code.

| Run | Result | Commit covered |
| --- | --- | --- |
| [add_diploid-layout](breeze/add_diploid-layout/REPORT.md) | Refutation: with `gp=true` at a marker with ALT `.`, a diploid sample's GP value lands in the DS subfield. `726ec2f` has since fixed that code. | `3b892268ebccbf2e8f2a060cdde15383c0a79119` |
| [add_diploid-layout-multiallelic](breeze/add_diploid-layout-multiallelic/REPORT.md) | Theorem: a diploid sample's text matches the FORMAT column at markers with an ALT allele. | `3b892268ebccbf2e8f2a060cdde15383c0a79119` |
| [add_diploid-layout-fixed](breeze/add_diploid-layout-fixed/REPORT.md) | Theorem: after the fix, a diploid sample's text matches the FORMAT column at every marker. | `726ec2f56a907a60304c9cda7b928968b77e18fb` |
| [add_haploid-layout](breeze/add_haploid-layout/REPORT.md) | Theorem: a haploid sample's text matches the FORMAT column at every marker. | `3b892268ebccbf2e8f2a060cdde15383c0a79119` |
| [rec_gt-layout](breeze/rec_gt-layout/REPORT.md) | Theorem: a phased record prints one GT per sample, with that sample's ploidy. | `3b892268ebccbf2e8f2a060cdde15383c0a79119` |

Each theorem is about a Lean model of the C code, not the C code itself. `REPORT.md` lists what the model leaves out, and `LEDGER.md` maps it to the source.

## Source versions

Each `INPUT.md` records the SHA-256 of the source and the `git show` command that prints it. Line numbers in a run refer to that version. `add_diploid-layout/REPORT.md` mentions a copy of `window_writer.c` in the run folder; the commits replace those copies.

`add_diploid-layout-fixed` ran before its fix was committed. Its Lean files therefore name the base commit, `3b89226`. Commit `726ec2f` has the same bytes as the source it used.

## Scripts

After the runs, the scripts were edited to change where they find the proof tool and write scratch files.

- `difftest/run.sh` and `repro_original.sh` build the checkout they are in, not the commit in the table.
- The four `difftest/driver.c` files and `add_diploid-layout/replay.c` need the `window_writer` struct, which `window_writer.h` no longer publishes. They compile at the commits in the table and up to `3c1cea1`.
- `difftest/run.sh` overwrites the recorded results. It needs `CODE_PROOF_BREEZE` to name a checkout of the proof tool, and this repository does not record which version was used.
- `repro_original.sh` exits 42, its code for the violation, on the fixed code too. Its last check counts every sample that prints more than one subfield, including the correct `0|0:.:.:.:1`.
