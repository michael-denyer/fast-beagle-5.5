# Checks and the pre-merge gate

Most checks compare fast-beagle with Beagle 5.5 or with a tool whose output it must match. The unmodified Java source in `java/src/` and the release jar are the oracle. [Byte identity with Beagle 5.5](byte-identity.md) summarises what these checks prove and where the proof stops.

## Check an implementation

`tests/check-oracle.sh` takes the command of any implementation. To check the release jar:

```bash
tests/check-oracle.sh java -ea -jar data/beagle.27Feb25.75f.jar
```

To check fast-beagle, run `tests/check-oracle.sh build/beagle`.

## Fixtures

`tests/fetch-fixtures.sh` downloads Beagle's public test data and release jars, verifies checksums, and derives the fixtures that the case tables run. The fixtures include:

- the reference/target split
- a 5,068-sample reference alternating GT-only rows with rows that also carry DS and GL, so the Java traces check both parsing paths in a single block
- chrX with haploid samples
- multiallelic markers
- missing genotypes
- a genetic map on which the region spans 5 cM (5 windows with `window=1.5 overlap=0.5`)
- a target with a 50 kb gap in its markers
- exclusion lists
- bref3 references, one of them with END= on SNV and indel records
- a bref3 edge case (IDs with a 4-byte character, an invalid byte and two entries, a marker with no ALT allele, a symbolic allele)
- a 2-marker target and a 3-marker, 2-sample reference, whose middle marker `err=0` imputes with `AF=NaN`
- for `tests/check-bgen.sh`, the chrX split moved to chromosome 22 and the reference/target split moved to chromosome 38

The script records in `data/.fixtures.sha256` a hash of itself, the three case tables, the jars and every fixture. With `--ensure` it keeps the existing fixtures while every hash still matches, and regenerates them otherwise. Without `--ensure` it always regenerates the derived fixtures. The gate's `fixtures` step and the case runners pass `--ensure`. CI restores `data/` from a cache keyed on the hash of `tests/fetch-fixtures.sh`, so a job with a cache hit only checks the hashes. Before it regenerates, the script runs `java -version` and exits 1 with a `FAIL` line when `java` cannot run, as with the macOS `/usr/bin/java` placeholder. Every runner that sources `tests/cases.sh` stops with a `FAIL fixtures` line when the script fails.

## Oracle hashes

`tests/check-oracle.sh` runs an implementation on the fixtures at 1, 2 and 18 threads and compares its output with the hashes in `tests/oracle-cases.txt`. `NTHREADS` overrides the thread counts.

- `CASES="gt imp"` restricts the run. Names can be separated by spaces, tabs or newlines. An unknown case or an empty selection fails the run. Trace runs apply whitespace-separated `SKIP` exclusions before checking for an empty selection. The same holds for the sanitizer, trace and BGEN runners.
- Beagle's output depends on the thread count when a window is longer than 4 cM. Such cases record one hash per thread count, as `thread:hash` pairs.

## Case tables

Every case table row holds a name, the expected outcome, tags and Beagle's arguments. The expected outcome is a hash, or `exit=N` where the row records no hash. The tags (`nonautosome`, `multiallelic`, `nonfinite`) tell `tests/check-bgen.sh` how plink2 reads the output and whether `bgen=phased` must refuse it.

- `tests/cases.sh` reads the tables. It holds the one verdict that `tests/check-oracle.sh`, `tests/check-sanitizers.sh`, `tests/check-tsan.sh` and `tests/check-bgen.sh` apply to a run. The verdict requires the expected exit and, for a case with a hash, successful decompression and a matching digest for the requested thread count. A missing digest or a decoder error fails the case even if the emitted bytes hash correctly.
- `tests/cases.sh` also holds the one refusal rule that `tests/check-failures.sh` and `tests/check-bgen.sh` apply. The rule requires exit 1, the expected message, and no file at the paths the caller lists.
- `tests/check_cases.py` tests the verdict and the refusal rule with a fake Beagle.

## Log and console output

`tests/check-log.sh <command...>` runs an implementation on each oracle case at `nthreads=2` and compares its `<out>.log` with Beagle's recorded log in `tests/logs/<case>.log`. It masks the timings, the start and end times, the data directory, `out=` and the lines that name the program, and drops fast-beagle's `CPU time:` and `Max memory:` lines. Every other line must match. For fast-beagle, standard output must also equal the log. A run that fails on a malformed reference must print one error message and end its log with it, including at `nthreads=18` on a reference where every record is malformed, so every parse worker fails at once. `CASES` restricts the cases. The gate runs it twice. `log-jar` proves the recorded logs against the jar in the full tier, and `log-c` checks `build/beagle` in both tiers. After a change to the report, rewrite the recorded logs from the jar:

```bash
RECORD=1 tests/check-log.sh java -ea -jar data/beagle.27Feb25.75f.jar
```

Every log run must also pass its recorded exit and VCF hash checks. Recording stages the new logs and replaces `tests/logs/` only after all checks pass, so logs of removed cases go too. `tests/check_log_recording.py` verifies that failed runs and wrong VCF hashes preserve the previous recordings.

## Refused inputs

`tests/check-failures.sh` runs an implementation on arguments and inputs that Beagle refuses. Each run must exit 1 with Java's message. The cases are:

- an `out=` that names the `gt=` or `ref=` file or a directory. A refused `out=` must leave the input unchanged and write no VCF. The message must name the input by its normalized path, also when `gt=` has a doubled slash.
- `window` less than 1.1 times `overlap`
- a `window` shorter than the marker spacing, which leaves a window with no marker
- `imp-segment` below half of `imp-step`
- genetic map files that Beagle rejects:
  - genetic positions that are all equal
  - an infinite position
  - a repeated base position
  - descending positions
  - lines with too few or too many fields
  - no map for the target's chromosome
- a one-character non-ASCII GT allele
- fixed-width reference rows whose last sample has an invalid allele, an unphased or missing genotype, or a different ploidy from the first row
- a gzip target cut short in the block of 1024 lines that holds a malformed line. Both tools must report the read error, because Beagle reads a whole block before it parses any of it.
- a bref3 SNV allele code whose permutation index is negative
- a bref3 header whose sample count overflows when doubled. This case runs for the C build only, because the jar's result depends on its heap size.
- a first window that MarkerMap rejects, followed by a malformed target or reference line, duplicate marker or invalid marker order in the second window. fast-beagle reads the second window while it phases the first, and must report only the first window's error. These cases run for the C build only, because the jar reports the malformed line, at startup or depending on thread timing ([divergences](beagle-divergences.md)).

`tests/check_output_failures.py build/beagle` runs every `tests/output_failures/<name>_test.py`, so a new part needs only its file. `unittest` skips a file whose `<name>` is not a Python identifier. A failed test, or a part that does not load, fails the check without stopping the other parts. `-k` selects tests by file, class or test name, so `-k collisions` runs one part. The gate runs the check normally and under the sanitizers, with leak detection off for the expected failures. The parts are:

- `signals_test.py` checks that a run whose standard output closes early, as with `| head`, still completes its files and exits 0. It also checks that a run that passes the file size limit reports the write error and exits 1.
- `collisions_test.py` checks that log, VCF, BGEN and tabix destinations refuse collisions with input files, and with each other, before writing. It covers both BGEN modes, the tabix index, relative paths, symbolic links and hard links. It also checks that disabled outputs do not cause refusals.
- `indexes_test.py` checks that a rerun removes an old `.csi` index, both when it replaces the VCF and when it writes it in place, and leaves any other file of that name. It checks that the run completes with a warning if the `.csi` cannot be removed. It checks that a run with a position past the `.tbi` limit keeps its VCF and BGEN files, and that `tbi=true` refuses a named pipe as the VCF output.
- `reruns_test.py` checks that a `.csi` file which another program makes or changes during a rerun stays and does not stop the run. It checks which files are left by a rerun, by a run that is interrupted and by an error on another thread.
  - At a populated prefix it checks early refusal, a VCF write error under a file size limit, a failed BGEN export, a blocked sample path and successful replacement with preserved VCF permissions and group. It checks in-place rewriting when the directory is read-only and an early refusal there when the run would create an index. On macOS it checks that a directory denying only new subdirectories still accepts the index.
  - It checks that SIGTERM during a rerun removes the staged files while an inherited ignored SIGHUP stays ignored. On macOS it slows `unlink` and checks that a second SIGTERM waits for that removal to finish. There it also checks that SIGTERM while the staged index is being created leaves no private directory, that SIGTERM just before publication prints no error, and that SIGTERM or an error on another thread during publication ends the run only after the new files are in place.
  - It checks that a rerun leaves an output alone, keeps the new files and exits 1, if another process replaced it during the run. If the old outputs were deleted instead, the new ones must take their place with the same permissions.
  - At a fresh prefix it checks that SIGTERM removes partial BGEN files in both modes, and that SIGINT and SIGHUP do with `bgen=phased`. Each signal keeps the partial VCF and the log. It also checks that SIGTERM ends a run that is waiting to open a FIFO as its `.bgen`. On macOS it also sends SIGTERM just before and just after the run creates each BGEN file. It sends one after the run has completed them too, and checks that they stay whole.
  - On macOS it ends the run around the truncation of an existing BGEN file, with SIGTERM or a failed truncation, and checks that the file is removed only if its old contents are already gone. On Linux it checks the failed truncation with a sealed memory file.
- `input_files_test.py` checks how a run reads compressed input. A bgzipped `excludesamples=`, `excludemarkers=` or `map=` file must keep a last line that has no newline, and split at a lone CR, as Beagle's gzip reader does. A gzip or BGZF `gt=` read from a named pipe must give the same records as the file.
- `run_errors_test.py` checks which error a failed run reports and which outputs it leaves. It covers the order of the errors found before the run starts, a blocked output path, and a malformed record or a cut gzip stream that the run reads ahead of the window whose error it must report. It checks that nonfinite phased BGEN probabilities fail with a message and leave no BGEN files. On Linux it checks that a failed write of the log keeps the completed outputs.
- `input_values_test.py` checks unusual input. A chromosome name with Java whitespace must be refused, and so must a sample named `0` with `bgen=plink2` and a sample ID with a space in either BGEN mode. A NUL byte in the `#CHROM` line or a CHROM field must be refused. A large `ne=` must saturate the reported population size as Java does. Traced and untraced output must match across a switch from supplied to estimated phase.
- `large_inputs_test.py` phases 24,000 samples with the same heterozygous genotypes, as in an F1 cross. The run must finish, although a list of every pair of them would need a capacity past the `int` limit. ThreadSanitizer runs skip it, because it takes over a minute there.

## Compare trace seams

`java/trace.patch` holds trace hooks for the Java source. `make java-trace` applies the patch to a copy in `build/java-trace/`. When that build runs with `-Dbeagle.trace=<dir>`, it writes each trace seam to `<dir>/<seam>.txt`. To change the hooks, edit a patched copy and regenerate the patch with `diff -ruN` against `java/src`.

- `tests/run-trace.sh` runs an implementation on every case with tracing on, so two runs can be compared with `diff -r`.
- `tests/check-trace.sh <seam...>` runs the Java trace build and `build/beagle` on every case, including the input edge cases in `tests/trace-cases.txt`, and compares the named trace seams.

## Piece size check

`make check-piece-size` (`tests/check-piece-size.sh`) checks the imputation writer's split of a long cluster. The writer splits a long cluster into work items of at most `PIECE_RECORDS` reference markers (500). `PIECE_RECORDS` is a tuning value that must not change the output.

The check builds `build/beagle-piece1` with one marker per work item. It runs `build/beagle-piece1` and `build/beagle` on every oracle case with `ref=` at 2 and 18 threads. Both must write the same VCF and the same trace seam T5d. The VCF alone would miss a split cluster whose pieces do not use the whole cluster's hash, because rounding to printed precision hides the difference. T5d shows it.

## Unit checks

Every `tests/<package>/<name>_test.c` is a unit test. `make check-unit` builds and runs them all, and `make check-<package>/<name>_test` runs one. The Makefile finds the files by name, and the gate's `unit` step, `tests/check-sanitizers.sh` and `tests/check-tsan.sh` run `make check-unit`, so a new test needs only its file. The list below describes most of them. A test links against `build/libbeagle.a`, which holds the whole program except `main.c`. A test that includes a `.c` file, to reach its static functions or replace a call, uses its own copy of that file. A test that needs an argument or a sanitizer option has a line for it under `check-unit` in the Makefile.

- `make check-jcompat` compares each Java library reproduction in `src/jcompat/` against output printed by real Java (`tests/jcompat/JcompatFixtures.java`), including DecimalFormat's NaN and infinity output.
- `make check-vcf/interval_it_test` tests `src/vcf/interval_it.c` over an in-memory record source.
- `make check-vcf/markers_test` requires duplicate-marker and marker-order errors to return through `util_try` with their original messages, so the read-ahead reader can defer them.
- `make check-blbutil/line_reader_test` reads a BGZF file with 16 empty blocks between two members at 1 and 4 threads, and requires both lines. Beagle drops the second ([divergence](beagle-divergences.md#input-files)).
- `make check-vcf/vcf_it_test` reads BGZF targets with a damaged block after the last line. It checks which record `vcf_it_next` raises the failed read at, and that the failed read replaces a parse error in its own batch but not one in an earlier batch. It reads on one thread, because with more the point at which the damage is reported varies ([divergence](beagle-divergences.md#input-files)).
- `make check-vcf/block_reader_test` forces a published batch to be consumed and refilled with EOF before the parser resumes. The parser must still publish the EOF sentinel.
- `make check-vcf/gt_rec_test` parses target and reference records of every Java record class. It requires the class name and the allele of every haplotype, and requires the same alleles after sequence coding.
- `make check-vcf/sliding_window_test` cuts windows from in-memory target records through `sliding_window_open_its` and checks each window's records, overlap and splice indices, and the chromosome break, against literal values. It also checks that `sliding_window_next` keeps returning NULL after the last window, and closes a reader that has read a window ahead.
- `make check-phase/hmm_updater_test` steps one to six HMM lanes of distinct lengths through `hmm_fwd_lanes` and `hmm_bwd_lanes`, in and out of place, and requires every value and sum to equal the scalar form of `HmmUpdater.fwdUpdate` and `bwdUpdate` bit for bit. The inputs span 26 binary orders of magnitude, so a changed summation order changes the sum's bits.
- `make check-imp/state_probs_test` reads retained states after the imputation worker releases its scratch buffer. It checks empty haplotypes, empty and singleton cluster slices, threshold ties, reference haplotype order and the exact bits of both probabilities, including signed zero and NaN.
- `make check-phase/pbwt_neighbors_test` compares both ends of each forward and backward PBWT candidate interval with the one-edge scan, which stage 2 always uses. It covers all arrangements of four match lengths on up to eight haplotypes and every candidate limit on a 128-haplotype tie.
- `make check-phase/pbwt_storage_test` checks the stored sequence IDs against first-seen `BitArray.hash` values, including hash collisions, word boundaries and the switch from byte to integer IDs at 257 sequences. It compares both directions of the stage-1 sample-ordered neighbour table, and of the stage-2 neighbours when no rare carrier is shared, with an independent search that compares sequences step by step. It covers direct writes, full and partial tiles, uneven batches, more threads than steps, panels with and without reference haplotypes, the stage-2 limit of 10 candidates and the veto between IBS2 samples.
- `make check-records`: `tests/output/record_fixture.c` writes 20 items of phased, imputed, genotyped, haploid and multiallelic records through `window_writer_print_records`, then 1013 phased records through `window_writer_print_phased`, with no BGEN and in both `bgen=` modes at 1 and 4 threads. At 4 threads both runs wrap the ring of 8 record slots, so records are built into slots that earlier items used. `tests/check_records.py` requires the same VCF from all six runs and the same BGEN files at both thread counts, the expected VCF fields from every item, and every phased row in marker order with the genotypes the fixture's allele function gives. It also requires phased BGEN probabilities captured before the VCF rounds them.
- `make check-beagleutil/tracker_test` tests the composite haplotype tracker in `src/beagleutil/comp_hap_queue.c` through the interface every caller uses. Its cases fix the order in which segments with equal keys leave the heap, which must match `java.util.PriorityQueue` on offer and on poll.
- `make check-blbutil/oom_test` requests an allocation that cannot succeed inside `util_try`. The process must exit 1 with `ERROR: out of memory`, and not return to the `util_try` frame. It also checks that `util_grow` doubles a full array and keeps its elements.
- `make check-output/append_failure_test`, `make check-bgen/append_failure_test`, `make check-bref/append_failure_test` and `make check-vcf/append_failure_test` fail each string append in turn while a header or a record is written, a marker is read or an error message is built. Each failure must end the run with `ERROR: out of memory`.
- `make check-bgen/quantise_test` tests the BGEN scaling rule, exactly.
- `make check-bgen/pack_test` tests the packing of values at 1 to 16 bits.
- `make check-bgen/info_test` tests the reading of INFO entries behind the `.info` and `bgen-min-dr2`, including keys that prefix longer keys.

## Tabix index checks

`make check-output/vcf_index_test` writes synthetic VCFs with one and four BGZF threads and requires `src/main/vcf_index.c` to write the same `.tbi` bytes as htslib's `tbx_index_build3`. The synthetic VCFs cover:

- three chromosomes
- lines longer than a block
- lines and a header ending exactly on a block boundary
- a multi-base REF
- INFO END= variants
- a header-only file

The test also writes records that a `.tbi` file cannot index, and records at the position limit, and requires `vcf_index.c` and `tbx_index_build3` to refuse the same ones.

`make check-tbi` (`tests/check-tbi.sh`) runs `build/beagle` with `tbi=true` on four oracle cases at 1 and 18 threads. The VCF must keep its oracle hash and match a run without `tbi=true`. The `.tbi` must match `tbx_index_build3`'s byte for byte.

## BGEN checks

`tests/check-bgen.sh` runs `build/beagle` with `bgen=plink2` on every case in `tests/oracle-cases.txt` and `tests/bgen-cases.txt`, with and without the filters. The cases in `tests/bgen-cases.txt` have no oracle hash and run on fixtures moved to chromosomes 22 and 38.

Some cases run again at 1, 3, 12 and 16 bits and with `bgen-chr-set=38`. The `bgen-chr-set=38` runs use the `imp` fixture moved to chromosome 38, and `imp-chroms`, whose chromosome 23 is then an autosome. The script runs plink2 with the same `bits=` on the resulting VCF and compares the `.bgen` and `.sample` with `cmp`. It checks that the cases tagged `nonautosome` fail in both tools, and that `bgen=phased` refuses the cases tagged `nonfinite` and leaves no `.bgen`, `.info` or `.sample`.

It also runs every case with `bgen=phased`, and some cases with `bgen=phased` at other bit depths. `tests/check_bgen_phased.py` then checks the BGEN against the VCF for:

- the same records
- certain GT alleles where the VCF has no DS
- each haplotype's GT allele as its most probable
- dosages within one stored unit per haplotype of DS, AP1 and AP2, at any bit depth

plink2 must load the BGEN of every autosomal case.

In both modes, `tests/check_bgen_reader.py` checks that [bgen-reader](https://pypi.org/project/bgen-reader/) 4.0.9 decodes every `.bgen` to the same variants, ploidy, phased flag and probabilities as our own decoder. It runs once, over every `.bgen` that passed the other live checks, after the runs: importing bgen-reader costs more than a check. The live checks need [uv](https://docs.astral.sh/uv/) on `PATH` and fail without it. `tests/check_bgen_info.py` checks that the `.info` has one row per BGEN variant and that each row copies the variant's VCF record.

With a fresh prefix a failed export must leave no `.bgen`, `.sample` or `.info`. The rule covers runs that fail when the writer opens, when the VCF cannot be opened, and after records are written. `bgen-bits` values outside 1 to 16 or without `bgen=` must fail with a message. Every such refusal must exit 1.

### Recorded BGEN hashes

`tests/bgen-hashes.txt` records the SHA-256 prefixes of the `.bgen`, `.sample` and `.info` of every run above. Every run must match its row. `BGEN_ORACLE=recorded tests/check-bgen.sh` checks these hashes instead of running plink2, bgen-reader and the Python checks, so it needs neither plink2 nor uv. It still checks each run's exit status, its VCF oracle hash and the refusals, and the C tier of the gate runs it that way. After a change to the BGEN output, rewrite the table with the live checks:

```bash
RECORD=1 PLINK2=/path/to/plink2 tests/check-bgen.sh
```

The script writes the table only when plink2, bgen-reader and our own decoder accept every file.

### Pinned plink2 build

The live checks need `PLINK2` naming the pinned plink2 binary, and fail without it. The pinned build is PLINK v2.0.0-a.7.8 (19 Sep 2026), source tag `v2.0.0-a.7.8`, commit `d293523ae31bfd10f3e8461084ee53e398705ee5`:

- macOS arm64: `plink2_mac_arm64_20260919.zip`, SHA-256 `04be4b865ad4b79a61b61ba2eb7468b4dbf62674dc5f7c94484fe0e5471539e4`.
- Linux x86_64: `plink2_linux_x86_64_20260919.zip`, SHA-256 `7ded2a083cf6863e997099d1adf5e4b86ad6b5112d2934e2b020cfd77f9bdaeb`.

## Sanitizers

`tests/check-sanitizers.sh` builds `build/beagle`, the [unit tests](#unit-checks) and the fixture of `make check-records` with AddressSanitizer and UndefinedBehaviorSanitizer in `build/san`. It runs those tests. It then runs every oracle case at 1 and 2 threads as VCF only, with `bgen=plink2` and with `bgen=phased`. The `bgen=plink2` runs skip the cases tagged `nonautosome`, and the `bgen=phased` runs skip the cases tagged `nonfinite`. The runs go `SAN_JOBS` at a time, default the CPU count, and print in table order once every run ends. Every run must exit 0 with the oracle hash and no sanitizer report.

- On Linux, LeakSanitizer also runs, so any memory still allocated at a normal exit fails the check. LeakSanitizer does not support macOS arm64.
- The build adds `-Wno-pass-failed`. clang cannot vectorise a `#pragma omp simd` loop that holds UndefinedBehaviorSanitizer checks, and `-Werror` would stop the build on its warning. The normal build keeps the warning as an error. GCC ignores the flag.

`make check-bgen-files` checks the removal of partial BGEN files in `src/main/run_outputs.c` through subprocess exits and real files. The fixture also removes a staged sample file to force a late rename failure and checks that rollback restores the old files, including the index, and removes new members. It covers closed partial members, completed members surviving a later failure, captured reader errors, a normal exit, and another thread that tries to open two BGEN files after the removal. ASan/UBSan and ThreadSanitizer run these checks too. The output refusal checks cover both BGEN modes with read-ahead errors and a pre-existing sample file. On Linux they also verify that completed BGEN files survive a log close failure using `/dev/full`.

`tests/check-tsan.sh` builds `build/beagle` with ThreadSanitizer in `build/tsan`. It runs the [unit tests](#unit-checks), the BGEN cleanup and output refusal checks, then every oracle case at 18 threads, and runs the cases with per-thread hashes again with `trace=`. Every run must pass the oracle verdict with no ThreadSanitizer report. Only the expected fatal output refusals disable thread-leak reports, since `util_exit` deliberately exits without joining readers. Race detection remains enabled for them. The script runs on macOS only, because ThreadSanitizer cannot start under the x86_64 emulation of the gate's docker leg. On other systems it refuses to run, and `tests/gate-steps.sh` prints a `skip` line for it.

## Static analysis

`tests/check-clang-tidy.sh` runs clang-tidy over every C file under `src/` except fdlibm, with the Makefile's language and include flags, and fails on any finding. `.clang-tidy` enables the clang static analyzer and the `bugprone` checks, and lists the checks it leaves out with the reason for each. A finding the analyzer reaches only along a path the code cannot take is silenced on its line with `NOLINTNEXTLINE(<check>)` and the reason. CI uses Ubuntu 24.04's clang-tidy 18. `CLANG_TIDY` names another binary.

```bash
CLANG_TIDY=clang-tidy-18 tests/check-clang-tidy.sh
```

## Coverage

`tests/check-coverage.sh` runs `make clean`, builds with `--coverage`, runs the C tier's `core` and `bgen` groups with the oracle and piece-size cases at `nthreads=1` only, and fails when gcovr 8.9 reports line coverage of `src/` (fdlibm left out) below `FLOOR`. `FLOOR` is the coverage that the gate's `coverage` job measured, rounded down to a whole percent. When a check fails, the script prints the end of every check log, because it removes `build/` when it ends. `tests/check_coverage_logs.py` checks that on stub checks.

## Differential fuzzing

`tests/check_fuzz.py` runs differential fuzzing with [Hypothesis](https://hypothesis.readthedocs.io/).

- It generates small target VCFs. Some examples also get a reference panel, a genetic map and options (windows, iterations, states, imputation, `gp`/`ap`, and `bgen=` for the C run). It runs the release jar and `build/beagle` with the same seed. Both must fail, or both must write the same VCF. Where Java repeats without end a window that cannot advance, `build/beagle` must exit with its "does not advance" error. The runner must observe the same window bounds three times in a row. A deadline alone fails the comparison.
- Invalid-parameter examples then change one parameter of a generated input so that Beagle refuses it. Both tools must exit 1 with the same message and leave the inputs unchanged. Java may prefix the message with the exception class. The change is one of:
  - `out` naming an input or a directory
  - `window` below 1.1 times `overlap`
  - a value out of bounds or not a number
  - an unknown parameter
- The script shrinks a failure to a small input and saves it in `build/fuzz-fail` with both commands. Inputs from past failures go in `tests/fuzz-regressions/`, which runs first.
- The full tier runs a fixed set of 200 examples (about 30 s per 100 on an M5) and 2 for each invalid-parameter change. The nightly CI run fuzzes 1000 new examples on Linux. `uv run --python 3.12 --script tests/check_fuzz.py --examples 1000 --random` tries new ones.

## Model check the state machines

`tests/check-tla.sh` model-checks the TLA+ specs in `tla/` over a matrix of small constants with [everystate](https://github.com/mattzcarey/everystate), a TLC-compatible model checker. The script downloads the everystate release it pins for the platform into `data/` and checks it against its sha256. `tests/check-tla.sh BlockReader` runs one spec. A spec with a `.matrix` file, so far only OutputCleanup, takes its runs from that file, which also names the states that a run must reach because the properties depend on them, such as a signal waiting for publication to finish. With `TLA_MUTATIONS=1` it also checks that the runs catch every bug listed in the spec's `.mutations` file. These two use the matrix and mutation runners of [agent-formal-verify](https://github.com/michael-denyer/agent-formal-verify) at the commit the script pins, fetched into `data/` with git and run with Python 3.9 or later. CI runs the mutations on Linux for a pull request that changes `tla/` or `tests/check-tla.sh`, and on manual runs. The specs name the C functions they model. The first four and OutputCleanup model thread protocols, and the three that use a condition variable take each critical section as one step. They represent a condition-variable wait as a wait set that only a broadcast or a spurious wakeup leaves, so a lost wakeup fails a liveness property. The rest model single-threaded state machines. In each, `Init` chooses every input of a small size, such as the bytes of a file, each line's fate or the records of a window, and the properties compare what the machine produces with a definition written independently of the code. A one-line change to a spec that mirrors a plausible C bug fails each of their properties.

[tla/ParallelOrdered.tla](../tla/ParallelOrdered.tla) is the protocol of `parallel_ordered` (under `window_writer_print_records`, which the phased and the imputed writer print through), for several worker counts, item counts and windows. It checks that:

- at most `window` items are claimed but not consumed
- no slot is overwritten before it is consumed
- items are consumed in order
- there is no deadlock
- every run finishes with every item consumed

[tla/BlockReader.tla](../tla/BlockReader.tla) is the three-stage pipeline of `src/vcf/block_reader.c` (reader thread, parser thread, consumer), for 1 to 4 slots and 0 to 5 batches, with and without a `block_reader_close` at an arbitrary point. It checks that every slot is in exactly one of free, read, full or a thread's hands, that batches reach the consumer in file order, that `block_reader_next` and `block_reader_close` always return, and that a run without close reaches the terminal batch and reports any read failure only after consuming earlier batches. The 1-slot runs are the boundary where the broadcast after a slot is recycled matters: without it the three threads all wait on `changed` after the first batch.

[tla/SlidingWindow.tla](../tla/SlidingWindow.tla) is the read-ahead hand-over of `src/vcf/sliding_window.c`, for 1 to 4 windows, with the reader able to fail at any window. It checks that the caller receives windows in order with none skipped, duplicated, or delivered after NULL or after an error, that an error producing window k+1 is seen only after windows 1..k were taken, that `sliding_window_close` frees `ahead` at most once and leaks no window, and that `sliding_window_next` and `sliding_window_close` always return.

[tla/FatalExit.tla](../tla/FatalExit.tla) is the fatal-error lifecycle of `util_exit` and `util_oom` across the main thread, the read-ahead reader (which runs under `util_try`) and one or two parse workers. A `util_exit` under `util_try` longjmps to its frame and is raised later by the frame's consumer. A `util_exit` outside one, or a `util_oom` anywhere, calls `exit()` once and pauses every later caller. The model takes from the code that an input error is raised outside the `chrom_ids` lock and that only an allocation can fail under it. It checks that the process always terminates once a thread exits, that the reader's deferred error is raised unless another exit comes first, that the lock is released or the process ends, and that the main thread never blocks on the lock forever. `make check-blbutil/oom_test` tests the C side of the allocation rule, and the [lock check](#lock-check) tests the input-error rule for every mutex.

[tla/OutputPublish.tla](../tla/OutputPublish.tla) checks publication of staged files with and without BGEN output. It varies which files already exist, whether to write an index and where a rename fails. It checks that the index matches the visible VCF generation and that rollback restores the original set of names. It assumes exclusive use of the prefix and successful rollback operations. It leaves out an old `.csi`, which never stops publication.

[tla/OutputCleanup.tla](../tla/OutputCleanup.tla) is the publication and cleanup of staged files and of BGEN files written in place, in `src/main/run_outputs.c`. One lock covers both, across the main thread, one or two reader threads that can reach `exit()`, and the thread that waits for SIGHUP, SIGINT or SIGTERM. `Init` chooses whether the run stages its files, which outputs existed, whether there is BGEN output and whether to write an index. In every run a signal or an error on a reader thread can come at any time, main can fail at any step before publication, and any rename or restoration can fail. It does not model the run that finds another program's file at a destination and keeps its staged files. It checks that:

- an error or a signal before publication removes the private directory and leaves the old files in place;
- in place, an error or a signal before the BGEN files are complete leaves no partial one and none appears later, while complete BGEN files and a partial VCF stay;
- in place, a BGEN file that existed is never removed while it still has its old contents;
- the process never ends during publication;
- a successful run leaves the new files and neither backups nor the private directory;
- a rollback whose restorations all succeed puts back what each destination held;
- a failed restoration keeps the backup and the new file it had not installed;
- the process always ends.

[tla/VcfIt.tla](../tla/VcfIt.tla) is the batch iterator of `src/vcf/vcf_it.c`, for up to 5 data lines in batches of 1 to 3, with every line valid, excluded by the marker filter or failing to parse, and the read after any line able to fail. It checks that `vcf_it_next` returns the records and raises the errors that reading, parsing and filtering each line on demand would, in the same order. The exception is a read that fails in a block holding a line that fails to parse: Beagle 5.5's `VcfIt` reads the whole block before it parses any of it, so the read error is raised in place of the parse error. It also checks that a failed read is never lost from the batch it ends, and that every input reaches its end or its first error.

[tla/LineReader.tla](../tla/LineReader.tla) is the line splitting of `src/blbutil/line_reader.c`, which `fill` feeds one chunk at a time: an fread of a plain file, a gzip inflate, or one BGZF block. It covers every input of up to 6 bytes over `a`, CR and LF and every split of it into chunks, in both modes of `bgzip_lines`. It checks that `line_reader_next` returns the lines of an independent splitter for the mode and then false on every later call, that the source is read at most once after it has ended, and that every call returns. The `BufferedReader` splitter ends a line at LF, CR or CR LF and keeps the text after the last terminator. The `BGZipIt` splitter ends a line at LF, strips one trailing CR and drops the text after the last LF. The runs include a CR LF split across two chunks, which the `skip_lf` flag and the CR strip on the whole line must handle.

[tla/Bref3It.tla](../tla/Bref3It.tla) is a small model of the record buffer in `src/bref/bref3_it.c`, for 0 to 3 data blocks of up to 3 records each, with every filter verdict and every point where the file can be cut short. It checks that records come out in file order, that every call after the first NULL returns NULL, that nothing is read after the end-of-data block, and that a cut file exits when the reader reaches the cut. Because `fill` reads one block ahead, that exit happens before the last record the reader could have returned.

[tla/RefSeqGroup.tla](../tla/RefSeqGroup.tla) is the sequence-coding buffer of `src/vcf/ref_it.c` together with `seq_coder3_add` and `seq_coder3_flush`, for 2 to 4 records on two chromosomes that the filter may drop, 2 to 4 haplotypes and a `max_nseq` of 2 or 3. It checks that records come out in file order, each sequence-coded record in the group an independent greedy grouping gives it, and that the coder borrows exactly the coded subsequence of the ordered buffer. It checks that the coder's sequence count equals the number of distinct allele strings among its records, that an empty coder is in its initial state, which the early return in `seq_coder3_flush` relies on, and that a group never spans two chromosomes. It also checks that the add retried after a full coder never reaches the `SeqCoder3.add` assertion. A record reaches the coder only with at most `max_seq_coded_alleles` alleles, and the `min` in `ref_it_open` keeps that no larger than `max_nseq`.

[tla/WindowChain.tla](../tla/WindowChain.tla) is the chain of windows that `read_windows` builds in `src/vcf/sliding_window.c`, in target-only mode and in reference mode with `impute=false` and `impute=true`, over every sorted input of a few records on two chromosomes. Each window is one step, and the genetic map is the identity, so the model does not see rounding in `genetic_map_base_pos`. In target-only mode it checks that each window is a run of consecutive records on one chromosome, that the windows cover the input in order, that `last_window` is set on the window holding the last record and no other, and that nothing is carried across a chromosome boundary. In reference mode it checks that the in-target reference records pair with target records of the same marker, and that a window spans two chromosomes only when it starts with an overlap from the chromosome before. In every mode it checks that each overlap is a suffix of the window before it, that `check_advances` rejects exactly the windows that would repeat forever, and that the chain always ends.

[tla/VcfIndex.tla](../tla/VcfIndex.tla) is a small model of the `.tbi` bookkeeping in `src/main/vcf_index.c`, as `window_writer.c` drives it, for up to 7 record lines whose CHROM may start with `#`. It checks that the records indexed are the ones htslib's `tbx_index` would index, in file order, that the header ends where `tbx_index` ends it (after the last `#` line before the first record, with later `#` lines skipped), and that `window_writer_close` always writes the index. Its records all fit a `.tbi`.

[tla/BgenWriter.tla](../tla/BgenWriter.tla) is the BGEN output lifecycle of `src/bgen/bgen_writer.c`, from `bgen_writer_open` through `bgen_writer_put` to `bgen_writer_close`, in the order `window_writer_close` runs it, for up to 3 records in plink2 and phased mode. It includes the chromosome check `bgen_writer_check_chrom` in `src/bgen/bgen_plink2.c`, which `window_writer_begin_window` and `bgen_writer_put` call. A `util_exit` can come at any step, and [tla/OutputCleanup.tla](../tla/OutputCleanup.tla) covers the removal that follows. It checks that in plink2 mode only autosomes reach the `.bgen`, each checked before it is written, even when a window starts with an overlap record from the chromosome before. It also checks that the header's variant count equals the records written, that `run_outputs_complete_bgen` runs only after the `.bgen`, `.info` and `.sample` were all closed without error, that plink2 mode with no record written exits before completing, and that a run exiting 0 leaves all three members.

[tla/PhasingSchedule.tla](../tla/PhasingSchedule.tla) is the iteration schedule of one window: `phase_window` and `phase_stage1_variants` in `src/main/main.c`, and `lr_threshold`, `phase_data_increment_it` and `phase_data_advance_to_first_phasing_it` in `src/phase/phase_data.c`, for burn-in and iteration counts from 1 to 12. The threshold is abstracted to the branch of `lr_threshold` that computed it. Each run's swap rate is at most 1%, above it, or NaN when no sample had an unphased heterozygote. It checks that stage 1 runs at most `burnin + iterations` times, and that the runs are burn-in iterations followed by every phasing iteration once in order. It checks that burn-in ends early exactly after a rate of at most 1%, and that each run uses the infinite threshold in burn-in, 1.0 on the last iteration and the geometric fall between. It checks that EM initialises the parameters in the first run and updates them only in burn-in, that stage 2 starts only after the last increment and only for a window with markers outside stage 1, that a phased input runs no iteration, and that every window reaches the writer. After the last increment the threshold lies past the last iteration, and with `iterations=1` its exponent divides by zero. No run uses either value, and only the T3b trace prints it, as Beagle's trace does.

[tla/ClusterLifecycle.tla](../tla/ClusterLifecycle.tla) is a small model of one sample's cluster types in `src/phase/sample_phase.c`, the only file that writes them, for 3 to 6 clusters and up to three masking passes, with the HMM marking clusters phased between passes. It checks that `clust_type_cnt` always holds the count of each type, that `set_clust_type` never finds a type its caller did not expect, and that a type only changes from unphased to phased, masked to phased, or unphased to masked. It checks that a masking pass masks every unphased heterozygote but the last in each run of two or three between phased heterozygotes (for a run of three, only when it spans at most 3000 bp), and that every pass returns.

[tla/HmmPass.tla](../tla/HmmPass.tla) is the backward and forward passes of `src/phase/phase_baum2.c` over one or two consecutive samples on the same `phase_baum2`, for 3 to 5 clusters, in burn-in, in the iterations between, and on the last iteration. The environment chooses each unphased heterozygote's `num < den` outcome and each likelihood-ratio test, which always passes at the 1.0 threshold. It checks that the backward and forward cursors count the clusters of their kind, that the forward pass reads each cluster's backward values from the index the backward pass stored them under, and that the pass changes no cluster ahead of it. It checks that `n_swaps` counts the changes of `swap_haps` and that both restart with each sample, that the swap rate sums each sample's flips and unphased heterozygotes, and that each swap covers exactly the clusters from its heterozygote to the next unphased one. It also checks that nothing is marked phased in burn-in, and that the last iteration leaves no unphased or masked heterozygote.

[tla/CompHapTracker.tla](../tla/CompHapTracker.tla) is the composite-haplotype tracker of `src/beagleutil/comp_hap_queue.c` with its array heap, for up to 5 haplotypes and 4 states, with and without the staleness rule. The callers' pattern is the environment: steps that never decrease, seeding only into an empty tracker, and a clear before each target. It checks that the queue never holds more than `max_states` segments and holds exactly `segs[0, size)`, that the heap stays ordered on its stored keys, and that outside seeding the map holds a step exactly for the queued haplotypes. It checks that a stored key never runs ahead of its haplotype's last IBS step, that a retired segment always has the least true step in the queue despite the lazy repair, that observing a tracked haplotype changes no segment, and that `update_head_of_q` returns. Equal keys leave in the order of the C heap, whose sift loops match `java.util.PriorityQueue`.

## Proof records

[.code-proof/](../.code-proof/README.md) holds five Lean proof runs on `src/main/window_writer.c`. They are a historical record. No gate step reruns them, and each covers only the commit its README lists, not later versions of the file. One of them, `add_diploid-layout`, refutes code that has since been fixed.

## Stateful test of the tracker

`make check-tracker-model` runs `tests/check_tracker_model.py`, a [Hypothesis](https://hypothesis.readthedocs.io/) stateful test. Where `tla/CompHapTracker.tla` checks a model of the tracker, this test checks the C code itself. Hypothesis sends the real `comp_hap_tracker` in `src/beagleutil/comp_hap_queue.c` sequences of up to 20 observations and clears, with 6 haplotypes, `max_states=3` and `min_steps=3`. Steps never decrease and restart at 0 after a clear, as they do in the callers. A model written from the contract in `comp_hap_queue.h` predicts each observation's change:

- Observing a tracked haplotype changes no segment.
- An untracked haplotype retires a segment when the tracker is full, or when the least last-observed step of the tracked haplotypes is `min_steps` or more behind. The retired segment's haplotype must have that least step, which only the lazy repair in `update_head_of_q` makes true. It reports its start and the midpoint of the two steps as its end.
- Otherwise the haplotype gets a new segment at the next index.

After each call the haplotype in each of the tracker's slots must match the model's. Among haplotypes with equal steps, any may be retired: `tests/beagleutil/tracker_test.c` fixes the order that matches `java.util.PriorityQueue`.

The test loads `build/beagleutil/libtracker_ffi.dylib` (`.so` on Linux) through `ctypes`. `tests/beagleutil/tracker_ffi.c` wraps the tracker in functions that take and return integers, so the Python does not mirror the struct layout. A failure prints the calls shrunk to the shortest sequence that still fails, as Python, and a `@reproduce_failure` line. To replay the failure, put that line above `class Tracker` in `tests/check_tracker_model.py` and import `reproduce_failure` from `hypothesis`. The gate runs the same 200 examples every run. With `GATE_FUZZ=random`, as on the nightly and manual runs, it runs 2000 new examples (`TRACKER_MODEL_ARGS="--examples 2000 --random"`).

## Lock check

`tests/check_lock_exit.py` reads the C source in `src/` and fails when a function calls anything that can reach `util_exit` while it holds a pthread mutex. Inside `util_try` that call would longjmp past the unlock. A failure names the call, the mutex and the chain of calls that reaches `util_exit`:

```text
src/vcf/block_reader.c:133: read_batches holds &r->mutex and calls read_lines > index_chrom > chrom_ids_index > util_exit
```

- `util_oom` does not count, because it exits without unwinding.
- A callee may unlock its caller's mutex and then call `util_exit` in the same block, as `seam_file` in `src/blbutil/trace.c` does.
- The check reads text, so it is strict where it cannot tell. Functions that share a name count as one function. A call through a struct member or a parameter counts as a call that reaches `util_exit`.
- It does not see a call through a local or file-scope function-pointer variable, such as the opener that `trace_init` stores.

The script also runs its own cases, which are small C fragments that must pass or fail.

## Benchmark

`tests/bench/` holds the 1000 Genomes chr20 benchmark. `fetch-chr20.sh <dir>` downloads and derives the inputs, and `bench.sh <dir> <rounds>` times Java and C alternately. `tests/check-chr20.sh <dir>` runs C alone at 18 threads and requires the hash that the jar wrote, and the nightly CI run runs it. [perf-baseline.md](perf-baseline.md) has the method and the current result. `make_phase.py` builds the phasing inputs, and `tests/check_make_phase.py` checks the records and genotypes it keeps, with and without a position range.

## Run the pre-merge gate

`tests/gate-steps.sh` holds the gate's list of checks. It needs Java 21, htslib, jq and uv. The full tier also needs `PLINK2` naming the [pinned plink2 build](#pinned-plink2-build).

The script has two tiers. The full tier, the default, runs every check. `GATE_TIER=c` runs the C tier, which compares `build/beagle` against recorded results only. Java then only builds the bref3 fixtures. The C tier skips every check that runs Java or the jar next to the C binary (`jcompat`, `oracle-jar`, `failures-jar`, `java-build`, `oracle-source`, `java-trace`, `oracle-trace`, `log-jar`, `trace`, `fuzz` and `trace-threads`), the fixture-cache check `cases` and the TLA+ model check. It runs the [sanitizers](#sanitizers). Its `bgen` step checks the BGEN output against `tests/bgen-hashes.txt` instead of plink2 ([recorded hashes](#recorded-bgen-hashes)). It runs the saved fuzz regressions in `tests/fuzz-regressions/` as `fuzz-regressions`. It prints a `skip` line for each check it leaves out. `GATE_FUZZ=random` makes the full tier fuzz 1000 new examples instead of the fixed 200, and makes `tracker-model` run 2000 new examples instead of the fixed 200.

Each check belongs to one group, so CI can run the groups as parallel jobs. `GATE_GROUP` selects a declared group. The default, `all`, runs every check in order. `GATE_LIST_GROUPS=1` prints, in declaration order, each group other than `setup` that has a check in the tier. It runs no checks, creates no files, and prints the same list on every OS. CI builds its job matrix from that list. A check can be limited to one tier (`full` or `c`) or to macOS (`macos`) where it is declared in `tests/gate-steps.sh`.

| Group | Checks |
| --- | --- |
| `setup` | `fixtures` and `c-build`. They run in every group, because every other group needs the fixtures and the `bgen`, `trace`, `trace-threads` and C-binary checks need `build/beagle`. |
| `core` | Every check that no other group names, including `unit`, which runs the [unit tests](#unit-checks). `GATE_GROUP=core GATE_LIST=1 tests/gate-steps.sh .` prints those in the full tier, with the two `setup` checks. The C tier adds `fuzz-regressions`. |
| `bgen` | `bgen` |
| `java-jar` | `oracle-jar`, `failures-jar` and `log-jar`, which run the released jar |
| `java-source` | `java-build` and `oracle-source`, which run the Java source |
| `trace` | `java-trace`, `oracle-trace`, `trace` and `trace-threads`, which compare the trace build with the C binary |
| `cases` | `cases` |
| `sanitizers` | `sanitizers`, which builds its own binaries in `build/san` |
| `tsan` | `tsan`, which builds its own binary in `build/tsan`. It runs on macOS only and prints a `skip` line elsewhere. |

`GATE_LIST=1` prints the group and name of each check that the tier and group select, and runs none of them. `tests/check-gate-planning.sh` checks both tiers' group lists, selector validation, setup membership and ordering. On a copy of `tests/gate-steps.sh` it also checks that a C-only group is planned and accepted in the C tier only, and that a `macos` check is skipped off macOS whatever its group.

`tests/check-local.sh` is the pre-merge gate. It runs the lint hooks once, then every check in `tests/gate-steps.sh` natively and on Linux x86_64 in docker. On each platform it runs the full tier, then the C tier without plink2, as CI runs it on pull requests. It prints one pass or fail line per check. The C tier writes its logs to `build/check-c-<name>.log`.

```bash
tests/check-local.sh
```

Two GitHub Actions workflows define the same checks:

- `.github/workflows/gate.yml` runs `tests/gate-steps.sh` on GitHub-hosted `ubuntu-24.04` (x86_64) and `macos-latest` (arm64) runners. Its `check` jobs run one job for each group on Linux, `check (ubuntu-24.04, <group>)`, and on pull requests and manual runs one macOS job, `check (macos-latest, all)`, that runs its groups in turn. `cases`, `java-jar` and `java-source` run on Linux only and `tsan` on macOS only. The `cases` check tests shell logic that behaves the same on both runners but takes minutes longer on macOS. The `java-jar` and `java-source` groups run Java alone against recorded hashes that do not depend on the runner. The C tier runs no `java-jar`, `java-source`, `trace` or `cases` jobs, because every check in those groups is full-tier only. Pushes to `main` run the C tier. A pull request runs no checks when it changes only documentation: files under `docs/`, Markdown files, images and `LICENSE`. It runs the C tier when every other changed file is under `src/` (except `src/jcompat/`) or `third_party/`, and the full tier otherwise, so a change to any test script or table runs the full tier. A renamed file counts under its old and its new path. `tests/gate-tier.sh` holds that rule, and the `gate-tier` step checks it with `tests/check-gate-tier.sh`. Manual runs use the full tier with random fuzz examples. The nightly run does the same on Linux only, and skips itself when `main` has not moved since the last nightly run that passed. GitHub's macOS runners are short, and a job that waits too long for one is cancelled, which fails the gate. So pushes to `main` and nightly runs have no macOS job, and so no `tsan` group. A run cancelled that way shows the annotation "The job was not acquired by Runner of type hosted", and `gh run rerun <run> --failed` asks for a runner again. Nightly and manual runs also run the `chr20` job on `ubuntu-24.04` only: `tests/check-chr20.sh` on the inputs that `tests/bench/fetch-chr20.sh` derives. The job downloads them from the `chr20-inputs-1` release of this repository and checks their SHA-256, because downloads from EBI to GitHub runners ran at about 80 KB/s. The release notes give the data source and its citation. The `gate` job does not wait for it, so it never blocks a pull request. Its failure fails the run, so the next nightly run reruns the whole full tier.
  - The `coverage` job runs `tests/check-coverage.sh` on `ubuntu-24.04` whenever the plan runs checks ([Coverage](#coverage)).
  - The `gate` job is the one check that a pull request must pass. It passes when every `check` job and the `coverage` job passed, or when the plan ran no checks. It fails in every other case, including a failed or cancelled plan.
- `.github/workflows/lint.yml` runs every hook in `.pre-commit-config.yaml`, and `tests/check-clang-tidy.sh` with clang-tidy 18, on `ubuntu-24.04` ([Static analysis](#static-analysis)).

When the repository variable `MACOS_RUNNER` holds a JSON `runs-on` value, such as `["self-hosted","macOS","ARM64"]`, the macOS `check` job runs there instead of on `macos-latest`. It is for times when GitHub's macOS runners are short. It moves manual runs, and pull requests that the repository owner opens from a branch of this repository. Every other run stays on `macos-latest`, including pull requests from forks or from Dependabot. Before you set it:

- Register the runner for this repository only, under a dedicated standard macOS account with no SSH keys, GitHub token, cloud credentials or keychain items. Each job runs as that account and can read its files.
- Give the runner no GitHub-hosted label such as `macos-latest`, so that no job that asks for a hosted runner can reach it.
- Install htslib and the Xcode command line tools in that account first. Otherwise the gate runs `brew install htslib` there.
- Keep the Mac awake while the variable is set. One runner takes the macOS jobs one at a time, and the required `gate` check waits for it.

While the variable is set:

- Pull requests opened with the owner's account run on the runner as soon as they are pushed, before anyone reviews them. That includes pull requests that tools open with the owner's token. Manual runs on any branch run there too.
- The variable's conditions do not keep fork code off the runner, because a fork's pull request can edit the workflows to ask for a self-hosted runner. The repository setting that makes every outside contributor's run wait for approval only pauses that run. Read the changes of every fork run before you approve it or re-run it, and approve none that changes `.github/workflows`.
- `release.yml` keeps its GitHub-hosted runners. Its `macos-pkg` job signs and notarises the installer with the `apple-signing` environment's secrets, which must not reach a self-hosted machine.

When the shortage is over, unset the variable first and then remove the runner. A variable left set with no runner leaves every run it moves waiting.

## Run the lint hooks

`.pre-commit-config.yaml` runs actionlint, zizmor, shellcheck, ruff, typos, markdownlint, the standard file checks, `release/check-version.sh`, which fails when `CITATION.cff` and the conda recipe name different versions ([release.md](release.md)), and `tests/check-doc-targets.sh`, which fails when a Markdown file names a `make check-` target that does not exist. It skips `third_party/`, `java/src/` and `src/jcompat/fdlibm/`, which stay as upstream wrote them. Install [prek](https://github.com/j178/prek) (`brew install prek`), then:

```bash
prek install              # run the hooks on every commit
prek run --all-files      # run them on the whole tree
```
