# Architecture and source layout

fast-beagle is a file-by-file C port of Beagle 5.5 (27Feb25). Its output matches Beagle's byte for byte on every oracle case (`tests/check-oracle.sh build/beagle`). [CONTEXT.md](../CONTEXT.md) defines the domain terms.

## Each window runs through four stages

```mermaid
graph LR
    IN["gt=, ref=, map="] --> READ["vcf/, bref/<br/>read records, cut windows"]
    READ --> PHASE["phase/<br/>phase the window"]
    PHASE -->|"reference markers<br/>the target lacks"| IMP["imp/<br/>impute"]
    PHASE -->|"nothing to impute"| WRITE["main/window_writer.c"]
    IMP --> WRITE
    WRITE --> VCF["out.vcf.gz"]
    WRITE --> BGEN["bgen/<br/>out.bgen, .sample, .info"]

    classDef input fill:#1565C0,stroke:#0D47A1,stroke-width:3px,color:#FFFFFF,font-weight:bold
    classDef read fill:#00838F,stroke:#004D40,stroke-width:3px,color:#FFFFFF,font-weight:bold
    classDef phase fill:#6A1B9A,stroke:#38006B,stroke-width:3px,color:#FFFFFF,font-weight:bold
    classDef impute fill:#E65100,stroke:#8C2F00,stroke-width:3px,color:#FFFFFF,font-weight:bold
    classDef write fill:#C62828,stroke:#7F0000,stroke-width:3px,color:#FFFFFF,font-weight:bold
    classDef output fill:#2E7D32,stroke:#1B5E20,stroke-width:3px,color:#FFFFFF,font-weight:bold
    class IN input
    class READ read
    class PHASE phase
    class IMP impute
    class WRITE write
    class VCF,BGEN output
    linkStyle default stroke:#9E9E9E,stroke-width:2px
```

`src/main/main.c` reads the parameters (`src/main/par.c`) and runs each window through these stages in turn. `src/blbutil/`, `src/beagleutil/` and `src/jcompat/` hold the utilities that every stage uses.

The port reads both input files and splits them into overlapping windows along the genetic map. Each window builds the fixed inputs and takes a seed. When the target already supplies phased calls, the writer and imputation code read them with the previous overlap spliced in. Tracing still builds the initial phase for the comparison with Java. Other windows use the initial PBWT phase, stage-1 iterations and, if needed, stage 2. It then imputes the reference markers the target lacks. It writes Beagle's VCF with DS, DR2, AF and optional AP1/AP2 and GP fields.

## Threaded loops

The port threads the loops that dominate run time:

- reference record parsing per block
- the initial PBWT phase per window and per block of samples
- step coding per step
- stage-1 phasing and parameter estimation per sample
- stage 2 per sample
- the IBS neighbour searches per batch of steps
- imputation per haplotype
- the imputed writer, which builds records on worker threads and prints them in order

`nthreads=` sets both the thread count and the partitions that Beagle's output depends on, so the output matches Beagle run with the same thread count. [tla/ParallelOrdered.tla](../tla/ParallelOrdered.tla) models the protocol of `parallel_ordered`, under the output record pipeline that both the phased and the imputed writer print through. [tla/BlockReader.tla](../tla/BlockReader.tla) and [tla/SlidingWindow.tla](../tla/SlidingWindow.tla) model the reference-reading pipeline and the read-ahead hand-over. [tla/FatalExit.tla](../tla/FatalExit.tla) models the fatal-error lifecycle of `util_exit` across threads, and [tla/OutputCleanup.tla](../tla/OutputCleanup.tla) the publication and removal of output files when a run can end at any point. The single-threaded models cover [publication of replacement files](../tla/OutputPublish.tla), the line, VCF and bref3 readers, the sequence-coding buffer, the window chain, the phasing schedule and HMM passes, the cluster types, the composite-haplotype tracker, the tabix index and the BGEN writer ([model check](testing.md#model-check-the-state-machines)).

A failed allocation calls `util_oom`, which ends the process even inside `util_try`. An input error inside `util_try` unwinds to its frame instead, so the code raises input errors outside its locks ([lock check](testing.md#lock-check)).

Each phasing iteration copies the target haplotypes and borrows the fixed reference rows. PBWT searches release their sequence codes once they have found the neighbours. State construction continues to read the same haplotypes. For imputation, each target haplotype owns one block of retained states. Adjacent offsets delimit each cluster's read-only slice.

The imputation writer splits a long cluster into work items of at most `PIECE_RECORDS` reference markers (500). The shared writer reserves at most two slots per active worker, capped at the number of items. Each slot fits the widest item in this run. `PIECE_RECORDS` is a tuning value that must not change the output ([piece size check](testing.md#piece-size-check)).

## Source layout

- `src/`: the C port. Its directories mirror the Java packages (`blbutil`, `beagleutil`, `vcf`, `main`, …), and each file names the Java file it was ported from.
- `src/jcompat/`: C reproductions of the Java library behaviour Beagle depends on. `make check-jcompat` compares each against output printed by real Java (`tests/jcompat/JcompatFixtures.java`).
- `src/vcf/interval_it.c`: the `chrom=` interval that both the target and the reference records pass through. It skips records before the interval, and the first record after the interval ends the stream. It reads the source at most one record past the interval. With no interval, every record passes through.
- `src/vcf/line_batch.c`: the batch of 1024 lines that the target reader (`vcf_it.c`) and the reference reader (`block_reader.c`) read and parse in parallel. It stores read and parse errors without raising them, because the two readers report a failed read by different rules ([divergences](beagle-divergences.md)).
- `src/beagleutil/comp_hap_queue.c`: the composite haplotype tracker.
- `src/bgen/`: the BGEN writer for `bgen=plink2` and `bgen=phased` ([BGEN output](usage.md#bgen-output)). `bgen_writer.c` holds what both modes share: the file header, the record framing, the compression, and the `.info` and `.sample` files. `bgen_plink2.c` reproduces PLINK2's import and export of the VCF, and `bgen_phased.c` encodes haplotype probabilities. `bgen_internal.h` is private to these files and their unit tests.
- `src/main/vcf_index.c`: the tabix index writer for `tbi=true`.
- `src/main/run_outputs.c`: the output destinations, their collision checks against the inputs, and the removal of staged files and partial BGEN output when a run ends early. Writers borrow its paths and keep their format encoding and close operations. `run_outputs_stage` runs before the readers start, because any thread's fatal error can run the removal. One lock covers creating a BGEN file or emptying an earlier one, recording it for removal and the removal itself, and the removal is final, so a later open cannot recreate a removed file. Completed BGEN files survive a later failure. A caught read-ahead error does not exit, so outputs stay writable until the consumer raises it.
- `third_party/libdeflate/`: the files of libdeflate 1.25 (MIT, `COPYING`) that zlib compression needs. They come from plink2's source tree at tag v2.0.0-a.7.8. plink2 compresses BGEN with this library at level 6. zlib's own deflate gives different bytes.
- `java/src/`: the unmodified Beagle 5.5 Java source, used as the oracle.
- `java/trace.patch`: trace hooks for the Java source ([trace seams](testing.md#compare-trace-seams)).
- `tests/`: the checks ([checks and the pre-merge gate](testing.md)).
- `tla/`: the TLA+ models of the thread protocols.

## Tabix index in the same pass

`src/main/vcf_index.c` records each line's chromosome, interval and uncompressed end as the VCF is written. It then reads the BGZF block headers of the closed file to place those ends, so it works with the multithreaded writer.
