# Parameters and output files

fast-beagle takes Beagle 5.5's `key=value` arguments and writes Beagle's output. This page lists what differs from Beagle and the parameters that fast-beagle adds. For every other parameter, see the [Beagle 5.5 documentation](https://faculty.washington.edu/browning/beagle/beagle.html). [How fast-beagle differs from Beagle 5.5](beagle-divergences.md) lists every other difference.

## Run a phasing or imputation job

```bash
build/beagle gt=target.vcf.gz ref=ref.vcf.gz map=plink.map out=result
```

The run writes `result.vcf.gz`. Without `ref=` it phases the target only. The VCF has Beagle's DS, DR2, AF and optional AP1/AP2 and GP fields.

## Thread count

`nthreads=` sets both the thread count and the partitions that Beagle's output depends on. The output therefore matches Beagle run with the same thread count. Beagle's output depends on the thread count when a window is longer than 4 cM.

## Reference panels in bref3 format

`ref=` also reads bref3 files (`.bref3`). fast-beagle writes the output that Beagle writes from the same bref3 file. In Beagle and in fast-beagle alike, that output can differ from the output with a VCF reference of the same panel. It differs in two ways:

- First, bref3 stores the sequence coding computed over every sample and marker in the file. Beagle codes a VCF reference after `excludesamples=` and `excludemarkers=` remove records and samples. With either parameter the coding groups differ. Imputation clusters break at group boundaries, so imputed values change (cases `imp-bref3-excl` and `imp-bref3-excls`).
- Second, bref3 keeps INFO/END only for markers that are not SNVs, so imputed SNV records lose `END=` (case `imp-bref3-end`).

## BGEN output

fast-beagle has two BGEN modes. `bgen=plink2` writes the file plink2 would write from the VCF. `bgen=phased` writes each haplotype's probabilities before the VCF rounds them. Both modes write `<out>.bgen` and `<out>.sample` next to the VCF, and also [`<out>.info`](#the-info-file).

Both modes refuse a sample ID that contains a space or an ASCII control character, because spaces separate the columns of `<out>.sample` and plink2 reads control characters as spaces. Rename the sample in the VCF, because an `excludesamples=` file cannot hold such an ID. A run without `bgen=` accepts such an ID, as Beagle does.

### Parameters

| Parameter | Values | Needs | Effect |
|---|---|---|---|
| `bgen=` | `plink2` or `phased` | | Writes the BGEN files. |
| `bgen-bits=N` | 1 to 16, default 8 | `bgen=` | Sets the bits per stored probability, in both BGEN modes. |
| `bgen-min-dr2=x` | a number | `bgen=plink2` | Adds `--extract-if-info "DR2 >= x"`. |
| `bgen-min-maf=x` | a number | `bgen=plink2` | Adds `--maf x`. |
| `bgen-chr-set=N` | 1 to 95 | `bgen=plink2` | Adds `--chr-set N`, for genomes with N autosomes. |

A `bgen-bits` value outside 1 to 16, or `bgen-bits` without `bgen=`, fails with a message.

### `bgen=plink2`

`bgen=plink2` writes `<out>.bgen` and `<out>.sample`. These files are byte-identical to the output of `plink2 --vcf <out>.vcf.gz dosage=DS --export bgen-1.2 bits=N`.

The writer starts from the values the VCF prints (rounded DS, printed DR2, GT phase). It ports plink2's import, filter and export rules, its number parser and its `.sample` number format. As a result, `bgen-min-dr2=0.3` drops a printed `DR2=0.30`, as plink2 does. The VCF is unchanged. Three cases differ from a plain VCF run:

- The BGEN leaves out multiallelic records, as `--import-max-alleles 2` does. plink2 without that flag aborts on them. The run reports how many records it skipped.
- `bgen=plink2` supports only autosomes, 1-22 or 1-N with `bgen-chr-set=N`. plink2 needs sex information for chrX (chromosome `23` by default, `N+1` with `bgen-chr-set=N`), chrY and MT. It needs `--allow-extra-chr` for other contigs. `bgen=plink2` exits at the first such window.
- If the filters remove every variant, the run exits with an error and writes no `.bgen`, as plink2 does.

PLINK 2 reserves sample ID `0`. A `bgen=plink2` run refuses that ID among the samples selected for export.

plink2 compresses BGEN with libdeflate at level 6, and zlib's own deflate gives different bytes. fast-beagle therefore compresses with the libdeflate 1.25 files in `third_party/libdeflate/`.

### `bgen=phased`

`bgen=phased` writes `<out>.bgen` and `<out>.sample` with each haplotype's allele probabilities before the VCF rounds them. The file is BGEN v1.2 layout 2, phased, with `bgen-bits` bits per probability, and zlib-compressed. It holds every record the VCF has, including multiallelic records and every chromosome, under the VCF's chromosome name and ID. Alleles are in VCF order with REF first, so plink2 reads the file with `--bgen <out>.bgen ref-first`. Haploid samples have ploidy 1. Genotyped markers and phasing-only runs store the GT alleles as certain. At a reference-only site (`ALT=.`), the BGEN allele labels are REF and `.`, with probability one on REF for each haplotype.

The writer scales each haplotype's probabilities to 2^N - 1 (255 at the default 8 bits). It rounds every value down, then adds one to the values with the largest remainders. On ties, lower alleles come first. The BGEN v1.2 specification suggests this method. The filters apply to `bgen=plink2` only.

### The info file

Both `bgen=` modes also write `<out>.info`, the fields BGEN has no place for. The file is tab-separated, with the header `CHROM POS ID REF ALT DR2 AF IMP`. It has one row per variant in the `.bgen`, in the same order.

- The first five columns are the VCF record's.
- `DR2` and `AF` are the values the VCF prints, or `.` where it has none (phasing-only runs).
- `IMP` is 1 for imputed markers and 0 otherwise.
- `CHROM` is the VCF's name even where `bgen=plink2` renames the chromosome in the `.bgen`.

### Failed runs

For a fresh prefix, a failed run can leave a partial VCF. If a `bgen=` run fails, or receives SIGHUP, SIGINT or SIGTERM, before the BGEN files are complete, it removes the `.bgen`, `.info` and `.sample` it has created. A signal that arrives just before they are complete can instead leave all three complete. `bgen=phased` refuses nonfinite allele probabilities, which can arise with `err=0`, because BGEN cannot represent them. VCF-only output retains Beagle's `NaN` values.

When replacing ordinary data files, fast-beagle writes the new files to a private directory beside the output prefix. Allow space for both generations. An error before publication leaves the old files in place. Once all data writers close, fast-beagle sets aside the old index, replaces the data files and installs the new index last. If an old file has been moved or deleted during the run, the new one takes its place, with the old one's permission bits and group. If another program has put a different file there, the run leaves that file alone, exits 1 and prints the private directory, which keeps the new files. A `.csi` file that another program makes or changes during the run is left alone too, but does not stop the run. If a rename fails it attempts to restore the old files. A failed restoration reports the backup path and keeps the new files it had not installed beside it. The log records the latest attempt, and a later log error leaves the published files in place. Files for disabled BGEN output stay untouched. A replaced data file keeps its permission bits and group, but not access control lists or extended attributes.

On such a rerun, SIGHUP, SIGINT or SIGTERM before publication removes the private directory and leaves the old files in place. If one of these signals arrives during publication, or another thread reports an error such as running out of memory, publication finishes before the run ends. After such a signal the run can still exit with status 0, because its output is complete. A signal the run inherited as ignored, as under `nohup`, stays ignored. SIGKILL or power loss leaves the private directory `<out>.tmp.XXXXXX` or, at a fresh prefix, partial BGEN files behind, and can interrupt publication. An interrupted publication leaves the new files it had not installed and the old files it had set aside in that directory. Use a separate prefix for each concurrent run, because readers can see intermediate names during publication.

Some data still goes directly to the destination: data written through symbolic links, hard links or devices, data replacing a file owned by another user or in a group you cannot assign, and every output when the prefix's directory does not let you create entries. If such a directory also refuses new files, a run that must create a file, such as the tabix index or an output that does not exist yet, stops before it rewrites any data file. If a `bgen=` run fails or receives SIGHUP, SIGINT or SIGTERM before the BGEN files are complete, it removes each `.bgen`, `.info` or `.sample` it has started to write directly at the destination, even a link, a named pipe or an earlier run's file. One that still has its earlier contents stays, and so does a partial one in a directory that does not let you remove files. Use a fresh prefix when you need to keep an earlier result under those conditions. As at a fresh prefix, a signal that arrives just before the BGEN files are complete can leave all of them complete.

Before writing, fast-beagle refuses any log, VCF, BGEN, sidecar or tabix destination that names an input file, including aliases through symbolic or hard links. It also refuses two outputs that resolve to the same regular file, even if a symlink initially has a missing target. Each file opened by `trace=` is checked against the inputs and the enabled output destinations before truncation.

## Log file and console output

fast-beagle prints Beagle's progress report to standard output and writes the same text to `<out>.log`. The report has Beagle's lines: the start time, the command line with `nthreads=` added when you did not set it, the sample counts, the markers in each window, the estimated `ne` and `err`, the time of each phasing iteration and imputation step, and the totals. `tests/check-log.sh` checks that these lines match Beagle's. If standard output closes early, as with `| head`, the run continues and the log is still complete.

The report differs from Beagle's in these lines:

| Line | fast-beagle |
|---|---|
| Banner | `fast-beagle: a C port of beagle.27Feb25.75f.jar (version 5.5)` and the copyright line |
| `Command line:` | The program path as you ran it, in place of `java -Xmx<heap>m -jar beagle.27Feb25.75f.jar` |
| `Total time:` | Includes closing the output files |
| `CPU time:` | User plus system CPU time. Beagle does not print it. |
| `Max memory:` | The max resident memory in MB. Beagle does not print it. |
| Last line | `fast-beagle finished` |

An error message goes to standard error without Java's exception class or stack trace. When the run fails after it has created `<out>.log`, fast-beagle also writes the message at the end of the log, so the log shows why the run stopped.

## Tabix index

`tbi=true` (default `false`) also writes `<out>.vcf.gz.tbi`, byte-identical to the index `tabix -p vcf <out>.vcf.gz` builds, without a second pass over the VCF. Replacing the VCF removes an existing `.tbi` or `.csi` index at that prefix, including on a run with `tbi=false`. `tabix` reads a `.csi` before a `.tbi`. If a `.csi` is still there at the end, because the run could not remove it or another program made it during the run, the run exits 0 with a warning to delete it. [Architecture](architecture.md#tabix-index-in-the-same-pass) describes how `src/main/vcf_index.c` builds the index.

A `.tbi` index cannot hold a record that ends past position 536,870,912 (2^29), which some plant and amphibian chromosomes reach. Nor can it hold a chromosome whose records are not together and in order. The run then completes every other output without the index, prints a warning to standard error and the log, and exits 0. For the long chromosomes, build a `.csi` index with `tabix -C -p vcf <out>.vcf.gz`.

`tbi=true` needs a VCF output that is a regular file, because the index is completed by reading the VCF. fast-beagle refuses a named pipe or a device before the run starts.
