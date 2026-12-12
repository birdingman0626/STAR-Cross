# STAR-Cross

A cross-platform derivative of [STAR](https://github.com/alexdobin/STAR), the
spliced RNA-seq aligner and STARsolo single-cell quantification tool.

STAR-Cross adds native Windows builds, Apple Silicon builds and an optional
browser interface. It also includes portability fixes and CPU optimizations.
Existing STAR command-line workflows remain the starting point; compatibility
and performance are validated for specific test profiles, not guaranteed for
every dataset or option.

## Download

Get binaries from [STAR-Cross Releases](https://github.com/birdingman0626/STAR-Cross/releases).
Asset availability depends on the release:

| Platform | Asset |
| --- | --- |
| Linux x86-64 | `STAR-linux-x86_64.tar.gz` |
| Linux ARM64 | `STAR-linux-aarch64.tar.gz` |
| macOS Apple Silicon | `STAR-macos-aarch64.tar.gz` |
| Windows x86-64 | `STAR-windows-x86_64.zip` |
| macOS Intel | `STAR-macos-x86_64.tar.gz` |
| Linux s390x | `STAR-linux-s390x.tar.gz` |

On Windows, extract the ZIP and keep its runtime DLLs beside `STAR.exe`.
On Linux/macOS, extract the archive to obtain `STAR`. Each package includes
the required license texts; build records remain in CI rather than separate
Release downloads. Examples below assume
the executable is named `STAR` and is on your PATH; use `STAR.exe` on Windows.

```sh
STAR --version
```

Release tags use the commit hash; the binary reports `STAR-Cross <commit>`.
Older binaries retain their original version strings. AVX2 is disabled by default;
enable it for compatible x86-64 CPUs with `-DSTAR_USE_AVX2=ON`.

Linux ARM64 builds use a native Ubuntu 24.04 runner, with GCC/Clang tests and
alignment/count integration. They target the AArch64 CPU architecture (including
Kunpeng and Yitian), not vendor-specific accelerators. Distribution/runtime
compatibility and performance on individual vendor machines require validation;
the macOS ARM64 package is not a Linux substitute.

## Quick start

With an existing compatible STAR genome index and paired, uncompressed FASTQ files:

```sh
STAR --runThreadN 8 --genomeDir /path/to/index \
  --readFilesIn reads_R1.fastq reads_R2.fastq \
  --outSAMtype BAM SortedByCoordinate --outFileNamePrefix results/
```

This is an ordinary RNA-seq example, not a STARsolo chemistry preset. For
single-cell barcode/UMI settings, see the [STARsolo guide](docs/STARsolo.md).
For index generation and alignment parameters, see the
[upstream STAR manual](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf).

Prefer a browser interface? Start the local server:

```sh
STAR --runMode webui --webuiPort 8080 --outFileNamePrefix results/
```

Open `http://127.0.0.1:8080`. The interface offers job submission, a command
preview, queue status and logs. See [Web UI usage](docs/webui/README.md).

## Differences and limits

- **Native platforms:** Windows and macOS ARM builds use the same C++ codebase
  as Linux. CellRanger4 adapter clipping uses a small in-house aligner with the same results as the earlier Opal and Parasail versions, and no external library.
- **CPU optimizations:** dense-index seed search avoids temporary allocations;
  other changes address index generation, per-read resets and UMI processing.
  See [measured results and rejected experiments](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/OPTIMIZATION_RESULTS_20261006.md).
- **Huge pages on Linux:** with the default `--genomeLoad NoSharedMemory`, the
  genome and suffix array ask for transparent huge pages (`madvise`), which cut
  TLB misses during seed search. A 1M-pair STARsolo run was 22% faster with
  identical output ([results](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/CXX20_OPTIMIZATION_BACKLOG.md)). Set
  `STAR_NO_HUGEPAGES=1` to turn this off. One WSL2 benchmark showed occasional
  slow outliers with it on; a re-check on a KVM Linux guest showed none, and
  huge pages were 8% faster there. Bare-metal Linux is not yet checked.
- **Faster STARsolo on Windows:** STARsolo's temporary read files are written and
  parsed without formatted iostream operators, which are slow in MSVC's library.
  A 5M-pair STARsolo run takes half the time it did, with identical output.
- **Additional output:** optional referenceless CRAM output transcodes the main
  BAM outputs at finalization. Transcriptome output remains BAM. Conversion
  failure preserves the BAM; inspect run logs rather than assuming CRAM was produced.
- **Algorithm differences:** chimeric scoring fixes can change alignments.
  `--legacy` selects the upstream-style chimeric scoring path; it is not a
  blanket guarantee of upstream-identical results. Unsafe stitching
  branch-and-bound pruning was removed. `--genomeType Transcriptome` and
  `SuperTranscriptome` now include (-)strand transcript sequences, which
  upstream left as spacer bytes; `--legacy` restores that behavior. Three
  upstream reads of undefined values are fixed with no `--legacy` mode: GX/GN
  without `--soloType` follow `--soloStrand` (default Forward), rB in
  Aligned.toTranscriptome.out.bam uses transcript coordinates like POS, and
  SuperTranscriptome seeds stay inside the read.
- **Output errors stop the run:** a failed write (exit 110), an output file that
  cannot be opened (109, before mapping) or BAM output for a reference longer
  than 2,147,483,647 bases (102) is an error, where upstream could exit 0 with
  truncated or corrupt files. BAM CIGAR gaps longer than 268,435,455 bases are
  split into consecutive operations. See [CHANGES.md](CHANGES.md).
- **Windows limits:** shared-memory genome loading is unavailable; use
  `--genomeLoad NoSharedMemory`. `--readFilesCommand` uses temporary files rather
  than FIFO streaming, which can require additional disk space.
- **CUDA is experimental and OFF by default.** Experimental backends include
  device seeding, clipping and stitching for the supported
  profiles. The complete-computation 3x target remains unverified. See
  [GPU usage and limits](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/GPU_BATCHED_SEEDING.md) and
  [recorded measurements](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/GPU_RESULTS.md).

## Validation

Tests cover unit-level behavior and miniature end-to-end comparisons of
alignment records, junctions and STARsolo outputs, including all three native
Velocity matrices. Real-subset benchmarks record inputs, commands and output
comparisons. Cross-platform builds and individual releases have their own
qualification boundaries.

Do not interpret successful tests as universal byte identity with upstream, or
a workload-specific speedup as a full-library guarantee. See
[CPU validation](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/CPU_VALIDATION.md) and
[optimization verification](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/OPTIMIZATION_RESULTS_20261006.md) for scope and evidence.

## Build and support

- [Documentation index](docs/README.md): usage, validation, development plans and evidence.
- [Build from source](docs/BUILD.md): Linux, macOS and Windows; build options and tests.
- [Report a STAR-Cross issue](https://github.com/birdingman0626/STAR-Cross/issues):
  include `--version`, platform, command, relevant logs and a small reproducible
  example when possible. Remove credentials and sensitive sample information.

STAR was developed by Alexander Dobin and contributors. STAR-Cross retains
upstream attribution and is distributed under the [MIT license](LICENSE).
For the original STAR paper and citation guidance, see the
[upstream README](https://github.com/alexdobin/STAR#readme).
