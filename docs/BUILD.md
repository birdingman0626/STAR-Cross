# Building STAR-Cross

Run commands from the repository root unless noted otherwise. Use a C++20
compiler, CMake and Git. CMake downloads pinned dependencies, so an initial
build needs network access. Downloads are verified against archive hashes in
`dependencies.lock.json`. CUDA is not required for ordinary builds.

STAR-Cross is C++20-only. Tested compilers: GCC 10.5 and newer, Clang 14 and
newer, MSVC 14.51 (Visual Studio 18) and Homebrew GCC 15 on macOS; older MSVC
releases may work but are untested. A working
standard-library `std::span` is checked at configure time. C++17 builds were
removed: a build directory or command line that still sets
`STAR_CXX_STANDARD=17` fails at configure time; use a fresh build directory.
CUDA device language remains independently configured (default 17).

```sh
git clone https://github.com/birdingman0626/STAR-Cross.git
cd STAR-Cross
```

## Linux

Install GCC or Clang with OpenMP support, CMake and optionally Ninja. CMake
uses system zlib when available and otherwise builds its pinned fallback.

```sh
cmake -S source -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 8
./build/STAR --version
```

`--version` prints `STAR-Cross <short commit>`. Every build reads the checked-out
commit again, so an incremental build after `git commit` or `git checkout`
reports the new revision without reconfiguring; only the version file
recompiles. Source archives without git report `STAR-Cross unknown`.

## macOS (Apple Silicon or Intel)

Use Homebrew GCC 15 to provide OpenMP, as CI does. Set both C and C++ compilers:

```sh
brew install gcc@15 ninja
cmake -S source -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=gcc-15 -DCMAKE_CXX_COMPILER=g++-15
cmake --build build --parallel 8
./build/STAR --version
```

Homebrew no longer builds bottles for Intel Macs, so `brew install gcc@15` compiles GCC
for hours there. Use a GCC 15 that is already installed (GitHub's macOS runners ship one),
or Apple clang with `libomp` as in [the Intel build host notes](MACOS_BUILD_HOST.md#intel-no-homebrew).

CMake disables global AVX2 by default on every architecture. Adapter clipping needs
no SIMD flags: its aligner is plain C++ that the compiler vectorizes.

## Windows (MSVC)

Install Visual Studio C++ Build Tools, CMake and Ninja. Open an x64 developer
command prompt, then run:

```bat
chcp 65001 > nul
cmake -S source -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 8
build\STAR.exe --version
```

For Ninja builds, use a compiler diagnostic language/code page consistently at
configure and build time. If localized `showIncludes` output is not tracked,
reconfigure in a fresh build directory and confirm header edits rebuild consumers.
Use `VSLANG=1033` when the English compiler resources are installed.
With localized MSVC, set `chcp 65001` before both configuration and compilation;
do not reuse a directory configured with a mismatched diagnostic code page.
Check `ninja -C build -t deps CMakeFiles/STAR.dir/ReadAlign.cpp.obj`: it must list
the relevant project headers, not just report a successfully linked binary.

For redistribution, include the required MSVC and OpenMP runtime DLLs alongside
`STAR.exe`; the GitHub release workflow handles this packaging.

### Portable clang-cl toolchain

An alternative bootstrap script downloads tools into `toolchain/` without a
system-wide installation. Run it with PowerShell 7 and follow the build commands
it prints:

```powershell
pwsh -File scripts/bootstrap_toolchain.ps1
```

This is a separate toolchain path, not the default MSVC release configuration.

## Build options

Pass options to the CMake configure command:

| Option | Default | Use |
| --- | --- | --- |
| `STAR_USE_AVX2` | OFF | Optional AVX2-only build; requires an AVX2 CPU |
| `STAR_LONG_READS` | OFF | Build the long-read variant |
| `STAR_POSIX_SHARED_MEM` | OFF | Unix-only POSIX shared-memory backend (`make POSIXSHARED`) |
| `STAR_BUILD_TESTS` | ON | Build the CTest unit suite |
| `STAR_ASAN` | OFF | Enable AddressSanitizer for debugging |
| `STAR_UBSAN` | OFF | Enable fail-fast UndefinedBehaviorSanitizer with GCC/Unix Clang |
| `STAR_TSAN` | OFF | Enable ThreadSanitizer (GCC/Unix Clang; not with `STAR_ASAN`). Use Clang + LLVM OpenMP and run `scripts/test_thread_sanitizer.py`; see `docs/THREAD_SANITIZER_AUDIT.md` |
| `USE_SYSTEM_HTSLIB` | OFF | Use system HTSlib via pkg-config instead of the bundled copy |
| `STAR_USE_LIBDEFLATE` | OFF | Use an installed libdeflate with bundled HTSlib |
| `STAR_ENABLE_CUDA` | OFF | Build the experimental CUDA adapter |
| `STAR_CAPTURE_SEEDS` | OFF | Enable bounded diagnostic seed capture; not for performance measurement |

`STAR_USE_LIBDEFLATE` requires its development headers/library and cannot be
combined with `USE_SYSTEM_HTSLIB`. Neither option guarantees a speedup.
For CUDA requirements and validation, use the [GPU experiment guide](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/GPU_EXPERIMENT.md).

Configure-aware flags support Ninja and multi-configuration generators. Build
timestamps use `SOURCE_DATE_EPOCH` when supplied and otherwise say unspecified;
hostnames and working directories are not embedded as build provenance.

From `source/`, CMake >= 3.21 also supports `cmake --preset release`,
`cmake --build --preset release`, and `ctest --preset release`. The `debug`,
`sanitized` (GCC/Unix Clang) presets use separate build directories.

GNU Make is a compatibility frontend to CMake: `make STAR`, `make STARlong`,
`make gdb`, or `make gdb-long`, with `JOBS` and `CMAKE_ARGS`.
It no longer maintains a separate source list. Full-static legacy targets report
that a separately qualified toolchain is required instead of producing a binary
with a misleading static name.

Install only this product with `cmake --install build --config Release
--component STAR --prefix staging`. This avoids installing unbuilt dependency
applications. It installs the build record and dependency notices as well.
See [dependency maintenance](DEPENDENCIES.md) and [C++20 checklist](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/CXX20_UPGRADE_PLAN.md).

## Tests

After building with `STAR_BUILD_TESTS=ON`:

```sh
ctest --test-dir build/test --no-tests=error --output-on-failure
```

The Python harness suite includes Linux/WSL-only Bash and executable fixtures:

```sh
python3 -m unittest discover -s scripts -p 'test_*py'
```

### Parity suite on public data

`scripts/parity_suite.py` compares STAR-Cross with a reference binary on public data that
anyone can download. It is not part of ctest. It fetches yeast, human chr21, a chr22 fusion
slice and a mouse chr19 10x sample from Ensembl, ENA and pinned nf-core/test-datasets
commits; about 1 GB is downloaded and DIR grows to about 6 GB. It then builds every index
and runs 23 configurations with both binaries: SE/PE, GeneCounts with TranscriptomeSAM,
two-pass, BySJout, chimeric detection, a sparse suffix array and STARsolo. Finally it
compares the outputs: index files, BAM/SAM records, the tables, `Log.final.out` and every
`Solo.out` file. A full run takes a few hours on 8 threads, mostly in the chr21 chimeric
configurations.

```sh
python3 scripts/parity_suite.py --data DIR --star build/STAR --ref STAR_2.7.11b/Linux_x86_64_static/STAR
```

The reference is upstream STAR 2.7.11b
([release zip](https://github.com/alexdobin/STAR/releases/tag/2.7.11b); Linux and macOS
only), or an earlier STAR-Cross release given with `--ref-star-cross`. The script needs
only Python 3, so it runs on Linux, macOS and Windows. Stages (`fetch`, `index`, `run`,
`compare`) can be run on their own and reuse what DIR already holds. `--only` limits a run
to some genomes and configurations. The report is written to `DIR/report.txt`. `compare`
exits 1 on any difference that the script does not explain. The expected differences from
upstream are explained in the script's `KNOWN` table and in the report itself.

For actual alignment/count comparisons and scientific validation boundaries,
see [CPU validation](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/CPU_VALIDATION.md).

The independent maintenance checks are recorded in
[the maintenance audit](https://github.com/birdingman0626/STAR-Cross/blob/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs/PROJECT_MAINTENANCE_20261007.md). Exercise the real
embedded server with `python scripts/test_webui.py --star-exe <binary>`.
Full CLI sanitizer integration disables leak detection for existing
process-lifetime allocations; sanitized unit tests retain leak detection.
CPU ASan/UBSan do not validate CUDA device accesses.

Exercise experimental genome ownership separately:

```sh
python3 scripts/test_experimental_genomes.py --star-exe <STAR> --ref-exe <reference-STAR> --long-exe <STARlong>
```

The optional long-read executable must be built with `STAR_LONG_READS=ON`;
the default build uses C++20 with long reads and CUDA disabled. The fixture
checks actual 1200/1600-base exonic/spliced reads, not just compilation.
Super-transcriptome checks validate index equality, real graph diagnostic scores
and teardown only. Its upstream alignment output and mapping statistics are
unfinished; this is **not** qualification for scientific alignment delivery.
BAM/CRAM requests now fail explicitly instead of silently returning empty output.
Use `--outSAMtype None` for experimental graph diagnostics. Use a Full genome
for supported alignment/counting output. Preserve fixture receipts, including
failed qualification attempts; they are not release results.
