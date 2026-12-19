# scripts

Tests are the `test_*.py` files; `python3 -m unittest discover -s scripts -p 'test_*py'` runs the
unittest ones, ctest runs the others (see `test/CMakeLists.txt`). Every other file here is listed
below, and `scripts/test_repo_rules.py` fails when one is added without a line here.

## Build and CI

| Script | Purpose |
|---|---|
| `local_ci.py` | Run the jobs of `.github/workflows/build.yml` on your own machines ([docs/LOCAL_CI.md](../docs/LOCAL_CI.md)). |
| `local_ci_hosts.example.json` | Template for `local_ci_hosts.json`, which maps CI runner labels to hosts. |
| `maintain_htslib.py` | Record or verify the vendored HTSlib patch queue against the locked archive. |
| `bootstrap_toolchain.ps1` | Download and cache portable Windows build tools (clang-cl, Ninja). |
| `build_clangcl.ps1` | Build STAR on Windows with the portable clang-cl toolchain. |
| `package_release.ps1` | Package a Windows STAR binary and its DLLs into a release archive. |
| `validate_build.sh` | Differential build and smoke validation against an optional reference binary. |
| `validate_optimization.sh` | Compare a binary's smoke outputs with a stored baseline directory. |
| `smoke_test.sh` | Quick end-to-end run of a STAR build on a small data directory. |
| `tsan_suppressions.txt` | ThreadSanitizer suppressions used by the TSan CI job. |

## Output comparison

| Script | Purpose |
|---|---|
| `parity_suite.py` | Run STAR-Cross next to a reference STAR on public data and compare every output ([docs/BUILD.md](../docs/BUILD.md)). |
| `compare_raw_counts.py` | Quantify sparse integer-count changes independently of line order. |
| `release_compare.sh` | Compare the Solo.out files of two runs; exit 1 if any differ. |
| `real_data_modes.py` | Real-data identity check for mapping modes outside the 10x Solo profile. |
| `starsolo_qc_report.sh` | Write an HTML QC report from a STARsolo output directory. |

## Qualification and benchmarks

| Script | Purpose |
|---|---|
| `qualification.py` | Shared fail-closed qualification helpers (standard library only). |
| `capture_qualification.py` | Capture local source and runtime receipts without private paths. |
| `assess_qualification.py` | Reassess preserved paired receipts without rerunning measurements. |
| `check_cpu_pipelines.py` | Bounded pipeline qualification against identical synchronous arguments. |
| `benchmark_cpu_subset.py` | Real-prefix regression with optional paired runtime measurements. |
| `benchmark_seed_cpu.py` | Paired full-pipeline measurements with frozen executables and inputs. |
| `linux_paired_benchmark.py` | Linux paired A/B (or A/A) STARsolo benchmark on a frozen index. |
| `run_seed_experiment.py` | Isolated seed-search benchmark; not a whole-run speed claim. |
| `recheck_seed_performance.py` | Repeat frozen seed screens with Windows background-CPU telemetry. |
| `profile_seed_capture.py` | Diagnostic timing of seed capture from a frozen command. |
| `summarize_seed_capture.py` | Validate seed-capture coverage and compare seed tables by read ID. |
| `subset_fastq_pairs.py` | Stream a synchronized FASTQ segment (an engineering fixture, not a random sample). |
| `fixture_process.py` | Run small regression processes with a bound and live diagnostic output. |
