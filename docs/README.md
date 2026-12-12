# Documentation

| Task | Entry point |
| --- | --- |
| Install and run | [Project README](../README.md), [build](BUILD.md), [STARsolo](STARsolo.md), [STARconsensus](STARconsensus.md), [web UI](webui/README.md) |
| Validate a change | [local CI](LOCAL_CI.md), [macOS build host](MACOS_BUILD_HOST.md), `.github/workflows/build.yml` and the `scripts/test_*.py` checks |
| Update dependencies/security | [Dependencies](DEPENDENCIES.md), [reporting policy](../SECURITY.md) |

## Archived records

Plans, reviews and dated measurements were removed from the tree on 2026-12-07. An
ablation showed agents completed a representative task equally well without them, and
none of the agents opened them. They stay readable at the 4fc60cb release, bound to the
source, binary and input revisions they record:
[docs/ at 4fc60cb](https://github.com/birdingman0626/STAR-Cross/tree/4fc60cb7eda80e25d8ca8c52759b6ff6bf910588/docs).
Qualification, GPU, optimization, ownership, thread-sanitizer and security reviews are
there; check current commands against `build.yml` before reusing an old record.
