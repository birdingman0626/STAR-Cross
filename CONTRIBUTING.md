# Contributing to STAR-Cross

STAR-Cross is a derivative of [alexdobin/STAR](https://github.com/alexdobin/STAR). Report issues and send
pull requests to [birdingman0626/STAR-Cross](https://github.com/birdingman0626/STAR-Cross/issues).

Build requirements, options and the test commands are in [docs/BUILD.md](docs/BUILD.md). A pull request
must pass the checks in `.github/workflows/build.yml`; the repository's own rules (build defaults, exit
codes, include boundaries, links, CI layout) are tests in `scripts/test_repo_rules.py` and
`scripts/test_ci_contract.py`, run by `python3 -m unittest discover -s scripts -p 'test_*py'`.

A change that alters alignments, junctions or count matrices needs a stated reason and an entry in
[CHANGES.md](CHANGES.md).

## Vendored code

`source/htslib/` and `source/SimpleGoodTuring/` are bundled. A patch to either records the upstream
source and version and why it is needed; [docs/DEPENDENCIES.md](docs/DEPENDENCIES.md) describes how
HTSlib is maintained.
