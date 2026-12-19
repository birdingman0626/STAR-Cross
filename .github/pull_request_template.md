## Summary
<!-- What this changes and why -->

## Output
- [ ] Alignments, junctions and count matrices are unchanged, or CHANGES.md states what changes and why
- [ ] `python3 scripts/test_cpu_upstream.py --star-exe build/STAR --ref-exe <baseline STAR>` passes

## Checklist
- [ ] CI passes (`.github/workflows/build.yml`); it builds with warnings as errors
- [ ] Changes to `source/htslib/` or `source/SimpleGoodTuring/` record the upstream source and the reason
