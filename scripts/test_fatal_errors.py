#!/usr/bin/env python3
"""Fatal-error path: a fatal error on the main thread, in a mapping worker or in an
input producer must end STAR with the error's exit code, report the error once,
and never abort, hang or die on a signal.

Usage: python3 scripts/test_fatal_errors.py --star-exe build/STAR [--ref-exe STAR.before]
With --ref-exe, cases without a fixed expected code must also end with the
reference binary's exit code.
"""
import argparse
import json
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

MARKER = "...... FATAL ERROR, exiting"


def fastq(records):
    return "".join(f"@{name}\n{seq}\n+\n{qual}\n" for name, seq, qual in records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star-exe", required=True)
    parser.add_argument("--ref-exe")
    parser.add_argument("--timeout", type=int, default=120, help="Per-run seconds; exceeding it is a hang")
    args = parser.parse_args()
    star = str(Path(args.star_exe).resolve(strict=True))
    ref = str(Path(args.ref_exe).resolve(strict=True)) if args.ref_exe else None
    root = Path(tempfile.mkdtemp(prefix="star-fatal-"))
    print(f"Evidence retained at: {root}", flush=True)

    def run(binary, label, options, env=None):
        out = root / label
        out.mkdir(parents=True)
        cmd = [binary, *options, "--outFileNamePrefix", str(out) + "/"]
        (out / "command.json").write_text(json.dumps({"cmd": cmd, "env": env or {}}))
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace",
                              timeout=args.timeout, env={**os.environ, **(env or {})})
        (out / "console.log").write_text(proc.stdout)
        log = out / "Log.out"
        return proc.returncode, proc.stdout, log.read_text(errors="replace") if log.is_file() else ""

    rng = random.Random(7)
    sequence = "".join(rng.choices("ACGT", k=40000))
    (root / "reference.fa").write_text(">chr1\n" + sequence + "\n")
    genome = root / "genome"
    genome.mkdir()
    code, console, _ = run(star, "index", ["--runMode", "genomeGenerate", "--genomeDir", str(genome),
                                           "--genomeFastaFiles", str(root / "reference.fa"),
                                           "--genomeSAindexNbases", "5", "--genomeChrBinNbits", "10"])
    assert code == 0, ("index", code, console[-2000:])

    good = [(f"r{i}", sequence[p:p + 80], "I" * 80) for i, p in enumerate(range(0, 39000, 13))]
    bad = fastq(good) + "@bad\nACGTACGTAC\n+\nIIII\n" + fastq(good[:500])  # quality shorter than sequence
    (root / "bad.fastq").write_text(bad)
    (root / "good.fastq").write_text(fastq(good))
    common = ["--genomeDir", str(genome), "--outSAMtype", "BAM", "SortedByCoordinate"]
    reads = ["--readFilesIn", str(root / "bad.fastq")]
    cases = [
        # label, options, environment, expected exit code
        ("main-unknown-parameter", ["--runThreadN", "4", "--notAParameter", "1", *common, *reads], None, 102),
        ("main-missing-reads", ["--runThreadN", "4", *common, "--readFilesIn", str(root / "absent.fastq")], None, 104),
        ("worker-bad-read-t1", ["--runThreadN", "1", *common, *reads], None, None),
        ("worker-bad-read-t4", ["--runThreadN", "4", *common, *reads], None, None),
        ("worker-bad-read-sam-t4", ["--runThreadN", "4", "--genomeDir", str(genome), "--outSAMtype", "SAM", *reads], None, None),
        ("dispatcher-bad-read-t4", ["--runThreadN", "4", *common, *reads], {"STAR_CHUNK_PIPELINE": "1"}, None),
        ("prefetcher-bad-read-t4", ["--runThreadN", "4", *common, *reads], {"STAR_INPUT_PREFETCH": "2"}, None),
        ("control-good-t4", ["--runThreadN", "4", *common, "--readFilesIn", str(root / "good.fastq")], None, 0),
    ]
    failures, table = [], []
    for label, options, env, expected in cases:
        code, console, log = run(star, label, options, env)
        problems = []
        if code < 0:
            problems.append(f"killed by signal {-code}")
        if "terminate called" in console or "Aborted" in console:
            problems.append("aborted")
        for marker in ("WARNING: ThreadSanitizer", "AddressSanitizer", "LeakSanitizer", "runtime error:"):
            if marker in console:
                problems.append(f"sanitizer report: {marker}")
        if expected is not None and code != expected:
            problems.append(f"exit {code}, expected {expected}")
        if expected != 0:
            if code == 0:
                problems.append("succeeded on a fatal input")
            if console.count(MARKER) != 1:
                problems.append(f"{console.count(MARKER)} fatal messages on the console, expected 1")
            if log and log.count(MARKER) != 1:
                problems.append(f"{log.count(MARKER)} fatal messages in Log.out, expected 1")
        if ref and expected is None:  # fixed expectations may differ from the reference on purpose
            ref_code, _, _ = run(ref, "ref-" + label, options, env)
            if ref_code != code:
                problems.append(f"exit {code}, reference exit {ref_code}")
        table.append((label, code, "; ".join(problems) or "ok"))
        failures += [f"{label}: {p}" for p in problems]
    width = max(len(row[0]) for row in table)
    for label, code, outcome in table:
        print(f"{label:<{width}}  exit={code:<4} {outcome}")
    if failures:
        print("FAILED:\n  " + "\n  ".join(failures))
        return 1
    print(f"PASS: {len(table)} fatal-error cases")
    return 0


if __name__ == "__main__":
    sys.exit(main())
