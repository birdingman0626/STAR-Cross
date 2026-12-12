#!/usr/bin/env python3
"""Parity suite on public data: run STAR-Cross next to a reference STAR and compare every output.

    python3 scripts/parity_suite.py --data DIR --star build/STAR --ref STAR-2.7.11b [STAGE ...]

STAGE is fetch, index, run or compare (default: all four). Each stage reuses what is already in
DIR: fetched files are kept, and an index or run is redone only when its command line changed or
it failed. --only NAME[,NAME] limits index/run/compare to some genomes and configurations.

Data (all public and pinned; ~1 GB downloaded; DIR ends at ~6 GB with indexes and outputs):
  yeast   Ensembl release 110 R64-1-1 + GTF; reads: a seeded subsample (10k and 100k pairs) of
          the first 2,000,000 pairs of ENA ERR12389696 (2x150 bp). --yeast-full samples the whole
          run instead (3.2 GB download). ENA reads are fetched as resumable compressed prefixes
          into DIR/downloads; full copies of <run>_{1,2}.fastq.gz placed there are used instead.
  chr21   nf-core/test-datasets (modules) GRCh38 chr21 + GENCODE chr21 GTF; reads: the first
          2,000,000 pairs of GEUVADIS ERR188021 (2x75 bp)
  fusion  nf-core/test-datasets 40 kb chr22 slice + its STAR-Fusion test reads
  solo    nf-core/test-datasets (scrnaseq) mouse chr19 (GRCm38.p6, GENCODE vM19), 10x v2 sample
          S10, 50k-barcode whitelist

Everything runs from Python (downloads, decompression, subsampling, BAM decoding), so the suite
needs no samtools, seqtk, curl or zcat and runs on Linux, macOS and Windows. Reads are stored as
plain FASTQ so that no --readFilesCommand is needed.

Comparisons: index files byte for byte (except Log.out and genomeParameters.txt, which hold the
command line and version); BAM/SAM records as a multiset per read, and for coordinate-sorted
BAMs also in file order; BAM @HD/@SQ header lines; SJ.out.tab, ReadsPerGene.out.tab and
Chimeric.out.junction line by line (IDENTICAL, or SAME-SET when only the order differs);
Log.final.out fields other than timestamps and speed; every Solo.out file byte for byte; and the
set of output files. A difference listed in KNOWN is reported as EXPLAINED; any other difference
makes the compare stage exit 1.

The layout and configurations follow scverse/rustar-aligner's test/parity_suite.sh and
test/parity_compare.py (MIT License, Copyright (c) 2026 James Ferguson), rewritten in Python.
"""
import argparse
import collections
import gzip
import hashlib
import io
import itertools
import json
import os
from pathlib import Path
import random
import re
import shutil
import struct
import subprocess
import sys
import time
import urllib.error
import urllib.request

NFC = "https://raw.githubusercontent.com/nf-core/test-datasets"
MODULES = "39ab78127391a80748b062614735329dffd351ef"
SCRNASEQ = "d934d6e8367fe2626184496b1889671cf2b02dab"
ENSEMBL = "https://ftp.ensembl.org/pub/release-110"
YEAST = "Saccharomyces_cerevisiae.R64-1-1"
ENA = "https://ftp.sra.ebi.ac.uk/vol1/fastq"
HG = f"{NFC}/{MODULES}/data/genomics/homo_sapiens/genome"
SC = f"{NFC}/{SCRNASEQ}"
SEED = 100  # seqtk -s100 in rustar-aligner's suite; the Python sampler picks different reads
PREFIX_PAIRS = 2_000_000

# (dest under DATA, url, how): "gz" decompresses, "raw" copies.
FILES = [
    ("yeast/genome.fa", f"{ENSEMBL}/fasta/saccharomyces_cerevisiae/dna/{YEAST}.dna.toplevel.fa.gz", "gz"),
    ("yeast/genes.gtf", f"{ENSEMBL}/gtf/saccharomyces_cerevisiae/{YEAST}.110.gtf.gz", "gz"),
    ("chr21/genome.fa", f"{HG}/chr21/sequence/genome.fasta", "raw"),
    ("chr21/genes.gtf", f"{HG}/chr21/sequence/chr21_gencode.gtf", "raw"),
    ("fusion/genome.fa", f"{HG}/genome.fasta", "raw"),
    ("fusion/genes.gtf", f"{HG}/genome.gtf", "raw"),
    ("fusion/reads_1.fastq", f"{HG}/test_starfusion_rnaseq_1.fastq.gz", "gz"),
    ("fusion/reads_2.fastq", f"{HG}/test_starfusion_rnaseq_2.fastq.gz", "gz"),
    ("solo/genome.fa", f"{SC}/reference/GRCm38.p6.genome.chr19.fa", "raw"),
    ("solo/genes.gtf", f"{SC}/reference/gencode.vM19.annotation.chr19.gtf", "raw"),
    ("solo/whitelist.txt", f"{SC}/reference/10xv2_whitelist_sub50K.txt", "raw"),
    ("solo/R1.fastq", f"{SC}/testdata/S10_L001_R1_001.fastq.gz", "gz"),
    ("solo/R2.fastq", f"{SC}/testdata/S10_L001_R2_001.fastq.gz", "gz"),
]
# SHA-256 of every input as the suite writes it (decompressed), so that a later fetch or a copy
# made elsewhere can be checked. The yeast reads are pinned for the default 2M-pair prefix.
SHA256 = {
    "chr21/genes.gtf": "41372960a6f4d57bd41249f85051e16615ccb5f48dfe50a41aa9082d6f07c0a0",
    "chr21/genome.fa": "634829fe7eba3074f481818a448f7e504e19bdcb992d3388aad4de034739e0b2",
    "chr21/reads_1.fastq": "5ce6b7a9783fc47c0428e1d5c5ce24dd5d1e4c6bb5f6a943d42c449353a81d3f",
    "chr21/reads_2.fastq": "e43c9fe7ab31f66fa30b1bffc45db7a2823fb3deb2d6788bc5db1c50e491b126",
    "fusion/genes.gtf": "82f312b8b13e98199f530ca611b5e9162a9142cc3484017d476de953ba509447",
    "fusion/genome.fa": "48d0bbb875d37e529640d43f2751ec2a25e0ba1144f1994773e9c643d3cf9d05",
    "fusion/reads_1.fastq": "8591dc85c528bafb3190d93b5b753bfc1821588bb53600d852292d8997327518",
    "fusion/reads_2.fastq": "3b047f8442035f680a25de5ee57ece57aa6cb6d15955caf15a8d3bb1bf412326",
    "solo/R1.fastq": "6b5a0c249fcc969a9db5e529b9da84c8875e1c658516d9dc174d6f55ceea93da",
    "solo/R2.fastq": "83a8111b74ff0e9b8c340a74fcc871a151930b509e76b32890b082323e7b16fc",
    "solo/genes.gtf": "2270e0de93df1e12cdcb91cb9bd29640d318cd676d8e538c52a45bebef6c1247",
    "solo/genome.fa": "b03ea6d17e5e02cd092dabb58358a30a70bfe639f19c71b296c1109ad0b0b931",
    "solo/whitelist.txt": "411a016bf61a1e159f7e812501a5239cd0c0ad488cb5948f3f84577c0abfcccd",
    "yeast/genes.gtf": "8c43c98a3a0db24c9e53fd9d460f096c48de0eabefd955fd25d044c948692623",
    "yeast/genome.fa": "35cc97fccb91762c7a1f0f71b4adb1037b143d48b63fbd3b3f8bad45e5afa44c",
    "yeast/reads_100k_1.fastq": "affe3d0b022eadfa0da0de56e9c32418a1907504c04c60db1777a2dc5545dc1d",
    "yeast/reads_100k_2.fastq": "8506cc7d655850e2bcca647413c34e9c62cb677f4f012f19fcb9d782e64d46a4",
    "yeast/reads_10k_1.fastq": "def9e4961471a2b367e30c86af184d032b02d95255053080704c59d4886073e4",
    "yeast/reads_10k_2.fastq": "266fea3399e5b0d69b62e1534c172de86c7eefb9a8f29ad4a89649eb753ccd77",
}

# name: (directory, sjdbOverhang, genomeSAindexNbases, extra genomeGenerate arguments)
GENOMES = {
    "yeast": ("yeast", 149, 10, []),
    "yeast_sa2": ("yeast", 149, 10, ["--genomeSAsparseD", "2"]),
    "chr21": ("chr21", 74, 11, []),
    "chr22": ("fusion", 72, 8, []),
    "mm19": ("solo", 89, 11, []),
}

CHIM = ["--chimSegmentMin", "12", "--chimOutType", "Junctions"]
SOLO = ["--soloType", "CB_UMI_Simple", "--soloCBwhitelist", "{data}/solo/whitelist.txt",
        "--soloFeatures", "Gene", "GeneFull", "SJ", "Velocyto"]


def reads(*names):
    return ["--readFilesIn", *("{data}/" + n for n in names)]


Y10SE, Y10PE = reads("yeast/reads_10k_1.fastq"), reads("yeast/reads_10k_1.fastq", "yeast/reads_10k_2.fastq")
YSE, YPE = reads("yeast/reads_100k_1.fastq"), reads("yeast/reads_100k_1.fastq", "yeast/reads_100k_2.fastq")
HSE, HPE = reads("chr21/reads_1.fastq"), reads("chr21/reads_1.fastq", "chr21/reads_2.fastq")
FPE = reads("fusion/reads_1.fastq", "fusion/reads_2.fastq")
SPE = reads("solo/R2.fastq", "solo/R1.fastq")

# name: (genome, arguments[, STAR-Cross-only arguments]); rustar-aligner's set plus a --legacy run.
# STAR-Cross-only arguments go to the reference too when it is a STAR-Cross (--ref-star-cross).
CONFIGS = {
    "y10k_se": ("yeast", Y10SE),
    "y10k_pe": ("yeast", Y10PE),
    "y100k_se": ("yeast", YSE),
    "y100k_pe": ("yeast", YPE),
    "y100k_pe_quant": ("yeast", YPE + ["--quantMode", "TranscriptomeSAM", "GeneCounts",
                                       "--outSAMtype", "BAM", "SortedByCoordinate"]),
    "y100k_pe_2pass": ("yeast", YPE + ["--twopassMode", "Basic"]),
    "y100k_pe_bysj": ("yeast", YPE + ["--outFilterType", "BySJout"]),
    "y100k_pe_attr": ("yeast", YPE + ["--outSAMattributes", "All", "--outSAMstrandField", "intronMotif",
                                      "--outSAMunmapped", "Within", "--outSAMtype", "BAM", "Unsorted"]),
    "y100k_pe_sa2": ("yeast_sa2", YPE),
    "y100k_se_chim": ("yeast", YSE + CHIM),
    "y100k_pe_chim0": ("yeast", YPE + CHIM),
    "y100k_pe_chim10": ("yeast", YPE + CHIM + ["--chimMultimapNmax", "10"]),
    "y100k_pe_chim10_legacy": ("yeast", YPE + CHIM + ["--chimMultimapNmax", "10"], ["--legacy", "True"]),
    "c21_se": ("chr21", HSE),
    "c21_pe": ("chr21", HPE),
    "c21_pe_quant": ("chr21", HPE + ["--quantMode", "TranscriptomeSAM", "GeneCounts",
                                     "--outSAMtype", "BAM", "Unsorted"]),
    "c21_pe_chim0": ("chr21", HPE + CHIM + ["--outSAMtype", "None"]),
    "c21_pe_chim10": ("chr21", HPE + CHIM + ["--chimMultimapNmax", "10", "--outSAMtype", "None"]),
    "fus_pe_chim0": ("chr22", FPE + CHIM),
    "fus_pe_chim10": ("chr22", FPE + CHIM + ["--chimMultimapNmax", "10"]),
    # STAR-Cross's --legacy restores upstream's multimapping chimeric scoring (see KNOWN)
    "fus_pe_chim10_legacy": ("chr22", FPE + CHIM + ["--chimMultimapNmax", "10"], ["--legacy", "True"]),
    "solo_def": ("mm19", SPE + SOLO + ["--outSAMtype", "BAM", "SortedByCoordinate", "--outSAMattributes",
                                      "NH", "HI", "nM", "AS", "CR", "UR", "CB", "UB", "GX", "GN",
                                      "sS", "sQ", "sM"]),
    "solo_cr": ("mm19", SPE + SOLO + ["--outSAMtype", "None", "--soloCellFilter", "EmptyDrops_CR",
                                     "--soloMultiMappers", "Uniform", "EM", "--soloUMIdedup", "1MM_CR",
                                     "--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts",
                                     "--soloUMIfiltering", "MultiGeneUMI_CR"]),
}

# (config or "*", check): why a difference from upstream STAR 2.7.11b is expected rather than a
# defect. Not applied with --ref-star-cross.
CHIM_FIX = ("STAR-Cross's multimapping chimeric scoring fixes (README: Algorithm differences); "
            "the matching *_legacy configuration shows --legacy restores upstream's output")
KNOWN = {(config, check): CHIM_FIX for config in ("fus_pe_chim10", "y100k_pe_chim10")
         for check in ("Chimeric.out.junction", "Log.final.out Number of chimeric reads",
                       "Log.final.out % of chimeric reads")}
# With more than one thread, which transcriptomic alignment of a multimapper is primary depends on
# the thread that maps the read (STAR seeds one RNG per thread), so it changes from run to run and
# between STAR versions alike. When the records agree once 0x100 is ignored, that is the cause.
TR_PRIMARY = ("only the 0x100 (primary) flag differs: STAR draws it from a per-thread RNG, so it "
              "changes with the thread layout; with --runThreadN 1 the files are identical")

INDEX_SKIP = {"Log.out", "genomeParameters.txt"}
FINAL_SKIP = {"Started job on", "Started mapping on", "Finished on",
              "Mapping speed, Million of reads per hour"}
BAMS = ["Aligned.out.bam", "Aligned.sortedByCoord.out.bam", "Aligned.toTranscriptome.out.bam"]
TABLES = ["SJ.out.tab", "ReadsPerGene.out.tab", "Chimeric.out.junction"]
# Output files that hold paths, versions, timings or progress: not compared.
RUN_SKIP = {"Log.out", "Log.progress.out", "Log.std.out", "run.json", "stdout.txt"}


# ---------------------------------------------------------------- fetch

def say(*args):
    print(*args, flush=True)


def open_url(url, attempts=5):
    """ENA's servers sometimes refuse a connection; retry with a growing pause."""
    req = urllib.request.Request(url, headers={"User-Agent": "STAR-Cross-parity-suite"})
    for attempt in range(1, attempts + 1):
        try:
            return urllib.request.urlopen(req, timeout=300)
        except OSError as e:
            if attempt == attempts or getattr(e, "code", 500) < 500:
                raise
            say(f"   {url}: {e}; retrying")
            time.sleep(10 * attempt)


def write_atomic(dest, produce):
    """produce(binary file) writes dest.part, renamed to dest only when it succeeds."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    with open(part, "wb") as out:
        produce(out)
    os.replace(part, dest)


def fetch_file(dest, url, how, attempts=3):
    for attempt in range(1, attempts + 1):
        try:
            def produce(out):
                with open_url(url) as resp:
                    src = gzip.GzipFile(fileobj=resp) if how == "gz" else resp
                    shutil.copyfileobj(src, out, 1 << 20)
            write_atomic(dest, produce)
            return
        except OSError as e:  # urllib's errors, a truncated gzip stream, a reset connection
            say(f"   {url}: {e} (attempt {attempt}/{attempts})")
            if attempt == attempts:
                raise


def download_prefix(url, dest, nbytes=None, attempts=8):
    """Make dest hold the first nbytes of url (all of it if None), resuming with HTTP Range
    requests after a dropped connection. Long ENA transfers drop often."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    failures = 0
    while True:
        have = dest.stat().st_size if dest.exists() else 0
        if nbytes is not None and have >= nbytes:
            return
        end = "" if nbytes is None else nbytes - 1
        req = urllib.request.Request(url, headers={"User-Agent": "STAR-Cross-parity-suite",
                                                   "Range": f"bytes={have}-{end}"})
        try:
            with urllib.request.urlopen(req, timeout=300) as resp, open(dest, "ab") as out:
                if resp.status == 200 and have:  # server ignored Range: skip what we have
                    resp.read(have)
                if nbytes is None:
                    total = resp.headers.get("Content-Range", "").rpartition("/")[2]
                    nbytes = int(total) if total.isdigit() else None
                left = None if nbytes is None else nbytes - have
                while left is None or left > 0:  # a server that ignored Range sends it all
                    block = resp.read(1 << 20 if left is None else min(1 << 20, left))
                    if not block:
                        break
                    out.write(block)
                    left = None if left is None else left - len(block)
            if nbytes is None:
                return
        except urllib.error.HTTPError as e:
            if e.code == 416 and nbytes is None:  # nothing left to fetch
                return
            failures += 1
        except OSError as e:
            failures += 1
            say(f"   {url}: {e}; resuming at byte {dest.stat().st_size if dest.exists() else 0}")
        if failures >= attempts:
            raise OSError(f"{url}: giving up after {failures} failed transfers")
        if failures:
            time.sleep(5 * failures)


def with_fastq_pairs(data, run, url_base, limit, bytes_per_read, consume):
    """consume(iterator of (record1, record2)) over the first `limit` pairs (all if None) of
    an ENA run. Uses DATA/downloads/<run>_{1,2}.fastq.gz when present; otherwise downloads a
    compressed prefix there, extended until it holds `limit` pairs (the whole file if None)."""
    local = [data / "downloads" / f"{run}_{m}.fastq.gz" for m in (1, 2)]
    full = all(p.exists() for p in local)
    paths = local if full else [data / "downloads" / f"{run}_{m}.prefix.fastq.gz" for m in (1, 2)]
    size = None if limit is None else limit * bytes_per_read
    while True:
        if not full:
            for m, p in zip((1, 2), paths):
                download_prefix(f"{url_base}_{m}.fastq.gz", p, size)
        count = [0]

        def counted(s1, s2):
            for _, r1, r2 in paired(s1, s2, limit):
                count[0] += 1
                yield r1, r2
        try:
            with open(paths[0], "rb") as s1, open(paths[1], "rb") as s2:
                result = consume(counted(s1, s2))
        except (EOFError, ValueError) as e:  # a prefix that ends inside the pairs we need
            if full or size is None:
                raise
            say(f"   prefix of {size} bytes too short ({e}); extending")
            size = size * 3 // 2
            continue
        if limit is not None and count[0] < limit:
            raise ValueError(f"{run}: only {count[0]} pairs")
        return result


def fastq_records(stream):
    """Yield 4-line FASTQ records (bytes) from a gzip-compressed binary stream."""
    text = io.BufferedReader(gzip.GzipFile(fileobj=stream), 1 << 20)
    while True:
        rec = [text.readline() for _ in range(4)]
        if not rec[0]:
            return
        if not rec[3] or not rec[0].startswith(b"@") or not rec[2].startswith(b"+"):
            raise ValueError(f"truncated or malformed FASTQ record {rec[0][:60]!r}")
        yield b"".join(rec)


def read_id(record):
    name = record[1:record.index(b"\n")].split()[0]
    return name[:-2] if name[-2:] in (b"/1", b"/2") else name


def paired(stream1, stream2, limit):
    """Yield (index, record1, record2) for the first `limit` pairs (all if None), reading no
    record past them."""
    pairs = itertools.islice(zip(fastq_records(stream1), fastq_records(stream2)), limit)
    for i, (r1, r2) in enumerate(pairs):
        if read_id(r1) != read_id(r2):
            raise ValueError(f"mates out of step at pair {i}: {read_id(r1)!r} {read_id(r2)!r}")
        yield i, r1, r2


def reservoir(items, sizes, seed):
    """Seeded reservoir samples (algorithm R) of each size, in input order."""
    rngs = {n: random.Random(seed) for n in sizes}
    keep = {n: [] for n in sizes}
    count = 0
    for count, item in enumerate(items, 1):
        for n in sizes:
            if count <= n:
                keep[n].append((count, item))
            else:
                j = rngs[n].randrange(count)
                if j < n:
                    keep[n][j] = (count, item)
    for n in sizes:
        if count < n:
            raise ValueError(f"only {count} items, cannot sample {n}")
    return {n: [item for _, item in sorted(keep[n], key=lambda x: x[0])] for n in sizes}


def fetch_yeast_reads(data, full):
    targets = {n: [data / f"yeast/reads_{k}_{m}.fastq" for m in (1, 2)]
               for n, k in ((10_000, "10k"), (100_000, "100k"))}
    if all(p.exists() for ps in targets.values() for p in ps):
        return
    say(f"   sampling ERR12389696 ({'all pairs' if full else f'first {PREFIX_PAIRS} pairs'}, seed {SEED})")
    samples = with_fastq_pairs(data, "ERR12389696", f"{ENA}/ERR123/096/ERR12389696/ERR12389696",
                               None if full else PREFIX_PAIRS, 90, lambda pairs: reservoir(pairs, list(targets), SEED))
    for n, (p1, p2) in targets.items():
        write_atomic(p1, lambda out: out.writelines(r1 for r1, _ in samples[n]))
        write_atomic(p2, lambda out: out.writelines(r2 for _, r2 in samples[n]))


def fetch_chr21_reads(data):
    dest = [data / f"chr21/reads_{m}.fastq" for m in (1, 2)]
    if all(p.exists() for p in dest):
        return
    say(f"   taking the first {PREFIX_PAIRS} pairs of ERR188021")

    def write(pairs):
        parts = [p.with_name(p.name + ".part") for p in dest]
        with open(parts[0], "wb") as o1, open(parts[1], "wb") as o2:
            for r1, r2 in pairs:
                o1.write(r1)
                o2.write(r2)
        return parts
    parts = with_fastq_pairs(data, "ERR188021", f"{ENA}/ERR188/ERR188021/ERR188021", PREFIX_PAIRS, 84, write)
    for part, p in zip(parts, dest):
        os.replace(part, p)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def inputs(data):
    names = [d for d, _, _ in FILES]
    names += [f"yeast/reads_{k}_{m}.fastq" for k in ("10k", "100k") for m in (1, 2)]
    names += [f"chr21/reads_{m}.fastq" for m in (1, 2)]
    return sorted(names)


def fetch(args):
    data = args.data
    for dest, url, how in FILES:
        if not (data / dest).exists():
            say(f"   {url}")
            fetch_file(data / dest, url, how)
    fetch_yeast_reads(data, args.yeast_full)
    fetch_chr21_reads(data)
    manifest = {name: sha256(data / name) for name in inputs(data)}
    (data / "inputs.sha256.json").write_text(json.dumps(manifest, indent=1) + "\n")
    bad = [n for n, h in manifest.items() if n in SHA256 and SHA256[n] != h
           and not (args.yeast_full and n.startswith("yeast/reads_"))]
    unpinned = [n for n in manifest if n not in SHA256]
    for n in bad:
        say(f"   CHECKSUM MISMATCH {n}: {manifest[n]} (expected {SHA256[n]})")
    if unpinned:
        say(f"   no pinned checksum for {len(unpinned)} input(s); see {data / 'inputs.sha256.json'}")
    if bad:
        sys.exit(1)


# ---------------------------------------------------------------- index / run

def run_logged(argv, workdir, record):
    """Run argv, write stdout+stderr to workdir/stdout.txt and a JSON record with exit code,
    wall time and peak RSS (Unix only). Skip when the record shows the same argv succeeded."""
    if record.exists():
        old = json.loads(record.read_text())
        if old.get("argv") == argv and old.get("returncode") == 0:
            return old
    workdir.mkdir(parents=True, exist_ok=True)
    start = time.time()
    with open(workdir / "stdout.txt", "wb") as log:
        proc = subprocess.Popen(argv, stdout=log, stderr=subprocess.STDOUT)
        rss_kb = None
        if hasattr(os, "wait4"):
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
            rss_kb = usage.ru_maxrss // (1024 if sys.platform == "darwin" else 1)
        else:
            proc.wait()
    result = {"argv": argv, "returncode": proc.returncode, "wall_s": round(time.time() - start, 2),
              "peak_rss_kb": rss_kb}
    record.write_text(json.dumps(result, indent=1) + "\n")
    if proc.returncode != 0:
        say(f"   FAILED ({proc.returncode}): see {workdir / 'stdout.txt'}")
    return result


def tools(args):
    return {"test": args.star, "ref": args.ref}


def selected(names, only):
    return [n for n in names if not only or n in only]


def index(args):
    data = args.data
    for name in selected(GENOMES, args.only):
        folder, overhang, sa_bits, extra = GENOMES[name]
        for tool, exe in tools(args).items():
            d = data / "idx" / f"{tool}_{name}"
            argv = [exe, "--runMode", "genomeGenerate", "--runThreadN", str(args.threads),
                    "--genomeDir", str(d), "--genomeFastaFiles", str(data / folder / "genome.fa"),
                    "--sjdbGTFfile", str(data / folder / "genes.gtf"), "--sjdbOverhang", str(overhang),
                    "--genomeSAindexNbases", str(sa_bits),
                    "--outFileNamePrefix", str(data / "idx" / f"{tool}_{name}.log") + os.sep, *extra]
            say(f"== index {name} ({tool})")
            run_logged(argv, data / "idx" / f"{tool}_{name}.log", data / "idx" / f"{tool}_{name}.json")


def run(args):
    data = args.data
    for name in selected(CONFIGS, args.only):
        genome, config_args, *test_only = CONFIGS[name]
        for tool, exe in tools(args).items():
            out = data / "out" / f"{tool}_{name}"
            argv = [exe, "--runThreadN", str(args.threads), "--genomeDir", str(data / "idx" / f"{tool}_{genome}"),
                    "--outFileNamePrefix", str(out) + os.sep,
                    *(a.replace("{data}", str(data)) for a in config_args),
                    *(test_only[0] if test_only and (tool == "test" or args.ref_star_cross) else [])]
            say(f"== run {name} ({tool})")
            run_logged(argv, out, out / "run.json")


# ---------------------------------------------------------------- compare

def bam_open(path):
    """BGZF is a series of gzip members: gzip reads it as one stream."""
    stream = gzip.open(path, "rb")
    if stream.read(4) != b"BAM\1":
        raise ValueError(f"{path}: not a BAM file")
    (length,) = struct.unpack("<i", stream.read(4))
    text = stream.read(length).decode().rstrip("\0")
    (count,) = struct.unpack("<i", stream.read(4))
    refs = []
    for _ in range(count):
        (length,) = struct.unpack("<i", stream.read(4))
        name = stream.read(length).rstrip(b"\0").decode()
        refs.append((name, struct.unpack("<i", stream.read(4))[0]))
    return stream, text, refs


def bam_header(path):
    stream, text, refs = bam_open(path)
    stream.close()
    return refs, [x for x in text.splitlines() if x.startswith(("@HD", "@SQ"))]


def bam_records(path):
    """Raw BAM records (block_size removed), in file order."""
    stream, _, _ = bam_open(path)
    with stream:
        out = []
        read = stream.read
        while True:
            size = read(4)
            if not size:
                return out
            (n,) = struct.unpack("<i", size)
            rec = read(n)
            if len(rec) != n:
                raise ValueError(f"{path}: truncated record")
            out.append(rec)


def bam_name(rec):
    return rec[32:32 + rec[8] - 1].decode()


def bam_to_sam(rec, refs):
    """One raw BAM record as a SAM line (for showing differences)."""
    ref_id, pos, l_name, mapq, _, n_cigar, flag, l_seq, next_id, next_pos, tlen = \
        struct.unpack("<iiBBHHHiiii", rec[:32])
    p = 32 + l_name
    cigar = "".join(f"{c >> 4}{'MIDNSHP=X'[c & 15]}" for c in struct.unpack(f"<{n_cigar}I", rec[p:p + 4 * n_cigar]))
    p += 4 * n_cigar
    seq = "".join("=ACMGRSVTWYHKDBN"[(rec[p + i // 2] >> (4 * (1 - i % 2))) & 15] for i in range(l_seq))
    p += (l_seq + 1) // 2 + l_seq
    tags = []
    sizes = {"c": "b", "C": "B", "s": "h", "S": "H", "i": "i", "I": "I", "f": "f"}
    while p < len(rec):
        tag, kind = rec[p:p + 2].decode(), chr(rec[p + 2])
        p += 3
        if kind == "A":
            tags.append(f"{tag}:A:{chr(rec[p])}")
            p += 1
        elif kind in "ZH":
            end = rec.index(b"\0", p)
            tags.append(f"{tag}:{kind}:{rec[p:end].decode()}")
            p = end + 1
        elif kind == "B":
            sub, n = chr(rec[p]), struct.unpack("<i", rec[p + 1:p + 5])[0]
            fmt = sizes[sub]
            vals = struct.unpack(f"<{n}{fmt}", rec[p + 5:p + 5 + n * struct.calcsize(fmt)])
            tags.append(f"{tag}:B:{sub}," + ",".join(map(str, vals)))
            p += 5 + n * struct.calcsize(fmt)
        else:
            fmt = sizes[kind]
            (val,) = struct.unpack(f"<{fmt}", rec[p:p + struct.calcsize(fmt)])
            tags.append(f"{tag}:{'f' if kind == 'f' else 'i'}:{val}")
            p += struct.calcsize(fmt)
    name = lambda i: "*" if i < 0 else refs[i][0]
    rnext = "*" if next_id < 0 else "=" if next_id == ref_id else name(next_id)
    return "\t".join([bam_name(rec), str(flag), name(ref_id), str(pos + 1), str(mapq), cigar or "*",
                      rnext, str(next_pos + 1), str(tlen), seq or "*", "*", *tags])


def without_primary_flag(rec):
    (flag,) = struct.unpack_from("<H", rec, 14)
    return rec[:14] + struct.pack("<H", flag & ~0x100) + rec[16:]


def by_read(records, name):
    groups = collections.defaultdict(collections.Counter)
    for r in records:
        groups[name(r)][r] += 1
    return groups


def compare_records(ra, rb, name, show, describe):
    """Multiset of records per read. Returns (verdict, text, example lines)."""
    if sorted(ra) == sorted(rb):
        return "IDENTICAL" if ra == rb else "SAME-SET", f"records {len(ra)}/{len(rb)}", []
    ga, gb = by_read(ra, name), by_read(rb, name)
    differ = sorted(q for q in ga.keys() | gb.keys() if ga.get(q) != gb.get(q))
    same = sum(sum((ga[q] & gb[q]).values()) for q in ga.keys() & gb.keys())
    examples = []
    for q in differ[:show]:
        examples += [f"      ref  {describe(r)}" for r in sorted(gb.get(q, {}))]
        examples += [f"      test {describe(r)}" for r in sorted(ga.get(q, {}))]
    return "DIFFER", (f"records {len(ra)}/{len(rb)}, shared {same}; reads {len(ga.keys() | gb.keys())}, "
                      f"differing {len(differ)}"), examples


def lines(path, drop_comments=False):
    text = Path(path).read_text().splitlines()
    if drop_comments:  # Chimeric.out.junction ends with "# <version> <command line>"
        text = [x for x in text if not x.startswith("#") or x.startswith("# Nreads")]
    return text


def compare_lines(la, lb):
    if la == lb:
        return "IDENTICAL", f"lines {len(la)}"
    ca, cb = collections.Counter(la), collections.Counter(lb)
    shared = sum((ca & cb).values())
    return ("SAME-SET" if ca == cb else "DIFFER"), f"lines {len(la)}/{len(lb)}, shared {shared}"


def final_fields(path):
    fields = {}
    for x in Path(path).read_text().splitlines():
        if "|" in x:
            k, v = (s.strip() for s in x.split("|", 1))
            if k not in FINAL_SKIP:
                fields[k] = v
    return fields


def walk(d):
    return {p.relative_to(d).as_posix() for p in Path(d).rglob("*") if p.is_file()}


class Report:
    def __init__(self, show, known=None):
        self.show, self.text, self.rows = show, [], []
        self.known = KNOWN if known is None else known

    def line(self, s=""):
        self.text.append(s)
        print(s, flush=True)

    def check(self, config, item, verdict, detail, examples=()):
        why = self.known.get((config, item)) or self.known.get(("*", item))
        if verdict in ("DIFFER", "MISSING") and why:
            verdict = "EXPLAINED"
        self.rows.append({"config": config, "item": item, "verdict": verdict, "detail": detail})
        self.line(f"   {item}: {verdict} ({detail})" + (f" -- {why}" if verdict == "EXPLAINED" and why else ""))
        for x in examples:
            self.line(x)


def timing(record):
    try:
        r = json.loads(Path(record).read_text())
    except (OSError, ValueError):
        return "n/a"
    rss = f", {r['peak_rss_kb'] / 1024:.0f} MB" if r.get("peak_rss_kb") else ""
    return f"{r['wall_s']:.1f} s{rss}" + (f", EXIT {r['returncode']}" if r["returncode"] else "")


def packed_data_equal(a, b, word_bits):
    """SA is a packed array of L words of word_bits bits, stored in (L-1)*word_bits/8+8 bytes.
    The bits after the last word are padding that upstream STAR does not clear (STAR-Cross
    writes zeros); compare everything before them. Returns (equal, padding_differs)."""
    if len(a) != len(b):
        return False, False
    n = len(a)
    words = [L for L in range(max(1, (n - 8) * 8 // word_bits - 2), (n - 8) * 8 // word_bits + 3)
             if (L - 1) * word_bits // 8 + 8 == n]
    if len(words) != 1:
        return a == b, False
    used = words[0] * word_bits
    full, rest = divmod(used, 8)
    mask = (1 << rest) - 1
    equal = a[:full] == b[:full] and (not rest or (a[full] & mask) == (b[full] & mask))
    return equal, a != b


def sa_word_bits(index_dir):
    found = re.findall(r"GstrandBit=(\d+)", (index_dir / "Log.out").read_text(errors="replace"))
    return int(found[-1]) + 1 if found else None


def compare_index(rep, data, name):
    a, b = data / "idx" / f"test_{name}", data / "idx" / f"ref_{name}"
    rep.line(f"== index {name}: test {timing(str(a) + '.json')}; ref {timing(str(b) + '.json')}")
    fa, fb = walk(a) - INDEX_SKIP, walk(b) - INDEX_SKIP
    differ, padding = [], False
    for f in sorted(fa & fb):
        ba, bb = (a / f).read_bytes(), (b / f).read_bytes()
        if ba == bb:
            continue
        bits = sa_word_bits(b) if f == "SA" else None
        if bits:
            equal, padding = packed_data_equal(ba, bb, bits)
            if equal:
                continue
        differ.append(f)
    missing = sorted(fa ^ fb)
    verdict = "IDENTICAL" if not differ and not missing and fa else "DIFFER"
    rep.check(f"index:{name}", "files", verdict, f"{len(fa & fb) - len(differ)}/{len(fb)} identical"
              + (f"; differ: {' '.join(differ)}" if differ else "")
              + (f"; only in one: {' '.join(missing)}" if missing else "")
              + ("; SA padding bits after the last suffix differ (upstream leaves them uncleared)"
                 if padding else ""))


def compare_run(rep, data, name):
    a, b = data / "out" / f"test_{name}", data / "out" / f"ref_{name}"
    rep.line(f"== {name}: test {timing(a / 'run.json')}; ref {timing(b / 'run.json')}")
    for d, tool in ((a, "test"), (b, "ref")):
        try:
            rc = json.loads((d / "run.json").read_text())["returncode"]
        except (OSError, ValueError, KeyError):
            rc = None
        if rc != 0:
            rep.check(name, f"{tool} exit", "DIFFER", f"exit code {rc}")
    fa, fb = walk(a) - RUN_SKIP, walk(b) - RUN_SKIP
    fa = {f for f in fa if not f.startswith("_STAR")}
    fb = {f for f in fb if not f.startswith("_STAR")}
    if fa != fb:
        rep.check(name, "output files", "DIFFER", "only test: " + " ".join(sorted(fa - fb))
                  + "; only ref: " + " ".join(sorted(fb - fa)))
    for f in BAMS:
        if f not in fb:
            continue
        if f not in fa:
            rep.check(name, f, "MISSING", "not written by test")
            continue
        ha, hb = bam_header(a / f), bam_header(b / f)
        if ha != hb:
            rep.check(name, f + " header", "DIFFER", "@HD/@SQ or reference list")
        refs = hb[0]
        ra, rb = bam_records(a / f), bam_records(b / f)
        verdict, detail, ex = compare_records(ra, rb, bam_name, rep.show, lambda r: bam_to_sam(r, refs))
        if "sortedByCoord" in f and verdict != "DIFFER":
            verdict = "IDENTICAL" if ra == rb else "SAME-SET"
            detail += ", same order" if ra == rb else ", order differs"
        if f == "Aligned.toTranscriptome.out.bam" and verdict == "DIFFER":
            v2, d2, _ = compare_records([without_primary_flag(r) for r in ra],
                                        [without_primary_flag(r) for r in rb], bam_name, 0, None)
            if v2 != "DIFFER":
                verdict, detail, ex = "EXPLAINED", f"{detail}; ignoring 0x100: {v2}", []
                detail += f" -- {TR_PRIMARY}"
        rep.check(name, f, verdict, detail, ex)
        del ra, rb
    if "Aligned.out.sam" in fb:
        if "Aligned.out.sam" not in fa:
            rep.check(name, "Aligned.out.sam", "MISSING", "not written by test")
        else:
            la = [x for x in lines(a / "Aligned.out.sam") if not x.startswith("@")]
            lb = [x for x in lines(b / "Aligned.out.sam") if not x.startswith("@")]
            ha = [x for x in lines(a / "Aligned.out.sam") if x.startswith(("@HD", "@SQ"))]
            hb = [x for x in lines(b / "Aligned.out.sam") if x.startswith(("@HD", "@SQ"))]
            if ha != hb:
                rep.check(name, "Aligned.out.sam header", "DIFFER", "@HD/@SQ lines")
            verdict, detail, ex = compare_records(la, lb, lambda x: x.split("\t", 1)[0], rep.show, str)
            rep.check(name, "Aligned.out.sam", verdict, detail, ex)
    for f in TABLES:
        if f in fb:
            if f not in fa:
                rep.check(name, f, "MISSING", "not written by test")
                continue
            drop = f == "Chimeric.out.junction"
            la, lb = lines(a / f, drop), lines(b / f, drop)
            verdict, detail = compare_lines(la, lb)
            if drop and verdict == "SAME-SET":
                verdict = "IDENTICAL"  # compared as a set: multithreaded output order is not fixed
                detail += ", as a set"
            ca, cb = collections.Counter(la), collections.Counter(lb)
            ex = [f"      ref  {x}" for x in sorted((cb - ca).elements())[:rep.show]]
            ex += [f"      test {x}" for x in sorted((ca - cb).elements())[:rep.show]]
            rep.check(name, f, verdict, detail, ex if verdict == "DIFFER" else [])
    if "Log.final.out" in fb and "Log.final.out" in fa:
        la, lb = final_fields(a / "Log.final.out"), final_fields(b / "Log.final.out")
        diff = [k for k in sorted(la.keys() | lb.keys()) if la.get(k) != lb.get(k)]
        for k in diff:
            rep.check(name, f"Log.final.out {k}", "DIFFER", f"{la.get(k)} vs {lb.get(k)} (test vs ref)")
        if not diff:
            rep.check(name, "Log.final.out", "IDENTICAL", f"{len(lb)} fields")
        if lb.get("Number of input reads") == "0":
            rep.check(name, "input", "DIFFER", "ref read 0 reads")
    solo = sorted(f for f in fb if f.startswith("Solo.out/"))
    if solo:
        differ = [f for f in solo if f in fa and (a / f).read_bytes() != (b / f).read_bytes()]
        for f in differ:
            verdict, detail = compare_lines(lines(a / f), lines(b / f))
            rep.check(name, f, "DIFFER", detail)
        rep.check(name, "Solo.out", "DIFFER" if differ else "IDENTICAL",
                  f"{len(solo) - len(differ)}/{len(solo)} files identical")


def compare(args):
    data = args.data
    rep = Report(args.show, {} if args.ref_star_cross else None)
    rep.line(f"# STAR-Cross parity suite\n\ntest: {args.star}\nref:  {args.ref}"
             f"{' (STAR-Cross)' if args.ref_star_cross else ''}\nthreads: {args.threads}\n")
    for name in selected(GENOMES, args.only):
        compare_index(rep, data, name)
    for name in selected(CONFIGS, args.only):
        compare_run(rep, data, name)
    counts = collections.Counter(r["verdict"] for r in rep.rows)
    rep.line("\n" + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    (data / "report.txt").write_text("\n".join(rep.text) + "\n")
    (data / "report.json").write_text(json.dumps(rep.rows, indent=1) + "\n")
    say(f"report: {data / 'report.txt'}")
    if counts["DIFFER"] or counts["MISSING"]:
        sys.exit(1)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stages", nargs="*", metavar="STAGE", help="fetch, index, run, compare (default: all)")
    p.add_argument("--data", required=True, type=Path, help="data and output directory")
    p.add_argument("--star", help="STAR-Cross binary under test")
    p.add_argument("--ref", help="reference binary: upstream STAR 2.7.11b or an earlier STAR-Cross")
    p.add_argument("--ref-star-cross", action="store_true",
                   help="the reference is a STAR-Cross build: give it STAR-Cross-only arguments and do not "
                        "apply the explanations of differences from upstream")
    p.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 1))
    p.add_argument("--only", type=lambda s: set(s.split(",")), help="genomes and configurations to use")
    p.add_argument("--yeast-full", action="store_true",
                   help="sample yeast reads from all of ERR12389696 (3.2 GB) instead of its first 2M pairs")
    p.add_argument("--show", type=int, default=3, help="differing reads or lines to print per check")
    args = p.parse_args()
    all_stages = ["fetch", "index", "run", "compare"]
    stages = args.stages or all_stages
    if set(stages) - set(all_stages):
        p.error(f"unknown stage: {' '.join(sorted(set(stages) - set(all_stages)))}")
    if {"index", "run"} & set(stages) and not (args.star and args.ref):
        p.error("index and run need --star and --ref")
    if args.only and args.only - GENOMES.keys() - CONFIGS.keys():
        p.error(f"unknown --only names: {' '.join(sorted(args.only - GENOMES.keys() - CONFIGS.keys()))}")
    args.data = args.data.resolve()
    for attr in ("star", "ref"):  # Windows cannot launch a relative path written with '/'
        if getattr(args, attr):
            setattr(args, attr, str(Path(getattr(args, attr)).resolve(strict=True)))
    for stage in stages:
        say(f"### {stage}")
        globals()[stage](args)


if __name__ == "__main__":
    main()
