#!/usr/bin/env python3
"""Small real-STAR regression fixtures; no source datasets or third-party Python packages.

Usage: python3 scripts/test_cpu_upstream.py --star-exe /path/to/STAR [--ref-exe /path/to/STAR.before]
Evidence is retained in a unique temporary directory, not in canonical data outputs.
"""
import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
from test_solo_cell_filtering import check_cell_filtering, check_invalid_matrices, check_emptydrops
from fixture_process import run_fixture


def bam_scientific_header(path):
    """Reference IDs/order and scientific header lines; PG invocation is provenance."""
    with gzip.open(path, 'rb') as stream:
        assert stream.read(4)==b'BAM\1'
        length=struct.unpack('<i',stream.read(4))[0]
        assert length>=0
        text=stream.read(length)
        assert len(text)==length
        count=struct.unpack('<i',stream.read(4))[0]
        assert count>=0
        refs=[]
        for _ in range(count):
            length=struct.unpack('<i',stream.read(4))[0]
            assert length>0
            name=stream.read(length)
            assert len(name)==length
            refs.append((name,struct.unpack('<i',stream.read(4))[0]))
        return refs,sorted(line for line in text.decode().splitlines() if line.startswith(('@SQ','@RG','@HD')))


def scientific_final_fields(path):
    """Exclude only known non-scientific job timestamps and mapping speed."""
    fields={}
    excluded={'Started job on','Started mapping on','Finished on','Mapping speed, Million of reads per hour'}
    for line in Path(path).read_text().splitlines():
        if '|' in line:
            key,value=(part.strip() for part in line.split('|',1))
            if key not in excluded:
                assert key not in fields
                fields[key]=value
    assert fields
    return fields


def bam_records(path, in_order=False):
    records = []
    # Stream BGZF members: gzip.decompress on concatenated members repeatedly
    # copies the remaining compressed suffix and is unsuitable for real libraries.
    with gzip.open(path, "rb") as stream:
        assert stream.read(4) == b"BAM\1"
        length = struct.unpack("<i", stream.read(4))[0]
        assert length >= 0 and len(stream.read(length)) == length
        refs = struct.unpack("<i", stream.read(4))[0]
        for _ in range(refs):
            length = struct.unpack("<i", stream.read(4))[0]
            assert length > 0 and len(stream.read(length+4)) == length+4
        while True:
            size_bytes = stream.read(4)
            if not size_bytes:
                break
            size = struct.unpack("<i", size_bytes)[0]
            assert size >= 32
            record = stream.read(size)
            assert len(record) == size
            records.append(record)
    return sorted(records) if not in_order else records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star-exe", required=True)
    parser.add_argument("--ref-exe")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--shared-memory", action="store_true",
                        help="Unix-only: compare real STAR keep/remove/load modes with ordinary loading")
    parser.add_argument("--ipc-helper",
                        help="With --shared-memory: test/star_ipc_sysv (or _posix, matching STAR's backend) "
                             "used to simulate a genome loader that dies before publishing")
    parser.add_argument("--sa-sparse", type=int, default=1,
                        help="Miniature index suffix-array sparsity (exercise sparse seed competition)")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("Thread count must be positive")
    if args.sa_sparse < 1:
        parser.error("Suffix-array sparsity must be positive")
    # Windows CreateProcess cannot launch a relative path written with '/'
    # (e.g. source/build/STAR.exe, as CI passes it); launch absolute paths.
    args.star_exe = str(Path(args.star_exe).resolve(strict=True))
    if args.ref_exe:
        args.ref_exe = str(Path(args.ref_exe).resolve(strict=True))
    root = Path(tempfile.mkdtemp(prefix="star-cpu-regression-"))
    print(f"Evidence retained at: {root}", flush=True)
    checks = []

    def run(label, options, binary=None, valid=True, env=None, expected_code=None):
        out = root / label
        out.mkdir()
        cmd = [binary or args.star_exe, "--runThreadN", str(args.threads), *options,
               "--outFileNamePrefix", str(out) + "/"]
        (out / "command.json").write_text(json.dumps(cmd))
        print(f"Running fixture: {label}", flush=True)
        proc = run_fixture(cmd, out / "console.log", env=env)
        assert (proc.returncode == 0) == valid, (label, proc.returncode, proc.stdout[-3000:])
        if expected_code is not None:
            assert proc.returncode == expected_code, (label, proc.returncode, proc.stdout[-3000:])
        assert "AddressSanitizer" not in proc.stdout and "runtime error:" not in proc.stdout, (label, proc.stdout[-3000:])
        return out

    rng = random.Random(12345)
    sequence = "".join(rng.choices("ACGT", k=20000))
    fasta = root / "reference.fa"
    fasta.write_text(">chr1\n" + sequence + "\n")
    gtf = root / "genes.gtf"
    gtf.write_text('chr1\ttest\texon\t101\t400\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_name "G1"; gene_biotype "protein_coding";\n'
                   'chr1\ttest\texon\t701\t1000\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_name "G1"; gene_biotype "protein_coding";\n'
                   'chr1\ttest\texon\t2001\t2500\t.\t+\t.\tgene_id "g2"; transcript_id "t2"; gene_name "G2";\n')
    genome = root / "genome"
    genome.mkdir()
    run("index", ["--runMode", "genomeGenerate", "--genomeDir", str(genome),
                  "--genomeFastaFiles", str(fasta), "--sjdbGTFfile", str(gtf),
                  "--sjdbOverhang", "49", "--genomeSAindexNbases", "4", "--genomeChrBinNbits", "10",
                  "--genomeSAsparseD", str(args.sa_sparse)])
    common = ["--genomeDir", str(genome)]
    reads = root / "reads.fastq"
    fragments = [sequence[p:p+100] for p in range(100, 9000, 137)]
    fragments += [sequence[350:400] + sequence[700:750], "N" * 100]
    reads.write_text("".join(f"@r{i}\n{s}\n+\n{'I'*len(s)}\n" for i, s in enumerate(fragments)))
    mapped = run("mapped", common + ["--readFilesIn", str(reads), "--outSAMtype", "BAM", "Unsorted",
                                      "--outSAMunmapped", "Within"])
    assert len(bam_records(mapped / "Aligned.out.bam")) == len(fragments)
    checks.append("real miniature genome and mapped/spliced/unmapped BAM")
    for label, settings in (("producer",{"STAR_CHUNK_PIPELINE":"1"}),
                            ("writer",{"STAR_ASYNC_BAM":"1"}),
                            ("combined",{"STAR_CHUNK_PIPELINE":"1","STAR_ASYNC_BAM":"1"})):
        pipeline = run("pipeline-"+label,common + ["--readFilesIn",str(reads),
                       "--outSAMtype","BAM","Unsorted","--outSAMunmapped","Within"],
                       env={**os.environ,**settings})
        assert bam_records(mapped / "Aligned.out.bam")==bam_records(pipeline / "Aligned.out.bam")
        assert bam_scientific_header(mapped / "Aligned.out.bam")==bam_scientific_header(pipeline / "Aligned.out.bam")
        assert scientific_final_fields(mapped / "Log.final.out")==scientific_final_fields(pipeline / "Log.final.out")
        assert (mapped / "SJ.out.tab").read_bytes()==(pipeline / "SJ.out.tab").read_bytes()
    checks.append("bounded input/owning BAM output pipelines separately and together: exact BAM/SJ/logs")
    for ordering in ('Unsorted','PairedKeepInputOrder'):
        options=common+['--readFilesIn',str(reads),'--outSAMtype','SAM','--outSAMorder',ordering,
                        '--outSAMunmapped','Within']
        sync=run('sam-normal-'+ordering,options)
        async_out=run('sam-pipeline-'+ordering,options,
                      env={**os.environ,'STAR_CHUNK_PIPELINE':'1','STAR_ASYNC_SAM':'1'})
        def sam_scientific(out):
            lines=(out/'Aligned.out.sam').read_text().splitlines()
            return [line for line in lines if not line.startswith(('@PG','@CO\tuser command line:'))]
        left,right=sam_scientific(sync),sam_scientific(async_out)
        assert (left==right if ordering=='PairedKeepInputOrder' else sorted(left)==sorted(right))
        assert scientific_final_fields(sync/'Log.final.out')==scientific_final_fields(async_out/'Log.final.out')
    checks.append('owning SAM batches: unordered records and ordered byte sequence preserved')
    for key in ('STAR_CHUNK_PIPELINE','STAR_ASYNC_BAM','STAR_ASYNC_SAM'):
        failed=run('invalid-'+key,common+['--readFilesIn',str(reads),'--outSAMtype','None'],
                   valid=False,env={**os.environ,key:'invalid'})
        assert key+' must be 1 or unset' in (failed/'console.log').read_text()
    if args.threads>1:
        failed=run('pipeline-random-rejected',common+['--readFilesIn',str(reads),
                   '--outMultimapperOrder','Random','--outSAMtype','None'],valid=False,
                   env={**os.environ,'STAR_CHUNK_PIPELINE':'1'})
        assert 'requires one logical worker' in (failed/'console.log').read_text()
    checks.append('experimental switches reject invalid values and unsupported parallel RNG ordering')
    many_reads=root/'multichunk.fastq'
    many_reads.write_text(reads.read_text()*100)
    options=common+['--readFilesIn',str(many_reads),'--limitIObufferSize','1000000','1000000',
                    '--outSAMtype','SAM','--outSAMorder','PairedKeepInputOrder','--outSAMunmapped','Within']
    sync=run('multichunk-ordered-sam-sync',options)
    async_out=run('multichunk-ordered-sam-pipeline',options,
                  env={**os.environ,'STAR_CHUNK_PIPELINE':'1','STAR_ASYNC_SAM':'1'})
    assert sam_scientific(sync)==sam_scientific(async_out)
    checks.append('ordered SAM across multiple chunks retains the exact record sequence')
    two_pass_ordered=run('multichunk-ordered-sam-two-pass',options+['--twopassMode','Basic'])
    def primary_names(out):
        return [line.split('\t',1)[0] for line in sam_scientific(out)
                if not line.startswith('@') and not int(line.split('\t',2)[1])&0x100]
    assert primary_names(sync), 'ordered one-pass SAM has no records'
    assert primary_names(two_pass_ordered)==primary_names(sync), 'two-pass ordered SAM lost or reordered records'
    checks.append('two-pass ordered SAM keeps every read in input order (chunk numbering restarts per pass)')
    for mode,extra in (('ordinary',[]),('two-pass',['--twopassMode','Basic']),
                       ('by-junction',['--outFilterType','BySJout'])):
        options=common+['--readFilesIn',str(many_reads),'--limitIObufferSize','1000000','1000000',
                        '--outSAMtype','BAM','Unsorted','--outSAMunmapped','Within',
                        '--quantMode','TranscriptomeSAM',*extra]
        sync=run('multichunk-sync-'+mode,options)
        async_out=run('multichunk-pipeline-'+mode,options,
                      env={**os.environ,'STAR_CHUNK_PIPELINE':'1','STAR_ASYNC_BAM':'1'})
        for name in ('Aligned.out.bam','Aligned.toTranscriptome.out.bam'):
            assert bam_records(sync/name)==bam_records(async_out/name), (mode,name)
            assert bam_scientific_header(sync/name)==bam_scientific_header(async_out/name)
        assert scientific_final_fields(sync/'Log.final.out')==scientific_final_fields(async_out/'Log.final.out')
        assert (sync/'SJ.out.tab').read_bytes()==(async_out/'SJ.out.tab').read_bytes()
        if mode!='by-junction':  # StitchCore has no BySJout filter; the batched path rejects that mode
            # Restitches every window with the device-port core and aborts on any difference.
            verify=run('multichunk-stitch-verify-'+mode,options,env={**os.environ,'STAR_STITCH_VERIFY':'1'})
            assert bam_records(sync/'Aligned.out.bam')==bam_records(verify/'Aligned.out.bam'), mode
    checks.append('multiple chunks, two-pass and BySJout: BAM/transcriptome/SJ/log equality')
    checks.append('StitchCore restitches every window exactly like the CPU stitcher (STAR_STITCH_VERIFY)')
    added = root / "added-reference.fa"
    novel = "".join(rng.choices("ACGT", k=1000))
    added.write_text(">added\n" + sequence[:5000] + novel + "\n")
    selection_reads = root / "selection.fastq"
    selection_reads.write_bytes(reads.read_bytes() +
        f"@novel\n{novel[100:200]}\n+\n{'I'*100}\n".encode())
    for policy in ("KeepOnlyAddedReferences", "KeepAllAddedReferences"):
        options = common + ["--genomeFastaFiles", str(added), "--readFilesIn", str(selection_reads),
                            "--outSAMfilter", policy, "--outSAMtype", "BAM", "Unsorted",
                            "--outSAMunmapped", "Within"]
        selected = run("selection-" + policy, options)
        records = bam_records(selected / "Aligned.out.bam")
        assert records, "selection fixture must retain records"
        assert any(not (struct.unpack('<I', record[12:16])[0] >> 16) & 4 for record in records)
        # Every mapped output must be on the newly inserted reference.
        assert all(struct.unpack('<i', record[:4])[0] == 1 for record in records
                   if not (struct.unpack('<I', record[12:16])[0] >> 16) & 4)
        # The frozen binary fails both unlimited comparison and prefix-table
        # replacement in insertion. Compare the repaired unlimited path with
        # the existing bounded comparator on this fixture, not a broken oracle.
        bounded = run("bounded-selection-" + policy,
                      options + ["--genomeSuffixLengthMax", "128"])
        assert records == bam_records(bounded / "Aligned.out.bam")
        assert bam_scientific_header(selected / "Aligned.out.bam") == bam_scientific_header(bounded / "Aligned.out.bam")
        assert scientific_final_fields(selected / "Log.final.out") == scientific_final_fields(bounded / "Log.final.out")
        assert (selected / "SJ.out.tab").read_bytes() == (bounded / "SJ.out.tab").read_bytes()
    checks.append("on-the-fly references: both selection policies, independent reference-ID checks, unlimited/bounded equivalence (not frozen-binary qualified)")
    failing_command = root / "failing-producer.py"
    later_reads = root / "later-success.fastq"
    later_reads.write_bytes(reads.read_bytes())
    failing_command.write_text(
        "import sys\nfrom pathlib import Path\n"
        "if Path(sys.argv[-1]).name != 'later-success.fastq':\n    raise SystemExit(23)\n"
        "sys.stdout.buffer.write(Path(sys.argv[-1]).read_bytes())\n", encoding="utf-8")
    command_tmp = tempfile.TemporaryDirectory(prefix="star-producer-", dir="/tmp") if os.name != "nt" else None
    # STAR parses readFilesCommand as tokens, not a shell-quoted argv vector.
    # Windows CI exposes Python on PATH; avoid a space-containing install path.
    producer_python = "python" if os.name == "nt" else sys.executable
    failure_options = common + ["--readFilesIn", str(reads), "--readFilesCommand",
                                producer_python, str(failing_command)]
    if command_tmp:
        failure_options += ["--outTmpDir", str(Path(command_tmp.name) / "failed")]
    failed = run("failed-read-command", failure_options, valid=False, expected_code=104)
    assert "ALL DONE!" not in (failed / "Log.out").read_text()
    assert not (failed / "Log.final.out").exists()
    checks.append("failed readFilesCommand rejects completion rather than a successful empty analysis")
    multi_failure_options = list(failure_options)
    multi_failure_options[multi_failure_options.index("--readFilesIn") + 1] = str(reads) + "," + str(later_reads)
    if command_tmp:
        multi_failure_options[multi_failure_options.index("--outTmpDir") + 1] = str(Path(command_tmp.name) / "failed-multi")
    failed_multi = run("failed-first-read-command", multi_failure_options, valid=False)
    assert "ALL DONE!" not in (failed_multi / "Log.out").read_text()
    assert not (failed_multi / "Log.final.out").exists()
    checks.append("later successful input cannot conceal the first producer failure")
    success_options = list(failure_options)
    success_options[success_options.index("--readFilesIn") + 1] = str(later_reads)
    if command_tmp:
        success_options[success_options.index("--outTmpDir") + 1] = str(Path(command_tmp.name) / "successful")
    success = run("successful-read-command", success_options)
    assert (success / "Log.final.out").exists(), "producer must execute, not fail due to its launcher"
    bounded = run("bounded-read-command", success_options + ["--readMapNumber", "1"])
    assert (bounded / "Log.final.out").exists(), "bounded input consumption remains supported"
    if command_tmp:
        command_tmp.cleanup()
    # Exercise actual destruction after worker join and pass1 index growth,
    # including auxiliary ReadAlign objects sharing the chimeric output stream.
    complement = str.maketrans("ACGTN", "TGCAN")
    mate = root / "paired-mate.fastq"
    mate.write_text("".join(f"@r{i}\n{s.translate(complement)[::-1]}\n+\n{'I'*len(s)}\n"
                            for i, s in enumerate(fragments)))
    vcf = root / "variants.vcf"
    ref = sequence[120]
    alt = next(base for base in "ACGT" if base != ref)
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
                   f"chr1\t121\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0/1\n")
    lifecycle_modes = {
        "two-pass": ["--readFilesIn", str(reads), "--twopassMode", "Basic", "--limitSjdbInsertNsj", "1000"],
        "merged-chimeric": ["--readFilesIn", str(reads), str(mate), "--peOverlapNbasesMin", "10",
                             "--chimSegmentMin", "12", "--chimMultimapNmax", "10", "--chimOutType", "Junctions", "WithinBAM"],
        "wasp": ["--readFilesIn", str(reads), "--varVCFfile", str(vcf), "--waspOutputMode", "SAMtag",
                 "--outSAMattributes", "Standard", "vW"],
    }
    for label, mode in lifecycle_modes.items():
        options = common + mode + ["--outSAMtype", "BAM", "Unsorted", "--outSAMunmapped", "Within"]
        after = run("lifecycle-" + label, options)
        assert bam_records(after / "Aligned.out.bam")
        if args.ref_exe:
            before = run("lifecycle-before-" + label, options, args.ref_exe)
            assert bam_records(before / "Aligned.out.bam") == bam_records(after / "Aligned.out.bam")
            assert scientific_final_fields(before / "Log.final.out") == scientific_final_fields(after / "Log.final.out")
            assert (before / "SJ.out.tab").read_bytes() == (after / "SJ.out.tab").read_bytes()
    checks.append("worker/arena teardown for two-pass, merged paired/chimeric and WASP auxiliary alignments")
    if args.shared_memory:
        # The unique fixture index determines its IPC key. Removal is confined to
        # this index, and finally cleans a failed fixture without touching others.
        try:
            run("shared-load-exit", common + ["--genomeLoad", "LoadAndExit"])
            for mode in ("LoadAndKeep", "LoadAndRemove"):
                shared = run("shared-" + mode, common + ["--genomeLoad", mode,
                             "--readFilesIn", str(reads), "--outSAMtype", "BAM", "Unsorted",
                             "--outSAMunmapped", "Within"])
                assert bam_records(shared / "Aligned.out.bam") == bam_records(mapped / "Aligned.out.bam")
                assert scientific_final_fields(shared / "Log.final.out") == scientific_final_fields(mapped / "Log.final.out")
                assert (shared / "SJ.out.tab").read_bytes() == (mapped / "SJ.out.tab").read_bytes()
            run("shared-reload-exit", common + ["--genomeLoad", "LoadAndExit"])
            run("shared-remove", common + ["--genomeLoad", "Remove"])
            # Jobs that start together on an unloaded genome: one loads, the
            # others wait for it, and the last one to finish removes it.
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=4) as pool:
                concurrent_runs = list(pool.map(
                    lambda i: run(f"shared-concurrent-{i}", common + ["--genomeLoad", "LoadAndRemove",
                                  "--readFilesIn", str(reads), "--outSAMtype", "BAM", "Unsorted",
                                  "--outSAMunmapped", "Within"]),
                    range(4)))
            for shared in concurrent_runs:
                assert bam_records(shared / "Aligned.out.bam") == bam_records(mapped / "Aligned.out.bam")
                assert (shared / "SJ.out.tab").read_bytes() == (mapped / "SJ.out.tab").read_bytes()
            gone = run("shared-concurrent-gone", common + ["--genomeLoad", "Remove"], valid=False)
            assert "Did not find the genome in memory" in (gone / "console.log").read_text(errors="replace")
            if args.ipc_helper:
                # A loader that dies before publishing: the helper creates this
                # genome's segment as STAR's allocator would, then exits. A new
                # job must stop at once instead of waiting for the time-out.
                import ctypes, time
                key = ctypes.c_int32(os.stat(genome).st_ino).value  # STAR's key_t
                ready_r, ready_w = os.pipe()
                done_r, done_w = os.pipe()
                helper = subprocess.Popen([args.ipc_helper, "loader-crash", str(key), str(ready_w), str(done_r), "-1"],
                                          pass_fds=(ready_w, done_r))
                os.close(ready_w); os.close(done_r)
                assert os.read(ready_r, 1) == b"x", "helper did not create the segment"
                os.write(done_w, b"x")
                assert helper.wait(timeout=30) == 0
                os.close(ready_r); os.close(done_w)
                started = time.monotonic()
                dead = run("shared-dead-loader", common + ["--genomeLoad", "LoadAndKeep", "--readFilesIn", str(reads)],
                           valid=False, expected_code=106)
                assert time.monotonic() - started < 60
                assert "exited before it finished" in (dead / "console.log").read_text(errors="replace")
                run("shared-dead-loader-remove", common + ["--genomeLoad", "Remove"])
                checks.append("shared-memory loader that died before publishing: next job fails fast (exit 106), Remove recovers")
            checks.append("shared-memory LoadAndExit/Keep/Remove and explicit Remove: exact BAM, junction and scientific log equivalence")
            checks.append("shared-memory concurrent LoadAndRemove admission: identical outputs, genome removed after the last job")
        finally:
            cleanup = subprocess.run([args.star_exe, *common, "--genomeLoad", "Remove",
                                      "--outFileNamePrefix", str(root / "shared-cleanup")],
                                     capture_output=True, text=True, timeout=30)
            (root / "shared-cleanup.log").write_text(cleanup.stdout + cleanup.stderr)
    if args.ref_exe:
        before = run("before", common + ["--readFilesIn", str(reads), "--outSAMtype", "BAM", "Unsorted",
                                          "--outSAMunmapped", "Within"], args.ref_exe)
        assert bam_records(before / "Aligned.out.bam") == bam_records(mapped / "Aligned.out.bam")
        assert (before / "SJ.out.tab").read_bytes() == (mapped / "SJ.out.tab").read_bytes()
        checks.append("before/after alignment-record and junction equivalence on miniature fixture")
    sorted_options = common + ["--readFilesIn", str(reads), "--outSAMtype", "BAM", "SortedByCoordinate",
                               "--limitBAMsortRAM", "100000000", "--quantMode", "TranscriptomeSAM"]
    sorted_output = run("sorted-transcriptome", sorted_options)
    for artifact in ("Aligned.sortedByCoord.out.bam", "Aligned.toTranscriptome.out.bam"):
        assert bam_records(sorted_output / artifact)
        if args.ref_exe:
            # One reference run serves both coordinate and transcriptome writers.
            if artifact == "Aligned.sortedByCoord.out.bam":
                sorted_before = run("sorted-before", sorted_options, args.ref_exe)
            assert bam_records(sorted_output / artifact) == bam_records(sorted_before / artifact)
    checks.append("coordinate-sorted and transcriptome BAM writers")
    # The preflight accepts equality. Admission must not wait forever at that cap.
    import re
    match = re.search(r"Max memory needed for sorting = (\d+)", (sorted_output / "Log.out").read_text())
    assert match and int(match.group(1)) > 0
    exact_options = list(sorted_options)
    exact_options[exact_options.index("--limitBAMsortRAM") + 1] = match.group(1)
    exact_output = run("sorted-exact-memory-cap", exact_options)
    assert bam_records(exact_output / "Aligned.sortedByCoord.out.bam") == bam_records(sorted_output / "Aligned.sortedByCoord.out.bam")
    checks.append("coordinate sorting at exact preflight memory limit")
    # External sorting with a 1-byte limit: every record is its own run, so the
    # run spill and merge passes carry the whole order. Records must not change.
    external_options = list(sorted_options) + ["--outBAMsortingMethod", "External"]
    external_options[external_options.index("--limitBAMsortRAM") + 1] = "1"
    external_output = run("sorted-external-1-byte", external_options)
    assert bam_records(external_output / "Aligned.sortedByCoord.out.bam", in_order=True) == \
        bam_records(sorted_output / "Aligned.sortedByCoord.out.bam", in_order=True)
    assert bam_scientific_header(external_output / "Aligned.sortedByCoord.out.bam") == bam_scientific_header(sorted_output / "Aligned.sortedByCoord.out.bam")
    assert "External BAM sorting: 1 bytes per sorting thread" in (external_output / "Log.out").read_text()
    checks.append("external coordinate sorting below the size of one record: identical records and header")

    # Force a deferred compressed write failure; opening a file is not proof
    # that BAM flushing/closing succeeded. Never touch a user's output file.
    if Path("/dev/full").exists():
        failed = root/"disk-full"
        failed.mkdir()
        (failed/"Aligned.out.bam").symlink_to("/dev/full")
        command = [args.star_exe, "--runThreadN", str(args.threads), *common,
                   "--readFilesIn", str(reads), "--outSAMtype", "BAM", "Unsorted",
                   "--outFileNamePrefix", str(failed)+"/"]
        (failed/"command.json").write_text(json.dumps(command))
        print("Running fixture: disk-full", flush=True)
        process = run_fixture(command, failed / "console.log")
        assert process.returncode != 0, "Deferred BAM write failure was accepted"
        assert not (failed/"Log.final.out").exists()
        assert "ALL DONE!" not in (failed/"Log.out").read_text()
        checks.append("deferred BAM disk-full error blocks scientific completion")

        # Text outputs are buffered streams: the failure surfaces only when they
        # are flushed or closed, which used to be unchecked.
        text_cases = {
            "SJ.out.tab": ["--outSAMtype", "None"],
            "Aligned.out.sam": ["--outSAMtype", "SAM"],
            "Unmapped.out.mate1": ["--outSAMtype", "None", "--outReadsUnmapped", "Fastx"],
        }
        for artifact, options in text_cases.items():
            failed = root/("disk-full-"+artifact.replace(".", "-"))
            failed.mkdir()
            (failed/artifact).symlink_to("/dev/full")
            command = [args.star_exe, "--runThreadN", str(args.threads), *common,
                       "--readFilesIn", str(reads), *options,
                       "--outFileNamePrefix", str(failed)+"/"]
            (failed/"command.json").write_text(json.dumps(command))
            print(f"Running fixture: disk-full {artifact}", flush=True)
            process = run_fixture(command, failed / "console.log")
            assert process.returncode != 0, f"{artifact} write failure was accepted"
            assert not (failed/"Log.final.out").exists(), artifact
            assert "ALL DONE!" not in (failed/"Log.out").read_text(), artifact
            assert "could not write" in (failed/"Log.out").read_text(), artifact
        checks.append("disk-full SJ.out.tab, SAM and unmapped-read outputs block scientific completion")

    # An output that cannot be created must stop STAR before mapping, not at
    # close time after the whole run. A directory in the file's place, or a
    # prefix whose directory component is a regular file, cannot be opened.
    blocked_prefix_file = root/"prefix-is-a-file"
    blocked_prefix_file.write_text("not a directory\n")
    open_cases = {
        "prefix-is-a-file": (None, ["--outSAMtype", "None"]),
        "Aligned.out.sam": ("Aligned.out.sam", ["--outSAMtype", "SAM"]),
        "Unmapped.out.mate1": ("Unmapped.out.mate1", ["--outSAMtype", "None", "--outReadsUnmapped", "Fastx"]),
        "Log.progress.out": ("Log.progress.out", ["--outSAMtype", "None"]),
        "Chimeric.out.junction": ("Chimeric.out.junction", ["--outSAMtype", "None", "--chimSegmentMin", "12"]),
    }
    for label, (artifact, options) in open_cases.items():
        failed = root/("unopenable-"+label.replace(".", "-"))
        failed.mkdir()
        prefix = str(blocked_prefix_file)+"/out_" if artifact is None else str(failed)+"/"
        if artifact is not None:
            (failed/artifact).mkdir()
        command = [args.star_exe, "--runThreadN", str(args.threads), *common,
                   "--readFilesIn", str(reads), *options, "--outFileNamePrefix", prefix]
        (failed/"command.json").write_text(json.dumps(command))
        print(f"Running fixture: unopenable {label}", flush=True)
        process = run_fixture(command, failed / "console.log")
        assert process.returncode != 0, f"{label}: unopenable output was accepted"
        assert "started mapping" not in process.stdout, f"{label}: STAR mapped before failing"
        if artifact is not None:
            log = (failed/"Log.out").read_text(errors="replace")
            assert "started mapping" not in log, label
            assert "could not create output file" in log and artifact in log, label
            assert not (failed/"Log.final.out").exists(), label
    checks.append("unopenable output prefix, SAM, unmapped-read, progress and chimeric outputs fail before mapping")

    # FASTA uses a distinct input branch; C++20 removed unsafe char* extraction.
    fasta_reads = root / "reads.fasta"
    fasta_reads.write_text("".join(f">r{i} comment\n{s[:50]}\n{s[50:]}\n"
                                 for i, s in enumerate(fragments)))
    fasta_options = common + ["--readFilesIn", str(fasta_reads), "--outSAMtype", "BAM", "Unsorted",
                              "--outSAMunmapped", "Within"]
    fasta_output = run("fasta", fasta_options)
    assert len(bam_records(fasta_output / "Aligned.out.bam")) == len(fragments)
    if args.ref_exe:
        fasta_before = run("fasta-before", fasta_options, args.ref_exe)
        assert bam_records(fasta_output / "Aligned.out.bam") == bam_records(fasta_before / "Aligned.out.bam")
    oversized_fasta = root / "oversized.fasta"
    oversized_fasta.write_text(">" + "A" * 50000 + "\n" + sequence[100:200] + "\n")
    oversized_options = common + ["--readFilesIn", str(oversized_fasta), "--outSAMtype", "None"]
    for label, environment in (("oversized-fasta", None),
                               ("oversized-fasta-pipeline", dict(os.environ, STAR_CHUNK_PIPELINE="1"))):
        failed = run(label, oversized_options, valid=False, env=environment, expected_code=104)
        assert "FASTA header is too long" in (failed / "console.log").read_text()
        assert not (failed / "Log.final.out").exists()
    checks.append("multiline FASTA identity and oversized FASTA header rejection")

    # Distinct indexes on the two mates, CRLF, no comment and short comments.
    mates = [root / "mate1.fastq", root / "mate2.fastq"]
    for m, file in enumerate(mates, 1):
        file.write_bytes("".join(f"@pair{i}{extra}\r\n{'N'*100}\r\n+\r\n{'I'*100}\r\n"
                                for i, extra in enumerate([f" {m}:Y:0:INDEX{m} extra{m}", "", " 1:Y"])).encode())
    for mode in ["Normal", "BySJout"]:
        out = run("header-" + mode, common + ["--readFilesIn", *map(str, mates), "--outReadsUnmapped", "Fastx",
                                             "--outSAMtype", "None", "--outFilterType", mode])
        for m in (1, 2):
            text = (out / f"Unmapped.out.mate{m}").read_text()
            assert f"{m}:Y:0:INDEX{m} extra{m}" in text
            assert f"@pair0 {m-1}:Y:" in text
            assert "1:Y" in text
            assert len(text.splitlines()) == 12
    checks.append("per-mate FASTQ comments, no-comment/short-comment/CRLF, Normal and BySJout")
    oversized_header = root / "oversized-header.fastq"
    oversized_header.write_text("@long " + "A"*50000 + "\n" + "N"*100 + "\n+\n" + "I"*100 + "\n")
    run("oversized-header", common + ["--readFilesIn", str(oversized_header), "--outSAMtype", "None"], valid=False)
    checks.append("oversized preserved FASTQ header rejected before chunk copy")
    small_buffer = run("small-input-buffer", common + ["--readFilesIn", str(reads), str(reads), "--outSAMtype", "None",
                                                      "--limitIObufferSize", "150000", "100000"],
                       valid=False, expected_code=102)
    assert "--limitIObufferSize input buffer 150000 is too small for 2 read end(s)" in (small_buffer / "console.log").read_text()
    checks.append("input buffer smaller than one read per end rejected instead of overrunning the chunk")
    bad_mode = run("unknown-run-mode", ["--runMode", "alignReadz"], valid=False, expected_code=102)
    assert "unknown value of input parameter runMode=alignReadz" in (bad_mode / "console.log").read_text()
    assert "unknown value of input parameter runMode=alignReadz" in (bad_mode / "Log.out").read_text()
    checks.append("unknown --runMode reported on the console and in Log.out with EXIT_CODE_PARAMETER")

    sam = root / "input.sam"
    sam.write_text("@HD\tVN:1.6\nread\t4\t*\t0\t0\t*\t*\t0\t0\t" + sequence[100:200] +
                   "\t" + "I"*100 + "\tXB:B:I,0,4294967295\tXZ:Z:index\n")
    opts = common + ["--readFilesType", "SAM", "SE", "--readFilesIn", str(sam), "--outSAMtype", "BAM", "Unsorted"]
    out = run("sam-B", opts)
    record = bam_records(out / "Aligned.out.bam")[0]
    assert b"XBBI\x02\x00\x00\x00\x00\x00\x00\x00\xff\xff\xff\xff" in record
    assert b"XZZindex\x00" in record
    kept = run("sam-filter", opts + ["--readFilesSAMattrKeep", "XZ"])
    assert b"XBBI" not in bam_records(kept / "Aligned.out.bam")[0]
    for label, tag in [("invalid-B", "XB:B:q,1"), ("oversized-aux", "XZ:Z:" + "A"*12000)]:
        invalid = root / (label + ".sam")
        invalid.write_text(sam.read_text().split("\tXB:")[0] + "\t" + tag + "\n")
        run(label, common + ["--readFilesType", "SAM", "SE", "--readFilesIn", str(invalid),
                             "--outSAMtype", "BAM", "Unsorted"], valid=False)
    checks.append("real SAM-input BAM-output B array, tag whitelist, malformed and oversized rejection")

    # SAM input through --readFilesCommand: the header is read by a separate command run.
    def bam_header_text(path):
        with gzip.open(path, 'rb') as stream:
            assert stream.read(4) == b'BAM\1'
            return stream.read(struct.unpack('<i', stream.read(4))[0]).decode()
    sam_co = root / "input-co.sam"
    # Larger than a pipe buffer, so the header reader stops a command that is still writing.
    record = sam.read_text().split("\n", 1)[1]
    sam_co.write_text("@HD\tVN:1.6\n@CO\tfrom-input\n" +
                      "".join(record.replace("read\t", f"read{i}\t", 1) for i in range(400)))
    assert sam_co.stat().st_size > 65536
    copy_command = root / "copy-producer.py"
    copy_command.write_text("import sys\nfrom pathlib import Path\n"
                            "sys.stdout.buffer.write(Path(sys.argv[-1]).read_bytes())\n", encoding="utf-8")
    sam_tmp = tempfile.TemporaryDirectory(prefix="star-sam-", dir="/tmp") if os.name != "nt" else None
    sam_cmd = common + ["--readFilesType", "SAM", "SE", "--readFilesIn", str(sam_co), "--outSAMtype", "BAM", "Unsorted"]
    def with_command(script, tmp_name):
        options = sam_cmd + ["--readFilesCommand", producer_python, str(script)]
        return options + (["--outTmpDir", str(Path(sam_tmp.name) / tmp_name)] if sam_tmp else [])
    direct = run("sam-co-direct", sam_cmd)
    piped = run("sam-co-command", with_command(copy_command, "copy"))
    assert bam_records(piped / "Aligned.out.bam") == bam_records(direct / "Aligned.out.bam")
    assert bam_scientific_header(piped / "Aligned.out.bam") == bam_scientific_header(direct / "Aligned.out.bam")
    assert "@CO\tfrom-input" in bam_header_text(piped / "Aligned.out.bam")
    failed = run("sam-co-command-failed", with_command(failing_command, "failed"), valid=False, expected_code=104)
    assert "ALL DONE!" not in (failed / "Log.out").read_text()
    if os.name != "nt":  # the header command's exit status is collected before mapping starts
        assert "readFilesCommand failed while reading the SAM header" in (failed / "console.log").read_text()
        assert "exit code 23" in (failed / "console.log").read_text()
    else:
        # Windows runs the read command and then the header command synchronously:
        # fail only the second call so the header status check itself is exercised.
        once_command = root / "once-producer.py"
        once_command.write_text("import sys\nfrom pathlib import Path\n"
                                "mark = Path(sys.argv[0]).with_suffix('.ran')\n"
                                "if mark.exists():\n    raise SystemExit(23)\n"
                                "mark.write_text('1')\n"
                                "sys.stdout.buffer.write(Path(sys.argv[-1]).read_bytes())\n", encoding="utf-8")
        header_failed = run("sam-co-header-failed", with_command(once_command, "header"), valid=False, expected_code=104)
        assert "readFilesCommand failed while reading the SAM header" in (header_failed / "console.log").read_text()
        assert "exit code 23" in (header_failed / "console.log").read_text()
    if sam_tmp:
        sam_tmp.cleanup()
    checks.append("SAM input via readFilesCommand: header and records match direct input; a header command stopped "
                  "early is not a failure; a failing header command stops the run with its exit code")

    whitelist = root / "whitelist.txt"
    whitelist.write_text("ACGTACGT\n")
    cdna = root / "cdna.fastq"
    barcode = root / "barcode.fastq"
    cdna.write_text("@cell\n" + sequence[120:170] + "\n+\n" + "I"*50 + "\n")
    # A homopolymer UMI is filtered by default and would make every matrix empty.
    barcode.write_text("@cell\nACGTACGTACGT\n+\nIIIIIIIIIIII\n")
    solo_features = ("Gene", "GeneFull", "GeneFull_ExonOverIntron", "GeneFull_Ex50pAS", "Velocyto")
    solo = common + ["--readFilesIn", str(cdna), str(barcode), "--soloType", "CB_UMI_Simple",
                     "--soloCBwhitelist", str(whitelist), "--soloCBlen", "8", "--soloUMIstart", "9",
                     "--soloUMIlen", "4", "--soloCellFilter", "None", "--outSAMtype", "None",
                     "--soloFeatures", *solo_features]
    default = run("solo-default", solo)
    # CB/UB tags are added while sorted bins are written; External must add the same.
    solo_sorted = solo[:solo.index("--outSAMtype")] + solo[solo.index("--outSAMtype") + 2:] + [
        "--outSAMtype", "BAM", "SortedByCoordinate", "--outSAMattributes", "NH", "HI", "CB", "UB",
        "--limitBAMsortRAM", "100000000"]
    solo_in_memory = run("solo-sorted-in-memory", solo_sorted)
    solo_external = run("solo-sorted-external", solo_sorted[:-1] + ["1", "--outBAMsortingMethod", "External"])
    solo_records = bam_records(solo_in_memory / "Aligned.sortedByCoord.out.bam", in_order=True)
    assert solo_records and all(b"CBZ" in r and b"UBZ" in r for r in solo_records), "CB/UB tags missing"
    assert bam_records(solo_external / "Aligned.sortedByCoord.out.bam", in_order=True) == solo_records
    checks.append("external coordinate sorting adds the same CB/UB tags")
    biotype = run("solo-biotype", solo + ["--soloOutFormatFeaturesGeneField3", "+"])
    two = run("solo-two-column", solo + ["--soloOutFormatFeaturesGeneField3", "-"])
    default_features = (default / "Solo.out/Gene/raw/features.tsv").read_text()
    gene_matrix = (default / "Solo.out/Gene/raw/matrix.mtx").read_text().splitlines()
    gene_rows = [line.split() for line in gene_matrix if line and not line.startswith("%")]
    assert int(gene_rows[0][2]) > 0 and sum(int(row[2]) for row in gene_rows[1:]) > 0
    checks.append("non-homopolymer UMI yields positive gene counts, not vacuous empty-matrix equivalence")
    assert "Gene Expression" in default_features
    assert "protein_coding" in (biotype / "Solo.out/Gene/raw/features.tsv").read_text()
    assert "MissingGeneType" in (biotype / "Solo.out/Gene/raw/features.tsv").read_text()
    assert all(len(line.split("\t")) == 2 for line in (two / "Solo.out/Gene/raw/features.tsv").read_text().splitlines())
    checks.append("biotype opt-in, missing biotype sentinel, unchanged default and two-column features")
    velocity = default / "Solo.out/Velocyto/raw"
    assert all((velocity / name).is_file() for name in ("spliced.mtx", "unspliced.mtx", "ambiguous.mtx"))
    checks.append("native Velocity always emits all three required raw layers")
    spliced_cdna = root / "spliced-cdna.fastq"
    spliced_barcode = root / "spliced-barcode.fastq"
    junction_read = sequence[350:400] + sequence[700:750]  # exon 1 end + exon 2 start of g1
    spliced_cdna.write_text("".join(f"@sj{i}\n{junction_read}\n+\n{'I'*100}\n" for i in range(2)))
    spliced_barcode.write_text("".join(f"@sj{i}\nACGTACGT{umi}\n+\nIIIIIIIIIIII\n" for i, umi in enumerate(("ACGT", "TGCA"))))
    solo_sj = run("solo-sj", common + ["--readFilesIn", str(spliced_cdna), str(spliced_barcode), "--soloType",
                                       "CB_UMI_Simple", "--soloCBwhitelist", str(whitelist), "--soloCBlen", "8",
                                       "--soloUMIstart", "9", "--soloUMIlen", "4", "--soloCellFilter", "None",
                                       "--outSAMtype", "None", "--soloFeatures", "SJ"])
    sj_features = (solo_sj / "Solo.out/SJ/raw/features.tsv").read_text().splitlines()
    sj_rows = [line.split() for line in (solo_sj / "Solo.out/SJ/raw/matrix.mtx").read_text().splitlines()
               if line and not line.startswith("%")]
    assert sj_features and int(sj_rows[0][0]) == len(sj_features), (sj_rows[0], len(sj_features))
    assert sj_rows[1:] and all(1 <= int(row[0]) <= len(sj_features) for row in sj_rows[1:])
    assert sum(int(row[2]) for row in sj_rows[1:]) == 2
    checks.append("Solo SJ matrix declares one row per junction feature (count arrays sized after junction load)")
    if args.ref_exe:
        solo_before = run("solo-before", solo, args.ref_exe)
        for feature in solo_features:
            folder = default / "Solo.out" / feature / "raw"
            artifacts = list(folder.glob("*.mtx")) + list(folder.glob("*.tsv"))
            assert artifacts, feature
            for path in artifacts:
                relative = path.relative_to(default)
                assert path.read_bytes() == (solo_before / relative).read_bytes(), str(relative)
        checks.append("Gene/GeneFull/Velocity integer matrices and axes match reference on tiny fixture")

    # CellRanger4 5' adapter (TSO) and 3' polyA clipping: exact, mutated and
    # truncated adapters exercise every branch of the clipping thresholds.
    cr4_rng = random.Random(91)
    tso = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
    cr4_cdna, cr4_barcode = [], []
    for i in range(600):
        start = cr4_rng.choice((100, 700, 2000)) + cr4_rng.randrange(0, 200)
        insert = sequence[start:start + 91]
        kind = i % 5
        if kind in (0, 1, 2):
            adapter = tso[cr4_rng.randrange(0, 20):] if kind == 2 else tso
            if kind == 1:
                adapter = "".join(c if cr4_rng.random() > 0.1 else cr4_rng.choice("ACGT") for c in adapter)
            insert = (adapter + insert)[:91]
        elif kind == 3:
            insert = insert[:91 - 30] + "A" * 30
        cr4_cdna.append(f"@r{i}\n{insert}\n+\n{'I' * len(insert)}\n")
        umi = "".join(cr4_rng.choices("ACGT", k=4))
        cr4_barcode.append(f"@r{i}\nACGTACGT{umi}\n+\nIIIIIIIIIIII\n")
    cr4_cdna_file, cr4_barcode_file = root / "cr4-cdna.fastq", root / "cr4-barcode.fastq"
    cr4_cdna_file.write_text("".join(cr4_cdna))
    cr4_barcode_file.write_text("".join(cr4_barcode))
    cr4_options = common + ["--readFilesIn", str(cr4_cdna_file), str(cr4_barcode_file), "--soloType", "CB_UMI_Simple",
                            "--soloCBwhitelist", str(whitelist), "--soloCBlen", "8", "--soloUMIstart", "9",
                            "--soloUMIlen", "4", "--soloCellFilter", "None", "--soloFeatures", "Gene",
                            "--clipAdapterType", "CellRanger4", "--outSAMtype", "BAM", "Unsorted"]
    cr4 = run("cr4-clip", cr4_options)
    assert bam_records(cr4 / "Aligned.out.bam")
    if args.ref_exe:
        cr4_before = run("cr4-clip-before", cr4_options, args.ref_exe)
        assert bam_records(cr4 / "Aligned.out.bam") == bam_records(cr4_before / "Aligned.out.bam")
        for name in ("matrix.mtx", "barcodes.tsv", "features.tsv"):
            relative = Path("Solo.out/Gene/raw") / name
            assert (cr4 / relative).read_bytes() == (cr4_before / relative).read_bytes(), str(relative)
    checks.append("CellRanger4 adapter/polyA clipping: BAM records and Gene matrix" +
                  (" match reference" if args.ref_exe else " produced"))
    smartseq_reads = root / "smartseq-duplicates.fastq"
    smartseq_reads.write_text(cdna.read_text() * 2)
    manifest = root / "smartseq.tsv"
    manifest.write_text(f"{cdna}\t-\tCELL1\n{smartseq_reads}\t-\tCELL2\n")
    smartseq_mate = root / "smartseq-mate.fastq"
    smartseq_mate.write_text("@cell\n" + sequence[220:270].translate(complement)[::-1] + "\n+\n" + "I"*50 + "\n")
    smartseq_duplicate_mate = root / "smartseq-duplicate-mate.fastq"
    smartseq_duplicate_mate.write_text(smartseq_mate.read_text() * 2)
    paired_manifest = root / "smartseq-paired.tsv"
    paired_manifest.write_text(f"{cdna}\t{smartseq_mate}\tCELL1\n{smartseq_reads}\t{smartseq_duplicate_mate}\tCELL2\n")
    # WSL evidence may live on NTFS, which cannot host POSIX FIFOs.
    smart_tmp = tempfile.TemporaryDirectory(prefix="star-smartseq-", dir="/tmp") if os.name != "nt" else None
    for layout, dedup, counts in (("single", "Exact", (1, 1)), ("single", "NoDedup", (1, 2)),
                                  ("paired", "Exact", (1, 1)), ("paired", "NoDedup", (1, 2))):
        smart_options = common + ["--readFilesManifest", str(paired_manifest if layout=="paired" else manifest),
                                  "--soloType", "SmartSeq", "--soloUMIdedup", dedup,
                                  "--soloStrand", "Unstranded", "--soloCellFilter", "None",
                                  "--soloFeatures", "Gene", "GeneFull", "--outSAMtype", "None"]
        if smart_tmp:
            smart_options += ["--outTmpDir", str(Path(smart_tmp.name) / (layout + dedup))]
        smart = run("smartseq-" + layout + dedup, smart_options)
        for feature in ("Gene", "GeneFull"):
            raw = smart / "Solo.out" / feature / "raw"
            assert (raw / "barcodes.tsv").read_text().splitlines() == ["CELL1", "CELL2"]
            lines = [line for line in (raw / "matrix.mtx").read_text().splitlines()
                     if line and not line.startswith("%")]
            assert tuple(map(int, lines[0].split())) == (2, 2, 2)
            assert sorted(tuple(map(int, line.split())) for line in lines[1:]) == [
                (1, 1, counts[0]), (1, 2, counts[1])]
        # Historical native Windows multi-file preprocessing drops input/files'
        # cell markers. Use the hand-computed oracle there, not that broken path.
        if args.ref_exe and os.name != "nt":
            before_smart = run("smartseq-before-" + layout + dedup, smart_options, args.ref_exe)
            for path in (smart / "Solo.out").rglob("*"):
                if path.is_file() and path.suffix in (".mtx", ".tsv"):
                    assert path.read_bytes() == (before_smart / path.relative_to(smart)).read_bytes()
        checks.append(f"two-cell {layout} SmartSeq {dedup}: positive hand-computed Gene/GeneFull counts and axes")
    if smart_tmp:
        smart_tmp.cleanup()
    print("Running fixtures: standalone cell filtering", flush=True)
    checks.extend(check_cell_filtering(args.star_exe, root / "cell-filtering"))
    checks.extend(check_invalid_matrices(args.star_exe, root / "invalid-matrices"))
    checks.extend(check_emptydrops(args.star_exe, root / "emptydrops"))
    cluster_file = root / "clusters.tsv"
    cluster_file.write_text("ACGTACGT 1\n")
    transcript_options = common + ["--readFilesIn", str(cdna), str(barcode), "--soloType", "CB_UMI_Simple",
                                  "--soloCBwhitelist", str(whitelist), "--soloCBlen", "8", "--soloUMIstart", "9",
                                  "--soloUMIlen", "4", "--soloCellFilter", "None", "--outSAMtype", "None",
                                  "--soloFeatures", "Transcript3p"]
    transcript = run("transcript3p-valid", transcript_options + ["--soloClusterCBfile", str(cluster_file)])
    lines = [line for line in (transcript / "Solo.out/Transcript3p/matrix.mtx").read_text().splitlines()
             if line and not line.startswith("%")]
    assert tuple(map(int, lines[0].split())) == (2, 1, 1)
    entries = [(int(g), int(c), float(n)) for g, c, n in (line.split() for line in lines[1:])]
    assert entries == [(1, 1, 1.0)] and all(math.isfinite(n) for _, _, n in entries)
    checks.append("Transcript3p alone: nonzero finite hand-computed transcript count without implicit Gene output")
    for label, contents, diagnostic in (
            ("absent", "AAAAAAAA 1\n", "no cluster barcode matches"),
            ("empty", "", "no cluster barcode matches"),
            ("zero", "ACGTACGT 0\n", "cluster indices must be positive"),
            ("truncated", "ACGTACGT\n", "cluster indices must be positive"),
            ("conflicting", "ACGTACGT 1\nACGTACGT 2\n", "conflicting clusters")):
        cluster_file.write_text(contents)
        failed = run("transcript3p-" + label, transcript_options + ["--soloClusterCBfile", str(cluster_file)], valid=False)
        assert diagnostic in (failed / "console.log").read_text(), label
    checks.append("Transcript3p cluster failures are explicit, not silent zero/invalid matrices")
    missing_cluster = run("transcript3p-missing-cluster", transcript_options, valid=False)
    assert "requires barcode-based input" in (missing_cluster / "console.log").read_text()
    cluster_file.write_text("ACGTACGT 1\n")
    no_signal = root / "transcript3p-unmapped.fastq"
    no_signal.write_text("@cell\n" + "N"*50 + "\n+\n" + "I"*50 + "\n")
    no_signal_options = transcript_options.copy()
    no_signal_options[no_signal_options.index(str(cdna))] = str(no_signal)
    failed = run("transcript3p-no-signal", no_signal_options + ["--soloClusterCBfile", str(cluster_file)], valid=False)
    assert "no usable uniquely mapped reads" in (failed / "console.log").read_text()
    checks.append("Transcript3p missing prerequisites / zero signal rejected without non-finite output")
    result = {"checks": checks, "binary_sha256": hashlib.sha256(Path(args.star_exe).read_bytes()).hexdigest(),
              "threads": args.threads,
              "reference_sha256": hashlib.sha256(Path(args.ref_exe).read_bytes()).hexdigest() if args.ref_exe else None}
    (root / "result.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
