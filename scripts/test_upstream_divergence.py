#!/usr/bin/env python3
"""CLI regressions for upstream STAR bugs listed in scverse/rustar-aligner DIVERGENCE.md.

  multigene_all       --soloUMIfiltering MultiGeneUMI_All drops a UMI seen in two genes (§1.2)
  complex_homopolymer CB_UMI_Complex rejects poly-C/G/T UMIs, not only poly-A (§1.6)
  chimeric_no_overlap old chimeric detection rejects a junction with no exon overlap (§1.9)
  cr4_fixed_clip      CellRanger4 with --clip5pNbases aligns the bases its records describe (§1.7)
  twopass_stream      --twopassMode Basic refuses read files that can be read only once (§4.6)
  damaged_index       an index cut short or with broken chromosome tables is refused (§4.10)
  literal_file_names  --readFilesCommand gets read file names literally, $ and quotes included (§4.7)
  blank_lines         blank lines may end a read file; reads after one fail the run (§4.8)
  mate_names          mates whose names differ fail the run, apart from a mate suffix (§4.9)
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
import tempfile

from fixture_process import run_fixture

COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def fastq(path, sequences):
    path.write_text(''.join(f'@r{i}\n{s}\n+\n{"I"*len(s)}\n' for i, s in enumerate(sequences)))


def matrix(output, feature='Gene'):
    """{(gene, cell): count} from the raw UniqueFeatures matrix."""
    rows = [s.split() for s in (output / 'Solo.out' / feature / 'raw' / 'matrix.mtx').read_text().splitlines()
            if not s.startswith('%')][1:]
    return {(int(g), int(c)): int(float(v)) for g, c, v in rows}


def barcode_stats(output):
    return {k: int(v) for k, v in (s.split() for s in (output / 'Solo.out' / 'Barcodes.stats').read_text().splitlines())}


class Fixture:
    def __init__(self, star, root):
        self.star, self.root = star, root

    def run(self, name, options, expect_success=True):
        output = self.root / name
        output.mkdir()
        command = [str(self.star), *map(str, options), '--outFileNamePrefix', str(output) + '/']
        (output / 'command.json').write_text(json.dumps(command, indent=2))
        result = run_fixture(command, output / 'console.log')
        if expect_success:
            assert result.returncode == 0, result.stdout
        return output, result

    def index(self, name, chromosomes, gtf_lines, overhang):
        fasta = self.root / f'{name}.fa'
        fasta.write_text(''.join(f'>{c}\n{s}\n' for c, s in chromosomes.items()))
        gtf = self.root / f'{name}.gtf'
        gtf.write_text(''.join(gtf_lines))
        index = self.root / f'index-{name}'
        index.mkdir()
        self.run(f'generate-{name}', ['--runMode', 'genomeGenerate', '--runThreadN', 1, '--genomeDir', index,
                 '--genomeFastaFiles', fasta, '--sjdbGTFfile', gtf, '--sjdbOverhang', overhang,
                 '--genomeSAindexNbases', 4, '--genomeChrBinNbits', 10])
        return index


def exon(chrom, start, end, gene):
    return f'{chrom}\ttest\texon\t{start}\t{end}\t.\t+\t.\tgene_id "{gene}"; transcript_id "{gene}";\n'


def solo_fixture(fx, rng):
    """Index with genes g1 and g2, a read from each gene, and a one-barcode whitelist."""
    genome = ''.join(rng.choices('ACGT', k=20000))
    index = fx.index('solo', {'chr1': genome}, [exon('chr1', 101, 400, 'g1'), exon('chr1', 501, 800, 'g2')], 79)
    whitelist = fx.root / 'whitelist.txt'
    whitelist.write_text('ACGTCGTAGCTAGCTA\n')
    return index, genome[150:230], genome[550:630], 'ACGTCGTAGCTAGCTA', whitelist


def check_multigene(fx, solo):
    index, g1, g2, cb, whitelist = solo
    # UMI shared by g1 (2 reads) and g2 (1 read); one single-gene UMI per gene.
    # MultiGeneUMI keeps the shared UMI for g1 (the gene with most reads); MultiGeneUMI_All drops it from both.
    shared, only1, only2 = 'ACCAGTTGCAAG', 'GATTCGACATGC', 'TGCGATCCAGTA'
    cdna, bar = fx.root / 'multigene-cdna.fq', fx.root / 'multigene-barcode.fq'
    fastq(cdna, [g1, g1, g2, g1, g2])
    fastq(bar, [cb + u for u in (shared, shared, shared, only1, only2)])
    expected = {'-': {(1, 1): 2, (2, 1): 2}, 'MultiGeneUMI': {(1, 1): 2, (2, 1): 1},
                'MultiGeneUMI_All': {(1, 1): 1, (2, 1): 1}}
    for mode, counts in expected.items():
        output, _ = fx.run(f'multigene-{mode}', ['--genomeDir', index, '--readFilesIn', cdna, bar, '--runThreadN', 1,
            '--soloType', 'CB_UMI_Simple', '--soloCBwhitelist', whitelist, '--soloCBstart', 1, '--soloCBlen', 16,
            '--soloUMIstart', 17, '--soloUMIlen', 12, '--soloBarcodeReadLength', 0, '--soloCellFilter', 'None',
            '--soloUMIfiltering', mode, '--soloUMIdedup', 'Exact', '--outSAMtype', 'None'])
        assert matrix(output) == counts, (mode, matrix(output))
    return {'g1': 1, 'g2': 1}


def check_homopolymer(fx, solo):
    index, g1, _, cb, whitelist = solo
    # Homopolymer UMIs: every base, not only A, must be rejected; Complex must match Simple.
    umis = ['A'*12, 'C'*12, 'G'*12, 'T'*12, 'GATTCGACATGC']
    cdna, bar = fx.root / 'homopolymer-cdna.fq', fx.root / 'homopolymer-barcode.fq'
    fastq(cdna, [g1] * len(umis))
    fastq(bar, [cb + u for u in umis])
    layouts = {'Simple': ['--soloType', 'CB_UMI_Simple', '--soloCBstart', 1, '--soloCBlen', 16,
                          '--soloUMIstart', 17, '--soloUMIlen', 12, '--soloBarcodeReadLength', 0],
               'Complex': ['--soloType', 'CB_UMI_Complex', '--soloCBposition', '0_0_0_15',
                           '--soloUMIposition', '0_16_0_27', '--soloCBmatchWLtype', 'Exact']}
    for layout, options in layouts.items():
        output, _ = fx.run(f'homopolymer-{layout}', ['--genomeDir', index, '--readFilesIn', cdna, bar,
            '--runThreadN', 1, *options, '--soloCBwhitelist', whitelist, '--soloCellFilter', 'None',
            '--soloUMIdedup', 'Exact', '--outSAMtype', 'None'])
        stats = barcode_stats(output)
        assert stats['noUMIhomopolymer'] == 4, (layout, stats)
        assert matrix(output) == {(1, 1): 1}, (layout, matrix(output))
    return {'noUMIhomopolymer': 4, 'count': 1}


def check_chimeric(fx, rng):
    """A chimera whose junction exons do not overlap in the read (jRmax clamped to 0).

    Read = P[0:40] + Y[0:60]. chrA holds P-intron-X2 and chrB Q-intron-Y with Q[20:40]==P[20:40] and
    X2[0:30]==Y[0:30], so the best alignment is Q[20:40]+Y (read 20-99) and its partner is P+X2[0:30]
    (read 0-69). The partner's last exon starts at read 40, where the best alignment's first exon ends:
    shifting the junction there made the second segment's length wrap and STAR crash.
    """
    rand = lambda n: ''.join(rng.choices('ACGT', k=n))
    intron = lambda: 'GT' + rand(196) + 'AG'
    p, x2_tail, q_head, y = rand(40), rand(30), rand(20), rand(100)
    x2, q = y[:30] + x2_tail, q_head + p[20:]
    gtf = [exon('chrA', 101, 140, 'A'), exon('chrA', 341, 400, 'A'),
           exon('chrB', 101, 140, 'B'), exon('chrB', 341, 440, 'B')]
    index = fx.index('chimeric', {'chrA': rand(100) + p + intron() + x2 + rand(100),
                                  'chrB': rand(100) + q + intron() + y + rand(100)}, gtf, 99)
    read = p + y[:60]
    reads = fx.root / 'chimeric.fq'
    fastq(reads, [read, read.translate(COMPLEMENT)[::-1]])
    # junctions expected per run; the non-legacy multimapping path trims to other exons and finds one per read
    expected = {'old': 0, 'old-overhang0': 0, 'old-overhang1': 0,
                'mult-legacy-overhang0': 0, 'mult-overhang0': 2}
    options = {'old': [], 'old-overhang0': ['--chimJunctionOverhangMin', 0],
               'old-overhang1': ['--chimJunctionOverhangMin', 1],
               'mult-legacy-overhang0': ['--chimMultimapNmax', 10, '--chimJunctionOverhangMin', 0, '--legacy', 'True'],
               'mult-overhang0': ['--chimMultimapNmax', 10, '--chimJunctionOverhangMin', 0]}
    for name, extra in options.items():
        output, _ = fx.run(f'chimeric-{name}', ['--genomeDir', index, '--readFilesIn', reads, '--runThreadN', 1,
            '--chimSegmentMin', 12, '--chimOutType', 'Junctions', '--outSAMtype', 'SAM', *extra])
        junctions = [s.split('\t') for s in (output / 'Chimeric.out.junction').read_text().splitlines()
                     if s and not s.startswith(('#', 'chr_donorA'))]
        for row in junctions:  # every reported segment lies within the 100-base read
            for cigar in (row[11], row[13]):
                assert sum(int(n) for n in re.findall(r'(\d+)[MSI]', cigar)) == 100, (name, row)
        assert len(junctions) == expected[name], (name, junctions)
        sam = [s.split('\t') for s in (output / 'Aligned.out.sam').read_text().splitlines() if not s.startswith('@')]
        assert [r[5] for r in sam] == ['20S20M200N60M'] * 2, (name, sam)
    return expected


def input_reads(output):
    return next(int(s.split('|')[1]) for s in (output / 'Log.final.out').read_text().splitlines()
                if 'Number of input reads' in s)


def check_input_files(fx, rng):
    genome = ''.join(rng.choices('ACGT', k=20000))
    index = fx.index('input', {'chr1': genome}, [exon('chr1', 101, 400, 'g1')], 79)
    records = lambda names: b''.join(
        f'@{n}\n{genome[p:p+80]}\n+\n{"I"*80}\n'.encode() for n, p in
        ((n, rng.randrange(0, len(genome) - 80)) for n in names))
    reads = lambda first, n, suffix='': records(f'r{i}{suffix}' for i in range(first, first + n))
    # cmd.exe has cat only where Git or Cygwin put it on PATH; type prints one file the same way
    cat = 'type' if os.name == 'nt' else 'cat'

    def run(name, files, extra=(), success=True):
        paths = []
        for mate in files:
            names = []
            for i, (file_name, data) in enumerate(mate):
                path = fx.root / f'{name}-in' / file_name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)
                names.append(str(path))
            paths.append(','.join(names))
        output, result = fx.run(name, ['--genomeDir', index, '--readFilesIn', *paths, '--runThreadN', 1,
                                       '--outSAMtype', 'None', *extra], expect_success=success)
        if not success:
            assert result.returncode == 104, (name, result.returncode, result.stdout)
        return output, result

    found = {}
    # a " cannot be tested: STAR's parameter parser (ParameterInfo.h) ends a quoted value there
    literal = "literal $HOME `id` $(echo x) %PATH% 'q.fq"
    output, _ = run('literal-fastq', [[(literal, reads(0, 20))]], ['--readFilesCommand', cat])
    found['fastq'] = input_reads(output)
    sam = ''.join(f'r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{genome[i*90:i*90+80]}\t{"I"*80}\n' for i in range(20))
    output, _ = run('literal-sam', [[(literal.replace('.fq', '.sam'), ('@CO\tx\n' + sam).encode())]],
                    ['--readFilesCommand', cat, '--readFilesType', 'SAM', 'SE'])
    found['sam'] = input_reads(output)
    assert found == {'fastq': 20, 'sam': 20}, found

    # a blank line may only end a file; otherwise the reads after it would be lost
    _, result = run('blank-middle', [[('a.fq', reads(0, 50) + b'\n' + reads(50, 50))]], success=False)
    assert 'blank line is followed by more reads' in result.stdout, result.stdout
    _, result = run('blank-spaces-middle', [[('a.fq', reads(0, 50) + b'  \t\n' + reads(50, 50))]], success=False)
    assert 'blank line is followed by more reads' in result.stdout, result.stdout
    output, _ = run('blank-end-of-first-file', [[('a.fq', reads(0, 50) + b'\n\n'), ('b.fq', reads(50, 50))]],
                    ['--readFilesCommand', cat])
    found['two_files'] = input_reads(output)
    output, _ = run('blank-crlf-end', [[('a.fq', reads(0, 50) + b'\r\n')]])
    found['crlf_end'] = input_reads(output)
    output, _ = run('blank-end-of-mate2-only', [[('a1.fq', reads(0, 30, '/1')), ('b1.fq', reads(30, 30, '/1'))],
                                                [('a2.fq', reads(0, 30, '/2') + b'\n'), ('b2.fq', reads(30, 30, '/2'))]],
                    ['--readFilesCommand', cat])
    found['mate2_blank_end'] = input_reads(output)
    assert found['two_files'] == 100 and found['crlf_end'] == 50 and found['mate2_blank_end'] == 60, found

    # mates out of step would align as wrong pairs
    _, result = run('mates-out-of-step', [[('1.fq', reads(0, 20, '/1'))], [('2.fq', reads(1, 20, '/2'))]], success=False)
    assert 'the names of mate 1 and mate 2 of read # 1 differ' in result.stdout, result.stdout
    _, result = run('mates-number-is-read', [[('1.fq', records(['SRR1.1']))], [('2.fq', records(['SRR1.2']))]],
                    success=False)
    pairs = {}
    for name, (s1, s2) in {'slash': ('/1', '/2'), 'underscore': ('_1', '_2'), 'dotR': ('.R1', '.R2'),
                            'sra': ('.1', '.2'), 'none': ('', ''),
                            # only the comment differs, as in 10x/CASAVA (with trailing spaces) and SRA dumps
                            'casava': (' 1:N:0:AACGTTCC+GGAGTACT  ', ' 2:N:0:AACGTTCC+GGAGTACT  '),
                            'sra_length': (' length=28', ' length=91'), 'sra_comment': (' 1/1', ' 1/2')}.items():
        prefix = 'SRR1.5' if name == 'sra' else 'r'
        output, _ = run(f'mates-{name}', [[('1.fq', records(f'{prefix}{i}{s1}' for i in range(10)))],
                                          [('2.fq', records(f'{prefix}{i}{s2}' for i in range(10)))]])
        pairs[name] = input_reads(output)
    assert set(pairs.values()) == {10}, pairs
    return {**found, 'paired_suffixes': sorted(pairs)}


def sam_mismatches(genome, row):
    """Mismatches of a SAM record's aligned bases against the genome, from POS, CIGAR and SEQ alone."""
    pos, seq, mismatches = int(row[3]) - 1, row[9], 0
    for length, op in ((int(n), op) for n, op in re.findall(r'(\d+)([MIDNS])', row[5])):
        if op == 'M':
            mismatches += sum(a != b for a, b in zip(seq[:length], genome[pos:pos + length]))
        if op in 'MIS':
            seq = seq[length:]
        if op in 'MDN':
            pos += length
    return mismatches


def check_cr4_fixed_clip(fx, rng):
    """STAR counted CellRanger4's --clip5pNbases bases as clipped but left them in the read: it aligned
    them, lost as many at the 3' end, and wrote records whose SEQ is shifted against POS. Clipping N bases
    must equal mapping reads already cut by N, TSO included."""
    genome = ''.join(rng.choices('ACGT', k=20000))
    index = fx.index('cr4', {'chr1': genome}, [exon('chr1', 101, 19900, 'g1')], 90)
    tso = 'AAGCAGTGGTATCAACGCAGAGTACATGGG'
    cdna, cut, barcode = (fx.root / f'cr4-{s}.fq' for s in ('cdna', 'cut', 'barcode'))
    inserts = [genome[p:p + 91] for p in (rng.randrange(200, 19700) for _ in range(40))]
    reads = [(tso + s)[:91] if i % 2 else s for i, s in enumerate(inserts)]  # half carry a TSO
    fastq(cdna, reads)
    fastq(cut, [s[5:] for s in reads])
    fastq(barcode, ['ACGTCGTAGCTAGCTA' + ''.join(rng.choices('ACGT', k=12)) for _ in reads])
    whitelist = fx.root / 'cr4-whitelist.txt'
    whitelist.write_text('ACGTCGTAGCTAGCTA\n')
    found, placed = {}, {}
    for name, reads_in, extra in (('no-fixed', cdna, []), ('fixed5', cdna, ['--clip5pNbases', 5]), ('cut5', cut, []),
            ('after-adapter', cdna, ['--clip5pNbases', 5, '--clip5pAfterAdapterNbases', 3])):
        output, _ = fx.run(f'cr4-{name}', ['--genomeDir', index, '--readFilesIn', reads_in, barcode, '--runThreadN', 1,
            '--soloType', 'CB_UMI_Simple', '--soloCBwhitelist', whitelist, '--soloUMIlen', 12,
            '--soloCellFilter', 'None', '--clipAdapterType', 'CellRanger4', '--outSAMtype', 'SAM', *extra])
        rows = [s.split('\t') for s in (output / 'Aligned.out.sam').read_text().splitlines() if not s.startswith('@')]
        mapped = [r for r in rows if r[5] != '*']
        bad = [(r[0], r[3], r[5]) for r in mapped if sam_mismatches(genome, r) != 0]
        assert len(mapped) >= 35 and not bad, (name, len(mapped), bad[:5])
        found[name] = len(mapped)
        placed[name] = [(*r[:4], re.sub(r'\d+S', '', r[5])) for r in mapped]
    assert placed['fixed5'] == placed['cut5'], [p for p in zip(placed['fixed5'], placed['cut5']) if p[0] != p[1]][:5]
    return found


def check_twopass_stream(fx):
    """STAR's 2nd pass opens the read files again: a FIFO hung forever, <(...) gave 0 reads with exit 0."""
    reads = fx.root / 'twopass.fq'
    fastq(reads, ['ACGT' * 20] * 4)
    index = fx.root / 'index-input'
    cat = 'type' if os.name == 'nt' else 'cat'
    fx.run('twopass-command', ['--genomeDir', index, '--readFilesIn', reads, '--readFilesCommand', cat,
                               '--twopassMode', 'Basic', '--runThreadN', 1, '--outSAMtype', 'None'])
    found = {'command': 'mapped'}
    if hasattr(os, 'mkfifo'):
        fifo = fx.root / 'twopass.fifo'
        os.mkfifo(fifo)
        output = fx.root / 'twopass-fifo'
        output.mkdir()
        # nothing writes to the FIFO: the run must refuse it before opening it, or it hangs
        result = run_fixture([str(fx.star), '--genomeDir', str(index), '--readFilesIn', str(fifo),
                              '--twopassMode', 'Basic', '--runThreadN', '1', '--outSAMtype', 'None',
                              '--outFileNamePrefix', str(output) + '/'], output / 'console.log', timeout=60)
        assert result.returncode == 104 and 'not a regular file' in result.stdout, (result.returncode, result.stdout)
        found['fifo'] = 104
    return found


def check_damaged_index(fx):
    """A truncated or malformed index file must exit 105 instead of loading."""
    index = fx.root / 'index-input'
    reads = fx.root / 'twopass.fq'
    def truncate(name, keep):
        return lambda d: (d / name).write_bytes((d / name).read_bytes()[:keep((d / name).stat().st_size)])
    def rewrite(name, edit):
        return lambda d: (d / name).write_text(edit((d / name).read_text()))
    damage = {'none': (lambda d: None, None),
              'sa-40-bytes-short': (truncate('SA', lambda n: n - 40), '/SA is damaged'),
              'sa-half': (truncate('SA', lambda n: n // 2), '/SA is damaged'),
              'saindex-70pc': (truncate('SAindex', lambda n: n * 7 // 10), '/SAindex is damaged'),
              'saindex-header': (truncate('SAindex', lambda n: 4), '/SAindex is damaged'),
              'genome-short': (truncate('Genome', lambda n: n - 1), '/Genome is damaged'),
              'chrlength-text': (rewrite('chrLength.txt', lambda s: 'abc\n'), 'chrLength.txt is damaged'),
              'chrstart-short': (rewrite('chrStart.txt', lambda s: s.splitlines()[0] + '\n'), 'chrStart.txt is damaged')}
    found = {}
    for name, (spoil, message) in damage.items():
        copy = fx.root / f'index-damaged-{name}'
        shutil.copytree(index, copy)
        spoil(copy)
        output = fx.root / f'damaged-{name}'
        output.mkdir()
        result = run_fixture([str(fx.star), '--genomeDir', str(copy), '--readFilesIn', str(reads), '--runThreadN', '1',
                              '--outSAMtype', 'None', '--outFileNamePrefix', str(output) + '/'],
                             output / 'console.log', timeout=60)
        if message is None:
            assert result.returncode == 0, result.stdout
        else:
            assert result.returncode == 105 and message in result.stdout, (name, result.returncode, result.stdout[-600:])
        found[name] = result.returncode
        shutil.rmtree(copy)
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--star', required=True)
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args()
    star = Path(args.star).resolve(strict=True)
    temporary = tempfile.TemporaryDirectory(prefix='star-divergence-') if args.output_dir is None else None
    root = Path(temporary.name) if temporary else args.output_dir.resolve()
    if not temporary:
        root.mkdir(parents=True, exist_ok=False)
    fx = Fixture(star, root)
    solo = solo_fixture(fx, random.Random(5150))
    checks = {'multigene_all': check_multigene(fx, solo), 'complex_homopolymer': check_homopolymer(fx, solo),
              'chimeric_no_overlap': check_chimeric(fx, random.Random(9142)),
              'input_files': check_input_files(fx, random.Random(4171)),
              'cr4_fixed_clip': check_cr4_fixed_clip(fx, random.Random(2718)),
              'twopass_stream': check_twopass_stream(fx),
              'damaged_index': check_damaged_index(fx)}
    (root / 'result.json').write_text(json.dumps({'binary_sha256': hashlib.sha256(star.read_bytes()).hexdigest(),
                                                'checks': checks, 'status': 'PASS'}, indent=2))
    print('PASS:', json.dumps(checks))
    if temporary:
        temporary.cleanup()


if __name__ == '__main__':
    main()
