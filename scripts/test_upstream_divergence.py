#!/usr/bin/env python3
"""CLI regressions for upstream STAR bugs listed in scverse/rustar-aligner DIVERGENCE.md.

  multigene_all       --soloUMIfiltering MultiGeneUMI_All drops a UMI seen in two genes (§1.2)
  complex_homopolymer CB_UMI_Complex rejects poly-C/G/T UMIs, not only poly-A (§1.6)
  chimeric_no_overlap old chimeric detection rejects a junction with no exon overlap (§1.9)
"""
import argparse
import hashlib
import json
from pathlib import Path
import random
import re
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
              'chimeric_no_overlap': check_chimeric(fx, random.Random(9142))}
    (root / 'result.json').write_text(json.dumps({'binary_sha256': hashlib.sha256(star.read_bytes()).hexdigest(),
                                                'checks': checks, 'status': 'PASS'}, indent=2))
    print('PASS:', json.dumps(checks))
    if temporary:
        temporary.cleanup()


if __name__ == '__main__':
    main()
