"""Offline checks of parity_suite.py's sampler, FASTQ pairing and comparison helpers."""
import gzip
import io
import struct
import unittest

import parity_suite as ps


def fastq_gz(names):
    text = "".join(f"@{n}\nACGT\n+\nIIII\n" for n in names).encode()
    return io.BytesIO(gzip.compress(text))


def bam_record(name, flag, ref_id=0, pos=99, cigar=((4, 0),), seq="ACGT", tags=b""):
    rname = name.encode() + b"\0"
    packed_seq = bytes(("=ACMGRSVTWYHKDBN".index(seq[i]) << 4) |
                       ("=ACMGRSVTWYHKDBN".index(seq[i + 1]) if i + 1 < len(seq) else 0)
                       for i in range(0, len(seq), 2))
    fixed = struct.pack("<iiBBHHHiiii", ref_id, pos, len(rname), 255, 0, len(cigar), flag,
                        len(seq), -1, -1, 0)
    ops = b"".join(struct.pack("<I", n << 4 | op) for n, op in cigar)
    return fixed + rname + ops + packed_seq + b"\xff" * len(seq) + tags


class Sampling(unittest.TestCase):
    def test_reservoir_is_seeded_ordered_and_sized(self):
        a = ps.reservoir(range(1000), [10, 100], seed=100)
        b = ps.reservoir(range(1000), [10, 100], seed=100)
        self.assertEqual(a, b)
        self.assertEqual(len(a[10]), 10)
        self.assertEqual(a[100], sorted(a[100]))
        self.assertNotEqual(a[10], list(range(10)))
        with self.assertRaises(ValueError):
            ps.reservoir(range(5), [10], seed=1)

    def test_pairs_stop_at_limit_and_check_mates(self):
        pairs = list(ps.paired(fastq_gz(["r1/1", "r2/1", "r3/1"]), fastq_gz(["r1/2", "r2/2", "r3/2"]), 2))
        self.assertEqual([i for i, _, _ in pairs], [0, 1])
        with self.assertRaises(ValueError):
            list(ps.paired(fastq_gz(["a", "b"]), fastq_gz(["a", "c"]), None))

    def test_truncated_fastq_is_an_error(self):
        broken = io.BytesIO(gzip.compress(b"@r\nACGT\n+\n"))
        with self.assertRaises(ValueError):
            list(ps.fastq_records(broken))


class Comparison(unittest.TestCase):
    def test_bam_record_decodes_to_sam(self):
        rec = bam_record("q1", 99, tags=b"NHC\x01" + b"MDZ4\0")
        self.assertEqual(ps.bam_name(rec), "q1")
        self.assertEqual(ps.bam_to_sam(rec, [("chrI", 1000)]),
                         "q1\t99\tchrI\t100\t255\t4M\t*\t0\t0\tACGT\t*\tNH:i:1\tMD:Z:4")

    def test_primary_flag_is_masked(self):
        rec = bam_record("q", 0x100 | 16)
        self.assertEqual(struct.unpack_from("<H", ps.without_primary_flag(rec), 14)[0], 16)

    def test_records_compare_per_read(self):
        a, b, c = bam_record("x", 0), bam_record("y", 16), bam_record("y", 0)
        self.assertEqual(ps.compare_records([a, b], [a, b], ps.bam_name, 0, None)[0], "IDENTICAL")
        self.assertEqual(ps.compare_records([b, a], [a, b], ps.bam_name, 0, None)[0], "SAME-SET")
        verdict, detail, examples = ps.compare_records([a, b], [a, c], ps.bam_name, 1, lambda r: ps.bam_name(r))
        self.assertEqual(verdict, "DIFFER")
        self.assertIn("differing 1", detail)
        self.assertEqual(examples, ["      ref  y", "      test y"])

    def test_lines_and_known_differences(self):
        self.assertEqual(ps.compare_lines(["a", "b"], ["b", "a"])[0], "SAME-SET")
        self.assertEqual(ps.compare_lines(["a"], ["b"])[0], "DIFFER")
        rep = ps.Report(0)
        rep.line = lambda s="": None
        ps.KNOWN[("cfg", "f")] = "reason"
        try:
            rep.check("cfg", "f", "DIFFER", "")
        finally:
            del ps.KNOWN[("cfg", "f")]
        self.assertEqual(rep.rows[0]["verdict"], "EXPLAINED")

    def test_every_config_uses_a_defined_genome(self):
        self.assertTrue({c[0] for c in ps.CONFIGS.values()} <= ps.GENOMES.keys())
        self.assertTrue({c for c, _ in ps.KNOWN} <= ps.CONFIGS.keys() | {"*"})

    def test_sa_padding_bits_are_ignored_but_data_bits_are_not(self):
        # 3 words of 33 bits: (3-1)*33//8+8 = 16 bytes, data in bits 0..98
        data = bytes(range(12)) + b"\x00" * 4
        self.assertEqual(ps.packed_data_equal(data, data, 33), (True, False))
        padded = bytearray(data)
        padded[12] |= 0xF8  # bits 99..103 are padding
        padded[15] = 0xAB
        self.assertEqual(ps.packed_data_equal(data, bytes(padded), 33), (True, True))
        flipped = bytearray(data)
        flipped[12] ^= 0x04  # bit 98 is the last data bit
        self.assertFalse(ps.packed_data_equal(data, bytes(flipped), 33)[0])


if __name__ == "__main__":
    unittest.main()
