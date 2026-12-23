import unittest

from gwflow_hmftools_redux.preflight import check_headers

SQ = "@SQ\tSN:chr21\tLN:1000"
RG = "@RG\tID:lane1\tSM:Case-01"
HEADER = f"{SQ}\n{RG}"


class HeaderTests(unittest.TestCase):
    def test_subset_and_optional_checksums(self):
        for reference, cram in [("", ""), ("\tM5:abc", ""), ("", "\tM5:abc"), ("\tM5:ABC", "\tM5:abc")]:
            check_headers(f"{SQ}{reference}\tUR:file:one\n@SQ\tSN:chrX\tLN:5",
                          f"{SQ}{cram}\tUR:file:two\n{RG}\n@RG\tID:lane2\tSM:Case-01", "Case-01")

    def test_chromosome_spelling_including_unused_contigs(self):
        for bad, expected in [("1", "chr1"), ("21", "chr21"), ("X", "chrX"), ("Y", "chrY"),
                              ("MT", "chrM"), ("M", "chrM"), ("chrMT", "chrM")]:
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, f"{expected}.*'{bad}'"):
                check_headers(f"{SQ}\n@SQ\tSN:{bad}\tLN:2", HEADER, "Case-01")

    def test_every_contig_must_match(self):
        for extra, error in [("@SQ\tSN:chr2\tLN:5", "chr2"), (SQ, "duplicate")]:
            with self.assertRaisesRegex(ValueError, error):
                check_headers(SQ, HEADER + "\n" + extra, "Case-01")
        with self.assertRaisesRegex(ValueError, "LN"):
            check_headers(SQ.replace("1000", "999"), HEADER, "Case-01")
        with self.assertRaisesRegex(ValueError, "M5"):
            check_headers(SQ + "\tM5:abc", SQ + "\tM5:def\n" + RG, "Case-01")
        for dictionary, header in [("", HEADER), (SQ, RG)]:
            with self.assertRaisesRegex(ValueError, "@SQ"):
                check_headers(dictionary, header, "Case-01")

    def test_each_read_group_must_match_exactly(self):
        for header in (SQ, HEADER + "\n@RG\tID:lane2", HEADER + "\n@RG\tID:lane2\tSM:case-01"):
            with self.assertRaisesRegex(ValueError, "@RG"):
                check_headers(SQ, header, "Case-01")
