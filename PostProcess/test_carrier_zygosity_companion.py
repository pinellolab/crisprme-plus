"""``PostProcess/carrier_zygosity_companion.py`` -- the zygosity the enumerator keeps.

The companion exists because ``observed_haplotypes`` computed each carrier's copy count
and discarded it: ``_per_sample_variant_sets`` folds identical slots together ("two
identical slots (hom) => one set"), which is right for the haplotype and wrong for the
zygosity. What is pinned here:

  * A COPY COUNT OF 2 IS HOMOZYGOUS FOR THIS HAPLOTYPE, and the split is pre-computed so
    a reader needs no parsing.
  * AN EMPTY COLLECTION WRITES NOTHING. A file of zero rows would read as "no haplotype
    has a homozygous carrier"; an empty collection means the run resolved no phased
    haplotype, which is a different fact.
  * ZERO COPIES IS NOT A CARRIER. A row saying someone carries it zero times would be
    read as a carrier.
  * The identity key is the phase companion's, so both join the report the same way.
"""

import io
import os
import shutil
import sys
import tempfile
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import carrier_zygosity_companion as zc  # noqa: E402
import phase_confirmation_companion as pc  # noqa: E402


class TestTheSummary(unittest.TestCase):

    def test_two_copies_is_homozygous(self):
        cell, hom, het = zc.summarise({"NA00001": 2})
        self.assertEqual((cell, hom, het), ("NA00001:2", 1, 0))

    def test_one_copy_is_heterozygous(self):
        cell, hom, het = zc.summarise({"NA00001": 1})
        self.assertEqual((cell, hom, het), ("NA00001:1", 0, 1))

    def test_the_split_is_precomputed(self):
        _cell, hom, het = zc.summarise({"A": 2, "B": 1, "C": 2, "D": 1, "E": 1})
        self.assertEqual((hom, het), (2, 3))

    def test_the_cell_is_sorted_so_two_runs_agree(self):
        cell, _h, _t = zc.summarise({"B": 1, "A": 2})
        self.assertEqual(cell, "A:2,B:1")

    def test_zero_copies_is_not_a_carrier(self):
        """A row saying someone carries it zero times would be read as a carrier."""
        cell, hom, het = zc.summarise({"A": 0, "B": 1})
        self.assertEqual((cell, hom, het), ("B:1", 0, 1))

    def test_no_carriers_at_all_reads_na_not_blank(self):
        self.assertEqual(zc.summarise({})[0], "NA")
        self.assertEqual(zc.summarise(None)[0], "NA")


class TestTheWriter(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="zygcomp_")
        self.addCleanup(shutil.rmtree, self.dir, True)
        self.path = os.path.join(self.dir, "out.tsv")

    def _rec(self, **kw):
        base = {"Chromosome": "chr1", "Position": "100", "Direction": "+",
                "crRNA": "GUIDE", "DNA": "ACGT", "SNP": "chr1_100_A_C",
                "Carrier_copies": "NA00001:2", "N_homozygous": "1",
                "N_heterozygous": "0"}
        base.update(kw)
        return base

    def _read(self):
        with io.open(self.path, encoding="utf-8") as fh:
            lines = [l.rstrip("\n") for l in fh]
        body = [l for l in lines if not l.startswith("#")]
        return lines, body[0].split("\t"), [l.split("\t") for l in body[1:]]

    def test_an_empty_collection_writes_no_file(self):
        """Zero rows would read as 'no haplotype has a homozygous carrier'."""
        self.assertEqual(zc.write_companion(self.path, []), 0)
        self.assertFalse(os.path.exists(self.path))

    def test_a_row_round_trips(self):
        self.assertEqual(zc.write_companion(self.path, [self._rec()]), 1)
        _all, header, body = self._read()
        self.assertEqual(header, list(zc.COLUMNS))
        self.assertEqual(dict(zip(header, body[0]))["Carrier_copies"], "NA00001:2")

    def test_a_missing_field_reads_na_not_blank(self):
        rec = self._rec()
        del rec["N_homozygous"]
        zc.write_companion(self.path, [rec])
        _all, header, body = self._read()
        self.assertEqual(dict(zip(header, body[0]))["N_homozygous"], "NA")

    def test_no_cell_is_ever_blank(self):
        zc.write_companion(self.path, [self._rec(Carrier_copies="", SNP="")])
        _all, header, body = self._read()
        self.assertFalse([c for c in body[0] if c == ""])

    def test_the_header_says_absence_means_not_resolvable(self):
        """The one thing a reader could get badly wrong: taking a missing site for a
        site with no homozygous carriers."""
        zc.write_companion(self.path, [self._rec()])
        all_lines, _h, _b = self._read()
        head = "\n".join(l for l in all_lines if l.startswith("#"))
        self.assertIn("not resolvable", head)
        self.assertIn("NOT 'no homozygous carriers'", head)

    def test_the_header_says_zygosity_is_never_ranked(self):
        zc.write_companion(self.path, [self._rec()])
        all_lines, _h, _b = self._read()
        head = "\n".join(l for l in all_lines if l.startswith("#"))
        self.assertIn("NEVER RANKED", head)

    def test_it_joins_on_the_same_key_as_the_phase_companion(self):
        """Both companions describe the same off-target, so a reader joins them to the
        report with one expression. A key that drifted would silently pair the wrong
        rows."""
        # The phase companion declares its columns as one tab-joined header string,
        # not a tuple -- read it as it is written rather than assuming a shape.
        phase_header = pc.COMPANION_HEADER.lstrip("#").split("\t")
        for col in zc.IDENTITY:
            self.assertIn(col, phase_header,
                          "%s is not in the phase companion's key; the two would join "
                          "the report differently and pair the wrong rows" % col)


if __name__ == "__main__":
    unittest.main(verbosity=2)
