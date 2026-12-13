"""Identity resolution and value parsing. Run: python -m pytest tests (or python -m unittest discover tests)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from bioont.resolve import parse_value, standardize  # noqa: E402


class Standardize(unittest.TestCase):
    def key(self, smi):
        return standardize(smi)[0]

    def test_salt_and_parent_share_a_key(self):
        self.assertEqual(self.key("CCN"), self.key("CCN.Cl"))
        self.assertEqual(self.key("CCN"), self.key("CC[NH3+].[Cl-]"))

    def test_kekulized_and_aromatic_share_a_key(self):
        self.assertEqual(self.key("c1ccccc1O"), self.key("C1=CC=CC=C1O"))

    def test_charged_acid_is_neutralized(self):
        self.assertEqual(self.key("CC(=O)O"), self.key("CC(=O)[O-].[Na+]"))

    def test_stereo_is_kept(self):
        self.assertNotEqual(self.key("C[C@H](N)C(=O)O"), self.key("C[C@@H](N)C(=O)O"))

    def test_bad_input_gives_a_reason(self):
        self.assertEqual(standardize(""), (None, "no structure"))
        self.assertEqual(standardize(None), (None, "no structure"))
        self.assertEqual(standardize("not_a_smiles"), (None, "unparseable SMILES"))

    def test_extra_text_after_smiles_is_ignored(self):
        self.assertEqual(self.key("CCO |c:1|"), self.key("CCO"))


class ParseValue(unittest.TestCase):
    def test_qualifiers(self):
        self.assertEqual(parse_value("0.5"), ("=", 0.5))
        self.assertEqual(parse_value("> 10.0"), (">", 10.0))
        self.assertEqual(parse_value("<=0.01"), ("<=", 0.01))
        self.assertEqual(parse_value(3), ("=", 3.0))

    def test_inactive_ceiling(self):
        self.assertEqual(parse_value(99, inactive_ceiling=99), (">", 99.0))
        self.assertEqual(parse_value("98", inactive_ceiling=99), ("=", 98.0))

    def test_free_text_and_missing(self):
        self.assertEqual(parse_value("(IC50 could not be calculated)"), ("n.c.", None))
        self.assertEqual(parse_value(None), (None, None))
        self.assertEqual(parse_value(float("nan")), (None, None))

    def test_punctuation_only_does_not_crash(self):
        for raw in ("-", ".", "e", "+-"):
            self.assertEqual(parse_value(raw), ("n.c.", None), raw)


if __name__ == "__main__":
    unittest.main()
