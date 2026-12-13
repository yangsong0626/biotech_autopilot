"""Identity resolution: turn any structure string into one parent compound key.

Different systems describe the same molecule differently (salt forms, kekulized vs
aromatic SMILES, charged forms). We standardize to the *parent* structure and key
on its InChIKey, so every record lands on the same compound row.
"""
from functools import lru_cache
import re

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

_cleanup = rdMolStandardize.CleanupParameters()
_frag = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
_uncharger = rdMolStandardize.Uncharger()


@lru_cache(maxsize=None)
def standardize(smiles):
    """Return (parent_inchikey, parent_smiles) or (None, reason)."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None, "no structure"
    mol = Chem.MolFromSmiles(smiles.strip().split()[0])
    if mol is None:
        return None, "unparseable SMILES"
    try:
        mol = rdMolStandardize.Cleanup(mol, _cleanup)
        mol = _frag.choose(mol)          # strip salts / counterions
        mol = _uncharger.uncharge(mol)
        key = Chem.MolToInchiKey(mol)
        if not key:
            return None, "no InChIKey"
        return key, Chem.MolToSmiles(mol)
    except Exception as e:  # noqa: BLE001
        return None, f"standardize failed: {e}"[:80]


def descriptors(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {}
    return dict(
        mw=round(Descriptors.MolWt(mol), 1),
        clogp=round(Crippen.MolLogP(mol), 2),
        tpsa=round(rdMolDescriptors.CalcTPSA(mol), 1),
        hbd=rdMolDescriptors.CalcNumHBD(mol),
        hba=rdMolDescriptors.CalcNumHBA(mol),
    )


_QUAL = re.compile(r"^\s*([<>]=?|~)?\s*([0-9.eE+-]+)\s*$")


def parse_value(raw, inactive_ceiling=None):
    """Parse '> 10.0', '0.5', '(IC50 could not be calculated)' -> (qualifier, float|None).

    inactive_ceiling: some systems silently write a ceiling (e.g. 99) instead of '>'.
    """
    if raw is None or (isinstance(raw, float) and raw != raw):
        return None, None
    if isinstance(raw, (int, float)):
        q, v = "=", float(raw)
    else:
        m = _QUAL.match(str(raw))
        if not m:
            return "n.c.", None  # not calculable / free text
        try:
            v = float(m.group(2))
        except ValueError:      # '-', '.', 'e' match the character class but are not numbers
            return "n.c.", None
        q = m.group(1) or "="
    if inactive_ceiling is not None and q == "=" and v >= inactive_ceiling:
        q = ">"
    return q, v
