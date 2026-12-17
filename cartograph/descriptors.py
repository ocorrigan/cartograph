"""Physicochemical descriptors for a single molecule.

The keys
of the returned dictionary are PROP_COLUMNS, in that order; the properties
page and the *_props.csv background files both depend on it.
"""

from rdkit.Chem import Descriptors
from cartograph.errors import logger, short_smiles
from cartograph.standardise import ANALYSIS, prepared_mol


def calculate_properties(smiles):
    """Calculate physicochemical properties for a single SMILES string."""
    from rdkit.Chem import QED, rdMolDescriptors
    result = {
        "MW":             None,
        "clogP":          None,
        "QED":            None,
        "aromatic_rings": None,
        "rot_bonds":      None,
        "TPSA":           None,
        "Fsp3":           None,
        "HBD":            None,
        "HBA":            None,
        "bertz":          None,
    }
    try:
        # Standardised for the same reason as every other route: the
        # molecular weight of a sodium salt is not the molecular weight of
        # the acid, and a wildcard counts as a heavy atom in every count
        # below.
        mol, _ = prepared_mol(smiles, ANALYSIS)
        if mol is None:
            return result
        result["MW"]             = round(Descriptors.MolWt(mol), 3)
        result["clogP"]          = round(Descriptors.MolLogP(mol), 3)
        result["QED"]            = round(QED.qed(mol), 4)
        result["aromatic_rings"] = int(rdMolDescriptors.CalcNumAromaticRings(mol))
        result["rot_bonds"]      = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        result["TPSA"]           = round(Descriptors.TPSA(mol), 3)
        result["Fsp3"]           = round(rdMolDescriptors.CalcFractionCSP3(mol), 4)
        result["HBD"]            = int(rdMolDescriptors.CalcNumHBD(mol))
        result["HBA"]            = int(rdMolDescriptors.CalcNumHBA(mol))
        result["bertz"]          = round(Descriptors.BertzCT(mol), 3)
    except Exception:
        # Every descriptor computed before the failure is kept; the caller
        # reports the rest as blank. The exception belongs in the log, not in
        # the properties table.
        logger.exception("Property calculation failed for %s",
                         short_smiles(smiles))
    return result
