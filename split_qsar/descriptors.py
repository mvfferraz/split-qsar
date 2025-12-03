"""
descriptors.py

Compute fragment-level descriptors in a simple
"""

import logging
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from split_qsar.logging_config import configure_logging
import pandas as pd

# Configure logger
configure_logging()
logger = logging.getLogger(__name__)


def compute_fragment_descriptors(smiles):
    """
    Compute basic descriptors for one fragment (simple version).
    Returns a dictionary or None if invalid.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning("Invalid fragment skipped: " + smiles)
        return None

    descriptors = {}
    descriptors["MW"] = Descriptors.MolWt(mol)
    descriptors["LogP"] = Crippen.MolLogP(mol)
    descriptors["PSA"] = rdMolDescriptors.CalcTPSA(mol)
    descriptors["HBD"] = rdMolDescriptors.CalcNumHBD(mol)
    descriptors["HBA"] = rdMolDescriptors.CalcNumHBA(mol)

    return descriptors


def compute_molecule_descriptors(fragment_list):
    """
    Compute descriptors for all fragments in a molecule.
    Returns a list of dictionaries.
    """
    desc_list = []

    for frag in fragment_list:
        desc = compute_fragment_descriptors(frag)
        if desc is not None:
            desc_list.append(desc)

    return desc_list


def descriptor_dataset(df: pd.DataFrame, fragment_column: str = "fragments"):
    """
    Compute descriptors for all molecules in a DataFrame.
    Adds a new column 'fragment_descriptors'.
    """

    logger.info("Starting descriptor calculation for dataset...")

    df = df.copy()
    df["fragment_descriptors"] = []

    for i in range(len(df)):
        fragment_list = df[fragment_column][i]
        desc_list = compute_molecule_descriptors(fragment_list)
        df.at[i, "fragment_descriptors"] = desc_list

        if len(desc_list) == 0:
            logger.warning("Molecule with no valid fragments at row: " + str(i))

    logger.info("Descriptor calculation completed.")
    return df
