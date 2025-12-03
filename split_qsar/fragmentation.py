"""
fragmentation.py

Simple version: fragment molecules using BRICS or RECAP rules.
"""

import logging
from rdkit import Chem
from rdkit.Chem import BRICS, Recap
from split_qsar.logging_config import configure_logging

# Configure logger
configure_logging()
logger = logging.getLogger(__name__)


def brics_fragment(smiles):
    """
    Fragment a molecule using BRICS rules (simple version).
    Returns a list of fragment SMILES or empty list if invalid.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning("Invalid SMILES skipped (BRICS): " + smiles)
        return []

    try:
        frags = BRICS.BRICSDecompose(mol)
        frag_list = []
        for f in frags:
            frag_list.append(f)
        return frag_list

    except Exception as e:
        logger.exception("Error fragmenting molecule (BRICS): " + smiles)
        return []


def recap_fragment(smiles):
    """
    Fragment a molecule using RECAP rules (simple version).
    Returns a list of fragment SMILES or empty list if invalid.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning("Invalid SMILES skipped (RECAP): " + smiles)
        return []

    try:
        recap_tree = Recap.RecapDecompose(mol)
        frag_list = []
        for leaf in recap_tree.GetLeaves().keys():
            frag_smiles = Chem.MolToSmiles(leaf)
            frag_list.append(frag_smiles)
        return frag_list

    except Exception as e:
        logger.exception("Error fragmenting molecule (RECAP): " + smiles)
        return []


def fragment_dataset(df, column="smiles", method="BRICS"):
    """
    Fragment all molecules in a DataFrame (simple version).
    Adds a new column 'fragments'.
    """
    import pandas as pd

    logger.info("Starting fragmentation using method: " + method)

    df = df.copy()
    df["fragments"] = []

    # Choose fragmentation method
    if method.upper() == "BRICS":
        fragment_func = brics_fragment
    else:
        fragment_func = recap_fragment

    for i in range(len(df)):
        smiles = df[column][i]
        fragments = fragment_func(smiles)
        df.at[i, "fragments"] = fragments

        if len(fragments) == 0:
            logger.warning("Molecule with no fragments at row: " + str(i))

    logger.info("Fragmentation completed.")
    return df
