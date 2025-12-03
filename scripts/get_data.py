#!/usr/bin/env python3

"""
get_data.py

Download and preprocess a ChEMBL bioactivity dataset for SPLIT-QSAR.
Steps:
1. Fetch data from ChEMBL API for a chosen target (default: ABL1 / CHEMBL1862).
2. Keep only SMILES + IC50 values.
3. Convert IC50 (nM) → pIC50 = -log10(IC50 * 1e-9)
4. Save cleaned dataset into data/raw/.
"""

import os
import logging
import pandas as pd
import numpy as np ##remove later
from chembl_webresource_client.new_client import new_client

from split_qsar.logging_config import configure_logging

configure_logging()
logger = logging.getLogger(__name__)

def fetch_chembl_data(target_name: str = "ABL1", output_path: str="../data/raw/abl1_ic50.csv"):
    logger.info(f"Searching ChEMBL for target: {target_name}")
    target = new_client.target
    results = target.filter(
        target_organism = "Homo sapiens"
        #target_type = "SINGLE PROTEIN"
    )

    target_list = []

    for t in results:
        if target_name.lower() in t["pref_name"].lower():
            target_list.append(t)

    if len(target_list) == 0:
        raise ValueError(f"No targets found for: {target_name}")

    target_info = target_list[0]
    target_id = target_info["target_chembl_id"]

    logger.info(f"Using target: {target_info['pref_name']} ({target_id})")

    activity = new_client.activity
    res = list(activity.filter(target_chembl_id=target_id, standard_type="IC50"))
    df = pd.DataFrame(res)

    df = df[["canonical_smiles","standard_value"]].dropna()
    df = df.rename(columns={"canonical_smiles": "smiles", "standard_value": "IC50"})

    df = df[df["IC50"] > 0]
    df = df[df["IC50"] < 1e8]

    df["pIC50"] = -np.log10(df["IC50"] * 1e-9)

    df = df.drop_duplicates(subset=["smiles"])

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    df.to_csv(output_path, index=False)

    logger.info(f"Saved dataset in: {output_path}")
    logger.info(f"Total molecules: {len(df)}")

    return df

if __name__ == "__main__":
    fetch_chembl_data()
                    
    
