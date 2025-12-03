"""
run_pipeline.py

Run the full SPLIT-QSAR pipeline in a simple, beginner-friendly way:
1. Download data
2. Fragment molecules
3. Compute fragment descriptors
4. Train RandomForest model
5. Interpret features
6. Suggest fragment optimizations
"""

import pandas as pd
import ast
import os
import logging
from split_qsar.logging_config import configure_logging

# Configure logger
configure_logging()
logger = logging.getLogger(__name__)

# Import modules
from split_qsar.get_data import fetch_chembl_data
from split_qsar.fragmentation import fragment_dataset
from split_qsar.descriptors import descriptor_dataset
from split_qsar.ml_models import prepare_dataset, train_regression_model
from split_qsar.interpret import print_feature_importance
from split_qsar.optimization import rank_fragments, suggest_fragment_swap


def run_pipeline():
    # 1️⃣ Download data
    logger.info("Step 1: Downloading dataset")
    df_raw = fetch_chembl_data()
    raw_csv_path = "../data/raw/abl1_ic50.csv"
    df_raw.to_csv(raw_csv_path, index=False)

    # 2️⃣ Fragment molecules
    logger.info("Step 2: Fragmenting molecules")
    df_frag = fragment_dataset(df_raw, column="smiles", method="BRICS")
    frag_csv_path = "../data/processed/abl1_fragments.csv"
    os.makedirs(os.path.dirname(frag_csv_path), exist_ok=True)
    df_frag.to_csv(frag_csv_path, index=False)

    # 3️⃣ Compute fragment descriptors
    logger.info("Step 3: Computing fragment descriptors")
    for i in range(len(df_frag)):
        df_frag.at[i, "fragments"] = ast.literal_eval(str(df_frag.at[i, "fragments"]))
    df_desc = descriptor_dataset(df_frag)
    desc_csv_path = "../data/processed/abl1_fragment_descriptors.csv"
    df_desc.to_csv(desc_csv_path, index=False)

    # 4️⃣ Prepare dataset and train model
    logger.info("Step 4: Preparing dataset and training model")
    for i in range(len(df_desc)):
        df_desc.at[i, "fragment_descriptors"] = ast.literal_eval(str(df_desc.at[i, "fragment_descriptors"]))
    X, y = prepare_dataset(df_desc, descriptor_column="fragment_descriptors", target_column="pIC50")
    model = train_regression_model(X, y)

    # 5️⃣ Interpret model
    logger.info("Step 5: Interpreting model features")
    print_feature_importance(model)

    # 6️⃣ Rank fragments and suggest optimization for first molecule
    logger.info("Step 6: Ranking fragments and suggesting optimization")
    fragment_scores = rank_fragments(df_desc, descriptor_column="fragment_descriptors")
    original_fragments = df_desc["fragments"][0]
    optimized_fragments = suggest_fragment_swap(original_fragments, fragment_scores)

    logger.info("Original fragments: " + str(original_fragments))
    logger.info("Optimized fragments: " + str(optimized_fragments))


if __name__ == "__main__":
    run_pipeline()
