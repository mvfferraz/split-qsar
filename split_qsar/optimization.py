"""
optimization.py

Suggest fragment modifications based on feature importance for SPLIT-QSAR.
Simple beginner-friendly version.
"""

import logging
from split_qsar.logging_config import configure_logging
import numpy as np

# Configure logger
configure_logging()
logger = logging.getLogger(__name__)


def rank_fragments(df, descriptor_column="fragment_descriptors"):
    """
    Rank fragments based on average contribution of their descriptors.
    Returns a dictionary {fragment_smiles: score}.
    """
    fragment_scores = {}

    for i in range(len(df)):
        fragments = df[descriptor_column][i]
        for frag in fragments:
            frag_smiles = str(frag)  # in case it's a dict
            # Simple score: sum of all descriptors
            score = frag["MW"] + frag["LogP"] + frag["PSA"] + frag["HBD"] + frag["HBA"]
            if frag_smiles in fragment_scores:
                fragment_scores[frag_smiles].append(score)
            else:
                fragment_scores[frag_smiles] = [score]

    # Average scores
    for frag_smiles in fragment_scores:
        scores = fragment_scores[frag_smiles]
        fragment_scores[frag_smiles] = sum(scores) / len(scores)

    return fragment_scores


def suggest_fragment_swap(molecule_fragments, fragment_scores):
    """
    Suggest replacement for the fragment with lowest score.
    Returns a new list of fragments with one suggested swap.
    """
    if len(molecule_fragments) == 0:
        logger.warning("Molecule has no fragments to optimize.")
        return molecule_fragments

    # Find fragment with lowest score
    lowest_frag = None
    lowest_score = float("inf")
    for frag in molecule_fragments:
        score = fragment_scores.get(frag, 0.0)
        if score < lowest_score:
            lowest_score = score
            lowest_frag = frag

    # Find best fragment overall
    best_frag = max(fragment_scores, key=lambda x: fragment_scores[x])

    # Replace lowest with best
    new_fragments = []
    for frag in molecule_fragments:
        if frag == lowest_frag:
            new_fragments.append(best_frag)
        else:
            new_fragments.append(frag)

    logger.info(f"Replacing fragment {lowest_frag} (score={lowest_score:.2f}) with {best_frag} (score={fragment_scores[best_frag]:.2f})")
    return new_fragments