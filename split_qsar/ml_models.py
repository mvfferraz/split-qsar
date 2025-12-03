"""
ml_models.py

Train a simple RandomForest model on fragment descriptors for SPLIT-QSAR.
"""

import logging
from split_qsar.logging_config import configure_logging
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import mean_squared_error, accuracy_score
import pandas as pd
import numpy as np

# Configure logger
configure_logging()
logger = logging.getLogger(__name__)


def prepare_dataset(df, descriptor_column="fragment_descriptors", target_column="pIC50"):
    """
    Prepare dataset for ML.
    Simplified: average fragment descriptors for each molecule.
    Returns X (features) and y (target)
    """
    feature_list = []
    target_list = []

    for i in range(len(df)):
        fragments = df[descriptor_column][i]  # list of dicts
        if len(fragments) == 0:
            continue  # skip molecules with no fragments

        # Average descriptors across fragments
        sum_MW = 0.0
        sum_LogP = 0.0
        sum_PSA = 0.0
        sum_HBD = 0.0
        sum_HBA = 0.0

        for frag in fragments:
            sum_MW += frag["MW"]
            sum_LogP += frag["LogP"]
            sum_PSA += frag["PSA"]
            sum_HBD += frag["HBD"]
            sum_HBA += frag["HBA"]

        n = len(fragments)
        features = [sum_MW/n, sum_LogP/n, sum_PSA/n, sum_HBD/n, sum_HBA/n]
        feature_list.append(features)
        target_list.append(df[target_column][i])

    X = np.array(feature_list)
    y = np.array(target_list)
    logger.info(f"Prepared dataset: {X.shape[0]} molecules, {X.shape[1]} features")
    return X, y


def train_regression_model(X, y):
    """
    Train a RandomForest regressor and return it.
    """
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)
    model = RandomForestRegressor(n_estimators=100, random_state=42)
    model.fit(X_train, y_train)
    y_pred = model.predict(X_test)
    mse = mean_squared_error(y_test, y_pred)
    logger.info(f"RandomForest Regressor MSE: {mse:.4f}")
    return model


def train_classification_model(X, y):
    """
    Train a RandomForest classifier and return it.
    """
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)
    model = RandomForestClassifier(n_estimators=100, random_state=42)
    model.fit(X_train, y_train)
    y_pred = model.predict(X_test)
    acc = accuracy_score(y_test, y_pred)
    logger.info(f"RandomForest Classifier Accuracy: {acc:.4f}")
    return model
