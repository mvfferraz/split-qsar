# SPLIT-QSAR

**Fragment-level, interpretable QSAR for actionable molecular design**

---

## Overview

SPLIT-QSAR is a modular, fragment-based QSAR pipeline designed to predict molecular properties while providing interpretable insights at the fragment level. Unlike traditional QSAR models, SPLIT-QSAR focuses on substructures, allowing medicinal chemists to understand which parts of a molecule drive activity and suggest modifications to optimize it.

Key features:

- **Fragment-based analysis:** Molecules are decomposed using BRICS or RECAP into chemically meaningful fragments.
- **Interpretable predictions:** SHAP or feature importance methods highlight critical fragments.
- **Actionable insights:** Suggest fragment modifications to improve predicted properties.
- **Modular design:** Easily swap fragment methods, descriptors, or ML models.
- **Flexible:** Supports regression (IC50, logP) and classification (active/inactive).

---

## Installation

```bash
git clone https://github.com/yourusername/split-qsar.git
cd split-qsar
python -m venv venv
source venv/bin/activate  # Linux/Mac
pip install -r requirements.txt
```

## Usage

1. Fragmentation -> Decompose molecules using BRICS or RECAP.
```bash
from split_qsar.fragmentation import fragment_molecule
fragments = fragment_molecule("CCOC(=O)C1=CC=CC=C1")
```

2. Descriptors

Compute fragment descriptors (MW, LogP, PSA, H-bonds, etc.)

```bash
from split_qsar.descriptors import compute_descriptors
X = compute_descriptors(fragments)
```

3. Machine Learning

Train and predict molecular activity.

```bash
from split_qsar.ml_models import train_model, predict_activity
model = train_model(X_train, y_train)
y_pred = predict_activity(model, X_test)
```

4. Interpretation

Identify fragments contributing most to activity.

```bash
from split_qsar.interpret import compute_shap
shap_values = compute_shap(model, X_test)
```

5. Optimization (optional)

Suggest fragment modifications based on importance ranking.

```bash
from split_qsar.optimization import suggest_fragment_swaps
suggestions = suggest_fragment_swaps(fragments, shap_values)
```


## Example Dataset

SPLIT-QSAR can be applied to any dataset with SMILES and target values.
For demonstration, we provide a small subset of ChEMBL bioactivity data in data/.

## Contributing

Contributions are welcome! Please submit a pull request or open an issue.

