# Convert DFT Adsorption Data to Fingerprint Datasets

This folder contains scripts that convert Density Functional Theory (DFT) adsorption calculations into fingerprint datasets suitable for machine learning models.

The scripts read atomic structures from the constructed adsorption databases, compute local environment fingerprints for adsorption sites, and export the data into CSV files for model training.

---

# Scripts

Two scripts are provided:

| Script            | Description                                          |
| ----------------- | ---------------------------------------------------- |
| `write_O_csv.py`  | Generates fingerprint datasets for **O adsorption**  |
| `write_OH_csv.py` | Generates fingerprint datasets for **OH adsorption** |

Each script converts structures stored in `atoms_list` into feature vectors using the `Slab` fingerprint method.

---

# Workflow

The overall workflow is:

```
DFT calculations
      ↓
ASE database construction
      ↓
Atoms objects + adsorption energies
      ↓
Fingerprint generation (this folder)
      ↓
CSV datasets for machine learning
```

These scripts perform the **fingerprint generation and CSV export stage**.

---

# Input Data

Both scripts assume the existence of a Python dataset:

```
atoms_list = [
    (atoms_object, adsorption_energy),
    ...
]
```

Each entry contains:

* **ASE `Atoms` object** representing the slab with adsorbate
* **Adsorption energy** computed from DFT

---

# Feature Construction

Each structure is converted into a fingerprint using the `Slab` class:

```
slab.features(...)
```

These fingerprints encode the **local chemical environment of the adsorption site**.

The fingerprints are built from nearest-neighbour environments defined by element identities in the alloy.

---

# Cross Validation

The scripts perform **5-fold cross validation** using `KFold`:

```
KFold(n_splits=5, shuffle=True, random_state=42)
```

This produces five train/test dataset splits.

Each fold contains approximately:

```
80% training data
20% testing data
```

Using a fixed random seed ensures the splits are **reproducible**.

---

# Output

The scripts generate CSV datasets in:

```
data/DFT_csv/
```

Example output:

```
O_train_fold1.csv
O_test_fold1.csv

OH_train_fold1.csv
OH_test_fold1.csv
```

Each row in the CSV file contains:

```
fingerprint_1, fingerprint_2, ..., fingerprint_N, adsorption_energy
```

Where:

* `fingerprint_i` are integer feature counts describing local environments
* `adsorption_energy` is the DFT adsorption energy (eV)

---

# Differences Between O and OH Datasets

| Property                  | O dataset                 | OH dataset               |
| ------------------------- | ------------------------- | ------------------------ |
| Adsorption site filtering | Only **fcc hollow sites** | No site filtering        |
| Fingerprint configuration | `onTop=False`             | `onTop=True`             |
| Feature zones             | `('ssn','ssf','ssf_f_j')` | `('ss','ssn_j','ssf_j')` |

These differences reflect the different adsorption geometries of O and OH on HEA surfaces.

---

# Dependencies

Required Python packages:

* `numpy`
* `ase`
* `scikit-learn`

Project modules:

```
ku_model.helperMethods
ku_model.slab
```

---

# Running the Scripts

Run the scripts from the project root directory.

Example:

```
python scripts/write_O_csv.py
```

```
python scripts/write_OH_csv.py
```

---

# Notes

* The scripts assume adsorption energies are already computed and stored with the structures.
* Layer tags are assigned to distinguish surface layers in the slab.
* Structures identified as distorted may be skipped during processing.

These datasets are used as inputs for the surrogate models described in this project.
