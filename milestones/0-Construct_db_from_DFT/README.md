# Construct Adsorbed Databases

This folder contains scripts for constructing ASE databases of adsorption calculations used in the ORR HEA surrogate model.

Two separate scripts are provided:

* `construct_O_database.py` – builds a database for **O adsorption**
* `construct_OH_database.py` – builds a database for **OH adsorption**

Each script reads raw DFT calculations, computes adsorption energies, and stores the results in an ASE database.

---

# Required Data Structure

The scripts assume the following directory layout:

```
data/
 └── raw_data/
      ├── adsorption_output/
      │    ├── O/
      │    │    └── all/*.out
      │    └── OH/
      │         └── all/*.out
      │
      ├── adsorption_input/
      │    ├── O/
      │    │    └── all/*.in
      │    └── OH/
      │         └── all/*.in
      │
      └── slab_only_output/
           └── *.out
```

The filenames must contain slab identifiers in the format:

```
slab_rand_###
```

Example:

```
slab_rand_079.out
```

These IDs are used to match adsorption calculations with their corresponding clean slab calculations.

---

# Output

Running the scripts will generate ASE databases:

```
database_O.db
database_OH.db
```

Each entry in the database contains:

* the atomic structure
* the adsorption energy (`ads_energy`)

---

# Usage

Run the scripts from the project root:

```
python construct_adsorbed_databases/construct_O_database.py
```

```
python construct_adsorbed_databases/construct_OH_database.py
```

---

# Notes

* The O database construction filters adsorption sites and keeps only **fcc hollow sites**.
* The OH database construction **does not apply site filtering**.
* Existing database files are automatically overwritten.
