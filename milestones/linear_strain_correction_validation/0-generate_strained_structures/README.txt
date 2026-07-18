========================================
QE Strain + Coordinate Conversion Script
========================================

Description:
------------
This script processes Quantum ESPRESSO input files and performs the following:

1. Applies in-plane strain to the lattice (CELL_PARAMETERS)
2. Converts atomic positions to fractional (crystal) coordinates
3. Updates the prefix to include strain information
4. Converts K_POINTS from automatic grid to gamma-only

----------------------------------------
Features:
----------------------------------------

✔ Applies strain to a1 and a2 lattice vectors only  
✔ Keeps a3 (z-direction) unchanged  
✔ Converts ATOMIC_POSITIONS → crystal format  
✔ Preserves atomic constraint flags (e.g., 0 0 0)  
✔ Automatically renames prefix:
    prefix → prefix_strain_Xpct  
✔ Replaces:
    K_POINTS automatic → K_POINTS gamma  

----------------------------------------
Requirements:
----------------------------------------

- Python 3.x
- ASE (Atomic Simulation Environment)

Install ASE if needed:
    pip install ase

----------------------------------------
Folder Structure:
----------------------------------------

data/
    cartesian/
        *.in   ← input QE files

Output will be written to:
    data/fractional/

----------------------------------------
How It Works:
----------------------------------------

For each input file:

1. Read structure using ASE
2. Convert atomic positions to fractional coordinates
3. Apply strain factor:
       strain = (100 - st) / 100

   Example:
       st = 5 → strain = 0.95 (5% compression)

4. Scale lattice vectors:
       a1 → scaled
       a2 → scaled
       a3 → unchanged

5. Replace:
       ATOMIC_POSITIONS → crystal format

6. Modify prefix:
       original_prefix → original_prefix_strain_Xpct

7. Replace:
       K_POINTS automatic → K_POINTS gamma

----------------------------------------
Strain Values:
----------------------------------------

Defined in script:
    strain_list = [0, 1, 2, 3, 4, 5]

This corresponds to:
    0% → no strain
    5% → maximum compression

----------------------------------------
Usage:
----------------------------------------

Simply run:

    python script.py

(No command-line arguments required)

----------------------------------------
Output:
----------------------------------------

Generated files are saved as:

    data/fractional/<new_prefix>.in

Example:
    slab_rand_001 → slab_rand_001_strain_3pct.in

----------------------------------------
Important Notes:
----------------------------------------

- Assumes input files use:
    CELL_PARAMETERS
    ATOMIC_POSITIONS
    K_POINTS automatic

- Assumes one structure per file
- Assumes number of atoms matches ASE reading
- Only in-plane strain is applied (2D systems like slabs)

----------------------------------------
Customization:
----------------------------------------

To change strain values:

    strain_list = [0, 2, 4, 6, 8]

To apply tensile strain instead of compression:

    factor = (100 + st) / 100

----------------------------------------
Author:
----------------------------------------
Joevan M. Aliman