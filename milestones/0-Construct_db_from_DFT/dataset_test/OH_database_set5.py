from pathlib import Path

from ase import db
from ase.db import connect
import glob
import re
from ase.io import read
import sys

sys.path.append("../../../")
from ku_model.helperMethods import reorder_atoms_by_xyz_layers
from ku_model.slab import Slab


# ------------------------------------------------------------
# HELPER FUNCTIONS
# ------------------------------------------------------------

def extract_slab_id(path: str) -> str:
    m = re.search(r"slab_rand_(\d+)", path)
    if not m:
        raise ValueError(f"No slab_rand_### found in: {path}")
    return m.group(1)


def extract_slab_id_input(path: str) -> str:
    m = re.search(r"OH_adsorption_(\d+)", path)
    if not m:
        raise ValueError(f"No OH_adsorption_### found in: {path}")
    return m.group(1)


# ------------------------------------------------------------
# CONSTANTS
# ------------------------------------------------------------

refs = {'H2O': -601.3493729, 'H2': -32.07438941}


# ------------------------------------------------------------
# RAW DATA DIRECTORIES (OH)
# ------------------------------------------------------------

raw_data_OH_output = glob.glob("../../../data/raw_data/adsorption_output/OH/dataset_test/set_5/*.out")
raw_data_OH_input = glob.glob("../../../data/raw_data/adsorption_input/OH/dataset_test/set_5/*.in")

raw_data_slab_only_output = glob.glob("../../../data/raw_data/slab_only_output/*.out")
raw_data_slab_only_input = glob.glob("../../../data/raw_data/slab_only_input/*.in")


# ------------------------------------------------------------
# DATABASE INITIALIZATION
# ------------------------------------------------------------

dbfile = Path('db_files/database_OH_set5.db')
dbfile.unlink(missing_ok=True)

db = connect(dbfile)


# ------------------------------------------------------------
# MAIN LOOP
# ------------------------------------------------------------

for i, (out, inp) in enumerate(zip(raw_data_OH_output, raw_data_OH_input)):

    print(i)

    ads_id_out = extract_slab_id(out)

    # --------------------------------------------------------
    # Find matching clean slab
    # --------------------------------------------------------

    for slab_only_output in raw_data_slab_only_output:
        slab_output_id = extract_slab_id(slab_only_output)

        if slab_output_id == ads_id_out:
            slab_final_id = slab_output_id
            final_slab_output = slab_only_output

    if ads_id_out != slab_final_id:
        raise ValueError(
            f"Mismatch between output ID {ads_id_out} and slab ID {slab_final_id}"
        )

    print("--------------------------------------------------------------------------------------")
    print("Slab_with_Adsorbate:", out)
    print("Slab_only:", final_slab_output)

    # --------------------------------------------------------
    # Read DFT outputs
    # --------------------------------------------------------

    slab_OH_output = read(out, ':')

    initial = slab_OH_output[0]   # initial structure
    final = slab_OH_output[-1]    # relaxed structure

    reordered_atom = reorder_atoms_by_xyz_layers(initial)

    print("Number of Atoms:", len(reordered_atom))

    tags = reordered_atom.get_tags()

    tags[0:9] = [5] * 9
    tags[9:18] = [4] * 9
    tags[18:27] = [3] * 9
    tags[27:36] = [2] * 9
    tags[36:45] = [1] * 9
    tags[45:] = [0] * len(tags[45:])

    reordered_atom.set_tags(tags)

    print(reordered_atom.get_tags())

    # --------------------------------------------------------
    # Energy calculations
    # --------------------------------------------------------

    slab_only_output = read(final_slab_output)

    slab_only_energy = slab_only_output.get_potential_energy()
    slab_OH_energy = final.get_potential_energy()

    print("!!!CALCULATING BINDING ENERGY!!!")
    print("Slab Energy:", slab_only_energy)
    print("Slab with adsorbate Energy:", slab_OH_energy)

    ads_energy = slab_OH_energy + 0.5*refs['H2'] - slab_only_energy - refs['H2O']

    print(f"Adsorption energy for {out}: {ads_energy:.3f} eV")

    # --------------------------------------------------------
    # Save to database
    # --------------------------------------------------------

    initial.info['ads_energy'] = ads_energy
    print(initial.info['ads_energy'])

    db.write(initial, ads_energy=ads_energy)

    final_slab_output = None


    # placeholders (same as original code structure)
    energies, fingerprints = [], []