from pathlib import Path

from ase import db
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.db import connect
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS
import glob
import re
from ase.io import read
import sys
sys.path.append("../../../")
from ku_model.helperMethods import reorder_atoms_by_xyz_layers
from ku_model.slab import Slab

metals = ('Ir', 'Pd', 'Pt', 'Rh', 'Ru')

#Change this according to your filename system. 
# The code assumes that the slab ID is in the format "slab_rand_###" for the output files and "OH_adsorption_###" for the input files, where ### is a three-digit number. 
# Adjust the regular expressions in the extract_slab_id and extract_slab_id_input functions if your filename format differs.
def extract_slab_id(path: str) -> str:
    m = re.search(r"slab_rand_(\d+)", path)
    if not m:
        raise ValueError(f"No slab_rand_### found in: {path}")
    return m.group(1)  # e.g. "079"
def extract_slab_id_input(path: str) -> str:
    m = re.search(r"O_adsorption_(\d+)", path)
    if not m:
        raise ValueError(f"No slab_rand_### found in: {path}")
    return m.group(1)  # e.g. "079"

#CONSTANTS
# molecular DFT reference energies (eV)
refs = {'H2O': -601.3493729, 'H2':-32.07438941}


#Raw Data Directories
# Note: These directories should contain the DFT calculated adsorption energies for O and OH on the HEA surfaces. The code will read from these directories to build the surrogate model.
raw_data_O_output = glob.glob("../../../data/raw_data/adsorption_output/O/dataset_test/set_4/*.out")
raw_data_OH_output = glob.glob("../../../data/raw_data/adsorption_output/OH/dataset_test/set_4/*.out")

# The input directories should contain the initial structures and compositions of the HEA surfaces used for the DFT calculations. 
# This is important for mapping the adsorption energies to the correct surface configurations.
raw_data_O_input = glob.glob("../../../data/raw_data/adsorption_input/O/dataset_test/set_4/*.in")
raw_data_OH_input = glob.glob("../../../data/raw_data/adsorption_input/OH/dataset_test/set_4/*.in")

# These directories are for the slab-only data, which includes the properties of the clean HEA surfaces without adsorbates. 
# This data is crucial for understanding the baseline properties of the surfaces and how they relate to the adsorption energies.
raw_data_slab_only_output = glob.glob("../../../data/raw_data/slab_only_output/*.out")
raw_data_slab_only_input = glob.glob("../../../data/raw_data/slab_only_input/*.in")

dbfile = Path('db_files/database_O_set4.db')
dbfile.unlink(missing_ok=True)  # Remove existing database if it exists

db=connect(dbfile)
for i, (out, inp) in enumerate(zip(raw_data_O_output, raw_data_O_input)):
    print(i)

    list_ads = []
    ads_id_out = extract_slab_id(out)
    #ads_id_out_2 = extract_slab_id_input(inp)
    for slab_only_output in raw_data_slab_only_output:
        slab_output_id = extract_slab_id(slab_only_output)
    if (slab_output_id == ads_id_out):
        final_slab_output = slab_only_output


    #slab_input_id = extract_slab_id_input(inp)
    #if extract_slab_id(inp)== ads_id_out:
        #if (extract_slab_id_input(inp) == ads_id_out_2):
            #final_slab_input =  inp
    #if (ads_id_out != ads_id_out_2):
        #raise ValueError(f"Mismatch between output ID {ads_id_out} and input ID {ads_id_out_2}")

    for slab_only_output in raw_data_slab_only_output:
        slab_output_id = extract_slab_id(slab_only_output)
        if (slab_output_id == ads_id_out):
            slab_final_id = slab_output_id
            final_slab_output = slab_only_output
    if (ads_id_out != slab_final_id):
        raise ValueError(f"Mismatch between output ID {ads_id_out} and input ID {slab_final_id}")
    print("--------------------------------------------------------------------------------------")
    print("Slab_with_Adsorbate:", out)
    print("Slab_only:", final_slab_output)
    
    # Read the DFT output files for the slab with adsorbate, slab only, and the input structure.
    #slab_O_input = read(final_slab_input)
    slab_O_output = read(out, ':')
    initial= slab_O_output[0]  # Initial structure before optimization
    reordered_atom = reorder_atoms_by_xyz_layers(initial)
    print("Number of Atoms:", len(reordered_atom))
    tags = reordered_atom.get_tags()  # Get current tags as a list
    tags[0:9] = [5] * 9  # Set tags for indices 0-7
    tags[9:18] = [4] * 9  # Indices 9-16
    tags[18:27] = [3] * 9  # Indices 18-25
    tags[27:36] = [2] * 9  # Indices 27-34
    tags[36:45] = [1] * 9  # Indices 36-43
    tags[45:] = [0] * len(tags[45:])  # Indices 45 to end

    reordered_atom.set_tags(tags)  # Apply the updated tags
    print(reordered_atom.get_tags())

    slab = Slab(metals, reordered_atom)


        
    slab.get_site()
    if slab.site is not 'fcc':
        print('not fcc slab' )
        continue

    final= slab_O_output[-1]  # Final structure after optimization
    slab_only_output=read(final_slab_output)

    slab_only_energy = slab_only_output.get_potential_energy()
    slab_O_energy = final.get_potential_energy()

    print("!!!CALCULATING BINDING ENERGY!!!")
    print("Slab Energy:", slab_only_energy)
    print("Slab with adsorbate Energy:", slab_O_energy)
    ads_energy = slab_O_energy + refs['H2'] - slab_only_energy - refs['H2O']
    print(f"Adsorption energy for {out}: {ads_energy:.3f} eV")
    initial.info['ads_energy'] = ads_energy
    print(initial.info['ads_energy'])
    db.write(initial, ads_energy=ads_energy)
    
    #final_slab_input =  None
    final_slab_output = None


    # initiate adsorption energy and fingerprint lists
    energies, fingerprints = [], []	


