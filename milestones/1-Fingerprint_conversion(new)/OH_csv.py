import sys
import os
from ase.db import connect
import numpy as np
import itertools as it
import glob
from ase.io import read
sys.path.append('../../')
from sklearn.model_selection import KFold
from ku_model.helperMethods import reorder_atoms_by_xyz_layers
from itertools import combinations

# update system path to be able to import the Slab class
#sys.path.append('../model')

# import Slab class
from ku_model.slab import Slab


# molecular DFT reference energies (eV)
refs = {'H2O': -601.3493729, 'H2':-32.07438941}

# metals in alloy
metals = ('Ir', 'Pd', 'Pt', 'Rh', 'Ru')


from sklearn.model_selection import KFold


#db = connect("../../data/database_OH.db")
db = connect("../../data/main_database.db")
df_rows=[]
atoms_list = []
for row in db.select(adsorbate='OH', relaxed=True):
    df_row = {"id": row.id, "energy": row.total_energy, "binding_energy":row.adsorption_energy}
    atoms=row.toatoms()
    atoms_list.append((atoms, row.adsorption_energy))
    df_rows.append(df_row)
    
len(atoms_list)


SEED = 42

kf = KFold(
    n_splits=5,
    shuffle=True,
    random_state=SEED
)
atoms_array = np.array(atoms_list, dtype=object)

count_hcp = 0
count_fcc = 0
atoms_array = np.array(atoms_list, dtype=object)



all_zones = (
    'ss2a','ss2b',
    'ss3a','ss3b', 'ss3c',
    'ss4c'
)
base_output_dir = "../../data/DFT_fingerprints/OH/final"

for k in range(1, len(all_zones) + 1):
    for zone_combo in combinations(all_zones, k):

        specified_zones = zone_combo

        zone_name = "_".join(zone_combo)
        address = os.path.join(base_output_dir, zone_name)

        os.makedirs(address, exist_ok=True)

        print(f"\n===== Zones: {specified_zones} =====")

        for fold, (train_idx, test_idx) in enumerate(kf.split(atoms_array)):

            print(f"\n===== Fold {fold+1} =====")

            train_data = atoms_array[train_idx]
            test_data = atoms_array[test_idx]

            for split_name, dataset in zip(["train", "test"], [train_data, test_data]):

                if split_name == "train":
                    filename = address + f"/OH_train_fold{fold+1}.csv"
                else:
                    filename = address + f"/OH_test_fold{fold+1}.csv"
                
                energies = []
                fingerprints = []

                for atoms, binding_energy in dataset:
                    print(atoms,binding_energy)

                    reordered_atom = reorder_atoms_by_xyz_layers(atoms)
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
                    energies.append(binding_energy)
                    fingerprints.append(slab.features(metals, onTop=True, zones= specified_zones))

                    print("Fingerprints:" , slab.features(metals, onTop=True, zones= specified_zones))
                    print("Binding Energy:", binding_energy)

                    

                    tags = reordered_atom.get_tags()
                # save as numpy arrays
                energies = np.array([energies])
                fingerprints = np.array(fingerprints)

                # number of features in fingerprint
                nFeat = fingerprints.shape[1]

                # save fingerprints and adsorption energies to a csv file
                output = np.concatenate((fingerprints, energies.T), axis=1)

                #The features are integers and the energies and strain corrections are floats, so we specify the format for each column accordingly
                np.savetxt(filename, output, fmt=['%d']*(nFeat-4) + ['%.5f']*5, delimiter=',')