

import sys
import os
from ase.db import connect
import numpy as np
import itertools as it
from ase.io import read
sys.path.append('../../')
from sklearn.model_selection import KFold
from ku_model.helperMethods import reorder_atoms_by_xyz_layers
from itertools import combinations

metals = ('Ir', 'Pd', 'Pt', 'Rh', 'Ru')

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
for row in db.select(adsorbate='O', relaxed=True):
    df_row = {"id": row.id, "energy": row.total_energy, "binding_energy":row.adsorption_energy}
    atoms=row.toatoms()
    atoms_list.append((atoms, row.adsorption_energy))
    df_rows.append(df_row)
    


SEED = 42

kf = KFold(
    n_splits=5,
    shuffle=True,
    random_state=SEED
)
atoms_array = np.array(atoms_list, dtype=object)



all_zones = (
    'ss2a','ss2b',
    'ss3b','ss3c',
    'ss4a','ss4c'
)
base_output_dir = "../../data/DFT_fingerprints/O/final"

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
                    filename = address + f"/O_train_fold{fold+1}.csv"
                else:
                    filename = address + f"/O_test_fold{fold+1}.csv"
                
                energies = []
                fingerprints = []
                count_hcp = 0
                count_fcc = 0

                for atoms, binding_energy in dataset:

                    reordered_atom = reorder_atoms_by_xyz_layers(atoms)

                    tags = reordered_atom.get_tags()

                    tags[0:9] = [5] * 9
                    tags[9:18] = [4] * 9
                    tags[18:27] = [3] * 9
                    tags[27:36] = [2] * 9
                    tags[36:45] = [1] * 9
                    tags[45:] = [0] * len(tags[45:])

                    reordered_atom.set_tags(tags)

                    slab = Slab(metals, reordered_atom)

                    slab.get_site()

                    if slab.site != 'fcc':
                        print('not fcc slab' )
                        count_hcp+=1
                        continue

                    # calculate adsorption energy relative to H2O and H2
                    ## H2O + * -> O* + H2
                    energies.append(binding_energy)
                    
                    # get the fingerprint of the on-top adsorption site 
                    # get the fingerprint of the on-top adsorption site 
                    fingerprints.append(slab.features(metals, onTop=False, zones=specified_zones))

                    print("Fingerprints:" , slab.features(metals, onTop=False, zones=specified_zones))
                    print("Binding Energy:", binding_energy)
                    count_fcc+=1

                print("Number of FCC:", count_fcc)
                print("Number of HCP:", count_hcp)
                # save as numpy arrays
                energies = np.array([energies])
                fingerprints = np.array(fingerprints)

                # number of features in fingerprint
                nFeat = fingerprints.shape[1]

                # save fingerprints and adsorption energies to a csv file
                output = np.concatenate((fingerprints, energies.T), axis=1)

                # metal count features are integer, the last 4 fingerprint columns are float
                np.savetxt(filename, output, fmt=['%d'] * (nFeat - 4) + ['%.5f'] * 5, delimiter=',')

                


