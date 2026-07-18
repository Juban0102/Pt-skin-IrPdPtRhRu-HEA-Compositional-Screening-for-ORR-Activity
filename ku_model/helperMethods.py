import numpy as np
from math import factorial
import itertools as it
from ase.constraints import FixAtoms
import pandas as pd
from ase.visualize import view
from pathlib import Path
import re




def count_metals(metals, nMetals):
		'''return list of counts of each  metal in input relative to instance 'metals'
		   metals	list of ints
		   nMetals  number of metals in alloy'''
		counts = [0]*nMetals
		for metal in metals:
			counts[metal] += 1
		return counts

def count_atoms(userSymbols,refSymbols):
	'''return list of the number each symbol in userSymbols occurs in the order given by
	refSymbols and thus only compares symbols in refSymbols'''
	nRef = len(refSymbols)
	counts = [0]*nRef
	
	if isinstance(userSymbols,list): # if userSymbols is a list
		if not userSymbols: # if list is empty return an empty list
			return []
		for symbol in userSymbols:
			for i,refSymbol in enumerate(refSymbols):
				if symbol == refSymbol:
					counts[i] += 1
	else: # if userSymbols is a string
		for i,refSymbol in enumerate(refSymbols):
				if userSymbols == refSymbol:
					counts[i] += 1
	return counts

def sortMetals(metalList, metals):
	'''return list of 'metalList' sorted by the order given in 'metals' '''
	nMetals = len(metals) # 5
	n = len(metalList) # e.g. 3
	metalNum = [0]*n
	for i in range(n): # 3
		for j in range(nMetals): # 5
			if metalList[i] == metals[j]:
				metalNum[i] = j # assign a number to each metal symbol
	metalNum = sorted(metalNum) # sort the numbers
	sortedMetals = ['']*n
	for i in range(n): # 3
		for j in range(nMetals): # 5
			if metalNum[i] == j:
				sortedMetals[i] = metals[j] # convert back to symbols
	return sortedMetals

def remove_zero_columns(X):
	'''return X without zero columns and the ids of the removed columns'''
	keepIds, removeIds = [], []
	for i,column in enumerate(X.T):
		if np.array_equal(column,np.zeros(len(X))):
			removeIds.append(i) # index for columns that are pure zeros
		else:
			keepIds.append(i) # index for columns that are not pure zeros
	return X[:,keepIds], removeIds, keepIds

def unique(nMetals,nSites):
	return (factorial(nMetals+nSites-1)/(factorial(nSites)*factorial(nMetals-1)))
	
def multiplicity(nAtoms, nEachMetal):
	'''nAtoms		int					number of atoms in zone
	   nEachMetal	list of ints		number of each metal in zone'''
	product = 1
	for nMetal in nEachMetal:
		product *= factorial(nMetal)
	return factorial(nAtoms)/product



def local_env(atom_index, reordered_atoms):
    distance_data = []

    # make sure ASE knows to use periodic boundary conditions
    # (if your structure already has this set correctly, this won't hurt)
    

    for atom in reordered_atoms:
        if abs(atom.position[2] - reordered_atoms[atom_index].position[2]) > 0.5:
            # MIC (minimum image convention) distance under PBC:
            dist_ads = reordered_atoms.get_distance(atom_index, atom.index, mic=True)

            distance_data.append({
                "atom_index": atom.index,
                "atom": atom.symbol,
                "distance_from_adsorbate": dist_ads
            })

    df_dist = pd.DataFrame(distance_data)
    df_dist.sort_values(by='distance_from_adsorbate', ascending=True, inplace=True)
    first_three = df_dist[0:4]
    return first_three, df_dist

def _cluster_1d(values, tol):
    """
    Cluster 1D values into groups where consecutive sorted values
    differ by <= tol. Returns list of index arrays (into the original array).
    """
    order = np.argsort(values)
    vals_sorted = values[order]

    groups = []
    start = 0
    for k in range(1, len(vals_sorted)):
        if (vals_sorted[k] - vals_sorted[k - 1]) > tol:
            groups.append(order[start:k])
            start = k
    groups.append(order[start:])
    return groups

def _get_fixed_mask(atoms):
    """
    Build a boolean mask: True = fixed, False = free, from atoms.constraints.
    Supports FixAtoms with either mask or index.
    """
    n = len(atoms)
    fixed = np.zeros(n, dtype=bool)

    if not atoms.constraints:
        return fixed

    for c in atoms.constraints:
        if isinstance(c, FixAtoms):
            if getattr(c, "mask", None) is not None:
                fixed |= np.array(c.mask, dtype=bool)
            elif getattr(c, "index", None) is not None:
                fixed[np.array(c.index, dtype=int)] = True

    return fixed

def reorder_atoms_by_xyz_layers(atoms, z_tol=0.05, y_tol=0.05):
    """
    Reorder atoms with:
      - z-layer ordering (low->high) using z_tol clustering
      - within each z-layer: rows by y (low->high) using y_tol clustering
      - within each row: x (low->high)
    Preserves tags and FixAtoms constraints by permuting them.

    Returns a NEW ASE Atoms object.
    """
    pos = atoms.get_positions()
    x = pos[:, 0]
    y = pos[:, 1]
    z = pos[:, 2]

    tags = np.array(atoms.get_tags(), dtype=int)
    fixed_mask = _get_fixed_mask(atoms)

    # 1) cluster into z-layers
    z_groups = _cluster_1d(z, tol=z_tol)

    # sort z-groups by their mean z (bottom -> top)
    z_groups_sorted = sorted(z_groups, key=lambda idxs: float(np.mean(z[idxs])))

    perm = []  # old indices in the desired new order

    # 2) within each z-layer: cluster into y-rows, then sort by x
    for layer_idxs in z_groups_sorted:
        layer_idxs = np.array(layer_idxs, dtype=int)

        # cluster layer atoms into y-rows
        y_groups = _cluster_1d(y[layer_idxs], tol=y_tol)

        # y_groups indices are into layer_idxs via the local ordering
        # convert each group back to global indices
        row_global_groups = []
        for g in y_groups:
            row_global_groups.append(layer_idxs[g])

        # sort rows by mean y (bottom row -> top row in Cartesian y)
        row_global_groups.sort(key=lambda idxs: float(np.mean(y[idxs])))

        # within each row: sort by x (left -> right)
        for row_idxs in row_global_groups:
            row_idxs = np.array(row_idxs, dtype=int)
            row_sorted = row_idxs[np.argsort(x[row_idxs])]
            perm.extend(row_sorted.tolist())

    perm = np.array(perm, dtype=int)

    # 3) build new Atoms in this order
    atoms_new = atoms[perm].copy()

    # 4) permute tags and fixed mask
    atoms_new.set_tags(tags[perm].tolist())
    atoms_new.set_constraint(FixAtoms(mask=fixed_mask[perm].tolist()))

    return atoms_new


# -------------------------------
# 8. Reordering functions
# -------------------------------

import numpy as np
from ase.constraints import FixAtoms

def _cluster_1d(values, tol):
    """
    Cluster 1D values into groups where consecutive sorted values
    differ by <= tol. Returns list of index arrays (into the original array).
    """
    order = np.argsort(values)
    vals_sorted = values[order]

    groups = []
    start = 0
    for k in range(1, len(vals_sorted)):
        if (vals_sorted[k] - vals_sorted[k - 1]) > tol:
            groups.append(order[start:k])
            start = k
    groups.append(order[start:])
    return groups

def _get_fixed_mask(atoms):
    """
    Build a boolean mask: True = fixed, False = free, from atoms.constraints.
    Supports FixAtoms with either mask or index.
    """
    n = len(atoms)
    fixed = np.zeros(n, dtype=bool)

    if not atoms.constraints:
        return fixed

    for c in atoms.constraints:
        if isinstance(c, FixAtoms):
            if getattr(c, "mask", None) is not None:
                fixed |= np.array(c.mask, dtype=bool)
            elif getattr(c, "index", None) is not None:
                fixed[np.array(c.index, dtype=int)] = True

    return fixed

def reorder_atoms_by_xyz_layers(atoms, z_tol=0.05, y_tol=0.05):
    """
    Reorder atoms with:
      - z-layer ordering (low->high) using z_tol clustering
      - within each z-layer: rows by y (low->high) using y_tol clustering
      - within each row: x (low->high)
    Preserves tags and FixAtoms constraints by permuting them.

    Returns a NEW ASE Atoms object.
    """
    pos = atoms.get_positions()
    x = pos[:, 0]
    y = pos[:, 1]
    z = pos[:, 2]

    tags = np.array(atoms.get_tags(), dtype=int)
    fixed_mask = _get_fixed_mask(atoms)

    # 1) cluster into z-layers
    z_groups = _cluster_1d(z, tol=z_tol)

    # sort z-groups by their mean z (bottom -> top)
    z_groups_sorted = sorted(z_groups, key=lambda idxs: float(np.mean(z[idxs])))

    perm = []  # old indices in the desired new order

    # 2) within each z-layer: cluster into y-rows, then sort by x
    for layer_idxs in z_groups_sorted:
        layer_idxs = np.array(layer_idxs, dtype=int)

        # cluster layer atoms into y-rows
        y_groups = _cluster_1d(y[layer_idxs], tol=y_tol)

        # y_groups indices are into layer_idxs via the local ordering
        # convert each group back to global indices
        row_global_groups = []
        for g in y_groups:
            row_global_groups.append(layer_idxs[g])

        # sort rows by mean y (bottom row -> top row in Cartesian y)
        row_global_groups.sort(key=lambda idxs: float(np.mean(y[idxs])))

        # within each row: sort by x (left -> right)
        for row_idxs in row_global_groups:
            row_idxs = np.array(row_idxs, dtype=int)
            row_sorted = row_idxs[np.argsort(x[row_idxs])]
            perm.extend(row_sorted.tolist())

    perm = np.array(perm, dtype=int)

    # 3) build new Atoms in this order
    atoms_new = atoms[perm].copy()

    # 4) permute tags and fixed mask
    atoms_new.set_tags(tags[perm].tolist())
    atoms_new.set_constraint(FixAtoms(mask=fixed_mask[perm].tolist()))

    return atoms_new


#SLIDE WINDOW ON SURROGATE SURFACE

import numpy as np
from ku_model.slab import Slab
from ase.io import read
from ku_model.helperMethods import reorder_atoms_by_xyz_layers
import os


def z_to_layer_ids(z):
    layer = np.full(z.shape, -1, dtype=np.int8)
    layer[z > 19.0] = 0
    layer[(z > 16.0) & (z < 19.0)] = 1
    layer[(z > 14.0) & (z < 16.0)] = 2
    layer[(z > 12.0) & (z < 14.0)] = 3
    layer[(z >  9.0) & (z < 12.0)] = 4
    return layer

def compute_uv_indices(xy, origin_xy, j_step, i_step, tol=1e-3):
    A = np.column_stack([j_step, i_step]).astype(np.float64)  # 2x2
    invA = np.linalg.inv(A)

    rel = (xy.astype(np.float64) - origin_xy.astype(np.float64))  # (N,2)
    uv = rel @ invA.T  # (N,2): [:,0]=iu_float, [:,1]=iv_float

    iu = np.floor(uv[:, 0] + tol).astype(np.int32)
    iv = np.floor(uv[:, 1] + tol).astype(np.int32)
    return iu, iv

def build_cells_per_layer(atoms, Nx, Ny, origin_xy, j_step, i_step, tol=1e-3):
    pos = atoms.get_positions()
    xy = pos[:, :2]
    z  = pos[:, 2]

    layer_id = z_to_layer_ids(z)
    iu, iv = compute_uv_indices(xy, origin_xy, j_step, i_step, tol=tol)

    valid = (layer_id >= 0) & (iu >= 0) & (iu < Nx) & (iv >= 0) & (iv < Ny)
    idx_valid = np.where(valid)[0]
    iu = iu[valid]
    iv = iv[valid]
    layer_id = layer_id[valid]

    # cells_per_layer[lid][cell] -> list of atom indices
    cells_per_layer = [[[] for _ in range(Nx * Ny)] for _ in range(5)]
    flat = iv * Nx + iu
    for atom_idx, cell, lid in zip(idx_valid, flat, layer_id):
        cells_per_layer[int(lid)][int(cell)].append(int(atom_idx))

    return cells_per_layer


test=[]
def make_window_atoms_O(atoms, cells_per_layer, Nx, Ny, win, template, filename, keep_order=True ):
    metals = ('Ir', 'Pd', 'Pt', 'Rh', 'Ru')
    out = []
    indices=[]
    fingerprints=[]
    sidx = 0
    for i in range(Ny - win + 1):
        for j in range(Nx - win + 1):
            idx = []
            for lid in range(5):
                for di in range(win):
                    row = (i + di) * Nx
                    start = row + j
                    for cell in range(start, start + win):
                        idx.extend(cells_per_layer[lid][cell])
            test.append(atoms[idx])
            if keep_order:
                idx = sorted(set(idx))
            else:
                idx = list(set(idx))
            

            tmpl = template.copy()  # IMPORTANT: new object per window

            # Replace symbols
         
            if len(atoms[idx]) == 80:
                src_symbols = atoms.get_chemical_symbols()
                for t_atom, a_idx in zip(tmpl, idx):
                    t_atom.symbol = src_symbols[a_idx]

     
                tags = tmpl.get_tags()  # Get current tags as a list
                tags[0:16] = [5] * 16  # Set tags for indices 0-7
                tags[16:32] = [4] * 16  # Indices 9-16
                tags[32:48] = [3] * 16  # Indices 18-25
                tags[48:64] = [2] * 16  # Indices 27-34
                tags[64:80] = [1] * 16  # Indices 36-43
                tags[80:] = [0] * len(tags[80:])  # Indices 45 to end

                tmpl.set_tags(tags)  # Apply the updated tags

                slabId=sidx
                slab=Slab(metals,tmpl )
                slab.get_site()

                print(slab.features(metals, onTop=False, zones=('ss2a','ss2b', 'ss2c','ss3a','ss3b','ss3c','ss4a','ss4b', 'ss4c')))

                if slab.distorted(threshold=1.50):
                    print('distorded slab id: %d'%slabId)
                    continue


                # omit if O is not in an fcc hollow s`ite
                slab.get_site()
                if slab.site != 'fcc':
                    print('not fcc slab id: %d'%slabId)
                    count_hcp +=1
                    continue
                
                # get the fingerprint of the on-top adsorption site 
                fingerprints.append(slab.features(metals, onTop=False, 
                                    zones=('ss2a','ss2b', 'ss2c','ss3a','ss3b','ss3c','ss4a','ss4b', 'ss4c')))

                indices.append([i,j])
     

                
                
                
                #print(sidx)
                sidx += 1
                
    fingerprints = np.array(fingerprints)

    # number of features in fingerprint
    nFeat = fingerprints.shape[1]
    # save fingerprints and adsorption energies to a csv file
    np.savetxt(filename, fingerprints, fmt=['%d'] * (nFeat - 4) + ['%.5f'] * 4, delimiter=',')

    base, ext = os.path.splitext(filename)
    indices_filename = base + "_indices" +  ext
    np.savetxt(indices_filename, indices, delimiter=",", fmt="%d")
    

                #tmpl = a2g.convert(tmpl)

                #tmpl.sid = sidx
                
                    # no neighbor edge case check
                #if tmpl.edge_index.shape[1] == 0:
                    #print("no neighbors", tmpl)
                    #continue
                
                # Write to LMDB
                #txn = db.begin(write=True)
                #txn.put(f"{sidx}".encode("ascii"), pickle.dumps(tmpl, protocol=-1))
                #txn.commit()
                #db.sync()

    #db.close()


    return

def make_window_atoms_OH(atoms, cells_per_layer, Nx, Ny, win, template, filename, keep_order=True ):
    metals = ('Ir', 'Pd', 'Pt', 'Rh', 'Ru')
    out = []
    indices=[]
    fingerprints=[]
    sidx = 0
    for i in range(Ny - win + 1):
        for j in range(Nx - win + 1):
            idx = []
            for lid in range(5):
                for di in range(win):
                    row = (i + di) * Nx
                    start = row + j
                    for cell in range(start, start + win):
                        idx.extend(cells_per_layer[lid][cell])
            test.append(atoms[idx])
            if keep_order:
                idx = sorted(set(idx))
            else:
                idx = list(set(idx))
            

            tmpl = template.copy()  # IMPORTANT: new object per window

            # Replace symbols
            
            if len(atoms[idx]) == 80:
                src_symbols = atoms.get_chemical_symbols()
                for t_atom, a_idx in zip(tmpl, idx):
                    t_atom.symbol = src_symbols[a_idx]

                tags = tmpl.get_tags()  # Get current tags as a list
                tags[0:16] = [5] * 16  # Set tags for indices 0-7
                tags[16:32] = [4] * 16  # Indices 9-16
                tags[32:48] = [3] * 16  # Indices 18-25
                tags[48:64] = [2] * 16  # Indices 27-34
                tags[64:80] = [1] * 16  # Indices 36-43
                tags[80:] = [0] * len(tags[80:])  # Indices 45 to end

                tmpl.set_tags(tags)  # Apply the updated tags
                slabId=sidx
                slab=Slab(metals,tmpl)


                print(slab.features(metals, onTop=True, zones=('ss2a','ss2b', 'ss2c','ss3a','ss3b','ss3c','ss4a','ss4b', 'ss4c')))
                #print("Closest IDs:", ids)
                # omit if slab height has increased more than 10%
                if slab.distorted(threshold=1.5):
                    print('distorded slab id: %d'%slabId)
                    continue

                # omit if OH is more than 0.7 A from an on-top site
                if not slab.onTop(onTopDist=0.70):
                    print('not on-top slab id: %d'%slabId)
                    continue
                
                # get the fingerprint of the on-top adsorption site 
                fingerprints.append(slab.features(metals, onTop=True, zones=('ss2a','ss2b', 'ss2c','ss3a','ss3b','ss3c','ss4a','ss4b', 'ss4c')))

                indices.append([i,j])
     

                
                
                
                #print(sidx)
                sidx += 1
                
    fingerprints = np.array(fingerprints)

    # number of features in fingerprint
    nFeat = fingerprints.shape[1]
    # save fingerprints and adsorption energies to a csv file
    print("Fingerprint Shape: ", fingerprints.shape)
    np.savetxt(filename, fingerprints, fmt=['%d']*(nFeat-4) + ['%.5f']*4, delimiter=',')

    base, ext = os.path.splitext(filename)
    indices_filename = base + "_indices" +  ext
    np.savetxt(indices_filename, indices, delimiter=",", fmt="%d")

                #tmpl = a2g.convert(tmpl)

                #tmpl.sid = sidx
                
                    # no neighbor edge case check
                #if tmpl.edge_index.shape[1] == 0:
                    #print("no neighbors", tmpl)
                    #continue
                
                # Write to LMDB
                #txn = db.begin(write=True)
                #txn.put(f"{sidx}".encode("ascii"), pickle.dumps(tmpl, protocol=-1))
                #txn.commit()
                #db.sync()

    #db.close()


    return


def get_catalytic_activity(binding_energy_list_OH, binding_energy_list_O,
                           E_pt_OH, E_pt_O, U,
                           E_opt_OH=0.1, E_opt_O=0.2,
                           T=298.15):
    """
    binding_energy_list_* : list of adsorption energies for each site (same convention as E_pt_*)
    E_pt_OH, E_pt_O       : Pt(111) adsorption energies for OH and O in the same convention
    E_opt_OH, E_opt_O     : 0.1 and 0.2 eV from the paper
    U                     : potential in V
    T                     : temperature in K (paper uses 298.15 K)
    """
    k_B = 8.617333262e-5  # eV/K
    j_k_list = []

    # OH contribution
    c = 1.0
    for Ei in binding_energy_list_OH:
        dev = abs((Ei - E_pt_OH) - E_opt_OH)
        j_k = np.exp((-c * dev + 0.86 - U) / (k_B * T))
        j_k_list.append(j_k)

    # O contribution
    c = 0.5
    for Ei in binding_energy_list_O:
        dev = abs((Ei - E_pt_O) - E_opt_O)
        j_k = np.exp((-c * dev + 0.86 - U) / (k_B * T))
        j_k_list.append(j_k)

    # pooled average with Koutecký–Levich-like damping
    N = len(j_k_list)
    j = (1.0 / N) * sum(jk / (1.0 + jk) for jk in j_k_list)
    return j




import numpy as np

def simulate_surrogate_surface(
    OH_path, O_path, E_pt_OH, E_pt_O, U=0.82,
    E_opt_OH=0.1, E_opt_O=0.2, T=298.15
):
    # ---- constants ----
    k_B = 8.617333262e-5  # eV/K

    # shift in eV per percent strain (OH cited in paper; O is your assumption unless from SI)
    OH_shift = 0.03
    O_shift  = 0.06

    origin_xy_OH = np.array([4.184, 2.416], dtype=np.float64)
    origin_xy_O = np.array([5.5785, 3.6235], dtype=np.float64)


    j_step = np.array([2.789187995327235, 0.0], dtype=np.float64)
    i_step = np.array([1.3945939976636175, 2.415507659883977], dtype=np.float64)

    # lattice parameters (Å)
    Ir_lc, Pd_lc, Pt_lc, Rh_lc, Ru_lc = 3.862085631, 3.912738272, 3.944507491, 3.807330450, 3.787410712

    # ---- composition ----
    O_comp  = composition_from_filename(O_path)
    OH_comp = composition_from_filename(OH_path)

    # Safety: ensure same composition
    if O_comp != OH_comp:
        raise ValueError("OH and O compositions differ (from filenames). They should match.")

    # Vegard lattice (Å)
    a_alloy = (Ir_lc*OH_comp['Ir'] + Pd_lc*OH_comp['Pd'] + Pt_lc*OH_comp['Pt'] +
               Rh_lc*OH_comp['Rh'] + Ru_lc*OH_comp['Ru']) / 100.0

    # Use signed strain: negative = compressive if a_alloy < a_pt
    strain_pct = (a_alloy - Pt_lc) / Pt_lc * 100.0

    # Shift energies by strain response (sign depends on your convention!)
    # If compressive strain weakens adsorption, and "more negative = stronger",
    # then compressive (negative) should push energies upward (less negative).
    # That means: deltaE = (-strain_pct) * slope, where slope>0 eV/% for compressive weakening.
    shift_in_eV_OH = (-strain_pct) * OH_shift
    shift_in_eV_O  = (-strain_pct) * O_shift

    # ---- load CSV ----
    OH_csv = np.loadtxt(OH_path, dtype=float, delimiter=',')
    O_csv  = np.loadtxt(O_path,  dtype=float, delimiter=',')

    # ---- grids ----
    grid_OH = {
        (int(r[0]), int(r[1])): {"energy": float(r[2]),"locally_strained_energy":r[3], "state": "Free", "adsorbate": "OH", "unstrained_j":0,"strained_j":0, "strained_e":0}
        for r in OH_csv
    }
    grid_O = {
        (int(r[0]), int(r[1])): {"energy": float(r[2]), "locally_strained_energy":r[3],"state": "Free", "adsorbate": "O", "unstrained_j":0,"strained_j":0, "strained_e":0}
        for r in O_csv
    }
    scaled_grid_O = {
        (int(r[0]), int(r[1])): {"energy": float(r[2])/2,"locally_strained_energy":r[3], "state": "Free", "adsorbate": "O", "unstrained_j":0,"strained_j":0, "strained_e":0}
        for r in O_csv
    }

    # ---- build ONE candidate list (OH + O) ranked by kinetic desirability ----
    # Use ji = jk/(1+jk) (the per-site contribution in Eq. 2).
   

    # OH candidates
    c = 1.0
    for idx, v in grid_OH.items():
        Ei = v["energy"] + shift_in_eV_OH
        


        #append strained energy to grid_OH
        grid_OH[idx]['strained_e'] = Ei

        #Calculate j with strain correction
        dev = abs((Ei - E_pt_OH) - E_opt_OH)
        jk = np.exp((-c * dev + 0.86 - U) / (k_B * T))
        ji = jk / (1.0 + jk)

        #Calculate j with no strain correction
        dev_n = abs((v['energy'] - E_pt_OH) - E_opt_OH)
        jk_n = np.exp((-c * dev_n + 0.86 - U) / (k_B * T))
        ji_n = jk_n / (1.0 + jk_n)

        #Calculate j with local strain correction
        dev_ls = abs((v['locally_strained_energy'] - E_pt_OH) - E_opt_OH)
        jk_ls = np.exp((-c * dev_ls + 0.86 - U) / (k_B * T))
        ji_ls = jk_ls / (1.0 + jk_ls)


        #Append j site score to Grid_OH
        grid_OH[idx]['unstrained_j'] = ji_n
        grid_OH[idx]['strained_j'] = ji
        grid_OH[idx]['locally_strained_j'] = ji_ls


    # O candidates
    c = 0.5
    for idx, v in grid_O.items():
        Ei = v["energy"] + shift_in_eV_O



        #Calculate j with strain correction
        dev = abs((Ei - E_pt_O) - E_opt_O)
        jk = np.exp((-c * dev + 0.86 - U) / (k_B * T))
        ji = jk / (1.0 + jk)

        #Calculate j with no strain correction
        dev_n = abs((v['energy'] - E_pt_O) - E_opt_O)
        jk_n = np.exp((-c * dev_n + 0.86 - U) / (k_B * T))
        ji_n = jk_n / (1.0 + jk_n)

        #Calculate j with local strain correction
        dev_ls = abs((v['locally_strained_energy'] - E_pt_O) - E_opt_O)
        jk_ls = np.exp((-c * dev_ls + 0.86 - U) / (k_B * T))
        ji_ls = jk_ls / (1.0 + jk_ls)

        #Append j site score to Grid_OH
        grid_O[idx]['unstrained_j'] = ji_n
        grid_O[idx]['strained_j'] = ji
        grid_O[idx]['locally_strained_j'] = ji_ls

    combined_grid = {}
    for key, value in grid_OH.items():
        combined_grid[(key[0], key[1], "OH")] = value

    for key, value in scaled_grid_O.items():
        combined_grid[(key[0], key[1], "O")] = value


    sorted_combined_grid=sorted(combined_grid.items(),
        key=lambda item: item[1]['energy'],
        reverse=False)
    

    # ---- greedy filling with your blocking rules (kept close to original) ----
    for (frame,site) in enumerate(sorted_combined_grid):
        if site[0][2] =='O':
            o_index = (site[0][0], site[0][1])
            if grid_O[o_index]['state'] == 'Free':

                neighbors = [
                    o_index,
                    (o_index[0] + 1, o_index[1]),
                    (o_index[0], o_index[1] + 1),
                ]

                for idx in neighbors:
                    if idx in grid_OH:
                        grid_OH[idx]['state'] = 'blocked'
            
                
                        #Set Occupied States
                grid_O[o_index]['state'] = 'occupied'
                O_neighbors = [
                    (o_index[0]+1, o_index[1]),
                    (o_index[0], o_index[1]+1),
                    (o_index[0]-1, o_index[1]+1),
                    (o_index[0]-1, o_index[1]),
                    (o_index[0], o_index[1]-1),
                    (o_index[0]+1, o_index[1]-1)]

                for idx in O_neighbors:
                    if idx in grid_O:
                        grid_O[idx]['state'] = 'blocked'
        #IF ADSORBATE IS OH
        if site[0][2] =='OH':
            oh_index = (site[0][0], site[0][1])
            if grid_OH[oh_index]['state'] == 'Free':


                #Blocking 3 neighboring 
                neighbors = [
                    oh_index,
                    (oh_index[0] - 1, oh_index[1]),
                    (oh_index[0], oh_index[1] - 1),
                ]

                for idx in neighbors:
                    if idx in grid_O:
                        grid_O[idx]['state'] = 'blocked'

                
                #Set Occupied States
                grid_OH[oh_index]['state'] = 'occupied'
                OH_neighbors = [
                    (oh_index[0]+1, oh_index[1]),
                    (oh_index[0], oh_index[1]+1),
                    (oh_index[0]-1, oh_index[1]+1),
                    (oh_index[0]-1, oh_index[1]),
                    (oh_index[0], oh_index[1]-1),
                    (oh_index[0]+1, oh_index[1]-1)]
                n = len(OH_neighbors)
                for (i,idx) in enumerate(OH_neighbors):

                    if idx in grid_OH:
                        if grid_OH[idx]['state'] == 'occupied':
                            left  = OH_neighbors[(i - 1) % n]
                            right = OH_neighbors[(i + 1) % n]

                            if left in grid_OH:
                                grid_OH[left]["state"] = "blocked"
                            if right in grid_OH:
                                grid_OH[right]["state"] = "blocked"


    j_list_net_strained=[]
    j_list_net_unstrained=[]
    j_list_gross_strained=[]
    j_list_gross_unstrained=[]

    j_ls_net = []
    j_ls_gross = []

    OH_count = 0
    O_count = 0

    for idx, v in grid_OH.items():
        j_list_gross_strained.append(v['strained_j'])
        j_list_gross_unstrained.append(v['unstrained_j'])
        j_ls_gross.append(v['locally_strained_j'])
        if v['state'] == 'occupied':
            j_list_net_strained.append(v['strained_j'])
            j_list_net_unstrained.append(v['unstrained_j'])
            j_ls_net.append(v['locally_strained_j'])
            OH_count += 1


    for idx, k in grid_O.items():
        j_list_gross_strained.append(k['strained_j'])
        j_list_gross_unstrained.append(k['unstrained_j'])
        j_ls_gross.append(v['locally_strained_j'])

        if k['state'] == 'occupied':
            j_list_net_strained.append(k['strained_j'])
            j_list_net_unstrained.append(k['unstrained_j'])
            j_ls_net.append(v['locally_strained_j'])
            O_count += 1


    OH_coverage = OH_count/len(j_list_gross_strained)
    O_coverage = O_count/len(j_list_gross_strained)
    j=[]
    for list in [j_list_net_strained, j_list_net_unstrained, j_list_gross_strained, j_list_gross_unstrained, j_ls_gross, j_ls_net]:
        N = len(list)

        j_total =  (1/N) * sum(1/(1+(1/k)) for k in list)

        j.append(j_total)


    j_dict = {"j_net_strained":j[0], "j_net_unstrained":j[1], "j_gross_strained":j[2], "j_gross_unstrained":j[3], "j_ls_gross":j[4], "j_ls_net":j[5]}
    
#### j is a list
    return j_dict, O_comp, OH_coverage, O_coverage, shift_in_eV_O, shift_in_eV_OH, strain_pct, grid_O, grid_OH




def composition_from_filename(path):
    name = Path(path).name
    core = name.replace("is2re_", "").replace("_inference.csv", "")
    pairs = re.findall(r"([A-Z][a-z]?)(\d+)", core)
    return {elem: int(val) for elem, val in pairs}
