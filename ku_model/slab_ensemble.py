from ase import Atoms
from ku_model.helperMethods import count_atoms, sortMetals
import itertools as it
import numpy as np

class Slab(object):
	'''slab class '''
	def __init__(self,metals, atoms=None, ):
		self.atoms = atoms		# Atoms object
		self.slab3x3 = None		# atoms repeated 3x3x1
		self.site = None		# adsorption site ('onTop','hcp','fcc')
		self.metals = metals

	
	def get_site(self):
		'''return the id and type of metal in sublayer, return None if no metal
		and update the instance variable 'site' with either 'hcp' or 'fcc' '''
		ensSym, ensIds = self.closest(layer=1,start=1,stop=3) # define ensemble
		slab3x3 = self.slab3x3
		
		ensPos = slab3x3.get_positions()[ensIds][:,0:2] # (3x2), ensemble x,y positions
		triangle = Triangle(ensPos[0],ensPos[1],ensPos[2]) # the ensemble triangle
		
		subIds = [atom.index for atom in slab3x3 if atom.tag == 2] # sublayer atom ids
		subPos = slab3x3.get_positions()[subIds][:,0:2] # (36x2), sublayer x,y positions
		
		count, hcp = 0, False
		for i,pos in enumerate(subPos):
			if triangle.within(pos): # if submetal is within triangle
				count += 1
				hcp = True # metal underneath, so hcp hole detected
				subId = subIds[i]
				symbols = slab3x3.get_chemical_symbols()
				subMetal = symbols[subId]
		if count > 1:
			print('Warning: %i metals detected in hcp hole' % count)
		if hcp:
			self.site = 'hcp'
			return subMetal, subId
		else:
			self.site = 'fcc'
			return None, None
	
	def adsorbate_id(self):
		'''return id for the adsorbing atom'''
		
		# number of times to extend slab in x and y direction		
		n = 3

		# extend slab
		slab3x3 = self.atoms.repeat((n, n, 1))
		self.slab3x3 = slab3x3

		# ids of adsorbate atoms on 3x3 slab
		adsIds = np.array([atom.index for atom in slab3x3 if atom.tag == 0])

		# number of atoms in adsorbate (e.g. two atoms in OH)
		nAdsAtoms = int(len(adsIds) / (n*n))

		# indices of ids of adsorbing atoms
		keepIds = range(0, len(adsIds), nAdsAtoms)

		# ids of adsorbing atoms
		adsIds = adsIds[keepIds]

		# reshape to square matrix
		adsIds = adsIds.reshape((n, n))

		# return the id of the central adsorbing atom
		nHalf = int(n/2)
		return adsIds[nHalf, nHalf]
	
	def closest(self,layer,start,stop):
		'''return a list of symbols and ids for atoms closest to the adsorbate
		in the layer given (1: surface, 2: subsurface) in the interval [start,stop],
		e.g. for the 3 closest: [1,3]; the 9 next closest: [4,12]'''
		# atom ids
		adsId = self.adsorbate_id()
		slab3x3 = self.slab3x3
		layerIds = [atom.index for atom in slab3x3 if atom.tag == layer]
		layerDist = slab3x3.get_distances(adsId,layerIds) # dist from adsorbate for the layer
		indexedDist = [[layerIds[i],layerDist[i]] for i in range(len(layerDist))] # unite lists
		sortedDist = sorted(indexedDist,key=lambda x: x[1])[start-1:stop] # sort atom ids by distance
		ids = [] # ids of interest
		for i,dist in sortedDist:
			ids.append(i) # make a separate sorted list of ids
		
		# atom symbols
		symbols = slab3x3.get_chemical_symbols()
		symbols = np.array(symbols) # convert into array to extract list of indices given
		zoneSym = list(symbols[ids]) # zone symbols of interest
		indexedSym = [[zoneSym[i],ids[i]] for i in range(len(ids))]
		sortedSym = sorted(indexedSym,key=lambda x: x[1]) # sort metals by atom id
		zoneSym = []
		ids = []
		for metal,atomId in sortedSym:
			zoneSym.append(metal)
			ids.append(atomId)
		return zoneSym, ids
	
			
	
	def ensemble_2a(self,onTop=False):
		'''return ensemble atom symbols
		onTop:	if True, return the symbol closest to adsorbate, else the 3 closest'''
		if onTop:
			return self.closest(layer=2,start=1,stop=3)[0]
		else:
			return self.closest(layer=2,start=1,stop=3)[0]
		
	def ensemble_j(self,onTop=False):
		'''return ensemble atom symbols
		onTop:	if True, return the symbol closest to adsorbate, else the 3 closest'''
		if onTop:
			return self.closest(layer=3,start=1,stop=1)[0]
		else:
			return self.closest(layer=3,start=1,stop=1)[0]
	
	def surface(self, onTop=False):
		'''return the neighbour surface symbols of the ensemble
		onTop:	if True, return the 6 symbols closest, else the 9 closest including double
		counting to 12 symbols'''
		if onTop:
			return self.closest(layer=1,start=2,stop=7)[0]
		else:
			return (self.closest(layer=1,start=4,stop=6)[0]*2 +
				   self.closest(layer=1,start=7,stop=12)[0])
		
	def surface_j(self, onTop=False):
		'''return the neighbour surface symbols of the ensemble
		onTop:	if True, return the 6 symbols closest, else the 9 closest including double
		counting to 12 symbols'''
		if onTop:
			return self.closest(layer=1,start=2,stop=7)[0]
		else:
			return self.closest(layer=3,start=2,stop=7)[0]

	def subsurface(self,onTop=False):
		'''return the symbols for the nearest subsurface neighbours of the ensemble
		onTop:	if True, return the 3 symbols closest in subsurface, else 7 (hcp) or 6 (fcc)'''
		if onTop:
			return self.closest(layer=2,start=1,stop=3)[0]
		
		if self.site == None:
			self.get_site() # update the instance variable site with 'hcp' or 'fcc'
		
		if self.site == 'fcc':
			return (self.closest(layer=2,start=1,stop=3)[0]*2 +
				   self.closest(layer=2,start=4,stop=6)[0])
		elif self.site == 'hcp':
			return (self.closest(layer=2,start=1,stop=1)[0]*3 +
				   self.closest(layer=2,start=2,stop=7)[0])
		else:
			raise ValueError('the site was not classified')
	
	def surface_near(self,onTop=False):
		'''return nearest surface neighbour symbols of the ensemble
		onTop:	if True, return the 6 symbols closest, else the 3 closest'''
		if onTop:
			return self.closest(layer=1,start=2,stop=7)[0]
		else:
			return self.closest(layer=1,start=4,stop=6)[0]
	
	def surface_far(self): # on-top not available --> unfeasible
		'''return the symbols for the 6 furthest surface neighbours of the ensemble'''
		return self.closest(layer=1,start=7,stop=12)[0]
	
		
	def subsurface_2a(self,onTop=False):
		'''return the symbols for the nearest subsurface neighbours of the ensemble
		onTop:	if True, return the 3 symbols closest in subsurface, else 1 (hcp) or 3 (fcc)'''
		
		if onTop:
			specified_atoms = self.closest(layer=2,start=1,stop=3)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		
		if self.site == None:
			self.get_site() # update the instance variable site with 'hcp' or 'fcc'
		
		if self.site == 'fcc':
			specified_atoms = self.closest(layer=2,start=1,stop=3)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		elif self.site == 'hcp':
			specified_atoms = self.closest(layer=2,start=1,stop=1)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		else:
			raise ValueError('the site was not classified')
		
		
	def subsurface_2b(self,onTop=False): # on-top not available --> unfeasible
		'''return the symbols for the 6 (hcp) or 3 (fcc) furthest subsurface neighbours of
		the ensemble'''
		if onTop:
			specified_atoms = self.closest(layer=2,start=4,stop=6)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		if self.site == None:
			self.get_site() # update the instance variable site with 'hcp' or 'fcc'

		if self.site == 'hcp':
			specified_atoms = self.closest(layer=2,start=2,stop=7)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		elif self.site == 'fcc':
			specified_atoms = self.closest(layer=2,start=4,stop=6)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		else:
			raise ValueError('the hollow site is neither fcc nor hcp')
	def subsurface_2c(self,onTop=False): # on-top not available --> unfeasible
		'''return the symbols for the 6 (hcp) or 3 (fcc) furthest subsurface neighbours of
		the ensemble'''
		if onTop:
			specified_atoms = self.closest(layer=2,start=7,stop=12)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		if self.site == None:
			self.get_site() # update the instance variable site with 'hcp' or 'fcc'

		if self.site == 'hcp':
			specified_atoms = self.closest(layer=2,start=2,stop=7)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		elif self.site == 'fcc':
			specified_atoms = self.closest(layer=2,start=7,stop=12)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		else:
			raise ValueError('the hollow site is neither fcc nor hcp')

		
	def subsurface_3a(self,onTop=False):
		'''return the symbols for the nearest subsurface neighbours of the ensemble
		onTop:	if True, return the 3 symbols closest in subsurface, else 1 (hcp) or 3 (fcc)'''
		
		if onTop:
			specified_atoms = self.closest(layer=3,start=1,stop=3)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

		else:
			specified_atoms = self.closest(layer=3,start=1,stop=1)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

	def subsurface_3b(self, onTop=False): # on-top not available --> unfeasible
		'''return the symbols for the 6 (hcp) or 3 (fcc) furthest subsurface neighbours of
		the ensemble'''
		if onTop:
			specified_atoms = self.closest(layer=3,start=4,stop=6)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

		else:
			specified_atoms = self.closest(layer=3,start=2,stop=7)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		
	def subsurface_3c(self, onTop=False):
		'''return the neighbour surface symbols of the ensemble
		onTop:	if True, return the 6 symbols closest, else the 9 closest including double
		counting to 12 symbols'''
		if onTop:
			specified_atoms = self.closest(layer=3,start=7,stop=12)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
		else:
			specified_atoms = self.closest(layer=3,start=8,stop=10)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

	def subsurface_4a(self,onTop=False):
		'''return the symbols for the nearest subsurface neighbours of the ensemble
		onTop:	if True, return the 3 symbols closest in subsurface, else 1 (hcp) or 3 (fcc)'''
		
		if onTop:
			specified_atoms = self.closest(layer=4,start=1,stop=1)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

		else:
			specified_atoms = self.closest(layer=4,start=1,stop=3)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

	def subsurface_4b(self,onTop=False):
		'''return the symbols for the nearest subsurface neighbours of the ensemble
		onTop:	if True, return the 3 symbols closest in subsurface, else 1 (hcp) or 3 (fcc)'''
		
		if onTop:
			specified_atoms = self.closest(layer=4,start=2,stop=7)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

		else:
			specified_atoms = self.closest(layer=4,start=4,stop=6)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)
	def subsurface_4c(self,onTop=False):
		'''return the symbols for the nearest subsurface neighbours of the ensemble
		onTop:	if True, return the 3 symbols closest in subsurface, else 1 (hcp) or 3 (fcc)'''
		
		if onTop:
			specified_atoms = self.closest(layer=4,start=8,stop=13)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

		else:
			specified_atoms = self.closest(layer=4,start=7,stop=12)[0]
			return specified_atoms, self.get_electronegativity_correction(self.metals, specified_atoms)

	def distorted(self,threshold=1.10):
		'''return True if a surface atom has distorted more than the threshold in the z direction,
		False otherwise
		threshold:	fraction slab height after vs. before allowance, eg. 1.10 allows for a 10%
					increase in the slab height'''

		atoms = self.atoms

		dist = atoms.get_distance(0,1) # 2 bottom layer atoms distance
		layerDistInit = dist*np.sqrt(2.)/np.sqrt(3.) # initial layer separation distance
		heightInit = 3*layerDistInit # initial slab height
		heightLim = heightInit*threshold # max allowed slab height after relaxation

		surIds, botIds = [], []
		for atom in atoms: 
			if atom.tag == 2:
				surIds.append(atom.index) # surface atom ids
			if atom.tag == 5:
				botIds.append(atom.index) # bottom layer atom ids

		zsSur = atoms.get_positions()[surIds,2]
		zsBot = atoms.get_positions()[botIds,2] # all equal to the vacuum height, eg. 7.5
		zs = zsSur-zsBot
		maxZ = max(zs)
		
		if maxZ > heightLim:
			return True # slab is distorted beyond the threshold
		else:
			return False # slab is not distorted beyond the threshold
			
	def onTop(self, onTopDist=0.70):
		'''return True if x,y distance between adsorbate and closest surface metal is below
		threshold and False otherwise'''
		adsId = self.adsorbate_id() # adsorbate id
		metalId = self.closest(1, 1, 1)[1] # closest surface metal id
		dist = self.slab3x3.get_distance(adsId, metalId, vector=True)
		xyDist = np.sqrt(dist[0]**2 + dist[1]**2)
		
		if xyDist < onTopDist:
			return True
		else:
			return False	

	#Lattice parameter of pure metals from DFT calculations (in Å)
	def get_strain_correction(self, Ir_lc = 3.862085631, Pd_lc = 3.912738272, Pt_lc = 3.944507491, Rh_lc = 3.807330450, Ru_lc = 3.787410712):
		# Implementation for getting strain correction
		atom_list = self.closest(layer=1, start=1, stop=9)[0] + self.closest(layer=2, start=1, stop=9)[0] + self.closest(layer=3, start=1, stop=9)[0] + self.closest(layer=4, start=1, stop=9)[0] + self.closest(layer=5, start=1, stop=9)[0]

		Ir, Pd, Pt, Rh, Ru = 0, 0, 0, 0, 0
		for atom in atom_list:
			if atom == "Ir":
				Ir += 1
			elif atom == "Pd":
				Pd += 1
			elif atom == "Pt":
				Pt += 1
			elif atom == "Rh":
				Rh += 1
			elif atom == "Ru":
				Ru += 1
		a_alloy = (Ir_lc * Ir + Pd_lc * Pd + Pt_lc * Pt + Rh_lc * Rh + Ru_lc * Ru)/45
		print(f"Ir: {Ir}, Pd: {Pd}, Pt: {Pt}, Rh: {Rh}, Ru: {Ru}")
		print(f"Alloy lattice parameter: {a_alloy} Å")

		strain_pct = (a_alloy - Pt_lc) / Pt_lc * 100
		print(f"Strain percentage relative to Pt: {strain_pct:.2f}%")
				
		return strain_pct
	
	def get_electronegativity_correction(self, metals, specified_atoms):
		# Implementation for getting electronegativity correction
		electronegativities = {
			'Ir': 2.20, 'Pd': 2.20, 'Pt': 2.28, 'Rh': 2.28, 'Ru': 2.20
		}
		

		electronegativity_sum = 0
		for atom in specified_atoms:
			if atom in metals:
				electronegativity_relative_to_pt = electronegativities[atom] - electronegativities['Pt']
				electronegativity_sum += electronegativity_relative_to_pt
		
		electronegativity_correction = electronegativity_sum 
		#print(f"Electronegativity correction: {electronegativity_correction:.2f}")
		
		return electronegativity_correction

	def features(self, metals, onTop=False, zones=['ens', 's', 'ss']):
		'''return a list of counts for each metal in each zone in the slab, ensembles are given
		a 1 for the type of ensemble present
		metals:		list of reference metals to do the counting according to
		onTop:	 	set True if modelling an on-top adsorption
		zones:		list of zones to consider ['ens','sn','ssn','sf','ssf']
					ens: 	ensemble
					{s  :	surface
					ss :	subsurface  }
					{sn : 	surface near
					ssn: 	subsurface near
					sf : 	surface far
					ssf: 	subsurface far}'''
		
		feature = []
		layer2_eneg, layer3_eneg, layer4_eneg = 0, 0, 0
		
		for zone in zones:

			if zone == 'ens_2a':
				ensSize = 3
				siteSym = self.ensemble_2a(onTop)
				ensCombs = [list(comb) for comb in it.combinations_with_replacement(metals,ensSize)]
				siteSym = sortMetals(siteSym,metals) # sort the ensemble symbols accorrding to metals
				for ensComb in ensCombs:
					if ensComb == siteSym:
						feature.append(1)
					else:
						feature.append(0) # this position in x is 0
			elif zone == 'ens_2b':
				ensSize = 3
				siteSym = self.subsurface_2b(onTop)[0]
				ensCombs = [list(comb) for comb in it.combinations_with_replacement(metals,ensSize)]
				siteSym = sortMetals(siteSym,metals) # sort the ensemble symbols accorrding to metals
				for ensComb in ensCombs:
					if ensComb == siteSym:
						feature.append(1)
					else:
						feature.append(0) # this position in x is 0
			elif zone == 'ens_3a':
				if onTop:
					ensSize = 3
					siteSym = self.subsurface_3a(onTop)[0]
					ensCombs = [list(comb) for comb in it.combinations_with_replacement(metals,ensSize)]
					siteSym = sortMetals(siteSym,metals) # sort the ensemble symbols accorrding to metals
					for ensComb in ensCombs:
						if ensComb == siteSym:
							feature.append(1)
						else:
							feature.append(0) # this position in x is 0
			elif zone == 'ens_3b':
				if onTop:
					ensSize = 3
					siteSym = self.subsurface_3b(onTop)[0]
					ensCombs = [list(comb) for comb in it.combinations_with_replacement(metals,ensSize)]
					siteSym = sortMetals(siteSym,metals) # sort the ensemble symbols accorrding to metals
					for ensComb in ensCombs:
						if ensComb == siteSym:
							feature.append(1)
						else:
							feature.append(0) # this position in x is 0
			elif zone == 'ens_3c':
				if not onTop:
					ensSize = 3
					siteSym = self.subsurface_3c(onTop)[0]
					ensCombs = [list(comb) for comb in it.combinations_with_replacement(metals,ensSize)]
					siteSym = sortMetals(siteSym,metals) # sort the ensemble symbols accorrding to metals
					for ensComb in ensCombs:
						if ensComb == siteSym:
							feature.append(1)
						else:
							feature.append(0) # this position in x is 0
			elif zone == 'ens_4a':
				if not onTop:
					ensSize = 3
					siteSym = self.subsurface_4a(onTop)[0]
					ensCombs = [list(comb) for comb in it.combinations_with_replacement(metals,ensSize)]
					siteSym = sortMetals(siteSym,metals) # sort the ensemble symbols accorrding to metals
					for ensComb in ensCombs:
						if ensComb == siteSym:
							feature.append(1)
						else:
							feature.append(0) # this position in x is 0
			elif zone == 'ens_4b':
				if not onTop:
					ensSize = 3
					siteSym = self.subsurface_4b(onTop)[0]
					ensCombs = [list(comb) for comb in it.combinations_with_replacement(metals,ensSize)]
					siteSym = sortMetals(siteSym,metals) # sort the ensemble symbols accorrding to metals
					for ensComb in ensCombs:
						if ensComb == siteSym:
							feature.append(1)
						else:
							feature.append(0) # this position in x is 0
	
			elif zone == 'ens_j':
				ensSize = 1
				siteSym = self.ensemble_j(onTop)
				ensCombs = [list(comb) for comb in it.combinations_with_replacement(metals,ensSize)]
				siteSym = sortMetals(siteSym,metals) # sort the ensemble symbols accorrding to metals


				for ensComb in ensCombs:
					if ensComb == siteSym:
						feature.append(1)
					else:
						feature.append(0) # this position in x is 0
			elif zone == 's':
				sSym = self.surface(onTop) # symbols including double counting
				sCount = count_atoms(sSym,metals)
				feature += sCount
			elif zone == 's_j':
				sSym_j = self.surface_j(onTop) # symbols including double counting
				sCount_j = count_atoms(sSym_j,metals)
				feature += sCount_j
			elif zone == 'ss':
				ssSym = self.subsurface(onTop) # symbols including double counting
				ssCount = count_atoms(ssSym,metals)
				feature += ssCount
			elif zone == 'sn':
				snSym = self.surface_near(onTop)
				snCount = count_atoms(snSym,metals)
				feature += snCount
			elif zone == 'sf':
				sfSym = self.surface_far()
				sfCount = count_atoms(sfSym,metals)
				feature += sfCount
			elif zone == 'ss2a':
				ss2aSym = self.subsurface_2a(onTop)[0]
				ss2aCount = count_atoms(ss2aSym,metals)
				layer2_eneg += self.subsurface_2a(onTop)[1]
				feature += ss2aCount
			elif zone == 'ss2b':
				ss2bSym = self.subsurface_2b(onTop)[0]
				ss2bCount = count_atoms(ss2bSym,metals)
				layer2_eneg += self.subsurface_2b(onTop)[1]
				feature += ss2bCount
			elif zone == 'ss2c':
				ss2cSym = self.subsurface_2c(onTop)[0]
				ss2cCount = count_atoms(ss2cSym,metals)
				layer2_eneg += self.subsurface_2c(onTop)[1]
				feature += ss2cCount
			elif zone == 'ss3a':
				ss3aSym = self.subsurface_3a(onTop)[0]
				ss3aCount = count_atoms(ss3aSym,metals)
				layer3_eneg += self.subsurface_3a(onTop)[1]
				feature += ss3aCount
			elif zone == 'ss3b':
				ss3bSym = self.subsurface_3b(onTop)[0]
				ss3bCount = count_atoms(ss3bSym,metals)
				layer3_eneg += self.subsurface_3b(onTop)[1]
				feature += ss3bCount
			elif zone == 'ss3c':
				ss3cSym = self.subsurface_3c(onTop)[0]
				ss3cCount = count_atoms(ss3cSym,metals)
				layer3_eneg += self.subsurface_3c(onTop)[1]
				feature += ss3cCount
			elif zone == 'ss4a':
				ss4a_Sym = self.subsurface_4a(onTop)[0]
				ss4aCount = count_atoms(ss4a_Sym,metals)
				layer4_eneg += self.subsurface_4a(onTop)[1]
				feature += ss4aCount
			elif zone == 'ss4b':
				ss4b_Sym = self.subsurface_4b(onTop)[0]
				ss4bCount = count_atoms(ss4b_Sym,metals)
				layer4_eneg += self.subsurface_4b(onTop)[1]
				feature += ss4bCount
			elif zone == 'ss4c':
				ss4c_Sym = self.subsurface_4c(onTop)[0]
				ss4cCount = count_atoms(ss4c_Sym,metals)
				layer4_eneg += self.subsurface_4c(onTop)[1]
				feature += ss4cCount
		for layer_eneg in [layer2_eneg, layer3_eneg, layer4_eneg]:
			print(f"Layer electronegativity correction: {layer_eneg:.2f}")
			feature.append(layer_eneg) # add electronegativity correction as a feature at the end of the list
		feature.append(self.get_strain_correction()) # add strain correction as a feature at the end of the list	
		return feature

# --- helper triangle class, to classify hollow sites --- #
class Triangle(object):
	'''triangle class'''
	def __init__(self,p1,p2,p3):
		self.p1 = np.array(p1)
		self.p2 = np.array(p2)
		self.p3 = np.array(p3)
	
	def within(self,p):
		'''return True if the point p is within the triangle, False if not.
		Implementation from http://mathworld.wolfram.com/TriangleInterior.html'''
		v = np.array(p)
		v0 = self.p1
		v1 = self.p2-v0
		v2 = self.p3-v0
		detvv2 = np.cross(v,v2)
		detv0v2 = np.cross(v0,v2)
		detv1v2 = np.cross(v1,v2)
		detvv1 = np.cross(v,v1)
		detv0v1 = np.cross(v0,v1)
		a = (detvv2-detv0v2)/detv1v2
		b = -(detvv1-detv0v1)/detv1v2
		if a > 0 and b > 0 and a+b < 1:
			return True
		else:
			return False