import itertools as it
import numpy as np
from ku_model.helperMethods import unique, count_metals, remove_zero_columns, multiplicity
from math import factorial

class LinearRegression():
	def __init__(self):
		self.keepIds = []	

	def weights(self, X, t, nMetals, zoneSizes):
		'''return optimized linear regression parameters (size: no. of features). 
		Implemented from 'Learning from Data', Abu-Mostafa et al. p. 86, without bias parameter
		X 			array (no. of samples x no. of features) 	features
		t 			array (no. of samples)						target values
		nMetals 	int											number of metals in alloy
		zoneSizes	tuple of ints								no. of atoms in each zone'''

		# remove columns that are pure zeros to avoid singular matrices later
		X, remIds, self.keepIds = remove_zero_columns(X) # remIds has ids between 1 and 35
		n = len(remIds)

		# if any columns were removed
		if n == 1:
			print('feature number %d was zero for all samples and has been disregarded.'
				  %remIds[0])
			print('This features will thus not influence predictions.')
		elif n > 1:
			print('features numbered %s were zero for all samples and have been disregarded.'
				  %', '.join(str(i) for i in remIds))
			print('These features will thus not influence predictions.')
		
		# calculate linear regression parameters
		XT = X.transpose()
		XTX = np.dot(XT, X)	
		b = np.dot(XT, t)
		w = np.linalg.lstsq(X, t)[0]  #Uses least squares to solve for w, which is more stable than inverting XTX
		print("len(w)", len(w), type(len(w))) 
		
		## center parameters around the average (except first zone)
		# number of adsorption ensembles
		print(zoneSizes[0]-1)
        

		
		# number of zones except adsorption ensemble zone
		nGroups = int((len(w) - 1) / nMetals)  # -1 for the extra electronegativity feature
		print(nGroups, type(nGroups))
		# initiate means of groups
		groupMeans = [0]*nGroups

		print("Before Centering:", w)
		
		# loop through weights in groups of "nMetals
		for g in range(nGroups):
			start, stop = g*nMetals+1,(g+1)*nMetals+1
			ws = w[start:stop]
			print(f"Group {g}")
			print("Start:Stop - ", start,":", stop)
			
			# subtract mean from all parameters
			mean = sum(ws) / len(ws)
			ws = [w0 - mean for w0 in ws]
			groupMeans[g] = mean
			
			# update w
			w[start:stop] = ws
			w[0] += zoneSizes[g] * mean
			
		# subtract group means from ensemble parameters
		print("After Centering:", w)
		return w

	def predicted_energies(self, X, w):
		'''return list of predicted energies (size: no. of samples)
		X (no. of samples x no. of features)	feature array
		w (no. of features)						linear regression parameters'''

		# if the number of features is greater than the number of parameters
		if len(X.T) > len(w):
			
			# if only one sample
			if X.ndim == 1:

				# keep only columns that have defined parameters
				X = X[self.keepIds]
			else:

				# keep only columns that have defined parameters
				X = X[:, self.keepIds]
		
		# return predicted energies
		return np.dot(X, w)

	def all_fingerprints(self, filename, w, nMetals, zoneSizes):
		'''write a csv file containing the number of each metal,
		the adsorption energy, and the multiplicity of all fingerprints.
		filename	String			name of csv file to save the output to
		w			list of floats	linear regression parameters
		nMetals		int				number of metals in the alloy, e.g. 5
		zoneSizes	list of ints	number of atoms in the fingerprint zones, e.g. (1, 6, 3)'''
		
		# ensembles within each zone 
		# e.g. [ [(0, ), (1, ), ...],
		#		 [(0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 1), ...], 
		#		 ... ]
		allZoneEns = [list(it.combinations_with_replacement(range(nMetals), zoneSize)) for zoneSize in zoneSizes]

		# transform ensembles into counts of metals within each zone
		# e.g. [ [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], ...],
		#		 [[6, 0, 0, 0, 0], [5, 1, 0, 0, 0], ...], 
		#		 ...]
		zoneCounts = [[count_metals(ens, nMetals) for ens in zoneEnss] for zoneEnss in allZoneEns]

		# number of ensembles of each zone
		# e.g. [5, 210, 35]
		nZoneEns = [len(zoneEnss) for zoneEnss in allZoneEns]
		print("ZoneEns:",nZoneEns)
		# number of lines of csv file
		# e.g. 36,750
		nLines = np.prod(nZoneEns)
		model=LinearRegression()

		# if lots of fingerprints are saved then save each adsorption ensemble as individual files
		saveEns = False
		print("Number of Lines",nLines)
		#if nLines > 1e6:
			#saveEns = True
			
			## redefine number of lines per file
			#nLines = nLines//nZoneEns[0]

		# initiate arrays
		counts = np.zeros((nLines, nMetals))
		energies = np.zeros(nLines)
		mults = np.zeros(nLines)
		print(nLines)


		print(saveEns)



		if saveEns:
			
			# reset arrays
			counts = np.zeros((nLines, nMetals), dtype='int64')
			energies = np.zeros(nLines, dtype='float')
			mults = np.zeros(nLines, dtype='int64')
			
			# reset counter
			i = 0
		# initiate counter
		i = 0
		for theseZoneCounts in it.product(*zoneCounts[0:]):
			
			# link zone counts together
			# e.g. [6, 0, 0, 0, 0, 3, 0, 0, 0, 0]
			zoneFp = list(it.chain.from_iterable(theseZoneCounts))
			print(np.shape(zoneFp))
			# append to adsorption fingerprint to make the final fingerprint
			fp = np.array([1]+zoneFp).reshape(1,-1)[0]
			print(fp)
			print(np.shape(fp))

			# predict energy
			energies[i] = model.predicted_energies(fp, w)

			# count of metals of fingerprint
			# e.g. [10, 0, 0, 0, 0]
			counts[i] = (
							sum(np.array(thisZoneCounts) for thisZoneCounts in theseZoneCounts))
							
			# multiplicity of fingerprint	
			# e.g. 1
			mults[i] = (
						np.prod([multiplicity(zoneSize, zoneCount) 
						for zoneSize, zoneCount in zip(zoneSizes[1:], theseZoneCounts)]))
			
			# increment counter
			i += 1

			print("Index:",i,"Fingerprint:", fp, "Count:", (sum(np.array(thisZoneCounts) for thisZoneCounts in theseZoneCounts)),
					"Multiplicity", (
						np.prod([multiplicity(zoneSize, zoneCount) 
						for zoneSize, zoneCount in zip(zoneSizes[1:], theseZoneCounts)])) )
			print("Counts", )
			#print("Energy:", model.predicted_energies(fp, w))
		
		if not saveEns:
		
			# save csv		
			output = np.c_[counts, energies, mults]
			np.savetxt(filename, output, fmt=['%d']*nMetals+['%.5f']+['%d'], delimiter=',')



			