# Sensitivity analysis of nonlinear models using stiff parameter modes
# Caleb Clay Reagor, Sanjana Gupta & James R. Faeder
# Updated 1 October 2019
################################################################################

# Singular Value Decomposition for subspace selection and analysis
# written for python v3.7
# execute file via command line (will not work properly in IDLE)

## dependencies:
## numpy
## scipy
## sklearn
## progressbar

## directions:
## place this file in a directory along with a csv file wherein each row
## corresponds to a parameter set with n parameters (columns = parameters);
## the rightmost value should correspond to the behavior of interest for that
## parameter set (= n + 1 columns)

## name of input file:
data_csv = 'parameter_space.csv'

## 3 output files:
## component_loadings.csv: n x n matrix of parameter weights with columns
## corresponding to components and rows corresponding to the original parameters
## columns: L --> R = First --> Last component; rows: top --> bottom = left -->
## right parameter in input file

## sensitivities.csv: sensitivity indices for each component; top --> bottom =
## First --> Last component (n rows)

## subspace.csv: each row corresponds to a parameter set with n parameters, n
## component values for the parameter set and the behavior of interest for the
## parameter set (= 2n + 1 columns)
## columns: L --> R = left --> right parameter in input file --> First --> Last
## component --> behavior of interest

################################################################################
# this code chooses a parameter subspace to maximize the correlation between
# the last component value and behavior of interest by performing pca using a
# sliding window at some discrete number of intervals (default = 100)
intervals = 100

import csv
import math
import itertools
import operator

import numpy as np
import scipy
import sklearn
import progressbar

from itertools import chain
from scipy import special
from scipy import stats
from sklearn.decomposition import PCA

with open(data_csv, 'r') as f:
  reader = csv.reader(f,quoting=csv.QUOTE_NONNUMERIC)
  raw_data = list(reader)
  # raw_data:
  # nested list, with inner lists = [n parameters in set (same order as input
  # file), behavior]; outer list: first --> last = top --> bottom row in input
  # file

n = len(raw_data[0])
data_list = n*[None]
for i in range(n):
    data_list[i] = [x[i] for x in raw_data]
    # data_list:
    # nested list, with inner lists = [all values of one parameter or behavior
    # in parameter space]; outer list: first --> last = 1st --> nth parameter -
    # -> behavior; inner lists: first --> last = top --> bottom row in input
    # file
    

# removing outliers (equivalent to 'isoutlier' in Matlab)
behavior_median = np.nanmedian(data_list[-1])
abs_dev = data_list[-1].copy()
abs_dev[:] = [abs(x - behavior_median) for x in abs_dev]
c = (-1)/(math.sqrt(2)*scipy.special.erfcinv(3/2))
scaled_mad = c*np.nanmedian(abs_dev)
outliers = len(data_list[-1])*[None] # 'True' if outlier
for i in range(len(data_list[-1])):
    if abs(data_list[-1][i]-behavior_median) > 3*scaled_mad:
        outliers[i] = True
    else:
        outliers[i] = False

# nested list corresponding to filtered data_list (same structure as data_list)
data_list_filtered = len(data_list)*[None] 
for i in range(len(data_list)):
    temp = [x for x, y in zip(data_list[i], outliers) if y == False]
    data_list_filtered[i] = temp

breaks = np.linspace(min(data_list_filtered[-1]),max(data_list_filtered[-1]),
                     num=intervals)

## testing every subspace: breaks(j) < subspace < breaks(k)

# preallocating results
results_accu = 0
for j in range(intervals):
    for k in range(intervals):
        if breaks[j] < breaks[k]:
            results_accu += 1

results = results_accu*[None]
# results:
# nested list, with inner lists = [breaks[j], breaks[k], R]

pca = PCA(n_components=len(data_list_filtered)-1)

# progress bar
print('\nFinding optimal subspace using SVD-based subspace selection: \n')
bar = progressbar.ProgressBar(maxval=results_accu)
bar.start()

# SVD-based subspace selection
for j in range(intervals):
    for k in range(intervals):
        if breaks[j] < breaks[k]:
            # preallocating subspace
            subspace_accu = 0
            for i in range(len(data_list_filtered[-1])):
                if (data_list_filtered[-1][i] > breaks[j]) and (
                    data_list_filtered[-1][i] < breaks[k]):
                    subspace_accu += 1
            # compiling subspace
            subspace = subspace_accu*[None]
            behavior_subspace = subspace_accu*[None]
            skipped_sets = 0
            for i in range(len(data_list_filtered[-1])):
                if (data_list_filtered[-1][i] > breaks[j]) and (
                    data_list_filtered[-1][i] < breaks[k]):
                    subspace[i-skipped_sets] = [x[i] for x in
                                                data_list_filtered[:-1]]
                    behavior_subspace[i-skipped_sets] = data_list_filtered[-1][i]
                else:
                    skipped_sets += 1
            # updating results
            idx = next(x for x in range(len(results)) if results[x] is None)
            if len(subspace) > 1000:
                # normalizing parameters in subspace before SVD
                z_scored_params = stats.zscore(subspace, axis=0)
                # SVD of z-scored parameters in subspace
                score = pca.fit_transform(z_scored_params)
                # correlate last component value and behavior
                last_component = [x[-1].item() for x in score]
                corr_mat = np.corrcoef(last_component,behavior_subspace)
                R = corr_mat[0][1]
                results[idx] = [breaks[j],breaks[k],R]
            else:
                results[idx] = [None, None, 0]
            bar.update(idx)

bar.finish()

# performing SVD on final, maximized subspace
R_vals = [abs(x[2]) for x in results]
I, abs_R = max(enumerate(R_vals), key=operator.itemgetter(1))
wind_start = results[I][0]
wind_end = results[I][1]
R = results[I][2]
print('\nSubspace interval in behavior distribution: ')
print('['+str(wind_start)+', '+str(wind_end)+']\n')

# preallocating subspace
subspace_accu = 0
for i in range(len(data_list_filtered[-1])):
    if (data_list_filtered[-1][i] > wind_start) and (
        data_list_filtered[-1][i] < wind_end):
        subspace_accu += 1

# compiling subspace
subspace = subspace_accu*[None]
behavior_subspace = subspace_accu*[None]
skipped_sets = 0
for i in range(len(data_list_filtered[-1])):
    if (data_list_filtered[-1][i] > wind_start) and (
        data_list_filtered[-1][i] < wind_end):
        subspace[i-skipped_sets] = [x[i] for x in
                                    data_list_filtered[:-1]]
        behavior_subspace[i-skipped_sets] = data_list_filtered[-1][i]
    else:
        skipped_sets += 1

# normalizing parameters in subspace before SVD
z_scored_params = stats.zscore(subspace, axis=0)

# SVD of z-scored parameters in subspace
score = pca.fit_transform(z_scored_params)

output = [list(chain.from_iterable([[x for x in subspace[i]],
                                    [x.item() for x in score[i]],
                                    [behavior_subspace[i]]])) for i in range(len(subspace))]

# writing output files with results
coeff_array = pca.components_
coeff = coeff_array.tolist()
corr_mat = np.corrcoef([list(chain.from_iterable([[x.item() for x in score[i]],
                                                 [behavior_subspace[i]]])) for i in range(len(subspace))],rowvar=False)
sensitivities = [[abs(x)] for x in corr_mat[-1][0:-1]]

with open('component_loadings.csv', 'w', newline='') as csvfile:
    writer = csv.writer(csvfile)
    for column in zip(*[x for x in coeff]):
        writer.writerow(column)
    
with open('sensitivities.csv', 'w', newline='') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerows(sensitivities)

with open('subspace.csv', 'w', newline='') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerows(output)

print('Exported results as CSV files to directory')
