'''Created 2020
@author: Sibylle Wilfling and Claudio Lottaz

This code gives an example to perform multiple analyses by SMASHsc for
single cell SMASH as developed in the Fraunhofer ITEM in Regensburg.
The example analyzes the available breast cancer cell data. The output
is subfolders of results/.
'''

import os
import sys
sys.path.append("0_Setups/") 
from init import * 
sys.path.append(path_src + "/1_SMASH/")  
import SMASHsc

folder_BRCA_lymphos = "P23c_SMASH_run4/"

'''
This performs the new version of SMASH on the data with a cutoff of 16 and a handling of duplicates with a logarithmic correction (default). 
'''

outdir = path_data_user + "SMASHsc_on_BRCA_and_lymphoblasts"
if not os.path.exists(outdir):
    os.mkdir(outdir)

#files involved in SMASH sorted alphabetically
filelist = sorted(os.listdir(path_data + folder_BRCA_lymphos))
path1list = filelist[::2]
path2list = filelist[1::2]
for i in range (0, len(path1list)):
    print("Running " + path1list[i] + " and " + path2list[i])
    SMASHsc.SMASHsc(path_data + folder_BRCA_lymphos + path1list[i], path_data + folder_BRCA_lymphos + path2list[i],
                    binnumbers, ["s"], outdir + "/" + path1list[i].split("_")[0], gettime = "yes", fullalignments = "yes",
                    onlygood = "y", cutoff = 16)

print("Data from: " + path_data + folder_BRCA_lymphos + "\n")
print("Number of bins:")
print(binnumbers)
print("Result directory: " + outdir + "\n")
