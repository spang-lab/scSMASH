import os

#this file holds the different paths so that they only need to be changed once
path_src = os.getcwd() + "/"
path_src = path_src.replace("0_Setups/", "")
path_src = path_src.replace("1_SMASH/", "")
path_data = path_src.replace("src/", "data/")
path_data_bins = path_data + "sample_bins/"
path_data_user = path_src.replace("src/","results/")

#list of available binnumbers
binnumbers = [50000, 100000, 500000]
