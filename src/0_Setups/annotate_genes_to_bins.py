'''
Created on 04.07.2021
@author: Sibylle Wilfling 
This program annotates genes that are contained in the gtf file to the respective bins and saves them in a new bin file in the data folder.  
This binfile is used in the new SMASH version to generate a modified output file with which the ITEM can work. 
This program is comparably slow (takes 7 hours for the first loop with 50.000 bins) and might be faster using bisect. 
As it is only performed once, I sticked with this slow version (pandas) (less error prone as bisect would have to work with indices of lists that we would create, then add them to the dataframe and so on...)
Only genes that are fully contained in the bin are saved.
'''

from gtfparse import read_gtf
import pandas as pd
import os
from init import *

#read in gtf file that contains information on genes
df = read_gtf(path_data + "STAR/Homo_sapiens.GRCh37.75.gtf.gz")
#locate only features that are genes
df = df[df["feature"] == "gene"]
#locate only "real" chromosomes and add "chr" to their numbers (1-> chr1)
df = df.loc[df["seqname"].isin(["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "X", "Y"])]
df["seqname"] = "chr" + df["seqname"]
#reset index (so you can just run through without problems as locating with index on the one hand side requires iloc and on the other hand side with column names requires loc)
df = df.reset_index(drop=True)



for binnr in [50000, 100000, 500000]:

	#read in the files that contain information on bins as given in SMASH paper
	dataframe = pd.read_csv(path_data_bins + "%s/bins.txt" %binnr, sep = "\t", header = None, names = ["chromosome", "bin_start", "absolute position (start)", "bin_end", "len(bin)", "mappings/bin"])

	#get informations on chromosome as dictionary (absolute startposition is of interest as it is needed to transform relative positions as given in GTF file to absolute positions as given in bins file
	#alternatively one could check the bins file for the chromosome and relative position -> two comparisons, more complex, more prone to errors
	input = open(path_data + "STAR/chromosome_positions.txt", "r")
	chromosome_dict = dict()	
	for x in input:
		arow = x.rstrip().split("\t")
		id = "chr" + arow[0]
		chromosome_dict[id] = arow[1]
	input.close()
	
	#create a new column called "genes" that holds a list with a placeholdergene that is removed later on
	dataframe["genes"] = dataframe.apply(lambda x: ["placeholder"], axis=1)

	#iterate through and add genes depending on starting and end position
	for ind in df.index:
		#to see progress
		print("working on %d/%d - %d bins" %(ind, len(df), binnr))
		#get the chromosome of gene
		thisChrom = df.loc[ind, "seqname"]
		#get relative position of gene and absolute position of the start of the alignment: add relative position + absolute position of chromosome start. Same applies to end position. 	
		thisChrompos = df.loc[ind, "start"] 
		thisAbspos_start = int(thisChrompos) + int(chromosome_dict[thisChrom])
		thisChrompos = df.loc[ind, "end"]
		thisAbspos_end = int(thisChrompos) + int(chromosome_dict[thisChrom])
		#locate all bins that contain parts of the gene (as bin starts are given, the length must be added to the startposition to countercheck whether the gene is within the bin)
		#add gene to "gene" column in all affected bins
		dataframe.loc[(dataframe["absolute position (start)"] + dataframe["len(bin)"]>= thisAbspos_start) & (dataframe["absolute position (start)"] <= thisAbspos_end), "genes"] = (dataframe.loc[:, "genes"]).apply(lambda x: x + [df.loc[ind, "gene_name"]])
	#genes are returned as list. Join list, remove placeholder gene
	dataframe["genes"] = dataframe["genes"].str.join(", ")
	dataframe["genes"] = dataframe["genes"].str.replace('placeholder, ', '')
	#for bins without genes
	dataframe["genes"] = dataframe["genes"].str.replace('placeholder', '')
	dataframe.to_csv(path_data_bins + "bins_%s_with_gene_annotation" %binnr, sep = "\t")
