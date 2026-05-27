# -*- coding: utf-8 -*-
"""
Created 11.05.2020
@author: Sibylle Wilfling
This script does the setup (installs required packages, builds databases etc.) based only on the default conda environment that can be created by students on the Spang PCs. 
Everything of the code for the master thesis is run in the conda environment master. Python version was 3.7 in the beginning and is 3.8.5 now.
Another presetting needed is an empty git directory added here or getting this code from gitlab.spang (code based on this structure of "data", "src" etc.). 
Otherwise, the folders need to be created by hand. 
Start this program from the folder it is contained in. 
"""

import os
import sys
import urllib.request
from urllib.request import urlretrieve
from subprocess import PIPE, Popen
from init import *

if str(input("WARNING: If this program isn't started from the folder it is contained in (0_setups), it won't work. To proceed, enter y.")) != "y":
	sys.exit()

	
#####################################################
################packages#############################
#####################################################


if str(input("Would you like to install packages? Then enter y.")) == "y": 
	
	print("\nWhen installing, ignore the \"The following packages will be SUPERSEDED by a higher-priority channel\" warnings - they are due to conflicting packages (as parts of other packages) that will overwrite each other every single time. It doesn't matter which one of them is installed. \n")

	#pysam v0.15.3 with: 
	Popen(["conda",  "install", "-c", "bioconda", "pysam"]).wait()

	#STAR v2.7.3a
	Popen(["conda",  "install", "-c", "bioconda", "star"]).wait()

	#Install Biopython v1.76(not really needed for code, but good to look at fastas and fastqs)
	Popen(["conda",  "install", "-c", "anaconda", "biopython"]).wait()

	#Install Java 8.45.14 (needed for BBDuk)
	Popen(["conda",  "install", "-c", "cyclus", "java-jdk"]).wait()

	#Install matplotlib 3.1.3 (needed to be called twice when installed by Sibylle - might be the same when installing by default again... or something went wrong in my installation initially, idk)
	Popen(["conda",  "install", "matplotlib"]).wait()

	#Install pandas 1.0.3
	Popen(["conda",  "install", "pandas"]).wait()

	#Install DNAcopy 1.60.0 (needed for R code!) 
	Popen(["conda",  "install", "-c", "bioconda", "bioconductor-dnacopy"]).wait()

	#Install seqtk-1.3 (for handling fastqs)
	Popen(["conda",  "install", "-c", "bioconda", "seqtk"]).wait()
	
	#Install venn 0.1.3 (graphics)
	Popen(["pip",  "install", "venn"]).wait()
    
    #Install openpyxl (to save pandas df as excel) v3.0.9
	Popen(["conda",  "install", "-c", "anaconda", "openpyxl"]).wait()

######################################################
########STAR setup - Building genome indices##########
######################################################

#new version would be here: ftp://ftp.ensembl.org/pub/release-100/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz and ftp://ftp.ensembl.org/pub/release-100/gtf/homo_sapiens/Homo_sapiens.GRCh38.100.gtf.gz
#bins in SMASH rely on GRCH37, so the new version was not used.
#please note that the files from the FTP server are not deleted, although they are no longer needed once the genome index is built (reproducability reasons...)

if not os.path.exists(path_data + "STAR/"):
    os.mkdir(path_data + "STAR/")
#for creating the STAR database, these two files are needed:
b
#genome
if not os.path.exists(path_data + "STAR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz"):
	urllib.request.urlretrieve("ftp://ftp.ensembl.org/pub/release-75/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz", path_data + "STAR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz")
#GTF file 
if not os.path.exists(path_data + "STAR/Homo_sapiens.GRCh37.75.gtf.gz"):
	urllib.request.urlretrieve("ftp://ftp.ensembl.org/pub/release-75/gtf/homo_sapiens/Homo_sapiens.GRCh37.75.gtf.gz", path_data + "STAR/Homo_sapiens.GRCh37.75.gtf.gz")

#build STAR genome index. Overhang: was set to 300 (read about 300 bp) 
if not os.path.exists(path_data + "STAR/SAindex"):			
	#unzip data
	if os.path.exists(path_data + "STAR/Homo_sapiens.GRCh37.75.gtf.gz"):
		print("Unzipping GTF file.")
		Popen(["gunzip", path_data + "STAR/Homo_sapiens.GRCh37.75.gtf.gz"]).wait()
	if os.path.exists(path_data + "STAR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz"):
		print("Unzipping fasta file.")
		Popen(["gunzip", path_data + "STAR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz"]).wait()
	#make index
	print("Making STAR genome index.")
	Popen(["STAR", "--runThreadN 4 ", "--runMode genomeGenerate ", "--genomeDir ../../data/STAR/ ", "--genomeFastaFiles ../../data/STAR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa ", "--sjdbGTFfile ../../data/STAR/Homo_sapiens.GRCh37.75.gtf ", "--sjdbOverhang 300" ]).wait()
	#zip files again (memory saving)
	if os.path.exists(path_data + "STAR/Homo_sapiens.GRCh37.75.gtf"):
		print("Zipping GTF file again.")
		Popen(["gzip", path_data + "STAR/Homo_sapiens.GRCh37.75.gtf"]).wait()
	if not os.path.exists(path_data + "STAR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa"):
		print("Zipping fasta file again.")
		Popen(["gzip", path_data + "STAR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa"]).wait()
	
	#Unfortunately, SMASH relies on a file holding the absolute chromosome start positions. They need to be calculated from data given in the STAR index. 
	#read in file holding names and lengths of chromosomes 
	input = open(path_data + "STAR/chrNameLength.txt", "r")
	i = 0
	chromosome_dict = dict()	
	for x in input:
		#get values as dict
		arow = x.rstrip().split("\t")
		id = arow[0]
		chromosome_dict[id] = arow[1]
	input.close()
	#iterate through chromosomes
	listchr = []
	with open(path_data + "STAR/chromosome_positions.txt", "w") as file:
		counter = 0
		for i in list(range(1,23))+["X", "Y"]:
			file.write("%s\t%d\n"%(str(i),counter))
			counter += int(chromosome_dict[str(i)])
	file.close()
	
######################################################
##################install BBMap#######################
######################################################		

#installing bbmap with normal conda wasn't possible as some packages were not compatible with each other. 
#For this, it had to be installed like it is shown here. 

if not os.path.exists(path_data + "BBMap/"):
	#make a new directory and change to it
	os.mkdir(path_data + "BBMap/")
	os.chdir(path_data + "BBMap/")
	#download installation file for BBmap
	#was performed when latest version was BBMap_38.84.tar.gz - might be needed to be modified....
	urlretrieve("https://sourceforge.net/projects/bbmap/files/latest/download", path_data + "BBMap/BBMap_38.84.tar.gz")
	#unpack everything -> ready to run
	print("Download completed. Installing....")
	Popen(["tar", "-xvzf", path_data + "BBMap/BBMap_38.84.tar.gz"]).wait()
	#information on the adapters is given in the sample sheets of each run. They stay the same throughout all experiments and are saved in a fasta file here.
	with open ("bbmap/adapters.fa", "w") as adapterfile:
		adapterfile.write(">Read1_adapter\nAGATCGGAAGAGCACACGTCTGAACTCCAGTCA\n>Read2_adapter\nAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT")
	adapterfile.close()
	
	#BBduk offers a small test program to check whether it works. This program is exectuted here. It has nothing to do with the project itself. 
	print("BBduk was installed. Doing short test run.") 
	Popen([path_data + "BBMap/bbmap/stats.sh", "in=" + path_data + "BBMap/bbmap/resources/phix174_ill.ref.fa.gz"]).wait()
 

