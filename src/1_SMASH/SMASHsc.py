'''
Created 2020

@author: Sibylle Wilfling 

This is the main program and contains the function to perform the revised SMASH version. To fully work, it also needs the gc_correct_mod.r code. 
This function was not implemented to be executed directly, it is rather called by other programs passing the desired parameters to it (see minimal example). 
If you want to execute it by adding the parameters per hand, see the end of this file - some examples are given there. 
This SMASH version is based on the original SMASH code (https://github.com/docpaa/smash-paper) as well as code by Jens Kunze from ITEM.
Please note the requirements for the naming of the input files as given below.
'''

#assigning reads to bins
import bisect

#handling of zipped files
import gzip

#to iterate trough fastq files
import itertools

#for math operations (mainly log)
import numpy as np

#handling of paths, directories, ...
import os

#handling of dataframes
import pandas as pd

#handling of aligned bam files
import pysam

#to find certain sequence patterns in reads (in silico digest)
import re

#passing commands, handling commandline output 
from subprocess import Popen, PIPE, DEVNULL, STDOUT

#to end program in certain cases (missing parameters)
import sys

#measuring time (performance)
import time

#import global paths
sys.path.append("../0_Setups/")  
from init import *


def SMASHsc(path1, path2, binslist, methods, outdir, cutoff = 5, onlygood = "no", gettime = "no", logarithm = 2, fullalignments = "no", remove_intermediate = "no", cutoff2 = None):
	'''
	This function performs the modified SMASH algorithm on the given data. 
	Needed as input are: 
	path1, path2: paths to zipped fastq files from experiment
	binslist: list of bins that should be used (options: 50000, 100000, 500000)
	methods: "s" for standard (cell type unknown), "c" for cancer cell, "n" for normal cell: for our analyses, we always used "s"
	outdir: output directory to save output 
	cutoff: number of minimal bases per subread to be considered for alignment
	onlygood: parameter determining whether all bins or only "good bins" should be used. In the SMASH paper, it could be shown that some bins regularly cause problems (called "bad bins" vs. "good bins" here) - these can be excluded. 
			  If "no" is passed, the analysis is done with all bins as well as with only "good bins". If any other string combination is passed, the algorithm only considers good bins. 
	gettime: parameter determining whether time should be measured. If it is not "no", the times for the beginning of each substep are written into timefile.txt.  
	logarithm: parameter determining which logarithm (base) is used for the handling of duplicate starting positions. Calculation is: new_count = 1+log(new_count-1), so one read is counted fully and the rest of the duplicates are considered in a logarithmic way. 
		This was implemented to still consider all mapped reads, but take weight out of some suspicious mapping with subreads mapping over 1.000 times to the same starting position (with a whole genome coverage < 1 at the same time....)
		A log of 0 means dismissal of all duplicates, a log of -1 dismisses all reads equal or above a cvertain threshold (cutoff2).
	fullalignments: parameter offering the possibility to consider only alignments that start and end with the first and last base of each subread. There should not be errors in those positions as they represent digestion sites...
	remove_intermediate: If "no", intermediate files are saved. Else, only the end product of the algorithm is saved. 
	Cutoff2 is only important if the user choses to dismiss all starting positions occuring more than a certain number (coded by cutoff2). For this, logartihm has to be passed as -1. 
	naming of input files: must contain exactly once "_R1" or "_R2", characters before R1 and R2 must contain all desired information you want to keep about the read (standard ITEM naming)
	'''

	############################################################################################
	#############Step 0: Countercheck input#####################################################
	############################################################################################
	if not os.path.exists(path1):
		print("Error. The given path to the first fastq file does not exist.\n", path1)
		sys.exit()
	if not os.path.exists(path2):
		print("Error. The given path to the second fastq file does not exist.\n", path2)
		sys.exit()
	if type(binslist) is not list:
		print("Error. Please pass the desired bins as list.")
		sys.exit()
	for item in binslist:
		if not item in [50000, 100000, 500000]:
			print("Error. Invalid number of bins.")
			sys.exit()
	if not type(methods) is list:
		print("Error. Please pass the desired methods as list.")
		sys.exit()
	for item in methods:
		if not item in ["s", "n", "c", "c_high_SD"]:
			print("Error. Invalid method given (only \"s\", \"n\", \"c\").")
			sys.exit()
	#create output path if not already existent
	if not os.path.exists(outdir):	
		os.mkdir(outdir)
	#algorithm relies on output directory ending with "/". User can pass it with or without "/". 
	if not outdir.endswith("/"):
		outdir = outdir + "/"
	if not type(cutoff) is int:
		print("Error. Cutoff must be integer.")
		sys.exit()
	if cutoff < 5:
		print("Cutoff set to small. Setting value to default cut-off of 5.")
		cutoff = 5
	if cutoff2 != None:
		if not type(cutoff2) is int:
			print("Error. Cutoff2 must be integer.")
			sys.exit()
	
	############################################################################################
	#############Step 1: Combine files##########################################################
	############################################################################################
	if gettime != "no":
		timefile_name = outdir+re.split(r"_R1|_R2", path2.split("/")[-1])[0]+"_timefile.txt"
		timefile = open(timefile_name, "w+")
		timefile.write("Starting combining\t%f\n" %time.time())
		
	#define paths and names where output file should be stored
	outname = outdir + re.split(r"_R1|_R2", path2.split("/")[-1])[0]+ "_combined.fastq.gz"

	#combining (with cat over commandline)
	print("Putting all reads (F+R) into ONE file")	
	cmd = " ".join(["cat", path1, path2, ">", outname])
	Popen(cmd, stdout=PIPE, shell=True).wait()

		
	
	############################################################################################
	#############Step 2: Cut reads into all possible subreads###################################
	############################################################################################	
	if gettime != "no":
		timefile.write("Starting cutting to subreads\t%f\n" %time.time())	
	print("Started cutting reads into all possible subreads. This might take a while, please be patient...")  
	
	#output as .zip file - path and filename split as STAR (later on) has problems with paths sometimes (when called via python's Popen)
	filename = (outname.split("/")[-1]).split(".fastq.gz")[0] + "_all_possible_subreads.fastq.gz"
	with gzip.open("%s%s" %(outdir, filename),"wt") as fout:  
		readCount=0
		subreadCount = 0
		subreadCount_dismiss = 0
		#opens zip file containing fastq with trimmed & combined reads
		with gzip.open(outname,"rt") as f:
            #iterates through all reads in input fastq. Every read takes four lines in the file 
			for readName,readSeq,readLineThree,readPhred in itertools.zip_longest(*[f]*4):
				readCount+=1  
                
				#IN SILICO DIGEST		
                #Please note: missing digestion site was added (TTATAA)                
                # 2 basepair - 3 basepair split             
				twoThreeSplit=([m.start() for m in re.finditer(r"(?=(GGTAA|AGTAA|AGCC|AGCT|GGCT|GGCC))", readSeq)])
				twoThreeSplitPosi=[twoThreeSplitPosi+2 for twoThreeSplitPosi in twoThreeSplit]
                # 3 basepair - 2/3 basepair split
				threeTwoSplit=([m.start() for m in re.finditer(r"(?=(TTACT|TTACC|TTATAA))", readSeq)])
				threeTwoSplitPosi=[threeTwoSplitPosi+3 for threeTwoSplitPosi in threeTwoSplit]
				
				#combine and sort "break points", add start- and endpoints				
				allSplit=twoThreeSplitPosi+threeTwoSplitPosi           
				allSplit.append(0)
				allSplit.append(len(readSeq))
				allSplit.sort()  
				substrings = []    

				for i in range (0, len(allSplit)-1):
					#only consider subreads with certain lengths
					if allSplit[i+1] - allSplit[i] >= cutoff:
						substrings.append([allSplit[i],allSplit[i+1]])
					else:
						subreadCount_dismiss += 1
						        
                #save all subreads/digestion products to a fastq file (contains NAME, SEQUENCE and PHRED SCORE) 		  
				for frag in substrings:
					fout.write(readName.strip()+" Read:"+str(readCount)+" Frag:"+str(frag[0])+","+str(frag[1])+"\n")                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        
					fout.write (readSeq[frag[0]:frag[1]].strip()+"\n") 
					fout.write(readLineThree)               
					fout.write (readPhred[frag[0]:frag[1]].strip()+"\n")  
					subreadCount += 1
		f.close()
	fout.close()

	if remove_intermediate != "no":	
		#remove undigested reads file, no longer needed
		cmd = " ".join(["rm", outname])
		Popen(cmd, stdout=PIPE, shell=True).wait()


	############################################################################################
	#############Step 3: Alignment with STAR, sort BAM file#####################################
	############################################################################################	
	if gettime != "no":
		timefile.write("Starting Alignment\t%f\n" %time.time())	
	
	#perform alignment with STAR (settings taken from Jens Kunze)		
	print("Aligning with old database (GRCh37/hg19).")
	#some information on STAR
	#--outSAMstrandField intronMotif: makes STAR return the strand of which the read originated. Reads that can not be assigned (as they have no splice junction) are suppressed.   
	# --outFilterScoreMinOverLread 0: kind of a quality score normalized to read length, reads with lower scores are discarded, default is .66. 
	#--outFilterMatchNmin 16  : alignment will only be returned if at least 16 bases match. Shorter alignments are discarded. 
	#--outFilterMatchNminOverLread 0  : same as outFilterMatchNmin normalized to read length, default: 0.66
	#--outFilterMismatchNoverLmax 0.04 : alignment will be output only if its ratio of mismatches to *mapped* length is less than or equal to this value.
	#--alignIntronMax 1: maximum intron size 
	#--outFilterMultimapNmax 1: tells STAR to return maximal one alignment/read. If a read aligns to more than one position in the genome, no alignment is returned. 
#	print("###outdir:", outdir, "\n")
#	print("###filename:", filename, "\n")
#	print(["###STAR","--runThreadN 4  ", "--outFileNamePrefix "+outdir + filename.split(".gz")[0]+".",  " --genomeLoad LoadAndKeep","--genomeDir " + path_data + "STAR","--readFilesIn "+ outdir+filename ,"--outSAMstrandField intronMotif  ","--outFilterScoreMinOverLread 0  ","--outFilterMatchNmin 16  ","--outFilterMatchNminOverLread 0  ","--outFilterMismatchNoverLmax 0.04  ","--alignIntronMax 1  ","--outFilterMultimapNmax 1  ","--outSAMtype BAM Unsorted","--readFilesCommand zcat"])
	Popen(["STAR","--runThreadN 4  ", "--outFileNamePrefix "+outdir + filename.split(".gz")[0]+".",  " --genomeLoad LoadAndKeep","--genomeDir " + path_data + "STAR","--readFilesIn "+ outdir+filename ,"--outSAMstrandField intronMotif  ","--outFilterScoreMinOverLread 0  ","--outFilterMatchNmin 16  ","--outFilterMatchNminOverLread 0  ","--outFilterMismatchNoverLmax 0.04  ","--alignIntronMax 1  ","--outFilterMultimapNmax 1  ","--outSAMtype BAM Unsorted","--readFilesCommand zcat"], stdout=DEVNULL, stderr=STDOUT).wait()
 
	if remove_intermediate != "no":		
		#remove subreads file, no longer needed
		cmd = " ".join(["rm", outdir + filename])
		Popen(cmd, stdout=PIPE, shell=True).wait()
	
	#STAR renames output automatically, needs to be done by hand here
	filename = filename.split(".gz")[0]+"." + "Aligned.out.bam" 
		
	#Sort alignments by leftmost coordinates (read.pos), stay in outdir for this
	#-@: Set number of sorting and compression threads
	pysam.sort("-@","5",outdir + filename,"-o"+outdir + filename.split("Aligned.out.bam")[0]+"aligned_sorted.bam")

	if remove_intermediate != "no":		
		#remove original file
		cmd = " ".join(["rm", filename])
		Popen(cmd, stdout=PIPE, shell=True).wait()
		
	filename = filename.split("Aligned.out.bam")[0]+"aligned_sorted.bam"

	
    ############################################################################################
	#############Step 4: Extract startpositions of alignment####################################
	############################################################################################
	if gettime != "no":
		timefile.write("Extracting startpositions\t%f\n" %time.time())	
	not_aligned = 0
	well_aligned = 0
	with open(outdir + filename + "_positions.txt", "w+") as file:
		samfile = pysam.AlignmentFile(outdir + filename, "rb", check_sq = False)
		#iterate through all aligned subreads, consider only those aligning to a "real" chromosome
		for read in samfile:
			if read.reference_name in ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "X", "Y"]:
				well_aligned += 1
				if fullalignments == "no":				
					file.write("chr%s\t%d\n" %(read.reference_name, read.reference_start))
                    #comment in for analysis with start- and endpositions
					#file.write("chr%s\t%d\n" %(read.reference_name, read.reference_end))
				else: 
					if read.query_alignment_start== 0 and read.query_alignment_end == read.query_alignment_length:
						file.write("chr%s\t%d\t%s\n" %(read.reference_name, read.reference_start, read.query_name))
                        #comment in for analysis with start- and endpositions
						#file.write("chr%s\t%d\t%s\n" %(read.reference_name, read.reference_end, read.query_name))
			else:
				not_aligned += 1
	file.close()					

	if remove_intermediate != "no":			
		#remove old alignment file
		cmd = " ".join(["rm", outdir + filename])
		Popen(cmd, stdout=PIPE, shell=True).wait()	
	if gettime != "no":
		timefile.write("Starting logarithm on duplicates\t%f\n" %time.time())	
	
	print("Starting removal of duplicates.")
	#remove all duplicates: one of the biggest differences to Jens Kunze's code
#	print("###outdir:", outdir)
#	print("###filename:", filename)
	file = pd.read_csv(outdir + filename + "_positions.txt", sep = "\t", header = None)
	readCountWithDups = len(file)
	#pivot table gives us information on the frequency of starting positions. Index 0 is the chromosome, index 1 the relative position on this chromosome.
	file = file.pivot_table(index=[0,1], aggfunc="size")
	readCountWithoutDups = len(file)
	if logarithm > 0:
		#for every position occuring more than once, count only the logarithm of all reads exceeding 1 
		file = np.log(file)/ np.log(logarithm)+1
	if logarithm == 0:
		#can also be done without pivot table by drop_duplicates, but was done with pivot table again to stick with the format
		file = file.loc[file == 1]
	if logarithm == -1:
		#can also be done without pivot table by drop_duplicates, but was done with pivot table again to stick with the format
		file = file.loc[file < cutoff2]
	totalreads = np.sum(file)		
	file.to_csv(outdir + filename + "_all_dups_removed.txt", sep="\t", header=False)

	if remove_intermediate != "no":			
		#remove old positions file
		cmd = " ".join(["rm", outdir + filename+ "_positions.txt"])
		Popen(cmd, stdout=PIPE, shell=True).wait()
		
	filename = filename +"_all_dups_removed.txt"

	############################################################################################
	#############Step 5: Calculate mappings/bin#################################################
	############################################################################################	
	#for each desired bin number, call function to calculate the mappings per bin
	print("Starting mapping.")
	for number_bins in binslist:
		if gettime != "no":
			timefile.write("Starting Mapping %d bins\t%f\n" %(number_bins,time.time()))	
		#data is just the name of the file holding all bincount data as calculated by the function calculate_mappings_per_bin
		data, statsfile_name = calculate_mappings_per_bin(outdir + filename, path_data_bins + "bins_%s_with_gene_annotation" %str(number_bins), number_bins, totalreads, readCount, subreadCount, subreadCount_dismiss, well_aligned, not_aligned, readCountWithDups, readCountWithoutDups)
		if gettime != "no":
			timefile.write("Starting gc correction and plotting %d bins\t%f\n" %(number_bins,time.time()))	
            #close timefile so that R code can write onto it
			timefile.close()
		#sample is just a part of the actual filename to get a nice naming in our plots, which are produced by the gc_correct.r code in the next lines
		sample = (data.split("_trimmed_and_combined_all_possible_subreads.fastq")[0]).split("/")[-1]	
		for method in methods: 
			#this is where the R code comes in (extra file named gc_correct_mod.r)
			#input args: outdir, bad, gc, data, sample, method, bins, onlygood
			Popen(["Rscript", "--vanilla", path_src + "1_SMASH/gc_correct_mod.r", outdir, path_data_bins + "%s/bad.txt" %str(number_bins), path_data_bins + "%s/gc.txt" %str(number_bins), data, "%s" %sample, method, str(number_bins), onlygood, gettime, timefile_name, statsfile_name]).wait()

		if gettime != "no":
			#open file again
			timefile = open(timefile_name, "a")
            
	if remove_intermediate != "no":			
		#remove _all_dups_removed.txt file
		cmd = " ".join(["rm", outdir + filename])
		Popen(cmd, stdout=PIPE, shell=True).wait()		
		
		
	############################################################################################
	#############Step 6: Cleaning up############################################################
	############################################################################################
	if gettime != "no":
		timefile.write("Starting cleaning up\t%f\n" %(time.time()))	
	#remove other files no longer needed
	for file in os.listdir(outdir):
		if file.endswith(".Log.out"):
			cmd = " ".join(["rm", outdir + file])
			Popen(cmd, stdout=PIPE, shell=True).wait()			
		if file.endswith(".Log.progress.out"):
			cmd = " ".join(["rm", outdir + file])
			Popen(cmd, stdout=PIPE, shell=True).wait()	
		if file.endswith(".SJ.out.tab"):
			cmd = " ".join(["rm", outdir + file])
			Popen(cmd, stdout=PIPE, shell=True).wait()	
	for folder in [fold[0] for fold in os.walk(outdir)]:
		if folder.endswith("._STARtmp"):
			cmd = " ".join(["rmdir", folder])
			Popen(cmd, stdout=PIPE, shell=True).wait()	  
	if gettime != "no":
		timefile.write("Finished\t%f\n" %(time.time()))	            
	if gettime != "no":
		timefile.close()
		
def calculate_mappings_per_bin(infilename, binfilename, number_bins, totalreads, readCount, subreadCount, subreadCount_dismiss, well_aligned, not_aligned, readCountWithDups, readCountWithoutDups):
	'''
	This function calculates the number of mappings/bin. It needs to be passed the name of an input file (containing the
	start positions of the bins) and the corresponding name of the binfile (containing information on bins, e. g. position). 
	output is saved as ***varbin.txt, the name of this file is passed as return argument
	another output is the ***stats.txt file containing further information on statistics (ploidy, error etc)
	'''
	
	#define names
	outfilename = infilename.split(".txt")[0]  + "_bins_" + str(number_bins) + "_varbin.txt" 
	statfilename =  infilename.split(".txt")[0]  + "_bins_" + str(number_bins) + "_stats.txt" 

	#open all 3 files
	INFILE = open(infilename, "r")
	OUTFILE = open(outfilename, "w")
	STATFILE = open(statfilename, "w")
	
	#save information on bins as list (chromosome, bin_start, absolute position (start), bin_end, len(bin), mappings/bin)	
	bins = []
	input = open(binfilename)
	i = 0
	for x in input:
		#skip first line
		if i == 0: 
			i+= 1
			continue
		arow = x.rstrip().split("\t")
		bins.append(arow)		
	input.close()
		
	#get informations on chromosome as dictionary
	input = open(path_data + "STAR/chromosome_positions.txt", "r")
	chromosome_dict = dict()	
	for x in input:
		arow = x.rstrip().split("\t")
		id = "chr" + arow[0]
		chromosome_dict[id] = arow[1]
	input.close()

	#save starting points (absolute) of each bin in list	
	binStarts = []
	for i in range(len(bins)):
		binStarts.append(int(bins[i][3]))
		
	binCounts = [0 for i in np.arange(len(bins))]
	for x in INFILE:
		arow = x.rstrip().split("\t")		
		#chromosome
		thisChrom = arow[0]
		#relative position
		thisChrompos = arow[1]	
		#get the absolute position of the start of the alignment: add relative position + absolute position of chromosome start	
		thisAbspos = int(thisChrompos) + int(chromosome_dict[thisChrom])
		#add the bin count (bisect.biscet returns index right to desired bin
		binCounts[bisect.bisect(binStarts, thisAbspos) - 1] += float(arow[2])		

	#write information to OUTFILE (returned to SMASH by this function)
	for i in range(len(binCounts)):

		OUTFILE.write("\t".join(bins[i][1:4]))
		OUTFILE.write("\t")
		if len(bins[i]) >= 8: 
			OUTFILE.write(bins[i][7])
		else:
			OUTFILE.write("no genes")	
		OUTFILE.write("\t")
		OUTFILE.write(str(binCounts[i]))
		OUTFILE.write("\n")
	OUTFILE.close()
	
	#create an extra file holding some general information
	STATFILE.write("#Input reads (fastq1+2)\t%d\n" %readCount)
	STATFILE.write("#subreads considered (length sufficient)\t%d\n" %subreadCount)
	STATFILE.write("#subreads dismissed (too short)\t%d\n" %subreadCount_dismiss)
	STATFILE.write("mean #considered subreads/read\t%.4f\n" %(subreadCount/readCount))
	STATFILE.write("#subreads aligned to real chromosomes\t%d\n" %(well_aligned))
	STATFILE.write("#subreads aligned to other scaffolds\t%d\n" %(not_aligned))
	STATFILE.write("#startpositions overall (duplicates counted, = fully aligned reads)\t%d\n" %(readCountWithDups))
	STATFILE.write("#startpositions (duplicated startpositions counted once)\t%d\n" %(readCountWithoutDups))
	STATFILE.write("#positions considered (artificial non-integer read number, depends on logarithm/duplicate handling)\t%.5f\n" %(totalreads))
	STATFILE.write("median bin count\t%d\n" %(np.median(binCounts)))	
	STATFILE.write("mean bin count\t%.4f\n" %(np.mean(binCounts)))	
	STATFILE.close()	
	return(outfilename, statfilename)



