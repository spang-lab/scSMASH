#Unfortunately, SMASH relies on a file holding the absolute chromosome start positions. They need to be calculated from data given in the STAR index. 
#read in file holding names and lengths of chromosomes
from init import *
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
