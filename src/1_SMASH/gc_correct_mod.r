#Import DNA copy library
library("DNAcopy")

lowess.gc <- function(jtkx, jtky) {
		#lowess = Locally Weighted Scatterplot Smoothing
		#(x values, y values, frac=Between 0 and 1. The fraction of the data used when estimating each y-value)
		#jtkx = gc content
		#jtky = ratio
		#returns smoothed ratios depending from gc values. Note that the points are sorted afterwards. 
        jtklow <- lowess(jtkx, log(jtky), f=0.05)

		#return a function approximating the values given in jtklow.
		#jtkx: an optional set of values specifying where interpolation is to take place.
		#Ignore the warning message: gc content contains sometimes the same values...  
        jtkz <- approx(jtklow$x, jtklow$y, jtkx)
        return(exp(log(jtky) - jtkz$y))
}


cbs.segment01 <- function(outdir, varbin.gc, varbin.bad, varbin.data, sample.name, alt.sample.name, alpha, nperm, undo.SD, min.width, onlygood, gettime, timefile_name, statfile_name) {
	if (gettime != "no"){cat(paste("starting gc correct - all bins, method", args[6], "bins", args[7]), paste(unclass(Sys.time()), "\n"), file = timefile_name, sep="\t", append=TRUE)}
	#reads in gc content as table
	#columns: bin.chrom	bin.start	bin.end	bin.length	gene.count	cgi.count	dist.telomere	gc.content	cviki_count	nlaiii_count
	gc <- read.table(varbin.gc, header=T)
	#makes chromosomes x and y numeric (= chr23 & chr24)
	#4 in this function: makes that the "chr" before the chromosome number is skipped (first character = 4th position)
	#e. g. chr1 -> 1, chr23 -> 23 and so on
	chrom.numeric <- substring(gc$bin.chrom, 4)
	#searches for positions in chrom.numeric marked as chrX or chrY in gc file, replaces it with 23 and 24
	chrom.numeric[which(gc$bin.chrom == "chrX")] <- "23"
	chrom.numeric[which(gc$bin.chrom == "chrY")] <- "24"
	chrom.numeric <- as.numeric(chrom.numeric)

	if (onlygood == "no"){
		#reads in the files containing bincounts
		thisRatio <- read.table(paste(varbin.data, sep="/"), header=F) 
		names(thisRatio) <- c("chrom", "chrompos", "abspos", "bincount", "genes")
		#replaces chromosomes with chromosomes taken from gc file: results in chrx -> 23, chr1 -> 1 etc. 
		thisRatio$chrom <- chrom.numeric
		#a saves bincounts and adds 1 to each
		a <- thisRatio$bincount + 1
		#here the ratio is calculated
		thisRatio$ratio <- a / mean(a[which(chrom.numeric < 23)])
		#adds gc content to table
		thisRatio$gc.content <- gc$gc.content

		#adds a column "lowratio". Contains ratios that were smoothed by considering gc content (exp(log(jtky) (original) - jtkz$y)
		thisRatio$lowratio <- lowess.gc(thisRatio$gc.content, thisRatio$ratio)
	
		set.seed(25) 
		#CNA = copy number array 
		#CNA(genomdat, chrom, maploc, data.type=c("logratio","binary"), sampleid=NULL, presorted = FALSE) 
		CNA.object <- CNA(log(thisRatio$lowratio, base=2), gc$bin.chrom, thisRatio$chrompos, data.type="logratio", sampleid=sample.name) 

		smoothed.CNA.object <- smooth.CNA(CNA.object)
		#Detect outliers and smooth the data prior to analysis 	
		#smooth.CNA(x, smooth.region=10, outlier.SD.scale=4, smooth.SD.scale=2, trim=0.025)
		#x = CNV data
		#smooth.region = #number of points to consider on the left and the right of a point to detect it as an outlier. (default=10)
		#outlier.SD.scale
		#the number of SDs away from the nearest point in the smoothing region to call a point an outlier.
		#smooth.SD.scale
		#the number of SDs from the median in the smoothing region where a smoothed point is positioned.
		#trim
		#proportion of data to be trimmed for variance calculation for smoothing outliers and undoing splits based on SD.
		
		#https://www.bioconductor.org/packages/devel/bioc/manuals/DNAcopy/man/DNAcopy.pdf
		#segments: This program segments DNA copy number data into regions of estimated equal copy number using circular binary segmentation (CBS)
		#alpha = significance levels for the test to accept change-points
		#nperm = number of permutations used for p-value computation
		#undo.splits = A character string specifying how change-points are to be undone, if at all. De-fault is "none". Other choices are "prune", which uses a sum of squares criterion,and "sdundo", which undoes splits that are not at least this many SDs apart
		#undo.sd: the number of SDs between means to keep a split if undo.splits="sdundo"
		segment.smoothed.CNA.object <- segment(smoothed.CNA.object, alpha=alpha, nperm=nperm, undo.splits="sdundo", undo.SD=undo.SD, min.width=2) 
		#segment.sm... is of classs DNAcopy

		#thisShort contains segments belonging to the same copy number group == segment.smoothed.CNA.object$out
		thisShort <- segment.smoothed.CNA.object[[2]]

		#remove all "chr" from column, sets X and Y chromosome as 23 and 24
		sortcol <- thisShort$chrom
		sortcol <- gsub("chrX", "23", sortcol)
		sortcol <- gsub("chrY", "24", sortcol)
		sortcol <- gsub("chr", "", sortcol)

		#sorts ThisShort depending on chromosomes
		#, needed to include all columns....
		thisShort <- thisShort[order(as.numeric(sortcol)), ]

		#"Matrix" with 1 column that contains 2^average(segment) per bin. So each bin gets assigned the average CNV value of all bins in this segment. 
		m <- matrix(data=0, nrow=nrow(thisRatio), ncol=1)	
		prevEnd <- 0
		for (i in 1:nrow(thisShort)) {
			thisStart <- prevEnd + 1
			thisEnd <- prevEnd + thisShort$num.mark[i]
			m[thisStart:thisEnd, 1] <- 2^thisShort$seg.mean[i]
			prevEnd = thisEnd
		}
		
		#add to thisRatio
		thisRatio$seg.mean.LOWESS <- m[, 1]	
		
		#calculate v lines out of loop
		chr <- thisRatio$chrom
		chr.shift <- c(chr[-1], chr[length(chr)])
		vlines <- c(1, thisRatio$abspos[which(chr != chr.shift) + 1], thisRatio$abspos[nrow(thisRatio)])
	
		thisGrid <- seq(1.5, 5.5, by=0.05)
		#%o% is outer product of arrays
		thisOuter <- thisRatio$seg.mean.LOWESS %o% thisGrid

		#rounds floats to integers
		thisOuterRound <- round(thisOuter)
		thisOuterDiff <- (thisOuter - thisOuterRound) ^ 2
		thisOuterColsums <- colSums(thisOuterDiff, na.rm = FALSE, dims = 1)
		thisMultiplier <- thisGrid[which.min(thisOuterColsums)]
		
		thisError <- min(thisOuterColsums)
		thisShredded <- length(which(thisRatio$seg.mean.LOWESS[which(chrom.numeric < 23)] < 0.1)) / length(which(chrom.numeric < 23))
		
		thisQuantalStats <- data.frame("ploidy"=thisMultiplier, "shredded"=thisShredded)
		thisErrors <- data.frame("ploidy" = thisGrid, "all_errors" = thisOuterColsums)
		

		hlines <- c(0.5, 1.0, 1.5, 2.0)
		chr.text <- c(1:22, "X", "Y")
		vlines.shift <- c(vlines[-1], 4*10^9)
		chr.at <- vlines + (vlines.shift - vlines) / 2
		x.at <- c(0, 0.5, 1, 1.5, 2, 2.5, 3) * 10^9
		x.labels <- c("0", "0.5", "1.0", "1.5", "2.0", "2.5", "3.0")
		
		if (gettime != "no"){cat(paste("making plot, method", args[6], "bins", args[7]), paste(unclass(Sys.time()), "\n"), file = timefile_name, sep="\t", append=TRUE)}
		png(paste(outdir, "/", sample.name, ".png", sep=""), height=800, width=1200)
		plot(x=thisRatio$abspos, y=thisRatio$lowratio, log="y", main=paste(sample.name, alt.sample.name), xaxt="n", xlab="Genome Position Gb", ylab="Ratio", col="#CCCCCC")
		axis(1, at=x.at, labels=x.labels)
		#grey
		lines(x=thisRatio$abspos, y=thisRatio$lowratio, col="#CCCCCC")
		#blue
		points(x=thisRatio$abspos, y=thisRatio$seg.mean.LOWESS, col="#0000AA")
		lines(x=thisRatio$abspos, y=thisRatio$seg.mean.LOWESS, col="#0000AA")
		abline(h=hlines)
		abline(v=vlines)
		mtext(chr.text, at = chr.at)
		dev.off()
		 
		write.table(cat("\nStats\n", thisQuantalStats), sep="\t", file=statfile_name, quote=F, row.names=F) 
		write.table(thisRatio, sep="\t", file=paste(outdir, "/", sample.name, ".varbin.data.txt", sep=""), quote=F, row.names=F) 
		write.table(thisShort, sep="\t", file=paste(outdir, "/", sample.name, ".varbin.short.txt", sep=""), quote=F, row.names=F) 
		write.table(cat("\nErrors\n", thisErrors), sep="\t", file=statfile_name, quote=F, row.names=F) 
		}


    # NOBAD SECTION
	if (gettime != "no"){cat(paste("starting gc correct - no bad bins, method", args[6], "bins", args[7]), paste(unclass(Sys.time()), "\n"), file = timefile_name, sep="\t", append=TRUE)}
	
	bad <- read.table(varbin.bad, header=F, as.is=T, stringsAsFactors=F)
	#remove bad bins
	thisRatioNobig <- read.table(varbin.data, sep="\t", header=F) 
	names(thisRatioNobig) <- c("chrom", "chrompos", "abspos", "genes", "bincount")
	#replaces chromosomes with chromosomes taken from gc file: results in chrx -> 23, chr1 -> 1 etc. 

	thisRatioNobig$chrom <- chrom.numeric
	#a saves bincounts and adds 1 to each
	a <- thisRatioNobig$bincount + 1

	#here the ratio is calculated
	thisRatioNobig$ratio <- a / mean(a[which(chrom.numeric < 23)])
	#adds gc content to table
	thisRatioNobig$gc.content <- gc$gc.content
	thisRatioNobig <- thisRatioNobig[-bad[, 1], ]
	#adds a column "lowratio". Contains ratios that were smoothed by considering gc content (exp(log(jtky) (original) - jtkz$y)
	thisRatioNobig$lowratio <- lowess.gc(thisRatioNobig$gc.content, thisRatioNobig$ratio)	
	set.seed(25) 


	CNA.object <- CNA(log(thisRatioNobig$lowratio, base=2), gc$bin.chrom[-bad[, 1]], thisRatioNobig$chrompos, data.type="logratio", sampleid=sample.name) 

	smoothed.CNA.object <- smooth.CNA(CNA.object) 
	segment.smoothed.CNA.object <- segment(smoothed.CNA.object, alpha=alpha, nperm=nperm, undo.splits="sdundo", undo.SD=undo.SD, min.width=2) 
	#a data frame with six columns.  Each row of the data frame contains a segmentfor which there are six variables:  the sample id, the chromosome number, the
	#map  position  of  the  start  of  the  segment,  the  map  position  of  the  end  of  thesegment, the number of markers in the segment, and the average value in the
	#segment
	thisShort <- segment.smoothed.CNA.object[[2]]

	sortcol <- thisShort$chrom
	sortcol <- gsub("chrX", "23", sortcol)
	sortcol <- gsub("chrY", "24", sortcol)
	sortcol <- gsub("chr", "", sortcol)	
	thisShort <- thisShort[order(as.numeric(sortcol)), ]

	m <- matrix(data=0, nrow=nrow(thisRatioNobig), ncol=1)	
	prevEnd <- 0
	for (i in 1:nrow(thisShort)) {
		thisStart <- prevEnd + 1
		thisEnd <- prevEnd + thisShort$num.mark[i]
		m[thisStart:thisEnd, 1] <- 2^thisShort$seg.mean[i]
		prevEnd = thisEnd
	}
	thisRatioNobig$seg.mean.LOWESS <- m[, 1]
	#calculate v lines out of loop
	chr <- thisRatioNobig$chrom
	chr.shift <- c(chr[-1], chr[length(chr)])
	vlines <- c(1, thisRatioNobig$abspos[which(chr != chr.shift) + 1], thisRatioNobig$abspos[nrow(thisRatioNobig)])
	
	thisGrid <- seq(1.5, 5.5, by=0.05)
	thisOuter <- thisRatioNobig$seg.mean.LOWESS %o% thisGrid
	thisOuterRound <- round(thisOuter)
	thisOuterDiff <- (thisOuter - thisOuterRound) ^ 2
	thisOuterColsums <- colSums(thisOuterDiff, na.rm = FALSE, dims = 1)
	thisMultiplier <- thisGrid[which.min(thisOuterColsums)]
	thisError <- min(thisOuterColsums)
	thisShredded <- length(which(thisRatioNobig$seg.mean.LOWESS[which(chrom.numeric < 23)] < 0.1)) / length(which(chrom.numeric < 23))
	thisErrors <- data.frame("ploidy" = thisGrid, "all_errors" = thisOuterColsums)

	thisGridcorrected <- seq(1.5, 2.5, by=0.05)
	thisOutercorrected <- thisRatioNobig$seg.mean.LOWESS %o% thisGridcorrected
	thisOuterRoundcorrected <- round(thisOutercorrected)
	thisOuterDiffcorrected <- (thisOutercorrected - thisOuterRoundcorrected) ^ 2
	thisOuterColsumscorrected <- colSums(thisOuterDiffcorrected, na.rm = FALSE, dims = 1)
	thisMultipliercorrected <- thisGridcorrected[which.min(thisOuterColsumscorrected)]
	thisErrorcorrected <- min(thisOuterColsumscorrected)
	
	thisRatioNobig$CopyNumber <- round(thisRatioNobig$seg.mean.LOWESS * thisMultipliercorrected)
	
	
	chr <- thisRatioNobig$chrom
	chr.shift <- c(chr[-1], chr[length(chr)])
	# Use the vlines abspos positions from above.  Because these start at
	# the third bin on the acrocentric chromosomes the vlines end up to
	# the right of the centromere rather than the left which is wrong.
	# vlines <- c(1, thisRatioNobig$abspos[which(chr != chr.shift) + 1], thisRatioNobig$abspos[nrow(thisRatioNobig)])

	hlines <- c(0.5, 1.0, 1.5, 2.0)
	chr.text <- c(1:22, "X", "Y")
	vlines.shift <- c(vlines[-1], 4*10^9)
	chr.at <- vlines + (vlines.shift - vlines) / 2
	x.at <- c(0, 0.5, 1, 1.5, 2, 2.5, 3) * 10^9
	x.labels <- c("0", "0.5", "1.0", "1.5", "2.0", "2.5", "3.0")
	if (gettime != "no"){cat(paste("making plot - no bad bins, method", args[6], "bins", args[7]), paste(unclass(Sys.time()), "\n"), file = timefile_name, sep="\t", append=TRUE)}
	png(paste(outdir, "/", sample.name, ".nobad.png", sep=""), height=800, width=1200)
	plot(x=thisRatioNobig$abspos, y=thisRatioNobig$lowratio, log="y", main=paste(sample.name, alt.sample.name), xaxt="n", xlab="Genome Position Gb", ylab="Ratio", col="#CCCCCC")
	axis(1, at=x.at, labels=x.labels)
	lines(x=thisRatioNobig$abspos, y=thisRatioNobig$lowratio, col="#CCCCCC")
	points(x=thisRatioNobig$abspos, y=thisRatioNobig$seg.mean.LOWESS, col="#0000AA")
	lines(x=thisRatioNobig$abspos, y=thisRatioNobig$seg.mean.LOWESS, col="#0000AA")
	abline(h=hlines)
	abline(v=vlines)
	mtext(chr.text, at = chr.at)
	dev.off()
	print("ok1")
	print(statfile_name)
	write.table(thisErrors, sep="\t", file=paste(outdir, "/", sample.name, ".nobad.varbin.errors.txt", sep=""), quote=F, row.names=F) 

	cat(paste("ploidy"), paste(thisMultiplier, "\n"), file = statfile_name, sep="\t", append=TRUE)
	cat(paste ("error"), paste(thisError, "\n"),  file = statfile_name, sep="\t", append=TRUE)
	cat(paste ("shredded"), paste(thisShredded, "\n"),  file = statfile_name, sep="\t", append=TRUE)
	cat(paste("ploidy corrected"), paste(thisMultipliercorrected, "\n"), file = statfile_name, sep="\t", append=TRUE)
	cat(paste ("error corrected"), paste(thisErrorcorrected, "\n"),  file = statfile_name, sep="\t", append=TRUE)

	write.table(thisRatioNobig, sep="\t", file=paste(outdir, "/", sample.name, ".nobad.varbin.data.txt", sep=""), quote=F, row.names=F) 
	write.table(thisShort, sep="\t", file=paste(outdir, "/", sample.name, ".nobad.varbin.seg_smooth_output.txt", sep=""), quote=F, row.names=F) 
}


#input args: outdir, bad, gc, data, sample, method, bins, onlygood, gettime, timefile_name
args=(commandArgs(TRUE))

#recommended by SMASH paper group:
# alpha 0.05 undo.sd 1.0 good for normal profile
# alpha 0.02 undo.sd 0.5 good for cancer

#standard settings
if (args[6] == "s"){
	cbs.segment01(outdir=args[1], varbin.gc=args[3], varbin.bad=args[2], varbin.data=args[4], sample.name=paste(args[5], "method", args[6], "bins", args[7], sep = "_"), alt.sample.name="", alpha=0.02, nperm=1000, undo.SD=1.0, min.width=3, onlygood = args[8], gettime = args[9], timefile_name = args[10], statfile_name = args[11])
}

#normal cells
if (args[6] == "n"){
	cbs.segment01(outdir=args[1], varbin.gc=args[3], varbin.bad=args[2], varbin.data=args[4], sample.name=paste(args[5], "method", args[6], "bins", args[7], sep = "_"), alt.sample.name="", alpha=0.05, nperm=1000, undo.SD=1.0, min.width=3, onlygood = args[8], gettime = args[9], timefile_name = args[10], statfile_name = args[11])
}

#cancer cells
if (args[6] == "c"){
	cbs.segment01(outdir=args[1], varbin.gc=args[3], varbin.bad=args[2], varbin.data=args[4], sample.name=paste(args[5], "method", args[6], "bins", args[7], sep = "_"), alt.sample.name="", alpha=0.02, nperm=1000, undo.SD=0.5, min.width=3, onlygood = args[8], gettime = args[9], timefile_name = args[10], statfile_name = args[11])
}

#cancer cells - not referred to in master thesis
if (args[6] == "c_low_SD"){
	cbs.segment01(outdir=args[1], varbin.gc=args[3], varbin.bad=args[2], varbin.data=args[4], sample.name=paste(args[5], "method", args[6], "bins", args[7], sep = "_"), alt.sample.name="", alpha=0.02, nperm=1000, undo.SD=0.25, min.width=3, onlygood = args[8], gettime = args[9], timefile_name = args[10], statfile_name = args[11])
}

#cancer cells - not referred to in master thesis
if (args[6] == "c_high_alpha"){
	cbs.segment01(outdir=args[1], varbin.gc=args[3], varbin.bad=args[2], varbin.data=args[4], sample.name=paste(args[5], "method", args[6], "bins", args[7], sep = "_"), alt.sample.name="", alpha=0.1, nperm=1000, undo.SD=0.5, min.width=3, onlygood = args[8], gettime = args[9], timefile_name = args[10], statfile_name = args[11])
}






