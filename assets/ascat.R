##########LICENCE##########
# Copyright (c) 2014 Genome Research Ltd.
#
# Author: Cancer Genome Project cgpit@sanger.ac.uk
#
# This file is part of cgpBattenberg.
#
# cgpBattenberg is free software: you can redistribute it and/or modify it under
# the terms of the GNU Affero General Public License as published by the Free
# Software Foundation; either version 3 of the License, or (at your option) any
# later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE. See the GNU Affero General Public License for more
# details.
#
# You should have received a copy of the GNU Affero General Public License
# along with this program. If not, see <http://www.gnu.org/licenses/>.
##########LICENCE##########

# This is a modified version of the ascat.R script from cgpBattenberg 1.4.0

# helper function to find optimal plot bounds for logR
get_optimal_bounds = function(LogR, SNPpos, chrs) {
  max_logr<-(1)
  min_logr<-(-1)
  for (chr in chrs) {
    chr_snps<-row.names(SNPpos[SNPpos$Chromosome == chr,])
    num_snps<-length(chr_snps)
    chr_logrs<-LogR[chr_snps,]

    low_bound<-as.integer(num_snps*.025)
    high_bound<-num_snps-low_bound

    bounded_range<-sort(chr_logrs)[low_bound:high_bound]
    max_logr<-max(max_logr, tail(bounded_range, 1))
    min_logr<-min(min_logr, head(bounded_range, 1))
  }

  # round up and down to nearest .5
  max_logr<-ceiling(max_logr/.5)*.5
  min_logr<-floor(min_logr/.5)*.5
  if(abs(min_logr) > abs(max_logr)) {
    max_logr<-min_logr*-1
  }
  else {
    min_logr<-max_logr*-1
  }
  return (c(min_logr, max_logr))
}

####################################################################################################
# plots SNP array data
# input: an ASCAT object (e.g. from ASCAT.loaddata and plots the SNP array data
# tumorfiles: start of filename for tumor data plots (no plotting if NULL)
# germlinefiles: start of filename for germline data plots (no plotting if NULL)
ascat.customPlotRawLogRData = function(ASCATobj, tumorfiles = "Tumor", germlinefiles = "Germline", outFile="./Tumor.png") {
  attach(ASCATobj)
  if(!is.null(tumorfiles)) {
    print.noquote("Plotting tumor data")
    for (i in 1:dim(Tumor_LogR)[2]) {
      png(filename = outFile, width = 5000, height = 2500, res = 500)
      par(mar = c(0.5,5,5,0.5), mfrow = c(2,1), cex = 0.4, cex.main=3, cex.axis = 2, pch = ifelse(dim(Tumor_LogR)[1]>20000,".",20))
      logr_bounds<-get_optimal_bounds(Tumor_LogR, SNPpos, chrs)
      plot(c(1,dim(Tumor_LogR)[1]), logr_bounds, type = "n", xaxt = "n", main = paste(samples[i], ", tumor data, LogR", sep = ""), xlab = "", ylab = "")
      points(Tumor_LogR[,i],col="red")
      abline(v=0.5,lty=1,col="lightgrey")
      chrk_tot_len = 0
      for (j in 1:length(ch)) {
        chrk = ch[[j]];
        chrk_tot_len_prev = chrk_tot_len
        chrk_tot_len = chrk_tot_len + length(chrk)
        vpos = chrk_tot_len;
        tpos = (chrk_tot_len+chrk_tot_len_prev)/2;
        text(tpos,logr_bounds[2],chrs[j], pos = 1, cex = 0.8)
        abline(v=vpos+0.5,lty=1,col="lightgrey")
      }
      plot(c(1,dim(Tumor_BAF)[1]), c(0,1), type = "n", xaxt = "n", main = paste(samples[i], ", tumor data, BAF", sep = ""), xlab = "", ylab = "")
      points(Tumor_BAF[,i],col="red")
      abline(v=0.5,lty=1,col="lightgrey")
      chrk_tot_len = 0
      for (j in 1:length(ch)) {
        chrk = ch[[j]];
        chrk_tot_len_prev = chrk_tot_len
        chrk_tot_len = chrk_tot_len + length(chrk)
        vpos = chrk_tot_len;
        tpos = (chrk_tot_len+chrk_tot_len_prev)/2;
        text(tpos,1,chrs[j], pos = 1, cex = 0.8)
        abline(v=vpos+0.5,lty=1,col="lightgrey")
      }
      dev.off()
    }
  }
  detach(ASCATobj)
}

####################################################################################################
# function to read in SNP array data
# input: filenames of tumor LogR, tumor BAF, germline LogR and germline BAF data
# germline data files can be NULL - in that case these are not read in
# output: a data structure containing:
# 1. Tumor_LogR data matrix
# 2. Tumor_BAF data matrix
# 3. Tumor_LogR_segmented: placeholder, NULL
# 4. Tumor_BAF_segmented: placeholder, NULL
# 5. Germline_LogR data matrix
# 6. Germline_BAF data matrix
# 7. SNPpos: position of all SNPs
# 8. ch: a list containing vectors with the indices for each chromosome (e.g. Tumor_LogR[ch[[13]],] will output the Tumor_LogR data of chromosome 13
# 9. chr: a list containing vectors with the indices for each distinct part that can be segmented separately (e.g. chromosome arm, stretch of DNA between gaps in the array design)
ascat.loadData = function(Tumor_LogR_file, Tumor_BAF_file, samplenames, Germline_LogR_file = NULL, Germline_BAF_file = NULL, chrs = c(1:22,"X"), Tumor_counts_file = NULL, Germline_counts_file = NULL) {

  Tumor_counts = NULL
  Germline_counts = NULL

  # read in SNP array data files
  print.noquote("Reading Tumor LogR data...")
  Tumor_LogR <- read.table(Tumor_LogR_file, header=T, row.names=1, comment.char="", sep = "\t")
  colnames(Tumor_LogR)[3:ncol(Tumor_LogR)] = samplenames
  print.noquote("Reading Tumor BAF data...")
  Tumor_BAF <- read.table(Tumor_BAF_file, header=T, row.names=1, comment.char="", sep = "\t")
  colnames(Tumor_BAF)[3:ncol(Tumor_BAF)] = samplenames
  if(!is.null(Tumor_counts_file)){
	  Tumor_counts <- read.table(Tumor_counts_file, header=T, row.names=1, comment.char="", sep = "\t")
  }

  # make SNPpos vector that contains genomic position for all SNPs and remove all data not on chromosome 1-22,X
  print.noquote("Registering SNP locations...")
  SNPpos <- Tumor_LogR[,1:2]
  SNPpos = SNPpos[SNPpos[,1]%in%chrs,]

  Tumor_LogR = Tumor_LogR[rownames(SNPpos),c(-1,-2),drop=F]
  Tumor_BAF = Tumor_BAF[rownames(SNPpos),c(-1,-2),drop=F]
  if(!is.null(Tumor_counts_file)){
	Tumor_counts = Tumor_counts[rownames(SNPpos),]
  }

  # sort all data by genomic position
  last = 0;
  ch = list();
  SNPorder = vector(length=dim(SNPpos)[1])
  for (i in 1:length(chrs)) {
	#print.noquote(paste("chr=",chrs[i],sep=""))

    chrke = SNPpos[SNPpos[,1]==chrs[i],]
    chrpos = chrke[,2]
    names(chrpos) = rownames(chrke)
    #print.noquote(paste("Sorting chromosome ",chrs[i],"...",sep=""))
    #time1=Sys.time()
    chrpos = sort(chrpos)
    #DCW if-else added 020611
    if(length(chrpos)>0){
		ch[[i]] = (last+1):(last+length(chrpos))
		SNPorder[ch[[i]]] = names(chrpos)
		last = last+length(chrpos)
    }
    else{
    	ch[[i]] = array(0,0)
    }
    #time2=Sys.time()
    #print.noquote(paste("Finished sorting chromosome ",chrs[i],". Time taken= ",difftime(time2,time1),sep=""))
  }
  SNPpos = SNPpos[SNPorder,]
  Tumor_LogR=Tumor_LogR[SNPorder,,drop=F]
  Tumor_BAF=Tumor_BAF[SNPorder,,drop=F]
  if(!is.null(Tumor_counts_file)){
	  Tumor_counts=Tumor_counts[SNPorder,]
  }

  # write final SNP positions to file
  #write.table(SNPpos,"SNPpos.txt", sep="\t")

  return(list(Tumor_LogR = Tumor_LogR, Tumor_BAF = Tumor_BAF,
              Tumor_LogR_segmented = NULL, Tumor_BAF_segmented = NULL,
              Tumor_counts=Tumor_counts, Germline_counts=Germline_counts,
              SNPpos = SNPpos, ch = ch, chrs = chrs,
              samples = colnames(Tumor_LogR)))
}

args=(commandArgs(TRUE))
outputFile<-toString(args[1])
tumorLogRdata<-toString(args[2])
tumorBAFdata<-toString(args[3])
samplename = toString(args[4])

ascat.bc = ascat.loadData(tumorLogRdata, tumorBAFdata, samplenames=c(samplename))
ascat.customPlotRawLogRData(ascat.bc, outFile=outputFile)

q(save="no")