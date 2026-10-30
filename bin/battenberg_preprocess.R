#!/usr/bin/env Rscript
# Battenberg 3.0.0 preprocessing: BAF and logR from allele counts, then GC and
# replication-timing correction of the tumour logR. Same calls and settings as
# battenberg()'s prepare_wgs() with skip_allele_counting, split open so the BAF
# randomisation gets a fixed seed.
#
# Usage: battenberg_preprocess.R TUMOUR NORMAL IMPUTE_INFO IS_MALE ALLELES_PREFIX GC_PREFIX RT_PREFIX
# The working directory holds <TUMOUR|NORMAL>_alleleFrequencies_chr<c>.txt for
# every chromosome get.chrom.names() returns (IMPUTE_INFO column 1; X is in it
# for a male too, through its PAR rows). The prefixes end just before the
# chromosome name, for example ref/1000_genomes_GC_corr_chr_.
#
# Outputs in the working directory: <t>_{normal,mutant}BAF.tab,
# <t>_{normal,mutant}LogR.tab, <t>_mutantLogR_gcCorrected.tab,
# <t>_alleleCounts.tab, <t>_GCwindowCorrelations_{before,after}Correction.txt,
# <t>.tumour.png and <t>.germline.png.

suppressPackageStartupMessages(library(Battenberg))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) {
  stop("Usage: battenberg_preprocess.R TUMOUR NORMAL IMPUTE_INFO IS_MALE ALLELES_PREFIX GC_PREFIX RT_PREFIX")
}
tumour <- args[1]
normal <- args[2]
impute_info <- args[3]
is_male <- switch(tolower(args[4]), true = TRUE, false = FALSE, stop("IS_MALE must be true or false, got: ", args[4]))
chrom_names <- get.chrom.names(impute_info, is_male)

getBAFsAndLogRs(
  tumourAlleleCountsFile.prefix = paste0(tumour, "_alleleFrequencies_chr"),
  normalAlleleCountsFile.prefix = paste0(normal, "_alleleFrequencies_chr"),
  figuresFile.prefix = paste0(tumour, "_"),
  BAFnormalFile = paste0(tumour, "_normalBAF.tab"),
  BAFmutantFile = paste0(tumour, "_mutantBAF.tab"),
  logRnormalFile = paste0(tumour, "_normalLogR.tab"),
  logRmutantFile = paste0(tumour, "_mutantLogR.tab"),
  combinedAlleleCountsFile = paste0(tumour, "_alleleCounts.tab"),
  chr_names = chrom_names,
  g1000file.prefix = args[5],
  minCounts = 10,
  samplename = tumour,
  seed = 1
)
gc.correct.wgs(
  Tumour_LogR_file = paste0(tumour, "_mutantLogR.tab"),
  outfile = paste0(tumour, "_mutantLogR_gcCorrected.tab"),
  correlations_outfile = paste0(tumour, "_GCwindowCorrelations.txt"),
  gc_content_file_prefix = args[6],
  replic_timing_file_prefix = args[7],
  chrom_names = chrom_names
)
