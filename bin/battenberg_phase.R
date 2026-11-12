#!/usr/bin/env Rscript
# Battenberg 3.0.0 phasing of one chromosome with impute2, as battenberg() runs
# it: heterozygous SNPs from the normal, impute2 in 5 Mb chunks, then the
# haplotyped tumour BAF. For a male, only the PAR rows of X phase.
#
# Usage: battenberg_phase.R CHROM TUMOUR NORMAL IS_MALE IMPUTE_INFO PROB_LOCI
# CHROM is an impute_info column 1 name (1..22 or X). The working directory
# holds <TUMOUR|NORMAL>_alleleFrequencies_chr<CHROM>.txt and the impute/ link
# that the impute_info path columns resolve against.
#
# Outputs in the working directory: <t>_chr<CHROM>_heterozygousMutBAFs_haplotyped.txt,
# <t>_impute_output_chr<CHROM>_allHaplotypeInfo.txt and
# <t>_chr<CHROM>_heterozygousData.png.

suppressPackageStartupMessages(library(Battenberg))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop("Usage: battenberg_phase.R CHROM TUMOUR NORMAL IS_MALE IMPUTE_INFO PROB_LOCI")
}
is_male <- switch(tolower(args[4]), true = TRUE, false = FALSE, stop("IS_MALE must be true or false, got: ", args[4]))

run_haplotyping(
  chrom = args[1],
  tumourname = args[2],
  normalname = args[3],
  ismale = is_male,
  imputeinfofile = args[5],
  problemloci = args[6],
  impute_exe = "impute2",
  min_normal_depth = 10,
  chrom_names = get.chrom.names(args[5], is_male)
)
