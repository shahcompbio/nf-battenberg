#!/usr/bin/env Rscript
# Battenberg 3.0.0 segmentation, purity/ploidy fit and subclone calling, with
# battenberg()'s default settings. With RHO and PSI it refits around that
# preset: 3.0.0 searches a small window around it, so the fit lands near, not
# on, the preset, and the bounds are widened so the preset itself is allowed.
# With CHR POS MAJ MIN it takes the preset from suggest_refit, which declares
# the segment at CHR:POS in the existing <t>_subclones.txt to be MAJ+MIN.
#
# Usage: battenberg_fit.R TUMOUR IMPUTE_INFO IS_MALE [RHO PSI | CHR POS MAJ MIN]
# The working directory holds preprocessing's output (<t>_mutantBAF.tab,
# <t>_mutantLogR_gcCorrected.tab, <t>_alleleCounts.tab) and either each
# chromosome's <t>_chr<c>_heterozygousMutBAFs_haplotyped.txt or an existing
# <t>.BAFsegmented.txt, which skips segmentation.
#
# Outputs in the working directory: <t>.BAFsegmented.txt, <t>.logRsegmented.txt,
# <t>_rho_and_psi.txt, <t>_purity_ploidy.txt, <t>_copynumber.txt,
# <t>_copynumber_extended.txt, <t>_segment_masking_details.txt,
# <t>_refit_suggestion.txt and the fit, subclone and post-hoc plots.

suppressPackageStartupMessages(library(Battenberg))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3, 5, 7)) stop("Usage: battenberg_fit.R TUMOUR IMPUTE_INFO IS_MALE [RHO PSI | CHR POS MAJ MIN]")
tumour <- args[1]
is_male <- switch(tolower(args[3]), true = TRUE, false = FALSE, stop("IS_MALE must be true or false, got: ", args[3]))
chrom_names <- get.chrom.names(args[2], is_male)
f <- function(suffix) paste0(tumour, suffix)
preset <- length(args) > 3
rho <- psi <- NA
if (length(args) == 5) {
  rho <- as.numeric(args[4])
  psi <- as.numeric(args[5])
  if (is.na(rho) || is.na(psi)) stop("RHO and PSI must be numbers, got: ", args[4], " ", args[5])
} else if (length(args) == 7) {
  r <- suggest_refit(f("_subclones.txt"), args[4], as.numeric(args[5]), as.numeric(args[6]), as.numeric(args[7]), NA, 1)
  stopifnot(length(r$rho) == 1, r$rho >= 0, r$rho <= 1, r$psi_t >= 0)
  rho <- r$rho
  psi <- r$psi_t
}
if (!file.exists(f(".BAFsegmented.txt"))) {
  combine.baf.files(inputfile.prefix = f("_chr"), inputfile.postfix = "_heterozygousMutBAFs_haplotyped.txt",
                    outputfile = f("_heterozygousMutBAFs_haplotyped.txt"), chr_names = chrom_names)
  segment.baf.phased(samplename = tumour, inputfile = f("_heterozygousMutBAFs_haplotyped.txt"),
                     outputfile = f(".BAFsegmented.txt"), prior_breakpoints_file = NULL, gamma = 10,
                     phasegamma = 1, kmin = 3, phasekmin = 1, calc_seg_baf_option = 3)
}

fit.copy.number(samplename = tumour, outputfile.prefix = f("_"), inputfile.baf.segmented = f(".BAFsegmented.txt"),
                inputfile.baf = f("_mutantBAF.tab"), inputfile.logr = f("_mutantLogR_gcCorrected.tab"),
                dist_choice = 0, ascat_dist_choice = 1,
                min.ploidy = if (preset) min(1.6, psi - 1) else 1.6,
                max.ploidy = if (preset) max(4.8, psi + 1) else 4.8,
                min.rho = if (preset) min(0.1, max(rho - 0.05, 0.01)) else 0.1,
                max.rho = 1.0, min.goodness = 0.63, uninformative_BAF_threshold = 0.51, gamma_param = 1,
                use_preset_rho_psi = preset, preset_rho = rho, preset_psi = psi, read_depth = 30,
                analysis = "paired", nthreads = 1, enhanced_grid_search = FALSE)

callSubclones(sample.name = tumour, baf.segmented.file = f(".BAFsegmented.txt"),
              logr.file = f("_mutantLogR_gcCorrected.tab"), rho.psi.file = f("_rho_and_psi.txt"),
              output.file = f("_copynumber.txt"), output.figures.prefix = f("_subclones_chr"),
              output.gw.figures.prefix = f("_BattenbergProfile"), masking_output_file = f("_segment_masking_details.txt"),
              prior_breakpoints_file = NULL, chr_names = chrom_names, gamma = 1, segmentation.gamma = NA,
              siglevel = 0.05, maxdist = 0.01, max_allowed_state = 250, cn_upper_limit = 1000,
              noperms = 1000, seed = 1, calc_seg_baf_option = 3)

# Male X is hemizygous, so its copy number comes from logR segmentation alone.
# GRCh37d5 uses hg19 coordinates.
if (is_male && "X" %in% chrom_names) {
  callChrXsubclones(tumourname = tumour, X_gamma = 1000, X_kmin = 100, genomebuild = "hg19", AR = TRUE,
                    prior_breakpoints_file = NULL, chrom_names = chrom_names, data_type = "wgs")
}

make_posthoc_plots(samplename = tumour, logr_file = f("_mutantLogR_gcCorrected.tab"),
                   bafsegmented_file = f(".BAFsegmented.txt"), logrsegmented_file = f(".logRsegmented.txt"),
                   allelecounts_file = f("_alleleCounts.tab"))
cnfit_to_refit_suggestions(samplename = tumour, subclones_file = f("_copynumber_extended.txt"),
                           rho_psi_file = f("_rho_and_psi.txt"), gamma_param = 1)
