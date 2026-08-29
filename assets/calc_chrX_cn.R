# Author: Gunes Gundem, Juan Medina
# Institute: Memorial Sloan Kettering Cancer Center
# This script calculates copy number for chrX since Battenberg does not call CN for chrX

# parse arguments
args <- commandArgs(TRUE)
FASTPCF_PATH <- args[1]
TNAME <- args[2] # tumor sample name
RUNDIR <- args[3] # caveman output dir
output_file <- args[4]

# determine input and output files
input_file = paste(RUNDIR,'/',TNAME,'_mutantLogR.tab',sep='') # input file
samplename = as.character(TNAME) # sample name
print(output_file)

# Temp file to store logR data.
logr_chrX_tmp = paste(getwd(),'/', samplename, "_mutantLogR_chrX.tab", sep="")

# get psi and rho from RUNDIR/TNAME_rho_and_psi.txt
# use FRAC_GENOME row to extract the values
dat <- read.delim(paste(RUNDIR,'/',TNAME,'_rho_and_psi.txt',sep=''))
ploidy = dat[2,2]
cellularity = dat[2,1]

print("The cellularity is:")
print(cellularity)

# We are using selectFastPcf from BBG with gamma parameter 25 to
# compute copy number segments.
source(FASTPCF_PATH)

system(paste("grep Chromosome ", input_file, " > ", logr_chrX_tmp, "; zless ", input_file, " | awk '$2==\"X\"' >> ", logr_chrX_tmp, sep=" "))

data = read.table(logr_chrX_tmp,sep="\t",header=T)
data = data[!is.na(data[,3]) & !is.nan(data[,3]) & !is.infinite(data[,3]),]

# The larger the gamma parameter, the smaller the number of segments we get.
# By multiplying gamma with STD of logR we penalize noisy logR data and
# get cleaner segments.
gamma = 25
sdev = getMad(data[,3],k=25)
res = selectFastPcf(data[,3], 6, gamma * sdev, T)

# Compute CN.
segLogR = res$yhat
out.data = cbind(data, segLogR)
logRadjustment = log2(ploidy / 2)
out.data$CN = (2^(out.data$segLogR+logRadjustment)-1 + cellularity)/cellularity

# Make sure CN is non-negative.
out.data$CN[out.data$CN < 0] = 0

# Get integer CN.
out.data$curr_cn = round(out.data$CN)

# Compute n and n + 1 difference in integer CN.
out.data$prev_cn = c(-1, out.data$curr_cn[1:(nrow(out.data)-1)])

# Find changing points.
out.data$change_cn = out.data$curr_cn - out.data$prev_cn
idx = which(out.data$change_cn != 0)

# Starts are change positions.
starts = out.data[idx,"Position"]

# Ends are changes - 1 positions plus the last position in dataframe.
if (length(idx) > 1) {
    ends_idx = idx - 1
    ends_idx = c(ends_idx[2:length(ends_idx)], nrow(out.data))
    ends = out.data[ends_idx, "Position"]

# Edge case when only one segment: set ends to last position in dataframe.
} else {
    ends = out.data[nrow(out.data), "Position"]
}

# Merge CN data.
output = cbind(starts, ends, out.data[idx,"curr_cn"])

write.table(
    cbind("X", output), output_file,
    sep="\t", quote=F, row.names=F, col.names=F
    )

system(paste('rm ', logr_chrX_tmp, sep=''))
