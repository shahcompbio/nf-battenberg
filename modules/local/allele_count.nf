// Allele counts for one (sample, chromosome), with the same alleleCounter
// command as Battenberg 3.0.0's getAlleleCounts (R/prepare_wgs.R): base
// quality 20, mapping quality 35, dense-SNP mode, default read flags.
//
// Index 23 reads production's chr23 loci and writes *_alleleFrequencies_chrX.txt,
// because Battenberg 3.0.0 names per-chromosome files after impute_info
// column 1 (1..22, X). This is the only place chr23 becomes X for the counts.

process ALLELE_COUNT {
    tag "${sample}:chr${idx}"

    input:
    tuple val(tumor_name), val(normal_name), val(sample), val(idx),
          path(bam), path(bai)
    path thousand_genomes_loc

    output:
    tuple val(sample), val(idx == 23 ? 'X' : idx.toString()), path("*_alleleFrequencies_chr*.txt"), emit: counts

    script:
    def sample_name = sample == 'tumor' ? tumor_name : normal_name
    def chrom = idx == 23 ? 'X' : idx.toString()
    """
    alleleCounter \\
        -b ${bam} \\
        -l ${thousand_genomes_loc}/1000genomesloci2012_chr${idx}.txt \\
        -o ${sample_name}_alleleFrequencies_chr${chrom}.txt \\
        -m 20 -q 35 --dense-snps
    """

    stub:
    def sample_name = sample == 'tumor' ? tumor_name : normal_name
    def chrom = idx == 23 ? 'X' : idx.toString()
    """
    echo -e "#CHR\\tPOS\\tCount_A\\tCount_C\\tCount_G\\tCount_T\\tGood_depth" > ${sample_name}_alleleFrequencies_chr${chrom}.txt
    """
}
