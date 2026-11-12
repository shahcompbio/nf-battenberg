// Phasing for one chromosome (Battenberg 3.0.0 run_haplotyping with impute2,
// in bin/battenberg_phase.R). Reads only the two allele-count files, the
// problem loci and the impute panels, so it runs beside PREPROCESS.
//
// The three path columns of impute_info are relative (impute/...). They
// resolve against the task directory, where impute_dir is staged as impute/.
//
// Emits chr<chrom>_out/ with the files BATTENBERG_CORE needs. One directory
// per chromosome keeps the names distinct when BATTENBERG_CORE stages them.

process IMPUTE {
    tag "chr${chrom}"

    input:
    tuple val(tumor_name), val(normal_name), val(chrom), path(tumour_counts), path(normal_counts)
    path prob_loci
    path impute_info
    // Staged under the name that impute_info expects, instead of a link made
    // in the script: `ln -s ... impute` would follow an input already named
    // impute and write the link into the reference folder.
    path impute_dir, stageAs: 'impute'
    val is_male

    output:
    tuple val(chrom), path("chr${chrom}_out", type: 'dir'), emit: chrom_files

    script:
    def male = is_male ? 'TRUE' : 'FALSE'
    """
    battenberg_phase.R ${chrom} ${tumor_name} ${normal_name} ${male} ${impute_info} ${prob_loci}
    mkdir chr${chrom}_out
    mv ${tumor_name}_chr${chrom}_heterozygousMutBAFs_haplotyped.txt \
        ${tumor_name}_impute_output_chr${chrom}_allHaplotypeInfo.txt \
        ${tumor_name}_chr${chrom}_heterozygousData.png chr${chrom}_out/
    """

    stub:
    """
    mkdir chr${chrom}_out
    touch chr${chrom}_out/${tumor_name}_chr${chrom}_heterozygousMutBAFs_haplotyped.txt
    """
}
