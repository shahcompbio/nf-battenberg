// BAF and logR for the whole genome, then GC and replication-timing correction
// of the tumour logR (Battenberg 3.0.0 getBAFsAndLogRs + gc.correct.wgs, in
// bin/battenberg_preprocess.R). One task: it peaks at about 35 GB.
//
// 3.0.0 names per-chromosome files after impute_info column 1 (1..22, X).
// Production's alleles and the GC/RT files call X "23", so ref/ links them all
// and adds the X names. The script reads only column 1 of impute_info.
//
// Emits tmpBattenberg/ without the allele counts: the links to them are removed.

process PREPROCESS {
    tag "${tumor_name}"

    input:
    tuple val(tumor_name), val(normal_name)
    path allele_frequencies, stageAs: 'allele_frequencies/*'
    path thousand_genomes_loc
    path gc_correction_dir
    path replic_timing_dir
    path impute_info
    val is_male

    output:
    tuple val(tumor_name), val(normal_name), path('tmpBattenberg', type: 'dir'), emit: workdir
    tuple val("${task.process}"), val('battenberg'), eval("Rscript -e 'cat(as.character(packageVersion(\"Battenberg\")))' 2>/dev/null || true"), topic: versions

    script:
    def male = is_male ? 'TRUE' : 'FALSE'
    """
    mkdir ref tmpBattenberg
    ln -s "\$(readlink -f ${thousand_genomes_loc})"/1000genomesAlleles2012_chr*.txt ref/
    ln -s "\$(readlink -f ${gc_correction_dir})"/1000_genomes_GC_corr_chr_*.txt.gz ref/
    ln -s "\$(readlink -f ${replic_timing_dir})"/1000_genomes_replication_timing_chr_*.txt.gz ref/
    ln -sf 1000genomesAlleles2012_chr23.txt ref/1000genomesAlleles2012_chrX.txt
    ln -sf 1000_genomes_GC_corr_chr_23.txt.gz ref/1000_genomes_GC_corr_chr_X.txt.gz
    ln -sf 1000_genomes_replication_timing_chr_23.txt.gz ref/1000_genomes_replication_timing_chr_X.txt.gz

    cd tmpBattenberg
    ln -s ../allele_frequencies/*_alleleFrequencies_chr*.txt .
    battenberg_preprocess.R ${tumor_name} ${normal_name} ../${impute_info} ${male} \
        ../ref/1000genomesAlleles2012_chr ../ref/1000_genomes_GC_corr_chr_ ../ref/1000_genomes_replication_timing_chr_
    rm *_alleleFrequencies_chr*.txt
    """

    stub:
    """
    mkdir tmpBattenberg
    for f in normalBAF.tab mutantBAF.tab normalLogR.tab mutantLogR.tab mutantLogR_gcCorrected.tab alleleCounts.tab; do
        touch tmpBattenberg/${tumor_name}_\$f
    done
    touch tmpBattenberg/${tumor_name}.tumour.png tmpBattenberg/${tumor_name}.germline.png
    """
}
