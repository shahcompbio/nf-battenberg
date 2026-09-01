// battenberg.pl -p baflog. Reproduces jobs.py baflog +
// copy_mutantlogr_to_outdir + symlink_impute_files.
//
// Seeds tmpBattenberg/ with the allele-frequency files and their progress
// touch-files so battenberg.pl skips its own allele counting, then emits the
// whole tmpBattenberg/ directory for the downstream stages.

process BAFLOG {
    tag "${tumor_name}"

    input:
    tuple val(tumor_name), val(normal_name)
    path allele_frequencies, stageAs: 'allele_frequencies/*'
    tuple path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai)
    path prob_loci
    path ignore_contigs_file
    path thousand_genomes_loc
    path impute_info
    path impute_dir
    val is_male

    output:
    tuple val(tumor_name), val(normal_name), path('tmpBattenberg', type: 'dir'), emit: workdir
    path "${tumor_name}_mutantLogR.tab", emit: mutant_logr
    tuple val("${task.process}"), val('battenberg'), eval('battenberg_version.pl 2>&1 | sed -n "s/^Version: //p"'), topic: versions

    script:
    def male_flag = is_male ? '-is-male' : ''
    """
    mkdir -p tmpBattenberg/progress tmpBattenberg/results tmpBattenberg/logs

    # allele frequencies + the progress markers cgpBattenberg checks
    cp allele_frequencies/*_alleleFrequencies_chr*.txt tmpBattenberg/
    i=1
    while [ \$i -le 46 ]; do
        touch "tmpBattenberg/progress/Sanger::CGP::Battenberg::Implement::battenberg_allelecount.\$i"
        i=\$((i + 1))
    done

    # battenberg.pl runs its R scripts from a subdirectory, so every path it
    # forwards must be absolute.
    battenberg.pl -p baflog -index 1 -outdir . \
        -tumbam ${tumor_bam} -normbam ${normal_bam} \
        -reference \$(pwd)/${reference_fai} \
        -prob-loci \$(pwd)/${prob_loci} \
        -ignore-contigs-file \$(pwd)/${ignore_contigs_file} \
        -thousand-genomes-loc \$(pwd)/${thousand_genomes_loc} \
        -impute-info \$(pwd)/${impute_info} ${male_flag}

    ln -f tmpBattenberg/${tumor_name}_mutantLogR.tab ${tumor_name}_mutantLogR.tab

    mkdir -p tmpBattenberg/impute
    for f in ${impute_dir}/*; do ln -sf "\$(readlink -f \$f)" tmpBattenberg/impute/; done
    """

    stub:
    """
    mkdir -p tmpBattenberg/progress
    cp allele_frequencies/*.txt tmpBattenberg/ 2>/dev/null || true
    touch tmpBattenberg/${tumor_name}_mutantLogR.tab tmpBattenberg/${tumor_name}_mutantBAF.tab
    ln -f tmpBattenberg/${tumor_name}_mutantLogR.tab ${tumor_name}_mutantLogR.tab
    """
}
