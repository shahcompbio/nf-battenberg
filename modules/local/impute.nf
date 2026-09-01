// The six per-chromosome phasing stages, for one chromosome.
// Reproduces jobs.py imputefromaf..plothaplotypes (steps == 23).
//
// Each task stages the shared tmpBattenberg/ from BAFLOG read-only and emits
// only the files it produced for that chromosome. BATTENBERG_CORE overlays
// them back onto the base directory.
//
// ponytail: this assumes battenberg.pl -index <chr> touches only that
// chromosome's files. Confirm on the first cluster run. If it leaks state,
// set params.scatter_impute = false to run these stages inside
// BATTENBERG_CORE instead (subworkflows/local/subclones.nf).

process IMPUTE {
    tag "chr${chrom}"

    input:
    tuple val(tumor_name), val(normal_name), path(workdir, stageAs: 'tmpBattenberg_in')
    val chrom
    tuple path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai)
    path prob_loci
    path ignore_contigs_file
    path thousand_genomes_loc
    path impute_info
    val is_male

    output:
    tuple val(chrom), path("chr${chrom}_out/**"), emit: chrom_files

    script:
    def male_flag = is_male ? '-is-male' : ''
    def stages = ['imputefromaf', 'impute', 'combineimpute', 'haplotypebafs', 'cleanuppostbaf', 'plothaplotypes']
    """
    cp -rL tmpBattenberg_in tmpBattenberg

    for stage in ${stages.join(' ')}; do
        battenberg.pl -p \$stage -index ${chrom} -outdir . \
            -tumbam ${tumor_bam} -normbam ${normal_bam} \
            -reference \$(pwd)/${reference_fai} \
            -prob-loci \$(pwd)/${prob_loci} \
            -ignore-contigs-file \$(pwd)/${ignore_contigs_file} \
            -thousand-genomes-loc \$(pwd)/${thousand_genomes_loc} \
            -impute-info \$(pwd)/${impute_info} ${male_flag}
    done

    # Files new or changed relative to the staged input.
    mkdir chr${chrom}_out
    ( cd tmpBattenberg && find . -newer ../tmpBattenberg_in -type f -print0 ) \
        | ( cd tmpBattenberg && xargs -0 -I{} cp --parents {} ../chr${chrom}_out/ )
    """

    stub:
    """
    mkdir -p chr${chrom}_out/progress
    touch chr${chrom}_out/progress/impute_chr${chrom}.done
    """
}
