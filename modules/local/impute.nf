// The six per-chromosome phasing stages, for one chromosome.
// Reproduces jobs.py imputefromaf..plothaplotypes (steps == 23).
//
// Each task stages the shared tmpBattenberg/ from BAFLOG read-only and emits
// only the files it produced for that chromosome. BATTENBERG_CORE overlays
// them back onto the base directory.
//
// Confirmed on analysis 598937: across the 23 tasks, `battenberg.pl -index N`
// wrote 4675 distinct files and no name appeared under two chromosomes. Set
// params.scatter_impute = false to run these stages inside BATTENBERG_CORE
// instead (subworkflows/local/subclones.nf).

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
    path impute_dir
    val is_male

    // The directory, not its contents. BATTENBERG_CORE stages these under
    // chrom_files/, so one entry per chromosome keeps the names distinct and
    // keeps the progress/ subdirectory intact for the overlay.
    output:
    tuple val(chrom), path("chr${chrom}_out", type: 'dir'), emit: chrom_files

    script:
    def male_flag = is_male ? '-is-male' : ''
    def stages = ['imputefromaf', 'impute', 'combineimpute', 'haplotypebafs', 'cleanuppostbaf', 'plothaplotypes']
    """
    # Copy the working directory, dereferencing links, without any impute/
    # that a 1.5.0 run copied in. Then link the panels for the stages below.
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - --exclude=./impute . | tar -C tmpBattenberg -xf -)
    mkdir tmpBattenberg/impute
    for f in ${impute_dir}/*; do ln -sf "\$(readlink -f \$f)" tmpBattenberg/impute/; done

    # Stamp after the copy and the links, so find below returns only what the
    # stages write. Keep the stamp outside tmpBattenberg so find never returns it.
    touch .stamp

    for stage in ${stages.join(' ')}; do
        battenberg.pl -p \$stage -index ${chrom} -outdir . \
            -tumbam ${tumor_bam} -normbam ${normal_bam} \
            -reference \$(pwd)/${reference_fai} \
            -prob-loci \$(pwd)/${prob_loci} \
            -ignore-contigs-file \$(pwd)/${ignore_contigs_file} \
            -thousand-genomes-loc \$(pwd)/${thousand_genomes_loc} \
            -impute-info \$(pwd)/${impute_info} ${male_flag}
    done

    # Files the stages above wrote or changed.
    mkdir chr${chrom}_out
    ( cd tmpBattenberg && find . -newer ../.stamp -type f -print0 ) \
        | ( cd tmpBattenberg && xargs -0 -r -I{} cp --parents {} ../chr${chrom}_out/ )
    rm -rf tmpBattenberg/impute
    """

    stub:
    """
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - --exclude=./impute . | tar -C tmpBattenberg -xf -)
    mkdir tmpBattenberg/impute
    for f in ${impute_dir}/*; do ln -sf "\$(readlink -f \$f)" tmpBattenberg/impute/; done
    mkdir -p chr${chrom}_out/progress
    touch chr${chrom}_out/progress/impute_chr${chrom}.done
    rm -rf tmpBattenberg/impute
    """
}
