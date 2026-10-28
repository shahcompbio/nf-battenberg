// combinebafs -> segmentphased -> fitcn -> subclones, plus the post-subclones
// custom steps. Reproduces jobs.py combinebafs..subclones +
// make_optimal_bound_png + reorder_subclones_by_frac +
// save_subclones_intermediates (subclones_original/).

process BATTENBERG_CORE {
    tag "${tumor_name}"

    input:
    tuple val(tumor_name), val(normal_name), path(workdir, stageAs: 'tmpBattenberg_base')
    path chrom_files, stageAs: 'chrom_files/*'
    tuple path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai)
    path prob_loci
    path ignore_contigs_file
    path thousand_genomes_loc
    path impute_info
    path impute_dir
    val is_male
    val run_impute_here
    path ascat_r
    path reorder_subclones
    path plot_genomewide_cn

    output:
    tuple val(tumor_name), val(normal_name), path('tmpBattenberg', type: 'dir'), emit: workdir
    path 'subclones_original', type: 'dir', emit: solution
    path "${tumor_name}_subclones.txt", emit: subclones
    path "${tumor_name}_rho_and_psi.txt", emit: rho_psi
    path '*.png', emit: plots

    script:
    def male_flag = is_male ? '-is-male' : ''
    def refs = "-tumbam ${tumor_bam} -normbam ${normal_bam} -reference \$(pwd)/${reference_fai} -prob-loci \$(pwd)/${prob_loci} -ignore-contigs-file \$(pwd)/${ignore_contigs_file} -thousand-genomes-loc \$(pwd)/${thousand_genomes_loc} -impute-info \$(pwd)/${impute_info} ${male_flag}"
    def impute_block = run_impute_here
        ? 'for stage in imputefromaf impute combineimpute haplotypebafs cleanuppostbaf plothaplotypes; do for c in $(seq 1 23); do bb $stage $c; done; done'
        : 'cp -rL chrom_files/*/. tmpBattenberg/'
    """
    bb() { battenberg.pl -p "\$1" -index "\$2" -outdir . ${refs}; }

    # Copy the working directory, dereferencing links, without any impute/
    # that a 1.5.0 run copied in. Only the phasing stages in impute_block read
    # the panels, so link them for it and remove the links after.
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_base -chf - --exclude=./impute . | tar -C tmpBattenberg -xf -)
    mkdir tmpBattenberg/impute
    for f in ${impute_dir}/*; do ln -sf "\$(readlink -f \$f)" tmpBattenberg/impute/; done
    ${impute_block}
    rm -rf tmpBattenberg/impute

    bb combinebafs 1
    bb segmentphased 1
    bb fitcn 1
    bb subclones 1

    # Optimal-bounds tumour PNG (assets/ascat.R).
    for png in tmpBattenberg/*Tumor*.png; do
        [ -e "\$png" ] || continue
        base=\$(basename "\$png" .png)
        cp "\$png" "tmpBattenberg/\${base}_original.png"
        Rscript ${ascat_r} "\$png" \
            tmpBattenberg/${tumor_name}_mutantLogR.tab \
            tmpBattenberg/${tumor_name}_mutantBAF.tab \
            ${tumor_name}
    done

    python3 ${reorder_subclones} \
        tmpBattenberg/${tumor_name}_subclones.txt \
        tmpBattenberg/${tumor_name}_subclones.reordered.txt
    mv tmpBattenberg/${tumor_name}_subclones.reordered.txt tmpBattenberg/${tumor_name}_subclones.txt

    python3 ${plot_genomewide_cn} \
        tmpBattenberg/${tumor_name}_subclones.txt --label subclones_original

    # subclones_original/ = the SUBCLONES_PATTERNS from tmpBattenberg
    mkdir subclones_original
    cp tmpBattenberg/*_subclones_*.png tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_rho_and_psi.txt tmpBattenberg/*_subclones.txt subclones_original/

    cp tmpBattenberg/${tumor_name}_subclones.txt .
    cp tmpBattenberg/${tumor_name}_rho_and_psi.txt .
    cp tmpBattenberg/*.png . 2>/dev/null || true
    """

    stub:
    // The overlay half of impute_block only. The other half shells out to
    // battenberg.pl, which a stub run has no business calling.
    def stub_overlay = run_impute_here ? '' : 'cp -rL chrom_files/*/. tmpBattenberg/'
    """
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_base -chf - --exclude=./impute . | tar -C tmpBattenberg -xf -)
    mkdir tmpBattenberg/impute
    for f in ${impute_dir}/*; do ln -sf "\$(readlink -f \$f)" tmpBattenberg/impute/; done
    ${stub_overlay}
    rm -rf tmpBattenberg/impute
    touch tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt
    touch tmpBattenberg/${tumor_name}_subclones_chr1.png tmpBattenberg/${tumor_name}_genomewide_cn.png
    mkdir subclones_original
    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_subclones_chr1.png tmpBattenberg/${tumor_name}_genomewide_cn.png subclones_original/
    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt .
    touch ${tumor_name}_Tumor.png
    """
}
