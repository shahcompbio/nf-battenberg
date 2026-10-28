// refitcn / forcecn: recompute or force purity and ploidy, refit, re-run
// subclones. Reproduces jobs.py refitcn() / forcecn() +
// delete_subclones_progress_file + the subclones re-run + the post-subclones
// custom steps + save_subclones_intermediates.
//
// `solution_dir` (the subclones_chr../subclones_rho.. directory name) and the
// refit arguments are computed in the calling subworkflow.

process REFIT_CN {
    tag "${tumor_name}:${mode}"

    input:
    tuple val(tumor_name), val(normal_name), path(workdir, stageAs: 'tmpBattenberg_in')
    val mode                 // 'refitcn' | 'forcecn'
    val solution_dir
    val refit_args           // map: chromosome/start_position/major_allele/minor_allele OR rho/psi
    tuple path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai)
    path prob_loci
    path ignore_contigs_file
    path thousand_genomes_loc
    path impute_info
    val is_male
    val path_battenberg
    path rho_psi_script
    path ascat_r
    path reorder_subclones
    path plot_genomewide_cn

    output:
    tuple val(tumor_name), val(normal_name), path('tmpBattenberg', type: 'dir'), emit: workdir
    path "${solution_dir}", type: 'dir', emit: solution

    script:
    def a = refit_args
    def male_flag = is_male ? '-is-male' : ''
    def refs = "-tumbam ${tumor_bam} -normbam ${normal_bam} -reference \$(pwd)/${reference_fai} -prob-loci \$(pwd)/${prob_loci} -ignore-contigs-file \$(pwd)/${ignore_contigs_file} -thousand-genomes-loc \$(pwd)/${thousand_genomes_loc} -impute-info \$(pwd)/${impute_info} ${male_flag}"
    def refit_step = mode == 'refitcn'
        ? """RHO_PSI=\$(python3 ${rho_psi_script} compute tmpBattenberg/${tumor_name}_subclones.txt ${a.chromosome} ${a.start_position} ${a.major_allele} ${a.minor_allele})
    ( cd tmpBattenberg && Rscript --vanilla ${path_battenberg}/FitCopyNumber.R ${path_battenberg} ${tumor_name} ${tumor_name}_ 0 1 0.51 1 1.6 4.8 0.1 0.63 \$(echo "\$RHO_PSI" | cut -f1) \$(echo "\$RHO_PSI" | cut -f2) )"""
        : "python3 ${rho_psi_script} force tmpBattenberg/${tumor_name}_rho_and_psi.txt ${a.rho} ${a.psi} ${tumor_name}_rho_and_psi.pre_forcecn.txt"
    """
    # Copy the working directory, dereferencing links, without any impute/
    # that a 1.5.0 run copied in.
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - --exclude=./impute . | tar -C tmpBattenberg -xf -)

    ${refit_step}

    rm -f "tmpBattenberg/progress/Sanger::CGP::Battenberg::Implement::battenberg_callsubclones.0"
    battenberg.pl -p subclones -index 1 -outdir . ${refs}

    for png in tmpBattenberg/*Tumor*.png; do
        [ -e "\$png" ] || continue
        base=\$(basename "\$png" .png)
        cp "\$png" "tmpBattenberg/\${base}_original.png"
        Rscript ${ascat_r} "\$png" tmpBattenberg/${tumor_name}_mutantLogR.tab tmpBattenberg/${tumor_name}_mutantBAF.tab ${tumor_name}
    done

    python3 ${reorder_subclones} tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_subclones.reordered.txt
    mv tmpBattenberg/${tumor_name}_subclones.reordered.txt tmpBattenberg/${tumor_name}_subclones.txt

    python3 ${plot_genomewide_cn} tmpBattenberg/${tumor_name}_subclones.txt --label "${solution_dir}"

    mkdir "${solution_dir}"
    cp tmpBattenberg/*_subclones_*.png tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_rho_and_psi.txt tmpBattenberg/*_subclones.txt "${solution_dir}/"
    """

    stub:
    """
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - --exclude=./impute . | tar -C tmpBattenberg -xf -)
    touch tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_subclones_chr1.png tmpBattenberg/${tumor_name}_genomewide_cn.png
    mkdir "${solution_dir}"
    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_subclones_chr1.png tmpBattenberg/${tumor_name}_genomewide_cn.png "${solution_dir}/"
    """
}
