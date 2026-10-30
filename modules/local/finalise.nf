// Finalise the accepted solution: stage it back into tmpBattenberg/, pack the
// intermediates, publish the solution as the top-level files Isabl reads, and
// write the Caveman copy-number inputs (bin/caveman_cn_inputs.py). A male
// sample's chromosome X rows come from callChrXsubclones in the solution.

process FINALISE {
    tag "${tumor_name}"

    input:
    tuple val(tumor_name), val(normal_name), path(workdir, stageAs: 'tmpBattenberg_in')
    path solution_dir
    val is_male

    output:
    tuple val(tumor_name), val(normal_name), path('tmpBattenberg', type: 'dir'), emit: workdir
    path 'intermediates.tar.gz', emit: intermediates
    path 'CAVEMAN_NCONTAMINATION.txt', emit: ncontamination
    path "${tumor_name}_caveman_tumour_cn_input.txt", emit: tumour_cn
    path "${tumor_name}_caveman_normal_cn_input.txt", emit: normal_cn
    path "${tumor_name}_subclones.txt", emit: subclones
    path "${tumor_name}_rho_and_psi.txt", emit: rho_psi
    path "${tumor_name}_purity_ploidy.txt", emit: purity_ploidy
    path '*.png', emit: plots

    script:
    def male_flag = is_male ? '--male' : ''
    """
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - . | tar -C tmpBattenberg -xf -)

    # tmpBattenberg/ holds the latest attempt, so stage the accepted solution
    # over it.
    cp ${solution_dir}/*_subclones_chr*.png ${solution_dir}/*_genomewide_cn.png ${solution_dir}/*_rho_and_psi.txt ${solution_dir}/*_purity_ploidy.txt ${solution_dir}/*_subclones.txt ${solution_dir}/*_copynumber*.txt tmpBattenberg/

    mkdir intermediates
    for pat in '*BAF.tab' '*LogR*.tab' '*BAFsegmented.txt' '*logRsegmented.txt'; do
        for f in tmpBattenberg/\$pat; do [ -e "\$f" ] && cp "\$f" intermediates/; done
    done
    tar czf intermediates.tar.gz -C intermediates .
    rm -rf intermediates

    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_purity_ploidy.txt tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_subclones_chr*.png .

    caveman_cn_inputs.py \\
        --subclones ${tumor_name}_subclones.txt \\
        --rho-psi ${tumor_name}_rho_and_psi.txt \\
        --out-ncontamination CAVEMAN_NCONTAMINATION.txt \\
        --out-tumour ${tumor_name}_caveman_tumour_cn_input.txt \\
        --out-normal ${tumor_name}_caveman_normal_cn_input.txt ${male_flag}
    """

    stub:
    """
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - . | tar -C tmpBattenberg -xf -)
    cp ${solution_dir}/*_subclones_chr*.png ${solution_dir}/*_genomewide_cn.png ${solution_dir}/*_rho_and_psi.txt ${solution_dir}/*_purity_ploidy.txt ${solution_dir}/*_subclones.txt ${solution_dir}/*_copynumber*.txt tmpBattenberg/
    tar czf intermediates.tar.gz -C tmpBattenberg .
    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_purity_ploidy.txt tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_subclones_chr*.png .
    echo 0.10000 > CAVEMAN_NCONTAMINATION.txt
    printf '1\\t101\\t200\\t4\\n' > ${tumor_name}_caveman_tumour_cn_input.txt
    printf '1\\t101\\t200\\t2\\n' > ${tumor_name}_caveman_normal_cn_input.txt
    """
}
