// Finalise the accepted solution: stage it back into tmpBattenberg/, pack the
// intermediates, publish the solution as the top-level files Isabl reads, and
// write the Caveman copy-number inputs (bin/caveman_cn_inputs.py) and the
// copy-number VCF that click_wgspost likely reads (bin/cn_vcf.py, bgzip and
// tabix). A male sample's chromosome X rows come from callChrXsubclones in the
// solution.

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
    path "${tumor_name}_battenberg_cn.vcf.gz", emit: cn_vcf
    path "${tumor_name}_battenberg_cn.vcf.gz.tbi", emit: cn_vcf_tbi
    path "${tumor_name}_subclones.txt", emit: subclones
    path "${tumor_name}_rho_and_psi.txt", emit: rho_psi
    path "${tumor_name}_purity_ploidy.txt", emit: purity_ploidy
    path '*.png', emit: plots

    script:
    def male_flag = is_male ? '--male' : ''
    """
    cp -rL tmpBattenberg_in tmpBattenberg

    # tmpBattenberg/ holds the latest attempt, so stage the accepted solution
    # over it.
    cp ${solution_dir}/*_subclones_chr*.png ${solution_dir}/*_genomewide_cn.png ${solution_dir}/*_rho_and_psi.txt ${solution_dir}/*_purity_ploidy.txt ${solution_dir}/*_subclones.txt ${solution_dir}/*_copynumber*.txt tmpBattenberg/

    (cd tmpBattenberg && tar czf ../intermediates.tar.gz ./*BAF.tab ./*LogR*.tab ./*BAFsegmented.txt ./*logRsegmented.txt)

    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_purity_ploidy.txt tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_subclones_chr*.png .

    caveman_cn_inputs.py \\
        --subclones ${tumor_name}_subclones.txt \\
        --rho-psi ${tumor_name}_rho_and_psi.txt \\
        --out-ncontamination CAVEMAN_NCONTAMINATION.txt \\
        --out-tumour ${tumor_name}_caveman_tumour_cn_input.txt \\
        --out-normal ${tumor_name}_caveman_normal_cn_input.txt ${male_flag}

    cn_vcf.py \\
        --subclones ${tumor_name}_subclones.txt \\
        --tumour-name ${tumor_name} \\
        --normal-name ${normal_name} \\
        --out ${tumor_name}_battenberg_cn.vcf ${male_flag}
    bgzip ${tumor_name}_battenberg_cn.vcf
    tabix -p vcf ${tumor_name}_battenberg_cn.vcf.gz
    """

    stub:
    """
    cp -rL tmpBattenberg_in tmpBattenberg
    cp ${solution_dir}/*_subclones_chr*.png ${solution_dir}/*_genomewide_cn.png ${solution_dir}/*_rho_and_psi.txt ${solution_dir}/*_purity_ploidy.txt ${solution_dir}/*_subclones.txt ${solution_dir}/*_copynumber*.txt tmpBattenberg/
    tar czf intermediates.tar.gz -C tmpBattenberg .
    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_purity_ploidy.txt tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_subclones_chr*.png .
    echo 0.10000 > CAVEMAN_NCONTAMINATION.txt
    printf '1\\t101\\t200\\t4\\n' > ${tumor_name}_caveman_tumour_cn_input.txt
    printf '1\\t101\\t200\\t2\\n' > ${tumor_name}_caveman_normal_cn_input.txt
    touch ${tumor_name}_battenberg_cn.vcf.gz ${tumor_name}_battenberg_cn.vcf.gz.tbi
    """
}
