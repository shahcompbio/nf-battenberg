// Caveman copy-number inputs. Reproduces jobs.py
// WriteCavemanNormalContamination + assets/calc_chrX_cn.R (male only).

process CAVEMAN_INPUTS {
    tag "${tumor_name}"
    publishDir params.outdir, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(tumor_name), val(normal_name), path(workdir, stageAs: 'tmpBattenberg_in')
    path cn_vcf
    val is_male
    val path_battenberg
    path caveman_cn_inputs
    path calc_chrx_cn

    output:
    path 'CAVEMAN_NCONTAMINATION.txt', emit: ncontamination
    path "${tumor_name}_caveman_tumour_cn_input.txt", emit: tumour_cn
    path "${tumor_name}_caveman_normal_cn_input.txt", emit: normal_cn
    path "${tumor_name}_caveman_cn_file_chrX.txt", emit: chrx_cn, optional: true

    script:
    def rho_psi = "tmpBattenberg_in/${tumor_name}_rho_and_psi.txt"
    def chrx_step = is_male
        ? """Rscript --vanilla ${calc_chrx_cn} ${path_battenberg}/fastPCF.R ${tumor_name} tmpBattenberg_in ${tumor_name}_caveman_cn_file_chrX.txt
    CHRX_ARG="--chrx-cn ${tumor_name}_caveman_cn_file_chrX.txt\""""
        : 'CHRX_ARG=""'
    """
    ${chrx_step}

    python3 ${caveman_cn_inputs} \
        --battenberg-cn-vcf ${cn_vcf} \
        --rho-psi ${rho_psi} \
        --out-ncontamination CAVEMAN_NCONTAMINATION.txt \
        --out-tumour ${tumor_name}_caveman_tumour_cn_input.txt \
        --out-normal ${tumor_name}_caveman_normal_cn_input.txt \
        \$CHRX_ARG
    """

    stub:
    """
    echo 0.10000 > CAVEMAN_NCONTAMINATION.txt
    printf '1\\t101\\t200\\t4\\n' > ${tumor_name}_caveman_tumour_cn_input.txt
    printf '1\\t101\\t200\\t2\\n' > ${tumor_name}_caveman_normal_cn_input.txt
    """
}
