// refitcn / forcecn: refit the copy-number profile around a preset purity and
// ploidy with Battenberg 3.0.0 through bin/battenberg_fit.R RHO PSI, then
// rebuild <t>_subclones.txt, draw the genome-wide plot and save the solution.
//
// refitcn computes the preset from one segment and its wanted allele copy
// numbers (bin/rho_psi.py compute); forcecn takes it from the parameters. Both
// refit and recompute ploidy: fit.copy.number lands near, not on, the preset.
// The segmentation in tmpBattenberg/ is reused.
//
// `solution_dir` (the subclones_chr../subclones_rho.. directory name) is
// computed in the calling subworkflow.

process REFIT_CN {
    tag "${tumor_name}:${mode}"

    input:
    tuple val(tumor_name), val(normal_name), path(workdir, stageAs: 'tmpBattenberg_in')
    val mode                 // 'refitcn' | 'forcecn'
    val solution_dir
    val refit_args           // map: chromosome/start_position/major_allele/minor_allele OR rho/psi
    path impute_info
    val is_male

    output:
    tuple val(tumor_name), val(normal_name), path('tmpBattenberg', type: 'dir'), emit: workdir
    path "${solution_dir}", type: 'dir', emit: solution
    tuple val("${task.process}"), val('battenberg'), eval("Rscript -e 'cat(format(packageVersion(\"Battenberg\")))' 2>/dev/null || true"), topic: versions

    script:
    def a = refit_args
    def rho_psi = mode == 'refitcn'
        ? "\$(rho_psi.py compute ${tumor_name}_subclones.txt ${a.chromosome} ${a.start_position} ${a.major_allele} ${a.minor_allele})"
        : "${a.rho} ${a.psi}"
    """
    # Copy the working directory, dereferencing links.
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - . | tar -C tmpBattenberg -xf -)

    (
        cd tmpBattenberg
        RHO_PSI="${rho_psi}"
        # Unquoted on purpose: split "rho<TAB>psi" into two arguments.
        battenberg_fit.R ${tumor_name} ../${impute_info} ${is_male} \$RHO_PSI
        reorder_subclones.py ${tumor_name}_copynumber_extended.txt ${tumor_name}_subclones.txt
        plot_genomewide_cn.py ${tumor_name}_subclones.txt --label "${solution_dir}"
    )

    mkdir "${solution_dir}"
    cp tmpBattenberg/*_subclones_chr*.png tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_rho_and_psi.txt tmpBattenberg/*_purity_ploidy.txt tmpBattenberg/*_subclones.txt tmpBattenberg/*_copynumber*.txt "${solution_dir}/"
    """

    stub:
    """
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - . | tar -C tmpBattenberg -xf -)
    for f in _subclones.txt _rho_and_psi.txt _purity_ploidy.txt _copynumber.txt _copynumber_extended.txt _subclones_chr1.png _genomewide_cn.png; do
        touch tmpBattenberg/${tumor_name}\$f
    done

    mkdir "${solution_dir}"
    cp tmpBattenberg/*_subclones_chr*.png tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_rho_and_psi.txt tmpBattenberg/*_purity_ploidy.txt tmpBattenberg/*_subclones.txt tmpBattenberg/*_copynumber*.txt "${solution_dir}/"
    """
}
