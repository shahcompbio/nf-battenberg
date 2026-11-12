// refitcn / forcecn: refit the copy-number profile around a preset purity and
// ploidy with Battenberg 3.0.0 through bin/battenberg_fit.R, then rebuild
// <t>_subclones.txt, publish callSubclones' genome-wide profile as
// <t>_genomewide_cn.png and save the solution.
//
// refitcn passes one segment and its wanted allele copy numbers, and
// battenberg_fit.R computes the preset with Battenberg::suggest_refit; forcecn
// passes the preset rho and psi from the parameters. Both
// refit and recompute ploidy: fit.copy.number lands near, not on, the preset.
// The segmentation in tmpBattenberg/ is reused.
//
// `solution_dir` (the subclones_chr../subclones_rho.. directory name) is
// computed in main.nf.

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
    def preset = mode == 'refitcn'
        ? "${a.chromosome} ${a.start_position} ${a.major_allele} ${a.minor_allele}"
        : "${a.rho} ${a.psi}"
    """
    # Copy the working directory, dereferencing links.
    cp -rL tmpBattenberg_in tmpBattenberg

    (
        cd tmpBattenberg
        battenberg_fit.R ${tumor_name} ../${impute_info} ${is_male} ${preset}
        reorder_subclones.py ${tumor_name}_copynumber_extended.txt ${tumor_name}_subclones.txt
        cp ${tumor_name}_BattenbergProfile_average.png ${tumor_name}_genomewide_cn.png
    )

    mkdir "${solution_dir}"
    cp tmpBattenberg/*_subclones_chr*.png tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_rho_and_psi.txt tmpBattenberg/*_purity_ploidy.txt tmpBattenberg/*_subclones.txt tmpBattenberg/*_copynumber*.txt "${solution_dir}/"
    """

    stub:
    """
    cp -rL tmpBattenberg_in tmpBattenberg
    for f in _subclones.txt _rho_and_psi.txt _purity_ploidy.txt _copynumber.txt _copynumber_extended.txt _subclones_chr1.png _genomewide_cn.png; do
        touch tmpBattenberg/${tumor_name}\$f
    done

    mkdir "${solution_dir}"
    cp tmpBattenberg/*_subclones_chr*.png tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_rho_and_psi.txt tmpBattenberg/*_purity_ploidy.txt tmpBattenberg/*_subclones.txt tmpBattenberg/*_copynumber*.txt "${solution_dir}/"
    """
}
