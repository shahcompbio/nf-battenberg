// Fit purity and ploidy and call subclonal copy number for one tumour, with
// Battenberg 3.0.0 through bin/battenberg_fit.R: combine.baf.files,
// segment.baf.phased, fit.copy.number, callSubclones, callChrXsubclones (male),
// make_posthoc_plots and cnfit_to_refit_suggestions. Then rebuild the 68-field
// <t>_subclones.txt (bin/reorder_subclones.py), draw the genome-wide plot and
// save the solution as subclones_original/.
//
// tmpBattenberg/ is the PREPROCESS output with the per-chromosome IMPUTE
// directories overlaid onto it.

process BATTENBERG_CORE {
    tag "${tumor_name}"

    input:
    tuple val(tumor_name), val(normal_name), path(workdir, stageAs: 'tmpBattenberg_base')
    path chrom_files, stageAs: 'chrom_files/*'
    path impute_info
    val is_male

    output:
    tuple val(tumor_name), val(normal_name), path('tmpBattenberg', type: 'dir'), emit: workdir
    path 'subclones_original', type: 'dir', emit: solution
    path "${tumor_name}_subclones.txt", emit: subclones
    path "${tumor_name}_rho_and_psi.txt", emit: rho_psi
    path "${tumor_name}_purity_ploidy.txt", emit: purity_ploidy
    path '*.png', emit: plots
    tuple val("${task.process}"), val('battenberg'), eval("Rscript -e 'cat(format(packageVersion(\"Battenberg\")))' 2>/dev/null || true"), topic: versions

    script:
    """
    # Copy the base directory, dereferencing links, then overlay the phasing
    # output of each chromosome.
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_base -chf - . | tar -C tmpBattenberg -xf -)
    cp -rL chrom_files/*/. tmpBattenberg/

    (
        cd tmpBattenberg
        battenberg_fit.R ${tumor_name} ../${impute_info} ${is_male}
        reorder_subclones.py ${tumor_name}_copynumber_extended.txt ${tumor_name}_subclones.txt
        plot_genomewide_cn.py ${tumor_name}_subclones.txt --label subclones_original
    )

    mkdir subclones_original
    cp tmpBattenberg/*_subclones_chr*.png tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_rho_and_psi.txt tmpBattenberg/*_purity_ploidy.txt tmpBattenberg/*_subclones.txt tmpBattenberg/*_copynumber*.txt subclones_original/

    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_purity_ploidy.txt .
    cp tmpBattenberg/*.png .
    """

    stub:
    """
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_base -chf - . | tar -C tmpBattenberg -xf -)
    cp -rL chrom_files/*/. tmpBattenberg/
    for f in _subclones.txt _rho_and_psi.txt _purity_ploidy.txt _copynumber.txt _copynumber_extended.txt _subclones_chr1.png _genomewide_cn.png .tumour.png .germline.png; do
        touch tmpBattenberg/${tumor_name}\$f
    done

    mkdir subclones_original
    cp tmpBattenberg/*_subclones_chr*.png tmpBattenberg/*_genomewide_cn.png tmpBattenberg/*_rho_and_psi.txt tmpBattenberg/*_purity_ploidy.txt tmpBattenberg/*_subclones.txt tmpBattenberg/*_copynumber*.txt subclones_original/

    cp tmpBattenberg/${tumor_name}_subclones.txt tmpBattenberg/${tumor_name}_rho_and_psi.txt tmpBattenberg/${tumor_name}_purity_ploidy.txt .
    cp tmpBattenberg/*.png .
    """
}
