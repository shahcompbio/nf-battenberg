// cgpBattenberg WGS copy-number pipeline. Ports toil_battenberg.
// See README.md for the stage specification.

include { SUBCLONES    } from './subworkflows/local/subclones.nf'
include { REFIT        } from './subworkflows/local/refit.nf'
include { FINALISE_RUN } from './subworkflows/local/finalise.nf'

def required(name, value) {
    if (value == null) {
        error "Missing --${name}. It is required for --step ${params.step}."
    }
    return value
}

// A reference panel: the explicit --<name> wins; otherwise it is <refdir>/<rel>.
def panel(name, rel) {
    return params[name]
        ?: (params.refdir
            ? "${params.refdir}/${rel}"
            : error("Missing --${name}. Set it, or set --refdir."))
}

workflow {
    main:
    // --- common inputs, shared by every step ---
    bams = channel.value(
        tuple(
            file(required('tumor_bam', params.tumor_bam)),
            file(params.tumor_bai ?: "${params.tumor_bam}.bai"),
            file(required('normal_bam', params.normal_bam)),
            file(params.normal_bai ?: "${params.normal_bam}.bai"),
        )
    )
    refs = channel.value(
        tuple(
            file(required('reference', params.reference)),
            file("${params.reference}.fai"),
        )
    )
    prob_loci            = file(panel('prob_loci', 'probloci.txt.gz'))
    ignore_contigs_file  = file(panel('ignore_contigs_file', 'ignored-contigs.txt'))
    thousand_genomes_loc = file(panel('thousand_genomes_loc', '1000genomesloci'))
    impute_info          = file(panel('impute_info', 'impute/impute_info.txt'))
    is_male              = required('sex', params.sex).toString().toUpperCase() == 'MALE'
    // a --flag on the command line arrives as a string, so "false" is truthy
    scatter_impute       = "${params.scatter_impute}".toLowerCase() !in ['false', '0', 'no']

    bin_dir = "${projectDir}/bin"
    asset_dir = "${projectDir}/assets"
    assets = [
        label_position_by_index: file("${asset_dir}/label_position_by_index"),
        allele_count           : file("${asset_dir}/allele_count"),
        ascat_r                : file("${asset_dir}/ascat.R"),
        calc_chrx_cn           : file("${asset_dir}/calc_chrX_cn.R"),
        allele_gather          : file("${bin_dir}/allele_gather.py"),
        reorder_subclones      : file("${bin_dir}/reorder_subclones.py"),
        plot_genomewide_cn     : file("${bin_dir}/plot_genomewide_cn.py"),
        rho_psi                : file("${bin_dir}/rho_psi.py"),
        caveman_cn_inputs      : file("${bin_dir}/caveman_cn_inputs.py"),
    ]

    // publishable channels, union across the four sub-commands
    pub_mutant_logr  = channel.empty()
    pub_subclones    = channel.empty()
    pub_rho_psi      = channel.empty()
    pub_plots        = channel.empty()
    pub_solution     = channel.empty()
    pub_workdir      = channel.empty()
    pub_cn_vcf       = channel.empty()
    pub_intermediates = channel.empty()
    pub_ncontamination = channel.empty()
    pub_tumour_cn    = channel.empty()
    pub_normal_cn    = channel.empty()

    if (params.step == 'subclones') {
        SUBCLONES(
            bams,
            refs,
            prob_loci,
            ignore_contigs_file,
            thousand_genomes_loc,
            impute_info,
            file(panel('impute_dir', 'impute')),
            is_male,
            scatter_impute,
            assets,
        )
        pub_mutant_logr = SUBCLONES.out.mutant_logr
        pub_subclones   = SUBCLONES.out.subclones
        pub_rho_psi     = SUBCLONES.out.rho_psi
        pub_plots       = SUBCLONES.out.plots
        pub_solution    = SUBCLONES.out.solution
        pub_workdir     = SUBCLONES.out.workdir.map { _tn, _nn, wd -> wd }
    }
    else if (params.step in ['refitcn', 'forcecn']) {
        prior_workdir = channel.fromPath("${params.prior_outdir ?: params.outdir}/tmpBattenberg", type: 'dir', checkIfExists: true)
        refit_args = params.step == 'refitcn'
            ? [
                chromosome    : required('chromosome', params.chromosome),
                start_position: required('start_position', params.start_position),
                major_allele  : required('major_allele', params.major_allele),
                minor_allele  : required('minor_allele', params.minor_allele),
            ]
            : [
                rho: required('rho', params.rho),
                psi: required('psi', params.psi),
            ]
        REFIT(
            bams,
            refs,
            prob_loci,
            ignore_contigs_file,
            thousand_genomes_loc,
            impute_info,
            is_male,
            params.path_battenberg,
            params.step,
            refit_args,
            prior_workdir,
            assets,
        )
        pub_solution = REFIT.out.solution
        pub_workdir  = REFIT.out.workdir.map { _tn, _nn, wd -> wd }
    }
    else if (params.step == 'finalise') {
        prior_workdir = channel.fromPath("${params.prior_outdir ?: params.outdir}/tmpBattenberg", type: 'dir', checkIfExists: true)
        chosen_solution = channel.fromPath(required('subclones_dir', params.subclones_dir), type: 'dir', checkIfExists: true)
        FINALISE_RUN(
            bams,
            refs,
            prob_loci,
            ignore_contigs_file,
            thousand_genomes_loc,
            impute_info,
            is_male,
            params.path_battenberg,
            'Illumina',
            params.assembly,
            params.species,
            prior_workdir,
            chosen_solution,
            assets,
        )
        pub_cn_vcf         = FINALISE_RUN.out.cn_vcf
        pub_intermediates  = FINALISE_RUN.out.intermediates
        pub_ncontamination = FINALISE_RUN.out.ncontamination
        pub_tumour_cn      = FINALISE_RUN.out.tumour_cn
        pub_normal_cn      = FINALISE_RUN.out.normal_cn
        pub_workdir        = FINALISE_RUN.out.workdir.map { _tn, _nn, wd -> wd }
    }
    else {
        error "Unknown --step '${params.step}'. Use subclones, refitcn, forcecn or finalise."
    }

    versions = channel.topic('versions')
        .unique()
        .map { process, tool, version -> [process.tokenize(':')[-1], "${tool}: ${version}"] }
        .groupTuple()
        .map { process, tools -> "${process}:\n  ${tools.sort().join('\n  ')}" }
        .collectFile(name: 'versions.yml', sort: true, newLine: true)

    publish:
    mutant_logr   = pub_mutant_logr
    subclones     = pub_subclones
    rho_psi       = pub_rho_psi
    plots         = pub_plots
    solution      = pub_solution
    workdir       = pub_workdir
    cn_vcf        = pub_cn_vcf
    intermediates = pub_intermediates
    ncontamination = pub_ncontamination
    tumour_cn     = pub_tumour_cn
    normal_cn     = pub_normal_cn
    versions      = versions
}

output {
    mutant_logr    { path '.' }
    subclones      { path '.' }
    rho_psi        { path '.' }
    plots          { path '.' }
    solution       { path '.' }
    workdir        { path '.' }
    cn_vcf         { path '.' }
    intermediates  { path '.' }
    ncontamination { path '.' }
    tumour_cn      { path '.' }
    normal_cn      { path '.' }
    versions       { path 'pipeline_info' }
}
