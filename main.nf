// Battenberg 3.0.0 WGS copy-number pipeline. Ports toil_battenberg.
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
    impute_info = file(panel('impute_info', 'impute/impute_info.txt'))
    is_male     = required('sex', params.sex).toString().toUpperCase() == 'MALE'

    // publishable channels, union across the four sub-commands
    pub_subclones      = channel.empty()
    pub_rho_psi        = channel.empty()
    pub_purity_ploidy  = channel.empty()
    pub_plots          = channel.empty()
    pub_solution       = channel.empty()
    pub_workdir        = channel.empty()
    pub_intermediates  = channel.empty()
    pub_ncontamination = channel.empty()
    pub_tumour_cn      = channel.empty()
    pub_normal_cn      = channel.empty()

    if (params.step == 'subclones') {
        SUBCLONES(
            bams,
            file(panel('prob_loci', 'probloci.txt.gz')),
            file(panel('thousand_genomes_loc', '1000genomesloci')),
            file(panel('gc_correction_dir', 'battenberg_wgs_gc_correction_1000g_v3')),
            file(panel('replic_timing_dir', 'battenberg_wgs_replic_correction_1000g_v3')),
            impute_info,
            file(panel('impute_dir', 'impute')),
            is_male,
            [
                label_position_by_index: file("${projectDir}/assets/label_position_by_index"),
                allele_count           : file("${projectDir}/assets/allele_count"),
            ],
        )
        pub_subclones     = SUBCLONES.out.subclones
        pub_rho_psi       = SUBCLONES.out.rho_psi
        pub_purity_ploidy = SUBCLONES.out.purity_ploidy
        pub_plots         = SUBCLONES.out.plots
        pub_solution      = SUBCLONES.out.solution
        pub_workdir       = SUBCLONES.out.workdir.map { _tn, _nn, wd -> wd }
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
        REFIT(bams, impute_info, is_male, params.step, refit_args, prior_workdir)
        pub_solution = REFIT.out.solution
        pub_workdir  = REFIT.out.workdir.map { _tn, _nn, wd -> wd }
    }
    else if (params.step == 'finalise') {
        prior_workdir = channel.fromPath("${params.prior_outdir ?: params.outdir}/tmpBattenberg", type: 'dir', checkIfExists: true)
        chosen_solution = channel.fromPath(required('subclones_dir', params.subclones_dir), type: 'dir', checkIfExists: true)
        FINALISE_RUN(bams, is_male, prior_workdir, chosen_solution)
        pub_subclones      = FINALISE_RUN.out.subclones
        pub_rho_psi        = FINALISE_RUN.out.rho_psi
        pub_purity_ploidy  = FINALISE_RUN.out.purity_ploidy
        pub_plots          = FINALISE_RUN.out.plots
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
    subclones      = pub_subclones
    rho_psi        = pub_rho_psi
    purity_ploidy  = pub_purity_ploidy
    plots          = pub_plots
    solution       = pub_solution
    workdir        = pub_workdir
    intermediates  = pub_intermediates
    ncontamination = pub_ncontamination
    tumour_cn      = pub_tumour_cn
    normal_cn      = pub_normal_cn
    versions       = versions
}

output {
    subclones      { path '.' }
    rho_psi        { path '.' }
    purity_ploidy  { path '.' }
    plots          { path '.' }
    solution       { path '.' }
    workdir        { path '.' }
    intermediates  { path '.' }
    ncontamination { path '.' }
    tumour_cn      { path '.' }
    normal_cn      { path '.' }
    versions       { path 'pipeline_info' }
}
