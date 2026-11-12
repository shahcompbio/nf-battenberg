// Battenberg 3.0.0 WGS copy-number pipeline.
// See README.md for the stage specification.

include { READ_BAM_META } from './modules/local/read_bam_meta.nf'
include { REFIT_CN      } from './modules/local/refit_cn.nf'
include { FINALISE      } from './modules/local/finalise.nf'
include { SUBCLONES     } from './subworkflows/local/subclones.nf'

def required(name, value) {
    if (value == null) {
        error "Missing --${name}. It is required for --step ${params.step}."
    }
    return value
}

workflow {
    main:
    // --- common inputs, shared by every step ---
    bams = channel.value(
        tuple(
            file(required('tumor_bam', params.tumor_bam)),
            file("${params.tumor_bam}.bai"),
            file(required('normal_bam', params.normal_bam)),
            file("${params.normal_bam}.bai"),
        )
    )
    refdir      = required('refdir', params.refdir)
    impute_info = file("${refdir}/impute/impute_info.txt")
    is_male     = required('sex', params.sex).toString().toUpperCase() == 'MALE'
    names       = READ_BAM_META(bams).names

    results = channel.empty()

    if (params.step == 'subclones') {
        results = SUBCLONES(
            names,
            bams,
            file("${refdir}/probloci.txt.gz"),
            file("${refdir}/1000genomesloci"),
            file("${refdir}/battenberg_wgs_gc_correction_1000g_v3"),
            file("${refdir}/battenberg_wgs_replic_correction_1000g_v3"),
            impute_info,
            file("${refdir}/impute"),
            is_male,
        )
    }
    else if (params.step in ['refitcn', 'forcecn', 'finalise']) {
        // tmpBattenberg/ of the prior subclones run
        prior_workdir = names.combine(
            channel.fromPath("${params.prior_outdir ?: params.outdir}/tmpBattenberg", type: 'dir', checkIfExists: true)
        )
        if (params.step == 'finalise') {
            chosen_solution = channel.fromPath(required('subclones_dir', params.subclones_dir), type: 'dir', checkIfExists: true)
            FINALISE(prior_workdir, chosen_solution, is_male)
            results = FINALISE.out.workdir.map { _tn, _nn, wd -> wd }.mix(
                FINALISE.out.intermediates,
                FINALISE.out.ncontamination,
                FINALISE.out.tumour_cn,
                FINALISE.out.normal_cn,
                FINALISE.out.subclones,
                FINALISE.out.rho_psi,
                FINALISE.out.purity_ploidy,
                FINALISE.out.plots,
            )
        }
        else {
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
            solution_dir = params.step == 'refitcn'
                ? "subclones_chr${refit_args.chromosome}_pos${refit_args.start_position}_maj${refit_args.major_allele}_min${refit_args.minor_allele}"
                : String.format('subclones_rho%.4f_psi%.4f', refit_args.rho as double, refit_args.psi as double)
            REFIT_CN(prior_workdir, params.step, solution_dir, refit_args, impute_info, is_male)
            results = REFIT_CN.out.workdir.map { _tn, _nn, wd -> wd }.mix(REFIT_CN.out.solution)
        }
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
    results  = results
    versions = versions
}

output {
    results  { path '.' }
    versions { path 'pipeline_info' }
}
