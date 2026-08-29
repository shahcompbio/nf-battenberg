// cgpBattenberg WGS copy-number pipeline. Ports toil_battenberg.
// See STAGES.md for the stage specification.

include { SUBCLONES     } from './subworkflows/local/subclones.nf'
include { REFIT         } from './subworkflows/local/refit.nf'
include { FINALISE_RUN  } from './subworkflows/local/finalise.nf'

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
    prob_loci            = file(required('prob_loci', params.prob_loci))
    ignore_contigs_file  = file(required('ignore_contigs_file', params.ignore_contigs_file))
    thousand_genomes_loc = file(required('thousand_genomes_loc', params.thousand_genomes_loc))
    impute_info          = file(required('impute_info', params.impute_info))
    is_male              = required('sex', params.sex).toUpperCase() == 'MALE'

    bin_dir = "${projectDir}/bin"
    asset_dir = "${projectDir}/assets"
    assets = [
        label_position_by_index: file("${asset_dir}/label_position_by_index"),
        allele_count           : file("${asset_dir}/allele_count"),
        ascat_r                : file("${asset_dir}/ascat.R"),
        calc_chrx_cn           : file("${asset_dir}/calc_chrX_cn.R"),
        allele_gather          : file("${bin_dir}/allele_gather.py"),
        reorder_subclones      : file("${bin_dir}/reorder_subclones.py"),
        rho_psi                : file("${bin_dir}/rho_psi.py"),
        caveman_cn_inputs      : file("${bin_dir}/caveman_cn_inputs.py"),
    ]

    if (params.step == 'subclones') {
        SUBCLONES(
            bams,
            refs,
            prob_loci,
            ignore_contigs_file,
            thousand_genomes_loc,
            impute_info,
            file(required('impute_dir', params.impute_dir)),
            is_male,
            params.scatter_impute == null ? true : params.scatter_impute,
            assets,
        )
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
    }
    else {
        error "Unknown --step '${params.step}'. Use subclones, refitcn, forcecn or finalise."
    }
}
