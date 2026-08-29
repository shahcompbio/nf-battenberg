include { READ_BAM_META  } from '../../modules/local/read_bam_meta.nf'
include { FINALISE       } from '../../modules/local/finalise.nf'
include { CAVEMAN_INPUTS } from '../../modules/local/caveman_inputs.nf'

workflow FINALISE_RUN {
    take:
    bams
    refs
    prob_loci
    ignore_contigs_file
    thousand_genomes_loc
    impute_info
    is_male
    path_battenberg
    platform
    assembly
    species
    prior_workdir           // tmpBattenberg/ of the prior subclones run
    chosen_solution         // the selected subclones_* directory
    assets                  // map: caveman_cn_inputs, calc_chrx_cn

    main:
    names = READ_BAM_META(bams).names
    workdir_in = names.combine(prior_workdir).map { tn, nn, wd -> tuple(tn, nn, wd) }

    FINALISE(
        workdir_in,
        chosen_solution,
        bams,
        refs,
        prob_loci,
        ignore_contigs_file,
        thousand_genomes_loc,
        impute_info,
        is_male,
        platform,
        assembly,
        species,
    )

    CAVEMAN_INPUTS(
        FINALISE.out.workdir,
        FINALISE.out.cn_vcf,
        is_male,
        path_battenberg,
        assets.caveman_cn_inputs,
        assets.calc_chrx_cn,
    )

    emit:
    workdir        = FINALISE.out.workdir
    cn_vcf         = FINALISE.out.cn_vcf
    intermediates  = FINALISE.out.intermediates
    ncontamination = CAVEMAN_INPUTS.out.ncontamination
    tumour_cn      = CAVEMAN_INPUTS.out.tumour_cn
    normal_cn      = CAVEMAN_INPUTS.out.normal_cn
}
