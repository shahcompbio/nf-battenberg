include { READ_BAM_META } from '../../modules/local/read_bam_meta.nf'
include { FINALISE      } from '../../modules/local/finalise.nf'

workflow FINALISE_RUN {
    take:
    bams
    is_male
    prior_workdir           // tmpBattenberg/ of the prior subclones run
    chosen_solution         // the accepted subclones_* directory

    main:
    names = READ_BAM_META(bams).names
    workdir_in = names.combine(prior_workdir).map { tn, nn, wd -> tuple(tn, nn, wd) }

    FINALISE(workdir_in, chosen_solution, is_male)

    emit:
    workdir        = FINALISE.out.workdir
    intermediates  = FINALISE.out.intermediates
    ncontamination = FINALISE.out.ncontamination
    tumour_cn      = FINALISE.out.tumour_cn
    normal_cn      = FINALISE.out.normal_cn
    subclones      = FINALISE.out.subclones
    rho_psi        = FINALISE.out.rho_psi
    purity_ploidy  = FINALISE.out.purity_ploidy
    plots          = FINALISE.out.plots
}
