include { READ_BAM_META } from '../../modules/local/read_bam_meta.nf'
include { REFIT_CN      } from '../../modules/local/refit_cn.nf'

workflow REFIT {
    take:
    bams
    refs
    prob_loci
    ignore_contigs_file
    thousand_genomes_loc
    impute_info
    is_male
    path_battenberg
    mode                    // 'refitcn' | 'forcecn'
    refit_args              // map
    prior_workdir           // path to the tmpBattenberg/ of a prior subclones run
    assets                  // map: rho_psi, ascat_r, reorder_subclones, plot_genomewide_cn

    main:
    names = READ_BAM_META(bams).names

    solution_dir = mode == 'refitcn'
        ? "subclones_chr${refit_args.chromosome}_pos${refit_args.start_position}_maj${refit_args.major_allele}_min${refit_args.minor_allele}"
        : String.format('subclones_rho%.4f_psi%.4f', refit_args.rho as double, refit_args.psi as double)

    workdir_in = names.combine(prior_workdir).map { tn, nn, wd -> tuple(tn, nn, wd) }

    REFIT_CN(
        workdir_in,
        mode,
        solution_dir,
        refit_args,
        bams,
        refs,
        prob_loci,
        ignore_contigs_file,
        thousand_genomes_loc,
        impute_info,
        is_male,
        path_battenberg,
        assets.rho_psi,
        assets.ascat_r,
        assets.reorder_subclones,
        assets.plot_genomewide_cn,
    )

    emit:
    workdir  = REFIT_CN.out.workdir
    solution = REFIT_CN.out.solution
}
