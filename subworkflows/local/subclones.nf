include { READ_BAM_META   } from '../../modules/local/read_bam_meta.nf'
include { ALLELE_COUNT    } from '../../modules/local/allele_count.nf'
include { BAFLOG          } from '../../modules/local/baflog.nf'
include { IMPUTE          } from '../../modules/local/impute.nf'
include { BATTENBERG_CORE } from '../../modules/local/battenberg_core.nf'

workflow SUBCLONES {
    take:
    bams                    // tuple(tumor_bam, tumor_bai, normal_bam, normal_bai)
    refs                    // tuple(reference, reference_fai)
    prob_loci
    ignore_contigs_file
    thousand_genomes_loc
    impute_info
    impute_dir
    is_male
    scatter_impute
    assets                  // map: label_position_by_index, allele_count, allele_gather, ascat_r, reorder_subclones, plot_genomewide_cn

    main:
    names = READ_BAM_META(bams).names

    // 46-way scatter: chromosomes 1..23 for the tumour and the normal.
    allele_in = names
        .combine(bams)
        .flatMap { tn, nn, tbam, tbai, nbam, nbai ->
            (1..23).collectMany { c ->
                [
                    tuple(tn, nn, 'tumor', c, tbam, tbai),
                    tuple(tn, nn, 'normal', c, nbam, nbai),
                ]
            }
        }

    ALLELE_COUNT(
        allele_in,
        thousand_genomes_loc,
        assets.label_position_by_index,
        assets.allele_count,
        assets.allele_gather,
    )

    allele_frequencies = ALLELE_COUNT.out.counts.map { _s, _c, f -> f }.collect()

    BAFLOG(
        names,
        allele_frequencies,
        bams,
        refs,
        prob_loci,
        ignore_contigs_file,
        thousand_genomes_loc,
        impute_info,
        is_male,
    )

    if (scatter_impute) {
        chrom_files = IMPUTE(
            BAFLOG.out.workdir,
            channel.of(1..23),
            bams,
            refs,
            prob_loci,
            ignore_contigs_file,
            thousand_genomes_loc,
            impute_info,
            impute_dir,
            is_male,
        ).chrom_files.map { _c, files -> files }.collect()
    }
    else {
        chrom_files = channel.value([])
    }

    BATTENBERG_CORE(
        BAFLOG.out.workdir,
        chrom_files,
        bams,
        refs,
        prob_loci,
        ignore_contigs_file,
        thousand_genomes_loc,
        impute_info,
        impute_dir,
        is_male,
        !scatter_impute,
        assets.ascat_r,
        assets.reorder_subclones,
        assets.plot_genomewide_cn,
    )

    emit:
    workdir     = BATTENBERG_CORE.out.workdir
    solution    = BATTENBERG_CORE.out.solution
    subclones   = BATTENBERG_CORE.out.subclones
    rho_psi     = BATTENBERG_CORE.out.rho_psi
    plots       = BATTENBERG_CORE.out.plots
    mutant_logr = BAFLOG.out.mutant_logr
}
