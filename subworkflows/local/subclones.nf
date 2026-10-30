include { READ_BAM_META   } from '../../modules/local/read_bam_meta.nf'
include { ALLELE_COUNT    } from '../../modules/local/allele_count.nf'
include { PREPROCESS      } from '../../modules/local/preprocess.nf'
include { IMPUTE          } from '../../modules/local/impute.nf'
include { BATTENBERG_CORE } from '../../modules/local/battenberg_core.nf'

workflow SUBCLONES {
    take:
    bams                    // tuple(tumor_bam, tumor_bai, normal_bam, normal_bai)
    prob_loci
    thousand_genomes_loc
    gc_correction_dir
    replic_timing_dir
    impute_info
    impute_dir
    is_male
    allele_count_bins       // map: label_position_by_index, allele_count (Nim binaries)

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

    counts = ALLELE_COUNT(
        allele_in,
        thousand_genomes_loc,
        allele_count_bins.label_position_by_index,
        allele_count_bins.allele_count,
    ).counts

    PREPROCESS(
        names,
        counts.map { _s, _c, f -> f }.collect(),
        thousand_genomes_loc,
        gc_correction_dir,
        replic_timing_dir,
        impute_info,
        is_male,
    )

    // Phasing needs only the two count files of its chromosome, so it runs
    // beside PREPROCESS.
    tumour_counts = counts.filter { s, _c, _f -> s == 'tumor' }.map { _s, c, f -> tuple(c, f) }
    normal_counts = counts.filter { s, _c, _f -> s == 'normal' }.map { _s, c, f -> tuple(c, f) }
    impute_in = names
        .combine(tumour_counts.join(normal_counts))
        .map { tn, nn, c, tf, nf -> tuple(tn, nn, c, tf, nf) }

    IMPUTE(impute_in, prob_loci, impute_info, impute_dir, is_male)

    BATTENBERG_CORE(
        PREPROCESS.out.workdir,
        IMPUTE.out.chrom_files.map { _c, dir -> dir }.collect(),
        impute_info,
        is_male,
    )

    emit:
    workdir       = BATTENBERG_CORE.out.workdir
    solution      = BATTENBERG_CORE.out.solution
    subclones     = BATTENBERG_CORE.out.subclones
    rho_psi       = BATTENBERG_CORE.out.rho_psi
    purity_ploidy = BATTENBERG_CORE.out.purity_ploidy
    plots         = BATTENBERG_CORE.out.plots
}
