// Runs the real BATTENBERG_CORE script on a prepared tmpBattenberg base and
// one chromosome's phasing directory. Used by tests/mock/run.sh only.

include { BATTENBERG_CORE } from '../../modules/local/battenberg_core.nf'

workflow {
    main:
    BATTENBERG_CORE(
        channel.value(tuple(params.tumor_name, params.normal_name, file(params.base))),
        channel.fromPath(params.chrom_dir, type: 'dir').collect(),
        file("${params.refdir}/impute/impute_info.txt"),
        params.sex.toUpperCase() == 'MALE',
    )

    publish:
    results = BATTENBERG_CORE.out.workdir.map { _tn, _nn, wd -> wd }.mix(
        BATTENBERG_CORE.out.solution,
        BATTENBERG_CORE.out.subclones,
        BATTENBERG_CORE.out.rho_psi,
        BATTENBERG_CORE.out.purity_ploidy,
    )
}

output {
    results { path '.' }
}
