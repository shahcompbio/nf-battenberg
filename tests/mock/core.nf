// Runs the real BATTENBERG_CORE script on a prepared tmpBattenberg base and
// one chromosome's phasing directory. Used by tests/mock/run.sh only.

include { BATTENBERG_CORE } from '../../modules/local/battenberg_core.nf'

workflow {
    main:
    BATTENBERG_CORE(
        channel.value(tuple(params.tumor_name, params.normal_name, file(params.base))),
        channel.fromPath(params.chrom_dir, type: 'dir').collect(),
        file(params.impute_info),
        params.sex.toUpperCase() == 'MALE',
    )

    publish:
    workdir  = BATTENBERG_CORE.out.workdir.map { _tn, _nn, wd -> wd }
    solution = BATTENBERG_CORE.out.solution
    files    = BATTENBERG_CORE.out.subclones.mix(BATTENBERG_CORE.out.rho_psi, BATTENBERG_CORE.out.purity_ploidy)
}

output {
    workdir  { path '.' }
    solution { path '.' }
    files    { path '.' }
}
