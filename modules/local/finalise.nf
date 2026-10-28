// battenberg.pl -p finalise. Reproduces jobs.py finalise pre-steps
// (stage_subclones_intermediates + sort_segmentphase_and_fitcn +
// link_intermediates) and the finalise call itself.

process FINALISE {
    tag "${tumor_name}"

    input:
    tuple val(tumor_name), val(normal_name), path(workdir, stageAs: 'tmpBattenberg_in')
    path solution_dir
    tuple path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai)
    path prob_loci
    path ignore_contigs_file
    path thousand_genomes_loc
    path impute_info
    val is_male
    val platform
    val assembly
    val species

    output:
    tuple val(tumor_name), val(normal_name), path('tmpBattenberg', type: 'dir'), emit: workdir
    path "${tumor_name}_battenberg_cn.vcf.gz", emit: cn_vcf
    path 'intermediates.tar.gz', emit: intermediates
    path '*.png', emit: plots, optional: true

    script:
    def male_flag = is_male ? '-is-male' : ''
    """
    # Copy the working directory, dereferencing links, without any impute/
    # that a 1.5.0 run copied in.
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - --exclude=./impute . | tar -C tmpBattenberg -xf -)

    # stage the chosen solution back into the working directory
    cp ${solution_dir}/*_subclones_*.png ${solution_dir}/*_rho_and_psi.txt ${solution_dir}/*_subclones.txt tmpBattenberg/

    # finalise needs BAFsegmented / logRsegmented position-sorted
    for f in ${tumor_name}.BAFsegmented.txt ${tumor_name}.logRsegmented.txt; do
        ( head -n1 "tmpBattenberg/\$f"; tail -n +2 "tmpBattenberg/\$f" | sort -k2,2 -k3,3n ) > tmpBattenberg/.sorted
        mv tmpBattenberg/.sorted "tmpBattenberg/\$f"
    done

    # intermediates.tar.gz
    mkdir intermediates
    for pat in '*BAF.tab' '*LogR.tab' '*BAFsegmented.txt' '*logRsegmented.txt'; do
        for f in tmpBattenberg/\$pat; do [ -e "\$f" ] && cp "\$f" intermediates/; done
    done
    tar czf intermediates.tar.gz -C intermediates .
    rm -rf intermediates

    battenberg.pl -p finalise -index 1 -outdir . \
        -tumbam ${tumor_bam} -normbam ${normal_bam} \
        -reference \$(pwd)/${reference_fai} \
        -prob-loci \$(pwd)/${prob_loci} \
        -ignore-contigs-file \$(pwd)/${ignore_contigs_file} \
        -thousand-genomes-loc \$(pwd)/${thousand_genomes_loc} \
        -impute-info \$(pwd)/${impute_info} ${male_flag} \
        -protocol WGS -assembly ${assembly} -species ${species} -platform ${platform}

    cp tmpBattenberg/${tumor_name}_battenberg_cn.vcf.gz . 2>/dev/null || cp tmpBattenberg/*_battenberg_cn.vcf.gz .
    cp tmpBattenberg/*.png . 2>/dev/null || true
    """

    stub:
    """
    mkdir tmpBattenberg
    (set -o pipefail; tar -C tmpBattenberg_in -chf - --exclude=./impute . | tar -C tmpBattenberg -xf -)
    printf '##fileformat=VCFv4.1\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tNORMAL\\tTUMOUR\\n1\\t100\\t.\\t.\\t.\\t.\\t.\\tEND=200\\tGT:X:Y\\t0:2:0\\t0:3:1\\n' | gzip > ${tumor_name}_battenberg_cn.vcf.gz
    cp ${tumor_name}_battenberg_cn.vcf.gz tmpBattenberg/
    tar czf intermediates.tar.gz -C tmpBattenberg .
    """
}
