// Allele counts for one (sample, chromosome). Replaces cgpBattenberg's
// alleleCounter with the Nim binaries. Reproduces jobs.py scatterallele +
// BattenbergProcessAlleleCount + gatherallele.
//
// The Nim binaries in assets/ are x86-64 static ELF. They run inside the
// amd64 shahcompbio/nf-battenberg container. Rebuild for another arch with
// assets/*.nim and hts_nim_static_builder (see README.md).

process ALLELE_COUNT {
    tag "${sample}:chr${chrom}"

    input:
    tuple val(tumor_name), val(normal_name), val(sample), val(chrom),
          path(bam), path(bai)
    path thousand_genomes_loc
    path label_position_by_index
    path allele_count_bin
    path allele_gather

    output:
    tuple val(sample), val(chrom), path("*_alleleFrequencies_chr${chrom}.txt"), emit: counts

    script:
    def sample_name = sample == 'tumor' ? tumor_name : normal_name
    def loci = "${thousand_genomes_loc}/1000genomesloci2012_chr${chrom}.txt"
    def bucket_reads = 1000000000
    """
    mkdir split
    ./${label_position_by_index} ${loci} ${bam} split/positions.txt

    # Bucket loci so each bucket holds ~1e9 estimated reads, then count each.
    awk -v size=${bucket_reads} '
        { cum += \$3; b = int(cum / size) + 1; print \$1"\\t"\$2 >> "split/split."b".txt"; print b }
    ' split/positions.txt | sort -un > split/buckets.txt

    while read b; do
        header_flag="--no-header"
        if [ "\$b" = "1" ]; then header_flag=""; fi
        ./${allele_count_bin} split/split.\$b.txt ${bam} split/counts.\$b.txt -t 0 \$header_flag
    done < split/buckets.txt

    python3 ${allele_gather} --output ${sample_name}_alleleFrequencies_chr${chrom}.txt split/counts.*.txt
    """

    stub:
    def sample_name = sample == 'tumor' ? tumor_name : normal_name
    """
    echo -e "#CHR\\tPOS\\tCount_A\\tCount_C\\tCount_G\\tCount_T\\tGood_depth" > ${sample_name}_alleleFrequencies_chr${chrom}.txt
    """
}
