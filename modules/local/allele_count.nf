// Allele counts for one (sample, chromosome). Replaces cgpBattenberg's
// alleleCounter with the Nim binaries. Reproduces jobs.py scatterallele +
// BattenbergProcessAlleleCount + gatherallele.
//
// The Nim binaries in assets/ are x86-64 static ELF. They run inside the
// amd64 shahcompbio/nf-battenberg container. Rebuild for another arch with
// assets/*.nim and hts_nim_static_builder (see README.md).
//
// Index 23 reads production's chr23 loci and writes *_alleleFrequencies_chrX.txt,
// because Battenberg 3.0.0 names per-chromosome files after impute_info
// column 1 (1..22, X). This is the only place chr23 becomes X for the counts.

process ALLELE_COUNT {
    tag "${sample}:chr${idx}"

    input:
    tuple val(tumor_name), val(normal_name), val(sample), val(idx),
          path(bam), path(bai)
    path thousand_genomes_loc
    path label_position_by_index
    path allele_count_bin

    output:
    tuple val(sample), val(idx == 23 ? 'X' : idx.toString()), path("*_alleleFrequencies_chr*.txt"), emit: counts

    script:
    def sample_name = sample == 'tumor' ? tumor_name : normal_name
    def chrom = idx == 23 ? 'X' : idx.toString()
    def loci = "${thousand_genomes_loc}/1000genomesloci2012_chr${idx}.txt"
    def bucket_reads = 1000000000
    """
    mkdir split
    ./${label_position_by_index} ${loci} ${bam} split/positions.txt

    # Bucket loci so each bucket holds ~1e9 estimated reads, then count each.
    # Bucket numbers only grow, so awk drops repeats itself: `sort` would
    # spill millions of lines to the node's /tmp, which can be full.
    awk -v size=${bucket_reads} '
        { cum += \$3; b = int(cum / size) + 1; print \$1"\\t"\$2 >> "split/split."b".txt"; if (b != last) print b; last = b }
    ' split/positions.txt > split/buckets.txt

    while read b; do
        header_flag="--no-header"
        if [ "\$b" = "1" ]; then header_flag=""; fi
        ./${allele_count_bin} split/split.\$b.txt ${bam} split/counts.\$b.txt -t 0 \$header_flag
    done < split/buckets.txt

    allele_gather.py --output ${sample_name}_alleleFrequencies_chr${chrom}.txt split/counts.*.txt
    """

    stub:
    def sample_name = sample == 'tumor' ? tumor_name : normal_name
    def chrom = idx == 23 ? 'X' : idx.toString()
    """
    echo -e "#CHR\\tPOS\\tCount_A\\tCount_C\\tCount_G\\tCount_T\\tGood_depth" > ${sample_name}_alleleFrequencies_chr${chrom}.txt
    """
}
