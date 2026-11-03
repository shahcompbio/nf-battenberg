// Read the sample names from the BAM SM tags.

process READ_BAM_META {
    tag "${tumor_bam.simpleName}"

    input:
    tuple path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai)

    output:
    tuple env('TUMOR_NAME'), env('NORMAL_NAME'), emit: names
    tuple val("${task.process}"), val('samtools'), eval('(samtools 2>&1 || true) | sed -n "s/^Version: //p" | cut -d" " -f1'), topic: versions

    script:
    """
    TUMOR_NAME=\$(samtools samples ${tumor_bam} | head -1 | cut -f1)
    NORMAL_NAME=\$(samtools samples ${normal_bam} | head -1 | cut -f1)

    if [ "\$TUMOR_NAME" = . ]; then echo "no SM tag in ${tumor_bam}" >&2; exit 1; fi
    if [ "\$NORMAL_NAME" = . ]; then echo "no SM tag in ${normal_bam}" >&2; exit 1; fi
    """

    stub:
    """
    TUMOR_NAME=tumor
    NORMAL_NAME=normal
    """
}
