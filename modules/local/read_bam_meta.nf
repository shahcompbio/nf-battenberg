// Read the sample names from the BAM SM tags.
// Replaces toil_battenberg/options.py:get_bam_tag + process_parsed_options.

process READ_BAM_META {
    tag "${tumor_bam.simpleName}"

    input:
    tuple path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai)

    output:
    tuple env('TUMOR_NAME'), env('NORMAL_NAME'), emit: names
    tuple val("${task.process}"), val('samtools'), eval('(samtools 2>&1 || true) | sed -n "s/^Version: //p" | cut -d" " -f1'), topic: versions

    script:
    """
    read_sm() {
        samtools view -H "\$1" \
            | awk -F'\\t' '/^@RG/ { for (i = 1; i <= NF; i++) if (\$i ~ /^SM:/) { sub(/^SM:/, "", \$i); print \$i; exit } }'
    }
    TUMOR_NAME=\$(read_sm ${tumor_bam})
    NORMAL_NAME=\$(read_sm ${normal_bam})

    if [ -z "\$TUMOR_NAME" ]; then echo "no SM tag in ${tumor_bam}" >&2; exit 1; fi
    if [ -z "\$NORMAL_NAME" ]; then echo "no SM tag in ${normal_bam}" >&2; exit 1; fi
    """

    stub:
    """
    TUMOR_NAME=tumor
    NORMAL_NAME=normal
    """
}
