process INDEX_REFERENCE {
    tag "$reference"

    input:
    path reference

    output:
    tuple path(reference), path("${reference}.*"), emit: index
    path "versions_index_reference.yml", emit: versions

    script:
    """
    bwa index ${reference}
    (bwa 2>&1 || true) | sed -n 's/^Version: /bwa: /p' | awk 'NR==1' > versions_index_reference.yml
    """
}

process ALIGN_READS {
    tag "$sample_id"
    publishDir { "${params.outdir}/${sample_id}/alignment" }, mode: 'copy', enabled: (params.save_raw_bam in [true, 'true', 'True', 'TRUE'])

    input:
    tuple val(sample_id), path(reads)
    path reference
    path bwa_index
    val min_map_qual
    val platform

    output:
    tuple val(sample_id), path("${sample_id}_raw.bam"), emit: bam
    tuple val(sample_id), path("versions_align_reads.yml"), emit: versions

    script:
    if (platform == 'illumina') {
        """
        # Align paired-end reads (pre-computed index staged), fixed -K batch size for retry determinism,
        # drop unmapped/secondary/supplementary & low MAPQ
        bwa mem -K 100000000 -t ${task.cpus} ${reference} ${reads[0]} ${reads[1]} | \\
            samtools view -@ ${task.cpus} -b -F 0x904 -q ${min_map_qual} - | \\
            samtools sort -@ ${task.cpus} -o ${sample_id}_raw.bam -
        (bwa 2>&1 || true) | sed -n 's/^Version: /bwa: /p' | awk 'NR==1' > versions_align_reads.yml
        samtools --version 2>&1 | awk 'NR==1 {sub(/^samtools /, "samtools: "); print}' >> versions_align_reads.yml
        """
    } else {
        """
        # Align single-end long reads without secondary alignments, drop unmapped/secondary/supplementary & low MAPQ
        minimap2 -ax map-ont --secondary=no -t ${task.cpus} ${reference} ${reads} | \\
            samtools view -@ ${task.cpus} -b -F 0x904 -q ${min_map_qual} - | \\
            samtools sort -@ ${task.cpus} -o ${sample_id}_raw.bam -
        minimap2 --version 2>&1 | awk 'NR==1 {print "minimap2: " \$0}' > versions_align_reads.yml
        samtools --version 2>&1 | awk 'NR==1 {sub(/^samtools /, "samtools: "); print}' >> versions_align_reads.yml
        """
    }
}
