process CONSENSUS_GEN {
    tag "$sample_id"
    publishDir { "${params.outdir}/${sample_id}/consensus" }, mode: 'copy', pattern: '{*_consensus.fasta,versions_consensus_gen.yml}'

    input:
    tuple val(sample_id), path(bam), path(bai), path(consensus_vcf), path(ambiguity_mask)
    path reference
    val min_consensus_depth
    val min_map_qual
    val min_base_qual
    val use_iupac
    val trim_terminal_ns

    output:
    tuple val(sample_id), path("${sample_id}_consensus.fasta"), emit: consensus
    tuple val(sample_id), path("${sample_id}_low_coverage_mask.bed"), emit: low_coverage_mask
    tuple val(sample_id), path("versions_consensus_gen.yml"), emit: versions

    script:
    def hap_arg = use_iupac ? "-H I" : "-H A"
    def trim_flag = trim_terminal_ns ? "--trim-terminal-ns" : ""
    """
    # Clean CRLF and empty lines from reference FASTA to prevent bcftools consensus from skipping contigs
    awk '{ sub(/\\r\$/, ""); if (NF > 0) print }' ${reference} > clean_reference.fasta
    TOTAL_REFS=\$(awk '/^>/{c++} END{print (c > 0 ? c : 1)}' clean_reference.fasta)

    # Create coverage depth mask synced with VARIANT_CALL MAPQ/BaseQ/flag/overlap filters on pileup BAM
    # -J includes reads with deletions so genuine biological deletions are not falsely masked with N
    # -s (--single) counts overlapping paired-end mates once, matching bcftools mpileup overlap detection
    samtools depth -aa -J -s -Q ${min_map_qual} -q ${min_base_qual} -G 0xF04 ${bam} | \\
        awk -v min_dp="${min_consensus_depth}" '\$3 < min_dp {print \$1 "\\t" \$2-1 "\\t" \$2}' > ${sample_id}_low_coverage_mask.bed

    # Subtract promoted consensus deletions (e.g. Illumina soft-clipped large deletions where depth -J is 0x)
    # so genuine deletions are cleanly removed rather than masked as 'N'
    mask_consensus_deletions.py --bed ${sample_id}_low_coverage_mask.bed --vcf ${consensus_vcf} --out ${sample_id}_low_coverage_mask.bed

    # Merge low-coverage mask with separate unresolved/split-allele ambiguity_mask.bed ONLY for bcftools consensus
    # (keeps coverage dropout metrics strictly depth-based while preventing silent minority-REF bias)
    cat ${sample_id}_low_coverage_mask.bed ${ambiguity_mask} | sort -k1,1 -k2,2n > combined_mask.bed

    # Compress and index consensus VCF
    bgzip -c ${consensus_vcf} > ${consensus_vcf}.gz
    tabix -p vcf ${consensus_vcf}.gz

    # Generate raw consensus, masking low-cov & unresolved split-allele sites with N
    bcftools consensus ${hap_arg} -f clean_reference.fasta -m combined_mask.bed ${consensus_vcf}.gz > raw_consensus.fasta

    # Omit 0-coverage / 100%-N ghost contigs, optionally trim terminal Ns, and format clean headers
    clean_consensus_fasta.py \\
        --input raw_consensus.fasta \\
        --output ${sample_id}_consensus.fasta \\
        --sample-id "${sample_id}" \\
        --total-refs "\${TOTAL_REFS}" \\
        ${trim_flag}

    samtools --version 2>&1 | awk 'NR==1 {sub(/^samtools /, "samtools: "); print}' > versions_consensus_gen.yml
    bcftools --version 2>&1 | awk 'NR==1 {sub(/^bcftools /, "bcftools: "); print}' >> versions_consensus_gen.yml
    (tabix --version 2>&1 || true) | awk 'NR==1 {sub(/^tabix[^0-9]*/, "tabix: "); print}' >> versions_consensus_gen.yml
    """
}
