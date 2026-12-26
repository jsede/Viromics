process VARIANT_CALL {
    tag "$sample_id"
    publishDir { "${params.outdir}/${sample_id}/variants" }, mode: 'copy', pattern: '{*.vcf,*.vcf.gz,*.vcf.gz.tbi,*_ambiguity_mask.bed,*_large_indels.json,versions_variant_call.yml}'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path reference
    path primer_bed
    val primer_tolerance
    val min_coverage
    val min_consensus_depth
    val min_freq
    val min_map_qual
    val min_base_qual
    val min_variant_qual
    val disable_baq
    val max_mpileup_depth
    val downsample_seed
    val min_consensus_freq
    val use_iupac
    val min_iupac_freq
    val max_iupac_freq
    val platform
    val ont_mpileup_config
    val enable_large_indel_calling
    val min_large_indel_len
    val min_large_ins_len
    val max_large_indel_len
    val max_di_junction_len
    val min_large_indel_consensus_freq
    val min_large_indel_reads

    output:
    tuple val(sample_id), path("${sample_id}.vcf"), emit: vcf
    tuple val(sample_id), path("${sample_id}.vcf.gz"), path("${sample_id}.vcf.gz.tbi"), emit: vcf_indexed
    tuple val(sample_id), path("${sample_id}_consensus.vcf"), emit: consensus_vcf
    tuple val(sample_id), path("${sample_id}_ambiguity_mask.bed"), emit: ambiguity_mask
    tuple val(sample_id), path("${sample_id}_large_indels.json"), emit: large_indels_json
    tuple val(sample_id), path("${sample_id}_pileup.bam"), path("${sample_id}_pileup.bam.bai"), emit: pileup_bam
    tuple val(sample_id), path("versions_variant_call.yml"), emit: versions

    script:
    def platform_mpileup_opts = (platform == 'ont')
        ? ((ont_mpileup_config && ont_mpileup_config != 'none') ? "-X ${ont_mpileup_config}" : "")
        : '-X illumina'
    def baq_opt = disable_baq ? '-B' : ''
    def idepth_cap = (max_mpileup_depth > 0) ? max_mpileup_depth : 1000000
    def iupac_flag = use_iupac ? '--use-iupac' : ''
    def primer_bed_arg = primer_bed ? "--primer-bed ${primer_bed}" : ''
    def li_detect_cmd = enable_large_indel_calling ? """
    detect_large_indels.py \\
        --bam ${bam} \\
        --reference clean_ref.fasta \\
        --sample-id "${sample_id}" \\
        --platform ${platform} \\
        ${primer_bed_arg} \\
        --bcftools-raw-vcf ${sample_id}_raw.bcf \\
        --primer-tolerance ${primer_tolerance} \\
        --min-map-qual ${min_map_qual} \\
        --min-base-qual ${min_base_qual} \\
        --min-coverage ${min_coverage} \\
        --min-consensus-depth ${min_consensus_depth} \\
        --min-freq ${min_freq} \\
        --min-consensus-freq ${min_consensus_freq} \\
        --min-variant-qual ${min_variant_qual} \\
        --min-large-indel-len ${min_large_indel_len} \\
        --min-large-ins-len ${min_large_ins_len} \\
        --max-large-indel-len ${max_large_indel_len} \\
        --max-di-junction-len ${max_di_junction_len} \\
        --min-large-indel-consensus-freq ${min_large_indel_consensus_freq} \\
        --min-large-indel-reads ${min_large_indel_reads} \\
        --seed ${downsample_seed} \\
        --threads ${task.cpus} \\
        --vcf-out ${sample_id}_large_indels_raw.vcf \\
        --json-out ${sample_id}_large_indels_raw.json
    """ : """
    python3 -c 'import json, sys; print(json.dumps({"sample_id": sys.argv[1], "consensus_large_indels": [], "di_junctions": [], "ambiguous_indel_regions": [], "orphan_clip_warnings": [], "tandem_duplications": []}))' "${sample_id}" > ${sample_id}_large_indels_raw.json
    """
    def li_vcf_arg = enable_large_indel_calling ? "--large-indels-vcf ${sample_id}_large_indels_raw.vcf" : ""
    def li_merge_args = "${li_vcf_arg} --large-indels-json ${sample_id}_large_indels_raw.json --min-large-indel-len ${min_large_indel_len} --min-large-ins-len ${min_large_ins_len} --max-large-indel-len ${max_large_indel_len} --max-di-junction-len ${max_di_junction_len} --min-large-indel-consensus-freq ${min_large_indel_consensus_freq} --min-large-indel-reads ${min_large_indel_reads}"
    """
    # Clean blank lines / CRLF in staged reference for bcftools mpileup & norm
    awk '{ sub(/\\r\$/, ""); if (NF > 0) print }' ${reference} > clean_ref.fasta

    # Deterministic strand-balanced downsampling if depth exceeds max_mpileup_depth
    downsample_bam_strand_balanced.py \\
        --bam ${bam} \\
        --out ${sample_id}_pileup.bam \\
        --max-depth ${max_mpileup_depth} \\
        --seed ${downsample_seed} \\
        --map-qual ${min_map_qual} \\
        --base-qual ${min_base_qual} \\
        --threads ${task.cpus}

    # Call variants with diploid likelihoods (captures Illumina subclonal alleles cleanly),
    # include anomalous/non-0x2 pairs (-A) so bcftools mpileup inspects the exact same read set
    # as samtools depth -G 0xF04, disable BAQ (-B) by default, emit FORMAT/AD & FORMAT/DP, and
    # normalize/split multiallelics.
    # NOTE: Keep -X before -Q so explicit min_base_qual overrides -X ont-sup defaults (-Q 0).
    bcftools mpileup -Ou -A -f clean_ref.fasta ${platform_mpileup_opts} ${baq_opt} \\
        -d ${max_mpileup_depth} -L ${idepth_cap} \\
        -q ${min_map_qual} -Q ${min_base_qual} \\
        --ns UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY \\
        -a FORMAT/AD,FORMAT/DP,INFO/AD,INFO/ADF,INFO/ADR \\
        ${sample_id}_pileup.bam | \\
        bcftools call -mv --ploidy 2 -Ou | \\
        bcftools norm -m -any -f clean_ref.fasta -Ob -o ${sample_id}_raw.bcf

    # Filter on QUAL, high-quality FORMAT/DP, and per-allele FORMAT/AD[0:1]/FORMAT/DP
    bcftools filter -i "QUAL>=${min_variant_qual} && FORMAT/DP>=${min_coverage} && FORMAT/DP>0 && (FORMAT/AD[0:1]/FORMAT/DP)>=${min_freq}" -Ov -o ${sample_id}_filtered.vcf ${sample_id}_raw.bcf

    # Optional soft-clip / SA:Z: large deletion & DI-junction detection with competitive haplotype re-scoring
${li_detect_cmd}

    # Decouple reported variants (>= min_freq) from consensus VCF, merge/dedup large indels,
    # enforce DI-particle consensus ceiling, emit separate ambiguity_mask.bed for split alleles,
    # and strip interior repeat-bleed SNPs
    prepare_consensus_vcf.py \\
        --input ${sample_id}_filtered.vcf \\
        --raw-vcf ${sample_id}_raw.bcf \\
        --reported-out ${sample_id}.vcf \\
        --consensus-out ${sample_id}_consensus.vcf \\
        --ambiguity-mask-out ${sample_id}_ambiguity_mask.bed \\
        --min-freq ${min_freq} \\
        --min-consensus-freq ${min_consensus_freq} \\
        --min-coverage ${min_coverage} \\
        --min-consensus-depth ${min_consensus_depth} \\
        --min-variant-qual ${min_variant_qual} \\
        ${iupac_flag} \\
        --min-iupac-freq ${min_iupac_freq} \\
        --max-iupac-freq ${max_iupac_freq} \\
        ${li_merge_args} \\
        --large-indels-json-out ${sample_id}_large_indels.json

    # Publish bgzip + tabix indexed reported VCF for direct IGV / bcftools consumption
    bgzip -c ${sample_id}.vcf > ${sample_id}.vcf.gz
    tabix -p vcf ${sample_id}.vcf.gz

    bcftools --version 2>&1 | awk 'NR==1 {sub(/^bcftools /, "bcftools: "); print}' > versions_variant_call.yml
    samtools --version 2>&1 | awk 'NR==1 {sub(/^samtools /, "samtools: "); print}' >> versions_variant_call.yml
    python3 --version 2>&1 | awk 'NR==1 {sub(/^Python /, "python: "); print}' >> versions_variant_call.yml
    """
}
