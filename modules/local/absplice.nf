// AbSplice-DNA v4 (broad tier): exact-allele SNV lookup in the precomputed GRCh38 high-scores (cutoff 0.01).

process ABSPLICE_ANNOTATE {
    tag "${meta.partition_id}"
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.partition_id}.annAbSplice.vcf.gz"), path("${meta.partition_id}.annAbSplice.vcf.gz.tbi"), emit: vcf

    script:
    """
    # code ${params.code_md5.absplice}
    # resources ${params.resource_id.absplice}
    ${params.absplice_python} ${params.absplice_script} \\
        ${vcf} ${meta.partition_id}.annAbSplice.vcf \\
        --scores-dir ${params.absplice_scores_dir}
    ${params.bgzip} -f ${meta.partition_id}.annAbSplice.vcf
    ${params.tabix} -f ${meta.partition_id}.annAbSplice.vcf.gz
    """

    stub:
    """
    cp ${vcf} ${meta.partition_id}.annAbSplice.vcf.gz
    cp ${tbi} ${meta.partition_id}.annAbSplice.vcf.gz.tbi
    """
}
