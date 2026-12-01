nextflow.enable.types = true

process LIFTOVER_VCF {
    tag "${vcf_file.baseName}"
    label 'tool_ngs'
    label 'medium_mem'

    input:
    vcf_file: Path
    chain: Path
    ref_fa: Path
    query_fa: Path
    ref_fai: Path
    query_fai: Path

    stage:
    stageAs vcf_file, 'input.vcf'
    stageAs chain, 'input.chain'
    stageAs ref_fa, 'liftover_ref.fa'
    stageAs query_fa, 'liftover_query.fa'
    stageAs ref_fai, 'liftover_ref.fa.fai'
    stageAs query_fai, 'liftover_query.fa.fai'

    output:
    success: Path = file('out/input.vcf.gz')
    rejected: Path = file('out/rejected.input.vcf.gz')
    versions: Path = file("versions.yml")

    script:
    def args = task.ext.args ?: ''
    """
    mkdir -p out

    prefix=\$(basename "${vcf_file}")
    prefix=\${prefix%.vcf.gz}
    prefix=\${prefix%.vcf}
    prefix=\${prefix%.bcf}
    out_vcf="out/\${prefix}.vcf.gz"
    rejected_vcf="out/rejected.\${prefix}.vcf.gz"

    transanno liftvcf \
      --original-assembly liftover_ref.fa \
      --new-assembly liftover_query.fa \
      --chain "${chain}" \
      --vcf "${vcf_file}" \
      --output "\${out_vcf}" \
      --fail "\${rejected_vcf}" \
      ${args}

    {
      echo '"${task.process}":'
      echo "    transanno: \$(transanno --version | awk '{ print \$2 }')"
    } > versions.yml
    """

    stub:
    """
    mkdir -p out
    prefix=\$(basename "${vcf_file}")
    prefix=\${prefix%.vcf.gz}
    prefix=\${prefix%.vcf}
    prefix=\${prefix%.bcf}
    touch "out/\${prefix}.vcf.gz"
    touch "out/rejected.\${prefix}.vcf.gz"
    {
      echo '"${task.process}":'
      echo "    transanno: 1.2.0"
      echo "    tabix: 1.17"
    } > versions.yml
    """
}

process FINALIZE_VCF {
    label 'tool_ngs'
    label 'small_mem'

    input:
    success: Path
    rejected: Path
    original: Path
    source_fai: Path
    target_fai: Path

    stage:
    stageAs original, 'original.vcf'
    stageAs source_fai, 'source.fai'
    stageAs target_fai, 'target.fai'

    output:
    files = files('out/*')
    versions: Path = file('versions.yml')

    script:
    """
    finalize_liftover_vcf.sh '${success}' '${rejected}' '${original}' '${source_fai}' '${target_fai}'
    echo '"${task.process}":' > versions.yml
    bcftools --version | awk 'NR==1 {print "    bcftools: " \$2}' >> versions.yml
    """

    stub:
    """
    mkdir -p out
    for pair in 'input.vcf.gz target.fai' 'rejected.input.vcf.gz source.fai'; do
      read -r name fai <<< "\$pair"
      ext=\$(awk '\$2 > 536870912 {long_seq=1} END {print long_seq ? "csi" : "tbi"}' "\$fai")
      touch "out/\$name" "out/\$name.\$ext"
    done
    echo '"${task.process}": {}' > versions.yml
    """
}
