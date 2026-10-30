nextflow.enable.dsl=2


params.fasta_all = 'results/campi_detected_unambiguous.fasta'

params.diamond_results = 'results/campi_diamond_hits.tsv'

params.interpro_results = 'results/campi_interproscan.tsv'

params.plm_summary = 'results/campi_plm_summary.tsv'


process HOMOLOGY_SUMMARY {

    cpus 1
    memory '1 GB'
    time '10m'

    publishDir 'results/production',
        mode: 'copy',
        overwrite: true

    input:
    path fasta
    path diamond_results

    output:
    path 'homology_summary.tsv'

    script:
    """
    module load anaconda3/2023.09

    echo "======================================"
    echo "PUF Pipeline - Homology Summary"
    echo "Node: \$(hostname)"
    echo "Input FASTA: ${fasta}"
    echo "DIAMOND results: ${diamond_results}"
    echo "======================================"

    ~/.conda/envs/puf_pipeline/bin/python \
        ${projectDir}/src/run_homology.py \
        --fasta ${fasta} \
        --diamond ${diamond_results} \
        --output homology_summary.tsv

    echo "======================================"
    echo "Homology summary complete"
    echo "======================================"
    """
}


process DOMAIN_SUMMARY {

    cpus 1
    memory '1 GB'
    time '10m'

    publishDir 'results/production',
        mode: 'copy',
        overwrite: true

    input:
    path fasta
    path interpro_results
    path domains_source

    output:
    path 'domain_summary.tsv'

    script:
    """
    module load anaconda3/2023.09

    echo "======================================"
    echo "PUF Pipeline - Refined Domain Summary"
    echo "Node: \$(hostname)"
    echo "Input FASTA: ${fasta}"
    echo "InterProScan results: ${interpro_results}"
    echo "======================================"

    ~/.conda/envs/puf_pipeline/bin/python \
        ${projectDir}/src/run_domains.py \
        --fasta ${fasta} \
        --interpro ${interpro_results} \
        --output domain_summary.tsv

    echo "======================================"
    echo "Domain summary complete"
    echo "======================================"
    """
}


process INTEGRATE_EVIDENCE {

    cpus 1
    memory '4 GB'
    time '20m'

    publishDir 'results/production',
        mode: 'copy',
        overwrite: true

    input:
    path homology_summary
    path domain_summary
    path plm_summary

    output:
    path 'integrated_evidence.tsv'

    script:
    """
    module load anaconda3/2023.09

    echo "======================================"
    echo "PUF Pipeline - Evidence Integration"
    echo "Node: \$(hostname)"
    echo "======================================"

    ~/.conda/envs/puf_pipeline/bin/python \
        ${projectDir}/src/integrate_evidence.py \
        --homology ${homology_summary} \
        --domains ${domain_summary} \
        --plm ${plm_summary} \
        --output integrated_evidence.tsv

    echo "======================================"
    echo "Evidence integration complete"
    echo "======================================"
    """
}


process REFINE_EVIDENCE {

    cpus 1
    memory '2 GB'
    time '10m'

    publishDir 'results/production',
        mode: 'copy',
        overwrite: true

    input:
    path integrated_evidence
    path refine_script

    output:
    path 'refined_evidence.tsv'

    script:
    """
    module load anaconda3/2023.09

    echo "======================================"
    echo "PUF Pipeline - Evidence Refinement"
    echo "Node: \$(hostname)"
    echo "======================================"

    ~/.conda/envs/puf_pipeline/bin/python \
        ${refine_script} \
        --input ${integrated_evidence} \
        --output refined_evidence.tsv

    echo "======================================"
    echo "Evidence refinement complete"
    echo "======================================"
    """
}


workflow {

    fasta_homology_ch = Channel.fromPath(
        params.fasta_all,
        checkIfExists: true
    )

    fasta_domains_ch = Channel.fromPath(
        params.fasta_all,
        checkIfExists: true
    )

    diamond_results_ch = Channel.fromPath(
        params.diamond_results,
        checkIfExists: true
    )

    interpro_results_ch = Channel.fromPath(
        params.interpro_results,
        checkIfExists: true
    )

    plm_summary_ch = Channel.fromPath(
        params.plm_summary,
        checkIfExists: true
    )

    domains_source_ch = Channel.fromPath(
        "${projectDir}/src/domains.py",
        checkIfExists: true
    )

    refine_script_ch = Channel.fromPath(
        "${projectDir}/src/refine_evidence.py",
        checkIfExists: true
    )


    homology_summary_ch = HOMOLOGY_SUMMARY(
        fasta_homology_ch,
        diamond_results_ch
    )


    domain_summary_ch = DOMAIN_SUMMARY(
        fasta_domains_ch,
        interpro_results_ch,
        domains_source_ch
    )


    integrated_ch = INTEGRATE_EVIDENCE(
        homology_summary_ch,
        domain_summary_ch,
        plm_summary_ch
    )


    refined_ch = REFINE_EVIDENCE(
        integrated_ch,
        refine_script_ch
    )
}
