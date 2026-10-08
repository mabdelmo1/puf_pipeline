nextflow.enable.dsl=2


params.fasta = 'input/multi_protein_test.fasta'

params.database = '/lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/uniprot_sprot'


process DIAMOND_SEARCH {

    cpus 4
    memory '8 GB'
    time '30m'

    input:
    path fasta

    output:
    path 'diamond_results.tsv'

    script:
    """
    module load anaconda3/2023.09
    eval "\$(conda shell.bash hook)"
    conda activate puf_pipeline

    export OMP_NUM_THREADS=${task.cpus}

    echo "======================================"
    echo "PUF Pipeline - DIAMOND Search"
    echo "Node: \$(hostname)"
    echo "DIAMOND version:"
    diamond version
    echo "Threads: ${task.cpus}"
    echo "Input: ${fasta}"
    echo "======================================"

    diamond blastp \
        --query ${fasta} \
        --db ${params.database} \
        --out diamond_results.tsv \
        --outfmt 6 qseqid sseqid pident qcovhsp evalue bitscore stitle \
        --max-target-seqs 10 \
        --very-sensitive \
        --threads ${task.cpus}

    echo "======================================"
    echo "DIAMOND search complete"
    echo "======================================"
    """
}

process INTERPROSCAN {

    cpus 8
    memory '20 GB'
    time '2h'

    input:
    path fasta

    output:
    path 'interproscan_results.tsv'

    script:
    """
    module load openjdk/17.0.0_35

    export OMP_NUM_THREADS=${task.cpus}

    INTERPROSCAN=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/software/interproscan-5.78-109.0/interproscan.sh

    mkdir -p interpro_temp

    echo "======================================"
    echo "PUF Pipeline - InterProScan"
    echo "Node: \$(hostname)"
    echo "InterProScan version: 5.78-109.0"
    echo "Threads: ${task.cpus}"
    echo "Input: ${fasta}"
    echo "======================================"

    \$INTERPROSCAN \
        -i ${fasta} \
        -f TSV \
        -o interproscan_results.tsv \
        -goterms \
        -pa \
        -cpu ${task.cpus} \
        -T interpro_temp

    echo "======================================"
    echo "InterProScan complete"
    echo "======================================"
    """
}

process HOMOLOGY_SUMMARY {

    cpus 1
    memory '1 GB'
    time '10m'

    publishDir 'results',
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

    publishDir 'results',
        mode: 'copy',
        overwrite: true

    input:
    path fasta
    path interpro_results

    output:
    path 'domain_summary.tsv'

    script:
    """
    module load anaconda3/2023.09

    echo "======================================"
    echo "PUF Pipeline - Domain Summary"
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



workflow {

    fasta_ch = Channel.fromPath(
        params.fasta,
        checkIfExists: true
    )

    fasta_for_diamond = fasta_ch.map { it }

    fasta_for_summary = Channel.fromPath(
        params.fasta,
        checkIfExists: true
    )

    fasta_for_interpro = Channel.fromPath(
        params.fasta,
        checkIfExists: true
    )

    fasta_for_domain_summary = Channel.fromPath(
        params.fasta,
        checkIfExists: true
    )

    diamond_results_ch = DIAMOND_SEARCH(
        fasta_for_diamond
    )

    HOMOLOGY_SUMMARY(
        fasta_for_summary,
        diamond_results_ch
    )

    interpro_results_ch = INTERPROSCAN(
        fasta_for_interpro
    )

    DOMAIN_SUMMARY(
        fasta_for_domain_summary,
        interpro_results_ch
    )
}
