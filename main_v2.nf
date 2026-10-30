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
        --outfmt 6 \
            qseqid \
            sseqid \
            pident \
            length \
            qlen \
            slen \
            qstart \
            qend \
            sstart \
            send \
            evalue \
            bitscore \
            stitle \
        --max-target-seqs 20 \
        --evalue 1e-3 \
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

process ESM2_EMBED {

    tag "esm2_embeddings"

    cpus 8
    memory '30 GB'
    time '30m'

    input:
    path fasta

    output:
    path 'plm_embeddings.npz'

    script:
    """
    source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
    conda activate /lustre/isaac24/scratch/mabdelmo/miniconda3/envs/puf_plm

    export OMP_NUM_THREADS=${task.cpus}

    echo "======================================"
    echo "PUF Pipeline - ESM-2 Embeddings"
    echo "Node: \$(hostname)"
    echo "Input: ${fasta}"
    echo "Threads: ${task.cpus}"
    echo "======================================"

    python ${projectDir}/src/run_plm_embeddings.py \
        --fasta ${fasta} \
        --output plm_embeddings.npz \
        --batch-size 2

    echo "======================================"
    echo "ESM-2 embedding complete"
    echo "======================================"
    """
}

process PLM_SEARCH {

    tag "plm_search"

    cpus 4
    memory '12 GB'
    time '30m'

    input:
    path query_embeddings

    output:
    path 'plm_neighbors.tsv'

    script:
    """
    source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
    conda activate /lustre/isaac24/scratch/mabdelmo/miniconda3/envs/puf_plm

    export OMP_NUM_THREADS=${task.cpus}

    echo "======================================"
    echo "PUF Pipeline - PLM Neighbor Search"
    echo "Node: \$(hostname)"
    echo "Query embeddings: ${query_embeddings}"
    echo "Top-k: 20"
    echo "======================================"

    python ${projectDir}/src/run_plm_search.py \
        --query ${query_embeddings} \
        --reference-dir /lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/plm_reference_chunks \
        --output plm_neighbors.tsv \
        --top-k 20

    echo "======================================"
    echo "PLM neighbor search complete"
    echo "======================================"
    """
}

process PLM_ANNOTATE {

    tag "plm_annotation"

    cpus 2
    memory '8 GB'
    time '30m'

    input:
    path plm_neighbors

    output:
    path 'plm_neighbors_annotated.tsv'

    script:
    """
    source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
    conda activate /lustre/isaac24/scratch/mabdelmo/miniconda3/envs/puf_plm

    echo "======================================"
    echo "PUF Pipeline - PLM Annotation"
    echo "Node: \$(hostname)"
    echo "Input: ${plm_neighbors}"
    echo "======================================"

    python ${projectDir}/src/run_plm_annotations.py \
        --neighbors ${plm_neighbors} \
        --metadata /lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/plm_reference/mmseqs90/microbial_swissprot_90_metadata.tsv \
        --output plm_neighbors_annotated.tsv

    echo "PLM annotation complete"
    """
}


process PLM_FEATURES {

    tag "plm_features"

    cpus 2
    memory '4 GB'
    time '20m'

    input:
    path annotated_neighbors

    output:
    path 'plm_summary.tsv'

    script:
    """
    source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
    conda activate /lustre/isaac24/scratch/mabdelmo/miniconda3/envs/puf_plm

    echo "======================================"
    echo "PUF Pipeline - PLM Feature Calculation"
    echo "Node: \$(hostname)"
    echo "Input: ${annotated_neighbors}"
    echo "======================================"

    python ${projectDir}/src/run_plm_features.py \
        --input ${annotated_neighbors} \
        --output plm_summary.tsv

    echo "PLM feature calculation complete"
    """
}


process INTEGRATE_EVIDENCE {

    tag "integrated_evidence"

    cpus 1
    memory '4 GB'
    time '20m'

    publishDir 'results/nextflow',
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

    echo "Evidence integration complete"
    """
}
process REFINE_EVIDENCE {

    tag "evidence_refinement"

    cpus 1
    memory '2 GB'
    time '10m'

    publishDir 'results/nextflow',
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

    ~/.conda/envs/puf_pipeline/bin/python \
        ${refine_script} \
        --input ${integrated_evidence} \
        --output refined_evidence.tsv
    """
}

workflow {

    fasta_ch = Channel.fromPath(
        params.fasta,
        checkIfExists: true
    )

    fasta_for_diamond = Channel.fromPath(
    params.fasta_all,
    checkIfExists: true
)

fasta_for_summary = Channel.fromPath(
    params.fasta_all,
    checkIfExists: true
)

fasta_for_interpro = Channel.fromPath(
    params.fasta_all,
    checkIfExists: true
)

fasta_for_domain_summary = Channel.fromPath(
    params.fasta_all,
    checkIfExists: true
)
fasta_for_plm = Channel.fromPath(
    params.fasta_plm,
    checkIfExists: true
)

    diamond_results_ch = DIAMOND_SEARCH(
        fasta_for_diamond
    )

    homology_summary_ch = HOMOLOGY_SUMMARY(
    fasta_for_summary,
    diamond_results_ch
)

    interpro_results_ch = INTERPROSCAN(
        fasta_for_interpro
    )
    domains_source_ch = Channel.fromPath(
    "${projectDir}/src/domains.py",
    checkIfExists: true
    )
    domain_summary_ch = DOMAIN_SUMMARY(
    fasta_for_domain_summary,
    interpro_results_ch,
    domains_source_ch
)
    fasta_for_plm = Channel.fromPath(
        params.fasta,
        checkIfExists: true
    )
    plm_embeddings_ch = ESM2_EMBED(
        fasta_for_plm
    )
plm_neighbors_ch = PLM_SEARCH(
    plm_embeddings_ch
)
plm_annotated_ch = PLM_ANNOTATE(
    plm_neighbors_ch
)

plm_summary_ch = PLM_FEATURES(
    plm_annotated_ch
)
integrated_ch = INTEGRATE_EVIDENCE(
        homology_summary_ch,
        domain_summary_ch,
        plm_summary_ch
    )
refine_script_ch = Channel.fromPath(
    "${projectDir}/src/refine_evidence.py",
    checkIfExists: true
)
refined_ch = REFINE_EVIDENCE(
    integrated_ch,
    refine_script_ch
)
domains_source_ch = Channel.fromPath(
    "${projectDir}/src/domains.py",
    checkIfExists: true
)
}
