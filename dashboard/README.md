# PUF Evidence Explorer

Put the `dashboard/` folder directly inside:

`/nfs/home/mabdelmo/puf_pipeline/`

so you have:

```text
puf_pipeline/
├── dashboard/
│   ├── app.py
│   ├── requirements.txt
│   └── README.md
└── results/
    ├── campi_plm_summary.tsv
    ├── campi_plm_neighbors_annotated.tsv
    └── production/
        ├── refined_evidence.tsv
        ├── integrated_evidence.tsv
        ├── homology_summary.tsv
        ├── domain_summary.tsv
        ├── candidate_shortlist.tsv
        ├── plm_functional_purity.tsv
        └── high_confidence_plm_candidates.tsv
```

## Install

```bash
cd /nfs/home/mabdelmo/puf_pipeline

conda create -n puf_dashboard python=3.11 -y
conda activate puf_dashboard
python -m pip install -r dashboard/requirements.txt
```

## Run on ISAAC

```bash
cd /nfs/home/mabdelmo/puf_pipeline
conda activate puf_dashboard

streamlit run dashboard/app.py \
  --server.address 127.0.0.1 \
  --server.port 8501
```

Keep that terminal open.

## Open from your computer

In a second local terminal, create an SSH tunnel using the same ISAAC hostname you normally use:

```bash
ssh -L 8501:127.0.0.1:8501 mabdelmo@YOUR_ISAAC_HOST
```

Then open this in your local browser:

`http://localhost:8501`

## Views

- Overview
- Searchable Evidence Explorer
- High-confidence PLM candidates
- Single-protein detail
- PLM nearest-neighbor table
- Method comparison
- Data/pipeline status

The dashboard is read-only and uses your existing TSV results. It does not rerun Nextflow, DIAMOND, InterProScan, or ESM-2.
