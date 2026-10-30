from pathlib import Path
import pandas as pd
import streamlit as st

st.set_page_config(page_title="PUF Evidence Explorer", page_icon="🧬", layout="wide")

APP_DIR = Path(__file__).resolve().parent
ROOT = APP_DIR.parent
PROD = ROOT / "results" / "production"

FILES = {
    "refined": PROD / "refined_evidence.tsv",
    "integrated": PROD / "integrated_evidence.tsv",
    "homology": PROD / "homology_summary.tsv",
    "domains": PROD / "domain_summary.tsv",
    "purity": PROD / "plm_functional_purity.tsv",
    "high_conf": PROD / "high_confidence_plm_candidates.tsv",
    "shortlist": PROD / "candidate_shortlist.tsv",
    "plm_summary": ROOT / "results" / "campi_plm_summary.tsv",
    "neighbors": ROOT / "results" / "campi_plm_neighbors_annotated.tsv",
}

@st.cache_data(show_spinner=False)
def load_tsv(path):
    return pd.read_csv(path, sep="\t", low_memory=False) if path.exists() else None

def first_col(df, names):
    if df is None:
        return None
    low = {c.lower(): c for c in df.columns}
    for n in names:
        if n in df.columns:
            return n
        if n.lower() in low:
            return low[n.lower()]
    return None

def contains_col(df, terms):
    if df is None:
        return None
    for c in df.columns:
        lc = c.lower()
        if all(t.lower() in lc for t in terms):
            return c
    return None

def pid_col(df):
    return first_col(df, ["protein_id","query_id","qseqid","protein","id"])

tables = {k: load_tsv(v) for k,v in FILES.items()}
evidence = tables["refined"] if tables["refined"] is not None else tables["integrated"]
if evidence is None:
    evidence = tables["shortlist"]

if evidence is None:
    st.error("No evidence table found. Put this dashboard inside your puf_pipeline project.")
    st.stop()

pid = pid_col(evidence)
if pid is None:
    st.error("Could not detect a protein ID column.")
    st.stop()

# Merge optional tables by protein ID
for key in ["homology","domains","purity","plm_summary"]:
    df = tables[key]
    if df is None:
        continue
    rid = pid_col(df)
    if rid is None:
        continue
    tmp = df.copy()
    if rid != pid:
        tmp = tmp.rename(columns={rid: pid})
    add = [pid] + [c for c in tmp.columns if c != pid and c not in evidence.columns]
    if len(add) > 1:
        evidence = evidence.merge(tmp[add], on=pid, how="left")

group = first_col(evidence, ["comparison_group","final_comparison_group","final_group","evidence_group","group"]) or contains_col(evidence, ["group"])
diamond = first_col(evidence, ["diamond_evidence_class","homology_evidence_class","homology_class","diamond_class"]) or contains_col(evidence, ["homology","class"]) or contains_col(evidence, ["diamond","class"])
domain = first_col(evidence, ["domain_evidence_class","interpro_evidence_class","domain_class","interpro_class"]) or contains_col(evidence, ["domain","class"])
plm = first_col(evidence, ["plm_evidence_class","plm_class","plm_status"]) or contains_col(evidence, ["plm","class"])
purity = first_col(evidence, ["functional_purity","plm_functional_purity","purity","top10_purity"]) or contains_col(evidence, ["purity"])
similarity = first_col(evidence, ["top1_similarity","best_similarity","cosine_similarity","plm_similarity","similarity"]) or contains_col(evidence, ["similarity"])
function = first_col(evidence, ["dominant_function","dominant_normalized_function","top1_protein_name","top1_function","predicted_function"]) or contains_col(evidence, ["dominant","function"])
best_subject = first_col(evidence, ["best_subject_id","diamond_best_subject","best_hit","subject_id"])
best_evalue = first_col(evidence, ["best_evalue","diamond_best_evalue","evalue"])
best_identity = first_col(evidence, ["best_percent_identity","percent_identity","pident"])
best_qcov = first_col(evidence, ["best_query_coverage","query_coverage","qcov"])

evidence[pid] = evidence[pid].astype(str)

st.sidebar.title("PUF Evidence Explorer")
page = st.sidebar.radio("View", [
    "Overview",
    "Evidence Explorer",
    "High-confidence PLM",
    "Protein Detail",
    "Method Comparison",
    "Data Status",
])
st.sidebar.caption("Read-only viewer for existing TSV outputs.")

if page == "Overview":
    st.title("PUF Evidence Explorer")
    st.caption("Sequence homology, domain, and PLM evidence in one place.")

    total = evidence[pid].nunique()
    c = st.columns(5)
    c[0].metric("Proteins", f"{total:,}")
    wanted = ["CONVERGENT","DOMAIN_COMPLEMENT","PLM_COMPLEMENT","UNRESOLVED"]
    if group:
        vc = evidence[group].fillna("NA").value_counts()
        for box, name in zip(c[1:], wanted):
            n = int(vc.get(name, 0))
            box.metric(name.replace("_"," ").title(), f"{n:,}", f"{100*n/total:.1f}%")
        counts = vc.rename_axis("Evidence group").reset_index(name="Proteins")
        st.markdown("### Evidence groups")
        st.bar_chart(counts.set_index("Evidence group"))
        st.dataframe(counts, hide_index=True, use_container_width=True)

    a,b = st.columns(2)
    with a:
        st.markdown("### DIAMOND")
        if diamond:
            x = evidence[diamond].fillna("NA").value_counts().rename_axis("Class").reset_index(name="Proteins")
            st.bar_chart(x.set_index("Class"))
            st.dataframe(x, hide_index=True, use_container_width=True)
    with b:
        st.markdown("### PLM")
        if plm:
            x = evidence[plm].fillna("NA").value_counts().rename_axis("Class").reset_index(name="Proteins")
            st.bar_chart(x.set_index("Class"))
            st.dataframe(x, hide_index=True, use_container_width=True)

    st.markdown("### InterPro / domain evidence")
    if domain:
        x = evidence[domain].fillna("NA").value_counts().rename_axis("Class").reset_index(name="Proteins")
        st.bar_chart(x.set_index("Class"))
        st.dataframe(x, hide_index=True, use_container_width=True)

elif page == "Evidence Explorer":
    st.title("Evidence Explorer")
    work = evidence.copy()

    c1,c2,c3,c4 = st.columns(4)
    with c1:
        text_q = st.text_input("Protein ID contains")
    with c2:
        gs = st.multiselect("Evidence group", sorted(work[group].dropna().astype(str).unique())) if group else []
    with c3:
        ds = st.multiselect("DIAMOND class", sorted(work[diamond].dropna().astype(str).unique())) if diamond else []
    with c4:
        doms = st.multiselect("Domain class", sorted(work[domain].dropna().astype(str).unique())) if domain else []

    c5,c6,c7 = st.columns(3)
    with c5:
        ps = st.multiselect("PLM class", sorted(work[plm].dropna().astype(str).unique())) if plm else []
    with c6:
        min_p = st.slider("Minimum PLM purity", 0.0, 1.0, 0.0, 0.05) if purity else 0.0
    with c7:
        no_hit = st.checkbox("No DIAMOND hit only")

    if text_q:
        work = work[work[pid].str.contains(text_q, case=False, na=False)]
    if gs and group: work = work[work[group].astype(str).isin(gs)]
    if ds and diamond: work = work[work[diamond].astype(str).isin(ds)]
    if doms and domain: work = work[work[domain].astype(str).isin(doms)]
    if ps and plm: work = work[work[plm].astype(str).isin(ps)]
    if purity:
        work = work[pd.to_numeric(work[purity], errors="coerce").fillna(-1) >= min_p]
    if no_hit and diamond:
        work = work[work[diamond].astype(str).str.lower().eq("no_hit")]

    preferred = [x for x in [pid,group,diamond,domain,plm,similarity,purity,function,best_subject,best_evalue,best_identity,best_qcov] if x]
    rest = [c for c in work.columns if c not in preferred]
    st.caption(f"{len(work):,} matching rows")
    st.dataframe(work[preferred+rest], use_container_width=True, hide_index=True)
    st.download_button(
        "Download filtered TSV",
        work.to_csv(sep="\t", index=False).encode(),
        "puf_filtered_evidence.tsv",
        "text/tab-separated-values"
    )

elif page == "High-confidence PLM":
    st.title("High-confidence PLM-complement candidates")
    hc = tables["high_conf"]
    if hc is None and group and purity:
        hc = evidence[(evidence[group].astype(str)=="PLM_COMPLEMENT") &
                      (pd.to_numeric(evidence[purity], errors="coerce")>=0.80)].copy()
    if hc is None or hc.empty:
        st.warning("No high-confidence candidate table found.")
    else:
        st.metric("Candidates", f"{len(hc):,}")
        st.dataframe(hc, use_container_width=True, hide_index=True)
        st.caption("These are prioritized hypotheses, not experimentally validated annotations.")

elif page == "Protein Detail":
    st.title("Protein Detail")
    ids = sorted(evidence[pid].dropna().astype(str).unique())
    idx = ids.index("22_00559") if "22_00559" in ids else 0
    selected = st.selectbox("Protein", ids, index=idx)
    row = evidence[evidence[pid]==selected].iloc[0]

    c1,c2,c3,c4 = st.columns(4)
    c1.metric("Evidence group", str(row.get(group,"n/a")) if group else "n/a")
    c2.metric("DIAMOND", str(row.get(diamond,"n/a")) if diamond else "n/a")
    c3.metric("InterPro/domain", str(row.get(domain,"n/a")) if domain else "n/a")
    c4.metric("PLM", str(row.get(plm,"n/a")) if plm else "n/a")

    a,b = st.columns(2)
    with a:
        st.markdown("### Sequence / domain evidence")
        for label,col in [
            ("Best DIAMOND subject",best_subject),
            ("Best E-value",best_evalue),
            ("% identity",best_identity),
            ("Query coverage",best_qcov),
        ]:
            if col: st.write(f"**{label}:** {row.get(col,'')}")
    with b:
        st.markdown("### PLM evidence")
        if function: st.write(f"**Dominant/top function:** {row.get(function,'')}")
        if similarity: st.write(f"**Similarity:** {row.get(similarity,'')}")
        if purity: st.write(f"**Functional purity:** {row.get(purity,'')}")

    neigh = tables["neighbors"]
    if neigh is not None:
        npid = pid_col(neigh)
        if npid:
            sub = neigh[neigh[npid].astype(str)==selected]
            if not sub.empty:
                st.markdown("### Top PLM neighbors")
                st.dataframe(sub.head(20), use_container_width=True, hide_index=True)

    st.markdown("### Complete record")
    st.dataframe(pd.DataFrame({"field":row.index,"value":[str(v) for v in row.values]}),
                 hide_index=True, use_container_width=True)

elif page == "Method Comparison":
    st.title("Method Comparison")
    if diamond and plm:
        st.markdown("### DIAMOND × PLM")
        ct = pd.crosstab(evidence[diamond].fillna("NA"), evidence[plm].fillna("NA"))
        st.dataframe(ct, use_container_width=True)
        st.bar_chart(ct)
    if group and diamond:
        st.markdown("### Evidence group × DIAMOND")
        st.dataframe(pd.crosstab(evidence[group].fillna("NA"), evidence[diamond].fillna("NA")),
                     use_container_width=True)
    if group and domain:
        st.markdown("### Evidence group × Domain")
        st.dataframe(pd.crosstab(evidence[group].fillna("NA"), evidence[domain].fillna("NA")),
                     use_container_width=True)

elif page == "Data Status":
    st.title("Data / Pipeline Status")
    rows = [{"dataset":k,"exists":p.exists(),"path":str(p.relative_to(ROOT))} for k,p in FILES.items()]
    st.dataframe(pd.DataFrame(rows), hide_index=True, use_container_width=True)
    st.markdown("### Detected columns")
    st.dataframe(pd.DataFrame([
        ("Protein ID",pid),("Evidence group",group),("DIAMOND class",diamond),
        ("Domain class",domain),("PLM class",plm),("PLM purity",purity),
        ("PLM similarity",similarity),("Function",function)
    ], columns=["Role","Column"]), hide_index=True, use_container_width=True)
    st.info("This dashboard does not rerun or modify the pipeline.")
