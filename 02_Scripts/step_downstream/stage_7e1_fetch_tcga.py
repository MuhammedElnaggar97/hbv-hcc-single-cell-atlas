#!/usr/bin/env python
"""
Stage 7e (step 1) — fetch TCGA-LIHC (cBioPortal) survival + immunosuppression-gene expression,
build per-patient signature scores. Independent bulk validation of the single-cell findings.
Output: 05_Outputs/downstream/tcga/tcga_patient_table.csv  (patient, OS_months, OS_event, gene z, signatures)
"""
import json, urllib.request, numpy as np, pandas as pd
from pathlib import Path
B = "https://www.cbioportal.org/api"; S = "lihc_tcga_pan_can_atlas_2018"
PROFILE = f"{S}_rna_seq_v2_mrna"; SAMPLELIST = f"{S}_all"
OUT = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ") / "05_Outputs/downstream/tcga"
OUT.mkdir(parents=True, exist_ok=True)

ENTREZ = {"FOXP3":50943,"IL2RA":3559,"CTLA4":1493,"TIGIT":201633,"PDCD1":5133,"LAG3":3902,
          "HAVCR2":84868,"TOX":9760,"ENTPD1":953,"CD163":9332,"MRC1":4360,"MSR1":4481,
          "SPP1":6696,"TREM2":54209,"APOE":348,"C1QA":712,"MIF":4282,"LGALS9":3965,"GDF15":9518}
SIGS = {"Treg_sig":["FOXP3","IL2RA","CTLA4","TIGIT"],
        "Exhaustion_sig":["PDCD1","LAG3","HAVCR2","TOX","ENTPD1","TIGIT"],
        "TAM_M2_sig":["CD163","MRC1","MSR1","SPP1","TREM2","APOE","C1QA"]}

def get(url):
    return json.load(urllib.request.urlopen(url, timeout=90))
def post(url, body):
    req = urllib.request.Request(url, data=json.dumps(body).encode(),
        headers={"Content-Type":"application/json","Accept":"application/json"}, method="POST")
    return json.load(urllib.request.urlopen(req, timeout=120))

# 1. clinical survival (patient-level)
clin = {}
for attr in ["OS_MONTHS","OS_STATUS"]:
    for r in get(f"{B}/studies/{S}/clinical-data?clinicalDataType=PATIENT&attributeId={attr}&projection=SUMMARY"):
        clin.setdefault(r["patientId"], {})[attr] = r["value"]
print("patients with clinical:", len(clin))

# 2. expression for the signature genes
e2g = {v:k for k,v in ENTREZ.items()}
md = post(f"{B}/molecular-profiles/{PROFILE}/molecular-data/fetch?projection=SUMMARY",
          {"entrezGeneIds": list(ENTREZ.values()), "sampleListId": SAMPLELIST})
print("expression rows:", len(md))
rows = []
for r in md:
    sid = r["sampleId"]
    if not sid.endswith("-01"): continue          # primary tumor only
    rows.append({"patientId": r["patientId"], "gene": e2g[r["entrezGeneId"]], "value": r["value"]})
expr = pd.DataFrame(rows).pivot_table(index="patientId", columns="gene", values="value", aggfunc="first")
print("tumor patients with expression:", expr.shape[0])

# 3. log2 + z-score per gene, signature means
logx = np.log2(expr.clip(lower=0) + 1)
z = (logx - logx.mean()) / logx.std(ddof=0)
for sig, genes in SIGS.items():
    z[sig] = z[[g for g in genes if g in z.columns]].mean(axis=1)

# 4. merge clinical
tab = z.copy()
tab["OS_months"] = [pd.to_numeric(clin.get(p, {}).get("OS_MONTHS"), errors="coerce") for p in tab.index]
tab["OS_event"]  = [1 if str(clin.get(p, {}).get("OS_STATUS","")).startswith("1") else
                    (0 if str(clin.get(p, {}).get("OS_STATUS","")).startswith("0") else np.nan) for p in tab.index]
tab = tab.dropna(subset=["OS_months","OS_event"])
tab.index.name = "patient"
tab.to_csv(OUT / "tcga_patient_table.csv")
print(f"final: {tab.shape[0]} patients with expression + survival -> tcga_patient_table.csv")
print("events (deaths):", int(tab['OS_event'].sum()), "| median OS:", round(tab['OS_months'].median(),1), "months")
print("STAGE 7e-1 DONE")
