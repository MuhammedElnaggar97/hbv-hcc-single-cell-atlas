#!/usr/bin/env python
"""Validate every reference via CrossRef (DOI-validator workflow) and emit APA-7 reference list.
Outputs: 05_Outputs/manuscript/references_validated.csv  and  references_apa.md"""
import json, time, urllib.request, csv
from pathlib import Path
OUT = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ") / "05_Outputs/manuscript"
OUT.mkdir(parents=True, exist_ok=True)

DOIS = {
 # --- dataset source papers ---
 "10.1038/s41586-019-1373-2": "GSE124395 healthy atlas (Aizarani)",
 "10.3389/fimmu.2019.01036": "GSE129933 healthy (Tamburini)",
 "10.1038/s41586-019-1631-3": "GSE136103 fibrosis (Ramachandran)",
 "10.1038/s41467-019-14050-z": "GSE112271 HCC ITH (Losic)",
 "10.1016/j.cell.2019.10.003": "GSE140228 HCC immune (Zhang)",
 "10.1038/s41467-022-32283-3": "GSE149614 HCC atlas (Lu)",
 "10.1016/j.jhep.2021.06.028": "GSE151530 HCC therapy (Ma)",
 "10.1016/j.cell.2020.08.040": "GSE156625 onco-fetal (Sharma)",
 "10.3892/mco.2025.2871": "GSE282701 HBV+/- HCC (Liu)",
 # --- methods ---
 "10.1038/s41592-018-0229-2": "scVI (Lopez)",
 "10.1038/s41587-021-01001-7": "scArches (Lotfollahi)",
 "10.12688/f1000research.73600.2": "scDblFinder (Germain)",
 "10.1038/s41592-019-0619-0": "Harmony (Korsunsky)",
 "10.1016/j.cell.2019.05.031": "Seurat v3 (Stuart)",
 "10.1186/s13059-017-1382-0": "Scanpy (Wolf)",
 "10.1038/s41467-021-21246-9": "CellChat (Jin)",
 "10.1093/bioinformatics/btp616": "edgeR (Robinson)",
 "10.1038/s41576-023-00586-w": "best practices (Heumos)",
 "10.15252/msb.20188746": "current best practices (Luecken & Theis)",
 "10.1038/s41592-021-01336-8": "scIB benchmark (Luecken)",
 "10.1038/s41598-019-41695-z": "Leiden (Traag)",
 # --- background / clinical literature ---
 "10.3322/caac.21660": "bg GLOBOCAN 2020 (Sung)",
 "10.1038/s41572-020-00240-3": "bg HCC primer (Llovet)",
 "10.1038/nri3862": "bg T-cell exhaustion (Wherry & Kurachi)",
 "10.1038/s41571-019-0175-7": "bg Tregs in cancer (Togashi)",
 "10.1038/s41577-019-0127-6": "bg TAMs (DeNardo & Ruffell)",
 "10.1056/NEJMoa1915745": "bg IMbrave150 atezo-bev (Finn)",
 # --- PubMed-sourced, HCC/HBV-specific (validated) ---
 "10.1016/j.cell.2020.11.041": "bg single-cell early-relapse HCC (Sun 2021 Cell)",
 "10.1136/gutjnl-2019-318419": "bg SPP1/osteopontin-TAM anti-PD-L1 HCC (Gut 2019)",
 "10.1016/j.immuni.2021.06.013": "bg HBV-specific Trm exhaustion HCC (Immunity 2021)",
 "10.1002/hep.30347": "bg NK-cell exhaustion CD96 prognosis HCC (Sun 2019 Hepatology)",
}

def initials(given):
    if not given: return ""
    return " ".join(t[0].upper() + "." for t in given.replace(".", " ").replace("-", " ").split() if t)

def apa_authors(authors):
    names = []
    for a in authors:
        fam = a.get("family", "").strip(); gi = initials(a.get("given", ""))
        names.append(f"{fam}, {gi}".strip().rstrip(","))
    if not names: return "[no author]"
    if len(names) == 1: return names[0]
    if len(names) <= 20: return ", ".join(names[:-1]) + ", & " + names[-1]
    return ", ".join(names[:19]) + ", ... " + names[-1]

rows = []
for doi, tag in DOIS.items():
    try:
        req = urllib.request.Request(f"https://api.crossref.org/works/{urllib.parse.quote(doi)}",
                                     headers={"User-Agent": "DOIValidator/1.0 (mailto:muhammed.elnaggar@outlook.com)"})
        m = json.load(urllib.request.urlopen(req, timeout=30))["message"]
        au = apa_authors(m.get("author", []))
        yr = (m.get("issued", {}).get("date-parts", [[None]])[0] or [None])[0] or \
             (m.get("published", {}).get("date-parts", [[None]])[0] or [None])[0]
        title = (m.get("title") or ["[no title]"])[0].rstrip(".")
        jour = (m.get("container-title") or [""])[0]
        vol = m.get("volume", ""); iss = m.get("issue", ""); pg = m.get("page", "")
        rows.append({"tag": tag, "authors": au, "year": yr, "title": title, "journal": jour,
                     "volume": vol, "issue": iss, "pages": pg, "doi": m.get("DOI", doi), "status": "OK"})
        print(f"OK   {tag:32} {au.split(',')[0]} ({yr}) {jour} {vol}")
    except Exception as e:
        rows.append({"tag": tag, "authors": "", "year": "", "title": "", "journal": "", "volume": "",
                     "issue": "", "pages": "", "doi": doi, "status": f"FAIL {type(e).__name__}"})
        print(f"FAIL {tag:32} {doi}  ({e})")
    time.sleep(0.4)

with open(OUT / "references_validated.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

def apa_line(r):
    vi = r["volume"] + (f"({r['issue']})" if r["issue"] else "")
    pg = f", {r['pages']}" if r["pages"] else ""
    jr = f"*{r['journal']}*, {vi}" if vi else f"*{r['journal']}*"
    return f"{r['authors']} ({r['year']}). {r['title']}. {jr}{pg}. https://doi.org/{r['doi']}"

ok = [r for r in rows if r["status"] == "OK"]
ok.sort(key=lambda r: (r["authors"] or "").lower())
with open(OUT / "references_apa.md", "w") as f:
    f.write("# References (APA 7th, CrossRef-validated)\n\n")
    for r in ok:
        f.write("- " + apa_line(r) + "\n\n")
print(f"\n{len(ok)}/{len(rows)} validated -> references_apa.md + references_validated.csv")
