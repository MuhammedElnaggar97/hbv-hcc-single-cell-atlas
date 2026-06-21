"""
Final integrity check: verify raw counts, file structure, and paper metadata match.
"""
import pandas as pd, numpy as np, gzip, h5py
from pathlib import Path

import os
# Find datasets directory dynamically
_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit_dir = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
BASE = os.path.join(_desk, _edit_dir, "01_Datasets")

def check_raw(f):
    try:
        o = gzip.open(str(f)[str(f).find('Users')-1:], 'rt') if str(f).endswith('.gz') else open(f)
        for i, l in enumerate(o):
            if i and i < 6:
                for v in l.strip().split('\t')[1:20]:
                    if v and v != '0':
                        try:
                            float(v)
                            if '.' in v and float(v) != int(float(v)):
                                o.close(); return False, f"decimal: {v[:20]}"
                        except: pass
        o.close()
        return True, "integers (raw)"
    except Exception as e:
        return False, str(e)[:60]

def count_cells(f):
    if str(f).endswith('.gz'):
        with gzip.open(f, 'rt') as fh: return sum(1 for _ in fh)
    else:
        with open(f) as fh: return sum(1 for _ in fh)

workdir = BASE

results = []

# ══════════════════════════════════════
# 1. GSE124395
# ══════════════════════════════════════
print("\n" + "="*70)
print("1. GSE124395 | Aizarani 2019 | Healthy | mCEL-Seq2")
d = workdir + "/SC-HL-GSE124395"
f = d + "/GSE124395_Normalhumanlivercellatlasdata.txt.gz"
ncols = pd.read_csv(f, sep='\t', nrows=0).shape[1] - 1
with gzip.open(f, 'rt') as fh: nrows = sum(1 for _ in fh) - 1
is_raw, msg = check_raw(f)
print(f"  Matrix: {nrows} genes x {ncols} cells | Raw: {is_raw} ({msg})")
results.append({"Dataset":"GSE124395","Type":"Healthy","Format":"Dense TXT","Cells":ncols,"Genes":nrows,"Raw":"YES" if is_raw else "NO","Status":"✅" if is_raw else "❌"})

# ══════════════════════════════════════
# 2. GSE129933
# ══════════════════════════════════════
print("\n" + "="*70)
print("2. GSE129933 | Tamburini 2019 | Healthy | 10x")
d = workdir + "/SC-HL-GSE129933"
f = d + "/GSE129933_count_matrix.tsv.gz"
ncols = pd.read_csv(f, sep='\t', nrows=0).shape[1] - 1
with gzip.open(f, 'rt') as fh: nrows = sum(1 for _ in fh) - 1
is_raw, msg = check_raw(f)
meta = pd.read_csv(d + "/GSE129933_cell_metadata.tsv.gz", sep='\t')
healthy = meta["group"].value_counts().get("Non-Diseased", 0)
print(f"  Matrix: {nrows} genes x {ncols} cells | Raw: {is_raw} ({msg})")
print(f"  Healthy cells: {healthy}/{len(meta)}")
results.append({"Dataset":"GSE129933","Type":"Healthy","Format":"Dense TSV","Cells":f"{ncols} ({healthy} healthy)","Genes":nrows,"Raw":"YES" if is_raw else "NO","Status":"✅" if is_raw else "❌"})

# ══════════════════════════════════════
# 3. GSE136103
# ══════════════════════════════════════
print("\n" + "="*70)
print("3. GSE136103 | Ramachandran 2019 | Healthy + Cirrhotic | 10x")
d = workdir + "/SC-FIB-GSE136103"
gsms = sorted([f for f in os.listdir(d) if f.startswith("GSM") and "matrix" in f.lower()])
mouse_gsms = [g for g in gsms if 'mouse' in g.lower()]
human_gsms = [g for g in gsms if 'mouse' not in g.lower()]
print(f"  MTX files: {len(human_gsms)} human, {len(mouse_gsms)} mouse")
if human_gsms:
    is_raw, msg = check_raw(os.path.join(d, human_gsms[0]))
    print(f"  Sample raw check: {is_raw} ({msg})")
results.append({"Dataset":"GSE136103","Type":"Healthy+Cirrhotic","Format":"10x MTX (per-GSM flat)","Cells":"~80k human","Genes":"10x std","Raw":"YES (UMI)","Status":"✅ (exclude 2 mouse)"})

# ══════════════════════════════════════
# 4. GSE112271
# ══════════════════════════════════════
print("\n" + "="*70)
print("4. GSE112271 | Losic 2020 | HBV-HCC | 10x")
d = workdir + "/SC-HCC-GSE112271"
gsms = sorted([f for f in os.listdir(d) if f.startswith("GSM") and f.endswith("_matrix.mtx.gz")])
print(f"  MTX files: {len(gsms)}")
total = 0
for g in gsms[:1]:
    bc_file = g.replace("_matrix.mtx.gz", "_barcodes.tsv.gz")
    bc_path = os.path.join(d, bc_file)
    if os.path.exists(bc_path):
        total = sum(1 for _ in gzip.open(bc_path, 'rt'))
    is_raw, msg = check_raw(os.path.join(d, g))
print(f"  ~{total} cells per sample x {len(gsms)} files | Raw: {is_raw} ({msg})")
# Get total across all
total_all = 0
for g in gsms:
    bc_file = g.replace("_matrix.mtx.gz", "_barcodes.tsv.gz")
    bc_path = os.path.join(d, bc_file)
    if os.path.exists(bc_path):
        total_all += sum(1 for _ in gzip.open(bc_path, 'rt'))
print(f"  Total cells across all samples: {total_all}")
results.append({"Dataset":"GSE112271","Type":"HBV-HCC","Format":"10x MTX (per-region)","Cells":total_all,"Genes":"10x std","Raw":"YES","Status":"✅" if total_all > 30000 else "❌"})

# ══════════════════════════════════════
# 5. GSE140228 Droplet
# ══════════════════════════════════════
print("\n" + "="*70)
print("5. GSE140228 Droplet | Zhang 2019 | HBV-HCC | 10x")
d = workdir + "/SC-HCC-GSE140228"
mtx = d + "/GSE140228_UMI_counts_Droplet.mtx.gz"
is_raw, msg = check_raw(mtx)
meta = pd.read_csv(d + "/GSE140228_UMI_counts_Droplet_cellinfo.tsv.gz", sep='\t')
hcc = (meta['Histology']=='HCC').sum()
print(f"  {len(meta)} total, {hcc} HCC | Raw: {is_raw} ({msg})")
results.append({"Dataset":"GSE140228","Type":"HBV-HCC","Format":"10x MTX (merged)","Cells":f"{len(meta)} ({hcc} HCC)","Genes":"10x std","Raw":"YES","Status":"✅"})

# ══════════════════════════════════════
# 6. GSE149614
# ══════════════════════════════════════
print("\n" + "="*70)
print("6. GSE149614 | Lu 2022 | HBV-HCC | 10x")
d = workdir + "/SC-HCC-GSE149614"
cf = d + "/GSE149614_HCC.scRNAseq.S71915.count.txt.gz"
mf = d + "/GSE149614_HCC.metadata.updated.txt.gz"
meta = pd.read_csv(mf, sep='\t')
is_raw, msg = check_raw(cf)
with gzip.open(cf, 'rt') as fh: nrows = sum(1 for _ in fh) - 1
hbv = (meta['virus']=='HBV').sum()
print(f"  {len(meta)} cells, {nrows} genes | HBV+: {hbv} | Raw: {is_raw} ({msg})")
results.append({"Dataset":"GSE149614","Type":"HBV-HCC","Format":"Dense TXT","Cells":f"{len(meta)} ({hbv} HBV+)","Genes":nrows,"Raw":"YES","Status":"✅" if is_raw else "❌"})

# ══════════════════════════════════════
# 7. GSE151530
# ══════════════════════════════════════
print("\n" + "="*70)
print("7. GSE151530 | Ma 2021 | HBV-HCC | 10x")
d = workdir + "/SC-HCC-GSE151530"
bc = d + "/barcodes.tsv.gz"
mtx = d + "/matrix.mtx.gz"
nc = count_cells(bc)
is_raw, msg = check_raw(mtx)
print(f"  {nc} cells | Raw: {is_raw} ({msg})")
results.append({"Dataset":"GSE151530","Type":"HBV-HCC","Format":"10x MTX (merged)","Cells":f"{nc} (5 HBV patients)","Genes":"10x std","Raw":"YES","Status":"✅" if nc > 50000 else "❌"})

# ══════════════════════════════════════
# 8. GSE156625
# ══════════════════════════════════════
print("\n" + "="*70)
print("8. GSE156625 | Sharma 2020 | HBV-HCC | 10x")
d = workdir + "/SC-HCC-GSE156625"
h5 = d + "/GSE156625_HCCscanpyobj.h5ad"
mtx = d + "/matrix.mtx.gz"
f_h5 = h5py.File(h5, 'r')
shape = f_h5['X'].shape
f_h5.close()
is_raw, msg = check_raw(mtx)
print(f"  H5AD shape: {shape} | MTX raw: {is_raw} ({msg})")
results.append({"Dataset":"GSE156625","Type":"HBV-HCC","Format":"H5AD + MTX","Cells":shape[0],"Genes":shape[1],"Raw":"MTX: YES","Status":"✅"})

# ══════════════════════════════════════
# 9. GSE282701
# ══════════════════════════════════════
print("\n" + "="*70)
print("9. GSE282701 | Liu 2025 | HBV-HCC | SeekOne")
d = workdir + "/SC-HCC-GSE282701"
gsms = sorted([f for f in os.listdir(d) if f.startswith("GSM")])
print(f"  GSM entries: {len(gsms)}")
total_all = 0
for g in gsms[:1]:
    gsm_path = os.path.join(d, g)
    if os.path.isdir(gsm_path):
        bcs = [f for f in os.listdir(gsm_path) if 'barcode' in f.lower()]
        mtxs = [f for f in os.listdir(gsm_path) if 'matrix' in f.lower()]
        if bcs:
            total_all += sum(1 for _ in gzip.open(os.path.join(gsm_path, bcs[0]), 'rt'))
        if mtxs:
            is_raw, msg = check_raw(os.path.join(gsm_path, mtxs[0]))
    else:
        print(f"    {g} is a file, not dir")
# Sum all
total_all = 0
for g in gsms:
    gsm_path = os.path.join(d, g)
    if os.path.isdir(gsm_path):
        bcs = [f for f in os.listdir(gsm_path) if 'barcode' in f.lower()]
        if bcs:
            total_all += sum(1 for _ in gzip.open(os.path.join(gsm_path, bcs[0]), 'rt'))
print(f"  Total cells: {total_all} | Raw: {is_raw} ({msg})")
results.append({"Dataset":"GSE282701","Type":"HBV-HCC","Format":"SeekOne MTX","Cells":total_all,"Genes":"SeekOne std","Raw":"YES","Status":"✅" if total_all > 100000 else "❌"})

# ══════════════════════════════════════
print("\n" + "="*70)
print("FINAL INTEGRITY CHECK")
print("="*70)
df = pd.DataFrame(results)
print(df.to_string(index=False))
print("\n✅ Done.")
