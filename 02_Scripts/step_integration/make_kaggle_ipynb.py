"""
Convert the kaggle_scvi_train_and_qc.py file into a proper .ipynb notebook,
split by the `# %% [STEP N]` markers into individual cells. Saves the .ipynb
next to the .py file in 05_Outputs/kaggle_upload/.
"""
import json
import re
from pathlib import Path

SRC = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file /05_Outputs/kaggle_upload/kaggle_scvi_train_and_qc.py")
DST = SRC.with_suffix(".ipynb")

txt = SRC.read_text()

# Split into cells on lines starting with "# %% ["
cell_re = re.compile(r"^# %% \[", re.MULTILINE)
parts = cell_re.split(txt)
# parts[0] is the header before first cell, parts[1:] start without the "# %% [" prefix
header = parts[0].rstrip()
body_chunks = [("# %% [" + p) for p in parts[1:]]

cells = []
# header → markdown cell (if substantive)
if header.strip():
    cells.append({
        "cell_type": "markdown",
        "metadata": {},
        "source": [
            "# scVI Integration + Comprehensive QC — Kaggle Notebook\n",
            "Master's Thesis: HBV-HCC scRNA-seq Atlas | 8 datasets, 239,810 cells, 3,000 HVGs | T4 GPU\n",
            "\n",
            "Run all cells top to bottom. The training cell (Step 6) takes 2-4 hours on T4.\n"
        ]
    })

for chunk in body_chunks:
    # Extract the cell title from the first line
    first_line = chunk.split("\n", 1)[0]
    title_match = re.match(r"# %% \[STEP (\d+)\]\s*(.*)", first_line)
    if title_match:
        step_num = title_match.group(1)
        step_title = title_match.group(2).strip()
        # Insert a markdown cell with the step title
        cells.append({
            "cell_type": "markdown",
            "metadata": {},
            "source": [f"## Step {step_num}: {step_title}\n"]
        })
    # The code cell is the rest of the chunk minus the first marker line
    code_lines = chunk.split("\n", 1)[1] if "\n" in chunk else ""
    code_lines = code_lines.rstrip() + "\n"
    cells.append({
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in code_lines.rstrip().split("\n")] if code_lines.strip() else []
    })

notebook = {
    "cells": cells,
    "metadata": {
        "kernelspec": {
            "display_name": "Python 3",
            "language": "python",
            "name": "python3"
        },
        "language_info": {
            "name": "python",
            "version": "3.10"
        },
        "accelerator": "GPU"
    },
    "nbformat": 4,
    "nbformat_minor": 5
}

DST.write_text(json.dumps(notebook, indent=1))
print(f"Wrote {DST}")
print(f"Cells: {len(cells)}")
