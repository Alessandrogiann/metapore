#!/usr/bin/env python3
import pandas as pd
from pathlib import Path

samplesheet = Path(snakemake.input.samplesheet)
output_path = Path(snakemake.output.combined)
hmm_path = Path(snakemake.params.hmm_path)
sample_id = snakemake.wildcards.sample_id

if not samplesheet.exists():
    raise FileNotFoundError(f"Samplesheet not found: {samplesheet}")
if not hmm_path.exists():
    raise FileNotFoundError(f"hmm_path not found: {hmm_path}")

sheets = pd.read_csv(samplesheet, dtype=str).fillna("")
row = sheets[sheets["sample_id"] == sample_id]
if row.empty:
    raise ValueError(f"sample_id {sample_id} not present in samplesheet")
row = row.iloc[0]

families = []
for field in ["pore_family", "motor_protein_family"]:
    value = str(row.get(field, "")).strip()
    if value:
        families.append(value)

if not families:
    raise ValueError(f"sample_id {sample_id} has no pore_family or motor_protein_family specified")

hmm_files = []
for family in families:
    candidate = hmm_path / f"{family}.hmm"
    if not candidate.exists():
        raise FileNotFoundError(f"HMM model file not found for family {family}: {candidate}")
    hmm_files.append(candidate)

output_path.parent.mkdir(parents=True, exist_ok=True)
with output_path.open("w", encoding="utf-8") as out_handle:
    for idx, model_path in enumerate(hmm_files):
        if idx != 0:
            out_handle.write("\n")
        out_handle.write(model_path.read_text(encoding="utf-8"))
