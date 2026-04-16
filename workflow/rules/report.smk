from pathlib import Path
import pandas as pd


rule build_sample_reports:
    input:
        annotations=lambda wc: str(Path(_annotate_dir(wc.sample_id)) / f"{wc.sample_id}.annotated_cluster_hits.tsv"),
        candidates=lambda wc: str(Path(_candidate_dir(wc.sample_id)) / f"{wc.sample_id}.candidate_proteins.faa")
    output:
        all_csv=report(
            f"{RESULTS_DIR}/{{sample_id}}/06_report/{{sample_id}}.annotated_target_hits.csv",
            category="Target discovery",
            subcategory="{sample_id}",
            caption="report/annotated_hits.rst"
        ),
        correct_csv=report(
            f"{RESULTS_DIR}/{{sample_id}}/06_report/{{sample_id}}.correct_targets.csv",
            category="Target discovery",
            subcategory="{sample_id}",
            caption="report/correct_targets.rst"
        ),
        putative_pores=report(
            f"{RESULTS_DIR}/{{sample_id}}/06_report/{{sample_id}}.putative_pores.csv",
            category="Target discovery",
            subcategory="{sample_id}",
            caption="report/putative_pores.rst"
        ),
        putative_motors=report(
            f"{RESULTS_DIR}/{{sample_id}}/06_report/{{sample_id}}.putative_motors.csv",
            category="Target discovery",
            subcategory="{sample_id}",
            caption="report/putative_motors.rst"
        ),
        candidate_faa=report(
            f"{RESULTS_DIR}/{{sample_id}}/06_report/{{sample_id}}.candidate_proteins.faa",
            category="Target discovery",
            subcategory="{sample_id}",
            caption="report/candidate_fasta.rst"
        )
    run:
        outdir = Path(output.all_csv).parent
        outdir.mkdir(parents=True, exist_ok=True)

        ann = pd.read_csv(input.annotations, sep="\t", dtype=str).fillna("")
        ann.to_csv(output.all_csv, index=False)

        ann[ann["call"] == "correct_target"].to_csv(output.correct_csv, index=False)
        ann[ann["call"] == "putative_pore"].to_csv(output.putative_pores, index=False)
        ann[ann["call"] == "putative_motor"].to_csv(output.putative_motors, index=False)

        src = Path(input.candidates)
        dst = Path(output.candidate_faa)
        if src.exists():
            dst.write_text(src.read_text())
        else:
            dst.write_text("")


rule all_reports:
    input:
        expand(f"{RESULTS_DIR}/{{sample}}/06_report/{{sample}}.annotated_target_hits.csv", sample=SAMPLES),
        expand(f"{RESULTS_DIR}/{{sample}}/06_report/{{sample}}.correct_targets.csv", sample=SAMPLES),
        expand(f"{RESULTS_DIR}/{{sample}}/06_report/{{sample}}.putative_pores.csv", sample=SAMPLES),
        expand(f"{RESULTS_DIR}/{{sample}}/06_report/{{sample}}.putative_motors.csv", sample=SAMPLES),
        expand(f"{RESULTS_DIR}/{{sample}}/06_report/{{sample}}.candidate_proteins.faa", sample=SAMPLES)