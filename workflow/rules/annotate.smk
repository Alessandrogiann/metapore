from pathlib import Path
import pandas as pd
import re


rule hmmsearch_final:
    input:
        manifest=lambda wc: _assembly_manifest_path(wc.sample_id)
    output:
        done=touch(f"{RESULTS_DIR}/{{sample_id}}/05_annotation/.hmmsearch_final.done")
    threads: lambda wc: int(config.get("hmmer_threads", 1))
    conda:
        "../envs/screen_env.yaml"
    run:
        manifest = pd.read_csv(input.manifest, sep="\t", dtype=str).fillna("")
        outdir = Path(_cluster_annotation_dir(wildcards.sample_id))
        outdir.mkdir(parents=True, exist_ok=True)

        for _, row in manifest.iterrows():
            if row["status"] != "assembled_and_called":
                continue

            faa = Path(row["prodigal_faa"])
            if not faa.exists() or faa.stat().st_size == 0:
                continue

            family = row["family_safe"]
            cluster = row["cluster_id"]
            domtbl = outdir / f"{family}__{cluster}.final.domtbl"
            log = outdir / f"{family}__{cluster}.hmmsearch.log"
            hmm = _panel_hmm(wildcards.sample_id)

            shell(
                r"""
                hmmsearch \
                    --cpu {threads} \
                    --domE {config[final_domE]} \
                    --domtblout '{domtbl}' \
                    '{hmm}' '{faa}' > '{log}' 2>&1 || true
                """
            )


rule annotate_cluster_hits:
    input:
        manifest=lambda wc: _assembly_manifest_path(wc.sample_id),
        done=lambda wc: str(Path(_annotate_dir(wc.sample_id)) / ".hmmsearch_final.done"),
        models=lambda wc: _models_table()
    output:
        summary=f"{RESULTS_DIR}/{{sample_id}}/05_annotation/{{sample_id}}.annotated_cluster_hits.tsv"
    conda:
        "../envs/screen_env.yaml"
    run:
        manifest = pd.read_csv(input.manifest, sep="\t", dtype=str).fillna("")
        models = pd.read_csv(input.models, sep="\t", dtype=str).fillna("")
        model_map = {
            row["hmm_name"]: {
                "sequence_cutoff": row.get("sequence_cutoff", ""),
                "domain_cutoff": row.get("domain_cutoff", ""),
                "expected_len": row.get("expected_len", ""),
                "class": row.get("class", "")
            }
            for _, row in models.iterrows()
        }

        ann_dir = Path(_cluster_annotation_dir(wildcards.sample_id))
        rows = []

        for _, row in manifest.iterrows():
            family = row["family_safe"]
            cluster = row["cluster_id"]
            faa = Path(row["prodigal_faa"])
            domtbl = ann_dir / f"{family}__{cluster}.final.domtbl"

            if row["status"] != "assembled_and_called" or not domtbl.exists() or domtbl.stat().st_size == 0:
                continue

            best = {}
            with open(domtbl) as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    parts = re.split(r"\s+", line.strip(), maxsplit=22)
                    if len(parts) < 22:
                        continue

                    protein_id = parts[0]
                    protein_len = int(parts[2])
                    hmm_name = parts[3]
                    hmm_len = int(parts[5])
                    dom_ie = parts[12]
                    dom_score = float(parts[13])
                    hmm_from = int(parts[15])
                    hmm_to = int(parts[16])
                    ali_from = int(parts[17])
                    ali_to = int(parts[18])

                    hmm_cov = (hmm_to - hmm_from + 1) / hmm_len if hmm_len > 0 else 0.0
                    prot_cov = (ali_to - ali_from + 1) / protein_len if protein_len > 0 else 0.0

                    meta = model_map.get(hmm_name, {})
                    dom_cut = meta.get("domain_cutoff", "")
                    expected_len = meta.get("expected_len", "")

                    passes_cutoff = False
                    if dom_cut not in ("", None):
                        passes_cutoff = dom_score >= float(dom_cut)

                    putative_floor = float(config.get("putative_fraction_of_cutoff", 0.60))
                    putative_score = float(config.get("minimum_putative_score", 12))
                    is_putative = False
                    if dom_cut not in ("", None):
                        is_putative = dom_score >= float(dom_cut) * putative_floor
                    else:
                        is_putative = dom_score >= putative_score

                    length_status = "expected_len_unknown"
                    length_ratio = ""
                    if expected_len not in ("", None):
                        expected_len = float(expected_len)
                        length_ratio = protein_len / expected_len
                        len_min = float(config.get("length_ratio_min", 0.70))
                        len_max = float(config.get("length_ratio_max", 1.35))
                        length_status = "full_length_like" if len_min <= length_ratio <= len_max else "length_off"

                    call = "weak_hit"
                    if passes_cutoff:
                        call = "correct_target"
                    elif is_putative:
                        panel = _panel_name(wildcards.sample_id)
                        if panel == "motor" or "motor" in hmm_name.lower():
                            call = "putative_motor"
                        else:
                            call = "putative_pore"

                    current = best.get(protein_id)
                    if current is None or dom_score > current["domain_score"]:
                        best[protein_id] = {
                            "sample_id": wildcards.sample_id,
                            "family_safe": family,
                            "cluster_id": cluster,
                            "protein_id": protein_id,
                            "best_hmm": hmm_name,
                            "protein_len": protein_len,
                            "hmm_len": hmm_len,
                            "domain_ievalue": dom_ie,
                            "domain_score": dom_score,
                            "hmm_cov": round(hmm_cov, 6),
                            "prot_cov": round(prot_cov, 6),
                            "model_domain_cutoff": dom_cut,
                            "expected_len": expected_len if meta.get("expected_len", "") not in ("", None) else "",
                            "length_ratio_to_expected": length_ratio,
                            "length_status": length_status,
                            "call": call,
                            "prodigal_faa": str(faa),
                        }

            rows.extend(best.values())

        out = pd.DataFrame(rows)
        if out.empty:
            out = pd.DataFrame(columns=[
                "sample_id", "family_safe", "cluster_id", "protein_id", "best_hmm",
                "protein_len", "hmm_len", "domain_ievalue", "domain_score",
                "hmm_cov", "prot_cov", "model_domain_cutoff",
                "expected_len", "length_ratio_to_expected", "length_status",
                "call", "prodigal_faa"
            ])

        out.sort_values(["call", "domain_score"], ascending=[True, False]).to_csv(output.summary, sep="\t", index=False)


rule extract_candidate_proteins:
    input:
        annotations=lambda wc: str(Path(_annotate_dir(wc.sample_id)) / f"{wc.sample_id}.annotated_cluster_hits.tsv")
    output:
        fasta=f"{RESULTS_DIR}/{{sample_id}}/05_annotation/candidate_proteins/{{sample_id}}.candidate_proteins.faa"
    conda:
        "../envs/screen_env.yaml"
    run:
        ann = pd.read_csv(input.annotations, sep="\t", dtype=str).fillna("")
        out = Path(output.fasta)
        out.parent.mkdir(parents=True, exist_ok=True)

        keep = ann[ann["call"].isin(["correct_target", "putative_pore", "putative_motor", "weak_hit"])].copy()
        if keep.empty:
            out.write_text("")
            return

        grouped = {}
        for _, row in keep.iterrows():
            grouped.setdefault(row["prodigal_faa"], []).append(row)

        with open(out, "w") as fout:
            for faa_path, rows in grouped.items():
                wanted = {r["protein_id"]: r for r in rows}
                header = None
                seq = []

                with open(faa_path) as fh:
                    for line in fh:
                        line = line.rstrip("\n")
                        if line.startswith(">"):
                            if header is not None:
                                pid = header.split()[0][1:]
                                if pid in wanted:
                                    r = wanted[pid]
                                    fout.write(
                                        f">{r['sample_id']}|{r['family_safe']}|{r['cluster_id']}|"
                                        f"{r['call']}|{r['best_hmm']}|{pid}\n"
                                    )
                                    fout.write("\n".join(seq) + "\n")
                            header = line
                            seq = []
                        else:
                            seq.append(line)

                    if header is not None:
                        pid = header.split()[0][1:]
                        if pid in wanted:
                            r = wanted[pid]
                            fout.write(
                                f">{r['sample_id']}|{r['family_safe']}|{r['cluster_id']}|"
                                f"{r['call']}|{r['best_hmm']}|{pid}\n"
                            )
                            fout.write("\n".join(seq) + "\n")