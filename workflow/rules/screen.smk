from pathlib import Path
import pandas as pd
import re


# --------------------------
# 1. Translate cleaned reads
# --------------------------

rule translate_reads:
    input:
        reads=lambda wc: _cleaned_reads_path(wc.sample_id)
    output:
        faa=f"{RESULTS_DIR}/{{sample_id}}/02_screen/translated/{{sample_id}}.translated.faa"
    threads: 1
    conda:
        "../envs/screen_env.yaml"
    run:
        out = Path(output.faa)
        out.parent.mkdir(parents=True, exist_ok=True)

        tmp_fasta = out.with_suffix(".tmp.fasta")

        shell(
            r"""
            seqtk seq -A '{input.reads}' > '{tmp_fasta}'
            transeq \
                -sequence '{tmp_fasta}' \
                -outseq '{output.faa}' \
                -frame 6 \
                -clean \
                -trim
            rm -f '{tmp_fasta}'
            """
        )


# --------------------------
# 2. Initial hmmsearch
# --------------------------

rule hmmsearch_initial:
    input:
        faa=lambda wc: _translated_faa_path(wc.sample_id),
        hmm=lambda wc: _panel_hmm(wc.sample_id)
    output:
        domtbl=f"{RESULTS_DIR}/{{sample_id}}/02_screen/hmmsearch/{{sample_id}}.initial.domtbl",
        log=f"{RESULTS_DIR}/{{sample_id}}/02_screen/hmmsearch/{{sample_id}}.initial.hmmsearch.log"
    threads: lambda wc: int(config.get("hmmer_threads", 1))
    conda:
        "../envs/screen_env.yaml"
    params:
        domE=lambda wc: config.get("initial_domE", "1e-3"),
        seqE=lambda wc: config.get("initial_seqE", "1e-3")
    run:
        Path(output.domtbl).parent.mkdir(parents=True, exist_ok=True)

        shell(
            r"""
            hmmsearch \
                --cpu {threads} \
                -E {params.seqE} \
                --domE {params.domE} \
                --domtblout '{output.domtbl}' \
                '{input.hmm}' '{input.faa}' \
                > '{output.log}' 2>&1
            """
        )


# ----------------------------------------
# 3. Parse domtblout into a clean TSV table
# ----------------------------------------

rule parse_initial_domtbl:
    input:
        domtbl=lambda wc: _initial_domtbl_path(wc.sample_id)
    output:
        tsv=f"{RESULTS_DIR}/{{sample_id}}/02_screen/hit_tables/{{sample_id}}.initial_hits.tsv"
    conda:
        "../envs/screen_env.yaml"
    run:
        out = Path(output.tsv)
        out.parent.mkdir(parents=True, exist_ok=True)

        rows = []
        with open(input.domtbl) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue

                parts = re.split(r"\s+", line.strip(), maxsplit=22)
                if len(parts) < 22:
                    continue

                protein_id = parts[0]          # translated read/frame id
                protein_len = int(parts[2])    # target length
                hmm_name = parts[3]            # query HMM name
                hmm_len = int(parts[5])        # query length

                full_seq_evalue = parts[6]
                full_seq_score = float(parts[7])

                domain_cevalue = parts[11]
                domain_ievalue = parts[12]
                domain_score = float(parts[13])

                hmm_from = int(parts[15])
                hmm_to = int(parts[16])
                ali_from = int(parts[17])
                ali_to = int(parts[18])

                hmm_cov = (hmm_to - hmm_from + 1) / hmm_len if hmm_len > 0 else 0.0
                prot_cov = (ali_to - ali_from + 1) / protein_len if protein_len > 0 else 0.0

                read_id = re.sub(r"_[1-6]$", "", protein_id)

                rows.append(
                    {
                        "sample_id": wildcards.sample_id,
                        "panel": _panel_name(wildcards.sample_id),
                        "protein_id": protein_id,
                        "read_id": read_id,
                        "best_hmm": hmm_name,
                        "protein_len": protein_len,
                        "hmm_len": hmm_len,
                        "full_seq_evalue": full_seq_evalue,
                        "full_seq_score": full_seq_score,
                        "domain_cevalue": domain_cevalue,
                        "domain_ievalue": domain_ievalue,
                        "domain_score": domain_score,
                        "hmm_from": hmm_from,
                        "hmm_to": hmm_to,
                        "ali_from": ali_from,
                        "ali_to": ali_to,
                        "hmm_cov": round(hmm_cov, 6),
                        "prot_cov": round(prot_cov, 6),
                    }
                )

        df = pd.DataFrame(rows)
        if df.empty:
            df = pd.DataFrame(
                columns=[
                    "sample_id", "panel", "protein_id", "read_id", "best_hmm",
                    "protein_len", "hmm_len", "full_seq_evalue", "full_seq_score",
                    "domain_cevalue", "domain_ievalue", "domain_score",
                    "hmm_from", "hmm_to", "ali_from", "ali_to",
                    "hmm_cov", "prot_cov"
                ]
            )

        df.to_csv(output.tsv, sep="\t", index=False)


# -----------------------------------------------------------
# 4. Keep best hit per translated protein and split by family
# -----------------------------------------------------------

rule select_family_targets:
    input:
        hits=lambda wc: _initial_hits_tsv_path(wc.sample_id),
        translated=lambda wc: _translated_faa_path(wc.sample_id)
    output:
        manifest=f"{RESULTS_DIR}/{{sample_id}}/02_screen/family_targets/family_manifest.tsv"
    conda:
        "../envs/screen_env.yaml"
    params:
        outdir=lambda wc: _family_targets_dir(wc.sample_id),
        min_domain_score=lambda wc: float(config.get("initial_min_domain_score", 0))
    run:
        outdir = Path(params.outdir)
        outdir.mkdir(parents=True, exist_ok=True)

        hits = pd.read_csv(input.hits, sep="\t", dtype={"protein_id": str, "read_id": str, "best_hmm": str})
        manifest_rows = []

        if hits.empty:
            pd.DataFrame(
                columns=[
                    "sample_id", "panel", "hmm_name", "family_safe",
                    "n_aa_hits", "n_reads",
                    "aa_ids_path", "read_ids_path", "faa_path"
                ]
            ).to_csv(output.manifest, sep="\t", index=False)
            return

        hits["domain_score"] = hits["domain_score"].astype(float)
        hits = hits[hits["domain_score"] >= params.min_domain_score].copy()

        if hits.empty:
            pd.DataFrame(
                columns=[
                    "sample_id", "panel", "hmm_name", "family_safe",
                    "n_aa_hits", "n_reads",
                    "aa_ids_path", "read_ids_path", "faa_path"
                ]
            ).to_csv(output.manifest, sep="\t", index=False)
            return

        # Keep only the best HMM hit per translated protein for clustering
        hits = (
            hits.sort_values(["protein_id", "domain_score"], ascending=[True, False])
                .drop_duplicates(subset=["protein_id"], keep="first")
        )

        # Prepare per-family ID sets
        aa_to_family = {}
        families = {}

        for _, row in hits.iterrows():
            hmm_name = row["best_hmm"]
            family_safe = _safe_name(hmm_name)

            aa_ids_path = outdir / f"{family_safe}.aa.ids"
            read_ids_path = outdir / f"{family_safe}.read.ids"
            faa_path = outdir / f"{family_safe}.faa"

            if family_safe not in families:
                families[family_safe] = {
                    "sample_id": wildcards.sample_id,
                    "panel": _panel_name(wildcards.sample_id),
                    "hmm_name": hmm_name,
                    "family_safe": family_safe,
                    "aa_ids_path": str(aa_ids_path),
                    "read_ids_path": str(read_ids_path),
                    "faa_path": str(faa_path),
                    "aa_ids": [],
                    "read_ids": set(),
                }

            families[family_safe]["aa_ids"].append(row["protein_id"])
            families[family_safe]["read_ids"].add(row["read_id"])
            aa_to_family[row["protein_id"]] = family_safe

        # Write per-family ID files
        for family_safe, meta in families.items():
            with open(meta["aa_ids_path"], "w") as fh:
                for aa_id in meta["aa_ids"]:
                    fh.write(f"{aa_id}\n")

            with open(meta["read_ids_path"], "w") as fh:
                for read_id in sorted(meta["read_ids"]):
                    fh.write(f"{read_id}\n")

        # Stream translated FASTA once and split into per-family FAA files
        handles = {family_safe: open(meta["faa_path"], "w") for family_safe, meta in families.items()}
        try:
            header = None
            seq = []
            with open(input.translated) as fh:
                for line in fh:
                    line = line.rstrip("\n")
                    if line.startswith(">"):
                        if header is not None:
                            protein_id = header.split()[0][1:]
                            if protein_id in aa_to_family:
                                fam = aa_to_family[protein_id]
                                handles[fam].write(header + "\n")
                                handles[fam].write("\n".join(seq) + "\n")
                        header = line
                        seq = []
                    else:
                        seq.append(line)

                if header is not None:
                    protein_id = header.split()[0][1:]
                    if protein_id in aa_to_family:
                        fam = aa_to_family[protein_id]
                        handles[fam].write(header + "\n")
                        handles[fam].write("\n".join(seq) + "\n")
        finally:
            for h in handles.values():
                h.close()

        # Write manifest
        for family_safe, meta in families.items():
            manifest_rows.append(
                {
                    "sample_id": meta["sample_id"],
                    "panel": meta["panel"],
                    "hmm_name": meta["hmm_name"],
                    "family_safe": family_safe,
                    "n_aa_hits": len(meta["aa_ids"]),
                    "n_reads": len(meta["read_ids"]),
                    "aa_ids_path": meta["aa_ids_path"],
                    "read_ids_path": meta["read_ids_path"],
                    "faa_path": meta["faa_path"],
                }
            )

        pd.DataFrame(manifest_rows).sort_values(
            ["hmm_name", "n_aa_hits"], ascending=[True, False]
        ).to_csv(output.manifest, sep="\t", index=False)