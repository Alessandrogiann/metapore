from pathlib import Path
import pandas as pd
import re


checkpoint build_cluster_manifest:
    input:
        family_manifest=lambda wc: _family_manifest_path(wc.sample_id)
    output:
        mmseqs_dir=directory(f"{RESULTS_DIR}/{{sample_id}}/03_cluster/mmseqs"),
        cluster_manifest=f"{RESULTS_DIR}/{{sample_id}}/03_cluster/cluster_manifest.tsv",
        selected_clusters=f"{RESULTS_DIR}/{{sample_id}}/03_cluster/selected_clusters.tsv"
    threads: lambda wc: int(config.get("mmseqs_threads", 1))
    conda:
        "../envs/mmseqs_env.yaml"
    params:
        memberships_dir=lambda wc: _cluster_memberships_dir(wc.sample_id),
        min_seq_id=lambda wc: float(config.get("mmseqs_min_seq_id", 0.50)),
        cov=lambda wc: float(config.get("mmseqs_cov", 0.80)),
        min_cluster_reads=lambda wc: int(config.get("min_cluster_reads", 10))
    run:
        mmseqs_dir = Path(output.mmseqs_dir)
        memberships_dir = Path(params.memberships_dir)
        mmseqs_dir.mkdir(parents=True, exist_ok=True)
        memberships_dir.mkdir(parents=True, exist_ok=True)

        fam_df = pd.read_csv(input.family_manifest, sep="\t", dtype=str).fillna("")
        rows = []

        if fam_df.empty:
            empty = pd.DataFrame(columns=[
                "sample_id", "panel", "hmm_name", "family_safe", "cluster_id",
                "rep_aa_id", "n_aa_hits", "n_reads",
                "aa_ids_path", "read_ids_path", "family_faa_path"
            ])
            empty.to_csv(output.cluster_manifest, sep="\t", index=False)
            empty.to_csv(output.selected_clusters, sep="\t", index=False)
            return

        for _, fam in fam_df.iterrows():
            sample_id = fam["sample_id"]
            panel = fam["panel"]
            hmm_name = fam["hmm_name"]
            family_safe = fam["family_safe"]
            faa_path = fam["faa_path"]

            if not Path(faa_path).exists() or Path(faa_path).stat().st_size == 0:
                continue

            fam_mmseqs_dir = mmseqs_dir / family_safe
            fam_mmseqs_dir.mkdir(parents=True, exist_ok=True)

            outbase = fam_mmseqs_dir / family_safe
            tmpdir = fam_mmseqs_dir / "tmp"
            tmpdir.mkdir(parents=True, exist_ok=True)

            shell(
                r"""
                mmseqs easy-cluster '{faa_path}' '{outbase}' '{tmpdir}' \
                    --threads {threads} \
                    --min-seq-id {params.min_seq_id} \
                    -c {params.cov} \
                    --cov-mode 1 > '{fam_mmseqs_dir}/mmseqs.log' 2>&1 || true
                """
            )

            cluster_tsv = Path(f"{outbase}_cluster.tsv")
            if not cluster_tsv.exists() or cluster_tsv.stat().st_size == 0:
                continue

            fam_members_dir = memberships_dir / family_safe
            fam_members_dir.mkdir(parents=True, exist_ok=True)

            cluster_members = {}
            with open(cluster_tsv) as fh:
                for line in fh:
                    rep, member = line.rstrip("\n").split("\t")[:2]
                    cluster_id = _safe_name(rep)
                    cluster_members.setdefault(cluster_id, {"rep": rep, "aa_ids": [], "read_ids": set()})
                    cluster_members[cluster_id]["aa_ids"].append(member)
                    read_id = re.sub(r"_[1-6]$", "", member)
                    cluster_members[cluster_id]["read_ids"].add(read_id)

            for cluster_id, meta in cluster_members.items():
                aa_ids_path = fam_members_dir / f"{cluster_id}.aa.ids"
                read_ids_path = fam_members_dir / f"{cluster_id}.read.ids"

                with open(aa_ids_path, "w") as fh:
                    for aa_id in meta["aa_ids"]:
                        fh.write(f"{aa_id}\n")

                with open(read_ids_path, "w") as fh:
                    for read_id in sorted(meta["read_ids"]):
                        fh.write(f"{read_id}\n")

                rows.append({
                    "sample_id": sample_id,
                    "panel": panel,
                    "hmm_name": hmm_name,
                    "family_safe": family_safe,
                    "cluster_id": cluster_id,
                    "rep_aa_id": meta["rep"],
                    "n_aa_hits": len(meta["aa_ids"]),
                    "n_reads": len(meta["read_ids"]),
                    "aa_ids_path": str(aa_ids_path),
                    "read_ids_path": str(read_ids_path),
                    "family_faa_path": faa_path,
                })

        cluster_df = pd.DataFrame(rows)
        if cluster_df.empty:
            cluster_df = pd.DataFrame(columns=[
                "sample_id", "panel", "hmm_name", "family_safe", "cluster_id",
                "rep_aa_id", "n_aa_hits", "n_reads",
                "aa_ids_path", "read_ids_path", "family_faa_path"
            ])
            cluster_df.to_csv(output.cluster_manifest, sep="\t", index=False)
            cluster_df.to_csv(output.selected_clusters, sep="\t", index=False)
            return

        cluster_df["n_aa_hits"] = cluster_df["n_aa_hits"].astype(int)
        cluster_df["n_reads"] = cluster_df["n_reads"].astype(int)

        cluster_df = cluster_df.sort_values(
            ["family_safe", "n_reads", "n_aa_hits"],
            ascending=[True, False, False]
        )
        cluster_df.to_csv(output.cluster_manifest, sep="\t", index=False)

        selected = cluster_df[cluster_df["n_reads"] >= params.min_cluster_reads].copy()


        selected.to_csv(output.selected_clusters, sep="\t", index=False)