from pathlib import Path
import pandas as pd


rule extract_selected_cluster_reads:
    input:
        reads=lambda wc: _cleaned_reads_path(wc.sample_id),
        selected=f"{RESULTS_DIR}/{{sample_id}}/03_cluster/selected_clusters.tsv"
    output:
        reads_dir=directory(f"{RESULTS_DIR}/{{sample_id}}/03_cluster/reads")
    conda:
        "../envs/assembly_env.yaml"
    run:
        reads_dir = Path(output.reads_dir)
        reads_dir.mkdir(parents=True, exist_ok=True)

        selected = pd.read_csv(input.selected, sep="\t", dtype=str).fillna("")
        if selected.empty:
            return

        read_to_destinations = {}

        for _, row in selected.iterrows():
            family = row["family_safe"]
            cluster = row["cluster_id"]
            read_ids_path = row["read_ids_path"]
            cluster_dir = reads_dir / family
            cluster_dir.mkdir(parents=True, exist_ok=True)
            dest = cluster_dir / f"{cluster}.fastq"

            with open(read_ids_path) as fh:
                for rid in fh:
                    rid = rid.strip()
                    if not rid:
                        continue
                    read_to_destinations.setdefault(rid, []).append(str(dest))

        handles = {}
        try:
            with open(input.reads) as fh:
                while True:
                    h = fh.readline()
                    if not h:
                        break
                    s = fh.readline()
                    p = fh.readline()
                    q = fh.readline()

                    read_id = h[1:].split()[0].strip()
                    if read_id in read_to_destinations:
                        for dest in read_to_destinations[read_id]:
                            if dest not in handles:
                                handles[dest] = open(dest, "a")
                            handles[dest].write(h)
                            handles[dest].write(s)
                            handles[dest].write(p)
                            handles[dest].write(q)
        finally:
            for handle in handles.values():
                handle.close()


rule assemble_selected_clusters:
    input:
        selected=f"{RESULTS_DIR}/{{sample_id}}/03_cluster/selected_clusters.tsv",
        reads_dir=lambda wc: _cluster_reads_dir(wc.sample_id)
    output:
        assemblies=directory(f"{RESULTS_DIR}/{{sample_id}}/04_assembly"),
        manifest=f"{RESULTS_DIR}/{{sample_id}}/04_assembly/assembly_manifest.tsv"
    threads: lambda wc: int(config.get("assembly_threads", config.get("hmmer_threads", 1)))
    conda:
        "../envs/assembly_env.yaml"
    run:
        assemblies_dir = Path(output.assemblies)
        assemblies_dir.mkdir(parents=True, exist_ok=True)

        selected = pd.read_csv(input.selected, sep="\t", dtype=str).fillna("")
        rows = []

        if selected.empty:
            pd.DataFrame(columns=[
                "sample_id", "family_safe", "cluster_id", "n_reads",
                "reads_fastq", "assembly_fasta", "prodigal_faa", "prodigal_gff",
                "status"
            ]).to_csv(output.manifest, sep="\t", index=False)
            return

        platform = _platform(wildcards.sample_id)

        for _, row in selected.iterrows():
            family = row["family_safe"]
            cluster = row["cluster_id"]
            n_reads = int(row["n_reads"])

            cluster_fastq = Path(input.reads_dir) / family / f"{cluster}.fastq"
            cluster_outdir = assemblies_dir / family / cluster
            cluster_outdir.mkdir(parents=True, exist_ok=True)

            assembly_fasta = cluster_outdir / "assembly.fasta"
            prodigal_faa = cluster_outdir / "prodigal.faa"
            prodigal_gff = cluster_outdir / "prodigal.gff"

            status = "missing_reads"

            if cluster_fastq.exists() and cluster_fastq.stat().st_size > 0:
                if platform == "ont":
                    shell(
                        r"""
                        flye --nano-raw '{cluster_fastq}' \
                             --out-dir '{cluster_outdir}' \
                             --threads {threads} \
                             > '{cluster_outdir}/flye.log' 2>&1 || true
                        """
                    )
                elif platform == "pacbio":
                    shell(
                        r"""
                        flye --pacbio-raw '{cluster_fastq}' \
                             --out-dir '{cluster_outdir}' \
                             --threads {threads} \
                             > '{cluster_outdir}/flye.log' 2>&1 || true
                        """
                    )
                else:
                    raise ValueError(f"Unsupported sequencing_platform for {wildcards.sample_id}: {platform}")

                if assembly_fasta.exists() and assembly_fasta.stat().st_size > 0:
                    shell(
                        r"""
                        prodigal \
                            -i '{assembly_fasta}' \
                            -a '{prodigal_faa}' \
                            -f gff \
                            -o '{prodigal_gff}' \
                            -p meta \
                            > '{cluster_outdir}/prodigal.log' 2>&1 || true
                        """
                    )

                    if prodigal_faa.exists() and prodigal_faa.stat().st_size > 0:
                        status = "assembled_and_called"
                    else:
                        status = "assembly_ok_prodigal_failed"
                else:
                    status = "assembly_failed"

            rows.append({
                "sample_id": wildcards.sample_id,
                "family_safe": family,
                "cluster_id": cluster,
                "n_reads": n_reads,
                "reads_fastq": str(cluster_fastq),
                "assembly_fasta": str(assembly_fasta),
                "prodigal_faa": str(prodigal_faa),
                "prodigal_gff": str(prodigal_gff),
                "status": status,
            })

        pd.DataFrame(rows).to_csv(output.manifest, sep="\t", index=False)