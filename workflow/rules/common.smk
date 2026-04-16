from pathlib import Path
import pandas as pd
import re

# -------------------------
# Samplesheet and globals
# -------------------------

def load_samplesheet():
    df = pd.read_csv(config["samplesheet"], dtype=str).fillna("")
    required = ["sample_id", "reads_path", "sequencing_platform", "scan_motors", "scan_pores"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Samplesheet missing required columns: {', '.join(missing)}")
    return df

SAMPLES_DF = load_samplesheet()
SAMPLES = SAMPLES_DF["sample_id"].tolist()
RESULTS_DIR = str(Path(config.get("results_dir", "results")))

def get_sample_row(sample_id):
    matches = SAMPLES_DF[SAMPLES_DF["sample_id"] == sample_id]
    if matches.empty:
        raise ValueError(f"sample_id {sample_id} not found in samplesheet")
    return matches.iloc[0].to_dict()

def as_bool(x):
    return str(x).strip().lower() in {"1", "true", "t", "yes", "y"}

def safe_name(x):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x))

# -------------------------
# Sample metadata helpers
# -------------------------

def raw_reads_path(sample_id):
    row = get_sample_row(sample_id)
    reads_path = str(row.get("reads_path", "")).strip()
    if not reads_path:
        raise ValueError(f"sample_id {sample_id} does not define reads_path")
    return reads_path

def reads_are_bam(path):
    return Path(path).suffix.lower() == ".bam"

def sequencing_platform(sample_id):
    p = str(get_sample_row(sample_id).get("sequencing_platform", "")).strip().lower()
    if p not in {"ont", "pacbio"}:
        raise ValueError(f"{sample_id}: sequencing_platform must be ont or pacbio, got {p}")
    return p

def _platform(sample_id):
    return sequencing_platform(sample_id)

def scan_motors(sample_id):
    return as_bool(get_sample_row(sample_id).get("scan_motors", ""))

def scan_pores(sample_id):
    return as_bool(get_sample_row(sample_id).get("scan_pores", ""))

def panel_name(sample_id):
    motors = scan_motors(sample_id)
    pores = scan_pores(sample_id)
    if motors and pores:
        return "combined"
    if motors:
        return "motor"
    if pores:
        return "pore"
    raise ValueError(f"{sample_id}: both scan_motors and scan_pores are false")

def _panel_name(sample_id):
    return panel_name(sample_id)


def panel_hmm(sample_id):
    hmm = Path(config.get("hmm_dir", "resources/hmm_models")) / f"{panel_name(sample_id)}.hmm"
    return str(hmm)

def _panel_hmm(sample_id):
    return panel_hmm(sample_id)

def _safe_name(x):
    return safe_name(x)

def _cleaned_reads_path(sample_id):
    return cleaned_reads_path(sample_id)

def _translated_faa_path(sample_id):
    return translated_faa_path(sample_id)

def _initial_domtbl_path(sample_id):
    return initial_domtbl_path(sample_id)

def _initial_hits_tsv_path(sample_id):
    return initial_hits_tsv_path(sample_id)

def _family_targets_dir(sample_id):
    return family_targets_dir(sample_id)

def _cleaned_reads_path(sample_id):
    return cleaned_reads_path(sample_id)

def _fastqc_output_dir(sample_id):
    return fastqc_output_dir(sample_id)

def _annotate_dir(sample_id):
    return annotate_dir(sample_id)

def _report_dir(sample_id):
    return report_dir(sample_id)

def _candidate_dir(sample_id):
    return str(Path(annotate_dir(sample_id)) / "candidate_proteins")

# -------------------------
# Global path builders
# -------------------------

def sample_dir(sample_id):
    return str(Path(config.get("results_dir", "results")) / sample_id)

def converted_fastq_path(sample_id):
    return str(Path(sample_dir(sample_id)) / "01_qc" / "converted" / f"{sample_id}.converted.fastq")

def cleaned_reads_path(sample_id):
    return str(Path(sample_dir(sample_id)) / "01_qc" / "cleaned" / f"{sample_id}.cleaned.fastq")

def fastqc_output_dir(sample_id):
    return str(Path(sample_dir(sample_id)) / "01_qc" / "fastqc")

def chopper_input_path(sample_id):
    reads = raw_reads_path(sample_id)
    return converted_fastq_path(sample_id) if reads_are_bam(reads) else reads

def screen_dir(sample_id):
    return str(Path(sample_dir(sample_id)) / "02_screen")

def translated_faa_path(sample_id):
    return str(Path(screen_dir(sample_id)) / "translated" / f"{sample_id}.translated.faa")

def initial_domtbl_path(sample_id):
    return str(Path(screen_dir(sample_id)) / "hmmsearch" / f"{sample_id}.initial.domtbl")

def initial_hits_tsv_path(sample_id):
    return str(Path(screen_dir(sample_id)) / "hit_tables" / f"{sample_id}.initial_hits.tsv")

def family_targets_dir(sample_id):
    return str(Path(screen_dir(sample_id)) / "family_targets")

def family_manifest_path(sample_id):
    return str(Path(family_targets_dir(sample_id)) / "family_manifest.tsv")

def _family_manifest_path(sample_id):
    return family_manifest_path(sample_id)

def cluster_dir(sample_id):
    return str(Path(sample_dir(sample_id)) / "03_cluster")

def cluster_manifest_path(sample_id):
    return str(Path(cluster_dir(sample_id)) / "cluster_manifest.tsv")

def selected_clusters_path(sample_id):
    return str(Path(cluster_dir(sample_id)) / "selected_clusters.tsv")

def assembly_dir(sample_id):
    return str(Path(sample_dir(sample_id)) / "04_assembly")

def assembly_manifest_path(sample_id):
    return str(Path(assembly_dir(sample_id)) / "assembly_manifest.tsv")

def annotate_dir(sample_id):
    return str(Path(sample_dir(sample_id)) / "05_annotation")

def report_dir(sample_id):
    return str(Path(sample_dir(sample_id)) / "06_report")

def _annotate_dir(sample_id):
    return annotate_dir(sample_id)

def _report_dir(sample_id):
    return report_dir(sample_id)

def _candidate_dir(sample_id):
    return str(Path(annotate_dir(sample_id)) / "candidate_proteins")

def _cluster_reads_dir(sample_id):
    return str(Path(cluster_dir(sample_id)) / "reads")

def _assemblies_dir(sample_id):
    return assembly_dir(sample_id)

def _assembly_manifest_path(sample_id):
    return assembly_manifest_path(sample_id)

def _cluster_annotation_dir(sample_id):
    return str(Path(annotate_dir(sample_id)) / "cluster_annotation")

def _models_table():
    return models_table()

def _mmseqs_dir(sample_id):
    return str(Path(cluster_dir(sample_id)) / "mmseqs")

def _cluster_memberships_dir(sample_id):
    return str(Path(cluster_dir(sample_id)) / "memberships")

def models_table():
    return config.get("models_table", "config/models.tsv")

# -------------------------
# Validation
# -------------------------

def validate_samplesheet():
    errors = []
    for idx, row in SAMPLES_DF.iterrows():
        sid = str(row.get("sample_id", "")).strip()
        rp = str(row.get("reads_path", "")).strip()
        pf = str(row.get("sequencing_platform", "")).strip().lower()

        if not sid:
            errors.append(f"Row {idx + 2}: sample_id is empty")
        if not rp:
            errors.append(f"Row {idx + 2}: reads_path is empty")
        elif not Path(rp).expanduser().exists():
            errors.append(f"Row {idx + 2}: reads_path does not exist: {rp}")
        if pf not in {"ont", "pacbio"}:
            errors.append(f"Row {idx + 2}: sequencing_platform must be ont or pacbio, got: {pf}")

        motors = as_bool(row.get("scan_motors", ""))
        pores = as_bool(row.get("scan_pores", ""))
        if not (motors or pores):
            errors.append(f"Row {idx + 2}: at least one of scan_motors/scan_pores must be true")

    hmm_dir = Path(config.get("hmm_dir", "resources/hmm_models"))
    for hmm_name in ["motor.hmm", "pore.hmm", "combined.hmm"]:
        hmm_path = hmm_dir / hmm_name
        if not hmm_path.exists():
            errors.append(f"Missing HMM file: {hmm_path}")

    if errors:
        raise ValueError("\n".join(errors))

validate_samplesheet()