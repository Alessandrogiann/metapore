![metaporelogo](resources/metaporelogo.png)

# MetaPore

MetaPore is a Snakemake-based pipeline for discovering and prioritizing candidate nanopore-related proteins from long-read sequencing eDNA data. It preprocesses ONT or PacBio reads, screens translated sequences with pore and motor HMM panels, clusters candidate hits, assembles cluster-specific reads, annotates recovered proteins, and reports high-confidence pore and motor candidates.

## Features

- Supports ONT and PacBio long-read input.
- Accepts FASTQ or BAM input reads.
- Uses sample-specific HMM selection based on `scan_motors` and `scan_pores`.
- Screens reads with pore-only, motor-only, or combined HMM panels.
- Clusters candidate translated proteins before assembly.
- Re-annotates assembled proteins with a second HMM pass.
- Produces report tables and candidate protein FASTA outputs.

## Installation

Clone the repository:

```bash
git clone https://github.com/<your-username>/MetaPore.git
cd MetaPore
```

Create the workflow environments with Snakemake:

```bash
snakemake --use-conda --conda-create-envs-only
```

## Input files

MetaPore accepts BAM or FASTQ reads from Oxford Nanopore Technologies or PacBio machines. Reads in BAM files will be converted into FASTQ before being processed.

### Samplesheet

MetaPore expects a CSV samplesheet with the following columns:

```csv
sample_id,reads_path,platform,scan_motors,scan_pores
sample1,/path/to/reads.fastq,ont,true,true
sample2,/path/to/reads.bam,pacbio,false,true
```

### Config

Main configuration is stored in:

```text
config/config.yaml
```

### HMM resources

HMM models are expected under:

```text
resources/hmm_models/
```

Typical files:
- `pore.hmm`
- `motor.hmm`
- `combined.hmm`

The pipeline currently expects models to follow the name format above. If you want to create your own HMM model files then name them accordingly so that the pipeline can find them.

Optional model metadata table:
- `config/models.tsv`

The model metadata table is used to store domain and sequence cutoff values along with protein length information to use in the final report generation step to classify resulting proteins. 

## Supported Proteins

* ### Pores
    * AerA - Aerolysin
    * CsgG - Curli assembly protein G
    * CsgF - Curli assembly protein F
    * EpsT - Epsilon toxin
    * FhuA - Ferrichrome porin
    * FraC - Actinoporin toxin
    * Gp6 - SPP1 Phage portal protein
    * GspD - Secretin and PilQ proteins
    * HlyL - Alpha-hemolysin like protein
    * HlyE - Hemolysin E pore toxin
    * MspA - Mycobacterial porin
    * OmpG - Outer membrane protein G
    * PfoA - Perforin family protein
    * PlyAB - Pleurotolysin family protein
    * T37Portal - T3/7 phage protal protein
    * YaxA - Yersinia pore forming toxin unit A
    * YaxB - Yersinia pore forming toxin unit B

* ### Motors
    * Hel308 - DNA Helicase Superfamily II
    * ClpX - AAA+ Unfoldase family

* ### Coming soon
    * Phi29 phage polymerase
    * T7 phage polymerase
    * More pore protein families

## Outputs

Per sample, MetaPore writes results to:

```text
results/{sample}/
```

Main outputs include:

- `01_qc/cleaned/{sample}.cleaned.fastq`
- `01_qc/fastqc/{sample}.cleaned_fastqc.html`
- `02_screen/hit_tables/{sample}.initial_hits.tsv`
- `02_screen/family_targets/family_manifest.tsv`
- `03_cluster/cluster_manifest.tsv`
- `03_cluster/selected_clusters.tsv`
- `04_assembly/assembly_manifest.tsv`
- `05_annotation/{sample}.annotated_cluster_hits.tsv`
- `05_annotation/candidate_fastas/{sample}.candidate_proteins.faa`
- `06_report/{sample}.annotated_target_hits.csv`
- `06_report/{sample}.correct_targets.csv`
- `06_report/{sample}.putative_pores.csv`
- `06_report/{sample}.candidate_proteins.faa`

## Example run

Run the full workflow with:

```bash
snakemake --use-conda --cores 16
```

Run a dry-run first:

```bash
snakemake -n
```

## Current status

MetaPore is under active development. The current workflow structure and output organization are in place, but HMM panels, score cutoffs, and some model-specific benchmarks are still being refined.

At the moment, pore-family support is more mature than motor-family support. Custom HMM construction may be required for some motor proteins such as phi29 DNA polymerase and T7 gp5.

## Caveats

- HMM selection strongly affects sensitivity and false-positive rate.
- Combined pore+motor panels should be benchmarked carefully.
- Custom HMMs should be built from curated full-length seed proteins.
- Score cutoffs in `config/models.tsv` should be validated empirically.

## Roadmap

- Add short-read support.
- Add validated custom HMMs for phi29 and T7 gp5.
- Add schema validation for config and samplesheets.
- Add automated summary plots and benchmarking outputs.
- Package the workflow for easier reproducible deployment.

## Citation

If you use MetaPore in published work, please cite this repository and the software dependencies used by the workflow.

## Contact

Author: Alessandro Giannini  
Contact: a.giannini@student.rug.nl
Project status: active development
