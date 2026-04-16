from pathlib import Path


rule convert_bam_to_fastq:
    input:
        lambda wc: raw_reads_path(wc.sample_id)
    output:
        fastq=f"{RESULTS_DIR}/{{sample_id}}/01_qc/converted/{{sample_id}}.converted.fastq"
    threads: workflow.cores * 1
    conda:
        "../envs/samtools_env.yaml"
    run:
        in_path = Path(input[0])
        out_path = Path(output[0])
        out_path.parent.mkdir(parents=True, exist_ok=True)

        if not reads_are_bam(str(in_path)):
            raise ValueError(f"Input is not BAM: {in_path}")

        shell(
            "samtools fastq -@ {threads} -o '{output}' '{input}'"
        )


rule clean_long:
    input:
        lambda wc: chopper_input_path(wc.sample_id)
    output:
        cleaned=f"{RESULTS_DIR}/{{sample_id}}/01_qc/cleaned/{{sample_id}}.cleaned.fastq"
    threads: workflow.cores * 1
    conda:
        "../envs/chopper_env.yaml"
    params:
        min_qual=lambda wc: int(config.get("min_qual", 10)),
        min_length=lambda wc: int(config.get("min_length", 500))
    run:
        out_path = Path(output[0])
        out_path.parent.mkdir(parents=True, exist_ok=True)

        shell(
            "chopper -t {threads} "
            "-q {params.min_qual} "
            "-l {params.min_length} "
            "-i '{input}' > '{output}'"
        )


rule fastqc_cleaned_reads:
    input:
        lambda wc: cleaned_reads_path(wc.sample_id)
    output:
        html=f"{RESULTS_DIR}/{{sample_id}}/01_qc/fastqc/{{sample_id}}.cleaned_fastqc.html",
        zip=f"{RESULTS_DIR}/{{sample_id}}/01_qc/fastqc/{{sample_id}}.cleaned_fastqc.zip"
    threads: 1
    conda:
        "../envs/fastqc_env.yaml"
    run:
        outdir = Path(output.html).parent
        outdir.mkdir(parents=True, exist_ok=True)

        shell(
            "fastqc -o '{outdir}' '{input}'"
        )