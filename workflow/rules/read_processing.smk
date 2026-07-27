def read_path(wildcards, mate):
    return samples.loc[wildcards.sample, f"read{mate}"]


rule fastqc:
    input:
        r1=lambda wc: read_path(wc, 1),
        r2=lambda wc: read_path(wc, 2),
    output:
        directory(f"{OUT}/qc/fastqc/{{sample}}"),
    log:
        f"{LOG}/fastqc/{{sample}}.log",
    conda:
        "../envs/read-processing.yaml"
    threads: 2
    shell:
        "fastqc --threads {threads} --outdir {output} {input.r1} {input.r2} > {log} 2>&1"


rule align_sort:
    input:
        r1=lambda wc: read_path(wc, 1),
        r2=lambda wc: read_path(wc, 2),
        ref=config["reference"]["fasta"],
    output:
        temp(f"{OUT}/alignment/{{sample}}.sorted.bam"),
    log:
        f"{LOG}/alignment/{{sample}}.log",
    conda:
        "../envs/read-processing.yaml"
    threads: config.get("alignment", {}).get("threads", 8)
    shell:
        "bwa mem -t {threads} -R '@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}' "
        "{input.ref} {input.r1} {input.r2} 2> {log} | "
        "samtools sort -@ {threads} -o {output} -"


rule mark_duplicates:
    input:
        f"{OUT}/alignment/{{sample}}.sorted.bam",
    output:
        bam=temp(f"{OUT}/alignment/{{sample}}.marked.bam"),
        metrics=f"{OUT}/qc/duplicates/{{sample}}.metrics.txt",
    log:
        f"{LOG}/duplicates/{{sample}}.log",
    conda:
        "../envs/read-processing.yaml"
    shell:
        "picard MarkDuplicates INPUT={input} OUTPUT={output.bam} "
        "METRICS_FILE={output.metrics} VALIDATION_STRINGENCY=SILENT > {log} 2>&1"


rule filter_and_index:
    input:
        f"{OUT}/alignment/{{sample}}.marked.bam",
    output:
        bam=f"{OUT}/alignment/{{sample}}.filtered.bam",
        bai=f"{OUT}/alignment/{{sample}}.filtered.bam.bai",
    params:
        mapq=config.get("alignment", {}).get("minimum_mapq", 1),
    log:
        f"{LOG}/filter/{{sample}}.log",
    conda:
        "../envs/read-processing.yaml"
    threads: 2
    shell:
        "samtools view -@ {threads} -b -q {params.mapq} {input} -o {output.bam} 2> {log} && "
        "samtools index -@ {threads} {output.bam} {output.bai}"


rule qualimap:
    input:
        f"{OUT}/alignment/{{sample}}.filtered.bam",
    output:
        directory(f"{OUT}/qc/qualimap/{{sample}}"),
    log:
        f"{LOG}/qualimap/{{sample}}.log",
    conda:
        "../envs/read-processing.yaml"
    threads: 4
    shell:
        "qualimap bamqc -bam {input} -outdir {output} -nt {threads} > {log} 2>&1"


rule multiqc:
    input:
        fastqc=expand(f"{OUT}/qc/fastqc/{{sample}}", sample=SAMPLE_IDS),
        qualimap=expand(f"{OUT}/qc/qualimap/{{sample}}", sample=SAMPLE_IDS),
    output:
        f"{OUT}/qc/multiqc_report.html",
    log:
        f"{LOG}/multiqc.log",
    conda:
        "../envs/read-processing.yaml"
    shell:
        "multiqc --force --outdir {OUT}/qc {OUT}/qc > {log} 2>&1"
