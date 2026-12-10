"""00-QC: NanoPlot QC visualization, Chopper length/quality filtering,
host-read removal with hostile.

Inputs:
- raw reads

Outputs:
- nanoplot_raw/ - NanoPlot QC report on the raw, unfiltered reads
- filtered.reads.fq.gz - Chopper length/quality-filtered reads (temp, intermediate)
- dehosted.reads.fq.gz - filtered reads with human host reads removed (skipped if skip_host_removal)
- nanoplot_filtered/ - NanoPlot QC report on the final filtered reads
"""

def qc_reads_path(wildcards):
    """Final QC'd read file that assembly uses"""
    if cfg_bool("skip_host_removal"):
        return f"{OUTDIR}/00-QC/{wildcards.sample}/filtered.reads.fq.gz"
    return f"{OUTDIR}/00-QC/{wildcards.sample}/dehosted.reads.fq.gz"


rule nanoplot_raw:
    input:
        raw_reads_path,
    output:
        directory(f"{OUTDIR}/00-QC/{{sample}}/nanoplot_raw"),
    threads: config["threads"]
    conda:
        config["main_env"]
    log:
        f"{OUTDIR}/00-QC/{{sample}}/nanoplot_raw.log",
    shell:
        "NanoPlot --fastq {input} --outdir {output} --threads {threads} "
        "--loglength --N50 > {log} 2>&1"


rule chopper_filter:
    input:
        raw_reads_path,
    output:
        f"{OUTDIR}/00-QC/{{sample}}/filtered.reads.fq.gz",
    params:
        min_q=config["chopper_min_quality"],
        min_l=config["chopper_min_length"],
    threads: config["threads"]
    conda:
        config["main_env"]
    log:
        f"{OUTDIR}/00-QC/{{sample}}/chopper.log",
    shell:
        "pigz -dcf -p {threads} {input} | chopper -q {params.min_q} -l {params.min_l} --threads {threads} "
        "2> {log} | pigz -p {threads} > {output}"


rule remove_host_reads:
    input:
        f"{OUTDIR}/00-QC/{{sample}}/filtered.reads.fq.gz",
    output:
        f"{OUTDIR}/00-QC/{{sample}}/dehosted.reads.fq.gz",
    params:
        index_flag=lambda wc: f"--index {config['host_index']}" if config.get("host_index") else "",
        tmpdir=f"{OUTDIR}/00-QC/{{sample}}/.hostile_tmp",
    threads: config["threads"]
    conda:
        config["main_env"]
    log:
        f"{OUTDIR}/00-QC/{{sample}}/hostile.log",
    shell:
        """
        mkdir -p {params.tmpdir}
        hostile clean --fastq1 {input} --aligner minimap2 {params.index_flag} \
            --output {params.tmpdir} --threads {threads} > {log} 2>&1
        mv {params.tmpdir}/*.fastq.gz {output}
        rm -rf {params.tmpdir}
        """

rule qc_read_ids:
    """Read IDs of the post-QC fastq; map_reads_to_assembly uses them to
    pull the same reads, with MM/ML tags, from the dorado BAM."""
    input:
        qc_reads_path,
    output:
        temp(f"{OUTDIR}/00-QC/{{sample}}/qc_read_ids.txt"),
    threads: 4
    conda:
        config["main_env"]
    shell:
        """
        pigz -dc -p {threads} {input} | awk 'NR%4==1{{sub(/^@/,"",$1); print $1}}' > {output}
        """


rule nanoplot_filtered:
    input:
        qc_reads_path,
    output:
        directory(f"{OUTDIR}/00-QC/{{sample}}/nanoplot_filtered"),
    threads: config["threads"]
    conda:
        config["main_env"]
    log:
        f"{OUTDIR}/00-QC/{{sample}}/nanoplot_filtered.log",
    shell:
        "NanoPlot --fastq {input} --outdir {output} --threads {threads} "
        "--loglength --N50 > {log} 2>&1"
