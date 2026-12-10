"""07-Methylation: methylation-aware bin refinement (Nanomotif + EpiRefine).

Sits between DAS_Tool (refinement.smk) and Bin QC (binqc.smk), but never
changes either: it reads DAS_Tool's refined-bins/ and the existing 04-BinQC
results, and writes everything under 07-Methylation/. Off unless
run_methylation is set - with it off, none of these rules exist in the DAG.

Reads: binning.smk::map_reads_to_assembly's BAM. For tagged-BAM samples it is
built from the dorado BAM (post-QC read IDs only) with MM/ML/MN kept, so one
mapping serves binning and methylation.

Contigs: 02-Polishing/{sample}/{assembler}/polished_assembly.fasta - the
exact contig set DAS_Tool binned (das_tool_refine's -c). With skip_medaka
that is the assembler's primary contigs (myloasm: assembly_primary.fa);

Only samples with a tagged BAM (pod5_dir / basecalled_bam rows) are run;
plain-fastq rows are skipped with a warning.

Per (sample, assembler), under 07-Methylation/{sample}/{assembler}/:
- mapping/                  assembly link + .fai (modkit --ref)
- pileup/pileup.bed.gz      modkit pileup (bedMethyl, bgzf)
- dastool_contig_bin.tsv    contig<TAB>bin of DAS_Tool's refined-bins/
- nanomotif/bin-motifs.tsv  Nanomotif motif_discovery
- epirefine/                EpiRefine output (new_contig_bin.tsv, contig_decisions.tsv, ...)
- refined-bins/             bin FASTAs from new_contig_bin.tsv (checkpoint)
- BinQC/staging/            same tools and scripts as binqc.smk, on refined-bins/
- comparison/               before/after per bin + EpiRefine decision summary
- gtdbtk/                   GTDB-Tk on refined bins (if "methylation" in final_bin_sets)
Top level (if "methylation" in final_bin_sets): {sample}.{assembler}.methylation.ont.genome.summary,
Final-bins-methylation/{sample}/{assembler}/
Per sample: modbam_header.txt, methylation_comparison.tsv, methylation_contig_summary.tsv
Per samples sheet: 07-Methylation/modbase_models.<sheet name>.tsv
"""

import sys


if cfg_bool("run_methylation"):

    METH = f"{OUTDIR}/07-Methylation"
    METH_PAIR = f"{METH}/{{sample}}/{{assembler}}"
    MBQC = f"{METH_PAIR}/BinQC/staging"
    BQC = f"{OUTDIR}/04-BinQC/{{sample}}/{{assembler}}/staging"
    METH_SAMPLES = [s for s in SAMPLES if s in SAMPLES_POD5_BARCODED]
    METH_THREADS = config.get("methylation_threads", config["threads"])
    METH_ENV = config.get("methylation_env", "../../environment.methylation.yml")
    METH_SCRIPTS = os.path.join(workflow.basedir, "scripts")
    SHEET_STEM = os.path.splitext(os.path.basename(config["samples_sheet"]))[0]

    _skipped = [s for s in SAMPLES if s not in SAMPLES_POD5_BARCODED]
    if _skipped:
        print(
            f"WARNING (methylation): no tagged BAM for plain-fastq samples {_skipped}; "
            "they are skipped by the methylation step.",
            file=sys.stderr,
        )

    def _bin_sort_key(b):
        try:
            return (0, int(b.split(".")[-1]), b)
        except ValueError:
            return (1, 0, b)

    def get_meth_bin_ids(wildcards):
        """Bin IDs of the methylation-refined set (07-Methylation/.../refined-bins)."""
        refined_dir = checkpoints.methylation_refined_bins.get(**wildcards).output.bins_dir
        bin_ids = glob_wildcards(os.path.join(refined_dir, "{bin}.fa")).bin
        return sorted(bin_ids, key=_bin_sort_key)

    # ---------------------------------------------------------------- inputs

    rule methylation_modbam_header:
        """Saves the dorado @PG/@RG lines (models used) and fails if the
        tagged BAM has no MM tags in its first 1000 reads."""
        input:
            bam=modbam_path,
        output:
            f"{METH}/{{sample}}/modbam_header.txt",
        conda:
            METH_ENV
        log:
            f"{METH}/{{sample}}/modbam_header.log",
        shell:
            """
            # count MM-tagged reads in the first 1000
            n_mm=$( {{ samtools view {input.bam} || true; }} | head -n 1000 | grep -c $'\\tMM:Z:' || true )
            # modbase models from @RG DS
            models=$( {{ samtools view -H {input.bam} | grep '^@RG' | grep -o 'modbase_models=[^[:space:]]*' \
                | sed 's/^modbase_models=//' | sort -u | paste -sd';' -; }} || true )
            # write summary + @PG/@RG lines
            {{
                echo -e "sample\\t{wildcards.sample}"
                echo -e "modbam\\t{input.bam}"
                echo -e "mm_reads_in_first_1000\\t$n_mm"
                echo -e "modbase_models\\t${{models:-NA}}"
                samtools view -H {input.bam} | grep -E '^@(PG|RG)' || true
            }} > {output}
            # fail if no MM tags
            if [ "$n_mm" -eq 0 ]; then
                echo "ERROR: no MM:Z tags in the first 1000 reads of {input.bam} - not basecalled with modified-base models?" | tee {log} >&2
                rm -f {output}
                exit 1
            fi
            echo "OK: $n_mm/1000 reads carry MM:Z" > {log}
            """

    rule methylation_model_check:
        """One row per sample: the modification models dorado used. Warns
        (does not fail) when samples differ."""
        input:
            expand(f"{METH}/{{sample}}/modbam_header.txt", sample=METH_SAMPLES),
        output:
            f"{METH}/modbase_models.{SHEET_STEM}.tsv",
        log:
            f"{METH}/modbase_models.{SHEET_STEM}.log",
        shell:
            """
            {{
                echo -e "sample\\tmodbase_models"
                for f in {input}; do
                    awk -F'\\t' '$1=="sample"{{s=$2}} $1=="modbase_models"{{print s"\\t"$2}}' "$f"
                done
            }} > {output}
            n=$(tail -n +2 {output} | cut -f2 | sort -u | wc -l)
            if [ "$n" -gt 1 ]; then
                echo "WARNING: samples were basecalled with $n different modification-model sets - see {output}" | tee {log} >&2
            else
                echo "OK: all samples share one modification-model set" > {log}
            fi
            """

    rule methylation_assembly_ref:
        """Link to the contig set DAS_Tool binned, with a .fai (modkit --ref needs it)."""
        input:
            rules.medaka_polish_assembly.output.consensus,
        output:
            fasta=f"{METH_PAIR}/mapping/assembly.fasta",
            fai=f"{METH_PAIR}/mapping/assembly.fasta.fai",
        conda:
            METH_ENV
        shell:
            """
            ln -sf "$(realpath {input})" {output.fasta}
            samtools faidx {output.fasta}
            """

    # ------------------------------------------------------------ pileup

    rule methylation_pileup:
        """modkit pileup -> bedMethyl (tab-separated, no header, bgzf).
        Nanomotif and EpiRefine both need each contig's rows together; the
        awk pass fails the job if they are not."""
        input:
            bam=rules.map_reads_to_assembly.output.bam,
            bai=rules.map_reads_to_assembly.output.bai,
            header=rules.methylation_modbam_header.output[0],
            assembly=rules.methylation_assembly_ref.output.fasta,
            fai=rules.methylation_assembly_ref.output.fai,
        output:
            f"{METH_PAIR}/pileup/pileup.bed.gz",
        params:
            filter_threshold=config.get("modkit_filter_threshold", 0.7),
        threads: METH_THREADS
        conda:
            METH_ENV
        log:
            f"{METH_PAIR}/pileup/modkit.log",
        shell:
            """
            # fail if the mapped BAM has no MM tags (old mapping)
            n_mm=$( {{ samtools view {input.bam} || true; }} | head -n 1000 | grep -c $'\\tMM:Z:' || true )
            if [ "$n_mm" -eq 0 ]; then
                echo "ERROR: no MM:Z tags in {input.bam} - mapped before the methylation change; rerun with --forcerun map_reads_to_assembly" | tee {log} >&2
                exit 1
            fi
            modkit pileup {input.bam} {output} --ref {input.assembly} \
                --filter-threshold {params.filter_threshold} --bgzf \
                --threads {threads} --log-filepath {log} --suppress-progress
            # fail if a contig's rows are split
            dup=$(zcat {output} | cut -f1 | uniq | sort | uniq -d)
            if [ -n "$dup" ]; then
                echo "ERROR: rows of these contigs are not contiguous: $dup" >> {log}
                exit 1
            fi
            """

    # ------------------------------------------- motifs + EpiRefine

    rule methylation_dastool_contig_bin:
        """contig<TAB>bin file of DAS_Tool's refined-bins/ -- the 'before' set."""
        input:
            f"{OUTDIR}/03-LongBins/{{sample}}/{{assembler}}/BIN_REFINEMENT/refined-bins",
        output:
            f"{METH_PAIR}/dastool_contig_bin.tsv",
        shell:
            """
            for f in {input}/*.fa; do
                [ -f "$f" ] || continue
                b=$(basename "$f" .fa)
                awk -v b="$b" '/^>/{{sub(/^>/,""); print $1"\\t"b}}' "$f"
            done > {output}
            """

    rule nanomotif_motif_discovery:
        input:
            assembly=rules.methylation_assembly_ref.output.fasta,
            pileup=rules.methylation_pileup.output[0],
            contig_bin=rules.methylation_dastool_contig_bin.output[0],
        output:
            motifs=f"{METH_PAIR}/nanomotif/bin-motifs.tsv",
        params:
            outdir=f"{METH_PAIR}/nanomotif",
        threads: METH_THREADS
        conda:
            METH_ENV
        log:
            f"{METH_PAIR}/nanomotif.log",
        shell:
            """
            if [ ! -s {input.contig_bin} ]; then
                mkdir -p {params.outdir}
                : > {output.motifs}
                echo "No DAS_Tool bins for this (sample, assembler); skipping Nanomotif." > {log}
                exit 0
            fi
            nanomotif motif_discovery {input.assembly} {input.pileup} -c {input.contig_bin} \
                -t {threads} --out {params.outdir} > {log} 2>&1
            """

    rule epirefine_run:
        """Flags binned contigs whose methylation contradicts their bin and
        places unbinned contigs into the bin they match. Contigs under
        --min-contig-coverage / --min-contig-length get no call (expected,
        not an error). No bins or no motifs -> bins passed through unchanged."""
        input:
            assembly=rules.methylation_assembly_ref.output.fasta,
            pileup=rules.methylation_pileup.output[0],
            contig_bin=rules.methylation_dastool_contig_bin.output[0],
            motifs=rules.nanomotif_motif_discovery.output.motifs,
        output:
            new_contig_bin=f"{METH_PAIR}/epirefine/new_contig_bin.tsv",
            decisions=f"{METH_PAIR}/epirefine/contig_decisions.tsv",
        params:
            outdir=f"{METH_PAIR}/epirefine",
        threads: config.get("epirefine_workers", 16)
        conda:
            METH_ENV
        log:
            f"{METH_PAIR}/epirefine.log",
        shell:
            """
            if [ ! -s {input.contig_bin} ] || [ "$(wc -l < {input.motifs})" -lt 2 ]; then
                mkdir -p {params.outdir}
                {{ printf 'contig\\tbin\\n'; cat {input.contig_bin}; }} > {output.new_contig_bin}
                : > {output.decisions}
                echo "WARNING: no bins or no methylation motifs for this (sample, assembler); EpiRefine skipped, bins passed through unchanged." > {log}
                exit 0
            fi
            epirefine run --assembly {input.assembly} --pileup {input.pileup} \
                --contig-bin {input.contig_bin} --motifs {input.motifs} \
                --out {params.outdir} --workers {threads} > {log} 2>&1
            """

    checkpoint methylation_refined_bins:
        """One FASTA per bin from new_contig_bin.tsv (contig<TAB>bin, with a
        header); the awk command from EpiRefine's getting-started docs."""
        input:
            assembly=rules.methylation_assembly_ref.output.fasta,
            contig_bin=rules.epirefine_run.output.new_contig_bin,
        output:
            bins_dir=directory(f"{METH_PAIR}/refined-bins"),
        shell:
            """
            mkdir -p {output.bins_dir}
            awk -v dir={output.bins_dir} 'NR==FNR {{ if (FNR > 1) bin[$1] = $2; next }}
                /^>/ {{ name = substr($1, 2); out = (name in bin) ? dir "/" bin[name] ".fa" : "" }}
                out  {{ print > out }}' {input.contig_bin} {input.assembly}
            """

    # ------------------------- Bin QC on the refined bins (mirrors binqc.smk)

    rule meth_prepare_bin_fasta:
        input:
            f"{METH_PAIR}/refined-bins/{{bin}}.fa",
        output:
            f"{MBQC}/polished-bins/{{bin}}.fasta",
        shell:
            "ln -sf $(realpath {input}) {output}"

    rule meth_checkm2_predict:
        input:
            bins=lambda wc: expand(
                f"{MBQC}/polished-bins/{{bin}}.fasta",
                sample=wc.sample,
                assembler=wc.assembler,
                bin=get_meth_bin_ids(wc),
            ),
        output:
            f"{MBQC}/checkm2-result/quality_report.tsv",
        params:
            indir=f"{MBQC}/checkm2-input",
            outdir=f"{MBQC}/checkm2-result",
            db=expand_path(config["checkm2_db"]),
        threads: config["threads"]
        conda:
            config["checkm2_env"]
        log:
            f"{MBQC}/checkm2-result.log",
        shell:
            """
            rm -rf {params.indir} && mkdir -p {params.indir}
            for f in {input.bins}; do ln -sf "$(realpath "$f")" "{params.indir}/$(basename "$f")"; done
            if ! ls {params.indir}/*.fasta >/dev/null 2>&1; then
                mkdir -p {params.outdir}
                printf 'Name\\tCompleteness\\tContamination\\n' > {output}
                echo "No refined bins for this (sample, assembler); skipping CheckM2, wrote header-only report." > {log}
                exit 0
            fi
            checkm2 predict --input {params.indir} --output-directory {params.outdir} \
                --database_path {params.db} --extension fasta --threads {threads} --force > {log} 2>&1
            """

    rule meth_filter_checkm2_bins:
        input:
            checkm2_report=rules.meth_checkm2_predict.output[0],
            bins=lambda wc: expand(
                f"{MBQC}/polished-bins/{{bin}}.fasta",
                sample=wc.sample,
                assembler=wc.assembler,
                bin=get_meth_bin_ids(wc),
            ),
        output:
            passed_list=f"{MBQC}/checkm2_passed_bins.list",
            finalbins=directory(f"{MBQC}/checkm2-passed-bins"),
        params:
            min_completeness=config["min_completeness"],
            max_contamination=config["max_contamination"],
        conda:
            config["main_env"]
        script:
            "../scripts/filter_checkm2_bins.py"

    rule meth_gunc_run:
        input:
            bins=rules.meth_filter_checkm2_bins.output.finalbins,
        output:
            directory(f"{MBQC}/gunc-result"),
        params:
            db=expand_path(config["gunc_db"]),
        threads: config["threads"]
        conda:
            config["main_env"]
        log:
            f"{MBQC}/gunc-result.log",
        shell:
            """
            mkdir -p {output}
            if [ -z "$(ls -A {input.bins}/*.fasta 2>/dev/null)" ]; then
                echo "No CheckM2-passed bins; skipping GUNC." > {log}
            else
                gunc run --input_dir {input.bins} --file_suffix .fasta --out_dir {output} --db_file {params.db} --threads {threads} > {log} 2>&1
            fi
            """

    rule meth_barrnap_predict:
        input:
            rules.meth_prepare_bin_fasta.output[0],
        output:
            f"{MBQC}/polished-bins/{{bin}}.rrna.gff",
        conda:
            config["main_env"]
        log:
            f"{MBQC}/polished-bins/{{bin}}.barrnap.log",
        shell:
            """
            {{ barrnap --kingdom bac --quiet {input} || true; barrnap --kingdom arc --quiet {input} || true; }} \
                > {output} 2> {log}
            """

    rule meth_trnascan_predict:
        input:
            rules.meth_prepare_bin_fasta.output[0],
        output:
            f"{MBQC}/polished-bins/{{bin}}.trna.txt",
        conda:
            config["main_env"]
        log:
            f"{MBQC}/polished-bins/{{bin}}.trnascan.log",
        shell:
            "tRNAscan-SE -G --forceow -o {output} -m /dev/null {input} > {log} 2>&1"

    rule meth_filter_quality_bins:
        input:
            checkm2_passed_list=rules.meth_filter_checkm2_bins.output.passed_list,
            bins=rules.meth_filter_checkm2_bins.output.finalbins,
            gunc_report=rules.meth_gunc_run.output[0],
        output:
            passed_list=f"{MBQC}/passed_bins.list",
            finalbins=directory(f"{MBQC}/passed-bins"),
        conda:
            config["main_env"]
        script:
            "../scripts/filter_quality_bins.py"

    # ------------------------------------------------------- comparison

    rule methylation_compare_bins:
        """Per bin, before (DAS_Tool + 04-BinQC) vs after (EpiRefine + BinQC
        above), plus a summary of EpiRefine's per-contig decisions."""
        input:
            before_contig_bin=rules.methylation_dastool_contig_bin.output[0],
            after_contig_bin=rules.epirefine_run.output.new_contig_bin,
            decisions=rules.epirefine_run.output.decisions,
            fai=rules.methylation_assembly_ref.output.fai,
            before_checkm2=rules.checkm2_predict.output[0],
            before_gunc=rules.gunc_run.output[0],
            before_passed=rules.filter_quality_bins.output.passed_list,
            before_rrna=lambda wc: expand(
                f"{BQC}/polished-bins/{{bin}}.rrna.gff",
                sample=wc.sample, assembler=wc.assembler, bin=get_bin_ids(wc),
            ),
            before_trna=lambda wc: expand(
                f"{BQC}/polished-bins/{{bin}}.trna.txt",
                sample=wc.sample, assembler=wc.assembler, bin=get_bin_ids(wc),
            ),
            after_checkm2=rules.meth_checkm2_predict.output[0],
            after_gunc=rules.meth_gunc_run.output[0],
            after_passed=rules.meth_filter_quality_bins.output.passed_list,
            after_rrna=lambda wc: expand(
                f"{MBQC}/polished-bins/{{bin}}.rrna.gff",
                sample=wc.sample, assembler=wc.assembler, bin=get_meth_bin_ids(wc),
            ),
            after_trna=lambda wc: expand(
                f"{MBQC}/polished-bins/{{bin}}.trna.txt",
                sample=wc.sample, assembler=wc.assembler, bin=get_meth_bin_ids(wc),
            ),
        output:
            bins=f"{METH_PAIR}/comparison/bins.tsv",
            contigs=f"{METH_PAIR}/comparison/contig_decisions_summary.tsv",
        params:
            script=os.path.join(METH_SCRIPTS, "compare_bins.py"),
            before_qc=BQC,
            after_qc=MBQC,
            min_completeness=config["min_completeness"],
            max_contamination=config["max_contamination"],
            mimag_min_completeness=config["mimag_min_completeness"],
            mimag_max_contamination=config["mimag_max_contamination"],
            mimag_min_trna=config["mimag_min_trna"],
        conda:
            METH_ENV
        log:
            f"{METH_PAIR}/comparison/compare_bins.log",
        shell:
            """
            python {params.script} --sample {wildcards.sample} --assembler {wildcards.assembler} \
                --before-contig-bin {input.before_contig_bin} --after-contig-bin {input.after_contig_bin} \
                --decisions {input.decisions} --fai {input.fai} \
                --before-qc {params.before_qc} --after-qc {params.after_qc} \
                --min-completeness {params.min_completeness} --max-contamination {params.max_contamination} \
                --mimag-min-completeness {params.mimag_min_completeness} \
                --mimag-max-contamination {params.mimag_max_contamination} \
                --mimag-min-trna {params.mimag_min_trna} \
                --out-bins {output.bins} --out-contigs {output.contigs} > {log} 2>&1
            """

    rule methylation_compare_sample:
        """All assemblers of one sample in one table (header kept once)."""
        input:
            bins=expand(f"{METH}/{{{{sample}}}}/{{assembler}}/comparison/bins.tsv", assembler=ASSEMBLERS),
            contigs=expand(
                f"{METH}/{{{{sample}}}}/{{assembler}}/comparison/contig_decisions_summary.tsv", assembler=ASSEMBLERS
            ),
        output:
            bins=f"{METH}/{{sample}}/methylation_comparison.tsv",
            contigs=f"{METH}/{{sample}}/methylation_contig_summary.tsv",
        shell:
            """
            awk 'FNR==1 && NR!=1{{next}} 1' {input.bins} > {output.bins}
            awk 'FNR==1 && NR!=1{{next}} 1' {input.contigs} > {output.contigs}
            """

    # ------------- GTDB-Tk + genome summary on the refined bins (mirrors taxonomy.smk)

    rule meth_gtdbtk_classify:
        input:
            genome_dir=rules.meth_filter_quality_bins.output.finalbins,
            passed_list=rules.meth_filter_quality_bins.output.passed_list,
        output:
            result=directory(f"{METH_PAIR}/gtdbtk/gtdbtk-result"),
            taxa=f"{METH_PAIR}/gtdbtk/tmp.taxa",
        params:
            data_path=expand_path(config["gtdbtk_data_path"]),
            pplacer_cpus=config["gtdbtk_pplacer_cpus"],
        threads: config["threads"]
        conda:
            config["main_env"]
        log:
            f"{METH_PAIR}/gtdbtk/gtdbtk-result.log",
        shell:
            """
            if ! ls {input.genome_dir}/*.fasta >/dev/null 2>&1; then
                mkdir -p {output.result}
                : > {output.taxa}
                echo "No refined bins passed quality filtering; skipping GTDB-Tk." > {log}
                exit 0
            fi
            GTDBTK_DATA_PATH={params.data_path} gtdbtk classify_wf --genome_dir {input.genome_dir} -x fasta \
                --out_dir {output.result} --cpus {threads} --pplacer_cpus {params.pplacer_cpus} --skip_ani_screen > {log} 2>&1
            {{ cat {output.result}/classify/gtdbtk.*summary.tsv 2>/dev/null | grep -v '^user_genome' || true; }} \
                | awk -F"\\t" '{{print $1"\\t"$2}}' > {output.taxa}
            """

    rule meth_build_genome_summary:
        input:
            checkm2_report=rules.meth_checkm2_predict.output[0],
            rrna=lambda wc: expand(
                f"{MBQC}/polished-bins/{{bin}}.rrna.gff",
                sample=wc.sample, assembler=wc.assembler, bin=get_meth_bin_ids(wc),
            ),
            trna=lambda wc: expand(
                f"{MBQC}/polished-bins/{{bin}}.trna.txt",
                sample=wc.sample, assembler=wc.assembler, bin=get_meth_bin_ids(wc),
            ),
            passed_bins=rules.meth_filter_quality_bins.output.finalbins,
            passed_list=rules.meth_filter_quality_bins.output.passed_list,
            gunc_report=rules.meth_gunc_run.output[0],
            taxa=rules.meth_gtdbtk_classify.output.taxa,
            contigs_info=contigs_info_output,
            coverage=rules.contig_abundance.output[0],
        output:
            summary=f"{OUTDIR}/{{sample}}.{{assembler}}.methylation.ont.genome.summary",
            finalbins=directory(f"{OUTDIR}/Final-bins-methylation/{{sample}}/{{assembler}}"),
        params:
            mimag_min_completeness=config["mimag_min_completeness"],
            mimag_max_contamination=config["mimag_max_contamination"],
            mimag_min_trna=config["mimag_min_trna"],
        script:
            "../scripts/build_genome_summary.py"

    # ---------------------------------------------------------- targets

    def methylation_summary_targets():
        return [
            f"{OUTDIR}/{sample}.{assembler}.methylation.ont.genome.summary"
            for sample in METH_SAMPLES
            for assembler in ASSEMBLERS
        ]

    def methylation_targets():
        targets = [f"{METH}/modbase_models.{SHEET_STEM}.tsv"]
        for sample in METH_SAMPLES:
            targets.append(f"{METH}/{sample}/methylation_comparison.tsv")
            targets.append(f"{METH}/{sample}/methylation_contig_summary.tsv")
            for assembler in ASSEMBLERS:
                targets.append(f"{METH}/{sample}/{assembler}/BinQC/staging/passed_bins.list")
        return targets
