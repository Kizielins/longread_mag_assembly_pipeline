#!/usr/bin/env python3
"""Before/after comparison of methylation-aware bin refinement, for one
(sample, assembler).

"Before" = DAS_Tool's refined bins and their 04-BinQC results.
"After"  = EpiRefine's new_contig_bin.tsv and 07-Methylation/.../BinQC results.

Outputs
  --out-bins     one row per bin: contigs/bp before and after, contigs
                 removed/added, CheckM2 completeness/contamination, GUNC
                 pass/fail, MIMAG tier, final-MAG status, before vs after.
  --out-contigs  EpiRefine's per-contig decisions summarised: removed
                 (contaminant), moved, added (included), mixed, no call
                 (low_coverage, too_short, no_methylation_evidence, or not
                 in the decisions file), each as contigs and bp, with
                 fractions of the whole assembly; then every raw status.

The column names of contig_decisions.tsv are found by name (contig, status);
if they are missing the script fails and prints the header it found.
"""

import argparse
import csv
import glob
import os
import sys

REMOVED = {"contaminant"}
MOVED = {"moved"}
ADDED = {"included"}
MIXED = {"mixed"}
NO_CALL = {"low_coverage", "too_short", "no_methylation_evidence"}


def read_fai(path):
    lengths = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                lengths[f[0]] = int(f[1])
    return lengths


def read_contig_bin(path, lengths):
    c2b = {}
    with open(path) as fh:
        for i, line in enumerate(fh):
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or not f[0] or not f[1].strip():
                continue
            if f[0] not in lengths and i == 0:
                continue  # header row
            c2b[f[0]] = f[1].strip()
    return c2b


def bins_of(c2b):
    out = {}
    for contig, b in c2b.items():
        out.setdefault(b, set()).add(contig)
    return out


def read_checkm2(staging):
    res = {}
    path = os.path.join(staging, "checkm2-result", "quality_report.tsv")
    if not os.path.exists(path):
        return res
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            res[row["Name"]] = (row.get("Completeness", "NA"), row.get("Contamination", "NA"))
    return res


def read_gunc(staging):
    res = {}
    for path in glob.glob(os.path.join(staging, "gunc-result", "*maxCSS_level.tsv")):
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                bin_id = row["genome"].removesuffix(".fasta")
                res[bin_id] = "pass" if row["pass.GUNC"].strip().lower() == "true" else "fail"
    return res


def read_passed(staging):
    path = os.path.join(staging, "passed_bins.list")
    if not os.path.exists(path):
        return set()
    with open(path) as fh:
        return {line.strip() for line in fh if line.strip()}


def rrna_ok(staging, bin_id):
    path = os.path.join(staging, "polished-bins", f"{bin_id}.rrna.gff")
    if not os.path.exists(path):
        return False
    with open(path) as fh:
        content = fh.read()
    return all(t in content for t in ("5S_rRNA", "16S_rRNA", "23S_rRNA"))


def trna_count(staging, bin_id):
    """Same counting as build_genome_summary.py: skip Undet/Sup and pseudo."""
    path = os.path.join(staging, "polished-bins", f"{bin_id}.trna.txt")
    if not os.path.exists(path):
        return 0
    with open(path) as fh:
        lines = fh.readlines()
    count = 0
    for line in lines[3:]:
        fields = line.split()
        if len(fields) < 5:
            continue
        note = fields[9] if len(fields) > 9 else ""
        if fields[4] in ("Undet", "Sup") or "pseudo" in note.lower():
            continue
        count += 1
    return count


def mimag_tier(args, staging, bin_id, compl, contam):
    try:
        compl, contam = float(compl), float(contam)
    except (TypeError, ValueError):
        return "NA"
    if contam > args.max_contamination:  # same cutoff as filter_checkm2_bins (<= passes)
        return "none"
    if (
        compl > args.mimag_min_completeness
        and contam < args.mimag_max_contamination
        and rrna_ok(staging, bin_id)
        and trna_count(staging, bin_id) >= args.mimag_min_trna
    ):
        return "HQ"
    if compl >= args.min_completeness:
        return "MQ"
    return "LQ"


def find_col(header, candidates, path):
    lower = {h.strip().lower(): i for i, h in enumerate(header)}
    for c in candidates:
        if c in lower:
            return lower[c]
    sys.exit(f"ERROR: none of {candidates} in the header of {path}: {header}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("sample", "assembler", "before-contig-bin", "after-contig-bin", "decisions", "fai",
              "before-qc", "after-qc", "out-bins", "out-contigs"):
        ap.add_argument(f"--{a}", required=True)
    for a in ("min-completeness", "max-contamination", "mimag-min-completeness", "mimag-max-contamination"):
        ap.add_argument(f"--{a}", type=float, required=True)
    ap.add_argument("--mimag-min-trna", type=int, required=True)
    args = ap.parse_args()

    lengths = read_fai(args.fai)
    total_contigs, total_bp = len(lengths), sum(lengths.values())

    before = bins_of(read_contig_bin(args.before_contig_bin, lengths))
    after = bins_of(read_contig_bin(args.after_contig_bin, lengths))
    qc = {
        "before": (args.before_qc, read_checkm2(args.before_qc), read_gunc(args.before_qc), read_passed(args.before_qc)),
        "after": (args.after_qc, read_checkm2(args.after_qc), read_gunc(args.after_qc), read_passed(args.after_qc)),
    }

    def side(which, bin_id, present):
        staging, checkm2, gunc, passed = qc[which]
        if not present:
            return ["NA", "NA", "NA", "NA", "NA"]
        compl, contam = checkm2.get(bin_id, ("NA", "NA"))
        return [
            compl,
            contam,
            gunc.get(bin_id, "not_run_failed_checkm2"),  # GUNC only gets CheckM2-passed bins
            mimag_tier(args, staging, bin_id, compl, contam),
            "Y" if bin_id in passed else "N",
        ]

    def sort_key(b):
        try:
            return (0, int(b.split(".")[-1]), b)
        except ValueError:
            return (1, 0, b)

    header = [
        "Sample", "Assembler", "BinID", "Change",
        "Contigs_before", "Contigs_after", "Bp_before", "Bp_after",
        "Contigs_removed", "Contigs_added",
        "Completeness_before", "Contamination_before", "GUNC_before", "MIMAG_before", "FinalMAG_before",
        "Completeness_after", "Contamination_after", "GUNC_after", "MIMAG_after", "FinalMAG_after",
    ]
    rows = []
    for bin_id in sorted(set(before) | set(after), key=sort_key):
        b, a = before.get(bin_id, set()), after.get(bin_id, set())
        if not b:
            change = "new"
        elif not a:
            change = "emptied"
        elif a == b:
            change = "unchanged"
        else:
            change = "changed"
        rows.append(
            [args.sample, args.assembler, bin_id, change,
             len(b), len(a), sum(lengths.get(c, 0) for c in b), sum(lengths.get(c, 0) for c in a),
             len(b - a), len(a - b)]
            + side("before", bin_id, bool(b))
            + side("after", bin_id, bool(a))
        )

    os.makedirs(os.path.dirname(os.path.abspath(args.out_bins)), exist_ok=True)
    with open(args.out_bins, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    # ---- EpiRefine per-contig decisions
    status_of = {}
    note = ""
    if os.path.getsize(args.decisions) == 0:
        note = "epirefine_skipped"
    else:
        with open(args.decisions) as fh:
            reader = csv.reader(fh, delimiter="\t")
            dheader = next(reader)
            ci = find_col(dheader, ["contig", "contig_id", "contig_name"], args.decisions)
            si = find_col(dheader, ["status", "decision"], args.decisions)
            for row in reader:
                if len(row) > max(ci, si):
                    status_of[row[ci]] = row[si].strip()

    def metric(name, contigs):
        n = len(contigs)
        bp = sum(lengths.get(c, 0) for c in contigs)
        return [args.sample, args.assembler, name, n, bp,
                f"{n / total_contigs:.4f}" if total_contigs else "NA",
                f"{bp / total_bp:.4f}" if total_bp else "NA", note]

    def with_status(states):
        return [c for c, s in status_of.items() if s in states]

    not_in_decisions = [c for c in lengths if c not in status_of] if status_of else list(lengths)
    out = [
        metric("assembly_total", list(lengths)),
        metric("removed (contaminant)", with_status(REMOVED)),
        metric("moved", with_status(MOVED)),
        metric("added (included)", with_status(ADDED)),
        metric("mixed", with_status(MIXED)),
        metric("no_call (low_coverage+too_short+no_methylation_evidence+not_in_decisions)",
               with_status(NO_CALL) + not_in_decisions),
        metric("not_in_decisions", not_in_decisions),
    ]
    for s in sorted(set(status_of.values())):
        out.append(metric(f"status:{s}", with_status({s})))
    unknown = sorted(set(status_of.values()) - REMOVED - MOVED - ADDED - MIXED - NO_CALL
                     - {"kept", "unbinned", "redundant", "sole_contig_of_bin"})
    if unknown:
        print(f"WARNING: statuses not mapped to a category: {unknown}", file=sys.stderr)

    with open(args.out_contigs, "w") as fh:
        fh.write("Sample\tAssembler\tMetric\tN_contigs\tBp\tFrac_contigs\tFrac_bp\tNote\n")
        for r in out:
            fh.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
