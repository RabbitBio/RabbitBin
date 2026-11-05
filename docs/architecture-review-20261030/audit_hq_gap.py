#!/usr/bin/env python3
"""Audit existing historical bins; never train, select parameters, or run binning.

The output is a diagnosis of frozen memberships, not a predicted gain from a
proposed intervention. Completeness denominators include all gold contigs.
"""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path


def read_gold(path):
    gold, sizes = {}, Counter()
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith(("@", "#")):
                continue
            contig, genome, _, length = line.rstrip().split("\t")[:4]
            if contig in gold:
                raise ValueError(f"Duplicate gold contig: {contig}")
            gold[contig] = genome, int(length)
            sizes[genome] += int(length)
    return gold, sizes


def evaluate(path, contig_column, bin_column, gold, sizes):
    counts, seen = defaultdict(Counter), set()
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            contig = row[contig_column]
            if contig in seen:
                raise ValueError(f"Duplicate predicted contig: {contig}")
            seen.add(contig)
            genome, length = gold[contig]  # Fail on unlabelled predictions.
            counts[row[bin_column]][genome] += length
    counts = {b: c for b, c in counts.items() if sum(c.values()) >= 200_000}
    hq = defaultdict(list)
    near_hq = 0
    for bin_id, by_genome in counts.items():
        genome, true_bp = max(by_genome.items(), key=lambda x: (x[1], x[0]))
        purity = true_bp / sum(by_genome.values())
        completeness = true_bp / sizes[genome]
        if purity > 0.95 and completeness > 0.90:
            hq[genome].append(bin_id)
        if purity > 0.95 and 0.80 <= completeness <= 0.90:
            near_hq += 1
    return hq, counts, near_hq


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--gold-root", type=Path, default=Path("/home/bigssd/zt/runs/cami2_benchmark"))
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("hq_gap_audit.json"))
    args = parser.parse_args()
    root = args.workspace
    identity_path = root / "rabbitbin_handoff_20260925_200519/environment/input_identity.json"
    identities = {row["dataset"]: row for row in json.loads(identity_path.read_text())}
    results = []
    for dataset in ("marine", "plant_associated", "strain_madness"):
        paths = {
            "gold": args.gold_root / dataset / "prep/gold_len.binning",
            "rabbit_members": root / "paper_main_286_84_33" / dataset / "out.members.tsv",
            "metacat_members": root / "MetaCAT/benchmark_cami2/runs_from_bam" / dataset / "metacat.mapping",
        }
        inputs = {name: {"path": str(path.resolve()), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                  for name, path in paths.items()}
        if inputs["gold"]["sha256"] != identities[dataset]["gold_sha256"]:
            raise ValueError(f"Gold differs from historical identity: {dataset}")
        gold, sizes = read_gold(paths["gold"])
        rh, rc, near = evaluate(paths["rabbit_members"], "SequenceName", "BinNum", gold, sizes)
        mh, _, _ = evaluate(paths["metacat_members"], "Sequence ID", "Cluster ID", gold, sizes)
        best = {}
        for bin_id, counts in rc.items():
            for genome, true_bp in counts.items():
                if genome not in best or true_bp > best[genome][1]:
                    best[genome] = bin_id, true_bp
        failures, pure_completeness = Counter(), Counter()
        for genome in sorted(set(mh) - set(rh)):
            if genome not in best:
                failures["no_evaluated_bin"] += 1
                continue
            bin_id, true_bp = best[genome]
            purity = true_bp / sum(rc[bin_id].values())
            completeness = true_bp / sizes[genome]
            if purity > 0.95:
                failures["purity_pass_completeness_fail"] += 1
                band = "80_to_90" if completeness >= 0.80 else "70_to_80" if completeness >= 0.70 else "below_70"
                pure_completeness[band] += 1
            elif completeness > 0.90:
                failures["completeness_pass_purity_fail"] += 1
            else:
                failures["both_fail"] += 1
        row = {
            "dataset": dataset,
            "rabbit_hq": sum(map(len, rh.values())),
            "metacat_hq": sum(map(len, mh.values())),
            "rabbit_hq_genomes": len(rh), "metacat_hq_genomes": len(mh),
            "metacat_only_hq_genomes": len(set(mh) - set(rh)),
            "rabbit_only_hq_genomes": len(set(rh) - set(mh)),
            "metacat_only_best_rabbit_bin_failure": dict(failures),
            "metacat_only_pure_incomplete_completeness_percent": dict(pure_completeness),
            "all_rabbit_pure_80_to_90_complete_bins": near,
            "inputs": inputs,
        }
        results.append(row)
        print(dataset, "HQ", row["rabbit_hq"], row["metacat_hq"], "MetaCAT-only", dict(failures), flush=True)
    output = {
        "date": "2026-10-30",
        "scope": "Read-only diagnosis of historical memberships; no new binning or model training.",
        "protocol": "Gold-bp purity >0.95, completeness >0.90, predicted bin >=200000 bp; all gold contigs in completeness denominators. Best Rabbit bin per genome maximizes true bp among evaluated bins. Diagnostic categories are not intervention gain estimates.",
        "datasets": results,
    }
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
