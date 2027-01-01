#!/usr/bin/env python3
"""Audit a new run's csv/ directory. Use --clones-only before clinical reporting."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "post_processing"))
from build_breast_cancer_clones import load_patient_data, parse_clone_genes
from build_breast_cancer_clone_proportions import stable_band
from build_breast_cancer_enhanced_observations import (
    DEFAULT_ASSIGNMENTS_NAME, DEFAULT_OUTPUT_NAME, DEFAULT_PROPORTIONS_NAME,
    GENOMIC_CHANGE_CODE, VAF_CODE, load_clone_vaf_map, medication_agreement, validate_clone_inputs,
)


def rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle)


def agreement(trend, baseline, previous, current):
    if trend is None:
        return "missing"
    if trend == "unknown":
        return "unknown"
    if trend == "stable":
        if baseline is None:
            return "baseline_hidden"
        low, high = stable_band(baseline)
        return "stable" if low - 1e-8 <= current <= high + 1e-8 else "outside_band"
    if trend not in {"increasing", "decreasing"}:
        raise ValueError(f"Unknown trend label {trend!r}")
    if current == previous:
        return "unchanged"
    return "agrees" if (current > previous) == (trend == "increasing") else "opposite"


def clinical_values(folder, patients, selections, expected, clone_ids, threshold, counts):
    assignments = {}
    visible_genes = {key[:2] for key in expected}
    for row in rows(folder / DEFAULT_ASSIGNMENTS_NAME):
        key = row["patient_id"], row["gene"]
        draw = selections[key]
        if key in assignments or any(row[k] != v for k, v in vars(draw).items()):
            raise ValueError(f"Duplicate assignment or selection mismatch for {key}")
        source = row["variant_source"]
        if source not in {"driver", "non_disruptive", "civic"} or row["clone_id"] != clone_ids[key]:
            raise ValueError(f"Incorrect variant source or clone for {key}")
        matched = row["matched_drugs"]
        pid, gene = key
        patient = patients[pid]
        latest = max(patient["trend_dates"])
        effective = patient["gene_trends"][gene][latest]
        if (row["trend_released"] != ("yes" if draw.released else "no")
                or row["proposed_latest_trend"] != patient["proposed_trends"][gene][latest]
                or row["effective_latest_trend"] != effective):
            raise ValueError(f"Incorrect response metadata for {key}")
        if source == "civic" and effective not in ("increasing", "decreasing"):
            raise ValueError(f"CIViC assignment without a directional trend for {key}")
        if (source == "civic") != bool(matched):
            raise ValueError(f"Invalid evidence for {key}")
        group = medication_agreement(draw, source, matched)
        if group != row["group_agreement"] or float(row["reporting_threshold_pct"]) != threshold:
            raise ValueError(f"Invalid group agreement or reporting threshold for {key}")
        status = "reported" if key in visible_genes else "below_reporting_threshold"
        if row["clinical_status"] != status:
            raise ValueError(f"Incorrect reporting status for {key}")
        counts["medication_matches"][group] += 1
        counts["variant_sources"][f"{draw.gene_selection_source}_{source}"] += 1
        assignments[key] = row["genomic_change"]
    if assignments.keys() != selections.keys():
        raise ValueError("Driver assignments do not cover every clone gene")

    fractions = {}
    variants = set()
    for row in rows(folder / DEFAULT_OUTPUT_NAME):
        if " mutation found - " not in row["DESCRIPTION"]:
            continue
        gene = row["DESCRIPTION"].split(" mutation found - ")[0]
        key = row["PATIENT"], gene, row["DATE"]
        if row["CODE"] == VAF_CODE:
            if key in fractions:
                raise ValueError(f"Duplicate reported fraction for {key}")
            fractions[key] = round(float(row["VALUE"]) * 100, 2)
        elif row["CODE"] == GENOMIC_CHANGE_CODE:
            if key in variants or assignments[key[:2]] != row["VALUE"]:
                raise ValueError(f"Duplicate or inconsistent clinical allele for {key}")
            variants.add(key)
    if fractions.keys() != variants or variants != expected:
        raise ValueError("Reported genes/dates disagree with the raw reporting threshold")
    return fractions


def audit(folder: Path, clinical=True, threshold=5.0):
    patients = load_patient_data(folder / "observations.csv")
    counts = defaultdict(Counter)
    selections = {}
    for pid, patient in patients.items():
        if not patient["selections"]:
            counts["patients"]["no_exported_baseline"] += 1
        elif not patient["trend_dates"]:
            counts["patients"]["no_follow_up"] += 1
        else:
            counts["patients"]["with_clones"] += 1
            for gene, draw in patient["selections"].items():
                selections[pid, gene] = draw
                counts["assignments"][draw.gene_selection_source] += 1

    path = folder / DEFAULT_PROPORTIONS_NAME
    validate_clone_inputs(path, patients, selections)
    clones = defaultdict(dict)
    for row in rows(path):
        pid, cid = row["patient_id"], row["clone_id"]
        parent = row["parent_clone_id"]
        founding = row["clone_type"] == "founding"
        if (cid in clones[pid] or (parent and parent not in clones[pid])
                or founding != (not clones[pid]) or founding != (not parent)):
            raise ValueError(f"Invalid clone lineage for {pid}, {cid}")
        genes = parse_clone_genes(row["genes"])
        if len(genes) != int(row["gene_count"]):
            raise ValueError(f"Wrong gene count for {pid}, {cid}")
        values = {row[f"t{i}_date"]: float(row[f"t{i}_vaf_pct"]) for i in range(3)
                  if row[f"t{i}_date"]}
        clones[pid][cid] = genes, values

    expected = set()
    clone_ids = {}
    for pid, group in clones.items():
        for cid, (genes, _) in group.items():
            for gene in genes:
                clone_ids[pid, gene] = cid
        for date in next(iter(group.values()))[1]:
            values = [(genes, v[date]) for genes, v in group.values()]
            if any(not 0 <= v <= 100 for _, v in values) or round(sum(v for _, v in values), 2) != 100:
                raise ValueError(f"Invalid clone shares for {pid}, {date}")
            expected.update((pid, gene, date) for genes, v in values if v >= threshold
                            for gene in genes)
    if clinical:
        reported = clinical_values(folder, patients, selections, expected, clone_ids, threshold, counts)
        planned, adjustments = load_clone_vaf_map(path, threshold, patients)
        counts["reporting"]["redirected_clone_visits"] = adjustments["redirected_clone_visits"]
    failures = []
    releases = []
    reporting_flags = []
    association_differences = []
    for pid, group in clones.items():
        patient = patients[pid]
        patient_results = set()
        single = len(group) == 1
        if single:
            counts["patients"]["single_clone"] += 1
        if clinical:
            for date in next(iter(group.values()))[1]:
                total = 0
                for genes, values in group.values():
                    if values[date] < threshold:
                        continue
                    shares = {reported[pid, gene, date] for gene in genes}
                    if len(shares) != 1:
                        raise ValueError(f"Different shares in one clone for {pid}, {date}")
                    displayed = shares.pop()
                    total += displayed
                    if displayed < values[date] or displayed != planned[pid][date][genes[0]]:
                        raise ValueError(f"Invalid redistribution for {pid}, {date}")
                if total and round(total, 2) != 100:
                    raise ValueError(f"Reported fractions do not sum to 100 for {pid}, {date}")
        for cid, (genes, values) in group.items():
            dates = sorted(values)
            clone_visits = set()
            for gene in genes:
                draw = selections[pid, gene]
                if draw.released:
                    counts["released_genes"][gene] += 1
                    proposed = patient["proposed_trends"][gene]
                    actual = {}
                    for earlier, later in zip(dates, dates[1:]):
                        difference = values[later] - values[earlier]
                        actual[later] = ("increasing" if difference > 0 else
                                         "decreasing" if difference < 0 else "unchanged")
                        counts["released_vs_proposed"][agreement(
                            proposed[later], values[dates[0]], values[earlier], values[later])] += 1
                    releases.append({
                        "patient_id": pid, "gene": gene, "clone_id": cid,
                        "reason": draw.release_reason,
                        "proposed": proposed,
                        "effective": patient["gene_trends"][gene],
                        "actual_direction": actual,
                        "shares": values,
                    })
                    continue
                labels = patient["gene_trends"].get(gene, {})
                for i, date in enumerate(dates[1:], 1):
                    trend = labels.get(date)
                    # The original draw and the response rules at a visit can
                    # refer to different therapies. Neither rewrites the other.
                    if ((draw.association == "resistance" and trend == "decreasing")
                            or (draw.association == "sensitivity" and trend == "increasing")):
                        counts["association_differences"][gene] += 1
                        association_differences.append({
                            "patient_id": pid, "gene": gene, "date": date,
                            "treatment_group": draw.treatment_group,
                            "association": draw.association, "trend": trend,
                        })
                    raw = agreement(trend, values[dates[0]], values[dates[i-1]], values[date])
                    if single and trend in ("increasing", "decreasing"):
                        raw = "single_clone"
                    counts["gene_visits"][raw] += 1
                    counts[draw.gene_selection_source + "_gene_visits"][raw] += 1
                    patient_results.add(raw)
                    clone_visits.add((date, raw))
                    counts[f"t{i}"][raw] += 1
                    if raw in ("missing", "opposite", "unchanged", "outside_band"):
                        failures.append((pid, cid, gene, date, raw))
                    if i == len(dates)-1 and trend in ("increasing", "decreasing"):
                        result = agreement(trend, values[dates[0]], values[dates[0]], values[date])
                        counts["baseline_to_final"]["single_clone" if single else result] += 1
                    if clinical:
                        base, prev, now = (reported.get((pid, gene, d))
                                           for d in (dates[0], dates[i-1], date))
                        if prev is None or now is None:
                            status = ("both_hidden" if prev is None and now is None
                                      else "threshold_crossing")
                        elif raw == "single_clone":
                            status = raw
                        else:
                            status = agreement(trend, base, prev, now)
                        counts["clinical_gene_visits"][status] += 1
                        counts["clinical_" + draw.gene_selection_source + "_gene_visits"][status] += 1
                        if status in ("opposite", "unchanged", "outside_band"):
                            # The raw comparison must pass. Only verified effects
                            # of redistributing hidden shares are reporting flags.
                            reference = dates[0] if trend == "stable" else dates[i-1]
                            if raw in ("agrees", "stable") and (
                                    reported[pid, gene, reference] != values[reference]
                                    or now != values[date]):
                                reporting_flags.append({
                                    "patient_id": pid, "clone_id": cid, "gene": gene,
                                    "date": date, "trend": trend, "result": status,
                                    "raw": [values[reference], values[date]],
                                    "reported": [reported[pid, gene, reference], now],
                                })
                            else:
                                failures.append((pid, cid, gene, date, "reported_" + status))
            for _, result in clone_visits:
                counts["clone_visits_by_result"][result] += 1
        counts["patients_by_result"].update(patient_results)
    counts["patients"]["with_release"] = len({r["patient_id"] for r in releases})
    counts["patients"]["reporting_flags"] = len({r["patient_id"] for r in reporting_flags})
    return {"counts": dict(counts), "failures": failures,
            "releases": releases, "reporting_flags": reporting_flags,
            "association_differences": association_differences}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="CSV directory from one run")
    parser.add_argument("--clones-only", action="store_true")
    parser.add_argument("--threshold", type=float, default=5.0)
    args = parser.parse_args()
    report = audit(args.folder, not args.clones_only, args.threshold)
    print(json.dumps(report, indent=2))
    sys.exit(1 if report["failures"] else 0)
