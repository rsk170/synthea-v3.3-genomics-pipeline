#!/usr/bin/env python3
"""Create a clone-aware breast-cancer observations file with variant detail rows.

The script joins breast_cancer_clone_proportions.csv, observations.csv and
breast_cancer_gene_selection.csv, drops genes whose clone fraction is below
the reporting threshold at a given sequencing timepoint, and
rewrites the remaining genomic sequencing content into standardized observation
groups per variant.

Non-genomic observations are kept unchanged.

Genomic sequencing rows are normalized into one group per retained variant using:
- the selected MAF row for that patient-gene
- the post-threshold renormalized clone prevalence for that patient-gene at that
  sequencing timepoint

Each group reuses the original DATE, PATIENT, and ENCOUNTER values.

The threshold only decides what is reported clinically. Every driver gene of every
clone also gets an exact variant in a separate driver-assignment table, including
drivers that stay below the threshold and never appear in the observations.

Both draw types can use CIViC unless a conflict released the gene. When several variants of a gene are
possible, each one is weighted by the number of ICGC breast tumours that carry it.

All variants are reported on hg38: the variant files come from
convert_variants_to_hg38.py, and hg19 files are refused.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import random
import re
import sys
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

from convert_variants_to_hg38 import (
    ASSEMBLY,
    DEFAULT_OUTPUT as DEFAULT_ICGC_MAF,
    HGVS,
    VCF_FIELDS,
    open_text,
)
from breast_cancer_gene_selection import FIELDS as SELECTION_FIELDS, Selection
from build_breast_cancer_clone_proportions import stable_band
from build_breast_cancer_clones import (
    build_clone_rows,
    load_patient_data,
    GENETIC_ASSESSMENT_DESCRIPTION,
    extract_baseline_gene,
    extract_trend_gene,
    parse_clone_genes,
    POST_TREATMENT_PREFIX,
)


DEFAULT_PROPORTIONS_NAME = "breast_cancer_clone_proportions.csv"
DEFAULT_OUTPUT_NAME = "observations_pruned_by_clone_vaf.csv"
DEFAULT_ASSIGNMENTS_NAME = "breast_cancer_driver_assignments.csv"
DEFAULT_CIVIC_DRIVER_VARIANTS_NAME = "civic_breast_cancer_driver_variants_hg38.csv"
DEFAULT_DRIVER_VARIANTS_NAME = "breast_cancer_driver_variants_hg38.csv"
DEFAULT_NON_DISRUPTIVE_VARIANTS_NAME = "breast_cancer_non_disruptive_variants_hg38.csv"
DEFAULT_MEDICATIONS_NAME = "medications.csv"
CIVIC_TREND_TO_TYPE = {"decreasing": "sensitivity", "increasing": "resistance"}
# RxNorm products in breast_cancer/hormonetherapy_breast.json.
TDM1 = "Ado-trastuzumab emtansine"
HER2_DRUG_RXNORM_CODES = {
    "2119714": "Trastuzumab",  # With hyaluronidase
    "1658084": TDM1,
    "672149": "Lapatinib",
    "1940648": "Neratinib",
}
# Resolve conjugates before looking for the embedded name "trastuzumab".
TRASTUZUMAB_CONJUGATES = {
    TDM1: re.compile(
        r"\b(?:ado\W+trastuzumab(?:\W+emtansine)?|trastuzumab\W+emtansine|t\W*dm\W*1|kadcyla)\b"
    ),
    "Trastuzumab deruxtecan": re.compile(
        r"\b(?:(?:fam\W+)?trastuzumab\W+deruxtecan(?:\W+nxki)?|t\W*dxd|enhertu)\b"
    ),
}
CIVIC_DRUG_ALIASES = {
    "doxorubicin": "Doxorubicin",
    "fulvestrant": "Fulvestrant",
    "lapatinib": "Lapatinib",
    "neratinib": "Neratinib",
    "palbociclib": "Palbociclib",
    "tamoxifen": "Tamoxifen",
    "trastuzumab": "Trastuzumab",
}

DRUG_GROUPS = {
    "Doxorubicin": "chemo",
    "Fulvestrant": "endocrine",
    "Tamoxifen": "endocrine",
    "Lapatinib": "her2",
    "Neratinib": "her2",
    "Trastuzumab": "her2",
    TDM1: "her2",
    "Trastuzumab deruxtecan": "her2",
    "Palbociclib": "cdk46",
}

GENE_CODE = "48018-6"
GENE_DESCRIPTION = "Gene studied [ID]"
GENOMIC_CHANGE_CODE = "81290-9"
GENOMIC_CHANGE_DESCRIPTION = "Genomic DNA change (gHGVS)"
LOCAL_VARIANT_CLASS_CODE = "83005-9"
LOCAL_VARIANT_CLASS_DESCRIPTION = "Variant classification"
VARIANT_TYPE_CODE = "48019-4"
VARIANT_TYPE_DESCRIPTION = "DNA change type"
VAF_CODE = "81258-6"
VAF_DESCRIPTION = "Estimated clonal prevalence [NFr]"
CLONAL_ROLE_CODE = "CLONAL_ROLE"
CLONAL_ROLE_DESCRIPTION_SUFFIX = " - clonal role"
FOUNDING_ROLE_VALUE = "founding"
SUBCLONAL_ROLE_VALUE = "subclonal"

ASSIGNMENT_FIELDS = [
    "patient_id",
    "clone_id",
    "gene",
    "genomic_change",
    "variant_classification",
    "variant_source",
    "max_clone_prevalence_pct",
    "reporting_threshold_pct",
    "clinical_status",
    *SELECTION_FIELDS,
    "trend_released",
    "release_reason",
    "proposed_latest_trend",
    "effective_latest_trend",
    "matched_drugs",
    "group_agreement",
]
# Extra observation columns, filled only on the genomic DNA change rows. The alleles are
# written as in a VCF file, where an insertion or deletion includes the base before it.
VARIANT_FIELDS = [
    "genome_assembly",
    "chromosome",
    "position",
    "reference_allele",
    "alternate_allele",
    "sample_id",
]
TUMOUR_COUNT = "icgc_breast_tumours"
REPORTED = "reported"
BELOW_THRESHOLD = "below_reporting_threshold"
NOT_OBSERVED = "above_threshold_without_observation"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Create a copy of observations.csv where breast-cancer sequencing rows "
            "are replaced by standardized variant observation groups."
        )
    )
    parser.add_argument(
        "--clone-proportions",
        type=Path,
        help=(
            "Path to breast_cancer_clone_proportions.csv. Defaults to the newest "
            "output_runs/*/csv/breast_cancer_clone_proportions.csv."
        ),
    )
    parser.add_argument(
        "--observations",
        type=Path,
        help=(
            "Path to observations.csv. Defaults to observations.csv in the same "
            "directory as the clone proportions file."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        help=(
            "Output CSV path. Defaults to observations_pruned_by_clone_vaf.csv in "
            "the same directory as the input observations.csv."
        ),
    )
    parser.add_argument(
        "--driver-assignments",
        type=Path,
        help=(
            "Output CSV with the exact variant of every clone driver, reported or not. "
            f"Defaults to {DEFAULT_ASSIGNMENTS_NAME} next to the output observations."
        ),
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=5.0,
        help="Drop genes at any timepoint with clone VAF below this percentage. Default: 5.0",
    )
    parser.add_argument(
        "--civic-driver-variants",
        type=Path,
        help=(
            "Path to civic_breast_cancer_driver_variants_hg38.csv. Defaults to "
            "scripts/post_processing/resources/civic_breast_cancer_driver_variants_hg38.csv."
        ),
    )
    parser.add_argument(
        "--driver-variants",
        type=Path,
        help=(
            "Path to breast_cancer_driver_variants_hg38.csv. Defaults to "
            "scripts/post_processing/resources/breast_cancer_driver_variants_hg38.csv."
        ),
    )
    parser.add_argument(
        "--medications",
        type=Path,
        help=(
            "Path to medications.csv. Defaults to medications.csv in the same "
            "directory as the input observations.csv."
        ),
    )
    parser.add_argument(
        "--non-disruptive-variants",
        type=Path,
        help=(
            "Path to breast_cancer_non_disruptive_variants_hg38.csv. Defaults to "
            "scripts/post_processing/resources/breast_cancer_non_disruptive_variants_hg38.csv."
        ),
    )
    parser.add_argument(
        "--icgc-maf",
        type=Path,
        default=DEFAULT_ICGC_MAF,
        help=(
            "Path to the hg38 ICGC MAF used to count how many breast tumours carry each "
            "variant. Defaults to "
            "scripts/post_processing/resources/icgc_breast_cancer_variants_hg38.maf.gz."
        ),
    )
    return parser.parse_args()


def newest_clone_proportions_csv(repo_root: Path) -> Path:
    candidates = sorted(
        repo_root.glob(f"output_runs/*/csv/{DEFAULT_PROPORTIONS_NAME}"),
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )
    if not candidates:
        raise FileNotFoundError(f"No {DEFAULT_PROPORTIONS_NAME} found under output_runs/*/csv/")
    return candidates[0]


def is_genomic_source_row(row: dict[str, str]) -> bool:
    description = row["DESCRIPTION"].strip()
    return description == GENETIC_ASSESSMENT_DESCRIPTION or description.startswith(POST_TREATMENT_PREFIX)


def source_row_to_gene(row: dict[str, str]) -> str | None:
    description = row["DESCRIPTION"].strip()
    if description == GENETIC_ASSESSMENT_DESCRIPTION:
        return extract_baseline_gene(row["VALUE"].strip())
    return extract_trend_gene(description)


def load_low_vaf_targets(
    clone_proportions_path: Path, threshold: float
) -> tuple[dict[str, set[str]], dict[str, dict[str, set[str]]], Counter]:
    baseline_genes_to_remove: dict[str, set[str]] = defaultdict(set)
    dated_genes_to_remove: dict[str, dict[str, set[str]]] = defaultdict(
        lambda: defaultdict(set)
    )
    stats = Counter()

    with clone_proportions_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            patient_id = row["patient_id"].strip()
            genes = parse_clone_genes(row["genes"])
            if not genes:
                continue

            for label in ("t0", "t1", "t2"):
                date = row[f"{label}_date"].strip()
                value = row[f"{label}_vaf_pct"].strip()
                if not date or not value:
                    continue

                try:
                    vaf = float(value)
                except ValueError:
                    continue

                if vaf >= threshold:
                    continue

                stats[f"{label}_clone_rows_below_threshold"] += 1
                stats[f"{label}_genes_marked_for_removal"] += len(genes)
                if label == "t0":
                    baseline_genes_to_remove[patient_id].update(genes)
                else:
                    dated_genes_to_remove[patient_id][date].update(genes)

    return baseline_genes_to_remove, dated_genes_to_remove, stats


def _visible_trends_hold(dates, fractions, trends):
    """Only compare visits where both required measurements were reported."""
    for previous, date in zip(dates, dates[1:]):
        trend = trends.get(date)
        if trend == "stable":
            previous = dates[0]
        if previous not in fractions or date not in fractions:
            continue
        earlier, now = fractions[previous], fractions[date]
        if trend == "increasing" and now <= earlier:
            return False
        if trend == "decreasing" and now >= earlier:
            return False
        if trend == "stable":
            low, high = stable_band(earlier)
            if not low - 1e-8 <= now <= high + 1e-8:
                return False
    return True


def protect_visible_trends(patient, timepoints, reported, stats):
    """Redistribute only the hidden share. A general gene can have a real trend."""
    dates = sorted(timepoints)
    if not dates or len(timepoints[dates[0]]) == 1:
        return
    raw = defaultdict(dict)
    for date, records in timepoints.items():
        for genes, share in records:
            if genes[0] in reported[date]:
                raw[tuple(genes)][date] = share

    trends = {genes: [patient["gene_trends"].get(g, {}) for g in genes] for genes in raw}
    active = {genes for genes, labels in trends.items()
              if any(v != "unknown" for label in labels for v in label.values())}
    # Prefer genuinely unconstrained general clones. A clone with a response
    # can receive a transfer only if its own visible comparisons still pass.
    free = {genes for genes in raw if genes not in active
            and all(patient["selections"][g].general for g in genes)}
    recipients = sorted(free) + sorted(active)

    def shown(genes):
        return {date: reported[date][genes[0]] for date in raw[genes]}

    def valid(genes, values):
        return all(_visible_trends_hold(dates, values, label) for label in trends[genes])

    def repair(genes, current):
        # Try the fewest visits first. Check each recipient across all visits
        # before committing the transfers, including when it receives two.
        choices = {}
        for date in dates:
            if date in current and current[date] > raw[genes][date]:
                targets = [g for g in recipients if g != genes and date in raw[g]]
                if targets:
                    choices[date] = targets
        for size in range(1, len(choices) + 1):
            for subset in combinations(choices, size):
                restored = {**current, **{d: raw[genes][d] for d in subset}}
                if not valid(genes, restored):
                    continue
                for targets in product(*(choices[d] for d in subset)):
                    proposed = {g: shown(g) for g in targets}
                    for date, target in zip(subset, targets):
                        extra = current[date] - restored[date]
                        proposed[target][date] = round(proposed[target][date] + extra, 2)
                    if all(valid(g, values) for g, values in proposed.items()):
                        for date, target in zip(subset, targets):
                            for gene in genes:
                                reported[date][gene] = restored[date]
                            for gene in target:
                                reported[date][gene] = proposed[target][date]
                        stats["redirected_clone_visits"] += len(subset)
                        return

    for genes in sorted(active):
        current = shown(genes)
        if not valid(genes, current):
            repair(genes, current)
    for genes in active:
        if not valid(genes, shown(genes)):
            stats["unresolved_visible_trends"] += 1


def load_clone_vaf_map(
    clone_proportions_path: Path, threshold: float, patients: dict
) -> tuple[dict[str, dict[str, dict[str, float]]], Counter]:
    gene_vafs: dict[str, dict[str, dict[str, float]]] = defaultdict(lambda: defaultdict(dict))
    clone_vafs_by_timepoint: dict[str, dict[str, list[tuple[list[str], float]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    stats = Counter()

    with clone_proportions_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            patient_id = row["patient_id"].strip()
            genes = parse_clone_genes(row["genes"])
            if not genes:
                continue

            for label in ("t0", "t1", "t2"):
                date = row[f"{label}_date"].strip()
                value = row[f"{label}_vaf_pct"].strip()
                if not date or not value:
                    continue
                try:
                    vaf = float(value)
                except ValueError:
                    continue

                clone_vafs_by_timepoint[patient_id][date].append((genes, vaf))

    for patient_id, patient_timepoints in clone_vafs_by_timepoint.items():
        for date, clone_records in patient_timepoints.items():
            visible_records = [
                (genes, vaf) for genes, vaf in clone_records if vaf >= threshold
            ]
            if not visible_records:
                stats["timepoints_without_visible_clones"] += 1
                continue

            visible_total = sum(vaf for _, vaf in visible_records)
            redistribution = (100.0 - visible_total) / len(visible_records)
            adjusted_values = [vaf + redistribution for _, vaf in visible_records]
            rounded_values = [round(value, 2) for value in adjusted_values]

            # Match the two-decimal percentage precision used by the clone-proportion
            # file while keeping retained clone percentages summing to exactly 100.00.
            residual = round(100.0 - sum(rounded_values), 2)
            if residual:
                largest_index = max(
                    range(len(rounded_values)), key=lambda index: rounded_values[index]
                )
                rounded_values[largest_index] = round(
                    rounded_values[largest_index] + residual, 2
                )

            if abs(visible_total - 100.0) > 0.005:
                stats["timepoints_renormalized_after_threshold"] += 1
                stats["percentage_points_redistributed_x100"] += round(
                    (100.0 - visible_total) * 100
                )

            for (genes, _), adjusted_vaf in zip(visible_records, rounded_values):
                for gene in genes:
                    gene_vafs[patient_id][date][gene] = adjusted_vaf

        protect_visible_trends(patient=patients[patient_id], timepoints=patient_timepoints,
                               reported=gene_vafs[patient_id], stats=stats)

    return gene_vafs, stats


def load_founding_gene_map(clone_proportions_path: Path) -> dict[str, set[str]]:
    founding_genes: dict[str, set[str]] = defaultdict(set)

    with clone_proportions_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if row["clone_type"].strip() != "founding":
                continue
            patient_id = row["patient_id"].strip()
            founding_genes[patient_id].update(parse_clone_genes(row["genes"]))

    return founding_genes


def lookup_gene_vaf(
    row: dict[str, str],
    gene: str,
    gene_vafs: dict[str, dict[str, dict[str, float]]],
) -> float | None:
    patient_id = row["PATIENT"].strip()
    date = row["DATE"].strip()
    patient_vafs = gene_vafs.get(patient_id, {})
    # A later detection must never fill a missing baseline.
    return patient_vafs.get(date, {}).get(gene)


def row_should_be_removed(
    row: dict[str, str],
    baseline_genes_to_remove: dict[str, set[str]],
    dated_genes_to_remove: dict[str, dict[str, set[str]]],
) -> bool:
    patient_id = row["PATIENT"].strip()
    date = row["DATE"].strip()
    gene = source_row_to_gene(row)
    if not gene:
        return False

    if row["DESCRIPTION"].strip() == GENETIC_ASSESSMENT_DESCRIPTION:
        return gene in baseline_genes_to_remove.get(patient_id, set())

    return gene in dated_genes_to_remove.get(patient_id, {}).get(date, set())


def load_variant_rows(variant_path: Path) -> dict[str, list[dict[str, str]]]:
    rows_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    with variant_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if row.get("genome_assembly") != ASSEMBLY or not row.get(HGVS):
                raise ValueError(
                    f"{variant_path} is not an hg38 variant file; "
                    "create it with convert_variants_to_hg38.py"
                )
            gene = row["helper_gene"].strip()
            if gene:
                rows_by_gene[gene].append(row)
    return rows_by_gene


def add_tumour_counts(
    maf_path: Path, *variant_files: dict[str, list[dict[str, str]]]
) -> None:
    """Add to every variant the number of ICGC breast tumours that carry it."""
    rows = [row for genes in variant_files for pool in genes.values() for row in pool]
    genes = {row["Hugo_Symbol"] for row in rows}
    tumours: dict[tuple[str, str], set[str]] = defaultdict(set)
    with open_text(maf_path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["Hugo_Symbol"] in genes and row["Project_Code"].startswith("Breast-"):
                if row.get("genome_assembly") != ASSEMBLY:
                    raise ValueError(
                        f"{maf_path} is not an hg38 MAF; create it with convert_variants_to_hg38.py"
                    )
                tumours[row["Hugo_Symbol"], row["Genome_Change"]].add(row["Donor_ID"])
    if not tumours:
        raise ValueError(f"{maf_path} contains no breast tumour variant of the driver genes")
    for row in rows:
        row[TUMOUR_COUNT] = len(tumours.get((row["Hugo_Symbol"], row["Genome_Change"]), ()))


def choose_by_frequency(pool: list[dict[str, str]], rng) -> dict[str, str]:
    """Pick a variant, weighted by its number of ICGC breast tumours.

    A variant can have several rows, for example one per drug, but counts once. A variant
    that is in none of the tumours is treated as if it was in one, so it stays possible.
    """
    variants = list({row[HGVS]: row for row in pool}.values())
    weights = [max(row[TUMOUR_COUNT], 1) for row in variants]
    return dict(rng.choices(variants, weights)[0])


def normalize_civic_drug_name(name: str) -> str | None:
    lower = name.strip().lower()
    for product, pattern in TRASTUZUMAB_CONJUGATES.items():
        if pattern.fullmatch(lower):
            return product
    return CIVIC_DRUG_ALIASES.get(lower)


def medication_to_civic_drugs(description: str, code: str = "") -> set[str]:
    """Prefer a known RxNorm product. Older exports may only have a description."""
    product = HER2_DRUG_RXNORM_CODES.get(code.strip())
    if product:
        return {product}

    lower = description.strip().lower()
    for product, pattern in TRASTUZUMAB_CONJUGATES.items():
        if pattern.search(lower):
            return {product}
    return {canonical for token, canonical in CIVIC_DRUG_ALIASES.items() if token in lower}


def load_latest_gene_trends(
    observations_path: Path,
) -> dict[tuple[str, str], tuple[str, str]]:
    latest_trends: dict[tuple[str, str], tuple[str, str, str]] = {}

    with observations_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            description = row["DESCRIPTION"].strip()
            gene = extract_trend_gene(description)
            if not gene:
                continue

            patient_id = row["PATIENT"].strip()
            date = row["DATE"].strip()
            encounter = row["ENCOUNTER"].strip()
            trend = row["VALUE"].strip().lower()
            key = (patient_id, gene)
            marker = (date, encounter)
            existing = latest_trends.get(key)
            if existing is None or marker >= (existing[0], existing[1]):
                latest_trends[key] = (date, encounter, trend)

    return {
        (patient_id, gene): (date, trend)
        for (patient_id, gene), (date, _, trend) in latest_trends.items()
    }


def load_patient_civic_medications(
    medications_path: Path,
) -> dict[str, list[tuple[str, str]]]:
    patient_medications: dict[str, list[tuple[str, str]]] = defaultdict(list)

    with medications_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            patient_id = row["PATIENT"].strip()
            if not patient_id:
                continue

            start = row["START"].strip()
            description = row.get("DESCRIPTION") or ""
            code = row.get("CODE") or ""
            for civic_drug in medication_to_civic_drugs(description, code):
                patient_medications[patient_id].append((start, civic_drug))

    for patient_id in patient_medications:
        patient_medications[patient_id].sort()
    return patient_medications


def civic_medications_for_patient(
    patient_id: str,
    cutoff_date: str | None,
    patient_medications: dict[str, list[tuple[str, str]]],
) -> list[str]:
    matched = {
        civic_drug
        for start, civic_drug in patient_medications.get(patient_id, [])
        if not cutoff_date or not start or start <= cutoff_date
    }
    return sorted(matched)


def choose_civic_patient_gene_variant(
    patient_id: str,
    gene: str,
    civic_variants: dict[str, list[dict[str, str]]],
    latest_gene_trends: dict[tuple[str, str], tuple[str, str]],
    patient_medications: dict[str, list[tuple[str, str]]],
) -> tuple[dict[str, str], str]:
    latest = latest_gene_trends.get((patient_id, gene))
    if latest is None:
        return {}, "missing_trend"

    trend_date, trend = latest
    civic_type = CIVIC_TREND_TO_TYPE.get(trend)
    if civic_type is None:
        return {}, "non_directional_trend"

    medications = civic_medications_for_patient(patient_id, trend_date, patient_medications)
    if not medications:
        return {}, "missing_medication"

    pool = [
        row
        for row in civic_variants.get(gene, [])
        if row.get("type", "").strip().lower() == civic_type
        and normalize_civic_drug_name(row.get("drug_name", "")) in medications
    ]
    if not pool:
        return {}, "missing_civic_match"

    chosen = choose_by_frequency(pool, random)
    # The sampled row represents an allele. Other eligible rows can support that
    # same allele, but must never increase its weight or introduce a later drug.
    drugs = {normalize_civic_drug_name(row["drug_name"]) for row in pool
             if row[HGVS] == chosen[HGVS]}
    chosen["matched_drugs"] = ";".join(sorted(drugs))
    return chosen, "civic"


def medication_agreement(selection: Selection, source: str, matched: str) -> str:
    if selection.released and source == "civic":
        raise ValueError("Released driver cannot use a CIViC match")
    if selection.general:
        return "not_applicable" if source == "civic" else "general"
    if source != "civic":
        return "fallback"
    groups = {DRUG_GROUPS.get(drug) for drug in matched.split(";")}
    if selection.treatment_group in groups:
        return "within_group"
    return "unmapped" if None in groups else "outside_group_only"


def choose_patient_gene_variant(
    patient_id: str,
    gene: str,
    civic_variants: dict[str, list[dict[str, str]]],
    latest_gene_trends: dict[tuple[str, str], tuple[str, str]],
    patient_medications: dict[str, list[tuple[str, str]]],
    driver_variants: dict[str, list[dict[str, str]]],
    non_disruptive_variants: dict[str, list[dict[str, str]]],
    selection: Selection,
) -> tuple[dict[str, str], str]:
    # Eligibility follows the gene's own response, regardless of the initial
    # draw. A whole-patient release overrides even a directional raw observation.
    if not selection.released:
        civic_variant, _ = choose_civic_patient_gene_variant(
            patient_id, gene, civic_variants, latest_gene_trends, patient_medications
        )
        if civic_variant:
            return civic_variant, "civic"

    pool = driver_variants.get(gene)
    source = "driver"
    if not pool:
        pool = non_disruptive_variants.get(gene)
        source = "non_disruptive"
    if not pool:
        raise ValueError(f"The driver variant files contain no variant for {gene}")

    seed_input = f"{patient_id}|{gene}".encode("utf-8")
    seed = int(hashlib.sha256(seed_input).hexdigest(), 16)
    rng = random.Random(seed)
    return choose_by_frequency(pool, rng), source


def build_observation_row(
    base_row: dict[str, str],
    code: str,
    description: str,
    value: str,
    value_type: str,
    units: str = "",
) -> dict[str, str]:
    return {
        "DATE": base_row["DATE"],
        "PATIENT": base_row["PATIENT"],
        "ENCOUNTER": base_row["ENCOUNTER"],
        "CATEGORY": "laboratory",
        "CODE": code,
        "DESCRIPTION": description,
        "VALUE": value,
        "UNITS": units,
        "TYPE": value_type,
    }


def format_vaf_value(vaf_pct: float | None) -> str:
    if vaf_pct is None:
        return ""
    return f"{vaf_pct / 100.0:.4f}"


def build_variant_observation_group(
    base_row: dict[str, str],
    gene: str,
    variant_row: dict[str, str],
    vaf_pct: float | None,
    clonal_role: str,
) -> list[dict[str, str]]:
    output_gene = variant_row.get("Hugo_Symbol", "").strip() or gene
    genome_change = variant_row[HGVS].strip()
    variant_classification = variant_row.get("Variant_Classification", "").strip()
    block_label = f"{output_gene} mutation found"

    rows = [
        build_observation_row(base_row, GENE_CODE, block_label, output_gene, "text"),
        build_observation_row(
            base_row,
            GENOMIC_CHANGE_CODE,
            f"{block_label} - genomic DNA change (gHGVS)",
            genome_change,
            "text",
        ),
        build_observation_row(
            base_row,
            LOCAL_VARIANT_CLASS_CODE,
            f"{block_label} - variant classification",
            variant_classification,
            "text",
        ),
        build_observation_row(
            base_row,
            VAF_CODE,
            f"{block_label} - estimated clonal prevalence",
            format_vaf_value(vaf_pct),
            "numeric",
        ),
        build_observation_row(
            base_row,
            CLONAL_ROLE_CODE,
            f"{block_label}{CLONAL_ROLE_DESCRIPTION_SUFFIX}",
            clonal_role,
            "text",
        ),
    ]
    rows[1]["genome_assembly"] = ASSEMBLY
    rows[1].update(zip(VARIANT_FIELDS[1:5], (variant_row[field] for field in VCF_FIELDS)))

    return rows


def add_sample_ids(rows: list[dict[str, str]], clone_proportions_path: Path) -> None:
    """Name the sequenced tumour sample (t0, t1, t2) that each reported variant is from."""
    samples: dict[tuple[str, str], str] = {}
    with clone_proportions_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            patient_id = row["patient_id"].strip()
            for label in ("t0", "t1", "t2"):
                date = row[f"{label}_date"].strip()
                if date:
                    samples[patient_id, date] = f"{patient_id}:tumor:{label}"
    for row in rows:
        if not row.get("genome_assembly"):
            continue
        sample = samples.get((row["PATIENT"].strip(), row["DATE"].strip()))
        if sample is None:
            raise ValueError(
                f"{row['PATIENT']}: variant reported on {row['DATE']}, "
                "which is not a sequencing timepoint in the clone proportions"
            )
        row["sample_id"] = sample


def transform_observations(
    observations_path: Path,
    baseline_genes_to_remove: dict[str, set[str]],
    dated_genes_to_remove: dict[str, dict[str, set[str]]],
    gene_vafs: dict[str, dict[str, dict[str, float]]],
    founding_genes: dict[str, set[str]],
    civic_variants: dict[str, list[dict[str, str]]],
    latest_gene_trends: dict[tuple[str, str], tuple[str, str]],
    patient_medications: dict[str, list[tuple[str, str]]],
    driver_variants: dict[str, list[dict[str, str]]],
    non_disruptive_variants: dict[str, list[dict[str, str]]],
    patient_variant_cache: dict[tuple[str, str], tuple[dict[str, str], str]],
    selections: dict[tuple[str, str], Selection],
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[str], Counter]:
    kept_rows: list[dict[str, str]] = []
    removed_rows: list[dict[str, str]] = []
    stats = Counter()
    post_treatment_templates: dict[tuple[str, str, str], dict[str, str]] = {}
    post_treatment_seen_genes: dict[tuple[str, str, str], set[str]] = defaultdict(set)

    with observations_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []
        for row in reader:
            if not is_genomic_source_row(row):
                kept_rows.append(row)
                continue

            description = row["DESCRIPTION"].strip()
            gene = source_row_to_gene(row)

            if gene is None:
                removed_rows.append(row)
                stats["genomic_source_rows_suppressed"] += 1
                continue

            if description.startswith(POST_TREATMENT_PREFIX):
                encounter_key = (
                    row["PATIENT"].strip(),
                    row["DATE"].strip(),
                    row["ENCOUNTER"].strip(),
                )
                post_treatment_templates.setdefault(encounter_key, dict(row))
                post_treatment_seen_genes[encounter_key].add(gene)

            if row_should_be_removed(row, baseline_genes_to_remove, dated_genes_to_remove):
                removed_rows.append(row)
                if description == GENETIC_ASSESSMENT_DESCRIPTION:
                    stats["baseline_rows_removed"] += 1
                elif description.startswith(POST_TREATMENT_PREFIX):
                    stats["post_treatment_rows_removed"] += 1
                continue

            patient_id = row["PATIENT"].strip()
            vaf_pct = lookup_gene_vaf(row, gene, gene_vafs)
            if vaf_pct is None:
                removed_rows.append(row)
                stats["genomic_rows_suppressed_without_clone_vaf"] += 1
                continue

            cache_key = (patient_id, gene)
            if cache_key not in patient_variant_cache:
                patient_variant_cache[cache_key] = choose_patient_gene_variant(
                    patient_id,
                    gene,
                    civic_variants,
                    latest_gene_trends,
                    patient_medications,
                    driver_variants,
                    non_disruptive_variants,
                    selections[patient_id, gene],
                )
            variant_row, variant_source = patient_variant_cache[cache_key]

            clonal_role = (
                FOUNDING_ROLE_VALUE
                if gene in founding_genes.get(patient_id, set())
                else SUBCLONAL_ROLE_VALUE
            )
            group_rows = build_variant_observation_group(
                row, gene, variant_row, vaf_pct, clonal_role
            )
            kept_rows.extend(group_rows)
            stats["variant_groups_emitted"] += 1
            stats["standardized_variant_rows_added"] += len(group_rows)
            stats[f"variant_groups_emitted_{variant_source}"] += 1
            if vaf_pct is None:
                stats["variant_groups_missing_vaf"] += 1

        for encounter_key, template_row in sorted(post_treatment_templates.items()):
            patient_id, date, _ = encounter_key
            genes_for_date = gene_vafs.get(patient_id, {}).get(date, {})
            if not genes_for_date:
                continue

            seen_genes = post_treatment_seen_genes.get(encounter_key, set())
            for gene in sorted(genes_for_date):
                if gene in seen_genes:
                    continue
                if gene in dated_genes_to_remove.get(patient_id, {}).get(date, set()):
                    continue

                cache_key = (patient_id, gene)
                if cache_key not in patient_variant_cache:
                    patient_variant_cache[cache_key] = choose_patient_gene_variant(
                        patient_id,
                        gene,
                        civic_variants,
                        latest_gene_trends,
                        patient_medications,
                        driver_variants,
                        non_disruptive_variants,
                        selections[patient_id, gene],
                    )
                variant_row, variant_source = patient_variant_cache[cache_key]
                vaf_pct = genes_for_date.get(gene)
                if vaf_pct is None:
                    continue

                synthetic_row = dict(template_row)
                synthetic_row["DESCRIPTION"] = f"{POST_TREATMENT_PREFIX}{gene}"
                clonal_role = (
                    FOUNDING_ROLE_VALUE
                    if gene in founding_genes.get(patient_id, set())
                    else SUBCLONAL_ROLE_VALUE
                )
                group_rows = build_variant_observation_group(
                    synthetic_row, gene, variant_row, vaf_pct, clonal_role
                )
                kept_rows.extend(group_rows)
                stats["variant_groups_emitted"] += 1
                stats["standardized_variant_rows_added"] += len(group_rows)
                stats[f"variant_groups_emitted_{variant_source}"] += 1
                stats["synthetic_post_treatment_variant_groups_added"] += 1

        stats["total_rows_removed"] = len(removed_rows)
        stats["total_rows_kept"] = len(kept_rows)
        return kept_rows, removed_rows, fieldnames, stats


def assign_clone_drivers(
    clone_proportions_path: Path,
    threshold: float,
    observation_rows: list[dict[str, str]],
    patient_variant_cache: dict[tuple[str, str], tuple[dict[str, str], str]],
    civic_variants: dict[str, list[dict[str, str]]],
    latest_gene_trends: dict[tuple[str, str], tuple[str, str]],
    patient_medications: dict[str, list[tuple[str, str]]],
    driver_variants: dict[str, list[dict[str, str]]],
    non_disruptive_variants: dict[str, list[dict[str, str]]],
    selections: dict[tuple[str, str], Selection],
) -> list[dict[str, str]]:
    """Return the exact variant of every clone driver, whether or not it is reported.

    Must run after transform_observations: reported drivers reuse the variant already
    chosen for their observations, and choosing the others last leaves those unchanged.
    """
    reported = {
        (row["PATIENT"].strip(), row["VALUE"].strip())
        for row in observation_rows
        if row["CODE"].strip() == GENE_CODE
        and row["DESCRIPTION"].strip().endswith(" mutation found")
    }
    assignments: list[dict[str, str]] = []
    with clone_proportions_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            patient_id = row["patient_id"].strip()
            prevalences = [
                float(row[f"{label}_vaf_pct"])
                for label in ("t0", "t1", "t2")
                if row[f"{label}_date"].strip() and row[f"{label}_vaf_pct"].strip()
            ]
            highest = max(prevalences, default=0.0)
            for gene in parse_clone_genes(row["genes"]):
                choice = patient_variant_cache.get((patient_id, gene))
                if choice is None:
                    choice = choose_patient_gene_variant(
                        patient_id,
                        gene,
                        civic_variants,
                        latest_gene_trends,
                        patient_medications,
                        driver_variants,
                        non_disruptive_variants,
                        selections[patient_id, gene],
                    )
                    patient_variant_cache[patient_id, gene] = choice
                variant_row, variant_source = choice
                selection = selections[patient_id, gene]
                proposed = latest_gene_trends.get((patient_id, gene), ("", ""))[1]
                matched = variant_row.get("matched_drugs", "") if variant_source == "civic" else ""
                if (patient_id, gene) in reported:
                    status = REPORTED
                elif highest < threshold:
                    status = BELOW_THRESHOLD
                else:
                    status = NOT_OBSERVED
                assignments.append(
                    {
                        "patient_id": patient_id,
                        "clone_id": row["clone_id"].strip(),
                        "gene": gene,
                        "genomic_change": variant_row[HGVS].strip(),
                        "variant_classification": variant_row.get(
                            "Variant_Classification", ""
                        ).strip(),
                        "variant_source": variant_source,
                        "max_clone_prevalence_pct": f"{highest:g}",
                        "reporting_threshold_pct": f"{threshold:g}",
                        "clinical_status": status,
                        **vars(selection),
                        "trend_released": "yes" if selection.released else "no",
                        "proposed_latest_trend": proposed,
                        "effective_latest_trend": "unknown" if selection.released else proposed,
                        "matched_drugs": matched,
                        "group_agreement": medication_agreement(selection, variant_source, matched),
                    }
                )
    return assignments


def erbb2_assignment_counts(
    assignments: list[dict[str, str]],
    civic_variants: dict[str, list[dict[str, str]]],
    latest_gene_trends: dict[tuple[str, str], tuple[str, str]],
    patient_medications: dict[str, list[tuple[str, str]]],
) -> Counter[str]:
    """Audit the existing choices, including drivers below the reporting threshold."""
    sensitive = {
        row[HGVS].strip()
        for row in civic_variants.get("ERBB2", [])
        if row.get("type", "").strip().lower() == "sensitivity"
        and normalize_civic_drug_name(row.get("drug_name", "")) == "Neratinib"
    }
    counts = Counter()
    for row in assignments:
        if row["gene"] != "ERBB2":
            continue
        patient = row["patient_id"]
        counts[row["variant_source"]] += 1
        date, trend = latest_gene_trends.get((patient, "ERBB2"), (None, None))
        if trend != "increasing" or row["variant_source"] != "driver":
            continue
        if "Neratinib" in civic_medications_for_patient(patient, date, patient_medications):
            counts["increasing_neratinib"] += 1
            if row["genomic_change"] in sensitive:
                counts["sensitivity_overlap"] += 1
    return counts


def write_rows(output_path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def validate_clone_inputs(path: Path, patients: dict, selections: dict) -> None:
    """Check all genes (including unreported ones) before sampling any alleles."""
    seen = set()
    # In particular, never combine a previous grouping with a newly resolved
    # response, even if its patient IDs, dates and set of genes still match.
    expected = {(r["patient_id"], r["clone_id"]): r for r in build_clone_rows(patients)}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            patient_id = row["patient_id"].strip()
            patient = patients.get(patient_id)
            dates = [row[label + "_date"] for label in ("t0", "t1", "t2") if row[label + "_date"]]
            if not patient or dates != sorted(patient["genomic_dates"] | patient["trend_dates"]):
                raise ValueError(f"{path}: clone dates do not match observations for {patient_id}")
            group = expected.pop((patient_id, row["clone_id"]), None)
            if not group or any(group[k] != row[k] for k in (
                    "genes", "clone_type", "parent_clone_id", "signature_key")):
                raise ValueError(f"{path}: rebuild clone groups and proportions for {patient_id}")
            for gene in parse_clone_genes(row["genes"]):
                key = patient_id, gene
                if key in seen or key not in selections:
                    raise ValueError(f"{path}: duplicate or unmatched clone driver {key}")
                seen.add(key)
    if selections.keys() - seen:
        raise ValueError(f"{path}: missing clone driver {min(selections.keys() - seen)}")


def main() -> int:
    args = parse_args()
    repo_root = Path(__file__).resolve().parents[2]
    resource_dir = Path(__file__).resolve().parent / "resources"

    clone_proportions_path = args.clone_proportions or newest_clone_proportions_csv(repo_root)
    if not clone_proportions_path.exists():
        raise FileNotFoundError(f"Clone proportions file not found: {clone_proportions_path}")

    observations_path = args.observations or clone_proportions_path.with_name("observations.csv")
    if not observations_path.exists():
        raise FileNotFoundError(f"Observations file not found: {observations_path}")
    patients = load_patient_data(observations_path)
    selections = {(patient_id, gene): draw for patient_id, patient in patients.items()
                  if patient["trend_dates"] for gene, draw in patient["selections"].items()}
    validate_clone_inputs(clone_proportions_path, patients, selections)

    output_path = args.output or observations_path.with_name(DEFAULT_OUTPUT_NAME)
    medications_path = args.medications or observations_path.with_name(DEFAULT_MEDICATIONS_NAME)
    civic_variants_path = args.civic_driver_variants or (
        resource_dir / DEFAULT_CIVIC_DRIVER_VARIANTS_NAME
    )
    driver_variants_path = args.driver_variants or (
        resource_dir / DEFAULT_DRIVER_VARIANTS_NAME
    )
    non_disruptive_variants_path = args.non_disruptive_variants or (
        resource_dir / DEFAULT_NON_DISRUPTIVE_VARIANTS_NAME
    )
    if not medications_path.exists():
        raise FileNotFoundError(f"Medications file not found: {medications_path}")
    if not civic_variants_path.exists():
        raise FileNotFoundError(f"CIViC driver variant file not found: {civic_variants_path}")
    if not driver_variants_path.exists():
        raise FileNotFoundError(f"Driver variant file not found: {driver_variants_path}")
    if not non_disruptive_variants_path.exists():
        raise FileNotFoundError(
            f"Non-disruptive variant file not found: {non_disruptive_variants_path}"
        )
    if not args.icgc_maf.exists():
        raise FileNotFoundError(f"ICGC MAF not found: {args.icgc_maf}")

    baseline_genes_to_remove, dated_genes_to_remove, target_stats = load_low_vaf_targets(
        clone_proportions_path, args.threshold
    )
    gene_vafs, renormalization_stats = load_clone_vaf_map(
        clone_proportions_path, args.threshold, patients
    )
    founding_genes = load_founding_gene_map(clone_proportions_path)
    civic_variants = load_variant_rows(civic_variants_path)
    latest_gene_trends = load_latest_gene_trends(observations_path)
    patient_medications = load_patient_civic_medications(medications_path)
    driver_variants = load_variant_rows(driver_variants_path)
    non_disruptive_variants = load_variant_rows(non_disruptive_variants_path)
    add_tumour_counts(args.icgc_maf, civic_variants, driver_variants, non_disruptive_variants)
    patient_variant_cache: dict[tuple[str, str], tuple[dict[str, str], str]] = {}
    kept_rows, removed_rows, fieldnames, transform_stats = transform_observations(
        observations_path,
        baseline_genes_to_remove,
        dated_genes_to_remove,
        gene_vafs,
        founding_genes,
        civic_variants,
        latest_gene_trends,
        patient_medications,
        driver_variants,
        non_disruptive_variants,
        patient_variant_cache,
        selections,
    )
    add_sample_ids(kept_rows, clone_proportions_path)
    assignments = assign_clone_drivers(
        clone_proportions_path,
        args.threshold,
        kept_rows,
        patient_variant_cache,
        civic_variants,
        latest_gene_trends,
        patient_medications,
        driver_variants,
        non_disruptive_variants,
        selections,
    )
    write_rows(output_path, [*fieldnames, *VARIANT_FIELDS], kept_rows)
    assignments_path = args.driver_assignments or output_path.with_name(
        DEFAULT_ASSIGNMENTS_NAME
    )
    write_rows(assignments_path, ASSIGNMENT_FIELDS, assignments)

    print(f"Clone proportions: {clone_proportions_path}")
    print(f"Input observations: {observations_path}")
    print(f"Input medications: {medications_path}")
    print(f"CIViC driver variants: {civic_variants_path}")
    print(f"Driver variants: {driver_variants_path}")
    print(f"Non-disruptive variants: {non_disruptive_variants_path}")
    print(f"Variant frequencies: {args.icgc_maf}")
    print(f"Wrote standardized observations: {output_path}")
    print(f"Wrote driver assignments: {assignments_path}")
    agreement = Counter(row["group_agreement"] for row in assignments)
    print(f"Driver selection and medication agreement (n={len(assignments)}): {dict(agreement)}")
    print("General drivers released for the entire timeline: "
          f"{sum(row['trend_released'] == 'yes' for row in assignments)}")
    status_counts = Counter(row["clinical_status"] for row in assignments)
    print(
        f"Clone drivers: {len(assignments)}; reported: {status_counts[REPORTED]}; "
        f"never reported, below threshold: {status_counts[BELOW_THRESHOLD]}; "
        f"never reported, above threshold: {status_counts[NOT_OBSERVED]}"
    )
    erbb2 = erbb2_assignment_counts(
        assignments, civic_variants, latest_gene_trends, patient_medications
    )
    print(f"ERBB2 assignments: {erbb2['civic']} CIViC, {erbb2['driver']} driver-library fallback")
    print(
        "Increasing ERBB2 fallbacks with neratinib that match a sensitivity entry: "
        f"{erbb2['sensitivity_overlap']} of {erbb2['increasing_neratinib']}"
    )
    print(f"Threshold: {args.threshold:.2f}%")
    print("Redistribution adjusted at clone visits: "
          f"{renormalization_stats['redirected_clone_visits']}. "
          f"Unresolved visible clones: {renormalization_stats['unresolved_visible_trends']}")
    print(
        "Sequencing timepoints renormalized after thresholding: "
        f"{renormalization_stats['timepoints_renormalized_after_threshold']}"
    )
    print(
        "Percentage points redistributed after thresholding: "
        f"{renormalization_stats['percentage_points_redistributed_x100'] / 100.0:.2f}"
    )
    print(
        "Sequencing timepoints without visible clones: "
        f"{renormalization_stats['timepoints_without_visible_clones']}"
    )
    print(f"Patients with baseline removals: {len(baseline_genes_to_remove)}")
    print(f"Patients with dated removals: {len(dated_genes_to_remove)}")
    print(
        "Clone rows below threshold: "
        f"{sum(target_stats[key] for key in target_stats if key.endswith('_clone_rows_below_threshold'))}"
    )
    print(f"Rows removed from source observations: {transform_stats['total_rows_removed']}")
    print(f"Baseline mutation rows removed: {transform_stats['baseline_rows_removed']}")
    print(f"Post-treatment trend rows removed: {transform_stats['post_treatment_rows_removed']}")
    print(f"Genomic rows without an eligible gene suppressed: {transform_stats['genomic_source_rows_suppressed']}")
    print(
        "Genomic rows suppressed without clone VAF: "
        f"{transform_stats['genomic_rows_suppressed_without_clone_vaf']}"
    )
    print(f"Variant groups emitted: {transform_stats['variant_groups_emitted']}")
    print(
        "Variant groups emitted from CIViC driver file: "
        f"{transform_stats['variant_groups_emitted_civic']}"
    )
    print(
        "Variant groups emitted from driver file: "
        f"{transform_stats['variant_groups_emitted_driver']}"
    )
    print(
        "Variant groups emitted from non-disruptive file: "
        f"{transform_stats['variant_groups_emitted_non_disruptive']}"
    )
    print(f"Variant groups missing VAF: {transform_stats['variant_groups_missing_vaf']}")
    print(f"Standardized variant rows added: {transform_stats['standardized_variant_rows_added']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
