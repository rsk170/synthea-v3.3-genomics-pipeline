#!/usr/bin/env python3
"""Create a clone-aware breast-cancer observations file with variant detail rows.

The script reads breast_cancer_clone_proportions.csv and observations.csv, drops
genes whose clone VAF is below a threshold at a given sequencing timepoint, and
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

When several variants of a gene are possible, each one is weighted by the number of ICGC
breast tumours that carry it.

All variants are reported on hg38: the variant files come from
convert_variants_to_hg38.py, and hg19 files are refused.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

from convert_variants_to_hg38 import (
    ASSEMBLY,
    DEFAULT_OUTPUT as DEFAULT_ICGC_MAF,
    HGVS,
    VCF_FIELDS,
    open_text,
)
from build_breast_cancer_clones import (
    BASELINE_POSITIVE_SUFFIX,
    GENETIC_ASSESSMENT_DESCRIPTION,
    HER2_IHC_DESCRIPTION,
    HER2_POSITIVE_VALUE,
    newest_observations_csv,
    POST_TREATMENT_PREFIX,
)


DEFAULT_PROPORTIONS_NAME = "breast_cancer_clone_proportions.csv"
DEFAULT_OUTPUT_NAME = "observations_pruned_by_clone_vaf.csv"
DEFAULT_ASSIGNMENTS_NAME = "breast_cancer_driver_assignments.csv"
DEFAULT_CIVIC_DRIVER_VARIANTS_NAME = "civic_breast_cancer_driver_variants_hg38.csv"
DEFAULT_DRIVER_VARIANTS_NAME = "breast_cancer_driver_variants_hg38.csv"
DEFAULT_NON_DISRUPTIVE_VARIANTS_NAME = "breast_cancer_non_disruptive_variants_hg38.csv"
DEFAULT_MEDICATIONS_NAME = "medications.csv"
HER2_FISH_DESCRIPTION = "HER2 [Presence] in Breast cancer specimen by FISH"
GENE_ALIASES = {"HER2": "ERBB2"}
CIVIC_TREND_TO_TYPE = {"decreasing": "sensitivity", "increasing": "resistance"}
CIVIC_DRUG_ALIASES = {
    "doxorubicin": "Doxorubicin",
    "fulvestrant": "Fulvestrant",
    "lapatinib": "Lapatinib",
    "neratinib": "Neratinib",
    "palbociclib": "Palbociclib",
    "tamoxifen": "Tamoxifen",
    "trastuzumab": "Trastuzumab",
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


def extract_baseline_gene(value: str) -> str | None:
    if value.endswith(BASELINE_POSITIVE_SUFFIX):
        return value[: -len(BASELINE_POSITIVE_SUFFIX)]
    return None


def canonical_gene_name(gene: str) -> str:
    return GENE_ALIASES.get(gene, gene)


def is_genomic_source_row(row: dict[str, str]) -> bool:
    description = row["DESCRIPTION"].strip()
    return (
        description == GENETIC_ASSESSMENT_DESCRIPTION
        or description == HER2_IHC_DESCRIPTION
        or description == HER2_FISH_DESCRIPTION
        or description.startswith(POST_TREATMENT_PREFIX)
    )


def source_row_to_gene(row: dict[str, str]) -> str | None:
    description = row["DESCRIPTION"].strip()
    value = row["VALUE"].strip()

    if description == GENETIC_ASSESSMENT_DESCRIPTION:
        return extract_baseline_gene(value)

    if description == HER2_IHC_DESCRIPTION and value == HER2_POSITIVE_VALUE:
        return "HER2"

    if description.startswith(POST_TREATMENT_PREFIX):
        return description[len(POST_TREATMENT_PREFIX) :].strip()

    return None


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
            genes = [gene.strip() for gene in row["genes"].split(";") if gene.strip()]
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


def load_clone_vaf_map(
    clone_proportions_path: Path, threshold: float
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
            genes = [gene.strip() for gene in row["genes"].split(";") if gene.strip()]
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
                    canonical_gene = canonical_gene_name(gene)
                    if canonical_gene != gene:
                        gene_vafs[patient_id][date][canonical_gene] = adjusted_vaf

    return gene_vafs, stats


def load_founding_gene_map(clone_proportions_path: Path) -> dict[str, set[str]]:
    founding_genes: dict[str, set[str]] = defaultdict(set)

    with clone_proportions_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if row["clone_type"].strip() != "founding":
                continue
            patient_id = row["patient_id"].strip()
            genes = [gene.strip() for gene in row["genes"].split(";") if gene.strip()]
            for gene in genes:
                founding_genes[patient_id].add(gene)
                canonical_gene = canonical_gene_name(gene)
                founding_genes[patient_id].add(canonical_gene)

    return founding_genes


def lookup_gene_vaf(
    row: dict[str, str],
    gene: str,
    gene_vafs: dict[str, dict[str, dict[str, float]]],
) -> float | None:
    patient_id = row["PATIENT"].strip()
    date = row["DATE"].strip()
    patient_vafs = gene_vafs.get(patient_id, {})
    exact = patient_vafs.get(date, {}).get(gene)
    if exact is not None:
        return exact

    description = row["DESCRIPTION"].strip()
    if description == GENETIC_ASSESSMENT_DESCRIPTION or description == HER2_IHC_DESCRIPTION:
        for candidate_date in sorted(patient_vafs):
            vaf = patient_vafs[candidate_date].get(gene)
            if vaf is not None:
                return vaf
    return None


def lookup_gene_vaf_date(
    row: dict[str, str],
    gene: str,
    gene_vafs: dict[str, dict[str, dict[str, float]]],
) -> str | None:
    patient_id = row["PATIENT"].strip()
    date = row["DATE"].strip()
    patient_vafs = gene_vafs.get(patient_id, {})
    if gene in patient_vafs.get(date, {}):
        return date

    description = row["DESCRIPTION"].strip()
    if description == GENETIC_ASSESSMENT_DESCRIPTION or description == HER2_IHC_DESCRIPTION:
        for candidate_date in sorted(patient_vafs):
            if gene in patient_vafs[candidate_date]:
                return candidate_date
    return None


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

    if row["DESCRIPTION"].strip() == GENETIC_ASSESSMENT_DESCRIPTION or row["DESCRIPTION"].strip() == HER2_IHC_DESCRIPTION:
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
    return CIVIC_DRUG_ALIASES.get(name.strip().lower())


def medication_to_civic_drugs(description: str) -> set[str]:
    lower = description.strip().lower()
    return {canonical for token, canonical in CIVIC_DRUG_ALIASES.items() if token in lower}


def load_latest_gene_trends(
    observations_path: Path,
) -> dict[tuple[str, str], tuple[str, str]]:
    latest_trends: dict[tuple[str, str], tuple[str, str, str]] = {}

    with observations_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            description = row["DESCRIPTION"].strip()
            if not description.startswith(POST_TREATMENT_PREFIX):
                continue

            gene = description[len(POST_TREATMENT_PREFIX) :].strip()
            if not gene:
                continue

            patient_id = row["PATIENT"].strip()
            date = row["DATE"].strip()
            encounter = row["ENCOUNTER"].strip()
            trend = row["VALUE"].strip().lower()
            canonical_gene = canonical_gene_name(gene)
            key = (patient_id, canonical_gene)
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
            description = row["DESCRIPTION"].strip()
            for civic_drug in medication_to_civic_drugs(description):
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
    canonical_gene = canonical_gene_name(gene)
    latest = latest_gene_trends.get((patient_id, canonical_gene))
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
        for row in civic_variants.get(canonical_gene, [])
        if row.get("type", "").strip().lower() == civic_type
        and normalize_civic_drug_name(row.get("drug_name", "")) in medications
    ]
    if not pool:
        return {}, "missing_civic_match"

    return choose_by_frequency(pool, random), "civic"


def choose_patient_gene_variant(
    patient_id: str,
    gene: str,
    civic_variants: dict[str, list[dict[str, str]]],
    latest_gene_trends: dict[tuple[str, str], tuple[str, str]],
    patient_medications: dict[str, list[tuple[str, str]]],
    driver_variants: dict[str, list[dict[str, str]]],
    non_disruptive_variants: dict[str, list[dict[str, str]]],
) -> tuple[dict[str, str], str]:
    civic_variant, _ = choose_civic_patient_gene_variant(
        patient_id,
        gene,
        civic_variants,
        latest_gene_trends,
        patient_medications,
    )
    if civic_variant:
        return civic_variant, "civic"

    canonical_gene = canonical_gene_name(gene)
    pool = driver_variants.get(canonical_gene)
    source = "driver"
    if not pool:
        pool = non_disruptive_variants.get(canonical_gene)
        source = "non_disruptive"
    if not pool:
        raise ValueError(f"The driver variant files contain no variant for {canonical_gene}")

    seed_input = f"{patient_id}|{canonical_gene}".encode("utf-8")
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
    output_gene = variant_row.get("Hugo_Symbol", "").strip() or canonical_gene_name(gene)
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


def is_shadowed_alias_gene(gene: str, genes_for_date: dict[str, float]) -> bool:
    for alias, canonical in GENE_ALIASES.items():
        if gene == canonical and alias in genes_for_date:
            return True
    return False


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
            if description in {HER2_IHC_DESCRIPTION, HER2_FISH_DESCRIPTION}:
                kept_rows.append(row)
                stats["her2_baseline_rows_kept"] += 1

                if description == HER2_FISH_DESCRIPTION or row["VALUE"].strip() != HER2_POSITIVE_VALUE:
                    continue

                gene = "HER2"
                if row_should_be_removed(row, baseline_genes_to_remove, dated_genes_to_remove):
                    continue

                patient_id = row["PATIENT"].strip()
                vaf_pct = lookup_gene_vaf(row, gene, gene_vafs)
                if vaf_pct is None:
                    stats["her2_variant_groups_skipped_without_vaf"] += 1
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
                    )
                variant_row, variant_source = patient_variant_cache[cache_key]
                clonal_role = (
                    FOUNDING_ROLE_VALUE
                    if gene in founding_genes.get(patient_id, set())
                    else SUBCLONAL_ROLE_VALUE
                )
                variant_base_row = row
                vaf_date = lookup_gene_vaf_date(row, gene, gene_vafs)
                if vaf_date and vaf_date != row["DATE"].strip():
                    variant_base_row = dict(row)
                    variant_base_row["DATE"] = vaf_date
                    stats["her2_variant_groups_moved_to_clone_timepoint"] += 1
                group_rows = build_variant_observation_group(
                    variant_base_row, gene, variant_row, vaf_pct, clonal_role
                )
                kept_rows.extend(group_rows)
                stats["variant_groups_emitted"] += 1
                stats["standardized_variant_rows_added"] += len(group_rows)
                stats[f"variant_groups_emitted_{variant_source}"] += 1
                if vaf_pct is None:
                    stats["variant_groups_missing_vaf"] += 1
                continue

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
                elif description == HER2_IHC_DESCRIPTION:
                    stats["her2_rows_removed"] += 1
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
                if is_shadowed_alias_gene(gene, genes_for_date):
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
) -> list[dict[str, str]]:
    """Return the exact variant of every clone driver, whether or not it is reported.

    Must run after transform_observations: reported drivers reuse the variant already
    chosen for their observations, and choosing the others last leaves those unchanged.
    """
    reported = {
        (row["PATIENT"].strip(), canonical_gene_name(row["VALUE"].strip()))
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
            for gene in (item.strip() for item in row["genes"].split(";")):
                if not gene:
                    continue
                canonical_gene = canonical_gene_name(gene)
                choice = patient_variant_cache.get(
                    (patient_id, gene)
                ) or patient_variant_cache.get((patient_id, canonical_gene))
                if choice is None:
                    choice = choose_patient_gene_variant(
                        patient_id,
                        gene,
                        civic_variants,
                        latest_gene_trends,
                        patient_medications,
                        driver_variants,
                        non_disruptive_variants,
                    )
                variant_row, variant_source = choice
                if (patient_id, canonical_gene) in reported:
                    status = REPORTED
                elif highest < threshold:
                    status = BELOW_THRESHOLD
                else:
                    status = NOT_OBSERVED
                assignments.append(
                    {
                        "patient_id": patient_id,
                        "clone_id": row["clone_id"].strip(),
                        "gene": canonical_gene,
                        "genomic_change": variant_row[HGVS].strip(),
                        "variant_classification": variant_row.get(
                            "Variant_Classification", ""
                        ).strip(),
                        "variant_source": variant_source,
                        "max_clone_prevalence_pct": f"{highest:g}",
                        "reporting_threshold_pct": f"{threshold:g}",
                        "clinical_status": status,
                    }
                )
    return assignments


def write_rows(output_path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    args = parse_args()
    repo_root = Path(__file__).resolve().parents[2]
    resource_dir = Path(__file__).resolve().parent / "resources"

    clone_proportions_path = args.clone_proportions or newest_clone_proportions_csv(repo_root)
    if not clone_proportions_path.exists():
        raise FileNotFoundError(f"Clone proportions file not found: {clone_proportions_path}")

    observations_path = args.observations or clone_proportions_path.with_name("observations.csv")
    if not observations_path.exists():
        if args.observations is None:
            observations_path = newest_observations_csv(repo_root)
        if not observations_path.exists():
            raise FileNotFoundError(f"Observations file not found: {observations_path}")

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
        clone_proportions_path, args.threshold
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
    )
    add_sample_ids(kept_rows, clone_proportions_path)
    write_rows(output_path, [*fieldnames, *VARIANT_FIELDS], kept_rows)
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
    )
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
    status_counts = Counter(row["clinical_status"] for row in assignments)
    print(
        f"Clone drivers: {len(assignments)}; reported: {status_counts[REPORTED]}; "
        f"never reported, below threshold: {status_counts[BELOW_THRESHOLD]}; "
        f"never reported, above threshold: {status_counts[NOT_OBSERVED]}"
    )
    print(f"Threshold: {args.threshold:.2f}%")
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
    print(f"HER2 rows removed: {transform_stats['her2_rows_removed']}")
    print(f"HER2 baseline rows kept unchanged: {transform_stats['her2_baseline_rows_kept']}")
    print(
        "HER2 variant groups moved to clone timepoint: "
        f"{transform_stats['her2_variant_groups_moved_to_clone_timepoint']}"
    )
    print(f"Non-positive or FISH genomic rows suppressed: {transform_stats['genomic_source_rows_suppressed']}")
    print(
        "Genomic rows suppressed without clone VAF: "
        f"{transform_stats['genomic_rows_suppressed_without_clone_vaf']}"
    )
    print(
        "HER2 variant groups skipped without clone VAF: "
        f"{transform_stats['her2_variant_groups_skipped_without_vaf']}"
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
