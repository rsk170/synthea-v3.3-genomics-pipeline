#!/usr/bin/env python3
"""Build minimal breast cancer clone groupings from Synthea observations.csv.

The script constructs per-patient clone groupings from:
- successful gene draws from breast_cancer_gene_selection.csv
- baseline genomic profile genes from "Genetic variant assessment"
- later post-treatment clone-trend observations

Clone construction rules:
- all genes start at baseline state "present"
- prefer unconstrained general drivers for the founder
- later informative genes are grouped into late clones by exact full signature
- output rows represent new genes added at each clone plus the cumulative genotype
- patients with no post-treatment clone-trend rows are skipped
"""

from __future__ import annotations

import argparse
import csv
import math
import random
import sys
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

from breast_cancer_gene_selection import FILENAME, load_selections


GENETIC_ASSESSMENT_DESCRIPTION = "Genetic variant assessment"
HER2_IHC_DESCRIPTION = "HER2 [Presence] in Breast cancer specimen by Immune stain"
HER2_POSITIVE_VALUE = "Positive (qualifier value)"
ER_IHC_DESCRIPTION = "Estrogen receptor Ag [Presence] in Breast cancer specimen by Immune stain"
PR_IHC_DESCRIPTION = "Progesterone receptor Ag [Presence] in Breast cancer specimen by Immune stain"
STAGE_DESCRIPTION = "Stage group.clinical Cancer"
RESPONSE_DESCRIPTION = "Response to cancer treatment"
IMPROVING_VALUE = "Improving (qualifier value)"
WORSENING_VALUE = "Worsening (qualifier value)"
POST_TREATMENT_PREFIX = "Post-treatment clone trend "
BASELINE_POSITIVE_SUFFIX = " mutation positive"
DEFAULT_OUTPUT_NAME = "breast_cancer_clone_groups.csv"
ADVANCED_STAGES = {
    "Stage 3 (qualifier value)",
    "Stage 3A (qualifier value)",
    "Stage 3B (qualifier value)",
    "Stage 3C (qualifier value)",
    "Stage 4 (qualifier value)",
}
TREATMENT_BUDGET_BY_TARGET = {
    1: 1,
    2: 1,
    3: 2,
    4: 3,
    5: 4,
    6: 4,
    7: 5,
    8: 6,
    9: 6,
    10: 7,
    11: 8,
    12: 8,
    13: 9,
    14: 10,
    15: 11,
    16: 11,
}
GROUP_ORDER = ["chemo", "endocrine", "her2", "cdk46"]
SENSITIVE_POOLS = {
    "chemo": [
        ["TP53"],
        ["TP53"],
    ],
    "endocrine": [
        ["ESR1", "GATA3", "MAP3K1", "MAP2K4"],
        ["PIK3CA", "STK11", "AKT1", "ESR1", "GATA3", "MAP3K1", "MAP2K4"],
    ],
    "her2": [
        ["ERBB3", "PIK3CA"],
        ["ERBB3", "PIK3CA", "FCGR2A", "ERBB2"],
    ],
    "cdk46": [
        ["PIK3CA", "ESR1"],
        ["PIK3CA", "ESR1"],
    ],
}
RESISTANCE_POOLS = {
    "chemo": [["TP53", "CHEK2"]],
    "endocrine": [["ARID1A", "RUNX1", "CTCF", "TP53", "NF1", "ESR1"]],
    "her2": [
        ["PTEN", "PIK3CA"],
        ["PTEN", "PIK3CA", "ERBB2"],
    ],
    "cdk46": [["RB1", "FAT1", "PTEN", "NF1"]],
}
NONINFORMATIVE_STATES = {"unknown", "missing"}
FOUNDER_TIER_GENES = ["TP53", "PIK3CA", "GATA3", "CDH1", "PTEN"]
CONTEXT_FOUNDER_GENES = ["MAP3K1", "CCND1", "RB1", "KMT2C", "CBFB", "CDKN2A", "NF1", "BRCA2"]
FALLBACK_PRIORITY_GENES = [
    "BRCA2",
    "MAP2K4",
    "NCOR1",
    "NOTCH2",
    "PARK2",
    "PRKCI",
    "MECOM",
    "FOXQ1",
    "YWHAZ",
    "MYC",
    "ZNF703",
    "MCL1",
    "LINC00290",
    "PGR",
]
AMPLIFICATION_LIKE_GENES = {"YWHAZ", "MYC", "ZNF703", "MCL1", "CCND1"}
RECEPTOR_MARKER_GENES = {"PGR"}
TREATMENT_RELATED_GENES = set(
    gene
    for pools in (*SENSITIVE_POOLS.values(), *RESISTANCE_POOLS.values())
    for pool in pools
    for gene in pool
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Create minimal per-patient breast cancer clone groupings from "
            "Synthea observations.csv."
        )
    )
    parser.add_argument(
        "--observations",
        type=Path,
        help="Path to observations.csv. Defaults to the newest output_runs/*/csv/observations.csv.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help=(
            "Output CSV path. Defaults to breast_cancer_clone_groups.csv in the "
            "same directory as the input observations.csv."
        ),
    )
    add_selection_arguments(parser)
    return parser.parse_args()


def add_selection_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--legacy-infer-selection", action="store_true",
                        help="Exploratory use only. Infer source on a copy of a pre-export cohort.")


def newest_observations_csv(repo_root: Path) -> Path:
    candidates = sorted(
        repo_root.glob("output_runs/*/csv/observations.csv"),
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )
    if not candidates:
        raise FileNotFoundError("No observations.csv found under output_runs/*/csv/")
    return candidates[0]


def extract_baseline_gene(value: str) -> str | None:
    if value.endswith(BASELINE_POSITIVE_SUFFIX):
        gene = value[: -len(BASELINE_POSITIVE_SUFFIX)]
        # Only an explicit genetic assessment can supply this baseline driver.
        return "ERBB2" if gene == "HER2" else gene
    return None


def extract_trend_gene(description: str) -> str | None:
    """Older exports contain a HER2 trend inferred solely from receptor status."""
    if not description.startswith(POST_TREATMENT_PREFIX):
        return None
    gene = description[len(POST_TREATMENT_PREFIX) :].strip()
    return gene if gene and gene != "HER2" else None


def parse_clone_genes(value: str) -> list[str]:
    genes = [gene.strip() for gene in value.split(";") if gene.strip()]
    if "HER2" in genes:
        raise ValueError(
            "Legacy HER2 clone found. Rebuild clone groups and proportions from "
            "observations.csv before generating variant observations and MAFs."
        )
    return genes


def signature_key(signature: tuple[str, ...]) -> str:
    return "|".join(f"t{i}:{state}" for i, state in enumerate(signature))


def mixed_signature_key(signatures: list[tuple[str, ...]]) -> str:
    unique = {sig for sig in signatures}
    if len(unique) == 1:
        return signature_key(signatures[0])
    return "mixed:multiple-signatures"


def collapse_signatures(signatures: list[tuple[str, ...]]) -> tuple[str, ...]:
    if not signatures:
        return tuple()
    if len(signatures) == 1:
        return signatures[0]

    length = max(len(signature) for signature in signatures)
    collapsed: list[str] = []
    for index in range(length):
        states = [
            signature[index]
            for signature in signatures
            if index < len(signature)
        ]
        if not states:
            collapsed.append("unknown")
            continue
        if index == 0:
            collapsed.append("present")
            continue
        if "increasing" in states:
            collapsed.append("increasing")
        elif "decreasing" in states:
            collapsed.append("decreasing")
        elif "stable" in states:
            collapsed.append("stable")
        elif "unknown" in states:
            collapsed.append("unknown")
        elif "missing" in states:
            collapsed.append("missing")
        else:
            collapsed.append(states[0])

    return tuple(collapsed)


def trend_priority(later_states: list[str]) -> int:
    if any(state in {"increasing", "decreasing"} for state in later_states):
        return 0
    if any(state == "stable" for state in later_states):
        return 1
    return 2


def all_signatures_strictly_decreasing(
    gene_signatures: dict[str, tuple[str, ...]]
) -> bool:
    if not gene_signatures:
        return False
    for signature in gene_signatures.values():
        later_states = signature[1:]
        if not later_states:
            return False
        if any(state != "decreasing" for state in later_states):
            return False
    return True


def treatment_budget(total_driver_genes: int) -> int:
    return TREATMENT_BUDGET_BY_TARGET.get(total_driver_genes, 0)


def infer_survival(patient_data: dict) -> str:
    if WORSENING_VALUE in patient_data["responses"]:
        return "no"
    if IMPROVING_VALUE in patient_data["responses"]:
        return "yes"
    return "yes"


def eligible_groups(patient_data: dict, survival: str) -> set[str]:
    groups: set[str] = set()
    er_positive = patient_data["er_status"] == HER2_POSITIVE_VALUE or patient_data["er_status"] == "Positive (qualifier value)"
    pr_positive = patient_data["pr_status"] == "Positive (qualifier value)"
    her2_positive = patient_data["her2_status"] == HER2_POSITIVE_VALUE
    triple_negative = (
        patient_data["her2_status"] != HER2_POSITIVE_VALUE
        and patient_data["er_status"] != "Positive (qualifier value)"
        and patient_data["pr_status"] != "Positive (qualifier value)"
    )
    advanced_stage = any(stage in ADVANCED_STAGES for stage in patient_data["stage_values"])

    if triple_negative or advanced_stage:
        groups.add("chemo")
    if er_positive or pr_positive:
        groups.add("endocrine")
    if her2_positive:
        groups.add("her2")
    if er_positive and pr_positive:
        groups.add("cdk46")
    if survival == "no":
        return groups
    return groups


def choose_gene_from_pool(
    pool: list[str],
    available_genes: set[str],
    gene_trends: dict[str, dict[str, str]],
    trend_dates: list[str],
) -> str | None:
    candidates = [gene for gene in pool if gene in available_genes]
    if not candidates:
        return None
    candidates.sort(
        key=lambda gene: (
            trend_priority([gene_trends.get(gene, {}).get(date, "missing") for date in trend_dates]),
            pool.index(gene),
            gene,
        )
    )
    return candidates[0]


def infer_random_driver_genes(patient_data: dict, trend_dates: list[str]) -> set[str]:
    available_genes = set(patient_data["baseline_driver_genes"])
    budget = treatment_budget(len(available_genes))
    if not available_genes:
        return set()
    survival = infer_survival(patient_data)
    groups = eligible_groups(patient_data, survival)
    eligible = [group for group in GROUP_ORDER if group in groups]
    if survival == "yes":
        draws = [SENSITIVE_POOLS[group][i] for i in (0, 1) for group in eligible]
    else:
        draws = []
        for index, group in enumerate(eligible):
            pools = RESISTANCE_POOLS[group]
            # Keep the existing first-draw inference. Only add the second
            # HER2 draw if both slots fit after earlier resistance groups,
            # which each use two slots in Synthea.
            if group == "her2" and budget < 2 * (index + 1):
                pools = pools[:1]
            draws.extend(pools)

    # ERBB2 can only come from the second HER2 draw. Reserve that slot even
    # when follow-up is incomplete or a shared gene has a stronger trend.
    erbb2_assigned = "ERBB2" in available_genes
    if erbb2_assigned:
        available_genes.remove("ERBB2")
        budget -= 1

    for pool in draws:
        if budget <= 0:
            break
        if erbb2_assigned and "ERBB2" in pool:
            continue
        gene = choose_gene_from_pool(pool, available_genes, patient_data["gene_trends"], trend_dates)
        if gene is not None:
            available_genes.remove(gene)
            budget -= 1

    return available_genes


def subtype_flags(patient_data: dict) -> dict[str, bool]:
    er_positive = patient_data["er_status"] == "Positive (qualifier value)"
    pr_positive = patient_data["pr_status"] == "Positive (qualifier value)"
    her2_positive = patient_data["her2_status"] == HER2_POSITIVE_VALUE
    aggressive = (
        (not er_positive and not pr_positive and not her2_positive)
        or any(stage in ADVANCED_STAGES for stage in patient_data["stage_values"])
    )
    luminal_like = er_positive or pr_positive
    lobular_like = "CDH1" in patient_data["baseline_driver_genes"]
    return {
        "er_positive": er_positive,
        "pr_positive": pr_positive,
        "her2_positive": her2_positive,
        "aggressive": aggressive,
        "luminal_like": luminal_like,
        "lobular_like": lobular_like,
    }


def founder_category(gene: str) -> int:
    if gene in FOUNDER_TIER_GENES:
        return 0
    if gene in CONTEXT_FOUNDER_GENES:
        return 1
    if gene in FALLBACK_PRIORITY_GENES:
        return 2
    return 3


def founder_rank(gene: str, flags: dict[str, bool], candidate_genes: set[str],
                 treatment_genes: set[str]) -> tuple:
    category = founder_category(gene)
    subtype_score = 0

    if flags["lobular_like"]:
        if gene == "CDH1":
            subtype_score -= 30
        elif gene == "PIK3CA" and "CDH1" in candidate_genes:
            subtype_score -= 20

    if flags["aggressive"] and gene in {"TP53", "PTEN"}:
        subtype_score -= 25

    if flags["luminal_like"] and gene in {"PIK3CA", "GATA3", "MAP3K1"}:
        subtype_score -= 15

    if category >= 2 and gene in treatment_genes:
        subtype_score += 25
    if category >= 2 and gene in RECEPTOR_MARKER_GENES:
        subtype_score += 25
    if category >= 2 and gene in AMPLIFICATION_LIKE_GENES:
        subtype_score += 15

    fallback_index = (
        FALLBACK_PRIORITY_GENES.index(gene) if gene in FALLBACK_PRIORITY_GENES else len(FALLBACK_PRIORITY_GENES)
    )
    tier_index = (
        FOUNDER_TIER_GENES.index(gene)
        if gene in FOUNDER_TIER_GENES
        else CONTEXT_FOUNDER_GENES.index(gene)
        if gene in CONTEXT_FOUNDER_GENES
        else fallback_index
    )
    return (category, subtype_score, tier_index, gene)


def select_origin_genes(
    patient_id: str,
    patient_data: dict,
    candidate_genes: set[str],
    gene_signatures: dict[str, tuple[str, ...]],
    fallback_genes: set[str] | None = None,
) -> tuple[list[str], bool]:
    del patient_id  # Origin selection is deterministic from gene content and subtype context.

    usable_genes = set(candidate_genes)
    if not usable_genes and fallback_genes:
        usable_genes = set(fallback_genes)
    if not usable_genes:
        return [], True

    treatment_genes = treatment_assignments(patient_data)
    usable_genes = (usable_genes - treatment_genes) or usable_genes
    if "selections" in patient_data:
        # Keep a free clone available before grouping the responding genes.
        unconstrained = {
            gene for gene in usable_genes
            if all(state == "unknown" for state in gene_signatures[gene][1:])
        }
        usable_genes = unconstrained or usable_genes
        # Restore the original preference within equally constrained candidates.
        usable_genes = (usable_genes - TREATMENT_RELATED_GENES) or usable_genes

    flags = subtype_flags(patient_data)
    ranked = sorted(usable_genes, key=lambda gene: founder_rank(
        gene, flags, usable_genes, treatment_genes))
    best_category = founder_category(ranked[0])
    origin_signature = gene_signatures[ranked[0]]

    if best_category > 1:
        return [ranked[0]], False

    selected = [ranked[0]]
    for gene in ranked[1:]:
        if len(selected) >= 2:
            break
        if founder_category(gene) > 1:
            break
        if gene_signatures[gene] != origin_signature:
            continue
        selected.append(gene)

    return sorted(selected), False


def treatment_assignments(patient_data: dict) -> set[str]:
    if "selections" not in patient_data:
        return TREATMENT_RELATED_GENES  # Exploratory reconstruction of historical exports only.
    return {gene for gene, draw in patient_data["selections"].items() if not draw.general}


def deterministic_shuffle(patient_id: str, genes: list[str], salt: str = "") -> list[str]:
    ordered = sorted(genes)
    rng = random.Random(f"{patient_id}:{salt}")
    rng.shuffle(ordered)
    return ordered


def choose_all_decreasing_origin_gene(
    patient_id: str,
    patient_data: dict,
    candidate_genes: set[str],
) -> list[str]:
    if not candidate_genes:
        return []

    flags = subtype_flags(patient_data)
    usable_genes = set(candidate_genes)
    treatment_genes = treatment_assignments(patient_data)
    ranked = sorted(usable_genes, key=lambda gene: founder_rank(
        gene, flags, usable_genes, treatment_genes))
    best_rank = founder_rank(ranked[0], flags, usable_genes, treatment_genes)
    best_genes = [
        gene for gene in ranked if founder_rank(gene, flags, usable_genes, treatment_genes) == best_rank
    ]
    chosen = deterministic_shuffle(patient_id, best_genes, "all-decreasing-origin")[0]
    return [chosen]


def split_six_gene_clone(
    patient_id: str, clone_type: str, signature: tuple[str, ...], genes: list[str]
) -> list[list[str]]:
    if len(genes) <= 5:
        return [sorted(genes)]

    shuffled = deterministic_shuffle(
        patient_id, genes, f"split-six:{clone_type}:{signature_key(signature)}"
    )

    group_count = math.ceil(len(shuffled) / 5)
    base_size = len(shuffled) // group_count
    remainder = len(shuffled) % group_count
    sizes = [
        base_size + (1 if index < remainder else 0) for index in range(group_count)
    ]

    grouped: list[list[str]] = []
    cursor = 0
    for size in sizes:
        grouped.append(sorted(shuffled[cursor : cursor + size]))
        cursor += size
    return grouped


def allocate_noninformative_buckets(
    patient_id: str, genes: list[str], max_clones: int
) -> tuple[list[list[str]], list[str]]:
    if not genes:
        return [], []
    if max_clones <= 0:
        return [], sorted(genes)

    ordered = deterministic_shuffle(patient_id, genes, "origin-branch")
    bucket_count = min(max_clones, max(1, (len(ordered) + 1) // 2))
    buckets = [[] for _ in range(bucket_count)]

    index = 0
    remaining = len(ordered)
    for bucket_index in range(bucket_count):
        if remaining <= 0:
            break

        if bucket_index == 0:
            target = 2 if remaining >= 2 else 1
        else:
            minimum_needed_for_rest = bucket_count - bucket_index - 1
            target = 2 if remaining - 2 >= minimum_needed_for_rest else 1

        take = min(target, remaining)
        buckets[bucket_index].extend(ordered[index : index + take])
        index += take
        remaining -= take

    overflow_genes = ordered[index:]
    if overflow_genes:
        if bucket_count > 1:
            overflow_order = list(range(1, bucket_count))
            rng = random.Random(f"{patient_id}:overflow")
            rng.shuffle(overflow_order)
            for offset, gene in enumerate(overflow_genes):
                buckets[overflow_order[offset % len(overflow_order)]].append(gene)
            overflow_genes = []
        else:
            origin_capacity = max(0, 3 - len(buckets[0]))
            if origin_capacity:
                buckets[0].extend(overflow_genes[:origin_capacity])
                overflow_genes = overflow_genes[origin_capacity:]

    return [sorted(bucket) for bucket in buckets if bucket], overflow_genes


def resolve_response_trends(patient_id: str, patient: dict) -> None:
    """Resolve unavoidable conflicts once, before grouping or selecting alleles.

    If every gene must move in the same direction at a visit, no regrouping
    can make relative shares sum to 100%. One unconstrained founder suffices
    for every such visit. Preserve the original single-clone exception.
    """
    draws = patient["selections"]
    dates = sorted(patient["trend_dates"])
    trends = patient["gene_trends"]
    patient["proposed_trends"] = dict(trends)
    if not dates or not draws:
        return
    for gene in draws:
        for date in dates:
            if trends.get(gene, {}).get(date) not in {"increasing", "decreasing", "stable", "unknown"}:
                raise ValueError(f"Missing or invalid trend for {patient_id}, {gene}, {date}")
    if len(draws) <= 2 and len({tuple(trends[g][d] for d in dates) for g in draws}) == 1:
        return

    conflicts = []
    for index, date in enumerate(dates, 1):
        labels = {trends[g][date] for g in draws}
        if labels == {"increasing"} or labels == {"decreasing"}:
            conflicts.append(f"t{index}_all_{labels.pop()}")
    if not conflicts:
        return

    general = {gene for gene, draw in draws.items() if draw.general}
    if not general:
        raise ValueError(f"{patient_id}: conflicting trends with no general driver to release")
    flags = subtype_flags(patient)
    treatment = treatment_assignments(patient)
    gene = min(general, key=lambda g: founder_rank(g, flags, general, treatment))
    draws[gene] = replace(draws[gene], release_reason=";".join(conflicts))
    trends[gene] = {date: "unknown" for date in dates}


def load_patient_data(observations_path: Path, *, legacy: bool = False) -> dict[str, dict]:
    baselines = {}
    selection_path = observations_path.with_name(FILENAME)
    if legacy and selection_path.exists():
        raise ValueError(f"Cannot bypass recorded selections at {selection_path}")
    patients: dict[str, dict] = defaultdict(
        lambda: {
            "genomic_dates": set(),
            "baseline_driver_genes": set(),
            "trend_dates": set(),
            "gene_trends": defaultdict(dict),
            "her2_status": None,
            "er_status": None,
            "pr_status": None,
            "stage_values": set(),
            "responses": set(),
        }
    )

    with observations_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            patient_id = row["PATIENT"].strip()
            description = row["DESCRIPTION"].strip()
            value = row["VALUE"].strip()
            date = row["DATE"].strip()
            patient = patients[patient_id]

            if description == GENETIC_ASSESSMENT_DESCRIPTION:
                patient["genomic_dates"].add(date)
                gene = extract_baseline_gene(value)
                if gene:
                    patient["baseline_driver_genes"].add(gene)
                    if (patient_id, gene) in baselines and not legacy:
                        raise ValueError(f"Duplicate baseline assessment for {patient_id}, {gene}")
                    baselines[patient_id, gene] = date
                continue

            if description == HER2_IHC_DESCRIPTION:
                patient["her2_status"] = value
                continue

            if description == ER_IHC_DESCRIPTION:
                patient["er_status"] = value
                continue

            if description == PR_IHC_DESCRIPTION:
                patient["pr_status"] = value
                continue

            if description == STAGE_DESCRIPTION:
                patient["stage_values"].add(value)
                continue

            if description == RESPONSE_DESCRIPTION:
                patient["responses"].add(value)
                continue

            gene = extract_trend_gene(description)
            if gene:
                previous = patient["gene_trends"][gene].get(date)
                if not legacy and previous is not None and value != previous:
                    raise ValueError(f"Conflicting trends for {patient_id}, {gene}, {date}")
                patient["trend_dates"].add(date)
                patient["gene_trends"][gene][date] = value

    if legacy:
        print("Exploratory legacy reconstruction: selection sources are inferred.", file=sys.stderr)
        return patients

    selections = load_selections(selection_path, baselines)
    for patient_id, patient in patients.items():
        genes = patient["baseline_driver_genes"]
        patient["selections"] = {gene: selections[patient_id, gene] for gene in genes}
        if not genes:
            continue  # The export window can exclude the entire baseline.
        extra = patient["gene_trends"].keys() - genes
        if extra:
            raise ValueError(f"Follow-up genes without baseline for {patient_id}: {sorted(extra)}")
        resolve_response_trends(patient_id, patient)
    return patients


def patient_order_from_observations(observations_path: Path) -> list[str]:
    baseline_seen: list[str] = []
    fallback_seen: list[str] = []
    baseline_ids: set[str] = set()
    fallback_ids: set[str] = set()

    with observations_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            patient_id = row["PATIENT"].strip()
            description = row["DESCRIPTION"].strip()
            if description == GENETIC_ASSESSMENT_DESCRIPTION:
                if patient_id not in baseline_ids:
                    baseline_ids.add(patient_id)
                    baseline_seen.append(patient_id)
                continue

            if extract_trend_gene(description):
                if patient_id not in baseline_ids and patient_id not in fallback_ids:
                    fallback_ids.add(patient_id)
                    fallback_seen.append(patient_id)

    # A baseline assessment can appear after the patient's first follow-up.
    return baseline_seen + [patient_id for patient_id in fallback_seen if patient_id not in baseline_ids]


def clone_signature_for_genes(
    genes: list[str], gene_signatures: dict[str, tuple[str, ...]]
) -> tuple[str, ...]:
    return collapse_signatures([gene_signatures[gene] for gene in genes if gene in gene_signatures])


def signature_state_for_date(patient_data: dict, gene: str, date: str) -> str:
    return patient_data["gene_trends"].get(gene, {}).get(date, "unknown")


def baseline_date(patient_data: dict) -> str | None:
    if patient_data["genomic_dates"]:
        return min(patient_data["genomic_dates"])
    return None


def build_clone_rows(
    patients: dict[str, dict], patient_order: list[str] | None = None
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []

    if patient_order is None:
        ordered_patient_ids = list(patients)
    else:
        ordered_patient_ids = [patient_id for patient_id in patient_order if patient_id in patients]
        ordered_patient_ids.extend(
            patient_id for patient_id in patients if patient_id not in set(ordered_patient_ids)
        )

    for patient_id in ordered_patient_ids:
        patient = patients[patient_id]
        trend_dates = sorted(patient["trend_dates"])
        t0 = baseline_date(patient)
        if t0 is None:
            continue
        genes = sorted(
            set(patient["baseline_driver_genes"])
            | set(patient["gene_trends"].keys())
        )

        if not genes:
            continue

        if not trend_dates:
            continue

        gene_signatures = {
            gene: tuple(
                ["present", *[signature_state_for_date(patient, gene, date) for date in trend_dates]]
            )
            for gene in genes
        }

        if len(genes) <= 2 and len({gene_signatures[gene] for gene in genes}) == 1:
            rows.append(
                {
                    "patient_id": patient_id,
                    "clone_id": "clone_1",
                    "clone_type": "founding",
                    "parent_clone_id": "",
                    "timepoint_dates": ";".join([d for d in [t0, *trend_dates] if d]),
                    "signature_key": signature_key(gene_signatures[genes[0]]),
                    "gene_count": str(len(genes)),
                    "genes": ";".join(genes),
                    "cumulative_gene_count": str(len(genes)),
                }
            )
            continue

        selections = patient.get("selections")
        if selections is not None:
            random_driver_genes = {g for g, draw in selections.items() if draw.general}
            origin_genes, implicit_origin = select_origin_genes(
                patient_id, patient, random_driver_genes, gene_signatures, set(genes)
            )
        elif all_signatures_strictly_decreasing(gene_signatures):
            # Every gene has an informative trend, so none needs the
            # noninformative random-driver grouping below.
            random_driver_genes = set()
            origin_genes = choose_all_decreasing_origin_gene(
                patient_id, patient, set(genes)
            )
            implicit_origin = False
        else:
            random_driver_genes = infer_random_driver_genes(patient, trend_dates)
            origin_genes, implicit_origin = select_origin_genes(
                patient_id, patient, random_driver_genes, gene_signatures, set(genes)
            )
        remaining_random_genes = set(random_driver_genes) - set(origin_genes)
        noninformative_random_genes = sorted(
            gene
            for gene in remaining_random_genes
            if all(state in NONINFORMATIVE_STATES for state in gene_signatures[gene][1:])
        )
        branch_signature_groups: dict[tuple[str, ...], list[str]] = defaultdict(list)
        for gene in noninformative_random_genes:
            branch_signature_groups[gene_signatures[gene]].append(gene)

        if origin_genes and not implicit_origin:
            origin_signature = gene_signatures[origin_genes[0]]
            origin_capacity = max(0, 3 - len(origin_genes))
            matching_branch_genes = branch_signature_groups.get(origin_signature, [])
            if origin_capacity and matching_branch_genes:
                absorbed = deterministic_shuffle(
                    patient_id, matching_branch_genes, "origin-absorb"
                )[:origin_capacity]
                origin_genes = sorted(set(origin_genes) | set(absorbed))
                remaining_matching = sorted(
                    gene for gene in matching_branch_genes if gene not in set(absorbed)
                )
                if remaining_matching:
                    branch_signature_groups[origin_signature] = remaining_matching
                else:
                    branch_signature_groups.pop(origin_signature, None)

        late_signature_groups: dict[tuple[str, ...], list[str]] = defaultdict(list)

        for gene in genes:
            if gene in noninformative_random_genes or gene in origin_genes:
                continue
            late_signature_groups[gene_signatures[gene]].append(gene)

        for signature in list(branch_signature_groups):
            if signature in late_signature_groups:
                late_signature_groups[signature].extend(branch_signature_groups.pop(signature))

        def is_unknown_signature(signature: tuple[str, ...]) -> bool:
            return all(state in NONINFORMATIVE_STATES for state in signature[1:])

        if late_signature_groups:
            mergeable_genes: list[tuple[str, tuple[str, ...], str]] = []
            for signature, genes_in_branch in list(branch_signature_groups.items()):
                for gene in genes_in_branch:
                    mergeable_genes.append(("branch", signature, gene))

            for signature, genes_in_late in list(late_signature_groups.items()):
                if is_unknown_signature(signature):
                    for gene in genes_in_late:
                        if selections is None or selections[gene].general:
                            mergeable_genes.append(("late", signature, gene))

            target_late_signatures = [
                signature
                for signature in sorted(late_signature_groups, key=signature_key)
                if not is_unknown_signature(signature)
            ]

            if mergeable_genes:
                target_slots: list[tuple[str, tuple[str, ...] | None]] = []
                founding_capacity = max(0, 3 - len(origin_genes))
                target_slots.extend([("founding", None)] * founding_capacity)
                for signature in target_late_signatures:
                    late_capacity = max(0, 5 - len(late_signature_groups[signature]))
                    target_slots.extend([("late", signature)] * late_capacity)

                if target_slots:
                    shuffled_mergeable_genes = deterministic_shuffle(
                        patient_id,
                        [gene for _, _, gene in mergeable_genes],
                        "passenger-merge",
                    )
                    slot_rng = random.Random(f"{patient_id}:passenger-slots")
                    slot_rng.shuffle(target_slots)
                    gene_to_source = {gene: (source_kind, signature) for source_kind, signature, gene in mergeable_genes}

                    for gene, (slot_kind, slot_signature) in zip(shuffled_mergeable_genes, target_slots):
                        if slot_kind == "founding":
                            origin_genes = sorted(set(origin_genes) | {gene})
                        else:
                            late_signature_groups[slot_signature].append(gene)

                        source_kind, source_signature = gene_to_source[gene]
                        source_groups = branch_signature_groups if source_kind == "branch" else late_signature_groups
                        remaining = [existing for existing in source_groups[source_signature] if existing != gene]
                        if remaining:
                            source_groups[source_signature] = remaining
                        else:
                            source_groups.pop(source_signature, None)

        treatment_genes = treatment_assignments(patient)

        def pop_unknown_non_treatment_random_gene() -> str | None:
            candidates: list[tuple[int, int, str, tuple[str, ...], str]] = []

            for signature, genes_in_branch in branch_signature_groups.items():
                if not is_unknown_signature(signature):
                    continue
                for gene in genes_in_branch:
                    if gene in treatment_genes:
                        continue
                    candidates.append((len(genes_in_branch), 0, gene, signature, "branch"))

            for signature, genes_in_late in late_signature_groups.items():
                if not is_unknown_signature(signature):
                    continue
                for gene in genes_in_late:
                    if gene in treatment_genes:
                        continue
                    candidates.append((len(genes_in_late), 1, gene, signature, "late"))

            if not candidates:
                return None

            _, _, gene, signature, source_kind = min(candidates)
            source_groups = branch_signature_groups if source_kind == "branch" else late_signature_groups
            remaining = [existing for existing in source_groups[signature] if existing != gene]
            if remaining:
                source_groups[signature] = remaining
            else:
                source_groups.pop(signature, None)
            return gene

        if origin_genes == ["PGR"]:
            donor_gene = pop_unknown_non_treatment_random_gene()
            if donor_gene is not None and len(origin_genes) < 3:
                origin_genes = ["PGR", donor_gene]

        for signature in sorted(late_signature_groups, key=signature_key):
            grouped_genes = late_signature_groups.get(signature)
            if grouped_genes != ["PGR"]:
                continue
            donor_gene = pop_unknown_non_treatment_random_gene()
            if donor_gene is None:
                continue
            if len(grouped_genes) < 5:
                late_signature_groups[signature] = ["PGR", donor_gene]

        clone_rows: list[dict[str, str]] = []
        patient_timepoints = ";".join([d for d in [t0, *trend_dates] if d])
        sorted_late_signatures = sorted(late_signature_groups, key=signature_key)
        late_groups: list[tuple[tuple[str, ...], list[str]]] = []
        for signature in sorted_late_signatures:
            for grouped_genes in split_six_gene_clone(
                patient_id, "late", signature, late_signature_groups[signature]
            ):
                late_groups.append((signature, list(grouped_genes)))

        orphan_unknown_genes: list[str] = []
        for signature in sorted(branch_signature_groups, key=signature_key):
            if not is_unknown_signature(signature):
                continue
            orphan_unknown_genes.extend(sorted(branch_signature_groups[signature]))

        if late_groups and orphan_unknown_genes:
            target_slots: list[int] = []
            for index, (_, grouped_genes) in enumerate(late_groups):
                capacity = max(0, 5 - len(grouped_genes))
                target_slots.extend([index] * capacity)

            if target_slots:
                shuffled_genes = deterministic_shuffle(
                    patient_id, orphan_unknown_genes, "late-unknown-merge"
                )
                slot_rng = random.Random(f"{patient_id}:late-unknown-slots")
                slot_rng.shuffle(target_slots)

                assigned_genes: set[str] = set()
                for gene, target_index in zip(shuffled_genes, target_slots):
                    late_groups[target_index][1].append(gene)
                    assigned_genes.add(gene)

                if assigned_genes:
                    for signature in list(branch_signature_groups):
                        if not is_unknown_signature(signature):
                            continue
                        remaining = [
                            gene
                            for gene in branch_signature_groups[signature]
                            if gene not in assigned_genes
                        ]
                        if remaining:
                            branch_signature_groups[signature] = remaining
                        else:
                            branch_signature_groups.pop(signature, None)

                late_groups = [
                    (signature, sorted(grouped_genes))
                    for signature, grouped_genes in late_groups
                ]

        branch_groups: list[tuple[tuple[str, ...], list[str]]] = []
        for signature in sorted(branch_signature_groups, key=signature_key):
            for gene_chunk in split_six_gene_clone(
                patient_id, "branch", signature, branch_signature_groups[signature]
            ):
                branch_groups.append((signature, gene_chunk))

        clone_counter = 1
        cumulative_ancestry: list[str] = []

        founding_signature = (
            ("present", *["unknown"] * len(trend_dates))
            if implicit_origin
            else clone_signature_for_genes(origin_genes, gene_signatures)
        )
        clone_rows.append(
            {
                "patient_id": patient_id,
                "clone_id": "clone_1",
                "clone_type": "founding",
                "parent_clone_id": "",
                "timepoint_dates": patient_timepoints,
                "signature_key": signature_key(founding_signature),
                "gene_count": str(len(origin_genes)),
                "genes": ";".join(origin_genes),
                "cumulative_gene_count": str(len(origin_genes)),
            }
        )
        cumulative_ancestry = sorted(origin_genes)
        last_early_clone_id = "clone_1"
        clone_counter += 1

        for signature, bucket_genes in branch_groups:
            clone_id = f"clone_{clone_counter}"
            cumulative_ancestry = sorted(set(cumulative_ancestry) | set(bucket_genes))
            clone_rows.append(
                {
                    "patient_id": patient_id,
                    "clone_id": clone_id,
                    "clone_type": "branch",
                    "parent_clone_id": last_early_clone_id,
                    "timepoint_dates": patient_timepoints,
                    "signature_key": signature_key(signature),
                    "gene_count": str(len(bucket_genes)),
                    "genes": ";".join(bucket_genes),
                    "cumulative_gene_count": str(len(cumulative_ancestry)),
                }
            )
            last_early_clone_id = clone_id
            clone_counter += 1

        base_ancestry = list(cumulative_ancestry)
        for signature, grouped_genes in late_groups:
            cumulative_genes = sorted(set(base_ancestry) | set(grouped_genes))
            clone_rows.append(
                {
                    "patient_id": patient_id,
                    "clone_id": f"clone_{clone_counter}",
                    "clone_type": "late",
                    "parent_clone_id": last_early_clone_id,
                    "timepoint_dates": patient_timepoints,
                    "signature_key": signature_key(signature),
                    "gene_count": str(len(grouped_genes)),
                    "genes": ";".join(grouped_genes),
                    "cumulative_gene_count": str(len(cumulative_genes)),
                }
            )
            clone_counter += 1

        rows.extend(clone_rows)

    return rows


def write_rows(output_path: Path, rows: list[dict[str, str]]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "patient_id",
                "clone_id",
                "clone_type",
                "parent_clone_id",
                "timepoint_dates",
                "signature_key",
                "gene_count",
                "genes",
                "cumulative_gene_count",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    args = parse_args()
    repo_root = Path(__file__).resolve().parents[2]

    observations_path = args.observations or newest_observations_csv(repo_root)
    if not observations_path.exists():
        raise FileNotFoundError(f"Observations file not found: {observations_path}")

    output_path = args.output or observations_path.with_name(DEFAULT_OUTPUT_NAME)

    patients = load_patient_data(observations_path, legacy=args.legacy_infer_selection)
    patient_order = patient_order_from_observations(observations_path)
    rows = build_clone_rows(patients, patient_order=patient_order)
    write_rows(output_path, rows)

    patient_count = len({row["patient_id"] for row in rows})
    print(f"Input observations: {observations_path}")
    print(f"Wrote clone groups: {output_path}")
    print(f"Patients with clone output: {patient_count}")
    print(f"Total clone rows: {len(rows)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
