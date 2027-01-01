#!/usr/bin/env python3
"""Select the general breast cancer driver genes and rebuild the shared driver library.

The repository already includes the finished library, so users do not need this script.
Run it again only if the gene panel, the treatment draws or the ICGC files change.

- General genes: the 26 genes with a coding or splice-site driver mutation in the most
  breast tumours (Table S3). Genes with the same number of breast tumours are ranked by
  their number of tumours with such a mutation in all cancer types.
- Variants of the general genes: exactly these driver mutations, found in the public ICGC
  MAF by tumour, gene, position and alleles. Variants that the MAF calls silent are left out.
- Genes that only a treatment-related draw can select keep their current variants.

The output folder gets the hg19 library, the gene weights for Select_Driver_Gene and an
audit. The audit lists single tumours from Table S3, which is not part of this repository,
so use an output folder outside of it:

    python3 scripts/post_processing/build_breast_cancer_driver_library.py --output-dir /path/to/new_library

The input files are read from scripts/post_processing/resources/ unless other paths are given.

The script does not change the Synthea modules. Before using a new library:

1. Compare general_driver_gene_weights.csv with Select_Driver_Gene in tumor_driver_assignment.json
   and update the weights there if they differ.
2. If the genes differ, also update their states in tumor_driver_assignment.json and
   tumor_response_sequencing.json and the gene priorities in build_breast_cancer_clones.py, and check
   Final_Sequencing_Eligibility_Gate in breast_cancer.json. Passengers need no change, because all
   genes in Table S3 are excluded.
3. Copy only breast_cancer_driver_variants_from_maf.csv to scripts/post_processing/resources/ and
   convert it with convert_variants_to_hg38.py (see "How the hg38 files were made" in the README).
4. Update the expected numbers in scripts/tests/test_driver_library.py and run the Python tests.
   If the genes differ, also update and run BreastGeneSelectionTest.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

from breast_cancer_gene_selection import draw_pools


RESOURCES = Path(__file__).resolve().parent / "resources"
LIBRARY_NAME = "breast_cancer_driver_variants_from_maf.csv"
WEIGHTS_NAME = "general_driver_gene_weights.csv"
AUDIT_NAME = "driver_library_audit.csv"
SUMMARY_NAME = "driver_library_summary.json"
REFERENCE_TYPES = {"Breast-AdenoCa", "Breast-LobularCa"}
DRIVER_ELEMENTS = {"cds", "splice_sites"}
PANEL_SIZE = 26
Allele = tuple[str, str, str, str, str]  # gene, chromosome, position, reference, alternate


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument(
        "--driver-tsv", type=Path,
        default=RESOURCES / "TableS3_panorama_driver_mutations_ICGC_samples.controlled.tsv",
        help="PCAWG driver table (Table S3)",
    )
    parser.add_argument(
        "--maf", type=Path,
        default=RESOURCES / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf",
        help="Public ICGC MAF with hg19 coordinates (may be .gz)",
    )
    parser.add_argument(
        "--current-library", type=Path, default=RESOURCES / LIBRARY_NAME,
        help="Current hg19 driver library; variants that are still valid keep their tumour and order",
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="Folder outside this repository"
    )
    return parser.parse_args()


def maf_allele(row: dict[str, str]) -> Allele:
    return (row["Hugo_Symbol"], row["Chromosome"], row["Start_position"],
            row["Reference_Allele"], row["Tumor_Seq_Allele2"])


def load_driver_calls(path: Path) -> tuple[list[dict[str, str]], set[str]]:
    """Return the small coding and splice-site driver calls, and the reference breast tumours."""
    calls, reference = [], set()
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["ttype"] in REFERENCE_TYPES:
                reference.add(row["sample_id"])
            if row["top_category"] == "mutational" and row["driver"] in DRIVER_ELEMENTS:
                calls.append(row)
    return calls, reference


def rank_genes(
    calls: list[dict[str, str]], reference: set[str], size: int = PANEL_SIZE
) -> list[tuple[str, int, int]]:
    """Return (gene, breast tumours, tumours of all cancer types) for the general genes."""
    everywhere: dict[str, set[str]] = defaultdict(set)
    for call in calls:
        everywhere[call["gene"]].add(call["sample_id"])
    ranked = sorted(
        ((gene, len(tumours & reference), len(tumours)) for gene, tumours in everywhere.items()
         if tumours & reference),
        key=lambda item: (-item[1], -item[2], item[0]),
    )
    if len(ranked) < size:
        raise ValueError(f"Only {len(ranked)} genes have a driver mutation in the breast tumours")
    if len(ranked) > size and ranked[size - 1][1:] == ranked[size][1:]:
        raise ValueError(
            f"{ranked[size - 1][0]} and {ranked[size][0]} are tied for the last place in the panel"
        )
    return ranked[:size]


def load_source_rows(path: Path, genes: set[str], tumours: set[str]) -> dict[tuple, dict[str, str]]:
    """Read the hg19 rows of these genes and tumours; the whole MAF has several GB."""
    wanted = {gene.encode() for gene in genes}
    rows = {}
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as handle:
        header = next(handle).decode("utf-8").rstrip("\r\n").split("\t")
        for line in handle:
            if line[:line.find(b"\t")] not in wanted:
                continue
            values = line.decode("utf-8").rstrip("\r\n").split("\t")
            if len(values) != len(header):
                raise ValueError(f"{path}: malformed row for {values[0]}")
            row = dict(zip(header, values))
            if row["Tumor_Sample_Barcode"] in tumours:
                rows.setdefault((row["Tumor_Sample_Barcode"], maf_allele(row)), row)
    return rows


def library_row(row: dict[str, str], fields: list[str]) -> dict[str, str]:
    """Add the helper columns of the driver library to a MAF row."""
    helpers = {
        "helper_gene": row["Hugo_Symbol"],
        "helper_project_code": row["Project_Code"],
        "helper_variant_key": "|".join(row[name] for name in (
            "Hugo_Symbol", "Chromosome", "Start_position", "End_position",
            "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Classification")),
        "helper_is_coding_or_disruptive": "yes",
    }
    return {name: helpers[name] if name in helpers else row[name] for name in fields}


def build_library(
    calls: list[dict[str, str]],
    reference: set[str],
    panel: list[tuple[str, int, int]],
    treatment_genes: set[str],
    source_rows: dict[tuple, dict[str, str]],
    current: list[dict[str, str]],
    fields: list[str],
) -> tuple[list[dict[str, str]], list[dict[str, str]], dict[str, int]]:
    """Return the library rows, the audit rows and the counts."""
    genes = [gene for gene, _, _ in panel]
    audit = []
    evidence: dict[Allele, set[str]] = defaultdict(set)
    missing = []
    for call in calls:
        if call["gene"] not in genes or call["sample_id"] not in reference:
            continue
        allele = (call["gene"], call["chr"], call["pos"], call["ref"], call["alt"])
        row = source_rows.get((call["sample_id"], allele))
        if row is None:
            missing.append((call["sample_id"], *allele))
            continue
        silent = row["Variant_Classification"] == "Silent"
        if not silent:
            evidence[allele].add(call["sample_id"])
        audit.append({
            "gene": call["gene"],
            "tumour": call["sample_id"],
            "tumour_type": call["ttype"],
            "hg19_change": row["Genome_Change"],
            "variant_classification": row["Variant_Classification"],
            "driver_element": call["driver"],
            "driver_statement": call["driver_statement"],
            "decision": "excluded_silent" if silent else "included",
        })
    if missing:
        raise ValueError(f"{len(missing)} driver calls are not in the MAF, e.g. {missing[0]}")

    # Leaving out silent calls may not remove the only driver mutation of a gene in a tumour,
    # because the gene weights count these tumours.
    counted = {(row["gene"], row["tumour"]) for row in audit}
    supported = {(allele[0], tumour) for allele, tumours in evidence.items() for tumour in tumours}
    if counted != supported:
        raise ValueError(f"Only a silent call supports {sorted(counted - supported)}")

    treatment_only = treatment_genes - set(genes)
    library, kept = [], set()
    for row in current:
        allele = maf_allele(row)
        if allele in kept:
            continue
        if row["Hugo_Symbol"] in treatment_only:
            library.append(row)
        elif row["Tumor_Sample_Barcode"] in evidence.get(allele, ()):
            # Same variant and tumour, but with the annotations of the original MAF.
            library.append(library_row(source_rows[row["Tumor_Sample_Barcode"], allele], fields))
        else:
            continue
        kept.add(allele)
    existing = sum(allele in evidence for allele in kept)

    # A new variant found in several tumours takes its row from the first tumour ID.
    new = sorted(evidence.keys() - kept, key=lambda a: (genes.index(a[0]), a[1], int(a[2]), a[3:]))
    library.extend(
        library_row(source_rows[min(evidence[allele]), allele], fields) for allele in new
    )

    without = (set(genes) | treatment_genes) - {row["Hugo_Symbol"] for row in library}
    if without:
        raise ValueError(f"No driver variant for {sorted(without)}")
    counts = {
        "reference_tumours": len(reference),
        "general_genes": len(genes),
        "tumour_gene_pairs": len(counted),
        "matched_calls": len(audit),
        "matched_calls_without_silent": sum(row["decision"] == "included" for row in audit),
        "general_variants": len(evidence),
        "general_variants_kept_from_current_library": existing,
        "general_variants_new": len(new),
        "treatment_only_genes": len(treatment_only),
        "treatment_only_variants": len(kept) - existing,
        "genes_in_both_draws": len(treatment_genes & set(genes)),
        "variants_of_genes_in_both_draws": sum(allele[0] in treatment_genes for allele in evidence),
        "library_genes": len({row["Hugo_Symbol"] for row in library}),
        "library_variants": len(library),
    }
    return library, audit, counts


def write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    repository = Path(__file__).resolve().parents[2]
    if args.output_dir.resolve().is_relative_to(repository):
        raise SystemExit("Use an --output-dir outside the repository; the audit lists single tumours")
    for path in (args.driver_tsv, args.maf, args.current_library):
        if not path.is_file():
            raise SystemExit(f"File not found: {path}")

    calls, reference = load_driver_calls(args.driver_tsv)
    panel = rank_genes(calls, reference)
    treatment_genes = {
        gene for draw, genes in draw_pools().items() if not draw.general for gene in genes
    }
    with args.current_library.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        current, fields = list(reader), list(reader.fieldnames or [])
    source_rows = load_source_rows(args.maf, {gene for gene, _, _ in panel}, reference)
    library, audit, counts = build_library(
        calls, reference, panel, treatment_genes, source_rows, current, fields
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    total = sum(breast for _, breast, _ in panel)
    write_csv(args.output_dir / LIBRARY_NAME, fields, library)
    write_csv(
        args.output_dir / WEIGHTS_NAME,
        ["gene", "breast_tumours", "tumours_all_cancer_types", "weight"],
        [dict(gene=gene, breast_tumours=breast, tumours_all_cancer_types=pan, weight=breast / total)
         for gene, breast, pan in panel],
    )
    write_csv(args.output_dir / AUDIT_NAME, list(audit[0]), audit)
    (args.output_dir / SUMMARY_NAME).write_text(json.dumps(counts, indent=2) + "\n", encoding="utf-8")
    for name, value in counts.items():
        print(f"{name}: {value}")
    print(f"Wrote {args.output_dir / LIBRARY_NAME}")


if __name__ == "__main__":
    main()
