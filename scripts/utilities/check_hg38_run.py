#!/usr/bin/env python3
"""Independently check that the observations and clone MAF files of a run agree.

Imports nothing from the pipeline, so it does not share the pipeline's errors: SNV
positions are lifted from the original hg19 positions with a separate chain-file reader,
and hg38 reference bases are read with samtools. Exits 1 if any check fails.
"""

import argparse
import csv
import gzip
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

COMPLEMENT = dict(zip("ACGT", "TGCA"))


def read_table(path, delimiter=","):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def her2_tests(rows):
    """Compare the original clinical fields, including duplicate test results."""
    return Counter(
        tuple(row[key] for key in ("DATE", "PATIENT", "ENCOUNTER", "CATEGORY", "CODE",
                                   "DESCRIPTION", "VALUE", "UNITS", "TYPE"))
        for row in rows if row["CODE"] in {"85319-2", "85318-4"}
    )


def read_chain(path):
    """Source chromosome -> sorted (start, end, target, target start, strand, target size)."""
    blocks = defaultdict(list)
    with gzip.open(path, "rt") as handle:
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "chain":
                source, s = fields[2], int(fields[5])
                target, size, strand, t = fields[7], int(fields[8]), fields[9], int(fields[10])
                continue
            length = int(fields[0])
            blocks[source].append((s, s + length, target, t, strand, size))
            if len(fields) == 3:
                s += length + int(fields[1])
                t += length + int(fields[2])
    # Sorted by position in windows, so that each lookup reads only a few blocks.
    index = defaultdict(list)
    for source, values in blocks.items():
        for block in values:
            for window in range(block[0] // 100_000, (block[1] - 1) // 100_000 + 1):
                index[source, window].append(block)
    return index


def lift(index, chrom, pos):
    """All (chromosome, 1-based position, strand) hits for a 1-based position."""
    for s, e, target, t, strand, size in index[chrom, (pos - 1) // 100_000]:
        if s <= pos - 1 < e:
            q = t + pos - 1 - s
            yield target, q + 1 if strand == "+" else size - q, strand


def reference_bases(fasta, regions):
    with tempfile.TemporaryDirectory() as directory:
        # Index a link, so that nothing is written next to the original file.
        link = Path(directory) / Path(fasta).name
        link.symlink_to(Path(fasta).resolve())
        if subprocess.run(["samtools", "faidx", str(link)], capture_output=True).returncode:
            unpacked = link.with_name("reference.fa")
            with gzip.open(fasta, "rb") as source, unpacked.open("wb") as target:
                while chunk := source.read(1 << 20):
                    target.write(chunk)
            link = unpacked
        names = Path(directory) / "regions.txt"
        names.write_text("".join(f"{c}:{s}-{e}\n" for c, s, e in regions))
        output = subprocess.run(
            ["samtools", "faidx", str(link), "-r", str(names)], check=True, capture_output=True, text=True
        ).stdout
    entries = (entry.split("\n", 1) for entry in output.split(">")[1:])
    return {name: bases.replace("\n", "").upper() for name, bases in entries}


def vcf_to_maf(row):
    """Alleles of an observation (VCF style) in MAF style."""
    ref, alt, pos = row["reference_allele"], row["alternate_allele"], int(row["position"])
    chrom = row["chromosome"].removeprefix("chr")
    if len(ref) == len(alt):
        return chrom, pos, ref, alt
    if len(ref) > len(alt):
        return chrom, pos + len(alt), ref[len(alt) :], "-"
    return chrom, pos + len(ref) - 1, "-", alt[len(ref) :]


def check_run(run, fasta, chain):
    results = Counter()
    failures = defaultdict(list)

    def check(name, passed, detail=""):
        results[name] += 1
        if not passed:
            failures[name].append(str(detail)[:200])

    folder = run / "csv"
    proportions = read_table(folder / "breast_cancer_clone_proportions.csv")
    patients = {row["Id"] for row in read_table(folder / "patients.csv")}
    index = read_chain(chain)
    samples = {}
    drivers = defaultdict(set)
    regions = defaultdict(set)
    maf_rows = Counter()

    for clone in proportions:
        patient, clone_id = clone["patient_id"], clone["clone_id"]
        key = f"{patient}:{clone_id}"
        for column, value in clone.items():
            if re.fullmatch(r"t\d+_date", column) and value:
                samples[patient, value] = f"{patient}:tumor:{column[:-5]}"
        check("clone belongs to a patient of the run", patient in patients, key)
        files = list((run / "maf_files" / patient).glob(f"{clone_id}_*.maf"))
        check("one MAF file per clone", len(files) == 1, key)
        if len(files) != 1:
            continue
        rows = read_table(files[0], "\t")
        expected = {gene.strip() for gene in clone["genes"].split(";") if gene.strip()}
        check("no legacy HER2 clone gene", "HER2" not in expected, key)
        found = {row["Hugo_Symbol"] for row in rows if row["mutation_origin"] == "driver"}
        check("clone MAF has exactly the clone's driver genes", expected == found, (key, expected ^ found))
        for row in rows:
            maf_rows[row["Variant_Type"]] += 1
            check("MAF variant is marked GRCh38", row["genome_assembly"] == "GRCh38", key)
            check(
                "MAF sample names are synthetic",
                (row["Donor_ID"], row["Tumor_Sample_Barcode"], row["Matched_Norm_Sample_Barcode"])
                == (patient, key, f"{patient}:normal"),
                key,
            )
            real = {v for k, v in row.items() if re.search("source.*(barcode|donor)", k, re.I) and v}
            check(
                "ICGC sample names only in source_ columns",
                real and not any(v in real for k, v in row.items() if not k.startswith("source_")),
                key,
            )
            start, ref, alt = int(row["Start_position"]), row["Reference_Allele"], row["Tumor_Seq_Allele2"]
            if ref != "-":
                regions[f"chr{row['Chromosome']}", start, start + len(ref) - 1].add(ref)
            source = re.fullmatch(r"g\.(chr\w+):(\d+)([ACGT])>([ACGT])", row["source_Genome_Change_hg19"])
            if source:
                chrom, pos, source_ref, source_alt = source.groups()
                check(
                    "SNV position agrees with a separate liftover",
                    any(
                        (target, position) == (f"chr{row['Chromosome']}", start)
                        and (ref, alt)
                        == (
                            (source_ref, source_alt)
                            if strand == "+"
                            else (COMPLEMENT[source_ref], COMPLEMENT[source_alt])
                        )
                        for target, position, strand in lift(index, chrom, int(pos))
                    ),
                    (row["source_Genome_Change_hg19"], row["Genome_Change"]),
                )
            if row["mutation_origin"] == "driver":
                drivers[patient, row["Hugo_Symbol"]].add(
                    (row["hgvs_genomic"], (row["Chromosome"], start, ref, alt))
                )

    ordered = sorted(regions)
    bases = reference_bases(fasta, ordered)
    for chrom, start, end in ordered:
        observed = bases.get(f"{chrom}:{start}-{end}")
        check("MAF reference allele matches hg38", regions[chrom, start, end] == {observed}, (chrom, start))

    observations = read_table(folder / "observations_pruned_by_clone_vaf.csv")
    if (folder / "observations.csv").is_file():
        raw = read_table(folder / "observations.csv")
        check("clinical HER2 tests preserved", her2_tests(raw) == her2_tests(observations))
        explicit = {
            row["PATIENT"] for row in raw
            if (row["DESCRIPTION"] == "Genetic variant assessment"
                and row["VALUE"] in {"ERBB2 mutation positive", "HER2 mutation positive"})
            or row["DESCRIPTION"] == "Post-treatment clone trend ERBB2"
        }
        unsupported = {patient for patient, gene in drivers if gene == "ERBB2"} - explicit
        check("ERBB2 drivers have separate genomic evidence", not unsupported, sorted(unsupported))
    reported = set()
    for row in observations:
        check("no hg19 in the observations", not re.search("hg19|GRCh37", " ".join(row.values())), row)
        if row["CODE"] != "81290-9":
            continue
        gene = row["DESCRIPTION"].split(" mutation found")[0].strip()
        reported.add((row["PATIENT"], gene))
        check("observation is marked GRCh38", row["genome_assembly"] == "GRCh38", row)
        check(
            "observed variant = driver variant in the clone MAF",
            drivers[row["PATIENT"], gene] == {(row["VALUE"], vcf_to_maf(row))},
            (row["PATIENT"], gene, row["VALUE"]),
        )
        check(
            "observation sample matches the sequencing date",
            row["sample_id"] and row["sample_id"] == samples.get((row["PATIENT"], row["DATE"])),
            (row["sample_id"], row["DATE"]),
        )
        if len(row["reference_allele"]) == len(row["alternate_allele"]) == 1:
            number = {"X": "23", "Y": "24"}.get(row["chromosome"][3:], row["chromosome"][3:])
            check(
                "HGVS text matches the alleles",
                re.fullmatch(
                    rf"NC_0*{number}\.\d+:g\.{row['position']}"
                    rf"{row['reference_allele']}>{row['alternate_allele']}",
                    row["VALUE"],
                ),
                row["VALUE"],
            )
        else:
            check("HGVS text is a genomic change", re.match(r"NC_0000\d\d\.\d+:g\.", row["VALUE"]), row["VALUE"])

    assignments = read_table(folder / "breast_cancer_driver_assignments.csv")
    unreported = {(r["patient_id"], r["gene"]) for r in assignments if r["clinical_status"] != "reported"}
    check("unreported drivers are listed", set(drivers) - reported == unreported, set(drivers) - reported)
    for patient in {row["patient_id"] for row in proportions}:
        own = run / "maf_files" / patient / "clone_proportions.csv"
        check(
            "patient folder has its clone proportions",
            own.is_file() and read_table(own) == [r for r in proportions if r["patient_id"] == patient],
            patient,
        )

    print(f"Clones: {len(proportions)}; MAF variants: {dict(maf_rows)}; reported drivers: {len(reported)}")
    for name, count in results.items():
        bad = failures[name]
        print("FAIL" if bad else "ok  ", f"{name}: {count - len(bad)}/{count}", *map(str, bad[:3]))
    return 1 if any(failures.values()) else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path, help="Run folder with csv/ and maf_files/")
    parser.add_argument("--hg38-fasta", type=Path, required=True)
    parser.add_argument("--chain", type=Path, required=True, help="hg19ToHg38.over.chain.gz")
    args = parser.parse_args()
    return check_run(args.run_dir, args.hg38_fasta, args.chain)


if __name__ == "__main__":
    sys.exit(main())
