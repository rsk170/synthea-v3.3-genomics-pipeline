#!/usr/bin/env python3
"""Make the hg38 variant files of this repository from the hg19 ICGC variants.

The repository already includes the converted files, so users do not need this script.
The ICGC mutation calls use hg19 coordinates; every pipeline step uses only hg38.

- --maf/--output convert the breast cancer rows of the ICGC MAF. Rows without a usable
  hg38 position are left out and listed in OUTPUT.not_converted.tsv (without .gz).
- --convert INPUT OUTPUT converts a curated driver file (CSV) or a clone MAF. Every
  driver in it must convert; otherwise nothing is written.

Conversion: MAF row -> VCF record checked against hg19 -> bcftools norm on hg19 ->
Picard LiftoverVcf -> bcftools norm on hg38 -> every reference base checked on hg38.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple


csv.field_size_limit(sys.maxsize)
RESOURCES = Path(__file__).resolve().parent / "resources"
DEFAULT_OUTPUT = RESOURCES / "icgc_breast_cancer_variants_hg38.maf.gz"
ASSEMBLY = "GRCh38"
SOURCE_CHANGE = "source_Genome_Change_hg19"
HGVS = "hgvs_genomic"
# Added after Genome_Change, so the later steps carry them into the clone MAF files.
ADDED_FIELDS = ["genome_assembly", HGVS, SOURCE_CHANGE]
# Added at the end of the driver files; used for the coordinate columns in the observations.
VCF_FIELDS = ["vcf_chromosome", "vcf_position", "vcf_reference_allele", "vcf_alternate_allele"]
SUPPORTED_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y", "M"}
REQUIRED_COLUMNS = [
    "Chromosome",
    "Start_position",
    "End_position",
    "Reference_Allele",
    "Tumor_Seq_Allele1",
    "Tumor_Seq_Allele2",
    "Variant_Type",
    "Genome_Change",
]
# Reasons that belong to one variant: it has no usable hg38 position on a primary
# chromosome, or its alleles are not a simple substitution, insertion or deletion.
# Anything else can mean a wrong input file, so it always stops the conversion.
EXCLUDABLE_REASONS = {
    "vcf_liftover_rejected",
    "unsupported_target_contig",
    "unsupported_simulation_representation",
}
MAX_EXCLUDED_FRACTION = 0.01


class Record(NamedTuple):
    """One VCF record; key is 'FILE:ROW' of the source table."""

    chrom: str
    pos: int
    key: str
    ref: str
    alt: str
    flipped: bool = False


class Failure(Exception):
    def __init__(self, reason: str, detail: str = ""):
        super().__init__(f"{reason}:{detail}" if detail else reason)
        self.reason = reason


def run_command(command: list[str], **kwargs) -> None:
    try:
        subprocess.run(command, check=True, **kwargs)
    except FileNotFoundError as exc:
        raise SystemExit(f"Required command not found: {command[0]}") from exc
    except subprocess.CalledProcessError as exc:
        raise SystemExit(f"Command failed ({exc.returncode}): {' '.join(command)}") from exc


def open_text(path: Path):
    return gzip.open(path, "rt", newline="", encoding="utf-8") if path.suffix == ".gz" else path.open(
        newline="", encoding="utf-8"
    )


@contextmanager
def create_text(path: Path, compress: bool):
    """Open a text file for writing; the same content always gives the same compressed file."""
    if not compress:
        with path.open("w", newline="", encoding="utf-8") as handle:
            yield handle
        return
    with path.open("wb") as raw, gzip.GzipFile("", "wb", fileobj=raw, mtime=0) as packed:
        with io.TextIOWrapper(packed, newline="", encoding="utf-8") as handle:
            yield handle


def delimiter_for(path: Path) -> str:
    return "," if path.name.removesuffix(".gz").endswith(".csv") else "\t"


def is_repeated_header(row: dict[str, str]) -> bool:
    return row.get("Chromosome") == "Chromosome"


def normalize_chrom(raw: str) -> str | None:
    chrom = raw.strip().removeprefix("chr").removeprefix("CHR").upper()
    chrom = "M" if chrom == "MT" else chrom
    return f"chr{chrom}" if chrom in SUPPORTED_CHROMS else None


def chrom_key(chrom: str) -> tuple[int, str]:
    name = chrom.removeprefix("chr")
    return (int(name), "") if name.isdigit() else ({"X": 23, "Y": 24, "M": 25}.get(name, 999), name)


def clean_allele(value: str) -> str:
    value = (value or "").strip().upper()
    return "" if value in {"", ".", "NA", "N/A", "NULL"} else value


def choose_tumor_alt(row: dict[str, str]) -> str:
    ref = clean_allele(row["Reference_Allele"])
    allele1, allele2 = clean_allele(row["Tumor_Seq_Allele1"]), clean_allele(row["Tumor_Seq_Allele2"])
    if allele2 and allele2 != ref:
        return allele2
    if allele1 and allele1 != ref:
        return allele1
    return allele2 or allele1


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


class FastaReference:
    """Indexed FASTA. Keeps one chromosome in memory, so read positions sorted by chromosome."""

    def __init__(self, fasta: Path, cache_dir: Path):
        cache_dir.mkdir(parents=True, exist_ok=True)
        self.path = cache_dir / fasta.name
        self.path.symlink_to(fasta.resolve())
        indexed = subprocess.run(["samtools", "faidx", str(self.path)], capture_output=True, text=True)
        if indexed.returncode:
            if fasta.suffix != ".gz":
                raise SystemExit(f"Could not index {fasta}: {indexed.stderr}")
            # Ordinary gzip (as downloaded from UCSC) cannot be indexed.
            unpacked = cache_dir / fasta.name.removesuffix(".gz")
            print(f"Decompressing {fasta} for indexing")
            with gzip.open(fasta, "rb") as source, unpacked.open("wb") as target:
                shutil.copyfileobj(source, target, 1024 * 1024)
            self.path = unpacked
            run_command(["samtools", "faidx", str(self.path)])
        with open(f"{self.path}.fai") as handle:
            self.lengths = {line.split("\t")[0]: int(line.split("\t")[1]) for line in handle}
        self._loaded: str | None = None
        self._sequence = b""

    def contig(self, chrom: str) -> str | None:
        bare = chrom.removeprefix("chr")
        names = [f"chr{bare}", bare] + (["MT"] if bare == "M" else [])
        return next((name for name in names if name in self.lengths), None)

    def fetch(self, chrom: str, start: int, end: int) -> str:
        contig = self.contig(chrom)
        if contig is None:
            raise ValueError(f"contig not present in FASTA: {chrom}")
        if start < 1 or end < start:
            raise ValueError(f"invalid FASTA range: {chrom}:{start}-{end}")
        if contig != self._loaded:
            self._sequence = b""
            output = subprocess.run(
                ["samtools", "faidx", str(self.path), contig], check=True, capture_output=True
            ).stdout
            self._sequence = output.split(b"\n", 1)[1].replace(b"\n", b"")
            self._loaded = contig
        return self._sequence[start - 1 : end].decode().upper()

    def write_dictionary(self) -> None:
        """Picard versions look for the dictionary under different names."""
        name = self.path.name
        base = name.removesuffix(".gz").removesuffix(".fa").removesuffix(".fasta")
        first = self.path.with_name(f"{base}.dict")
        with first.open("w") as handle:
            run_command(["samtools", "dict", str(self.path)], stdout=handle)
        for alias in {f"{name}.dict", f"{name.removesuffix('.gz')}.dict"} - {first.name}:
            self.path.with_name(alias).symlink_to(first.name)


def row_to_record(row: dict[str, str], key: str, reference: FastaReference) -> Record:
    """MAF row -> VCF record; insertions and deletions get the reference base before them."""
    chrom = normalize_chrom(row["Chromosome"])
    if chrom is None:
        raise Failure("unsupported_contig", row["Chromosome"])
    try:
        start, end = int(row["Start_position"]), int(row["End_position"])
    except ValueError:
        raise Failure("invalid_coordinates") from None
    ref, alt = clean_allele(row["Reference_Allele"]), choose_tumor_alt(row)
    if not ref or not alt or ref == alt:
        raise Failure("missing_or_same_alt")
    try:
        if ref == "-":
            if end == start + 1:
                pos = start
            elif start == end + 1:
                pos = end
            else:
                raise Failure("ambiguous_insertion_coordinates", f"start={start};end={end}")
            ref = reference.fetch(chrom, pos, pos)
            alt = ref + alt
        elif alt == "-":
            pos = start - 1
            alt = reference.fetch(chrom, pos, pos)
            ref = alt + ref
        else:
            pos = start
        observed = reference.fetch(chrom, pos, pos + len(ref) - 1)
    except ValueError as exc:
        raise Failure("invalid_variant", str(exc)) from None
    if observed != ref:
        raise Failure("invalid_variant", f"source REF mismatch: MAF={ref}, FASTA={observed}")
    if not re.fullmatch("[ACGTN]+", ref) or not re.fullmatch("[ACGTN]+", alt):
        raise Failure("invalid_variant", f"unsupported allele characters: REF={ref};ALT={alt}")
    return Record(chrom, pos, key, ref, alt)


def write_vcf(records: list[Record], path: Path, lengths: dict[str, int]) -> None:
    with path.open("w") as handle:
        handle.write("##fileformat=VCFv4.2\n")
        handle.write('##INFO=<ID=FLIPPED,Number=0,Type=Flag,Description="hg38 strand differs from hg19">\n')
        for contig in sorted(lengths, key=chrom_key):
            if normalize_chrom(contig) == contig:
                handle.write(f"##contig=<ID={contig},length={lengths[contig]}>\n")
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in sorted(records, key=lambda r: (chrom_key(r.chrom), r.pos, r.key)):
            info = "FLIPPED" if r.flipped else "."
            handle.write(f"{r.chrom}\t{r.pos}\t{r.key}\t{r.ref}\t{r.alt}\t.\tPASS\t{info}\n")


def read_vcf(path: Path) -> list[Record]:
    records = []
    with path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, key, ref, alts, _, _, info = line.rstrip("\n").split("\t")[:8]
            flipped = bool({"FLIPPED", "ReverseComplementedAlleles"} & set(info.split(";")))
            # Lowercase reference bases only mark repeats; they are not different alleles.
            for alt in alts.split(","):
                records.append(Record(chrom, int(pos), key, ref.upper(), alt.upper(), flipped))
    return records


def bcftools_norm(source: Path, reference: FastaReference, target: Path) -> None:
    run_command(
        ["bcftools", "norm", "-f", str(reference.path), "-m", "-any", "-Ov", "-o", str(target), str(source)]
    )


def same_variant(source: Record, lifted: Record) -> bool:
    """True if liftover kept the base change, allowing for strand and indel placement."""
    if len(source.ref) != len(lifted.ref) or len(source.alt) != len(lifted.alt):
        return False
    flipped = (reverse_complement(source.ref), reverse_complement(source.alt))
    if (lifted.ref, lifted.alt) in {(source.ref, source.alt), flipped}:
        return True

    def indel_bases(record: Record) -> str | None:
        short, long = sorted((record.ref, record.alt), key=len)
        return long[len(short) :] if len(long) > len(short) and long.startswith(short) else None

    before, after = indel_bases(source), indel_bases(lifted)
    if before is None or after is None:
        return False
    # Shifting an indel along a repeat rotates its bases without changing the variant.
    return after in before * 2 or after in reverse_complement(before) * 2


def maf_coordinates(record: Record) -> tuple[int, int, str, str, str]:
    """VCF record -> MAF start, end, reference allele, tumour allele and variant type."""
    ref, alt = record.ref, record.alt
    if len(ref) == len(alt):
        kind = {1: "SNP", 2: "DNP", 3: "TNP"}.get(len(ref), "ONP")
        return record.pos, record.pos + len(ref) - 1, ref, alt, kind
    if alt.startswith(ref):
        anchor = record.pos + len(ref) - 1
        return anchor, anchor + 1, "-", alt[len(ref) :], "INS"
    if ref.startswith(alt):
        return record.pos + len(alt), record.pos + len(ref) - 1, ref[len(alt) :], "-", "DEL"
    raise Failure("unsupported_simulation_representation", f"REF={ref};ALT={alt}")


def genome_change(chrom: str, start: int, end: int, ref: str, alt: str, kind: str) -> str:
    """hg38 position in the notation of the ICGC Genome_Change column."""
    span = str(start) if start == end else f"{start}_{end}"
    change = {"INS": f"ins{alt}", "DEL": f"del{ref}"}.get(kind, f"{ref}>{alt}")
    return f"g.{chrom}:{span}{change}"


@dataclass
class Table:
    """One input file. Rows may be left out only where they are passengers or ICGC calls."""

    source: Path
    target: Path
    may_exclude_all: bool = False
    # For rows copied from a larger file: that file and the line of each copied row.
    original: Path | None = None
    original_lines: list[int] = field(default_factory=list)
    excludable_rows: set[int] = field(default_factory=set)

    def origin(self, row_number: int) -> tuple[Path, int]:
        """File and line where the user can find a row."""
        if self.original is None:
            return self.source, row_number
        return self.original, self.original_lines[row_number - 2]


def convert(
    tables: list[Table], hg19: Path, hg38: Path, chain: Path, picard: list[str], work: Path
) -> None:
    source_reference = FastaReference(hg19, work / "hg19")
    target_reference = FastaReference(hg38, work / "hg38")
    failures: dict[str, list[str]] = defaultdict(list)

    # 1. Keep only the columns needed for conversion, sorted by chromosome.
    pending = []
    for number, table in enumerate(tables):
        with open_text(table.source) as handle:
            reader = csv.DictReader(handle, delimiter=delimiter_for(table.source))
            missing = set(REQUIRED_COLUMNS) - set(reader.fieldnames or [])
            if missing:
                raise SystemExit(f"{table.source} is missing columns: {', '.join(sorted(missing))}")
            for row_number, row in enumerate(reader, 2):
                if is_repeated_header(row):
                    continue
                assembly = row.get("genome_assembly", "") or row.get("NCBI_Build", "")
                if assembly not in {"", "37", "GRCh37", "hg19"}:
                    raise SystemExit(f"{table.source}: expected hg19 variants, found {assembly}")
                if table.may_exclude_all or row.get("mutation_origin") == "passenger":
                    table.excludable_rows.add(row_number)
                pending.append((f"{number}:{row_number}", tuple(row[c] for c in REQUIRED_COLUMNS)))
    print(f"Variants to convert: {len(pending)}")
    pending.sort(key=lambda item: item[1][0])
    records = []
    for key, values in pending:
        try:
            records.append(row_to_record(dict(zip(REQUIRED_COLUMNS, values)), key, source_reference))
        except Failure as exc:
            failures[key].append(str(exc))
    keys = [key for key, _ in pending]
    del pending

    # 2. Normalize on hg19, lift over, normalize on hg38.
    paths = {name: work / f"{name}.vcf" for name in ("source", "hg19", "lifted", "rejected", "primary", "hg38")}
    write_vcf(records, paths["source"], source_reference.lengths)
    del records
    bcftools_norm(paths["source"], source_reference, paths["hg19"])
    target_reference.write_dictionary()
    run_command(
        picard
        + [
            "LiftoverVcf",
            f"I={paths['hg19']}",
            f"O={paths['lifted']}",
            f"CHAIN={chain}",
            f"REJECT={paths['rejected']}",
            f"R={target_reference.path}",
            "CREATE_INDEX=false",
            "VALIDATION_STRINGENCY=LENIENT",
        ]
    )
    with paths["rejected"].open() as handle:
        for line in handle:
            if not line.startswith("#"):
                fields = line.split("\t")
                failures[fields[2]].append(f"vcf_liftover_rejected:{fields[6]}")
    before = {record.key: record for record in read_vcf(paths["hg19"])}
    primary = []
    for record in read_vcf(paths["lifted"]):
        if not same_variant(before[record.key], record):
            failures[record.key].append("vcf_liftover_rejected:MismatchedRefAllele")
        elif normalize_chrom(record.chrom) != record.chrom:
            failures[record.key].append(f"unsupported_target_contig:{record.chrom}")
        else:
            primary.append(record)
    del before
    write_vcf(primary, paths["primary"], target_reference.lengths)
    bcftools_norm(paths["primary"], target_reference, paths["hg38"])

    # 3. Check every hg38 reference base and express the result as MAF columns.
    converted: dict[str, tuple[Record, tuple[int, int, str, str, str]]] = {}
    for record in sorted(read_vcf(paths["hg38"]), key=lambda r: (chrom_key(r.chrom), r.pos)):
        observed = target_reference.fetch(record.chrom, record.pos, record.pos + len(record.ref) - 1)
        if observed != record.ref:
            failures[record.key].append(f"target_ref_mismatch:VCF={record.ref};hg38={observed}")
        elif record.key in converted:
            failures[record.key].append("more_than_one_hg38_variant")
        else:
            try:
                converted[record.key] = record, maf_coordinates(record)
            except Failure as exc:
                failures[record.key].append(str(exc))
    for key in keys:
        if key not in converted and key not in failures:
            failures[key].append("unaccounted_conversion_output")
    check_failures(tables, failures)

    # 4. Write the results in the order of the input files.
    for number, table in enumerate(tables):
        write_table(table, number, converted, failures, target_reference)


def check_failures(tables: list[Table], failures: dict[str, list[str]]) -> None:
    """Stop unless every failed row may be left out."""
    blocking = []
    excluded: Counter = Counter()
    for key, reasons in failures.items():
        number, row = map(int, key.split(":"))
        names = {reason.partition(":")[0] for reason in reasons}
        if row in tables[number].excludable_rows and names <= EXCLUDABLE_REASONS:
            excluded[number] += 1
        else:
            path, line = tables[number].origin(row)
            blocking.append(f"{path} line {line}: {';'.join(reasons)}")
    if blocking:
        shown = "\n  ".join(sorted(blocking)[:20])
        raise SystemExit(f"{len(blocking)} variants could not be converted and may not be left out:\n  {shown}")
    for number, count in excluded.items():
        fraction = count / len(tables[number].excludable_rows)
        # A few bad rows are normal; many mean a wrong chain or genome file. The limit
        # needs enough rows to be meaningful, so a single row never trips it.
        if count > 1 and fraction > MAX_EXCLUDED_FRACTION:
            raise SystemExit(
                f"{tables[number].origin(2)[0]}: {fraction:.2%} of the variants have no hg38 position "
                f"(limit {MAX_EXCLUDED_FRACTION:.0%}); check the chain and genome files"
            )


def convert_row(
    row: dict[str, str], record: Record, coordinates: tuple[int, int, str, str, str], hgvs: str
) -> dict[str, str]:
    start, end, ref, alt, kind = coordinates
    chrom = record.chrom if row["Chromosome"].startswith("chr") else record.chrom.removeprefix("chr")
    result = dict(
        row,
        Chromosome=chrom,
        Start_position=str(start),
        End_position=str(end),
        Variant_Type=kind,
        Reference_Allele=ref,
        Tumor_Seq_Allele1=ref,
        Tumor_Seq_Allele2=alt,
        Genome_Change=genome_change(record.chrom, start, end, ref, alt, kind),
        genome_assembly=ASSEMBLY,
        source_Genome_Change_hg19=row["Genome_Change"],
        hgvs_genomic=hgvs,
    )
    if record.flipped and row.get("ref_context"):
        result["ref_context"] = reverse_complement(row["ref_context"])
    # Columns of the curated driver files that repeat the coordinates.
    if "helper_variant_key" in row:
        parts = [row["helper_gene"], chrom, str(start), str(end), ref, alt, row["Variant_Classification"]]
        result["helper_variant_key"] = "|".join(parts)
    repeated = dict(chromosome=chrom, start_position=str(start), end_position=str(end),
                    reference_allele=ref, tumor_seq_allele2=alt)
    result.update({name: value for name, value in repeated.items() if name in row})
    return result


def write_table(
    table: Table,
    number: int,
    converted: dict[str, tuple[Record, tuple[int, int, str, str, str]]],
    failures: dict[str, list[str]],
    reference: FastaReference,
) -> None:
    delimiter = delimiter_for(table.target)
    is_driver_file = delimiter == ","
    hgvs = driver_hgvs(table, number, converted, reference)
    left_out = []
    partial = table.target.with_name(table.target.name + ".tmp")
    written = 0
    try:
        with open_text(table.source) as source, create_text(partial, table.target.suffix == ".gz") as target:
            reader = csv.DictReader(source, delimiter=delimiter_for(table.source))
            fields = [name for name in reader.fieldnames if name not in ADDED_FIELDS]
            position = fields.index("Genome_Change") + 1
            fields[position:position] = ADDED_FIELDS
            if is_driver_file:
                fields += VCF_FIELDS
            writer = csv.DictWriter(target, fieldnames=fields, delimiter=delimiter, lineterminator="\n")
            writer.writeheader()
            for row_number, row in enumerate(reader, 2):
                if is_repeated_header(row):
                    continue
                key = f"{number}:{row_number}"
                if key in failures:
                    left_out.append((row_number, row, ";".join(failures[key])))
                    continue
                record, coordinates = converted[key]
                result = convert_row(row, record, coordinates, hgvs.get(key, ""))
                if is_driver_file:
                    result.update(zip(VCF_FIELDS, (record.chrom, str(record.pos), record.ref, record.alt)))
                writer.writerow(result)
                written += 1
        os.replace(partial, table.target)
    finally:
        partial.unlink(missing_ok=True)
    print(f"Wrote {written} hg38 variants: {table.target}")
    if table.excludable_rows:
        report = table.target.with_name(table.target.name.removesuffix(".gz") + ".not_converted.tsv")
        with report.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["source_file", "source_line", "Hugo_Symbol", "hg19_Genome_Change", "reason"])
            for row_number, row, reason in left_out:
                path, line = table.origin(row_number)
                writer.writerow([path.name, line, row.get("Hugo_Symbol", ""), row["Genome_Change"], reason])
        print(f"Left out, no usable hg38 position: {len(left_out)} (listed in {report})")


def driver_hgvs(
    table: Table,
    number: int,
    converted: dict[str, tuple[Record, tuple[int, int, str, str, str]]],
    reference: FastaReference,
) -> dict[str, str]:
    """HGVS names of the drivers, as reported in the clinical observations."""
    if table.may_exclude_all:
        return {}
    drivers = [
        (key, record)
        for key, (record, _) in converted.items()
        if int(key.split(":")[0]) == number and int(key.split(":")[1]) not in table.excludable_rows
    ]
    if not drivers:
        return {}
    from genomic_hgvs import GenomicHGVS

    describe = GenomicHGVS(reference)
    drivers.sort(key=lambda item: chrom_key(item[1].chrom))
    return {key: describe(r.chrom, r.pos, r.ref, r.alt) for key, r in drivers}


def extract_project_rows(maf: Path, target: Path, project_prefix: str) -> list[int]:
    """Copy the rows of one tumour type, so the 6 GB MAF is read only once; return their lines."""
    lines = []
    with open_text(maf) as source, target.open("w", newline="", encoding="utf-8") as sink:
        reader = csv.reader(source, delimiter="\t")
        writer = csv.writer(sink, delimiter="\t", lineterminator="\n")
        header = next(reader)
        writer.writerow(header)
        project = header.index("Project_Code")
        for line, row in enumerate(reader, 2):
            if row[project].strip().startswith(project_prefix):
                writer.writerow(row)
                lines.append(line)
    if not lines:
        raise SystemExit(f"No rows with Project_Code starting with {project_prefix!r} in {maf}")
    print(f"Rows selected from {maf.name}: {len(lines)}")
    return lines


def picard_command(jar: Path | None, java_heap: str) -> list[str]:
    if jar:
        return ["java", f"-Xmx{java_heap}", "-jar", str(jar)]
    if shutil.which("picard") is None:
        raise SystemExit("Picard was not found; install it or pass --picard-jar /path/to/picard.jar")
    return ["env", f"JAVA_TOOL_OPTIONS=-Xmx{java_heap}", "picard"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Make the hg38 variant files of this repository from the hg19 ICGC variants."
    )
    parser.add_argument("--maf", type=Path, help="ICGC MAF with hg19 coordinates (may be .gz)")
    parser.add_argument(
        "--output", type=Path, default=DEFAULT_OUTPUT, help=f"hg38 MAF to write for --maf. Default: {DEFAULT_OUTPUT}"
    )
    parser.add_argument(
        "--project-prefix", default="Breast-", help="Tumour type to take from --maf. Default: Breast-"
    )
    parser.add_argument(
        "--convert",
        nargs=2,
        type=Path,
        action="append",
        default=[],
        metavar=("INPUT", "OUTPUT"),
        help="Also convert a curated driver CSV or a clone MAF; can be repeated. Needs the hgvs package",
    )
    parser.add_argument("--hg19-fasta", type=Path, required=True)
    parser.add_argument("--hg38-fasta", type=Path, required=True)
    parser.add_argument("--chain", type=Path, required=True, help="hg19ToHg38.over.chain.gz")
    parser.add_argument("--picard-jar", type=Path, help="picard.jar, if there is no picard command")
    parser.add_argument("--java-heap", default="4g", help="Memory for Picard. Default: 4g")
    args = parser.parse_args()
    if not args.maf and not args.convert:
        parser.error("nothing to convert: give --maf, --convert or both")
    return args


def main() -> int:
    args = parse_args()
    for path in [args.hg19_fasta, args.hg38_fasta, args.chain, args.maf, args.picard_jar, *[c[0] for c in args.convert]]:
        if path is not None and not path.is_file():
            raise SystemExit(f"File not found: {path}")
    for command in ("samtools", "bcftools"):
        if shutil.which(command) is None:
            raise SystemExit(f"Required command not found: {command}")
    picard = picard_command(args.picard_jar, args.java_heap)
    targets = [target for _, target in args.convert] + ([args.output] if args.maf else [])
    sources = {source.resolve() for source, _ in args.convert} | ({args.maf.resolve()} if args.maf else set())
    if sources & {target.resolve() for target in targets}:
        raise SystemExit("The hg38 output must not overwrite its hg19 input")
    for target in targets:
        target.parent.mkdir(parents=True, exist_ok=True)
    # Genome indexes and intermediate files; removed when the script ends.
    with tempfile.TemporaryDirectory(prefix=".hg38_conversion_", dir=targets[0].parent) as directory:
        work = Path(directory)
        tables = [Table(source, target) for source, target in args.convert]
        if args.maf:
            selected = work / "selected.maf"
            lines = extract_project_rows(args.maf, selected, args.project_prefix)
            tables.append(Table(selected, args.output, True, args.maf, lines))
        convert(tables, args.hg19_fasta, args.hg38_fasta, args.chain, picard, work)
    return 0


if __name__ == "__main__":
    sys.exit(main())
