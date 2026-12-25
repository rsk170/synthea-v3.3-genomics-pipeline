"""Synthetic catalogue identities; original measurements are provenance only."""
import csv
import os
from pathlib import Path

IDENTITIES = {'Tumor_Sample_Barcode', 'Matched_Norm_Sample_Barcode', 'Donor_ID'}
EXTRA = ['synthetic_patient_id', 'synthetic_clone_id', 'catalogue_id', 'genome_assembly']

def source_only(field):
    if field.startswith('source_'):
        return False
    return (field in IDENTITIES or field == 'Project_Code'
            or field.startswith('i_') and field not in {'i_1000genomes_AF', 'i_1000genomes_ID'}
            or any(t in field.lower() for t in ('count', 'depth', 'vaf', 'sample_uuid')))

def output_fields(fields):
    return list(dict.fromkeys([*fields, *EXTRA, *['source_' + f for f in fields if source_only(f)],
                               *sorted(IDENTITIES)]))

def synthetic_row(row, patient_id, clone_id):
    if row.get('genome_assembly') != 'GRCh38':
        raise ValueError('Expected hg38 variants; convert them first with convert_variants_to_hg38.py')
    out = dict(row)
    for key in list(row):
        if source_only(key):
            out.setdefault('source_' + key, row[key])
            out[key] = ''
    out.update(synthetic_patient_id=patient_id, synthetic_clone_id=clone_id,
               catalogue_id=f'{patient_id}:{clone_id}')
    out.update(Tumor_Sample_Barcode=f'{patient_id}:{clone_id}',
               Matched_Norm_Sample_Barcode=f'{patient_id}:normal', Donor_ID=patient_id)
    return out

def export_existing(source, destination, patient_id, clone_id):
    """Re-export an existing catalogue without resampling any variants."""
    if destination.exists() or source.resolve() == destination.resolve():
        raise ValueError(f'Refusing to overwrite {destination}')
    with source.open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = output_fields(reader.fieldnames or [])
        rows = [synthetic_row(row, patient_id, clone_id) for row in reader]
    destination.parent.mkdir(parents=True, exist_ok=True)
    # Write beside the destination and rename, so a failure leaves nothing that blocks a rerun.
    temporary = destination.with_name(destination.name + '.tmp')
    try:
        with temporary.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)

if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('destination', type=Path)
    p.add_argument('--patient-id', required=True)
    p.add_argument('--clone-id', required=True)
    a = p.parse_args()
    export_existing(a.source, a.destination, a.patient_id, a.clone_id)
