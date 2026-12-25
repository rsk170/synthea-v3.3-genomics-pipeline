import csv
import sys
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'post_processing'))
from maf_identity import export_existing, synthetic_row, output_fields

class IdentityTest(unittest.TestCase):
    def test_source_measurements_are_separate_and_alleles_preserved(self):
        source = dict(Tumor_Sample_Barcode='real_tumor', Matched_Norm_Sample_Barcode='real_normal',
                      Donor_ID='real_donor', t_alt_count='12', t_ref_count='35', i_VAF='0.2553',
                      i_qual='100', i_1000genomes_AF='0.02', Genome_Change='g.chr3:100A>G', genome_assembly='GRCh38')
        result = synthetic_row(source, 'patient', 'clone_1')
        self.assertEqual(result['Tumor_Sample_Barcode'], 'patient:clone_1')
        self.assertEqual(result['Matched_Norm_Sample_Barcode'], 'patient:normal')
        for key in ['t_alt_count','t_ref_count','i_VAF','i_qual']:
            self.assertEqual(result[key], '')
            self.assertEqual(result['source_' + key], source[key])
        self.assertEqual(result['source_Donor_ID'], 'real_donor')
        self.assertEqual(result['Genome_Change'], source['Genome_Change'])
        self.assertEqual(result['i_1000genomes_AF'], '0.02')
        self.assertEqual(synthetic_row(result, 'patient', 'clone_1'), result)
        self.assertEqual(set(output_fields(list(source))), set(result))
        with self.assertRaisesRegex(ValueError, 'hg38'): synthetic_row(dict(source, genome_assembly=''), 'p', 'c')

    def test_missing_identity_columns_and_failed_write(self):
        with tempfile.TemporaryDirectory() as d:
            source, out = Path(d) / 'in.maf', Path(d) / 'out.maf'
            source.write_text('Hugo_Symbol\tChromosome\tgenome_assembly\nTP53\t17\tGRCh38\n')
            with patch('maf_identity.os.replace', side_effect=OSError('disk full')):
                with self.assertRaises(OSError): export_existing(source, out, 'p', 'clone_1')
            self.assertEqual([p.name for p in Path(d).iterdir()], ['in.maf'])
            export_existing(source, out, 'p', 'clone_1')
            with out.open(newline='') as handle: row, = csv.DictReader(handle, delimiter='\t')
            self.assertEqual((row['Donor_ID'], row['Tumor_Sample_Barcode'], row['Matched_Norm_Sample_Barcode']),
                             ('p', 'p:clone_1', 'p:normal'))

if __name__ == '__main__': unittest.main()
