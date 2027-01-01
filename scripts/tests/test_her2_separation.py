"""Regression cases for HER2 clinical findings and legacy Synthea exports."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'post_processing'))
import build_breast_cancer_clones as clones
import build_breast_cancer_enhanced_observations as observations
from build_breast_cancer_complete_maf_files import load_clone_groups


IHC = 'HER2 [Presence] in Breast cancer specimen by Immune stain'
FISH = 'HER2 [Presence] in Breast cancer specimen by FISH'
ASSESSMENT = 'Genetic variant assessment'
TREND = 'Post-treatment clone trend '
POSITIVE = 'Positive (qualifier value)'


class Her2SeparationTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / 'observations.csv'

    def write(self, *rows):
        with self.path.open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['PATIENT', 'DATE', 'DESCRIPTION', 'VALUE', 'ENCOUNTER'])
            for patient, date, description, value in rows:
                writer.writerow([patient, date, description, value, 'encounter'])

    def test_clinical_findings_and_legacy_trends_cannot_create_a_clone(self):
        self.write(('positive', 'd0', IHC, POSITIVE),
                   ('positive', 'd1', TREND + 'HER2', 'increasing'),
                   ('negative', 'd0', IHC, 'Negative (qualifier value)'),
                   ('fish', 'd0', FISH, 'greater than 2.2'))
        patients = clones.load_patient_data(self.path, legacy=True)
        self.assertIn('her2', clones.eligible_groups(patients['positive'], 'yes'))
        self.assertNotIn('her2', clones.eligible_groups(patients['negative'], 'yes'))
        self.assertIsNone(clones.baseline_date(patients['positive']))
        self.assertEqual(clones.patient_order_from_observations(self.path), [])
        self.assertEqual(clones.build_clone_rows(patients), [])
        self.assertEqual(observations.load_latest_gene_trends(self.path), {})

    def test_clinical_rows_pass_through_without_variant_selection(self):
        self.write(('p', 'd0', IHC, POSITIVE), ('p', 'd0', FISH, 'greater than 2.2'),
                   ('n', 'd0', IHC, 'Negative (qualifier value)'),
                   ('p', 'd1', TREND + 'HER2', 'decreasing'))
        with self.path.open(newline='') as handle:
            raw = list(csv.DictReader(handle))
        # Even with an available fraction, IHC must never trigger variant selection.
        fractions = {'p': {'d0': {'HER2': 100}, 'd1': {'HER2': 100}}}
        cache = {}
        kept, removed, _, _ = observations.transform_observations(
            self.path, {}, {}, fractions, {}, {}, {}, {}, {}, {}, cache, {})
        self.assertEqual(kept, raw[:3])
        self.assertEqual(removed, raw[3:])
        self.assertFalse(cache)

    def test_real_sequencing_dates_and_other_genes_survive(self):
        self.write(('p', 'd0', IHC, POSITIVE),
                   ('other', 'd1', ASSESSMENT, 'TP53 mutation positive'),
                   ('p', 'd2', ASSESSMENT, 'PIK3CA mutation positive'),
                   ('p', 'd3', TREND + 'HER2', 'stable'),
                   ('p', 'd4', TREND + 'PIK3CA', 'decreasing'))
        self.assertEqual(clones.patient_order_from_observations(self.path), ['other', 'p'])
        row, = clones.build_clone_rows(clones.load_patient_data(self.path, legacy=True))
        self.assertEqual(row['genes'], 'PIK3CA')
        self.assertEqual(row['timepoint_dates'], 'd2;d4')
        self.assertEqual(observations.load_latest_gene_trends(self.path),
                         {('p', 'PIK3CA'): ('d4', 'decreasing')})

    def test_legacy_trend_cannot_override_an_explicit_erbb2_variant(self):
        self.write(('p', 'd0', ASSESSMENT, 'ERBB2 mutation positive'),
                   ('p', 'd1', TREND + 'ERBB2', 'stable'),
                   ('p', 'd2', TREND + 'HER2', 'increasing'))
        row, = clones.build_clone_rows(clones.load_patient_data(self.path, legacy=True))
        self.assertEqual(row['genes'], 'ERBB2')
        self.assertEqual(row['timepoint_dates'], 'd0;d1')
        self.assertEqual(observations.load_latest_gene_trends(self.path),
                         {('p', 'ERBB2'): ('d1', 'stable')})

    def test_old_derived_files_must_be_rebuilt(self):
        self.path.write_text('patient_id,clone_id,genes\np,clone_1,PIK3CA;HER2\n')
        with self.assertRaisesRegex(ValueError, 'Rebuild clone groups'):
            observations.load_clone_vaf_map(self.path, 5, {})
        with self.assertRaisesRegex(ValueError, 'Rebuild clone groups'):
            load_clone_groups(self.path)

    def test_second_her2_draw_is_counted_once_even_without_a_trend(self):
        for outcome, first, trend in [(clones.IMPROVING_VALUE, 'ERBB3', 'decreasing'),
                                      (clones.WORSENING_VALUE, 'PTEN', 'increasing')]:
            with self.subTest(outcome=outcome):
                self.write(('p', 'd0', IHC, POSITIVE),
                           ('p', 'd0', ASSESSMENT, first + ' mutation positive'),
                           ('p', 'd0', ASSESSMENT, 'ERBB2 mutation positive'),
                           ('p', 'd0', ASSESSMENT, 'PIK3CA mutation positive'),
                           ('p', 'd0', ASSESSMENT, 'BRCA2 mutation positive'),
                           ('p', 'd1', clones.RESPONSE_DESCRIPTION, outcome),
                           ('p', 'd1', TREND + first, trend),
                           ('p', 'd1', TREND + 'PIK3CA', trend))
                patients = clones.load_patient_data(self.path, legacy=True)
                self.assertEqual(clones.infer_random_driver_genes(patients['p'], ['d1']),
                                 {'PIK3CA', 'BRCA2'})
                genes = [g for row in clones.build_clone_rows(patients) for g in row['genes'].split(';')]
                self.assertCountEqual(genes, [first, 'ERBB2', 'PIK3CA', 'BRCA2'])

    def test_resistance_can_still_use_both_original_her2_genes(self):
        self.write(('p', 'd0', IHC, POSITIVE),
                   ('p', 'd0', ASSESSMENT, 'PTEN mutation positive'),
                   ('p', 'd0', ASSESSMENT, 'PIK3CA mutation positive'),
                   ('p', 'd0', ASSESSMENT, 'BRCA2 mutation positive'),
                   ('p', 'd1', clones.RESPONSE_DESCRIPTION, clones.WORSENING_VALUE))
        patient = clones.load_patient_data(self.path, legacy=True)['p']
        self.assertEqual(clones.infer_random_driver_genes(patient, ['d1']), {'BRCA2'})

    def test_prior_resistance_group_can_leave_only_one_her2_slot(self):
        # Four genes allow three treatment slots. Chemotherapy consumes two.
        self.write(('p', 'd0', IHC, POSITIVE),
                   ('p', 'd0', clones.STAGE_DESCRIPTION, 'Stage 3 (qualifier value)'),
                   *(('p', 'd0', ASSESSMENT, gene + ' mutation positive')
                     for gene in ['TP53', 'CHEK2', 'PTEN', 'PIK3CA']),
                   ('p', 'd1', clones.RESPONSE_DESCRIPTION, clones.WORSENING_VALUE))
        patient = clones.load_patient_data(self.path, legacy=True)['p']
        remaining = clones.infer_random_driver_genes(patient, ['d1'])
        self.assertEqual(remaining & {'PTEN', 'PIK3CA'}, {'PIK3CA'})

    def test_erbb2_is_retained_once_when_every_gene_decreases(self):
        genes = ['ERBB2', 'PIK3CA', 'ESR1', 'GATA3']
        self.write(('p', 'd0', IHC, POSITIVE),
                   *(('p', 'd0', ASSESSMENT, gene + ' mutation positive') for gene in genes),
                   *(('p', 'd1', TREND + gene, 'decreasing') for gene in genes))
        rows = clones.build_clone_rows(clones.load_patient_data(self.path, legacy=True))
        self.assertCountEqual([g for row in rows for g in row['genes'].split(';')], genes)
