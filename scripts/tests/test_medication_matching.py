"""Medication identity and the source of treatment-related driver assignments."""

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/post_processing'))
import build_breast_cancer_enhanced_observations as observations


class MedicationMatchingTest(unittest.TestCase):
    def test_erbb2_uses_existing_drug_evidence_and_unfiltered_fallback(self):
        resources = ROOT / 'scripts/post_processing/resources'
        civic = observations.load_variant_rows(resources / 'civic_breast_cancer_driver_variants_hg38.csv')
        drivers = observations.load_variant_rows(resources / 'breast_cancer_driver_variants_hg38.csv')
        for row in civic['ERBB2'] + drivers['ERBB2']:
            row[observations.TUMOUR_COUNT] = 1
        expected = {
            'Trastuzumab': set(),
            'Ado-trastuzumab emtansine': set(),
            'Lapatinib': {'ERBB2 R678Q'},
            'Neratinib': {'ERBB2 R678Q', 'ERBB2 V842I', 'ERBB2 D769Y', 'ERBB2 L869R'},
        }
        selection = observations.Selection("treatment_related", "her2", "sensitivity", "2")
        for drug, candidates in expected.items():
            for trend in ('decreasing', 'increasing', 'stable', 'unknown', None):
                with self.subTest(drug=drug, trend=trend):
                    trends = {('p', 'ERBB2'): ('d2', trend)} if trend else {}
                    row, source = observations.choose_patient_gene_variant(
                        'p', 'ERBB2', civic, trends, {'p': [('d1', drug)]}, drivers, {}, selection)
                    if trend == 'decreasing' and candidates:
                        self.assertEqual(source, 'civic')
                        self.assertIn(row['civic_submitted_variant'], candidates)
                    else:
                        self.assertEqual(source, 'driver')
                        self.assertIn(row, drivers['ERBB2'])

        # A previous course is eligible, but a later start cannot supply evidence.
        early = ('d1', 'Lapatinib')
        late = ('d3', 'Neratinib')
        for courses, expected_source in [([], 'driver'), ([late], 'driver'),
                                         ([early, late], 'civic')]:
            with self.subTest(courses=courses):
                row, source = observations.choose_patient_gene_variant(
                    'p', 'ERBB2', civic, {('p', 'ERBB2'): ('d2', 'decreasing')},
                    {'p': courses}, drivers, {}, selection)
                self.assertEqual(source, expected_source)
                if source == 'civic':
                    self.assertEqual(row['drug_name'], 'Lapatinib')
                    self.assertEqual(row['civic_submitted_variant'], 'ERBB2 R678Q')

        # All three fallback alleles remain possible, including the two listed
        # as neratinib-sensitive. Reporting the overlap must not filter them.
        patients = [f'p{i}' for i in range(50)]
        meds = {p: [('d1', 'Neratinib')] for p in patients}
        trends = {(p, 'ERBB2'): ('d2', 'increasing') for p in patients}
        selection = observations.Selection('treatment_related', 'her2', 'resistance', '2')
        assignments = []
        for p in patients:
            row, source = observations.choose_patient_gene_variant(
                p, 'ERBB2', civic, trends, meds, drivers, {}, selection)
            assignments.append(dict(patient_id=p, gene='ERBB2', variant_source=source,
                                    genomic_change=row[observations.HGVS]))
        changes = {r['genomic_change'] for r in assignments}
        self.assertEqual(changes, {r[observations.HGVS] for r in drivers['ERBB2']})
        counts = observations.erbb2_assignment_counts(assignments, civic, trends, meds)
        self.assertEqual(counts['increasing_neratinib'], len(patients))
        sensitive = {r[observations.HGVS] for r in civic['ERBB2'] if r['drug_name'] == 'Neratinib'}
        self.assertEqual(len(changes & sensitive), 2)
        self.assertEqual(counts['sensitivity_overlap'],
                         sum(r['genomic_change'] in sensitive for r in assignments))
        later = {p: [('d3', 'Neratinib')] for p in patients}
        counts = observations.erbb2_assignment_counts(assignments, civic, trends, later)
        self.assertEqual(counts['increasing_neratinib'], 0)
        self.assertEqual(counts['sensitivity_overlap'], 0)

    def test_synthea_her2_products_by_code_and_description(self):
        module = ROOT / 'src/main/resources/modules/breast_cancer/hormonetherapy_breast.json'
        states = json.loads(module.read_text(encoding='utf-8'))['states']
        expected = {
            'Trastuzumab_her2': 'Trastuzumab',
            'Ado_trastuzumab_emtansine': 'Ado-trastuzumab emtansine',
            'Lapatinib': 'Lapatinib',
            'Neratinib': 'Neratinib',
        }
        for state, drug in expected.items():
            product, = states[state]['codes']
            with self.subTest(state=state):
                self.assertEqual(product['system'], 'RxNorm')
                self.assertEqual(observations.medication_to_civic_drugs(
                    '', str(product['code'])), {drug})
                self.assertEqual(observations.medication_to_civic_drugs(
                    product['display']), {drug})

    def test_conjugate_descriptions_do_not_match_trastuzumab(self):
        for name, drug in [
            ('Ado-trastuzumab emtansine 100 MG Injection', 'Ado-trastuzumab emtansine'),
            ('ado-trastuzumab', 'Ado-trastuzumab emtansine'),
            ('TRASTUZUMAB EMTANSINE', 'Ado-trastuzumab emtansine'),
            ('T-DM1', 'Ado-trastuzumab emtansine'),
            ('Kadcyla', 'Ado-trastuzumab emtansine'),
            ('fam-trastuzumab deruxtecan-nxki', 'Trastuzumab deruxtecan'),
            ('Trastuzumab deruxtecan (Enhertu)', 'Trastuzumab deruxtecan'),
            ('Enhertu', 'Trastuzumab deruxtecan'),
        ]:
            with self.subTest(name=name):
                self.assertEqual(observations.medication_to_civic_drugs(name, 'unknown'), {drug})

    def test_older_csv_without_code_and_other_treatments(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'medications.csv'
            path.write_text('PATIENT,START,DESCRIPTION\n'
                            'p,d1,ado-trastuzumab emtansine 100 MG Injection\n'
                            'p,d2,Tamoxifen 10 MG Oral Tablet\n'
                            'p,d3,5 ML fulvestrant 50 MG/ML Prefilled Syringe\n'
                            'p,d4,10 ML Doxorubicin Hydrochloride 2 MG/ML Injection\n'
                            'p,d5,palbociclib 100 MG Oral Capsule\n')
            self.assertEqual(observations.load_patient_civic_medications(path)['p'], [
                ('d1', 'Ado-trastuzumab emtansine'), ('d2', 'Tamoxifen'),
                ('d3', 'Fulvestrant'), ('d4', 'Doxorubicin'), ('d5', 'Palbociclib')])

    def test_same_variant_can_have_different_selection_sources(self):
        # Both libraries deliberately contain the same allele. Only the CIViC row
        # has a treatment association. The code must override an ambiguous label.
        variant = {'hgvs_genomic': 'shared', 'icgc_breast_tumours': 1}
        civic = {'PIK3CA': [dict(variant, drug_name='Trastuzumab', type='resistance')]}
        drivers = {'PIK3CA': [variant]}
        patients = ['tdm1', 'trastuzumab', 'both', 'enhertu']
        trends = {(p, 'PIK3CA'): ('d2', 'increasing') for p in patients}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'medications.csv'
            path.write_text('PATIENT,START,CODE,DESCRIPTION\n'
                            'tdm1,d1,1658084,Trastuzumab\n'
                            'trastuzumab,d1,2119714,\n'
                            'both,d1,1658084,T-DM1\n'
                            'both,d1,2119714,Trastuzumab\n'
                            'enhertu,d1,,Trastuzumab deruxtecan\n')
            meds = observations.load_patient_civic_medications(path)
            self.assertEqual(observations.civic_medications_for_patient('both', 'd2', meds),
                             ['Ado-trastuzumab emtansine', 'Trastuzumab'])
            clones = Path(tmp) / 'proportions.csv'
            clones.write_text('patient_id,clone_id,genes,t0_date,t0_vaf_pct,t1_date,t1_vaf_pct,t2_date,t2_vaf_pct\n'
                              + ''.join(f'{p},clone_1,PIK3CA,d1,1,d2,4,,\n' for p in patients))
            rows = observations.assign_clone_drivers(
                clones, 5, [], {}, civic, trends, meds, drivers, {},
                {(p, 'PIK3CA'): observations.Selection('treatment_related', 'her2', 'resistance', '1')
                 for p in patients})
        self.assertEqual({row['genomic_change'] for row in rows}, {'shared'})
        self.assertEqual({row['patient_id']: row['variant_source'] for row in rows}, {
            'tdm1': 'driver', 'trastuzumab': 'civic', 'both': 'civic', 'enhertu': 'driver'})

    def test_tdm1_library_names_only_match_tdm1(self):
        for name in ('Trastuzumab emtansine', 'Ado-trastuzumab emtansine'):
            with self.subTest(name=name):
                self.assertEqual(observations.normalize_civic_drug_name(name),
                                 'Ado-trastuzumab emtansine')
        self.assertEqual(observations.normalize_civic_drug_name('Trastuzumab'), 'Trastuzumab')
        self.assertIsNone(observations.normalize_civic_drug_name('Trastuzumab + other drug'))
