import csv
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'post_processing'))
from breast_cancer_gene_selection import Selection
from build_breast_cancer_clones import patient_order_from_observations
from build_breast_cancer_complete_maf_files import (add_unreported_drivers, load_variant_index, select_clone_drivers,
                                                    write_patient_proportions)
from build_breast_cancer_passenger_mutations import (assign_source_samples, build_passenger_maf,
                                                     load_ordered_clone_patient_ids)
from build_breast_cancer_enhanced_observations import (add_sample_ids, add_tumour_counts, assign_clone_drivers,
                                                     build_variant_observation_group, choose_by_frequency,
                                                     choose_patient_gene_variant, load_variant_rows)


def variant(change):
    return dict(Hugo_Symbol='TP53', hgvs_genomic=change, Variant_Classification='Missense_Mutation', genome_assembly='GRCh38',
                vcf_chromosome='chr17', vcf_position='7675088', vcf_reference_allele='C', vcf_alternate_allele='T',
                icgc_breast_tumours=1)


class DriverAssignmentTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def assign(self, observed, cache, clones):
        path = self.root / 'proportions.csv'
        fields = ['patient_id', 'clone_id', 'genes'] + [f't{i}_{x}' for i in range(3) for x in ('date', 'vaf_pct')]
        with path.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fields, restval=''); writer.writeheader()
            for number, (genes, values) in enumerate(clones, 1):
                writer.writerow(dict(patient_id='p', clone_id=f'clone_{number}', genes=genes,
                                     **{f't{i}_date': f'd{i}' for i in range(len(values))},
                                     **{f't{i}_vaf_pct': v for i, v in enumerate(values)}))
        rows = [dict(PATIENT='p', CODE='48018-6', DESCRIPTION=f'{g} mutation found', VALUE=g) for g in observed]
        library = {g: [variant(f'{g}_library')] for g in ('TP53', 'PIK3CA', 'ERBB2')}
        selections = {('p', 'TP53'): Selection('treatment_related', 'chemo', 'resistance', '1'),
                      ('p', 'ERBB2'): Selection('treatment_related', 'her2', 'resistance', '2'),
                      ('p', 'PIK3CA'): Selection('general')}
        return {r['gene']: r for r in assign_clone_drivers(
            path, 5.0, rows, cache, {}, {}, {}, library, {}, selections)}

    def test_every_driver_gets_a_variant_and_reported_ones_keep_theirs(self):
        result = self.assign(['TP53', 'ERBB2'], {('p', 'TP53'): (variant('chosen'), 'civic'),
                                                 ('p', 'ERBB2'): (variant('erbb2'), 'driver')},
                             [('TP53;ERBB2', [97, 95]), ('PIK3CA', [3, 4.99])])
        self.assertEqual({g: (r['genomic_change'], r['clinical_status']) for g, r in result.items()},
                         {'TP53': ('chosen', 'reported'), 'ERBB2': ('erbb2', 'reported'),
                          'PIK3CA': ('PIK3CA_library', 'below_reporting_threshold')})
        self.assertEqual(result['PIK3CA']['max_clone_prevalence_pct'], '4.99')

    def test_unobserved_driver_above_threshold_is_labelled_differently(self):
        result = self.assign([], {}, [('TP53', [50])])
        self.assertEqual(result['TP53']['clinical_status'], 'above_threshold_without_observation')

    def assignments(self, change):
        path = self.root / 'assignments.csv'
        path.write_text('patient_id,gene,genomic_change,variant_classification\n'
                        f'p,TP53,{change},M\np,PIK3CA,low,M\n')
        return path

    def test_maf_builder_adds_only_unreported_drivers(self):
        variants = {'p': {'TP53': dict(gene='TP53', genomic_change='seen', variant_classification='M')}}
        self.assertEqual(add_unreported_drivers(variants, self.assignments('seen')), 1)
        self.assertEqual(variants['p']['PIK3CA']['genomic_change'], 'low')
        with self.assertRaisesRegex(ValueError, 'disagree'):
            add_unreported_drivers({'p': {'TP53': dict(genomic_change='seen')}}, self.assignments('other'))

    def test_observation_has_hg38_columns_and_the_sample_of_its_date(self):
        base = dict(DATE='d1', PATIENT='p', ENCOUNTER='e')
        rows = build_variant_observation_group(base, 'TP53', variant('NC_000017.11:g.7675088C>T'), 50.0, 'founding')
        path = self.root / 'proportions.csv'
        path.write_text('patient_id,t0_date,t1_date,t2_date\np,d0,d1,\n')
        add_sample_ids(rows, path)
        change, = [r for r in rows if r['CODE'] == '81290-9']
        self.assertEqual([change[k] for k in ('VALUE', 'genome_assembly', 'chromosome', 'position', 'reference_allele',
                                              'alternate_allele', 'sample_id')],
                         ['NC_000017.11:g.7675088C>T', 'GRCh38', 'chr17', '7675088', 'C', 'T', 'p:tumor:t1'])
        self.assertTrue(all('sample_id' not in r for r in rows if r is not change))
        change['DATE'] = 'other day'
        with self.assertRaisesRegex(ValueError, 'not a sequencing timepoint'): add_sample_ids(rows, path)

    def test_hg19_files_are_refused(self):
        path = self.root / 'old.csv'
        path.write_text('helper_gene,Hugo_Symbol,Genome_Change,Variant_Classification,Donor_ID\nTP53,TP53,g.chr17:1A>G,M,d\n')
        for load in (load_variant_rows, lambda p: load_variant_index(p, 'driver')):
            with self.assertRaisesRegex(ValueError, 'hg38'): load(path)
        maf = self.root / 'old.maf'; maf.write_text('Hugo_Symbol\tProject_Code\nTP53\tBreast-X\n')
        with self.assertRaisesRegex(ValueError, 'not an hg38 MAF'):
            build_passenger_maf(maf, set(), self.root / 'pool.maf', 'Breast-')

    def test_variants_are_weighted_by_the_tumours_that_carry_them(self):
        def row(change, drug='Fulvestrant'):
            return dict(Hugo_Symbol='PIK3CA', Genome_Change=change, hgvs_genomic=change, drug_name=drug, type='sensitivity')
        civic = {'PIK3CA': [row('common'), row('common', 'Palbociclib'), row('rare'), row('unseen')]}
        generic = {'PIK3CA': [row('common'), row('rare')]}
        # 'common' is in 8 tumours (one of them listed twice), 'rare' in 1, 'unseen' only in another cancer.
        found = [('common', f'd{i}', 'Breast-X') for i in (*range(8), 0)] + [('rare', 'd1', 'Breast-X'), ('unseen', 'p', 'Panc-X')]
        maf = self.root / 'icgc.maf'
        maf.write_text('Hugo_Symbol\tGenome_Change\tDonor_ID\tProject_Code\tgenome_assembly\n'
                       + ''.join(f'PIK3CA\t{c}\t{d}\t{p}\tGRCh38\n' for c, d, p in found))
        add_tumour_counts(maf, civic, generic)
        self.assertEqual([r['icgc_breast_tumours'] for r in civic['PIK3CA']], [8, 8, 1, 0])

        def shares(pick):
            picks = [pick(i)['hgvs_genomic'] for i in range(5000)]
            return {c: picks.count(c) / len(picks) for c in set(picks)}
        rng = random.Random(1)
        result = shares(lambda i: choose_by_frequency(civic['PIK3CA'], rng))
        for change, expected in dict(common=.8, rare=.1, unseen=.1).items():
            self.assertAlmostEqual(result[change], expected, delta=.03)

        def choose(patient, trend):
            return choose_patient_gene_variant(patient, 'PIK3CA', civic, {(patient, 'PIK3CA'): ('d2', trend)},
                                               {patient: [('d1', 'Fulvestrant')]}, generic, {},
                                               Selection('treatment_related', 'endocrine', 'sensitivity', '2'))
        self.assertEqual({choose('p', 'decreasing')[1], choose('p', 'stable')[1]}, {'civic', 'driver'})
        self.assertAlmostEqual(shares(lambda i: choose(f'p{i}', 'stable')[0])['common'], 8 / 9, delta=.03)

    def test_each_tumour_is_used_once_until_all_are_used(self):
        tumours = {f't{i}': 1 for i in range(10)}
        patients = [f'p{i}' for i in range(25)]
        for size, uses in ((10, {1}), (25, {2, 3})):
            result = assign_source_samples(patients[:size], tumours)
            self.assertEqual(set(result), set(patients[:size]))
            self.assertEqual({list(result.values()).count(t) for t in tumours}, uses)
            self.assertEqual(result, assign_source_samples(patients[:size][::-1], tumours))

    def test_follow_up_before_baseline_keeps_each_patient_once(self):
        observations = self.root / 'observations.csv'
        observations.write_text(
            'PATIENT,DESCRIPTION,VALUE\n'
            'c,Post-treatment clone trend TP53,decreasing\n'
            'b,Post-treatment clone trend TP53,stable\n'
            'a,Genetic variant assessment,TP53 mutation positive\n'
            'c,Genetic variant assessment,TP53 mutation positive\n'
            'b,Post-treatment clone trend TP53,increasing\n'
        )
        self.assertEqual(patient_order_from_observations(observations), ['a', 'c', 'b'])

    def test_repeated_patient_ids_do_not_consume_extra_tumours(self):
        tumours = {'t1': 1, 't2': 1}
        expected = assign_source_samples(['a', 'c'], tumours)
        self.assertEqual(assign_source_samples(['c', 'a', 'c'], tumours), expected)

    def test_passenger_warning_counts_distinct_patients_at_pool_limit(self):
        script = Path(__file__).resolve().parents[1] / 'post_processing' / 'build_breast_cancer_passenger_mutations.py'
        (self.root / 'source.maf').write_text(
            'Hugo_Symbol\tProject_Code\tTumor_Sample_Barcode\tgenome_assembly\n'
            + ''.join(f'GENE\tBreast-X\tt{i}\tGRCh38\n' for i in range(123))
        )
        (self.root / 'drivers.tsv').write_text('gene\nTP53\n')

        def run(size, follow_up_first):
            ids = [f'p{i:03d}' for i in range(size)]
            (self.root / 'patients.csv').write_text('Id\n' + '\n'.join(ids) + '\n')
            (self.root / 'breast_cancer_clone_groups.csv').write_text(
                'patient_id,clone_id\n' + ''.join(f'{p},clone_1\n' for p in ids))
            baseline = ''.join(f'{p},Genetic variant assessment,TP53 mutation positive\n' for p in ids)
            follow_up = 'p122,Post-treatment clone trend TP53,decreasing\n'
            (self.root / 'observations.csv').write_text(
                'PATIENT,DESCRIPTION,VALUE\n' + (follow_up + baseline if follow_up_first else baseline + follow_up))
            result = subprocess.run(
                [sys.executable, str(script), '--patients', 'patients.csv', '--observations', 'observations.csv',
                 '--maf', 'source.maf', '--driver-tsv', 'drivers.tsv', '--passenger-maf', 'pool.maf',
                 '--output', 'assigned.tsv'], cwd=self.root, capture_output=True, text=True, check=True)
            with (self.root / 'assigned.tsv').open(newline='') as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual(len(rows), size)
            mapping = {r['assigned_patient_id']: r['source_tumor_sample_barcode'] for r in rows}
            self.assertEqual(set(mapping), set(ids))
            self.assertEqual(len(set(mapping.values())), 123)
            return mapping, result.stderr

        normal, _ = run(123, False)
        reordered, warning = run(123, True)
        self.assertEqual(reordered, normal)
        self.assertNotIn('WARNING:', warning)
        _, warning = run(124, True)
        self.assertIn('WARNING: 124 patients but only 123 source tumours', warning)

    def test_only_patients_with_clones_get_a_tumour(self):
        patients, observations, clones = (self.root / f'{n}.csv' for n in ('patients', 'observations', 'clones'))
        patients.write_text('Id\na\nb\nc\n')
        observations.write_text('PATIENT,DESCRIPTION,VALUE\n'
                                + ''.join(f'{p},Genetic variant assessment,TP53 mutation positive\n' for p in 'cba'))
        with self.assertRaisesRegex(FileNotFoundError, 'step 2'):
            load_ordered_clone_patient_ids(patients, observations, clones)
        clones.write_text('patient_id,clone_id\na,clone_1\na,clone_2\nc,clone_1\n')
        self.assertEqual(load_ordered_clone_patient_ids(patients, observations, clones), ['c', 'a'])

    def test_a_clone_cannot_lose_a_driver(self):
        clones = {'p': [dict(clone_id='clone_1', genes=['TP53', 'PIK3CA'])]}
        record = dict(genomic_change='x', variant_classification='M')
        index = {('TP53', 'x', 'M'): [dict(Hugo_Symbol='TP53')], ('PIK3CA', 'x', 'M'): [dict(Hugo_Symbol='PIK3CA')]}
        drivers = select_clone_drivers(clones, {'p': dict(TP53=record, PIK3CA=record)}, [index])
        self.assertEqual([r['Hugo_Symbol'] for r in drivers['p', 'clone_1']], ['TP53', 'PIK3CA'])
        with self.assertRaisesRegex(ValueError, 'p clone_1 PIK3CA'):
            select_clone_drivers(clones, {'p': dict(TP53=record)}, [index])

    def test_each_patient_folder_gets_only_its_proportions(self):
        path = self.root / 'proportions.csv'; path.write_text('patient_id,clone_id\na,clone_1\nb,clone_1\na,clone_2\n')
        write_patient_proportions(path, self.root / 'maf_files')
        self.assertEqual((self.root / 'maf_files/a/clone_proportions.csv').read_text().split(),
                         ['patient_id,clone_id', 'a,clone_1', 'a,clone_2'])


if __name__ == '__main__': unittest.main()
