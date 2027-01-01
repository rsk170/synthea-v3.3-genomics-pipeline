import json
import unittest
from pathlib import Path

MODULES = Path(__file__).resolve().parents[2] / 'src/main/resources/modules'


class GeneticAssessmentSourceTest(unittest.TestCase):
    def test_only_breast_cancer_modules_record_genetic_variant_assessments(self):
        """Clone timepoints are dated from these records, so another module's
        assessment would give a breast cancer patient a wrong first timepoint."""
        sources = {p.relative_to(MODULES).parts[0] for p in MODULES.rglob('*.json')
                   if 'Genetic variant assessment' in p.read_text(encoding='utf-8')}
        self.assertEqual(sources, {'breast_cancer'})

    def test_edited_modules_have_no_dangling_transitions(self):
        def targets(node):
            if isinstance(node, dict):
                for key, value in node.items():
                    if key in ('direct_transition', 'transition') and isinstance(value, str):
                        yield value
                    else:
                        yield from targets(value)
            elif isinstance(node, list):
                for value in node:
                    yield from targets(value)
        for name in ('lung_cancer', 'veteran_lung_cancer', 'colorectal_cancer',
                     'breast_cancer/tumor_driver_assignment', 'breast_cancer/tumor_response_sequencing'):
            states = json.loads((MODULES / f'{name}.json').read_text(encoding='utf-8'))['states']
            self.assertEqual(set(targets(states)) - set(states), set(), name)

    def test_no_receptor_derived_genomic_trend(self):
        module = MODULES / 'breast_cancer/tumor_response_sequencing.json'
        content = module.read_text(encoding='utf-8')
        self.assertNotIn('clone_trend_HER2', content)
        self.assertNotIn('Post-treatment clone trend HER2', content)
        # A separate, explicitly assigned sequence driver can still be exported.
        states = json.loads(content)['states']
        self.assertEqual(states['Record_Trend_ERBB2']['attribute'], 'clone_trend_ERBB2')

    def test_erbb2_is_an_equal_weight_second_draw_only(self):
        module = MODULES / 'breast_cancer/tumor_driver_assignment.json'
        states = json.loads(module.read_text(encoding='utf-8'))['states']
        expected = {
            'HER2_Draw_1': {'ERBB3', 'PIK3CA'},
            'HER2_Draw_2': {'ERBB3', 'PIK3CA', 'FCGR2A', 'ERBB2'},
            'HER2_Resistance_Draw': {'PTEN', 'PIK3CA'},
            'HER2_Resistance_Draw_2': {'PTEN', 'PIK3CA', 'ERBB2'},
        }
        self.assertTrue(expected.keys() <= states.keys())
        for name, state in states.items():
            choices = state.get('distributed_transition', [])
            if name not in expected:
                self.assertFalse(any('ERBB2' in c['transition'] for c in choices), name)
                continue
            genes = set()
            for choice in choices:
                self.assertAlmostEqual(choice['distribution'], 1 / len(expected[name]), delta=1e-7)
                retry, assign = states[choice['transition']]['conditional_transition']
                gene = retry['condition']['attribute'].removeprefix('has_gene_')
                genes.add(gene)
                self.assertEqual(retry['transition'], name)
                if gene == 'ERBB2':
                    self.assertTrue(retry['condition']['value'])
                    setter = states[assign['transition']]
                    self.assertEqual(setter['attribute'], 'has_gene_ERBB2')
                    self.assertTrue(setter['value'])
                    record = states[setter['direct_transition']]
                    self.assertEqual(record['codes'][0]['display'], 'Genetic variant assessment')
                    self.assertEqual(record['value_code']['display'], 'ERBB2 mutation positive')
                    save = states[record['direct_transition']]
                    self.assertEqual(save['attribute'], 'driver_selection_ERBB2')
                    self.assertEqual(save['value_attribute'], 'current_driver_draw')
                    self.assertEqual(save['direct_transition'], 'Increment_Treatment_Driver_Count')
            self.assertEqual(genes, expected[name])
            self.assertEqual(len(choices), len(genes))

    def test_her2_treatment_updates_assigned_driver_trends(self):
        module = MODULES / 'breast_cancer/tumor_response_sequencing.json'
        states = json.loads(module.read_text(encoding='utf-8'))['states']
        gate = states['HER2_Response_Gate']['conditional_transition']
        self.assertEqual(gate[2:], [{'transition': 'CDK46_Response_Gate'}])
        # Follow each treated path with all relevant genes present.
        for survival, expected in [('yes', {'ERBB3': 'decreasing', 'PIK3CA': 'decreasing',
                                            'FCGR2A': 'decreasing', 'ERBB2': 'decreasing'}),
                                   ('no', {'PTEN': 'increasing', 'PIK3CA': 'increasing',
                                           'ERBB2': 'increasing'})]:
            path = gate[0 if survival == 'yes' else 1]
            name = path['transition']
            conditions = {c['attribute']: c for c in path['condition']['conditions']}
            self.assertEqual(conditions['breast_cancer_HER2']['value'], 'HER2-positive')
            self.assertEqual(conditions['HER2_medication']['operator'], 'is not nil')
            self.assertEqual(conditions['breast_cancer_survival']['value'], survival)
            trends = {}
            visited = set()
            while name != 'CDK46_Response_Gate':
                self.assertNotIn(name, visited)
                visited.add(name)
                state = states[name]
                if state['type'] == 'SetAttribute':
                    trends[state['attribute'].removeprefix('clone_trend_')] = state['value']
                    name = state['direct_transition']
                else:
                    branch = state['conditional_transition'][0]
                    self.assertTrue(branch['condition']['attribute'].startswith('has_gene_'))
                    name = branch['transition']
            self.assertEqual(trends, expected)

    def test_erbb2_trend_reaches_export_and_is_recomputed_each_visit(self):
        module = MODULES / 'breast_cancer/tumor_response_sequencing.json'
        states = json.loads(module.read_text(encoding='utf-8'))['states']
        attrs = {'breast_cancer_HER2': 'HER2-positive', 'breast_cancer_survival': 'yes'}

        def matches(condition):
            kind = condition['condition_type']
            if kind in ('And', 'Or'):
                combine = all if kind == 'And' else any
                return combine(matches(c) for c in condition['conditions'])
            self.assertEqual(kind, 'Attribute')
            value = attrs.get(condition['attribute'])
            if condition['operator'] == 'is nil':
                return value is None
            if condition['operator'] == 'is not nil':
                return value is not None
            self.assertEqual(condition['operator'], '==')
            return value == condition['value']

        def visit(phase):
            attrs['tumor_response_sequencing_phase'] = phase
            name = 'Post_Treatment_Genome_Sequencing'
            emitted = []
            seen = set()
            while name != 'Terminal':
                self.assertNotIn(name, seen)
                seen.add(name)
                state = states[name]
                if state['type'] == 'SetAttribute':
                    attrs[state['attribute']] = state.get('value')
                if name == 'Record_Trend_ERBB2':
                    emitted.append(attrs[state['attribute']])
                if 'direct_transition' in state:
                    name = state['direct_transition']
                else:
                    name = next(b['transition'] for b in state['conditional_transition']
                                if 'condition' not in b or matches(b['condition']))
            return emitted

        attrs['has_gene_ERBB2'] = True
        self.assertEqual(visit('post_chemo'), ['stable'])
        attrs['HER2_medication'] = 'given'
        self.assertEqual(visit('final'), ['decreasing'])
        attrs['breast_cancer_survival'] = 'no'
        self.assertEqual(visit('final'), ['increasing'])
        del attrs['HER2_medication']
        self.assertEqual(visit('final'), ['unknown'])
        attrs['HER2_medication'] = 'given'
        del attrs['has_gene_ERBB2']
        self.assertEqual(visit('final'), [])


if __name__ == '__main__': unittest.main()
