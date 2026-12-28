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
                     'breast_cancer/tumor_response_sequencing'):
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

    def test_her2_treatment_still_updates_other_driver_trends(self):
        module = MODULES / 'breast_cancer/tumor_response_sequencing.json'
        states = json.loads(module.read_text(encoding='utf-8'))['states']
        gate = states['HER2_Response_Gate']['conditional_transition']
        self.assertEqual(gate[2:], [{'transition': 'CDK46_Response_Gate'}])
        # Follow each treated path with all relevant genes present.
        for survival, expected in [('yes', {'ERBB3': 'decreasing', 'PIK3CA': 'decreasing',
                                            'FCGR2A': 'decreasing'}),
                                   ('no', {'PTEN': 'increasing', 'PIK3CA': 'increasing'})]:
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


if __name__ == '__main__': unittest.main()
