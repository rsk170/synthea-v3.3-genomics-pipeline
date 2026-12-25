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
        for name in ('lung_cancer', 'veteran_lung_cancer', 'colorectal_cancer'):
            states = json.loads((MODULES / f'{name}.json').read_text(encoding='utf-8'))['states']
            self.assertEqual(set(targets(states)) - set(states), set(), name)


if __name__ == '__main__': unittest.main()
