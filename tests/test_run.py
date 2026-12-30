import json
from pathlib import Path
import tempfile
import unittest
from run import read_csv, analyze
from gcatlas.demo import make_inputs


class ExampleTest(unittest.TestCase):
    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            source, out = Path(tmp)/'inputs', Path(tmp)/'output'
            make_inputs(source)
            analyze(source, out, shifts=10, plots=False)
            self.assertTrue(json.loads((out/'run.json').read_text())['synthetic'])
            self.assertEqual(len(read_csv(out/'quadrants.csv')), 30)
            self.assertEqual(len(read_csv(out/'spatial_tests.csv')), 2)
            self.assertEqual(len(read_csv(out/'correlations.csv')), 3)
            with self.assertRaises(FileExistsError):
                analyze(source, out, shifts=10, plots=False)

    def test_csv(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp)/'states.csv'
            f.write_text('sample,n\n001,1\n', encoding='utf-8')
            self.assertEqual(read_csv(f)['sample'][0], '001')
            f.write_text('sample,n,n\n001,1,2\n', encoding='utf-8')
            with self.assertRaises(ValueError):
                read_csv(f)
