"""Test independent tree and FST plots on fixed Newick and FST inputs, without running inference."""
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TREES = ROOT / '02_organelle_trees'
STATS = ROOT / '03_population_genetics'


class Visualization(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        (self.base / 'samples.tsv').write_text(
            'sample\tpopulation\tspecies\na\tA\tDUSE\nb\tB\tDUSE\nc\tC\tDUCY\nd\tD\tUNK\ne\tE\tDUCY\n')
        (self.base / 'eligible.tsv').write_text('sample\tpopulation\na\tA\nb\tB\nc\tC\nd\tD\n')
        for name in ('ml.treefile', 'nj.nwk'):
            (self.base / name).write_text('((a:0.2,b:0.1):0.1,c:0.3,d:0.2);')
        (self.base / 'fst.tsv').write_text(
            'population_a\tpopulation_b\tfst\nB\tA\t-0.1\nA\tC\t0\nB\tC\tnan\n'
            'A\tD\t1\nB\tD\t0.5\nC\tD\t0.25\n')

    def invoke(self, step, org):
        source = ['--trees', '.'] if step == TREES else ['--fst', 'fst.tsv']
        return subprocess.run(['bash', step / org / 'plot.sh', '--manifest', 'samples.tsv',
                               '--eligible', 'eligible.tsv', *source, '--output-dir', 'out'],
                              cwd=self.base, text=True, capture_output=True, check=False)

    def test_launchers(self):
        for org in ('cp', 'mt'):
            for step, names in [(TREES, ('ml.pdf', 'nj.pdf')), (STATS, ('fst.pdf',))]:
                result = self.invoke(step, org)
                self.assertEqual(result.returncode, 0, result.stderr)
                for name in names:
                    self.assertTrue((self.base / 'out' / org / name).read_bytes().startswith(b'%PDF'))
                self.assertIn('FileExistsError', self.invoke(step, org).stderr)

    def test_values_and_groups(self):
        import importlib.util
        import math
        from types import SimpleNamespace

        spec = importlib.util.spec_from_file_location('plot_fst', STATS / 'plot_fst.py')
        plots = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(plots)
        groups, matrix = plots.load(SimpleNamespace(
            manifest=self.base / 'samples.tsv', eligible=self.base / 'eligible.tsv',
            fst=self.base / 'fst.tsv'))
        self.assertEqual(groups.to_dict(), {'A': 'DUSE', 'B': 'DUSE', 'C': 'DUCY', 'D': 'UNK'})
        self.assertEqual(matrix.at['A', 'B'], -0.1)
        self.assertEqual(matrix.at['C', 'A'], 0)
        self.assertTrue(math.isnan(matrix.at['B', 'C']))
        self.assertTrue(matrix.equals(matrix.T))

    def test_bad_tip(self):
        (self.base / 'nj.nwk').write_text('(a,b,c,e);')
        self.assertIn('tip IDs', self.invoke(TREES, 'cp').stderr)
        self.assertFalse((self.base / 'out/cp').exists())

    def test_duplicate_pair(self):
        with (self.base / 'fst.tsv').open('a') as handle:
            handle.write('A\tB\t0.9\n')
        self.assertIn('population pairs', self.invoke(STATS, 'mt').stderr)