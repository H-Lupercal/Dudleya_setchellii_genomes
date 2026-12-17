"""Exercise the public CP/MT launchers using a six-sample DNA fixture."""
import csv
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]


class Workflow(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.ids = list('abcdef')
        self.alignment = self.work / 'aligned.fa'
        records = zip(self.ids, ('ACNN', 'ACGN', 'ATGN', 'GTAA', 'GTAA', 'GTAN'))
        self.alignment.write_text(''.join(f'>{key}\n{seq}{"ACGT" * 30}\n' for key, seq in records))
        self.metadata = self.work / 'samples.tsv'
        self.metadata.write_text('sample\tpopulation\n' + ''.join(
            f'{key}\t{"P" if key < "d" else "Q"}\n' for key in self.ids))

    def invoke(self, script, *arguments):
        result = subprocess.run(['bash', ROOT / script, '--alignment', self.alignment, *arguments],
                                cwd=self.work, env={k: v for k, v in os.environ.items() if k != 'PYTHONPATH'},
                                text=True, capture_output=True, check=False)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def rows(self, path):
        with (self.work / path).open(newline='') as file:
            return list(csv.DictReader(file, delimiter='\t'))

    def test_cp_trees_write_distances_and_joint_callability(self):
        self.invoke('02_organelle_trees/cp/run.sh', '--model', 'JC', '--compute-p-distance', '--output-dir', 'trees')
        for name in ('ml.treefile', 'nj.nwk'):
            tree = Phylo.read(self.work / 'trees/cp' / name, 'newick')
            self.assertCountEqual([x.name for x in tree.get_terminals()], self.ids)
        by_id = {r['sample_id']: r for r in self.rows('trees/cp/p_distance.tsv')}
        self.assertAlmostEqual(float(by_id['a']['c']), 1 / 122)
        self.assertAlmostEqual(float(by_id['c']['a']), 1 / 122)
        self.assertEqual(float(by_id['a']['a']), 0)
        self.assertEqual(self.rows('trees/cp/sites_compared.tsv')[0]['c'], '122')
        self.assertFalse((self.work / 'trees/mt').exists())
        self.invoke('02_organelle_trees/mt/run.sh', '--model', 'JC', '--distance-matrix',
                    'trees/cp/p_distance.tsv', '--output-dir', 'trees')
        self.assertTrue((self.work / 'trees/mt/nj.nwk').is_file())

    def test_mt_stats_use_all_three_callable_samples(self):
        options = ('--metadata', self.metadata, '--output-dir', 'stats')
        self.invoke('03_population_genetics/mt/run.sh', *options)
        pi = {r['population']: r for r in self.rows('stats/mt/nucleotide_diversity.tsv')}
        self.assertEqual(int(pi['P']['samples']), 3)
        self.assertEqual(int(pi['P']['callable_sites']), 122)
        self.assertAlmostEqual(float(pi['P']['pi']), (2 / 3) / 122)
        pair, = self.rows('stats/mt/hudson_fst.tsv')
        self.assertAlmostEqual(float(pair['fst']), 0.875)
        self.assertEqual(int(pair['informative_sites']), 3)
        self.assertFalse((self.work / 'stats/cp').exists())
        self.invoke('03_population_genetics/cp/run.sh', *options)
        self.assertEqual(self.rows('stats/cp/summary.tsv')[0]['organelle'], 'cp')
