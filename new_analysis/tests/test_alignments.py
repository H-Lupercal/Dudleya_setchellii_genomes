"""Exercise the actual CLI and external tools without using cohort reads."""
import csv
import json
import os
import random
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from Bio import Phylo, SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[1]


class AlignmentWorkflow(unittest.TestCase):
    def test_reads_to_callable_cp_and_mt(self):
        # Distinct synthetic contigs allow competitive mapping. Cover the middle
        # densely, leave the flanks uncovered, and give one sample no MT reads.
        rng = random.Random(154)
        reference = {name: ''.join(rng.choices('ACGT', k=700)) for name in ('chloroplast', 'mitochondria')}
        with tempfile.TemporaryDirectory() as temp:
            work = Path(temp)
            (work / 'reference.fa').write_text(''.join(f'>{k}\n{v}\n' for k, v in reference.items()))
            rows = ['sample\tpopulation\tr1\tr2\n']
            for sample in ('B', 'C', 'A', 'D'):
                reads = [[], []]
                for name, sequence in reference.items():
                    if sample == 'D' and name == 'mitochondria':
                        continue
                    if sample in ('C', 'D'):
                        changed = 'A' if sequence[300] != 'A' else 'C'
                        sequence = sequence[:300] + changed + sequence[301:]
                    for start in range(175, 322, 3):
                        fragments = (sequence[start:start+100], str(Seq(sequence[start+122:start+222]).reverse_complement()))
                        for j, fragment in enumerate(fragments):
                            reads[j].append(f'@{name}_{start}/{j+1}\n{fragment}\n+\n{"I" * 100}\n')
                for j in range(2):
                    (work / f'{sample}_{j+1}.fq').write_text(''.join(reads[j]))
                population = 'P' if sample in ('A', 'B') else 'Q'
                rows.append(f'{sample}\t{population}\t{sample}_1.fq\t{sample}_2.fq\n')
            (work / 'samples.tsv').write_text(''.join(rows))
            # Map both targets together; simulate an interruption with the last
            # sample's artifacts still in a staging directory, not published.
            prepare = ['bash', str(ROOT / '01_callable_alignments/map/run.sh'),
                       '--manifest', 'samples.tsv', '--reference', 'reference.fa',
                       '--mapping-cache', 'shared', '--threads', '2', '--workers', '2']
            def run(command):
                result = subprocess.run(command, cwd=work, text=True, capture_output=True, check=False)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            run(prepare)
            cache = work / 'shared' / 'libraries'
            complete = cache / 'A' / 'complete.json'
            unchanged = complete.stat().st_ino, complete.stat().st_mtime_ns, complete.read_bytes()
            (cache / 'D').rename(cache / '.pending-D')
            run(prepare)
            self.assertEqual((complete.stat().st_ino, complete.stat().st_mtime_ns,
                              complete.read_bytes()), unchanged)
            self.assertTrue((cache / 'D' / 'complete.json').is_file())
            self.assertFalse((cache / '.pending-D').exists())
            for organelle, contig in [('cp', 'chloroplast'), ('mt', 'mitochondria')]:
                # CP analysis retains some positions not used to calculate breadth.
                (work / 'allow.bed').write_text(f'{contig}\t285\t425\n')
                # Exclude bases which would otherwise have reads, not just uncovered flanks.
                (work / 'analysis.bed').write_text(f'{contig}\t260\t415\n')
                command = ['bash', str(ROOT / f'01_callable_alignments/{organelle}/run.sh'),
                           '--manifest', 'samples.tsv', '--reference', 'reference.fa',
                           '--analysis-bed', 'analysis.bed', '--output-dir', 'out',
                           '--threads', '2', '--min-breadth', '0.70']
                if organelle == 'mt':
                    (work / 'exclude.bed').write_text(f'{contig}\t0\t250\n{contig}\t425\t700\n')
                    command.extend(['--exclude-bed', 'exclude.bed'])
                else:
                    command.extend(['--eligibility-bed', 'allow.bed'])
                result = subprocess.run(command, cwd=work, text=True, capture_output=True, check=False)
                output = work / 'out' / organelle
                detail = output / 'commands.log'
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr + (
                    detail.read_text()[-5000:] if detail.exists() else ''))
                # Keep the same masks and manifest order; compare the scientific
                # outputs byte for byte against the original separate mapping.
                shared = command.copy()
                shared[shared.index('out')] = 'cached_out'
                run([*shared, '--mapping-cache', 'shared'])
                cached_out = work / 'cached_out' / organelle
                for name in ('sample_qc.tsv', 'eligible_samples.tsv', 'included_sites.bed',
                             'callable_alignment.fa', 'alignment_summary.json'):
                    self.assertEqual((cached_out / name).read_bytes(), (output / name).read_bytes(),
                                     f'{organelle}: {name}')
                self.assertNotIn('bwa mem', (cached_out / 'commands.log').read_text())
                with (output / 'callable_alignment.fa').open() as handle:
                    records = SeqIO.to_dict(SeqIO.parse(handle, 'fasta'))
                expected = 'BCAD' if organelle == 'cp' else 'BCA'
                self.assertEqual(list(records), list(expected))
                self.assertEqual(len(records['A']), 700)
                self.assertEqual(str(records['A'].seq)[240], 'N')
                self.assertEqual(str(records['A'].seq)[255], 'N')
                self.assertEqual(str(records['A'].seq)[280], reference[contig][280])
                self.assertEqual(str(records['A'].seq)[300], reference[contig][300])
                self.assertNotIn(str(records['C'].seq)[300], ('N', reference[contig][300]))
                summary = json.loads((output / 'alignment_summary.json').read_text())
                self.assertEqual(summary['alignment_samples'], len(expected))
                self.assertEqual(summary['variable_columns'], 1)
                with (output / 'eligible_samples.tsv').open() as handle:
                    self.assertEqual([r['sample'] for r in csv.DictReader(handle, delimiter='\t')], list(expected))
                if organelle == 'mt':
                    with (output / 'sample_qc.tsv').open() as handle:
                        by_sample = {r['sample']: r for r in csv.DictReader(handle, delimiter='\t')}
                    self.assertEqual(by_sample['D']['status'], 'excluded_low_breadth')
                else:
                    self.assertFalse((work / 'out/mt').exists())
                # Feed the generated FASTA and eligible-sample TSV directly
                # into the existing downstream tools, without renaming IDs.
                tree_run = ROOT / f'02_organelle_trees/{organelle}/run.sh'
                stats_run = ROOT / f'03_population_genetics/{organelle}/run.sh'
                for launcher, options in (
                    (tree_run, ['--model', 'JC', '--compute-p-distance', '--output-dir', 'trees']),
                    (stats_run, ['--metadata', str(output / 'eligible_samples.tsv'), '--output-dir', 'stats']),
                ):
                    downstream = subprocess.run(['bash', str(launcher), '--alignment',
                                                 str(output / 'callable_alignment.fa'), *options],
                                                cwd=work, text=True, capture_output=True, check=False)
                    self.assertEqual(downstream.returncode, 0, downstream.stdout + downstream.stderr)
                tree = Phylo.read(work / 'trees' / organelle / 'ml.treefile', 'newick')
                self.assertCountEqual([tip.name for tip in tree.get_terminals()], expected)
                with (work / 'stats' / organelle / 'hudson_fst.tsv').open() as handle:
                    pair, = csv.DictReader(handle, delimiter='\t')
                # Both CP populations are fixed for different bases. For MT,
                # population Q is a singleton and FST must stay undefined.
                self.assertEqual(pair['fst'], '1.0' if organelle == 'cp' else 'nan')
            # Worker count can change on resume, but mapping thread count cannot.
            mismatch = prepare.copy()
            mismatch[mismatch.index('--threads') + 1] = '1'
            rejected = subprocess.run(mismatch, cwd=work, text=True, capture_output=True, check=False)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn('inputs, tools or threads changed', rejected.stderr)
            self.assertEqual((complete.stat().st_ino, complete.stat().st_mtime_ns,
                              complete.read_bytes()), unchanged)
            alternate = prepare.copy()
            alternate[alternate.index('--mapping-cache') + 1] = 'alternate'
            alternate[alternate.index('--threads') + 1] = '1'
            run(alternate)
            shutil.rmtree(cache / 'A')
            shutil.copytree(work / 'alternate/libraries/A', cache / 'A')
            rejected = subprocess.run(prepare, cwd=work, text=True, capture_output=True, check=False)
            self.assertNotEqual(rejected.returncode, 0, 'Accepted a checkpoint from a different cache identity')
            self.assertIn('does not match this cache', rejected.stderr)
            shutil.rmtree(cache / 'A')
            run(prepare)
            # A corrupt BAM cannot be treated as successful or silently replaced.
            damaged = cache / 'A' / 'cp.bam'
            damaged.write_bytes(b'not a BAM')
            rejected = subprocess.run(prepare, cwd=work, text=True, capture_output=True, check=False)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn('Checksum mismatch', rejected.stderr)
            self.assertEqual(damaged.read_bytes(), b'not a BAM')
            read = work / 'A_1.fq'
            original = read.stat()
            read.write_bytes(read.read_bytes().replace(b'I', b'H', 1))
            os.utime(read, ns=(original.st_atime_ns, original.st_mtime_ns))
            rejected = subprocess.run(prepare, cwd=work, text=True, capture_output=True, check=False)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn('inputs, tools or threads changed', rejected.stderr)
