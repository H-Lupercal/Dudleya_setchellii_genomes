#!/usr/bin/env python3
"""Build one reference-coordinate, haploid callable FASTA from paired FASTQs.

Both organelles compete for reads during mapping, but only the selected
organelle is assessed and called. All reference columns remain in the FASTA;
uncalled or excluded columns are N. No archived code or outputs are required.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import tempfile
from itertools import groupby
from pathlib import Path

import numpy as np
from Bio import SeqIO

CONTIG = {'cp': 'chloroplast', 'mt': 'mitochondria'}
TOOLS = ('fastp', 'bwa', 'samtools', 'bcftools')
BASES = 'ACGT'


class Commands:
    """Keep exact external commands and diagnostics in the run directory."""

    def __init__(self, log, pass_fds=()):
        self.log = log
        # Mapping subprocesses can retain the writer's lock on a hard stop.
        self.pass_fds = pass_fds

    def record(self, command):
        command = list(map(str, command))
        self.log.write('$ ' + shlex.join(command) + '\n')
        self.log.flush()
        return command

    def run(self, *command, **options):
        return subprocess.run(self.record(command), stderr=self.log, check=True,
                              pass_fds=self.pass_fds, **options)

    def lines(self, *command):
        # Exhaust the iterator to verify the subprocess completed successfully.
        with subprocess.Popen(self.record(command), stdout=subprocess.PIPE,
                              stderr=self.log, text=True) as task:
            assert task.stdout is not None
            yield from task.stdout
            if task.wait():
                raise subprocess.CalledProcessError(task.returncode, task.args)


def manifest(path):
    """Read exactly the declared libraries. Resolve relative FASTQs beside the TSV."""
    with path.open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not {'sample', 'population', 'r1', 'r2'} <= set(reader.fieldnames or []):
            raise ValueError('Manifest requires sample, population, r1 and r2 columns.')
        rows = list(reader)
    if not rows:
        raise ValueError('Manifest has no samples.')
    ids, paths = set(), set()
    for row in rows:
        sample = row['sample']
        if not sample or not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*', sample) or sample in ids:
            raise ValueError(f'Invalid or duplicate sample ID: {sample!r}')
        if not (row['population'] or '').strip():
            raise ValueError(f'Missing population for {sample}')
        ids.add(sample)
        for mate in ('r1', 'r2'):
            path_read = (path.parent / (row[mate] or '')).resolve()
            if not path_read.is_file() or path_read.stat().st_size == 0 or path_read in paths:
                raise ValueError(f'Missing, empty or reused {mate} for {sample}: {path_read}')
            paths.add(path_read)
            row[mate] = str(path_read)
    return rows


def bed_mask(path, contig, size):
    """Read the bases named by a BED (zero-based and end-exclusive)."""
    mask = np.zeros(size, dtype=bool)
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        name, start, end, *_ = line.split('\t')
        start, end = int(start), int(end)
        if name != contig or not 0 <= start < end <= size:
            raise ValueError(f'Invalid {contig} interval in {path}: {line}')
        mask[start:end] = True
    if not mask.any():
        raise ValueError(f'No included bases in {path}')
    return mask


def intervals(mask):
    """Yield each contiguous run of included bases as a BED interval."""
    for included, group in groupby(enumerate(mask), key=lambda item: item[1]):
        if included:
            start, _ = next(group)
            end = start
            for end, _ in group:
                pass
            yield start, end + 1


def map_library(cmd, row, reference, targets, output, args):
    """Trim and map once; extract the requested contigs after duplicate marking."""
    sample = row['sample']
    # Remove intermediates per library rather than accumulating trimmed FASTQs
    # and unfiltered BAMs for the entire cohort on disk.
    with tempfile.TemporaryDirectory(dir=output) as directory:
        work = Path(directory)
        r1, r2 = work / 'R1.fq.gz', work / 'R2.fq.gz'
        cmd.run('fastp', '-i', row['r1'], '-I', row['r2'], '-o', r1, '-O', r2,
                '--detect_adapter_for_pe', '--dont_eval_duplication', '-q', 20, '-u', 40,
                '-l', 50, '-w', min(args.threads, 16), '-j', output / 'fastp' / f'{sample}.json',
                '-h', work / 'fastp.html')
        # BWA emits SAM. Pipe it into name sorting so no large text SAM lands on disk.
        rg = rf'@RG\tID:{sample}\tSM:{sample}'
        bwa = cmd.record(('bwa', 'mem', '-t', args.threads, '-R', rg, reference, r1, r2))
        with subprocess.Popen(bwa, stdout=subprocess.PIPE, stderr=cmd.log,
                              pass_fds=cmd.pass_fds) as mapper:
            try:
                cmd.run('samtools', 'sort', '-n', '-o', work / 'name.bam', '-', stdin=mapper.stdout)
            finally:
                assert mapper.stdout is not None
                mapper.stdout.close()
            if mapper.wait():
                raise subprocess.CalledProcessError(mapper.returncode, bwa)
        cmd.run('samtools', 'fixmate', '-m', work / 'name.bam', work / 'mates.bam')
        (work / 'name.bam').unlink()
        cmd.run('samtools', 'sort', '-o', work / 'coordinate.bam', work / 'mates.bam')
        (work / 'mates.bam').unlink()
        cmd.run('samtools', 'markdup', work / 'coordinate.bam', work / 'marked.bam')
        (work / 'coordinate.bam').unlink()
        cmd.run('samtools', 'index', work / 'marked.bam')
        # Keep the baseline filter and record order for each target. Both
        # extractions read the same BAM when sharing the mapping pass.
        for contig, bam in targets.items():
            cmd.run('samtools', 'view', '-b', '-F', 3844, '-o', bam, work / 'marked.bam', contig)
            cmd.run('samtools', 'index', bam)


def depth_mask(cmd, bam, length, args):
    """Use filtered base depth to measure breadth, not mean read depth."""
    mask = np.zeros(length, dtype=bool)
    for line in cmd.lines('samtools', 'depth', '-s', '-q', args.min_base_quality,
                          '-Q', args.min_mapping_quality, bam):
        _, position, depth = line.split()
        mask[int(position) - 1] = int(depth) >= args.min_depth
    return mask


def table(path, fields, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def as_int(value):
    return -1 if value == '.' else int(value)


def align_from_calls(cmd, reference, target, sequence, bed, eligible, output, args):
    """Use joint haploid calls for SNPs and pileup likelihoods for invariant bases."""
    samples = [row['sample'] for row, _ in eligible]
    paths = output / 'eligible_bams.txt'
    paths.write_text(''.join(f'{bam}\n' for _, bam in eligible))
    likelihoods, calls = output / 'likelihoods.bcf', output / 'calls.bcf'
    cmd.run('bcftools', 'mpileup', '-f', reference, '-b', paths, '-R', bed, '-d', 250,
            '-q', args.min_mapping_quality, '-Q', args.min_base_quality,
            '-a', 'FORMAT/DP,FORMAT/AD', '-Ob', '-o', likelihoods)
    # BCFtools 1.24 can write an Integer declaration for reserved INFO/MQ.
    # Normalize the header to the VCF Float declaration before reading calls.
    tmp_calls = output / 'calls.raw.bcf'
    cmd.run('bcftools', 'call', '--ploidy', 1, '-m', '-a', 'FORMAT/GQ', '-Ob', '-o', tmp_calls, likelihoods)
    header = output / 'calls.header.txt'
    header.write_text(''.join(line.replace('##INFO=<ID=MQ,Number=1,Type=Integer,',
                                          '##INFO=<ID=MQ,Number=1,Type=Float,', 1)
                              for line in cmd.lines('bcftools', 'view', '-h', tmp_calls)))
    cmd.run('bcftools', 'reheader', '-h', header, '-o', calls, tmp_calls)
    tmp_calls.unlink()
    for bcf in (likelihoods, calls):
        labels = [line.rstrip('\n') for line in cmd.lines('bcftools', 'query', '-l', bcf)]
        if labels != samples:
            raise ValueError(f'Sample order in {bcf.name} differs from the eligible manifest.')
    alignment = [bytearray(b'N' * len(sequence)) for _ in samples]

    # BCFtools does not supply GQ for invariant calls. Pileup PL is a diploid-
    # layout vector; contrast only the reference and homozygous alternatives.
    # A missing read or ambiguous likelihood never becomes a reference call.
    for line in cmd.lines('bcftools', 'query', '-f', r'%CHROM\t%POS\t%REF\t%ALT[\t%DP:%PL]\n', likelihoods):
        chrom, position, ref, alt, *fields = line.rstrip('\n').split('\t')
        index = int(position) - 1
        if chrom != target or not 0 <= index < len(sequence) or not sequence.startswith(ref, index):
            raise ValueError(f'Unexpected reference at {chrom}:{position}')
        if ref not in BASES or len(ref) != 1 or alt == '.':
            continue
        alleles = 2 + alt.count(',')
        alternatives = [k * (k + 3) // 2 for k in range(1, alleles)]
        for bases, field in zip(alignment, fields, strict=True):
            depth, pl = field.split(':')
            if as_int(depth) < args.min_depth or '.' in pl:
                continue
            values = list(map(int, pl.split(',')))
            if (len(values) == alleles * (alleles + 1) // 2
                    and min(values[k] for k in alternatives) - values[0] >= args.min_genotype_quality):
                bases[index] = ord(ref)

    # At proposed variant positions, replace the invariant pass with joint
    # calls. A rejected SNP or complex allele must not become reference by default.
    for line in cmd.lines('bcftools', 'query', '-f', r'%POS\t%REF\t%ALT\t%QUAL[\t%GT:%DP:%GQ]\n', calls):
        position, ref, alt, qual, *fields = line.rstrip('\n').split('\t')
        if alt in ('.', '<*>', '<NON_REF>'):
            continue
        index = int(position) - 1
        for bases in alignment:
            bases[index] = ord('N')
        if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES or qual == '.':
            continue
        if float(qual) < args.min_site_quality:
            continue
        allele = [ref, alt]
        accepted = []
        for field in fields:
            gt, depth, gq = field.split(':')
            valid = (gt in ('0', '1') and as_int(depth) >= args.min_depth
                     and as_int(gq) >= args.min_genotype_quality)
            accepted.append(allele[int(gt)] if valid else 'N')
        if accepted.count('N') / len(samples) <= args.max_site_missing:
            for bases, base in zip(alignment, accepted, strict=True):
                bases[index] = ord(base)
    return alignment


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--organelle', choices=CONTIG, required=True)
    for option in ('manifest', 'reference', 'output-dir'):
        parser.add_argument('--' + option, type=Path, required=True)
    region = parser.add_mutually_exclusive_group(required=True)
    region.add_argument('--eligibility-bed', type=Path, help='Inclusion intervals for breadth.')
    region.add_argument('--exclude-bed', type=Path, help='Excluded intervals, such as MT self-repeats.')
    parser.add_argument('--analysis-bed', type=Path, help='Optional analysis inclusion intervals; separate from CP breadth.')
    parser.add_argument('--mapping-cache', type=Path, help='Use verified BAMs from map/run.sh; do not remap.')
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--min-depth', type=int, default=5)
    parser.add_argument('--min-breadth', type=float, default=.80)
    parser.add_argument('--min-mt-site-fraction', type=float, default=.80)
    parser.add_argument('--min-mt-run-length', type=int, default=50)
    parser.add_argument('--min-base-quality', type=int, default=20)
    parser.add_argument('--min-mapping-quality', type=int, default=20)
    parser.add_argument('--min-genotype-quality', type=int, default=20)
    parser.add_argument('--min-site-quality', type=int, default=30)
    parser.add_argument('--max-site-missing', type=float, default=.20)
    args = parser.parse_args()
    if min(args.threads, args.min_depth, args.min_mt_run_length) < 1 or not all(
            0 < x <= 1 for x in (args.min_breadth, args.min_mt_site_fraction)) or not 0 <= args.max_site_missing < 1:
        parser.error('Threads, depth and MT run length must be positive; check fraction bounds.')
    for tool in TOOLS:
        if not shutil.which(tool):
            parser.error(f'Missing executable: {tool}. Activate the project environment.')

    rows = manifest(args.manifest)
    refs = SeqIO.to_dict(SeqIO.parse(args.reference, 'fasta'))
    if not set(CONTIG.values()) <= refs.keys():
        parser.error('Reference must contain both chloroplast and mitochondria contigs for competitive mapping.')
    target = CONTIG[args.organelle]
    sequence = str(refs[target].seq).upper()
    accessible = (bed_mask(args.eligibility_bed, target, len(sequence)) if args.eligibility_bed
                  else ~bed_mask(args.exclude_bed, target, len(sequence)))
    if not accessible.any():
        parser.error('No eligible reference bases remain after applying the BED.')
    analysis = bed_mask(args.analysis_bed, target, len(sequence)) if args.analysis_bed else accessible.copy()
    # The CP breadth mask excludes both IR copies; the CP analysis can keep
    # one copy, so its BED need not be a subset. MT repeats remain excluded.
    if args.organelle == 'mt' and (analysis & ~accessible).any():
        parser.error('MT analysis BED must not include sites outside its eligibility mask.')
    cached = None
    if args.mapping_cache:
        from mapping_cache import cached_bams

        # Check the complete cache before creating any organelle output.
        cached = cached_bams(args.mapping_cache, rows, args.reference, args.threads, args.organelle)
    output = (args.output_dir / args.organelle).resolve()
    output.mkdir(parents=True, exist_ok=False)
    os.environ['TMPDIR'] = str(output)  # Keep subprocess temporary files with the result.
    if cached is None:
        for name in ('fastp', 'bams'):
            (output / name).mkdir()
    reference = output / 'mapping_reference.fa'
    shutil.copyfile(args.reference, reference)
    # Record the exact settings and small scientific inputs, not hashes of all raw reads.
    settings = {key: str(value.resolve()) if isinstance(value, Path) else value for key, value in vars(args).items()}
    settings['input_sha256'] = {str(p.resolve()): hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in (args.manifest, args.reference, args.eligibility_bed,
                                          args.exclude_bed, args.analysis_bed) if p}
    (output / 'settings.json').write_text(json.dumps(settings, indent=2) + '\n')
    qc, eligible = [], []
    supported = np.zeros(len(sequence), dtype=np.int32)
    with (output / 'commands.log').open('w') as handle:
        cmd = Commands(handle)
        if cached is None:
            cmd.run('bwa', 'index', reference)
        cmd.run('samtools', 'faidx', reference)
        for row in rows:
            sample = row['sample']
            if cached is None:
                bam = output / 'bams' / f'{sample}.bam'
                map_library(cmd, row, reference, {target: bam}, output, args)
            else:
                bam = cached[sample]
            covered = depth_mask(cmd, bam, len(sequence), args)
            n = int(np.count_nonzero(covered & accessible))
            breadth = n / int(accessible.sum())
            status = 'eligible' if breadth >= args.min_breadth else 'excluded_low_breadth'
            qc.append({'sample': row['sample'], 'population': row['population'], 'bases_at_depth': n,
                           'eligibility_bases': int(accessible.sum()), 'breadth': breadth, 'status': status})
            if status == 'eligible':
                eligible.append((row, bam))
                supported += covered
        table(output / 'sample_qc.tsv', list(qc[0]), qc)
        if not eligible:
            raise ValueError('No eligible libraries; see sample_qc.tsv.')
        if args.organelle == 'mt':
            # Derive the retained MT intervals from this cohort, not the old one.
            analysis &= supported >= math.ceil(args.min_mt_site_fraction * len(eligible))
            blocks = [(a, b) for a, b in intervals(analysis) if b - a >= args.min_mt_run_length]
        else:
            blocks = list(intervals(analysis))
        if not blocks:
            raise ValueError('No analysis intervals remain after masking; see sample_qc.tsv.')
        bed = output / 'included_sites.bed'
        bed.write_text(''.join(f'{target}\t{start}\t{end}\n' for start, end in blocks))
        alignment = align_from_calls(cmd, reference, target, sequence, bed, eligible, output, args)
    eligible_rows = []
    # Count observed A/C/G/T states, treating N as missing, to report how
    # many positions actually vary in the alignment handed to IQ-TREE.
    observed = np.zeros((4, len(sequence)), dtype=bool)
    with (output / 'callable_alignment.fa').open('w') as handle:
        for (row, _), bases in zip(eligible, alignment, strict=True):
            count = len(bases) - bases.count(b'N')
            if count == 0:
                # Do not send an all-N library to IQ-TREE despite passing depth breadth.
                next(entry for entry in qc if entry['sample'] == row['sample'])['status'] = 'excluded_no_callable_bases'
                continue
            eligible_rows.append({'sample': row['sample'], 'population': row['population'], 'callable_bases': count})
            handle.write(f">{row['sample']}\n{bases.decode('ascii')}\n")
            encoded = np.frombuffer(bases, dtype=np.uint8)
            for j, base in enumerate(b'ACGT'):
                observed[j] |= encoded == base
    table(output / 'sample_qc.tsv', list(qc[0]), qc)
    table(output / 'eligible_samples.tsv', ['sample', 'population', 'callable_bases'], eligible_rows)
    kept = sum(end - start for start, end in blocks)
    states = observed.sum(axis=0)
    summary = {'organelle': args.organelle, 'input_samples': len(rows), 'depth_eligible_samples': len(eligible),
                   'alignment_samples': len(eligible_rows), 'alignment_columns': len(sequence),
                   'eligibility_bases': int(accessible.sum()), 'included_bases': kept,
                   'excluded_bases': len(sequence) - kept, 'called_columns': int((states > 0).sum()),
                   'variable_columns': int((states > 1).sum())}
    (output / 'alignment_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(f'{target}: {len(eligible_rows)}/{len(rows)} callable samples; {kept}/{len(sequence)} reference bases in analysis intervals.')
    if not eligible_rows:
        raise ValueError('No callable samples; see sample_qc.tsv and commands.log.')


if __name__ == '__main__':
    main()
