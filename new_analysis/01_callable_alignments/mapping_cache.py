#!/usr/bin/env python3
"""Prepare and verify restartable per-library, competitively mapped CP/MT BAMs."""
import argparse
import fcntl
import hashlib
import inspect
import json
import os
import signal
import subprocess
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path
from shutil import copyfile, rmtree, which

from Bio import SeqIO
from build_alignment import CONTIG, Commands, manifest, map_library


def digest(path):
    """Hash binary cache artifacts without reading whole BAMs into memory."""
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def read_fingerprints(row):
    """Detect replaced or edited FASTQs without rereading the raw read cohort."""
    result = []
    for mate in ('r1', 'r2'):
        path = Path(row[mate])
        stat = path.stat()
        result.append([str(path), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_dev, stat.st_ino])
    return result


def identity(rows, reference, threads):
    """Separate settings affecting BAMs from workers and downstream filters."""
    tools = {}
    for name in ('fastp', 'bwa', 'samtools'):
        path = which(name)
        if not path:
            raise ValueError(f'Missing executable: {name}. Activate the project environment.')
        tools[name] = digest(Path(path))
    return {'schema': 2, 'reference_sha256': digest(reference), 'threads': threads, 'tools': tools,
                'mapping_sha256': hashlib.sha256(inspect.getsource(map_library).encode()).hexdigest(),
                'reads': {row['sample']: read_fingerprints(row) for row in rows}}


def atomic_json(path, value):
    """Never expose a partially written cache manifest."""
    stage = path.with_suffix('.tmp')
    stage.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')
    stage.replace(path)


def check_identity(cache, expected):
    """Refuse incompatible BAMs rather than silently remapping or reusing them."""
    try:
        observed = json.loads((cache / 'cache.json').read_text())
    except (OSError, ValueError) as exc:
        raise ValueError(f'Mapping cache manifest missing or unreadable: {cache}') from exc
    if observed != expected:
        raise ValueError(f'Mapping cache inputs, tools or threads changed: {cache}. Use a new cache.')


def artifacts(sample, organelles):
    """Describe the retained artifacts required for a complete checkpoint."""
    return [f'fastp/{sample}.json', 'commands.log',
            *(f'{org}.bam{ext}' for org in organelles for ext in ('', '.bai'))]


def checkpoint_identity(expected, sample):
    settings = {key: value for key, value in expected.items() if key != 'reads'}
    settings.update(sample=sample, reads=expected['reads'][sample])
    return hashlib.sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest()


def verify_checkpoint(folder, organelles, expected):
    """Check only the requested BAMs and indexes, plus their mapping audit files."""
    try:
        record = json.loads((folder / 'complete.json').read_text())
        fingerprint = record['identity']
        hashes = record['artifacts']
    except (OSError, KeyError, TypeError, ValueError) as exc:
        raise ValueError(f'Incomplete or damaged mapping checkpoint: {folder}') from exc
    if fingerprint != checkpoint_identity(expected, folder.name):
        raise ValueError(f'Checkpoint does not match this cache: {folder}')
    try:
        intact = all(hashes[name] == digest(folder / name) for name in artifacts(folder.name, organelles))
    except (OSError, KeyError, TypeError) as exc:
        raise ValueError(f'Incomplete or damaged mapping checkpoint: {folder}') from exc
    if not intact:
        raise ValueError(f'Checksum mismatch in mapping checkpoint: {folder}')


def cached_bams(cache, rows, reference, threads, organelle):
    """Return verified BAM paths without copying them or changing manifest order."""
    cache = cache.resolve(strict=True)
    expected = identity(rows, reference, threads)
    check_identity(cache, expected)
    result = {}
    for row in rows:
        sample = row['sample']
        folder = cache / 'libraries' / sample
        verify_checkpoint(folder, (organelle,), expected)
        result[sample] = folder / f'{organelle}.bam'
    return result


def prepare_library(row, reference, libraries, args, expected, lock_fd):
    """Expose a checkpoint only after both validated BAMs are ready."""
    sample = row['sample']
    final = libraries / sample
    pending = libraries / f'.pending-{sample}'
    (pending / 'fastp').mkdir(parents=True)
    targets = {contig: pending / f'{organelle}.bam' for organelle, contig in CONTIG.items()}
    expected_reads = expected['reads'][sample]
    if read_fingerprints(row) != expected_reads:
        raise ValueError(f'FASTQ changed before mapping: {sample}')
    with (pending / 'commands.log').open('w') as log:
        commands = Commands(log, pass_fds=(lock_fd,))
        map_library(commands, row, reference, targets, pending, args)
        commands.run('samtools', 'quickcheck', *targets.values())
    if read_fingerprints(row) != expected_reads:
        raise ValueError(f'FASTQ changed during mapping: {sample}')
    atomic_json(pending / 'complete.json', {'identity': checkpoint_identity(expected, sample),
                'artifacts': {name: digest(pending / name) for name in artifacts(sample, CONTIG)}})
    pending.rename(final)
    return sample


def prepare(args):
    """Serialize cache writers and parallelize only independent libraries."""
    rows = manifest(args.manifest)
    refs = SeqIO.to_dict(SeqIO.parse(args.reference, 'fasta'))
    if not set(CONTIG.values()) <= refs.keys():
        raise ValueError('Reference must contain both chloroplast and mitochondria contigs.')
    cache = args.mapping_cache.resolve()
    expected = identity(rows, args.reference, args.threads)
    cache.mkdir(parents=True, exist_ok=True)
    os.environ['TMPDIR'] = str(cache)  # Keep mapping subprocess scratch on the cache volume.
    with (cache / '.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError(f'Another process is writing the mapping cache: {cache}') from exc
        if (cache / 'cache.json').exists():
            check_identity(cache, expected)
        else:
            if any(path.name not in {'.lock', 'cache.tmp'} for path in cache.iterdir()):
                raise ValueError(f'New cache must use an empty directory: {cache}')
            atomic_json(cache / 'cache.json', expected)
        libraries = cache / 'libraries'
        libraries.mkdir(exist_ok=True)
        todo = []
        for row in rows:
            sample = row['sample']
            pending = libraries / f'.pending-{sample}'
            if pending.exists():
                rmtree(pending)
            final = libraries / sample
            if final.exists():
                verify_checkpoint(final, CONTIG, expected)
            else:
                todo.append(row)
        print(f'Reusing {len(rows) - len(todo)}/{len(rows)} verified libraries; mapping {len(todo)}.', flush=True)
        if not todo:
            return
        reference = cache / 'mapping_reference.fa'
        copyfile(args.reference, reference)
        if digest(reference) != expected['reference_sha256']:
            raise ValueError(f'Reference changed during cache setup: {args.reference}')
        log_path = cache / 'reference.log'
        try:
            with log_path.open('a') as log:
                commands = Commands(log, pass_fds=(lock.fileno(),))
                commands.run('bwa', 'index', reference)
                commands.run('samtools', 'faidx', reference)
        except subprocess.CalledProcessError as exc:
            raise ValueError(f'Reference indexing failed; see {log_path}: {exc}') from exc
        run_workers(todo, reference, libraries, args, expected, lock.fileno())


def run_workers(todo, reference, libraries, args, expected, lock_fd):
    interrupted = False

    def request_stop(_signum, _frame):
        nonlocal interrupted
        interrupted = True

    def run(row):
        if not interrupted:
            return prepare_library(row, reference, libraries, args, expected, lock_fd)

    previous_handler = signal.signal(signal.SIGINT, request_stop)
    try:
        executor = ThreadPoolExecutor(max_workers=args.workers)
        try:
            futures = {executor.submit(run, row): row['sample'] for row in todo}
            pending = set(futures)
            number = 0
            while pending and not interrupted:
                done, pending = wait(pending, timeout=.25, return_when=FIRST_COMPLETED)
                for future in done:
                    if interrupted:
                        break
                    try:
                        sample = future.result()
                    except Exception as exc:
                        log = libraries / f'.pending-{futures[future]}' / 'commands.log'
                        raise ValueError(f'Mapping failed for {futures[future]}; see {log}: {exc}') from exc
                    number += 1
                    print(f'{number}/{len(todo)} newly checkpointed: {sample}', flush=True)
        finally:
            executor.shutdown(wait=True, cancel_futures=True)
    finally:
        signal.signal(signal.SIGINT, previous_handler)
    if interrupted:
        raise KeyboardInterrupt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('manifest', 'reference', 'mapping-cache'):
        parser.add_argument('--' + option, type=Path, required=True)
    parser.add_argument('--threads', type=int, default=4, help='Mapping threads per library; match the calling launchers.')
    parser.add_argument('--workers', type=int, default=1, help='Number of libraries to map concurrently.')
    args = parser.parse_args()
    if min(args.threads, args.workers) < 1:
        parser.error('Threads and workers must be positive.')
    if args.threads * args.workers > len(os.sched_getaffinity(0)):
        parser.error('Workers times mapping threads exceeds the CPUs available to this process.')
    try:
        prepare(args)
    except KeyboardInterrupt:
        parser.exit(130, 'Interrupted. Rerun the same command to resume mapping.\n')
    except (OSError, ValueError) as exc:
        parser.exit(1, f'{exc}\n')


if __name__ == '__main__':
    main()
