import fcntl
import select
import signal
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

STEP = Path(__file__).resolve().parents[1] / '01_callable_alignments'


class MappingInterrupt(unittest.TestCase):
    def test_two_interrupts_keep_writer_lock_until_worker_exits(self):
        code = '''
import fcntl
import sys
from types import SimpleNamespace
sys.path.insert(0, sys.argv[1])
import mapping_cache

def blocked_worker(*_):
    print('worker started', flush=True)
    sys.stdin.readline()
    return 'sample'

mapping_cache.prepare_library = blocked_worker
with open(sys.argv[2], 'a') as lock:
    fcntl.flock(lock, fcntl.LOCK_EX)
    try:
        mapping_cache.run_workers([{'sample': 'sample'}], None, None,
                                  SimpleNamespace(workers=1), {}, lock.fileno())
    except KeyboardInterrupt:
        sys.exit(130)
'''
        with tempfile.TemporaryDirectory() as temp:
            lock_path = Path(temp) / 'writer.lock'
            proc = subprocess.Popen([sys.executable, '-B', '-c', code, str(STEP), str(lock_path)],
                                    stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            try:
                assert proc.stdout is not None and proc.stderr is not None
                self.assertTrue(select.select([proc.stdout], [], [], 10)[0], 'No worker startup')
                self.assertEqual(proc.stdout.readline(), b'worker started\n')
                proc.send_signal(signal.SIGINT)
                self.assertFalse(select.select([proc.stderr], [], [], .3)[0])
                proc.send_signal(signal.SIGINT)
                self.assertFalse(select.select([proc.stderr], [], [], .3)[0])
                with lock_path.open('a') as contender, self.assertRaises(BlockingIOError):
                    fcntl.flock(contender, fcntl.LOCK_EX | fcntl.LOCK_NB)
                _, stderr = proc.communicate(input=b'\n', timeout=10)
                self.assertEqual(proc.returncode, 130, stderr)
                with lock_path.open('a') as contender:
                    fcntl.flock(contender, fcntl.LOCK_EX | fcntl.LOCK_NB)
            finally:
                if proc.poll() is None:
                    proc.kill()
                proc.communicate()
