#!/usr/bin/env python3
"""Multi-input gzip indexes preserve chunks and detect inconsistent reads."""
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import h5py

from test_slurm import write_scheduler

ROOT = Path(__file__).resolve().parent.parent
BIN = Path(os.environ.get('RUST_HIC_BIN', ROOT / 'target/release/rust-hic'))


def run(*args):
    return subprocess.run([str(x) for x in args], capture_output=True, timeout=120)


class MultiFastqIndex(unittest.TestCase):
    def make_fastq(self, path, suffix, count=4000, bad=None):
        data = bytearray()
        for i in range(count):
            name = 'wrong' if i == bad else f'read{i:06}'
            size = 20 + (i % 19)
            data.extend(f'@{name}/{suffix} comment\n'.encode())
            data.extend(b'A' * size + b'\n+\n' + b'I' * size + b'\n')
        path.write_bytes(gzip.compress(data))
        return bytes(data)

    def test_multiple_extra_inputs_and_random_access(self):
        with tempfile.TemporaryDirectory(prefix='multi-fastq-') as d:
            p = Path(d)
            inputs = [p / f'r{i}.gz' for i in range(4)]
            original = [self.make_fastq(path, suffix) for path, suffix in zip(inputs, (1, 3, 2, 1))]
            out = p / 'index'
            result = run(BIN, 'index', inputs[0], inputs[1], '--extra-read', inputs[2],
                         '--extra-read', inputs[3], '--chunks', 3, '--threads-per-mate', 1, '-o', out)
            self.assertEqual(result.returncode, 0, result.stderr.decode())
            manifest = json.loads((out / 'manifest.json').read_text())
            self.assertEqual((manifest['version'], len(manifest['inputs']), manifest['chunks']), (3, 4, 3))
            self.assertEqual([item['index'] for item in manifest['inputs']],
                             [f'input-{i:03}.gzidx' for i in range(1, 5)])
            self.assertEqual([item['name'] for item in manifest['inputs']],
                             [path.name for path in inputs])
            self.assertEqual(manifest['inputs'][0]['roles'], ['genomic_read_1'])
            self.assertEqual(manifest['inputs'][1]['roles'], ['genomic_read_2'])
            self.assertEqual(manifest['inputs'][2]['roles'], [])
            for boundary in manifest['boundaries']:
                self.assertEqual(len(boundary['uncompressed_offsets']), 4)
                self.assertEqual(len(boundary['checkpoints']), 4)
                self.assertNotIn('r1_uncompressed_offset', boundary)
            for i, expected in enumerate(original, start=1):
                pieces = []
                for chunk in range(3):
                    result = run(BIN, 'index', '--internal', 'stream', out, chunk, i)
                    self.assertEqual(result.returncode, 0, result.stderr.decode())
                    pieces.append(result.stdout)
                self.assertEqual(b''.join(pieces), expected)

            occupied = p / 'occupied'
            occupied.mkdir()
            recovery = occupied / 'input-003.gzidx'
            recovery.symlink_to(p / 'missing')
            result = run(BIN, 'index', inputs[0], inputs[1], '--extra-read', inputs[2],
                         '--chunks', 1, '-o', occupied)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b'index output already exists', result.stderr)
            self.assertTrue(recovery.is_symlink())
            self.assertFalse((occupied / 'index.log').exists())

            # Old indexes remain readable without rewriting their manifests.
            for version, n in ((1, 2), (2, 4)):
                legacy = p / f'legacy-v{version}'
                shutil.copytree(out, legacy)
                old = json.loads((legacy / 'manifest.json').read_text())
                old['version'] = version
                old['inputs'] = old['inputs'][:n]
                for entry in old['inputs']:
                    entry.pop('name'); entry.pop('roles')
                for boundary in old['boundaries']:
                    offsets = boundary.pop('uncompressed_offsets')
                    points = boundary.pop('checkpoints')
                    boundary.update(r1_uncompressed_offset=offsets[0],
                                    r2_uncompressed_offset=offsets[1],
                                    r1_checkpoint=points[0], r2_checkpoint=points[1])
                    if n > 2:
                        boundary.update(extra_uncompressed_offsets=offsets[2:n],
                                        extra_checkpoints=points[2:n])
                (legacy / 'manifest.json').write_text(json.dumps(old))
                result = run(BIN, 'index', '--internal', 'verify', legacy)
                self.assertEqual(result.returncode, 0, result.stderr.decode())
                for i in range(n):
                    pieces = []
                    for chunk in range(3):
                        result = run(BIN, 'index', '--internal', 'stream', legacy, chunk, i + 1)
                        self.assertEqual(result.returncode, 0, result.stderr.decode())
                        pieces.append(result.stdout)
                    self.assertEqual(b''.join(pieces), original[i])
    def test_duplicate_input_files_rejected(self):
        with tempfile.TemporaryDirectory(prefix='multi-fastq-duplicate-') as d:
            p = Path(d); a, b = p / 'r1.gz', p / 'r2.gz'
            self.make_fastq(a, 1, count=10); self.make_fastq(b, 2, count=10)
            result = run(BIN, 'index', a, b, '--extra-read', a, '-o', p / 'index')
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b'distinct', result.stderr)

    def test_droplet_reports_early_barcode_mismatch_without_fifo_hang(self):
        with tempfile.TemporaryDirectory(prefix='multi-fastq-feeder-') as d:
            p = Path(d)
            a, b, extra = [p / f'r{i}.gz' for i in range(3)]
            self.make_fastq(a, 1, count=1000)
            self.make_fastq(b, 3, count=1000)
            self.make_fastq(extra, 2, count=1000, bad=123)
            index = p / 'index'
            result = run(BIN, 'index', a, b, '--extra-read', extra, '--chunks', 1,
                         '--threads-per-mate', 1, '-o', index)
            self.assertEqual(result.returncode, 0, result.stderr.decode())

            ref = p / 'ref.fa'
            ref.write_text('>chr1\nACGT\n')
            for suffix in ('.amb', '.ann', '.bwt.2bit.64', '.pac'):
                Path(str(ref) + suffix).touch()
            (p / 'chrom.sizes').write_text('chr1\t4\n')
            (p / 'whitelist').write_text('AAAAAAAAAAAAAAAA\n')
            fastp = p / 'fastp'
            fastp.write_text("""#!/usr/bin/env python3
import json, pathlib, sys
args = sys.argv[1:]
def value(flag):
    return args[args.index(flag) + 1]
if '--in1' in args:
    inputs = [pathlib.Path(value('--in1')).read_bytes().splitlines()]
    if '--in2' in args:
        inputs.append(pathlib.Path(value('--in2')).read_bytes().splitlines())
    assert all(rows[0].startswith(b'@read') and not rows[0].startswith(b'@CB=') for rows in inputs)
    pathlib.Path(value('--json')).write_text(json.dumps({'adapter_cutting': {
        'read1_adapter_sequence': 'AGATCGGAAGAGCAC',
        'read2_adapter_sequence': 'unspecified',
    }}))
elif '--stdin' in args:
    assert value('--adapter_sequence') == 'AGATCGGAAGAGCAC'
    assert value('--adapter_sequence_r2') == ''
    sys.stdout.buffer.write(sys.stdin.buffer.read())
else:
    with open(value('-i'), 'rb') as a, open(value('-I'), 'rb') as b:
        a.read(); b.read()
""")
            fastp.chmod(0o755)
            aligner = p / 'bwa-mem3'
            aligner.write_text('#!/bin/sh\ncat >/dev/null\nprintf "@HD\\tVN:1.6\\n"\n')
            aligner.chmod(0o755)
            config = p / 'droplet.yaml'
            config.write_text(f'''sequencing_layout: droplet_three_read
read1: {a}
read3: {b}
barcode_read: {extra}
reference: {ref}
aligner_index: {ref}
aligner_executable: {aligner}
fastp_executable: {fastp}
chromsizes: {p / 'chrom.sizes'}
whitelist: {p / 'whitelist'}
output_dir: {p / 'output'}
index_dir: {index}
prefix: test
threads_per_job: 1
barcode:
  slice_start: 0
  slice_len: 16
  orientation: forward
matrix:
  enabled: false
''')
            result = subprocess.run([str(BIN), 'droplet', str(config)], capture_output=True,
                                    timeout=20)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b'extra FASTQ 1 ID differs at pair 124', result.stderr)

            self.make_fastq(extra, 2, count=999)
            shutil.rmtree(index)
            result = run(BIN, 'index', a, b, '--extra-read', extra, '--chunks', 1,
                         '--threads-per-mate', 1, '-o', index)
            self.assertEqual(result.returncode, 0, result.stderr.decode())
            result = subprocess.run([str(BIN), 'droplet', str(config)], capture_output=True,
                                    timeout=20)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b'extra FASTQ 1 ends before pair 1000', result.stderr)

            self.make_fastq(extra, 2, count=1000)
            fresh_index = p / 'fresh-index'
            config.write_text(config.read_text().replace(str(index), str(fresh_index)))
            result = run(BIN, 'droplet', config, '--barcode-preprocessing-only')
            self.assertEqual(result.returncode, 0, result.stderr.decode())
            fresh = json.loads((fresh_index / 'manifest.json').read_text())
            self.assertEqual([item['roles'] for item in fresh['inputs']],
                             [['genomic_read_1'], ['genomic_read_2'], ['cell_barcode']])

            aligner.write_text(
                '#!/usr/bin/env python3\n'
                'import sys\n'
                'sys.stdin.buffer.read()\n'
                'print("@HD\\tVN:1.6")\n'
                'print("@SQ\\tSN:chr1\\tLN:4")\n'
                'print("read000000\\t65\\tchr1\\t1\\t60\\t1M\\t*\\t0\\t0\\tA\\tI")\n'
                'print("read000000\\t145\\tchr1\\t4\\t60\\t1M\\t*\\t0\\t0\\tA\\tI")\n'
            )
            for mode in ('fused', 'post', 'none'):
                with self.subTest(mode=mode):
                    output = p / mode
                    settings = config.read_text().replace(str(p / 'output'), str(output))
                    if mode == 'none':
                        settings = settings.replace(f'barcode_read: {extra}\n', '')
                        settings = settings.replace(f'whitelist: {p / "whitelist"}\n', '')
                        settings = settings.replace(str(fresh_index), str(p / 'no-barcode-index'))
                    else:
                        settings += '  scool: true\n  scool_bin_size: 2\n  scool_min_pairs: 1\n'
                    run_config = p / f'{mode}.yaml'
                    run_config.write_text(settings + f'cell_barcode_process_mode: {mode}\n')
                    result = run(BIN, 'run', run_config, '--keep-pairs')
                    self.assertEqual(result.returncode, 0, result.stderr.decode())
                    self.assertEqual(json.loads((output / 'status.json').read_text())['pairs'], 1)
                    self.assertTrue((output / 'logs/fastp-raw.json').is_file())
                    self.assertEqual((output / 'logs/fastp-raw-barcode.json').exists(), mode != 'none')
                    rows = (output / 'pairs' / 'test.pairs').read_text().splitlines()
                    pairs = [row.split('\t') for row in rows if not row.startswith('#')]
                    expected = '.' if mode == 'none' else 'AAAAAAAAAAAAAAAA'
                    self.assertEqual([(row[0], row[-1]) for row in pairs],
                                     [('read000000', expected)])
                    if mode != 'none':
                        with h5py.File(output / 'matrix' / 'test.scool') as scool:
                            self.assertEqual(list(scool['cells']), [expected])
                            self.assertEqual(list(scool[f'cells/{expected}/pixels/count']), [1])

            scheduler = p / 'scheduler'
            scheduler.mkdir()
            write_scheduler(scheduler)
            env = dict(os.environ, PATH=f'{scheduler}{os.pathsep}{os.environ["PATH"]}',
                       FAKE_SLURM_DIR=str(scheduler), SLURM_ARRAY_TASK_ID='0')
            output = p / 'slurm-none'
            run_config = p / 'slurm-none.yaml'
            run_config.write_text((p / 'none.yaml').read_text().replace(str(p / 'none'), str(output)))
            result = subprocess.run([str(BIN), 'run', str(run_config), '--mode', 'slurm',
                                     '--keep-pairs'], env=env, capture_output=True, timeout=20)
            self.assertEqual(result.returncode, 0, result.stderr.decode())
            for phase in ('prepare', 'chunk', 'finish'):
                result = subprocess.run(['bash', str(output / 'slurm' / f'{phase}.sh')],
                                        env=env, capture_output=True, timeout=20)
                self.assertEqual(result.returncode, 0, result.stderr.decode())
            self.assertEqual((output / 'pairs' / 'test.pairs').read_bytes(),
                             (p / 'none' / 'pairs' / 'test.pairs').read_bytes())

            # Two-read layouts derive the barcode from the second genomic input.
            aligner.write_text(aligner.read_text().replace(
                'sys.stdin.buffer.read()', 'assert b"@CB=AAAAAAAAAAAAAAAA;read000000" in sys.stdin.buffer.read()'
            ).replace('print("read000000', 'print("CB=AAAAAAAAAAAAAAAA;read000000'))
            output = p / 'two-read'
            run_config = p / 'two-read.yaml'
            run_config.write_text(f'''sequencing_layout: two_read
read1: {a}
read2: {b}
reference: {ref}
aligner_index: {ref}
aligner_executable: {aligner}
fastp_executable: {fastp}
detect_adapter_for_pe: true
chromsizes: {p / 'chrom.sizes'}
output_dir: {output}
prefix: test
threads_per_job: 1
cell_barcode:
  barcode_orientation: forward
  barcode_rounds:
    - round_name: bc
      first_base: 1
      last_base: 16
      whitelist_file: {p / 'whitelist'}
      maximum_mismatches: 0
matrix:
  enabled: false
  scool: true
  scool_bin_size: 2
  scool_min_pairs: 1
''')
            result = run(BIN, 'run', run_config, '--keep-pairs')
            self.assertEqual(result.returncode, 0, result.stderr.decode())
            with h5py.File(output / 'matrix' / 'test.scool') as scool:
                self.assertEqual(list(scool['cells']), ['AAAAAAAAAAAAAAAA'])

            # Fixed protocol trimming still happens when fastp is unavailable.
            aligner.write_text(aligner.read_text().replace(
                'assert b"@CB=AAAAAAAAAAAAAAAA;read000000" in sys.stdin.buffer.read()',
                'reads = sys.stdin.buffer.read().splitlines()\n'
                'assert reads[0] == b"@CB=AAAAAAAAAAAAAAAA;read000000"\n'
                'assert len(reads[5]) == len(reads[7]) == 19'
            ))
            disabled = p / 'two-read-no-fastp'
            run_config.write_text(run_config.read_text()
                                  .replace(str(output), str(disabled))
                                  .replace(str(fastp), str(p / 'missing-fastp'))
                                  + '\nfastp_enabled: false\nadditional_trimming:\n'
                                    '  read2_five_prime_bases: 1\n')
            result = run(BIN, 'run', run_config, '--keep-pairs')
            self.assertEqual(result.returncode, 0, result.stderr.decode())
            self.assertFalse(list((disabled / 'logs').glob('fastp*')))
            self.assertEqual((disabled / 'pairs/test.pairs').read_bytes(),
                             (output / 'pairs/test.pairs').read_bytes())


if __name__ == '__main__':
    unittest.main(verbosity=2)
