#!/usr/bin/env python3
"""Core end-to-end checks using the small dataset in tests/data."""
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import h5py

import layout_helpers as layout

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'tests' / 'data'
BINARY = Path(os.environ.get('RUST_HIC_BIN', ROOT / 'target/release/rust-hic'))


def run(*args, expect_success=True):
    result = subprocess.run([str(arg) for arg in args], capture_output=True, text=True, timeout=90)
    if (result.returncode == 0) != expect_success:
        raise AssertionError(f"command: {args}\nstdout: {result.stdout}\nstderr: {result.stderr}")
    return result


def pair_rows(path):
    return sorted(line for line in path.read_text().splitlines() if not line.startswith('#'))


def bwa_mem2():
    configured = os.environ.get('RUST_HIC_BWA_MEM2')
    candidate = Path(configured) if configured else Path(shutil.which('bwa-mem2') or ROOT / 'envs/runhic/bin/bwa-mem2')
    if not candidate.is_file() or not os.access(candidate, os.X_OK):
        raise AssertionError('Install bwa-mem2 or set RUST_HIC_BWA_MEM2 to its executable')
    return candidate.resolve()


class CoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not BINARY.is_file():
            raise RuntimeError(f'Build rust-hic first: {BINARY} not found')
        cls.temporary = tempfile.TemporaryDirectory(prefix='rust-hic-tests-')
        cls.work = Path(cls.temporary.name)
        cls.index = cls.work / 'fastq-index'
        run(BINARY, 'index', DATA / 'R1.fastq.gz', DATA / 'R2.fastq.gz', '--chunks', '3', '-o', cls.index)

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def test_01_fastq_index(self):
        """Chunk boundaries cover each original mate exactly once, with matching IDs."""
        manifest = json.loads((self.index / 'manifest.json').read_text())
        self.assertEqual(manifest['chunks'], 3)
        self.assertTrue((self.index / 'input-001.gzidx').is_file())
        self.assertTrue((self.index / 'input-002.gzidx').is_file())
        mates = [gzip.decompress((DATA / f'R{i}.fastq.gz').read_bytes()) for i in (1, 2)]
        chunks = [[], []]
        for mate in (0, 1):
            offsets = [boundary['uncompressed_offsets'][mate] for boundary in manifest['boundaries']]
            self.assertEqual((offsets[0], offsets[-1]), (0, len(mates[mate])))
            for start, end in zip(offsets, offsets[1:]):
                lines = mates[mate][start:end].splitlines()
                self.assertGreater(len(lines), 0)
                self.assertEqual(len(lines) % 4, 0)
                chunks[mate].append([lines[i].split()[0].removesuffix(f'/{mate + 1}'.encode()) for i in range(0, len(lines), 4)])
            self.assertEqual(sum(map(len, chunks[mate])), 1024)
        self.assertEqual(chunks[0], chunks[1])
        default_index = self.work / 'default-index'
        run(BINARY, 'index', DATA / 'R1.fastq.gz', DATA / 'R2.fastq.gz', '-o', default_index)
        self.assertEqual(json.loads((default_index / 'manifest.json').read_text())['chunks'], 1)

    def test_01_concatenated_gzip_members(self):
        """Index and read FASTQ inputs composed of multiple gzip members."""
        inputs = []
        expected = []
        for mate in (1, 2):
            data = gzip.decompress((DATA / f'R{mate}.fastq.gz').read_bytes())
            lines = data.splitlines(keepends=True)
            split = (len(lines) // 8) * 4
            path = self.work / f'concatenated-r{mate}.fastq.gz'
            path.write_bytes(gzip.compress(b''.join(lines[:split])) +
                             gzip.compress(b''.join(lines[split:])))
            inputs.append(path)
            expected.append(data.decode())
        index = self.work / 'concatenated-index'
        run(BINARY, 'index', *inputs, '--chunks', '1', '-o', index)
        for mate in (1, 2):
            result = run(BINARY, 'index', '--internal', 'stream', index, '0', str(mate))
            self.assertEqual(result.stdout, expected[mate - 1])

    def test_02_mapping_matches_bwa_mem2(self):
        """Built-in bwa-mem3 produces the same pairs as BWA-MEM2 on this dataset."""
        bwa = bwa_mem2()
        reference = self.work / 'genome.fa'
        shutil.copyfile(DATA / 'genome.fa', reference)
        run(bwa, 'index', reference)
        common = [BINARY, 'map', self.index, '-r', reference, '-x', reference, '--jobs', '2', '--threads-per-job', '2']
        run(*common, '--aligner', 'bwa-mem2', '--aligner-executable', bwa, '-o', self.work / 'bwa.pairs')
        run(*common, '-o', self.work / 'builtin.pairs')
        expected = pair_rows(self.work / 'bwa.pairs')
        actual = pair_rows(self.work / 'builtin.pairs')
        self.assertEqual(actual, expected, 'BWA-MEM2 differs')
        # `map` emits every parsed pair, including unmapped ends, matching
        # pairtools parse; filtering happens in later stages.
        self.assertEqual(len(actual), 1024)
        self.assertEqual(sum(line.startswith('#columns:') for line in
                             (self.work / 'builtin.pairs').read_text().splitlines()), 1)
        run(*common, '--chunk', '1', '-o', self.work / 'single.pairs')
        single = pair_rows(self.work / 'single.pairs')
        self.assertTrue(single)
        self.assertTrue(set(single).issubset(actual))
        self.assertFalse((self.work / 'single.chunk-0001.pairs').exists())

    def test_03_pairs_processing(self):
        """Sort, filter, and deduplicate across chunks, then construct mcool."""
        clean = self.work / 'clean.pairs'
        run(BINARY, 'clean', DATA / 'chunk1.pairs', DATA / 'chunk2.pairs',
            '--chromsizes', DATA / 'chrom.sizes', '--fragments', DATA / 'fragments.bed',
            '--assembly', 'test', '--threads', '2', '-o', clean)
        lines = clean.read_text().splitlines()
        self.assertIn('#sorted: chr1-chr2-pos1-pos2', lines)
        rows = [line.split('\t') for line in lines if not line.startswith('#')]
        self.assertEqual(len(rows), 2)
        self.assertEqual({(r[1], int(r[2]), r[3], int(r[4])) for r in rows},
                         {('chr1', 1, 'chr1', 11), ('chr1', 20, 'chr2', 30)})
        original = clean.read_bytes()
        run(BINARY, 'clean', DATA / 'chunk1.pairs', '--chromsizes', DATA / 'chrom.sizes',
            '-o', clean, expect_success=False)
        self.assertEqual(clean.read_bytes(), original)
        # Sorting annotated pairs must retain all fields and exchange the two
        # fragment triplets whenever the two ends are flipped.
        annotated = self.work / 'annotated.pairs'
        annotated.write_text(
            '## pairs format v1.0.0\n'
            '#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type '
            'rfrag1 rfrag_start1 rfrag_end1 rfrag2 rfrag_start2 rfrag_end2\n'
            'flipped\tchr2\t30\tchr1\t20\t+\t-\tUR\t2\t21\t40\t1\t11\t20\n'
        )
        preserved = self.work / 'preserved.pairs'
        run(BINARY, 'clean', annotated, clean, '--chromsizes', DATA / 'chrom.sizes',
            '--assembly', 'test', '--threads', '2', '-o', preserved)
        rows14 = [line.split('\t') for line in pair_rows(preserved)]
        self.assertTrue(all(len(row) == 14 for row in rows14))
        flipped = next(row for row in rows14 if row[0] == 'flipped')
        self.assertEqual(flipped, ['flipped', 'chr1', '20', 'chr2', '30', '-', '+', 'RU',
                                   '1', '11', '20', '2', '21', '40'])
        # Reject unknown columns, rows that disagree with the header, and mixed
        # layouts across inputs; never silently drop an unrecognized field.
        invalid = self.work / 'invalid.pairs'
        for header, row in [
            ('readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type extra',
             'x\tchr1\t1\tchr1\t11\t+\t-\tUU\tvalue'),
            ('readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type',
             'x\tchr1\t1\tchr1\t11\t+\t-\tUU\tvalue'),
        ]:
            invalid.write_text(f'#columns: {header}\n{row}\n')
            run(BINARY, 'clean', invalid, '--chromsizes', DATA / 'chrom.sizes',
                '-o', self.work / 'invalid-clean.pairs', expect_success=False)
            run(BINARY, 'matrix', invalid, '--chromsizes', DATA / 'chrom.sizes',
                '-o', self.work / 'invalid.mcool', expect_success=False)
        run(BINARY, 'clean', DATA / 'chunk1.pairs', annotated,
            '--chromsizes', DATA / 'chrom.sizes', '-o', self.work / 'mixed.pairs',
            expect_success=False)
        run(BINARY, 'clean', annotated, '--chromsizes', DATA / 'chrom.sizes',
            '--fragments', DATA / 'fragments.bed', '-o', self.work / 'refilter.pairs',
            expect_success=False)
        # Exercise the separate merge path used by input_sorted: true.
        config = self.work / 'sorted-config.json'
        result_dir = self.work / 'sorted-run'
        split_lines = preserved.read_text().splitlines(keepends=True)
        header = ''.join(line for line in split_lines if line.startswith('#'))
        bodies = [line for line in split_lines if not line.startswith('#')]
        sorted_inputs = [self.work / f'sorted-{i}.pairs' for i in range(2)]
        for i, path in enumerate(sorted_inputs):
            path.write_text(header + ''.join(bodies[i::2]))
        config.write_text(json.dumps({
            'assembly': 'test', 'chromsizes': str(DATA / 'chrom.sizes'),
            'input_pairs': [str(path) for path in sorted_inputs], 'input_sorted': True,
            'output_dir': str(result_dir), 'scratch_dir': str(self.work),
            'keep_pairs': True,
            'resolutions': [5000], 'balance_max_iterations': 10,
        }))
        run(BINARY, 'run', config)
        self.assertEqual(pair_rows(layout.pairs(result_dir)), pair_rows(preserved))
        mcool = self.work / 'contacts.mcool'
        run(BINARY, 'matrix', clean, '--chromsizes', DATA / 'chrom.sizes',
            '--assembly', 'test', '--threads', '2', '-o', mcool)
        with h5py.File(mcool, 'r') as f:
            self.assertEqual(len(f['resolutions']), 10)
            for resolution in ('5000', '10000', '5000000'):
                self.assertEqual(int(f[f'resolutions/{resolution}/pixels/count'][:].sum()), 2)
                self.assertEqual(f[f'resolutions/{resolution}/bins/weight'].compression, 'gzip')
                for group, columns in (('chroms', ('name', 'length')),
                                       ('bins', ('chrom', 'start', 'end')),
                                       ('indexes', ('chrom_offset', 'bin1_offset')),
                                       ('pixels', ('bin1_id', 'bin2_id', 'count'))):
                    for column in columns:
                        dataset = f[f'resolutions/{resolution}/{group}/{column}']
                        self.assertEqual(dataset.compression, 'gzip')
                        self.assertTrue(dataset.shuffle)

        # Empty pixel arrays must remain valid chunked, compressed HDF5 datasets.
        empty = self.work / 'empty.pairs'
        empty.write_text(''.join(line for line in clean.read_text().splitlines(keepends=True)
                                 if line.startswith('#')))
        empty_mcool = self.work / 'empty.mcool'
        run(BINARY, 'matrix', empty, '--chromsizes', DATA / 'chrom.sizes',
            '--assembly', 'test', '--threads', '2', '--resolutions', '5000', '-o', empty_mcool)
        with h5py.File(empty_mcool, 'r') as f:
            for column in ('bin1_id', 'bin2_id', 'count'):
                dataset = f[f'resolutions/5000/pixels/{column}']
                self.assertEqual(dataset.shape, (0,))
                self.assertEqual(dataset.compression, 'gzip')

    def test_04_matrix_chromosome_order(self):
        """Matrix sorting preserves every contig and its contacts."""
        chromsizes = self.work / 'human.chrom.sizes'
        names = ('chr10', 'chrUn_10', 'chrUn_2', 'chr02', 'chr2', 'chrM', 'chr1',
                 'chr14_GL000009v2_random', 'chrY', 'chrX')
        chromsizes.write_text(''.join(f'{name}\t1000\n' for name in names))
        pairs = self.work / 'human.pairs'
        pairs.write_text(
            '## pairs format v1.0.0\n'
            '#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n'
            'a\tchr10\t100\tchr2\t200\t+\t-\tUU\n'
            'b\tchr1\t100\tchrM\t300\t+\t-\tUU\n'
            'c\tchr1\t100\tchrUn_10\t200\t+\t-\tUU\n'
            'd\tchr14_GL000009v2_random\t100\tchr10\t200\t+\t-\tUU\n'
        )
        sorted_names = ['chr1', 'chr2', 'chr02', 'chr10', 'chrX', 'chrY', 'chrM',
                        'chr14_GL000009v2_random', 'chrUn_2', 'chrUn_10']
        config = self.work / 'human.json'
        for sort, expected in ((True, sorted_names), (False, list(names))):
            matrix = self.work / f'human-{sort}.mcool'
            args = [] if sort else ['--no-sort-chromosomes']
            run(BINARY, 'matrix', pairs, '--chromsizes', chromsizes, '--assembly', 'hg38',
                '--resolutions', '100,200', '--threads', '2', *args, '-o', matrix)
            output = self.work / f'human-run-{sort}'
            config_data = {
                'assembly': 'hg38', 'chromsizes': str(chromsizes),
                'input_pairs': [str(pairs)], 'output_dir': str(output),
                'scratch_dir': str(self.work), 'keep_pairs': True,
                'resolutions': [100, 200], 'balance_max_iterations': 1,
            }
            if not sort:
                config_data['sort_chromosomes'] = False
            config.write_text(json.dumps(config_data))
            run(BINARY, 'run', config)
            self.assertEqual(len(pair_rows(layout.pairs(output))), 4)
            for path in (matrix, layout.mcool(output)):
                with h5py.File(path, 'r') as f:
                    for resolution in ('100', '200'):
                        group = f[f'resolutions/{resolution}']
                        chroms = [name.decode() for name in group['chroms/name'][:]]
                        self.assertEqual(chroms, expected)
                        self.assertEqual(int(group['pixels/count'][:].sum()), 4)
                        bin_chrom, starts = group['bins/chrom'][:], group['bins/start'][:]
                        actual = {}
                        for a, b, count in zip(group['pixels/bin1_id'][:], group['pixels/bin2_id'][:],
                                               group['pixels/count'][:]):
                            key = tuple(sorted(((chroms[bin_chrom[a]], int(starts[a])),
                                                (chroms[bin_chrom[b]], int(starts[b])))))
                            actual[key] = int(count)
                        res = int(resolution)
                        expected_pairs = [('chr10', 100, 'chr2', 200), ('chr1', 100, 'chrM', 300),
                                          ('chr1', 100, 'chrUn_10', 200),
                                          ('chr14_GL000009v2_random', 100, 'chr10', 200)]
                        expected_pixels = {
                            tuple(sorted(((a, (p - 1) // res * res), (b, (q - 1) // res * res)))): 1
                            for a, p, b, q in expected_pairs
                        }
                        self.assertEqual(actual, expected_pixels)

        invalid = self.work / 'unknown-contig.pairs'
        invalid.write_text(pairs.read_text() + 'e\tchr1\t100\tchrMissing\t200\t+\t-\tUU\n')
        result = run(BINARY, 'matrix', invalid, '--chromsizes', chromsizes, '--assembly', 'hg38',
                     '--resolutions', '100', '-o', self.work / 'invalid-contig.mcool',
                     expect_success=False)
        self.assertIn('unknown chromosome chrMissing', result.stderr)

        # Custom assemblies with only scaffold names are valid too.
        sizes = self.work / 'scaffold.chrom.sizes'
        sizes.write_text('scaffold_10\t1000\nscaffold_2\t1000\n')
        scaffold_pairs = self.work / 'scaffold.pairs'
        scaffold_pairs.write_text('## pairs format v1.0.0\n'
                                  '#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n'
                                  'x\tscaffold_10\t10\tscaffold_2\t20\t+\t-\tUU\n')
        path = self.work / 'scaffold.mcool'
        run(BINARY, 'matrix', scaffold_pairs, '--chromsizes', sizes,
            '--resolutions', '100', '-o', path)
        with h5py.File(path, 'r') as f:
            group = f['resolutions/100']
            self.assertEqual([name.decode() for name in group['chroms/name'][:]],
                             ['scaffold_2', 'scaffold_10'])
            self.assertEqual(int(group['pixels/count'][:].sum()), 1)


    def test_05_sort_does_not_depend_on_assembly(self):
        """The same names produce the same order across assembly labels."""
        names = ['chrUn_KI27010', 'chr20', 'chr19', 'chr2', 'chrX', 'chrY',
                 'chrM', 'chr10', 'chr1', 'chrUn_KI2702']
        for assembly, bare in [('hg38', False), ('GRCh38.p14', True),
                               ('mm10', False), ('GRCm39', True), ('unknown', False)]:
            def name(value):
                return ('MT' if value == 'chrM' else value.removeprefix('chr')) if bare else value
            ref = self.work / f'{assembly}.sizes'
            ref.write_text(''.join(f'{name(c)}\t1000\n' for c in names))
            pairs = self.work / f'{assembly}.pairs'
            pairs.write_text(
                '## pairs format v1.0.0\n'
                '#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n'
                f'a\t{name("chr20")}\t101\t{name("chr1")}\t1\t+\t-\tUU\n'
                f'b\t{name("chrUn_KI27010")}\t1\t{name("chr19")}\t101\t+\t-\tUU\n'
            )
            matrix = self.work / f'{assembly}.mcool'
            run(BINARY, 'matrix', pairs, '--chromsizes', ref, '--assembly', assembly,
                '--resolutions', '100,200', '--threads', '2', '-o', matrix)
            primary = ['chr1', 'chr2', 'chr10', 'chr19', 'chr20', 'chrX', 'chrY', 'chrM']
            expected = [name(c) for c in primary + ['chrUn_KI2702', 'chrUn_KI27010']]
            with h5py.File(matrix, 'r') as f:
                for res in ('100', '200'):
                    group = f[f'resolutions/{res}']
                    chroms = [c.decode() for c in group['chroms/name'][:]]
                    self.assertEqual(chroms, expected)
                    self.assertEqual(int(group['pixels/count'][:].sum()), 2)
                    bins_chrom, starts = group['bins/chrom'][:], group['bins/start'][:]
                    actual = {}
                    for a, b, count in zip(group['pixels/bin1_id'][:], group['pixels/bin2_id'][:],
                                           group['pixels/count'][:]):
                        endpoints = tuple(sorted(((chroms[bins_chrom[a]], int(starts[a])),
                                                  (chroms[bins_chrom[b]], int(starts[b])))))
                        actual[endpoints] = int(count)
                    step = int(res)
                    expected_pixels = {
                        tuple(sorted(((name('chr1'), 0), (name('chr20'), 100 // step * step)))): 1,
                        tuple(sorted(((name('chrUn_KI27010'), 0), (name('chr19'), 100 // step * step)))): 1,
                    }
                    self.assertEqual(actual, expected_pixels)


if __name__ == '__main__':
    unittest.main(verbosity=2)
