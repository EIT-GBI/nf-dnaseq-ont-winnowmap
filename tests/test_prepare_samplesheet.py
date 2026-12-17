import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / 'bin' / 'prepare_samplesheet.py'


class PrepareSamplesheetTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()
        self.manifest = self.root / 'manifest' / 'inputs.csv'
        self.manifest.parent.mkdir()
        self.output = self.root / 'output'

    def create_input(self, relative_path):
        path = self.manifest.parent / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
        return path

    def write_manifest(self, *rows, directory_column='data_directory'):
        with self.manifest.open('w', newline='', encoding='utf-8') as output:
            writer = csv.writer(output)
            writer.writerow(['sample', directory_column, 'reference'])
            writer.writerows(rows)

    def run_script(self, *args):
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(self.manifest),
             '--output-dir', str(self.output), *args],
            cwd=self.root, text=True, capture_output=True,
        )

    def read_csv(self, filename):
        with (self.output / filename).open(newline='', encoding='utf-8') as source:
            return list(csv.reader(source))

    def assert_error(self, message, *args):
        result = self.run_script(*args)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(message, result.stderr)
        self.assertFalse(self.output.exists())

    def test_scans_listed_folders_only_with_progress_and_stable_order(self):
        last = self.create_input('a, run/z.bam')
        first = self.create_input('a, run/a.BAM')
        extra = self.create_input('second_run/extra.bam')
        other = self.create_input('b_run/reads.bam')
        self.create_input('a, run/nested/ignore.bam')
        self.write_manifest(('B', 'b_run', 'ref.fa'), ('A', 'second_run', 'ref.fa'),
                            ('A', 'a, run', './ref.fa'))

        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(f"Scanning 'A': {first.parent}\n  BAM files found: 2", result.stderr)
        self.assertEqual(result.stdout.splitlines(), [str(self.output / 'samplesheet.csv')])
        reference = str(self.manifest.parent / 'ref.fa')
        self.assertEqual(self.read_csv('samplesheet.csv'), [
            ['id', 'reads', 'reference'],
            ['A', str(first), reference],
            ['A', str(last), reference],
            ['A', str(extra), reference],
            ['B', str(other), reference],
        ])
        self.assertFalse((self.output / 'compare.csv').exists())

    def test_lists_each_selected_pod5_folder_once(self):
        barcode_file = self.create_input('run/pod5_pass/barcode01/part1.pod5')
        self.create_input('run/pod5_pass/barcode01/part2.pod5')
        second_barcode_file = self.create_input('run/pod5_pass/barcode02/part1.pod5')
        self.create_input('run/pod5_pass/barcode01/nested/ignore.pod5')
        self.write_manifest(('A', str(second_barcode_file.parent), 'ref.fa'),
                            ('A', str(barcode_file.parent), 'ref.fa'))

        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(f"Scanning 'A': {barcode_file.parent}\n  BAM files found: 0, POD5 files found: 2",
                      result.stderr)
        reference = str(self.manifest.parent / 'ref.fa')
        self.assertEqual(self.read_csv('samplesheet.csv'), [
            ['id', 'reads', 'reference'],
            ['A', str(barcode_file.parent), reference],
            ['A', str(second_barcode_file.parent), reference],
        ])

    def test_rejects_mixed_input_formats(self):
        self.create_input('one/reads.bam')
        self.create_input('two/reads.pod5')
        self.write_manifest(('A', 'one', 'ref.fa'), ('B', 'two', 'ref.fa'))
        self.assert_error('use a single input format per samplesheet')
        self.create_input('one/also.pod5')
        self.write_manifest(('A', 'one', 'ref.fa'))
        self.assert_error('use a single input format per samplesheet')

    def test_legacy_bam_directory_header_still_works(self):
        bam = self.create_input('one/reads.bam')
        self.create_input('one/reads.pod5')
        self.write_manifest(('A', 'one', 'ref.fa'), directory_column='bam_directory')
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_csv('samplesheet.csv')[1][1], str(bam))

    def test_writes_only_requested_pairs_in_argument_order(self):
        for directory in ('one', 'two', 'three'):
            self.create_input(f'{directory}/reads.bam')
        self.write_manifest(('Rabbit_IgG', 'one', 'ref.fa'), ('mCENP-A', 'two', 'ref.fa'),
                            ('other sample', 'three', 'ref.fa'))
        result = self.run_script('--compare', 'Rabbit_IgG', 'mCENP-A',
                                 '--compare', 'Rabbit_IgG', 'other sample')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_csv('compare.csv'), [
            ['comparison', 'sample_a', 'sample_b'],
            ['Rabbit_IgG_vs_mCENP-A', 'Rabbit_IgG', 'mCENP-A'],
            ['Rabbit_IgG_vs_other_sample', 'Rabbit_IgG', 'other sample'],
        ])

    def test_writes_comparison_for_pod5_samples(self):
        self.create_input('control/pod5_pass/reads.pod5')
        self.create_input('treatment/pod5_pass/reads.pod5')
        self.write_manifest(('control', 'control/pod5_pass', 'ref.fa'),
                            ('treatment', 'treatment/pod5_pass', 'ref.fa'))

        result = self.run_script('--compare', 'control', 'treatment')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_csv('compare.csv'), [
            ['comparison', 'sample_a', 'sample_b'],
            ['control_vs_treatment', 'control', 'treatment'],
        ])

    def test_rejects_directory_with_only_nested_bams(self):
        self.create_input('empty/nested/reads.bam')
        self.write_manifest(('A', 'empty', 'ref.fa'))
        self.assert_error('no BAM or POD5 files found')

    def test_rejects_duplicate_bams_across_directories(self):
        first = self.create_input('one/reads.bam')
        alias = first.parent.parent / 'two' / 'same_reads.bam'
        alias.parent.mkdir()
        alias.symlink_to(first)
        self.write_manifest(('A', 'one', 'ref.fa'), ('B', 'two', 'ref.fa'))
        self.assert_error('Duplicate BAM input')

    def test_rejects_duplicate_pod5_from_repeated_folders(self):
        self.create_input('run/barcode01/reads.pod5')
        self.write_manifest(('A', 'run/barcode01', 'ref.fa'), ('A', 'run/barcode01', 'ref.fa'))
        self.assert_error('Duplicate POD5 input')

    def test_rejects_unknown_self_and_duplicate_comparisons(self):
        self.create_input('one/reads.bam')
        self.create_input('two/reads.bam')
        self.write_manifest(('A', 'one', 'ref.fa'), ('B', 'two', 'ref.fa'))
        self.assert_error("Unknown comparison sample ID 'missing'", '--compare', 'A', 'missing')
        self.assert_error('two distinct sample IDs', '--compare', 'A', 'A')
        self.assert_error("Duplicate comparison ID 'A_vs_B'", '--compare', 'A', 'B', '--compare', 'A', 'B')

    def test_rejects_a_comparison_between_different_references(self):
        self.create_input('one/reads.bam')
        self.create_input('two/reads.bam')
        self.write_manifest(('A', 'one', 'ref.fa'), ('B', 'two', 'other.fa'))
        self.assert_error('must use the same reference', '--compare', 'A', 'B')


if __name__ == '__main__':
    unittest.main()
