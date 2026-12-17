#!/usr/bin/env python3
"""Prepare a Winnowmap samplesheet and optional comparisons from BAM or POD5 folders."""

import argparse
import csv
import re
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile


def local_path(value, base):
    return (base / Path(value).expanduser()).resolve()


def read_manifest(manifest):
    rows = []
    references = {}
    seen_files = {}
    input_format = None
    with manifest.open(encoding='utf-8-sig', newline='') as source:
        reader = csv.DictReader(source, strict=True)
        headers = reader.fieldnames or []
        directory_column = 'data_directory' if 'data_directory' in headers else 'bam_directory'
        columns = ('sample', directory_column, 'reference')
        supported = {'.bam'} if directory_column == 'bam_directory' else {'.bam', '.pod5'}
        if not set(columns).issubset(headers) or len(headers) != len(set(headers)):
            raise ValueError('Input CSV requires the columns sample,data_directory,reference.')

        for record in reader:
            line = reader.line_num
            if None in record:
                raise ValueError(f'CSV line {line} has more fields than the header.')
            if not any(value and value.strip() for value in record.values()):
                continue
            sample, directory, reference = ((record[key] or '').strip() for key in columns)
            if not all((sample, directory, reference)):
                raise ValueError(f'CSV line {line} requires a sample, data directory, and reference.')

            directory = local_path(directory, manifest.parent)
            if not directory.is_dir():
                raise ValueError(f"Sample '{sample}': data directory does not exist: {directory}")
            if not re.match(r'^[A-Za-z][A-Za-z0-9+.-]*://', reference):
                reference = str(local_path(reference, manifest.parent))
            if references.setdefault(sample, reference) != reference:
                raise ValueError(f"Sample '{sample}' uses different references across input rows.")

            print(f"Scanning '{sample}': {directory}", file=sys.stderr, flush=True)
            files = sorted(
                path for path in directory.iterdir()
                if path.suffix.lower() in supported and path.is_file()
            )
            bam_count = sum(path.suffix.lower() == '.bam' for path in files)
            counts = f'BAM files found: {bam_count}'
            if '.pod5' in supported:
                counts += f', POD5 files found: {len(files) - bam_count}'
            print(f'  {counts}', file=sys.stderr, flush=True)
            if not files:
                kinds = 'BAM' if directory_column == 'bam_directory' else 'BAM or POD5'
                raise ValueError(f"Sample '{sample}': no {kinds} files found in {directory}")

            formats = {path.suffix.lower() for path in files}
            if input_format:
                formats.add(input_format)
            if len(formats) != 1:
                raise ValueError(
                    f"Sample '{sample}': use a single input format per samplesheet. "
                    'List BAM folders or POD5 folders for this run.'
                )
            input_format = formats.pop()

            for path in files:
                info = path.stat()
                identity = (info.st_dev, info.st_ino)
                if identity in seen_files:
                    kind = input_format[1:].upper()
                    raise ValueError(f'Duplicate {kind} input: {path} (already listed via {seen_files[identity]})')
                seen_files[identity] = path
            # Dorado reads the POD5 files directly inside each submitted directory.
            inputs = [directory] if input_format == '.pod5' else [path.resolve() for path in files]
            rows.extend((sample, str(path), reference) for path in inputs)

    if not rows:
        raise ValueError('Input CSV contains no sample rows.')
    return sorted(rows), references


def comparison_rows(pairs, references):
    rows = []
    names = set()
    for sample_a, sample_b in pairs:
        for sample in (sample_a, sample_b):
            if sample not in references:
                raise ValueError(f"Unknown comparison sample ID '{sample}'.")
        if sample_a == sample_b:
            raise ValueError(f"Comparison requires two distinct sample IDs: '{sample_a}'.")
        if references[sample_a] != references[sample_b]:
            raise ValueError(f"Comparison samples '{sample_a}' and '{sample_b}' must use the same reference.")

        name = re.sub(r'[^A-Za-z0-9._-]+', '_', f'{sample_a}_vs_{sample_b}')
        if not re.match(r'^[A-Za-z0-9]', name):
            name = f'comparison_{name}'
        if name in names:
            raise ValueError(f"Duplicate comparison ID '{name}' for '{sample_a}' and '{sample_b}'.")
        names.add(name)
        rows.append((name, sample_a, sample_b))
    return rows


def write_csv(path, columns, rows):
    output = NamedTemporaryFile(mode='w', newline='', encoding='utf-8', dir=path.parent, delete=False)
    temporary = Path(output.name)
    try:
        with output:
            writer = csv.writer(output, lineterminator='\n')
            writer.writerow(columns)
            writer.writerows(rows)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_csv', type=Path, help='CSV with sample,data_directory,reference columns')
    parser.add_argument('--output-dir', type=Path, default=Path('.'),
                        help='directory for samplesheet.csv and optional compare.csv (default: current directory)')
    parser.add_argument('--compare', nargs=2, action='append', default=[], metavar=('CONTROL', 'EXPERIMENTAL'),
                        help='add a DMR pair in control, then experimental order (repeatable)')
    args = parser.parse_args()

    try:
        manifest = args.input_csv.expanduser().resolve()
        samples, references = read_manifest(manifest)
        comparisons = comparison_rows(args.compare, references)
        output_dir = args.output_dir.expanduser()
        outputs = [(output_dir / 'samplesheet.csv', ('id', 'reads', 'reference'), samples)]
        if comparisons:
            outputs.append((output_dir / 'compare.csv', ('comparison', 'sample_a', 'sample_b'), comparisons))
        if any(path.resolve() == manifest for path, _, _ in outputs):
            raise ValueError('An output would overwrite the input CSV. Choose a different --output-dir.')
        output_dir.mkdir(parents=True, exist_ok=True)
        for path, columns, rows in outputs:
            write_csv(path, columns, rows)
            print(path.resolve())
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
