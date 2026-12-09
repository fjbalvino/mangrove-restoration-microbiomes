#!/usr/bin/env python3
"""Reproduce the versioned Kaiju Figure 1 analysis from verified external inputs.

No classification is repeated. The Kraken reference is a read-only benchmark.
All output, including a code snapshot and logs, goes to a new local directory.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from datetime import datetime
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parent


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def verify(root, manifest):
    checks = []
    for item in json.loads(manifest.read_text())['files']:
        path = root / item['path']
        ok = (path.is_file() and path.stat().st_size == item['bytes']
              and sha(path) == item['sha256'])
        checks.append({'path': item['path'], 'passed': ok})
    bad = [x['path'] for x in checks if not x['passed']]
    if bad:
        raise ValueError('Missing or changed inputs: ' + ', '.join(bad))
    return checks


def command(args, logfile):
    print('Starting: ' + ' '.join(map(str, args)), flush=True)
    with logfile.open('w') as stream:
        child = subprocess.Popen(list(map(str, args)), stdout=stream,
                                 stderr=subprocess.STDOUT)
        try:
            while True:
                try:
                    code = child.wait(timeout=30)
                    break
                except subprocess.TimeoutExpired:
                    print('Running; log: ' + str(logfile), flush=True)
        except BaseException:
            child.terminate()
            try:
                child.wait(timeout=10)
            except subprocess.TimeoutExpired:
                child.kill()
                child.wait()
            raise
    if code:
        raise RuntimeError(f'Exit {code}; inspect {logfile}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True,
                        help='The external 14 package insumos directory')
    parser.add_argument('--out', type=Path, help='New output directory; prefix 14_')
    parser.add_argument('--depuration-inputs', type=Path,
                        help='Optional external 13 package insumos directory')
    parser.add_argument('--check-only', action='store_true')
    parser.add_argument('--precision-check', action='store_true',
                        help='Repeat the separately labelled 9,999-permutation check')
    parser.add_argument('--panel-d-tests', action='store_true',
                        help='Test the nine unique fractions and render the current annotated figure')
    parser.add_argument('--rscript', default='Rscript')
    parser.add_argument('--python', default=sys.executable)
    args = parser.parse_args()
    inputs = args.inputs.resolve()
    checks = {'analysis': verify(inputs, ROOT / 'analysis_inputs.json')}
    if args.depuration_inputs:
        checks['depuration'] = verify(args.depuration_inputs.resolve(),
                                      ROOT / 'depuration_inputs.json')
    print(f"Verified {sum(map(len, checks.values()))} input hashes.", flush=True)
    if args.check_only:
        print('CHECKED: input files only; no models or outputs created.')
        return
    if args.out is None or not args.out.name.startswith('14_'):
        parser.error('--out must be a new directory with prefix 14_')
    if args.out.exists():
        parser.error('--out already exists; no files have been changed')
    for executable in [args.rscript, args.python]:
        if shutil.which(executable) is None:
            parser.error(f'Executable unavailable: {executable}')
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    logs = out / 'logs'
    logs.mkdir()
    status = out / 'STATUS.txt'
    status.write_text('RUNNING\n')
    try:
        shutil.copytree(ROOT, out / 'code_snapshot',
                        ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
        (out / 'input_checks.json').write_text(json.dumps(checks, indent=2) + '\n')
        info = {'version': 'kaiju-v1', 'started_cdmx': datetime.now(
            ZoneInfo('America/Mexico_City')).isoformat(),
            'argv': sys.argv, 'classification_rerun': False,
            'precision_check': args.precision_check,
            'panel_d_tests': args.panel_d_tests,
            'python': sys.version, 'source_snapshot': 'code_snapshot'}
        (out / 'run.json').write_text(json.dumps(info, indent=2) + '\n')
        matrix = inputs / '13_Kaiju_especies_conteos_pares.tsv'
        if args.depuration_inputs:
            rebuilt = out / '13_depurar_matriz_Kaiju'
            command([args.python, ROOT / 'code/13_depurar_matriz_Kaiju.py',
                     '--inputs', args.depuration_inputs.resolve(), '--out', rebuilt],
                    logs / '13_depuration.log')
            for name in ['13_Kaiju_especies_conteos_pares.tsv', '13_metadata_51.csv',
                         '13_taxonomia_especies.tsv', '13_balance_por_muestra.tsv',
                         '13_exclusiones_por_muestra.tsv']:
                if sha(rebuilt / name) != sha(inputs / name):
                    raise ValueError('Rebuilt file differs: ' + name)
            matrix = rebuilt / matrix.name
        command([args.python, ROOT / 'code/14_classification_ranges.py',
                 inputs / '13_balance_por_muestra.tsv', out / 'classification_ranges.json'],
                logs / '14_classification_ranges.log')
        tables = out / 'tables'
        command([args.rscript, ROOT / 'code/14_figura1_Kaiju.R', matrix,
                 inputs / '13_metadata_51.csv', tables, inputs / 'kraken_validacion'],
                logs / '14_models.log')
        command([args.python, ROOT / 'code/14_validar_independientemente.py',
                 matrix, tables, out / 'independent_validation.json'],
                logs / '14_independent_validation.log')
        if args.precision_check:
            command([args.rscript, ROOT / 'code/14_precision_permutaciones.R',
                     matrix, tables, tables], logs / '14_precision.log')
        command([args.python, ROOT / 'code/14_check_reference.py', out],
                logs / '14_reference_checks.log')
        if args.panel_d_tests:
            tests = out / '18_unique_fraction_tests'
            command([args.rscript, ROOT / 'panel_d/18_test_unique_fractions.R',
                     matrix, tables, tests], logs / '18_unique_fraction_tests.log')
            command([args.python, ROOT / 'panel_d/18_validate_unique_fractions.py',
                     matrix, tests], logs / '18_independent_validation.log')
            command([args.python, ROOT / 'panel_d/18_render_figure1_Kaiju.py',
                     tables, tests, out / 'figures'], logs / '18_render.log')
        else:
            command([args.python, ROOT / 'code/14_render_figura1_Kaiju.py',
                     tables, out / 'figures'], logs / '14_render.log')
        status.write_text('COMPLETED\n')
        print('COMPLETED: ' + str(out), flush=True)
    except BaseException:
        status.write_text('FAILED\n')
        raise


if __name__ == '__main__':
    main()
