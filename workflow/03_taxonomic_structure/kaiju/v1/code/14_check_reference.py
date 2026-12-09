#!/usr/bin/env python3
"""Compare a completed numerical run with the compact Kaiju v1 reference fixture."""
import csv
import json
import math
from pathlib import Path
import sys


def main():
    out = Path(sys.argv[1])
    expected = json.loads((Path(__file__).resolve().parents[1] / 'reference_checks.json').read_text())
    checks = []
    for item in expected['tables']:
        with (out / 'tables' / item['file']).open() as stream:
            rows = list(csv.DictReader(stream))
        selected = [row for row in rows if all(row[k] == str(v) for k, v in item['where'].items())]
        if len(selected) != 1:
            raise ValueError(f"Expected one row for {item['file']}: {item['where']}")
        for key, value in item['values'].items():
            actual = float(selected[0][key])
            passed = math.isclose(actual, value, rel_tol=1e-7, abs_tol=1e-8)
            checks.append({'file': item['file'], 'where': item['where'],
                           'column': key, 'expected': value, 'actual': actual, 'passed': passed})
    ranges = json.loads((out / 'classification_ranges.json').read_text())
    for group, values in expected['classification_ranges'].items():
        for key, value in values.items():
            actual = ranges[group][key]
            passed = (actual == value if isinstance(value, str) else
                      math.isclose(actual, value, rel_tol=1e-10, abs_tol=1e-10))
            checks.append({'group': group, 'metric': key, 'passed': passed})
    independent = json.loads((out / 'independent_validation.json').read_text())
    checks.append({'check': '28 independent checks',
                   'passed': independent['all_passed'] and independent['n_checks'] == 28})
    with (out / 'tables/kraken_reproduction_checks.csv').open() as stream:
        benchmark = list(csv.DictReader(stream))
    checks.append({'check': 'Kraken benchmark',
                   'passed': len(benchmark) == 7 and all(r['passed'] == 'TRUE' for r in benchmark)})
    if (out / 'tables/permutation_precision.csv').exists():
        with (out / 'tables/permutation_precision.csv').open() as stream:
            precision = list(csv.DictReader(stream))[0]
        checks.append({'check': 'optional precision run', 'passed':
                       int(precision['n_unique']) == 9999 and
                       math.isclose(float(precision['p_value']), 0.0586, abs_tol=1e-10)})
    result = {'all_passed': all(c['passed'] for c in checks), 'checks': checks}
    (out / 'reference_validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(f"Reference checks: {sum(c['passed'] for c in checks)}/{len(checks)} passed.")
    if not result['all_passed']:
        raise SystemExit('Reference mismatch; inspect reference_validation.json')


if __name__ == '__main__':
    main()
