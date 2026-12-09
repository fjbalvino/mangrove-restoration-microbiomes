#!/usr/bin/env python3
"""Independent full-CLR Gram-matrix validation of partial-RDA permutation tests."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

matrix, root = map(Path, sys.argv[1:3])
counts = pd.read_csv(matrix, sep='\t', index_col=0)
tests = pd.read_csv(root / '18_unique_fraction_tests.csv')
checks = []


def check(name, actual, expected, atol=1e-8):
    actual, expected = np.asarray(actual), np.asarray(expected)
    checks.append({'check': name, 'passed': bool(np.allclose(actual, expected, atol=atol, rtol=1e-8)),
                   'max_abs_difference': float(np.max(np.abs(actual - expected)))})


def design(m, terms):
    arrays = [np.ones((len(m), 1))]
    for t in terms:
        arrays.append(m[[t]].to_numpy(float) if t == 'ECI_PC1' else
                      pd.get_dummies(m[t], drop_first=True, dtype=float).to_numpy())
    return np.column_stack(arrays)


def projector(a):
    return a @ np.linalg.pinv(a)


for depth in [5, 20, 40]:
    m = pd.read_csv(root / f'18_metadata_{depth}.csv')
    assert len(m) == m.profile_id.nunique() == 17
    y = np.log1p(counts.loc[:, m.sample_id].to_numpy(float).T)
    y -= y.mean(1, keepdims=True)
    y -= y.mean(0, keepdims=True)
    gram = y @ y.T
    terms = ['restoration4', 'ECI_PC1', 'locality']
    full = design(m, terms)
    hfull = projector(full)
    efull = np.eye(17) - hfull
    rank_full = np.linalg.matrix_rank(full)
    assert rank_full == 8
    total = np.trace(gram)
    full_adj = 1 - np.sum(efull * gram) / total * 16 / 9
    for term in terms:
        row = tests[(tests.depth_cm == depth) & (tests.component == term)].iloc[0]
        reduced = design(m, [t for t in terms if t != term])
        hr = projector(reduced)
        er = np.eye(17) - hr
        effect = hfull - hr
        df = rank_full - np.linalg.matrix_rank(reduced)
        observed = (np.sum(effect * gram) / df) / (np.sum(efull * gram) / 9)
        red_adj = 1 - np.sum(er * gram) / total * 16 / (17 - np.linalg.matrix_rank(reduced))
        check(f'{depth} {term} F, adjusted R2, df',
              [observed, full_adj - red_adj, df], [row.pseudo_F, row.unique_adjusted_R2, row.df_num])
        block = row.permutation_block
        perms = pd.read_csv(root / f'18_permutations_{depth}_within_{block}.csv').to_numpy(int) - 1
        assert perms.shape == (9999, 17) and len(np.unique(perms, axis=0)) == 9999
        assert np.all(np.sort(perms, axis=1) == np.arange(17))
        assert not np.any(np.all(perms == np.arange(17), axis=1))
        assert np.all(m[block].to_numpy()[perms] == m[block].to_numpy())
        gres = er @ gram @ er
        permuted = gres[perms[:, :, None], perms[:, None, :]]
        numerator = np.einsum('ij,kij->k', effect, permuted) / df
        denominator = np.einsum('ij,kij->k', efull, permuted) / 9
        null = numerator / denominator
        rnull = pd.read_csv(root / f'18_null_{depth}_{term}.csv').F.to_numpy()
        check(f'{depth} {term} all 9999 null F statistics', null, rnull)
        pvalue = (1 + np.sum(null >= observed - np.sqrt(np.finfo(float).eps))) / 10000
        check(f'{depth} {term} permutation P', pvalue, row.p_value, 1e-12)
check('BH across nine tests', false_discovery_control(tests.p_value.to_numpy()), tests.q_BH_9)
report = {'all_passed': all(c['passed'] for c in checks), 'n_checks': len(checks),
          'null_statistics_compared': 89991, 'checks': checks}
(root / '18_independent_validation.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
if not report['all_passed']:
    raise SystemExit('Independent validation failed')
