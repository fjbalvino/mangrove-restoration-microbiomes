#!/usr/bin/env python3
"""Describe Kaiju classification as percentages of all input read pairs.

Unclassified pairs contribute to the denominator only, never to diversity rows.
Means are unweighted across the 51 samples, not pooled-read percentages.
"""
import csv
import json
from pathlib import Path
import statistics
import sys


def summarize(rows, count_key):
    values = [(row['sample_id'], 100 * row[count_key] / row['input_pairs']) for row in rows]
    low = min(values, key=lambda x: x[1])
    high = max(values, key=lambda x: x[1])
    return {'min_percent': low[1], 'min_sample': low[0],
            'max_percent': high[1], 'max_sample': high[0],
            'mean_sample_percent': statistics.mean(v for _, v in values)}


def main():
    source, output = map(Path, sys.argv[1:3])
    with source.open() as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    assert len(rows) == len({r['sample_id'] for r in rows}) == 51
    keys = ['input_pairs', 'retained_species_pairs', 'U_no_clasificados',
            'C_sin_resolucion_a_especie_no_viral',
            'virus_agregados_sin_resolucion_en_el_reporte']
    for row in rows:
        for key in keys:
            row[key] = int(row[key])
            assert row[key] >= 0
        assert row['input_pairs'] > 0
        assert row['input_pairs'] == sum(row[k] for k in keys[1:])
        row['classified_pairs'] = row['input_pairs'] - row['U_no_clasificados']
    result = {'n_samples': len(rows),
              'denominator': 'all quality-filtered read pairs submitted to Kaiju',
              'mean_definition': 'unweighted mean of sample percentages',
              'classified_any_rank': summarize(rows, 'classified_pairs'),
              'retained_bacterial_archaeal_species': summarize(rows, 'retained_species_pairs')}
    with output.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
