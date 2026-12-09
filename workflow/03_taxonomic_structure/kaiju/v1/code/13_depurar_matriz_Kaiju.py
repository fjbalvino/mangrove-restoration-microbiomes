#!/usr/bin/env python3
"""Build a species-count matrix from audited native Kaiju reports, excluding U.

Standard library only. The input bundle must contain 51 complete, unfiltered
kaiju2table species reports, canonical metadata and the historical NCBI lineage
and node subsets. No classification, clustering or statistical model is run.
"""
import argparse
import csv
import gzip
import hashlib
import json
import platform
import re
import shutil
from collections import Counter
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def read_rows(path, delimiter='\t'):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = reader.fieldnames
        require(fields is not None and len(fields) == len(set(fields)),
                f'Invalid or repeated column labels: {path.name}')
        rows = list(reader)
        require(all(None not in r and all(v is not None for v in r.values())
                    for r in rows), f'Ragged table: {path.name}')
        return fields, rows


def write_table(path, fields, rows, delimiter='\t'):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delimiter,
                                lineterminator='\n', extrasaction='raise')
        writer.writeheader()
        writer.writerows(rows)


def integer(value, context):
    require(re.fullmatch(r'[0-9]+', value or '') is not None,
            f'Not a nonnegative integer: {context}: {value!r}')
    return int(value)


def indexed(rows, key, context):
    out = {}
    for row in rows:
        require(row[key] not in out, f'Duplicate {key}: {context}: {row[key]}')
        out[row[key]] = row
    return out


def run(inputs, out):
    require(not out.exists(), f'Refusing to overwrite {out}')
    inputs = inputs.resolve()
    require(inputs.is_dir(), 'Missing input bundle')
    _, metadata = read_rows(inputs / '08_metadata_51.csv', ',')
    meta = indexed(metadata, 'sample_id', 'metadata')
    samples = list(meta)
    expected = [f'{prefix}{profile}_{depth}'
                for prefix, profiles in [('CC', range(1, 7)), ('CZ', range(1, 7)),
                                         ('TX', [1, 3, 4, 5, 6])]
                for profile in profiles for depth in [1, 2, 3]]
    require(samples == expected, 'Sample identity/order differs from the 51-sample cohort')
    profiles = {}
    for sample, row in meta.items():
        require(row['sample_id_for_matrix'] == sample, f'Metadata ID mismatch: {sample}')
        profile = sample.rsplit('_', 1)[0]
        profiles.setdefault(profile, []).append(row)
    require(len(profiles) == 17, 'Expected 17 profiles')
    for profile, rows in profiles.items():
        require({float(r['depth_cm']) for r in rows} == {5., 20., 40.},
                f'Incomplete profile: {profile}')
        require(len({(r['locality'], r['restoration4']) for r in rows}) == 1,
                f'Inconsistent profile labels: {profile}')

    lineage_fields, lineage_rows = read_rows(inputs / '09_Kaiju_NCBI_linajes.tsv')
    lineages = indexed(lineage_rows, 'taxon_id', 'lineages')
    _, node_rows = read_rows(inputs / '09_nodes_subset.tsv')
    nodes = indexed(node_rows, 'tax_id', 'nodes')
    _, summary_rows = read_rows(inputs / '08_resumen_muestra_rango.tsv')
    summary = indexed([r for r in summary_rows if r['rank'] == 'species'],
                      'sample_id', 'summary')
    require(set(summary) == set(samples), 'Summary sample set mismatch')

    count_fields, prior_rows = read_rows(inputs / '08_kaiju_species_counts_pairs.tsv')
    require(count_fields == ['taxon_id', 'taxon_name'] + samples,
            'Prior matrix has unexpected columns')
    prior = indexed(prior_rows, 'taxon_id', 'prior matrix')
    files = list((inputs / 'tablas_originales').glob('*.species.tsv.gz'))
    require(len(files) == 51, 'Expected exactly 51 native species reports')
    sample_files = {}
    for path in files:
        match = re.search(r'((?:CC|CZ|TX)[0-9]+_[123])\.species\.tsv\.gz$', path.name)
        require(match is not None, f'Unknown report filename: {path.name}')
        sample = match.group(1)
        require(sample not in sample_files, f'Repeated report: {sample}')
        sample_files[sample] = path
    require(set(sample_files) == set(samples), 'Report sample set mismatch')

    counts = {}
    taxon_names = {}
    audit = []
    exclusions = []
    for j, sample in enumerate(samples):
        _, rows = read_rows(sample_files[sample])
        seen_ids = set()
        special = {}
        retained = 0
        n_positive = 0
        for row in rows:
            require(Path(row['file']).name == sample + '.kaiju',
                    f'Report belongs to a different sample: {sample_files[sample].name}')
            count = integer(row['reads'], f'{sample}/reads')
            tid, name = row['taxon_id'], row['taxon_name']
            if name == 'unclassified':
                require(tid in ['NA', '0'], f'Unexpected U taxid: {sample}/{tid}')
                category = 'U_no_clasificados'
            elif name == 'cannot be assigned to a (non-viral) species':
                require(tid == 'NA', f'Unexpected unresolved species ID: {sample}')
                category = 'C_sin_resolucion_a_especie_no_viral'
            elif tid == '10239':
                require(name == 'Viruses', f'Unexpected viral summary label: {sample}')
                category = 'virus_agregados_sin_resolucion_en_el_reporte'
            else:
                require(integer(tid, f'{sample}/taxid') > 0,
                        f'Invalid species taxid: {sample}/{tid}')
                require(tid not in seen_ids, f'Duplicate species taxid: {sample}/{tid}')
                seen_ids.add(tid)
                require(tid in nodes and tid in lineages, f'Taxid lacks historical taxonomy: {tid}')
                tax = lineages[tid]
                require(nodes[tid]['rank'] == tax['rank'] == 'species',
                        f'Non-species taxid in species matrix: {tid}')
                require(tax['species_taxid'] == tid, f'Inconsistent species ancestry: {tid}')
                require('10239' not in tax['lineage_taxids'].split(';'),
                        'Unexpected resolved viral taxid; review the input contract')
                require(name == tax['taxon_name'], f'Historical name mismatch: {tid}')
                if tid in taxon_names:
                    require(taxon_names[tid] == name, f'Inconsistent names: {tid}')
                taxon_names[tid] = name
                counts.setdefault(tid, [0] * len(samples))[j] = count
                retained += count
                n_positive += count > 0
                continue
            require(category not in special, f'Repeated summary category: {sample}/{category}')
            special[category] = count
            exclusions.append(dict(sample_id=sample, category=category,
                                   source_taxon_id=tid, source_name=name,
                                   excluded_pairs=count))
        require(len(special) == 3, f'Incomplete exclusion categories: {sample}')
        input_pairs = integer(meta[sample]['seq_filtered_read_pairs'], sample)
        require(input_pairs == integer(summary[sample]['input_pairs'], sample),
                f'Metadata/summary pair mismatch: {sample}')
        require(retained + sum(special.values()) == input_pairs,
                f'Pair balance failure: {sample}')
        require(retained == int(summary[sample]['assigned_at_rank_pairs']),
                f'Prior species total mismatch: {sample}')
        for category, key in [('U_no_clasificados', 'unclassified'),
                              ('C_sin_resolucion_a_especie_no_viral', 'unassigned_at_rank'),
                              ('virus_agregados_sin_resolucion_en_el_reporte', 'viruses')]:
            require(special[category] == int(summary[sample][key]),
                    f'Prior excluded count mismatch: {sample}/{category}')
        require(input_pairs - special['U_no_clasificados'] == int(summary[sample]['classified_pairs']),
                f'Classified total mismatch: {sample}')
        require(n_positive == int(summary[sample]['n_taxids_positive']),
                f'Species detection count mismatch: {sample}')
        audit.append(dict(sample_id=sample, input_pairs=input_pairs,
                          retained_species_pairs=retained, **special,
                          positive_species_taxids=n_positive,
                          retained_pct_input=100 * retained / input_pairs,
                          pair_balance_pass=True))

    allzero = [tid for tid, values in counts.items() if not any(values)]
    for tid in allzero:
        del counts[tid]
    tids = sorted(counts, key=int)
    require(set(tids) == set(prior), 'Retained taxid set differs from audited matrix')
    for tid in tids:
        require(taxon_names[tid] == prior[tid]['taxon_name'], f'Prior name mismatch: {tid}')
        require(counts[tid] == [integer(prior[tid][s], f'{tid}/{s}') for s in samples],
                f'Prior count mismatch: {tid}')
    require(all(sum(counts[tid][j] for tid in tids) > 0 for j in range(51)),
            'Empty retained sample')

    source_files = sorted(p for p in inputs.rglob('*') if p.is_file())
    input_hashes = {str(p.relative_to(inputs)): sha(p) for p in source_files}
    out.mkdir(parents=True)
    matrix = out / '13_Kaiju_especies_conteos_pares.tsv'
    write_table(matrix, ['taxon_id'] + samples,
                ({'taxon_id': tid, **dict(zip(samples, counts[tid]))} for tid in tids))
    fields = lineage_fields + ['total_pairs', 'prevalence_samples', 'name_is_exclusion_criterion']
    write_table(out / '13_taxonomia_especies.tsv', fields,
                ({**lineages[tid], 'total_pairs': sum(counts[tid]),
                  'prevalence_samples': sum(c > 0 for c in counts[tid]),
                  'name_is_exclusion_criterion': False} for tid in tids))
    write_table(out / '13_balance_por_muestra.tsv', list(audit[0]), audit)
    write_table(out / '13_exclusiones_por_muestra.tsv', list(exclusions[0]), exclusions)
    shutil.copyfile(inputs / '08_metadata_51.csv', out / '13_metadata_51.csv')
    _, reread = read_rows(matrix)
    require(len(reread) == len(tids), 'Written matrix changed row count')
    for tid, row in zip(tids, reread):
        require(row['taxon_id'] == tid and [int(row[s]) for s in samples] == counts[tid],
                f'Written matrix changed values: {tid}')

    domains = Counter(lineages[t]['domain_name'] for t in tids)
    info = {
        'schema': 1, 'status': 'COMPLETED',
        'created_cdmx': datetime.now(ZoneInfo('America/Mexico_City')).isoformat(),
        'script': Path(__file__).name, 'script_sha256': sha(Path(__file__)),
        'python_version': platform.python_version(),
        'n_samples': len(samples), 'n_profiles': len(profiles), 'n_species_taxids': len(tids),
        'matrix_rows': 'NCBI taxids verified at species rank',
        'matrix_columns': 'sample_id in canonical metadata order',
        'values': 'integer classified read-pair counts',
        'domain_taxid_counts': dict(domains), 'sample_ids': samples,
        'retained_pairs': sum(sum(v) for v in counts.values()),
        'input_pairs': sum(r['input_pairs'] for r in audit),
        'excluded_pairs_by_category': {k: sum(r[k] for r in audit) for k in special},
        'allzero_taxids_removed': allzero,
        'abundance_filter': None, 'prevalence_filter': None, 'taxon_name_filter': None,
        'invented_clusters': False, 'pseudocount': None, 'normalization': None,
        'prior_matrix_counts_identical': True,
        'u_present_as_taxon': False, 'resolved_viral_species_included': False,
        'viral_scope': 'Original reports collapse viruses; aggregate excluded, not resolved into species.',
        'detection_scope': 'Taxonomically resolved nonviral species with read-pair support; not confirmed biological richness.',
        'input_sha256': input_hashes,
        'matrix_sha256': sha(matrix), 'inferential_analysis_run': False,
        'classification_rerun': False,
    }
    (out / '13_resumen_depuration.json').write_text(json.dumps(info, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps({k: info[k] for k in ['status', 'n_samples', 'n_species_taxids',
                                         'retained_pairs', 'excluded_pairs_by_category',
                                         'domain_taxid_counts', 'matrix_sha256']}, ensure_ascii=False, indent=2))
    return info


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.inputs, args.out)
