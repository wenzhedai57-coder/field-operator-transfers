"""Optional. Build public tables from the separate study archive.

Run python build_tables.py path/to/code_and_data.zip output_directory.
Requires NumPy and pandas. Reads selected archive members without extracting them.
"""
import sys
import json
import math
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

COUNTRIES = ('DK', 'EE', 'CZ')


def main_sums(df):
    cols = ['field_change', 'gap_first', 'gap_second']
    z = df[cols] - df.groupby('group')[cols].transform('mean')
    y, a, b = z.to_numpy().T
    numerator = np.dot(a + b, y)
    denominator = 2 * np.dot(a, b)
    theta = numerator / denominator
    score = (a + b) * y - theta * (2 * a * b)

    def cluster(*keys):
        s = pd.Series(score).groupby([df[k].values for k in keys]).sum().to_numpy()
        return np.dot(s, s)

    return dict(events=df.change.nunique(), rows=len(df),
                numerator=numerator, denominator=denominator,
                uncorrected_denominator=np.dot(a, a) + np.dot(b, b),
                ss_old=cluster('old_operator'), ss_new=cluster('new_operator'),
                ss_pair=cluster('old_operator', 'new_operator'))


def season_sums(dd):
    cols = ['gap_first', 'gap_second', 'field_change']
    groups = dd.groupby(['year_of_change', 'split'])[cols]
    a, b, y = (dd[cols] - groups.transform('mean')).to_numpy().T
    den = 2 * np.dot(a, b)
    num = np.dot(a + b, y)
    u = ((a + b) * y - 2 * (num / den) * a * b) / den
    keys = ['field', 'year_of_change', 'old_operator', 'new_operator']
    return num, den, dd.assign(influence=u).groupby(keys).influence.sum()


def variance_terms(scores):
    old = scores.index.get_level_values('old_operator').to_numpy()
    new = scores.index.get_level_values('new_operator').to_numpy()
    values = scores.to_numpy()
    op = pd.Series(np.r_[values, values]).groupby(np.r_[old, new]).sum().to_numpy()
    pair = pd.Series(values).groupby([np.minimum(old, new), np.maximum(old, new)]).sum().to_numpy()
    return dict(ss_operator=op @ op, ss_dyad=pair @ pair, ss_event=values @ values)


def export(source, dest):
    dest.mkdir(exist_ok=True, parents=True)
    with ZipFile(source) as z:
        def read(name):
            return json.loads(z.read('code_and_data/results/' + name + '.json'))

        def table(name):
            with z.open('code_and_data/recompute/' + name + '.csv.gz') as f:
                return pd.read_csv(f, compression='gzip')

        pairs = table('pairs')
        events = table('events')
        results = read('results')
        replay = read('second_round/s9_replay')
        history = read('second_round/s1_history')
        matched = read('matched_seasons')
        for name in ['event_study', 'simulation', 'binned', 'robustness']:
            with z.open('code_and_data/results/' + name + '.csv') as f:
                summary = pd.read_csv(f, float_precision='round_trip')
            if 'cc' in summary:
                summary = summary.loc[summary.cc.isin(COUNTRIES)]
            summary.to_csv(dest / (name + '.csv'), index=False, lineterminator='\n')

    def save(name, rows):
        pd.DataFrame(rows).to_csv(dest / (name + '.csv'), index=False, lineterminator='\n')

    main, samples, seasons, inspections, past = [], [], [], [], []
    for c in (*COUNTRIES, 'ALL'):
        agg = main_sums(pairs if c == 'ALL' else pairs[pairs.country == c])
        ref = results[c]['main']
        assert ref['n_transfers'] == agg['events'] and ref['n_rows'] == agg['rows']
        assert round(ref['theta'], 2) == round(agg['numerator'] / agg['denominator'], 2)
        main.append(dict(country=c, **agg, reported_theta=ref['theta'], reported_se=ref['se']))
        if c == 'ALL':
            continue
        hist = history[c]['D']
        past.append(dict(country=c, **{k: hist[k] for k in
                         ('events', 'rows', 'transactions', 'theta', 'se_dyad', 'lo_dyad', 'hi_dyad')}))
        df = events[(events.country == c) & (events.kind == 'changed')].copy()
        unit = ['field', 'year_of_change']
        grouped = df.groupby(unit)
        counts = dict(fields=df.field.nunique(), events=grouped.ngroups,
                      transactions=df.transaction.nunique(),
                      same=df[df.same_crop == 1].groupby(unit).ngroups,
                      different=df[df.same_crop == 0].groupby(unit).ngroups,
                      both=int((grouped.same_crop.nunique() > 1).sum()))
        assert all(matched[c][k] == v for k, v in counts.items())
        samples.append(dict(country=c, **counts))
        keep = df.groupby(unit + ['season_before', 'split']).season_after.transform('nunique') == 2
        sub = df[keep]
        n0, d0, u0 = season_sums(sub[sub.season_after == 0])
        n1, d1, u1 = season_sums(sub[sub.season_after == 1])
        assert u0.index.equals(u1.index) and len(u0) == matched[c]['matched_events']
        for label, num, den, u in [('first', n0, d0, u0), ('second', n1, d1, u1),
                                  ('difference', n1 / d1 - n0 / d0, 1., u1 - u0)]:
            terms = variance_terms(u)
            se = math.sqrt(max(terms['ss_operator'] - terms['ss_dyad'], terms['ss_event']))
            assert np.allclose([num / den, num / den - 1.96 * se, num / den + 1.96 * se],
                               matched[c][label], rtol=0, atol=1e-8)
            seasons.append(dict(country=c, contrast=label, events=len(u),
                                rows_per_season=len(sub) // 2, numerator=num, denominator=den, **terms))
        r = replay[c]['all']
        for budget in (10, 20):
            row = dict(country=c, coverage_pct=budget, events=r['events'], low=r['low'])
            for model in 'ABC':
                stats = r[model + str(budget)]
                hits = stats['found'] * r['low']
                assert abs(hits - round(hits)) < 1e-6
                row[model + '_visits'] = stats['visits']
                row[model + '_hits'] = round(hits)
            gain = r['C-B_' + str(budget)]
            row['gain_lower'], row['gain_upper'] = gain['per100_ci']
            assert abs(100 * (row['C_hits'] / row['C_visits'] - row['B_hits'] / row['B_visits'])
                       - gain['per100']) < 1e-7
            inspections.append(row)
    for name, rows in [('transfer_sums', main), ('sample_counts', samples),
                       ('matched_seasons', seasons), ('inspection', inspections),
                       ('early_history', past)]:
        save(name, rows)


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('Run python build_tables.py code_and_data.zip output_directory')
    export(Path(sys.argv[1]), Path(sys.argv[2]))
