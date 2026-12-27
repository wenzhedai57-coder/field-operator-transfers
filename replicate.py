"""Check the aggregate results with Python 3.9+ and its standard library."""
import csv
from math import exp, sqrt
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f:
        return [{k: v if k in ('country', 'contrast') else float(v)
                 for k, v in row.items()} for row in csv.DictReader(f)]


def interval(theta, se):
    return (theta, theta - 1.96 * se, theta + 1.96 * se)


def display(values):
    t, lo, hi = values
    return f'{t:.4f}  [{lo:.4f}, {hi:.4f}]'


def run():
    samples = read('sample_counts')
    assert {r['country'] for r in samples} == {'DK', 'EE', 'CZ'}
    assert all(r['events'] == r['same'] + r['different'] - r['both'] for r in samples)
    for k, n in [('fields', 19701), ('transactions', 10056), ('events', 20618)]:
        assert sum(r[k] for r in samples) == n
        print(k, n)
    print('\nTransfer slopes and 95% intervals from the shared inputs')
    rows = read('transfer_sums')
    national = [r for r in rows if r['country'] != 'ALL']
    pool = next(r for r in rows if r['country'] == 'ALL')
    assert sum(r['rows'] for r in national) == pool['rows'] == 97595
    assert sum(r['events'] for r in national) == pool['events'] == 20618
    for r in rows:
        num, den = r['numerator'], r['denominator']
        ss = max(r['ss_old'] + r['ss_new'] - r['ss_pair'], r['ss_pair'])
        current = interval(num / den, sqrt(ss) / abs(den))
        archived = interval(r['reported_theta'], r['reported_se'])
        assert [round(v, 2) for v in current] == [round(v, 2) for v in archived]
        print(r['country'], display(current), 'uncorrected',
              round(num / r['uncorrected_denominator'], 4),
              'original workflow', display(archived))
    weights = [1 / r['reported_se'] ** 2 for r in national]
    common = sum(w * r['reported_theta'] for w, r in zip(weights, national)) / sum(weights)
    q = sum(w * (r['reported_theta'] - common) ** 2 for w, r in zip(weights, national))
    print(f'Cochran Q = {q:.4f}, df = 2, p = {exp(-q / 2):.6f}')
    assert round(q, 2) == 13.73
    print('\nEarly histories, through T-3')
    for r in read('early_history'):
        est = interval(r['theta'], r['se_dyad'])
        assert abs(est[1] - r['lo_dyad']) < 1e-7 and abs(est[2] - r['hi_dyad']) < 1e-7
        print(r['country'], int(r['events']), display(est))
    print('\nMatched post-transfer seasons, paired contrast and dyadic 95% intervals')
    fit = {}
    for r in read('matched_seasons'):
        theta = r['numerator'] / r['denominator']
        se = sqrt(max(r['ss_operator'] - r['ss_dyad'], r['ss_event']))
        fit[r['country'], r['contrast']] = theta
        print(r['country'], r['contrast'], int(r['events']), display(interval(theta, se)))
    for c in ['DK', 'EE', 'CZ']:
        assert abs(fit[c, 'second'] - fit[c, 'first'] - fit[c, 'difference']) < 1e-10
    print('\nInspection gains per 100 visits, model C minus model B')
    inspections = read('inspection')
    for pct in (10, 20):
        cases = [r for r in inspections if r['coverage_pct'] == pct]
        assert sum(r['events'] for r in cases) == 61464
        for r in cases:
            assert r['A_visits'] == r['B_visits'] == r['C_visits']
            assert all(0 <= r[m + '_hits'] <= min(r['low'], r[m + '_visits']) for m in 'ABC')
            gain = 100 * (r['C_hits'] / r['C_visits'] - r['B_hits'] / r['B_visits'])
            print(r['country'], f'{pct}%', display([gain, r['gain_lower'], r['gain_upper']]))
    sim = read('simulation')
    assert len(sim) == 24
    print('\nMean simulated bias over 24 runs')
    for model in ['planned', 'corrected']:
        print(model, round(mean(r[model] - r['noise_free'] for r in sim), 6))


if __name__ == '__main__':
    run()
