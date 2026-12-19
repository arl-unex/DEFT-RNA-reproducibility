"""Confirmatory analysis: E2 (ordinal ensemble-quality preference) and E1 analysis, protocol V1.1 §§5.5, 6.1-6.3.

Pure functions + CLI. Input: an evaluated-runs table (JSONL/TSV) with one row per
(panel, target, method, seed_index). Output: paired_analysis.csv, ensemble_sign_tests.csv,
method_summary.csv, mfe_bootstrap.csv, run_anomalies.csv, figures_data_manifest.json.

Ordinal levels of one run (higher is better):
  FINITE(log10P)   : run_status VALID_OUTPUT, target evaluable, finite reliable log10P
  UNFAVOURABLE     : NO_OUTPUT / INVALID_OUTPUT / VALID_OUTPUT+TARGET_NOT_EVALUABLE (method-attributable)
  U                : JUDGE_OR_INFRA_ERROR / NOT_EXECUTED (not attributable; never a win)
Median of up to 3 seeds is an OBSERVED state (median of an odd count of ordinal values);
any U among the planned seeds makes the per-target representative U (conservative, documented);
a deterministic method has exactly one planned seed.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

TIE_TOL = 1e-6           # §6.1.2 numeric tie
SENS_TIE = 0.01          # §6.1 sensitivity indifference zone (exploratory)
TAU = 0.10               # §6.2 practical magnitude threshold (log10 units)
ALPHA = 0.05
MIN_FINITE_FOR_CI = 6    # §6.2
E1_LOSS_PP = 5.0         # §6.1.5
PRIORITY_EXTERNAL = ('desirna', 'fastdesign', 'samfeo', 'samplingdesign')
PRIORITY_INTERNAL = ('greed-rna', 'plume-rna')

RUN_STATUSES = {'VALID_OUTPUT', 'NO_OUTPUT', 'INVALID_OUTPUT', 'JUDGE_OR_INFRA_ERROR', 'NOT_EXECUTED'}
METHOD_FAIL = {'NO_OUTPUT', 'INVALID_OUTPUT'}
NOT_ATTRIBUTABLE = {'JUDGE_OR_INFRA_ERROR', 'NOT_EXECUTED'}


class InconsistentData(ValueError):
    """STOP condition: the input violates the data contract."""


@dataclass(frozen=True)
class Ordinal:
    level: int                 # 2 finite, 1 unfavourable, 0 = U (not comparable)
    log10p: float | None
    state: str                 # FINITE / NO_OUTPUT / INVALID_OUTPUT / TARGET_NOT_EVALUABLE / U_*

    def sort_key(self):
        return (self.level, self.log10p if self.log10p is not None else -math.inf)


def run_ordinal(row: dict) -> Ordinal:
    st = row.get('run_status')
    if st not in RUN_STATUSES:
        raise InconsistentData(f'unknown run_status {st!r}')
    if st in NOT_ATTRIBUTABLE:
        return Ordinal(0, None, 'U_' + st)
    if st in METHOD_FAIL:
        if row.get('log10_target_probability') not in (None, ''):
            raise InconsistentData(f'{st} with a log10P value')
        return Ordinal(1, None, st)
    evs = row.get('target_evaluability_status')
    lp = row.get('log10_target_probability')
    if evs == 'TARGET_NOT_EVALUABLE':
        if lp not in (None, ''):
            raise InconsistentData('TARGET_NOT_EVALUABLE with a finite log10P')
        return Ordinal(1, None, 'TARGET_NOT_EVALUABLE')
    if evs != 'EVALUABLE':
        raise InconsistentData(f'VALID_OUTPUT without evaluability status: {evs!r}')
    if lp in (None, ''):
        raise InconsistentData('VALID_OUTPUT/EVALUABLE without log10P')
    lp = float(lp)
    if not math.isfinite(lp) or lp > 1e-9:
        raise InconsistentData(f'non-finite or positive log10P {lp!r}')
    return Ordinal(2, min(lp, 0.0), 'FINITE')


def ordinal_median(runs: list[Ordinal], planned: int) -> Ordinal:
    """Median ordinal state over the planned seeds (§6.1.1). planned must be 1 or 3."""
    if planned not in (1, 3):
        raise InconsistentData(f'planned seeds must be 1 or 3, got {planned}')
    if len(runs) != planned:
        raise InconsistentData(f'{len(runs)} runs recorded for {planned} planned seeds')
    if any(r.level == 0 for r in runs):
        return Ordinal(0, None, 'U_MISSING_OR_INFRA')
    return sorted(runs, key=Ordinal.sort_key)[planned // 2]


def compare(c: Ordinal, x: Ordinal, tie_tol: float = TIE_TOL) -> str:
    if c.level == 0 or x.level == 0:
        return 'U'
    if c.level != x.level:
        return 'W' if c.level > x.level else 'L'
    if c.level == 1:
        return 'T'
    d = c.log10p - x.log10p
    if abs(d) <= tie_tol:
        return 'T'
    return 'W' if d > 0 else 'L'


def finite_delta(c: Ordinal, x: Ordinal):
    if c.state == 'FINITE' and x.state == 'FINITE':
        return c.log10p - x.log10p, None
    return None, f'C={c.state};X={x.state}'


def _binom_pmf_table(n: int):
    return [math.comb(n, k) / 2 ** n for k in range(n + 1)]


def sign_test_two_sided(w: int, l: int) -> float | None:
    """Exact two-sided binomial sign test, H0 p=0.5. None if N_eff=0."""
    n = w + l
    if n == 0:
        return None
    pmf = _binom_pmf_table(n)
    obs = pmf[w]
    p = sum(q for q in pmf if q <= obs * (1 + 1e-12))
    return min(1.0, p)


def clopper_pearson(k: int, n: int, alpha: float = 0.05):
    if n == 0:
        return None, None

    def cdf(kk, p):
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(kk + 1))

    def solve(f, lo=0.0, hi=1.0):
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid):
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    lower = 0.0 if k == 0 else solve(lambda p: 1 - cdf(k - 1, p) < alpha / 2)
    upper = 1.0 if k == n else solve(lambda p: cdf(k, p) > alpha / 2)
    return lower, upper


def holm(pvals: dict) -> dict:
    """Holm step-down adjusted p-values; None p (N_eff=0) treated as 1.0 and kept in the family."""
    items = sorted(pvals.items(), key=lambda kv: (1.0 if kv[1] is None else kv[1], kv[0]))
    m = len(items)
    adj, running = {}, 0.0
    for i, (k, p) in enumerate(items):
        p = 1.0 if p is None else p
        running = max(running, min(1.0, (m - i) * p))
        adj[k] = running
    return adj


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return None
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def stratified_bootstrap_median(deltas_by_stratum: dict, n_boot: int, seed: int):
    rng = random.Random(seed)
    meds = []
    for _ in range(n_boot):
        sample = []
        for vals in deltas_by_stratum.values():
            if vals:
                sample.extend(rng.choice(vals) for _ in vals)
        meds.append(median(sample))
    meds.sort()
    return meds[int(0.025 * n_boot)], meds[min(n_boot - 1, int(0.975 * n_boot))]


def _load(path: Path) -> list[dict]:
    if path.suffix == '.jsonl':
        return [json.loads(l) for l in path.read_text().splitlines() if l.strip()]
    with path.open(newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t' if path.suffix == '.tsv' else ','))


def validate_rows(rows: list[dict], reference: str) -> dict:
    """STOP checks. Returns structure {(panel,target): {method: {'planned':n,'runs':{seed:row}}}}."""
    req = ('panel', 'target_id', 'method_id', 'seed_index', 'planned_seeds', 'run_status', 'length_stratum')
    data = defaultdict(lambda: defaultdict(lambda: {'planned': None, 'runs': {}}))
    meta = {}
    for i, r in enumerate(rows):
        for k in req:
            if r.get(k) in (None, ''):
                raise InconsistentData(f'row {i}: missing {k}')
        key = (r['panel'], r['target_id'])
        m = data[key][r['method_id']]
        planned = int(r['planned_seeds'])
        if m['planned'] not in (None, planned):
            raise InconsistentData(f'row {i}: planned_seeds changes within {key}/{r["method_id"]}')
        m['planned'] = planned
        s = int(r['seed_index'])
        if not 1 <= s <= planned:
            raise InconsistentData(f'row {i}: seed_index {s} outside 1..{planned}')
        if s in m['runs']:
            raise InconsistentData(f'row {i}: duplicate final row for seed {s} (retries must be resolved upstream)')
        m['runs'][s] = r
        st = meta.setdefault(key, r['length_stratum'])
        if st != r['length_stratum']:
            raise InconsistentData(f'row {i}: length_stratum inconsistent for {key}')
    methods = {mm for v in data.values() for mm in v}
    if reference not in methods:
        raise InconsistentData(f'reference method {reference} absent')
    for key, v in data.items():
        if set(v) != methods:
            raise InconsistentData(f'{key}: methods missing {sorted(methods - set(v))} (record NOT_EXECUTED instead)')
    return data, meta, sorted(methods)


def analyse(rows: list[dict], *, reference: str = 'colcg-rna', panel: str = 'P-EXT',
            n_boot: int = 10000, boot_seed: int = 20261126, expected_targets: int | None = None) -> dict:
    data, strata, methods = validate_rows([r for r in rows if r['panel'] == panel], reference)
    if expected_targets is not None and len(data) != expected_targets:
        raise InconsistentData(f'{len(data)} targets in {panel}, expected {expected_targets}')
    # The no-polish arm is an ablation of DEFT-RNA, not one of the 18 rivals.
    # It must NEVER enter the Holm-18 comparison family.
    rivals = [m for m in methods if m not in (reference, 'colcg-rna-nopolish', 'colcg-rna-diversify-nopolish')]
    rep, e1 = {}, {}
    for key, v in data.items():
        for m, d in v.items():
            ords = [run_ordinal(d['runs'][s]) for s in sorted(d['runs'])]
            rep[key, m] = ordinal_median(ords, d['planned'])
            planned = d['planned']
            succ = sum(1 for s in d['runs'].values()
                       if s['run_status'] == 'VALID_OUTPUT' and str(s.get('mfe_exact_structure')).lower() == 'true')
            succ_e = sum(1 for s in d['runs'].values()
                         if s['run_status'] == 'VALID_OUTPUT' and str(s.get('mfe_compatible_by_energy')).lower() == 'true')
            valid = sum(1 for s in d['runs'].values() if s['run_status'] == 'VALID_OUTPUT')
            e1[key, m] = {'planned': planned, 'mfe_exact': succ / planned, 'mfe_energy': succ_e / planned,
                          'valid': valid / planned,
                          'not_attributable': sum(1 for s in d['runs'].values() if s['run_status'] in NOT_ATTRIBUTABLE)}
    paired, tests = [], {}
    for x in rivals:
        cnt, cnt_s = Counter(), Counter()
        deltas = defaultdict(list)
        null_reasons = Counter()
        for key in sorted(data):
            c, xx = rep[key, reference], rep[key, x]
            o = compare(c, xx)
            cnt[o] += 1
            cnt_s[compare(c, xx, SENS_TIE)] += 1
            dlt, why = finite_delta(c, xx)
            if dlt is not None:
                deltas[strata[key]].append(dlt)
            else:
                null_reasons[why] += 1
            paired.append({'panel': panel, 'target_id': key[1], 'method_reference': reference, 'method_comparator': x,
                           'C_ordinal_median_state': c.state, 'X_ordinal_median_state': xx.state,
                           'C_ordinal_median_log10p': c.log10p, 'X_ordinal_median_log10p': xx.log10p,
                           'comparison_outcome_W_T_L_U': o, 'both_valid': dlt is not None,
                           'finite_delta_log10p': dlt, 'practical_delta_threshold_pass': None if dlt is None else dlt >= TAU,
                           'numeric_tie_tolerance': TIE_TOL,
                           'C_mfe_success_fraction': e1[key, reference]['mfe_exact'],
                           'X_mfe_success_fraction': e1[key, x]['mfe_exact'],
                           'C_valid_fraction': e1[key, reference]['valid'], 'X_valid_fraction': e1[key, x]['valid'],
                           'length_stratum': strata[key]})
        w, t, l, u = (cnt[k] for k in 'WTLU')
        if w + t + l + u != len(data):
            raise InconsistentData('W+T+L+U != n_targets')
        alld = [d for v in deltas.values() for d in v]
        n_fin = len(alld)
        med = median(alld)
        ci = stratified_bootstrap_median(deltas, n_boot, boot_seed) if n_fin >= MIN_FINITE_FOR_CI else (None, None)
        lo, hi = clopper_pearson(w, w + l)
        # E1 difference (pp) with stratified bootstrap over targets (no seed pseudo-replication)
        diffs = defaultdict(list)
        for key in data:
            diffs[strata[key]].append(100 * (e1[key, reference]['mfe_exact'] - e1[key, x]['mfe_exact']))
        e1_diff = sum(sum(v) for v in diffs.values()) / len(data)
        e1_ci = _boot_mean(diffs, n_boot, boot_seed + 1)
        tests[x] = {'method_comparator': x, 'n_targets': len(data), 'W': w, 'T': t, 'L': l, 'U': u, 'N_eff': w + l,
                    'theta': (w / (w + l)) if w + l else None, 'theta_ci95_low': lo, 'theta_ci95_high': hi,
                    'p_sign_two_sided': sign_test_two_sided(w, l),
                    'p_sign_U_as_loss': sign_test_two_sided(w, l + u),
                    'W_sens001': cnt_s['W'], 'T_sens001': cnt_s['T'], 'L_sens001': cnt_s['L'], 'U_sens001': cnt_s['U'],
                    'n_both_finite': n_fin, 'median_delta_log10p': med,
                    'median_delta_ci95_low': ci[0], 'median_delta_ci95_high': ci[1],
                    'median_delta_ci_status': 'OK' if n_fin >= MIN_FINITE_FOR_CI else f'NOT_REPORTED_n_both_finite<{MIN_FINITE_FOR_CI}',
                    'delta_null_reasons': dict(null_reasons),
                    'e1_diff_pp': e1_diff, 'e1_diff_ci95_low': e1_ci[0], 'e1_diff_ci95_high': e1_ci[1]}
    adj = holm({x: tests[x]['p_sign_two_sided'] for x in rivals})
    for x in rivals:
        r = tests[x]
        r['p_holm'] = adj[x]
        r['holm_family_size'] = len(rivals)
        sig = r['p_holm'] < ALPHA and r['W'] > r['L']
        mag = r['median_delta_log10p'] is not None and r['median_delta_log10p'] >= TAU
        if r['N_eff'] == 0:
            concl = 'NO_EVIDENCIA_N_EFF_0'
        elif sig and mag:
            concl = 'VENTAJA_CON_MAGNITUD_APRECIABLE'
        elif sig and r['n_both_finite'] == 0:
            concl = 'PREFERENCIA_ORDINAL_SIN_MAGNITUD_ESTIMABLE'
        elif sig:
            concl = 'NO_MAGNITUD_RELEVANTE'
        elif r['p_holm'] < ALPHA and r['L'] > r['W']:
            concl = 'RIVAL_PREFERIDO_ORDINALMENTE'
        else:
            concl = 'SIN_DIFERENCIA_SIGNIFICATIVA'
        r['conclusion'] = concl
        r['e1_loss_gt_5pp'] = r['e1_diff_pp'] < -E1_LOSS_PP
    present_ext = [m for m in PRIORITY_EXTERNAL if m in tests]
    success = [m for m in present_ext if tests[m]['conclusion'] == 'VENTAJA_CON_MAGNITUD_APRECIABLE']
    study = {'priority_external_present': present_ext,
             'priority_external_missing': [m for m in PRIORITY_EXTERNAL if m not in tests],
             'rivals_with_joint_success': success,
             'joint_success_any_priority_external': bool(success),
             'e1_loss_gt_5pp_for_successes': {m: tests[m]['e1_loss_gt_5pp'] for m in success},
             'holm_family_size': len(rivals),
             'holm_family_is_18': len(rivals) == 18,
             'ablation_excluded_from_holm': 'colcg-rna-diversify-nopolish' in methods}
    return {'paired': paired, 'tests': tests, 'study': study, 'n_targets': len(data), 'methods': methods,
            'e1': {f'{k[0][1]}|{k[1]}': v for k, v in e1.items()}}


def _boot_mean(by_stratum, n_boot, seed):
    rng = random.Random(seed)
    vals = []
    total = sum(len(v) for v in by_stratum.values())
    for _ in range(n_boot):
        s = 0.0
        for v in by_stratum.values():
            s += sum(rng.choice(v) for _ in v)
        vals.append(s / total)
    vals.sort()
    return vals[int(0.025 * n_boot)], vals[min(n_boot - 1, int(0.975 * n_boot))]


PAIRED_FIELDS = ['panel', 'target_id', 'method_reference', 'method_comparator', 'C_ordinal_median_state',
                 'X_ordinal_median_state', 'C_ordinal_median_log10p', 'X_ordinal_median_log10p',
                 'comparison_outcome_W_T_L_U', 'both_valid', 'finite_delta_log10p', 'practical_delta_threshold_pass',
                 'numeric_tie_tolerance', 'C_mfe_success_fraction', 'X_mfe_success_fraction', 'C_valid_fraction',
                 'X_valid_fraction', 'length_stratum']


def write_outputs(res: dict, out: Path, source: Path, synthetic: bool) -> dict:
    out.mkdir(parents=True, exist_ok=True)

    def w(name, fields, rows):
        with (out / name).open('w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore')
            wr.writeheader()
            for r in rows:
                wr.writerow({k: ('' if r.get(k) is None else r.get(k)) for k in fields})
    w('paired_analysis.csv', PAIRED_FIELDS, res['paired'])
    tfields = ['method_comparator', 'n_targets', 'W', 'T', 'L', 'U', 'N_eff', 'theta', 'theta_ci95_low',
               'theta_ci95_high', 'p_sign_two_sided', 'p_holm', 'holm_family_size', 'p_sign_U_as_loss', 'W_sens001',
               'T_sens001', 'L_sens001', 'U_sens001', 'n_both_finite', 'median_delta_log10p', 'median_delta_ci95_low',
               'median_delta_ci95_high', 'median_delta_ci_status', 'conclusion']
    w('ensemble_sign_tests.csv', tfields, res['tests'].values())
    w('mfe_bootstrap.csv', ['method_comparator', 'e1_diff_pp', 'e1_diff_ci95_low', 'e1_diff_ci95_high', 'e1_loss_gt_5pp'],
      res['tests'].values())
    files = {}
    for f in sorted(out.glob('*.csv')):
        files[f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
    manifest = {'schema': 'FIGURES_DATA_MANIFEST_V1', 'synthetic_input': synthetic,
                'WARNING': 'SYNTHETIC DATA - NOT STUDY RESULTS' if synthetic else None,
                'source': str(source), 'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
                'script': str(Path(__file__).resolve()),
                'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                'files': files, 'study': res['study']}
    (out / 'figures_data_manifest.json').write_text(json.dumps(manifest, indent=1, sort_keys=True) + '\n')
    return manifest


def main(argv=None):
    ap = argparse.ArgumentParser(description='E2/E1 analysis (protocol V1.1 §6).')
    ap.add_argument('evaluated_runs', help='.jsonl/.tsv/.csv evaluated runs table')
    ap.add_argument('--out', required=True)
    ap.add_argument('--reference', default='colcg-rna')
    ap.add_argument('--panel', default='P-EXT')
    ap.add_argument('--expected-targets', type=int)
    ap.add_argument('--n-boot', type=int, default=10000)
    ap.add_argument('--boot-seed', type=int, default=20261126)
    ap.add_argument('--synthetic', action='store_true', help='label outputs as synthetic (mandatory for fake data)')
    ap.add_argument('--confirmatory', action='store_true',
                    help='require exactly 96 P-EXT targets and 18 non-ablation rivals')
    a = ap.parse_args(argv)
    src = Path(a.evaluated_runs)
    try:
        res = analyse(_load(src), reference=a.reference, panel=a.panel, n_boot=a.n_boot, boot_seed=a.boot_seed,
                      expected_targets=96 if a.confirmatory else a.expected_targets)
        if a.confirmatory and (a.panel != 'P-EXT' or not res['study']['holm_family_is_18']):
            raise InconsistentData('CONFIRMATORY_REQUIRES_P_EXT_96_AND_EXACTLY_18_RIVALS')
    except InconsistentData as exc:
        print(f'STOP_INCONSISTENT_DATA: {exc}', file=sys.stderr)
        return 4
    man = write_outputs(res, Path(a.out), src, a.synthetic)
    print(json.dumps(man['study'], indent=1, sort_keys=True))
    return 0


if __name__ == '__main__':
    sys.exit(main())
