"""Tests of experiments/E152_planted_panels.py (E152's part C) on planted values; no shared-directory writes (the
source and lock checks at the end read the shared directory where it is mounted, and skip otherwise)."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E152_odor_sampling as E152
from experiments import E152_planted_panels as C
from kcq import population_fit as PF

TH = dict(recovers_median=0.8, recovers_min=0.5, recovers_share=0.95, decided_median=0.8, decided_min=0.5,
          identity_tol=1e-12)
ODORS = ('paa', 'PEA', 'guai') + tuple(f'o{i}' for i in range(12))      # validation2's anchors first
FLIES = tuple(f'f{i}' for i in range(9))
NAMES = ['family'] + [f's{k}' for k in range(9)]


def _given_deal(odors, flies, anchors, sets_odors, sets_flies):
    return E152.Deal(index=0, sets=[E152.DealSet(flies=tuple(f), odors=tuple(o for o in odors if o in set(s) | set(
        anchors))) for f, s in zip(sets_flies, sets_odors)], anchors=tuple(anchors))


# ---------------------------------------------------------------------------
# the identity with kcq.population_fit's partial_reference (the saved parts suffice)

def _population(rng, odors, profile, scale, n_units=80, name=''):
    V = pd.DataFrame(rng.gamma(1.5, 1.0, (n_units, len(odors))) * profile[None, :] * scale, columns=list(odors))
    return PF.Population.from_criterion(V, 1.6, name=name)


def _masked(pop, odors_given):
    keep = [o in set(odors_given) for o in pop.values.columns]
    V = pop.values.loc[:, :].copy()
    R = pop.responds.loc[:, :].copy()
    V.loc[:, [not k for k in keep]] = np.nan
    R.loc[:, [not k for k in keep]] = np.nan
    return PF.Population(V, R, name=pop.name)


@pytest.fixture(scope='module')
def synthetic():
    rng = np.random.default_rng(3)
    odors = [f'x{i}' for i in range(9)]
    profile = rng.uniform(0.5, 2.0, len(odors))
    flies = [_population(rng, odors, profile * rng.uniform(0.8, 1.25, len(odors)), rng.uniform(0.5, 2.0),
                         name=f'f{i}') for i in range(6)]
    models = [(f'm{k}', w, _population(rng, odors, profile * rng.uniform(0.6, 1.6, len(odors)), rng.uniform(0.5, 2),
                                       name=f'm{k}/{w}')) for k in range(3) for w in C.T_WIRINGS]
    full = PF.fly_reference(flies, odors, parts=list(C.STRENGTH_PARTS))
    mv = [PF.reference_views(m, full) for _, _, m in models]
    parts = C.Parts(reading='synthetic', flies=tuple(f.name for f in flies), odors=tuple(odors),
                    fly={q: full.parts[q].reindex(columns=odors).to_numpy(float) for q in C.STRENGTH_PARTS},
                    model={q: np.array([v[q].reindex(odors).to_numpy(float) for v in mv]) for q in C.STRENGTH_PARTS},
                    rows=[(n, w) for n, w, _ in models], source='synthetic')
    deal = _given_deal(odors, parts.flies, ('x0', 'x4', 'x7'),
                       [('x1', 'x2', 'x3'), ('x3', 'x5', 'x6', 'x8'), ('x1', 'x2', 'x6', 'x8')],
                       [('f0', 'f3'), ('f1', 'f4'), ('f2', 'f5')])
    return dict(flies=flies, models=models, full=full, parts=parts, deal=deal, odors=odors)


@pytest.mark.parametrize('rule', C.RULES)
def test_parts_path_is_partial_reference(synthetic, rule):
    s = synthetic
    parts, deal = s['parts'], s['deal']
    G = C.deal_given(parts, deal)
    given = {f: [o for j, o in enumerate(parts.odors) if G[i, j]] for i, f in enumerate(parts.flies)}
    masked = [_masked(f, given[f.name]) for f in s['flies']]
    kw = dict(anchor=list(deal.anchors)) if rule == 'anchor' else {}
    ref = PF.partial_reference(masked, rule=rule, odors=s['odors'], parts=list(C.STRENGTH_PARTS), **kw)
    want = np.array([PF.score_views(PF.reference_views(m, ref), ref).views['strength'] for _, _, m in s['models']])
    got = C.read_rows(parts, G, rule, deal.anchors)
    assert np.all(np.isfinite(want))
    assert np.max(np.abs(got.errors - want)) <= 1e-12
    for q in C.STRENGTH_PARTS:
        assert got.units[q] == pytest.approx(ref.one_fly[q], rel=1e-12, abs=0)
        assert np.max(np.abs(got.mean[q] - ref.mean[q].reindex(s['odors']).to_numpy())) <= 1e-12


def test_complete_reading_is_score_views(synthetic):
    s = synthetic
    want = np.array([PF.score_views(PF.reference_views(m, s['full']), s['full']).views['strength']
                     for _, _, m in s['models']])
    G = np.ones((len(s['parts'].flies), len(s['parts'].odors)), dtype=bool)
    got = C.read_rows(s['parts'], G, None, ())
    assert np.max(np.abs(got.errors - want)) <= 1e-12
    v = C.complete_values(s['parts'], ['m0', 'm1', 'm2'])
    assert v['m1'] == pytest.approx(np.mean(want[4:8]), abs=1e-12)


def test_every_odor_an_anchor_is_the_complete_reading(synthetic):
    p = synthetic['parts']
    G = np.ones((len(p.flies), len(p.odors)), dtype=bool)
    a = C.read_rows(p, G, 'anchor', p.odors).errors
    b = C.read_rows(p, G, None, ()).errors
    assert np.max(np.abs(a - b)) <= 1e-12


def test_values_and_missing_wirings():
    rows = [('a', w) for w in C.T_WIRINGS] + [('b', w) for w in C.T_WIRINGS[:3]] + [('c', w) for w in C.T_WIRINGS]
    e = np.arange(len(rows), dtype=float)
    e[-1] = np.nan
    v = C.setting_values(e, rows, ['a', 'b', 'c', 'd'])
    assert v['a'] == pytest.approx(1.5) and np.isnan(v['b']) and np.isnan(v['c']) and np.isnan(v['d'])
    m = C.values_matrix(np.vstack([e, 2 * e]), rows, ['a', 'b', 'c', 'd'])
    assert np.allclose(m[0], v.to_numpy(), equal_nan=True) and m[1, 0] == pytest.approx(3.0)


# ---------------------------------------------------------------------------
# planted deals: a common order recovers under both rules; weak anchors read at a fly-dependent scale break the
# anchor rule and not the scale per fly

def _planted(seed, weak_anchors=False, eps=0.01, noise=0.05):
    rng = np.random.default_rng(seed)
    n = len(ODORS)
    p = rng.uniform(0.8, 2.0, n)
    d = np.where(np.arange(n) < 3, 0.0, 1.0)
    d[3 + rng.choice(n - 3, 3, replace=False)] = -1.0
    if weak_anchors:
        p[:3] = 0.1
    fly = {}
    for q in C.STRENGTH_PARTS:
        X = p[None, :] * (1 + noise * rng.standard_normal((len(FLIES), n)))
        if weak_anchors:              # each fly reads the anchors at its own scale, below the rest of its panel
            X[:, :3] *= rng.uniform(0.3, 0.6, len(FLIES))[:, None]
        X *= rng.uniform(0.5, 2.0, len(FLIES))[:, None]
        fly[q] = X / X.mean(axis=1, keepdims=True)
    rows = [(nm, w) for nm in NAMES for w in C.T_WIRINGS]
    model = {}
    for q in C.STRENGTH_PARTS:     # setting k departs from the flies' common pattern by (k + 1) eps along d
        M = np.array([p * np.exp(eps * (k + 1) * d + 0.002 * rng.standard_normal(n)) for k in range(len(NAMES))
                      for _ in C.T_WIRINGS])
        model[q] = M / M.mean(axis=1, keepdims=True)
    return C.Parts(reading='validation2/k', flies=FLIES, odors=ODORS, fly=fly, model=model, rows=rows,
                   source='planted')


@pytest.fixture
def planted_reading(monkeypatch):
    monkeypatch.setattr(E152, 'reading_flies', lambda r: FLIES)
    monkeypatch.setattr(E152, 'reading_odors', lambda r: ODORS)
    return {a: E152.deals('validation2/k', n=60, anchors=a) for a in C.ANCHOR_MODES}


def _rhos(parts, deals, rule):
    comp = C.complete_values(parts, NAMES)
    return [C.deal_rows(parts, d, rule, comp, {C.NINE: NAMES[1:]})[0]['rho'] for d in deals]


def test_planted_common_order_recovers(planted_reading):
    parts = _planted(0)
    comp = C.complete_values(parts, NAMES)
    assert np.all(np.diff(comp[NAMES[1:]].to_numpy()) > 0)          # the planted order, as scored
    out = {rule: C.recovers(_rhos(parts, planted_reading['panel'], rule), TH)['recovers'] for rule in C.RULES}
    assert out == {'anchor': True, 'fly_scale': True} and C.outcome_i(out) == 'both'


def test_planted_weak_anchors_separate_the_rules(planted_reading):
    parts = _planted(0, weak_anchors=True)
    comp = C.complete_values(parts, NAMES)
    assert np.all(np.diff(comp[NAMES[1:]].to_numpy()) > 0)
    rec = {rule: C.recovers(_rhos(parts, planted_reading['panel'], rule), TH) for rule in C.RULES}
    assert rec['anchor']['median_rho'] < 0 and not rec['anchor']['recovers']
    assert rec['fly_scale']['recovers'] and rec['fly_scale']['share_ge_min'] >= 0.95
    assert C.outcome_i({k: v['recovers'] for k, v in rec.items()}) == 'one: fly_scale'


def test_recovers_and_outcome():
    assert C.recovers([0.9] * 95 + [0.4] * 5, TH)['recovers']
    assert not C.recovers([0.9] * 94 + [0.4] * 6, TH)['recovers']
    assert not C.recovers([0.9] * 95 + [np.nan] * 5 + [0.4], TH)['recovers']        # undefined counts as below
    assert not C.recovers([0.79] * 100, TH)['recovers']
    assert C.outcome_i({'anchor': True, 'fly_scale': False}) == 'one: anchor'
    assert C.outcome_i({'anchor': False, 'fly_scale': False}) == 'neither'
    assert C.outcome_i({'anchor': None, 'fly_scale': True}) == 'no class'
    assert C.key_of('validation2/k', 'panel', 'anchor', C.NINE) == 'validation2_k__panel__anchor__inhadd1000'
    assert C.key_of('apl16/on', 'seeded', 'fly_scale', C.ALL, 7) == 'apl16_on__seeded__fly_scale__all__d007'


def test_calyx_on_halves(planted_reading):
    parts = _planted(1)
    from experiments import E143_megamat_fly_sampling as E143m
    splits = E143m.stage_splits(len(FLIES))[:12]
    comp = C.complete_values(parts, NAMES)
    for rule in C.RULES:
        r = C.deal_rows(parts, planted_reading['panel'][0], rule, comp, {C.NINE: NAMES[1:], C.ALL: NAMES}, splits)
        assert {x['set'] for x in r} == {C.NINE, C.ALL}
        assert all(x['n_splits'] == 12 and x['decided'] and x['decided_median'] > 0.9 for x in r)
        assert all(x['decided_refit'] and x['median_refit'] > 0.9 for x in r)            # the refit, beside
        if rule == 'anchor':                                 # under the anchor rule the two halves' readings coincide
            assert all(x['decided_median'] == x['median_refit'] and x['decided_least'] == x['least_refit'] for x in r)
    # all the flies as one "half": the deal's own reading, in either mode
    d = planted_reading['panel'][0]
    G = C.deal_given(parts, d)
    for rule in C.RULES:
        full = C.read_rows(parts, G, rule, d.anchors)
        for mode in C.HALF_MODES:
            E = C.half_errors(parts, G, rule, d.anchors, full, [tuple(range(len(FLIES)))], mode)
            assert np.max(np.abs(E[0] - full.errors)) <= 1e-12
    with pytest.raises(ValueError):
        C.half_errors(parts, G, 'anchor', d.anchors, full, [(0, 1)], 'own')


@pytest.mark.parametrize('rule', C.RULES)
def test_half_path_is_subset_reference(synthetic, rule):
    """A half of a deal's flies is the deal's reference subset to its flies (E151's all-20 path): the deal's fly scales
    and units kept, the model read against the half's mean by `reference_views`."""
    s = synthetic
    parts, deal = s['parts'], s['deal']
    G = C.deal_given(parts, deal)
    given = {f: [o for j, o in enumerate(parts.odors) if G[i, j]] for i, f in enumerate(parts.flies)}
    masked = [_masked(f, given[f.name]) for f in s['flies']]
    kw = dict(anchor=list(deal.anchors)) if rule == 'anchor' else {}
    ref = PF.partial_reference(masked, rule=rule, odors=s['odors'], parts=list(C.STRENGTH_PARTS), **kw)
    full = C.read_rows(parts, G, rule, deal.anchors)
    halves = [(0, 1, 3), (2, 4, 5), (0, 3), (1, 2, 4, 5)]       # (0, 3) holds one set: three odors given to no fly
    got = C.half_errors(parts, G, rule, deal.anchors, full, halves, 'subset')
    for k, h in enumerate(halves):
        sub = PF.subset_reference(ref, [parts.flies[i] for i in h], keep_units=True)
        want = np.array([PF.score_views(PF.reference_views(m, sub), sub).views['strength'] for _, _, m in s['models']])
        assert np.all(np.isfinite(want))
        assert np.max(np.abs(got[k] - want)) <= 1e-12
    if rule == 'fly_scale':                # the refit beside differs from the subset path on a half
        ref_fit = C.half_errors(parts, G, rule, deal.anchors, full, halves, 'refit')
        assert np.max(np.abs(ref_fit - got)) > 1e-6


def test_deals_are_deterministic(planted_reading):
    again = E152.deals('validation2/k', n=60, anchors='panel')
    assert again == planted_reading['panel']
    assert planted_reading['seeded'] != planted_reading['panel']
    a, sa = C.deals_record(('validation2/k',))
    b, sb = C.deals_record(('validation2/k',))
    assert sa == sb and a == b and len(a['validation2/k/panel']) == E152.N_DEALS
    lock = dict(draws=dict(deals=dict(sha256=sa, n=E152.N_DEALS, readings=['validation2/k'])))
    assert C.check_deals(lock).keys() == a.keys()
    with pytest.raises(ValueError, match='sha256'):
        C.check_deals(dict(draws=dict(deals=dict(sha256='x', n=E152.N_DEALS, readings=['validation2/k']))))


# ---------------------------------------------------------------------------
# the score on planted values

def test_score_part_c_planted(tmp_path, monkeypatch, planted_reading):
    from experiments import E143_megamat_fly_sampling as E143m
    monkeypatch.setitem(E152.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(C.DIRS, 'e150_views', tmp_path / 'none' / 'views')
    monkeypatch.setitem(C.DIRS, 'e148_views', tmp_path / 'none' / 'views')
    parts = _planted(0, weak_anchors=True)
    monkeypatch.setattr(C, 'strength_parts', lambda r, source=None, names=None: parts)
    monkeypatch.setattr(C, 'check_deals', lambda lock: {f'validation2/k/{a}': v for a, v in planted_reading.items()})
    monkeypatch.setattr(C, 'identities', lambda r, *a, **k: [dict(reading=r, identity='planted', n=1, max_abs_diff=0.0,
                                                                  tol=1e-12, passed=True)])
    monkeypatch.setattr(C, '_complete_class', lambda r: True)
    monkeypatch.setattr(E152, 'fly_splits', lambda r: E143m.stage_splits(len(FLIES))[:6])
    lock = dict(thresholds=TH, settings=dict(heldout=NAMES, heldout_sets={C.NINE: NAMES[1:]}),
                draws=dict(deals=dict(readings=['validation2/k'])), outcomes=dict(i='(i)'), sha256='planted')
    with pytest.raises(PermissionError, match='step 0'):
        C.score_part_c(lock, log=lambda *a: None)
    (tmp_path / 'r').mkdir(parents=True, exist_ok=True)
    (tmp_path / 'r' / 'step0.json').write_text('{}')
    out = C.score_part_c(lock, log=lambda *a: None)
    assert out['outcomes'] == ['i'] and out['outcome_i'] == 'one: fly_scale' and out['i_holds']
    S = pd.read_csv(tmp_path / 'r' / 'part_c_summary.csv')
    D = pd.read_csv(tmp_path / 'r' / 'part_c_deals.csv')
    assert len(S) == 2 * 2 * 2 and len(D) == 2 * 2 * 60 * 2
    assert {'decided_refit', 'median_refit', 'least_refit'} <= set(D.columns) and 'share_reads_calyx_refit' in S
    for df in (S, D, pd.read_csv(tmp_path / 'r' / 'part_c_complete.csv'),
               pd.read_csv(tmp_path / 'r' / 'part_c_identities.csv')):
        assert df['key'].is_unique and all(k.isascii() and ' ' not in k and '/' not in k for k in df['key'])
    cl = S[S['classed']]
    assert set(cl['key']) == {'validation2_k__panel__anchor__inhadd1000', 'validation2_k__panel__fly_scale__inhadd1000'}
    assert set(cl['cls']) == {'recovers', 'does not recover'} and set(S[~S['classed']]['cls']) == {'description'}
    j = json.loads((tmp_path / 'r' / 'part_c_classes.json').read_text())
    assert j['outcome_i'] == 'one: fly_scale' and j['classed']['rules'] == {'anchor': False, 'fly_scale': True}
    prov = json.loads((tmp_path / 'r' / 'provenance_part_c.json').read_text())
    assert prov['lock_sha256'] == 'planted' and 'queue_commit' in prov
    fam = D[(D['set'] == C.NINE) & (D['rule'] == 'fly_scale')]['family_diff']
    assert np.isfinite(fam).all()


# ---------------------------------------------------------------------------
# the real sources and the lock (shared directory, read only)

def _shared():
    from kcq import harness as H
    try:
        return H.shared_dir()
    except FileNotFoundError:
        return None


@pytest.mark.skipif(_shared() is None, reason='no shared directory')
def test_sources_agree_where_both_exist():
    checked = 0
    for r in E152.DEAL_READINGS:
        if C._panel_kind(r) == 'heldout' and not (_shared() / 'results' / E152.EXPERIMENT / 'views' /
                                                  f'parts_{E152.safe(r)}.parquet').exists():
            continue
        a, b = C.strength_parts(r, 'own'), C.strength_parts(r, 'table_of')
        assert a.rows == b.rows and a.flies == b.flies and a.odors == b.odors
        for q in C.STRENGTH_PARTS:
            assert np.array_equal(np.isnan(a.model[q]), np.isnan(b.model[q]))
            assert np.nanmax(np.abs(a.fly[q] - b.fly[q])) <= 1e-12
            assert np.nanmax(np.abs(a.model[q] - b.model[q])) <= 1e-12
        checked += 1
    assert checked >= 1


@pytest.mark.skipif(_shared() is None, reason='no shared directory')
def test_deals_match_the_lock():
    lock = json.loads(E152.LOCK_COPY.read_text())
    deals = C.check_deals(lock)
    assert sorted(deals) == sorted(f'{r}/{a}' for r in E152.DEAL_READINGS for a in C.ANCHOR_MODES)
