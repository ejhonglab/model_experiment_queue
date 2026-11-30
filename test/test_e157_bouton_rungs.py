"""Tests of experiments/E157_bouton_rungs.py (E157 steps 3, 4 and 5) on planted values: planted flies, planted runs and
planted views (no simulation, no saved run, no shared data, no statistic of the recordings)."""
import json

import numpy as np
import pandas as pd
import pytest

from data_prep import stage_population_data as D
from experiments import E155_no_step_by_term as E
from experiments import E155_own_change as O
from experiments import E156_own_steps as O6
from experiments import E157_bouton_rungs as B
from experiments import E157_bouton_step_like_for_like as M
from kcq import population_fit as PF
from kcq import stage_readings as R

ODORS = tuple(D.MEGAMAT_ODORS[:6])
GL = ['D', 'DA2', 'DC1', 'DC2', 'DL5', 'VA2']          # the planted shared glomeruli (the dendrite flies hold all)
MODEL_GL = sorted(GL + ['DA1'])                        # the model's, one outside the shared
COUNTS = {'D': 2, 'DA1': 1, 'DA2': 3, 'DC1': 1, 'DC2': 2, 'DL5': 4, 'VA2': 1}
SI = 4                                                  # P3's seed index
WIRING = np.repeat(MODEL_GL, [COUNTS[g] for g in MODEL_GL]).astype(object)   # the planted wiring's boutons, in order


def planted_flies(stage, units, named, seed, n_flies=4, criterion=2.0):
    rng = np.random.default_rng(seed)
    tables, trials = {}, {}
    cols = pd.MultiIndex.from_tuples([(o, r) for o in ODORS for r in range(3)], names=['odor', 'repeat'])
    for i in range(n_flies):
        base = rng.gamma(1.0, 2.5, size=(len(units), len(ODORS)))
        reps = base[:, :, None] + 0.5 * rng.standard_normal((len(units), len(ODORS), 3))
        tables[f'f{i}'] = pd.DataFrame(reps.mean(axis=2), index=list(units), columns=list(ODORS))
        trials[f'f{i}'] = pd.DataFrame(reps.reshape(len(units), -1), index=list(units), columns=cols)
    return D.Population(stage=stage, panel='megamat', cohort='wild_type', odors=ODORS, flies=tuple(tables),
                        tables=tables, criterion=criterion, units='baseline-noise SD', trials=trials,
                        named_units=named)


def planted_ref(flies):
    """The planted bouton flies as E155's reference (per part their parts, mean and one-fly unit)."""
    vs = [PF.population_views(PF.Population.from_criterion(t, flies.criterion), list(ODORS), parts=list(E.PARTS))
          for t in flies.tables.values()]
    parts = {q: pd.DataFrame([v[q] for v in vs], index=list(flies.tables)) for q in E.PARTS}
    return E.Ref(parts=parts, mean={q: pd.Series(PF._nanmean_rows(df.to_numpy(dtype=float)), index=df.columns)
                                    for q, df in parts.items()},
                 units={q: PF._one_fly_unit(df.to_numpy(dtype=float)) for q, df in parts.items()},
                 flies=list(flies.tables), odors=ODORS)


def planted_run(counts=COUNTS, seed=5, tag='P3'):
    """A planted saved run: PN rates per glomerulus, its boutons each glomerulus's together in the PN table's order,
    the boutons' own values APL-cut (so they differ from the PN's)."""
    rng = np.random.default_rng(seed)
    bg = np.repeat(MODEL_GL, [counts[g] for g in MODEL_GL])
    pw = pd.DataFrame(rng.uniform(1, 40, (len(MODEL_GL), len(ODORS))), index=MODEL_GL, columns=list(ODORS))
    pp = pd.DataFrame(rng.uniform(0, 2, (len(MODEL_GL), len(ODORS))), index=MODEL_GL, columns=list(ODORS))
    idx = pd.MultiIndex.from_tuples([(g, 100 + i, 0) for i, g in enumerate(bg)],
                                    names=['glomerulus', 'pn_id', 'bouton_id'])
    bw = pd.DataFrame(pw.loc[list(bg)].to_numpy() * 0.6, index=idx, columns=list(ODORS))
    bp = pd.DataFrame(pp.loc[list(bg)].to_numpy(), index=idx, columns=list(ODORS))
    sc = pd.DataFrame(np.zeros((3, len(ODORS))), columns=list(ODORS))
    on = dict(pn_win=pw, pn_pre=pp, bouton_win=bw, bouton_pre=bp, spike_counts=sc, responses=sc)
    return R.SavedRun(source='test', tag=tag, model='C2', wiring=tag, input_panel='megamat',
                      conditions={'on': on, 'off': dict(on)}, meta=dict(bouton_glomerulus=bg))


@pytest.fixture
def env(monkeypatch):
    """Planted bouton and dendrite flies, the bouton flies as M's reference, the planted counts as the hemibrain's."""
    from experiments import E90_model_stages as E90
    monkeypatch.setattr(E90, 'shared_glomeruli', lambda: list(GL))
    fb = planted_flies('pn_bouton', [str(i) for i in range(40)], False, seed=1)
    fd = planted_flies('pn_dendrite', GL, True, seed=2)
    ref = planted_ref(fb)
    monkeypatch.setattr(M, 'step_odors', lambda: ODORS)
    monkeypatch.setattr(M, '_bouton_flies', lambda: fb)
    monkeypatch.setattr(M, '_dendrite_criterion', lambda: 2.0)
    monkeypatch.setattr(M, 'reference', lambda: ref)
    monkeypatch.setattr(M, 'bouton_counts', lambda source='hemibrain': pd.Series(COUNTS))
    monkeypatch.setattr(M, 'bouton_glomeruli', lambda source='hemibrain': WIRING)
    monkeypatch.setattr(M, '_C', {})
    monkeypatch.setattr(B, '_C', {})
    monkeypatch.setattr(B, 'dendrite_flies', lambda: fd)
    return dict(fb=fb, fd=fd, ref=ref)


def planted_table(seed=3, glomeruli=GL):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(rng.gamma(1.0, 2.5, (len(glomeruli), len(ODORS))), index=list(glomeruli), columns=list(ODORS))


# ---------------------------------------------------------------------------
# the Requires' planted tests

def test_a_settings_pn_changes_at_rung_4_return_e156s_no_apl_boutons(env):
    run = planted_run()
    T, c, bg = B.setting_table(run), B.run_counts(run), B.bouton_order(run)
    assert B.layout_ok(run, T) and list(c.index) == MODEL_GL
    # the units before the reading: E156's no-APL boutons exactly, in the run's own bouton order (the lock's layout)
    X, g = M.units_of(T, bg)
    Y = O6.pn_rates_on_boutons(run, list(ODORS))
    assert np.array_equal(X.to_numpy(), Y.to_numpy()) and list(g) == list(run.meta['bouton_glomerulus'])
    # and read: rung 4 is the bouton reading of E156's no-APL run (kcq.stage_readings' read_stage), entry for entry
    wv = B.setting_wiring_views(run, 'P3')
    fl = {'on': env['fb'], 'off': None}
    pops, _, _, _ = R.read_stage(O6.no_apl_run(run), 'pn_bouton', 'megamat', list(ODORS),
                                 R.DEFAULT_READINGS['pn_bouton'], fl, SI)
    assert B.views_diff(wv['r4'], M._views_on_reference(pops['on'])) == 0.0
    # rung 1 is the dendrite reading of the run as E148 reads it (read_stage at the PN dendrites)
    pd_, _, _, _ = R.read_stage(run, 'pn_dendrite', 'megamat', list(ODORS), R.DEFAULT_READINGS['pn_dendrite'],
                                {'on': env['fd'], 'off': None}, SI)
    assert B.views_diff(wv['r1'], M._views_on_reference(pd_['on'])) == 0.0
    # with APL's cut the run's own boutons are not the no-APL ones
    pb, _, _, _ = R.read_stage(run, 'pn_bouton', 'megamat', list(ODORS), R.DEFAULT_READINGS['pn_bouton'], fl, SI)
    assert B.views_diff(wv['r4'], M._views_on_reference(pb['on'])) > 0
    # a run whose boutons are not in the table's order fails the layout guard, and is still read in its own order
    bad = planted_run()
    bad.meta['bouton_glomerulus'] = bad.meta['bouton_glomerulus'][::-1]
    assert not B.layout_ok(bad, B.setting_table(bad))
    pb2, _, _, _ = R.read_stage(O6.no_apl_run(bad), 'pn_bouton', 'megamat', list(ODORS),
                                R.DEFAULT_READINGS['pn_bouton'], fl, SI)
    assert B.views_diff(B.setting_wiring_views(bad, 'P3')['r4'], M._views_on_reference(pb2['on'])) == 0.0


def test_every_count_at_one_makes_rungs_2_and_4_rungs_1_and_3(env):
    ones = pd.Series(1, index=GL)
    rv = M.rungs(planted_table(), ones, seed_indices=(SI, 5))
    assert B.views_diff(rv[2], rv[1]) == 0.0 and B.views_diff(rv[4], rv[3]) == 0.0
    rv = M.rungs(planted_table(), pd.Series(COUNTS), seed_indices=(SI,))
    assert B.views_diff(rv[2], rv[1]) > 0 and B.views_diff(rv[4], rv[3]) > 0
    # a setting's own table, under both readings of its rung 2
    wv = B.setting_wiring_views(planted_run(counts={g: 1 for g in MODEL_GL}), 'P3')
    for m in B.CHOICES['setting_rung2']:
        assert B.views_diff(wv['r2'][m], wv['r1']) == 0.0
    assert B.views_diff(wv['r4'], wv['r3']) == 0.0
    wv = B.setting_wiring_views(planted_run(), 'P3')
    assert all(B.views_diff(wv['r2'][m], wv['r1']) > 0 for m in B.CHOICES['setting_rung2'])
    # the two readings of rung 2 differ (one noise draw per glomerulus, or one per counted unit)
    assert B.views_diff(wv['r2']['counted'], wv['r2']['repeated']) > 0
    # step 5's counting's part is zero with every count at one, under both layouts
    sets = {'mean_table': [planted_table()]}
    fx = B.fixed_rungs(sets['mean_table'])
    cp = B.counting_parts(fx, B.counted_rungs(sets['mean_table'], ones))
    for lay in B.LAYOUTS:
        assert np.allclose(cp[lay][list(B.TERMS)].to_numpy(dtype=float), 0.0, atol=1e-12)


def test_the_repeated_rung_2_with_every_count_at_one_is_rung_1(env):
    """The ruled reading of a setting's rung 2 ('repeated', notes/E157_rulings.md): rung 1's population with its units
    repeated by the run's boutons; with every count at one it is rung 1 exactly, and with the run's counts it is rung
    1's values repeated (the same curve and noise draws)."""
    assert B.READINGS['setting_rung2'] == 'repeated'
    run = planted_run(counts={g: 1 for g in MODEL_GL})
    T, bg = B.setting_table(run), B.bouton_order(run)
    p1 = B.model_dendrite_population(T, SI)
    p2 = B.model_dendrite_population(T, SI, bg, 'repeated')
    assert np.array_equal(p1.values.to_numpy(), p2.values.to_numpy())
    assert np.array_equal(p1.responds.to_numpy(), p2.responds.to_numpy())
    wv = B.setting_wiring_views(run, 'P3', rung2=('repeated',))
    assert B.views_diff(wv['r2']['repeated'], wv['r1']) == 0.0
    run = planted_run()
    T, bg = B.setting_table(run), B.bouton_order(run)
    p1 = B.model_dendrite_population(T, SI)
    p2 = B.model_dendrite_population(T, SI, bg, 'repeated')
    want = np.repeat(p1.values.to_numpy(), [COUNTS[g] for g in p1.values.index], axis=0)
    assert np.array_equal(p2.values.to_numpy(), want)


def test_this_modules_reading_is_the_stubs(env):
    t, c = planted_table(), pd.Series(COUNTS)
    assert B.views_diff(B.variant_views(t, c, 'full'), M.bouton_reading_views(t, c)) == 0.0
    assert B.views_diff(B.variant_views(t, c, 'without_noise'), M.bouton_reading_views(t, c, noise=False)) == 0.0
    # the two criteria are both 2.0 noise SDs
    assert B.views_diff(B.variant_views(t, c, 'subset_only'), B.variant_views(t, c, 'criterion_alone')) == 0.0
    assert B.views_diff(B.variant_views(t, c, 'curve_alone'), B.variant_views(t, c, 'full')) > 0
    # the one-layout counting's part is the stub's rise_parts' counting's part
    rv = M.rungs(t, c)
    p = M.rise_parts(M.rung_terms(rv), B.TERMS)
    fx = B.fixed_rungs([t])
    cp = B.counting_parts(fx, B.counted_rungs([t], c))
    for term in B.TERMS:
        assert cp['one_layout'][term] == pytest.approx(p[term]['counting'], abs=1e-12)


# ---------------------------------------------------------------------------
# the class rules

def test_setting_rise_and_alone_classes():
    assert B.setting_rise_class(0.8, 0.2, 0.05) == "the counting's"
    assert B.setting_rise_class(0.02, 0.2, 0.05) == "the reading's"
    assert B.setting_rise_class(0.1, 0.2, 0.05) == 'both'
    assert B.setting_rise_class(0.1, 0.05, 0.05) == B.WITHIN_SPREAD            # at the spread: within it
    assert B.setting_rise_class(0.1, -0.3, 0.05) == B.WITHIN_SPREAD            # a fall keeps no class
    assert B.setting_rise_class(np.nan, 0.2, 0.05) == 'no class'
    # the reading's alone / the model's as well against the mean table's rise
    for wh in B.CHOICES['alone_withheld']:
        assert B.alone_class(0.20, 0.15, 0.06, wh) == B.READING_ALONE          # exceeds by 0.05 <= 0.06
        assert B.alone_class(0.20, 0.10, 0.06, wh) == B.MODELS_AS_WELL         # by 0.10 > 0.06
        assert B.alone_class(-0.1, 0.10, 0.06, wh).startswith('no class')      # a fall keeps no class under both
    assert B.alone_class(0.04, 0.10, 0.06, 'fall') == B.READING_ALONE          # within the spread: classed ...
    assert B.alone_class(0.04, 0.10, 0.06, 'spread') == B.WITHIN_SPREAD        # ... or withheld
    with pytest.raises(ValueError):
        B.alone_class(0.2, 0.1, 0.05, 'x')


def _views(ref, rng, shift=0.0, scale=0.05):
    return {q: ref.mean[q] + shift + rng.normal(0, scale, len(ref.mean[q])) for q in E.PARTS}


def test_step3_rows_on_planted_views(env):
    rng = np.random.default_rng(11)
    ref = env['ref']
    ws = list(B.T_WIRINGS)

    def wv(shift4):
        r1 = _views(ref, rng, 0.0, 0.01)
        return dict(r1=r1, r2={m: _views(ref, rng, 0.02 if m == 'counted' else 0.03, 0.02)
                              for m in B.CHOICES['setting_rung2']},
                    r3=_views(ref, rng, 0.25, 0.1), r4=_views(ref, rng, shift4, 0.2))
    views = {B.FAMILY: {w: wv(0.4) for w in ws}, B.A1: {w: wv(0.4) for w in ws}}
    spreads = {st: pd.DataFrame([B.terms_of(_views(ref, rng, 0.3, 0.01)) for _ in ws], index=ws) for st in views}
    mt = M.rung_terms({1: _views(ref, rng), 2: _views(ref, rng), 3: _views(ref, rng, 0.2), 4: _views(ref, rng, 0.35)})
    rd = dict(setting_rung2='counted', alone_withheld='fall')
    t3, w3 = B.step3_rows(views, spreads, mt, rd, settings=[B.FAMILY, B.A1, 'E139:B_inhadd1000'])
    r = t3[t3['read'].astype(bool)].set_index(['setting', 'term'])
    for st in (B.FAMILY, B.A1):
        for c in B.CLASS_TERMS:
            x = r.loc[(st, c)]
            assert x['rise'] == pytest.approx(x['rung4'] - x['rung1'])
            assert x['counting'] + x['reading'] == pytest.approx(x['rise'])
            assert x['rise'] > x['spread_boutons'] and x['rise_cls'] in ("the counting's", "the reading's", 'both')
            assert x['excess_over_mean_table'] == pytest.approx(x['rise'] - x['mean_table_rise'])
            assert x['alone_cls'] in (B.READING_ALONE, B.MODELS_AS_WELL)
    assert not t3.set_index('setting').loc['E139:B_inhadd1000', 'read']        # no runs: not read, named
    assert len(w3) == 2 * len(B.TERMS) * len(ws)
    # a setting whose guard fails (or S) keeps no class
    t3b, _ = B.step3_rows(views, spreads, mt, rd, settings=[B.FAMILY], no_class=[B.FAMILY])
    assert (t3b.loc[t3b['term'].isin(list(B.CLASS_TERMS)), ['rise_cls', 'alone_cls']] == 'no class').all().all()
    guards = {'counts': pd.DataFrame([dict(key='k', setting=B.A1, passed=False),
                                      dict(key='l', setting=B.FAMILY, passed=True)])}
    assert B.failed_settings(guards) == [B.A1]


def test_letter_g_per_clause():
    def t3(fam, a1):
        rows = [dict(setting=s, term='strength', alone_cls=c) for s, c in ((B.FAMILY, fam), (B.A1, a1)) if c]
        rows.append(dict(setting=B.A1, term='pattern', alone_cls=B.MODELS_AS_WELL))   # the pattern does not enter
        return pd.DataFrame(rows)
    assert B.letter_g(t3(B.MODELS_AS_WELL, B.READING_ALONE))['clauses'] == dict(g_a1=B.HOLDS, g_family=B.HOLDS)
    assert B.letter_g(t3(B.READING_ALONE, B.READING_ALONE))['clauses'] == dict(g_a1=B.HOLDS, g_family=B.DOES_NOT_HOLD)
    assert B.letter_g(t3(B.MODELS_AS_WELL, B.MODELS_AS_WELL))['clauses'] == dict(g_a1=B.DOES_NOT_HOLD,
                                                                                  g_family=B.HOLDS)
    assert B.letter_g(t3(B.MODELS_AS_WELL, B.A_FALL))['clauses'] == dict(g_a1=B.NOT_READ, g_family=B.HOLDS)
    assert B.letter_g(t3(None, B.WITHIN_SPREAD))['clauses'] == dict(g_a1=B.NOT_READ, g_family=B.NOT_READ)
    assert B.letter_g(pd.DataFrame())['clauses'] == dict(g_a1=B.NOT_READ, g_family=B.NOT_READ)
    assert 'applies' not in B.letter_g(pd.DataFrame())                              # never a bare (g)


def test_step4_rows_and_letter_i(env, monkeypatch):
    rng = np.random.default_rng(13)
    ref = env['ref']
    ws = list(B.T_WIRINGS)
    na = {w: _views(ref, rng, 0.3, 0.01) for w in ws}
    mt4 = {q: pd.concat([na[w][q] for w in ws], axis=1).mean(axis=1) for q in E.PARTS}
    monkeypatch.setattr(M, 'mean_table_rung4', lambda units='noise', noise=True: mt4)
    arm, beside = B.I_ARMS[0], B.I_ARMS[1]
    r = dict(views={arm: {w: dict(no_apl=na[w], mean_table_r4=na[w]) for w in ws},
                    beside: {w: dict(no_apl=na[w], mean_table_r4=_views(ref, rng, 0.3, 0.01)) for w in ws}},
             boutons={a: {w: _views(ref, rng, 0.3 - 0.05, 0.004) for w in ws} for a in (arm, beside)})
    for idr in B.CHOICES['arm_identity']:
        t4, w4 = B.step4_rows(r, dict(arm_identity=idr, i_within='signed'), arms=[arm, beside])
        x = t4.set_index(['arm', 'term'])
        assert bool(x.loc[(arm, 'strength'), 'identity_views'])                      # the same views: identity
        assert not bool(x.loc[(beside, 'strength'), 'identity_views'])
        assert x.loc[(arm, 'strength'), 'apl'] == pytest.approx(x.loc[(arm, 'strength'), 'boutons'] -
                                                                x.loc[(arm, 'strength'), 'no_apl'])
        if idr == 'views':
            assert B._tri(x.loc[(beside, 'strength'), 'within']) is None           # its identity fails: no class
        if idr == 'beside':
            assert B._tri(x.loc[(beside, 'strength'), 'within']) is not None
    assert len(w4) == 2 * len(B.TERMS) * len(ws)
    assert B.identity_failed(t4, 'views') == [beside]
    # within: |APL's part| or APL's part against the spread
    assert B.apl_within(-0.05, 0.02, 'abs') is False and B.apl_within(-0.05, 0.02, 'signed') is True
    assert B.apl_within(0.01, 0.02, 'abs') is True and B.apl_within(0.03, 0.02, 'signed') is False
    assert B.apl_within(np.nan, 0.02, 'abs') is None
    assert B.identity_passes([0.0, 1e-10], {'pattern': 1.0}, 'views') is True
    assert B.identity_passes([1e-6], {'pattern': 1e-4, 'strength': -2e-4}, 'terms') is True
    assert B.identity_passes([1e-6], {'pattern': 1e-3}, 'terms') is False
    # (i): False where one cell is outside, True where all inside, None where none outside and one unclassed

    def t4(cells):
        return pd.DataFrame([dict(arm=a, term=c, within=v) for (a, c), v in cells.items()])
    both = {(a, c): True for a in B.I_ARMS for c in B.CLASS_TERMS}
    assert B.letter_i(t4(both), 'both')['applies'] is True
    assert B.letter_i(t4({**both, (B.I_ARMS[0], 'pattern'): False}), 'both')['applies'] is False
    assert B.letter_i(t4({**both, (B.I_ARMS[0], 'pattern'): False}), 'strength')['applies'] is True
    assert B.letter_i(t4({**both, (B.I_ARMS[1], 'strength'): None}), 'both')['applies'] is None
    assert B.letter_i(t4({**both, (B.I_ARMS[1], 'strength'): None, (B.I_ARMS[0], 'strength'): False}),
                      'strength')['applies'] is False
    assert B.letter_i(pd.DataFrame(), 'both')['applies'] is None
    # each term's status beside; holding on one term alone names that term a near-tie
    i = B.letter_i(t4({**both, (B.I_ARMS[1], 'strength'): None}), 'both')
    assert i['by_term'] == dict(pattern=B.HOLDS, strength=B.NOT_READ)
    assert [x['holds_on'] for x in i['near_ties']] == ['pattern'] and i['near_ties'][0]['letter'] == 'i'
    i = B.letter_i(t4({**both, (B.I_ARMS[0], 'pattern'): False}), 'both')
    assert i['applies'] is False and i['by_term'] == dict(pattern=B.DOES_NOT_HOLD, strength=B.HOLDS)
    assert [x['holds_on'] for x in i['near_ties']] == ['strength']
    assert B.letter_i(t4(both), 'both')['near_ties'] == []
    # a failed identity reaches (k): named in guards_failed, beside the guards' own failures
    gf = B.step4_guards_failed({'counts': pd.DataFrame([dict(key='counts_x', passed=False),
                                                        dict(key='counts_y', passed=True)])},
                               ['E135:imposed', 'E142:imposed_a1'], 'terms')
    assert gf == ['counts:counts_x', 'identity_terms:E135:imposed', 'identity_terms:E142:imposed_a1']
    assert B.step4_guards_failed({}, [], 'terms') == []


def test_letter_h_and_the_permuted_summary():
    rng = np.random.default_rng(17)
    perm, actual = [], []
    for tb in B.TABLE_SETS:
        for lay in B.LAYOUTS:
            for c in B.TERMS:
                perm += [dict(table_set=tb, layout=lay, term=c, perm=i, counting=v)
                         for i, v in enumerate(rng.normal(0.0, 1.0, 1000))]
                # inside on fly_own / one_layout, outside elsewhere on strength
                v = 0.1 if (tb, lay) == ('fly_own', 'one_layout') or c != 'strength' else 3.0
                actual.append(dict(table_set=tb, layout=lay, term=c, counting=v))
    s = B.permuted_summary(pd.DataFrame(actual), pd.DataFrame(perm))
    x = s.set_index(['table_set', 'layout', 'term'])
    assert B._tri(x.loc[('fly_own', 'one_layout', 'strength'), 'inside']) is True
    assert B._tri(x.loc[('mean_table', 'no_noise', 'strength'), 'inside']) is False
    lo, hi = x.loc[('fly_own', 'one_layout', 'strength'), ['lower', 'upper']]
    assert -2.0 < lo < -1.4 and 1.4 < hi < 2.0                                    # the middle 0.9 of N(0, 1)
    h = B.letter_h(s, 'fly_own', 'one_layout', 'both')
    assert h['applies'] is True and h['by_term'] == dict(pattern=B.HOLDS, strength=B.HOLDS)
    assert {x['reading'] for x in h['near_ties'] if x['kind'] == 'reading'} == {
        f'{tb}|{ly}' for tb in B.TABLE_SETS for ly in B.LAYOUTS if (tb, ly) != ('fly_own', 'one_layout')}
    assert not [x for x in h['near_ties'] if x['kind'] == 'term']                 # holds on both: no term near-tie
    # on the mean table it holds on the pattern alone: does not hold, and the pattern is named a near-tie
    h2 = B.letter_h(s, 'mean_table', 'one_layout', 'both')
    assert h2['applies'] is False and h2['by_term'] == dict(pattern=B.HOLDS, strength=B.DOES_NOT_HOLD)
    assert [x['holds_on'] for x in h2['near_ties'] if x['kind'] == 'term'] == ['pattern']
    # a term with no value is 'not read', not 'does not hold'
    s3 = s[~((s['table_set'] == 'fly_own') & (s['layout'] == 'one_layout') & (s['term'] == 'strength'))]
    h3 = B.letter_h(s3, 'fly_own', 'one_layout', 'both')
    assert h3['applies'] is None and h3['by_term'] == dict(pattern=B.HOLDS, strength=B.NOT_READ)
    assert [x['holds_on'] for x in h3['near_ties'] if x['kind'] == 'term'] == ['pattern']
    assert B.letter_h(s, 'mean_table', 'one_layout', 'strength')['applies'] is False
    assert B.letter_h(s, 'mean_table', 'one_layout', 'both')['applies'] is False
    assert B.letter_h(s.iloc[:0], 'fly_own', 'no_noise', 'both')['applies'] is None


def test_permuted_and_one_glomerulus_counts():
    from experiments import E142_step0 as S0
    g29 = B.e142_dendrites()
    assert len(g29) == 29 and 'VA4' in g29
    base = pd.Series({g: i + 1 for i, g in enumerate(g29)} | {'DA1': 50})
    ps = B.permuted_counts(base, g29, n_perm=20)
    perms = S0.permutations(len(g29))[:20]
    assert len(ps) == 20
    for p, pr in zip(ps, perms):
        assert p.reindex(g29).tolist() == base.reindex(g29).to_numpy()[pr].tolist()
        assert int(p['DA1']) == 50 and sorted(p.reindex(g29)) == sorted(base.reindex(g29))
    one = B.one_glomerulus_counts(base, ['D', 'VA4'])
    assert int(one['D']['D']) == 1 and int(one['D']['VA4']) == int(base['VA4']) and int(one['VA4']['VA4']) == 1


def test_a_planted_guard_failure_stops_step5(env, monkeypatch):
    sets = {'fly_own': [planted_table(1), planted_table(2)], 'mean_table': [planted_table(3)]}
    good = pd.DataFrame([dict(calyx='hemibrain-first', glomerulus=g, n_boutons=n) for g, n in COUNTS.items()])
    assert B.step5_guards(sets, good)['passed']
    bad = good.copy()
    bad.loc[0, 'n_boutons'] += 1
    with pytest.raises(RuntimeError, match="counts.csv differs"):
        B.step5_guards(sets, bad)
    with pytest.raises(RuntimeError, match="outside E142's 29"):
        B.step5_guards({**sets, 'fly_own': [planted_table(1, GL + ['VM7x'])]}, good)
    # a table's own row order does not matter: its units take the wiring's layout
    assert B.step5_guards({**sets, 'mean_table': [planted_table(3).iloc[::-1]]}, good)['passed']
    # a wiring whose boutons are not each glomerulus's together: the hemibrain's Series is not its own layout
    monkeypatch.setattr(M, 'bouton_glomeruli', lambda source='hemibrain': np.concatenate([WIRING[1::2], WIRING[::2]]))
    with pytest.raises(RuntimeError, match='one layout'):
        B.step5_guards(sets, good)
    monkeypatch.setattr(M, 'bouton_glomeruli', lambda source='hemibrain': WIRING)
    monkeypatch.setattr(M, 'FLY_GLOMERULI', 'shared28')
    with pytest.raises(RuntimeError, match='FLY_GLOMERULI'):
        B.step5_guards(sets, good)
    monkeypatch.setattr(M, 'FLY_GLOMERULI', 'all')
    monkeypatch.setattr(B, 'variant_views', lambda *a, **k: {q: v + 1.0 for q, v in
                                                             M.bouton_reading_views(*a[:2]).items()})
    with pytest.raises(RuntimeError, match='differs from M.bouton_reading_views'):
        B.step5_guards(sets, good)


def test_step5_compute_on_planted_tables(env, monkeypatch):
    sets = {'fly_own': [planted_table(1), planted_table(2)], 'mean_table': [planted_table(3)]}
    monkeypatch.setattr(B, 'e142_dendrites', lambda: list(GL))
    male = pd.DataFrame([dict(calyx=c, glomerulus=g, n_boutons=n + i) for i, c in enumerate(B.MALE_CALYCES)
                         for g, n in COUNTS.items()])
    out = B.step5_compute(sets, male, n_perm=12, ladders=False)
    assert set(out['summary']['n_perm']) == {12}
    assert set(out['perm']['layout']) == set(B.LAYOUTS) and set(out['perm']['table_set']) == set(B.TABLE_SETS)
    one = out['one']
    assert (one.loc[one['count'] == 1, 'change'].abs() < 1e-12).all()             # a glomerulus counted once already
    assert set(out['reading']['variant']) == set(B.READING_VARIANTS)
    assert set(out['male']['calyx']) == set(B.MALE_CALYCES)
    for df in (out['one'], out['perm'], out['summary'], out['male'], out['reading']):
        assert df['key'].map(lambda k: k.isascii()).all()
    # the permuted counts read in forked processes give the same parts as in one
    fixed = {n: B.fixed_rungs(t) for n, t in sets.items()}
    perms = B.permuted_counts(pd.Series(COUNTS), GL, 5)
    one, two = B.permuted_parts(sets, fixed, perms, jobs=1), B.permuted_parts(sets, fixed, perms, jobs=2)
    assert one.equals(two) and len(one) == 5 * len(B.TABLE_SETS) * len(B.LAYOUTS) * len(B.TERMS)


# ---------------------------------------------------------------------------
# the readings wait on a ruling; the score reads its own lock

def test_ladder_identity(env, monkeypatch):
    tabs = {'f0': planted_table(1), 'f1': planted_table(2)}
    monkeypatch.setattr(M, 'fly_tables', lambda units='noise', glomeruli=None: tabs)
    monkeypatch.setattr(M, 'mean_table', lambda units='noise': planted_table(3))
    sets = {'fly_own': list(tabs.values()), 'mean_table': [planted_table(3)]}
    hb = pd.Series(COUNTS)
    fixed = {n: B.fixed_rungs(t) for n, t in sets.items()}
    hbr = {n: B.counted_rungs(t, hb) for n, t in sets.items()}
    d = B.ladder_identity(sets, fixed, hbr)
    assert max(d.values()) <= 1e-12
    hbr['fly_own'] = dict(hbr['fly_own'], r4=hbr['fly_own']['r4'] + 0.01)
    with pytest.raises(RuntimeError, match="disco's ladders"):
        B.ladder_identity(sets, fixed, hbr)


def test_parts_refuse_until_ruled(monkeypatch):
    monkeypatch.setattr(B, 'READINGS', {k: None for k in B.CHOICES})
    monkeypatch.setattr(B, 'READING_BASIS', {k: None for k in B.CHOICES})
    for part in ('step3', 'step4', 'step5'):
        with pytest.raises(RuntimeError, match='not ruled'):
            getattr(B, f'part_{part}')()
    monkeypatch.setitem(B.READINGS, 'setting_rung2', 'counted')
    monkeypatch.setitem(B.READING_BASIS, 'setting_rung2', 'a planner, then')
    monkeypatch.setitem(B.READING_BASIS, 'alone_withheld', 'a planner, then')
    with pytest.raises(RuntimeError, match='alone_withheld'):
        B.require_readings('step3')
    monkeypatch.setitem(B.READINGS, 'alone_withheld', 'x')
    with pytest.raises(RuntimeError, match='alone_withheld'):
        B.require_readings('step3')
    monkeypatch.setitem(B.READINGS, 'alone_withheld', 'fall')
    assert B.require_readings('step3') == dict(setting_rung2='counted', alone_withheld='fall')

    def no_lock():
        raise PermissionError('no lock yet')
    monkeypatch.setattr(M, 'require_lock', no_lock)
    with pytest.raises(PermissionError):
        B.part_step3()
    # a lock that records other readings refuses
    with pytest.raises(PermissionError, match='differ'):
        B.check_lock_steps35(dict(steps35=dict(readings=dict(setting_rung2='repeated'))))
    B.check_lock_steps35(dict(steps35=dict(readings=dict(setting_rung2='counted'))))
    B.check_lock_steps35(dict())


def test_score_reads_its_own_lock(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    with pytest.raises(RuntimeError, match='have not run'):
        B.score_steps_3_5(dict(sha256='a'))
    g = dict(clauses=dict(g_a1=B.HOLDS, g_family=B.DOES_NOT_HOLD))
    (tmp_path / 'step3.json').write_text(json.dumps(dict(lock_sha256='a', g=g, no_class=[],
                                                         tables=['step3_setting_rungs.csv'], missing=[])))
    out = B.score_steps_3_5(dict(sha256='a'))
    assert out['outcomes'] == ['g_a1'] and out['clauses'] == g['clauses'] and out['h']['applies'] is None
    assert 'step5' in out['waits'] and 'g' not in out['outcomes']
    (tmp_path / 'step5.json').write_text(json.dumps(dict(lock_sha256='b', h=dict(applies=True))))
    assert B.score_steps_3_5(dict(sha256='a'))['outcomes'] == ['g_a1']             # step 5 on another lock: not read
    (tmp_path / 'step5.json').write_text(json.dumps(dict(lock_sha256='a', h=dict(applies=True, near_ties=[]))))
    (tmp_path / 'step4.json').write_text(json.dumps(dict(lock_sha256='a', i=dict(applies=False),
                                                         guards_failed=['counts:x'])))
    out = B.score_steps_3_5(dict(sha256='a'))
    assert out['outcomes'] == ['g_a1', 'h'] and out['i']['applies'] is False and out['guards_failed'] == ['counts:x']
    assert out['tables'] == ['step3_setting_rungs.csv']
    (tmp_path / 'step3.json').unlink()
    out = B.score_steps_3_5(dict(sha256='a'))
    assert out['clauses'] == dict(g_a1=B.NOT_READ, g_family=B.NOT_READ) and out['outcomes'] == ['h']


def test_named():
    assert B.ELEVEN == tuple(json.loads((M.H.HERE / 'experiments' / 'E155_lock.json').read_text())['eleven'])
    assert B.NO_CLASS_BAND == ('E141:S_inhadd1000',) and set(B.G_WANT) == {B.FAMILY, B.A1}
    assert B.STEP4_ARMS == ('E135:imposed', 'E135:imposed_dff', 'E142:a1stage_imposed')
    assert B.I_ARMS == ('E135:imposed', 'E142:a1stage_imposed') and set(B.I_ARMS) <= set(B.STEP4_ARMS)
    assert not set(B.NOT_READ_ARMS) & set(B.STEP4_ARMS + B.STEP4_BESIDE)
    assert set(O.E142_ARMS) <= set(B.STEP4_ARMS) | set(B.NOT_READ_ARMS)
    assert {k for v in B.PART_READINGS.values() for k in v} == set(B.CHOICES)
    assert all(v is None or v in B.CHOICES[k] for k, v in B.READINGS.items())
    # the ruling of notes/E157_rulings.md ("Ruling on E157's steps 3 to 5 readings"), set before any part ran
    assert B.READINGS == dict(setting_rung2='repeated', alone_withheld='spread', arm_identity='terms',
                              i_within='signed', i_terms='both', h_table='fly_own', h_layout='one_layout',
                              h_terms='both')
    assert all(B.READING_BASIS[k].startswith(B.STEPS35_PROVENANCE) for k in B.CHOICES)
    assert '2026-11-30 00:03' in B.STEPS35_PROVENANCE
    for part in B.PART_READINGS:
        assert B.require_readings(part) == {k: B.READINGS[k] for k in B.PART_READINGS[part]}
    assert set(B.G_CLAUSES) == {'g_a1', 'g_family'} and all(c.startswith('g') for c in B.G_CLAUSES)
    assert B.FLY_GLOMERULI_RULED == 'all' and M.FLY_GLOMERULI == 'all'          # notes/E157_rulings.md, A
    assert B.READING_VARIANTS['full'] == dict(curve=True, noise=True, criterion='bouton')
    assert json.loads(json.dumps(B.steps35_lock_items()))['readings'] == dict(B.READINGS)
