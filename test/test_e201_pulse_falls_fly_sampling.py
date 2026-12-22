"""Tests of experiments/E201_pulse_falls_fly_sampling.py (E201, the falls at the flies' pulses through the flies'
sampling) on planted values: the settings table, the bars and the classes at a bar, the classes of record derived from
E181's and E198's scores, the share rows, the falls and the panel costs through planted resamples, the letters, step 0's
rows, how a resample is drawn, and the lock's constants. No shared data and no saved run is read."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E201_pulse_falls_fly_sampling as E
from experiments import E182_pulse_classes_fly_sampling as X
from experiments import E143_megamat_fly_sampling as M

T = E.T_WIRINGS
D3 = 'BK-a3141-g1-dep0.03@flies'
D1 = 'BK-a3141-g1-dep0.01@flies'
ACC = 'BK-a3141-g1-a500t@flies'


# ---------------------------------------------------------------------------
# the settings

def test_settings_table():
    own = E.setting_names(own=True)
    assert len(own) == len(set(own)) == 15
    assert len(E.setting_names(E.FLIES, own=True)) == 10 and len(E.setting_names(E.HALF, own=True)) == 5
    assert len(E.SETTINGS) == 23 and len(set(E.setting_names())) == 23
    for s in E.SETTINGS:
        assert s.name.endswith('@' + E.SUFFIX[s.pulse]) and 'megamat' in s.inputs
        if s.name in own:
            assert s.base in E.SETTING_BY_NAME and E.SETTING_BY_NAME[s.base].pulse == s.pulse
            assert s.loader in ('e181', 'e181+e198')
            assert s.arm.endswith('-p05') == (s.pulse == E.HALF)
    # the references are E182's settings, unchanged
    for n in E.REFERENCE_NAMES:
        assert E.SETTING_BY_NAME[n] is X.SETTING_BY_NAME[n]
    for p in E.PULSES:
        assert set(E.SETTING_BY_NAME[E.FAMILY_AT[p]].inputs) == set(E.INPUTS)
        assert set(E.SETTING_BY_NAME[E.FITTED_AT[p]].inputs) == set(E.INPUTS)
    # the accommodation at 3141: E198's class and held-out panels
    acc = E.SETTING_BY_NAME[ACC]
    assert acc.source == 'E198' and acc.loader == 'e181+e198' and set(acc.inputs) == set(E.INPUTS)
    # the twins: the five arms of E181's step 3
    tw = [n for n in E.setting_names(E.FLIES, own=True) if E.twin_of(n)]
    assert sorted(E.arm_of(n) for n in tw) == sorted(['BK-a3141-g1-dep0.03', 'BK-a3141-g1-dep0.01',
                                                      'fitted-dep0.01-a500t', 'fitted-dep0.01-ceil3', 'fitted-dep0.02'])
    assert E.twin_of('fitted-dep0.01-ceil3@0.5s') == 'fitted-dep0.01-ceil3@flies'
    assert E.twin_of('family@flies') is None
    # what the letters read
    assert set(E.MEGAMAT_ONLY_3141) <= set(own) and E.DEPLETION_003 in own
    assert f'{E.BOTH_PULSES_ARM}@flies' in own and f'{E.BOTH_PULSES_ARM}@0.5s' in own
    assert E.panels_read(f'{E.BOTH_PULSES_ARM}@0.5s') == 4 and E.panels_read('fitted-ceil3@flies') == 2


def test_bars_and_kinds():
    assert E.BARS[E.FLIES] == (0.030, 0.063, E.BAR_AT_3S) and E.BARS[E.HALF] == (0.020, 0.063)
    assert E.BAR_AT_3S == pytest.approx(0.0742, abs=5e-5)
    assert E.kinds_of(D3) == ['e139@0.030', 'e139@0.063', 'e139@0.074', 'adds@0.030', 'adds@0.063', 'adds@0.074']
    assert E.kinds_of('fitted-dep0.02@0.5s') == ['e139@0.020', 'e139@0.063', 'adds@0.020', 'adds@0.063']
    assert E.kinds_of('family@flies') == []
    ids = [p['id'] for p in E.OPEN_POINTS]
    assert len(ids) == len(set(ids)) and {'resamples', 'near_ties', 'panels', 'step0', 'path'} <= set(ids)
    for p in E.OPEN_POINTS:
        assert set(p) == {'id', 'point', 'chosen', 'why'} and all(str(v).strip() for v in p.values())
    assert E.OUTCOME_ORDER == ('z', 'a', 'b') and E.BESIDE_OUTCOMES == ('c', 'd')


def test_bar_class_and_adds_class():
    assert E.bar_class('megamat only', -0.07, 0.0742) == 'does not improve'
    assert E.bar_class('megamat only', -0.08, 0.0742) == 'megamat only'
    assert E.bar_class('does not improve', -0.5, 0.03) == 'does not improve'
    assert E.bar_class(E.HOLD_FAILS, 0.0, 0.03) == E.HOLD_FAILS
    assert E.bar_class('holds', None, 0.03) == 'does not improve'
    assert E.adds_class(True, -0.0936, 0.0742) == 'adds' and E.adds_class(True, -0.0702, 0.0742) == 'does not add'
    assert E.adds_class(False, -0.2, 0.03) == 'does not add'
    cls = np.array(['megamat only', 'holds', E.HOLD_FAILS, "one stage at another's cost"], dtype=object)
    out = E.bar_classes(cls, np.array([-0.08, -0.05, -0.5, np.nan]), 0.063)
    assert list(out) == ['megamat only', 'does not improve', E.HOLD_FAILS, 'does not improve']
    assert list(cls)[1] == 'holds'      # not changed in place


def _e181_classes():
    def e(cls, raw, ch):
        return dict(status='read', cls=cls, cls_without_bar=raw, megamat=dict(change=ch))

    def a(adds, imp, ch):
        return dict(status='read', adds=adds, improves=imp, change=ch)
    flies = {'BK-a3141-g1-dep0.03': dict(status='read', e139=e('megamat only', 'megamat only', -0.277),
                                         adds=a(True, True, -0.0936)),
             'BK-a3141-g1-dep0.01': dict(status='read', e139=e('megamat only', 'megamat only', -0.25),
                                         adds=a(True, True, -0.0666)),
             'fitted-ceil3': dict(status='read', e139=e('does not improve', 'holds', -0.02), adds=a(False, False, 0.01))}
    half = {'fitted-dep0.01-a500t-p05': dict(status=E.HOLD_FAILS),
            'fitted-dep0.01-ceil3-p05': dict(status='read', e139=e('holds', 'holds', -0.125))}
    return dict(classes=dict(flies=flies, half=half))


def test_records_of_e181_and_e198():
    r = E.records_of_e181(_e181_classes())
    assert r[(D3, 'e139@0.030')] == dict(cls='megamat only', source='E181_bound_and_depletion_terms classes.json e139',
                                         at_bar='of record')
    assert r[(D3, 'e139@0.074')]['cls'] == 'megamat only' and r[(D3, 'e139@0.074')]['at_bar'] == 'of record at the bar'
    assert r[(D3, 'adds@0.074')]['cls'] == 'adds' and r[(D1, 'adds@0.074')]['cls'] == 'does not add'
    assert r[(D1, 'adds@0.063')]['cls'] == 'adds'
    assert r[('fitted-ceil3@flies', 'e139@0.063')]['cls'] == 'does not improve'
    assert r[('fitted-dep0.01-a500t@0.5s', 'e139@0.020')]['cls'] == E.HOLD_FAILS
    assert r[('fitted-dep0.01-a500t@0.5s', 'e139@0.063')]['at_bar'] == 'fixed'
    assert r[('fitted-dep0.01-ceil3@0.5s', 'e139@0.020')]['cls'] == 'holds'
    assert ('fitted-dep0.01-ceil3@0.5s', 'adds@0.020') not in r     # E181 scored no adds at 0.5 s
    sc = pd.DataFrame(dict(bar=['of record (0.030)', 'half-second (0.063)', 'at 3 s'],
                           bar_value=[0.03, 0.063, 0.07418], cls=['megamat only'] * 3, improves=[True] * 3,
                           under_bar=[True] * 3, adds=[True, True, False]))
    r2 = E.records_of_e198(sc)
    assert r2[(ACC, 'e139@0.030')]['at_bar'] == 'of record' and r2[(ACC, 'adds@0.074')]['cls'] == 'does not add'
    assert r2[(ACC, 'adds@0.063')]['cls'] == 'adds' and len(r2) == 6
    # E181's class at the bar of record agrees with its apply_bar of the class without the bar
    assert E.check_bar_of_record(_e181_classes()) == []
    bad = _e181_classes()
    bad['classes']['flies']['fitted-ceil3']['e139']['cls'] = 'holds'
    assert E.check_bar_of_record(bad) == ['fitted-ceil3@flies']


# ---------------------------------------------------------------------------
# planted resamples

def _rv(values, K):
    """A planted E143 Resampled: per setting per statistic a (K,) array, the same on every T wiring."""
    keys_m = ['stage', 'downstream', *E.LOSS_STAGES]
    mega = {k: {} for k in keys_m}
    guard = {s: {} for s in E.LOSS_STAGES}
    panels = {k: {} for k in E.PANEL_KEYS}
    gpanels = {k: {} for k in E.PANEL_KEYS}
    for nm, spec in values.items():
        for k in keys_m:
            mega[k][nm] = np.tile(np.asarray(spec.get(k, spec['stage']), float)[:, None], (1, len(T)))
        for s in E.LOSS_STAGES:
            guard[s][nm] = np.tile(np.asarray(spec.get(f'guard/{s}', np.zeros(K)), float)[:, None], (1, len(T)))
        for k in E.PANEL_KEYS:
            if k in spec.get('skip_panels', ()):
                continue
            panels[k][nm] = np.tile(np.asarray(spec.get(k, np.zeros(K)), float)[:, None], (1, len(T)))
            gpanels[k][nm] = np.tile(np.asarray(spec.get(f'guard/{k}', np.zeros(K)), float)[:, None], (1, len(T)))
    return M.Resampled(mega=mega, guard=guard, panels=panels, guard_panels=gpanels)


def _spreads(v=0.03):
    keys = ['stage', 'downstream', *E.LOSS_STAGES, *E.PANEL_KEYS]
    s = dict(measure={k: v for k in keys}, guard={k: v for k in keys if k != 'downstream'})
    return {E.FLIES: s, E.HALF: s}


def _planted(K=6):
    # references: resamples 0..K-3, all flies (K-2), the split (K-1). The depletion at 0.03 lies under the fitted model
    # by 0.094 on the split, 0.05 on resample 1; the control mixtures cost it 0.08 beyond the family's except on
    # resample 2
    fam = dict(stage=np.full(K, 1.19))
    fit = dict(stage=np.full(K, 1.009))
    cell = dict(stage=np.full(K, 0.975))
    d3 = dict(stage=np.array([0.915, 0.959, 0.915, 0.915, 0.915, 0.915]),
              **{'mixtures/cmix/on': np.array([0.08, 0.08, 0.0, 0.08, 0.08, 0.08])})
    return _rv({'family@flies': fam, 'fitted@flies': fit, 'BK-a3141-g1@flies': cell, D3: d3}, K)


def test_classes_at_bars_and_adds_on_planted_resamples():
    K = 6
    rv = _planted(K)
    sp = _spreads()
    out, recs, bars, comps = E.class_arrays(rv, K - 1, sp, {}, {}, names=[D3])
    assert recs[D3]['cls'] == 'megamat only'
    assert list(out[(D3, 'e139@0.030')][:K - 2]) == ['megamat only', 'megamat only', 'holds', 'megamat only']
    # at 0.0742 the fall from the family (0.231 to 0.275) is beyond the bar on every reference
    assert list(out[(D3, 'e139@0.074')]) == list(out[(D3, 'e139@0.030')])
    # adds: under the fitted model by 0.094 (0.05 on resample 1)
    assert list(out[(D3, 'adds@0.030')][:K - 2]) == ['adds'] * 4
    assert list(out[(D3, 'adds@0.074')][:K - 2]) == ['adds', 'does not add', 'adds', 'adds']
    assert comps[D3]['panel/mixtures/cmix/on']['worse'][:K - 2].tolist() == [True, True, False, True]
    of = dict(cls='megamat only', source='x', at_bar='of record')
    row = E.share_row(D3, 'e139@0.030', out[(D3, 'e139@0.030')], K - 2, K - 2, K - 1, of, bars[(D3, 'e139@0.030')])
    assert row['share_scored'] == pytest.approx(0.75) and row['near_tie'] and not row['stands']
    assert row['read_as'] == 'of record' and row['what'] == 'e139' and row['bar'] == '0.030'
    assert json.loads(row['shares']) == {'holds': 0.25, 'megamat only': 0.75}
    # a class as scored that the split does not return: not read through the flies, neither stands nor a near-tie
    r2 = E.share_row(D3, 'e139@0.030', out[(D3, 'e139@0.030')], K - 2, K - 2, K - 1, dict(of, cls='holds'))
    assert r2['read_as'] == 'not read through the flies' and not r2['stands'] and not r2['near_tie']
    r3 = E.share_row(D3, 'adds@0.030', out[(D3, 'adds@0.030')], K - 2, K - 2, K - 1, None)
    assert r3['read_as'] == 'not of record' and not r3['stands'] and not r3['near_tie']
    tr = pd.DataFrame(E.turn_rows(comps, K - 2, K - 2, K - 1))
    x = tr[tr.statistic == 'panel/mixtures/cmix/on'].iloc[0]
    assert x['share_worse'] == pytest.approx(0.75) and x['worse_on_split'] and x['split'] == pytest.approx(0.08)
    assert tr[tr.statistic == 'megamat'].iloc[0]['share_improves'] == 1.0
    r4 = E.share_row(D3, 'e139@0.030', np.array([E.HOLD_FAILS] * K, dtype=object), K - 2, K - 2, K - 1,
                     dict(cls=E.HOLD_FAILS, at_bar='fixed'))
    assert r4['read_as'] == 'fixed' and not r4['stands']


def test_falls_and_panel_costs_on_planted_resamples():
    K = 6
    rv = _planted(K)
    fr = pd.DataFrame(E.fall_rows(rv, K - 2, K - 2, K - 1, _spreads(), names=[D3]))
    assert set(fr.against) == {'family', 'fitted', 'base'}
    f = fr[fr.against == 'fitted'].iloc[0]
    assert f['split'] == pytest.approx(-0.094) and f['se'] == pytest.approx(0.015)
    assert f['beyond_0.030'] == 1.0 and f['beyond_0.074'] == pytest.approx(0.75) and f['beyond_0.074_split']
    assert f['lo'] <= f['median'] <= f['hi']
    pc = pd.DataFrame(E.panel_cost_rows(rv, K - 2, K - 2, K - 1, _spreads(), names=[D3]))
    x = pc[(pc.against == 'family') & (pc.panel == 'mixtures/cmix/on') & (pc.view == 'strength')].iloc[0]
    assert x['split'] == pytest.approx(0.08) and x['share_worse'] == pytest.approx(0.75) and x['worse_on_split']
    assert not x['beside'] and pc[pc.panel == 'mixtures/kmix/on'].beside.all()


# ---------------------------------------------------------------------------
# the letters

def _shares(rows):
    out = []
    for nm, kind, scored, share, read_as in rows:
        out.append(dict(setting=nm, kind=kind, cls_scored=scored, read_as=read_as, share_scored=share,
                         stands=read_as in E.READ_STANDS and share >= 0.8,
                         near_tie=read_as in E.READ_STANDS and share < 0.8, cls_split=scored,
                         shares=json.dumps({scored: share, 'other': 1 - share})))
    return pd.DataFrame(out)


def _base(d1=0.9, d3=0.9, acc=0.9, c_flies=0.5, c_half=0.5, d=0.5, d3_read='of record'):
    hf, hh = f'{E.BOTH_PULSES_ARM}@flies', f'{E.BOTH_PULSES_ARM}@0.5s'
    return _shares([(D1, 'e139@0.030', 'megamat only', d1, 'of record'),
                    (D3, 'e139@0.030', 'megamat only', d3, d3_read),
                    (ACC, 'e139@0.030', 'megamat only', acc, 'of record'),
                    (hf, 'e139@0.030', 'holds', c_flies, 'of record'), (hh, 'e139@0.020', 'holds', c_half, 'of record'),
                    (D3, 'adds@0.074', 'adds', d, 'of record at the bar')])


def test_outcome_letters():
    assert E.outcome_letters(False, None)['letter'] == 'z'
    o = E.outcome_letters(True, _base())
    assert o['letter'] == 'a' and o['beside'] == [] and o['not_firm'] == []
    assert 'ends at its step 0' in o['e202_step0']
    o = E.outcome_letters(True, _base(d3=0.62))
    assert o['letter'] == 'b' and o['not_firm'] == [D3] and o['three'][D3]['near_tie']
    assert 'the fit is made' in o['e202_step0']
    o = E.outcome_letters(True, _base(d3=0.79))
    assert o['letter'] == 'b' and o['three'][D3]['at_threshold']
    o = E.outcome_letters(True, _base(d3=0.95, d3_read='not read through the flies'))
    assert o['letter'] == 'b' and o['not_firm'] == [D3]
    o = E.outcome_letters(True, _base(c_flies=0.85, c_half=0.81, d=0.9))
    assert o['letter'] == 'a' and o['beside'] == ['c', 'd'] and o['c_at_threshold'][E.HALF]
    o = E.outcome_letters(True, _base(c_flies=0.85, c_half=0.6, d=0.79))
    assert o['beside'] == [] and o['d_at_threshold']


# ---------------------------------------------------------------------------
# step 0 and the resamples

def test_step0_rows():
    ours = {'holds_flies': 0.513, 'cmix_worse': 0.463, 'holds_half': 0.535}
    files = {'holds_flies': 0.513, 'cmix_worse': None, 'holds_half': 0.535}
    rows, ok = E.step0_rows(ours, files)
    assert ok and len(rows) == 5 and all(r['resamples_apart'] == 0 for r in rows)
    rows, ok = E.step0_rows(dict(ours, holds_half=0.545), files)
    assert not ok and sum(not r['ok'] for r in rows) == 2
    rows, ok = E.step0_rows(dict(ours, cmix_worse=0.4675), files)
    assert ok
    rows, ok = E.step0_rows({'holds_flies': 0.513, 'holds_half': 0.535}, files)
    assert not ok
    assert [t['quoted'] for t in E.STEP0_TARGETS] == [0.513, 0.463, 0.535] and E.STEP0_TOL == 0.005


def test_a_resample_is_one_reference_of_all_the_flies():
    # E143's draw as E182 reads it (OPEN_POINTS resamples): each resample draws all n flies with replacement as one
    # reference; no halves; all the flies and E136's held-out half follow as the last two references
    lock143 = dict(recordings={k: dict(flies=[f'f{i}' for i in range(n)]) for k, n in
                          [('pn_dendrite/megamat/on', 7), ('pn_bouton/megamat/on', 5), ('kc_claw/megamat/on', 4),
                           ('kc_soma/megamat/on', 4), ('validation2/validation2/on', 6), ('mixtures/cmix/on', 4),
                           ('apl16/apl16/on', 11), ('apl16/apl16/off', 8), ('mixtures/kmix/on', 7)]})
    draws = M.resamples(lock143, 50, 0)
    W, nb, sp = X.reference_weights(lock143, draws)
    for k, w in W.items():
        n = w.shape[1]
        assert w.shape[0] == nb + 2 and np.allclose(w.sum(axis=1), 1.0)
        assert np.allclose(w[:nb] * n, np.round(w[:nb] * n))        # whole flies, drawn with replacement
        assert np.allclose(w[nb], 1.0 / n)
    assert np.count_nonzero(W['kc_soma/megamat/on'][sp]) == 2       # E136's held-out half of four flies
    assert E.distinct_resamples({'a': np.array([[0, 1, 1], [1, 0, 1], [2, 2, 2]])}) == {'a': 2}


def test_lock_constants_checked():
    lock = dict(settings=[dict(name=n) for n in E.setting_names()], t_wirings=list(T),
                seeds=dict(boot=E.BOOT_SEED, n_boot=E.N_BOOT),
                thresholds=dict(class_share=E.CLASS_SHARE, at_threshold=E.AT_THRESHOLD, check_tol=E.CHECK_TOL,
                                exact_tol=E.EXACT_TOL, step0_tol=E.STEP0_TOL, ci=list(E.CI)),
                bars={p: list(E.BARS[p]) for p in E.PULSES}, step0=dict(targets=[dict(t) for t in E.STEP0_TARGETS]),
                open_points=[dict(p) for p in E.OPEN_POINTS])
    E.check_lock_constants(lock)
    bad = dict(lock, bars={E.FLIES: [0.03, 0.063], E.HALF: [0.02, 0.063]})
    with pytest.raises(ValueError, match='bars'):
        E.check_lock_constants(bad)
    with pytest.raises(ValueError, match='step 0'):
        E.check_lock_constants(dict(lock, step0=dict(targets=[])))


def test_require_lock_refuses_without_a_lock(tmp_path):
    with pytest.raises(PermissionError):
        E.require_lock(copy=tmp_path / 'E201_lock.json', shared=tmp_path / 'lock.json')
