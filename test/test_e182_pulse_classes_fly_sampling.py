"""Tests of experiments/E182_pulse_classes_fly_sampling.py (E182, the classes at the flies' pulses through the flies'
sampling) on planted values: the settings table, the references' weights, the records and E139's class on every
reference (E143's reclass agreeing with E136's classify on the split of record), "adds", "stands in", the own change,
the shares, the changes' intervals, the outcomes, the identities' summary, the lock's constants and the rulings gate. No
shared data and no saved run is read."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E182_pulse_classes_fly_sampling as X
from experiments import E143_megamat_fly_sampling as M

T = X.T_WIRINGS


# ---------------------------------------------------------------------------
# the settings

def test_settings_table():
    names = X.setting_names()
    assert len(names) == len(set(names)) == 36
    assert len(X.setting_names(X.FLIES)) == 21 and len(X.setting_names(X.HALF)) == 15
    for s in X.SETTINGS:
        assert s.name.endswith('@' + X.SUFFIX[s.pulse])
        assert set(s.inputs) <= set(X.INPUTS) and 'megamat' in s.inputs
        assert s.loader in ('runner', 'e136')
        if s.base:
            assert s.base in X.SETTING_BY_NAME and X.SETTING_BY_NAME[s.base].pulse == s.pulse
    for p in X.PULSES:
        assert X.FAMILY_AT[p] in X.SETTING_BY_NAME and X.FITTED_AT[p] in X.SETTING_BY_NAME
        assert set(X.SETTING_BY_NAME[X.FAMILY_AT[p]].inputs) == set(X.INPUTS)
    # twins: the bases, E177's, E176's and E178's; none for E175's other adaptations or E177's slowed arms
    assert X.twin_of('fitted-dep0.01@flies') == 'fitted-dep0.01@0.5s'
    assert X.twin_of('BK-a3141-g1@flies') == 'BK-a3141-g1@0.5s'
    assert X.twin_of('family-ceil3@flies') is None and X.twin_of('calyx1000-dep0.01-r3@flies') is None
    assert X.twin_of('fitted@0.5s') is None
    assert sum(X.twin_of(n) is not None for n in X.setting_names(X.FLIES)) == 15
    # the kinds
    assert X.kinds_of('family@flies') == [] and X.kinds_of('fitted@0.5s') == ['e139']
    assert X.kinds_of('calyx1000@flies') == ['e139', 'adds', 'stands_in']
    assert X.kinds_of('fitted-dep0.01@flies') == ['e139', 'adds', 'stands_in', 'own']
    assert X.SETTING_BY_NAME['fitted-dep0.01@flies'].base == 'fitted@flies'
    assert X.arm_of('BK-a3141-g0p36@0.5s') == 'BK-a3141-g0p36'


def test_open_points_and_identities_named():
    ids = [p['id'] for p in X.OPEN_POINTS]
    assert len(ids) == len(set(ids))
    for p in X.OPEN_POINTS:
        assert set(p) == {'id', 'point', 'chosen', 'why'} and all(str(v).strip() for v in p.values())
    assert set(X.IDENTITIES) == {'1_values', '2_classes', '3_e143'}
    assert X.OUTCOME_ORDER == ('z', 'a', 'b', 'c') and X.BESIDE_OUTCOMES == ('d', 'e', 'f')
    assert X.open_point('adds_bar').startswith("E174's bar")


# ---------------------------------------------------------------------------
# planted values

def _rv(values, K):
    """A planted E143 Resampled: `values` maps a setting to its per-reference offsets (K,) added to a base level; every
    stage, panel and guard of a setting gets base + offset on every wiring."""
    keys_m = ['stage', 'downstream', *X.LOSS_STAGES]
    mega = {k: {} for k in keys_m}
    guard = {s: {} for s in X.LOSS_STAGES}
    panels = {k: {} for k in X.PANEL_KEYS}
    gpanels = {k: {} for k in X.PANEL_KEYS}
    for nm, spec in values.items():
        for k in keys_m:
            mega[k][nm] = np.tile(np.asarray(spec.get(k, spec['stage']), float)[:, None], (1, len(T)))
        for s in X.LOSS_STAGES:
            guard[s][nm] = np.tile(np.asarray(spec.get(f'guard/{s}', np.zeros(K)), float)[:, None], (1, len(T)))
        for k in X.PANEL_KEYS:
            if k in spec.get('skip_panels', ()):
                continue
            panels[k][nm] = np.tile(np.asarray(spec.get(k, np.zeros(K)), float)[:, None], (1, len(T)))
            gpanels[k][nm] = np.tile(np.asarray(spec.get(f'guard/{k}', np.zeros(K)), float)[:, None], (1, len(T)))
    return M.Resampled(mega=mega, guard=guard, panels=panels, guard_panels=gpanels)


def _spreads(v=0.03):
    keys = ['stage', 'downstream', *X.LOSS_STAGES, *X.PANEL_KEYS]
    return dict(measure={k: v for k in keys}, guard={k: v for k in keys if k != 'downstream'})


def test_build_record_and_reclass_agree_on_the_split():
    # references: 3 resamples, all flies, the split; the arm is 0.2 under the family except on resample 1, where it
    # is only 0.01 under (does not improve); on resample 2 the APL16 somata (APL on) are worse by 0.1 (megamat only)
    K = 5
    fam = dict(stage=np.ones(K))
    arm = dict(stage=np.array([0.8, 0.99, 0.8, 0.8, 0.8]),
               **{'apl16/apl16/on': np.array([0.0, 0.0, 0.1, 0.0, 0.0])})
    rv = _rv({'family@flies': fam, 'x@flies': arm}, K)
    sp = _spreads()
    rec = X.build_record(rv, 'x@flies', 'family@flies', 4, sp, {}, ())
    assert rec['cls'] == 'holds' and rec['reference'] == 'family@flies'
    assert rec['megamat']['se'] == pytest.approx(0.015) and rec['megamat']['change'] == pytest.approx(-0.2)
    cls, comps = X.e139_classes(rec, rv, 'x@flies', 'family@flies')
    assert list(cls) == ['holds', 'does not improve', 'megamat only', 'holds', 'holds']
    assert comps['megamat']['change'][1] == pytest.approx(-0.01)
    # a failed hold of record: no class whatever the flies
    rec2 = X.build_record(rv, 'x@flies', 'family@flies', 4, sp, {}, ('megamat/P3',))
    assert rec2['cls'] == X.HOLD_FAILS and any(r.startswith('a hold fails') for r in rec2['reasons'])
    assert set(X.e139_classes(rec2, rv, 'x@flies', 'family@flies')[0]) == {X.HOLD_FAILS}
    # a realism flag the family does not have: no class
    rec3 = X.build_record(rv, 'x@flies', 'family@flies', 4, sp, {'x@flies': {'P3': 'rate'}}, ())
    assert rec3['cls'] == 'no class' and set(X.e139_classes(rec3, rv, 'x@flies', 'family@flies')[0]) == {'no class'}


def test_e139_without_panels_and_with_a_stage_worse():
    K = 4
    fam = dict(stage=np.ones(K))
    # megamat improves but the KC somata are worse than the spread on references 0 and 3
    arm = dict(stage=np.full(K, 0.8), kc_soma=np.array([1.05, 0.9, 0.9, 1.05]),
               skip_panels=('validation2/validation2/on', 'mixtures/cmix/on'))
    rv = _rv({'family@flies': fam, 'x@flies': arm}, K)
    rec = X.build_record(rv, 'x@flies', 'family@flies', 3, _spreads(), {}, ())
    assert rec['cls'] == "one stage at another's cost"
    cls, _ = X.e139_classes(rec, rv, 'x@flies', 'family@flies')
    assert list(cls) == ["one stage at another's cost", 'improves (held-out panels not all read)',
                         'improves (held-out panels not all read)', "one stage at another's cost"]


def test_adds_stands_in_and_own():
    K = 4
    fit = dict(stage=np.ones(K))
    # 0.05 under the fitted model (adds at the flies' bar 0.03 and at 0.5 s's 0.02), then 0.025 (adds at 0.5 s only),
    # then 0.01 above (stands in), then 0.03 above (does not stand in)
    arm = dict(stage=np.array([0.95, 0.975, 1.01, 1.03]),
               **{'mixtures/cmix/on': np.array([0.0, 0.05, 0.0, 0.0]),
                  'validation2/validation2/on': np.array([-0.1, 0.0, 0.0, 0.0])})
    rv = _rv({'fitted@flies': fit, 'x@flies': arm}, K)
    sp = _spreads(0.03)['measure']
    a, info = X.adds_classes(rv, 'x@flies', 'fitted@flies', 3, sp['stage'], 0.030)
    # the record's standard error is the split's (half the spread, 0.015): 2 SE = 0.03
    assert info['record']['se'] == pytest.approx(0.015)
    assert list(a) == ['adds', 'does not add', 'does not add', 'does not add']
    a2, _ = X.adds_classes(rv, 'x@flies', 'fitted@flies', 3, 0.01, 0.020)
    assert list(a2) == ['adds', 'adds', 'does not add', 'does not add']
    s, _ = X.stands_in_classes(rv, 'x@flies', 'fitted@flies', 3, sp)
    # reference 1: the control mixtures worse by 0.05 than the fitted model (spread 0.03)
    assert list(s) == ['stands in', 'does not stand in', 'stands in', 'does not stand in']
    own = X.own_classes(rv, 'x@flies', 'fitted@flies', 3, sp)
    assert list(own['mixtures/cmix/on'][0]) == ['within', 'further', 'within', 'within']
    assert list(own['validation2/validation2/on'][0]) == ['nearer', 'within', 'within', 'within']
    # a panel the setting lacks: 'stands in' not read, the own change left out
    rv2 = _rv({'fitted@flies': fit, 'y@flies': dict(stage=np.full(K, 0.9), skip_panels=('mixtures/cmix/on',))}, K)
    assert set(X.stands_in_classes(rv2, 'y@flies', 'fitted@flies', 3, sp)[0]) == {X.NOT_READ}
    assert 'mixtures/cmix/on' not in X.own_classes(rv2, 'y@flies', 'fitted@flies', 3, sp)


def test_class_arrays_names_the_kinds():
    K = 4
    rv = _rv({'family@flies': dict(stage=np.ones(K)), 'fitted@flies': dict(stage=np.full(K, 0.85)),
              'fitted-dep0.01@flies': dict(stage=np.full(K, 0.84))}, K)
    sp = {X.FLIES: _spreads(), X.HALF: _spreads()}
    arrays, recs = X.class_arrays(rv, 3, sp, {}, {}, ['fitted@flies', 'fitted-dep0.01@flies', 'calyx1000@flies'])
    assert set(recs) == {'fitted@flies', 'fitted-dep0.01@flies'}
    a2, r2, bars = X.class_arrays(rv, 3, sp, {}, {}, ['fitted-dep0.01@flies'], with_bars=True)
    assert set(bars) == {('fitted-dep0.01@flies', 'e139'), ('fitted-dep0.01@flies', 'adds')}
    assert bars[('fitted-dep0.01@flies', 'e139')]['se'] == pytest.approx(0.015)
    assert X.keeps_the_rise('fitted-dep0.01@flies') and not X.keeps_the_rise('calyx1000-dep0.01@flies')
    assert ('fitted@flies', 'adds') not in arrays and ('fitted@flies', 'e139') in arrays
    assert {k for n, k in arrays if n == 'fitted-dep0.01@flies'} == {
        'e139', 'adds', 'stands_in', *(f'own:{k}' for k in X.HOLDS_KEYS)}
    assert list(arrays[('fitted-dep0.01@flies', 'adds')]) == ['does not add'] * K


# ---------------------------------------------------------------------------
# the shares and the changes

def test_share_row_and_near_tie():
    cls = np.array(['holds'] * 7 + ['megamat only'] * 3 + ['megamat only', 'holds'], dtype=object)
    r = X.share_row('fitted-dep0.01@flies', 'e139', cls, 10, 10, 11, dict(cls='holds', source='E177 e139'))
    assert r['share_scored'] == pytest.approx(0.7) and not r['stands'] and r['near_tie']
    assert r['cls_all_flies'] == 'megamat only' and r['cls_split'] == 'holds' and r['of_record']
    assert r['read_as'] == 'of record' and r['returns_on_split'] and r['panels_read'] == 4
    assert json.loads(r['shares']) == {'holds': 0.7, 'megamat only': 0.3}
    # no class of record: the split's class is the scored one
    r2 = X.share_row('fitted-dep0.01@flies', 'adds', np.array(['adds'] * 9 + ['does not add'] * 3, dtype=object), 10,
                     10, 11)
    assert r2['cls_scored'] == 'does not add' and r2['share_scored'] == pytest.approx(0.1) and not r2['of_record']
    r3 = X.share_row('fitted@flies', 'e139', np.array(['megamat only'] * 12, dtype=object), 10, 10, 11,
                     dict(cls='megamat only', source='E175'))
    assert r3['stands'] and not r3['near_tie'] and r3['share_scored'] == 1.0


def test_share_row_read_as_marks_and_bar():
    held = np.array(['holds'] * 100 + ['holds', 'holds'], dtype=object)
    n = 100
    rows = {
        'of record': X.share_row('fitted-dep0.01@flies', 'e139', held, n, n, n + 1, dict(cls='holds', source='s')),
        'of record, not returned on the split': X.share_row(
            'fitted-dep0.01@flies', 'e139', np.r_[held[:-1], ['megamat only']].astype(object), n, n, n + 1,
            dict(cls='holds', source='s')),
        'fixed': X.share_row('family-dep0.03@flies', 'e139', np.array([X.HOLD_FAILS] * 102, dtype=object), n, n,
                             n + 1, dict(cls=X.HOLD_FAILS, source='E175')),
        'step 0, a description': X.share_row('calyx1000-ceil3@flies', 'e139', held, n, n, n + 1,
                                             dict(cls='holds', source=X.STEP0_SOURCE, description=True)),
        'not of record': X.share_row('calyx1000-a500t@flies', 'e139', held, n, n, n + 1),
        'not read: keeps the rise': X.share_row('fitted-dep0.01@flies', 'stands_in',
                                                np.array(['stands in'] * 102, dtype=object), n, n, n + 1),
    }
    assert set(rows) == set(X.READ_AS)
    for k, r in rows.items():
        assert r['read_as'] == k
        assert r['stands'] == (k == 'of record') and not r['near_tie']
    assert not rows['of record, not returned on the split']['returns_on_split']
    # at the threshold: within 0.025 of 0.8 on either side
    for share, at in ((0.79, True), (0.81, True), (0.77, False), (0.83, False), (0.8, True)):
        k = int(round(share * 100))
        c = np.array(['holds'] * k + ['megamat only'] * (100 - k) + ['holds', 'holds'], dtype=object)
        r = X.share_row('fitted-dep0.01@flies', 'e139', c, 100, 100, 101, dict(cls='holds', source='s'))
        assert r['at_threshold'] == at, share
    # the bar: from the split where the SD term is the larger
    r = X.share_row('fitted-dep0.01@flies', 'e139', held, n, n, n + 1, dict(cls='holds', source='s'),
                    bar=dict(complete=True, se=0.02, spread=0.03))
    assert r['bar_se'] == 0.02 and r['bar_from_split']
    r = X.share_row('fitted-dep0.01@flies', 'adds', held, n, n, n + 1, None, bar=dict(complete=True, se=0.015,
                                                                                    spread=0.03))
    assert r['bar_se'] == 0.015 and not r['bar_from_split']
    # less exact: kinds e139, adds and stands_in of a marked setting
    r = X.share_row('calyx1000-kk0-a500t@flies', 'adds', held, n, n, n + 1, less_exact=['calyx1000-kk0-a500t@flies'])
    assert r['less_exact']
    r = X.share_row('calyx1000-kk0-a500t@flies', 'own:mixtures/cmix/on', held, n, n, n + 1,
                    less_exact=['calyx1000-kk0-a500t@flies'])
    assert not r['less_exact'] and r['panels_read'] == 4
    assert X.share_row('fitted-dep0.01@0.5s', 'e139', held, n, n, n + 1)['panels_read'] == 0


def test_change_row_interval():
    n = 1000
    a = np.tile(np.r_[np.linspace(-0.3, -0.1, n), -0.2, -0.25][:, None], (1, 4))
    b = np.zeros_like(a)
    r = X.change_row('fitted-dep0.01@flies', 'family', 'family@flies', 'megamat', a, b, n, n, n + 1)
    assert r['all_flies'] == pytest.approx(-0.2) and r['split'] == pytest.approx(-0.25)
    assert r['lo'] == pytest.approx(np.quantile(np.linspace(-0.3, -0.1, n), 0.05))
    assert r['hi'] < 0 and r['excludes_zero'] and r['share_below_zero'] == 1.0
    c = np.tile(np.r_[np.linspace(-0.1, 0.1, n), 0.0, 0.0][:, None], (1, 4))
    r2 = X.change_row('fitted-dep0.01@flies', 'family', 'family@flies', 'megamat', c, b, n, n, n + 1)
    assert not r2['excludes_zero'] and r2['share_below_zero'] == pytest.approx(0.5, abs=0.01)
    assert X.change_row('x', 'family', 'f', 'megamat', None, b, n, n, n + 1) is None


# ---------------------------------------------------------------------------
# the outcomes

def _tables(hold_share, fall_hi, mo_share, cmix_lo, f_shares, unread=0.0):
    # f_shares: per pulse (the fitted model's share of 'holds', the depletion's); at 0.5 s the depletion was read on
    # megamat alone, so its share of 'holds' is 0 and `unread` is its share of 'improves (held-out panels not all
    # read)' (its bound)
    hold = f'{X.HOLDING_ARM}@flies'
    sh = [dict(setting=hold, kind='e139', shares=json.dumps({'holds': hold_share, 'megamat only': 1 - hold_share})),
          dict(setting='fitted@flies', kind='e139', shares=json.dumps({'megamat only': mo_share,
                                                                         'holds': f_shares['flies'][0]}))]
    sh[0]['shares'] = json.dumps({'holds': f_shares['flies'][1] if hold_share is None else hold_share})
    sh += [dict(setting='fitted@0.5s', kind='e139', shares=json.dumps({'holds': f_shares['half'][0]})),
           dict(setting=f'{X.HOLDING_ARM}@0.5s', kind='e139',
                shares=json.dumps({'holds': 0.0, X.IMPROVES_UNREAD: unread}))]
    for r in sh:
        r['read_as'] = 'of record'
    ch = [dict(setting=hold, against='family', statistic='megamat', lo=fall_hi - 0.1, hi=fall_hi),
          dict(setting=hold, against='fitted', statistic='panel/mixtures/cmix/on', lo=cmix_lo, hi=cmix_lo + 0.05)]
    return pd.DataFrame(sh), pd.DataFrame(ch)


def test_outcome_letters():
    sh, ch = _tables(0.9, -0.1, 0.85, 0.01, dict(flies=(0.3, 0.9), half=(0.5, 0.0)), unread=0.1)
    o = X.outcome_letters(True, sh, ch)
    assert o['letter'] == 'a' and o['beside'] == ['d', 'e'] and o['fall_stands']
    assert o['f'][X.FLIES]['larger'] == 'fitted-dep0.01' and o['f'][X.HALF]['larger'] == 'fitted'
    sh, ch = _tables(0.6, -0.1, 0.5, -0.01, dict(flies=(0.3, 0.6), half=(0.2, 0.0)), unread=0.1)
    o = X.outcome_letters(True, sh, ch)
    assert o['letter'] == 'b' and o['beside'] == []
    sh, ch = _tables(0.6, 0.02, 0.5, -0.01, dict(flies=(0.7, 0.6), half=(0.5, 0.0)), unread=0.1)
    o = X.outcome_letters(True, sh, ch)
    assert o['letter'] == 'c' and o['beside'] == ['f'] and not o['f_near_tie']
    assert X.outcome_letters(False, sh, ch)['letter'] == 'z'
    # a tie of the two settings' shares at the flies' pulses is neither
    sh, ch = _tables(0.6, -0.1, 0.5, -0.01, dict(flies=(0.6, 0.6), half=(0.6, 0.0)), unread=0.1)
    o = X.outcome_letters(True, sh, ch)
    assert o['f'][X.FLIES]['larger'] == 'tie' and 'f' not in o['beside'] and o['f_near_tie']


def test_f_reads_a_bound_at_half_second():
    # at 0.5 s the fitted model is 'the larger' only where its share of 'holds' exceeds the depletion's bound
    sh, ch = _tables(0.6, -0.1, 0.5, -0.01, dict(flies=(0.7, 0.6), half=(0.5, 0.0)), unread=0.55)
    f = X.outcome_letters(True, sh, ch)['f']
    assert f[X.HALF]['larger'] == 'not read' and f[X.HALF]['bounds'] == {'fitted-dep0.01': pytest.approx(0.55)}
    assert not f['given']
    sh, ch = _tables(0.6, -0.1, 0.5, -0.01, dict(flies=(0.7, 0.6), half=(0.5, 0.0)), unread=0.5)
    assert X.outcome_letters(True, sh, ch)['f'][X.HALF]['larger'] == 'not read'      # a bound at the share
    sh, ch = _tables(0.6, -0.1, 0.5, -0.01, dict(flies=(0.7, 0.6), half=(0.5, 0.0)), unread=0.2)
    o = X.outcome_letters(True, sh, ch)
    assert o['f'][X.HALF]['larger'] == 'fitted' and o['f']['given'] and not o['f_near_tie']
    # a difference under the margin at either pulse is a near-tie
    sh, ch = _tables(0.6, -0.1, 0.5, -0.01, dict(flies=(0.64, 0.6), half=(0.5, 0.0)), unread=0.2)
    o = X.outcome_letters(True, sh, ch)
    assert o['f']['given'] and o['f_near_tie']
    sh, ch = _tables(0.6, -0.1, 0.5, -0.01, dict(flies=(0.7, 0.6), half=(0.5, 0.0)), unread=0.47)
    assert X.outcome_letters(True, sh, ch)['f_near_tie']


def test_letters_at_the_threshold_and_refused_outside_record():
    sh, ch = _tables(0.79, -0.1, 0.81, -0.01, dict(flies=(0.3, 0.79), half=(0.5, 0.0)), unread=0.1)
    o = X.outcome_letters(True, sh, ch)
    assert o['letter'] == 'b' and o['a_at_threshold'] and o['d_at_threshold'] and o['beside'] == ['d']
    sh, ch = _tables(0.81, -0.1, 0.5, -0.01, dict(flies=(0.3, 0.81), half=(0.5, 0.0)), unread=0.1)
    o = X.outcome_letters(True, sh, ch)
    assert o['letter'] == 'a' and o['a_at_threshold'] and not o['d_at_threshold']
    sh.loc[0, 'read_as'] = 'of record, not returned on the split'
    with pytest.raises(RuntimeError, match='letters read'):
        X.outcome_letters(True, sh, ch)


# ---------------------------------------------------------------------------
# the identities, the lock and the rulings

def _planted_rv2(values_all, values_held):
    """Two references (all the flies, the split of record): per setting its value at every stage."""
    names = set(values_all) | set(values_held)
    spec = {n: dict(stage=np.array([values_all[n], values_held[n]]),
                    **{st: np.array([values_all[n], values_held[n]]) for st in X.LOSS_STAGES}) for n in names}
    return _rv(spec, 2)


def test_identity_values_gate_as_ruled():
    rv2 = _planted_rv2({'family@flies': 1.0, 'x@flies': 0.9}, {'family@flies': 1.2, 'x@flies': 1.1})
    cols = dict(pn_dendrite=0.0, pn_bouton=0.0, kc_claw=0.0, kc_soma=0.0)

    def row(table, name, half, stage, st=None):
        return dict(table=table, setting=name, half=half, gates=False, stage=stage,
                    **{k: (stage if st is None else st) for k in cols})
    tab = pd.DataFrame([row('E178_additive_term_pulses', 'x@flies', 'all', 0.9 + 1e-6),
                        row('E175_flies_pulse_stages', 'family@flies', 'all', 1.0),
                        row('E175_flies_pulse_stages', 'x@flies', 'held', 1.1 - 0.03),
                        row('E175_flies_pulse_stages', 'family@flies', 'held', 1.2 - 0.03),
                        row('E177_bouton_depletion_pulses', 'family@flies', 'held', 1.2 - 0.019)])
    rows = {r['item']: r for r in X.identity_values(rv2, 0, 1, tab)}
    a = rows['E178_additive_term_pulses|x@flies|all|stage']
    assert a['gates'] and a['differ'] == 1 and a['tol'] == X.EXACT_TOL       # 1e-6 against all flies fails, any table
    assert rows['E178_additive_term_pulses|x@flies|all|kc_soma']['gates']
    assert rows['E175_flies_pulse_stages|family@flies|all|stage']['differ'] == 0
    b = rows['E175_flies_pulse_stages|x@flies|held|stage']
    assert not b['gates'] and b['differ'] == 1                                # beside at a setting that is no reference
    c = rows['E175_flies_pulse_stages|family@flies|held|stage']
    assert c['gates'] and c['differ'] == 1                                    # fails at a reference
    d = rows['E177_bouton_depletion_pulses|family@flies|held|stage']
    assert d['gates'] and d['differ'] == 0                                    # 0.019 passes
    assert not rows['E175_flies_pulse_stages|family@flies|held|kc_soma']['gates']


def test_t_means_reads_doubled_wirings_once():
    cols = ['stage', *X.LOSS_STAGES]
    x = pd.DataFrame([dict(wiring=w, **{c: float(i) for c in cols}) for i, w in enumerate(T)])
    m = X.t_means(x, cols)
    assert m['stage'] == pytest.approx(1.5)
    doubled = pd.concat([x, x.iloc[:2]], ignore_index=True)
    assert X.t_means(doubled, cols) == m
    bad = doubled.copy()
    bad.loc[len(bad) - 1, 'kc_soma'] += 1e-6
    with pytest.raises(RuntimeError, match='differ'):
        X.t_means(bad, cols, 'E176 calyx1000-a500t@flies held')
    assert X.t_means(x.iloc[:3], cols) is None
    assert X.t_means(pd.concat([x, pd.DataFrame([dict(wiring='real', **{c: 9.0 for c in cols})])]), cols) == m


def _plant_class_tables(tmp_path, monkeypatch):
    def put(exp, name, obj):
        p = tmp_path / exp / name
        p.parent.mkdir(parents=True, exist_ok=True)
        if name.endswith('.csv'):
            obj.to_csv(p, index=False)
        else:
            p.write_text(json.dumps(obj))
    put(X.E175, 'classes.json', dict(classes=dict(calyx1000=dict(fall_class='megamat only'),
                                                  fitted=dict(fall_class='megamat only'))))
    put(X.E177, 'step0_classes.csv', pd.DataFrame([
        dict(arm='family-dep0.01', status='read', cls='does not improve', change_T=-0.016, se=0.0149),
        dict(arm='family-dep0.03', status=X.HOLD_FAILS, cls='does not improve', change_T=-0.019, se=0.0149),
        dict(arm='family-ceil3', status='read', cls='does not improve', change_T=-0.014, se=0.0149),
        dict(arm='calyx1000-ceil3', status='read', cls="one stage at another's cost", change_T=-0.15, se=0.018)]))
    put(X.E177, 'classes.json', dict(
        classes=dict(flies={'fitted-dep0.01': dict(e139=dict(status='read', cls='holds'),
                                                   own_change={'mixtures/cmix/on': dict(status='read',
                                                                                        reading='further')})},
                     half={'fitted-dep0.01-p05': dict(e139=dict(status='read',
                                                                cls="strength at another view's cost"))}),
        slowed={}))
    put(X.E176, 'classes.json', dict(step2={'calyx1000-a500t': dict(status='read', stands=False)}))
    put(X.E136, 'measure_strength/classes.json', dict(classes=dict(A1=dict(cls='holds'))))
    put(X.E139, 'classes.json', dict(classes=dict(F_inhadd1000=dict(cls='megamat only'))))
    put(X.E174, 'classes.json', dict(classes={}, adds_to_fitted={}))
    put(X.E178, 'classes.json', dict(classes={}))
    monkeypatch.setattr(X, '_res', lambda e, *parts: tmp_path / e / '/'.join(parts))


def test_classes_of_record_gate_and_step0_descriptions(tmp_path, monkeypatch):
    _plant_class_tables(tmp_path, monkeypatch)
    rec = X.classes_of_record()
    assert sorted(k for k, v in rec.items() if v['gates']) == sorted(X.LETTER_CLASSES)
    desc = sorted(k[0] for k, v in rec.items() if v['description'])
    assert desc == sorted(f'{a}@flies' for a in X.STEP0_DESCRIPTIONS)
    assert all(rec[(f'{a}@flies', 'e139')]['source'] == X.STEP0_SOURCE for a in X.STEP0_DESCRIPTIONS)
    d3 = rec[('family-dep0.03@flies', 'e139')]
    assert d3['cls'] == X.HOLD_FAILS and not d3['description'] and 'failed holds' in d3['source']
    # the summary: a letter class that differs on the split is not exact; any other that differs leaves it exact
    def rows(differ_at):
        return [X._row('2_classes', f"{v['source']}|{n}|{k}", 'other' if (n, k) == differ_at else v['cls'], v['cls'],
                       0.0, v['gates']) for (n, k), v in rec.items()] + \
            [X._row('1_values', 'a', 1.0, 1.0, X.EXACT_TOL), X._row('3_e143', 'b', 0.5, 0.5, X.SHARE_TOL)]
    lock = dict(sha256='abc')
    assert not X.identity_summary(pd.DataFrame(rows(('fitted-dep0.01@0.5s', 'e139'))), lock)['exact']
    assert X.identity_summary(pd.DataFrame(rows(('calyx1000-ceil3@flies', 'e139'))), lock)['exact']
    assert X.identity_summary(pd.DataFrame(rows(('calyx1000-a500t@flies', 'stands_in'))), lock)['exact']


def test_shortcut_table_drifts_and_flags():
    def held(v):
        return dict(stage=v, **{st: v for st in X.LOSS_STAGES})
    ours = {'family@flies': held(1.21), 'fitted@flies': held(1.02), 'calyx1000-kk0-a500t@flies': held(1.30),
            'fitted-dep0.03@flies': held(1.024), 'family@0.5s': held(1.06)}
    ours['fitted-dep0.03@flies']['kc_soma'] = 1.10

    def row(table, name, half, v):
        return dict(table=table, setting=name, half=half, gates=True, stage=v, **{st: v for st in X.LOSS_STAGES})
    scored = pd.DataFrame([row(X.E175, 'family@flies', 'held', 1.19), row(X.E177, 'family@flies', 'held', 0.0),
                           row(X.E175, 'family@flies', 'all', 1.0), row(X.E175, 'fitted@flies', 'held', 1.01),
                           row(X.E176, 'calyx1000-kk0-a500t@flies', 'held', 1.334),
                           row(X.E177, 'fitted-dep0.03@flies', 'held', 1.002)])
    t = X.shortcut_table(ours, scored).set_index('setting')
    assert t.loc['family@flies', 'table'] == X.E175                     # the first table that holds it
    assert t.loc['family@flies', 'diff'] == pytest.approx(0.02)
    assert t.loc['family@flies', 'change_drift_family'] == pytest.approx(0.0)
    assert t.loc['fitted@flies', 'change_drift_fitted'] == pytest.approx(0.0)
    k = t.loc['calyx1000-kk0-a500t@flies']
    assert k['diff'] == pytest.approx(-0.034) and k['beyond_value'] and k['beyond_change']
    assert k['change_drift_family'] == pytest.approx(-0.054) and k['change_drift_fitted'] == pytest.approx(-0.044)
    f = t.loc['fitted-dep0.03@flies']
    assert f['beyond_value'] and not f['beyond_change'] and f['stage_largest'] == 'kc_soma'
    assert f['stage_largest_diff'] == pytest.approx(1.10 - 1.002)
    assert bool(t.loc['family@flies', 'all_flies_held']) and not bool(k['all_flies_held'])
    assert 'family@0.5s' not in t.index                                 # no held row in any table


def test_write_tables_sections(tmp_path, monkeypatch):
    monkeypatch.setitem(X.DIRS, 'results', tmp_path)
    n = 100
    held = np.array(['holds'] * 102, dtype=object)
    sh = pd.DataFrame([
        X.share_row('fitted-dep0.01@flies', 'e139', held, n, n, n + 1, dict(cls='holds', source='s')),
        X.share_row('calyx1000-ceil3@flies', 'e139', held, n, n, n + 1,
                    dict(cls='holds', source=X.STEP0_SOURCE, description=True)),
        X.share_row('calyx1000-a500t@flies', 'e139', held, n, n, n + 1)])
    ch = pd.DataFrame([dict(setting='fitted-dep0.01@flies', against='family', statistic='megamat', split=-0.2,
                            all_flies=-0.2, lo=-0.25, hi=-0.15, excludes_zero=True)])
    sc = pd.DataFrame([dict(setting='calyx1000-kk0-a500t@flies', table=X.E176, ours=1.3, theirs=1.334, diff=-0.034,
                            beyond_value=True, change_drift_family=-0.05, change_drift_fitted=-0.04,
                            beyond_change=True, stage_largest='kc_soma', stage_largest_diff=0.12,
                            all_flies_held=False)])
    cls = dict(outcome=dict(letter='b', beside=['e']))
    p = X.write_tables(cls, sh, ch, sc)
    txt = p.read_text()
    for head in ('## The classes of record through the flies', "## Step 0's classes",
                 '## The classes not of record', "## The shortcut's check", "## Megamat's stage error"):
        assert head in txt
    assert X.SHARE_LINE in txt and 'Outcome: b (beside: e)' in txt and 'calyx1000-kk0-a500t@flies' in txt


def test_row_and_identity_summary():
    r = X._row('1_values', 'a', 1.0, 1.015, 0.02)
    assert r['differ'] == 0 and r['diff'] == pytest.approx(0.015)
    assert X._row('1_values', 'a', 1.0, 1.03, 0.02)['differ'] == 1
    assert X._row('2_classes', 'b', 'holds', 'holds', 0.0)['differ'] == 0
    assert X._row('2_classes', 'b', 'holds', 'megamat only', 0.0)['differ'] == 1
    assert X._row('1_values', 'c', np.nan, np.nan, 0.02)['differ'] == 0
    rows = [X._row('1_values', 'a', 1.0, 1.0, 0.02), X._row('2_classes', 'b', 'x', 'y', 0.0, gates=False),
            X._row('3_e143', 'c', 0.5, 0.5, 0.005)]
    s = X.identity_summary(pd.DataFrame(rows), dict(sha256='abc'))
    assert s['complete'] and s['exact'] and len(s['differ_beside']) == 1
    rows.append(X._row('3_e143', 'd', 0.5, 0.52, 0.005))
    s = X.identity_summary(pd.DataFrame(rows), dict(sha256='abc'))
    assert s['complete'] and not s['exact'] and s['failed'][0]['item'] == 'd'
    s = X.identity_summary(pd.DataFrame(rows[:2]), dict(sha256='abc'))
    assert not s['complete'] and not s['exact']


def _lock_of_constants():
    return dict(settings=[dict(name=n) for n in X.setting_names()], t_wirings=list(T),
                seeds=dict(boot=X.BOOT_SEED, n_boot=X.N_BOOT),
                thresholds=dict(class_share=X.CLASS_SHARE, near_tie_share=X.NEAR_TIE_SHARE, check_tol=X.CHECK_TOL,
                                share_tol=X.SHARE_TOL, ci=list(X.CI)),
                definitions=dict(bars=dict(improve_se=X.IMPROVE_SE, adds=X.ADDS_BAR, stands_in=X.STANDS_IN_BAR)),
                open_points=[dict(p) for p in X.OPEN_POINTS])


def test_lock_constants_and_sha():
    lk = json.loads(json.dumps(_lock_of_constants()))
    X.check_lock_constants(lk)
    bad = dict(lk, seeds=dict(boot=1, n_boot=X.N_BOOT))
    with pytest.raises(ValueError, match='seeds'):
        X.check_lock_constants(bad)
    with pytest.raises(ValueError, match='open points'):
        X.check_lock_constants(dict(lk, open_points=lk['open_points'][:-1]))
    rec = dict(lk, time='t1', host='h1')
    assert X._lock_sha(rec) == X._lock_sha(dict(rec, time='t2', host='h2', sha256='x'))
    assert X._lock_sha(rec) != X._lock_sha(dict(rec, t_wirings=['P3']))


def test_check_rulings():
    lock = dict(sha256='abc')
    pts = {p['id']: 'stands' for p in X.OPEN_POINTS}
    X.check_rulings(dict(lock_sha256='abc', planner='a planner', points=pts), lock)
    with pytest.raises(PermissionError, match='another lock'):
        X.check_rulings(dict(lock_sha256='abd', planner='a planner', points=pts), lock)
    with pytest.raises(PermissionError, match='missing'):
        X.check_rulings(dict(lock_sha256='abc', planner='a planner', points=dict(pts, names='')), lock)
    with pytest.raises(PermissionError, match='others'):
        X.check_rulings(dict(lock_sha256='abc', planner='a planner', points=dict(pts, extra='x')), lock)
    with pytest.raises(PermissionError, match='planner'):
        X.check_rulings(dict(lock_sha256='abc', planner=' ', points=pts), lock)


def test_require_rulings_refuses_before_a_record(tmp_path):
    with pytest.raises(PermissionError, match='no rulings'):
        X.require_rulings(dict(sha256='abc'), copy=tmp_path / 'E182_rulings.json', shared=tmp_path / 'rulings.json')


def test_code_state(tmp_path):
    (tmp_path / 'a.py').write_text('x = 1\n')
    (tmp_path / 'b.py').write_text('y = 2\n')
    s1 = X.code_state(['a.py', 'b.py'], tmp_path)
    assert set(s1['files']) == {'a.py', 'b.py'}
    assert X.code_state(['a.py', 'b.py'], tmp_path)['digest'] == s1['digest']
    assert X.code_state(['b.py', 'a.py'], tmp_path)['digest'] != s1['digest']
    (tmp_path / 'a.py').write_text('x = 2\n')
    assert X.code_state(['a.py', 'b.py'], tmp_path)['digest'] != s1['digest']


def test_run_entry_digest():
    class Run:
        tag, source = 't', 'E134:step3'
        files = [dict(path='/x/d/t_run.json', sha256='1'), dict(path='/x/d/t_on_pn_win.parquet', sha256='2')]
    e = X.run_entry(Run())
    assert e['files'] == {'t_run.json': '1', 't_on_pn_win.parquet': '2'} and len(e['digest']) == 64
    Run.files = list(reversed(Run.files))
    assert X.run_entry(Run())['digest'] == e['digest']


def test_reference_weights_on_planted_flies(monkeypatch):
    flies = {M.megamat_key(s): [f'f{i}' for i in range(n)] for s, n in zip(X.LOSS_STAGES, (7, 5, 4, 4))}
    flies.update({k: [f'g{i}' for i in range(n)] for k, n in zip(X.PANEL_KEYS, (20, 4, 11, 8, 7))})
    lock = dict(recordings={k: dict(flies=v) for k, v in flies.items()})
    draws = M.resamples(lock, 6, 0)
    W, nb, sp = X.reference_weights(lock, draws)
    assert (nb, sp) == (6, 7)
    for k, w in W.items():
        n = len(flies[k])
        assert w.shape == (8, n) and np.allclose(w.sum(axis=1), 1.0)
        assert np.allclose(w[6], 1.0 / n)
    for st in X.LOSS_STAGES:
        k = M.megamat_key(st)
        held = M.e136_split(len(flies[k]))[1]
        assert np.flatnonzero(W[k][7]).tolist() == sorted(held)
    assert np.allclose(W['apl16/apl16/on'][7], W['apl16/apl16/on'][6])
    W2, nb2, sp2 = X.reference_weights(lock, None)
    assert (nb2, sp2) == (0, 1) and W2['kc_soma/megamat/on'].shape[0] == 2
