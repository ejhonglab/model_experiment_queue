"""Tests of experiments/E203_guard_readings.py (E203, what the held-out panels' costs at megamat's falls rest on) on
planted values: the candidates and their loaders, the classes of record and the control mixtures' role in them, the
settings filter and its limit, the inventory's completeness and duplicates, the readings' names, the spreads, "worse",
"returns", "turns" and the near-tie, "firmly" at 0.8, the order of the settings, the resampled classes, the identities
and the stop rule, the leads' entry arithmetic, the letters and the lock's checks. No shared data and no saved run is
read."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E203_guard_readings as E
from experiments import E137_heldout_readings as R137
from experiments import E143_megamat_fly_sampling as M

T = E.T_WIRINGS
A8 = E.ALL_WIRINGS
D3 = E.DEPLETION_003


def wv(x):
    """A per-wiring dict: a number on every wiring, or a dict of the T wirings' and the others' values."""
    if isinstance(x, dict):
        return {w: (x['T'] if w in T else x['S']) for w in A8}
    return {w: float(x) for w in A8}


# ---------------------------------------------------------------------------
# the readings, the candidates and the constants

def test_readings_are_e137s():
    assert set(E.READINGS) == set(R137.READINGS)
    assert E.READING_UNITS == {r: R137.PRIMARY_UNITS[r] for r in E.READINGS}
    assert E.READING_OF_RECORD == 'as_uploaded' and E.READING_UNITS[E.READING_OF_RECORD] == 'z'
    assert E.READING_MEGAMAT == 'components_first_block' and E.READING_UNITS[E.READING_MEGAMAT] == 'noise'
    assert set(E.READINGS_BESIDE) == {'first_presentations', 'components_second_block', 'components_both_blocks'}


def test_constants():
    assert E.CLASS_SHARE == 0.8 and E.ORDER_LEVEL == 0.8 and E.MAX_SETTINGS == 30
    assert E.IDENTITY_TOL == 0.0005 and E.E201_SHARE_TOL == 0.005
    assert E.E201_SHARES == {'BK-a3141-g1-dep0.01@flies': 0.945, 'BK-a3141-g1-dep0.03@flies': 0.872,
                             'BK-a3141-g1-a500t@flies': 1.0}
    assert set(E.E137_FAMILY) <= set(E.READINGS)
    assert T == ('P3', 'P4', 'M2', 'M3') and len(A8) == 8 and set(T) <= set(A8)
    assert len(E.APL16_MATCHED_ODORS) == 13 and not set(E.APL16_MATCHED_ODORS) & set(E.APL16_UNMATCHED)
    assert set(E.CMIX_COMPONENTS) | set(E.CMIX_DILUTIONS) == {'ms', 'va', 'fur', '2h', '1o3ol', 'cmix0', 'cmix-1',
                                                               'cmix-2'}
    assert set(E.OUTCOMES) == set(E.OUTCOME_ORDER) | set(E.BESIDE_OUTCOMES)
    ids = [p['id'] for p in E.OPEN_POINTS]
    assert len(ids) == len(set(ids))
    for p in E.OPEN_POINTS:
        assert p['point'] and p['options'] and p['draft'] and p['means']


def test_candidates():
    names = [s.name for s in E.CANDIDATES]
    assert len(names) == len(set(names))
    for s in E.CANDIDATES:
        assert s.name.endswith('@' + E.SUFFIX[s.pulse])
        assert s.loader in ('e201', 'e182', 'e136', 'E192', 'E193', 'E195')
        if s.record[0]:
            assert s.record[0] in E.CLASS_FILES
    from experiments import E201_pulse_falls_fly_sampling as Y
    from experiments import E182_pulse_classes_fly_sampling as X
    for s in E.CANDIDATES:
        if s.loader == 'e201':
            assert s.name in Y.SETTING_BY_NAME
        if s.loader == 'e182':
            assert s.name in X.SETTING_BY_NAME and X.SETTING_BY_NAME[s.name].arm == s.arm
    for n in E.REFERENCE_NAMES + E.SETTINGS_3141 + (D3,) + tuple(E.E201_SHARES):
        assert n in E.CANDIDATE_BY_NAME
    assert [s.name for s in E.settings_at_3141()] == list(E.SETTINGS_3141)


def test_setting_keeps_the_stubs_fields():
    """Parts A and V were built on the stub's Setting (name, pulse, source, arm, loader, role, ...): keyword calls
    still work, and the lock's settings detail fills the role and class."""
    s = E.Setting(name='X@flies', pulse=E.FLIES, source='E181', arm='X', loader='e175', role='pays')
    assert s.role == 'pays' and s.record == ('', '') and s.cls == ''
    lock = dict(settings=[D3], settings_detail=[dict(name=D3, role=E.PAYS, cls='megamat only')])
    got = {x.name: x for x in E.settings_at_3141(lock)}
    assert got[D3].role == E.PAYS and got[D3].cls == 'megamat only' and got[D3].source_file.endswith('score.json') is False
    assert got[D3].record == E.CANDIDATE_BY_NAME[D3].record and got[E.SETTINGS_3141[0]].role == ''
    assert [x.name for x in E.settings_from_lock(lock)] == [D3]
    with pytest.raises(KeyError):
        E.setting_by_name('family@flies', lock)


# ---------------------------------------------------------------------------
# the classes of record

def _e136_rec(cls, worse=None, complete=True, panel_worse=()):
    return dict(cls=cls, panel_worse=list(panel_worse), reasons=[],
                panels={E.CMIX_KEY: dict(complete=complete, change=0.05, spread=0.027, worse_than_spread=worse)})


def test_class_record_and_role():
    docs = {
        'E181': dict(classes=dict(flies={
            'pays': dict(e139=_e136_rec('megamat only', True, panel_worse=[E.CMIX_KEY])),
            'holds': dict(e139=_e136_rec('holds', False)),
            'other': dict(e139=_e136_rec('megamat only', False, panel_worse=['validation2/validation2/on'])),
            'unread': dict(e139=_e136_rec('holds', None, complete=False))})),
        'E136': dict(classes=dict(A0=_e136_rec('no class', True, panel_worse=[E.CMIX_KEY]))),
        'E176': dict(step2=dict(x=dict(stands=False, panel_worse=[E.CMIX_KEY], panels={}))),
        'E192': dict(letters=dict(pairs=['B at F'], near_ties=['B at F: mixtures/cmix/on lower',
                                                               'B at F: apl16/apl16/on worse'])),
        'E193': dict(points=[dict(name='p', e139_class='does not improve', pays_on=[], near_ties=['x'],
                                  panel_classes_all8=dict(pays_on=[], near_ties=['mixtures/cmix/on worse']))]),
        'E195': dict(finals={'A1-Sb': dict(cls='stands in', panels_pay_on=[E.CMIX_KEY], near_ties=[],
                                           panel_changes={E.CMIX_KEY: dict(change=0.03)})}),
    }

    def s(src, key, pulse=E.FLIES):
        return E.Setting("x@flies", pulse, src, "x", "e182", record=(src, key))

    r = E.class_record(s('E181', 'classes/flies/pays/e139'), docs)
    assert r['found'] and r['cls'] == 'megamat only' and E.cmix_role(r) == E.PAYS
    assert E.cmix_role(E.class_record(s('E181', 'classes/flies/holds/e139'), docs)) == E.KEPT
    assert E.cmix_role(E.class_record(s('E181', 'classes/flies/other/e139'), docs)) is None
    assert E.cmix_role(E.class_record(s('E181', 'classes/flies/unread/e139'), docs)) is None
    assert E.class_record(s('E181', 'classes/flies/absent/e139'), docs)['found'] is False
    r = E.class_record(s('E136', 'classes/A0'), docs)
    assert E.cmix_role(r) == E.PAYS and E.is_no_class(r)
    r = E.class_record(s('E176', 'step2/x'), docs)
    assert r['cls'] == 'does not stand in' and E.cmix_role(r) == E.PAYS and r['reference'] == 'fitted'
    r = E.class_record(s('E192', 'B at F'), docs)
    assert r['near_ties'] == ['B at F: mixtures/cmix/on lower'] and E.cmix_role(r) == E.NEAR_TIE_ROLE
    r = E.class_record(s('E193', 'p'), docs)
    assert E.cmix_role(r) == E.NEAR_TIE_ROLE and r['cls'] == 'does not improve'
    r = E.class_record(s('E195', 'A1-Sb'), docs)
    assert E.cmix_role(r) == E.PAYS and r['cls'] == 'stands in'
    assert E.class_record(E.Setting("f@flies", E.FLIES, "E175", "f", "e182"), docs) is None
    assert E.cmix_role(None) is None


# ---------------------------------------------------------------------------
# step 0: the inventory and the filter

def _entry(pulse_s, digest, n=8):
    return dict(digest=digest, pulse_s=pulse_s, cmix_stimuli=n)


def test_complete():
    inv = {w: _entry(3.0, w) for w in A8}
    assert E.complete(inv, E.FLIES) == (True, [])
    ok, bad = E.complete({**inv, 'P3': dict(missing=True)}, E.FLIES)
    assert not ok and bad == ['P3: not saved']
    ok, bad = E.complete({w: _entry(0.5, w) for w in A8}, E.FLIES)
    assert not ok and len(bad) == 8
    assert E.complete({w: _entry(0.5, w) for w in A8}, E.HALF)[0]
    assert not E.complete({**inv, 'M3': _entry(3.0, 'M3', n=5)}, E.FLIES)[0]
    assert not E.complete({w: inv[w] for w in A8[:7]}, E.FLIES)[0]


def test_duplicates():
    a, b, c = E.CANDIDATES[0].name, E.CANDIDATES[1].name, E.CANDIDATES[2].name
    inv = {a: {w: dict(digest=f'x{w}') for w in A8}, b: {w: dict(digest=f'x{w}') for w in A8},
           c: {w: dict(digest=f'y{w}') for w in A8}}
    assert E.duplicates(inv) == {b: a}
    inv[c]['P3'] = dict(missing=True)
    assert E.duplicates(inv) == {b: a}


def _rows(spec):
    base = dict(role=None, runs_complete=True, duplicate_of='', no_class=False, cmix_near_ties='', cls='megamat only')
    rows = [dict(base, name=n) for n in E.REFERENCE_NAMES]
    rows += [dict(base, name=n, **kw) for n, kw in spec.items()]
    return pd.DataFrame(rows)


def test_select_settings():
    d1, d3 = 'BK-a3141-g1-dep0.01@flies', D3
    nt = 'F-E190f-aplbouton-s2-free-x0p5@0.5s'
    rows = _rows({d3: dict(role=E.PAYS), d1: dict(role=E.PAYS, runs_complete=False),
                  'A0@0.5s': dict(role=E.PAYS, no_class=True, cls='no class'),
                  'F-a3141-g1@0.5s': dict(role=E.PAYS, duplicate_of='F_inhadd3141@0.5s'),
                  'F_inhadd3141@0.5s': dict(role=E.PAYS, cls="one stage at another's cost"),
                  nt: dict(role=E.NEAR_TIE_ROLE, cmix_near_ties='B at F: mixtures/cmix/on lower'),
                  'calyx1000@flies': dict(role=None)})
    s = E.select_settings(rows)
    assert s[:2] == ['family@flies', 'fitted@flies'] and set(E.REFERENCE_NAMES) <= set(s)
    assert d3 in s and d1 not in s and 'A0@0.5s' not in s and 'F-a3141-g1@0.5s' not in s
    assert 'F_inhadd3141@0.5s' in s and nt in s and 'calyx1000@flies' not in s
    assert all(E.CANDIDATE_BY_NAME[n].pulse == E.FLIES for n in s[:s.index('family@0.5s')])
    assert 'A0@0.5s' in E.select_settings(rows, no_class=True)
    assert nt not in E.select_settings(rows, near_tie_lower=False)
    assert 'F_inhadd3141@0.5s' not in E.select_settings(rows, decided_only=True)
    fc = E.filter_counts(rows)
    assert fc['settings_filter (i), the draft']['n'] == len(s)
    assert fc["settings_filter (ii): 'no class' kept"]['adds'] == ['A0@0.5s']
    assert E.within_limit(['x'] * 30) and not E.within_limit(['x'] * 31)


def test_candidate_rows_pure():
    docs = {'E181': dict(classes=dict(flies={'BK-a3141-g1-dep0.03': dict(
        e139=_e136_rec('megamat only', True, panel_worse=[E.CMIX_KEY]))}))}
    inv = {D3: {w: _entry(3.0, w) for w in A8}}
    rows = E.candidate_rows(docs, inv).set_index('name')
    assert rows.loc[D3, 'role'] == E.PAYS and bool(rows.loc[D3, 'runs_complete'])
    assert bool(rows.loc['family@flies', 'is_reference']) and not bool(rows.loc['family@flies', 'runs_complete'])


def test_survey_roles_and_mixture_settings(tmp_path):
    doc = dict(classes=dict(a=_e136_rec('megamat only', True, panel_worse=[E.CMIX_KEY]),
                            b=_e136_rec('holds', False), c=_e136_rec('megamat only', False),
                            d=dict(cls='holds', note='no panels here')),
               other=[dict(x=_e136_rec('no class', True, panel_worse=[E.CMIX_KEY]))])
    r = E.survey_roles(doc)
    assert r == {'classes/a': dict(cls='megamat only', role=E.PAYS), 'classes/b': dict(cls='holds', role=E.KEPT),
                 'other/0/x': dict(cls='no class', role=E.PAYS)}
    for w in A8:
        (tmp_path / f'arm_mixtures_{w}_run.json').write_text('{}')
    (tmp_path / 'read').mkdir()
    for w in A8[:5]:
        (tmp_path / 'read' / f'b_mixtures_{w}_run.json').write_text('{}')
    (tmp_path / 'read' / 'c_megamat_P3_run.json').write_text('{}')
    ms = E.mixture_settings(tmp_path)
    assert ms == {'arm_mixtures': sorted(A8), 'read/b_mixtures': sorted(A8[:5])}


# ---------------------------------------------------------------------------
# the classes on planted numbers

def test_spread_and_compare():
    fam = {w: float(i) for i, w in enumerate(A8)}
    assert E.spread_of(fam) == pytest.approx(np.std(np.arange(8.0), ddof=1))
    assert np.isnan(E.spread_of({**fam, 'P3': np.nan}))
    c = E.compare(wv(1.0), wv(0.5), T)
    assert c['change'] == pytest.approx(0.5) and set(c['changes']) == set(T)
    assert E.compare({w: 1.0 for w in T[:3]}, wv(0.5), T) is None


def test_worse_needs_t_and_all_eight():
    fam = wv(0.8)
    assert E.is_worse(wv(0.9), fam, 0.05)
    assert not E.is_worse(wv(0.84), fam, 0.05)
    # worse on T only: the eight wirings' mean is pulled under the spread
    assert not E.is_worse(wv(dict(T=0.9, S=0.8)), fam, 0.06)
    # worse on the eight but not on T
    assert not E.is_worse(wv(dict(T=0.82, S=1.0)), fam, 0.05)
    assert not E.is_worse(wv(0.9), fam, np.nan)
    assert E.is_above(wv(0.81), fam) and E.is_above(wv(dict(T=0.79, S=0.9)), fam)
    assert not E.is_above(wv(0.8), fam) and not E.is_above(wv(0.7), fam)


def test_class_pair():
    assert E.class_pair(True, True, True) == E.RETURNS
    assert E.class_pair(True, False, False) == E.TURNS
    assert E.class_pair(True, False, True) == E.NEAR_TIE
    assert E.class_pair(False, False, True) == E.NOT_PAYING
    assert E.class_pair(False, True, True) == E.TURNS
    # a setting kept by a hold (OPEN_POINTS holds_turn (i))
    assert E.class_pair(False, False, True, kept=True) == E.RETURNS
    assert E.class_pair(False, True, True, kept=True) == E.TURNS


def test_firmly_at_08():
    assert E.firmly(0.8) and E.firmly(1.0)
    assert not E.firmly(0.799) and not E.firmly(np.nan)


def test_order_alike():
    a = {f's{i}': float(i) for i in range(6)}
    assert E.order_alike(a, a) == (pytest.approx(1.0), True)
    rho, ok = E.order_alike(a, {k: -v for k, v in a.items()})
    assert rho == pytest.approx(-1.0) and not ok
    b = dict(a, s0=2.5)          # one swap: rho 0.886
    rho, ok = E.order_alike(a, b)
    assert 0.8 <= rho < 1 and ok
    assert E.order_alike({'a': 1.0, 'b': 2.0}, {'a': 1.0, 'b': 2.0}) == (pytest.approx(np.nan, nan_ok=True), False)


def test_classes_on_resamples():
    fam = np.full((5, 8), 0.8)
    arm = np.full((5, 8), 0.8)
    arm[0] += 0.1                       # worse on T and on the eight
    arm[1, [A8.index(w) for w in T]] += 0.1   # worse on T only (0.05 over the eight)
    arm[2] += 0.01                      # above, within the spread
    wa = E.worse_on_resamples(arm, fam, 0.06)
    assert list(wa) == [True, False, False, False, False]
    wt = E.worse_on_resamples(arm, fam, 0.06, on_all=False)
    assert list(wt) == [True, True, False, False, False]
    ab = E.above_on_resamples(arm, fam)
    assert list(ab) == [True, True, True, False, False]
    cls = E.classes_on_resamples(np.ones(5, bool), wa, ab)
    assert list(cls) == [E.RETURNS, E.NEAR_TIE, E.NEAR_TIE, E.TURNS, E.TURNS]
    assert E.share_of(cls, E.TURNS) == pytest.approx(0.4)
    assert not E.firmly(E.share_of(cls, E.RETURNS))


def test_resampled_errors_on_a_planted_side():
    """E143's arithmetic through this module's Side: with all the flies weighted alike, a wiring's error is the RMS of
    its parts' RMS deviations from the flies' mean in one-fly units."""
    from kcq import population_fit as P
    flies = ['f1', 'f2', 'f3', 'f4']
    ent = ['a', 'b', 'c']
    rng = np.random.default_rng(1)
    parts = {q: pd.DataFrame(rng.normal(1, 0.2, (4, 3)), index=flies, columns=ent) for q in P.STRENGTH_PARTS}
    ref = SimpleNamespace(parts=parts, one_fly={q: 0.5 for q in parts})
    views = {('s', w): {q: pd.Series(rng.normal(1, 0.3, 3), index=ent) for q in parts} for w in A8}
    sd = E.side_of(ref, views, flies)
    W = np.vstack([M.boot_weights(4, np.array([[0, 0, 1, 2], [3, 3, 3, 3]])), np.full((1, 4), 0.25)])
    err = M.side_errors(sd, W, ('strength',))
    i = sd.rows.get_loc(('s', 'P3'))

    def want(mean_of):
        pe = [np.sqrt(np.mean((views[('s', 'P3')][q].to_numpy() - mean_of(parts[q])) ** 2)) / 0.5 for q in parts]
        return np.sqrt(np.mean(np.square(pe)))

    assert err[-1, i] == pytest.approx(want(lambda d: d.mean().to_numpy()))
    assert err[1, i] == pytest.approx(want(lambda d: d.loc['f4'].to_numpy()))
    assert err[0, i] == pytest.approx(want(lambda d: (2 * d.loc['f1'] + d.loc['f2'] + d.loc['f3']).to_numpy() / 4))
    with pytest.raises(ValueError):
        E.side_of(ref, views, ['f1', 'f2', 'f3', 'x'])


# ---------------------------------------------------------------------------
# the identities, the stop rule and the letters

def test_identity_rows_and_stop_rule():
    rows = E.identity_rows({'a': {'P3': 0.8003}}, {'a': {'P3': 0.8}}, E.IDENTITY_TOL, 'x')
    assert rows[0]['passed']
    rows = E.identity_rows({'a': {'P3': 0.8006}}, {'a': {'P3': 0.8}}, E.IDENTITY_TOL, 'x')
    assert not rows[0]['passed']
    rows = E.identity_rows({}, {'a': {'P3': 0.8}}, E.IDENTITY_TOL, 'x')
    assert not rows[0]['passed']
    assert E.outcome_letters(False, None, None) == dict(first='z', beside={})


def _m(classes, alike=True, near=()):
    rows = []
    for nm, (role, cls) in classes.items():
        rows.append(dict(setting=nm, reading=E.READING_MEGAMAT, role=role, cls=cls, is_reference=False,
                         spread_uploaded=0.027))
        rows.append(dict(setting=nm, reading='components_second_block', role=role, cls=E.NEAR_TIE, is_reference=False,
                         spread_uploaded=0.027))
    return pd.DataFrame(rows), dict(alike=alike)


def test_outcome_letters():
    d1, acc = E.OUTCOME_E_SETTINGS
    m, o = _m({D3: (E.PAYS, E.RETURNS), d1: (E.PAYS, E.RETURNS), 'fitted-dep0.01@flies': (E.KEPT, E.RETURNS)})
    assert E.outcome_letters(True, m, o)['first'] == 'a'
    m, o = _m({D3: (E.PAYS, E.RETURNS)}, alike=False)
    assert E.outcome_letters(True, m, o)['first'] == 'c'
    m, o = _m({D3: (E.PAYS, E.TURNS), d1: (E.PAYS, E.TURNS)})
    r = E.outcome_letters(True, m, o)
    assert r['first'] == 'b' and r['beside']['e'] and not r['beside']['h']
    m, o = _m({D3: (E.PAYS, E.NEAR_TIE), 'B_inhadd314@0.5s': (E.PAYS, E.TURNS)})
    r = E.outcome_letters(True, m, o)
    assert r['first'] == 'c' and r['beside']['h'] and r['near_ties'] == [D3]
    e = pd.DataFrame(dict(setting=[D3, D3], reading=[E.READING_OF_RECORD] * 2, stimulus=['1o3ol', 'ms'],
                          change=[0.08, 0.08], change_at_family=[0.02, 0.07], fall=[0.06, 0.01]))
    assert E.outcome_letters(True, m, o, e)['beside']['d']
    e['change_at_family'] = [0.05, 0.07]
    assert not E.outcome_letters(True, m, o, e)['beside']['d']


def test_other_panel_letters():
    assert E.other_panel_letters(None) == dict(f=None, g=None)
    rows = []
    for part, panel, err, worse in (('A', 'apl16', 1.10, True), ('V', 'validation2', 1.2, True)):
        for w in A8:
            rows.append(dict(part=part, setting=D3, pulse=E.FLIES, panel=panel, condition='on', odors='matched',
                             wiring=w, error=err, family_error=1.0, change=err - 1.0, spread=0.05,
                             of_record_worse=worse))
    out = E.other_panel_letters(pd.DataFrame(rows))
    assert out == dict(f=False, g=False)
    rows = [dict(r, error=1.01) if r['part'] == 'A' else r for r in rows]
    assert E.other_panel_letters(pd.DataFrame(rows)) == dict(f=True, g=False)
    assert set(E.OTHER_PANEL_COLUMNS) == set(rows[0])


# ---------------------------------------------------------------------------
# the leads' arithmetic

def test_entry_costs():
    from kcq import population_fit as P
    ent = ['ms', 'va', '1o3ol']
    mean = {q: pd.Series([1.0, 1.0, 1.0], index=ent) for q in P.STRENGTH_PARTS}
    ref = SimpleNamespace(parts={q: None for q in P.STRENGTH_PARTS}, mean=mean,
                          one_fly={q: 1.0 for q in P.STRENGTH_PARTS})
    fam = {w: {q: pd.Series([1.0, 1.0, 1.2], index=ent) for q in P.STRENGTH_PARTS} for w in T}
    arm = {w: {q: pd.Series([1.0, 1.0, 1.8], index=ent) for q in P.STRENGTH_PARTS} for w in T}
    ec = E.entry_costs(arm, fam, ref).set_index('stimulus')
    want = np.sqrt(0.8 ** 2 / 3) - np.sqrt(0.2 ** 2 / 3)
    assert ec['change'].iloc[0] == pytest.approx(want)
    # 1o3ol's entries at the family's values take the whole change; the others none
    assert ec.loc['1o3ol', 'change_at_family'] == pytest.approx(0.0, abs=1e-12)
    assert ec.loc['1o3ol', 'fall'] == pytest.approx(want)
    assert ec.loc['ms', 'fall'] == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------------------
# the lock's checks

def _lock():
    return dict(readings=list(E.READINGS), reading_units=dict(E.READING_UNITS), t_wirings=list(T),
                all_wirings=list(A8),
                thresholds=dict(class_share=E.CLASS_SHARE, order_level=E.ORDER_LEVEL, identity_tol=E.IDENTITY_TOL,
                                e201_share_tol=E.E201_SHARE_TOL, e137_tol=E.E137_TOL, max_settings=E.MAX_SETTINGS),
                seeds=dict(n_boot=E.N_BOOT, boot_seed=E.BOOT_SEED),
                step_i=dict(e201_shares=dict(E.E201_SHARES), e137_family=dict(E.E137_FAMILY)),
                open_points=[dict(id=p['id']) for p in E.OPEN_POINTS], settings=list(E.REFERENCE_NAMES))


def test_lock_constants():
    E.check_lock_constants(_lock())
    for change in (dict(readings=['as_uploaded']), dict(t_wirings=['P3']),
                   dict(thresholds=dict(_lock()['thresholds'], class_share=0.75)),
                   dict(step_i=dict(e201_shares={}, e137_family=dict(E.E137_FAMILY))),
                   dict(open_points=[]), dict(settings=['nonesuch@flies']), dict(seeds=dict(n_boot=10, boot_seed=0))):
        with pytest.raises(ValueError):
            E.check_lock_constants({**_lock(), **change})


def test_lock_sha():
    a = dict(x=1, time='t1', host='h1')
    b = dict(x=1, time='t2', host='h2', sha256='zzz')
    assert E.lock_sha(a) == E.lock_sha(b)
    assert E.lock_sha(a) != E.lock_sha(dict(x=2))


def test_stats_before_lock(tmp_path, monkeypatch):
    monkeypatch.setitem(E.DIRS, 'results', tmp_path)
    assert E.stats_written() == []
    (tmp_path / 'part_m.csv').write_text('x\n')
    assert E.stats_written() and str(tmp_path / 'part_m.csv') in E.stats_written()
    with pytest.raises(PermissionError):
        E.make_lock(log=lambda *a: None)
