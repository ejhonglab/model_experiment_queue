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
    assert set(E.E137_NAME.values()) == set(R137.READINGS) and set(E.E137_NAME) == set(E.READINGS)
    assert E.READING_UNITS == {r: R137.PRIMARY_UNITS[E.E137_NAME[r]] for r in E.READINGS}
    assert E.READING_OF_RECORD == 'as_uploaded' and E.READING_UNITS[E.READING_OF_RECORD] == 'z'
    assert E.READING_MEGAMAT == 'components_first_block' and E.READING_UNITS[E.READING_MEGAMAT] == 'noise'
    # the rulings, 6: E137's own as-uploaded reading with the trial noise, beside
    assert E.READING_UPLOADED_NOISE in E.READINGS_BESIDE and E.E137_NAME[E.READING_UPLOADED_NOISE] == 'as_uploaded'
    assert set(E.READINGS_BESIDE) == {'as_uploaded_noise', 'first_presentations', 'components_second_block',
                                      'components_both_blocks'}
    assert E.GUARD_READINGS == (E.READING_OF_RECORD, E.READING_MEGAMAT)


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
    assert len(ids) == len(set(ids)) == 22
    for p in E.OPEN_POINTS:
        assert p['point'] and p['options'] and p['draft'] and p['means']
    # the rulings: one per open point; 12 as drafted, 6 with an addition, 4 differ (the rulings' count)
    assert set(E.RULINGS) == set(ids)
    rp = E.ruled_open_points()
    assert [p['id'] for p in rp] == ids and all(p['ruling'] and p['ruling_text'] for p in rp)
    assert sum('differs' in v[0] for v in E.RULINGS.values()) == 4
    assert E.RULINGS['near_tie_direction'][0].startswith('(ii)') and E.RULINGS['reference_class'][0].startswith('(ii)')
    assert E.RULINGS['order_statistic'][0].startswith('(ii)') and E.RULINGS['guard_view'][0].startswith('(ii)')
    assert '21:47' in E.RULINGS_PLANNER and '21:50' not in E.WITH_RULINGS_BLOCK and '21:47' in E.WITH_RULINGS_BLOCK
    assert E.WITH_RULINGS_BLOCK.startswith('*Definitions and outcomes under the rulings*')
    # the settings as ruled
    assert len(E.RULED_SETTINGS) == len(set(E.RULED_SETTINGS)) == 29
    assert set(E.RULED_SETTINGS) <= set(E.CANDIDATE_BY_NAME)
    assert sum(E.CANDIDATE_BY_NAME[n].pulse == E.FLIES for n in E.RULED_SETTINGS) == 14
    assert set(E.RULED_FITTED_REFERENCE) <= set(E.RULED_SETTINGS) and len(E.RULED_FITTED_REFERENCE) == 5
    assert set(E.UNCLASSED) <= set(E.RULED_SETTINGS) and len(E.UNCLASSED) == 3
    assert set(E.SETTINGS_3141) <= set(E.RULED_SETTINGS) and set(E.SECOND_BLOCK_OF_RECORD) <= set(E.RULED_SETTINGS)
    assert 'F-E190f-aplbouton-s2-free-x0p5@0.5s' not in E.RULED_SETTINGS
    assert 'A1-E190f-joint-s3-free-x0p5@0.5s' not in E.RULED_SETTINGS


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
    assert 'F_inhadd3141@0.5s' in s and 'calyx1000@flies' not in s
    # the rulings, 5: a near-tie of record that names the control mixtures 'lower' is no role
    assert nt not in s and nt in E.select_settings(rows, near_tie_lower=True)
    assert all(E.CANDIDATE_BY_NAME[n].pulse == E.FLIES for n in s[:s.index('family@0.5s')])
    assert 'A0@0.5s' in E.select_settings(rows, no_class=True)
    assert 'F_inhadd3141@0.5s' not in E.select_settings(rows, decided_only=True)
    fc = E.filter_counts(rows)
    assert list(fc.values())[0]['n'] == len(s)
    assert fc["settings_filter (ii): 'no class' kept"]['adds'] == ['A0@0.5s']
    assert fc["the draft: settings_filter (i), near_tie_direction (i)"]['adds'] == [nt]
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
    assert E.class_pair(False, False, True) == E.NOT_PAYING == 'not worse under either reading'
    # the rulings, 20: not worse as uploaded and worse in megamat's units
    assert E.class_pair(False, True, True) == E.PAYS_MEGAMAT_ONLY == "pays in megamat's units only"
    # a hold (holds_turn (i)): by megamat's units alone
    assert E.class_pair(False, False, True, kept=True) == E.RETURNS
    assert E.class_pair(False, True, True, kept=True) == E.TURNS
    assert E.class_pair(True, False, False, kept=True) == E.RETURNS
    assert set(E.A_CLASSES) == {E.RETURNS, E.NOT_PAYING}


def test_firmly_at_08():
    assert E.firmly(0.8) and E.firmly(1.0)
    assert not E.firmly(0.799) and not E.firmly(np.nan)
    assert E.firmness(0.9) == E.FIRM and E.firmness(1.0) == E.FIRM
    assert E.firmness(0.8) == E.firmness(0.776) == E.firmness(0.824) == E.AT_THE_THRESHOLD
    assert E.firmness(0.77) == E.NOT_FIRM and E.firmness(np.nan) == E.NOT_FIRM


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


def _m(classes, shares=None):
    rows = []
    for nm, (role, cls) in classes.items():
        rows.append(dict(setting=nm, reading=E.READING_MEGAMAT, role=role, cls=cls, classed=True,
                         share_cls=(shares or {}).get(nm, 1.0), spread_uploaded=0.027))
        rows.append(dict(setting=nm, reading='components_second_block', role=role, cls=E.NEAR_TIE, classed=True,
                         share_cls=1.0, spread_uploaded=0.027))
    return pd.DataFrame(rows)


OK = dict(tier1=True, tier2=True, not_classed=[])
ALIKE = dict(alike=True)


def test_outcome_letters():
    d1, acc = E.OUTCOME_E_SETTINGS
    assert E.outcome_letters(dict(tier1=False), None, None)['first'] == 'z'
    r = E.outcome_letters(dict(tier1=True, tier2=False), None, None)
    assert r['first'] is None and 'stopped' in r
    m = _m({D3: (E.PAYS, E.RETURNS), d1: (E.PAYS, E.RETURNS), 'fitted-dep0.01@flies': (E.KEPT, E.RETURNS),
            'A1-E190f-aplbouton-s2-free-x0p5@0.5s': (E.NEAR_TIE_ROLE, E.NOT_PAYING)})
    assert E.outcome_letters(OK, m, ALIKE)['first'] == 'a'
    assert E.outcome_letters(OK, m, dict(alike=False))['first'] == 'c'
    # a setting tier 3 left unclassed: (a) is not given
    assert E.outcome_letters(dict(OK, not_classed=['x@0.5s']), m, ALIKE)['first'] == 'c'
    m = _m({D3: (E.PAYS, E.TURNS), d1: (E.PAYS, E.TURNS)}, shares={D3: 0.81})
    r = E.outcome_letters(OK, m, ALIKE, with_b=dict(keeps=True))
    assert r['first'] == 'b' and r['beside']['e'] and not r['beside']['h']
    assert r['b_firmness'] == E.AT_THE_THRESHOLD and r['b_near_tie'] and r['with_b']['keeps']
    m = _m({D3: (E.PAYS, E.TURNS)}, shares={D3: 0.95})
    r = E.outcome_letters(OK, m, ALIKE)
    assert r['b_firmness'] == E.FIRM and not r['b_near_tie']
    # (h): any classed setting but the three of (b) and (e), the cell at 3141 included; "pays in megamat's units only"
    m = _m({D3: (E.PAYS, E.NEAR_TIE), 'BK-a3141-g1@flies': (E.PAYS, E.TURNS),
            'B_inhadd314@0.5s': (E.PAYS, E.RETURNS), acc: (E.PAYS, E.PAYS_MEGAMAT_ONLY)})
    r = E.outcome_letters(OK, m, ALIKE)
    assert r['first'] == 'c' and r['beside']['h'] and r['near_ties'] == [D3] and not r['beside']['e']
    assert [x['setting'] for x in r['h_settings']] == ['BK-a3141-g1@flies']
    m = _m({D3: (E.PAYS, E.RETURNS), 'B_inhadd314@0.5s': (E.PAYS, E.PAYS_MEGAMAT_ONLY)})
    r = E.outcome_letters(OK, m, ALIKE)
    assert r['first'] == 'c' and r['beside']['h'] and r['pays_megamat_only'] == ['B_inhadd314@0.5s']
    assert r['h_settings'][0]['direction'] == "worse in megamat's units, not as uploaded"
    # a hold that turns is worse in megamat's units, not as uploaded
    m = _m({D3: (E.PAYS, E.RETURNS), 'fitted@0.5s': (E.KEPT, E.TURNS), 'BK-a3141-g1@flies': (E.PAYS, E.TURNS)})
    r = E.outcome_letters(OK, m, ALIKE)
    d = {x['setting']: x['direction'] for x in r['h_settings']}
    assert d['fitted@0.5s'] == "worse in megamat's units, not as uploaded (a hold of record)"
    assert d['BK-a3141-g1@flies'] == "worse as uploaded, not above in megamat's units"
    # (d)
    m = _m({D3: (E.PAYS, E.TURNS)})
    e = pd.DataFrame(dict(setting=[D3, D3], reading=[E.READING_OF_RECORD] * 2, stimulus=['1o3ol', 'ms'],
                          change=[0.08, 0.08], change_at_family=[0.02, 0.07], fall=[0.06, 0.01]))
    assert E.outcome_letters(OK, m, ALIKE, e)['beside']['d']
    e['change_at_family'] = [0.05, 0.07]
    assert not E.outcome_letters(OK, m, ALIKE, e)['beside']['d']


def test_tiers_and_tier3():
    rows = [dict(tier=1, name='a', passed=True), dict(tier=2, name='b', passed=True),
            dict(tier=3, name='c', passed=False), dict(tier=3, name='d', passed=True)]
    v = E.tiers_of(pd.DataFrame(rows))
    assert v == dict(tier1=True, tier2=True, not_classed=['c'], passed=True, outcome=None, stopped=False)
    rows[1]['passed'] = False
    v = E.tiers_of(pd.DataFrame(rows))
    assert v['tier1'] and not v['tier2'] and v['stopped'] and v['outcome'] is None
    rows[0]['passed'] = False
    v = E.tiers_of(pd.DataFrame(rows))
    assert v['outcome'] == 'z' and not v['stopped']
    t3 = E.tier3_rows({'x': dict(change=0.05, basis='T', source='s'), 'y': None, 'z': dict(change=0.05, basis='eight',
                                                                                          source='s')},
                      {'x': 0.0503, 'y': 0.1, 'z': 0.051})
    assert [r['passed'] for r in t3] == [True, True, False]
    assert t3[1]['note'] == 'no change of record in its class file'
    assert E.change_on(wv(dict(T=1.0, S=0.5)), wv(0.5), 'T') == pytest.approx(0.5)
    assert E.change_on(wv(dict(T=1.0, S=0.5)), wv(0.5), 'eight') == pytest.approx(0.25)


def test_comparison_and_class_row():
    """A setting against its reference of record with the change from the family beside."""
    n = 3
    f = np.full((n, 8), 0.8)
    r = np.full((n, 8), 0.7)        # the reference of record (the fitted model), under the family
    a = np.full((n, 8), 0.75)       # worse than the reference by 0.05, better than the family
    c = E.comparison(a, r, f, 0.03)
    assert c['worse'] and c['t'] == pytest.approx(0.05) and c['t_family'] == pytest.approx(-0.05)
    assert list(c['wr']) == [True, True]
    m = E.comparison(np.full((n, 8), 0.69), r, f, 0.03)
    assert not m['worse'] and not m['above']
    row = E.class_row('x@flies', E.FLIES, E.PAYS, E.READING_MEGAMAT, c, m, kept=False, classed=True)
    assert row['cls'] == E.TURNS and row['share_cls'] == 1.0 and row['firmness'] == E.FIRM
    row = E.class_row('x@flies', E.FLIES, None, E.READING_MEGAMAT, c, m, kept=False, classed=False)
    assert row['cls'] == '' and np.isnan(row['share_cls'])


def test_order_record_per_pulse():
    flies = [n for n in E.RULED_SETTINGS if E.CANDIDATE_BY_NAME[n].pulse == E.FLIES]
    half = [n for n in E.RULED_SETTINGS if E.CANDIDATE_BY_NAME[n].pulse == E.HALF]
    u = {n: float(i) for i, n in enumerate(flies + half)}
    m = dict(u)
    for i, n in enumerate(half):           # reverse the order at 0.5 s
        m[n] = -float(i)
    ch = {E.READING_OF_RECORD: u, E.READING_MEGAMAT: m}
    rec = E.order_record(ch, ch, list(E.RULED_SETTINGS))
    assert rec['per_pulse'][E.FLIES]['alike'] and not rec['per_pulse'][E.HALF]['alike'] and not rec['alike']
    assert rec['per_pulse'][E.FLIES]['n'] == 13 and rec['per_pulse'][E.HALF]['n'] == 14
    rec = E.order_record({E.READING_OF_RECORD: u, E.READING_MEGAMAT: u}, ch, list(E.RULED_SETTINGS))
    assert rec['alike'] and rec['pooled']['alike']


def _panel(part, panel, cond, err, worse, setting=D3):
    return [dict(part=part, setting=setting, pulse=E.FLIES, panel=panel, condition=cond, odors='x', wiring=w,
                 error=err, family_error=1.0, change=err - 1.0, spread=0.05, of_record_worse=worse) for w in A8]


def test_other_panel_letters():
    assert E.other_panel_letters(None) == dict(f=None, g=None, g_near_ties=[])
    a_on, a_off = _panel('A', 'apl16', 'on', 1.10, True), _panel('A', 'apl16', 'off', 1.0, False)
    vi, vj = _panel('V', 'validation2_set_i', 'on', 1.2, True), _panel('V', 'validation2_set_j', 'on', 1.2, True)
    out = E.other_panel_letters(pd.DataFrame(a_on + a_off + vi + vj))
    assert out == dict(f=False, g=False, g_near_ties=[])
    # (f): worse of record on the APL16 somata, not worse on the matched odors
    out = E.other_panel_letters(pd.DataFrame(_panel('A', 'apl16', 'on', 1.01, True) + a_off + vi + vj))
    assert out['f'] is True
    # (g): neither set returns; one set returning is a near-tie, listed
    vi2 = _panel('V', 'validation2_set_i', 'on', 1.01, True)
    vj2 = _panel('V', 'validation2_set_j', 'on', 1.01, True)
    out = E.other_panel_letters(pd.DataFrame(a_on + vi2 + vj))
    assert out['g'] is False and out['g_near_ties'] == [D3]
    out = E.other_panel_letters(pd.DataFrame(a_on + vi2 + vj2))
    assert out['g'] is True and out['g_near_ties'] == []
    # a dropped set gives the setting no say (D6)
    out = E.other_panel_letters(pd.DataFrame(a_on + vi2))
    assert out['g'] is False and out['g_near_ties'] == []
    assert set(E.OTHER_PANEL_COLUMNS) == set(a_on[0])


def test_keeps_every_panel():
    rows = pd.DataFrame(_panel('A', 'apl16', 'on', 1.0, True) + _panel('A', 'apl16', 'off', 1.0, False)
                        + _panel('V', 'validation2_set_i', 'on', 1.0, True)
                        + _panel('V', 'validation2_set_j', 'on', 1.0, True))
    guard = pd.DataFrame([dict(setting=D3, reading=E.READING_MEGAMAT, worse=False),
                          dict(setting=D3, reading=E.READING_OF_RECORD, worse=True)])
    r = E.keeps_every_panel(rows, guard)
    assert r == dict(keeps=True, worse_on=[], not_read=[])
    guard.loc[0, 'worse'] = True
    r = E.keeps_every_panel(rows, guard)
    assert r['keeps'] is False and r['worse_on'] == ["the every-view error in megamat's units"]
    r = E.keeps_every_panel(None, guard)
    assert r['keeps'] is None and r['not_read']
    rows2 = pd.DataFrame(_panel('A', 'apl16', 'on', 1.2, True) + _panel('A', 'apl16', 'off', 1.0, False)
                         + _panel('V', 'validation2_set_i', 'on', 1.0, True))
    r = E.keeps_every_panel(rows2, guard.assign(worse=False))
    assert r['keeps'] is None and r['worse_on'] == ['APL16 apl16/on (13 matched odors)']
    assert r['not_read'] == ['validation2 sets i and j']


def test_reference_of_record_and_detail():
    def s(n):
        return E.CANDIDATE_BY_NAME[n]
    assert E.reference_of_record(s('calyx1000-a500t@flies'), dict(source='E176', reference='fitted')) == 'fitted'
    assert E.reference_of_record(s('A1-E190f-aplbouton-s2-free-x0p5@0.5s'),
                                 dict(source='E192', key='B at A1', reference='the pair at its base')) == 'fitted'
    assert E.reference_of_record(s('F-E190f-aplbouton-s2-free-x0p5@0.5s'),
                                 dict(source='E192', key='B at F', reference='the pair at its base')) == 'family'
    assert E.reference_of_record(s('A1-E193f-Pb-s1-free-x2@0.5s'),
                                 dict(source='E193', reference='the fitted model')) == 'fitted'
    assert E.reference_of_record(s('A1-Sb@0.5s'), dict(source='E195', reference='A1-base')) == 'fitted'
    assert E.reference_of_record(s(D3), dict(source='E181', reference='family')) == 'family'
    assert E.reference_of_record(s('family@flies'), None) == 'family'
    assert E.reference_name(s('A1-Sb@0.5s'), 'fitted') == 'fitted@0.5s'
    assert E.reference_name(s(D3), 'family') == 'family@flies'
    # the ruled detail: planted candidates rows
    rows = []
    for n in E.RULED_SETTINGS:
        rows.append(dict(name=n, role=None if n in E.UNCLASSED else E.PAYS, duplicate_of='',
                         reference_of_record_ruled='fitted' if n in E.RULED_FITTED_REFERENCE else 'family',
                         record='', cls=''))
    rows.append(dict(name='F-a3141-g1@0.5s', role=E.PAYS, duplicate_of='F_inhadd3141@0.5s',
                     reference_of_record_ruled='family', record='E174:classes/F_a3141_g1', cls='c'))
    rows = pd.DataFrame(rows)
    det = E.settings_detail(rows, list(E.RULED_SETTINGS))
    assert E.check_ruled(list(E.RULED_SETTINGS), det) == []
    by = {d['name']: d for d in det}
    assert by['A1-Sb@0.5s']['reference_name'] == 'fitted@0.5s' and by[D3]['reference_name'] == 'family@flies'
    assert by['fitted@0.5s']['classed'] and not by['fitted@flies']['classed'] and not by['family@0.5s']['classed']
    assert by['F_inhadd3141@0.5s']['same_runs_as'][0]['name'] == 'F-a3141-g1@0.5s'
    assert E.check_ruled(list(E.RULED_SETTINGS)[:-1], det[:-1])
    det2 = [dict(d, reference='family') for d in det]
    assert any('fitted model' in b for b in E.check_ruled(list(E.RULED_SETTINGS), det2))


def test_files_of_record(tmp_path, monkeypatch):
    """Step I's readers of the files of record on planted files: E137's rescore, the second block, E192's pairs."""
    def res(exp, *parts):
        return tmp_path / exp / '/'.join(parts)
    monkeypatch.setattr(E, '_res', res)
    (tmp_path / E.E137).mkdir()
    pd.DataFrame([dict(panel='cmix', group=g, reading=rd, units=u, noise=nz, wiring=w, view_strength=v)
                  for g, v in (('fitted', 0.45), ('held', 0.43)) for rd in ('components_first_block', 'as_uploaded')
                  for u in ('noise', 'z') for nz in (True, False) for w in A8 + ('mean', 'common')]
                 ).to_csv(tmp_path / E.E137 / 'rescore_scores.csv', index=False)
    ev = E.e137_values('components_first_block', 'noise')
    assert set(ev) == {'family fitted', 'family held'} and set(ev['family held']) == set(A8) | {'mean'}
    assert ev['family fitted']['P3'] == 0.45
    for exp, rel in E.SECOND_BLOCK_FILES.items():
        f = tmp_path / exp / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([dict(arm=a, panel='cmix', reading='components_second_block', views=v, wiring=w,
                           error=0.3 if v == 'strength' else 2.0) for a in ('A1', 'F_inhadd3141', 'B_inhadd314',
                                                                            'A0_inhadd314', 'BK_a1000_g1', 'family')
                      for v in ('strength', 'all') for w in A8]).to_csv(f, index=False)
    sb = E.second_block_values(list(E.RULED_SETTINGS))
    assert set(sb) == set(E.SECOND_BLOCK_OF_RECORD) and all(v == {w: 0.3 for w in A8} for v in sb.values())
    (tmp_path / E.E192).mkdir()
    pd.DataFrame([dict(name=n, key=E.CMIX_KEY, views='strength', wiring=w, error=e) for n, e in
                  (('A1-B', 0.8), ('A1-base', 0.75)) for w in A8]).to_csv(tmp_path / E.E192 / 'writeup_panels.csv',
                                                                          index=False)
    docs = {'E192': dict(letters=dict(pairs=['B at A1'], near_ties=['B at A1: mixtures/cmix/on worse']))}
    rc = E.record_change(E.CANDIDATE_BY_NAME['A1-E190f-aplbouton-s2-free-x0p5@0.5s'], docs)
    assert rc['basis'] == 'eight' and rc['change'] == pytest.approx(0.05) and rc['change_t'] == pytest.approx(0.05)
    docs = {'E181': dict(classes=dict(flies={'BK-a3141-g1-dep0.03': dict(
        e139=_e136_rec('megamat only', True, panel_worse=[E.CMIX_KEY]))}))}
    rc = E.record_change(E.CANDIDATE_BY_NAME[D3], docs)
    assert rc['basis'] == 'T' and rc['change'] == 0.05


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


def test_subpanel_references():
    """The sub-panels' references: three dilutions (under breadth_bins' four) and five components, on the strength
    parts, build and score a planted population (part E stopped on the three dilutions before this fix)."""
    from kcq import population_fit as P
    rng = np.random.default_rng(3)
    od = list(E.CMIX_COMPONENTS + E.CMIX_DILUTIONS)
    flies = [P.Population.from_criterion(pd.DataFrame(rng.normal(1, 1, (50, 8)), columns=od), 1.9, name=f'f{i}')
             for i in range(4)]
    model = P.Population.from_criterion(pd.DataFrame(rng.normal(1, 1, (60, 8)), columns=od), 1.9, name='m')
    for sub in (E.CMIX_DILUTIONS, E.CMIX_COMPONENTS):
        ref = P.fly_reference(flies, list(sub), E._bins(len(sub)), parts=E._F().measure_parts(E.VIEWS))
        assert set(ref.parts) == set(P.STRENGTH_PARTS) and list(ref.odors) == list(sub)
        e = E.errors_of({'P3': model, 'M3': model}, ref)
        assert set(e) == {'P3', 'M3'} and np.isfinite(e['P3']) and e['P3'] == e['M3']
    assert E._bins(3) == P.APL16_BREADTH_EDGES and E._bins(8) != P.APL16_BREADTH_EDGES


# ---------------------------------------------------------------------------
# the lock's checks

def _lock(final=False):
    lk = dict(readings=list(E.READINGS), reading_units=dict(E.READING_UNITS), t_wirings=list(T), all_wirings=list(A8),
              thresholds=dict(class_share=E.CLASS_SHARE, at_threshold=E.AT_THRESHOLD, order_level=E.ORDER_LEVEL,
                              identity_tol=E.IDENTITY_TOL, e201_share_tol=E.E201_SHARE_TOL, e137_tol=E.E137_TOL,
                              spread_tol=E.SPREAD_TOL, max_settings=E.MAX_SETTINGS),
              seeds=dict(n_boot=E.N_BOOT, boot_seed=E.BOOT_SEED),
              step_i=dict(e201_shares=dict(E.E201_SHARES), e137_family=dict(E.E137_FAMILY)),
              open_points=[dict(id=p['id']) for p in E.OPEN_POINTS], settings=list(E.REFERENCE_NAMES),
              status='DRAFT: x')
    if final:
        lk.update(status='final: x', settings=list(E.RULED_SETTINGS),
                  read_against_the_fitted_model=list(E.RULED_FITTED_REFERENCE), unclassed=list(E.UNCLASSED),
                  open_points=E.ruled_open_points())
    return lk


def test_lock_constants():
    E.check_lock_constants(_lock())
    E.check_lock_constants(_lock(final=True))
    for change in (dict(readings=['as_uploaded']), dict(t_wirings=['P3']),
                   dict(thresholds=dict(_lock()['thresholds'], class_share=0.75)),
                   dict(thresholds=dict(_lock()['thresholds'], spread_tol=0.001)),
                   dict(step_i=dict(e201_shares={}, e137_family=dict(E.E137_FAMILY))),
                   dict(open_points=[]), dict(settings=['nonesuch@flies']), dict(seeds=dict(n_boot=10, boot_seed=0))):
        with pytest.raises(ValueError):
            E.check_lock_constants({**_lock(), **change})
    # a final lock: the rulings' 29, the references, the rulings themselves
    for change in (dict(settings=list(E.RULED_SETTINGS)[:-1]), dict(unclassed=['family@flies']),
                   dict(open_points=[dict(p, ruling='(i)') for p in E.ruled_open_points()])):
        with pytest.raises(ValueError):
            E.check_lock_constants({**_lock(final=True), **change})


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
