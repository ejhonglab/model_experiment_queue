"""Tests of experiments/E192_fitted_gains_panels.py (E192, the fitted per-glomerulus gains read on the held-out panels,
with the gain at the claws along the breadth weighting), on planted lists, records and tables, with no model fit: the
names and the planned reads (the waves' sizes, the stopped reads, the order), the cap and the budgets, the lock's
listed reads, the gates and the claims of a lane, part I's state, the panel classes, 'by glomerulus on other odors',
the curve over training odors, part D's arms as one choice (E191's functions with one base), the classes against the
fitted model, the gated reads' rules and the outcome letters; and, where the shared directory is on hand, that the
lock's profile hashes are E190's files' and that the committed lock is the shared copy."""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as N
from experiments import E192_fitted_gains_panels as E

QUICK = bool(os.environ.get('QUICK'))


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results folders are temporary ones (E192's, E191's and E190's)."""
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(E.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setitem(N.DIRS, 'results', tmp_path / 'results191')
    monkeypatch.setitem(N.DIRS, 'local', tmp_path / 'local191')
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results190')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local190')


def _profiles():
    """A planted profiles record (the lock's form)."""
    out = {}
    for k, lab in E.LABELS.items():
        point = k if k in E.POINTS else E.DRAWS[k][0]
        sites = M.SITES if point == 'J' else ('aplbouton',)
        out[k] = dict(label=lab, point=point, cell=E.POINT_CELLS[point],
                      profiles={s: [f'{lab}-{s}', f'{k}{s}'.ljust(64, '0')] for s in sites})
    return out


def _lock(planned=None):
    rows = planned if planned is not None else E.planned_rows(_profiles())
    return dict(sha256='L', reads=dict(planned=[{k: r[k] for k in E.LIST_KEYS} for r in rows]))


# ---------------------------------------------------------------------------
# names and the planned reads

def test_tags_and_names():
    t = E.read_tag('F', E.POINTS['J'], 'apl16', 'P3')
    assert t == 'F-E190f-joint-s3-free-x0p5_apl16_P3' and E.parse_tag(t) == ('F', E.POINTS['J'], 'apl16', 'P3')
    assert t == M.read_tag('F', E.POINTS['J'], 'apl16', 'P3')
    d = E.read_tag('C3141k0', 'D-c', 'megamat', 'M2')
    assert d == 'C3141k0-D-c_megamat_M2' and E.parse_tag(d) == ('C3141k0', 'D-c', 'megamat', 'M2')
    assert E.parse_tag('Fk0p5-base_validation2_P3') == ('Fk0p5', 'base', 'validation2', 'P3')
    for bad in (('F', 'D-c', 'megamat', 'P3'), ('Fk1', E.POINTS['B'], 'megamat', 'P3'), ('K0', 'base', 'megamat', 'P3'),
                ('F', E.POINTS['J'], 'kiwi', 'P3'), ('F', E.POINTS['J'], 'megamat', 'X9')):
        with pytest.raises(ValueError):
            E.read_tag(*bad)
    assert E.point_key(E.DRAWS['Bd2'][1]) == 'Bd2'
    assert E.p_name('A1', 'J') == 'A1-J' and E.d_name('A1k0', 'D-c') == 'A1k0-D-c'
    assert all(set(x) <= set('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_') for x in (t, d))


def test_planned_reads_by_wave():
    rows = E.planned_rows(_profiles())
    per = pd.Series([r['wave'] for r in rows]).value_counts().to_dict()
    assert per == {'P1': 48, 'P2': 56, 'P3': 32, 'D1': 16, 'D2': 8, 'D3': 16} and len(rows) == 176
    assert len({r['tag'] for r in rows}) == 176
    assert sum(r['wave'].startswith('P') for r in rows) == 136 and sum(r['wave'].startswith('D') for r in rows) == 40
    stopped = [r for r in rows if r['stopped']]
    assert len(stopped) == 48 and all(r['wave'] == 'P2' and r['base'] == 'A1' and r['panel'] != 'megamat'
                                      for r in stopped)
    listed = E.listed_rows(_profiles())
    assert len(listed) == 128
    # the APL16 input first within each step; the waves in the table's order
    assert [r['wave'] for r in rows] == sorted([r['wave'] for r in rows], key=list(E.WAVES).index)
    p1 = [r for r in rows if r['wave'] == 'P1']
    assert {r['panel'] for r in p1[:16]} == {'apl16'} and [r['point'] for r in p1[:16]] == ['J'] * 8 + ['B'] * 8
    p3 = [r for r in rows if r['wave'] == 'P3']
    assert {r['panel'] for r in p3[:16]} == {'apl16'} and {r['wiring'] for r in p3} == set(E.T_WIRINGS)
    p2 = [r for r in rows if r['wave'] == 'P2' and not r['stopped']]
    assert {r['wiring'] for r in p2} == set(E.S_WIRINGS) and {r['panel'] for r in p2} == {'megamat'}
    d = [r for r in rows if r['wave'].startswith('D')]
    assert {r['wiring'] for r in d} == set(E.T_WIRINGS) and {r['label'] for r in d} == {'base', 'D-c'}
    assert {r['context'] for r in d if r['wave'] == 'D3'} == {'C3141k2', 'C3141k0'}
    # the budget: the waves' and part I's five make the entry's 261
    assert sum(w['budget'] for w in E.WAVES.values()) + E.N_IDENTITY_READS == E.BUDGET == 261
    assert sum(E.GATE_BUDGETS.values()) == E.WAVES['gated']['budget']
    # every part P row carries its label's profiles
    assert all(json.loads(r['profiles']) for r in rows if r['wave'].startswith('P'))
    assert all(r['profiles'] == '' for r in d)


def test_the_cap_and_the_budgets_refuse_a_read_beyond_them():
    rows = E.listed_rows(_profiles())
    E.append_reads(rows)
    assert len(E.read_list()) == 128
    E.append_reads(rows)
    assert len(E.read_list()) == 128
    with pytest.raises(RuntimeError, match='stopped'):
        E.append_reads([r for r in E.planned_rows(_profiles()) if r['stopped']][:1])
    g = [dict(E._row('gated', 'arm', 'Fk1', 'F', 'Fk1', 'D-c', 'validation2', w, arm='D-c'), gate='panels')
         for w in E.T_WIRINGS]
    with pytest.raises(RuntimeError, match='cap'):
        E.append_reads(g, cap=130)
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads(g, budgets=dict({w: d['budget'] for w, d in E.WAVES.items()}, gated=3))
    assert len(E.read_list()) == 128


def test_listed_reads_must_be_the_locks():
    lock = _lock()
    rl = pd.DataFrame(E.listed_rows(_profiles()))
    E.check_listed(rl, lock)
    for col, val in (('wiring', 'P4'), ('profiles', '{}'), ('panel', 'mixtures')):
        bad = rl.copy()
        bad.loc[0, col] = val
        with pytest.raises(RuntimeError):
            E.check_listed(bad, lock)
    stopped = pd.DataFrame([r for r in E.planned_rows(_profiles()) if r['stopped']][:1])
    with pytest.raises(RuntimeError):
        E.check_listed(stopped, lock)


def test_gated_reads_are_kept_apart_and_checked_by_their_gate():
    E.append_reads(E.listed_rows(_profiles())[:3])
    g = [dict(E._row('gated', 'arm', 'Fk1', 'F', 'Fk1', a, 'megamat', w, arm=a), gate='other_wirings')
         for a in ('D-c', 'base') for w in E.S_WIRINGS]
    E.append_reads(g)
    main = pd.read_csv(E.out_dir() / E.READ_LIST, dtype=str)
    assert len(main) == 3 and 'gated' not in set(main['wave'])
    rl = E.read_list()
    assert len(rl) == 11 and list(rl['wave'].iloc[3:]) == ['gated'] * 8
    with pytest.raises(RuntimeError, match='gate'):
        E.check_listed(rl, _lock())
    M._write_json(E.gates_path(), dict(gates=dict(other_wirings=dict(tags=[r['tag'] for r in g]))))
    E.check_listed(rl, _lock())
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads([dict(E._row('gated', 'arm', 'Fk0p5', 'F', 'Fk0p5', 'D-c', 'apl16', w, arm='D-c'), gate='panels')
                        for w in E.ALL_WIRINGS] * 1, budgets=dict({w: d['budget'] for w, d in E.WAVES.items()},
                                                                  gated=10))


# ---------------------------------------------------------------------------
# part I, readiness and the lanes

def test_identity_state_by_the_lock():
    lock = dict(sha256='A')
    assert E.identity_state(lock) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True) for k in E.P_IDENTITIES}))
    assert E.identity_state(lock) == 'exact' and E.identity_state(dict(sha256='B')) == 'missing'
    assert E.identity_state(lock, (E.CELL_IDENTITY,)) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True) for k in E.P_IDENTITIES},
                                          C3141=dict(exact=False)))
    assert E.identity_state(lock) == 'exact' and E.identity_state(lock, (E.CELL_IDENTITY,)) == 'failed'
    M._write_json(E.identity_path(), dict(lock_sha256='A', J=dict(exact=False)))
    assert E.identity_state(lock) == 'failed'


def test_counts_differ_counts_every_entry():
    from types import SimpleNamespace
    a = pd.DataFrame(np.zeros((3, 2)), index=pd.Index([1, 2, 3], name='kc_id'))
    b = a.copy()
    b.iloc[0, 0] = 2.0
    out = {c: dict(spike_counts=a, responses=a) for c in ('on', 'off')}
    saved = SimpleNamespace(conditions={'on': dict(spike_counts=b, responses=a), 'off': dict(spike_counts=a,
                                                                                            responses=a)})
    d = E.counts_differ(out, saved)
    assert d == {'on_spike_counts': 1, 'on_responses': 0, 'off_spike_counts': 0, 'off_responses': 0}


def test_row_ready_gates(monkeypatch):
    lock = dict(sha256='L')
    st = {'p': 'exact', 'cell': 'missing'}
    monkeypatch.setattr(E, 'identity_state',
                        lambda lock=None, which=E.P_IDENTITIES: st['cell'] if tuple(which) == (E.CELL_IDENTITY,)
                        else st['p'])
    rec = {}
    monkeypatch.setattr(E, 'identities_of_record', lambda row: dict(rec))
    p1 = E.listed_rows(_profiles())[0]
    d1 = E._row('D1', 'arm', 'Fk1', 'F', 'Fk1', 'D-c', 'megamat', 'P3', arm='D-c')
    d3 = E._row('D3', 'arm', 'C3141k0', 'C3141', 'C3141k0', 'D-c', 'megamat', 'P3', arm='D-c')
    assert E.row_ready(p1, lock)[0] and E.row_ready(d1, lock)[0]
    ok, why = E.row_ready(d3, lock)
    assert not ok and 'missing' in why
    st['cell'] = 'failed'
    ok, why = E.row_ready(d3, lock)
    assert not ok and 'dropped' in why
    st['cell'] = 'exact'
    assert E.row_ready(d3, lock)[0]
    # a gated panel read at the fitted model or the cell has no path
    for ctx in ('A1k0', 'C3141k2'):
        r = E._row('gated', 'arm', ctx, E.D_CONTEXTS[ctx]['start'], ctx, 'D-c', 'apl16', 'P3', arm='D-c')
        ok, why = E.row_ready(r, lock)
        assert not ok and 'no panel path' in why
    assert E.row_ready(E._row('gated', 'arm', 'Fk1', 'F', 'Fk1', 'D-c', 'apl16', 'P3', arm='D-c'), lock)[0]
    rec['E183 F apl16'] = 'missing'
    assert not E.row_ready(p1, lock)[0]
    rec.clear()
    st['p'] = 'failed'
    assert not E.row_ready(p1, lock)[0] and not E.row_ready(d1, lock)[0]


def test_reads_refuse_without_a_lock(monkeypatch, tmp_path):
    monkeypatch.setattr(E, 'LOCK_COPY', tmp_path / 'none.json')
    with pytest.raises(PermissionError):
        E.require_lock()
    E.LOCK_COPY.write_text(json.dumps(dict(a=1)) + '\n')
    with pytest.raises(PermissionError):
        E.require_lock(check_git=False)
    E.lock_path().write_text(E.LOCK_COPY.read_text())
    assert E.require_lock(check_git=False)['a'] == 1


def _lane(monkeypatch, rows, fail=()):
    """A lane over planted rows with the reads replaced: run_read returns a marker, save_read records a row."""
    lock = _lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.P_IDENTITIES: 'exact')
    monkeypatch.setattr(E, 'identities_of_record', lambda row: {})
    E.append_reads(rows)
    seen = []

    def run_read(row):
        if row['tag'] in fail:
            raise RuntimeError('planted failure')
        return dict(tag=row['tag'])

    def save_read(row, rr, lane, lock):
        seen.append(row['tag'])
        rec = dict(tag=row['tag'], seconds=1.0, peak_rss_gb=0.5, rate_on=0.09, rate_off=0.2, thr_factor=1.0,
                   apl_factor=1.0, hold_n_sims=1)
        pd.DataFrame([rec]).to_csv(E.out_dir() / f'reads_h_{lane}.csv', index=False, mode='a',
                                   header=not (E.out_dir() / f'reads_h_{lane}.csv').exists())
        return rec
    monkeypatch.setattr(E, 'run_read', run_read)
    monkeypatch.setattr(E, 'save_read', save_read)
    return lock, seen


def test_a_lane_takes_its_rows_by_claims_in_order(monkeypatch, capsys):
    rows = E.listed_rows(_profiles())[:4]
    lock, seen = _lane(monkeypatch, rows)
    claim = E.out_dir() / 'claims' / rows[1]['tag']
    claim.mkdir(parents=True)
    n = E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None)
    assert n == 3 and seen == [rows[0]['tag'], rows[2]['tag'], rows[3]['tag']]
    out = capsys.readouterr().out
    assert f"E192 {rows[0]['tag']}: 1 s, peak 0.5 GB" in out and 'claimed by another process' in out
    cj = json.loads((E.out_dir() / 'claims' / rows[0]['tag'] / 'claim.json').read_text())
    assert cj['tag'] == rows[0]['tag'] and cj['lane'] == 'viki-1' and {'host', 'pid', 'time'} <= set(cj)
    assert not list((E.out_dir() / 'claims' / rows[0]['tag']).glob('.claim.json.*.tmp'))
    # done rows are skipped by a second lane; the claimed one stays open
    assert E.part_read('viki-2', max_rss_gb=None, log=lambda *_: None) == 0


def test_a_lane_releases_a_failed_claim_and_exits_for_memory(monkeypatch):
    rows = E.listed_rows(_profiles())[:3]
    lock, seen = _lane(monkeypatch, rows, fail=(rows[0]['tag'],))
    with pytest.raises(RuntimeError, match='planted'):
        E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None)
    assert not (E.out_dir() / 'claims' / rows[0]['tag']).exists()
    monkeypatch.setattr(E, 'rss_gb', lambda: 99.0)
    with pytest.raises(SystemExit) as ex:
        E.part_read('viki-1', reverse=True, max_rss_gb=8.0, log=lambda *_: None)
    assert ex.value.code == E.EXIT_RESTART and seen == [rows[2]['tag']]


def test_no_read_runs_before_part_i(monkeypatch):
    rows = E.listed_rows(_profiles())[:2]
    lock, seen = _lane(monkeypatch, rows)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.P_IDENTITIES: 'missing')
    assert E.part_read('viki-1', log=lambda *_: None) == 0 and not seen
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.P_IDENTITIES: 'failed')
    with pytest.raises(RuntimeError, match=r'\(z\)'):
        E.part_read('viki-1', log=lambda *_: None)


def test_the_plan_lists_the_locks_reads_but_the_stopped(monkeypatch):
    lock = _lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    pdir = M.profiles_dir()
    for r in lock['reads']['planned']:
        for s, (nm, sha) in json.loads(r['profiles'] or '{}').items():
            (pdir / f'{nm}.csv').write_text('x')
    with pytest.raises(RuntimeError, match='not the lock'):
        E.part_plan(log=lambda *_: None)
    monkeypatch.setattr(E, '_sha256_file', lambda p: next(
        sha for r in lock['reads']['planned'] for s, (nm, sha) in json.loads(r['profiles'] or '{}').items()
        if Path(p).name == f'{nm}.csv'))
    rl = E.part_plan(log=lambda *_: None)
    assert len(rl) == 128 and rl.groupby('wave').size().to_dict() == {'P1': 48, 'P2': 8, 'P3': 32, 'D1': 16,
                                                                       'D2': 8, 'D3': 16}


# ---------------------------------------------------------------------------
# the panel classes and the draws

KEYS = [('validation2', 'validation2', 'on'), ('mixtures', 'cmix', 'on'), ('apl16', 'apl16', 'on'),
        ('apl16', 'apl16', 'off'), ('mixtures', 'kmix', 'on')]


def _pv(level, ws=E.ALL_WIRINGS, jitter=0.0):
    out = {}
    for i, k in enumerate(KEYS):
        lv = level.get(k[1] + '/' + k[2], 0.0) if isinstance(level, dict) else level
        out[k] = {w: 1.0 + lv + jitter * ((j % 2) * 2 - 1) for j, w in enumerate(ws)}
    return out


def test_panel_changes_and_classes():
    base = _pv(0.0)
    ch = E.panel_changes(_pv({'validation2/on': 0.06}), base, list(E.ALL_WIRINGS))
    assert ch['validation2/validation2/on']['change'] == pytest.approx(0.06) and ch['validation2/validation2/on']['n'] == 8
    c = E.panel_classes(ch, [])
    assert c['pays'] and c['pays_firm'] and c['pays_on'] == ['validation2/validation2/on'] and not c['keeps']
    c = E.panel_classes(E.panel_changes(_pv({'apl16/on': -0.06}), base), [])
    assert c['keeps'] and c['keeps_firm'] and c['carries'] and c['carries_firm'] and c['carries_on'] == ['apl16/apl16/on']
    # APL off lower does not carry; a realism flag keeps nothing
    c = E.panel_classes(E.panel_changes(_pv({'apl16/off': -0.2}), base), [])
    assert c['keeps'] and not c['carries']
    c = E.panel_classes(E.panel_changes(_pv({'apl16/on': -0.06}), base), ['rate_on low'])
    assert not c['keeps'] and not c['carries'] and c['bands_kept'] is False
    # a near-tie: worse than the bar by less than twice its standard error
    near = E.panel_changes(_pv({'cmix/on': 0.03}, jitter=0.02), base)
    c = E.panel_classes(near, [])
    assert c['pays'] and not c['pays_firm'] and any(n.startswith('mixtures/cmix/on') for n in c['near_ties'])
    # the kiwi mixtures are beside, never a class
    c = E.panel_classes(E.panel_changes(_pv({'kmix/on': 0.5}), base), [])
    assert c['keeps'] and c['kiwi_worse'] is True
    # unread
    c = E.panel_classes(E.panel_changes({}, base), [])
    assert c['pays'] is None and c['read'] is False
    assert E.panel_class_label(E.panel_classes(E.panel_changes(_pv({'apl16/on': -0.06}), base), [])) == 'carries'


def test_by_glomerulus_on_other_odors():
    ws = E.T_WIRINGS
    point = _pv({'validation2/on': -0.05}, ws)
    draws = [_pv(0.0, ws), _pv(0.0, ws)]
    bg = E.by_glomerulus(point, draws)
    assert bg['by_glomerulus'] is True and bg['per']['validation2/validation2/on']['holds']
    assert not bg['per']['apl16/apl16/on']['holds']
    # one draw not beaten: the key does not hold
    bg = E.by_glomerulus(point, [_pv(0.0, ws), _pv({'validation2/on': -0.04}, ws)])
    assert bg['by_glomerulus'] is False
    # a draw not read
    assert E.by_glomerulus(point, [_pv(0.0, ws[:3])])['by_glomerulus'] is None


def test_the_curve_over_training_odors():
    odors = [f'o{i}' for i in range(17)]
    g1, g8 = E.curve_groups(odors, 1), E.curve_groups(odors, 8)
    assert len(g1) == 17 and len(g8) == 2 and all(len(g) == 8 for g in g8)
    assert sorted(o for g in g1 for o in g) == sorted(odors) and E.curve_groups(odors, 8) == g8
    # a map whose entries each belong to one odor: a step fitted without an odor keeps nothing there
    k = 17
    A = -np.eye(k)
    r0 = np.ones(k)
    odors_of = [(o,) for o in odors]
    x_full = np.ones(k)
    xs = [np.where(np.isin(odors, g), 0.0, 1.0) for g in g1]
    kp = E.first_order_keep(r0, A, odors_of, g1, xs, x_full)
    assert kp['share'] == pytest.approx(0.0) and kp['fall_all'] > 0
    kp = E.first_order_keep(r0, A, odors_of, g1, [x_full] * 17, x_full)
    assert kp['share'] == pytest.approx(1.0)
    assert E.curve_rises({16: 0.3, 9: 0.1}) is True
    assert E.curve_rises({16: 0.3, 9: 0.2}) is False and E.curve_rises({16: 0.2, 9: -0.5}) is False
    assert E.curve_rises({16: 0.3}) is None and E.curve_rises({16: float('nan'), 9: 0.0}) is None


# ---------------------------------------------------------------------------
# part D as one choice, against the fitted model

def _planted_choice():
    rng = np.random.default_rng(3)
    odors = [(o,) for o in 'abcdefgh']
    base = rng.normal(size=(4, 8))
    x = base.copy()
    x[:, :2] *= 0.5
    y = base * 0.95
    return {'base': base, 'x': x, 'y': y}, odors


def test_paired_choice_with_one_base_is_e191s():
    R, odors = _planted_choice()
    folds = [['a', 'b'], ['c', 'd'], ['e', 'f'], ['g', 'h']]
    bases = {'x': 'base', 'y': 'base'}
    mine, theirs = E.folds_by_choice_paired(R, R, bases, odors, folds), N.folds_by_choice(R, R, odors, folds)
    assert mine['chosen_all'] == theirs['chosen_all'] and mine['holds'] == theirs['holds']
    assert mine['keep_share'] == pytest.approx(theirs['keep_share'])
    assert [f['chosen'] or 'base' for f in mine['folds']] == [f['chosen'] for f in theirs['folds']]
    perm = [{k: v * (1 + 0.01 * i) for k, v in R.items()} for i in range(20)]
    g1, g2 = E.grid_chance_paired(R, perm, bases), N.grid_chance(R, perm)
    assert g1['chosen'] == g2['chosen'] and g1['n_below'] == g2['n_below'] and g1['beyond'] == g2['beyond']
    none = E.folds_by_choice_paired({'base': R['base'], 'z': R['base'] * 2}, {'base': R['base'], 'z': R['base'] * 2},
                                    {'z': 'base'}, odors, folds)
    assert none['chosen_all'] is None and none['holds'] is None


def test_paired_choice_reads_each_arm_against_its_own_base():
    R, odors = _planted_choice()
    # the arm 'w' sits on a far worse base: against the family it would never be chosen, against its own it is
    R2 = dict(R, wbase=R['base'] * 3, w=R['base'] * 3 * 0.5)
    bases = {'x': 'base', 'w': 'wbase'}
    arm, fall = E.choose_paired(R2, bases)
    assert arm == 'w' and fall == pytest.approx(N.err_of(R2['wbase']) * 0.5)
    fc = E.folds_by_choice_paired(R2, R2, bases, odors, [['a', 'b'], ['c', 'd'], ['e', 'f'], ['g', 'h']])
    assert fc['chosen_all'] == 'w' and fc['holds'] is True and fc['keep_share'] == pytest.approx(1.0)


def _vals(changes, n=4, base=1.0):
    ws = ['P3', 'P4', 'M2', 'M3'][:n]
    return {name: {w: dict(stage=base + ch[i]) for i, w in enumerate(ws)} for name, ch in changes.items()}


def test_lies_under_and_adds_to_the_fitted_model():
    tb = _vals({'A1-base': [0] * 4, 'C3141k2-base': [-0.05, -0.04, -0.06, -0.05], 'C3141k0-D-c': [-0.01] * 4})
    vals = {'T_b': tb, 'T_a': tb}
    r = E.lies_under(vals, 'C3141k2-base')
    assert r['lies_under'] is True and r['change_fitted_T_b'] == pytest.approx(-0.05)
    assert E.lies_under(vals, 'C3141k0-D-c')['lies_under'] is False
    assert E.lies_under({'T_b': tb, 'T_a': {}}, 'C3141k2-base')['lies_under'] is None
    a = E.adds_to_fitted([-0.05, -0.04, -0.06, -0.05], 0.02)
    assert a['adds'] is True and a['se'] == pytest.approx(0.01)
    assert E.adds_to_fitted([-0.025, -0.02, -0.03, -0.025], 0.03)['adds'] is False
    assert E.adds_to_fitted([], 0.02)['adds'] is None


def test_gate_rows_follow_the_rules():
    arms = [dict(context='Fk1', arm='D-c', name='Fk1-D-c', falls=True, lies_under=False, at_bound=False,
                 change_fitted_T_b=0.05, passes_guard=True),
            dict(context='A1k0', arm='D-c', name='A1k0-D-c', falls=False, lies_under=True, at_bound=False,
                 change_fitted_T_b=-0.03, passes_guard=True),
            dict(context='C3141k2', arm='base', name='C3141k2-base', falls=None, lies_under=True, at_bound=False,
                 change_fitted_T_b=-0.04, passes_guard=None),
            dict(context='Fk0p5', arm='D-c', name='Fk0p5-D-c', falls=True, lies_under=True, at_bound=True,
                 change_fitted_T_b=-0.2)]
    gr = E.gate_rows(arms)
    ow = gr['other_wirings']
    assert ow['arms'] == ['C3141k2-base', 'A1k0-D-c', 'Fk1-D-c']
    tags = [r['tag'] for r in ow['rows']]
    assert len(tags) == 4 + 8 + 8 and 'A1k0-base_megamat_real' in tags and 'C3141k2-base_megamat_M1' in tags
    assert all(r['wave'] == 'gated' and r['gate'] == 'other_wirings' and r['wiring'] in E.S_WIRINGS
               for r in ow['rows'])
    pn = gr['panels']
    assert pn['arms'] == ['A1k0-D-c', 'Fk1-D-c'] and [x['arm'] for x in pn['refused']] == ['A1k0-D-c']
    assert len(pn['rows']) == 24 and {r['context'] for r in pn['rows']} == {'Fk1'}
    assert {r['panel'] for r in pn['rows']} == set(E.PANELS) and {r['wiring'] for r in pn['rows']} == set(E.T_WIRINGS)
    five = arms[:3] + [dict(arms[0], context=c, name=f'{c}-D-c', change_fitted_T_b=-0.01 * i)
                       for i, c in enumerate(('Fk0p5', 'C3141k0'), 1)]
    assert len(E.gate_rows(five)['other_wirings']['arms']) == E.GATE_MAX_ARMS['other_wirings']
    assert len(E.gate_rows(five)['other_wirings']['rows']) <= E.GATE_BUDGETS['other_wirings']


# ---------------------------------------------------------------------------
# the outcome letters

def _pt(point, base, cls=None, near=False, **kw):
    read = cls is not None
    c = dict(point=point, base=base, read=read, pays=cls == 'pays', keeps=cls in ('keeps', 'carries'),
             carries=cls == 'carries', near_ties=['x worse'] if near else [])
    c.update(pays_firm=c['pays'] and not near, keeps_firm=c['keeps'] and not near, carries_firm=c['carries'] and not near)
    if not read:
        c.update(pays=None, keeps=None, carries=None, pays_firm=None, keeps_firm=None, carries_firm=None)
    c.update(kw)
    return c


def test_the_outcome_letters():
    pays = [_pt('J', 'F', 'pays'), _pt('B', 'F', 'pays'), _pt('J', 'A1'), _pt('B', 'A1')]
    assert E.outcome_letters(True, pays)['first'] == 'z'
    assert E.outcome_letters(False, pays)['first'] == 'c'
    assert E.outcome_letters(False, [_pt('J', 'F', 'pays'), _pt('B', 'F', 'carries')])['first'] == 'a'
    assert E.outcome_letters(False, [_pt('J', 'F', 'pays'), _pt('B', 'F', 'keeps')])['first'] == 'b'
    # a near-tie turns no letter
    lt = E.outcome_letters(False, [_pt('J', 'F', 'pays'), _pt('B', 'F', 'pays', near=True)])
    assert lt['first'] is None and lt['near_ties'] == ['B at F: x worse']
    assert E.outcome_letters(False, [_pt('J', 'F', 'pays'), _pt('B', 'F')])['first'] is None
    # beside
    pts = [_pt('J', 'F', 'pays', by_glomerulus=False), _pt('J', 'A1', 'keeps'), _pt('B', 'F', 'pays',
                                                                                  by_glomerulus=True)]
    arms = [dict(context='Fk1', arm='D-c', falls=True, passes_guard=True),
            dict(context='A1k0', arm='D-c', adds_fitted=True, passes_guard=False),
            dict(context='C3141k0', arm='base', lies_under=True, passes_guard=True, keeps=None)]
    lt = E.outcome_letters(False, pts, arms, {'J': False, 'B': True}, ['', 'rate_on low'])
    assert lt['beside'] == ['d', 'e', 'f', 'g', 'h', 'i', 'j']
    assert lt['h_inside_guard'] is False and lt['i_holds'] is False and lt['d3_dropped'] is False
    lt = E.outcome_letters(False, pays, [dict(context='Fk1', arm='D-c', falls=True, passes_guard=None)],
                           {'J': None}, [], cell_failed=True)
    assert lt['beside'] == [] and lt['d3_dropped'] is True and lt['h_inside_guard'] is None and lt['i_holds'] is None
    unread = [dict(context='A1k0', arm='D-c', adds_fitted=None), dict(context='C3141k2', arm='base', lies_under=None)]
    lt = E.outcome_letters(False, pays, unread)
    assert lt['h_inside_guard'] is None and lt['i_holds'] is None and lt['first'] == 'c'


# ---------------------------------------------------------------------------
# the lock

def test_the_locks_planned_reads_are_the_codes():
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    lock = json.loads(E.LOCK_COPY.read_text())
    prof = {**lock['points'], **lock['draws']}
    want = [{k: r[k] for k in E.LIST_KEYS} for r in E.planned_rows(prof)]
    assert lock['reads']['planned'] == want
    assert lock['reads']['n_planned'] == 176 and lock['reads']['n_listed'] == 128
    assert lock['budget'] == 261 and set(lock['stopped']) == set(E.STOPPED)
    assert lock['points']['J']['label'] == E.POINTS['J'] and lock['points']['B']['label'] == E.POINTS['B']
    assert set(lock['points']['J']['profiles']) == set(M.SITES) and set(lock['points']['B']['profiles']) == {'aplbouton'}
    assert {lock['draws'][d]['seed'] for d in ('Jd1', 'Bd1')} == {2026121701}
    assert set(lock['part_d']['contexts']) == set(E.D_CONTEXTS)
    assert lock['part_d']['contexts']['C3141k2']['pn_kws']['pn_inhadd'] == 3141.0


def _shared(path):
    try:
        return Path(path).exists()
    except OSError:
        return False


def test_the_locks_profile_hashes_are_e190s_files(monkeypatch):
    monkeypatch.delitem(M.DIRS, 'results')
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    try:
        root = M.profiles_dir()
    except Exception:
        pytest.skip('the shared directory is not on hand')
    lock = json.loads(E.LOCK_COPY.read_text())
    files = [(nm, sha) for rec in list(lock['points'].values()) + list(lock['draws'].values())
             for nm, sha in rec['profiles'].values()]
    if not all(_shared(root / f'{nm}.csv') for nm, _ in files):
        pytest.skip("E190's profile files are not on hand")
    for nm, sha in files:
        assert M._sha256_file(root / f'{nm}.csv') == sha, nm


def test_the_committed_lock_is_the_shared_copy(monkeypatch):
    monkeypatch.delitem(E.DIRS, 'results')
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    try:
        p = E.lock_path()
    except Exception:
        pytest.skip('the shared directory is not on hand')
    if not _shared(p):
        pytest.skip('no shared lock')
    assert M.amended_from(p.read_text(), E.LOCK_COPY.read_text())


@pytest.mark.skipif(QUICK, reason='reads the wirings (not a model fit, but slow on NFS)')
def test_d_weights_at_the_familys_exponent_are_the_base_weights():
    w, bw, _, rec = E.d_weights('C3141k2', 'P3')
    assert rec['same_as_base'] and np.array_equal(w['wAPLKC_unscaled'].to_numpy(), bw['wAPLKC_unscaled'].to_numpy())
    w0, bw0, _, rec0 = E.d_weights('A1k0', 'P3')
    assert not rec0['same_as_base'] and rec0['cells'] == ['wAPLKC_unscaled']
    from experiments import E183_glomerulus_apl_screen as E183
    k0, _ = E183.base_weights('K', 'P3')
    assert np.array_equal(w0['wAPLKC_unscaled'].to_numpy(), k0['wAPLKC_unscaled'].to_numpy())
    _, _, _, r1 = E.d_weights('Fk1', 'P3')
    _, _, _, r2 = E.d_weights('Fk0p5', 'P3')
    assert r1['breadth_span'] == pytest.approx(r2['breadth_span'] ** 2, rel=1e-9)
