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


# ---------------------------------------------------------------------------
# amendment a1: P2's panel reads at the fitted model from E136's saved A1 runs

from types import SimpleNamespace  # noqa: E402

LOCK_OF_RECORD_SHA256 = 'bf29b82f24ccfb226972e26d202ad0550a77eb839bf140bb734ba23d659e2c70'


def _lock_a1(planned=None):
    """A planted lock that holds amendment a1 (its 48 rows the code's)."""
    lock = _lock(planned)
    lock[E.A1_KEY] = dict(id='a1', reads=dict(listed=[{k: r[k] for k in E.LIST_KEYS}
                                                      for r in E.a1_planned_rows(_profiles())]))
    return lock


def test_a1_budgets_and_limits():
    assert E.A1_N_IDENTITY_READS == 8 and E.A1_READ_CAP == 253 and E.A1_GATED_BUDGET == 77
    assert sum(E.A1_BUDGETS.values()) == E.A1_READ_CAP and E.A1_READ_CAP + E.A1_N_IDENTITY_READS == E.BUDGET == 261
    assert {w: n for w, n in E.A1_BUDGETS.items() if w != 'gated'} == {w: d['budget'] for w, d in E.WAVES.items()
                                                                       if w != 'gated'}
    assert E.A1_BUDGETS['P2'] == 56 and E.GATE_BUDGETS == {'other_wirings': 32, 'panels': 48}
    assert E.limits(_lock_a1()) == (253, E.A1_BUDGETS) and E.limits(_lock())[0] == E.READ_CAP == 256
    assert E.limits(_lock())[1]['gated'] == 80


def test_a1_rows_are_the_locks_stopped_rows_in_the_entrys_order():
    rows = E.a1_planned_rows(_profiles())
    stopped = [r for r in E.planned_rows(_profiles()) if r['stopped'] == 'P2_panels']
    assert len(rows) == 48 and [r['tag'] for r in rows] == [r['tag'] for r in stopped]
    assert all(r['stopped'] == '' and r['wave'] == 'P2' and r['context'] == 'A1' and E.is_a1_row(r) for r in rows)
    assert [r['panel'] for r in rows[::16]] == ['apl16', 'validation2', 'mixtures']
    assert [r['point'] for r in rows[:16]] == ['J'] * 8 + ['B'] * 8
    assert [r['wiring'] for r in rows[:8]] == list(E.S_WIRINGS + E.T_WIRINGS)
    # the other rows of the plan are not a1's: P2's megamat on S, part D at A1k0, the gated rows
    assert not any(E.is_a1_row(r) for r in E.listed_rows(_profiles()))
    assert not E.is_a1_row(dict(E._row('gated', 'arm', 'A1k0', 'A1', 'A1k0', 'D-c', 'apl16', 'P3', arm='D-c'),
                                gate='panels'))


def test_a1_rows_are_listed_apart_and_only_under_a1():
    rows = E.a1_planned_rows(_profiles())
    lock, lock1 = _lock(), _lock_a1()
    E.append_reads(E.listed_rows(_profiles()), lock=lock)
    with pytest.raises(RuntimeError, match='amendment a1'):
        E.append_reads(rows, lock=lock)
    rl = E.append_reads(rows, lock=lock1)
    assert len(rl) == 176 and rl.groupby('wave').size().to_dict()['P2'] == 56
    a1 = pd.read_csv(E.out_dir() / E.READ_LIST_A1, dtype=str)
    main = pd.read_csv(E.out_dir() / E.READ_LIST, dtype=str)
    assert list(a1['tag']) == [r['tag'] for r in rows] and len(main) == 128
    assert list(a1['order'].astype(int)) == list(range(128, 176))
    # a lane under a lock without a1 (or at an older commit, which reads the first two files) never sees them
    assert len(E.read_list(lock)) == 128 and len(E.read_list(lock1)) == 176
    E.check_listed(E.read_list(lock1), lock1)
    with pytest.raises(RuntimeError, match='without amendment a1'):
        E.check_listed(E.read_list(lock1), lock)
    bad = E.read_list(lock1)
    bad.loc[bad.index[-1], 'profiles'] = '{}'
    with pytest.raises(RuntimeError, match="not amendment a1's"):
        E.check_listed(bad, lock1)
    # listed again: kept as they are
    assert len(E.append_reads(rows, lock=lock1)) == 176


def test_the_plan_under_a1_lists_its_rows_unless_its_identities_failed(monkeypatch):
    lock = _lock_a1()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    shas = {nm: sha for r in lock['reads']['planned'] for nm, sha in json.loads(r['profiles'] or '{}').values()}
    for nm in shas:
        (M.profiles_dir() / f'{nm}.csv').write_text('x')
    monkeypatch.setattr(E, '_sha256_file', lambda p: shas[Path(p).name[:-len('.csv')]])
    st = {'a1': 'failed'}
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.P_IDENTITIES:
                        st['a1'] if tuple(which) == E.A1_IDENTITIES else 'exact')
    rl = E.part_plan(log=lambda *_: None)
    assert len(rl) == 128 and not (E.out_dir() / E.READ_LIST_A1).exists()
    st['a1'] = 'missing'
    rl = E.part_plan(log=lambda *_: None)
    assert len(rl) == 176 and rl.groupby('wave').size().to_dict() == {'P1': 48, 'P2': 56, 'P3': 32, 'D1': 16,
                                                                       'D2': 8, 'D3': 16}
    assert len(pd.read_csv(E.out_dir() / E.READ_LIST_A1)) == 48


def test_a1s_identities_gate_its_rows_alone(monkeypatch):
    st = {'p': 'exact', 'a1': 'missing', 'cell': 'exact'}

    def ident(lock=None, which=E.P_IDENTITIES):
        return st['a1'] if tuple(which) == E.A1_IDENTITIES else st['cell'] if tuple(which) == (E.CELL_IDENTITY,) \
            else st['p']
    monkeypatch.setattr(E, 'identity_state', ident)
    monkeypatch.setattr(E, 'identities_of_record', lambda row: {})
    lock, lock0 = _lock_a1(), _lock()
    a1 = E.a1_planned_rows(_profiles())[0]
    others = E.listed_rows(_profiles())
    p2s = next(r for r in others if r['wave'] == 'P2')
    for r in (others[0], p2s, others[-1]):
        assert E.row_ready(r, lock)[0]
    ok, why = E.row_ready(a1, lock)
    assert not ok and "a1's identities are missing" in why
    st['a1'] = 'failed'
    ok, why = E.row_ready(a1, lock)
    assert not ok and 'dropped' in why and '(z)' in why
    assert all(E.row_ready(r, lock)[0] for r in (others[0], p2s, others[-1]))
    st['a1'] = 'exact'
    assert E.row_ready(a1, lock)[0]
    ok, why = E.row_ready(a1, lock0)
    assert not ok and 'amendment a1' in why
    # part I failed: everything stops (z), a1's rows too
    st['p'] = 'failed'
    assert not E.row_ready(a1, lock)[0]


def test_a_lane_skips_a1s_rows_when_its_identities_failed(monkeypatch):
    rows = E.listed_rows(_profiles())[:2]
    a1 = E.a1_planned_rows(_profiles())[:2]
    lock, seen = _lane(monkeypatch, rows)
    lock[E.A1_KEY] = _lock_a1()[E.A1_KEY]
    E.append_reads(a1, lock=lock)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.P_IDENTITIES:
                        'failed' if tuple(which) == E.A1_IDENTITIES else 'exact')
    assert E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None) == 2
    assert seen == [r['tag'] for r in rows]
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.P_IDENTITIES: 'exact')
    assert E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None) == 2
    assert seen[2:] == [r['tag'] for r in a1]


def test_identities_of_a1_need_a1_in_the_lock(monkeypatch):
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: _lock())
    with pytest.raises(RuntimeError, match='amendment a1'):
        E.part_identity(['A1apl16'], write=False)
    assert set(E.ALL_IDENTITIES) == set(E.IDENTITIES) | {'A1validation2', 'A1mixtures', 'A1apl16'}
    assert all(k in E.IDENTITY_FUNCS for k in E.ALL_IDENTITIES)
    # their records are kept beside part I's, under the amended lock's chain
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True, lock_sha256='A')
                                                              for k in E.P_IDENTITIES}))
    amended = dict(sha256='B', **{E.A1_KEY: dict(writing=dict(previous_lock_sha256='A'))})
    assert E.identity_state(amended) == 'exact' and E.identity_state(amended, E.A1_IDENTITIES) == 'missing'
    rec = json.loads(E.identity_path().read_text())
    rec.update({k: dict(exact=True, lock_sha256='B') for k in E.A1_IDENTITIES})
    rec['A1mixtures'] = dict(exact=False, lock_sha256='B')
    M._write_json(E.identity_path(), rec)
    assert E.identity_state(amended) == 'exact' and E.identity_state(amended, E.A1_IDENTITIES) == 'failed'


# the fitted model's panel path

def _kc_frame(vals):
    return pd.DataFrame(np.asarray(vals, dtype=float), index=pd.Index([1, 2, 3, 4], name='kc_id'),
                        columns=['pa', 'eb', '2h'])


def _start(tag='A1_validation2_P3', panel='validation2', wiring='P3', arm='A1', z=None, **info):
    on = _kc_frame([[1, 0, 0], [0, 1, 0], [0, 0, 0], [1, 1, 0]])
    off = _kc_frame([[1, 1, 0], [0, 1, 1], [0, 0, 1], [1, 1, 0]])
    return SimpleNamespace(tag=tag, source='E134:step3', wiring=wiring, input_panel=panel,
                           conditions={'on': dict(responses=on, spike_counts=on * 3),
                                       'off': dict(responses=off, spike_counts=off * 2)},
                           files=[dict(path=f'/x/{tag}_run.json', sha256='s' * 64)],
                           info=dict(dict(arm=arm, panel=panel, wiring=wiring, z=z or {'aplpn': -1.5, 'inhadd': 3.0},
                                          params={'thr': 1.0, 'apl': 2.0}, params_off={'thr': 1.0, 'apl': 0.0}),
                                     **info))


def test_the_fitted_panel_start_refuses_what_is_not_its_own(monkeypatch):
    F0 = M._e136()
    got = {}
    z = {'aplpn': -1.5, 'inhadd': 3.0}
    monkeypatch.setattr(F0, 'fitted_z', lambda arm: dict(z) if arm == 'A1' else {})

    def load(pt, claw_after=False):
        got['pt'] = pt
        return got.get('run')
    monkeypatch.setattr(F0, 'load_read', load)
    with pytest.raises(FileNotFoundError):
        E.fitted_panel_start('P3', 'validation2')
    assert tuple(got['pt']) == ('A1', 'validation2', 'P3', None)
    got['run'] = _start()
    p0, run = E.fitted_panel_start('P3', 'validation2')
    assert p0 == {'thr': 1.0, 'apl': 2.0} and run is got['run']
    for bad in (dict(arm='A2'), dict(panel='mixtures'), dict(wiring='P4'), dict(z={'aplpn': -1.5, 'inhadd': 3.1}),
                dict(z={'aplpn': -1.5})):
        got['run'] = _start(**{k: v for k, v in bad.items() if k != 'z'}, z=bad.get('z'))
        with pytest.raises(RuntimeError):
            E.fitted_panel_start('P3', 'validation2')
    for panel, wiring in (('megamat', 'P3'), ('kiwi', 'P3'), ('apl16', 'X9')):
        with pytest.raises(ValueError):
            E.fitted_panel_start(wiring, panel)


def _stub_path(monkeypatch, calls):
    """The heavy steps of E184's panel path replaced by recorders (no model is built)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E171, E183, F0 = M._e161(), M._e171(), M._e183(), M._e136()
    sizes = {'wAPLKC_unscaled': 4, 'wKCAPL_unscaled': 4, 'wAPLPN_unscaled': 2, 'wPNAPL_unscaled': 2}

    def make_built():
        wAPLKC_unscaled, wKCAPL_unscaled = np.zeros(4), np.zeros(4)
        wAPLPN_unscaled, wPNAPL_unscaled = np.zeros(2), np.zeros(2)

        def sim():
            return wAPLKC_unscaled, wKCAPL_unscaled, wAPLPN_unscaled, wPNAPL_unscaled
        rv = SimpleNamespace(kc=SimpleNamespace(thr=np.full(4, 7.0)))
        return SimpleNamespace(sim=sim, info={}, vars=lambda: (None, rv, None))

    def cells_of(built):
        return {n: c.cell_contents.tolist() for n, c in zip(built.sim.__code__.co_freevars, built.sim.__closure__)}

    st = _start()

    def build_family(wiring, panel, params, extra_kws=None, **kw):
        calls.append(('build_family', wiring, panel, dict(params), dict(extra_kws or {}), kw))
        return make_built()

    def hold_arm(built, p0, targets, size, label=None, **kw):
        calls.append(('hold_arm', cells_of(built), dict(p0), tuple(targets), size, label, kw))
        c = st.conditions
        return dict(params={'thr': 1.1, 'apl': 2.2}, params_off={'thr': 1.1, 'apl': 0.0}, thr_factor=1.1,
                    apl_factor=1.1, n_sims=3, at_bound_thr=False, at_bound_apl=False,
                    on=(c['on']['responses'], c['on']['spike_counts']),
                    off=(c['off']['responses'], c['off']['spike_counts']))

    def run_stages(point, built, p, poff, **kw):
        calls.append(('run_stages', tuple(point), cells_of(built), dict(p), dict(poff), kw))
        return {c: dict(responses=st.conditions[c]['responses'], spike_counts=st.conditions[c]['spike_counts'])
                for c in ('on', 'off')}
    monkeypatch.setattr(R, 'require_lock', lambda: calls.append(('require_lock',)) or {'lock': 1})
    monkeypatch.setattr(B, 'panel_input', lambda panel: calls.append(('panel_input', panel)) or
                        pd.DataFrame(np.zeros((5, 3))))
    monkeypatch.setattr(F0, 'read_targets', lambda w, p, n, lk: calls.append(('read_targets', w, p, n, lk)) or
                        (5, 3, 0.4, 0.25))
    monkeypatch.setattr(E171, 'base_kws', lambda b, w, p, orn=None: calls.append(('base_kws', b, w, p)) or
                        {'pn_inhadd': 3141.0, 'arm': f'{b}{w}{p}'})
    monkeypatch.setattr(B, 'build_family', build_family)
    monkeypatch.setattr(E161, 'hold_arm', hold_arm)
    monkeypatch.setattr(B, 'run_stages', run_stages)
    monkeypatch.setattr(E183, '_peak_rss_gb', lambda: 0.5)
    weights = {n: pd.Series(np.arange(k, dtype=float) + i) for i, (n, k) in enumerate(sizes.items())}
    return st, weights


def test_the_fitted_panel_path_is_e184s_from_its_start(monkeypatch):
    calls = []
    st, weights = _stub_path(monkeypatch, calls)
    p0 = {k: float(v) for k, v in st.info['params'].items()}
    E171, E184 = M._e171(), M._e184()
    monkeypatch.setattr(E171, 'start_of', lambda b, w, p: calls.append(('start', b, w, p)) or (dict(p0), st))
    theirs = E184.hold_and_run_panel('A1', 'P3', 'validation2', weights, 'E192 x')
    c184 = [c for c in calls if c[0] != 'start']
    assert ('start', 'A1', 'P3', 'validation2') in calls
    calls.clear()
    monkeypatch.setattr(E, 'fitted_panel_start', lambda w, p: calls.append(('start', w, p)) or (dict(p0), st))
    mine = E.hold_and_run_fitted_panel('P3', 'validation2', weights, 'E192 x')
    assert calls[1] == ('start', 'P3', 'validation2')
    assert [c for c in calls if c[0] != 'start'] == c184
    for k in ('params', 'params_off', 'targets', 'read_targets', 'start_params'):
        assert mine[k] == theirs[k], k
    assert mine['start_run'] is st and np.array_equal(mine['thresholds'], theirs['thresholds'])
    assert mine['built'].info['e183_weights_sha256'] == theirs['built'].info['e183_weights_sha256']
    assert mine['build'] is None and mine['apl_off'] is None and mine['potentials'] is None
    # the weights were set in place before the hold and the run
    held = next(c for c in calls if c[0] == 'hold_arm')[1]
    assert held['wAPLPN_unscaled'] == weights['wAPLPN_unscaled'].tolist()
    with pytest.raises(ValueError):
        E.hold_and_run_fitted_panel('P3', 'megamat', weights, 'x')


def test_run_read_sends_the_fitted_model_off_megamat_to_a1s_path(monkeypatch):
    seen = []
    monkeypatch.setattr(M, 'row_profiles', lambda row: {})
    monkeypatch.setattr(M, 'point_weights', lambda ctx, w, profs, **kw: ({'w': ctx}, {}, None, {}))
    monkeypatch.setattr(E, 'hold_and_run_fitted_panel', lambda w, p, weights, label: seen.append(('a1', w, p)) or {})
    monkeypatch.setattr(M, 'hold_and_run', lambda ctx, w, p, weights, W, label: seen.append(('e190', ctx, w, p)) or {})
    a1 = E.a1_planned_rows(_profiles())[0]
    E.run_read(a1)
    p2 = next(r for r in E.listed_rows(_profiles()) if r['wave'] == 'P2')
    E.run_read(p2)
    p1 = E.listed_rows(_profiles())[0]
    E.run_read(p1)
    assert seen == [('a1', a1['wiring'], 'apl16'), ('e190', 'A1', p2['wiring'], 'megamat'),
                    ('e190', 'F', p1['wiring'], 'apl16')]


def test_a1s_identity_is_the_start_run_through_the_path(monkeypatch):
    st = _start(tag='A1_apl16_P3', panel='apl16')
    w = {c: pd.Series([1.0, 2.0]) for c in M._e183().CELLS}
    monkeypatch.setattr(M, 'point_weights', lambda ctx, wiring, profs, all_sites=False: (dict(w), dict(w), None, {}))
    out = {c: dict(responses=st.conditions[c]['responses'].copy(), spike_counts=st.conditions[c]['spike_counts'].copy())
           for c in ('on', 'off')}
    rr = dict(out=out, start_run=st, targets=(5, 3, 0.4, 0.25),
              hold=dict(thr_factor=1.0, apl_factor=1.0, n_sims=2), params=dict(st.info['params']),
              params_off=dict(st.info['params_off']), start_params=dict(st.info['params']), seconds=1.0,
              peak_rss_gb=0.5)
    got = {}
    monkeypatch.setattr(E, 'hold_and_run_fitted_panel', lambda wiring, panel, weights, label:
                        got.update(wiring=wiring, panel=panel) or rr)
    rec = E.identity_fitted_panel('apl16')
    assert got == dict(wiring='P3', panel='apl16') and rec['exact'] and rec['exact_e189']
    assert rec['against'] == 'A1_apl16_P3' and rec['params_equal_start'] and rec['params_off_equal_start']
    assert rec['against_run_json_sha256'] == 's' * 64
    out['on']['spike_counts'].iloc[0, 0] = 9.0
    rec = E.identity_fitted_panel('apl16')
    assert not rec['exact'] and rec['differ']['on_spike_counts'] == 1


# the classes and letters under a1

def test_by_glomerulus_under_a1_needs_validation2_and_the_apl16_somata_with_apl_on():
    ws = E.T_WIRINGS
    draws = [_pv(0.0, ws), _pv(0.0, ws)]
    one = _pv({'validation2/on': -0.05}, ws)
    assert E.by_glomerulus(one, draws)['by_glomerulus'] is True
    assert E.by_glomerulus(one, draws, require=E.A1_BY_GLOMERULUS_KEYS)['by_glomerulus'] is False
    both = _pv({'validation2/on': -0.05, 'apl16/on': -0.05}, ws)
    assert E.by_glomerulus(both, draws, require=E.A1_BY_GLOMERULUS_KEYS)['by_glomerulus'] is True
    off = _pv({'apl16/off': -0.2}, ws)
    bg = E.by_glomerulus(off, draws, require=E.A1_BY_GLOMERULUS_KEYS)
    assert bg['by_glomerulus'] is False and bg['per']['apl16/apl16/off']['holds']
    # (e) on validation2, outside a near-tie
    assert E.fails_draw_firmly(E.by_glomerulus(_pv(0.0, ws), draws)['per']) is True
    assert E.fails_draw_firmly(E.by_glomerulus(one, draws)['per']) is False
    near = E.by_glomerulus(_pv({'validation2/on': -0.02}, ws, jitter=0.02), draws)['per']
    assert near['validation2/validation2/on']['draws'][0]['near_tie'] and E.fails_draw_firmly(near) is False
    assert E.fails_draw_firmly({}) is None


def test_the_firm_panel_class_and_the_fitted_models_class():
    base = _pv(0.0)
    lab = E.panel_class_label_firm
    assert lab(E.panel_classes(E.panel_changes(_pv({'validation2/on': 0.06}), base), [])) == 'pays'
    assert lab(E.panel_classes(E.panel_changes(_pv({'apl16/on': -0.06}), base), [])) == 'carries'
    assert lab(E.panel_classes(E.panel_changes(_pv({'apl16/off': -0.2}), base), [])) == 'keeps the panels'
    assert lab(E.panel_classes(E.panel_changes(_pv({'cmix/on': 0.03}, jitter=0.02), base), [])) is None
    assert lab(E.panel_classes(E.panel_changes(_pv({'apl16/on': -0.051}, jitter=0.02), base), [])) is None
    assert lab(E.panel_classes(E.panel_changes(_pv(0.0), base), ['rate_on low'])) == 'neither'
    assert lab(E.panel_classes({}, [])) is None
    g = dict(stage_worse=[], guard_worse=['kc_soma'])
    assert E.adds_fitted_keeps_panels(True, g, True) is True
    assert E.adds_fitted_keeps_panels(True, g, True, a1=True) is False
    assert E.adds_fitted_keeps_panels(True, dict(stage_worse=[], guard_worse=[]), None, a1=True) is None
    assert E.adds_fitted_keeps_panels(False, {}, None, a1=True) is False
    assert E.fall_near_tie(dict(change_T_b=-0.03, se_T_b=0.002, change_T_a=-0.04, se_T_a=0.003)) is False
    assert E.fall_near_tie(dict(change_T_b=-0.03, se_T_b=0.006, change_T_a=-0.04, se_T_a=0.003)) is True
    assert E.fall_near_tie(dict(change_T_b=None, se_T_b=None, change_T_a=-0.04, se_T_a=0.003)) is None


def _four(fam='pays', fit='pays', **kw):
    return [_pt('J', 'F', fam, **kw), _pt('B', 'F', fam, **kw), _pt('J', 'A1', fit, **kw), _pt('B', 'A1', fit, **kw)]


def test_the_first_letter_under_a1():
    L = E.outcome_letters
    # (c) reads all four pairs; while the fitted model's are unread it is not given
    assert L(False, _four(), a1=True)['first'] == 'c'
    lt = L(False, _four(fit=None), a1=True)
    assert lt['first'] is None and lt['pairs_named'] == ['J at A1: no class', 'B at A1: no class']
    # a1's identities failed: the family's pairs alone
    assert L(False, _four(fit=None), a1=True, a1_dropped=True)['first'] == 'c'
    # no first letter while a listed panel read of part P is open; (z) still stops
    lt = L(False, _four(), a1=True, open_panel_reads=3)
    assert lt['first'] is None and '3 listed panel reads' in lt['first_blocked']
    assert L(True, _four(), a1=True, open_panel_reads=3)['first'] == 'z'
    # (b): keeps firmly, does not carry firmly (a carry inside its noise gives (b) now, no letter before)
    soft = _pt('J', 'A1', 'carries', near=False, carries_firm=False, near_ties=['apl16/apl16/on lower'],
               adds_fitted_keeps_panels=True)
    pts = [_pt('J', 'F', 'pays'), _pt('B', 'F', 'pays'), soft, _pt('B', 'A1', 'pays')]
    assert L(False, pts)['first'] is None
    lt = L(False, pts, a1=True)
    assert lt['first'] == 'b' and lt['first_pairs'] == [dict(point='J', base='A1', holds=True, megamat_class=(
        'adds to the fitted model and keeps its panels'))]
    # (a) a pair carries firmly, with its megamat class beside
    lt = L(False, [_pt('J', 'F', 'carries', improves_by_rule_3=False)] + _four()[1:], a1=True)
    assert lt['first'] == 'a' and lt['first_pairs'][0]['megamat_class'] == 'improves by rule 3'
    # a near-tie on a pay: no first letter, the near-tie named
    lt = L(False, [_pt('J', 'F', 'pays', near=True)] + _four()[1:], a1=True)
    assert lt['first'] is None and lt['near_ties'] == ['J at F: x worse']
    # a pair that neither pays nor keeps is named
    neither = dict(_pt('B', 'A1', 'pays'), pays=False, pays_firm=False, keeps=False, keeps_firm=False)
    lt = L(False, _four()[:3] + [neither], a1=True)
    assert lt['first'] is None and lt['pairs_named'] == ['B at A1: neither pays nor keeps the panels']


def test_the_letters_beside_under_a1():
    L = E.outcome_letters
    # (d) on firm classes only
    assert 'd' in L(False, _four(fit='keeps'), a1=True)['beside']
    pts = [_pt('J', 'F', 'pays', near=True), _pt('B', 'F', 'pays'), _pt('J', 'A1', 'keeps'), _pt('B', 'A1', 'pays')]
    lt = L(False, pts, a1=True)
    assert 'd' not in lt['beside'] and any(x.startswith('(d) J') for x in lt['near_ties_letters'])
    assert 'd' in L(False, pts)['beside']
    assert 'd' not in L(False, _four(fit='keeps'), a1=True, a1_dropped=True)['beside']

    # (e) on validation2, outside a near-tie
    def per(beaten, near):
        return {'validation2/validation2/on': dict(draws=[dict(beaten=True, near_tie=False),
                                                          dict(beaten=beaten, near_tie=near)], holds=beaten),
                'apl16/apl16/on': dict(draws=[dict(beaten=False, near_tie=False)] * 2, holds=False)}
    fam = [_pt('J', 'F', 'pays', by_glomerulus_per=per(False, False), by_glomerulus=False)] + _four()[1:]
    assert 'e' in L(False, fam, a1=True)['beside']
    fam[0]['by_glomerulus_per'] = per(False, True)
    lt = L(False, fam, a1=True)
    assert 'e' not in lt['beside'] and any(x.startswith('(e) J') for x in lt['near_ties_letters'])
    fam[0]['by_glomerulus_per'] = per(True, False)
    assert 'e' not in L(False, fam, a1=True)['beside']
    # (g), (h), (i) outside near-ties; (h)'s 'inside the guard' and (i)'s 'holds' against the fitted model
    arms = [dict(context='Fk1', arm='D-c', name='Fk1-D-c', falls=True, passes_guard=True, falls_near_tie=True),
            dict(context='A1k0', arm='D-c', name='A1k0-D-c', adds_fitted=True, adds_fitted_near_tie=True,
                 passes_guard=True, passes_guard_fitted=False),
            dict(context='C3141k0', arm='base', name='C3141k0-base', lies_under=True, lies_under_near_tie=True,
                 passes_guard=True, passes_guard_fitted=True, keeps=True)]
    lt = L(False, _four(), arms, a1=True)
    assert not {'g', 'h', 'i'} & set(lt['beside']) and len(lt['near_ties_letters']) == 3
    assert lt['h_inside_guard'] is False and lt['i_holds'] is False and lt['panels_not_read'] == ['C3141k0-base']
    for a, k in zip(arms, ('falls_near_tie', 'adds_fitted_near_tie', 'lies_under_near_tie')):
        a[k] = False
    lt = L(False, _four(), arms, a1=True)
    assert {'g', 'h', 'i'} <= set(lt['beside'])
    assert lt['h_inside_guard'] is False and lt['i_holds'] is True
    arms[1]['passes_guard_fitted'] = True
    assert L(False, _four(), arms, a1=True)['h_inside_guard'] is True
    # without a1 the lock of record's letters stand
    assert L(False, _four(), arms)['h_inside_guard'] is True


def test_open_panel_reads_count_a1s_rows_unless_dropped():
    lock = _lock_a1()
    planned = [r for r in lock['reads']['planned'] if r['wave'] in ('P1', 'P3')]
    a1 = [r['tag'] for r in E.a1_listed(lock)]
    done = {r['tag'] for r in planned}
    assert E.open_panel_reads(lock, done) == a1
    assert E.open_panel_reads(lock, done, a1_dropped=True) == []
    assert E.open_panel_reads(lock, done | set(a1)) == []
    assert len(E.open_panel_reads(_lock(), set())) == 80


# the gates under a1

def test_the_gates_under_a1_list_whole_arms_within_77():
    def arm(ctx, a='D-c', **kw):
        return dict(dict(context=ctx, arm=a, name=f'{ctx}-{a}', falls=True, lies_under=False, at_bound=False,
                         change_fitted_T_b=-0.01, passes_guard=False), **kw)
    arms = [arm('Fk1', change_fitted_T_b=-0.05, passes_guard=True), arm('Fk0p5', change_fitted_T_b=-0.04,
                                                                        passes_guard=True),
            arm('A1k0', change_fitted_T_b=-0.03), arm('C3141k0', change_fitted_T_b=-0.02)]
    gr = E.gate_rows(arms, a1=True)
    ow, pn = gr['other_wirings'], gr['panels']
    assert ow['arms'] == ['Fk1-D-c', 'Fk0p5-D-c', 'A1k0-D-c', 'C3141k0-D-c'] and len(ow['rows']) == 32
    assert pn['arms'] == ['Fk1-D-c'] and len(pn['rows']) == 24
    assert pn['not_listed'] == [dict(arm='Fk0p5-D-c', reads=24, why="would pass the gated wave's 77 (amendment a1)")]
    # every arm with its base, whole
    for name in pn['arms']:
        ctx = name.split('-', 1)[0]
        assert {(r['label'], r['panel']) for r in pn['rows'] if r['context'] == ctx} == \
            {(a, p) for a in ('D-c', 'base') for p in E.PANELS}
    # the refusals at the panels: A1k0 named in a1, the cell as in the lock of record
    arms2 = [arm('A1k0', change_fitted_T_b=-0.05, passes_guard=True), arm('C3141k2', change_fitted_T_b=-0.04,
                                                                          passes_guard=True)]
    ref = E.gate_rows(arms2, a1=True)['panels']['refused']
    assert ref[0] == dict(arm='A1k0-D-c', why=E.A1K0_REFUSED) and 'no panel path' in ref[1]['why']
    assert 'no panel path' in E.gate_rows(arms2)['panels']['refused'][0]['why']
    # rows listed before count toward the 77 and their gate's limit, and are not listed again
    before = {r['tag']: 'other_wirings' for r in ow['rows']}
    before.update({f'x{i}': 'panels' for i in range(40)})
    gr2 = E.gate_rows(arms, a1=True, listed_before=before)
    assert gr2['other_wirings']['rows'] == [] and gr2['other_wirings']['arms'] == [a['name'] for a in arms]
    assert gr2['panels']['rows'] == [] and [x['arm'] for x in gr2['panels']['not_listed']] == ['Fk1-D-c', 'Fk0p5-D-c']
    assert "gate's 48" in gr2['panels']['not_listed'][0]['why']


def test_the_gated_wave_is_77_under_a1():
    lock = _lock_a1()
    g = [dict(E._row('gated', 'arm', c, 'F', c, a, p, w, arm=a), gate='panels' if p != 'megamat' else 'other_wirings')
         for c in ('Fk1', 'Fk0p5') for a in ('D-c', 'base') for p in E.PANELS for w in E.T_WIRINGS]
    g += [dict(E._row('gated', 'arm', c, 'F', c, a, 'megamat', w, arm=a), gate='other_wirings')
          for c in ('Fk1', 'Fk0p5', 'A1k0', 'C3141k0') for a in ('D-c', 'base') for w in E.S_WIRINGS]
    g = [dict(r, base=E.D_CONTEXTS[r['context']]['start']) for r in g]
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads(g, lock=lock)
    assert len(E.append_reads(g, lock=_lock())) == 80


# the lock and its copy

def test_an_amendment_is_written_over_the_lock_and_copied_only_onto_the_lock_before_it(monkeypatch, tmp_path):
    lock_copy = tmp_path / 'E192_lock.json'
    monkeypatch.setattr(E, 'LOCK_COPY', lock_copy)
    old = E._lock_text(dict(a=1, b=dict(c=[1, 2.5]), previous_lock_sha256='p'))
    lock_copy.write_text(old)
    E.lock_path().write_text(old)
    rec = E.write_amendment(dict(id='a1', x=1))
    new = lock_copy.read_text()
    assert new.startswith(old.rstrip()[:-1].rstrip()) and M.amended_from(new, old)
    assert rec[E.A1_KEY]['writing']['previous_lock_sha256'] == M._sha_text(old)
    assert E.lock_path().read_text() == old           # the shared copy waits for the commit
    # a lane holding the lock before it accepts the amended shared copy (the shared copy amended from its own)
    lock_copy.write_text(old)
    E.lock_path().write_text(new)
    assert E.require_lock(check_git=False)['results_sha256'] == M._sha_text(new)
    # copy_lock: refused onto anything but the lock before it, and it never undoes an amendment
    lock_copy.write_text(new)
    E.lock_path().write_text(old)
    assert E.copy_lock(check_git=False) == M._sha_text(new) and E.lock_path().read_text() == new
    assert E.copy_lock(check_git=False) == M._sha_text(new)
    E.lock_path().write_text(E._lock_text(dict(a=2)))
    with pytest.raises(PermissionError):
        E.copy_lock(check_git=False)
    lock_copy.write_text(old)
    E.lock_path().write_text(new)
    with pytest.raises(PermissionError):
        E.copy_lock(check_git=False)
    with pytest.raises(RuntimeError, match='already'):
        M.amended_lock(json.loads(new), dict(id='a1'), 'x')


def test_a1_section_is_the_amendments_text(tmp_path):
    p = tmp_path / 'experiment_priorities.md'
    p.write_text('\n'.join([
        '1. **E192 — x.**', '   body', '   Status: approved.', '', '   *Amendment a1 (viki).* text', '   - a',
        '   *The open points, as ruled in amendment a1 (one row per id):*', '', '   | id | ruling |', '   |---|---|',
        '   | order | confirmed |', '', '   - viki 02:40: a later status line', '2. **E191 — y.**', '   body']) + '\n')
    sec = E.a1_section(p)
    assert sec.startswith('*Amendment a1 (viki).* text') and sec.rstrip().endswith('| order | confirmed |')
    assert 'later status' not in sec


def test_the_committed_lock_holds_a1_over_the_lock_of_record():
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    lock = json.loads(E.LOCK_COPY.read_text())
    if E.A1_KEY not in lock:
        pytest.skip('amendment a1 is not written yet')
    before = {k: v for k, v in lock.items() if k != E.A1_KEY}
    assert M._sha_text(E._lock_text(before)) == LOCK_OF_RECORD_SHA256
    assert list(lock)[-1] == E.A1_KEY and M.amended_from(E.LOCK_COPY.read_text(), E._lock_text(before))
    am = lock[E.A1_KEY]
    assert am['writing']['previous_lock_sha256'] == LOCK_OF_RECORD_SHA256
    prof = {**lock['points'], **lock['draws']}
    assert am['reads']['listed'] == [{k: r[k] for k in E.LIST_KEYS} for r in E.a1_planned_rows(prof)]
    assert [r['tag'] for r in am['reads']['listed']] == [r['tag'] for r in lock['reads']['planned']
                                                         if r['stopped'] == 'P2_panels']
    assert am['reads']['n'] == 48 and am['reads']['file'] == E.READ_LIST_A1
    assert len(am['starts']) == 24 and len({s['tag'] for s in am['starts']}) == 24
    assert {(s['panel'], s['wiring']) for s in am['starts']} == {(p, w) for p in E.PANELS for w in E.ALL_WIRINGS}
    assert all(s['tag'] == f"A1_{s['panel']}_{s['wiring']}" and len(s['run_json_sha256']) == 64 for s in am['starts'])
    assert len({json.dumps(s['coordinates'], sort_keys=True) for s in am['starts']}) == 1
    assert am['identities']['which'] == list(E.A1_IDENTITIES)
    assert am['budgets']['read_cap'] == 253 and am['budgets']['n_identity_reads'] == 8 and am['budgets']['gated'] == 77
    assert [o['id'] for o in am['open_points']] == [o['id'] for o in lock['open_points']]
    assert am['text']['sha256'] == M._sha_text(am['text']['text']) and am['text']['text'].startswith('*Amendment a1')


# ---------------------------------------------------------------------------
# the write-up's tables and the archive

def test_writeup_names_wirings_and_bases():
    assert E.writeup_wirings('F-Jd1') == E.T_WIRINGS and E.writeup_wirings('F-J') == E.ALL_WIRINGS
    assert E.writeup_wirings('A1-B') == E.ALL_WIRINGS and E.writeup_wirings('family') == E.ALL_WIRINGS
    assert E.writeup_base_of('A1-J') == E.FITTED_NAME and E.writeup_base_of('F-B') == 'family'
    assert E.writeup_base_of('F-Bd2') == 'family' and E.writeup_base_of(E.FITTED_NAME) == 'family'


def test_apl16_summary_on_planted_rows():
    """Per name the eight wirings and T's four, each column's mean, least and largest, and the flags by wiring."""
    rows = []
    for i, w in enumerate(E.ALL_WIRINGS):
        rows.append(dict(name='F-J', wiring=w, rate_on=0.06 + 0.001 * i, rate_rho_on=0.4 + 0.05 * i, cal_loss=0.07,
                         realism_flag=np.nan))
    for i, w in enumerate(E.T_WIRINGS):
        rows.append(dict(name='F-Jd1', wiring=w, rate_on=0.07, rate_rho_on=0.27 if w == 'P3' else 0.5, cal_loss=0.08,
                         realism_flag='response rate rho, APL on, 0.27 (below 0.37)' if w == 'P3' else np.nan))
    s = E.apl16_summary(pd.DataFrame(rows)).set_index(['name', 'reading'])
    assert set(s.index) == {('F-J', 'all8'), ('F-J', 'T'), ('F-Jd1', 'T')}
    a = s.loc[('F-J', 'all8')]
    assert a['n'] == 8 and a['rate_on_min'] == pytest.approx(0.06) and a['rate_on_max'] == pytest.approx(0.067)
    assert a['rate_rho_on_mean'] == pytest.approx(np.mean([0.4 + 0.05 * i for i in range(8)]))
    t = s.loc[('F-J', 'T')]
    assert t['n'] == 4 and t['rate_on_min'] == pytest.approx(0.064) and t['n_flagged'] == 0
    d = s.loc[('F-Jd1', 'T')]
    assert d['n_flagged'] == 1 and json.loads(d['flags']) == {'P3': 'response rate rho, APL on, 0.27 (below 0.37)'}
    assert d['rate_rho_on_min'] == pytest.approx(0.27) and 'rate_off_mean' not in s.columns
    assert E.apl16_summary(pd.DataFrame()).empty


def test_panel_summary_on_planted_rows():
    """Levels on the eight wirings and on T, each against its base on the same wirings; the draws on T alone; the
    bases with no change."""
    key = 'validation2/validation2/on'
    rows = []
    for i, w in enumerate(E.ALL_WIRINGS):
        rows += [dict(name='family', key=key, wiring=w, error=1.10),
                 dict(name=E.FITTED_NAME, key=key, wiring=w, error=1.07),
                 dict(name='F-J', key=key, wiring=w, error=1.10 + (0.06 if w in E.T_WIRINGS else 0.02)),
                 dict(name='A1-J', key=key, wiring=w, error=1.07 + 0.01 * (i % 2))]
    rows += [dict(name='F-Jd1', key=key, wiring=w, error=1.06) for w in E.T_WIRINGS]
    s = E.panel_summary(pd.DataFrame(rows))
    assert set(s['views']) == {'strength'}
    allv = pd.DataFrame(rows).assign(views='all')
    allv.loc[allv['name'] == 'F-J', 'error'] += 0.3
    s2 = E.panel_summary(pd.concat([pd.DataFrame(rows).assign(views='strength'), allv], ignore_index=True))
    s2 = s2.set_index(['name', 'key', 'views', 'reading'])
    assert s2.loc[('F-J', key, 'all', 'all8')]['change'] == pytest.approx(0.34)
    assert s2.loc[('F-J', key, 'strength', 'all8')]['change'] == pytest.approx(0.04)
    s = s.set_index(['name', 'key', 'reading'])
    fj8, fjT = s.loc[('F-J', key, 'all8')], s.loc[('F-J', key, 'T')]
    assert fj8['change'] == pytest.approx(0.04) and fj8['base'] == 'family' and fj8['base_level'] == pytest.approx(1.10)
    assert fjT['change'] == pytest.approx(0.06) and fjT['se'] == pytest.approx(0.0)
    a1 = s.loc[('A1-J', key, 'all8')]
    assert a1['base'] == E.FITTED_NAME and a1['change'] == pytest.approx(0.005)
    assert ('F-Jd1', key, 'all8') not in s.index
    d = s.loc[('F-Jd1', key, 'T')]
    assert d['change'] == pytest.approx(-0.04) and d['level'] == pytest.approx(1.06)
    assert pd.isna(s.loc[('family', key, 'all8')]['change']) and pd.isna(s.loc[(E.FITTED_NAME, key, 'T')]['change'])
    assert E.panel_summary(pd.DataFrame()).empty


def test_writeup_refuses_without_a_score():
    with pytest.raises(RuntimeError, match='run --part score first'):
        E.part_writeup(log=lambda *a: None)


def test_archive_registers_e192():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[E.EXPERIMENT] == ('variants.csv',)
    assert E.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[E.EXPERIMENT]
    for c in ('context', 'label', 'panel', 'wiring', 'wave', 'kind', 'point', 'base', 'arm', 'profiles', 'start',
              'exponent', 'hold_form', 'apl_bracket', 'start_run', 'apl_inh_divisive', 'apl_factor', 'thr_factor',
              'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale'):
        assert c in A.PARAM_COLS, c
