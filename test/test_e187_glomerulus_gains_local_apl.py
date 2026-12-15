"""Tests of experiments/E187_glomerulus_gains_local_apl.py (E187, the per-glomerulus gains inside a local APL), on
planted values, runs and files: the arms, steps and reads, the gains' specs and controls, the weights set in place,
part I's record and its key (the lock), the class 'the local APL changes what the gain does', the order's, the outcome,
the gates' listings, the entry's text and the lock's rewrite. No model is run."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E187_glomerulus_gains_local_apl as M

T = ('P3', 'P4', 'M2', 'M3')


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch, tmp_path):
    """No test here runs the model (the simulator builders raise); the results folders are temporary ones."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as PM

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (E83, 'wiring_parts'), (B, 'build_family'),
                      (PM, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')


# ---------------------------------------------------------------------------
# the arms, steps and reads

def test_arms_steps_and_reads():
    tests = [a for a in M.ARMS.values() if a.role == 'test']
    assert len(tests) == 8 and set(M.STEP1) == {a.name for a in tests}
    assert sorted({a.gain for a in tests}) == sorted(M.GAINS)
    assert {a.context for a in tests} == {'L0', 'G'}
    jobs = M.planned_reads('1')
    assert len(jobs) == 36
    assert sum(1 for a, _ in jobs if a.startswith('L0-')) == 20 and sum(1 for a, _ in jobs if a.startswith('G-')) == 16
    assert {w for a, w in jobs if a.startswith('G-')} == set(T)
    assert {w for a, w in jobs if a.startswith('L0-')} == set(T) | {'real'}
    # step 2 at most 44 reads: the four controls in L0 (5 wirings) and G (4), P reversed under one APL on T
    assert sum(len(M.context_wirings(M.ARMS[a].context)) for a in M.STEP2) == 44
    for a in M.ARMS:
        assert '_' not in a and M.parse_tag(M.read_tag(a, 'P3')) == (a, 'megamat', 'P3')
    with pytest.raises(ValueError):
        M.read_tag('L0-C-aplbouton-d1', 'P3', 'validation2')       # step 3's panels come by amendment
    assert M.ARMS['L0-C-aplbouton-d1'].control == ('L0-P-aplbouton-d1',)
    assert M.ARMS['G-E-aplbouton-x2'].control == ('G-X8a-aplbouton-x2',)
    assert M.ARMS['G-Cr-kcapl-d1'].control == ('G-Pr-kcapl-d1',)
    assert M.one_apl_of('F-Pr-boutonapl-d1') == 'one-Pr-boutonapl-d1'
    assert M.one_apl_of('F-P-aplbouton-d1') == 'F-P-aplbouton-d1'        # on record in the screen
    assert M.planned_reads('base') == []
    assert M.planned_reads('base', missing_bases={'G': ['M2']}) == [('G-base', 'M2')]
    listing = dict(reads=[['G-Pr-kcapl-d1', 'P4'], ['one-Pr-kcapl-d1', 'P3'], ['L0-P-aplbouton-d1', 'real']])
    assert M.planned_reads('2', listing=listing) == [('L0-P-aplbouton-d1', 'real'), ('G-Pr-kcapl-d1', 'P4'),
                                                     ('one-Pr-kcapl-d1', 'P3')]


def test_gain_specs_are_the_screens():
    from experiments import E183_glomerulus_apl_screen as E183
    for g in M.GAINS:
        assert M.gain_spec(g) is E183.ARMS[g]
    s = M.gain_spec('F-Pr-kcapl-d1')
    assert s.parts == (E183.Part('P', 'kcapl', 'd1', -1),) and s.base == 'F'
    # C reversed in the screen is C with sign -1 at dose 1, as P reversed is P
    assert E183.ARMS['F-Cr-kcapl-d1'].parts == (E183.Part('C', 'kcapl', 'd1', -1),)
    assert E183.ARMS['F-P-aplbouton-d1'].parts == (E183.Part('P', 'aplbouton', 'd1', 1),)
    assert E183.ARMS['F-X8a-aplbouton-x2'].parts == (E183.Part('X8_1', 'aplbouton', 'x2', 1),)
    assert set(M.PROFILES) == {p.profile for g in list(M.GAINS) + list(M.CONTROL_OF.values())
                               for p in M.gain_spec(g).parts}


def _fake_built(n_claws=12, n_boutons=6):
    rng = np.random.default_rng(5)
    wAPLKC_unscaled, wKCAPL_unscaled = rng.uniform(0.5, 2, (n_claws, 1)), rng.uniform(0.5, 2, (1, n_claws))
    wAPLPN_unscaled, wPNAPL_unscaled = rng.uniform(0.5, 2, (n_boutons, 1)), rng.uniform(0.5, 2, (1, n_boutons))

    def sim(p):
        return wAPLKC_unscaled, wKCAPL_unscaled, wAPLPN_unscaled, wPNAPL_unscaled
    return SimpleNamespace(sim=sim, info={})


def test_set_cells_in_place():
    b = _fake_built()
    cells = dict(zip(b.sim.__code__.co_freevars, b.sim.__closure__))
    ids = {k: id(cells[k].cell_contents) for k in cells}
    w = {k: pd.Series(np.arange(1.0, 1.0 + cells[k].cell_contents.size)) for k in cells}
    M._set_cells(b, w)
    for k in cells:
        assert id(cells[k].cell_contents) == ids[k]                  # the arrays the simulator scales, in place
        assert np.array_equal(cells[k].cell_contents.ravel(), w[k].to_numpy())
    assert set(b.info['e183_weights_sha256']) == set(cells) and b.info['base'] == 'F'
    assert all(b.info['e183_built_weights_sha256'][k] != b.info['e183_weights_sha256'][k] for k in cells)
    with pytest.raises(RuntimeError):
        M._set_cells(b, {k: pd.Series(np.ones(3)) for k in cells})
    assert set(M._au_weights(w)) == {'wAPLKC', 'wKCAPL', 'wAPLPN', 'wPNAPL'}


# ---------------------------------------------------------------------------
# part I

def _frame(vals, odors=('eb', 'pa')):
    idx = pd.Index([1, 2, 3], name='kc_id')
    return pd.DataFrame(np.asarray(vals, dtype=float).reshape(3, len(odors)), index=idx, columns=list(odors))


def _conds(k=0.0):
    c = {}
    for cond in ('on', 'off'):
        s = _frame([0, 1, 2, 3, 4, 5 + k])
        c[cond] = dict(spike_counts=s, responses=(s >= 2).astype(float))
    return c


def test_identity_record():
    params = dict(fixed_thr=27.9, wAPLKC_scale=0.25)
    saved = SimpleNamespace(tag='U0_megamat_P3', source='E134:step3', conditions=_conds(),
                            info=dict(params=dict(params), params_off=dict(params, wAPLKC_scale=0.0), lock_sha256='x',
                                      hold=dict(thr_factor=1.0, apl_factor=0.8, n_sims=8)))
    pot = pd.DataFrame(np.ones((2, 3)))
    rr = dict(out=_conds(), params=dict(params), params_off=dict(params, wAPLKC_scale=0.0),
              hold=dict(thr_factor=1.0, apl_factor=0.8, n_sims=8), potentials=pot)
    r = M.identity_record(rr, saved, 'L0', pot.copy())
    assert r['exact'] and all(v == 0 for v in r['differ'].values()) and r['potentials_max_abs_diff'] == 0.0
    r = M.identity_record(dict(rr, out=_conds(1.0)), saved, 'L0')
    assert not r['exact'] and r['differ']['on_spike_counts'] == 1 and r['potentials_max_abs_diff'] is None
    r = M.identity_record(dict(rr, params=dict(params, wAPLKC_scale=0.25 + 1e-15)), saved, 'L0')
    assert not r['exact'] and not r['params_equal_saved']


def test_identity_state_keyed_by_the_lock(monkeypatch):
    rec = dict(contexts=dict(L0=dict(lock_sha256='aaa', exact=True), G=dict(lock_sha256='aaa', exact=False)))
    M._write_json(M.identity_path(), rec)
    assert M.identity_state('L0', dict(sha256='aaa')) == 'exact'
    assert M.identity_state('G', dict(sha256='aaa')) == 'failed'
    assert M.identity_state('L0', dict(sha256='bbb')) == 'missing'      # another lock: not this lock's part I
    assert M.identity_state('L0', dict(sha256='bbb', amendment_writings=[dict(previous_lock_sha256='aaa')])) == 'exact'
    M._write_json(M.identity_path(), dict(contexts={}))
    assert M.identity_state('L0', dict(sha256='aaa')) == 'missing'


def test_lane_needs_the_lock(monkeypatch):
    with pytest.raises(PermissionError):
        M.part_read('h-1')


def _write_test_lock(monkeypatch, tmp_path, **extra):
    copy = tmp_path / 'E187_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    rec = dict(arms=M._arms_json(), step1=list(M.STEP1), step2=list(M.STEP2), time='t0', host='h', **extra)
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(rec))
    M.write_lock()
    lock = M.require_lock(check_git=False)
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(lock))
    return lock


def test_lane_reads_only_contexts_with_an_exact_part_i(monkeypatch, tmp_path):
    lock = _write_test_lock(monkeypatch, tmp_path)
    M._write_json(M.identity_path(), dict(contexts=dict(L0=dict(lock_sha256=lock['sha256'], exact=True))))
    made = []
    monkeypatch.setattr(M, 'read', lambda a, w, lane, lk, reclaim=False, done=None: made.append((a, w)) or dict(tag=a))
    assert M.part_read('h-1', max_rss_gb=None, log=lambda *_: None) == 20
    assert all(a.startswith('L0-') for a, _ in made) and len(set(made)) == 20       # G waits on its part I
    M._write_json(M.identity_path(), dict(contexts=dict(L0=dict(lock_sha256=lock['sha256'], exact=True),
                                                        G=dict(lock_sha256=lock['sha256'], exact=False))))
    with pytest.raises(RuntimeError, match='outcome'):
        M.part_read('h-1', max_rss_gb=None, log=lambda *_: None)
    with pytest.raises(NotImplementedError):
        M.part_read('h-1', step='3', log=lambda *_: None)


def test_saved_base_must_be_the_locks(monkeypatch, tmp_path):
    _write_test_lock(monkeypatch, tmp_path, bases=dict(L0=dict(P3=dict(saved=True, files={'a_run.json': 'x'}))))
    run = SimpleNamespace(tag='U0_megamat_P3', files=[dict(path='/d/a_run.json', sha256='x')])
    monkeypatch.setattr(M, 'saved_base_run', lambda ctx, w: run)
    pt = SimpleNamespace(arm='L0-base', panel='megamat', wiring='P3', half='held')
    assert M.load_base_run(pt) is run
    run.files = [dict(path='/d/a_run.json', sha256='y')]
    with pytest.raises(RuntimeError, match='not the lock'):
        M.load_base_run(pt)
    monkeypatch.setattr(M, 'saved_base_run', lambda ctx, w: None)
    assert M.load_base_run(pt) is None                     # no saved run and no base read of E187's own


# ---------------------------------------------------------------------------
# the classes

def _vals(stage):
    return {w: dict(stage=float(x)) for w, x in zip(T, stage)}


def _co(err, matched=None):
    matched = err if matched is None else matched
    return {w: dict(error=float(e), matched_error=float(m)) for w, e, m in zip(T, err, matched)}


def test_context_classes():
    fam, one = _vals([1.0, 1.0, 1.0, 1.0]), _vals([1.06, 1.065, 1.06, 1.07])     # the screen: +0.06 or so
    base = _vals([1.0, 1.0, 1.0, 1.0])
    same = _vals([1.06, 1.066, 1.059, 1.07])
    co0 = _co([5.0] * 4)
    r = M.context_classes(same, base, one, fam, co0, co0, co0, co0)
    assert r['differs'] is False and abs(r['d_change']) < 0.002
    # inside the local APL the gain moves nothing: its change differs from the screen's by about -0.064
    flat = _vals([1.0, 1.001, 0.999, 1.0])
    r = M.context_classes(flat, base, one, fam, co0, co0, co0, co0)
    assert r['differs_strength'] is True and r['d_change'] < -M.BAR_STAGE and r['differs'] is True
    # beyond the bar but not twice the standard error
    noisy = _vals([1.0, 1.13, 0.99, 1.0])
    r = M.context_classes(noisy, base, one, fam, co0, co0, co0, co0)
    assert abs(r['d_change']) > M.BAR_STAGE and r['differs_strength'] is False
    # the co-response: both readings on three wirings
    arm_co = _co([4.0, 4.0, 4.0, 5.0], [4.2, 4.2, 4.2, 5.0])
    r = M.context_classes(same, base, one, fam, arm_co, co0, co0, co0)
    assert r['co_n_record'] == 3 and r['co_n_matched'] == 3 and r['differs_coresponse'] is True
    r = M.context_classes(same, base, one, fam, _co([4.0, 4.0, 4.0, 5.0], [4.3, 4.3, 4.3, 5.0]), co0, co0, co0)
    assert r['co_n_matched'] == 0 and r['differs_coresponse'] is False         # 0.70 at matched: under 0.74
    # either direction
    r = M.context_classes(same, base, one, fam, _co([6.0, 6.0, 6.0, 5.0]), co0, co0, co0)
    assert r['differs_coresponse'] is True


def test_orders_of():
    ws = list(T) + ['real']
    base = {w: dict(stage=1.0) for w in ws}
    arm = {w: dict(stage=1.0 + d) for w, d in zip(ws, [0.01, 0.0, -0.005, 0.004, -0.04])}
    co = {w: dict(error=5.0) for w in ws}
    r = M.orders_of(arm, base, co, co, T)
    assert r['stage']['outside'] == -1 and r['stage']['orders'] is True and r['stage']['nearer'] is True
    assert r['coresponse']['orders'] is False and r['orders'] is True
    arm['real'] = dict(stage=0.985)
    assert M.orders_of(arm, base, co, co, T)['stage']['orders'] is False      # within the bar of T's range
    del arm['real']
    assert M.orders_of(arm, base, co, co, T)['orders'] is None


def _row(arm, scored=True, moves=False, costs=False, specific=None, differs=False, d=0.0):
    return dict(arm=arm, scored=scored, moves_strength=moves, costs=costs, specific=specific, differs=differs, d_stage=d)


def test_outcome_letter():
    tests = list(M.STEP1)
    rows = [_row(a) for a in tests]
    assert M.outcome_letter(False, rows)['letter'] == 'c'
    assert M.outcome_letter(True, rows)['letter'] == 'z'
    rows[1] = _row(tests[1], differs=True)
    assert M.outcome_letter(False, rows)['letter'] == 'b'
    rows[2] = _row(tests[2], moves=True, specific=None, d=-0.05)
    assert M.outcome_letter(False, rows)['letter'] == 'waits on step 2'
    rows[2] = _row(tests[2], moves=True, specific=False, d=-0.05)
    o = M.outcome_letter(False, rows)
    assert o['letter'] == 'b' and o['notes'] and tests[2] in o['notes'][0]
    rows[3] = _row(tests[3], moves=True, specific=True, d=-0.03)
    assert M.outcome_letter(False, rows)['letter'] == 'a'
    rows[3] = _row(tests[3], moves=True, costs=True, specific=True, d=-0.03)
    assert M.outcome_letter(False, rows)['letter'] == 'b'
    rows[0] = _row(tests[0], scored=False)
    assert M.outcome_letter(False, rows)['so_far'] is True
    o = M.outcome_letter(False, [_row(a, scored=False) for a in tests])
    assert o['letter'] == 'waits on step 1' and o['so_far'] is True
    assert M.outcome_letter(True, [_row(a, scored=False) for a in tests])['letter'] == 'z'


def test_step2_and_step3_listings():
    rows = [_row(a) for a in M.STEP1]
    assert M.step2_reads(rows) == []
    rows = [_row('G-Cr-kcapl-d1', differs=True), _row('L0-C-aplbouton-d1', moves=True, d=-0.03),
            _row('L0-E-aplbouton-x2', scored=False, moves=True)]
    s2 = M.step2_reads(rows)
    assert ('G-Pr-kcapl-d1', 'M3') in s2 and ('one-Pr-kcapl-d1', 'P3') in s2
    assert {w for a, w in s2 if a == 'L0-P-aplbouton-d1'} == set(T) | {'real'}
    assert not any(a.startswith('one-Pr-bouton') or a == 'L0-X8a-aplbouton-x2' for a, _ in s2)
    assert len(s2) == 4 + 4 + 5
    rows = [_row('L0-C-aplbouton-d1', moves=True, specific=True, d=-0.03),
            _row('G-C-aplbouton-d1', moves=True, specific=True, d=-0.05),
            _row('G-E-aplbouton-x2', moves=True, specific=True, d=-0.04),
            _row('G-Cr-kcapl-d1', moves=True, specific=False, d=-0.09)]
    assert M.step3_arms(rows) == ['G-C-aplbouton-d1', 'G-E-aplbouton-x2']


# ---------------------------------------------------------------------------
# the entry and the lock

PRIORITIES = """## Priority list

1. **E187 — The per-glomerulus gains inside a local APL: ...**

   *Definitions,* in a committed lock before any read:
   - **The base:** the unrefitted family on T.

   - approved by Tom.

   Status: claimed by atlas, 2026-12-15 03:05.
   - atlas 03:30: part I exact.

2. **E181 — A bound on the late firing**

   Status: x
"""


def test_entry_text(tmp_path):
    p = tmp_path / 'experiment_priorities.md'
    p.write_text(PRIORITIES)
    t = M.entry_text(p)
    assert t.startswith('1. **E187') and 'Definitions' in t and 'approved by Tom.' in t
    assert 'Status' not in t and 'E181' not in t and 'part I exact' not in t
    p.write_text(PRIORITIES.replace('Status: claimed by atlas, 2026-12-15 03:05.', 'Status: running on hal.'))
    assert M.entry_text(p) == t                                 # the Status paragraph changes nothing
    p.write_text(PRIORITIES.replace('E187', 'E188'))
    with pytest.raises(RuntimeError):
        M.entry_text(p)


def test_lock_rewrite_refused_once_reads_exist(monkeypatch, tmp_path):
    copy = tmp_path / 'E187_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    rec = dict(arms=M._arms_json(), step1=list(M.STEP1), step2=list(M.STEP2), time='t0', host='h',
               entry_text=dict(text='a'))
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(rec))
    M.write_lock()
    assert M.lock_path().read_bytes() == copy.read_bytes()
    lock = M.require_lock(check_git=False)
    M._same_arms(lock)
    pd.DataFrame([dict(tag='L0-C-aplbouton-d1_megamat_P3')]).to_csv(M.out_dir() / 'reads_h_h-1.csv', index=False)
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(rec, time='t1', entry_text=dict(text='b')))
    M.write_lock()                                        # only volatile entries change: allowed
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(rec, step1=list(M.STEP1)[:4]))
    with pytest.raises(RuntimeError, match='reads exist'):
        M.write_lock()
    with pytest.raises(PermissionError):
        M.require_lock(check_git=True)                    # a temporary file is not committed
    bad = dict(lock, step2=[])
    with pytest.raises(RuntimeError):
        M._same_arms(bad)


def test_lock_json_of_arms_round_trips():
    assert json.loads(json.dumps(M._arms_json())) == M._arms_json()
    assert M._arms_json()['L0-C-aplbouton-d1']['control'] == ['L0-P-aplbouton-d1']


# ---------------------------------------------------------------------------
# the NFS lookups (the score of 2026-12-15 06:35 on atlas did not see step 2's 13 control reads)

def test_fresh_opens_each_folder(monkeypatch, tmp_path):
    opened = []
    real_open = M.os.open

    def spy(path, flags, *a):
        opened.append((path, flags))
        return real_open(path, flags, *a)
    monkeypatch.setattr(M.os, 'open', spy)
    (tmp_path / 'a').mkdir()
    M.fresh(tmp_path / 'a', tmp_path / 'missing')                # a folder that cannot be opened is passed over
    assert [p for p, _ in opened] == [str(tmp_path / 'a'), str(tmp_path / 'missing')]
    assert all(f & M.os.O_DIRECTORY for _, f in opened)


def test_loader_and_reads_table_freshen_first(monkeypatch):
    from kcq import stage_readings as R
    calls = []
    monkeypatch.setattr(M, 'fresh', lambda *d: calls.append(('fresh', tuple(map(str, d)))))

    def load(tag, dirs=None):
        calls.append(('load', tag))
        raise FileNotFoundError(tag)
    monkeypatch.setattr(R, 'load_step3_run', load)
    pt = SimpleNamespace(arm='L0-Pr-kcapl-d1', panel='megamat', wiring='P3', half='held')
    assert M.load_variant_run(pt) is None
    assert calls == [('fresh', tuple(map(str, M.read_dirs()))), ('load', 'L0-Pr-kcapl-d1_megamat_P3')]
    calls.clear()
    M.reads_table()
    assert calls == [('fresh', (str(M.out_dir()),))]


def test_the_score_looks_up_only_arms_with_reads_and_refuses_unloaded_ones():
    done = {M.read_tag('L0-Cr-kcapl-d1', w) for w in T + ('real',)}
    done |= {M.read_tag('G-Pr-kcapl-d1', w) for w in ('P3', 'P4')}
    done |= {M.read_tag('one-Pr-kcapl-d1', w) for w in T}
    assert M.arms_with_reads(done) == ['L0-Cr-kcapl-d1', 'G-Pr-kcapl-d1', 'one-Pr-kcapl-d1']
    assert 'L0-Pr-kcapl-d1' not in M.arms_with_reads(done)        # no lookup of a control not read yet
    got = {w: dict(stage=1.0) for w in T}
    vals = {'L0-Cr-kcapl-d1': dict(got, real=dict(stage=1.0)), 'G-Pr-kcapl-d1': {}, 'one-Pr-kcapl-d1': dict(got)}
    assert M.unloaded(done, vals) == []                           # G-Pr half read: nothing to score yet
    vals['one-Pr-kcapl-d1'] = {}                                  # read on all of T, not loaded (the 06:35 case)
    vals['L0-Cr-kcapl-d1'] = dict(got)                            # its hemibrain read not loaded
    assert sorted(M.unloaded(done, vals)) == sorted([M.read_tag('one-Pr-kcapl-d1', w) for w in T]
                                                    + [M.read_tag('L0-Cr-kcapl-d1', 'real')])
