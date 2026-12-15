"""Tests of experiments/E186_apl_plasticity_rule.py (E186, a plasticity rule for APL's weights onto the KCs), on planted
models and values and the committed lock: planted models whose steady states are known (rule G with APL acting on all
KCs alike, rule V with each KC inhibited through its own factor), the settled rule, the limits (the ceilings, V's
bounds, exponent 0), that a leave-out never holds the read panel's stimuli, a resumed run is the run, the steps' plans,
step 2's choice and the letter. No model is run."""
import dataclasses
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E186_apl_plasticity_rule as M


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch):
    """No test here runs the model: the simulator builders raise."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as MB

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (B, 'build_family'), (MB, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)


@pytest.fixture
def dirs(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')
    return tmp_path


def _kcs(n=150):
    return pd.Index(np.arange(5000, 5000 + n), name='kc_id')


def _frames(s, idx, n_stim):
    cols = [f'o{j}' for j in range(n_stim)]
    s = pd.DataFrame(s, index=idx, columns=cols)
    return (s >= 2.0).astype(float), s


def _planted_x(n=150, n_stim=20, seed=0):
    rng = np.random.default_rng(seed)
    drive = rng.gamma(1.5, 2.0, n)[:, None] * rng.uniform(0.2, 1.8, (n, n_stim))
    return drive


# ---------------------------------------------------------------------------
# the rules' pieces

def test_g_target_is_the_familys_formula():
    from experiments import E161_kc_specific_gains as E161
    a = pd.Series(np.random.default_rng(1).poisson(6, 80).astype(float), index=_kcs(80))
    assert np.array_equal(M.g_target(a).to_numpy(), E161.breadth_factor(a, 2.0).to_numpy())
    # a step of 1 is the target; a step of 0 keeps the factors
    f = pd.Series(np.random.default_rng(2).uniform(0.1, 5, 80), index=a.index)
    assert np.allclose(M.g_step(f, a, 1.0), M.g_target(a), rtol=0, atol=0)
    assert np.allclose(M.g_step(f, a, 0.0), f, rtol=1e-15)
    # geometric: the log factor moves 0.2 of the way
    g = M.g_step(f, a, 0.2)
    assert np.allclose(np.log(g), 0.8 * np.log(f) + 0.2 * np.log(M.g_target(a)), atol=1e-12)


def test_v_step_signs_bounds_and_target():
    idx = _kcs(6)
    f = pd.Series([1.0, 1.0, 1.0, 1e-9, 50.0, 2.0], index=idx)
    a = pd.Series([0.0, 4.0, 9.0, 0.0, 99.0, 4.0], index=idx)
    theta = 4.0
    c = M.c_of_theta(theta, 0.2)
    assert M.theta_of(c, 0.2) == pytest.approx(theta)
    v = M.v_step(f, a, c, 0.2, ceiling=60.0)
    assert v.iloc[0] < 1.0 and v.iloc[1] == pytest.approx(1.0) and v.iloc[2] > 1.0
    # bounds: never below 0, never above the ceiling
    assert (v >= 0).all() and v.iloc[4] == 60.0
    assert v.iloc[5] == pytest.approx(2.0)


def test_limits_ceiling_and_exponent_0():
    idx = _kcs(50)
    b = pd.Series(np.random.default_rng(3).poisson(5, 50).astype(float), index=idx)
    from experiments import E161_kc_specific_gains as E161
    fam = E161.breadth_factor(b, 2.0)
    for r in (10.0, 100.0):
        c = M.ceiling_factor(fam, r)
        assert c.max() / c.min() == pytest.approx(min(r, fam.max() / fam.min()))
        assert c.min() == fam.min()
        # inside the ceiling the factors are the family's
        inside = fam <= r * fam.min()
        assert np.array_equal(c[inside].to_numpy(), fam[inside].to_numpy())
    # a ceiling above the largest returns the family's factors exactly
    assert np.array_equal(M.ceiling_factor(fam, 1e9).to_numpy(), fam.to_numpy())
    # form N at exponent 0 is 1 for every KC (K0); a drive that is not positive is refused
    d = pd.Series(np.random.default_rng(4).uniform(1, 10, 50), index=idx)
    assert (M.form_n(d, 0.0) == 1.0).all()
    assert M.form_n(d, 1.0).mean() == pytest.approx(1.0)
    with pytest.raises(ValueError):
        M.form_n(d.where(d > 2, 0.0), 1.0)


def test_apply_factor_is_breadth_weights():
    from pyolfsysm.rebuild import breadth_weights
    rng = np.random.default_rng(5)
    idx = _kcs(30)
    rows = [(k, c) for k in idx for c in range(int(rng.integers(2, 6)))]
    w0 = pd.Series(rng.uniform(0.5, 2, len(rows)), index=pd.MultiIndex.from_tuples(rows, names=['kc_id', 'claw']))
    b = pd.Series(rng.poisson(5, 30).astype(float), index=idx)
    f = M.g_target(b)
    assert np.array_equal(M.apply_factor(w0, f).to_numpy(), breadth_weights(w0, b, 2.0).to_numpy())
    with pytest.raises(ValueError):
        M.apply_factor(w0, f.iloc[:-1])


def test_shares_and_changes_hands():
    idx = _kcs(4)
    wc = pd.Series([1.0, 1.0, 2.0, 0.0], index=idx)
    s0 = M.weight_shares(wc, pd.Series(1.0, index=idx))
    assert s0.sum() == pytest.approx(1.0) and s0.iloc[2] == pytest.approx(0.5)
    # a common factor moves nothing; doubling one KC's factor moves its gain
    assert M.changes_hands(s0, M.weight_shares(wc, pd.Series(3.0, index=idx))) == pytest.approx(0.0)
    s1 = M.weight_shares(wc, pd.Series([2.0, 1.0, 1.0, 1.0], index=idx))
    assert M.changes_hands(s0, s1) == pytest.approx(0.4 - 0.25)


def test_settled_rule():
    tol, run = M.SETTLED_SHARE, M.SETTLED_RUN
    moved = [np.nan] + [0.5, 0.1] + [tol / 2] * run
    assert M.settled_at(moved, [True] * len(moved)) == 2 + run
    # one pass at the tolerance restarts the count
    m2 = [np.nan] + [tol / 2] * 5 + [tol] + [tol / 2] * run
    assert M.settled_at(m2, [True] * len(m2)) == 6 + run
    # a pass whose count is not held does not count
    held = [True] * len(moved)
    held[5] = False
    assert M.settled_at(moved, held) is None
    # pass 0 never counts
    assert M.settled_at([0.0] * run, [True] * run) is None
    assert M.settled_at([np.nan] + [0.0] * run, [True] * (run + 1)) == run


# ---------------------------------------------------------------------------
# planted models whose steady states are known

def _g_model(x, idx):
    """APL acting on every KC alike: spikes = x / g, whatever the factors (so a = A / g and G's steady state is the
    family's formula on it at the hold's g)."""
    def run(f, g):
        assert f.index.equals(idx)
        return _frames(x / g, idx, x.shape[1])
    return run


def test_rule_g_reaches_the_known_steady_state():
    idx = _kcs()
    x = _planted_x()
    run = _g_model(x, idx)
    wc = pd.Series(np.random.default_rng(6).uniform(0.5, 2, len(idx)), index=idx)
    target = int((x >= 2.0 * 1.3).sum())
    out = M.iterate('G', run, pd.Series(1.0, index=idx), wc, target, x.size, iters=40)
    assert out['settled'] and out['settled_at'] == out['passes'] - 1
    tr = pd.DataFrame(out['trace'])
    assert tr.hold_met.all() and ((tr.n_responses - target).abs() <= M.HOLD_TOL * target).all()
    # the hold's g never moves after pass 0 (the counts do not depend on the factors), so a is A / g0 throughout
    g0 = tr.g.iloc[0]
    assert np.allclose(tr.g, g0)
    a = pd.Series(x.sum(axis=1) / g0, index=idx)
    assert np.allclose(out['a'], a)
    # the known path: log f_t = (1 - 0.8 ** t) log f*, f* the family's formula on a
    fstar = M.g_target(a)
    T = out['passes'] - 1
    assert np.allclose(np.log(out['f']), (1 - 0.8 ** T) * np.log(fstar), atol=1e-9)
    # settled within the rule's tolerance of the steady state's weights
    assert M.changes_hands(M.weight_shares(wc, out['f']), M.weight_shares(wc, fstar)) < 5 * M.SETTLED_SHARE


def _v_model(x, idx):
    """Each KC inhibited through its own factor: spikes = x / (1 + f), APL's scale g fixed at 1."""
    def run(f, g):
        assert g == 1.0
        return _frames(x / (1.0 + f.to_numpy()[:, None]), idx, x.shape[1])
    return run


def _v_steady(x, idx, target, ceiling):
    """The planted V model's steady state, solved directly: f = clip(A / theta - 1, 0, ceiling), A a KC's summed
    drive, theta the largest at which the count is the target (bisected)."""
    A = pd.Series(x.sum(axis=1), index=idx)

    def at(theta):
        f = (A / theta - 1.0).clip(0.0, ceiling)
        return f, int((x / (1.0 + f.to_numpy()[:, None]) >= 2.0).sum())
    lo, hi = 1.0, 1e4
    for _ in range(200):
        m = (lo * hi) ** 0.5
        lo, hi = (m, hi) if at(m)[1] < target else (lo, m)
    return at(hi)[0], hi, A


def test_rule_v_reaches_the_known_steady_state():
    idx = _kcs()
    x = _planted_x()
    run = _v_model(x, idx)
    wc = pd.Series(1.0, index=idx)
    ceiling = 4.0
    target = int((x / 3.0 >= 2.0).sum())
    fstar, theta_star, A = _v_steady(x, idx, target, ceiling)
    assert (fstar == ceiling).sum() >= 5 and (fstar == 0).sum() >= 5 and ((fstar > 0) & (fstar < ceiling)).sum() >= 50
    # the lock's "settled": reached, the counts held, within 0.06 of APL's weight of the steady state (0.043 here: a
    # KC near zero moves slowly, so settled is not the steady state itself)
    out = M.iterate('V', run, pd.Series(1.0, index=idx), wc, target, x.size, ceiling=ceiling, iters=40)
    assert out['settled'] and out['settled_at'] == out['passes'] - 1
    tr = pd.DataFrame(out['trace'])
    assert tr.hold_met.iloc[-M.SETTLED_RUN:].all()
    short = M.changes_hands(M.weight_shares(wc, fstar), M.weight_shares(wc, out['f']))
    assert short < 0.06
    # part U's tolerance is above that shortfall (Tom, 2026-12-14 21:19), so one steady state reads as one
    assert short < M.PART_U_TOL
    # run tighter, the state is the steady state: a KC inside the bounds sits at the common target, those whose whole
    # drive is under it at 0, those over it even at the ceiling at the ceiling
    out = M.iterate('V', run, pd.Series(1.0, index=idx), wc, target, x.size, ceiling=ceiling, iters=40,
                    max_passes=3000, tol=1e-5)
    assert out['settled']
    f = out['f']
    theta = out['trace'][-1]['theta']
    a = A / (1.0 + f)
    assert theta == pytest.approx(theta_star, rel=0.01)
    assert (f >= 0).all() and (f <= ceiling).all()
    inside = (fstar > 0.1) & (fstar < ceiling * 0.9)
    assert np.allclose(a[inside], theta, rtol=0.01)
    assert (f[A < 0.9 * theta] < 1e-3).all()
    assert (f[A / (1.0 + ceiling) > 1.05 * theta] == ceiling).all()
    assert M.changes_hands(M.weight_shares(wc, fstar), M.weight_shares(wc, f)) < 0.003


def test_a_resumed_run_is_the_run():
    idx = _kcs()
    x = _planted_x(seed=7)
    wc = pd.Series(np.random.default_rng(8).uniform(0.5, 2, len(idx)), index=idx)
    target = int((x >= 2.0 * 1.2).sum())
    full = M.iterate('G', _g_model(x, idx), pd.Series(1.0, index=idx), wc, target, x.size, iters=40)
    saved = {}

    def stop_at_5(st):
        if len(st['trace']) == 5:
            saved.update(st, trace=list(st['trace']), f_by_pass=list(st['f_by_pass']),
                         a_by_pass=list(st['a_by_pass']))
            raise KeyboardInterrupt
    with pytest.raises(KeyboardInterrupt):
        M.iterate('G', _g_model(x, idx), pd.Series(1.0, index=idx), wc, target, x.size, iters=40,
                  checkpoint=stop_at_5)
    res = M.iterate('G', _g_model(x, idx), pd.Series(1.0, index=idx), wc, target, x.size, iters=40, state=saved)
    assert res['passes'] == full['passes'] and res['settled_at'] == full['settled_at']
    assert np.array_equal(res['f'].to_numpy(), full['f'].to_numpy())
    assert [r['factor_sha256'] for r in res['trace']] == [r['factor_sha256'] for r in full['trace']]


def test_checkpoint_round_trip(dirs):
    idx = _kcs(10)
    st = dict(trace=[dict(passes=0, moved=np.nan, hold_met=True), dict(passes=1, moved=0.1, hold_met=True)],
              f_by_pass=[np.ones(10), np.full(10, 2.0)], a_by_pass=[np.zeros(10), np.ones(10)], g=1.5, c=None)
    M.save_checkpoint('G-A_P3', st, idx, dict(lock_sha256='abc', target=7))
    back, extra = M.load_checkpoint('G-A_P3', 'abc', idx)
    assert extra['target'] == 7 and back['g'] == 1.5 and len(back['trace']) == 2
    assert np.array_equal(back['f'].to_numpy(), np.full(10, 2.0)) and back['f'].index.equals(idx)
    assert M.load_checkpoint('G-A_P3', 'other lock', idx) is None


# ---------------------------------------------------------------------------
# the experiences: a leave-out never holds the read panel's stimuli (on the committed lock)

def _lock():
    return json.loads(M.LOCK_COPY.read_text())


def test_a_leave_out_never_holds_the_read_panels_stimuli():
    from experiments import E161_kc_specific_gains as E161
    lock = _lock()
    st = pd.DataFrame(lock['odors_on_hand'])
    ab = dict(zip(st.key, st.abbrev))
    e161 = json.loads(E161.LOCK_PATH.read_text())
    assert lock['experiences']['n'] == dict(A=16, B=55)
    assert set(lock['experiences']['A']) <= set(lock['experiences']['B'])
    for p in M.PANELS:
        kept = lock['experiences']['leave_out'][M.LEAVE_OUT_PREFIX + p]
        mine = set(e161['panel_odors'][p])
        assert kept and not any(ab[k] in mine for k in kept)
        # B2's rule exactly: the kept stimuli are E161's complement of its left-out ones
        assert sorted(set(st.key) - set(kept)) == sorted(e161['left_out'][p])
        # no stimulus of the panel's own input is kept
        own = st[st.inputs.str.split('+').apply(lambda x: p in x)].key
        assert not set(own) & set(kept)
    # A is the APL16 input's 16 stimuli
    a16 = st[st.inputs.str.split('+').apply(lambda x: 'apl16' in x)].key
    assert sorted(a16) == sorted(lock['experiences']['A'])


def test_the_lock_holds_the_codes_definitions():
    lock = _lock()
    assert lock['arms'] == json.loads(json.dumps({k: dataclasses.asdict(v) for k, v in M.ARMS.items()}))
    assert lock['step'] == M.RULE_STEP and lock['settled']['share'] == M.SETTLED_SHARE
    assert lock['settled']['run'] == M.SETTLED_RUN and lock['settled']['max_passes'] == M.MAX_PASSES
    assert lock['part_u']['tol'] == M.PART_U_TOL and lock['part_u']['half_step'] == M.PART_U_STEP
    # Tom's ruling of 2026-12-14 21:19: part U's tolerance above the settled rule's shortfall on the planted V model
    assert M.PART_U_TOL == 0.05 and lock['part_u']['entry_tol'] == 0.02
    assert lock['statements'] == list(M.STATEMENTS)
    assert lock['thresholds'] == dict(work=0.8, part_of_work=0.5, under_half_at_most=2, reaches=0.8,
                                      part_of_the_way=0.4, experience_on=6)


def test_the_hold_is_e139s():
    from experiments import E136_stage_population_fit as F
    from experiments import E161_kc_specific_gains as E161
    hf = E161.HOLD_FORMS['E139']
    assert tuple(hf['apl_bracket']) == M.HOLD_BRACKET and hf['apl_step'] == M.HOLD_STEP
    assert tuple(hf['tied_on']) == M.HOLD_TIED and F.HOLD_TOL == M.HOLD_TOL
    assert M.T_WIRINGS == F.T_WIRINGS and M.S_WIRINGS == F.S_WIRINGS and M.E136_WIRINGS == F.WIRINGS


# ---------------------------------------------------------------------------
# arms, steps and lanes

def test_arms_and_names():
    assert len(M.STEP1_ARMS) == 11
    for a in M.ARMS:
        assert '_' not in a and a.isascii()
        assert M.parse_tag(M.read_tag(a, 'megamat', 'P3')) == (a, 'megamat', 'P3')
    assert {M.ARMS[a].kind for a in M.RULE_ARMS} == {'rule'} and {M.ARMS[a].kind for a in M.FORM_ARMS} == {'form'}
    assert M.arm_experience('G-BL', 'apl16') == 'B-without-apl16'
    assert M.steady_key('G', 'B-without-apl16', 'M2') == 'G-B-without-apl16_M2'
    assert M.arm_steady_key('Vf-A', 'P3') == 'V-A_P3_from-family'
    assert M.steady_key('V', 'A', 'P3', step=0.1) == 'V-A_P3_step-0.1'
    with pytest.raises(ValueError):
        M.steady_key('G', 'B-without-kiwi', 'P3')


def test_step_plans(dirs):
    steady, reads = M.planned(1)
    assert len(reads) == 88 and len(set(reads)) == 88
    assert len(steady) == 20 and len(set(steady)) == 20
    assert {(r, e) for r, e, *_ in steady} == {('G', 'A'), ('V', 'A'), ('G', 'B'), ('V', 'B')}
    assert ('G', 'A', 'P3', 'family', M.RULE_STEP) in steady and ('V', 'A', 'P3', 'counted', 0.1) in steady
    # A's steady states come before B's
    first_b = min(i for i, x in enumerate(steady) if x[1] == 'B')
    assert all(x[1] == 'A' for x in steady[:first_b])
    # part U finding G not single adds G's second starts
    M._write_json(M.out_dir() / 'part_u.json', dict(rules=dict(G=dict(single=False), V=dict(single=True))))
    steady2, reads2 = M.planned(1)
    assert {a for a, *_ in reads2} - {a for a, *_ in reads} == {'Gf-A', 'Gf-B'}
    assert ('G', 'B', 'M3', 'family', M.RULE_STEP) in steady2
    # step 2: validation2 and the mixtures on T, all four panels on S, rule arms' steady states on S
    steady3, reads3 = M.planned(2, ['V-B', 'C10'])
    assert len(reads3) == 2 * (4 * 2 + 4 * 4)
    assert {x[2] for x in steady3} == set(M.S_WIRINGS) and {x[0] for x in steady3} == {'V'}
    # step 3: the twins, read on megamat and APL16 on T, a steady state per read panel
    s4, r4 = M.planned(3, ['G-B', 'N2-B'])
    assert {a for a, *_ in r4} == {'G-BL', 'N2-BL'} and {p for _, p, _ in r4} == {'megamat', 'apl16'}
    assert len(s4) == 8 and {x[1] for x in s4} == {'B-without-megamat', 'B-without-apl16'}


def test_reads_wait_and_unsettled_states(dirs):
    lock = dict(sha256='L')
    assert M.read_state('N1-A', 'megamat', 'P3', lock, set()) == 'ready'
    assert M.read_state('G-A', 'megamat', 'P3', lock, set()) == 'waiting'
    M._write_json(M.steady_dir() / 'G-A_P3.json', dict(lock_sha256='L', settled=False, passes=300))
    assert M.read_state('G-A', 'megamat', 'P3', lock, set()) == 'unsettled'
    M._write_json(M.steady_dir() / 'G-A_P4.json', dict(lock_sha256='other', settled=True))
    assert M.read_state('G-A', 'apl16', 'P4', lock, set()) == 'waiting'
    assert M.read_state('G-A', 'apl16', 'P4', lock, {'G-A_apl16_P4'}) == 'done'
    with pytest.raises(RuntimeError, match='did not settle'):
        M.steady_factors('G-A_P3', lock)


def test_identity_waits(dirs):
    lock = dict(sha256='L')
    assert 'not done' in M.identity_waits(lock)
    M._write_json(M.identity_path(), dict(lock_sha256='L', exact=False))
    assert 'not exact' in M.identity_waits(lock)
    M._write_json(M.identity_path(), dict(lock_sha256='X', exact=True))
    assert 'another lock' in M.identity_waits(lock)
    M._write_json(M.identity_path(), dict(lock_sha256='L', exact=True))
    assert M.identity_waits(lock) is None


# ---------------------------------------------------------------------------
# the score's pieces

def test_shares_and_ways():
    assert M.share_of_work(k0=2.0, arm=2.0, family=1.0) == 0.0
    assert M.share_of_work(k0=2.0, arm=1.0, family=1.0) == 1.0
    assert M.share_of_work(k0=2.0, arm=1.5, family=1.0) == 0.5
    assert M.way_to_family(0.383, 0.383, 0.915) == 0.0 and M.way_to_family(0.915, 0.383, 0.915) == 1.0
    idx = _kcs(200)
    rng = np.random.default_rng(9)
    b = pd.Series(rng.poisson(4, 200).astype(float), index=idx)
    wc = pd.Series(rng.uniform(0.5, 2, 200), index=idx)
    fam = M.g_target(b)
    s_fam = M.weight_stats(fam, wc, fam, b)
    s_cnt = M.weight_stats(pd.Series(1.0, index=idx), wc, fam, b)
    assert s_fam['way_gini'] == pytest.approx(1.0) and s_fam['way_h90'] == pytest.approx(1.0)
    assert s_cnt['way_gini'] == pytest.approx(0.0) and s_cnt['way_h90'] == pytest.approx(0.0)
    assert s_fam['slope_log_b'] == pytest.approx(2.0) and s_fam['h90_share'] == pytest.approx(s_fam['h90_share_family'])
    assert M.weight_stats(fam ** 0.5, wc, fam, b)['slope_log_b'] == pytest.approx(1.0)


def _sh(rows):
    return pd.DataFrame(rows, columns=['name', 'reading', 'wiring', 'share'])


def test_work_classes():
    ws = M.E136_WIRINGS
    rows = [('x', r, w, 0.9) for r in M.SHARE_READINGS for w in ws]
    c = M.work_classes(_sh(rows), 'x', ws)
    assert c['does_the_work'] is True and c['does_part_of_it'] is True
    # three wirings under 0.5 at a reading: not the work, though the mean may pass
    rows2 = [('x', r, w, (0.2 if (r == 'apl16/on' and i < 3) else 1.3)) for r in M.SHARE_READINGS
             for i, w in enumerate(ws)]
    c2 = M.work_classes(_sh(rows2), 'x', ws)
    assert c2['readings']['apl16/on']['mean'] >= 0.8 and c2['does_the_work'] is False
    # validation2 not read: the work is not given, part of it is
    rows3 = [x for x in rows if x[1] != 'validation2/k']
    c3 = M.work_classes(_sh(rows3), 'x', ws)
    assert c3['does_the_work'] is None and c3['does_part_of_it'] is True


def test_step2_choice():
    def c(m, a16, held=True, settled=True):
        return dict(means={'megamat/kc_soma': m, 'apl16/on': a16}, held=held, settled=settled)
    cands = {'G-A': c(0.6, 0.7), 'G-B': c(0.9, 0.55), 'V-A': c(0.4, 0.9), 'V-B': c(0.95, 0.95, settled=False),
             'N1-A': c(0.7, 0.7), 'N2-A': c(0.8, 0.85), 'N1-B': c(0.65, 0.6), 'N2-B': c(0.9, 0.9, held=False),
             'C100': c(0.9, 0.9), 'C10': c(0.6, 0.6), 'X1': c(0.99, 0.99)}
    spans = {'C100': 100.0, 'C10': 10.0, 'X1': 150.0}
    out = M.choose_step2(cands, spans)
    assert out['narrowest_control'] == 'C10'
    assert len(out['arms']) == M.STEP2_MAX and 'C10' in out['arms']
    # rules and form N first by the smaller share: N2-A 0.8, N1-A 0.7, N1-B 0.6, G-A 0.6, G-B 0.55
    assert out['arms'] == ['N2-A', 'N1-A', 'G-A', 'N1-B', 'C10']
    assert 'V-A' not in out['passing'] and 'V-B' not in out['passing'] and 'N2-B' not in out['passing']
    # no control passes: none is forced in
    out2 = M.choose_step2({'G-A': c(0.6, 0.7), 'C10': c(0.3, 0.9)}, spans)
    assert out2['arms'] == ['G-A'] and out2['narrowest_control'] is None


def test_letter_and_tail():
    base = dict(counted=True, reaches=False, does_the_work=False, free_on_the_gate=False, cls='does not improve')
    cl = {'G-A': dict(base), 'N2-A': dict(base), 'C100': dict(base, does_the_work=True, free_on_the_gate=True)}
    tail = M.tail_idle(cl, ['N2-A', 'C100'], ['N2-A', 'C100'])
    assert tail['idle'] is True
    assert M.outcome_letter(cl, True, True, tail)['letter'] == 'c'
    assert M.outcome_letter(cl, False, True, tail)['letter'] == 'z'
    assert M.outcome_letter(cl, True, False, tail)['letter'] is None
    cl['N2-A'].update(does_the_work=True, free_on_the_gate=True)
    let = M.outcome_letter(cl, True, True, tail)
    assert let['letter'] == 'b' and let['carrying'] == ['N2-A']
    cl['N2-A']['reaches'] = True
    assert M.outcome_letter(cl, True, True, tail)['letter'] == 'a'
    # an arm with a failed hold or unsettled (not counted) carries nothing
    cl['N2-A']['counted'] = False
    assert M.outcome_letter(cl, True, True, tail)['letter'] == 'c'
    # the tail: C100 failing step 2's gate is not idle; lost its slot with C10 free and doing the work, idle a fortiori
    assert M.tail_idle({}, [], ['G-A'])['idle'] is False
    t2 = M.tail_idle({'C10': dict(does_the_work=True, free_on_the_gate=True)}, ['C10'], ['C10', 'C100'])
    assert t2['idle'] is True and t2['on'] == 'C10'
    assert M.tail_idle({}, ['G-A'], ['C100'])['idle'] is None
    assert M.outcome_letter({'G-A': dict(base)}, True, True, M.tail_idle({}, ['G-A'], ['C100']))['letter'] is None


def test_require_lock_wants_the_same_bytes(dirs, monkeypatch):
    copy = dirs / 'E186_lock.json'
    copy.write_bytes(M.LOCK_COPY.read_bytes())
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    with pytest.raises(PermissionError, match='differs'):
        M.require_lock(check_git=False)
    M.lock_path().write_bytes(copy.read_bytes())
    lock = M.require_lock(check_git=False)
    assert lock['sha256'] == M._sha256_file(copy) and lock['experiment'] == M.EXPERIMENT
    M.lock_path().write_bytes(copy.read_bytes() + b' ')
    with pytest.raises(PermissionError, match='differs'):
        M.require_lock(check_git=False)
    # no lock is written again once a steady state exists
    M.lock_path().write_bytes(copy.read_bytes())
    M._write_json(M.steady_dir() / 'G-A_P3.json', dict(settled=True))
    with pytest.raises(RuntimeError, match='not written again'):
        M.write_lock()


def test_the_hold_keeps_a_first_run_within_tolerance():
    idx = _kcs()
    x = _planted_x(seed=11)
    calls = []

    def run_x(g):
        calls.append(g)
        return _frames(x / g, idx, x.shape[1])
    n1 = int((x >= 2.0).sum())
    g, out, n_sims, at_bound = M._hold(run_x, n1 + 1, x.size, 1.0, 'test', 20)
    assert (g, n_sims, at_bound, calls) == (1.0, 1, False, [1.0])
    # outside the tolerance it bisects, reusing the first run
    calls.clear()
    target = int((x >= 2.0 * 1.3).sum())
    g, out, n_sims, at_bound = M._hold(run_x, target, x.size, 1.0, 'test', 40)
    assert abs(M.n_responses(out[0]) - target) <= M.HOLD_TOL * target
    assert calls.count(1.0) == 1 and n_sims == len(calls)


def test_the_hold_stops_at_the_first_run_within_tolerance():
    idx = _kcs()
    x = _planted_x(seed=12)
    calls = []

    def run_x(g):
        calls.append(g)
        return _frames(x / g, idx, x.shape[1])
    target = int((x >= 2.0 * 1.3).sum())
    g, out, n_sims, at_bound = M._hold(run_x, target, x.size, 1.0, 'test', 40)
    n = M.n_responses(out[0])
    assert abs(n - target) <= M.HOLD_TOL * target and n_sims == len(calls) and not at_bound
    # every run before the last was outside the tolerance
    assert all(abs(M.n_responses(run_x(c)[0]) - target) > M.HOLD_TOL * target for c in calls[:n_sims - 1])


def test_part_u_verdict_at_its_tolerance(dirs, monkeypatch):
    idx = _kcs(40)
    wc = pd.Series(1.0, index=idx)
    meta = pd.DataFrame(index=idx)
    monkeypatch.setattr(M, 'wiring_bits', lambda w: dict(meta=meta, w_counted=wc))
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(sha256='L'))
    base = pd.Series(np.linspace(1, 3, 40), index=idx)

    def put(key, f):
        M._put_parquet(pd.DataFrame(dict(factor=f.to_numpy()), index=idx), M.steady_dir() / f'{key}_factors.parquet')
        M._write_json(M.steady_dir() / f'{key}.json', dict(lock_sha256='L', settled=True, factor_sha256=M._sha(f)))

    def moved_by(share):
        # the first KC's factor raised so that `share` of APL's weight changes hands
        f = base.copy()
        tot, b0 = base.sum(), base.iloc[0]
        f.iloc[0] = b0 + share * tot ** 2 / (tot - b0 - share * tot)
        return f
    for rule, share in (('G', 0.04), ('V', 0.06)):
        keys = M.part_u_keys(rule)
        put(keys['main'], base)
        put(keys['family'], moved_by(share))
        put(keys['half_step'], base)
    out = M.part_u()
    assert out['tol'] == 0.05
    assert out['rules']['G']['largest'] == pytest.approx(0.04) and out['rules']['G']['single'] is True
    assert out['rules']['V']['largest'] == pytest.approx(0.06) and out['rules']['V']['single'] is False
    assert M.not_single() == ['V']
