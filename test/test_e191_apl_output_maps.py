"""Tests of experiments/E191_apl_output_maps.py (E191, nonlinear maps from APL's activity to its inhibition) and of
kcq/apl_units.py's reading under olfsysm's two gains, on planted tables, runs and lists: the names and the planned
reads, the curves (each returns the reference at a = 1 and the potential at its linear setting, with the entry's slopes),
the units' potentials and claws under the gains against a direct loop (and, not with QUICK=1, against olfsysm's own),
the hold's bracket for the gains, the maps set on a model, the lever table's split, the flies' ratios, the cap and the
waves' budgets, the lock's listed reads, and the lanes: no row taken while E190 lists one open, contexts whose base was
not held left out, rows that need the option held back."""
import json
import os
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as E
from kcq import apl_units as AU

QUICK = bool(os.environ.get('QUICK'))


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results folders are temporary ones (E191's and E190's)."""
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(E.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results190')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local190')


# ---------------------------------------------------------------------------
# names and the planned reads

def test_arms_and_tags():
    assert len(E.ARMS) == 15 and E.GAIN_ARMS == ('D-c', 'D-b', 'D-cb') and len(E.CURVE_ARMS) == 12
    assert E.parse_arm('P4-cb') == ('P4', 'cb') and E.parse_arm('base') == ('base', '')
    for bad in ('P5-c', 'D-x', 'D', 'LIN-c', 'FZD-c', 'T67'):
        with pytest.raises(ValueError):
            E.parse_arm(bad)
    t = E.read_tag('ZQ4', 'D-cb', 'megamat', 'P3')
    assert t == 'ZQ4-D-cb_megamat_P3' and E.parse_tag(t) == ('ZQ4', 'D-cb', 'megamat', 'P3')
    assert E.parse_tag('K0L0-base_megamat_M2') == ('K0L0', 'base', 'megamat', 'M2')
    assert all(set(x) <= set('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_') for x in (t,))
    assert not E.needs_option('D-c') and E.needs_option('S-b') and E.needs_option('T67-c') and E.needs_option('LIN-cb')
    assert E.is_frozen('FZP4-c') and E.frozen_source('FZP4-c') == 'P4-c' and not E.needs_option('FZP4-c')
    assert E.parse_tag('ZD4r2-FZH-cb_megamat_P3') == ('ZD4r2', 'FZH-cb', 'megamat', 'P3')
    assert E.parse_tag('A1ZQ4-S1p33-b_megamat_real') == ('A1ZQ4', 'S1p33-b', 'megamat', 'real')


def test_planned_reads_by_wave():
    rows = E.planned_rows()
    per = pd.Series([r['wave'] for r in rows]).value_counts().to_dict()
    assert per == {'D': 96, 'M': 384, 'F': 60, 'K': 28, 'A': 24} and len(rows) == 592
    assert len({r['tag'] for r in rows}) == 592
    a = E.piece_a_rows()
    assert len(a) == 120 and not any(r['option'] for r in a)
    assert pd.Series([r['wave'] for r in a]).value_counts().to_dict() == {'D': 96, 'F': 12, 'K': 12}
    assert {r['context'] for r in a if r['wave'] == 'D'} == set(E.CONTEXTS)
    assert all(r['panel'] == 'apl16' and r['context'] == 'F' for r in rows if r['wave'] == 'A')
    k = [r for r in rows if r['wave'] == 'K']
    assert [r['arm'] for r in k[:4]] == ['base'] * 4 and {r['context'] for r in k} == {'K0', 'K0L0'}
    # the gated budget makes the entry's 857 with part I's 8
    assert sum(d['budget'] for d in E.WAVES.values()) + 8 == 857 <= E.READ_CAP


# ---------------------------------------------------------------------------
# the curves

def test_each_curve_returns_the_reference_at_one_with_the_entrys_slope():
    slopes = {'P2': 2.0, 'P4': 4.0, 'H': 2.0, 'S': 0.5}
    h = 1e-6
    for m, s in slopes.items():
        assert E.curve_values(m, 1.0) == pytest.approx(1.0, abs=1e-15)
        d = (E.curve_values(m, 1 + h) - E.curve_values(m, 1 - h)) / (2 * h)
        assert float(d) == pytest.approx(s, rel=1e-6)
        ref = 3.7
        assert float(E.map_potentials(m, ref, ref)) == pytest.approx(ref, rel=1e-15)
    a = np.linspace(0, 5, 11)
    assert np.allclose(E.curve_values('H', a), 2 * a ** 4 / (1 + a ** 4))
    assert np.allclose(E.curve_values('S', a), a / (0.5 + 0.5 * a))
    assert np.allclose(E.curve_values('P4', a), a ** 4)
    # the linear setting (the gain's and the base's) returns the potential itself where it is positive
    A = np.array([-1.0, 0.0, 0.3, 2.5])
    assert np.array_equal(E.map_potentials('D', A, 1.0), np.array([0.0, 0.0, 0.3, 2.5]))
    from pyolfsysm.mb_model import apl_curve
    assert np.array_equal(apl_curve(A[2:], ref=7.0), A[2:])


def test_curve_params_follow_the_option_names():
    p = E.curve_params('H-cb', 2.5)
    assert p == dict(apl_curve_claws=True, apl_curve_boutons=True, apl_curve_ref=2.5, apl_curve_n=4.0,
                     apl_curve_thr=0.0, apl_curve_ceiling=2.0)
    q = E.curve_params('P2-b', 1.0)
    assert q == dict(apl_curve_boutons=True, apl_curve_ref=1.0, apl_curve_n=2.0, apl_curve_thr=0.0)
    assert E.curve_params('LIN-cb', 3.0) == dict(apl_curve_claws=True, apl_curve_boutons=True, apl_curve_ref=3.0)
    assert E.curve_params('T67-c', 1.0)['apl_curve_thr'] == 0.67
    assert E.curve_params('S1p33-b', 1.0)['apl_curve_ceiling'] == pytest.approx(4 / 3)
    for m in E.GATED_CURVES:
        assert float(E.curve_values(m, 1.0)) == pytest.approx(1.0, abs=1e-14), m
    from pyolfsysm.mb_model import apl_curve_param_dict
    assert apl_curve_param_dict(**p) == p
    with pytest.raises(ValueError):
        E.curve_params('D-c', 1.0)


# ---------------------------------------------------------------------------
# kcq.apl_units under the gains

def _planted_run(rng, kc_div=False, bt_div=False, n_units=3, n_claws=8, n_boutons=4, T=40, t0=5):
    W = np.zeros((n_claws, n_boutons))
    W[np.arange(n_claws), rng.integers(0, n_boutons, n_claws)] = 1.0
    b = np.full((n_boutons, T), np.nan)
    b[:, t0:] = rng.random((n_boutons, T - t0)) * 50

    def m(rows):
        a = rng.random((rows, n_units)) + 0.01
        return sparse.csr_matrix(a / a.sum(axis=1, keepdims=True))
    C = np.triu(rng.random((n_units, n_units)) * 2, 1)
    C = C + C.T
    kc = SimpleNamespace(wPNKC=W, wAPLKC=rng.random((n_claws, 1)) * 2, wKCAPL=rng.random((1, n_claws)) * 0.01,
                         wAPLKC_units=sparse.csc_matrix(m(n_claws)), wKCAPL_units=sparse.csc_matrix(m(n_claws).T),
                         apl_unit_coupling=sparse.csc_matrix(C), ext_inh=np.zeros((0, 0)))
    pn = SimpleNamespace(wPNAPL=rng.random((1, n_boutons)) * 0.01, wPNAPL_units=sparse.csc_matrix(m(n_boutons).T),
                         bouton_ext_inh=np.zeros(0), bouton_sims=[b])
    mp = SimpleNamespace(time_dt=0.0005, kc=SimpleNamespace(n_apl_units=n_units, apl_taum=0.05, pn_claw_to_apl=True,
                                                             claw_dynamics=False, apl_inh_divisive=kc_div,
                                                             allow_net_inh_per_claw=False),
                         pn=SimpleNamespace(bouton_inh_divisive=bt_div, preset_wAPLPN=True, preset_wPNAPL=True))
    return mp, SimpleNamespace(kc=kc, pn=pn), b, C


def _direct(mp, rv, b, C, kc_div):
    """olfsysm.cpp's units branches written out, the claws divided or subtracted."""
    n, k = mp.kc.n_apl_units, mp.time_dt / mp.kc.apl_taum
    Ukc, Uka = rv.kc.wAPLKC_units.toarray(), rv.kc.wKCAPL_units.toarray()
    Upa = rv.pn.wPNAPL_units.toarray()
    wk, wka, wpa = rv.kc.wAPLKC.ravel(), rv.kc.wKCAPL.ravel(), rv.pn.wPNAPL.ravel()
    ref = np.zeros((n, b.shape[1]))
    for t in range(5, b.shape[1]):
        prev = ref[:, t - 1]
        i = wk * (Ukc @ prev)
        x = rv.kc.wPNKC @ b[:, t]
        claw = np.maximum(x / (1 + np.maximum(i, 0)) if kc_div else x - i, 0.0)
        drive = Uka @ (wka * claw) + Upa @ (wpa * b[:, t])
        ref[:, t] = prev + k * (-prev + n * drive + C @ prev - C.sum(axis=1) * prev)
    return ref


@pytest.mark.parametrize('kc_div,bt_div', [(False, False), (True, False), (False, True), (True, True)])
def test_unit_potentials_and_claws_under_the_gains(kc_div, bt_div):
    rng = np.random.default_rng(11)
    mp, rv, b, C = _planted_run(rng, kc_div, bt_div)
    u = AU.unit_potentials(mp, rv, b)
    ref = _direct(mp, rv, b, C, kc_div)
    assert np.allclose(u, ref, rtol=1e-12, atol=0) and u[:, -1].max() > 0
    if not kc_div:
        # the subtractive reading is the one of before, bit for bit (its loop as it stood, on the step's matrices)
        s = AU._UnitStep(mp, rv)
        old = np.zeros_like(u)
        for t in range(5, b.shape[1]):
            prev = old[:, t - 1]
            claw = s.W @ b[:, t] - s.wk * (s.Ukc @ prev)
            np.maximum(claw, 0.0, out=claw)
            drive = s.Uka @ (s.wka * claw) + s.Upa @ (s.wpa * b[:, t])
            old[:, t] = prev + ((-prev + s.n * drive) + s.C @ prev - s.csum * prev) * s.k
        assert np.array_equal(u, old)
    wk = rv.kc.wAPLKC.ravel()
    x = AU.claw_inputs_units(rv.kc.wPNKC, b[:, 5:], u[:, 4:-1], wk, rv.kc.wAPLKC_units, divisive=kc_div)
    i = wk[:, None] * (rv.kc.wAPLKC_units.toarray() @ u[:, 4:-1])
    want = rv.kc.wPNKC @ b[:, 5:]
    want = np.maximum(want / (1 + np.maximum(i, 0)) if kc_div else want - i, 0)
    assert np.allclose(x, want, rtol=1e-12, atol=0)
    rv.kc.inh_sims = [u.mean(axis=0)[None, :]]
    AU.RECORDS.clear()
    win = dict(win=np.arange(20, 30), pre=np.arange(6, 10))
    f = AU.UnitsClawReader().for_run(mp, rv, win)
    got = f(0, 'eb', 'win')(rv.kc.wPNKC, b[:, win['win']], None, wk)
    assert np.array_equal(got, AU.claw_inputs_units(rv.kc.wPNKC, b[:, win['win']], u[:, win['win'] - 1], wk,
                                                    rv.kc.wAPLKC_units, divisive=kc_div))
    AU.RECORDS.clear()


def test_the_units_reading_still_refuses_other_forms():
    rng = np.random.default_rng(2)
    for k in ('claw_dynamics', 'allow_net_inh_per_claw'):
        mp, rv, b, _ = _planted_run(rng, True, True)
        setattr(mp.kc, k, True)
        with pytest.raises(NotImplementedError):
            AU.unit_potentials(mp, rv, b)
    mp, rv, b, _ = _planted_run(rng)
    mp.kc.pn_claw_to_apl = False
    with pytest.raises(NotImplementedError):
        AU.unit_potentials(mp, rv, b)


def test_one_apl_readers():
    from experiments import E136_stage_population_fit as F
    assert E.one_apl_reader('base') is None and E.one_apl_reader('D-b') is None
    assert E.one_apl_reader('D-c') is F.claw_inputs_divisive and E.one_apl_reader('D-cb') is F.claw_inputs_divisive


# ---------------------------------------------------------------------------
# the map on a built model and the hold

def _built():
    kc = SimpleNamespace(apl_inh_divisive=False, claw_inh_pool=0.0)
    pn = SimpleNamespace(bouton_inh_divisive=False, preset_wAPLPN=True)
    mp = SimpleNamespace(kc=kc, pn=pn)
    return SimpleNamespace(vars=lambda: (mp, None, None), sim=lambda p: None), mp


def test_apply_arm_sets_the_gains_as_e92():
    for arm, flags in (('D-c', (True, False)), ('D-b', (False, True)), ('D-cb', (True, True))):
        b, mp = _built()
        rec = E.apply_arm(b, arm)
        assert (mp.kc.apl_inh_divisive, mp.pn.bouton_inh_divisive) == flags and rec['arm'] == arm
    b, mp = _built()
    assert E.apply_arm(b, 'base') == dict(arm='base')
    mp.kc.apl_inh_divisive = True
    with pytest.raises(RuntimeError):
        E.apply_arm(b, 'base')


def test_a_curve_is_refused_without_the_options_build(monkeypatch):
    monkeypatch.setattr(E, 'option_built', lambda: False)
    b, _ = _built()
    with pytest.raises(RuntimeError, match='option'):
        E.apply_arm(b, 'P2-c', ref=1.0)


def test_the_gains_hold_with_e136s_wider_bracket(monkeypatch):
    from pyolfsysm import tuning
    from experiments import E136_stage_population_fit as F
    from experiments import E161_kc_specific_gains as E161
    seen = {}
    monkeypatch.setattr(tuning, 'hold_rates', lambda sim, p, **kw: seen.update(kw) or 'held')
    monkeypatch.setattr(E161, 'hold_arm', lambda *a, **k: 'e161')
    b, _ = _built()
    assert E.hold(b, {}, (10, 5), 100, 'x', gain=False) == 'e161'
    assert E.hold(b, {}, (10, 5), 100, 'x', gain=True) == 'held'
    assert seen['apl_bracket'] == E.GAIN_APL_BRACKET == F.HOLD_RANGE_DIVISIVE_APL
    hf = E161.HOLD_FORMS[E161.HOLD_FORM]
    assert seen['thr_bracket'] == hf['thr_bracket'] and seen['tied_on'] == hf['tied_on']
    assert (seen['target_off'], seen['target_on']) == (10, 5)


# ---------------------------------------------------------------------------
# step 0's pure pieces

def test_the_split_of_a_table():
    o, u = np.array([1.0, 2.0, 3.0]), np.array([0.5, -0.5, 1.0, 0.0])
    X = 10 + o[:, None] + u[None, :]
    d = E.decompose(X)
    assert d['share_rest'] == pytest.approx(0, abs=1e-12) and d['share_odors'] + d['share_units'] == pytest.approx(1)
    assert d['sd_odors'] == pytest.approx(np.std(o) / X.mean())
    Y = X.copy()
    Y[0, 0] += 1.0
    assert E.decompose(Y)['share_rest'] > 0
    rows = E.lever_row(pd.DataFrame(X), pd.DataFrame(X * 0.4))
    assert [r['map'] for r in rows] == ['base', 'P2', 'P4', 'H', 'S']
    assert rows[0]['pre_share'] == pytest.approx(0.4) and rows[0]['sd_odors_vs_linear'] == 1.0
    assert rows[2]['sd_odors_vs_linear'] > rows[1]['sd_odors_vs_linear'] > 1 > rows[4]['sd_odors_vs_linear']


def test_the_flies_ratios_through_each_curve():
    t = np.round(np.arange(-0.2, 0.7, 0.05), 10)
    tr = pd.DataFrame({'blank @ 0': np.full(len(t), 2.0), 'a': np.where(t >= 0, 6.0, 2.0),
                       'b': np.where(t >= 0, 4.0, 2.0), 'r': np.where(t >= 0, 3.0, 2.0)}, index=t)
    apl = pd.DataFrame({'win': [3.0]}, index=['r'])
    rows = E.flies_ratio_rows(tr, apl, {'V': ('b', 'a')}, 'blank @ 0', ['r'])
    lin = next(r for r in rows if r['map'] == 'base')
    assert lin['ratio'] == pytest.approx((4 - 2) / (6 - 2)) and lin['reference'] == 3.0
    p2 = next(r for r in rows if r['map'] == 'P2')
    f = lambda A: 3.0 * (A / 3.0) ** 2   # noqa: E731
    assert p2['ratio'] == pytest.approx((f(4) - f(2)) / (f(6) - f(2)))


# ---------------------------------------------------------------------------
# the read list and the lanes

def test_the_cap_and_the_waves_budgets_refuse_a_read_beyond_them():
    rows = E.piece_a_rows()
    E.append_reads(rows)
    assert len(E.read_list()) == 120
    E.append_reads(rows)
    assert len(E.read_list()) == 120
    more = [r for r in E.planned_rows() if r['wave'] == 'M'][:5]
    with pytest.raises(RuntimeError, match='cap'):
        E.append_reads(more, cap=124)
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads(more, budgets=dict({w: d['budget'] for w, d in E.WAVES.items()}, M=4))
    assert len(E.read_list()) == 120


def test_listed_reads_must_be_the_locks():
    lock = dict(reads=dict(planned=[{k: r[k] for k in ('tag', 'wave', 'context', 'arm', 'panel', 'wiring')}
                                    for r in E.planned_rows()]))
    rl = pd.DataFrame(E.piece_a_rows())
    E.check_listed(rl, lock)
    bad = rl.copy()
    bad.loc[0, 'wiring'] = 'real'
    with pytest.raises(RuntimeError):
        E.check_listed(bad, lock)
    bad = rl.copy()
    bad.loc[0, 'wave'] = 'gated'
    with pytest.raises(RuntimeError):
        E.check_listed(bad, lock)


def _e190_list(tmp_path, n_open):
    d = M.out_dir()
    rows = [dict(order=i, tag=f'F-x{i}_megamat_P3', wave='1', context='F', step='map') for i in range(4)]
    rows.append(dict(order=4, tag='ZQ4-x_megamat_P3', wave='a2', context='ZQ4', step='zmap'))
    rows.append(dict(order=5, tag='L1-x_megamat_P3', wave='67', context='L1', step='coupled'))
    pd.DataFrame(rows).to_csv(d / M.READ_LIST, index=False)
    done = [r['tag'] for r in rows[:4 - n_open]]
    pd.DataFrame(dict(tag=done)).to_csv(d / 'reads_h_h-1.csv', index=False)


def test_e190_open_counts_what_its_lanes_may_take(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(sha256='x'))
    monkeypatch.setattr(M, 'identity_state', lambda lock=None, which=M.IDENTITIES: 'missing')
    monkeypatch.setattr(M, 'a2_open', lambda lock: False)
    _e190_list(tmp_path, 2)
    assert E.e190_open() == 2
    (M.out_dir() / 'claims' / 'F-x3_megamat_P3').mkdir(parents=True)
    assert E.e190_open() == 1
    monkeypatch.setattr(M, 'a2_open', lambda lock: True)
    assert E.e190_open() == 2
    monkeypatch.setattr(M, 'identity_state', lambda lock=None, which=M.IDENTITIES: 'exact')
    assert E.e190_open() == 3
    _e190_list(tmp_path, 0)
    monkeypatch.setattr(M, 'a2_open', lambda lock: False)
    monkeypatch.setattr(M, 'identity_state', lambda lock=None, which=M.IDENTITIES: 'missing')
    assert E.e190_open() == 0


def _lane_setup(monkeypatch, n190):
    lock = dict(sha256='L', reads=dict(planned=[{k: r[k] for k in ('tag', 'wave', 'context', 'arm', 'panel', 'wiring')}
                                                for r in E.planned_rows()]))
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(sha256='x'))
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.LOCK_IDENTITIES: 'exact')
    monkeypatch.setattr(E, 'identities_of_record', lambda row: {})
    monkeypatch.setattr(E, 'e190_open', lambda: n190)
    monkeypatch.setattr(E, 'e190_contexts', lambda: {})
    monkeypatch.setattr(E, 'option_built', lambda: False)
    made = []
    monkeypatch.setattr(E, 'read', lambda row, lane, lk, reclaim=False, done=None, lock190=None:
                        made.append(row['tag']) or dict(tag=row['tag']))
    E.append_reads(E.piece_a_rows()[:6] + [r for r in E.planned_rows() if r['option']][:3])
    return made


def test_no_row_is_taken_while_e190_lists_one_open(monkeypatch):
    made = _lane_setup(monkeypatch, 3)
    with pytest.raises(SystemExit) as e:
        E.part_read('h-1', max_rss_gb=None, log=lambda *_: None)
    assert e.value.code == E.EXIT_WAIT_E190 and made == []
    monkeypatch.setattr(E, 'e190_open', lambda: 0)
    assert E.part_read('h-1', max_rss_gb=None, log=lambda *_: None) == 6
    # the rows that need olfsysm's option are held back without its build
    assert len(made) == 6 and not any(E.needs_option(E.parse_tag(t)[1]) for t in made)


def test_a_wait_for_e190_then_reads(monkeypatch):
    made = _lane_setup(monkeypatch, 0)
    n = iter([2, 0, 0, 0, 0, 0, 0, 0])
    monkeypatch.setattr(E, 'e190_open', lambda: next(n))
    monkeypatch.setattr(E.time, 'sleep', lambda s: None)
    assert E.part_read('h-1', max_rss_gb=None, wait_e190_min=0.01, log=lambda *_: None) == 6 and len(made) == 6


def test_lane_order_drops_unheld_contexts_and_reads_moving_ones_first():
    rows = [dict(tag=str(i), context=c) for i, c in enumerate(['F', 'ZH2', 'ZQ4', 'ZR3', 'ZQ4'])]
    got = E.lane_order(rows, {'ZH2': dict(held=False, moves=None), 'ZQ4': dict(held=True, moves=True),
                              'ZR3': dict(held=None, moves=False)})
    assert [r['tag'] for r in got] == ['2', '4', '0', '3']


def test_row_ready_gates(monkeypatch):
    lock = dict(sha256='L')
    st = {'lock': 'exact', 'claws': 'missing', 'option': 'missing'}

    def state(lock=None, which=E.LOCK_IDENTITIES):
        return st['claws'] if tuple(which) == (E.CLAWS_CHECK,) else st['option'] if tuple(which) == \
            E.OPTION_IDENTITIES else st['lock']
    monkeypatch.setattr(E, 'identity_state', state)
    monkeypatch.setattr(E, 'identities_of_record', lambda row: {})
    one = E._row('D', 'F', 'D-c', 'P3')
    loc = E._row('D', 'L0', 'D-c', 'P3')
    cur = E._row('M', 'F', 'P2-c', 'P3')
    k0 = E._row('K', 'K0L0', 'P4-c', 'P3')
    assert E.row_ready(one, lock, option=False)[0] and not E.row_ready(loc, lock, option=False)[0]
    st['claws'] = 'exact'
    assert E.row_ready(loc, lock, option=False)[0]
    assert not E.row_ready(cur, lock, option=False)[0]
    assert not E.row_ready(cur, lock, option=True)[0]
    st['option'] = 'exact'
    assert E.row_ready(cur, lock, option=True)[0]
    assert not E.row_ready(k0, lock, option=True, done=set())[0]
    assert E.row_ready(k0, lock, option=True, done={'K0L0-base_megamat_P3'})[0]
    st['lock'] = 'failed'
    assert not E.row_ready(one, lock, option=True)[0]


def test_identity_state_by_the_lock():
    lock = dict(sha256='A')
    assert E.identity_state(lock) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True) for k in E.LOCK_IDENTITIES}))
    assert E.identity_state(lock) == 'exact' and E.identity_state(dict(sha256='B')) == 'missing'
    assert E.identity_state(lock, (E.CLAWS_CHECK,)) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', zero=dict(exact=False)))
    assert E.identity_state(lock) == 'failed'


def test_reads_refuse_without_a_lock(monkeypatch, tmp_path):
    monkeypatch.setattr(E, 'LOCK_COPY', tmp_path / 'none.json')
    with pytest.raises(PermissionError):
        E.require_lock()
    E.LOCK_COPY.write_text(json.dumps(dict(a=1)) + '\n')
    with pytest.raises(PermissionError):
        E.require_lock(check_git=False)
    E.lock_path().write_text(E.LOCK_COPY.read_text())
    assert E.require_lock(check_git=False)['a'] == 1


def test_e101_power_parses_the_flies_readings(monkeypatch, tmp_path):
    from kcq import harness as H
    d = tmp_path / 'results' / 'E101_apl_vs_kc_claws'
    d.mkdir(parents=True)
    rows = [dict(reading='carrying', b_mult=0.0, ratio_id='r3', quantity='APL', flies='L',
                 readings='paa @ -5: 0.407 [0.186, 0.843] (4 flies)'),
            dict(reading='carrying', b_mult=0.0, ratio_id='r3', quantity='claws', flies='L',
                 readings='paa @ -5: 0.719 [0.477, 1.03] (7 flies)')]
    (d / 'c_x2_flies.csv').write_text('# caveat\n' + pd.DataFrame(rows).to_csv(index=False))
    monkeypatch.setattr(H, 'shared_dir', lambda: tmp_path)
    p = E.e101_power()
    assert len(p) == 1 and p['power'].iloc[0] == pytest.approx(np.log(0.407) / np.log(0.719))


@pytest.mark.skipif(QUICK, reason='runs the model')
def test_units_reading_matches_olfsysm_under_both_gains():
    """The units' potentials integrated again and the claws read under D-cb equal olfsysm's own (two odors, the
    hemibrain's units uncoupled, on P3)."""
    r = E.claws_check('D-cb')
    assert r['exact'] and r['n_units'] > 100 and r['steps_compared'] > 0
    assert r['form']['apl_inh_divisive'] and r['form']['bouton_inh_divisive']


# ---------------------------------------------------------------------------
# piece B: the curve in the readers

def _with_curve(mp, claws=True, boutons=False, ref=0.05, n=4.0, ceiling=2.0, thr=0.0):
    mp.kc.apl_curve_claws, mp.kc.apl_curve_boutons = claws, boutons
    mp.kc.apl_curve_ref, mp.kc.apl_curve_n, mp.kc.apl_curve_ceiling, mp.kc.apl_curve_thr = ref, n, ceiling, thr
    return mp


def _direct_curve(mp, rv, b, C, f, kc_div=False):
    n, k = mp.kc.n_apl_units, mp.time_dt / mp.kc.apl_taum
    Ukc, Uka = rv.kc.wAPLKC_units.toarray(), rv.kc.wKCAPL_units.toarray()
    Upa = rv.pn.wPNAPL_units.toarray()
    wk, wka, wpa = rv.kc.wAPLKC.ravel(), rv.kc.wKCAPL.ravel(), rv.pn.wPNAPL.ravel()
    ref = np.zeros((n, b.shape[1]))
    for t in range(5, b.shape[1]):
        prev = ref[:, t - 1]
        i = wk * (Ukc @ f(prev))
        x = rv.kc.wPNKC @ b[:, t]
        claw = np.maximum(x / (1 + np.maximum(i, 0)) if kc_div else x - i, 0.0)
        drive = Uka @ (wka * claw) + Upa @ (wpa * b[:, t])
        ref[:, t] = prev + k * (-prev + n * drive + C @ prev - C.sum(axis=1) * prev)
    return ref


@pytest.mark.parametrize('kc_div', [False, True])
def test_unit_potentials_and_claws_through_the_curve(monkeypatch, kc_div):
    import olfsysm
    from pyolfsysm.mb_model import apl_curve
    monkeypatch.delattr(olfsysm, 'apl_curve', raising=False)
    rng = np.random.default_rng(5)
    mp, rv, b, C = _planted_run(rng, kc_div)
    _with_curve(mp)
    f = (lambda A: apl_curve(A, ref=0.05, n=4.0, ceiling=2.0))
    u = AU.unit_potentials(mp, rv, b)
    assert np.allclose(u, _direct_curve(mp, rv, b, C, f, kc_div), rtol=1e-12, atol=0)
    lin = AU.unit_potentials(_with_curve(_planted_run(np.random.default_rng(5), kc_div)[0], claws=False), rv, b)
    assert not np.allclose(u, lin)
    wk = rv.kc.wAPLKC.ravel()
    x = AU.claw_inputs_units(rv.kc.wPNKC, b[:, 5:], u[:, 4:-1], wk, rv.kc.wAPLKC_units, divisive=kc_div,
                             curve=AU.curve_of(mp))
    i = wk[:, None] * (rv.kc.wAPLKC_units.toarray() @ f(u[:, 4:-1]))
    want = rv.kc.wPNKC @ b[:, 5:]
    want = np.maximum(want / (1 + np.maximum(i, 0)) if kc_div else want - i, 0)
    assert np.allclose(x, want, rtol=1e-12, atol=0)
    rv.kc.inh_sims = [u.mean(axis=0)[None, :]]
    AU.RECORDS.clear()
    win = dict(win=np.arange(20, 30))
    got = AU.UnitsClawReader().for_run(mp, rv, win)(0, 'eb', 'win')(rv.kc.wPNKC, b[:, win['win']], None, wk)
    assert np.allclose(got, AU.claw_inputs_units(rv.kc.wPNKC, b[:, win['win']], u[:, win['win'] - 1], wk,
                                                 rv.kc.wAPLKC_units, divisive=kc_div, curve=f), rtol=1e-12, atol=0)
    AU.RECORDS.clear()
    # the switch at the boutons alone changes nothing in the reading (the saved bouton rates carry it)
    assert AU.curve_of(_with_curve(mp, claws=False, boutons=True)) is None


def test_curve_of_prefers_olfsysms_own(monkeypatch):
    import olfsysm
    seen = []
    monkeypatch.setattr(olfsysm, 'apl_curve', lambda mp, A: seen.append(A.shape) or np.asarray(A) * 2.0, raising=False)
    mp = _with_curve(SimpleNamespace(kc=SimpleNamespace()))
    f = AU.curve_of(mp)
    assert np.array_equal(f(np.ones((3, 4))), np.full((3, 4), 2.0)) and seen == [(12,)]
    assert AU.curve_of(_with_curve(SimpleNamespace(kc=SimpleNamespace()), claws=False)) is None


def test_the_one_apl_curve_reader(monkeypatch):
    import olfsysm
    from pyolfsysm.mb_model import apl_curve
    monkeypatch.delattr(olfsysm, 'apl_curve', raising=False)
    rng = np.random.default_rng(8)
    W, bt, inh, wk = rng.random((6, 3)), rng.random((3, 10)) * 30, rng.random(10) * 0.1, rng.random(6)
    mp = _with_curve(SimpleNamespace(kc=SimpleNamespace(apl_inh_divisive=False), pn=SimpleNamespace()), ref=0.05, n=2.0,
                     ceiling=INF)
    rd = E.one_apl_reader('P2-c', mp)
    want = np.maximum(W @ bt - np.outer(wk, apl_curve(inh, ref=0.05, n=2.0)), 0)
    assert np.allclose(rd(W, bt, inh, wk), want, rtol=1e-12, atol=0)
    assert E.one_apl_reader('P2-b', mp) is None and E.one_apl_reader('FZP2-c', mp) is None
    from experiments import E90_model_stages as E90
    mp1 = _with_curve(SimpleNamespace(kc=SimpleNamespace(apl_inh_divisive=False), pn=SimpleNamespace()), ref=0.05,
                      n=1.0, ceiling=INF)
    assert np.array_equal(E.one_apl_reader('LIN-cb', mp1)(W, bt, inh, wk), E90.claw_inputs(W, bt.copy(), inh, wk))


INF = float('inf')


# ---------------------------------------------------------------------------
# piece B: the folds by choice, the chance of the grid, the classes and the letters

def _planted_choice(seed=0, n_w=4):
    rng = np.random.default_rng(seed)
    odors = [(o,) for o in 'abcdefgh']
    base = rng.normal(size=(n_w, 8))
    R = {'base': base, 'x': base * 0.5, 'y': base.copy()}
    R['y'][:, :2] *= 0.1          # y is best on odors a and b only
    return R, odors


def test_a_folds_choice_never_sees_its_odors_entries():
    R, odors = _planted_choice()
    folds = [['a', 'b'], ['c', 'd'], ['e', 'f'], ['g', 'h']]
    fc = E.folds_by_choice(R, R, odors, folds)
    assert fc['folds'][0]['chosen'] == 'x' and fc['chosen_all'] in ('x', 'y')
    R2 = {k: v.copy() for k, v in R.items()}
    R2['x'][:, :2] *= 100.0       # x made worse only on fold 0's own entries
    fc2 = E.folds_by_choice(R2, R, odors, folds)
    assert fc2['folds'][0]['chosen'] == fc['folds'][0]['chosen']
    assert fc2['folds'][0]['fall_other_folds_a'] == pytest.approx(fc['folds'][0]['fall_other_folds_a'])
    # the folds pooled against the arm chosen on all odors
    assert fc['holds'] is True and fc['keep_share'] >= 0.5
    none = E.folds_by_choice({'base': R['base'], 'z': R['base'] * 2}, {'base': R['base'], 'z': R['base'] * 2}, odors,
                             folds)
    assert none['chosen_all'] == 'base' and none['holds'] is None


def test_the_chance_of_the_grid():
    R, _ = _planted_choice()
    perm = [{k: v * (1 + 0.01 * i) for k, v in {'base': R['base'], 'x': R['base'] * 0.9}.items()} for i in range(20)]
    g = E.grid_chance(R, perm)
    assert g['chosen'] == 'x' and g['n_below'] == 20 and g['beyond'] is True
    g2 = E.grid_chance({'base': R['base'], 'x': R['base'] * 0.99}, perm)
    assert g2['beyond'] is False and g2['n_below'] < 19
    assert E.grid_chance({'base': R['base'], 'x': R['base'] * 2}, perm)['beyond'] is None


def _vals(changes, stage_changes=None, n=4, base=1.0):
    ws = ['P3', 'P4', 'M2', 'M3'][:n]
    out = {}
    for name, ch in changes.items():
        out[name] = {w: dict(stage=base + ch[i], **{s: base + (stage_changes or {}).get(name, {}).get(s, 0.0)
                                                    for s in M.STAGE_BARS}) for i, w in enumerate(ws)}
    return out


def test_arm_classes_on_planted_values():
    fam, zb = 'family', 'ZQ4-base'
    tb = _vals({fam: [0, 0, 0, 0], zb: [0, 0, 0, 0], 'ZQ4-P4-c': [-0.05, -0.06, -0.04, -0.05],
                'F-P4-c': [0.0, 0.0, 0.0, 0.0]}, {'ZQ4-P4-c': {'kc_soma': 0.08}})
    vals = {'T_b': tb, 'T_a': tb}
    r = E.arm_classes(vals, 'ZQ4', 'P4-c')
    assert r['moves'] and r['falls'] and not r['rises'] and r['at_cost'] and not r['does_nothing']
    assert r['compartment_changes'] and r['compartment_toward'] and r['below_family']
    tb2 = _vals({fam: [0] * 4, 'F-D-b': [0.01, -0.01, 0.0, 0.005]})
    r2 = E.arm_classes({'T_b': tb2, 'T_a': tb2}, 'F', 'D-b')
    assert r2['does_nothing'] and not r2['moves'] and r2['at_cost'] is False
    assert E.arm_classes({'T_b': tb2, 'T_a': tb2}, 'F', 'D-b', at_bound=True)['moves'] is None
    assert E.arm_classes({'T_b': tb2, 'T_a': {}}, 'F', 'D-b')['moves'] is None


def test_improves_and_holds_and_the_letters():
    good = dict(context='F', arm='P4-c', map='P4', site='c', moves=True, falls=True, rises=False, at_cost=False,
                holds_odors=True, beyond_chance=True, passes_guard=True, holds_panels=True)
    assert E.improves_and_holds(good) is True
    assert E.improves_and_holds(dict(good, holds_panels=None)) is None
    assert E.improves_and_holds(dict(good, beyond_chance=False)) is False
    assert E.improves_and_holds(dict(good, context='L0', below_family=False)) is False
    rows = [dict(good, improves_and_holds=True)]
    assert E.outcome_letters(True, False, rows)['first'] == 'z'
    assert E.outcome_letters(False, False, rows)['first'] == 'a'
    b = [dict(good, holds_odors=False, improves_and_holds=False)]
    assert E.outcome_letters(False, False, b)['first'] == 'b'
    c = [dict(good, at_cost=True, improves_and_holds=False), dict(good, arm='S-b', falls=False, rises=True,
                                                                     improves_and_holds=False)]
    assert E.outcome_letters(False, False, c)['first'] == 'c'
    d = [dict(context='F', arm='D-c', map='D', site='c', moves=False, falls=False, rises=False, at_cost=False)]
    assert E.outcome_letters(False, True, d) == dict(first='d', beside=['y'], e_toward=False, e_specific=False,
                                                     h_inside_bands=None)
    pend = [dict(good, holds_panels=None, improves_and_holds=None)]
    assert E.outcome_letters(False, False, pend)['first'] is None
    pull = [dict(good, site='c', at_cost=True), dict(good, arm='P4-b', site='b', falls=False, rises=True)]
    assert 'i' in E.outcome_letters(False, False, pull)['beside']
    ctx = [dict(context='F', fall=0.05, beyond=False), dict(context='L0', fall=0.01, beyond=True)]
    assert 'k' in E.outcome_letters(False, False, d, ctx)['beside']
    eq = [dict(d[0], context='ZQ4', compartment_changes=False), dict(d[0], context='ZH2', compartment_changes=False)]
    assert 'f' in E.outcome_letters(False, False, eq)['beside']
    h = E.outcome_letters(False, False, d, apl16=[dict(arm='P4-c', evens=True, bands_kept=False)])
    assert 'h' in h['beside'] and h['h_inside_bands'] is False


def test_the_suppression_spread_is_e35s():
    from kcq import harness as H
    on = pd.Series(np.linspace(0.02, 0.1, 16), index=H.APL16_ODORS)
    off = on * np.linspace(1.5, 3.0, 16)
    assert E.suppression_spread(on, off) == pytest.approx(float(np.log(np.linspace(1.5, 3.0, 16)).std(ddof=1)))
    on0 = on.copy()
    on0.iloc[0] = 0.0
    assert np.isfinite(E.suppression_spread(on0, off))


# ---------------------------------------------------------------------------
# piece B: the gated reads, the plan and the amendment

def test_gated_reads_are_kept_apart_and_checked_by_their_gate(monkeypatch):
    E.append_reads(E.piece_a_rows()[:3])
    g = [dict(E._row('gated', 'L1', 'P4-c', w), gate='coupled_units') for w in E.T_WIRINGS]
    E.append_reads(g)
    main = pd.read_csv(E.out_dir() / E.READ_LIST, dtype=str)
    assert len(main) == 3 and 'gated' not in set(main['wave'])
    rl = E.read_list()
    assert len(rl) == 7 and list(rl['wave'].iloc[3:]) == ['gated'] * 4
    lock = dict(reads=dict(planned=[{k: r[k] for k in ('tag', 'wave', 'context', 'arm', 'panel', 'wiring')}
                                    for r in E.planned_rows()]))
    with pytest.raises(RuntimeError, match='amendment b'):
        E.check_listed(rl, lock)
    lock[E.B_KEY] = {}
    with pytest.raises(RuntimeError, match='gate'):
        E.check_listed(rl, lock)
    M._write_json(E.gates_path(), dict(gates=dict(coupled_units=dict(tags=[r['tag'] for r in g]))))
    E.check_listed(rl, lock)
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads([dict(E._row('gated', 'L1', 'P2-c', w), gate='x') for w in E.ALL_WIRINGS] * 1,
                       budgets=dict({w: d['budget'] for w, d in E.WAVES.items()}, gated=6))


def test_gate_rows_follow_the_rules(monkeypatch):
    def base_run(ctx, w, panel='megamat'):
        missing = ctx in ('A1ZQ4', 'A1ZK64', 'A1L0') or (ctx == 'ZC12' and w in ('P1', 'P2', 'M1'))
        return None if missing else object()
    monkeypatch.setattr(E, 'base_run', base_run)
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: {})
    monkeypatch.setattr(E._a2(), 'context_labels', lambda ctx, lock: np.arange(int(ctx[2:]) if ctx[2:].isdigit()
                                                                              else 4) % 4)
    a = dict(context='ZC12', arm='P4-c', map='P4', site='c', falls=True, moves=True, at_cost=False, at_bound=False,
             change_T_b=-0.05, holds_odors=True, beyond_chance=True, passes_guard=True, compartment_changes=False)
    l0 = dict(a, context='L0', arm='S-b', map='S', site='b', falls=False, moves=True, change_T_b=0.04,
              holds_odors=None)
    zq = dict(a, context='ZQ4', arm='H-c', map='H', compartment_changes=True, compartment_diff_T_b=-0.03,
              falls=False, moves=False)
    gr = E.gate_rows([a, l0, zq], {})
    ow = [r['tag'] for r in gr['other_wirings']['rows']]
    assert len(ow) == 7 and 'ZC12-base_megamat_P1' in ow and 'ZC12-P4-c_megamat_real' in ow
    assert all(r['gate'] == 'other_wirings' and r['wave'] == 'gated' for r in gr['other_wirings']['rows'])
    assert [r['tag'] for r in gr['coupled_units']['rows']] == [f'L1-S-b_megamat_{w}' for w in E.T_WIRINGS]
    pl = {r['context'] for r in gr['place']['rows']}
    assert pl == {'ZD4r1', 'ZD4r2', 'ZD4r3', 'ZQ4'} and 'ZQ4-FZH-c_megamat_P3' in {r['tag'] for r in gr['place']['rows']}
    assert {r['arm'] for r in gr['release_threshold']['rows']} == {'T67-c'}
    on = gr['one_number_fitted']['rows']
    # ZC12's bases on P1, P2 and M1 are other_wirings' (each base listed once)
    assert {r['arm'] for r in on} == {'P1p5-c', 'P3-c', 'P6-c'} and len(on) == 8 * 3
    fm = gr['fitted_model_in_compartments']['rows']
    assert len(fm) == 12 + 12 and {r['context'] for r in fm} == set(E.A1_LOCAL)
    with pytest.raises(NotImplementedError):
        E.gate_rows([dict(a, context='ZC12', at_cost=False, below_family=True)], {})
    conf = E.gate_rows([dict(a, context='F')], {})['confirmation']['rows']
    assert {r['panel'] for r in conf} == {'validation2', 'mixtures', 'apl16'} and len(conf) == 12
    for g, x in gr.items():
        assert len(x['rows']) <= E.GATES[g]['reads'], g


def test_the_plan_lists_every_planned_read(monkeypatch):
    lock = dict(reads=dict(planned=[{k: r[k] for k in ('tag', 'wave', 'context', 'arm', 'panel', 'wiring')}
                                    for r in E.planned_rows()]))
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(E, 'e190_contexts', lambda: {'ZK64': dict(held=False, moves=None)})
    rl = E.part_plan(log=lambda *_: None)
    assert len(rl) == 592 - 60 and 'ZK64' not in set(rl['context'])
    assert list(rl['wave'].iloc[:96 - 12]) == ['D'] * (96 - 12)


def test_identities_under_an_amended_lock():
    rec = {'a': 1}
    M._write_json(E.identity_path(), dict(lock_sha256='OLD', **{k: dict(exact=True) for k in E.LOCK_IDENTITIES}))
    amended = dict(sha256='NEW', results_sha256='NEW', **{E.B_KEY: dict(writing=dict(previous_lock_sha256='OLD'))})
    assert E.identity_state(amended) == 'exact' and E.identity_state(dict(sha256='NEW')) == 'missing'
    assert rec


def test_panels_hold_by_their_bars():
    keys = list(E.PANEL_HOLD_BARS)
    base = {k: {'P3': 1.0, 'P4': 1.0} for k in keys}
    ok = {k: {'P3': 1.0 + E.PANEL_HOLD_BARS[k] / 2, 'P4': 1.0} for k in keys}
    assert E.panels_hold(ok, base, ['', ''])['holds'] is True
    bad = {**ok, keys[0]: {'P3': 1.1, 'P4': 1.1}}
    assert E.panels_hold(bad, base, [''])['holds'] is False
    assert E.panels_hold(ok, base, ['rate_on'])['holds'] is False
    assert E.panels_hold({keys[0]: ok[keys[0]]}, base, [])['holds'] is None


def test_the_place_and_coupling_classes():
    fam, zb = 'family', 'ZQ4-base'
    ch = {fam: [0] * 4, zb: [0] * 4, 'ZQ4-P4-c': [-0.1] * 4, 'ZQ4-FZP4-c': [-0.06] * 4, 'L0-base': [0] * 4,
          'L0-S-b': [-0.04] * 4, 'L1-base': [0] * 4, 'L1-S-b': [-0.01] * 4}
    for d in (1, 2, 3):
        ch[f'ZD4r{d}-base'] = [0] * 4
        ch[f'ZD4r{d}-P4-c'] = [-0.05] * 4
    tb = _vals(ch)
    vals = {'T_b': tb, 'T_a': tb}
    rows = [dict(context=c, arm=a, map=E.parse_arm(a)[0], site=E.parse_arm(a)[1])
            for c, a in [('ZQ4', 'P4-c'), ('ZD4r1', 'P4-c'), ('ZD4r2', 'P4-c'), ('ZD4r3', 'P4-c'), ('L0', 'S-b'),
                         ('L1', 'S-b')]]
    E.place_classes(vals, rows, [('ZQ4', 'FZP4-c')])
    z = rows[0]
    assert z['specific_to_place'] is True and z['gain_by_place'] is True
    assert rows[4]['holds_coupled'] is False


def test_check_form_catches_a_map_set_back():
    b, mp = _built()
    form = E.apply_arm(b, 'D-cb')
    E.check_form(b, form)
    mp.kc.apl_inh_divisive = False
    with pytest.raises(RuntimeError):
        E.check_form(b, form)
    b2, mp2 = _built()
    E.check_form(b2, E.apply_arm(b2, 'base'))
    mp2.pn.bouton_inh_divisive = True
    with pytest.raises(RuntimeError):
        E.check_form(b2, dict(arm='base'))
