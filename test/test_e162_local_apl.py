"""Tests of experiments/E162_local_apl.py and kcq/apl_units.py (E162, a local APL in the best family): the couplings and
the largest one the time step allows, the unit tables (permuted, equal shares) and their invariants, the planned reads,
the units' potentials and claws on a planted network against a direct loop, and (not with QUICK=1) the family with every
synapse shared equally by two units returning the single-APL family, and the units' reading against olfsysm's own."""
import json
import os
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from experiments import E162_local_apl as E
from kcq import apl_units as AU

QUICK = bool(os.environ.get('QUICK'))


def test_couplings():
    import olfsysm as osm
    from pyolfsysm.mb_model import get_apl_unit_coupling, load_apl_unit_distances
    assert E.COUPLINGS == ('0', '0.3', '1', '3', 'max')
    assert [E.coupling_value(c) for c in E.COUPLINGS[:4]] == [0.0, 0.3, 1.0, 3.0]
    m = E.coupling_value('max')
    assert 15.0 < m < 17.0
    mp = osm.ModelParams()
    d = load_apl_unit_distances()

    def step(c):
        return mp.time_dt / mp.kc.apl_taum * (1 + get_apl_unit_coupling(c, dists=d).to_numpy().sum(axis=1).max())
    assert step(m) <= 1.0 < step(m * (1 + 1e-6))
    with pytest.raises(ValueError):
        E.coupling_value('2')
    assert E.arm_name('0.3') == 'U0.3' and E.arm_name('1', 'perm2') == 'U1_perm2'
    a = E.unit_arm('max', 'perm1')
    assert a.searched == () and a.kws == {'apl_unit_coupling': m, AU.TABLES_KW: 'perm1'}


def _planted_tables(rng, n_claws=60, n_boutons=12, n_units=7):
    def shares(n, p_zero):
        x = rng.random((n, n_units)) * (rng.random((n, n_units)) < 0.4)
        x[x.sum(axis=1) == 0, 0] = 1.0
        x /= x.sum(axis=1, keepdims=True)
        x[rng.random(n) < p_zero] = 0.0
        return sparse.csr_matrix(x)
    return AU.UnitTables('planted', shares(n_claws, 0.2), shares(n_claws, 0.2), shares(n_boutons, 0.2),
                         shares(n_boutons, 0.2))


def test_permuted_tables_keep_summed_weights():
    rng = np.random.default_rng(0)
    t = _planted_tables(rng)
    types = np.array(['g', 'ab', "a'b'"])[rng.integers(0, 3, t.apl_kc.shape[0])]
    AU.check_tables(t)
    p1, p2 = AU.permuted(t, types, 1), AU.permuted(t, types, 2)
    AU.check_tables(p1)
    assert p1.name == 'perm1' and p1.digest() != t.digest() and p1.digest() != p2.digest()
    assert p1.digest() == AU.permuted(t, types, 1).digest()
    wc, wb = rng.random(t.apl_kc.shape[0]) + 0.5, rng.random(t.apl_pn.shape[0]) + 0.5
    for k, w in (('apl_kc', wc), ('kc_apl', wc), ('apl_pn', wb), ('pn_apl', wb)):
        assert np.allclose(AU.summed_weights(w, getattr(p1, k)), AU.summed_weights(w, getattr(t, k)), rtol=0,
                           atol=1e-12)
    # a claw's two rows move together, within its KC type
    a, b = t.apl_kc.toarray(), t.kc_apl.toarray()
    for i in range(t.apl_kc.shape[0]):
        src = [j for j in range(len(a)) if np.array_equal(a[j], p1.apl_kc[i].toarray()[0])
               and np.array_equal(b[j], p1.kc_apl[i].toarray()[0])]
        assert src and any(types[j] == types[i] for j in src)
    with pytest.raises(ValueError):
        AU.permuted(t, types[:-1], 1)


def test_equal_share_tables():
    t = AU.equal_shares(5, 3)
    AU.check_tables(t, 5, 3)
    assert t.n_units == 2 and t.name == 'equal2'
    assert (t.apl_kc.toarray() == 0.5).all() and (t.pn_apl.toarray() == 0.5).all()
    assert np.array_equal(t.distances.to_numpy(), [[0.0, 1.0], [1.0, 0.0]])
    with pytest.raises(ValueError):
        AU.equal_shares(5, 3, 1)
    with pytest.raises(ValueError):
        AU.check_tables(t, 6, 3)
    bad = AU.UnitTables('bad', sparse.csr_matrix([[0.7, 0.0]]), t.kc_apl[:1], t.apl_pn, t.pn_apl)
    with pytest.raises(ValueError):
        AU.check_tables(bad)
    assert np.array_equal(AU.summed_weights([2.0, 3.0], sparse.csr_matrix([[0.5, 0.5], [0.0, 0.0]])), [2.0, 0.0])


def test_planned_reads():
    from experiments import E136_stage_population_fit as F
    u, p = E.planned_reads('U'), E.planned_reads('P')
    assert len(u) == 25 * len(F.READ_PANELS) and len(p) == 4 * len(F.READ_PANELS)
    for pan in F.READ_PANELS:
        assert sum(x[2] == pan for x in u) == 25 and sum(x[2] == pan for x in p) == 4
    tags = [E.read_tag(*x) for x in u + p]
    assert len(set(tags)) == len(tags)
    assert u[0] == ('0', 'hemibrain', 'megamat', 'real') and all(x[3] == 'real' for x in p)
    assert {x[1] for x in p} == {'perm1', 'perm2'} and {x[0] for x in p} == {'0', '1'}


def _planted_run(rng, n_units=3, n_claws=8, n_boutons=4, T=40, t0=5):
    W = np.zeros((n_claws, n_boutons))
    W[np.arange(n_claws), rng.integers(0, n_boutons, n_claws)] = 1.0
    b = np.full((n_boutons, T), np.nan)
    b[:, t0:] = rng.random((n_boutons, T - t0)) * 50
    sh = _planted_tables(rng, n_claws, n_boutons, n_units)
    C = rng.random((n_units, n_units)) * 2
    C = np.triu(C, 1)
    C = C + C.T
    kc = SimpleNamespace(wPNKC=W, wAPLKC=rng.random((n_claws, 1)), wKCAPL=rng.random((1, n_claws)) * 0.01,
                         wAPLKC_units=sparse.csc_matrix(sh.apl_kc), wKCAPL_units=sparse.csc_matrix(sh.kc_apl.T),
                         apl_unit_coupling=sparse.csc_matrix(C), ext_inh=np.zeros((0, 0)))
    pn = SimpleNamespace(wPNAPL=rng.random((1, n_boutons)) * 0.01, wPNAPL_units=sparse.csc_matrix(sh.pn_apl.T),
                         bouton_ext_inh=np.zeros(0), bouton_sims=[b])
    mp = SimpleNamespace(time_dt=0.0005, kc=SimpleNamespace(n_apl_units=n_units, apl_taum=0.05, pn_claw_to_apl=True,
                                                             claw_dynamics=False, apl_inh_divisive=False,
                                                             allow_net_inh_per_claw=False),
                         pn=SimpleNamespace(bouton_inh_divisive=False, preset_wAPLPN=True, preset_wPNAPL=True))
    return mp, SimpleNamespace(kc=kc, pn=pn), b, C


def test_unit_potentials_planted():
    rng = np.random.default_rng(3)
    mp, rv, b, C = _planted_run(rng)
    u = AU.unit_potentials(mp, rv, b)
    # the direct loop, written out from olfsysm.cpp's units branches
    n, k = mp.kc.n_apl_units, mp.time_dt / mp.kc.apl_taum
    Ukc, Uka = rv.kc.wAPLKC_units.toarray(), rv.kc.wKCAPL_units.toarray()
    Upa = rv.pn.wPNAPL_units.toarray()
    wk, wka, wpa = rv.kc.wAPLKC.ravel(), rv.kc.wKCAPL.ravel(), rv.pn.wPNAPL.ravel()
    ref = np.zeros_like(u)
    for t in range(5, b.shape[1]):
        prev = ref[:, t - 1]
        claw = np.maximum(rv.kc.wPNKC @ b[:, t] - wk * (Ukc @ prev), 0.0)
        drive = Uka @ (wka * claw) + Upa @ (wpa * b[:, t])
        ref[:, t] = prev + k * (-prev + n * drive + C @ prev - C.sum(axis=1) * prev)
    assert np.allclose(u, ref, rtol=1e-12, atol=0) and (u[:, :5] == 0).all() and u[:, -1].max() > 0
    AU.unit_potentials(mp, rv, b, inh_mean=ref.mean(axis=0))
    with pytest.raises(RuntimeError):
        AU.unit_potentials(mp, rv, b, inh_mean=ref.mean(axis=0) * 1.01)
    x = AU.claw_inputs_units(rv.kc.wPNKC, b[:, 5:], u[:, 4:-1], wk, rv.kc.wAPLKC_units)
    assert np.allclose(x, np.maximum(rv.kc.wPNKC @ b[:, 5:] - wk[:, None] * (Ukc @ u[:, 4:-1]), 0), rtol=1e-12, atol=0)
    mp.kc.claw_dynamics = True
    with pytest.raises(NotImplementedError):
        AU.unit_potentials(mp, rv, b)


def test_units_claw_reader_planted():
    rng = np.random.default_rng(4)
    mp, rv, b, C = _planted_run(rng)
    u = AU.unit_potentials(mp, rv, b)
    rv.kc.inh_sims = [u.mean(axis=0)[None, :]]
    AU.RECORDS.clear()
    win = dict(win=np.arange(20, 30), pre=np.arange(6, 10))
    f = AU.UnitsClawReader().for_run(mp, rv, win)
    x = f(0, 'eb', 'win')(rv.kc.wPNKC, b[:, win['win']], None, rv.kc.wAPLKC.ravel())
    assert np.array_equal(x, AU.claw_inputs_units(rv.kc.wPNKC, b[:, win['win']], u[:, win['win'] - 1],
                                                  rv.kc.wAPLKC.ravel(), rv.kc.wAPLKC_units))
    assert len(AU.RECORDS) == 1 and np.allclose(AU.RECORDS[0]['potentials']['eb']['pre'], u[:, 6:10].mean(axis=1))
    with pytest.raises(RuntimeError):
        AU.UnitsClawReader()(None, None, None, None)
    AU.RECORDS.append(AU.RECORDS[0])
    t = E.potentials_table(AU.RECORDS, 3)
    AU.RECORDS.clear()
    assert t.shape == (2 * 2, 3) and list(t.index.names) == ['condition', 'window', 'odor']
    assert list(t.columns) == [0, 1, 2]


def test_saved_stage_diffs_like_for_like():
    """A saved run as loaded holds the settled levels under '<stage>_pre' and E90's window under '_pre_e90': the fresh
    run's two are compared with those, and APL's table on the columns both have."""
    win = pd.DataFrame([[1.0, 2.0]], columns=['a', 'b'])
    pre, settled = win - 0.5, win * 0 + 0.25
    fresh = dict(claw_win=win, claw_pre=pre, claw_pre_settled=settled,
                 apl=pd.DataFrame({'win': [3.0], 'pre': [1.0], 'pre_settled': [1.5]}))
    saved = dict(claw_win=win, claw_pre=settled, claw_pre_e90=pre, apl=pd.DataFrame({'win': [3.0], 'pre': [1.0]}))
    assert E._stage_diffs(fresh, saved)['claw_pre'] > 0
    d = E._saved_stage_diffs(fresh, saved)
    assert d == dict(apl=0.0, claw_pre=0.0, claw_pre_settled=0.0, claw_win=0.0)
    assert E._saved_stage_diffs(dict(fresh, claw_pre=pre + 1), saved)['claw_pre'] == 1.0


def test_weights_support_checked():
    """A claw or bouton with a given weight and no unit shares is refused; shares without a weight are counted."""
    rng = np.random.default_rng(3)
    t = _planted_tables(rng)
    sums = {k: np.asarray(m.sum(axis=1)).ravel() for k, m in (('wAPLKC', t.apl_kc), ('wKCAPL', t.kc_apl),
                                                              ('wAPLPN', t.apl_pn), ('wPNAPL', t.pn_apl))}
    w = {k: (v > 0) * (rng.random(v.size) + 0.5) for k, v in sums.items()}
    sup = AU.support(t, w)
    assert all(v['weight_without_shares'] == 0 and v['shares_without_weight'] == 0 for v in sup.values())
    assert sup['wAPLKC']['weighted'] == sup['wAPLKC']['shared'] == int((sums['wAPLKC'] > 0).sum())
    AU.check_support(sup)
    i = int(np.flatnonzero(sums['wAPLKC'] == 0)[0])
    w2 = dict(w, wAPLKC=w['wAPLKC'].copy())
    w2['wAPLKC'][i] = 0.3
    sup2 = AU.support(t, w2)
    assert sup2['wAPLKC']['weight_without_shares'] == 1
    with pytest.raises(ValueError, match='wAPLKC'):
        AU.check_support(sup2)
    j = int(np.flatnonzero(sums['wKCAPL'] > 0)[0])
    w3 = dict(w, wKCAPL=w['wKCAPL'].copy())
    w3['wKCAPL'][j] = 0.0
    assert AU.support(t, w3)['wKCAPL']['shares_without_weight'] == 1
    AU.check_support(AU.support(t, w3))
    with pytest.raises(ValueError):
        AU.support(t, dict(w, wAPLKC=w['wAPLKC'][:-1]))


def test_built_vs_given_checked():
    """KC->APL, APL->bouton and bouton->APL must equal pyolfsysm's own to 1e-9; the APL->KC weights are not compared."""
    ok = dict(wAPLKC=0.4, wKCAPL=0.0, wAPLPN=1e-10, wPNAPL=1e-9)
    AU.check_built_vs_given(ok)
    for k in AU.BUILT_EQUAL:
        with pytest.raises(RuntimeError, match=k):
            AU.check_built_vs_given(dict(ok, **{k: 2e-9}))
    with pytest.raises(RuntimeError):
        AU.check_built_vs_given({k: v for k, v in ok.items() if k != 'wAPLPN'})


def _build_record(tables='hemibrain', sha=None, **bvg):
    sup = {k: dict(weighted=3, shared=3, weight_without_shares=0, shares_without_weight=0) for k in AU.WEIGHTS}
    return SimpleNamespace(info=dict(apl_unit_build=dict(
        tables=tables, tables_sha256=E.HEMIBRAIN_TABLES_SHA256 if sha is None else sha, n_units=529, support=sup,
        built_vs_given=dict(dict(wAPLKC=0.3, wKCAPL=0.0, wAPLPN=0.0, wPNAPL=0.0), **bvg))))


def test_check_build():
    assert E.check_build(_build_record(), 'hemibrain')['n_units'] == 529
    assert E.check_build(_build_record('equal2', sha='x'), 'equal2')['tables'] == 'equal2'
    with pytest.raises(RuntimeError, match='sha256'):
        E.check_build(_build_record(sha='0' * 64), 'hemibrain')
    with pytest.raises(RuntimeError, match='asked for'):
        E.check_build(_build_record('perm1', sha='x'), 'perm2')
    with pytest.raises(RuntimeError, match='wKCAPL'):
        E.check_build(_build_record(wKCAPL=1e-6), 'hemibrain')
    bad = _build_record()
    bad.info['apl_unit_build']['support']['wAPLPN']['weight_without_shares'] = 2
    with pytest.raises(ValueError):
        E.check_build(bad, 'hemibrain')
    with pytest.raises(RuntimeError, match='not built with APL units'):
        E.check_build(SimpleNamespace(info={}), 'hemibrain')


def _kc_frame(x):
    x = np.asarray(x, dtype=float)
    return pd.DataFrame(x, index=pd.Index([f'k{i}' for i in range(x.shape[0])], name='kc_id'),
                        columns=pd.Index(['eb', 'pa', 'IaA'][:x.shape[1]], name='odor'))


def test_apl_off_check():
    """A read stops unless its threshold factor is 1 and its APL-off run is the base's saved one, count for count."""
    counts = np.array([[0, 3, 1], [2, 0, 5]])
    start = SimpleNamespace(conditions=dict(off=dict(spike_counts=_kc_frame(counts),
                                                     responses=_kc_frame(counts >= 2))))
    hold = dict(thr_factor=1.0, off=(_kc_frame(counts >= 2), _kc_frame(counts)))
    assert E.apl_off_check(hold, start) == dict(thr_factor=1.0, apl_off_spike_counts_differ=0,
                                                apl_off_responses_differ=0)
    with pytest.raises(RuntimeError, match='APL-off check'):
        E.apl_off_check(dict(hold, thr_factor=1.0 + 1e-12), start)
    c2 = counts.copy()
    c2[0, 2] = 2
    with pytest.raises(RuntimeError, match="'apl_off_spike_counts_differ': 1, 'apl_off_responses_differ': 1"):
        E.apl_off_check(dict(hold, off=(_kc_frame(c2 >= 2), _kc_frame(c2))), start)
    with pytest.raises(RuntimeError):
        E.apl_off_check(dict(hold, off=(_kc_frame(counts[:1] >= 2), _kc_frame(counts[:1]))), start)


def test_identity_state(tmp_path, monkeypatch):
    """A lane reads a wiring only once its identity is written and exact under the committed lock."""
    monkeypatch.setattr(E, 'out_dir', lambda: tmp_path)
    lock = dict(sha256='a' * 64)
    assert E.identity_state('P3', lock) == 'missing' and 'not done on P3' in E.identity_waits('P3', lock)
    E._write_json(E.identity_path('P3'), dict(lock_sha256='b' * 64, exact=True))
    assert E.identity_state('P3', lock) == 'missing'
    E._write_json(E.identity_path('P3'), dict(lock_sha256=lock['sha256'], exact=False))
    assert E.identity_state('P3', lock) == 'failed' and 'not exact' in E.identity_waits('P3', lock)
    E._write_json(E.identity_path('P3'), dict(lock_sha256=lock['sha256'], exact=True))
    assert E.identity_state('P3', lock) == 'exact' and E.identity_waits('P3', lock) is None


def test_lane_plan():
    jobs = [('0', 'hemibrain', 'megamat', w) for w in ('real', 'P3', 'P4', 'M2')] + [('1', 'hemibrain', 'apl16', 'P3')]
    done = {E.read_tag('0', 'hemibrain', 'megamat', 'real')}
    state = dict(real='exact', P3='missing', P4='failed', M2='exact')
    now, missing, failed = E.lane_plan(jobs, done, state)
    assert now == [('0', 'hemibrain', 'megamat', 'M2')] and missing == ['P3'] and failed == ['P4']
    now, missing, failed = E.lane_plan(jobs, done, dict(state, P3='exact'))
    assert now == [('0', 'hemibrain', 'megamat', w) for w in ('P3', 'M2')] + [('1', 'hemibrain', 'apl16', 'P3')]
    assert missing == [] and failed == ['P4']


def test_committed_lock_carries_the_rulings():
    """The lock as ruled at 16:32: the start and targets, the APL-off check, the weights' checks, the identity's path."""
    rec = E.require_lock(check_git=False)
    assert rec['hold']['form'] == 'E139' and 'family_counts' in rec['start']['definition']
    assert 'read_targets' in rec['start']['definition'] and 'E162_rulings.md' in rec['start']['ruling']
    assert 'threshold factor is exactly 1' in rec['apl_off_check']
    assert E.HEMIBRAIN_TABLES_SHA256 in rec['weights_checks']['tables_sha256']
    assert 'equal2' in rec['identity']['definition'] and rec['supersedes']['lock_sha256'].startswith('f41d5adf')
    assert [r['note'] for r in rec['rulings']] == ['notes/E161_rulings.md', 'notes/E162_rulings.md']


@pytest.mark.skipif(QUICK, reason='runs the model')
def test_equal_shares_return_single_apl():
    """The family with every synapse shared equally by two units returns the family with its single APL exactly, on
    three megamat odors on the hemibrain wiring at its held megamat point (spike counts, APL on and off, and every
    stage)."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from kcq import harness as H
    p, poff = F.start_params('real')
    orn = B.panel_input('megamat')
    orn = orn[[c for c in orn.columns if H.odor_abbrev(c) in ('eb', '1-8ol', 'pa')]]
    fam = B.build_family('real', 'megamat', dict(p), orn=orn)
    of = B.run_stages(B.Point('megamat', 'held', 'real'), fam, p, poff)
    del fam
    uni = E.build_units('real', 'megamat', p, 1.0, tables='equal2', orn=orn)
    AU.RECORDS.clear()
    ou = B.run_stages(B.Point('megamat', 'held', 'real'), uni, p, poff, claw_reader=AU.UnitsClawReader())
    assert len(AU.RECORDS) == 2
    AU.RECORDS.clear()
    for c in ('on', 'off'):
        assert B._differ(ou[c]['spike_counts'], of[c]['spike_counts']) == 0
        assert B._differ(ou[c]['responses'], of[c]['responses']) == 0
        d = E._stage_diffs(ou[c], of[c])
        assert d and all(0 <= v <= 1e-9 for v in d.values()), d


@pytest.mark.skipif(QUICK, reason='runs the model')
def test_units_reading_matches_olfsysm():
    """The units' potentials integrated again and the claws read with each claw's own inhibition equal olfsysm's own
    recordings (two odors, the hemibrain's units at coupling 1)."""
    r = E.claw_identity('real', 1.0)
    assert r['n_units'] > 100 and r['steps_compared'] > 0
    assert r['potentials_max_abs_diff'] <= 1e-9 * r['potentials_max_abs']
    assert r['claw_max_abs_diff'] <= 1e-9 * r['claw_max_abs']


# ---------------------------------------------------------------------------
# part S, the score: its pure pieces on planted values

U5 = ('real', 'P3', 'P4', 'M2', 'M3')


def test_parse_arm_inverts_arm_name():
    for n in E.u_arms() + E.p_arms() + ['U1_equal2']:
        assert E.arm_name(*E.parse_arm(n)) == n
    assert E.parse_arm('U0.3') == ('0.3', 'hemibrain') and E.parse_arm('U0_perm2') == ('0', 'perm2')
    assert E.u_arms() == ['U0', 'U0.3', 'U1', 'U3', 'Umax'] and len(E.p_arms()) == 4
    for bad in ('U2', 'family', 'U1_perm9', 'K0', 'U0.30'):
        with pytest.raises(ValueError):
            E.parse_arm(bad)
    assert E.REDRAWN == ('P3', 'P4', 'M2', 'M3') and E.HEMIBRAIN == 'real'


def test_coupling_class_nothing_does_something_between():
    zero = {w: 0.0 for w in U5}
    r = E.coupling_class(dict(zero, real=0.019), dict(zero, P3=-0.4), 0.02, 0.5)
    assert r['cls'] == 'nothing' and r['n_union_moved'] == 0 and r['cells_beyond'] == []
    # one cell beyond the co-response's spread: between, the cell named
    r = E.coupling_class(zero, dict(zero, P3=0.644), 0.02, 0.637)
    assert r['cls'] == 'between'
    assert r['cells_beyond'] == [dict(wiring='P3', quantity='coresponse', change=0.644, bar=0.637)]
    # the stage error beyond the bar on four wirings: does something
    st = dict(zero, real=0.03, P3=0.03, P4=-0.03, M2=0.05)
    r = E.coupling_class(st, zero, 0.02, 0.5)
    assert r['cls'] == 'does something' and r['n_stage_moved'] == 4
    # one direction only: three up, one down
    assert r['n_stage_one_direction'] == 3 and r['cls_same_direction'] == 'between'
    # two by the stage error and two by the co-response: the union counts four, each quantity by itself two
    r = E.coupling_class(dict(zero, real=0.03, P3=0.03), dict(zero, P4=-0.6, M2=-0.6), 0.02, 0.5)
    assert r['cls'] == 'between' and r['cls_union'] == 'does something'
    assert [(c['wiring'], c['quantity']) for c in r['cells_beyond']] == [
        ('real', 'stage'), ('P3', 'stage'), ('P4', 'coresponse'), ('M2', 'coresponse')]
    # a wiring with a failed hold counts as not moved
    r = E.coupling_class(dict(zero, real=0.03, P3=0.03, P4=0.03, M2=0.03), zero, 0.02, 0.5, failed=['M2'])
    assert r['cls'] == 'between' and r['failed'] == ['M2'] and r['stage_moved']['M2'] is False
    assert [c['wiring'] for c in r['cells_beyond']] == ['real', 'P3', 'P4']
    # a missing change: not read
    r = E.coupling_class({w: 0.0 for w in U5[:4]}, zero, 0.02, 0.5)
    assert r['cls'] == 'not read' and r['missing'] == ['M3']


def test_the_orders():
    # the hemibrain wiring below the re-drawn wirings' range by more than the bar; the permuted units inside it
    o = E.the_orders(-0.08, [0.0, 0.01, -0.01, 0.02], 0.02, [0.0, -0.02])
    assert o['outside'] == -1 and o['orders'] and o['orders_vacuous'] and o['nearer'] and o['nearer_side']
    assert o['order_part'] == pytest.approx(-0.085) and o['permuted_show'] is False
    # a permuted draw shows it on the same side: not the order's
    o = E.the_orders(-0.08, [0.0, 0.01, -0.01, 0.02], 0.02, [0.0, -0.06])
    assert o['permuted_show'] and not o['orders'] and not o['orders_vacuous']
    # a draw outside on the other side does not show it
    assert E.the_orders(-0.08, [0.0, 0.01, -0.01, 0.02], 0.02, [0.06])['orders']
    # no permuted read: of record not the order's, beside the order's without the control
    o = E.the_orders(0.08, [0.0, 0.01, -0.01, 0.02], 0.02, None)
    assert o['outside'] == 1 and not o['orders'] and o['orders_vacuous'] and o['nearer'] is False
    # inside the range by the bar
    o = E.the_orders(0.035, [0.0, 0.01, -0.01, 0.02], 0.02, [0.0])
    assert o['outside'] == 0 and not o['orders'] and o['nearer_side'] is None
    # the two readings of "nearer" can differ: above a range of falls, still a fall
    o = E.the_orders(-0.01, [-0.2, -0.15, -0.1, -0.12], 0.02, [-0.15])
    assert o['outside'] == 1 and o['nearer'] is True and o['nearer_side'] is False and o['directions_agree'] is False


def _cp(cls, stage=None, co=None):
    """A planted coupling record for `outcome_letter`: its class and the order's per quantity."""
    blank = dict(orders=False, orders_vacuous=False, nearer=None, nearer_side=None)
    return dict(cls=cls, orders=dict(stage=dict(blank, **(stage or {})), coresponse=dict(blank, **(co or {}))))


def test_outcome_letter_first_that_applies():
    nothing = {c: _cp('nothing') for c in E.COUPLINGS}
    rec = E.outcome_letter(False, nothing)
    assert rec['letter'] == 'c' and rec['nothing_on_every_wiring'] is True and rec['between'] == []
    assert rec['carrying'] == list(E.COUPLINGS) and rec['why'] == ''
    assert E.outcome_letter(True, nothing)['letter'] == 'z'
    b = dict(nothing, **{'3': _cp('does something')})
    assert E.outcome_letter(False, b) == dict(letter='b', why='', carrying=['3'])
    d = dict(b, **{'1': _cp('between', co=dict(orders=True, nearer=False))})
    assert E.outcome_letter(False, d)['letter'] == 'd' and E.outcome_letter(False, d)['carrying'] == ['1/coresponse']
    a = dict(d, **{'0': _cp('nothing', stage=dict(orders=True, nearer=True))})
    rec = E.outcome_letter(False, a)
    assert rec['letter'] == 'a' and rec['carrying'] == ['0/stage'] and rec['further_beside'] == ['1/coresponse']
    # the quantities and keys of the open points
    assert E.outcome_letter(False, a, quantities=('coresponse',))['letter'] == 'd'
    v = dict(b, **{'0.3': _cp('between', stage=dict(orders_vacuous=True, nearer=True))})
    assert E.outcome_letter(False, v)['letter'] == 'b'
    assert E.outcome_letter(False, v, orders_key='orders_vacuous')['letter'] == 'a'
    # a coupling that moves on one to three wirings among couplings that do nothing: (c), values and no class (ruled
    # after the score, point 2)
    rec = E.outcome_letter(False, dict(nothing, **{'0.3': _cp('between')}))
    assert rec['letter'] == 'c' and rec['between'] == ['0.3'] and rec['nothing_on_every_wiring'] is False
    assert '0.3' in rec['why'] and 'planner' not in rec['why']
    # beside one that does something it is still (b)
    rec = E.outcome_letter(False, dict(b, **{'0.3': _cp('between')}))
    assert rec['letter'] == 'b' and rec['carrying'] == ['3']
    rec = E.outcome_letter(False, dict(nothing, **{'max': dict(cls='not read')}))
    assert rec['letter'] is None and 'not read' in rec['why']


def test_coresponse_changes_on_abs_error():
    rows = []
    fam = dict(real=5.0, P1=6.0, P2=6.2, M1=5.3, P3=6.4, P4=5.2, M2=5.0, M3=4.7)
    for w, e in fam.items():
        rows.append(dict(name='family', reading='megamat/kc_soma', wiring=w, error=e, flies_max_error=1.5))
    for w in U5:
        rows.append(dict(name='U1', reading='megamat/kc_soma', wiring=w, error=-fam[w] + 0.5, flies_max_error=1.5))
    co = pd.DataFrame(rows)
    rec = E.coresponse_changes(co, 'U1', 'family')['megamat/kc_soma']
    assert rec['changes'] == pytest.approx({w: -0.5 for w in U5})
    # the signed error beside (edit 7 after the score): the arm's sign flipped, the family's signed spread
    assert rec['signed_changes'] == pytest.approx({w: -2 * fam[w] + 0.5 for w in U5})
    assert rec['signed_spread'] == pytest.approx(rec['spread'])
    assert rec['spread'] == pytest.approx(float(np.std(list(fam.values()), ddof=1)))
    assert rec['n_family_wirings'] == 8 and rec['at_the_flies'] is False
    assert rec['family_mean_abs_same_wirings'] == pytest.approx(np.mean([fam[w] for w in U5]))
    assert E.coresponse_changes(co, 'U1', 'family', value='matched_error') == {}


def test_map_row_and_potential_spread():
    odors, units = ['eb', 'pa', 'IaA'], [0, 1, 2, 3]
    v = np.array([1.0, 2.0, 3.0, 4.0])
    win = pd.DataFrame(np.outer([1.0, 2.0, 0.5], v) + 10.0, index=odors, columns=units)
    pre = pd.DataFrame(np.full((3, 4), 10.0), index=odors, columns=units)
    idx = pd.MultiIndex.from_tuples([(c, k, o) for c in ('on', 'off') for k in ('pre_settled', 'win') for o in odors],
                                    names=['condition', 'window', 'odor'])
    pot = pd.DataFrame(np.vstack([pre, win, pre, win]), index=idx, columns=units)
    row = E.map_row(pot)
    # the evoked part is one pattern scaled by odor: all of it in the first singular vector, means kept
    assert row['evoked_shared'] == pytest.approx(1.0) and row['n_odors'] == 3 and row['n_units'] == 4
    assert 0.9 < row['shared'] <= 1.0
    sp = E.potential_spread(pd.DataFrame(np.outer([1.0, 1.0], v)))
    assert sp['sd_across_odors'] == 0 and sp['sd_across_units'] == pytest.approx(np.std(v))
    assert sp['cv_across_units'] == pytest.approx(np.std(v) / 2.5)


def test_group_summary_order_part():
    ch = pd.DataFrame([dict(name='U1', quantity='megamat/stage', wiring=w, group='hemibrain' if w == 'real' else 'redrawn',
                            change=x) for w, x in zip(U5, (-0.05, 0.01, 0.0, -0.01, 0.02))])
    s = E.group_summary(ch).iloc[0]
    assert s.hemibrain == -0.05 and s.redrawn_mean == pytest.approx(0.005)
    assert s.order_part == pytest.approx(-0.055) and s.redrawn_min == -0.01 and s.redrawn_max == 0.02


def test_open_points_listed():
    ids = [p['id'] for p in E.OPEN_POINTS]
    assert ids == list(range(1, len(ids) + 1))
    for p in E.OPEN_POINTS:
        assert p['point'] and p['record'] and p['ruled'] and len(p['alternatives']) >= 2
    assert E.SCORE_RULINGS['open_points'] == list(E.OPEN_POINTS)
    after = E.SCORE_RULINGS['after_the_score']
    assert set(after['points']) == {'1', '2', '3', '4'} and 'with the score\'s results in view' in after['source']
    assert '622b786b3f21e5c21ec2190f4e03e51bd3d43af1ca0a280259b276ee1fc2c627' in after['supersedes']
    assert '5842fe5' in after['supersedes'] and E.SCORE_BEFORE_RULING in after['supersedes']
    assert E.OPEN_POINTS[6]['record'] == "both tabled; the evoked part beside the flies' in the write-up"


def test_the_score_rulings_record(monkeypatch, tmp_path):
    (tmp_path / 'notes').mkdir()
    for n in E.SCORE_RULINGS_NOTES + E.SCORE_PRECEDENT_NOTES:
        (tmp_path / n).write_text(f'# {n}\n')
    res = tmp_path / 'results'
    res.mkdir()
    monkeypatch.setattr(E.H, 'shared_dir', lambda: tmp_path)
    monkeypatch.setattr(E, 'out_dir', lambda: res)
    monkeypatch.setattr(E, 'SCORE_RULINGS_COPY', tmp_path / 'E162_rulings.json')
    monkeypatch.setattr(E, '_commits', lambda: dict(queue_commit='x'))
    with pytest.raises(PermissionError):
        E.require_score_rulings(check_git=False)
    rec = E.write_score_rulings()
    assert (res / E.SCORE_RULINGS_NAME).read_bytes() == E.SCORE_RULINGS_COPY.read_bytes()
    assert rec['rulings'] == json.loads(json.dumps(E.SCORE_RULINGS))
    assert set(rec['notes_sha256']) == set(E.SCORE_RULINGS_NOTES + E.SCORE_PRECEDENT_NOTES)
    got = E.require_score_rulings(check_git=False)
    assert len(got['sha256']) == 64 and got['lock_sha256'] == E.require_lock(check_git=False)['sha256']
    # never the lock, and a changed copy refuses
    assert E.SCORE_RULINGS_COPY != E.LOCK_COPY and E.SCORE_RULINGS_NAME != 'lock.json'
    (res / E.SCORE_RULINGS_NAME).write_text('{}\n')
    with pytest.raises(PermissionError):
        E.require_score_rulings(check_git=False)


def test_the_committed_score_rulings_record_is_the_codes():
    from kcq import harness as H
    path = H.HERE / 'experiments' / 'E162_rulings.json'
    if not path.exists():
        pytest.skip("the score's rulings' record is not written")
    rec = json.loads(path.read_text())
    assert rec['rulings'] == json.loads(json.dumps(E.SCORE_RULINGS))
    assert rec['lock_sha256'] == E.require_lock(check_git=False)['sha256']


def test_write_variants_from_planted_runs(monkeypatch, tmp_path):
    """variants.csv has one row per archived read, its parameters from the reads' row (the run's own record where the
    row lacks one), the units' build from the run, the builder's kwargs from the lane's provenance; an archived run with
    no row in the reads is refused."""
    res, arch = tmp_path / 'res', tmp_path / 'arch'
    (arch / 'read').mkdir(parents=True)
    res.mkdir()
    monkeypatch.setattr(E, 'out_dir', lambda: res)
    p = {k: float(i + 1) for i, k in enumerate(E.VARIANT_PARAM_KEYS)}
    poff = dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0)
    hold = dict(thr_factor=1.0, apl_factor=0.76, at_bound_thr=False, at_bound_apl=False, target_on=10, target_off=20)
    for c, t in (('1', 'hemibrain'), ('0', 'perm1')):
        tag = E.read_tag(c, t, 'megamat', 'real')
        (arch / 'read' / f'{tag}_run.json').write_text(json.dumps(dict(
            model='C2', wiring='real', panel='megamat', reading='read', arm=E.arm_name(c, t), coupling=c,
            coupling_value=float(c), tables=t, params=p, params_off=poff, hold=hold, start_run='megamat_held_real',
            start_source='E134:step3', apl_unit_build=dict(tables_sha256='abc', n_units=529), tag=tag)))
    t1, t0 = E.read_tag('1', 'hemibrain', 'megamat', 'real'), E.read_tag('0', 'perm1', 'megamat', 'real')
    pd.DataFrame([dict(tag=t1, arm='U1', coupling='1', coupling_value=1.0, tables='hemibrain', panel='megamat',
                       wiring='real', fixed_thr=7.0, rate_on=0.09, host='h', lane='l', time='t'),
                  dict(tag=t0, arm='U0_perm1', coupling='0', coupling_value=0.0, tables='perm1', panel='megamat',
                       wiring='real', host='h', lane='l', time='t')]).to_csv(res / 'reads_h_l.csv', index=False)
    kws = dict(apl_unit_coupling=1.0, kc_kc_tau=0.05, multibouton_claws='first', prat_claws=True)
    (res / 'provenance_read_h_l.json').write_text(json.dumps(dict(points={t1: dict(info=dict(
        kws=kws, fit_folder='E67_apl_effect_fits', fit_tag='rate0.068'))})))
    df = E.write_variants(arch).set_index('tag')
    assert (res / 'variants.csv').exists() and sorted(df.index) == sorted([t1, t0])
    u1, u0 = df.loc[t1], df.loc[t0]
    assert u1.fixed_thr == 7.0 and u0.fixed_thr == p['fixed_thr'] and u0.off_wAPLKC_scale == 0.0
    assert u1.apl_factor == 0.76 and u1.n_units == 529 and u1.tables_sha256 == 'abc' and u0.tables == 'perm1'
    assert u1.multibouton_claws == 'first' and u1.apl_unit_coupling == 1.0 and u1.fit_tag == 'rate0.068'
    assert pd.isna(u0.fit_tag) and u1.start_source == 'E134:step3' and 'coupling 1' in u1.kind
    (arch / 'read' / 'U3_megamat_real_run.json').write_text(json.dumps(dict(tag='U3_megamat_real', arm='U3')))
    with pytest.raises(ValueError):
        E.write_variants(arch)
