"""Tests of experiments/E162_local_apl.py and kcq/apl_units.py (E162, a local APL in the best family): the couplings and
the largest one the time step allows, the unit tables (permuted, equal shares) and their invariants, the planned reads,
the units' potentials and claws on a planted network against a direct loop, and (not with QUICK=1) the family with every
synapse shared equally by two units returning the single-APL family, and the units' reading against olfsysm's own."""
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
