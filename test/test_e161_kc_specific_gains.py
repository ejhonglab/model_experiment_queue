"""Tests of experiments/E161_kc_specific_gains.py (E161, the KC-specific gains under the stage target), on planted
values and the committed lock: the permuted control keeps the distribution of the weights, B2 never holds the read
panel's odors, an exponent of 0 returns K0 and a power of 0 returns the family, the family's weights are E83's, the
lanes' order. No model is run."""
import dataclasses
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E161_kc_specific_gains as G


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch):
    """No test here runs the model: the simulator builders raise unless a test plants its own."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as M

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (B, 'build_family'), (M, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)


def _planted(n_kc=60, seed=0):
    """Per KC a breadth, a type and a claw number; per claw weights (index levels kc_id, claw)."""
    rng = np.random.default_rng(seed)
    ids = pd.Index(np.arange(1000, 1000 + n_kc), name='kc_id')
    types = pd.Series(rng.choice(['ab', "a'b'", 'g'], n_kc), index=ids)
    claws = pd.Series(rng.integers(3, 6, n_kc), index=ids)
    breadth = pd.Series(rng.poisson(8, n_kc).astype(float), index=ids)
    rows = [(k, c) for k in ids for c in range(int(claws[k]))]
    idx = pd.MultiIndex.from_tuples(rows, names=['kc_id', 'claw'])
    w = pd.Series(rng.uniform(0.5, 2.0, len(rows)), index=idx)
    return breadth, types, claws, w


def test_permuted_control_keeps_the_distribution_of_the_weights():
    breadth, types, claws, w = _planted()
    for draw in (1, 2):
        perm = G.permuted_breadth(breadth, types, claws, [G.KP_SEED, draw, 4])
        assert perm.index.equals(breadth.index)
        # every group of one type and one claw number keeps its values
        for _, g in pd.DataFrame({'t': types, 'n': claws}).groupby(['t', 'n']):
            assert sorted(perm.loc[g.index]) == sorted(breadth.loc[g.index])
        assert not perm.equals(breadth)
        # so the factors behind the weights, and their mean, are the family's in another order
        f0, f1 = G.breadth_factor(breadth, 2.0), G.breadth_factor(perm, 2.0)
        assert np.allclose(np.sort(f0.to_numpy()), np.sort(f1.to_numpy()), rtol=0, atol=1e-12)
    # with every claw weighing the same in a KC of a group, the KCs' summed weights keep their distribution too
    w_eq = pd.Series(1.0, index=w.index)
    s0 = G.weighted(w_eq, breadth, 2.0).groupby(level='kc_id').sum()
    s1 = G.weighted(w_eq, G.permuted_breadth(breadth, types, claws, 7), 2.0).groupby(level='kc_id').sum()
    assert np.allclose(np.sort(s0.to_numpy()), np.sort(s1.to_numpy()), rtol=0, atol=1e-12)
    # the same seed draws the same permutation
    assert G.permuted_breadth(breadth, types, claws, 3).equals(G.permuted_breadth(breadth, types, claws, 3))


def test_b2_never_holds_the_read_panels_odors():
    lock = json.loads(G.LOCK_PATH.read_text())
    st = pd.DataFrame(lock['odors_on_hand'])
    assert len(st) == lock['n_stimuli'] and st.key.is_unique and st.model_odor.is_unique
    for p in G.PANELS:
        mine = set(lock['panel_odors'][p])
        kept = G.kept_stimuli(st, mine)
        ab = dict(zip(st.key, st.abbrev))
        assert kept and not any(ab[k] in mine for k in kept)
        assert sorted(set(st.key) - set(kept)) == sorted(lock['left_out'][p])
        # every stimulus of the panel's own input is left out
        own = st[st.inputs.str.split('+').apply(lambda x: p in x)].key
        assert set(own) <= set(lock['left_out'][p])
    # planted: one odor at two concentrations in two sessions, both left out
    pl = pd.DataFrame(dict(key=['a|eb @ -3', 'b|eb @ -5', 'b|ms @ -3'], abbrev=['eb', 'eb', 'ms']))
    assert G.kept_stimuli(pl, ['eb']) == ['b|ms @ -3']


def test_exponent_0_returns_k0_and_the_family_is_e83s():
    from pyolfsysm.rebuild import breadth_weights
    breadth, types, claws, w = _planted()
    wk = w * 0.3
    other = breadth * 2 + 1
    br = {'family': breadth, 'on_hand': other, 'leave_out': other + 3, 'perm': other[::-1].set_axis(other.index)}
    k0 = G.arm_weights(G.ARMS['K0'], w, wk, br)
    assert np.array_equal(k0[0].to_numpy(), w.to_numpy()) and k0[1] is wk
    for name in ('B1', 'B2', 'KP1', 'T3'):
        z = G.arm_weights(dataclasses.replace(G.ARMS[name], apl_exp=0.0, kcapl_exp=0.0), w, wk, br)
        assert np.array_equal(z[0].to_numpy(), k0[0].to_numpy()) and np.array_equal(z[1].to_numpy(), wk.to_numpy())
    # T1 / T2 at a KC->APL exponent of 0 are the family
    fam = G.arm_weights(G.ARMS['F'], w, wk, br)
    t0 = G.arm_weights(dataclasses.replace(G.ARMS['T1'], kcapl_exp=0.0), w, wk, br)
    assert np.array_equal(t0[0].to_numpy(), fam[0].to_numpy()) and np.array_equal(t0[1].to_numpy(), wk.to_numpy())
    # the family's APL->KC weights are E83's (pyolfsysm.rebuild's breadth_weights at exponent 2), exactly
    assert np.array_equal(fam[0].to_numpy(), breadth_weights(w, breadth, 2.0).to_numpy())
    # T1's KC->APL weights carry the family's breadth factor, APL->KC kept
    t1 = G.arm_weights(G.ARMS['T1'], w, wk, br)
    assert np.array_equal(t1[0].to_numpy(), fam[0].to_numpy())
    f = G.breadth_factor(breadth, 1.0).reindex(wk.index.get_level_values('kc_id')).to_numpy()
    assert np.allclose(t1[1].to_numpy(), wk.to_numpy() * f, rtol=1e-15, atol=0)
    # T3 is B1 with T1
    t3, b1 = G.arm_weights(G.ARMS['T3'], w, wk, br), G.arm_weights(G.ARMS['B1'], w, wk, br)
    assert np.array_equal(t3[0].to_numpy(), b1[0].to_numpy()) and np.array_equal(t3[1].to_numpy(), t1[1].to_numpy())


def test_power_0_returns_the_family():
    breadth, types, claws, w = _planted()
    x = claws.astype(float) * 1.7
    one = G.power_factor(x, 0.0)
    assert (one == 1.0).all() and one.index.equals(x.index)
    assert (G.breadth_factor(breadth, 0.0) == 1.0).all()
    h = G.power_factor(x, 0.5)
    assert np.allclose(h, np.sqrt(x / x.mean()))
    with pytest.raises(ValueError):
        G.power_factor(x.where(x.index != x.index[0], 0.0), 0.5)


def test_arms_and_lanes():
    assert set(G.PART_ARMS['B']) | set(G.PART_ARMS['T']) | set(G.PART_ARMS['H']) | {'F'} == set(G.ARMS)
    assert [G.ARMS[a].thr_power for a in ('H1', 'H2', 'D1', 'D2')] == [0.25, 0.5, 0.5, 1.0]
    assert G.ARMS['DL'].thr_power == 'dl' and G.ARMS['DL'].drive_leave_out
    jobs = G.planned_reads(['K0', 'B1'], ('P3', 'P4'))
    assert jobs[:4] == [('K0', p, 'P3') for p in G.PANELS] and len(jobs) == 16
    assert G.read_tag('B1', 'megamat', 'P3') == 'B1_megamat_P3'
    with pytest.raises(ValueError):
        G.planned_reads(['X9'], ('P3',))
    lock = json.loads(G.LOCK_PATH.read_text())
    assert lock['hold']['form'] == G.HOLD_FORM and lock['sha256'] == G._lock_sha(lock)
    assert lock['arms'] == {k: dataclasses.asdict(v) for k, v in G.ARMS.items()}
