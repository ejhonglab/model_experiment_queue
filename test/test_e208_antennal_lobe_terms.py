"""Tests of experiments/E208_antennal_lobe_terms.py (E208's terms on the connections with LNs, at the PN stage) on planted
stages and counts: every term at its start returns E135's floats, the loop that steps the LN and PN layers together is E135's
and E207's layers to the bit without the PNs' share, each term does what its definition says, and the counted table is the
lock's or refused. No model is run."""
import numpy as np
import pandas as pd
import pytest

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E207_antennal_lobe_sensitivity as E207
from experiments import E208_antennal_lobe_terms as T

FREE = ['A', 'B', 'C', 'D', 'E', 'F']


def _stage(seed=3, **sp):
    rng = np.random.default_rng(seed)
    gl, od = [*FREE, 'Z'], [f'o{i}' for i in range(5)]
    delta = pd.DataFrame(rng.uniform(-3, 90, (7, 5)), index=gl, columns=od)
    delta.loc['Z'] = 0.0
    return AL.PNStage(delta, pd.Series(rng.uniform(2, 12, 7), index=gl), AL.StageParams(**sp))


def _context(seed=5, **kw):
    rng = np.random.default_rng(seed)
    pr = {k: dict(zip(FREE, map(float, rng.uniform(5, 500, 6)))) for k in T.COUNTED}
    return T.LobeContext(**dict(dict(profiles=pr, kappa=1.3, q_max=0.02), **kw))


CTX = _context()


def _run(stage, ctx=CTX, **terms):
    return T.run_lobe(stage, T.LobeTerms(**terms), ctx)


def test_every_term_at_its_start_returns_e135s_floats():
    for sp in ({}, dict(pn_inhadd=1017.3, pn_inhsc=598.85)):
        st = _stage(**sp)
        own = st.run(reading='preset')
        zero = dict(a=0.0, phi=0.0, b=0.0, q0=0.0, q1=0.0, x=0.0)
        pd.testing.assert_frame_equal(T.run_lobe(st), own, check_exact=True)
        pd.testing.assert_frame_equal(_run(st, gains={g: 1.0 for g in FREE}, **zero), own, check_exact=True)
        for k in zero:
            pd.testing.assert_frame_equal(_run(st, **{k: 0.0}), own, check_exact=True)


def test_the_joint_loop_is_the_two_layers_to_the_bit_without_the_pns_share():
    st = _stage(pn_inhadd=300.0)
    orn, n = st.orn(), 7
    rng = np.random.default_rng(1)
    for w, gain, s, q in ((np.ones(n), np.ones(n), np.ones(n), np.zeros(n)),
                          (rng.uniform(0.3, 2, n), rng.uniform(0.3, 3, n), rng.uniform(0, 2, n), rng.uniform(0, 0.02, n))):
        inhA, inhB = AL.ln_layer_mean(st.sp, T.weighted_mean(orn, w), n)
        want = E207.pn_layer_sens(st.sp, st.spont, orn, inhA, inhB, np.arange(n), gain, s, q, 'preset')
        got = T.coupled_layers(st.sp, st.spont, orn, orn, w, np.ones(n), 0.0, 1.3, gain, s, q)
        np.testing.assert_array_equal(got, want)
        assert np.abs(T.coupled_layers(st.sp, st.spont, orn, orn, w, w, 0.5, 1.3, gain, s, q) - want).max() > 1e-3


def test_a_gain_is_e135s_and_the_sensitivities_are_e207s():
    st = _stage(pn_inhadd=300.0)
    g = {'A': 2.0, 'C': 0.5}
    pd.testing.assert_frame_equal(_run(st, gains=g), st.run(reading='preset', terms=AL.Terms(gains=g)), check_exact=True)
    s = T.power_weights(CTX.profiles['ln_orn'], 1.5, st.glomeruli)
    q = 0.02 * (0.3 + 0.6 * T.power_weights(CTX.profiles['ln_pn'], 1.0, st.glomeruli))
    want = E207.run_sens(st, None, E207.SensTerms(gains=g, s=dict(zip(st.glomeruli, s)), q=dict(zip(st.glomeruli, q))),
                         'preset')
    np.testing.assert_allclose(_run(st, gains=g, b=1.5, q0=0.3, q1=0.6), want, rtol=0, atol=1e-10)


def test_the_weights_have_a_mean_of_one_and_leave_other_glomeruli_at_it():
    p = CTX.profiles['orn_ln']
    gl = [*FREE, 'Z']
    np.testing.assert_array_equal(T.power_weights(p, 0.0, gl), np.ones(7))
    w = T.power_weights(p, 2.0, gl)
    assert w[:6].mean() == pytest.approx(1.0) and w[6] == 1.0
    np.testing.assert_allclose(w[:6] / w[0], (np.array([p[g] for g in FREE]) / p['A']) ** 2)
    with pytest.raises(ValueError):
        T.power_weights(dict(p, A=0.0), 1.0, gl)


def test_the_lateral_excitation_is_e135s_matrix():
    st = _stage(pn_inhadd=300.0)
    x, n = 0.4, 6
    M = np.eye(7)
    M[np.ix_(range(6), range(6))] += x / (n - 1) * (1 - np.eye(6))
    M[0, 0] = 2.0
    want = st.run_virtual(M, np.arange(7), reading='preset')
    np.testing.assert_allclose(_run(st, gains={'A': 2.0}, x=x), want, rtol=0, atol=1e-9)
    assert (st.delta.loc['Z'] == 0).all()
    np.testing.assert_allclose(_run(st, x=x).loc['Z'], st.run(reading='preset').loc['Z'], atol=1e-9)    # no input: none


def test_the_terms_act_in_their_directions():
    st = _stage(pn_inhadd=300.0)
    own = st.run(reading='preset')
    assert (_run(st, q0=1.0).to_numpy() <= own.to_numpy() + 1e-9).all() and (_run(st, q0=1.0) < own - 0.1).any().any()
    b = _run(st, b=2.0) - own
    s = pd.Series(T.power_weights(CTX.profiles['ln_orn'], 2.0, FREE), index=FREE)
    strong, weak = s.idxmax(), s.idxmin()
    up = own > 5                                                    # the excited PNs: the division scales the drive
    assert b.loc[strong][up.loc[strong]].max() < 0 < b.loc[weak][up.loc[weak]].min()    # more LN->ORN synapses: divided more
    assert not np.allclose(_run(st, a=1.0), own) and not np.allclose(_run(st, phi=0.5), own)
    assert np.abs(_run(st, phi=1e-9) - own).to_numpy().max() < 1e-4
    for bad in (dict(a=-0.1), dict(phi=1.1), dict(q0=-1e-3), dict(x=1.5), dict(gains={'A': -1.0})):
        with pytest.raises(ValueError):
            _run(st, **bad)
    with pytest.raises(KeyError):
        _run(st, gains={'nowhere': 2.0})


def test_a_stage_at_other_parameters_of_olfsysms():
    st = _stage()
    ps = dict(pn_inhadd=900.0, pn_inhsc=500.0, ln_inhsc=1000.0, ln_inhadd=50.0)
    pd.testing.assert_frame_equal(T.stage_at(st, ps).run(reading='preset'), st.run(ps, reading='preset'), check_exact=True)
    assert T.stage_at(st, {}) is st and st.sp.pn_inhadd != 900.0
    with pytest.raises(KeyError):
        T.stage_at(st, dict(fixed_thr=1.0))


def test_the_constants():
    st = _stage(pn_inhadd=1017.3, pn_inhsc=598.85)
    c = T.constants_of(st)
    own = st.run(reading='preset').loc[FREE]
    assert c['n_with_input'] == 6 and c['pn_evoked_mean_hz'] == pytest.approx(own.to_numpy().mean())
    assert c['kappa'] == pytest.approx(c['orn_mean_hz'] / c['pn_mean_hz'])
    full = _run(st, ctx=T.LobeContext(CTX.profiles, c['kappa'], c['q_max']), q0=1.0).loc[FREE].to_numpy().mean()
    assert 0.3 < full / own.to_numpy().mean() < 0.7                 # about half, floored at 0 and with its own time course


def test_the_counted_table_is_the_locks_or_refused(tmp_path):
    cols = ['orn_ln_per_orn', 'pn_ln_per_pn', 'ln_orn_per_orn', 'ln_pn_per_pn']
    rows = [dict(glomerulus=g, dataset=d, variant='combined', n_orn=np.nan if (g, d) == ('B', 'hemibrain') else 10.0 + i,
                 n_upn=2.0, **{c: 5.0 + i + j for j, c in enumerate(cols)}, held_whole=np.nan)
            for d in ('hemibrain', 'malecns') for i, g in enumerate(FREE)]
    p = tmp_path / 'class_glomeruli.csv'
    pd.DataFrame(rows).to_csv(p, index=False)
    with pytest.raises(ValueError, match='sha256'):
        T.counted_table(p)
    import hashlib
    t = T.counted_table(p, hashlib.sha256(p.read_bytes()).hexdigest())
    assert T.whole_glomeruli(t, FREE) == dict(hemibrain=5, malecns=6)
    c = T.counted_profiles(t, FREE)
    assert c['orn_ln']['B'] == 6.0 * 11.0 and c['pn_ln']['A'] == 6.0 * 2 and c['ln_orn']['A'] == 7.0 and c['ln_pn']['C'] == 10.0
    with pytest.raises(ValueError, match='no count'):
        T.counted_profiles(t, FREE, dataset='hemibrain')
    d = T.dealt_context(T.LobeContext(c), dict(zip(FREE, FREE[1:] + FREE[:1])))
    assert d.profiles['ln_orn']['A'] == c['ln_orn']['B'] and sorted(d.profiles['ln_pn'].values()) == sorted(c['ln_pn'].values())
