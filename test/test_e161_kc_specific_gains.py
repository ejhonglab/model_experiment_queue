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
        # the mixture rule: no kept stimulus is a mixture of a session that has a single odor among the panel's
        hit = {x for x, a in zip(st.session, st.abbrev) if not G.is_mixture(a) and a in mine}
        assert not any(G.is_mixture(ab[k]) and dict(zip(st.key, st.session))[k] in hit for k in kept)
    # the counts the rulings expect (point 4)
    assert {p: len(v) for p, v in lock['left_out'].items()} == dict(megamat=28, validation2=22, mixtures=21, apl16=26)
    # planted: one odor at two concentrations in two sessions, both left out, and the second session's mixtures with
    # them; a session with no single odor among the panel's keeps its mixtures
    pl = pd.DataFrame(dict(key=['a|eb @ -3', 'b|eb @ -5', 'b|ms @ -3', 'b|kmix0 @ 0', 'b|kmix-1 @ 0', 'c|cmix0 @ 0',
                                'c|fur @ -4'],
                           abbrev=['eb', 'eb', 'ms', 'kmix0', 'kmix-1', 'cmix0', 'fur'],
                           session=['a', 'b', 'b', 'b', 'b', 'c', 'c']))
    assert G.kept_stimuli(pl, ['eb']) == ['b|ms @ -3', 'c|cmix0 @ 0', 'c|fur @ -4']
    assert G.kept_stimuli(pl, ['fur']) == ['a|eb @ -3', 'b|eb @ -5', 'b|ms @ -3', 'b|kmix0 @ 0', 'b|kmix-1 @ 0']
    assert G.kept_stimuli(pl.drop(columns='session'), ['eb']) == ['b|ms @ -3', 'b|kmix0 @ 0', 'b|kmix-1 @ 0',
                                                                  'c|cmix0 @ 0', 'c|fur @ -4']


def test_the_hold_of_record_is_e139s():
    from experiments import E69_kc_firing_ceiling as E69
    from experiments import E77_input_screen as E77
    hf = G.HOLD_FORMS[G.HOLD_FORM]
    assert G.HOLD_FORM == 'E139'
    assert tuple(hf['tied_on']) == tuple(E77.TIED_ON) and tuple(hf['thr_bracket']) == tuple(E77.THR_BRACKET)
    assert hf['thr_step'] == E77.THR_STEP and tuple(hf['apl_bracket']) == tuple(E77.APL_BRACKET)
    assert hf['apl_step'] == E77.APL_STEP and E69.BISECT_ITERS == 20
    assert G.APL_OFF == {'wAPLKC_scale': 0.0, 'wAPLPN_scale': 0.0}
    lock = json.loads(G.LOCK_PATH.read_text())
    assert lock['hold']['form'] == 'E139' and lock['rulings']['planner'].startswith('planned by a Fable subagent')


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


def test_score_pieces_on_planted_tables():
    from experiments import E136_stage_population_fit as F
    # a hold that ends at a bound or off its counts fails; one at its counts does not
    reads = pd.DataFrame([
        dict(tag='B1_megamat_P3', arm='B1', rate_on=0.1, frac_on_target=0.1, rate_off=0.2, frac_off_target=0.2,
             at_bound_thr=False, at_bound_apl=False),
        dict(tag='B1_apl16_P4', arm='B1', rate_on=0.1, frac_on_target=0.1, rate_off=0.2, frac_off_target=0.2,
             at_bound_thr='True', at_bound_apl=False),
        dict(tag='B1_mixtures_M2', arm='B1', rate_on=0.11, frac_on_target=0.1, rate_off=0.2, frac_off_target=0.2,
             at_bound_thr=False, at_bound_apl=False)])
    assert G.holds_failed('B1', reads, F.HOLD_TOL) == ['B1_apl16_P4', 'B1_mixtures_M2']
    # the co-response classes: an arm whose error falls by more than the family's spread on six of eight wirings
    ws = list(F.WIRINGS)
    fam = [1.0, 1.1, 0.9, 1.0, 1.05, 0.95, 1.0, 1.0]
    rows = [dict(name='family', reading='megamat/kc_soma', wiring=w, error=e) for w, e in zip(ws, fam)]
    sd = float(np.std(fam, ddof=1))
    arm = [e - (2 * sd if i < 6 else 0.0) for i, e in enumerate(fam)]
    rows += [dict(name='D1', reading='megamat/kc_soma', wiring=w, error=e) for w, e in zip(ws, arm)]
    rec = G.coresponse_classes(pd.DataFrame(rows), 'D1', 'family')['megamat/kc_soma']
    assert rec['n_fall'] == 6 and rec['moves_toward'] and rec['spread'] == pytest.approx(sd)
    # on T only (P3, P4 fall, M2, M3 do not): beside, not the class
    assert not rec['moves_toward_on_T']
    assert G.arm_wirings('B1', pd.DataFrame(dict(tag=[G.read_tag('B1', p, w) for p in G.PANELS
                                                      for w in F.T_WIRINGS]))) == tuple(F.T_WIRINGS)
    assert G.arm_wirings('B1', pd.DataFrame(dict(tag=['B1_megamat_P3']))) == ()


def test_score_rules_of_the_rulings(monkeypatch):
    from experiments import E136_stage_population_fit as F
    # the co-response read on the error's absolute value: an arm whose error crosses zero toward the flies falls
    ws = list(F.WIRINGS)
    fam = [-1.0, 1.1, -0.9, 1.0, -1.05, 0.95, 1.0, -1.0]
    rows = [dict(name='family', reading='megamat/kc_soma', wiring=w, error=e, flies_max_error=1.2)
            for w, e in zip(ws, fam)]
    sd = float(np.std(np.abs(fam), ddof=1))
    arm = [(abs(e) - 3 * sd) * (1 if i % 2 else -1) for i, e in enumerate(fam)]
    rows += [dict(name='K0', reading='megamat/kc_soma', wiring=w, error=e, flies_max_error=1.2)
             for w, e in zip(ws, arm)]
    rec = G.coresponse_classes(pd.DataFrame(rows), 'K0', 'family')['megamat/kc_soma']
    assert rec['spread'] == pytest.approx(sd) and rec['n_fall'] == 8 and rec['moves_toward']
    assert rec['moved_beyond_spread_T'] and rec['at_the_flies']
    # DL: the lower value among held D arms, a tie to D1, none held: none
    assert G.pick_dl({'D1': 0.9, 'D2': 0.8}) == 'D2' and G.pick_dl({'D1': 0.8, 'D2': 0.8}) == 'D1'
    assert G.pick_dl({'D2': 0.95}) == 'D2' and G.pick_dl({}) is None
    # the score reads only rows of the committed lock
    sha = G.require_lock(check_git=False)['sha256']
    monkeypatch.setattr(G, 'require_lock', lambda check_git=True: {'sha256': sha})
    monkeypatch.setattr(G, 'reads_table', lambda: pd.DataFrame(dict(tag=['K0_megamat_P3', 'K0_apl16_P3'],
                                                                    lock_sha256=[sha, '36dfa63e19c1'])))
    assert list(G.lock_reads().tag) == ['K0_megamat_P3']
    # E160's refusal before its lock is "waiting on E160"
    from experiments import E160_coresponders as E160

    def refuse(*a, **k):
        raise PermissionError('E160_lock.json: no lock yet')
    monkeypatch.setattr(E160, 'require_lock', refuse)
    with pytest.raises(RuntimeError, match='waiting on E160'):
        G.require_e160_lock()
    co, status = G.coresponse_table(None, [], {})
    assert status == 'read' and co.empty


def test_k0_off_its_panel_is_not_read_on_fewer_than_its_three_readings():
    from experiments import E136_stage_population_fit as F
    k0 = dict(stages={'kc_soma': dict(complete=True, change=0.01)},
              panels={'validation2/validation2/on': dict(complete=True, change=-0.01)})
    spreads = {'kc_soma': 0.057, 'validation2/validation2/on': 0.038}
    co = {r: dict(changes={'P3': 0.0, 'P4': 0.01}, spread=0.05) for r in G.CO_GATE_READINGS}
    pat = pd.DataFrame([dict(name=n, reading=r, wiring=w, half='all', pattern=v)
                        for n, v in ((F.FAMILY, 0.9), ('K0', 0.91)) for r in G.PATTERN_READINGS
                        for w in ('P3', 'P4')])
    ps = {r: 0.05 for r in G.PATTERN_READINGS}
    assert G.k0_off_its_panel(F, k0, spreads, pat, ps, co)['cls'] is True
    assert G.k0_off_its_panel(F, k0, spreads, pat.iloc[:0], ps, co)['cls'] == 'not read'
    assert G.k0_off_its_panel(F, k0, spreads, pat, ps, {})['cls'] == 'not read'
    far = pat.assign(pattern=np.where(pat.name == 'K0', 1.2, 0.9))
    assert G.k0_off_its_panel(F, k0, spreads, far, ps, co)['cls'] is False


def test_coresponse_table_takes_e160s_record_with_its_own_reading_and_wiring(monkeypatch):
    from experiments import E136_stage_population_fit as F
    monkeypatch.setattr(G, 'coresponse', lambda run, reading, wiring: dict(value=2.0, error=-0.4, flies_max_error=1.1,
                                                                           reading=reading, wiring=wiring))
    monkeypatch.setattr(F, 'load_read', lambda pt, claw_after=False: object())
    co, status = G.coresponse_table(F, ['family'], {'family': ('P3', 'P4')})
    assert status == 'read' and len(co) == len(G.CO_READINGS) * 2
    assert set(co.reading) == set(G.CO_READINGS) and set(co.wiring) == {'P3', 'P4'} and (co.name == 'family').all()
