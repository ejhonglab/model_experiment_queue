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


def _co_table(arm='B1', fall=3.0):
    from experiments import E136_stage_population_fit as F
    ws = list(F.WIRINGS)
    fam = [1.0, 1.1, -0.9, 1.0, -1.05, 0.95, 1.0, 1.0]
    sd = float(np.std(np.abs(fam), ddof=1))
    rows = []
    for r in G.CO_READINGS:
        rows += [dict(name='family', reading=r, wiring=w, error=e, matched_error=e, flies_max_error=1.2,
                      matched_flies_max_error=1.3) for w, e in zip(ws, fam)]
        rows += [dict(name=arm, reading=r, wiring=w, error=abs(e) - fall * sd, matched_error=e,
                      flies_max_error=1.2, matched_flies_max_error=1.3) for w, e in zip(ws, fam)]
    return pd.DataFrame(rows)


def test_a_failed_wiring_is_not_fallen_and_e163s_classes_are_the_same():
    from experiments import E163_claw_forms as E163
    co = _co_table()
    fw = G.failed_wirings(['B1_apl16_P3', 'B1_megamat_P3'])
    assert fw == {'P3'}
    rec = G.coresponse_classes(co, 'B1', 'family', fw)['megamat/kc_soma']
    assert rec['n_fall'] == 7 and rec['failed_wirings'] == ['P3'] and rec['moves_toward']
    assert not rec['moves_toward_on_T']
    for value, flies in (('error', 'flies_max_error'), ('matched_error', 'matched_flies_max_error')):
        for failed in ((), fw):
            assert G.coresponse_classes(co, 'B1', 'family', failed, value, flies) == \
                E163.coresponse_classes(co, 'B1', 'family', failed, value, flies)
    # at matched rates nothing moved here: a near-tie with the reading of record
    rec_m = G.coresponse_classes(co, 'B1', 'family', (), 'matched_error', 'matched_flies_max_error')
    nt = G.coresponse_near_ties(G.coresponse_classes(co, 'B1', 'family'), rec_m)
    assert nt['megamat/kc_soma'] is True
    # "free on the gate": never with a failed hold
    gate = dict(megamat=dict(worse_than_spread=False), stage_worse=[], panel_worse=[])
    ok, why = G.free_on_the_gate(G.coresponse_classes(co, 'B1', 'family'), gate, [])
    assert ok and not why
    ok, why = G.free_on_the_gate(G.coresponse_classes(co, 'B1', 'family'), gate, ['B1_apl16_P3'])
    assert not ok and why[0].startswith('a failed hold')
    ok, why = G.free_on_the_gate({}, gate, [])
    assert not ok


def _cls(cls='does not improve', free=False, moves=False, held=True, failed=(), apl_off=True, **kw):
    return dict(cls=cls, cls_all_flies_spreads=kw.get('cls_all', cls), free_on_the_gate=free,
                free_on_the_gate_matched=kw.get('free_m', free), free_on_the_gate_all_flies_spreads=free,
                moves_toward=moves, moves_toward_matched=kw.get('moves_m', moves), held=held,
                holds_failed=list(failed), apl_off_is_family=apl_off, free_on_the_gate_failed_on=['x'])


def test_the_letter_comes_from_the_gain_arms_only():
    base = {a: _cls() for a in G.GAIN_ARMS}
    # a control that holds or is free never carries the letter
    cl = dict(base, K0=_cls('holds', free=True, moves=True), KP1=_cls(free=True, moves=True))
    rec = G.gain_letter(cl, False)
    assert rec['letter'] == 'd' and rec['carrying'] == [] and 'K0' not in rec['counted']
    cl['B1'] = _cls(moves=True)
    rec = G.gain_letter(cl, False)
    assert rec['letter'] == 'c' and rec['carrying'] == ['B1'] and rec['c_free_on_the_gate_failed_on'] == {'B1': ['x']}
    cl['T2'] = _cls(free=True, moves=True)
    assert G.gain_letter(cl, False)['letter'] == 'b'
    cl['H1'] = _cls('holds')
    rec = G.gain_letter(cl, False)
    assert rec['letter'] == 'a' and rec['carrying'] == ['H1']
    # an arm with a failed hold, or whose APL off is not the family's, is not counted
    cl2 = dict(base, H1=_cls('holds', failed=['H1_megamat_P3']), B1=_cls('holds', apl_off=False))
    assert G.gain_letter(cl2, False)['letter'] == 'd'
    # (z): an identity not exact, or every gain arm not held
    assert G.gain_letter(cl, True)['letter'] == 'z'
    assert G.gain_letter({a: _cls('not held', held=False) for a in G.GAIN_ARMS}, False)['letter'] == 'z'
    # no letter while an arm waits on part S (or the co-response, or a missing arm), nor with no gain arm counted
    rec = G.gain_letter(cl, False, ['arms wait on part S: [\'B1\']'])
    assert rec['letter'] is None and 'part S' in rec['why']
    rec = G.gain_letter({a: _cls(failed=['x_megamat_P3']) for a in G.GAIN_ARMS}, False)
    assert rec['letter'] is None and 'a planner is asked' in rec['why']
    # the near-tie: the letter read at matched rates differs
    cl3 = dict(base, B1=_cls(moves=True, moves_m=False))
    assert G.gain_letter(cl3, False)['letter'] == 'c' and G.gain_letter(cl3, False, (), 'matched')['letter'] == 'd'
    cl4 = dict(base, B1=_cls('holds', cls_all='does not improve'))
    assert G.gain_letter(cl4, False)['letter'] == 'a'
    assert G.gain_letter(cl4, False, (), 'all_flies_spreads')['letter'] == 'd'


def test_apl_off_is_checked_for_the_arms_without_a_threshold_factor():
    assert [a for a, s in G.ARMS.items() if s.thr_form is None and a != 'F'] == \
        ['K0', 'KP1', 'KP2', 'B1', 'B2', 'T1', 'T2', 'T3']
    assert G.apl_off_check('H1', pd.DataFrame(), ())['apl_off_is_family'] is None
    assert set(G.GAIN_ARMS) | set(G.CONTROL_ARMS) == set(G.ARMS) - {'F'}


def test_reads_wait_for_an_exact_identity(monkeypatch, tmp_path):
    monkeypatch.setattr(G, 'out_dir', lambda: tmp_path)
    lock = {'sha256': 'L'}
    assert 'part I is not done' in G.identity_waits('P1', lock)
    fam = {p: dict(differ={'on_spike_counts': 0, 'off_responses': 0}) for p in G.PANELS}
    (tmp_path / 'identity_P1.json').write_text(json.dumps(dict(lock_sha256='L', exact=True, family=fam)))
    assert G.identity_waits('P1', lock) is None
    (tmp_path / 'identity_P2.json').write_text(json.dumps(dict(lock_sha256='old', exact=True, family=fam)))
    assert 'another lock' in G.identity_waits('P2', lock)
    (tmp_path / 'identity_M1.json').write_text(json.dumps(dict(lock_sha256='L', exact=False, family=fam)))
    assert 'not exact' in G.identity_waits('M1', lock)
    two = {p: fam[p] for p in ('megamat', 'apl16')}
    (tmp_path / 'identity_M2.json').write_text(json.dumps(dict(lock_sha256='L', exact=True, family=two)))
    assert 'no exact check' in G.identity_waits('M2', lock)


def test_require_rulings(monkeypatch):
    if not (G.out_dir() / G.SCORE_RULINGS_NAME).exists() or not G.SCORE_RULINGS_COPY.exists():
        pytest.skip("the rulings' record is not written")
    rec = G.require_rulings(check_git=False)
    assert rec['sha256'] == G._sha256_file(G.SCORE_RULINGS_COPY)
    assert set(rec['notes_sha256']) == set(G.SCORE_RULINGS_NOTES)
    assert rec['lock_sha256'] == G.require_lock(check_git=False)['sha256']
    monkeypatch.setattr(G, 'SCORE_RULINGS', dict(G.SCORE_RULINGS, points={}))
    with pytest.raises(ValueError):
        G.require_rulings(check_git=False)


def test_write_variants_from_planted_runs(monkeypatch, tmp_path):
    """variants.csv has one row per archived read, its parameters from the reads' row (the run's own record where the
    row lacks one), DL's power resolved from dl_choice.json, the builder's kwargs from the lane's provenance; an
    archived run with no row in the reads is refused."""
    res, arch = tmp_path / 'res', tmp_path / 'arch'
    (arch / 'read').mkdir(parents=True)
    res.mkdir()
    monkeypatch.setattr(G, 'out_dir', lambda: res)
    p = {k: float(i + 1) for i, k in enumerate(G.VARIANT_PARAM_KEYS)}
    poff = dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0)
    hold = dict(thr_factor=1.2, apl_factor=0.9, at_bound_thr=False, at_bound_apl=False, target_on=10, target_off=20)
    for arm, keep in (('DL', ['a', 'b']), ('K0', None)):
        tag = G.read_tag(arm, 'megamat', 'P3')
        (arch / 'read' / f'{tag}_run.json').write_text(json.dumps(dict(
            model='C2', wiring='P3', panel='megamat', reading='read', arm=arm, spec=dataclasses.asdict(G.ARMS[arm]),
            params=p, params_off=poff, hold=hold, keep=keep, prepass=dict(thr_factor=0.98, fixed_thr=251.0) if
            arm == 'DL' else None, start_run='megamat_held_P3', tag=tag)))
    pd.DataFrame([dict(tag='DL_megamat_P3', arm='DL', part='H', panel='megamat', wiring='P3', fixed_thr=7.0,
                       rate_on=0.09, host='h', lane='l', time='t'),
                  dict(tag='K0_megamat_P3', arm='K0', part='B', panel='megamat', wiring='P3', host='h', lane='l2',
                       time='t')]).to_csv(res / 'reads_h_l.csv', index=False)
    (res / 'dl_choice.json').write_text(json.dumps(dict(arm='D2')))
    kws = dict(kc_kc_tau=0.05, multibouton_claws='first', prat_claws=True)
    (res / 'provenance_read_h_l.json').write_text(json.dumps(dict(points={'DL_megamat_P3': dict(info=dict(
        kws=kws, fit_folder='E72_wiring_population', fit_tag='w3'))})))
    df = G.write_variants(arch).set_index('tag')
    assert (res / 'variants.csv').exists() and list(df.index) == ['DL_megamat_P3', 'K0_megamat_P3']
    dl, k0 = df.loc['DL_megamat_P3'], df.loc['K0_megamat_P3']
    assert dl.fixed_thr == 7.0 and k0.fixed_thr == p['fixed_thr'] and k0.off_wAPLKC_scale == 0.0
    assert dl.thr_power == G.ARMS['D2'].thr_power and dl.thr_form == 'drive' and bool(dl.drive_leave_out)
    assert dl.n_stimuli_kept == 2 and pd.isna(k0.n_stimuli_kept) and dl.prepass_thr_factor == 0.98
    assert (dl.role, k0.role) == ('gain', 'control') and k0.apl_exp == 0.0 and k0.thr_factor == 1.2
    assert dl.multibouton_claws == 'first' and dl.fit_tag == 'w3' and pd.isna(k0.fit_tag)
    (arch / 'read' / 'B1_megamat_P3_run.json').write_text(json.dumps(dict(tag='B1_megamat_P3', arm='B1')))
    with pytest.raises(ValueError):
        G.write_variants(arch)
