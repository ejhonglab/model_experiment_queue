"""Tests of experiments/E205_pn_stage_fall.py (a fall made at the PN stage over the pulse, steps 0 and 1) on planted
values: the port with no term and at sizes 0 (E135's PN layer bit for bit), the terms' forms on a planted PN stage
(each zero at the onset, following its drive through one time constant, each acting as named), the window tables'
reading and E196's reader on planted flies, the model read as the dendrites were on a planted run, the size solves on
planted targets, the four-part "passes" test, the stop rules and letters ((z), (d), step 2's gate on planted E204
letters), the identity comparison, and the lock's definitions, open points and refusals. No model is built and no
shared data is read."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E205_pn_stage_fall as M
from kcq import stage_readings as R

ODORS = ['2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol', 'ms', 'B-cit', 'Lin', 'aa',
         'benz', 'va']


def _stage(n_gl=6, dt=0.002, seed=0, pre_start=-1.0):
    """A planted stage at megamat's 3 s pulse (a coarse step for speed): `n_gl` glomeruli, two odors, one glomerulus
    with no input."""
    rng = np.random.default_rng(seed)
    gl = [f'G{i}' for i in range(n_gl)]
    sp = AL.StageParams(pre_start=pre_start, start=-0.5, end=3.25, stim_end=3.0, dt=dt)
    d = rng.uniform(10, 150, (n_gl, 2))
    d[0] = 0.0
    delta = pd.DataFrame(d, index=gl, columns=['eb', 'ms'])
    return AL.PNStage(delta, pd.Series(rng.uniform(3, 12, n_gl), index=gl), sp)


def _layers(st, kws=None):
    sp = st.sp.with_global(kws)
    inhA, inhB = st.ln(sp)
    return sp, st.orn(), inhA, inhB


def _kon(sp):
    return int((sp.stim_start - sp.pre_start) / sp.dt)


# ---------------------------------------------------------------------------
# the port with and without a term

def test_no_term_is_e135s_pn_layer_bit_for_bit():
    st = _stage()
    for kws in (None, dict(pn_inhadd=1017.3, pn_inhsc=598.85)):
        sp, orn, A, B = _layers(st, kws)
        mine = M.pn_layer_term(sp, st.spont, orn, A, B)
        theirs = AL.pn_layer(sp, st.spont, orn, A, B, full=True)
        assert mine.shape == theirs.shape and np.array_equal(mine, theirs)


def test_every_term_at_size_zero_is_no_term_bit_for_bit():
    st = _stage()
    sp, orn, A, B = _layers(st)
    base = M.pn_layer_term(sp, st.spont, orn, A, B)
    for kind in M.TERMS:
        for tau in M.TAUS_S:
            x = M.pn_layer_term(sp, st.spont, orn, A, B, M.Term(kind, tau, 0.0, 0.0))
            assert np.array_equal(x, base), (kind, tau)


def test_low_pass_is_zero_to_the_onset_and_follows_its_drive_through_one_time_constant():
    dt, tau, k_on = 0.001, 1.0, 200
    D = np.zeros((1, 6000))
    D[:, k_on:] = 1.0
    x = M.low_pass(D, dt, tau, k_on)
    assert (x[:, :k_on + 1] == 0).all()
    n = int(round(tau / dt))
    assert x[0, k_on + n] == pytest.approx(1 - np.exp(-1), abs=1e-3)
    assert x[0, k_on + 3 * n] == pytest.approx(1 - np.exp(-3), abs=1e-3)
    assert (np.diff(x[0]) >= 0).all()
    # it keeps following its drive after the drive ends
    D[:, 3000:] = 0.0
    y = M.low_pass(D, dt, tau, k_on)
    assert y[0, 3000 + n] == pytest.approx(y[0, 3000] * np.exp(-1), rel=2e-3)


def test_terms_are_zero_at_the_onset_and_leave_the_pre_odor_alone():
    st = _stage()
    sp, orn, A, B = _layers(st)
    k_on = _kon(sp)
    base = M.pn_layer_term(sp, st.spont, orn, A, B)
    for kind, sub, gain in (('build', 0.5, 0.0), ('rise', 20.0, 0.0), ('adapt', 0.0, 0.05),
                            ('adapt_build', 0.5, 0.05), ('adapt_rise', 20.0, 0.05)):
        x = M.pn_layer_term(sp, st.spont, orn, A, B, M.Term(kind, 1.0, sub, gain))
        assert np.array_equal(x[..., :k_on + 2], base[..., :k_on + 2]), kind
        assert not np.array_equal(x, base), kind


def _late(x, sp, t0=2.0, t1=3.0):
    t = AL.step_times(sp)
    m = (t >= t0) & (t <= t1)
    return x[..., m].mean(axis=-1)


def test_the_rising_threshold_is_equal_for_every_odor_and_builds_with_its_time_constant():
    st = _stage()
    sp, orn, A, B = _layers(st)
    base = M.pn_layer_term(sp, st.spont, orn, A, B)
    th = 15.0
    x = M.pn_layer_term(sp, st.spont, orn, A, B, M.Term('rise', 1.0, th, 0.0))
    t = AL.step_times(sp)
    # a strongly driven PN (unsaturated by the floor) loses about the threshold's own course, the same for both odors
    for k in (1.0, 2.5):
        j = int(np.argmin(np.abs(t - k)))
        drop = base[:, 1:, j] - x[:, 1:, j]
        expect = th * (1 - np.exp(-k / 1.0))
        strong = base[:, 1:, j] > 2 * th
        assert strong.any()
        assert np.allclose(drop[strong], expect, rtol=0.02)
    # a slower threshold has built less by the same time
    y = M.pn_layer_term(sp, st.spont, orn, A, B, M.Term('rise', 3.0, th, 0.0))
    j = int(np.argmin(np.abs(t - 1.0)))
    assert ((base[:, 1:, j] - y[:, 1:, j]) < (base[:, 1:, j] - x[:, 1:, j]) + 1e-12).all()


def test_the_inhibition_that_builds_follows_each_odors_summed_input():
    st = _stage()
    sp, orn, A, B = _layers(st)
    base = M.pn_layer_term(sp, st.spont, orn, A, B)
    b = 0.2
    x = M.pn_layer_term(sp, st.spont, orn, A, B, M.Term('build', 1.0, b, 0.0))
    mean_delta = st.delta.to_numpy().mean(axis=0)              # per odor, the plateau of its summed input
    t = AL.step_times(sp)
    j = int(np.argmin(np.abs(t - 2.5)))
    for o in range(2):
        strong = base[o, :, j] > 2 * b * mean_delta[o]
        drop = (base[o, :, j] - x[o, :, j])[strong]
        assert strong.any()
        assert np.allclose(drop, b * mean_delta[o] * (1 - np.exp(-2.5)), rtol=0.03)


def test_the_adaptation_falls_with_the_pns_own_rate_and_spares_a_pn_without_drive():
    st = _stage()
    sp, orn, A, B = _layers(st)
    base = M.pn_layer_term(sp, st.spont, orn, A, B)
    x = M.pn_layer_term(sp, st.spont, orn, A, B, M.Term('adapt', 1.0, 0.0, 0.05))
    late_b, late_x = _late(base, sp), _late(x, sp)
    # glomerulus 0 has no ORN input: its drive is 0 and a gain on it changes nothing
    assert np.array_equal(x[:, 0], base[:, 0])
    rel = 1 - late_x[:, 1:] / late_b[:, 1:]
    assert (rel > 0).all()
    # the PNs that respond most lose the most of their drive (the gain falls with the PN's own rate)
    evoked = late_b[:, 1:] - base[:, 1:, 0]
    for o in range(2):
        assert np.corrcoef(evoked[o], rel[o])[0, 1] > 0


def test_term_traces_without_a_term_are_e180s_port_traces():
    from experiments import E180_step0 as S0
    st = _stage()
    cell = dict(name='a1000', form='', kind='', value=None, term=1000.0, gain=1.0,
                pn_kws=dict(pn_inhadd=1000.0, pn_inhsc=500.0))
    a, ta = M.term_traces(st, cell, M.NO_TERM)
    b, tb = S0.port_traces(st, cell)
    assert np.array_equal(a, b) and np.array_equal(ta, tb)


# ---------------------------------------------------------------------------
# the window tables and E196's reader

def _planted_tables(tmp_path, n_flies=4, seed=1):
    rng = np.random.default_rng(seed)
    rows = []
    for f in range(n_flies):
        for u in ['D', 'DA2', 'VA4']:
            for o in ODORS:
                read = rng.random() < 0.6
                e = rng.normal(3.0, 2.0)
                rows.append(dict(fly=f'2023-01-0{f + 1}/1', unit=u, odor=o, early=e if read else np.nan,
                                 late=0.7 * e if read else np.nan, lab=rng.normal(3, 2),
                                 t_early=rng.uniform(0.5, 1.2) if read else np.nan,
                                 t_late=rng.uniform(2.1, 2.9) if read else np.nan,
                                 repeats_read=int(rng.integers(2, 4)) if read else 0, pair_read=read,
                                 stage='pn_dendrite'))
    rows.append(dict(fly='orn/1', unit='D', odor='2h', early=1, late=1, lab=1, t_early=1, t_late=2,
                     repeats_read=3, pair_read=True, stage='orn'))
    p = tmp_path / 'window_tables.csv'
    pd.DataFrame(rows).to_csv(p, index=False)
    return p, pd.DataFrame(rows)


def test_flies_windows_and_e196s_kept_on_trial_means(tmp_path):
    from experiments import E196_input_pulse_windows as E196
    p, df = _planted_tables(tmp_path)
    fw = M.flies_windows(p)
    assert sorted(fw) == sorted(df[df.stage == 'pn_dendrite'].fly.unique())
    d = df[df.stage == 'pn_dendrite']
    re, rl = [], []
    for f in sorted(fw):
        g = d[(d.fly == f) & d.pair_read]
        re.append(float((g.early > 2).mean()))
        rl.append(float((g.late > 2).mean()))
        x = fw[f]
        assert x['units'] == ['D', 'DA2', 'VA4'] and x['odors'] == ODORS
        assert int((x['n_read'] > 0).sum()) == len(g)
        assert np.isnan(x['early'][x['n_read'] == 0]).all() and np.isfinite(x['lab']).all()
    rd = M.dendrite_reader(M.as_trial_means(fw), index=False)
    assert rd['kept'] == pytest.approx(np.mean(rl) / np.mean(re), abs=1e-15)
    assert rd['halves'] == E196.stage_halves(sorted(fw))
    # the 28 shared glomeruli's rule keeps only the units named
    fw2 = M.flies_windows(p, glomeruli=['D', 'DA2'])
    assert all(x['units'] == ['D', 'DA2'] for x in fw2.values())


def test_the_reader_reads_a_planted_subtraction_as_an_index_over_one():
    rng = np.random.default_rng(3)
    wins = {}
    for f in range(6):
        truth = rng.gamma(2.0, 3.0, size=(20, 17))
        E = truth[None] + 0.3 * rng.standard_normal((3, 20, 17))
        L = np.clip(truth, 0, None)[None] - 1.5 + 0.3 * rng.standard_normal((3, 20, 17))
        wins[f'f{f}'] = dict(early=E, late=L)
    rd = M.dendrite_reader(wins)
    assert rd['kept'] < 1 and rd['index'] > 1
    assert set(rd['index_halves']) == {'fit', 'held'}


# ---------------------------------------------------------------------------
# the model read as the dendrites were

def _view(n_steps=3501, dt=0.002):
    t = np.round(-2.0 + np.arange(n_steps) * dt, 9)
    units, odors = ['D', 'DA2'], ODORS
    ev = np.zeros((2, len(odors), n_steps))
    on = t >= 0
    ev[:, :, on] = (np.arange(len(odors))[None, :, None] + 1.0) * np.exp(-t[on] / 2.0)[None, None, :]
    return dict(units=units, odors=list(odors), t=t, pre=np.zeros((2, len(odors))), lab=ev[:, :, on].mean(axis=2),
                evoked=ev)


def test_sample_at_takes_the_nearest_step():
    v = _view()
    T = np.full((2, 17), np.nan)
    T[0, 3] = 1.0005
    T[1, 0] = 2.4
    x = M.sample_at(v, ['D', 'DA2'], T)
    k = lambda s: int(np.rint((s + 2.0) / 0.002))
    assert x[0, 3] == v['evoked'][0, 3, k(1.0005)] and x[1, 0] == v['evoked'][1, 0, k(2.4)]
    assert np.isnan(x[0, 0]) and np.isfinite(x).sum() == 2
    with pytest.raises(ValueError):
        M.sample_at(v, ['D'], np.full((1, 17), 9.0))


def test_model_as_dendrites_reads_each_pair_at_its_own_times_with_its_read_repeats():
    v = _view()
    n = np.zeros((3, 17), dtype=int)
    n[0, :5], n[1, 5:9] = 3, 2
    tE = np.where(n > 0, 0.8, np.nan)
    tL = np.where(n > 0, 2.6, np.nan)
    fw = {'f1': dict(units=['D', 'DA2', 'VA4'], odors=ODORS, early=np.zeros((3, 17)), late=np.zeros((3, 17)),
                     t_early=tE, t_late=tL, n_read=n, lab=np.ones((3, 17)))}
    curve = R.StageCurve('affine', params=dict(scale=2.0, offset=0.0))
    out = M.model_as_dendrites(v, fw, curve, None, None)['f1']
    assert out['units'] == ['D', 'DA2']                      # VA4: not a glomerulus the model reads
    e = out['early'][0]
    j = int(np.rint((0.8 + 2.0) / 0.002))
    assert e[0, 2] == 2.0 * v['evoked'][0, 2, j] and np.isnan(e[0, 6]) and np.isfinite(e[1, 6])
    sd = dict(early=1.0, late=1.0)
    draws = M.noise_draws(['f1'], {'f1': dict(early=np.zeros((2, 17)))})
    noisy = M.model_as_dendrites(v, {'f1': dict(fw['f1'], units=['D', 'DA2'], n_read=n[:2], t_early=tE[:2],
                                                t_late=tL[:2])}, curve, sd, draws)['f1']
    E = noisy['early']
    assert E.shape == (3, 2, 17)
    assert np.isfinite(E[:, 0, :5]).all() and np.isfinite(E[:2, 1, 5:9]).all() and np.isnan(E[2, 1, 5:9]).all()
    assert np.isnan(E[:, :, 10:]).all()
    # the draws are the same on every call (common draws for every cell, term and size)
    again = M.noise_draws(['f1'], {'f1': dict(early=np.zeros((2, 17)))})
    assert np.array_equal(draws['f1'], again['f1'])


def test_dendrite_read_on_a_planted_run_falls_with_a_planted_term_and_its_size_solves():
    st = type('St', (), dict(glomeruli=['D', 'DA2', 'X'], odors=ODORS))()
    t = np.round(-2.0 + np.arange(3501) * 0.002, 9)
    rng = np.random.default_rng(5)
    amp = rng.gamma(2.0, 20.0, size=(3, 17))

    def traces(stage, al, term):
        x = np.zeros((17, 3, len(t)))
        on = t >= 0
        fall = 1.0 / (1.0 + term.sub * np.clip(t[on], 0, None))
        x[:, :, on] = amp.T[:, :, None] * fall[None, None, :]
        return x + 5.0, t

    n = np.where(rng.random((3, 17)) < 0.7, 3, 0)
    fw = {f'f{i}': dict(units=['D', 'DA2', 'VA4'], odors=ODORS, early=np.zeros((3, 17)), late=np.zeros((3, 17)),
                        t_early=np.where(n > 0, 0.9, np.nan), t_late=np.where(n > 0, 2.5, np.nan), n_read=n,
                        lab=rng.gamma(2.0, 3.0, size=(3, 17))) for i in range(4)}
    dr = M.DendriteRead(st, dict(name='x'), fw, ['D', 'DA2'], dict(early=0.5, late=0.5), traces=traces)
    r0, r1 = dr(M.Term('rise', 1.0, 0.0)), dr(M.Term('rise', 1.0, 0.5))
    assert r1['kept'] < r0['kept']
    s = M.solve_single(lambda tm: dr(tm), M.Term('rise', 1.0), target=r0['kept'] - 0.1)
    assert s['status'] == 'solved' and s['kept'] <= r0['kept'] - 0.1 and s['size'] > 0


# ---------------------------------------------------------------------------
# the size solves on planted targets

def test_solve_single_reaches_a_planted_target():
    calls = []

    def read(tm):
        calls.append(tm)
        return dict(kept=1.0 / (1.0 + tm.sub))

    r = M.solve_single(read, M.Term('build', 1.0), target=M.FIT_HALF_KEPT)
    assert r['status'] == 'solved' and r['size'] == pytest.approx(1 / M.FIT_HALF_KEPT - 1, rel=1e-9)
    assert r['kept'] <= M.FIT_HALF_KEPT
    g = M.solve_single(lambda tm: dict(kept=1.0 / (1.0 + 10 * tm.gain)), M.Term('adapt', 3.0), target=0.5)
    assert g['size'] == pytest.approx(0.1, rel=1e-9)
    # the antennal lobe alone at or under the target: size 0; never reached: NaN
    z = M.solve_single(lambda tm: dict(kept=0.7), M.Term('rise', 1.0))
    assert z['size'] == 0.0
    nr = M.solve_single(lambda tm: dict(kept=0.9 + 0.1 / (1 + tm.sub)), M.Term('rise', 1.0))
    assert nr['status'] == 'not reached' and np.isnan(nr['size'])


def test_solve_single_on_a_step_function_returns_the_first_size_at_or_under_the_target():
    r = M.solve_single(lambda tm: dict(kept=1.0 - np.floor(tm.sub * 10) / 100), M.Term('build', 1.0), target=0.95)
    assert r['kept'] <= 0.95 and r['size'] == pytest.approx(0.5, abs=1e-6)


def test_solve_pair_reaches_planted_kept_and_index():
    K = 1 / M.FIT_HALF_KEPT - 1

    def read(tm):
        a, b = tm.gain, tm.sub
        s = a + b
        return dict(kept=1.0 / (1.0 + s), index=1.0 + 2.0 * (b / s if s > 0 else 1.0))

    r = M.solve_pair(read, M.Term('adapt_build', 1.0))
    assert r['status'] == 'solved'
    frac = (M.FIT_HALF_INDEX - 1.0) / 2.0
    assert r['sub'] == pytest.approx(frac * K, rel=1e-4) and r['gain'] == pytest.approx((1 - frac) * K, rel=1e-4)
    assert r['kept'] <= M.FIT_HALF_KEPT and r['index'] == pytest.approx(M.FIT_HALF_INDEX, abs=1e-4)
    assert r['ends']['sub_alone']['index'] == pytest.approx(3.0) and r['ends']['gain_alone']['index'] == 1.0
    # an index outside the two ends: the pair is not sized
    out = M.solve_pair(read, M.Term('adapt_rise', 1.0), index_target=3.5)
    assert out['status'] == 'not reached' and np.isnan(out['sub'])
    s = M.solve_sizes(read, M.Term('adapt_build', 1.0))
    assert s['sub'] == r['sub'] and s['gain'] == r['gain']
    one = M.solve_sizes(read, M.Term('adapt', 1.0))
    assert one['sub'] == 0.0 and one['gain'] == pytest.approx(K, rel=1e-9)


def test_odor_halves_split_the_panel():
    h = M.odor_halves(ODORS)
    assert len(h['A']) == 8 and len(h['B']) == 9 and sorted(h['A'] + h['B']) == sorted(ODORS)
    assert h == M.odor_halves(ODORS)
    wins = {'f': dict(early=np.ones((3, 2, 17)), late=np.ones((3, 2, 17)))}
    m = M.mask_odors(wins, ODORS, h['A'])
    keep = np.array([o in h['A'] for o in ODORS])
    assert np.isfinite(m['f']['early'][:, :, keep]).all() and np.isnan(m['f']['early'][:, :, ~keep]).all()


# ---------------------------------------------------------------------------
# the four-part test, the letters and step 2's gate

def test_the_four_parts_of_passes():
    lo_k, hi_k = M.KEPT_INTERVAL
    lo_i, hi_i = M.INDEX_INTERVAL
    assert M.part_held(0.78, 1.5)['ok'] and not M.part_held(0.70, 1.5)['ok'] and not M.part_held(0.78, 1.2)['ok']
    assert M.part_held(lo_k, hi_i)['ok'] and not M.part_held(np.nan, 1.5)['ok']
    assert M.part_odors(dict(A_to_B=dict(kept=0.8, index=1.6), B_to_A=dict(kept=0.75, index=1.4)))['ok']
    assert not M.part_odors(dict(A_to_B=dict(kept=0.8, index=1.6), B_to_A=dict(kept=0.9, index=1.4)))['ok']
    own = {w: dict(ratio=0.93, index=0.9, status='read') for w in 'abcdefgh'}
    half = 0.93 - 0.5 * (0.93 - M.BOUTON_TARGET)
    term = {w: dict(ratio=half - 0.001, index=1.1, status='read') for w in 'abcdefgh'}
    assert M.part_boutons(own, term)['ok'] and M.part_boutons(own, term)['n'] == 8
    for w in 'abc':
        term[w] = dict(ratio=half + 0.001, index=1.1, status='read')
    assert not M.part_boutons(own, term)['ok'] and M.part_boutons(own, term)['n'] == 5
    term['a'] = dict(ratio=0.5, index=1.2, status='read')         # beyond the flies' 0.68 counts
    assert M.part_boutons(own, term)['ok']
    term['b'] = dict(ratio=0.5, index=0.99, status='read')        # the index must be over 1
    term['d'] = dict(ratio=0.5, index=1.2, status='not read: the windows keep different regions')
    assert M.part_boutons(own, term)['n'] == 5
    assert M.part_dendrites(0.90, 0.85)['ok'] and not M.part_dendrites(0.95, 0.85)['ok']
    assert M.part_dendrites(0.85 + M.PN_DENDRITE_SPREAD - 1e-12, 0.85)['ok']
    ok = M.passes(dict(ok=True), dict(ok=True), dict(ok=True), dict(ok=True))
    assert ok['passes'] and ok['failed'] == []
    no = M.passes(dict(ok=True), dict(ok=False), dict(ok=True), dict(ok=False))
    assert not no['passes'] and no['failed'] == ['odors', 'dendrites']


def test_the_letters_z_d_and_none():
    cells = [M.cell_key(*c) for c in M.cells_of_record()]
    assert len(cells) == 20 and cells[0] == 'fitted_build_tau1' and 'a3141_adapt_rise_tau3' in cells
    assert M.step1_letter(False, {c: True for c in cells})['letter'] == 'z'
    assert M.step1_letter(True, {c: False for c in cells})['letter'] == 'd'
    r = M.step1_letter(True, dict({c: False for c in cells}, fitted_rise_tau3=True))
    assert r['letter'] is None and r['passing_fitted'] == ['fitted_rise_tau3']
    r = M.step1_letter(True, dict({c: False for c in cells}, a3141_build_tau1=True))
    assert r['letter'] is None and r['passing_fitted'] == [] and '3141 only' in r['text']


def test_step2s_gate_on_planted_e204_letters():
    passing = ['fitted_build_tau1', 'fitted_adapt_tau3', 'fitted_rise_tau1', 'a3141_build_tau1']
    errs = {'fitted_build_tau1': 0.90, 'fitted_adapt_tau3': 0.85, 'fitted_rise_tau1': 0.88, 'a3141_build_tau1': 0.1}
    for L in ('z', 'c'):
        g = M.step2_gate(passing, L, errs)
        assert not g['run'] and g['letter'] == 'e'
    for L in ('a', 'b'):
        g = M.step2_gate(passing, L, errs)
        assert g['run'] and g['cells'] == ['fitted_adapt_tau3', 'fitted_rise_tau1'] and g['letter'] is None
    assert M.step2_gate(passing, None, errs)['why'] == "waiting on E204's letter"
    assert M.step2_gate(passing, 'a', errs, stopped=True)['letter'] == 'e'
    g = M.step2_gate(['a3141_build_tau1'], 'a', errs)
    assert not g['run'] and g['letter'] is None
    assert M.step2_gate(['fitted_build_tau1'], 'b', errs)['cells'] == ['fitted_build_tau1']


def test_e204s_letter_is_read_from_its_results(tmp_path):
    assert M.e204_letter(tmp_path / 'none') is None
    (tmp_path / 'step1.json').write_text(json.dumps(dict(outcome=dict(letter='b'))))
    assert M.e204_letter(tmp_path) == 'b'


# ---------------------------------------------------------------------------
# the identity comparison

def test_compare_rows_is_bit_for_bit_and_names_missing_rows():
    a = pd.DataFrame(dict(cell=['x', 'x'], wiring=['real', 'P1'], v=[0.1, 0.2], form=['', ''],
                          ok=[True, False]))
    b = pd.DataFrame(dict(cell=['x', 'x'], wiring=['real', 'P1'], v=[0.1, 0.2], form=[np.nan, np.nan],
                          ok=[True, False]))
    s = M.summarize_identity(M.compare_rows(a, b, ['cell', 'wiring'], 'k'))
    assert s['k']['holds'] and s['k']['n_unequal'] == 0
    b2 = b.copy()
    b2.loc[1, 'v'] = np.nextafter(0.2, 1.0)
    s2 = M.summarize_identity(M.compare_rows(a, b2, ['cell', 'wiring'], 'k'))
    assert not s2['k']['holds'] and s2['k']['n_unequal'] == 1
    b3 = pd.concat([b, pd.DataFrame(dict(cell=['x'], wiring=['M1'], v=[0.3], form=[''], ok=[True]))])
    s3 = M.summarize_identity(M.compare_rows(a, b3, ['cell', 'wiring'], 'k'))
    assert s3['k']['n_missing'] == 1 and not s3['k']['holds']


# ---------------------------------------------------------------------------
# the lock

def test_definitions_are_the_entrys():
    d = M.definitions()
    assert d['taus_s'] == [1.0, 3.0] and list(d['terms']) == list(M.TERMS) and d['n_cells'] == 20
    assert d['antennal_lobes'] == dict(of_record=['fitted', 'a3141'], beside=['family'],
                                       words=d['antennal_lobes']['words'])
    assert round(M.FIT_HALF_KEPT, 3) == 0.791 and round(M.FIT_HALF_INDEX, 3) == 1.621
    assert round(M.FLIES_KEPT, 3) == 0.774 and round(M.FLIES_INDEX, 3) == 1.526
    assert [round(x, 3) for x in M.KEPT_INTERVAL] == [0.725, 0.827]
    assert [round(x, 3) for x in M.INDEX_INTERVAL] == [1.343, 1.741]
    assert round(M.PN_DENDRITE_SPREAD, 3) == 0.098 and round(M.BOUTON_TARGET, 2) == 0.68
    assert (M.MIN_SEED_INDICES, M.N_SEED_INDICES, M.STEP2_MAX_CELLS, M.BUDGET_MB_READS) == (6, 8, 2, 64)
    assert M.E204_BLOCKING == ('z', 'c') and M.OUTCOME_ORDER == ('z', 'd', 'e', 'c', 'b', 'a')
    assert sum(s['mb_reads'] for s in d['design']) == M.BUDGET_MB_READS
    for k, v in M.QUOTED.items():
        assert k in ('kept', 'index', 'kept_fit', 'kept_held', 'index_fit', 'index_held', 'kept_lo', 'kept_hi',
                     'index_lo', 'index_hi')
    json.dumps(d)


def test_the_open_points_each_name_options_and_a_draft():
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids))
    for must in ('term_site', 'build_drive', 'rise_drive', 'adapt_form', 'size_solve_single', 'size_solve_pair',
                 'odor_halves', 'seed_indices', 'tau_frames', 'pass_dendrites', 'flies_index', 'glomeruli',
                 'dendrite_reading', 'sample_time', 'stage_table'):
        assert must in ids, must
    for p in M.OPEN_POINTS:
        assert p['point'] and p['draft'] and len(p['options']) >= 2, p['id']
        assert all(o['option'] for o in p['options'])
    json.dumps([dict(p) for p in M.OPEN_POINTS])
    assert any(not q['match'] for q in M.QUOTED_CHECKS)


def test_step1_is_refused_under_a_draft_lock(tmp_path, monkeypatch):
    p = tmp_path / 'E205_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', p)
    with pytest.raises(PermissionError):
        M.require_lock_final()
    p.write_text(json.dumps(dict(status='draft')))
    with pytest.raises(PermissionError):
        M.require_lock_final()
    with pytest.raises(PermissionError):
        M.part_step1(log=lambda *a: None)


def test_the_draft_is_not_rewritten_once_step1_has_written(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E205_lock.json')
    (tmp_path / 'step1.json').write_text('{}')
    with pytest.raises(PermissionError):
        M.part_lock(log=lambda *a: None)
    (tmp_path / 'step1.json').unlink()
    (tmp_path / 'E205_lock.json').write_text(json.dumps(dict(status='final')))
    with pytest.raises(RuntimeError):
        M.part_lock(log=lambda *a: None)


def test_numpy_kernels_and_tags_are_recorded():
    k = M.numpy_kernels()
    assert k['numpy'] == np.__version__ and set(k['on']) <= set(k['dispatch'])
    assert M._tagged('identity_port') == 'identity_port' and M._tagged('identity_port', 'x86v3') == 'identity_port_x86v3'
    assert 'numpy_kernels' in [p['id'] for p in M.OPEN_POINTS]
