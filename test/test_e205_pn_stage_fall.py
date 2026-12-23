"""Tests of experiments/E205_pn_stage_fall.py (a fall made at the PN stage over the pulse, steps 0 and 1, as ruled in
notes/E205_rulings.md) on planted values: the port with no term and at sizes 0 (E135's PN layer bit for bit), the
terms' forms on a planted PN stage (each zero at the onset, following its drive through one time constant, each acting
as named), the window tables' reading and E196's reader on planted flies, the model read as the dendrites were on a
planted run (the eight draws and their medians, the kernel beside), the size solves on planted targets (1e-3, at most
20 doublings), the odor halves' own targets and the fallback, the four-part "passes" test, the stop rules and letters
((z), (d), (e) at 3141 only, step 2's gate on planted E204 letters), the kernel guard, the boutons' time constant on
planted courses, the cells beside, hal's per-repeat file and identity (ii) in full on a planted file, the targets read
from the lock, the identity comparison, and the lock's definitions, rulings and refusals. No model is built and no
shared data is read."""
import json
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E205_pn_stage_fall as M
from kcq import stage_readings as R

X86V3 = dict(numpy=np.__version__, baseline=['X86_V2'], dispatch=['X86_V3', 'X86_V4', 'AVX512_ICL', 'AVX512_SPR'],
             on=['X86_V3'], disabled='X86_V4 AVX512_ICL')
AVX512 = dict(X86V3, on=['X86_V3', 'X86_V4', 'AVX512_ICL', 'AVX512_SPR'], disabled='')


@pytest.fixture(autouse=True)
def _x86v3(monkeypatch):
    """Every part refuses under numpy's AVX-512 kernels (ruling 22): the tests plant X86_V3 kernels."""
    monkeypatch.setattr(M, 'numpy_kernels', lambda: dict(X86V3))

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
    s = M.solve_single(lambda tm, index=False: dr(tm, index=index), M.Term('rise', 1.0), target=r0['kept'] - 0.1)
    assert s['status'] == 'solved' and s['kept'] <= r0['kept'] - 0.1 and s['size'] > 0
    # every reading is the median over the eight draws, each draw's value kept (ruling 12)
    assert r1['n_draws'] == 8 and len(r1['kept_draws']) == 8 and len(r1['index_draws']) == 8
    assert r1['kept'] == M.median_read(r1['kept_draws'])
    # the port runs once per term (cached), whatever the flies or odors read
    n = dr.n_evals
    dr(M.Term('rise', 1.0, 0.5), ['f0', 'f1'])
    dr(M.Term('rise', 1.0, 0.5), None, ODORS[:8], index=False)
    assert dr.n_evals == n


# ---------------------------------------------------------------------------
# the size solves on planted targets

KEPT28 = M.RULED_SHARED28['kept_fit']


def test_solve_single_reaches_a_planted_target_to_1e3_of_the_size():
    calls = []

    def read(tm, index=False):
        calls.append((tm, index))
        return dict(kept=1.0 / (1.0 + tm.sub))

    r = M.solve_single(read, M.Term('build', 1.0), target=KEPT28)
    true = 1 / KEPT28 - 1
    assert r['status'] == 'solved' and r['kept'] <= KEPT28
    assert true <= r['size'] <= true * (1 + M.SIZE_RTOL)
    assert not any(ix for _, ix in calls)                    # the solves to responders kept read no index
    assert r['n_evals'] <= 20                                 # "about 20 runs a single solve"
    g = M.solve_single(lambda tm, index=False: dict(kept=1.0 / (1.0 + 10 * tm.gain)), M.Term('adapt', 3.0),
                       target=0.5)
    assert 0.1 <= g['size'] <= 0.1 * (1 + M.SIZE_RTOL)
    # the antennal lobe alone at or under the target: size 0; never reached: NaN
    z = M.solve_single(lambda tm, index=False: dict(kept=0.7), M.Term('rise', 1.0), target=KEPT28)
    assert z['size'] == 0.0
    n = []
    nr = M.solve_single(lambda tm, index=False: n.append(tm.sub) or dict(kept=0.9 + 0.1 / (1 + tm.sub)),
                        M.Term('rise', 1.0), target=KEPT28)
    assert nr['status'] == 'not reached' and np.isnan(nr['size'])
    # at most 20 doublings from the start: sizes start x 2^k, k = 0 to 20, after the size 0
    assert n[1:] == [M.START_SIZE['sub_rise'] * 2.0 ** k for k in range(21)]


def test_solve_single_on_a_step_function_returns_the_first_size_at_or_under_the_target():
    r = M.solve_single(lambda tm, index=False: dict(kept=1.0 - np.floor(tm.sub * 10) / 100), M.Term('build', 1.0),
                       target=0.95)
    assert r['kept'] <= 0.95 and 0.5 <= r['size'] <= 0.5 * (1 + 2 * M.SIZE_RTOL)


def test_solve_pair_reaches_planted_kept_and_index_to_1e3_of_the_gain_alone():
    K = 1 / KEPT28 - 1
    IDX = 1.62

    def read(tm, index=False):
        a, b = tm.gain, tm.sub
        s = a + b
        return dict(kept=1.0 / (1.0 + s), index=1.0 + 2.0 * (b / s if s > 0 else 1.0))

    r = M.solve_pair(read, M.Term('adapt_build', 1.0), KEPT28, IDX)
    assert r['status'] == 'solved'
    frac = (IDX - 1.0) / 2.0
    # the gain bisected to 1e-3 of the gain alone's size (K), the subtraction to 1e-3 of its own
    assert abs(r['gain'] - (1 - frac) * K) <= 2 * M.SIZE_RTOL * K
    assert r['kept'] <= KEPT28 and r['index'] == pytest.approx(IDX, abs=1e-2)
    assert r['ends']['sub_alone']['index'] == pytest.approx(3.0) and r['ends']['gain_alone']['index'] == 1.0
    assert r['n_evals'] < 300                                  # "under 300 a pair's"
    # an index outside the two ends: the pair is not sized, both ends' indices written
    out = M.solve_pair(read, M.Term('adapt_rise', 1.0), KEPT28, 3.5)
    assert out['status'] == 'not reached' and np.isnan(out['sub']) and set(out['ends']) == {'sub_alone',
                                                                                          'gain_alone'}
    s = M.solve_sizes(read, M.Term('adapt_build', 1.0), KEPT28, IDX)
    assert s['sub'] == r['sub'] and s['gain'] == r['gain']
    with pytest.raises(ValueError):
        M.solve_sizes(read, M.Term('adapt_build', 1.0), KEPT28)
    one = M.solve_sizes(read, M.Term('adapt', 1.0), KEPT28)
    assert one['sub'] == 0.0 and K <= one['gain'] <= K * (1 + M.SIZE_RTOL)
    # ruling 13's fallback: the all-odor gain kept, the subtraction solved to the half's kept
    fb = M.solve_sizes(read, M.Term('adapt_build', 1.0), 0.85, None, fixed_gain=0.05)
    assert fb['fallback'] and fb['gain'] == 0.05 and fb['kept'] <= 0.85 and fb['sub'] > 0
    nfb = M.solve_sizes(read, M.Term('adapt_build', 1.0), 0.85, None, fixed_gain=np.nan)
    assert np.isnan(nfb['sub']) and not M.is_sized(M.sized(M.Term('adapt_build'), nfb))


def test_odor_halves_split_the_panel():
    from data_prep import stage_population_data as D
    h = M.odor_halves(ODORS)
    assert len(h['A']) == 8 and len(h['B']) == 9 and sorted(h['A'] + h['B']) == sorted(ODORS)
    assert M.odor_halves(list(D.MEGAMAT_ODORS))['A'] == list(M.ODOR_HALF_A_RULED)      # ruling 13's A
    assert h == M.odor_halves(ODORS)
    wins = {'f': dict(early=np.ones((3, 2, 17)), late=np.ones((3, 2, 17)))}
    m = M.mask_odors(wins, ODORS, h['A'])
    keep = np.array([o in h['A'] for o in ODORS])
    assert np.isfinite(m['f']['early'][:, :, keep]).all() and np.isnan(m['f']['early'][:, :, ~keep]).all()


# ---------------------------------------------------------------------------
# the four-part test, the letters and step 2's gate

KI = (M.RULED_SHARED28['kept_lo'], M.RULED_SHARED28['kept_hi'])
II = (1.40, 1.80)


def _targets(a_index_ok=True, b_interval_ok=True):
    A = M.HalfTargets(0.835, 1.7 if a_index_ok else M.INDEX_OVER, (0.718, 0.839), (1.3, 1.9), a_index_ok, True)
    B = M.HalfTargets(0.769, 1.5, (0.744, 0.887), (1.2, 1.85) if b_interval_ok else None, True, b_interval_ok)
    return M.Targets(KEPT28, 1.62, KI, II, dict(A=A, B=B))


def test_the_four_parts_of_passes():
    lo_k, hi_k = KI
    lo_i, hi_i = II
    assert M.part_held(0.78, 1.5, KI, II)['ok'] and not M.part_held(0.73, 1.5, KI, II)['ok']
    assert not M.part_held(0.78, 1.2, KI, II)['ok']
    assert M.part_held(lo_k, hi_i, KI, II)['ok'] and not M.part_held(np.nan, 1.5, KI, II)['ok']
    # an index over every bound is above the interval; one not read is not inside; not asked: kept alone
    assert not M.part_held(0.78, M.INDEX_OVER, KI, II)['ok'] and not M.part_held(0.78, np.nan, KI, II)['ok']
    assert M.part_held(0.78, np.nan, KI, None)['ok'] and M.part_held(0.78, np.nan, KI, None)['index_asked'] is False
    plan = M.odor_way_plan(_targets())
    assert plan['A_to_B']['kept_target'] == 0.835 and plan['A_to_B']['kept_interval'] == (0.744, 0.887)
    assert plan['B_to_A']['index_target'] == 1.5 and plan['B_to_A']['index_interval'] == (1.3, 1.9)
    assert M.part_odors(dict(A_to_B=dict(kept=0.8, index=1.6), B_to_A=dict(kept=0.75, index=1.4)), plan)['ok']
    assert not M.part_odors(dict(A_to_B=dict(kept=0.8, index=1.6), B_to_A=dict(kept=0.9, index=1.4)), plan)['ok']
    assert not M.part_odors(dict(A_to_B=dict(kept=0.8, index=1.6)), plan)['ok']          # both ways must hold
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
    # ruling 20: a pass at the cell at 3141 only is (e); a pass at the family's only (beside) leaves (d), stated
    r = M.step1_letter(True, dict({c: False for c in cells}, a3141_build_tau1=True))
    assert r['letter'] == 'e' and r['passing_fitted'] == [] and '3141 only' in r['why'] and r['closes']
    assert '3141 only' in M.OUTCOMES['e']
    r = M.step1_letter(True, {c: False for c in cells}, {'family_rise_tau1': True})
    assert r['letter'] == 'd' and 'family_rise_tau1' in r['stated']
    r = M.step1_letter(True, dict({c: False for c in cells}, a3141_build_tau1=True, fitted_adapt_tau1=True))
    assert r['letter'] is None and r['passing_fitted'] == ['fitted_adapt_tau1']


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


def test_step2s_gate_on_e204s_stated_side(tmp_path):
    passing = ['fitted_build_tau1', 'fitted_adapt_tau3', 'a3141_build_tau1']
    errs = {'fitted_build_tau1': 0.90, 'fitted_adapt_tau3': 0.85, 'a3141_build_tau1': 0.1}
    assert M.e204_gate(tmp_path / 'none')['state'] == 'pending'
    def planted(**kw):
        (tmp_path / 'classes.json').write_text(json.dumps(kw))
        return M.e204_gate(tmp_path)
    g = planted(letter=None, letter_text='no letter, a near-tie, under amendment a1', e205_gate='pending',
                e205_gate_as_locked='not met')
    assert g['state'] == 'pending' and M.step2_gate(passing, g, errs)['why'] == "waiting on E204's letter"
    g = planted(letter='b', letter_text='(b) under amendment a1', amendment='a1', e205_gate='met under amendment a1',
                e205_gate_as_locked='not met')
    assert g['state'] == 'met_amended'
    r = M.step2_gate(passing, g, errs)
    assert not r['run'] and r['letter'] is None and 'yes from Tom or Yang' in r['why']
    r = M.step2_gate(passing, g, errs, amended_word='planted: yes')
    assert r['run'] and r['cells'] == ['fitted_adapt_tau3', 'fitted_build_tau1'] and r['amended_word'] == 'planted: yes'
    # a near-tie: no bare letter, but E204 states its side met under a1
    g = planted(letter=None, letter_text='no letter, a near-tie, under amendment a1', e205_gate='met under amendment a1',
                e205_gate_as_locked='not met')
    assert g['state'] == 'met_amended' and not M.step2_gate(passing, g, errs)['run']
    g = planted(letter='c', letter_text='(c) under amendment a1', e205_gate='not met', e205_gate_as_locked='not met')
    r = M.step2_gate(passing, g, errs)
    assert g['state'] == 'not_met' and not r['run'] and r['letter'] == 'e'
    g = planted(letter='a', e205_gate='met', e205_gate_as_locked='met')
    assert g['state'] == 'met' and M.step2_gate(passing, g, errs)['run']
    g = planted(letter='a')
    assert g['state'] == 'met'
    import pytest
    with pytest.raises(ValueError):
        planted(e205_gate='maybe')
    assert M.E204_AMENDED_WORD is None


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


# ---------------------------------------------------------------------------
# phase 2: the rulings (notes/E205_rulings.md)

def test_the_kernel_guard_refuses_x86_v4_and_every_avx512_group(monkeypatch):
    assert M.kernels_refused(X86V3) == [] and M.require_kernels(X86V3)['on'] == ['X86_V3']
    assert M.kernels_refused(AVX512) == ['AVX512_ICL', 'AVX512_SPR', 'X86_V4']
    with pytest.raises(M.KernelsRefused):
        M.require_kernels(AVX512)
    with pytest.raises(M.KernelsRefused):
        M.require_kernels(dict(X86V3, baseline=['X86_V2', 'AVX512F']))       # the baseline is in use too
    # every part refuses under them, before anything else
    monkeypatch.setattr(M, 'numpy_kernels', lambda: dict(AVX512))
    for part in (M.part_lock, M.part_identity, M.part_identity_ii, M.part_flies28, M.part_tau_frames, M.part_step1,
                 M.part_step1_letter, M.part_beside, M.part_beside_gather, M.part_variants):
        with pytest.raises(M.KernelsRefused):
            part(log=lambda *a: None)
    assert M.implementation()['kernels_required']['value'] == 'X86_V4 AVX512_ICL'


def test_the_eight_draws_and_the_median_rule():
    fw = {f'f{i}': dict(early=np.zeros((2, 17))) for i in range(3)}
    d = M.all_noise_draws(sorted(fw), fw)
    assert M.draw_seeds() == [20500 + s for s in range(8)] and len(d) == 8
    for s, ds in enumerate(d):
        for i, f in enumerate(sorted(fw)):
            want = np.random.default_rng([20500 + s, i]).standard_normal((2, M.N_REPEATS, 2, 17))
            assert np.array_equal(ds[f], want)
    assert not np.array_equal(d[0]['f0'], d[1]['f0'])
    assert M.median_read([1, 2, 3, 4, 5, 6, 7, 8]) == 4.5
    assert np.isnan(M.median_read([1, 2, 3, 4, 5, np.nan, np.nan, np.nan]))           # under six: not read
    assert M.median_read([1, 2, 3, 4, 5, 6, np.nan, None]) == 3.5
    # an index over every bound counts as a value (above every interval)
    assert M.median_read([1.5] * 3 + [M.INDEX_OVER] * 5) == M.INDEX_OVER
    from experiments import E179_fall_form as E179
    assert M.INDEX_OVER == E179.INDEX_OVER


def test_the_odor_way_plan_and_its_fallback():
    p = M.odor_way_plan(_targets())
    assert all(v['index_asked'] for v in p.values())
    # A's fit-half index over every bound: the way sized on A asks no index; B to A still does
    p = M.odor_way_plan(_targets(a_index_ok=False))
    assert not p['A_to_B']['index_asked'] and p['A_to_B']['index_target'] is None and p['B_to_A']['index_asked']
    assert p['A_to_B']['index_interval'] is None and "A's fit-half index" in p['A_to_B']['why']
    # B's interval not read (over 100 resamples dropped): the way read on B asks no index
    p = M.odor_way_plan(_targets(b_interval_ok=False))
    assert not p['A_to_B']['index_asked'] and p['B_to_A']['index_asked']


def _planted_readers(fit_base=0.95, held_base=0.95, sub_index=1.8, gain_index=1.2):
    calls = []

    def read(tm, flies=None, odors=None, index=True):
        s = tm.sub + 10 * tm.gain
        base = fit_base if flies == ['f0', 'f1', 'f2'] else held_base
        out = dict(kept=base / (1.0 + s))
        calls.append((tm, tuple(flies or ()), tuple(odors or ()), index))
        if index:
            w = tm.sub / s if s > 0 else 1.0
            out['index'] = gain_index + (sub_index - gain_index) * w
        return out
    own = dict(dendrite_error=0.85, boutons={w: dict(ratio=0.93, index=0.9, status='read') for w in 'abcdefgh'})
    cell = lambda tm: dict(dendrite_error=0.90, boutons={w: dict(ratio=0.70, index=1.1, status='read')
                                                         for w in 'abcdefgh'})
    return read, own, cell, calls


def test_classify_cell_sizes_on_the_lock_targets_and_reads_both_odor_ways():
    halves = dict(fit=['f0', 'f1', 'f2'], held=['f3', 'f4', 'f5', 'f6'])
    oh = M.odor_halves(ODORS)
    read, own, cell, calls = _planted_readers()
    T = _targets()
    r = M.classify_cell(read, M.Term('build', 1.0), T, own, cell, halves, oh)
    assert r['held']['kept'] == pytest.approx(KEPT28, rel=2e-3) and r['passes']['passes'], r['passes']['failed']
    assert r['odors']['A_to_B']['sizes']['kept'] <= 0.835 and r['odors']['B_to_A']['sizes']['kept'] <= 0.769
    # the sizes on each odor half were solved on the fit half's flies on that half's odors, read on the other
    assert any(c[1] == ('f0', 'f1', 'f2') and c[2] == tuple(oh['A']) for c in calls)
    assert any(c[1] == ('f3', 'f4', 'f5', 'f6') and c[2] == tuple(oh['B']) for c in calls)
    p = M.classify_cell(read, M.Term('adapt_build', 1.0), T, own, cell, halves, oh)
    assert p['sizes']['status'] == 'solved' and p['passes']['passes'], p['passes']['failed']
    assert p['held']['index'] == pytest.approx(1.62, abs=0.02)
    # the fallback: A's index not read, so the pair keeps its all-odor gain on the way sized on A
    f = M.classify_cell(read, M.Term('adapt_build', 1.0), _targets(a_index_ok=False), own, cell, halves, oh)
    ab = f['odors']['A_to_B']
    assert ab['sizes'].get('fallback') and ab['sizes']['gain'] == f['sizes']['gain']
    assert np.isnan(ab['index']) and f['passes']['parts']['odors']['ways']['A_to_B']['index_asked'] is False
    # a term that cannot reach the kept is not sized and fails
    read2, own2, cell2, _ = _planted_readers()
    nr = M.classify_cell(lambda tm, flies=None, odors=None, index=True: dict(kept=0.99, index=1.5),
                         M.Term('rise', 1.0), T, own2, cell2, halves, oh)
    assert not nr['passes']['passes'] and 'held' in nr['passes']['failed']


def test_the_boutons_time_constant_rule_on_planted_courses():
    t = np.round(np.arange(-5.0, 19.8 + 0.1, 0.2), 6)
    g = M.tau_grid()
    assert len(g) == 198 and g[0] == 0.2 and g[-1] <= 10.0 and np.allclose(g[1:] / g[:-1], 1.02)

    def course(tau, t_peak=0.8, floor=2.0, amp=6.0):
        y = np.where(t < t_peak, floor + amp * np.clip(t / t_peak, 0, 1), floor + amp * np.exp(-(t - t_peak) / tau))
        y[t < 0] = 0.0
        return y
    f = M.fit_tau(t, course(1.4))
    assert f['status'] == 'read' and f['t_peak'] == 0.8 and f['tau'] == pytest.approx(1.4, rel=0.011)
    assert f['n_frames'] == len(np.arange(0.8, 3.0 + 1e-9, 0.2))
    # a fly whose best tau is the grid's edge gives none
    flat = M.fit_tau(t, course(80.0))
    assert flat['tau'] is None and flat['edge']
    st = M.tau_of_stage({'a': 1.4, 'b': 1.6, 'c': None, 'd': 1.5, 'e': None})
    assert st['read'] and st['tau'] == 1.5 and st['n_flies'] == 3 and st['words'] is None
    assert not M.tau_of_stage({'a': 1.4, 'b': None, 'c': None, 'd': 1.5, 'e': None})['read']
    assert M.tau_of_stage({'a': 0.6, 'b': 0.7, 'c': 0.65})['words'] == 'not slower than the indicator shows'
    # its cells: the five terms at the two antennal lobes of record, where it differs from 1 s and 3 s by over a fifth
    assert M.tau_cells(st) == [(a, k, 1.5) for a in M.AL_OF_RECORD for k in M.TERMS]
    assert M.tau_cells(dict(read=True, tau=1.15)) == [] and M.tau_cells(dict(read=True, tau=2.5)) == []
    assert M.tau_cells(dict(read=False, tau=1.5)) == []
    assert len(M.tau_cells(dict(read=True, tau=0.6))) == 10


def test_the_cells_beside():
    cb = M.cells_beside()
    assert cb['family'][0] == 'family' and len(cb['family']) == 11
    assert all(M.parse_cell(c)[0] == 'family' for c in cb['family'])
    assert cb['frames_tau'] == [] and cb['kernel'] == list(M.ALS)
    cb = M.cells_beside(dict(read=True, tau=1.5), ['fitted_rise_tau3'])
    assert len(cb['frames_tau']) == 10 and cb['kernel'] == list(M.ALS) + ['fitted_rise_tau3']
    for k in M.step1_cell_keys():
        a, kind, tau = M.parse_cell(k)
        assert a in M.AL_OF_RECORD and M.cell_key(a, kind, tau if kind else 0) == k
    assert len(M.step1_cell_keys()) == 22
    w = M.cells_beside_words()
    assert not w['in_class'] and '0.712' in w['kernel']['words']


FRAMES_TAU = 3.9779189644195707          # tau_frames.json's stage tau (its keys write 3p97792)
KT = 0.7119903774295997                  # E196's dendrite decay (the kernel beside)


class _PlantedContext:
    """A planted Step1Context: deterministic readings from the cell's antennal lobe, term, sizes and kernel tau."""
    made = []

    def __init__(self, lock, log=print, kernel_tau=None):
        self.kernel_tau = kernel_tau
        self.halves = dict(fit=['f0', 'f1', 'f2'], held=['f3', 'f4', 'f5', 'f6'])
        self.targets = _targets()
        _PlantedContext.made.append(kernel_tau)

    def close(self):
        pass

    def own(self, a):
        return dict(dendrite_error=0.8 + 0.01 * len(a), boutons={w: dict(ratio=0.93, index=0.9) for w in 'ab'},
                    held=dict(kept=0.95 - 0.001 * len(a), index=1.0), fit=dict(kept=0.96, index=1.0))

    def dr(self, a):
        kt = self.kernel_tau or 0.0
        return lambda tm, flies=None, odors=None, index=True: dict(
            kept=0.95 - 0.001 * len(a) - kt / 10 - tm.sub / 100 - tm.gain, index=1.0 + tm.sub / 10 + kt)

    def classify(self, a, kind, tau):
        sub = 0.1 * len(kind) + tau
        ok = a == 'family' and kind == 'rise' and tau == 1.0
        return dict(term=dict(kind=kind, tau=tau), sizes=dict(sub=sub, status='solved'), sized=dict(sub=sub, gain=0.0),
                    held=dict(kept=0.79 + tau / 100, index=1.5), passes=dict(passes=ok, failed=[] if ok else ['held']),
                    dendrite_error=0.9 + tau / 100, boutons={})


def _plant_beside(tmp_path, monkeypatch, passing=(), tau=FRAMES_TAU):
    """A results folder with step 1's letter and the frames' tau, under a planted final lock; the context planted."""
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = dict(status='final', sha256='planted')
    monkeypatch.setattr(M, 'require_lock_final', lambda: lock)
    monkeypatch.setattr(M, 'kernel_beside_tau', lambda: KT)
    monkeypatch.setattr(M, 'Step1Context', _PlantedContext)
    monkeypatch.setattr(M._P(), '_commits', lambda: dict(queue_commit='planted', queue_dirty=False))
    (tmp_path / 'step1.json').write_text(json.dumps(dict(lock_sha256='planted', letter=dict(
        letter='d' if not passing else None, passing=list(passing)))))
    (tmp_path / M.TAU_NAME).write_text(json.dumps(dict(stage=dict(read=True, tau=tau))))
    for k in passing:
        (M.cells_dir() / f'{k}.json').write_text(json.dumps(dict(result=dict(sized=dict(sub=2.5, gain=0.0)))))
    _PlantedContext.made = []
    return lock


def test_the_cells_beside_one_process_a_cell_give_one_process_s_numbers(tmp_path, monkeypatch):
    lock = _plant_beside(tmp_path, monkeypatch)
    plan = M.beside_plan(lock)
    ids = M.beside_cell_ids(lock)
    assert len(ids) == 11 + 10 + 3 == len(set(ids)) and ids[0] == 'family.family'
    assert [M.parse_beside_cell(c) for c in ids[-3:]] == [('kernel', a) for a in M.ALS]
    assert 'kernel.family' in ids and 'family.family' in ids                 # the same key in two groups
    ft = [c for c in plan['todo'] if c[1] == 'frames_tau']
    assert len(ft) == 10 and all(c[5] == FRAMES_TAU and c[2].endswith('_tau3p97792') for c in ft)   # tau unrounded
    for c in ids:
        assert M.beside_cell_id(*M.parse_beside_cell(c)) == c
    for bad in ('family', 'step1.fitted', 'kernel.'):
        with pytest.raises(ValueError):
            M.parse_beside_cell(bad)
    # one process: every cell, then the gather
    one = M.part_beside(log=lambda *a: None)
    assert _PlantedContext.made == [None, KT]
    one_rec = json.loads((tmp_path / 'beside.json').read_text())
    assert set(one_rec['results']) == set(M.BESIDE_GROUPS) and one_rec['kernel_tau'] == KT
    assert one_rec['results']['family']['family'] == json.loads(json.dumps(dict(own=_PlantedContext(lock).own('family'))))
    assert one_rec['results']['frames_tau']['fitted_rise_tau3p97792']['tau'] == FRAMES_TAU
    assert one_rec['results']['kernel']['family']['held']['index'] == pytest.approx(1.0 + KT)
    assert one['gathered']['cells'] == plan['cells']
    # one process a cell: the same records' results, and beside.json's results the same
    for p in M.beside_cells_dir().glob('*.json'):
        p.unlink()
    (tmp_path / 'beside.json').unlink()
    with pytest.raises(FileNotFoundError):
        M.part_beside_gather(log=lambda *a: None)
    _PlantedContext.made = []
    for c in ids:
        r = M.part_beside(log=lambda *a: None, cell=c)
        assert list(r) == [c]
    assert _PlantedContext.made == [None] * 21 + [KT] * 3
    assert not (tmp_path / 'beside.json').exists()
    each = M.part_beside_gather(log=lambda *a: None)
    each_rec = json.loads((tmp_path / 'beside.json').read_text())
    assert each_rec['results'] == one_rec['results'] and each_rec['cells'] == one_rec['cells']
    assert set(each['cell_records']) == set(ids) and each_rec['one_process_a_cell']
    csv = pd.read_csv(tmp_path / 'beside_cells.csv')
    assert list(csv['cell']) == ids and csv.loc[csv['cell'] == 'family.family_rise_tau1', 'passes'].item()
    with pytest.raises(ValueError):
        M.part_beside(log=lambda *a: None, cell='fitted_rise_tau1')            # a step-1 cell is not beside
    # the gather refuses a record under another lock, of another cell, or at another kernel tau
    p = M.beside_cells_dir() / 'kernel.fitted.json'
    good = json.loads(p.read_text())
    for bad in (dict(good, lock_sha256='other'), dict(good, al='a3141'), dict(good, kernel_tau=0.5),
                dict(good, numpy_kernels=dict(AVX512))):
        p.write_text(json.dumps(bad))
        with pytest.raises(ValueError):
            M.part_beside_gather(log=lambda *a: None)
    p.write_text(json.dumps(good))
    # the family's cells are not read through the kernel, nor the kernel's without it
    with pytest.raises(ValueError):
        M.beside_cell(_PlantedContext(lock, kernel_tau=KT), 'family', 'family', 'family', '', None)
    with pytest.raises(ValueError):
        M.beside_cell(_PlantedContext(lock), 'kernel', 'fitted', 'fitted', '', None)


def test_the_cells_beside_wait_on_the_letter_and_read_a_passing_cell_at_its_sizes(tmp_path, monkeypatch):
    lock = _plant_beside(tmp_path, monkeypatch, passing=['fitted_rise_tau3'], tau=1.1)
    ids = M.beside_cell_ids(lock)
    assert len(ids) == 11 + 0 + 4 and ids[-1] == 'kernel.fitted_rise_tau3'        # 1.1 s: no frames' cells
    r = M.part_beside(log=lambda *a: None, cell='kernel.fitted_rise_tau3')['kernel.fitted_rise_tau3']['result']
    assert r['held']['kept'] == pytest.approx(0.95 - 0.006 - KT / 10 - 0.025) and 'part_held' in r
    (tmp_path / 'step1.json').write_text(json.dumps(dict(lock_sha256='other', letter=dict(letter='d'))))
    with pytest.raises(PermissionError):
        M.beside_plan(lock)
    (tmp_path / 'step1.json').unlink()
    with pytest.raises(PermissionError):
        M.part_beside(log=lambda *a: None, cell='family.family')


def test_the_archives_parameters_from_the_records_alone(tmp_path, monkeypatch):
    lock = _plant_beside(tmp_path, monkeypatch, passing=['fitted_rise_tau3'])
    lock['al_cells'] = dict(fitted=dict(pn_kws=dict(pn_inhadd=1017.3, pn_inhsc=598.85)),
                            a3141=dict(pn_kws=dict(pn_inhadd=3141.0, pn_inhsc=933.0)), family=dict(pn_kws={}))
    monkeypatch.setattr(M.H, 'model_provenance', lambda **k: dict(planted=True))
    ctx = _PlantedContext(lock)
    for k in M.step1_cell_keys():
        a, kind, tau = M.parse_cell(k)
        r = dict(own=ctx.own(a)) if not kind else ctx.classify(a, kind, tau)
        if k == 'fitted_rise_tau3':
            r = dict(r, sized=dict(sub=2.5, gain=0.0))           # the passing cell's sizes of record
        (M.cells_dir() / f'{k}.json').write_text(json.dumps(dict(result=r, queue_commit='planted1')))
    def draft():
        raise PermissionError('a draft lock')
    monkeypatch.setattr(M, 'require_lock_final', draft)
    with pytest.raises(PermissionError):
        M.part_variants(log=lambda *a: None)
    monkeypatch.setattr(M, 'require_lock_final', lambda: lock)
    # before the cells beside: step 1's 22 rows only
    M.part_variants(log=lambda *a: None)
    v = pd.read_csv(tmp_path / M.VARIANTS_NAME)
    assert len(v) == 22 and set(v['step']) == {'step1'}
    M.part_beside(log=lambda *a: None)
    rec = M.part_variants(log=lambda *a: None)
    v = pd.read_csv(tmp_path / M.VARIANTS_NAME, float_precision='round_trip').set_index('tag')
    assert len(v) == 22 + 11 + 10 + 4 and rec['n_rows'] == 47 and rec['mushroom_body_runs'] == 0
    assert v.loc['family.family', 'pn_inhadd'] == 31.4088 and v.loc['family.family', 'pn_inhsc'] == 368.6631
    assert v.loc['fitted', 'kind'] == 'none' and v.loc['fitted', 'term_sub'] == 0.0 and v.loc['fitted', 'pn_inhadd'] == 1017.3
    assert v.loc['fitted_build_tau1', 'term_sub'] == pytest.approx(0.5 + 1.0) and v.loc['fitted_build_tau1', 'term_tau'] == 1.0
    assert v.loc['frames_tau.a3141_rise_tau3p97792', 'term_tau'] == FRAMES_TAU
    assert v.loc['kernel.fitted_rise_tau3', 'term_sub'] == 2.5 and v.loc['kernel.fitted_rise_tau3', 'kernel_tau'] == KT
    assert v.loc['kernel.fitted_rise_tau3', 'size_status'] == 'of record' and np.isnan(v.loc['kernel.a3141', 'term_tau'])
    assert v.loc['family.family_rise_tau1', 'pn_stage_passes'] and not v.loc['family.family_build_tau1', 'pn_stage_passes']
    p = json.loads((tmp_path / 'provenance.json').read_text())
    assert p['runs']['step1'] == ['planted1'] and p['runs']['beside'] == ['planted'] and p['model'] == dict(planted=True)
    from archive_tools import archive_model_outputs as A
    assert set(v.reset_index().columns) - {'lock_sha256', 'queue_commit'} <= set(A.PARAM_COLS)
    assert A.PARAMS_TABLES[M.EXPERIMENT] == (M.VARIANTS_NAME,) and 'No KC was run' in A.README_NOTES[M.EXPERIMENT]


def test_the_kernel_read_beside_runs_the_rates_through_e180s_kernel():
    from experiments import E180_step0 as S0
    st = type('St', (), dict(glomeruli=['D', 'DA2'], odors=ODORS))()
    t = np.round(-2.0 + np.arange(3501) * 0.002, 9)
    rng = np.random.default_rng(7)
    amp = rng.gamma(2.0, 20.0, size=(2, 17))

    def traces(stage, al, term):
        x = np.zeros((17, 2, len(t)))
        x[:, :, t >= 0] = amp.T[:, :, None]
        return x + 5.0, t
    n = np.full((2, 17), 3)
    fw = {f'f{i}': dict(units=['D', 'DA2'], odors=ODORS, early=np.zeros((2, 17)), late=np.zeros((2, 17)),
                        t_early=np.full((2, 17), 0.6), t_late=np.full((2, 17), 2.5), n_read=n,
                        lab=rng.gamma(2.0, 3.0, size=(2, 17))) for i in range(4)}
    plain = M.DendriteRead(st, {}, fw, ['D', 'DA2'], None, traces=traces)
    ker = M.DendriteRead(st, {}, fw, ['D', 'DA2'], None, traces=traces, kernel_tau=0.712)
    a, b = plain.samples(), ker.samples()
    # a step through the kernel: the early sample lags its late one; without it the two are equal
    assert np.allclose(a['f0']['early'], a['f0']['late'])
    assert (b['f0']['early'] < b['f0']['late']).all()
    full, _ = traces(st, {}, M.NO_TERM)
    v = M.model_view(S0.exp_kernel(full, 0.002, 0.712), t, st.glomeruli, st.odors, ['D', 'DA2'])
    curve = M.dendrite_curve(v, *M.flies_lab_values(fw, ['D', 'DA2']))
    assert np.array_equal(M.model_samples(v, fw, curve)['f0']['early'], b['f0']['early'])


# hal's per-repeat file and identity (ii) in full, on a planted file

GL28 = ['D', 'DA2', 'DL5']


def _planted_repeats(seed=11, n_dend=6, n_orn=2):
    from data_prep import stage_population_data as D
    rng = np.random.default_rng(seed)
    odors = list(D.MEGAMAT_ODORS)
    rows = []
    for stage, flies in (('orn', [f'2023-02-0{i + 1}/1' for i in range(n_orn)]),
                         ('pn_dendrite', [f'2023-01-0{i + 1}/1' for i in range(n_dend)])):
        for f in flies:
            for u in ['D', 'DA2', 'DL5', 'VA4']:
                for o in odors:
                    truth = rng.gamma(1.5, 2.5)
                    read = rng.random(3) < 0.85
                    pair = read.sum() >= 2
                    for r in range(3):
                        ok = bool(read[r] and pair)
                        e = truth + rng.normal(0, 1.0)
                        l_ = 0.7 * truth - 0.4 + rng.normal(0, 1.0)
                        rows.append(dict(stage=stage, fly=f, unit=u, odor=o, repeat=r, recording='megamat1',
                                         trial=r, early_dff=e / 10 if ok else np.nan,
                                         late_dff=l_ / 10 if ok else np.nan, early=e if ok else np.nan,
                                         late=l_ if ok else np.nan, t_early=0.9 + 0.01 * r if ok else np.nan,
                                         t_late=2.5 + 0.01 * r if ok else np.nan, repeat_read=bool(read[r]),
                                         pair_read=bool(pair)))
    return pd.DataFrame(rows)


def _planted_rep_tables(long, seed=12):
    rng = np.random.default_rng(seed)
    t = M.repeats_trial_means(long)
    t['lab'] = rng.normal(3.0, 2.0, len(t))
    return t


def _saved_stage(long):
    wins = M.repeats_windows(long)
    flies = sorted(wins)
    rd = M.dendrite_reader(wins, flies, M.boot_draws_dendrites(2, len(flies)), index=True)
    return dict(flies=flies, halves=rd['halves'], kept=rd['kept_record'], kept_halves=rd['kept_halves'],
                form=rd['form'], index_halves=rd['index_halves'])


def test_hals_file_is_read_as_written_and_refused_when_malformed(tmp_path):
    long = _planted_repeats()
    p = tmp_path / 'window_repeats.csv'
    long.to_csv(p, index=False)
    x = M.read_repeats(p)
    assert len(x) == len(long) and np.array_equal(x['early'].to_numpy(), long['early'].to_numpy(), equal_nan=True)
    wins = M.repeats_windows(x)
    f0 = sorted(wins)[0]
    assert wins[f0]['units'] == ['D', 'DA2', 'DL5', 'VA4'] and wins[f0]['early'].shape == (3, 4, 17)
    assert M.repeats_windows(x, glomeruli=GL28)[f0]['units'] == GL28
    pd.concat([long, long.iloc[:1]]).to_csv(tmp_path / 'dup.csv', index=False)
    with pytest.raises(ValueError):
        M.read_repeats(tmp_path / 'dup.csv')
    long.drop(columns=['late']).to_csv(tmp_path / 'cols.csv', index=False)
    with pytest.raises(ValueError):
        M.read_repeats(tmp_path / 'cols.csv')
    # hal's check: passed where it says so and its record of the file's sha256 is the file's
    from experiments import E175_flies_pulse_stages as P
    chk = tmp_path / 'window_repeats.json'
    chk.write_text(json.dumps(dict(passes=True, file=dict(sha256=P._sha256_file(p)),
                                   checks=dict(reader=dict(not_from_file={k: '' for k in M.NOT_FROM_FILE})))))
    h = M.hal_check(chk, p)
    assert h['passed'] and h['file_same'] and h['not_from_file'] == sorted(M.NOT_FROM_FILE)
    chk.write_text(json.dumps(dict(passes=True, file=dict(sha256='0' * 64))))
    assert not M.hal_check(chk, p)['passed']
    assert M.hal_check(tmp_path / 'none.json', p)['verdict'] == 'not on hand'


def test_identity_ii_in_full_holds_on_a_planted_file_and_fails_to_z(tmp_path):
    from experiments import E179_fall_form as E179
    long = _planted_repeats()
    p = tmp_path / 'r.csv'
    long.to_csv(p, index=False)
    long = M.read_repeats(p)
    tables = _planted_rep_tables(long)
    tables.to_csv(tmp_path / 't.csv', index=False)
    tables = M.read_exact(tmp_path / 't.csv')
    saved = json.loads(json.dumps(M._P()._jsonable(_saved_stage(long))))
    wins = M.repeats_windows(long)
    sd = {w: E179.residual_sd([wins[f][w] for f in sorted(wins)]) for w in ('early', 'late')}
    draws = M.boot_draws_dendrites(2, 6)
    r = M.identity_ii_compare(long, tables, saved, draws, sd, GL28, dict(passed=True))
    assert r['holds'] and r['letter'] is None and r['trial_means']['holds'] and r['reader_holds']
    assert r['trial_means']['stages'] == ['orn', 'pn_dendrite'] and r['residual_sd']['equal']
    assert r['reader']['n_values'] > 30 and r['reader']['not_asked'] == list(M.NOT_FROM_FILE)
    b = r['shared28']
    assert b['index_status'] == 'read' and b['glomeruli'] == GL28
    a = b['all']
    assert a['index'] is not None and a['index_lo'] <= a['index_hi'] and a['index_n_draws'] == 1000
    # the kept on the 28 from the trial means equals the kept from the repeats
    assert a['kept'] == pytest.approx(a['kept_from_repeats'], abs=1e-12)
    T = M.targets_of_block(b)
    assert T.kept_fit == a['kept_fit'] and T.index_interval == (a['index_lo'], a['index_hi'])
    assert set(T.halves) == {'A', 'B'} and T.halves['A'].kept_fit == b['halves']['A']['kept_fit']
    # one repeat's value moved: the trial means no longer return the tables, (z) where hal's check passed
    bad = long.copy()
    j = int(np.flatnonzero((bad.stage == 'pn_dendrite') & bad.early.notna())[0])
    bad.loc[j, 'early'] = bad.loc[j, 'early'] + 1e-9
    r2 = M.identity_ii_compare(bad, tables, saved, draws, sd, GL28, dict(passed=True))
    assert not r2['holds'] and r2['letter'] == 'z' and not r2['trial_means']['holds'] and r2['shared28'] is None
    r3 = M.identity_ii_compare(bad, tables, saved, draws, sd, GL28, dict(passed=False))
    assert not r3['holds'] and r3['letter'] is None and 'ask' in r3['verdict']
    # a saved index off by more than 1e-12: the reader fails
    s2 = json.loads(json.dumps(saved))
    s2['form']['index'] += 1e-9
    assert not M.identity_ii_compare(long, tables, s2, draws, sd, GL28, dict(passed=True))['reader_holds']


def test_the_flies_block_and_the_ruled_check():
    long = _planted_repeats()
    tables = _planted_rep_tables(long)
    draws = M.boot_draws_dendrites(2, 6)
    tm = M._trial_means_of(tables, GL28)
    b = M.flies_block(tm, None, draws, GL28)
    assert b['index_status'].startswith('pending') and b['all']['index'] is None and not b['stop_for_ruling']
    with pytest.raises(PermissionError):
        M.targets_of_block(b)                                   # no term is read before the index on the 28
    oh = M.odor_halves()
    assert b['halves']['A']['odors'] == oh['A']
    # the odor half's kept is the reader's on those odors alone
    rd = M.dendrite_reader(M.mask_odors(tm, ODORS, oh['B']), sorted(tm), draws, index=False)
    assert b['halves']['B']['kept_fit'] == rd['kept_halves']['fit'] and b['halves']['B']['kept_lo'] == \
        rd['kept_record']['lo']
    chk = M.ruled_check(b)
    assert set(chk['numbers']) == set(M.RULED_SHARED28) and chk['odor_half_A_ok'] and not chk['all_ok']
    assert chk['numbers']['kept_fit']['compared'] == 'unrounded' and chk['numbers']['kept']['compared'] == \
        'to 3 decimals'


def test_the_lock_records_every_ruling_and_refuses_final_until_ready():
    r = M.rulings_record()
    assert list(r) == [p['id'] for p in M.OPEN_POINTS] and len(r) == 23
    kinds = [v['kind'] for v in r.values()]
    assert (kinds.count(M.K_STANDS), kinds.count(M.K_ADDITION), kinds.count(M.K_DIFFERS),
            kinds.count(M.K_NO_DRAFT)) == (11, 5, 3, 4)
    assert all(v['text'].startswith(k) and v['note'] == M.RULINGS_NOTE for k, v in r.items())
    d = M.definitions()
    assert 'median over eight draws' in d['dendrite_reading'] and '0.811' in d['sizes']['words']
    assert d['flies']['kept'] == M.FLIES_KEPT and d['flies']['shared28'] is None
    assert '3141 only' in d['outcomes']['e'] and d['closes_e_3141']
    assert M.CHANCES_RESTATED['pass']['restated'] == 'about 1 in 3' and M.CHANCES_RESTATED['e']['restated'] == \
        '1 in 10'
    im = M.implementation(0.7119903774295997)
    assert im['draws']['seeds'][0] == 20500 and im['size_rtol'] == 1e-3 and im['n_doublings'] == 20
    assert im['kernel_beside']['tau'] == 0.7119903774295997 and im['tau_rule']['min_flies'] == 3
    assert 'per-repeat windows' in M.HOLDS[2] and 'reads no trace' in M.HOLDS[2]
    assert set(M.identities_words()) == {'i', 'ii', 'iii'} and '1e-12' in M.identities_words()['ii']
    rec = dict(rulings=r, definitions=dict(flies=dict(shared28=dict(index_status='pending'))), rests_on={})
    why = M.final_not_ready(rec)
    assert any('identity (ii)' in w for w in why) and any('index on the 28' in w for w in why)
    ok = dict(rulings=r, rests_on=dict(a=dict(sha256='x')), tau_frames=dict(stage={}),
              identity_ii=dict(holds=True, hal_check=dict(passed=True)),
              identity_i=dict(exact=True, numpy_kernels=X86V3),
              definitions=dict(flies=dict(shared28=dict(index_status='read', stop_for_ruling=False))))
    assert M.final_not_ready(ok) == []
    assert M.final_not_ready(dict(ok, identity_i=dict(exact=True, numpy_kernels=AVX512)))


def test_step1_is_refused_without_the_index_on_the_28_in_a_final_lock(tmp_path, monkeypatch):
    lock = dict(status='final', rulings=M.rulings_record(),
                definitions=dict(flies=dict(shared28=dict(index_status='pending', all={}))))
    with pytest.raises(PermissionError):
        M.targets_from_lock(lock)
    assert M.final_not_ready(lock)


def test_the_build_drive_means_over_every_model_glomerulus_and_over_those_with_input():
    st = _stage()
    b = M.build_drive_means(st)
    d = st.delta.to_numpy()
    assert b['n_glomeruli'] == 6 and b['min'] == pytest.approx(d.mean(axis=0).min())
    assert b['over_input_glomeruli']['n_glomeruli'] == 5
    assert b['over_input_glomeruli']['max'] == pytest.approx(d[1:].mean(axis=0).max())
