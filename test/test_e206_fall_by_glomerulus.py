"""Tests of experiments/E206_fall_by_glomerulus.py (the PN dendrites' fall over the pulse by glomerulus, and a term with
sizes per glomerulus at the PN stage) on planted values: the read pairs from planted window tables (the sha256 check,
the ORN terminals' rows through E205's reader), the common rule and the shrunk profile, the seeded deals, "returns" on a
planted profile and without one, the four ways and the four beside, the share and its null within fly, the split-half
rho, the stages' agreement, the planted control, the rules of the controls, the stop rules, step 0 end to end on planted
tables, the wrapper of E205's `pn_layer_term` (equal sizes E205's term bit for bit, sizes 0 no term), the sizes, the
cell identity on a planted stage, the change error, the beta solve, "the profile adds", the letter, a cell classified on
planted readers, the lock's draft and its refusals, and the kernel guard. No model is built and no shared data is
read."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E205_pn_stage_fall as E205
from experiments import E206_fall_by_glomerulus as M

X86V3 = dict(numpy=np.__version__, baseline=['X86_V2'], dispatch=['X86_V3', 'X86_V4', 'AVX512_ICL', 'AVX512_SPR'],
             on=['X86_V3'], disabled='X86_V4 AVX512_ICL')
AVX512 = dict(X86V3, on=['X86_V3', 'X86_V4', 'AVX512_ICL', 'AVX512_SPR'], disabled='')
ODORS = ['2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol', 'ms', 'B-cit', 'Lin', 'aa',
         'benz', 'va']
GL = [f'G{i}' for i in range(10)]
WIRINGS = ['real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3']


@pytest.fixture(autouse=True)
def _x86v3(monkeypatch):
    """Every part runs under E205's kernel rule: the tests plant X86_V3 kernels."""
    monkeypatch.setattr(E205, 'numpy_kernels', lambda: dict(X86V3))


def _tables(tmp_path, prof_sd=1.5, noise=1.0, seed=0, n_dend=7, n_orn=8, a=0.8, b=0.5, p_read=0.7):
    """Planted window tables: the dendrites late = a early - b + their glomerulus's profile + noise, the terminals
    with a profile that shares part of the dendrites'; read pairs with probability `p_read`."""
    rng = np.random.default_rng(seed)
    prof = rng.normal(0.0, prof_sd, len(GL))
    prof_orn = 0.7 * prof + rng.normal(0.0, 0.2 * max(prof_sd, 1e-9), len(GL))
    rows = []
    for stage, nfly, pr, tag in (('pn_dendrite', n_dend, prof, 'd'), ('orn', n_orn, prof_orn, 'o')):
        for f in range(nfly):
            for gi, g in enumerate(GL):
                for o in ODORS:
                    read = bool(rng.random() < p_read)
                    e = rng.gamma(2.0, 3.0)
                    late = a * e - b + pr[gi] + noise * rng.normal()
                    rows.append(dict(fly=f'{tag}{f}/1', unit=g, odor=o, early=e if read else np.nan,
                                     late=late if read else np.nan, lab=rng.gamma(2.0, 3.0),
                                     t_early=rng.uniform(0.5, 1.2) if read else np.nan,
                                     t_late=rng.uniform(2.0, 2.9) if read else np.nan,
                                     repeats_read=3 if read else 0, pair_read=read, stage=stage))
    p = tmp_path / 'window_tables.csv'
    pd.DataFrame(rows).to_csv(p, index=False)
    return p, dict(zip(GL, prof)), dict(zip(GL, prof_orn))


def _pairs(tmp_path, **kw):
    p, prof, prof_orn = _tables(tmp_path, **kw)
    t = E205.read_exact(p)
    return M.read_pairs(M.STAGE, GL, t), M.read_pairs(M.STAGE_BESIDE, GL, t), prof, prof_orn


# ---------------------------------------------------------------------------
# the pairs

def test_read_pairs_are_the_read_pairs_of_each_stage_and_the_tables_sha256_is_checked(tmp_path):
    p, _, _ = _tables(tmp_path)
    t = E205.read_exact(p)
    for stage, n in ((M.STAGE, 7), (M.STAGE_BESIDE, 8)):
        x = M.read_pairs(stage, GL, t)
        want = t[(t.stage == stage) & t.pair_read]
        assert len(x) == len(want) and x.fly.nunique() == n
        m = x.merge(want, on=['fly', 'unit', 'odor'], suffixes=('', '_t'))
        assert len(m) == len(x)
        assert (m.early == m.early_t).all() and (m.late == m.late_t).all() and (m.t_early == m.t_early_t).all()
    # only the glomeruli asked
    assert set(M.read_pairs(M.STAGE, GL[:3], t).unit) == set(GL[:3])
    sha = M.check_tables(p, expected=M._P()._sha256_file(p))
    with pytest.raises(ValueError):
        M.check_tables(p, expected='0' * 64)
    with pytest.raises(ValueError):
        M.read_tables(p)                          # not the tables of record
    assert M.read_tables(p, expected=sha)[1] == sha


# ---------------------------------------------------------------------------
# the rule, the profile, the deals, "returns"

def test_the_line_and_the_profile_shrunk_by_n_over_n_plus_5(tmp_path):
    d, _, prof, _ = _pairs(tmp_path, noise=0.0)
    # with no noise each glomerulus's residual is its profile less the line's own offset
    R = M.fit_rule(d)
    assert R.kind == 'line' and np.isfinite(R.a) and np.isfinite(R.b)
    p = M.profile(d, GL + ['NONE'])
    assert p['NONE'] == 0.0 and p.attrs['n']['NONE'] == 0
    r = pd.Series(M.residuals(d, R)).groupby(d.unit.to_numpy()).mean()
    n = d.groupby('unit').size()
    for g in GL:
        assert p[g] == pytest.approx(r[g] * n[g] / (n[g] + 5.0), abs=1e-12)
    # the profile follows the planted one
    assert np.corrcoef([p[g] for g in GL], [prof[g] for g in GL])[0, 1] > 0.99
    # the line by least squares: late = a early - b on a planted exact line
    q = pd.DataFrame(dict(early=[1.0, 2.0, 3.0, 4.0], late=[0.3, 1.1, 1.9, 2.7], t_early=1.0, unit='G0'))
    L = M.fit_rule(q)
    assert L.a == pytest.approx(0.8) and L.b == pytest.approx(0.5)


def test_the_curved_and_sample_time_rules():
    rng = np.random.default_rng(2)
    e = rng.gamma(2.0, 3.0, 400)
    t = rng.uniform(0.5, 1.2, 400)
    q = pd.DataFrame(dict(early=e, t_early=t, unit='G0', late=0.01 * e ** 3 - 0.2 * e + 1.0))
    c = M.fit_rule(q, 'cubic')
    assert np.allclose(c(q), q.late, atol=1e-8) and len(c.coef) == M.CUBIC_DEGREE + 1
    q2 = q.assign(late=0.8 * e - 0.5 + 0.7 * (t - t.mean()) * e)
    tm = M.fit_rule(q2, 'time')
    assert tm.t_center == pytest.approx(t.mean()) and np.allclose(tm(q2), q2.late, atol=1e-8)
    assert M.design(q2, 'time', tm.t_center).shape == (400, 7)
    with pytest.raises(ValueError):
        M.design(q2, 'quartic')


def test_deals_are_seeded_permutations():
    a = M.deals(28, 50, np.random.default_rng([1, 2]))
    b = M.deals(28, 50, np.random.default_rng([1, 2]))
    assert a.shape == (50, 28) and np.array_equal(a, b)
    assert all(sorted(r) == list(range(28)) for r in a)
    assert not np.array_equal(a, M.deals(28, 50, np.random.default_rng([1, 3])))


def test_the_four_ways_and_the_four_beside():
    p = pd.DataFrame(dict(fly=['f1', 'f1', 'f2', 'f2'], odor=['2h', 'IaA', '2h', 'IaA']))
    m = M.way_masks(p, dict(fit=['f1'], held=['f2']), dict(A=['2h'], B=['IaA']))
    assert set(m) == set(M.WAYS + M.WAYS_BESIDE)
    assert m['fit_to_held'][0].tolist() == [True, True, False, False]
    assert m['A_to_B'][1].tolist() == [False, True, False, True]
    assert m['fit_A_to_held_B'][0].tolist() == [True, False, False, False]
    assert m['fit_A_to_held_B'][1].tolist() == [False, False, False, True]
    for w in M.WAYS + M.WAYS_BESIDE:
        assert not (m[w][0] & m[w][1]).any()


def test_a_planted_profile_returns_four_ways_and_none_does_not(tmp_path):
    d, _, _, _ = _pairs(tmp_path, prof_sd=1.5)
    fh = M.fly_halves_of(d)
    oh = E205.odor_halves(ODORS)
    r = M.ways_read(d, fh, oh, GL, 0, n_deals=500)
    assert r['returns'] and r['n_returned'] == 4
    for w in M.WAYS:
        v = r['ways'][w]
        assert v['rms_profile'] < v['rms_rule'] and v['rms_profile'] < v['deals_p5'] and v['n_deals'] == 500
        assert v['n_train'] + v['n_test'] == len(d)
    # the same seed gives the same deals and the same reading
    assert M.ways_read(d, fh, oh, GL, 0, n_deals=500)['ways']['A_to_B'] == r['ways']['A_to_B']
    d0, _, _, _ = _pairs(tmp_path, prof_sd=0.0, seed=4)
    r0 = M.ways_read(d0, M.fly_halves_of(d0), oh, GL, 0, n_deals=500)
    assert not r0['returns']


def test_the_share_and_its_null_within_fly(tmp_path):
    d, _, _, _ = _pairs(tmp_path, prof_sd=1.5)
    s = M.glomerulus_share(d)
    null = M.share_null(d, 100, np.random.default_rng(0))
    assert 0 < s < 1 and len(null) == 100 and s > np.percentile(null, 95)
    # the null with every label kept is the share itself
    assert M.glomerulus_share(d, labels=d.unit.to_numpy()) == pytest.approx(s, abs=1e-15)
    # a fly's labels are dealt among its own glomeruli: one fly with one glomerulus each keeps the share
    q = pd.DataFrame(dict(fly=['a'] * 4 + ['b'] * 4, unit=['G0'] * 4 + ['G1'] * 4, early=[1.0, 2, 3, 4] * 2,
                          late=[1.0, 2.5, 2.0, 4.1, 0.5, 2.0, 3.5, 3.0], t_early=1.0))
    assert np.allclose(M.share_null(q, 10, np.random.default_rng(0)), M.glomerulus_share(q))


def test_split_rho_counts_every_split(tmp_path):
    d, o, _, _ = _pairs(tmp_path, prof_sd=1.5)
    sd, so = M.split_rho(d), M.split_rho(o)
    assert sd['n_splits'] == 35 and so['n_splits'] == 70
    assert sd['min'] <= sd['median'] <= sd['max'] and sd['median'] > 0.5


def test_the_stages_agreement_on_planted_stages(tmp_path):
    d, o, _, _ = _pairs(tmp_path, prof_sd=1.5)
    a = M.stage_agreement(d, o, GL, 30, np.random.default_rng(0))
    assert a['r'] > 0.6 and a['n_glomeruli'] == 10 and a['resamples']['n'] == 30
    assert a['resamples']['lo'] <= a['resamples']['median'] <= a['resamples']['hi']
    assert 0 < a['variance_share'] <= 1 and np.isfinite(a['r_profiles'])
    assert M.stage_agreement(d, o, GL, 30, np.random.default_rng(0)) == a


def test_the_planted_control_returns_a_plant_and_rarely_without(tmp_path):
    d, _, _, _ = _pairs(tmp_path, prof_sd=1.5)
    fh, oh = M.fly_halves_of(d), E205.odor_halves(ODORS)
    sc = M.planted_scales(0.2, 0.05)
    assert sc['found'] == 1.0 and sc['beyond_null'] == pytest.approx(np.sqrt(0.75))
    pc = M.planted_control(d, fh, oh, GL, sc, n_plants=6, n_deals=200)
    assert set(pc['by_plant']) == {'nothing', 'found', 'beyond_null'}
    assert pc['all_four_share'] == 1.0 and pc['false_all_four_share'] == 0.0
    assert pc['by_plant']['nothing']['share_median'] < pc['by_plant']['found']['share_median']
    # residuals dealt within fly: each fly keeps its own residuals
    perm = M.within_fly_permutation(d, np.random.default_rng(0))
    assert sorted(perm) == list(range(len(d)))
    assert (d.fly.to_numpy()[perm] == d.fly.to_numpy()).all()


def test_step0s_stop_rules():
    assert M.step0_letter(False, True)['letter'] == 'z'
    assert M.step0_letter(True, False)['letter'] == 'd'
    assert M.step0_letter(None, False)['letter'] == 'd'
    ok = M.step0_letter(True, True)
    assert ok['letter'] is None and ok['step1']
    assert M.step0_letter(None, True)['step1'] is False


def _small(monkeypatch):
    for k, v in (('N_DEALS', 200), ('N_SHARE_NULL', 50), ('N_RESAMPLES', 20), ('N_PLANTS', 3)):
        monkeypatch.setattr(M, k, v)


def test_step0_end_to_end_on_planted_tables(tmp_path, monkeypatch):
    p, _, _ = _tables(tmp_path)
    _small(monkeypatch)
    monkeypatch.setitem(M.DIRS, 'windows', p)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'out')
    monkeypatch.setattr(M, 'WINDOW_TABLES_SHA256', M._P()._sha256_file(p))
    monkeypatch.setattr(M, 'shared28', lambda: list(GL))
    rec = M.part_step0(log=lambda *a: None, identities=False)
    assert rec['letter']['letter'] is None and rec['stages'][M.STAGE]['returns']
    assert set(rec['stages']) == set(M.STAGES) and rec['agreement']['resamples']['n'] == 20
    for s in M.STAGES:
        assert set(rec['stages'][s]['rules']) == set(M.RULES)
        assert len(rec['stages'][s]['glomeruli']) == len(GL)
    assert rec['controls']['planted']['n_plants'] == 3
    assert all('match' in q for q in rec['quoted_checks'])
    saved = json.loads((tmp_path / 'out' / M.STEP0_NAME).read_text())
    assert saved['letter'] == rec['letter'] and 'queue_commit' in saved
    t = pd.read_csv(tmp_path / 'out' / M.STEP0_GLOMERULI_NAME)
    assert len(t) == 2 * len(GL) and set(t.stage) == set(M.STAGES)
    # refused once step 1 has written
    (tmp_path / 'out' / 'step1.json').write_text('{}')
    with pytest.raises(PermissionError):
        M.part_step0(log=lambda *a: None, identities=False)


# ---------------------------------------------------------------------------
# the port with sizes per glomerulus

def _stage(n_gl=6, dt=0.002, seed=0, odors=('eb', 'ms')):
    rng = np.random.default_rng(seed)
    gl = [f'G{i}' for i in range(n_gl)]
    sp = AL.StageParams(pre_start=-1.0, start=-0.5, end=3.25, stim_end=3.0, dt=dt)
    d = rng.uniform(10, 150, (n_gl, len(odors)))
    d[0] = 0.0
    return AL.PNStage(pd.DataFrame(d, index=gl, columns=list(odors)), pd.Series(rng.uniform(3, 12, n_gl), index=gl),
                      sp)


AL_X = dict(name='fitted', pn_kws=dict(pn_inhadd=1017.3, pn_inhsc=598.85), term=1017.3)


def test_equal_sizes_are_e205s_term_bit_for_bit_and_sizes_0_no_term():
    st = _stage()
    G = len(st.glomeruli)
    for kind, s in (('rise', 7.8125), ('build', 0.27)):
        for tau in M.TAUS_S:
            mine, tm = M.sized_traces(st, AL_X, M.SizedTerm(kind, tau, (s,) * G))
            theirs, tt = E205.term_traces(st, AL_X, E205.Term(kind, tau, sub=s))
            assert np.array_equal(mine, theirs) and np.array_equal(tm, tt), (kind, tau)
            zero, _ = M.sized_traces(st, AL_X, M.SizedTerm(kind, tau, (0.0,) * G))
            none, _ = E205.term_traces(st, AL_X, E205.NO_TERM)
            assert np.array_equal(zero, none)
    # an E205 Term is E205's
    a, _ = M.sized_traces(st, AL_X, E205.Term('rise', 1.0, sub=3.0))
    b, _ = E205.term_traces(st, AL_X, E205.Term('rise', 1.0, sub=3.0))
    assert np.array_equal(a, b)


def test_a_larger_size_lowers_only_its_own_glomerulus():
    st = _stage()
    G = len(st.glomeruli)
    t = AL.step_times(st.sp)
    late = (t >= 2.0) & (t <= 3.0)
    base, _ = M.sized_traces(st, AL_X, M.SizedTerm('rise', 1.0, (5.0,) * G))
    sizes = [5.0] * G
    sizes[3] = 20.0
    x, _ = M.sized_traces(st, AL_X, M.SizedTerm('rise', 1.0, tuple(sizes)))
    assert (x[:, 3, late].mean(axis=-1) < base[:, 3, late].mean(axis=-1)).all()
    others = [g for g in range(G) if g != 3]
    assert np.array_equal(x[:, others], base[:, others])
    with pytest.raises(ValueError):
        M.sized_traces(st, AL_X, M.SizedTerm('rise', 1.0, (5.0,) * (G - 1)))
    with pytest.raises(ValueError):
        M.sized_traces(st, AL_X, M.SizedTerm('rise', 1.0, (-1.0,) + (5.0,) * (G - 1)))
    with pytest.raises(ValueError):
        M.sized_traces(st, AL_X, M.SizedTerm('adapt', 1.0, (5.0,) * G))


def test_the_sized_drive_is_e205s_products():
    x = np.arange(12.0).reshape(2, 6) / 7.0
    d = 1.0 * M.SizedDrive(x, [3.0, 3.0, 3.0])
    assert np.array_equal(d[:, 2:3], np.broadcast_to(3.0 * x[:, 2:3], (2, 3)))
    assert np.array_equal((2.0 * M.SizedDrive(x, [1.0, 2.0]))[:, 0:1], x[:, 0:1] * np.array([[2.0, 4.0]]))


def test_sizes_vector():
    prof = {'G0': -1.0, 'G1': 0.5}
    v = M.sizes_vector(2.0, 1.5, prof, ['G0', 'G1', 'X'])
    assert v == (0.5, 2.75, 2.0)
    assert M.sizes_vector(2.0, 3.0, prof, ['G0']) == (0.0,)                  # not under 0
    assert M.sizes_vector(2.0, 0.0, prof, ['G0', 'G1', 'X']) == (2.0, 2.0, 2.0)
    assert M.one_size('rise', 1.0, 2.0, ['a', 'b']).sizes == (2.0, 2.0)


# ---------------------------------------------------------------------------
# the cell identity on a planted stage

def _fw(tmp_path, units=GL[:5]):
    p, _, _ = _tables(tmp_path)
    return E205.flies_windows(p, glomeruli=list(units))


def _targets():
    h = E205.HalfTargets(kept_fit=0.8, index_fit=1.5, kept_interval=(0.7, 0.9), index_interval=(1.2, 1.8),
                         fit_index_ok=True, interval_ok=True)
    return E205.Targets(kept_fit=0.81, index_fit=1.57, kept_interval=(0.74, 0.85), index_interval=(1.29, 1.69),
                        halves=dict(A=h, B=h))


def _ctx(tmp_path):
    st = _stage(n_gl=6, odors=tuple(ODORS))
    st.glomeruli = list(GL[:5]) + ['X']
    st.delta.index = st.glomeruli
    fw = _fw(tmp_path)
    return SimpleNamespace(stage=st, als={'fitted': AL_X}, fw=fw, keep=list(GL[:5]), sd=dict(early=1.0, late=1.0),
                           halves=M._E196().stage_halves(sorted(fw)), oh=E205.odor_halves(ODORS), flies=None, Fm=None,
                           lock134=None, bflies=None)


def _saved_cell(ctx, s=4.0, sA=3.5, sB=4.5):
    """E205's record of the cell fitted_rise_tau1 as E205's own reader makes it."""
    dr = E205.DendriteRead(ctx.stage, AL_X, ctx.fw, ctx.keep, ctx.sd)
    plan = E205.odor_way_plan(_targets())
    held = dr(E205.Term('rise', 1.0, sub=s), ctx.halves['held'], None, True)
    odors = {}
    for w, p in plan.items():
        sz = sA if w == 'A_to_B' else sB
        odors[w] = dict(sizes=dict(sub=sz), read=dr(E205.Term('rise', 1.0, sub=sz), ctx.halves['held'],
                                                    ctx.oh[p['read_on']], p['index_asked']))
    cell = dict(dendrite_error=0.96, boutons={w: dict(ratio=0.9, index=0.9, status='read') for w in WIRINGS})
    rec = dict(lock_sha256=M.E205_LOCK_SHA256, result=dict(sized=dict(sub=s, gain=0.0), held=held, odors=odors,
                                                           plan=plan, **cell))
    return json.loads(json.dumps(M._P()._jsonable(rec))), cell


def test_the_cell_identity_holds_on_e205s_own_reading_and_fails_on_a_changed_value(tmp_path, monkeypatch):
    ctx = _ctx(tmp_path)
    rec, cell = _saved_cell(ctx)
    monkeypatch.setattr(M, 'e205_cell', lambda key: rec)
    monkeypatch.setattr(M, 'read_cell_sized', lambda *a, **k: dict(cell))
    r = M.cell_identity(ctx, 'fitted_rise_tau1', log=lambda *a: None)
    assert r['holds'] and r['n_unequal'] == 0 and r['traces']['traces_equal'] and r['max_abs_diff'] == 0.0
    assert set(r['by_part']) == {'held', 'A_to_B', 'B_to_A', 'cell'} and r['s'] == 4.0
    bad = json.loads(json.dumps(rec))
    bad['result']['held']['kept_draws'][3] += 1e-15
    monkeypatch.setattr(M, 'e205_cell', lambda key: bad)
    r2 = M.cell_identity(ctx, 'fitted_rise_tau1', log=lambda *a: None, traces_beside=False)
    assert not r2['holds'] and r2['n_unequal'] == 1


# ---------------------------------------------------------------------------
# step 1's pieces

def test_the_change_error_on_planted_samples():
    fw = {'f': dict(units=['a', 'b', 'c'], odors=ODORS, early=np.ones((3, 17)), late=np.full((3, 17), 3.0))}
    s = {'f': dict(units=['a', 'c'], ui=[0, 2], n=np.full((2, 17), 2), early=np.zeros((2, 17)),
                   late=np.full((2, 17), 1.0))}
    assert M.change_error(s, fw, ['f']) == pytest.approx(1.0)               # model's change 1, the flies' 2
    s['f']['late'][0, :8] = 3.0
    s['f']['n'][1] = 0
    e = M.change_error(s, fw, ['f'], odors=ODORS[8:])
    assert e == pytest.approx(1.0)
    assert M.change_error(s, fw, ['f'], odors=ODORS[:8]) == pytest.approx(1.0)


def test_beta_bounds_and_the_solve():
    assert M.beta_bounds(2.0, {'a': -0.5, 'b': 0.25}) == (-8.0, 8.0)
    assert M.beta_bounds(0.0, {'a': 1.0}) == (0.0, 0.0) and M.beta_bounds(2.0, {'a': 0.0}) == (0.0, 0.0)
    calls = []

    def err(b):
        calls.append(b)
        return (b + 2.7) ** 2 + 1.0

    r = M.solve_beta(err, (-8.0, 8.0))
    assert r['beta'] == pytest.approx(-2.7, abs=16 * 1e-3) and r['err'] <= r['err_at_0'] and not r['at_bound']
    assert r['n_evals'] == len(set(calls)) and r['n_evals'] < 40
    edge = M.solve_beta(lambda b: -b, (-1.0, 1.0))
    assert edge['beta'] == pytest.approx(1.0) and edge['at_bound']
    flat = M.solve_beta(lambda b: 1.0, (-1.0, 1.0))
    assert flat['beta'] == 0.0                                               # ties: the smallest |beta|
    assert M.solve_beta(err, (0.0, 0.0))['beta'] == 0.0
    nan = M.solve_beta(lambda b: np.nan if b < 0 else b, (-1.0, 1.0))
    assert nan['beta'] == 0.0


def test_the_profile_adds():
    deals = [2.0] * 19 + [1.0]
    a = M.profile_adds(1.5, 1.8, deals)
    assert a['adds'] and a['deals_beaten'] == 19 and a['under_one_size']
    assert not M.profile_adds(1.5, 1.4, deals)['adds']                       # not under the one-size cell
    assert not M.profile_adds(1.5, 1.8, [2.0] * 18 + [1.0, 1.5])['adds']     # 18 beaten; a tie is not beaten
    assert not M.profile_adds(1.5, 1.8, [2.0] * 18 + [None, np.nan])['adds']


def test_the_letter():
    c = lambda p, a, t=False, w=False: dict(passes=p, adds=dict(adds=a), terminals=dict(passes=t, as_well=w))
    assert M.step1_letter(False, True, {})['letter'] == 'z'
    assert M.step1_letter(True, False, {'fitted_rise_tau1': c(True, True)})['letter'] == 'd'
    assert M.step1_letter(True, True, {'fitted_rise_tau1': c(False, True)})['letter'] == 'c'
    b = M.step1_letter(True, True, {'fitted_rise_tau1': c(True, False), 'a3141_rise_tau1': c(False, True)})
    assert b['letter'] == 'b' and b['passing'] == ['fitted_rise_tau1']
    a = M.step1_letter(True, True, {'fitted_rise_tau1': c(True, False), 'a3141_rise_tau1': c(True, True)})
    assert a['letter'] == 'a' and not a['at_fitted'] and a['where'] == 'at the cell at 3141 only'
    a2 = M.step1_letter(True, True, {'fitted_build_tau3': c(True, True, True, True)})
    assert a2['at_fitted'] and a2['e']['terminals_pass'] == ['fitted_build_tau3']
    assert a2['e']['terminals_as_well'] == ['fitted_build_tau3']


def test_cell_keys_profiles_and_deals(tmp_path):
    assert M.cell_keys() == ['fitted_rise_tau1', 'fitted_rise_tau3', 'fitted_build_tau1', 'fitted_build_tau3',
                             'a3141_rise_tau1', 'a3141_rise_tau3', 'a3141_build_tau1', 'a3141_build_tau3']
    d, o, _, _ = _pairs(tmp_path)
    fh, oh = M.fly_halves_of(d), E205.odor_halves(ODORS)
    pr = M.cell_profiles(d, o, fh['fit'], oh, GL)
    assert set(pr) == {'all', 'A', 'B'} and set(pr['all']) == set(M.PROFILES)
    fit = d[d.fly.isin(fh['fit'])]
    assert pr['all']['dendrites'] == M.profile(fit, GL).to_dict()
    assert pr['A']['terminals'] == M.profile(o[o.odor.isin(oh['A'])], GL).to_dict()
    perms = M.cell_deals(GL)
    assert perms.shape == (20, len(GL)) and np.array_equal(perms, M.cell_deals(GL))
    dl = M.dealt(pr['all']['dendrites'], GL, perms[0])
    assert sorted(dl.values()) == sorted(pr['all']['dendrites'].values())


def test_a_cell_classified_on_planted_readers(tmp_path):
    rng = np.random.default_rng(5)
    t = np.round(-2.0 + np.arange(701) * 0.01, 9)
    model_gl = list(GL[:5]) + ['X']
    st = SimpleNamespace(glomeruli=model_gl, odors=list(ODORS))
    amp = rng.gamma(2.0, 20.0, size=(len(ODORS), len(model_gl)))

    def traces(stage, al, term):
        s = np.asarray(term.sizes, dtype=float)
        x = np.zeros((len(ODORS), len(model_gl), len(t)))
        on = t >= 0
        x[:, :, on] = amp[:, :, None] / (1.0 + 0.05 * s[None, :, None] * t[on][None, None, :])
        return x + 5.0, t

    fw = _fw(tmp_path)
    halves = M._E196().stage_halves(sorted(fw))
    oh = E205.odor_halves(ODORS)
    dr = E205.DendriteRead(st, dict(name='x'), fw, list(GL[:5]), dict(early=0.5, late=0.5), traces=traces)
    calls = []

    def read(tm, flies=None, odors=None, index=True):
        calls.append((tm.label, tuple(flies or ()), tuple(odors) if odors else None, index))
        return dr(tm, flies, odors, index)

    d, o, _, _ = _pairs(tmp_path)
    keep = list(GL[:5])
    d, o = d[d.unit.isin(keep)], o[o.unit.isin(keep)]
    profs = M.cell_profiles(d, o, halves['fit'], oh, keep)
    own = dict(boutons={w: dict(ratio=0.93, index=0.9, status='read') for w in WIRINGS}, dendrite_error=1.0)
    cell = lambda tm: dict(dendrite_error=1.05, boutons={w: dict(ratio=0.78, index=1.1, status='read')
                                                          for w in WIRINGS})
    perms = M.cell_deals(keep)
    r = M.classify_sized_cell(read, dr.samples, cell, 'rise', 1.0, 4.0, {'A_to_B': 3.5, 'B_to_A': 4.5}, profs, perms,
                              keep, model_gl, _targets(), own, fw, halves, oh, log=lambda *a: None)
    for name in M.PROFILES:
        p = r['profiles'][name]
        lo, hi = p['beta']['bounds']
        assert lo == -hi and lo <= p['beta']['beta'] <= hi and p['beta']['err'] <= p['beta']['err_at_0']
        assert set(p['odors']) == {'A_to_B', 'B_to_A'} and set(p['passes']['parts']) == {'held', 'odors', 'boutons',
                                                                                          'dendrites'}
        assert p['sizes'][-1] == 4.0                                       # X, outside the 28, takes s
    assert len(r['deals']) == 20 and all(np.isfinite(x['err_held']) for x in r['deals'])
    assert r['adds']['n_deals'] == 20 and isinstance(r['passes'], bool) and 'as_well' in r['terminals']
    # the held-out half read on its flies, each odor way on the other half's odors
    assert ('dendrites', tuple(halves['held']), None, True) in calls
    assert any(c[0] == 'dendrites_A' and c[1] == tuple(halves['held']) and c[2] == tuple(oh['B']) for c in calls)
    assert any(c[0] == 'terminals_B' and c[2] == tuple(oh['A']) for c in calls)


# ---------------------------------------------------------------------------
# the lock, its refusals, the open points, the definitions, the kernel guard

def test_the_draft_lock_and_its_refusals(tmp_path, monkeypatch):
    p, _, _ = _tables(tmp_path)
    _small(monkeypatch)
    out = tmp_path / 'out'
    monkeypatch.setitem(M.DIRS, 'windows', p)
    monkeypatch.setitem(M.DIRS, 'results', out)
    monkeypatch.setattr(M, 'WINDOW_TABLES_SHA256', M._P()._sha256_file(p))
    monkeypatch.setattr(M, 'shared28', lambda: list(GL))
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E206_lock.json')
    monkeypatch.setattr(M, 'rests_on', lambda: {'window_tables': p})
    cellrec = dict(result=dict(sized=dict(sub=1.0), odors={'A_to_B': dict(sizes=dict(sub=1.1)),
                                                           'B_to_A': dict(sizes=dict(sub=0.9))}))
    monkeypatch.setattr(M, 'e205_cell', lambda key: cellrec)
    with pytest.raises(FileNotFoundError):
        M.part_lock(log=lambda *a: None)                                    # step 0 first
    M.part_step0(log=lambda *a: None, identities=False)
    rec = M.part_lock(log=lambda *a: None)
    assert M.LOCK_COPY.read_bytes() == (out / M.LOCK_DRAFT_NAME).read_bytes()
    lock = json.loads(M.LOCK_COPY.read_text())
    assert lock['status'] == 'draft' and lock['sha256'] == rec['sha256'] == M._P()._lock_sha(lock)
    assert lock['cells'] == M.cell_keys() and len(lock['cell_deals']) == 20
    assert lock['e205_sizes']['fitted_rise_tau1'] == dict(s=1.0, ways={'A_to_B': 1.1, 'B_to_A': 0.9})
    assert [q['id'] for q in lock['open_points']] == [q['id'] for q in M.OPEN_POINTS]
    assert lock['outcome_order'] == ['z', 'd', 'c', 'b', 'a'] and lock['chances']['c'] == '7 in 10'
    assert lock['step0']['letter']['letter'] is None
    why = M.final_not_ready(lock)
    assert 'open points not ruled' in why and any('identities' in w for w in why)
    with pytest.raises(PermissionError):
        M.lock_record(log=lambda *a: None, status='final')
    with pytest.raises(PermissionError, match='draft'):
        M.require_lock_final()
    with pytest.raises(PermissionError):
        M.part_step1(log=lambda *a: None)
    # the draft is not rewritten once step 1 has written, nor once the committed lock is final
    (out / 'step1_cells').mkdir()
    with pytest.raises(PermissionError):
        M.part_lock(log=lambda *a: None)
    (out / 'step1_cells').rmdir()
    M.LOCK_COPY.write_text(json.dumps(dict(lock, status='final')))
    with pytest.raises(RuntimeError):
        M.part_lock(log=lambda *a: None)


def test_require_lock_final_without_a_lock(tmp_path, monkeypatch):
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'none.json')
    with pytest.raises(PermissionError, match='no lock'):
        M.require_lock_final()


def test_the_open_points_each_name_options_a_draft_and_a_recommendation():
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids))
    for p in M.OPEN_POINTS:
        letters = [o['option'].split(':')[0] for o in p['options']]
        assert p['draft'] in letters and p['recommendation'] in letters and len(letters) >= 2, p['id']
    for need in ('beta_rule', 'beta_bounds', 'min_pairs', 'odor_halves', 'exact', 'planted', 'letter_b_a'):
        assert need in ids


def test_the_definitions_are_the_entrys():
    assert M.SHRINK_K == 5.0 and M.N_DEALS == 2000 and M.DEAL_PERCENTILE == 5.0 and M.N_RESAMPLES == 1000
    assert M.N_CELL_DEALS == 20 and M.MIN_DEALS_BEATEN == 19 and M.STAGES == ('pn_dendrite', 'orn')
    assert M.OUTCOME_ORDER == ('z', 'd', 'c', 'b', 'a') and M.OUTCOMES_BESIDE == ('e',)
    assert M.CHANCES == {'z': '1 in 20', 'd': '1 in 10', 'c': '7 in 10', 'b': '1 in 20', 'a': '1 in 10',
                         'a_fitted': '1 in 15'}
    assert M.WINDOW_TABLES_SHA256 == '5f530435c480701067be13ed657c78723da6aa493ddafcaaf848f331e522f6b3'
    assert M.E205_LOCK_SHA256 == 'c54b06e25b2f6747aecc5cfac1d2ce69ea58d931420953ec87621bd87cf0eca0'
    d = M.definitions()
    assert d['returns']['n_deals'] == 2000 and d['cells']['keys'] == M.cell_keys()
    assert len(M.WAYS) == 4 and len(M.WAYS_BESIDE) == 4


def test_the_kernel_guard_refuses_avx512(tmp_path, monkeypatch):
    monkeypatch.setattr(E205, 'numpy_kernels', lambda: dict(AVX512))
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    for f in (lambda: M.part_step0(log=lambda *a: None, identities=False), lambda: M.part_lock(log=lambda *a: None),
              lambda: M.part_step1(log=lambda *a: None), lambda: M.part_step1_letter(log=lambda *a: None)):
        with pytest.raises(E205.KernelsRefused):
            f()
