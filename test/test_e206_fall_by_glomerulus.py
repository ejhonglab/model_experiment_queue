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


def _c(p, a, t=False, w=False, beaten=19, place=2):
    return dict(passes=p, adds=dict(adds=a, deals_beaten=beaten, place=place, under_one_size=a),
                terminals=dict(passes=t, as_well=w, under_one_size=w, deals_under=3))


def test_the_letter_by_antennal_lobe():
    c = _c
    z = M.step1_letter(False, True, {'fitted_rise_tau1': c(True, True)})
    assert z['letter'] == 'z' and z['in_no_class'] == ['fitted_rise_tau1']
    assert M.step1_letter(True, False, {'fitted_rise_tau1': c(True, True)})['letter'] == 'd'
    none = M.step1_letter(True, True, {k: c(False, True) for k in M.cell_keys()})
    assert none['letter'] == 'c' and none['lobes']['fitted']['reading'] is None and none['passing'] == []
    assert not none['r25']['owed']
    # a mixed lobe gives (b): one passing cell adds, one does not, at the fitted antennal lobe
    mixed = M.step1_letter(True, True, {'fitted_rise_tau1': c(True, True), 'fitted_rise_tau3': c(True, False),
                                        'a3141_rise_tau1': c(True, True), 'a3141_build_tau1': c(False, False)})
    assert mixed['letter'] == 'b' and mixed['lobe'] == 'fitted' and mixed['where'] == 'at the fitted antennal lobe'
    assert mixed['lobes']['fitted']['not_adding'] == ['fitted_rise_tau3'] and mixed['closes'] == M.CLOSES['b']
    assert mixed['other_lobe'] == dict(lobe='a3141', reading='a')
    assert [p['cell'] for p in mixed['passing']] == ['a3141_rise_tau1', 'fitted_rise_tau1', 'fitted_rise_tau3']
    assert mixed['cells']['a3141_build_tau1']['adds'] is False and mixed['cells']['fitted_rise_tau1']['place'] == 2
    assert mixed['r25']['owed'] and set(mixed['r25']['cells']) == {'a3141_rise_tau1', 'fitted_rise_tau1',
                                                                   'fitted_rise_tau3'}
    # (a) at the fitted antennal lobe where every passing cell there adds, whatever 3141 reads
    a = M.step1_letter(True, True, {'fitted_build_tau3': c(True, True, True, True), 'fitted_rise_tau1': c(False, False),
                                    'a3141_rise_tau1': c(True, False)})
    assert a['letter'] == 'a' and a['at_fitted'] and a['where'] == 'at the fitted antennal lobe'
    assert a['closes'] == M.CLOSES['a_fitted'] and a['other_lobe']['reading'] == 'b'
    assert a['e']['terminals_pass'] == ['fitted_build_tau3'] and a['e']['terminals_as_well'] == ['fitted_build_tau3']
    assert a['e']['terminals_deals_under']['fitted_build_tau3'] == 3
    # no cell passes at the fitted antennal lobe: 3141 gives the letter
    a3 = M.step1_letter(True, True, {'fitted_rise_tau1': c(False, True), 'a3141_rise_tau1': c(True, True)})
    assert a3['letter'] == 'a' and not a3['at_fitted'] and a3['where'] == 'at 3141 only'
    assert a3['closes'] == M.CLOSES['a_3141'] and a3['other_lobe']['reading'] is None
    b3 = M.step1_letter(True, True, {'a3141_rise_tau1': c(True, True), 'a3141_rise_tau3': c(True, False)},
                        dict(r11=dict(r_fit=0.8, r_held=0.35)))
    assert b3['letter'] == 'b' and b3['lobe'] == 'a3141' and b3['where'] == 'at the cell at 3141'
    assert b3['e']['r11'] == dict(r_fit=0.8, r_held=0.35)


def test_r25_is_defined_and_not_coded():
    with pytest.raises(NotImplementedError):
        M.deals_on_four_tests()
    assert 'R25' in M.deals_on_four_tests.__doc__ and 'R25' in M.definitions()['deals_on_tests']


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
    assert r['beta_rule'] == M.BETA_RULE == 'glomerulus_part'
    for name in M.PROFILES:
        p = r['profiles'][name]
        lo, hi = p['beta']['bounds']
        assert lo == -hi and lo <= p['beta']['beta'] <= hi and p['beta']['err'] <= p['beta']['err_at_0']
        assert p['beta']['rule'] == 'glomerulus_part' and p['beta']['target'] == 'dendrites'
        assert p['beta']['distance'] == p['beta']['err'] and p['beta']['distance'] <= p['beta']['distance_at_0']
        assert {'r', 'r_at_0', 'n_pairs', 'n_glomeruli'} <= set(p['beta'])
        assert set(p['odors']) == {'A_to_B', 'B_to_A'} and set(p['passes']['parts']) == {'held', 'odors', 'boutons',
                                                                                          'dendrites'}
        assert p['sizes'][-1] == 4.0                                       # X, outside the 28, takes s
        # R3: the fit half read at the solved beta, flagged against the flies' interval
        assert 'kept' in p['fit'] and isinstance(p['kept_fit_outside'], bool) and p['kept_interval'] == [0.74, 0.85]
        # R22: each odor way's change error on the held-out half's other odors
        assert all(np.isfinite(v['err_other_half']) for v in p['odors'].values())
        # R1 beside: the draft's rule at the all-odor sizing
        bs = p['beside_change_error']
        assert bs['rule'] == 'change_error' and bs['beta']['rule'] == 'change_error' and np.isfinite(bs['err_held'])
    assert set(r['one_size_ways']) == {'A_to_B', 'B_to_A'}
    assert r['one_size_ways']['A_to_B']['s'] == 3.5 and np.isfinite(r['one_size_ways']['B_to_A']['err_other_half'])
    assert len(r['deals']) == 20 and all(np.isfinite(x['err_held']) for x in r['deals'])
    assert all({'distance', 'distance_at_0', 'r', 'r_at_0'} <= set(x) for x in r['deals'])
    assert r['adds']['n_deals'] == 20 and isinstance(r['passes'], bool) and 'as_well' in r['terminals']
    assert r['adds']['place'] == 1 + sum(x['err_held'] <= r['profiles']['dendrites']['err_held'] for x in r['deals'])
    t = r['terminals']
    assert isinstance(t['under_one_size'], bool) and 0 <= t['deals_under'] <= 20 and t['n_deals'] == 20
    assert t['deals_under'] == sum(t['err_held'] < x['err_held'] for x in r['deals'])
    # the held-out half read on its flies, the fit half too (R3), each odor way on the other half's odors
    assert ('dendrites', tuple(halves['held']), None, True) in calls
    assert ('terminals', tuple(halves['fit']), None, True) in calls
    assert any(c[0] == 'dendrites_A' and c[1] == tuple(halves['held']) and c[2] == tuple(oh['B']) for c in calls)
    assert any(c[0] == 'terminals_B' and c[2] == tuple(oh['A']) for c in calls)


# ---------------------------------------------------------------------------
# R1: the model's glomerulus part and its distance to a target, on planted readers whose glomerulus means are linear
# in the sizes

KAPPA = 0.5


def _linear_reader(units, n_fly=4, base=None, seed=3):
    """A planted reader: on every fly every unit reads every odor, at the same early value per odor (a balanced design,
    so a glomerulus offset that sums to 0 over the units leaves the line as it is); the model's late value is
    0.8 early - 0.5 + base_g - KAPPA (size_g - mean size), so that its glomerulus part is base - KAPPA x (sizes less
    their mean), exactly linear in the sizes. Returns (fw, samples(sizes) on the model glomeruli `units` + ['X'])."""
    rng = np.random.default_rng(seed)
    units = list(units)
    base = np.zeros(len(units)) if base is None else np.asarray(base, dtype=float)
    fw, early = {}, {}
    for f in range(n_fly):
        e = np.tile(rng.gamma(2.0, 3.0, len(ODORS)), (len(units), 1))
        name = f'd{f}/1'
        early[name] = e
        fw[name] = dict(units=units, odors=list(ODORS), early=e, late=0.8 * e - 0.5 + rng.normal(0, 1, e.shape),
                        n_read=np.full(e.shape, 3), lab=e)

    def samples(sizes):
        s = np.asarray(sizes, dtype=float)[:len(units)]
        off = base - KAPPA * (s - s.mean())
        return {f: dict(early=e, late=0.8 * e - 0.5 + off[:, None], n=np.full(e.shape, 3), ui=list(range(len(units))),
                        units=units) for f, e in early.items()}
    return fw, samples


def _centered(rng, n):
    v = rng.uniform(-1.0, 1.0, n)
    return v - v.mean()


def test_model_rows_and_the_distance():
    units = GL[:4]
    fw, samples = _linear_reader(units, n_fly=2)
    s = samples([1.0, 2.0, 3.0, 4.0, 9.0])
    s['d0/1']['late'][1, 0] = np.nan
    s['d0/1']['n'][2, :] = 0
    rows = M.model_rows(s, fw, ['d0/1'])
    assert list(rows.columns) == list(M.MODEL_ROW_COLUMNS) and len(rows) == 4 * 17 - 1 - 17
    assert set(rows.unit) == {'G0', 'G1', 'G3'} and set(rows.fly) == {'d0/1'}
    assert len(M.model_rows(s, fw, ['d0/1', 'd1/1'], odors=ODORS[:3])) == (3 * 3 - 1) + 4 * 3
    assert len(M.model_rows(s, fw, ['d0/1'], odors=[])) == 0
    # the part is the glomerulus means about the model's own line: -KAPPA (sizes less their mean)
    allr = M.model_rows(samples([1.0, 2.0, 3.0, 4.0, 9.0]), fw, ['d0/1', 'd1/1'])
    m = M.model_part(allr)
    assert np.allclose(m.reindex(units).to_numpy(), -KAPPA * np.array([-1.5, -0.5, 0.5, 1.5]), atol=1e-9)
    tgt = {'G0': 0.75, 'G1': 0.25, 'G2': -0.25, 'G3': -0.75}
    d = M.part_distance(allr, tgt)
    assert d['distance'] < 1e-9 and d['r'] == pytest.approx(1.0) and d['n_pairs'] == len(allr) and d['n_glomeruli'] == 4
    d2 = M.part_distance(allr, {g: -v for g, v in tgt.items()})
    assert d2['distance'] == pytest.approx(2 * np.sqrt(np.mean(np.array([0.75, 0.25, 0.25, 0.75]) ** 2)))
    assert d2['r'] == pytest.approx(-1.0)
    with pytest.raises(ValueError):
        M.part_distance(allr, {'G0': 1.0})
    assert np.isnan(M.part_distance(allr.iloc[:2], tgt)['distance'])


def test_r1_returns_the_planted_beta():
    rng = np.random.default_rng(11)
    units = GL[:8]
    model_gl = list(units) + ['X']
    p = dict(zip(units, _centered(rng, len(units))))
    base = _centered(rng, len(units))
    fw, samples = _linear_reader(units, base=base)
    flies = sorted(fw)
    s = 4.0
    bounds = M.beta_bounds(s, p)
    for beta_true in (-1.3, 0.6, 2.0):
        # the target: the model's own part at the planted beta (base - KAPPA beta p)
        target = {g: base[i] - KAPPA * beta_true * p[g] for i, g in enumerate(units)}
        r = M.solve_part_beta(lambda b: samples(M.sizes_vector(s, b, p, model_gl)), fw, flies, None, target, bounds)
        tol = 2 * M.BETA_RTOL * (bounds[1] - bounds[0])
        assert r['beta'] == pytest.approx(beta_true, abs=tol) and not r['at_bound'], beta_true
        assert r['distance'] < 1e-2 and r['distance'] <= r['distance_at_0'] and r['rule'] == 'glomerulus_part'
        assert r['r'] > 0.999 and r['n_glomeruli'] == len(units)
        assert r['n_evals'] < 45                                          # about 31 port runs a solve
    # on one odor half alone, the same
    target = {g: base[i] - KAPPA * 1.1 * p[g] for i, g in enumerate(units)}
    r = M.solve_part_beta(lambda b: samples(M.sizes_vector(s, b, p, model_gl)), fw, flies, ODORS[:8], target, bounds)
    assert r['beta'] == pytest.approx(1.1, abs=2 * M.BETA_RTOL * (bounds[1] - bounds[0]))
    assert r['n_pairs'] == len(flies) * len(units) * 8
    # the draft's rule beside solves on the change error instead
    c = M.solve_change_beta(lambda b: samples(M.sizes_vector(s, b, p, model_gl)), fw, flies, None, bounds)
    assert c['rule'] == 'change_error' and c['bounds'] == list(bounds)


def test_deals_and_the_terminals_profile_are_solved_against_their_targets():
    """Deals against their dealt profile, the terminals' profile against the dendrites'; with the planted part
    -KAPPA x (sizes less their mean), sizes s + beta x profile: a profile solved against itself gives beta -1/KAPPA, the
    terminals' q against the dendrites' p gives -(1/KAPPA) <p, q> / <q, q>."""
    rng = np.random.default_rng(12)
    units = GL[:8]
    model_gl = list(units) + ['X']
    fw, samples = _linear_reader(units)
    halves = dict(fit=sorted(fw)[:2], held=sorted(fw)[2:])
    oh = E205.odor_halves(ODORS)
    vec = {k: (_centered(rng, 8), _centered(rng, 8)) for k in ('all', 'A', 'B')}
    profs = {k: dict(dendrites=dict(zip(units, d)), terminals=dict(zip(units, 0.3 * d + t)))
             for k, (d, t) in vec.items()}
    perms = M.cell_deals(units, n=4)
    read = lambda tm, flies=None, odors=None, index=True: dict(kept=0.8, index=1.5)
    cell = lambda tm: dict(dendrite_error=1.05, boutons={w: dict(ratio=0.9, index=0.9, status='read') for w in WIRINGS})
    own = dict(boutons={w: dict(ratio=0.93, index=0.9, status='read') for w in WIRINGS}, dendrite_error=1.0)
    out = M.classify_sized_cell(read, lambda tm: samples(tm.sizes), cell, 'rise', 1.0, 4.0,
                                {'A_to_B': 3.5, 'B_to_A': 4.5}, profs, perms, units, model_gl, _targets(), own, fw,
                                halves, oh, log=lambda *a: None)
    d = out['profiles']['dendrites']
    assert d['beta']['beta'] == pytest.approx(-1 / KAPPA, abs=0.02) and d['beta']['distance'] < 1e-2
    for wk in ('A_to_B', 'B_to_A'):
        assert d['odors'][wk]['beta']['beta'] == pytest.approx(-1 / KAPPA, abs=0.02), wk
    pv, qv = (np.array([profs['all'][n][g] for g in units]) for n in ('dendrites', 'terminals'))
    want = -(1 / KAPPA) * (pv @ qv) / (qv @ qv)
    t = out['profiles']['terminals']
    assert t['beta']['target'] == 'dendrites' and t['beta']['beta'] == pytest.approx(want, abs=0.02)
    assert abs(want - (-1 / KAPPA)) > 0.1                                # not the beta of its own profile
    for wk, (x, _) in (('A_to_B', ('A', 'B')), ('B_to_A', ('B', 'A'))):
        pa, qa = (np.array([profs[x][n][g] for g in units]) for n in ('dendrites', 'terminals'))
        assert t['odors'][wk]['beta']['beta'] == pytest.approx(-(1 / KAPPA) * (pa @ qa) / (qa @ qa), abs=0.02)
    # every deal against its own dealt profile: -1/KAPPA, where against the undealt profile it would be another
    undealt = []
    for x, perm in zip(out['deals'], perms):
        dp = np.array([pv[i] for i in perm])
        assert x['beta'] == pytest.approx(-1 / KAPPA, abs=0.02) and x['distance'] < 1e-2
        undealt.append(-(1 / KAPPA) * (pv @ dp) / (dp @ dp))
    assert max(abs(u + 1 / KAPPA) for u in undealt) > 0.5


def test_r1s_table_and_r11s_two_r_from_the_recordings(tmp_path):
    d, o, _, _ = _pairs(tmp_path, prof_sd=1.5)
    fh, oh = M.fly_halves_of(d), E205.odor_halves(ODORS)
    t = M.r1_table(d, fh, oh, GL)
    assert list(t) == list(M.R1_TABLE_WAYS)
    w = M.ways_read(d, fh, oh, GL, 0, n_deals=50)
    # at coefficient 1 the table is step 0's reading
    assert t['fit_to_held']['lower_pct_at_1'] == pytest.approx(w['ways']['fit_to_held']['lower_pct'], abs=1e-12)
    assert t['fit_A_to_held_B']['lower_pct_at_1'] == pytest.approx(w['beside']['fit_A_to_held_B']['lower_pct'],
                                                                   abs=1e-12)
    # solved in sample the shrunk profile takes a coefficient over 1 (the shrinkage undone)
    assert all(v['coefficient'] > 1.0 for v in t.values())
    fit = d.fly.isin(fh['fit'])
    tr, te = d[fit], d[~fit]
    R = M.fit_rule(tr)
    pv = M.profile(tr, GL).to_numpy()
    gi = M._unit_index(tr, GL)
    c = np.linalg.lstsq(pv[gi][:, None], M.residuals(tr, R), rcond=None)[0][0]
    assert t['fit_to_held']['coefficient'] == pytest.approx(c, rel=1e-10)
    r = M.terminals_against_halves(d, o, fh, GL)
    a = M.stage_agreement(d, o, GL, 5, np.random.default_rng(0))
    assert r['r_all'] == pytest.approx(a['r_profiles'], abs=1e-12)
    po = M.profile(o, GL).to_numpy()
    assert r['r_fit'] == pytest.approx(np.corrcoef(po, M.profile(d[fit], GL).to_numpy())[0, 1])
    assert r['r_held'] == pytest.approx(np.corrcoef(po, M.profile(d[~fit], GL).to_numpy())[0, 1])


def test_the_lock_profiles_and_step_1s_checks_on_them(tmp_path):
    d, o, _, _ = _pairs(tmp_path)
    fh, oh = M.fly_halves_of(d), E205.odor_halves(ODORS)
    sizes = {'fitted_rise_tau1': dict(s=2.0, ways={'A_to_B': 1.5, 'B_to_A': 2.5})}
    blk = M.lock_profiles(d, o, fh, oh, GL, sizes)
    pr = M.cell_profiles(d, o, fh['fit'], oh, GL)
    assert blk['cell_profiles'] == M._json_round(pr) and set(blk['cell_profiles']) == {'all', 'A', 'B'}
    assert blk['max_abs']['all']['dendrites'] == max(abs(v) for v in pr['all']['dendrites'].values())
    b = blk['bounds']['fitted_rise_tau1']
    assert b['all']['terminals'] == list(M.beta_bounds(2.0, pr['all']['terminals']))
    assert b['A']['dendrites'] == list(M.beta_bounds(1.5, pr['A']['dendrites']))
    assert b['B']['dendrites'] == list(M.beta_bounds(2.5, pr['B']['dendrites']))
    lock = dict(profiles=blk, e205_sizes=M._json_round(sizes))
    assert M.check_lock_profiles(lock, pr, fh, oh) == blk['cell_profiles']
    M.check_lock_bounds(lock, 'fitted_rise_tau1', sizes['fitted_rise_tau1'], blk['cell_profiles'])
    bad = json.loads(json.dumps(pr))
    bad['A']['terminals']['G3'] += 1e-15
    with pytest.raises(RuntimeError, match='R23'):
        M.check_lock_profiles(lock, bad, fh, oh)
    with pytest.raises(RuntimeError, match='halves'):
        M.check_lock_profiles(lock, pr, dict(fit=fh['held'], held=fh['fit']), oh)
    with pytest.raises(RuntimeError, match='odor halves'):
        M.check_lock_profiles(lock, pr, fh, dict(A=oh['B'], B=oh['A']))
    with pytest.raises(RuntimeError, match='no profiles'):
        M.check_lock_profiles({}, pr, fh, oh)
    with pytest.raises(RuntimeError, match='sizes'):
        M.check_lock_bounds(lock, 'fitted_rise_tau1', dict(s=2.0, ways={'A_to_B': 1.5, 'B_to_A': 2.6}),
                            blk['cell_profiles'])


# ---------------------------------------------------------------------------
# the rulings

def _note(rulings):
    body = '\n\n'.join(r['ruling'] for r in rulings)
    return f'# E206\n\n## In brief\n\n- x\n\n## The rulings\n\n{body}\n\n---\n\n# report\n\nR1. **not this**\n'


def _planted_rulings():
    out = []
    kinds = {1: 'replaced', 20: 'replaced', 3: 'with an addition', 11: 'with x', 15: 'with y', 21: 'with z',
             22: 'with w'}
    for n, rid in enumerate(M.RULING_IDS, start=1):
        if n > len(M.OPEN_POINTS):
            text = f'R{n}. **New: {rid}.** Text.\n   - **Why:** a line.\n\n     | a | b |\n     |---|---|'
        elif kinds.get(n) == 'replaced':
            text = f'R{n}. **{rid}: replaced.** Text.\n   - a bullet'
        elif n in kinds:
            text = f'R{n}. **{rid}: (a) stands, {kinds[n]}.** Text.'
        else:
            text = f'R{n}. **{rid}: (a) stands.** Why: as written.'
        out.append(dict(ruling=text))
    return out


def test_the_rulings_from_a_planted_note(tmp_path, monkeypatch):
    note = _note(_planted_rulings())
    rs = M.rulings_from_note(note)
    assert [r['number'] for r in rs] == list(range(1, 26)) and [r['id'] for r in rs] == list(M.RULING_IDS)
    assert {k: sum(r['kind'] == k for r in rs) for k in M.RULING_KIND_COUNTS} == M.RULING_KIND_COUNTS
    assert rs[22]['ruling'].endswith('|---|---|') and rs[0]['ruling'] == 'R1. **beta_rule: replaced.** Text.\n   - a bullet'
    with pytest.raises(ValueError):
        M.rulings_from_note(note.replace('R2. **beta_bounds', 'R2. **beta_rule'))
    with pytest.raises(ValueError):
        M.rulings_from_note(note.replace('## The rulings', '## Rulings'))
    # read_rulings on a planted file against the planted note
    p, notep = tmp_path / 'rulings.json', tmp_path / 'note.md'
    notep.write_text(note)
    monkeypatch.setattr(M, 'RULINGS_NOTE_SHA256', M._P()._sha256_file(notep))
    head = M._last_commit_of(M.H.HERE)
    rec = dict(planner=M.RULINGS_PLANNER, provenance=M.RULINGS_PROVENANCE,
               note=dict(path=M.RULINGS_NOTE, sha256=M._P()._sha256_file(notep)),
               rulings=[dict(r, code=None if r['kind'] == M.K_STANDS else head) for r in rs])
    p.write_text(json.dumps(rec))
    assert len(M.read_rulings(p, notep)['rulings']) == 25
    for change, why in ((lambda q: q['rulings'][0].update(code=None), 'naming its commit'),
                        (lambda q: q['rulings'][0].update(code='0' * 40), 'does not contain'),
                        (lambda q: q['rulings'][1].update(ruling=q['rulings'][1]['ruling'] + ' x'), 'verbatim'),
                        (lambda q: q['rulings'].pop(), 'R1 to R25'),
                        (lambda q: q['rulings'][4].update(kind=M.K_NEW), 'kinds'),
                        (lambda q: q.update(provenance='x'), 'provenance'),
                        (lambda q: q['note'].update(sha256='0' * 64), 'sha256')):
        q = json.loads(json.dumps(rec))
        change(q)
        p.write_text(json.dumps(q))
        with pytest.raises(RuntimeError, match=why):
            M.read_rulings(p, notep)
    with pytest.raises(RuntimeError, match='missing'):
        M.read_rulings(tmp_path / 'none.json')


def test_the_committed_rulings():
    if not M.RULINGS_COPY.exists():
        pytest.skip('experiments/E206_rulings.json not written yet')
    r = M.read_rulings(check_note=False)
    by = {x['id']: x for x in r['rulings']}
    assert by['beta_rule']['ruling'].startswith('R1. **beta_rule: replaced.**')
    assert by['letter_b_a']['kind'] == M.K_REPLACED and by['deals_on_tests']['kind'] == M.K_NEW
    assert by['profiles_in_lock']['ruling'].startswith('R23. **New: the profiles are numbers in the final lock.**')
    assert r['provenance'] == '(ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 22:36)'
    assert set(M.RULING_CHOICES) and all(isinstance(v, str) and v for v in M.RULING_CHOICES.values())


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
    # R23: the draft holds the profiles, R1's table and R11's two r from the recordings
    assert set(lock['profiles']['cell_profiles']) == {'all', 'A', 'B'} and set(lock['r1_table']) == set(
        M.R1_TABLE_WAYS)
    assert set(lock['profiles']['bounds']) == set(M.cell_keys()) and 'r_fit' in lock['r11']
    assert lock['rulings'] == {} and lock['ruling_choices'] == M.RULING_CHOICES and 'R23 to R25 not given' in why


def _final_setup(tmp_path, monkeypatch):
    """A committed draft on planted tables, with step 0's identities planted as holding, planted rulings at HEAD and
    a clean checkout planted."""
    from kcq import stage_readings as R
    p, _, _ = _tables(tmp_path)
    _small(monkeypatch)
    out = tmp_path / 'out'
    for k, v in (('windows', p), ('results', out)):
        monkeypatch.setitem(M.DIRS, k, v)
    monkeypatch.setattr(M, 'WINDOW_TABLES_SHA256', M._P()._sha256_file(p))
    monkeypatch.setattr(M, 'shared28', lambda: list(GL))
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E206_lock.json')
    monkeypatch.setattr(M, 'rests_on', lambda: {'window_tables': p})
    cellrec = dict(result=dict(sized=dict(sub=1.0), odors={'A_to_B': dict(sizes=dict(sub=1.1)),
                                                           'B_to_A': dict(sizes=dict(sub=0.9))}))
    monkeypatch.setattr(M, 'e205_cell', lambda key: cellrec)
    M.part_step0(log=lambda *a: None, identities=False)
    s0 = json.loads((out / M.STEP0_NAME).read_text())
    s0['identities'] = dict(reader=dict(holds=True), cell=dict(holds=True), holds=True)
    (out / M.STEP0_NAME).write_text(json.dumps(s0))
    M.part_lock(log=lambda *a: None)
    monkeypatch.setattr(R, '_committed', lambda path: True)
    monkeypatch.setattr(M, '_last_commit_of', lambda path: 'd' * 40)
    clean = dict(M._P()._commits(), queue_dirty=False)
    monkeypatch.setattr(M._P(), '_commits', lambda: dict(clean))
    note = _note(_planted_rulings())
    notep = tmp_path / 'note.md'
    notep.write_text(note)
    monkeypatch.setattr(M, 'RULINGS_NOTE_SHA256', M._P()._sha256_file(notep))
    import subprocess
    head = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=M.H.HERE, capture_output=True, text=True).stdout.strip()
    rs = M.rulings_from_note(note)
    rul = dict(planner=M.RULINGS_PLANNER, provenance=M.RULINGS_PROVENANCE,
               note=dict(path=M.RULINGS_NOTE, sha256=M.RULINGS_NOTE_SHA256),
               rulings=[dict(r, code=None if r['kind'] == M.K_STANDS else head) for r in rs])
    rp = tmp_path / 'E206_rulings.json'
    rp.write_text(json.dumps(rul))
    monkeypatch.setattr(M, 'RULINGS_COPY', rp)
    monkeypatch.setattr(M, 'rulings_note_path', lambda: notep)
    return out


def test_the_final_lock_from_the_committed_draft(tmp_path, monkeypatch):
    out = _final_setup(tmp_path, monkeypatch)
    draft = json.loads(M.LOCK_COPY.read_text())
    rec = M.part_lock(log=lambda *a: None, final=True)
    assert M.LOCK_COPY.read_bytes() == (out / M.LOCK_NAME).read_bytes()
    lock = json.loads(M.LOCK_COPY.read_text())
    assert lock['status'] == 'final' and lock['sha256'] == rec['sha256'] == M._P()._lock_sha(lock)
    assert set(lock['rulings']) == set(M.RULING_IDS) and lock['rulings']['beta_rule']['number'] == 1
    assert lock['draft']['sha256'] == draft['sha256'] and lock['draft']['commit'] == 'd' * 40
    assert lock['step0'] == draft['step0'] and lock['commits']['queue_dirty'] is False
    assert lock['rulings_file']['sha256'] == M._P()._sha256_file(M.RULINGS_COPY)
    assert M.final_not_ready(lock) == []
    assert M.require_lock_final()['sha256'] == lock['sha256']
    # the final lock is not rewritten
    with pytest.raises(RuntimeError, match='final'):
        M.part_lock(log=lambda *a: None, final=True)
    with pytest.raises(RuntimeError, match='final'):
        M.part_lock(log=lambda *a: None)


def test_the_final_lock_is_refused_when_step0_changed_or_the_checkout_is_dirty(tmp_path, monkeypatch):
    out = _final_setup(tmp_path, monkeypatch)
    s0 = json.loads((out / M.STEP0_NAME).read_text())
    saved = json.dumps(s0)
    s0['stages'][M.STAGE]['share'] += 1e-9
    (out / M.STEP0_NAME).write_text(json.dumps(s0))
    with pytest.raises(RuntimeError, match='changed since the draft'):
        M.part_lock(log=lambda *a: None, final=True)
    (out / M.STEP0_NAME).write_text(saved)
    dirty = dict(M._P()._commits(), queue_dirty=True)
    monkeypatch.setattr(M._P(), '_commits', lambda: dict(dirty))
    with pytest.raises(PermissionError, match='not clean'):
        M.part_lock(log=lambda *a: None, final=True)
    assert json.loads(M.LOCK_COPY.read_text())['status'] == 'draft'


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
    # as ruled: R1's rule, R15's words, R24's compute, the 25 rulings' ids
    assert M.BETA_RULE == 'glomerulus_part' and M.BETA_RULE_BESIDE == 'change_error' and M.BETA_BOUND == 2.0
    assert 'of record' not in d['controls']['planted']['scales'].replace('neither alone is of record', '')
    assert '96 to 99.5 %' in d['controls']['planted']['words']
    assert M.COMPUTE['step1_port_runs_per_cell'] == 880 and 'at most 4' not in M.COMPUTE['step1_processes']
    assert M.COMPUTE['step1_start_gap_min'] == 3 and M.COMPUTE['step1_start_min_available_gb'] == 55
    assert M.COMPUTE['keep_available_gb'] == 30 and '3 min' in M.COMPUTE['step1_processes']
    assert len(M.RULING_IDS) == 25 and M.RULING_IDS[:22] == tuple(p['id'] for p in M.OPEN_POINTS)
    assert M.RULING_IDS[19] == 'letter_b_a' and M.RULING_IDS[22:] == M.NEW_RULINGS
    assert M.RULINGS_PROVENANCE == '(ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 22:36)'
    assert M.RULINGS_NOTE_SHA256 == '7f75c76c61e4caf781195bb04f7716823e6f30f000444777d61a865e60d789d6'


def test_the_kernel_guard_refuses_avx512(tmp_path, monkeypatch):
    monkeypatch.setattr(E205, 'numpy_kernels', lambda: dict(AVX512))
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    for f in (lambda: M.part_step0(log=lambda *a: None, identities=False), lambda: M.part_lock(log=lambda *a: None),
              lambda: M.part_step1(log=lambda *a: None), lambda: M.part_step1_letter(log=lambda *a: None)):
        with pytest.raises(E205.KernelsRefused):
            f()


# ---------------------------------------------------------------------------
# the write-up's tables and the archive's parameters, from planted records alone

@pytest.fixture(scope='module')
def _one_cell(tmp_path_factory):
    """One cell classified on planted readers (as `test_a_cell_classified_on_planted_readers`), its profiles and
    deals, for every planted cell record."""
    tmp_path = tmp_path_factory.mktemp('one_cell')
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
    d, o, _, _ = _pairs(tmp_path)
    keep = list(GL[:5])
    d, o = d[d.unit.isin(keep)], o[o.unit.isin(keep)]
    profs = M.cell_profiles(d, o, halves['fit'], oh, keep)
    own = dict(boutons={w: dict(ratio=0.93, index=0.9, status='read') for w in WIRINGS}, dendrite_error=1.0)
    cell = lambda tm: dict(dendrite_error=1.05, boutons={w: dict(ratio=0.78 + 0.01 * i, index=0.95 + 0.02 * i,
                                                                  status='read') for i, w in enumerate(WIRINGS)})
    perms = M.cell_deals(keep)
    r = M.classify_sized_cell(dr, dr.samples, cell, 'rise', 1.0, 4.0, {'A_to_B': 3.5, 'B_to_A': 4.5}, profs, perms,
                              keep, model_gl, _targets(), own, fw, halves, oh, log=lambda *a: None)
    return M._json_round(r), keep, M._json_round(profs), perms


def _one_size_record(passes=False):
    """E205's saved one-size cell, as much of it as the write-up and the archive read: its four tests."""
    tg = _targets()
    held = E205.part_held(0.80, 1.30, tg.kept_interval, tg.index_interval)
    odors = E205.part_odors({'A_to_B': dict(kept=0.86, index=1.10), 'B_to_A': dict(kept=0.75, index=1.43)},
                            E205.odor_way_plan(tg))
    b = E205.part_boutons({w: dict(ratio=0.93, index=0.9, status='read') for w in WIRINGS},
                          {w: dict(ratio=0.84, index=0.91, status='read') for w in WIRINGS})
    pr = E205.passes(held, odors, b, E205.part_dendrites(0.96, 0.957))
    return dict(lock_sha256=M.E205_LOCK_SHA256, result=dict(passes=M._json_round(pr)))


LOCK205 = dict(al_cells=dict(fitted=dict(pn_kws=dict(pn_inhadd=1017.3, pn_inhsc=598.85)),
                             a3141=dict(pn_kws=dict(pn_inhadd=3141.0, pn_inhsc=933.0))))


def _planted_records(tmp_path, monkeypatch, one):
    """Step 1's eight records in a planted results folder (each the one planted cell, its s per cell), E205's eight
    one-size records, and a planted final lock with the profiles and deals they were read on."""
    r, keep, profs, perms = one
    out, e205 = tmp_path / 'out', tmp_path / 'e205'
    (out / 'step1_cells').mkdir(parents=True)
    (e205 / 'step1_cells').mkdir(parents=True)
    monkeypatch.setitem(M.DIRS, 'results', out)
    monkeypatch.setitem(M.DIRS, 'e205', e205)
    lock = dict(sha256='L' * 8, glomeruli=keep, profiles=dict(cell_profiles=profs),
                cell_deals=[[int(i) for i in p] for p in perms], r11=dict(r_fit=0.8, r_held=0.35),
                r1_table=dict(fit_to_held=dict(coefficient=1.34)), compute=dict(stage_peak_rss_gb=21.6),
                commits=dict(queue_commit='lockc'))
    for k in M.cell_keys():
        mem = dict(after_build=dict(rss_gb=1.4, peak_rss_gb=4.4), build_s=500.0,
                   end=dict(rss_gb=1.39, peak_rss_gb=4.43))
        rec = dict(part='step1_cell', cell=k, lock_sha256=lock['sha256'], identity=dict(holds=True), result=r,
                   memory=mem, seconds=550.0, time='2026-12-22 23:40', queue_commit='cellc', n_reader_port_runs=830)
        (out / 'step1_cells' / f'{k}.json').write_text(json.dumps(rec))
        (e205 / 'step1_cells' / f'{k}.json').write_text(json.dumps(_one_size_record()))
    monkeypatch.setattr(M, 'require_lock_final', lambda: lock)
    return out, lock


def test_tests_flat_reads_the_four_tests_and_the_boutons_medians():
    pr = _one_size_record()['result']['passes']
    f = M.tests_flat(pr)
    assert f['held_kept'] == 0.80 and f['held_index'] == 1.30 and f['held_ok']
    assert f['A_to_B_index'] == 1.10 and f['A_to_B_ok'] is False and f['B_to_A_ok'] is True
    assert f['boutons'] == pytest.approx(0.84) and f['boutons_own'] == pytest.approx(0.93)
    assert f['boutons_index'] == pytest.approx(0.91) and f['boutons_index_over_1'] == 0
    assert f['boutons_seeds_both'] == 0 and f['boutons_seeds_asked'] == 6 and f['boutons_ok'] is False
    assert f['dendrites_change'] == pytest.approx(0.003) and f['dendrites_ok']
    assert f['passes'] is False and f['failed'] == 'odors;boutons'
    # medians over the seeds, with one seed's index over 1
    b = E205.part_boutons({w: dict(ratio=0.93, index=0.9, status='read') for w in WIRINGS},
                          {w: dict(ratio=0.80 + 0.01 * i, index=0.95 + 0.02 * i, status='read')
                           for i, w in enumerate(WIRINGS)})
    f = M.tests_flat(dict(parts=dict(boutons=b), passes=False, failed=['boutons']))
    assert f['boutons'] == pytest.approx(np.median([0.80 + 0.01 * i for i in range(8)]))
    assert f['boutons_index_over_1'] == sum(0.95 + 0.02 * i > 1 for i in range(8)) == 5


def test_the_writeup_from_planted_records(tmp_path, monkeypatch, _one_cell):
    r = _one_cell[0]
    p, _, _ = _tables(tmp_path)
    _small(monkeypatch)
    monkeypatch.setitem(M.DIRS, 'windows', p)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 's0')
    monkeypatch.setattr(M, 'WINDOW_TABLES_SHA256', M._P()._sha256_file(p))
    monkeypatch.setattr(M, 'shared28', lambda: list(GL))
    s0 = M.part_step0(log=lambda *a: None, identities=False)
    out, lock = _planted_records(tmp_path, monkeypatch, _one_cell)
    with pytest.raises(FileNotFoundError):
        M.part_writeup(log=lambda *a: None)                                # no step0.json yet
    (out / M.STEP0_NAME).write_bytes((tmp_path / 's0' / M.STEP0_NAME).read_bytes())
    with pytest.raises(FileNotFoundError, match='letter'):
        M.part_writeup(log=lambda *a: None)
    cells = {k: dict(r, passes=False) for k in M.cell_keys()}
    letter = M.step1_letter(True, True, cells)
    (out / 'step1.json').write_text(json.dumps(M._json_round(dict(lock_sha256=lock['sha256'], letter=letter,
                                                                  queue_commit='letterc'))))
    rec = M.part_writeup(log=lambda *a: None)
    c = pd.read_csv(out / M.WRITEUP_CELLS_NAME, float_precision='round_trip')
    assert len(c) == 3 * len(M.cell_keys()) and list(c.reading[:3]) == list(M.READINGS)
    k = M.cell_keys()[0]
    x = c[c.cell == k].set_index('reading')
    d = r['profiles']['dendrites']
    assert x.loc['dendrites', 'beta'] == d['beta']['beta'] and x.loc['dendrites', 'err_held'] == d['err_held']
    assert x.loc['dendrites', 'beta_bound'] == d['beta']['bounds'][1]
    assert x.loc['dendrites', 'deals_beaten'] == r['adds']['deals_beaten'] and x.loc['dendrites', 'n_deals'] == 20
    assert x.loc['dendrites', 'deals_err_median'] == pytest.approx(np.median([q['err_held'] for q in r['deals']]))
    assert x.loc['dendrites', 'held_kept'] == d['passes']['parts']['held']['kept']
    assert x.loc['dendrites', 'err_other_A_to_B'] == d['odors']['A_to_B']['err_other_half']
    assert x.loc['dendrites', 'beside_err_held'] == d['beside_change_error']['err_held']
    assert x.loc['terminals', 'deals_beaten'] == r['terminals']['deals_under']
    assert bool(x.loc['terminals', 'as_well']) == r['terminals']['as_well']
    # the one-size row is E205's record's four tests, at E205's s, with E206's change error
    assert x.loc['one_size', 'held_kept'] == 0.80 and x.loc['one_size', 'beta'] == 0.0
    assert x.loc['one_size', 'err_held'] == r['err_held_one_size'] and x.loc['one_size', 's'] == 4.0
    s = pd.read_csv(out / M.WRITEUP_STEP0_NAME, float_precision='round_trip')
    assert len(s) == len(M.STAGES) * len(M.RULES) * (len(M.WAYS) + len(M.WAYS_BESIDE))
    row = s[(s.stage == M.STAGE) & (s.rule == 'line') & (s.way == 'fit_to_held')].iloc[0]
    assert row.rms_profile == s0['stages'][M.STAGE]['ways']['fit_to_held']['rms_profile'] and row.of_record
    g = pd.read_csv(out / M.WRITEUP_GLOMERULI_NAME, keep_default_na=False, float_precision='round_trip')
    assert len(g) == len(GL) and list(g.dendrites_mean_residual) == sorted(g.dendrites_mean_residual)
    assert set(g[g.dendrites_falls == 'more'].glomerulus) == set(s0['stages'][M.STAGE]['fall_more'])
    w = json.loads((out / M.WRITEUP_NAME).read_text())
    assert w['letter']['letter'] == letter['letter'] == 'c' and w['r1_table'] == lock['r1_table']
    assert w['memory']['peak_rss_gb'] == [4.43, 4.43] and w['memory']['lock_compute']['stage_peak_rss_gb'] == 21.6
    assert set(w['counts']['deals_beaten']) == set(M.cell_keys()) and w['counts']['passes']['dendrites'] == []
    assert rec['sources']['step1_queue_commit'] == 'letterc' and 'queue_commit' in w
    # a record of another lock is refused
    bad = json.loads((out / 'step1_cells' / f'{k}.json').read_text())
    (out / 'step1_cells' / f'{k}.json').write_text(json.dumps(dict(bad, lock_sha256='other')))
    with pytest.raises(ValueError, match='final lock'):
        M.part_writeup(log=lambda *a: None)


def test_the_archives_parameters_from_the_records_alone(tmp_path, monkeypatch, _one_cell):
    r, keep, profs, perms = _one_cell
    out, lock = _planted_records(tmp_path, monkeypatch, _one_cell)
    monkeypatch.setattr(M, 'e205_lock', lambda: LOCK205)
    monkeypatch.setattr(M.H, 'model_provenance', lambda **k: dict(planted=True))
    (out / M.STEP0_NAME).write_text(json.dumps(dict(queue_commit='step0c')))
    (out / 'step1.json').write_text(json.dumps(dict(queue_commit='letterc', letter=dict(letter='c'))))
    rec = M.part_variants(log=lambda *a: None)
    v = pd.read_csv(out / M.VARIANTS_NAME, float_precision='round_trip').set_index('tag')
    n = 1 + 2 * len(M.PROFILES) + M.N_CELL_DEALS
    assert len(v) == n * len(M.cell_keys()) == rec['n_rows'] and v.index.is_unique
    assert rec['mushroom_body_runs'] == 0 and rec['runs'] == dict(step0='step0c', lock_final='lockc',
                                                                  step1=['cellc'], step1_letter='letterc',
                                                                  letter='c')
    k = 'a3141_build_tau3'
    assert v.loc[f'{k}.one_size', 'pn_inhadd'] == 3141.0 and v.loc[f'{k}.one_size', 'kind'] == 'build'
    assert v.loc[f'{k}.one_size', 'term_tau'] == 3.0 and v.loc[f'{k}.one_size', 'term_sub'] == 4.0
    assert v.loc[f'{k}.one_size', 'term_sub_B_to_A'] == 4.5 and v.loc[f'{k}.one_size', 'beta'] == 0.0
    assert set(json.loads(v.loc[f'{k}.one_size', 'term_sizes']).values()) == {4.0}
    assert v.loc[f'{k}.one_size', 'pn_stage_failed'] == 'odors;boutons'
    d = r['profiles']['dendrites']
    sz = json.loads(v.loc[f'{k}.dendrites', 'term_sizes'])
    assert sz == {g: max(4.0 + d['beta']['beta'] * profs['all']['dendrites'][g], 0.0) for g in keep}
    assert v.loc[f'{k}.dendrites', 'beta_A_to_B'] == d['odors']['A_to_B']['beta']['beta']
    assert v.loc[f'{k}.terminals_change_error', 'beta'] == \
        r['profiles']['terminals']['beside_change_error']['beta']['beta']
    j = 7
    pk = M.dealt(profs['all']['dendrites'], keep, perms[j])
    q = r['deals'][j]
    assert v.loc[f'{k}.deal07', 'deal'] == j and v.loc[f'{k}.deal07', 'beta'] == q['beta']
    assert json.loads(v.loc[f'{k}.deal07', 'term_sizes']) == {g: max(4.0 + q['beta'] * pk[g], 0.0) for g in keep}
    p = json.loads((out / 'provenance.json').read_text())
    assert p['model'] == dict(planted=True) and p['olfsysm_change'] is False
    from archive_tools import archive_model_outputs as A
    assert set(v.reset_index().columns) - {'lock_sha256', 'queue_commit', 'err_held'} <= set(A.PARAM_COLS)
    assert A.PARAMS_TABLES[M.EXPERIMENT] == (M.VARIANTS_NAME,) and 'No KC was run' in A.README_NOTES[M.EXPERIMENT]
    # sizes saved that are not s + beta x profile on the 28 are refused, and so is a deal of another permutation
    rec = json.loads((out / 'step1_cells' / f'{k}.json').read_text())
    rec['result']['profiles']['dendrites']['sizes'][0] += 1e-9
    (out / 'step1_cells' / f'{k}.json').write_text(json.dumps(rec))
    with pytest.raises(ValueError, match='saved sizes'):
        M.part_variants(log=lambda *a: None)
    rec['result']['profiles']['dendrites']['sizes'][0] -= 1e-9
    rec['result']['profiles']['dendrites']['sizes'] = r['profiles']['dendrites']['sizes']
    rec['result']['deals'][3]['perm'] = list(reversed(rec['result']['deals'][3]['perm']))
    (out / 'step1_cells' / f'{k}.json').write_text(json.dumps(rec))
    with pytest.raises(ValueError, match="permutation"):
        M.part_variants(log=lambda *a: None)
