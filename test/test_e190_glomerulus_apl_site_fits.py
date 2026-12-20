"""Tests of experiments/E190_glomerulus_apl_site_fits.py (E190, the per-glomerulus gains to and from APL fitted at every
site, alone and jointly), on planted wirings, weights, maps and files: the read tags, the weights of raw log-gains (every
score 0 gives the base's weights exactly; the joint cell's weights are the product of the sites' factors over its mean),
the counted profiles at the claws, the profile files and the read list (the cap and the waves' budgets refuse a read
beyond them), the lock's amendments (every earlier entry kept byte for byte), part I's state by the lock, the listed
reads against the lock, and step 0's prediction on a planted map. No model is run."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E190_glomerulus_apl_site_fits as M


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch, tmp_path):
    """No test here runs the model (the simulator builders raise); the results folders are temporary ones."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as PM

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (E83, 'wiring_parts'), (B, 'build_family'),
                      (PM, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')


# ---------------------------------------------------------------------------
# a planted wiring (E183's tests'): 6 KCs, 12 claws, glomeruli A to D with 2, 2, 1, 1 boutons

GLOMS = ['A', 'A', 'B', 'B', 'C', 'D']
CLAW_BOUTON = [0, 2, 4, 1, 3, 5, 0, 2, 2, 3, 4, 5]
CLAW_KC = [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6]


def _wiring(seed=0):
    cols = pd.MultiIndex.from_arrays([GLOMS, list(range(10, 16)), list(range(6))],
                                     names=['glomerulus', 'pn_id', 'bouton_id'])
    idx = pd.MultiIndex.from_arrays([CLAW_KC, list(range(12)), ['g'] * 12], names=['kc_id', 'claw_id', 'kc_type'])
    a = np.zeros((12, 6))
    a[np.arange(12), CLAW_BOUTON] = 1.0
    W = pd.DataFrame(a, index=idx, columns=cols)
    rng = np.random.default_rng(seed)
    bw = {'wAPLKC_unscaled': pd.Series(rng.uniform(0.5, 2, 12), index=idx),
          'wKCAPL_unscaled': pd.Series(rng.uniform(0.5, 2, 12), index=idx),
          'wAPLPN_unscaled': pd.Series(rng.uniform(0.5, 2, 6), index=cols),
          'wPNAPL_unscaled': pd.Series(rng.uniform(0.5, 2, 6), index=cols)}
    return W, bw


@pytest.fixture
def planted_base(monkeypatch):
    from experiments import E183_glomerulus_apl_screen as E183
    W, bw = _wiring()
    monkeypatch.setattr(E183, 'base_weights', lambda base, wiring: ({k: v.copy() for k, v in bw.items()}, W))
    return W, bw


# ---------------------------------------------------------------------------
# names

def test_tags_round_trip_and_stay_ascii():
    t = M.read_tag('F', M.map_label('boutonapl', 'DM2'), 'megamat', 'real')
    assert t == 'F-E190m-boutonapl-DM2-x2_megamat_real'
    assert M.parse_tag(t) == ('F', 'E190m-boutonapl-DM2-x2', 'megamat', 'real')
    assert M.parse_tag('L0-base_megamat_M1') == ('L0', 'base', 'megamat', 'M1')
    with pytest.raises(ValueError):
        M.read_tag('F', 'E190m_x', 'megamat', 'P3')
    with pytest.raises(ValueError):
        M.read_tag('Z', 'base', 'megamat', 'P3')
    assert M.mult_label(0.5) == '0p5' and M.mult_label(2.0) == '2'


# ---------------------------------------------------------------------------
# the weights

def test_every_score_zero_gives_the_base_weights_exactly(planted_base):
    W, bw = planted_base
    for ctx in M.CONTEXTS:
        w, b, _, _ = M.point_weights(ctx, 'P3', M.zero_profiles(), all_sites=True)
        for c in w:
            assert np.array_equal(w[c].to_numpy(), bw[c].to_numpy())


def test_one_site_touches_only_its_cell(planted_base):
    from experiments import E183_glomerulus_apl_screen as E183
    W, bw = planted_base
    s = pd.Series({'A': 0.4, 'C': -0.3})
    for site in M.SITES:
        w, _, _, rec = M.point_weights('F', 'P3', {site: s})
        cell = E183.SITES[site][0]
        for c in E183.CELLS:
            assert np.array_equal(w[c].to_numpy(), bw[c].to_numpy()) == (c != cell)
        f = E183.site_factor(site, s, W, bw[cell]).to_numpy()
        assert np.allclose(w[cell].to_numpy(), bw[cell].to_numpy() * f)
        assert rec['parts'][0]['applied_multiplier'] == 1.0


def test_the_joint_cells_weights_are_the_product_of_the_sites_factors_over_its_mean(planted_base):
    from experiments import E183_glomerulus_apl_screen as E183
    W, bw = planted_base
    prof = {s: pd.Series({'A': 0.3 * (i + 1), 'B': -0.2, 'D': 0.5 - 0.1 * i}) for i, s in enumerate(M.SITES)}
    w, _, _, rec = M.point_weights('F', 'P3', prof)
    f = {s: E183.site_factor(s, prof[s], W, bw[E183.SITES[s][0]]).to_numpy() for s in M.SITES}
    prod = f['aplkc'] * f['aplclaw']
    assert np.allclose(w['wAPLKC_unscaled'].to_numpy(), bw['wAPLKC_unscaled'].to_numpy() * prod / prod.mean())
    assert np.allclose(w['wKCAPL_unscaled'].to_numpy(), bw['wKCAPL_unscaled'].to_numpy() * f['kcapl'])
    assert np.allclose(w['wAPLPN_unscaled'].to_numpy(), bw['wAPLPN_unscaled'].to_numpy() * f['aplbouton'])
    assert np.allclose(w['wPNAPL_unscaled'].to_numpy(), bw['wPNAPL_unscaled'].to_numpy() * f['boutonapl'])
    assert sorted(rec['cells']) == sorted(E183.CELLS)


# ---------------------------------------------------------------------------
# the counted profiles

def test_counted_ev_evens_the_claws_means_and_sh_squares_them():
    from experiments import E183_glomerulus_apl_screen as E183
    W, bw = _wiring(3)
    w = bw['wAPLKC_unscaled']
    m = M.counted_means_claws(w, W, ['A', 'B', 'C', 'D', 'E'])
    assert m['E'] == 0.0 and (m.drop('E') > 0).all()
    ev = M.counted_profile(m, 'Ev')
    after = M.counted_means_claws(w * E183.site_factor('aplclaw', ev, W, w).to_numpy(), W, ['A', 'B', 'C', 'D'])
    assert np.allclose(after.to_numpy(), after.iloc[0], rtol=1e-12)
    sh = M.counted_profile(m, 'Sh')
    after = M.counted_means_claws(w * E183.site_factor('aplclaw', sh, W, w).to_numpy(), W, ['A', 'B', 'C', 'D'])
    r = after / (m.drop('E') ** 2)
    assert np.allclose(r.to_numpy(), r.iloc[0], rtol=1e-12)


def test_counted_rows_are_sixteen_on_t(monkeypatch):
    prof = {(s, k, w): pd.Series({'A': 0.1 * (1 + M.COUNTED_KINDS.index(k)) + (0.01 * i if s == 'aplclaw' else 0.0),
                                  'B': -0.2}) for i, (s, k, w) in
            enumerate((s, k, w) for s in M.COUNTED_SITES for k in M.COUNTED_KINDS for w in M.T_WIRINGS)}
    rows = M.counted_rows(prof)
    assert len(rows) == 16 and {r['wiring'] for r in rows} == set(M.T_WIRINGS)
    assert all(r['step'] == 'counted' and r['context'] == 'F' for r in rows)
    names = {json.loads(r['profiles'])[r['site']][0] for r in rows}
    assert len(names) == 2 * (1 + 4)       # one file a kind at bouton->APL, one a kind and wiring at APL->claw


# ---------------------------------------------------------------------------
# the profile files and the read list

def test_write_profile_keeps_same_scores_and_refuses_others():
    p, sha = M.write_profile('E190m-aplkc-A-x2', 'aplkc', {'A': np.log(2.0)})
    assert M.write_profile('E190m-aplkc-A-x2', 'aplkc', {'A': np.log(2.0), 'B': 0.0}) == (p, sha)
    with pytest.raises(RuntimeError):
        M.write_profile('E190m-aplkc-A-x2', 'aplkc', {'A': np.log(3.0)})
    s = M.load_scores('E190m-aplkc-A-x2', 'aplkc', sha)
    assert s.to_dict() == {'A': np.log(2.0)}
    with pytest.raises(RuntimeError):
        M.load_scores('E190m-aplkc-A-x2', 'aplkc', '0' * 64)


def test_map_rows_in_order(monkeypatch):
    monkeypatch.setattr(M, 'free_glomeruli', lambda: ['A', 'B', 'C'])
    rows = M.map_rows('kcapl')
    assert [(r['glomerulus'], r['wiring']) for r in rows] == [(g, w) for g in 'ABC' for w in M.MAP_WIRINGS]
    assert all(r['step'] == 'map' and r['half'] == 'fit' and r['cell'] == 'kcapl' for r in rows)
    pr = M.probe_rows('kcapl', ['B'])
    assert [r['context'] for r in pr] == ['L0', 'L0', 'G', 'G'] and all(r['step'] == 'probe' for r in pr)
    assert json.loads(pr[0]['profiles']) == json.loads(rows[2]['profiles'])


def test_the_cap_and_the_waves_budgets_refuse_a_read_beyond_them(monkeypatch):
    monkeypatch.setattr(M, 'free_glomeruli', lambda: [f'G{i}' for i in range(40)])
    rows = M.map_rows('kcapl')
    rl = M.append_reads(rows[:10])
    assert list(rl['order']) == list(range(10)) and set(rl['wave']) == {'1'}
    rl = M.append_reads(rows[5:20])           # the listed ones are kept as they are
    assert len(rl) == 20 and list(rl['order']) == list(range(20))
    with pytest.raises(RuntimeError):
        M.append_reads(rows[20:], cap=25)
    monkeypatch.setitem(M.WAVES['1'], 'budget', 30)
    with pytest.raises(RuntimeError):
        M.append_reads(rows[20:])
    assert len(M.read_list()) == 20


# ---------------------------------------------------------------------------
# the lock, its amendments and part I's state

def _plant_lock(monkeypatch, tmp_path, rec):
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E190_lock.json')
    text = M._lock_text(rec)
    M.LOCK_COPY.write_text(text)
    M.lock_path().write_text(text)


def test_amendments_keep_every_earlier_entry_byte_for_byte(monkeypatch, tmp_path):
    _plant_lock(monkeypatch, tmp_path, dict(experiment=M.EXPERIMENT, reads=dict(step1=[1, 2]), time='t'))
    t0 = M.LOCK_COPY.read_text()
    sha0 = M._sha256_file(M.LOCK_COPY)
    rec = M.write_amendment(dict(id='p2', words='piece 2', fits=dict(a=1)))
    t1 = M.LOCK_COPY.read_text()
    assert t1.startswith(t0.rstrip()[:-1].rstrip()) and M.lock_path().read_text() == t1
    assert rec['amendment_p2']['writing']['previous_lock_sha256'] == sha0
    M.write_amendment(dict(id='e1', words='the joint fit without each site'))
    t2 = M.LOCK_COPY.read_text()
    assert t2.startswith(t1.rstrip()[:-1].rstrip())
    assert [a['id'] for a in M.amendments_of(json.loads(t2))] == ['p2', 'e1']
    with pytest.raises(RuntimeError):
        M.write_amendment(dict(id='p2'))
    lock = dict(json.loads(t2), sha256=M._sha256_file(M.LOCK_COPY))
    assert M._lock_chain(lock) == {lock['sha256'], sha0, M._sha_text(t1)}


def test_identity_state_by_the_lock(monkeypatch):
    lock = dict(sha256='a' * 64)
    assert M.identity_state(lock) == 'missing'
    rec = dict(lock_sha256='a' * 64, **{k: dict(exact=True) for k in M.IDENTITIES})
    M._write_json(M.identity_path(), rec)
    assert M.identity_state(lock) == 'exact'
    assert M.identity_state(dict(sha256='b' * 64)) == 'missing'
    rec['G'] = dict(exact=False)
    M._write_json(M.identity_path(), rec)
    assert M.identity_state(lock) == 'failed'
    rec.pop('G')
    M._write_json(M.identity_path(), rec)
    assert M.identity_state(lock) == 'missing'


def test_reads_refuse_without_a_lock(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'none.json')
    with pytest.raises(PermissionError):
        M.part_read('x-1')


def test_listed_reads_are_checked_against_the_lock(monkeypatch):
    monkeypatch.setattr(M, 'free_glomeruli', lambda: ['A', 'B'])
    rows = M.map_rows('kcapl')
    lock = dict(reads=dict(step1=[{k: r.get(k, '') for k in M.STEP1_KEYS} for r in rows]))
    M.check_listed(pd.DataFrame(rows), lock)
    bad = dict(rows[0], profiles=json.dumps({'kcapl': ['E190m-kcapl-A-x2', '0' * 64]}))
    with pytest.raises(RuntimeError):
        M.check_listed(pd.DataFrame([bad]), lock)
    pr = M.probe_rows('kcapl', ['B'])
    M.check_listed(pd.DataFrame(pr), lock)
    with pytest.raises(RuntimeError):
        M.check_listed(pd.DataFrame([dict(pr[0], glomerulus='A')]), lock)
    with pytest.raises(RuntimeError):
        M.check_listed(pd.DataFrame([dict(pr[0], context='F')]), lock)


# ---------------------------------------------------------------------------
# step 0's prediction on a planted map

def _planted_map(k=6, n_odors=5, seed=4):
    from experiments import E184_glomerulus_apl_fit as E184
    rng = np.random.default_rng(seed)
    odors = [f'o{i}' for i in range(n_odors)]
    od = [(o,) for o in odors for _ in range(3)]
    n = len(od)
    A = rng.normal(size=(n, k)) * 0.05
    s_true = rng.normal(size=k) * 0.3
    r0 = -A @ s_true + rng.normal(size=n) * 0.01
    perms = {i: rng.permutation(r0) for i in range(4)}
    return E184.LinearMap(site='kcapl', base='F', glomeruli=[f'g{i}' for i in range(k)], r0=r0, A=A,
                          stage=np.array(['kc_soma'] * n), odors=od, stages=('kc_soma',), r0_perm=perms)


def test_cell_prediction_reads_the_true_flies_and_each_permutation():
    Mp = _planted_map()
    rec = M.cell_prediction('kcapl', Mp)
    assert rec['true']['fall_linear'] > 0 and rec['true']['fall_first_order'] > 0
    assert sorted(rec['perms']) == [0, 1, 2, 3]
    assert rec['summary']['n_perms'] == 4
    assert rec['true']['fall_linear'] >= max(v['fall_linear'] for v in rec['perms'].values())


def test_the_lock_folds_are_e184s():
    from experiments import E184_glomerulus_apl_fit as E184
    odors = [f'o{i}' for i in range(17)]
    f = E184.fold_odors(odors)
    assert [len(x) for x in f] == [5, 4, 4, 4] and sorted(sum(f, [])) == sorted(odors)


# ---------------------------------------------------------------------------
# piece 2: the solves, the secant update, the steps, the wall, the draws, the classes and the outcome

FREE = [f'g{i:02d}' for i in range(36)]


@pytest.fixture
def planted_free(monkeypatch):
    monkeypatch.setattr(M, 'free_glomeruli', lambda: list(FREE))
    return FREE


def _site_cell(cell='kcapl', n_odors=12, per=5, seed=7, scale=0.08):
    """A planted site cell: entries by odor, a linear map, the family's residuals at a planted optimum inside the box,
    and two sets' worth of permuted residuals."""
    rng = np.random.default_rng(seed)
    odors = [(f'o{i}',) for i in range(n_odors) for _ in range(per)]
    n = len(odors)
    A = rng.normal(size=(n, 36)) * scale
    x_true = rng.uniform(-0.8, 0.8, 36)
    r0 = -A @ x_true
    perms = {i: rng.permutation(r0) for i in range(20)}
    CM = M.CellMap(cell=cell, context='F', names=[f'{cell}:{g}' for g in FREE], to_gains=M.site_block(cell, FREE),
                   A=A, r0=r0, r0_perm=perms, odors=odors, stage=np.array(['kc_soma'] * n), stages=('kc_soma',))
    return CM, x_true


def test_one_free_step_reaches_the_planted_optimum(planted_free):
    CM, x_true = _site_cell()
    c = M.solve_candidates(CM, np.zeros(36), np.atleast_2d(CM.r0), CM.A, 'true', scale_of=lambda s, sc, r: 1.0)
    assert set(c) == {'ridge', 'free'}
    assert np.allclose(c['free']['x'], x_true, atol=1e-6)
    pts = M.candidate_points(CM, np.zeros(36), c)
    assert sorted(pts['free']) == [0.5, 1.0, 2.0]
    assert np.allclose(pts['free'][1.0], x_true, atol=1e-6)
    assert np.all(np.abs(pts['free'][2.0]) <= M.S_MAX + 1e-12)
    perm = M.solve_candidates(CM, np.zeros(36), M.target_r0(CM, 'pA'), CM.A, 'perm', scale_of=lambda s, sc, r: 1.0)
    assert set(perm) == {'free'}


def test_the_free_step_is_scaled_site_by_site(planted_free):
    CM, _ = _site_cell()
    CM.cell = 'joint'
    CM.to_gains = np.hstack([M.site_block(s, FREE) for s in M.SITES])
    CM.names = [f'{s}:{g}' for s in M.SITES for g in FREE]
    step = np.concatenate([np.full(36, 0.1 * (i + 1)) * np.linspace(-1, 1, 36) for i in range(5)])
    seen = {}

    def scale_of(site, sc, r):
        seen[site] = len(sc)
        return 2.0 if site == 'aplkc' else 1.0
    x, rec = M.free_step_scale(CM, step, scale_of=scale_of)
    assert sorted(seen) == sorted(M.SITES) and set(seen.values()) == {36}
    i = M.SITES.index('aplkc')
    assert np.allclose(x[i * 36:(i + 1) * 36], 2.0 * step[i * 36:(i + 1) * 36])
    assert np.allclose(x[:36], step[:36])


def test_the_secant_update_returns_the_simulated_change_and_the_next_step_improves(planted_free):
    CM, x_true = _site_cell(scale=0.2)

    def r_of(x):                       # a saturating model: the map is the Jacobian at 0 only
        return CM.r0 + CM.A @ (x / (1.0 + 0.6 * np.abs(x)))
    one = lambda s, sc, r: 1.0
    c1 = M.solve_candidates(CM, np.zeros(36), np.atleast_2d(r_of(np.zeros(36))), CM.A, 'true', scale_of=one)
    x1 = M.clip_box(CM, c1['free']['x'])
    dr = r_of(x1) - r_of(np.zeros(36))
    A1 = M.apply_secant(CM.A, x1, dr)
    assert np.allclose(A1 @ x1, dr)
    l1 = float(np.linalg.norm(r_of(x1)))
    c2 = M.solve_candidates(CM, x1, np.atleast_2d(r_of(x1)), A1, 'true', scale_of=one)
    best = min(float(np.linalg.norm(r_of(p))) for p in M.candidate_points(CM, x1, c2)['free'].values())
    assert best < l1


def test_a_folds_solve_never_sees_its_odors_entries(planted_free):
    CM, _ = _site_cell()
    one = lambda s, sc, r: 1.0
    a = M.solve_candidates(CM, np.zeros(36), np.atleast_2d(CM.r0), CM.A, 'true', ['o1', 'o4'], scale_of=one)
    r = CM.r0.copy()
    hit = np.array([o[0] in ('o1', 'o4') for o in CM.odors])
    r[hit] += 5.0
    b = M.solve_candidates(CM, np.zeros(36), np.atleast_2d(r), CM.A, 'true', ['o1', 'o4'], scale_of=one)
    for k in ('ridge', 'free'):
        assert np.allclose(a[k]['x'], b[k]['x'])
    assert a['ridge']['lam'] == b['ridge']['lam']


def _decide(CM, fit, losses_by_label):
    """Planted values: each point's residuals scaled so that its loss is the one given."""
    vals = {}
    for p in M.step_labels(fit['steps'][-1]):
        v = CM.r0 / np.linalg.norm(CM.r0) * losses_by_label(p)
        vals[p['label']] = dict(v=v)
    return M.decide_step(fit, CM, CM.A, None, vals, residuals_of=lambda cm, v, t: np.atleast_2d(v))


def test_a_fits_steps_accept_and_end(planted_free):
    CM, _ = _site_cell()
    fit = M.new_fit('kcapl', 'kcapl', 'true', 'true', CM)
    l0 = fit['loss0']
    rows = M.list_step(fit, CM, CM.A, np.atleast_2d(CM.r0), scale_of=lambda s, sc, r: 1.0)
    assert len(rows) == 24 and fit['k'] == 1 and {r['step'] for r in rows} == {'fit'}
    assert {r['wiring'] for r in rows} == set(M.S_WIRINGS)
    _, _, why = _decide(CM, fit, lambda p: l0 - (0.05 if p['label'].endswith('free-x1') else 0.01))
    assert fit['status'] == 'ready' and fit['steps'][0]['accepted'].endswith('free-x1')
    assert np.isclose(fit['loss'], l0 - 0.05) and 'next step' in why
    M.list_step(fit, CM, CM.A, np.atleast_2d(fit['R']), scale_of=lambda s, sc, r: 1.0)
    _decide(CM, fit, lambda p: fit['loss'] - (0.004 if p['label'].endswith('ridge-x0p5') else -0.01))
    assert fit['status'] == 'ended' and 'under 0.005' in fit['ended']
    fit2 = M.new_fit('aplkc', 'aplkc', 'true', 'true', CM)
    M.list_step(fit2, CM, CM.A, np.atleast_2d(CM.r0), scale_of=lambda s, sc, r: 1.0)
    _decide(CM, fit2, lambda p: fit2['loss0'] + 0.01)
    assert fit2['status'] == 'ended' and fit2['ended'] == 'no simulated point lowered the loss'
    assert M.falls_where_fitted(fit2) is False
    assert M.falls_where_fitted(fit) is True


def test_a_perm_fit_takes_two_steps_at_most(planted_free):
    CM, _ = _site_cell()
    fit = M.new_fit('kcapl-pA', 'kcapl', 'perm', 'pA', CM)
    for k in (1, 2):
        rows = M.list_step(fit, CM, CM.A, np.atleast_2d(fit.get('R', M.target_r0(CM, 'pA'))),
                           scale_of=lambda s, sc, r: 1.0)
        assert len(rows) == 12 and {r['step'] for r in rows} == {'perm'}
        cur = fit['loss']
        _decide(CM, fit, lambda p: cur - 0.05)
    assert fit['status'] == 'ended' and fit['ended'] == '2 steps'


def test_the_points_and_the_wall(planted_free):
    fit = dict(loss0=1.0, status='ended', steps=[
        dict(k=1, labels={'ridge': {'1': dict(label='r1')}, 'free': {'1': dict(label='f1')}},
             losses={'r1': 0.95, 'f1': 0.9}, inside={'r1': True, 'f1': False}),
        dict(k=2, labels={'ridge': {'1': dict(label='r2')}, 'free': {'1': dict(label='f2')}},
             losses={'r2': 0.97, 'f2': 0.88}, inside={'r2': True, 'f2': False})],
        guarded=dict(losses={'g1': 0.93}, inside={'g1': True}))
    p = M.fit_points(fit)
    assert p['record']['label'] == 'f2' and p['ridge']['label'] == 'r1' and p['guarded']['label'] == 'g1'
    ref = dict(ceiling={'a': 1.0, 'b': 2.0})
    assert M.inside_wall({'a_error': 1.0, 'b_error': 1.5}, ref)
    assert not M.inside_wall({'a_error': 1.01, 'b_error': 1.5}, ref)


def test_the_guarded_solution_holds_the_wall(planted_free):
    CM, x_true = _site_cell()
    rng = np.random.default_rng(2)
    n2 = 20
    CM.A_all = rng.normal(size=(n2, 36)) * 0.1
    CM.stage_all = np.array(['a'] * 10 + ['b'] * 10)
    ra = rng.normal(size=n2) * 0.05
    free = M.solve_candidates(CM, np.zeros(36), np.atleast_2d(CM.r0), CM.A, 'true', scale_of=lambda s, sc, r: 1.0)
    pred_free = {s: float(np.sqrt(2 * np.sum((ra + CM.A_all @ free['free']['x'])[CM.stage_all == s] ** 2)))
                 for s in 'ab'}
    ceiling = {s: 0.5 * pred_free[s] for s in 'ab'}
    g = M.guarded_solution(CM, CM.A, CM.A_all, np.atleast_2d(CM.r0), ra, np.zeros(36), ceiling)
    assert g['met'] and all(g['predicted'][s] <= ceiling[s] + 1e-6 for s in 'ab')
    assert g['loss_pred'] < g['loss0_pred']


def test_the_label_draws_keep_e188s_rule(planted_free):
    rng = np.random.default_rng(5)
    g = np.zeros(180)
    g[:36] = rng.normal(size=36)
    g[72:108] = rng.normal(size=36)
    d = M.label_draws(g, 36)
    assert len(d) == M.N_LABEL_DRAWS and [x['seed'] for x in d] == sorted(x['seed'] for x in d)
    for x in d:
        assert abs(x['r']) <= M.DRAW_BAND
        y = np.asarray(x['gains']).reshape(5, 36)
        G = g.reshape(5, 36)
        for s in range(5):
            assert np.array_equal(y[s], G[s][x['perm']])


def test_point_files_round_trip_their_gains(planted_free):
    rng = np.random.default_rng(9)
    g = np.zeros(180)
    g[36:72] = rng.uniform(-1, 1, 36)
    g[144:150] = 0.3
    rows = M.point_rows('E190f-joint-s1-free-x1', g, 'fit', M.S_WIRINGS, 'fit', cell='joint')
    assert len(rows) == 4 and sorted(json.loads(rows[0]['profiles'])) == ['boutonapl', 'kcapl']
    assert np.allclose(M.row_gains(rows[0]), g)


def test_the_counted_cells_profiles(planted_free):
    rng = np.random.default_rng(1)
    cl = {s: {g: float(v) for g, v in zip(FREE, rng.normal(size=36))} for s in M.SITES}
    P, names = M.counted_cell_profiles(FREE, cl, {g: float(i) for i, g in enumerate(FREE)},
                                       {g: float(np.log(20 + i)) for i, g in enumerate(FREE)})
    assert P.shape == (180, 15) and len(names) == 15 and names[0] == 'aplbouton:counted'
    for j in range(15):
        col = P[:, j]
        nz = col[np.abs(col) > 0]
        assert len(nz) == 36 and abs(nz.mean()) < 1e-12 and abs(nz.std() - 1.0) < 1e-12


def _p(label='p', cell='kcapl', fall=0.03, kind='record'):
    return dict(label=label, fit=cell, cell=cell, kind=kind, fall_fitted=fall)


def _tc(b=-0.03, a=-0.03, holds=True):
    return dict(T_b=dict(change=b), T_a=dict(change=a), holds_on_T=holds)


def test_the_classes_and_the_outcome_on_planted_tables():
    good = M.classes_of_point(_p(), _tc(), dict(holds=True), [0.0, 0.01, -0.005, 0.02, 0.0], [0.0, -0.005],
                              [0.01, 0.02], dict(improves=True, cls='improves'), dict(cls='holds'), 0.03)
    assert good['improves_and_holds'] is True and good['specific'] is True and good['beyond_permuted'] is True
    assert good['permuted_fitted_as_far'] is False
    assert M.outcome_of(False, [good], True)['letter'] == 'a'
    meg = M.classes_of_point(_p(), _tc(), dict(holds=False), None, None, None, None, None, 0.03)
    assert meg['megamat_only'] is True and meg['megamat_only_fails'] == ['holds_on_odors']
    assert M.outcome_of(False, [meg], True)['letter'] == 'b'
    wf = M.classes_of_point(_p(), _tc(b=0.01, holds=False), None, None, None, None, None, None, 0.03)
    assert wf['where_fitted_only'] is True
    assert M.outcome_of(False, [wf], True)['letter'] == 'c'
    assert M.outcome_of(False, [], False)['letter'] == 'd'
    assert M.outcome_of(True, [good], True)['letter'] == 'z'
    wait = M.classes_of_point(_p(), _tc(), None, None, None, None, None, None, 0.03)
    assert wait['improves_and_holds'] is None and M.outcome_of(False, [wait], None)['letter'] is None
    nospec = M.classes_of_point(_p(), _tc(b=-0.03), dict(holds=True), [-0.02, -0.03, -0.025, 0.0, -0.04], None, None,
                                None, None, 0.03)
    assert nospec['specific'] is False


def test_the_fold_keep_rule(planted_free, monkeypatch):
    CM, _ = _site_cell(n_odors=4)
    monkeypatch.setattr(M, 'point_residuals', lambda cm, v, t: np.atleast_2d(v))
    folds = [['o0'], ['o1'], ['o2'], ['o3']]
    r1 = CM.r0 * 0.5
    keep = M.fold_keep(CM, folds, {i: CM.r0 * 0.7 for i in range(4)}, r1)
    assert np.isclose(keep['keep_share'], 0.3 / 0.5) and keep['holds'] is True
    keep = M.fold_keep(CM, folds, {i: CM.r0 * 0.9 for i in range(4)}, r1)
    assert keep['holds'] is False


def test_a_point_held_at_a_bound_is_never_accepted(planted_free):
    CM, _ = _site_cell()
    fit = M.new_fit('kcapl', 'kcapl', 'true', 'true', CM)
    M.list_step(fit, CM, CM.A, np.atleast_2d(CM.r0), scale_of=lambda s, sc, r: 1.0)
    vals = {}
    for p in M.step_labels(fit['steps'][-1]):
        lo = 0.2 if p['label'].endswith('free-x2') else 0.05
        vals[p['label']] = dict(v=CM.r0 / np.linalg.norm(CM.r0) * (fit['loss0'] - lo),
                                held=not p['label'].endswith('free-x2'))
    M.decide_step(fit, CM, CM.A, None, vals, residuals_of=lambda cm, v, t: np.atleast_2d(v))
    acc = fit['steps'][0]['accepted']
    assert acc is not None and not acc.endswith('free-x2')
    assert 'free-x2' not in M.fit_points(fit)['record']['label']


def test_one_advance_at_a_time():
    with M.advance_guard():
        with pytest.raises(RuntimeError):
            with M.advance_guard():
                pass
    with M.advance_guard():
        pass
    assert not (M.out_dir() / M.ADVANCE_LOCK).exists()


def test_a_stale_advance_lock_with_its_holder_is_taken():
    import os
    import time
    d = M.out_dir() / M.ADVANCE_LOCK
    d.mkdir()
    M._write_json(d / 'holder.json', dict(host='gone', pid=1, time='long ago'))
    old = time.time() - M.ADVANCE_STALE_S - 60
    os.utime(d, (old, old))
    with M.advance_guard():
        assert M._read_json(d / 'holder.json')['host'] == M._host()
    assert not d.exists()
    d.mkdir()
    M._write_json(d / 'holder.json', dict(host='here', pid=1, time='now'))
    with pytest.raises(RuntimeError):
        with M.advance_guard():
            pass
    assert M._read_json(d / 'holder.json')['host'] == 'here'


def test_a_lane_at_an_older_lock_accepts_the_shared_copy_amended(monkeypatch, tmp_path):
    _plant_lock(monkeypatch, tmp_path, dict(experiment=M.EXPERIMENT, reads=dict(step1=[1, 2]), time='t'))
    old = M.LOCK_COPY.read_text()
    M.write_amendment(dict(id='a1', words='local fits'))
    new = M.LOCK_COPY.read_text()
    assert M.amended_from(new, old) and M.amended_from(old, old) and not M.amended_from(old, new)
    M.LOCK_COPY.write_text(old)                   # the lane's own copy is the older one
    lock = M.require_lock(check_git=False)
    assert lock['sha256'] == M._sha_text(old) and lock['results_sha256'] == M._sha_text(new)
    M.lock_path().write_text(new.replace('local fits', 'other'))
    M.LOCK_COPY.write_text(new)
    with pytest.raises(PermissionError):
        M.require_lock(check_git=False)
    bad = json.loads(new)
    bad['time'] = 'changed'
    M.lock_path().write_text(M._lock_text(bad))
    M.LOCK_COPY.write_text(old)
    with pytest.raises(PermissionError):
        M.require_lock(check_git=False)


# ---------------------------------------------------------------------------
# amendment a1: the local columns, the bases, the budgets and L1's gate

def test_a1_local_columns_in_order(planted_free):
    rows = M.local_column_rows()
    assert len(rows) == 2 * 5 * 36 and {r['wiring'] for r in rows} == {'real'} and {r['step'] for r in rows} == {'lmap'}
    assert [r['context'] for r in rows[:180]] == ['L0'] * 180
    g_sites = list(dict.fromkeys(r['site'] for r in rows[180:]))
    assert g_sites == ['boutonapl', 'kcapl', 'aplbouton', 'aplkc', 'aplclaw']
    M.check_a1_rows(rows)
    with pytest.raises(RuntimeError):
        M.check_a1_rows([dict(rows[0], wiring='M1')])
    with pytest.raises(RuntimeError):
        M.check_a1_rows([dict(rows[0], glomerulus='g01')])
    probes = M.probe_rows('kcapl', FREE[:8])
    rl = M.append_reads(probes)
    rl = M.append_reads(rows)
    assert len(rl) == len(probes) + len(rows) - 2 * 8      # a probe on the hemibrain wiring is that column's read


def test_limits_follow_the_lock():
    cap, b = M.limits(dict(read_cap=2400))
    assert cap == 2400 and b == M.WAVES_OF_RECORD and sum(b.values()) + 4 == 2331      # part I outside the list
    cap, b = M.limits({'read_cap': 2400, 'amendment_a1': {}})
    assert cap == 2950 and b["2"] == 447 and sum(b.values()) + 5 == 2943


def test_l1s_identity_gates_only_the_coupled_reads(monkeypatch):
    lock = dict(sha256='a' * 64)
    rec = dict(lock_sha256='a' * 64, **{k: dict(exact=True) for k in M.IDENTITIES})
    M._write_json(M.identity_path(), rec)
    assert M.identity_state(lock) == 'exact' and M.identity_state(lock, (M.L1_IDENTITY,)) == 'missing'
    monkeypatch.setattr(M, 'identities_of_record', lambda row: {})
    from experiments import E134_population_baseline as B
    monkeypatch.setattr(B, 'claim', lambda *a, **k: False)
    assert M.read(dict(tag='L0-base_megamat_P1', context='L0', panel='megamat'), 'x-1', lock) is None
    with pytest.raises(RuntimeError):
        M.read(dict(tag='L1-base_megamat_P3', context='L1', panel='megamat'), 'x-1', lock)
    rec['L1'] = dict(exact=True)
    M._write_json(M.identity_path(), rec)
    assert M.read(dict(tag='L1-base_megamat_P3', context='L1', panel='megamat'), 'x-1', lock) is None


def _planted_frame(n=12, seed=11):
    """A planted strength frame (E184's Entries) of the family's S runs against half a."""
    from experiments import E184_glomerulus_apl_fit as E184
    rng = np.random.default_rng(seed)
    idx = pd.MultiIndex.from_arrays([['kc_soma'] * n, ['strength/rate'] * n, [f'o{i}' for i in range(n)]],
                                    names=['stage', 'part', 'entry'])
    fr = pd.DataFrame(dict(view='strength', odors=[f'o{i}' for i in range(n)], mean=rng.normal(size=n), unit=1.0,
                           n_views=1, n_parts=1), index=idx)
    for w in M.S_WIRINGS:
        fr[w] = rng.normal(size=n)
    return E184.Entries(frame=fr, stages=('kc_soma',))


def test_a1_context_map_keeps_one_apls_column_where_nothing_local_is_read(monkeypatch):
    from experiments import E184_glomerulus_apl_fit as E184
    E0 = _planted_frame()
    n = len(E0.frame)
    gl = ['a', 'b', 'c']
    rng = np.random.default_rng(3)
    A1 = rng.normal(size=(n, 3))
    Mone = E184.LinearMap(site='kcapl', base='F', glomeruli=gl, r0=np.zeros(n), A=A1, stage=np.array(['kc_soma'] * n),
                          odors=[(f'o{i}',) for i in range(n)], stages=('kc_soma',))
    monkeypatch.setattr(E184, 'base_frame', lambda half: E0)
    monkeypatch.setattr(M, 'site_map', lambda site: (Mone, None))
    monkeypatch.setattr(M, 'free_glomeruli', lambda: list(gl))
    vb = {w: rng.normal(size=n) for w in M.MAP_WIRINGS}
    monkeypatch.setattr(M, 'context_base_values', lambda ctx, w, views='strength': vb[w])
    reads = {}
    for g in gl:
        for w in M.MAP_WIRINGS:
            reads[M.one_map_tag('kcapl', g, w)[0]] = rng.normal(size=n)
    local = {('a', 'real'): rng.normal(size=n), ('b', 'real'): rng.normal(size=n), ('b', 'M1'): rng.normal(size=n)}
    for (g, w), v in local.items():
        reads[M.read_tag('L0', M.map_label('kcapl', g), 'megamat', w)] = v
    held = {M.read_tag('L0', M.map_label('kcapl', 'b'), 'megamat', 'M1'): True}
    monkeypatch.setattr(M, 'reads_table', lambda: pd.DataFrame(dict(tag=list(reads))))
    monkeypatch.setattr(M, 'entry_values', lambda tag, w, half='fit', dirs=None: (reads[tag], {}, held.get(tag, True)))
    A, A_all, rec = M.context_map('kcapl', 'L0', with_all=False)
    w0 = E184.entry_weights(E0, E184.s_mean(E0, list(M.S_WIRINGS)))
    assert np.allclose(A[:, 2], A1[:, 2]) and rec['kept'] == {'c': 'not read in the context'}
    one = lambda g, w: reads[M.one_map_tag('kcapl', g, w)[0]]
    d_a = ((local[('a', 'real')] - vb['real']) - (one('a', 'real') - E0.frame['real'].to_numpy())) / np.log(2)
    assert np.allclose(A[:, 0], A1[:, 0] + w0 * d_a)
    d_b = np.mean([((local[('b', w)] - vb[w]) - (one('b', w) - E0.frame[w].to_numpy())) / np.log(2)
                   for w in M.MAP_WIRINGS], axis=0)
    assert np.allclose(A[:, 1], A1[:, 1] + w0 * d_b) and rec['used']['b'] == list(M.MAP_WIRINGS)
    held[M.read_tag('L0', M.map_label('kcapl', 'b'), 'megamat', 'M1')] = False
    A, _, rec = M.context_map('kcapl', 'L0', with_all=False)
    assert np.allclose(A[:, 1], A1[:, 1]) and 'failed hold' in rec['kept']['b']


def test_a1_third_candidate_at_a_local_joint_cells_first_step_only(planted_free, monkeypatch):
    monkeypatch.setattr(M, 'free_step_scale', lambda CM, step, ratio=4.0, scale_of=None: (np.asarray(step), {}))
    CM, _ = _site_cell()
    CM.cell, CM.context = 'joint', 'L0'
    one, _ = _site_cell(seed=8)
    one.cell = 'joint'
    fit = M.new_fit('L0-joint', 'joint', 'true', 'true', CM, context='L0')
    rows = M.advance_fit(fit, CM, dict(ceiling={}), log=lambda *a: None, CM_one=one)
    assert len(rows) == 36 and sorted(fit['steps'][0]['labels']) == ['free', 'one', 'ridge']
    assert {r['context'] for r in rows} == {'L0'} and all(r['tag'].startswith('L0-E190f-L0-joint-s1-') for r in rows)
    fit['status'] = 'ready'
    rows = M.advance_fit(fit, CM, dict(ceiling={}), log=lambda *a: None, CM_one=one)
    assert len(rows) == 24 and sorted(fit['steps'][1]['labels']) == ['free', 'ridge']
    f2 = M.new_fit('joint', 'joint', 'true', 'true', CM)
    rows = M.advance_fit(f2, CM, dict(ceiling={}), log=lambda *a: None, CM_one=one)
    assert len(rows) == 24                      # under one APL, no third candidate
    assert M.fit_id('joint', 'perm', 'pA', context='G') == 'G-joint-pA' and M.fit_id('joint') == 'joint'


def _vals(stage_by_wiring):
    return {w: dict(stage=v) for w, v in stage_by_wiring.items()}



def test_a1_local_classes_on_planted_tables():
    T = list(M.T_WIRINGS)
    fam = _vals({w: 1.05 for w in T})
    l0b = _vals({w: 1.06 for w in T})
    loc = _vals({w: 1.06 - 0.06 - 0.002 * i for i, w in enumerate(T)})       # falls 0.06 from L0's base
    one = _vals({w: 1.05 - 0.02 - 0.001 * i for i, w in enumerate(T)})       # one APL's joint falls 0.02
    rev = _vals({w: 1.05 - 0.01 for w in T})                                 # under one APL it keeps 0.01
    tr = _vals({w: 1.06 - 0.01 for w in T})                                  # one APL's point in L0 falls 0.01
    vals = {'family': fam, 'L0-base': l0b, 'L0-E190f-L0-joint-s1-free-x1': loc, 'F-E190f-joint-s1-free-x1': one,
            'F-E190f-L0-joint-s1-free-x1': rev, 'L0-E190f-joint-s1-free-x1': tr}
    S = list(M.S_WIRINGS)
    sa = {'L0-E190f-L0-joint-s1-free-x1': _vals({'real': 0.80, 'P1': 0.95, 'P2': 0.95, 'M1': 0.94}),
          'L0-base': _vals({w: 0.99 for w in S}), 'family': _vals({w: 0.98 for w in S}),
          'F-E190f-joint-s1-free-x1': _vals({w: 0.96 for w in S})}
    sc = dict(vals={'T_b': vals, 'T_a': vals, 'S_a': sa})
    p = dict(context='L0', label='E190f-L0-joint-s1-free-x1', cell='joint', kind='record')
    c = M.local_classes(sc, p, {}, 'E190f-joint-s1-free-x1')
    assert c['below_family'] is True and c['local_adds_on_T'] is True
    assert c['needs_local'] is True and c['better_direction'] is False and c['orders'] is True
    tc = M.t_classes(sc, 'L0-E190f-L0-joint-s1-free-x1', 'L0-base')
    assert np.isclose(tc['T_b']['change'], np.mean([-0.06 - 0.002 * i for i in range(4)]))
    vals['F-E190f-L0-joint-s1-free-x1'] = _vals({w: 1.05 - 0.06 for w in T})   # as far under one APL
    c = M.local_classes(sc, p, {}, 'E190f-joint-s1-free-x1')
    assert c['better_direction'] is True and c['needs_local'] is False


def test_writeup_names_on_planted_scores():
    """The write-up's names: score.json's eight-wiring points by context and label, every a2 point for the table on T,
    an a2 point of record whose guard was read among the eight-wiring points, and the bases of every context but one
    APL's; a guarded point that shares its record's label is one name."""
    score = dict(eight={'F-E190f-joint-s3-free-x0p5': {}, 'G-E190f-G-joint-s3-free-x2': {}})
    a2 = dict(points=[dict(context='ZQ4', label='E190f-ZQ4-joint-s1-free-x2', kind='record',
                           guard_base=dict(cls='does not improve')),
                      dict(context='ZQ4', label='E190f-ZQ4-joint-s1-ridge-x2', kind='ridge', guard_base=None),
                      dict(context='ZH2', label='E190f-ZH2-zgH2-s1-free-x2', kind='record', guard_base=None),
                      dict(context='ZH2', label='E190f-ZH2-zgH2-s1-free-x2', kind='guarded', guard_base=None)])
    eight, on_t, bases = M.writeup_names(score, a2)
    assert eight == {'F-E190f-joint-s3-free-x0p5': ('F', 'E190f-joint-s3-free-x0p5'),
                     'G-E190f-G-joint-s3-free-x2': ('G', 'E190f-G-joint-s3-free-x2'),
                     'ZQ4-E190f-ZQ4-joint-s1-free-x2': ('ZQ4', 'E190f-ZQ4-joint-s1-free-x2')}
    assert sorted(on_t) == ['ZH2-E190f-ZH2-zgH2-s1-free-x2', 'ZQ4-E190f-ZQ4-joint-s1-free-x2',
                            'ZQ4-E190f-ZQ4-joint-s1-ridge-x2']
    assert bases == ['G-base', 'ZH2-base', 'ZQ4-base']
    assert M.writeup_names(score) == ({k: v for k, v in eight.items() if not k.startswith('ZQ4')}, {}, ['G-base'])


def test_writeup_refuses_without_a_score():
    with pytest.raises(RuntimeError, match='no point read on the eight wirings'):
        M.part_writeup(log=lambda *a: None)


def test_archive_registers_e190():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[M.EXPERIMENT] == ('variants.csv',)
    assert M.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[M.EXPERIMENT]
    assert {'context', 'label', 'wave', 'step', 'cell', 'site', 'glomerulus', 'kind', 'fit', 'stepno', 'candidate',
            'size', 'point', 'half', 'apl_factor'} <= set(A.PARAM_COLS)
