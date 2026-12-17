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
