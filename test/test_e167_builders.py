"""Tests of experiments/E167_calyx_neighbourhood_kckc.py (the inhibition among KCs by calyx neighbourhood, and the
hemibrain's density and shares by pair of KC types moved into the male calyces): the design's reads and names, the
claw distances, the rates of contact, the four builders on planted matrices (each returning the host's matrix bit for
bit where it should, E133's check), the counted matrices and the read path's kwargs on the real tables, and the
identity of the read path against a saved read (a model run: only with E167_RUN_IDENTITY=1, on a lane)."""
import os

import numpy as np
import pandas as pd
import pytest

from experiments import E167_calyx_neighbourhood_kckc as X


def _same(a, b):
    from experiments.E133_builders import _same
    return _same(a, b)


def _planted(n=60, density=0.15, seed=0, types=('g', "a'b'", 'ab')):
    """A sparse KC x KC matrix (post x pre, mean row sum 1, no diagonal) with integer-like weights, its KCs' types,
    zone cells and distances."""
    rng = np.random.default_rng(seed)
    ids = pd.Index(np.arange(1000, 1000 + n), name='kc_id_post')
    A = (rng.random((n, n)) < density) * rng.integers(1, 6, (n, n)).astype(float)
    np.fill_diagonal(A, 0.0)
    A[3] = 0.0                                              # a KC without input
    A *= n / A.sum()
    M = pd.DataFrame(A, index=ids, columns=pd.Index(ids.to_numpy(), name='kc_id_pre'))
    t = pd.Series(np.asarray(types, dtype=object)[np.arange(n) % len(types)], index=ids)
    cells = pd.Series(np.asarray(['core/a2', 'shell/a2', 'core/a3', 'shell/a3'], dtype=object)[(np.arange(n) // 3) % 4],
                      index=ids)
    P = rng.random((n, 3)) * 20.0
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
    return M, t, cells, D


def _row_weights(A):
    return [sorted(r[r > 0].tolist()) for r in A]


# ---------------------------------------------------------------------------
# the design

def test_reads_and_names():
    reads = X.planned_reads(('1', '2'))
    assert len(reads) == 72 and len(set(reads)) == 72
    assert len(X.planned_reads(('1',))) == 40 and len(X.planned_reads(('2',))) == 32
    # the forward lane starts with x5.83 (ruling 7: it decides) on the hemibrain, DA then ZP
    assert reads[:8] == [('DA0-D5.8', w) for w in X.HEMI_WIRINGS] + [('ZP0-D5.8', w) for w in X.HEMI_WIRINGS]
    assert reads[40:44] == [('L-KD-D5.8', w) for w in X.MALE_WIRINGS]
    h = [X.ARMS[a] for a, _ in reads[:40]]
    assert {(a.form, a.seed, a.dose) for a in h} == {(f, 0, d) for f in ('DA', 'ZP') for d in X.DOSES} | {
        (f, 1, d) for f in ('DA', 'ZP') for d in ('D1.8', 'D5.8')}
    m = [X.ARMS[a] for a, _ in reads[40:]]
    assert {(a.calyx, a.form, a.dose) for a in m} == {(c, f, d) for c in 'LR' for f in ('KD', 'KS')
                                                     for d in ('D1.8', 'D5.8')}
    assert X.DOSES['D5.8'] == pytest.approx(5.832, abs=1e-3) and X.DOSES['D1.8'] == pytest.approx(1.8)
    tags = [X.point_tag(p) for a, w in reads for p in X.read_points(a, w)]
    assert len(tags) == 288 and len(set(tags)) == 288
    assert all(t.isascii() and all(ch.isalnum() or ch in '._-' for ch in t) for t in tags)
    assert X.point_tag(X.Point('L-KD-D1.8', 'apl16', 'P2')) == 'L-KD-D1.8_apl16_P2'
    assert all(X.point_tag(X.parse_tag(t)) == t for t in tags)
    for a, w in (('DA0-D5.8', 'real'), ('L-KD-D1.8', 'P4'), ('DA0-D3.2', 'P3'), ('H-KD-D1.8', 'real')):
        with pytest.raises(ValueError):
            X.check_read(a, w)
    assert X.ARMS['DA1-D1.8'].matrix_key == 'H-DA1' and X.ARMS['R-KS-D5.8'].matrix_key == 'R-KS'
    assert set(a.matrix_key for a in X.ARMS.values()) == set(X.BUILT_KEYS)
    assert X.parse_indices(['0', '3-5', '4', '71'], 72) == [0, 3, 4, 5, 71]
    for bad in (['72'], ['5-3'], ['-1']):
        with pytest.raises(ValueError):
            X.parse_indices(bad, 72)


def test_kc_distances():
    """The smallest distance between two KCs' claws' places (8 nm voxels to um); a KC without a placed claw takes its
    KC place."""
    v = 1 / 0.008
    claws = pd.DataFrame(dict(kc_id=[1, 1, 2, 3], claw_id=[0, 1, 0, 0], x=[0.0, 10 * v, 13 * v, 0.0],
                              y=[0.0, 0.0, 4 * v, 2 * v], z=[0.0] * 4))
    kcs = pd.DataFrame(dict(x=[0.0], y=[-1 * v], z=[0.0]), index=pd.Index([4], name='kc_id'))
    D, miss = X.kc_distances([2, 1, 3, 4], claws, kcs)
    assert miss == [4]
    assert np.allclose(np.diag(D), 0) and np.allclose(D, D.T)
    assert D[0, 1] == pytest.approx(5.0)                    # KC 2 to KC 1's second claw
    assert D[1, 2] == pytest.approx(2.0) and D[1, 3] == pytest.approx(1.0) and D[2, 3] == pytest.approx(3.0)
    with pytest.raises(KeyError):
        X.kc_distances([1, 4], claws)


def test_contact_rates():
    A = np.array([[0, 1, 0], [1, 0, 2], [0, 0, 0]], dtype=float)
    D = np.array([[0, 0.2, 5], [0.2, 0, 5], [5, 5, 0]])
    r = X.contact_rates(A, D, (0, 1, 10, 1000))
    assert r.n_pairs.tolist() == [2, 4, 0] and r.n_contacts.tolist() == [2, 1, 0]
    assert r.rate.tolist() == [1.0, 0.25, 0.0] and r.weight.tolist() == [2.0, 2.0, 0.0]
    with pytest.raises(ValueError):
        X.bin_index(np.array([2000.0]), (0, 1000))


# ---------------------------------------------------------------------------
# the builders

def test_distance_matrix_keeps_rows_and_density():
    M, t, cells, D = _planted()
    for seed in (0, 1):
        X_, rec = X.distance_matrix(M, D, seed)
        A, B = M.to_numpy(), X_.to_numpy()
        assert X_.index.equals(M.index) and X_.columns.equals(M.columns)
        assert _row_weights(A) == _row_weights(B)
        assert np.array_equal((A > 0).sum(1), (B > 0).sum(1)) and (np.diag(B) == 0).all()
        assert np.allclose(A.sum(1), B.sum(1), rtol=0, atol=1e-12)
        assert rec['partners'] == int((A > 0).sum()) and 0 <= rec['partners_kept_share'] < 0.5
    a, b = X.distance_matrix(M, D, 0)[0], X.distance_matrix(M, D, 1)[0]
    assert _same(a, X.distance_matrix(M, D, 0)[0]) and not _same(a, b)


def test_distance_matrix_follows_the_rate():
    """With every contact within 1 um, DA draws partners only within 1 um (no pair beyond has a nonzero rate)."""
    M, t, cells, D = _planted(n=80, density=0.05)
    A = M.to_numpy().copy()
    A[D > 4.0] = 0.0
    M2 = pd.DataFrame(A, index=M.index, columns=M.columns)
    B = X.distance_matrix(M2, D, 0)[0].to_numpy()
    assert (D[B > 0] <= 4.5).all()


def test_zone_permutation():
    M, t, cells, D = _planted()
    Y, rec = X.zone_permutation(M, cells, t, 0)
    A, B = M.to_numpy(), Y.to_numpy()
    assert _row_weights(A) == _row_weights(B)
    assert (np.diag(B) == 0).all() and rec['kcs_moved'] > 0
    key = (cells + '|' + t).reindex(M.columns).to_numpy()
    # each sender's column of weights moved to a KC of its group: the groups' column multisets kept
    for g in set(key):
        m = key == g
        assert sorted(tuple(c) for c in A[:, m].T) == sorted(tuple(c) for c in B[:, m].T)
    from experiments.E133_builders import block_sums
    assert block_sums(Y, t).equals(block_sums(M, t))
    cs = pd.Series(np.asarray(cells.reindex(M.index)), index=M.index)
    assert block_sums(Y, cs).equals(block_sums(M, cs))
    assert _same(Y, X.zone_permutation(M, cells, t, 0)[0]) and not _same(Y, X.zone_permutation(M, cells, t, 1)[0])


def test_zone_permutation_identity():
    """With every (cell, type) group a single KC, the matrix itself."""
    M, t, cells, D = _planted(n=12)
    solo = pd.Series([f'c{i}' for i in range(12)], index=M.index)
    Y, rec = X.zone_permutation(M, solo, t, 0)
    assert Y is M and rec['kcs_moved'] == 0


def test_zone_permutation_repairs_self_contacts():
    """Two KCs of one group that contact each other: swapping them would make both receive from themselves."""
    ids = pd.Index([1, 2, 3, 4], name='kc_id_post')
    A = np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]], dtype=float)
    M = pd.DataFrame(A, index=ids, columns=pd.Index([1, 2, 3, 4], name='kc_id_pre'))
    t = pd.Series(['g'] * 4, index=ids)
    cells = pd.Series(['a'] * 4, index=ids)
    for seed in range(20):
        Y, rec = X.zone_permutation(M, cells, t, seed)
        assert (np.diag(Y.to_numpy()) == 0).all() and _row_weights(Y.to_numpy()) == _row_weights(A)


def test_density_matrix_identity_and_targets():
    M, t, cells, D = _planted()
    Y, rec = X.density_matrix(M, t, D, M, t, 0)
    assert Y is M and rec['partners_added'] == 0 and rec['partners_dropped'] == 0
    # a denser donor of the same KCs: each KC's count becomes the donor's at its rank within type
    Md, _, _, _ = _planted(density=0.3, seed=5)
    Md.index, Md.columns = M.index, M.columns
    Y, rec = X.density_matrix(M, t, D, Md, t, 0)
    from experiments.E133_builders import block_sums, rank_match
    A, B = M.to_numpy(), Y.to_numpy()
    cnt = (A > 0).sum(1)
    want = cnt.copy()
    for ti, ty in enumerate(sorted(set(t))):
        m = (t == ty).to_numpy()
        want[m] = rank_match(cnt[m], (Md.to_numpy() > 0).sum(1)[m], np.random.default_rng([0, X.RNG_KD, ti]))
    assert np.array_equal((B > 0).sum(1), want) and (np.diag(B) == 0).all()
    assert rec['partners_added'] > 0 and rec['kcs_gaining'] > 0
    bh, bn = block_sums(M, t), block_sums(Y, t)
    assert np.allclose(bh.to_numpy(), bn.to_numpy(), rtol=1e-12, atol=0)
    assert B.sum() == pytest.approx(A.sum(), rel=1e-12)
    # a sparser donor drops partners: a KC that loses keeps a subset of its own partners
    Ms, _, _, _ = _planted(density=0.05, seed=6)
    Ms.index, Ms.columns = M.index, M.columns
    Y2, rec2 = X.density_matrix(M, t, D, Ms, t, 0)
    B2 = Y2.to_numpy()
    assert rec2['partners_dropped'] > 0
    lose = (B2 > 0).sum(1) < cnt
    assert lose.sum() == rec2['kcs_losing'] and not ((B2[lose] > 0) & ~(A[lose] > 0)).any()


def _wiring(types: pd.Series) -> pd.DataFrame:
    """A claw x bouton wiring with one claw per KC (E133's `_kc_types` reads the KCs' types from it)."""
    from kcq import harness as H
    idx = pd.MultiIndex.from_arrays([types.index.to_numpy(), types.to_numpy(), np.arange(len(types))],
                                    names=[H.KC_ID_LEVEL, H.KC_TYPE_LEVEL, 'claw_id'])
    cols = pd.MultiIndex.from_tuples([('A', 1, 1)], names=['glomerulus', 'pn_id', 'bouton_id'])
    return pd.DataFrame(np.ones((len(types), 1)), index=idx, columns=cols)


def test_type_share_matrix():
    M, t, cells, D = _planted()
    W = _wiring(t)
    Y, rec = X.type_share_matrix(M, W, M, W)
    assert _same(Y, M)
    # a donor whose blocks differ: the host's blocks take the donor's shares, the total the host's
    Md = M.copy()
    Md.loc[t[t == 'g'].index, :] *= 3.0
    Y, rec = X.type_share_matrix(M, W, Md, W)
    from experiments.E133_builders import block_sums
    bd, by = block_sums(Md, t), block_sums(Y, t)
    assert np.allclose((by / by.to_numpy().sum()).to_numpy(), (bd / bd.to_numpy().sum()).to_numpy(), rtol=1e-12)
    assert Y.to_numpy().sum() == pytest.approx(M.to_numpy().sum(), rel=1e-12)
    assert ((Y.to_numpy() > 0) == (M.to_numpy() > 0)).all() and rec['form'] == 'KS'


def test_nearest_matrix():
    M, t, cells, D = _planted()
    Y, _ = X.nearest_matrix(M, D)
    A, B = M.to_numpy(), Y.to_numpy()
    assert _row_weights(A) == _row_weights(B)
    for i in range(len(A)):
        k = int((A[i] > 0).sum())
        if k:
            d = D[i].copy()
            d[i] = np.inf
            assert set(np.flatnonzero(B[i] > 0)) == set(np.argsort(d, kind='stable')[:k])


def test_step0_summaries():
    M, t, cells, D = _planted()
    A = M.to_numpy()
    n = X.near_summary(A, D)
    assert 0 <= n['weight_within_1um'] <= n['weight_within_8um'] <= 1
    z = X.zone_summary(A, {'cell': cells.to_numpy(dtype=object)})
    assert z[0]['relation'] == 'cell' and z[0]['n_zones'] == 4
    dt = X.distance_table(A, D)
    assert dt.pair_share.sum() == pytest.approx(1.0) and dt.weight_share.sum() == pytest.approx(1.0)
    wd = X.weight_distance(A, D)
    assert -1 <= wd['spearman_all'] <= 1


def test_lock_refuses_after_reads(monkeypatch, tmp_path):
    monkeypatch.setitem(X.DIRS, 'results', tmp_path)
    (tmp_path / 'claims' / 'DA0-D5.8_megamat_P3').mkdir(parents=True)
    with pytest.raises(PermissionError):
        X.write_lock()


def test_prediction_is_ruling_10():
    text = ('9. Saved shuffle.\n\n10. Committed prediction (planner). Mine, as judgment: megamat inside the bar.\n'
            '   About 1 in 2 that no form is told apart.\n\nAfter the rulings.\n')
    assert X.prediction_text(text) == ('10. Committed prediction (planner). Mine, as judgment: megamat inside the bar.\n'
                                       '   About 1 in 2 that no form is told apart.')


def test_write_variants_takes_kwargs_from_provenance(monkeypatch, tmp_path):
    """variants.csv carries the model's keyword arguments and the wiring's fit from the lane's provenance, and refuses
    a run that no lane's provenance records."""
    import json
    monkeypatch.setitem(X.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(X.DIRS, 'archive', tmp_path / 'archive')
    read = tmp_path / 'archive' / 'read'
    read.mkdir(parents=True)
    tags = ('DA0-D5.8_megamat_P3', 'R-KD-D5.8_apl16_real')
    for tag in tags:
        (read / f'{tag}_run.json').write_text(json.dumps(dict(
            tag=tag, model='C2', params=dict(fixed_thr=50.0), params_off=dict(fixed_thr=50.0), host='h', lane='1')))
    kws = dict(kc_kc_tau=0.05, multibouton_claws='first', one_row_per_claw=True, kc_kc_inh=1.0)
    pts = {tags[0]: dict(info=dict(kws=kws, fit_folder='E72_wiring_population', fit_tag='t3')),
           tags[1]: dict(info=dict(kws=dict(kws, multibouton_claws='argmax', pn2kc_connections='malecns-right')))}
    (tmp_path / 'results').mkdir()
    (tmp_path / 'results' / 'provenance_read_h_1.json').write_text(json.dumps(dict(points=pts)))
    df = X.write_variants().set_index('tag')
    assert df.loc[tags[0], 'multibouton_claws'] == 'first' and df.loc[tags[0], 'fit_tag'] == 't3'
    assert pd.isna(df.loc[tags[0], 'pn2kc_connections']) and df.loc[tags[1], 'pn2kc_connections'] == 'malecns-right'
    assert bool(df.loc[tags[1], 'one_row_per_claw']) and 'kc_kc_inh' not in df.columns
    assert (tmp_path / 'results' / 'variants.csv').exists()
    (read / 'ZP1-D1.8_megamat_M2_run.json').write_text(json.dumps(dict(tag='ZP1-D1.8_megamat_M2')))
    with pytest.raises(ValueError, match='no point'):
        X.write_variants()


# ---------------------------------------------------------------------------
# the real tables (no model run)

def _shared_ok():
    try:
        from kcq import harness as H
        return (H.results_dir('E160_coresponders') / 'zones_hemibrain.parquet').exists()
    except Exception:
        return False


needs_shared = pytest.mark.skipif(not _shared_ok(), reason="the shared directory's E160 zone tables are not mounted")


@needs_shared
def test_counted_hemibrain_is_olfsysms():
    """The counted hemibrain matrix is the one fit_mb_model builds without `_wKCKC` (olfsysm's
    `connectome_KCKC_weights` among the family's KCs), bit for bit; the donor's KCs and matrix are the same."""
    from pyolfsysm.mb_model import connectome_KCKC_weights
    M, types = X.counted_matrix('H')
    ref = connectome_KCKC_weights(pd.Index(M.index))
    assert _same(M, ref)
    assert len(M) == 1732 and set(types) == {'g', "a'b'", 'ab'}
    Md, td, _ = X.donor_matrix()
    assert _same(Md, M) and td.equals(types)


@needs_shared
def test_hemibrain_arm_kwargs_are_a1s():
    """A form's arm on the hemibrain builds E141's base point exactly as E136's A1 reads E141's doses (the same
    normalization floats, the same coordinates), with the matrix as `_wKCKC` beside."""
    from experiments import E136_stage_population_fit as F
    from experiments import E141_kckc_rise_forms as E141
    M, _ = X.counted_matrix('H')
    a = X.hemi_arm('IDH-D1.8', M, 'identity')
    with F.extra_arms(a):
        kws = F.arm_kws('IDH-D1.8')
    assert kws['_wKCKC'] is M
    rest = {k: v for k, v in kws.items() if k != '_wKCKC'}
    z141 = E141.arm_z('D1.8')
    assert rest == F.pn_norm_kws(z141)
    assert X.hemi_z('D1.8') == {k: v for k, v in z141.items() if k in ('aplpn', 'kckc')}


@needs_shared
def test_male_counted_is_e144s():
    """A male calyx's counted matrix is the one E144's tables pass as `_wKCKC` (E133's `male_matrix`)."""
    from experiments import E144_a1_malecns_calyces as E144
    for c in X.MALE:
        M, types = X.counted_matrix(c)
        T = E144.tables(c, 'real')
        assert _same(T['kckc'], M)
        with X.kckc_override(c, M * 1.0, 'test'):
            T2 = E144.tables(c, 'P1')
            assert T2['kckc'] is not T['kckc'] and np.array_equal(T2['kckc'].to_numpy(), M.to_numpy())
        assert E144.tables(c, 'P1')['kckc'] is T['kckc']


@pytest.mark.skipif(os.environ.get('E167_RUN_IDENTITY') != '1',
                    reason='a model run (about ten minutes on 16 threads): set E167_RUN_IDENTITY=1 on a lane')
@pytest.mark.parametrize('calyx', X.CALYCES)
def test_identity_against_saved_read(calyx, monkeypatch, tmp_path):
    """The counted matrix through this module's read path gives a saved read's spike counts and responses exactly (H:
    E141's; L, R: E144's), with the outputs in a temporary folder."""
    monkeypatch.setitem(X.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(X.DIRS, 'local', tmp_path / 'local')
    rec = X.part_identity(calyx, 'test', check_lock=False)
    assert rec['passes'], rec
