"""Tests of experiments/E190_a2_compartments.py (E190's amendment a2, APL as the calyx's compartments), on planted
places, tables, weights and files: the partitions by rank, the merged tables (their rows sum as the 529-unit table's,
each unit as its own compartment returns the table byte for byte), the compartment factor, the profile files of gains
by compartment, a2's rows in their own file behind the others, the wave's budget and the cap, and the identities that
gate a2's reads alone. No model is run."""
import json

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from experiments import E190_a2_compartments as Z
from experiments import E190_glomerulus_apl_site_fits as M
from kcq import apl_units as AU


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
    monkeypatch.setattr(Z, 'build_unit_tables', refuse)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')
    Z._TABLES.clear()
    Z._MERGED.clear()


def _places(n=53, seed=0):
    rng = np.random.default_rng(seed)
    C = rng.normal(size=(n, 3))
    C[5, 1] = C[6, 1]                     # a tie along the second axis
    df = pd.DataFrame(dict(x=C[:, 0], y=C[:, 1], z=C[:, 2], c1=C[:, 0], c2=C[:, 1], c3=C[:, 2]),
                      index=pd.Index(np.arange(n) * 3 + 7, name='unit'))
    df['r'] = np.sqrt((C ** 2).sum(axis=1))
    return df


def _tables(n_claws=40, n_boutons=12, n_units=53, seed=1, name='hemibrain'):
    rng = np.random.default_rng(seed)

    def m(rows, empty):
        a = rng.uniform(size=(rows, n_units)) * (rng.uniform(size=(rows, n_units)) < 0.1)
        a[:, 0] += 1e-3
        a[empty] = 0.0
        return sparse.csr_matrix(a / np.maximum(a.sum(axis=1, keepdims=True), 1e-300))
    return AU.UnitTables(name=name, apl_kc=m(n_claws, [3, 4]), kc_apl=m(n_claws, [3]), apl_pn=m(n_boutons, [0]),
                         pn_apl=m(n_boutons, [0]))


# ---------------------------------------------------------------------------
# the partitions

def test_rank_split_by_rank_ties_by_id_and_parts_within_one():
    v = np.array([0.3, 0.1, 0.1, 0.9, 0.5])
    ids = np.array([10, 4, 2, 7, 1])
    assert Z.rank_split(v, ids, 2).tolist() == [0, 0, 0, 1, 1]
    assert Z.rank_split(v, np.array([10, 2, 4, 7, 1]), 5).tolist() == [2, 0, 1, 4, 3]
    assert Z.rank_split(v, ids, 5).tolist() == [2, 1, 0, 4, 3]
    pl = _places()
    geo = Z.geometric_partitions(pl)
    for name, n in (('H2', 2), ('Q4', 4), ('R3', 3), ('C12', 12), ('K64', 64), ('H1', 2)):
        s = np.bincount(geo[name], minlength=n)
        if len(pl) >= n:
            assert s.max() - s.min() <= 1 and s.sum() == len(pl), name
    assert np.array_equal(geo['Q4'] // 2, geo['H2']) and np.array_equal(geo['C12'] // 3, geo['Q4'])
    assert np.array_equal(geo['K64'] // 16, geo['Q4'])
    lo = geo['H2'] == 0
    assert pl['c2'][lo].max() <= pl['c2'][~lo].min()
    big = _places(529, 3)
    sizes = {k: (min(Z.sizes_of(v)), max(Z.sizes_of(v))) for k, v in Z.geometric_partitions(big).items()}
    assert sizes == {'H2': (264, 265), 'Q4': (132, 133), 'R3': (176, 177), 'C12': (44, 45), 'K64': (8, 9),
                     'H1': (264, 265)}


def test_random_partitions_are_equal_and_seeded():
    a = Z.random_partition(529, 4, Z.random_seed(4, 1))
    assert sorted(Z.sizes_of(a)) == [132, 132, 132, 133]
    assert np.array_equal(a, Z.random_partition(529, 4, Z.random_seed(4, 1)))
    assert not np.array_equal(a, Z.random_partition(529, 4, Z.random_seed(4, 2)))
    assert len(Z.random_contexts()) == 15 and set(Z.random_contexts()) <= set(M.Z_CONTEXTS)
    assert Z.assignment_sha(a) == Z.assignment_sha(np.array(Z.assignment_text(a).split(','), dtype=int))


def test_lineage_parts_and_their_rule():
    pl = _places(8)
    S = sparse.csr_matrix(np.array([[1, 1, 0, 0, 0, 0, 0, 0], [0, 0, 1, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 1, 0, 0],
                                    [0, 0, 0, 0, 0, 0, 1, 0], [0, 3, 0, 0, 0, 0, 0, 0]], dtype=float))
    lab, rec = Z.lineage_partition(S, ['MBp1', 'MBp2', 'MBp3', 'MBp4', None], pl, ['MBp1', 'MBp2', 'MBp3', 'MBp4'])
    assert lab[:7].tolist() == [0, 0, 1, 1, 2, 2, 3] and rec['n_without_claws'] == 1
    C = pl[['c1', 'c2', 'c3']].to_numpy()
    assert lab[7] == lab[int(np.argmin(((C[:7] - C[7]) ** 2).sum(axis=1)))]
    assert rec['n_claws_without_lineage'] == 1 and rec['rule_holds'] is (all(0.2 <= v <= 0.3 for v in
                                                                             rec['parts'].values()))


def test_cramers_v():
    assert np.isclose(Z.cramers_v([0, 0, 1, 1], ['a', 'a', 'b', 'b']), 1.0)
    assert np.isclose(Z.cramers_v([0, 1, 0, 1], ['a', 'a', 'b', 'b']), 0.0)


# ---------------------------------------------------------------------------
# the merged tables

def test_a_merged_tables_rows_sum_as_the_unit_tables_and_parts_differ_by_one():
    t = _tables()
    lab = Z.geometric_partitions(_places())['Q4']
    m = Z.merged_tables(t, lab, 'ZQ4')
    assert m.n_units == 4
    for k in Z.TABLE_NAMES:
        a, b = (np.asarray(getattr(x, k).sum(axis=1)).ravel() for x in (t, m))
        assert np.allclose(a, b, rtol=0, atol=1e-12) and np.array_equal(a == 0, b == 0)
        dense = getattr(t, k).toarray()
        for c in range(4):
            assert np.allclose(getattr(m, k).toarray()[:, c], dense[:, lab == c].sum(axis=1))
    s = np.bincount(lab)
    assert s.max() - s.min() <= 1


def test_each_unit_as_its_own_compartment_returns_the_table_byte_for_byte():
    t = _tables()
    own = Z.merged_tables(t, np.arange(t.n_units), 'own')
    assert own.digest() == t.digest()
    for k in Z.TABLE_NAMES:
        a, b = sparse.csr_matrix(getattr(t, k)), getattr(own, k)
        assert np.array_equal(a.indptr, b.indptr) and np.array_equal(a.indices, b.indices)
        assert a.data.tobytes() == b.data.tobytes()


def test_the_unit_tables_file_round_trips_and_is_checked(monkeypatch):
    t = _tables()
    p = M.out_dir() / Z.TABLES_FILE
    Z.save_tables(t, p)
    assert Z.load_tables(p).digest() == t.digest()
    from experiments import E162_local_apl as E162
    monkeypatch.setattr(E162, 'HEMIBRAIN_TABLES_SHA256', t.digest())
    assert Z.unit_tables().digest() == t.digest()
    Z._TABLES.clear()
    monkeypatch.setattr(E162, 'HEMIBRAIN_TABLES_SHA256', '0' * 64)
    with pytest.raises(RuntimeError):
        Z.unit_tables()


# ---------------------------------------------------------------------------
# gains by compartment

def test_the_compartment_factor_is_one_at_zero_and_unchanged_by_a_common_gain():
    t = _tables()
    m = Z.merged_tables(t, Z.geometric_partitions(_places())['Q4'], 'ZQ4')
    S = m.apl_kc
    f0 = Z.compartment_factor(S, np.zeros(4))
    assert np.array_equal(f0, np.ones(S.shape[0]))
    f = Z.compartment_factor(S, np.array([0.3, -0.2, 0.1, 0.0]))
    fc = Z.compartment_factor(S, np.array([0.3, -0.2, 0.1, 0.0]) + 0.7)
    assert np.allclose(f, fc, rtol=1e-12, atol=0)
    assert np.allclose(Z.compartment_factor(S, np.full(4, 1.1)), 1.0, rtol=1e-12, atol=0)
    ok = np.asarray(S.sum(axis=1)).ravel() > 0
    assert np.isclose(f[ok].mean(), 1.0) and np.array_equal(f[~ok], np.ones((~ok).sum()))
    tot = np.asarray(S.sum(axis=1)).ravel()
    l = (S.toarray() @ np.array([0.3, -0.2, 0.1, 0.0]))[ok] / tot[ok]
    assert np.allclose(f[ok], np.exp(l) / np.exp(l).mean())


def test_gains_by_compartment_touch_only_their_cell():
    t = _tables()
    m = Z.merged_tables(t, Z.geometric_partitions(_places())['H2'], 'ZH2')
    rng = np.random.default_rng(2)
    w = {'wAPLKC_unscaled': pd.Series(rng.uniform(1, 2, 40)), 'wKCAPL_unscaled': pd.Series(rng.uniform(1, 2, 40)),
         'wAPLPN_unscaled': pd.Series(rng.uniform(1, 2, 12)), 'wPNAPL_unscaled': pd.Series(rng.uniform(1, 2, 12))}
    for zsite, (cell, tab) in Z.Z_SITE_CELL.items():
        zp = Z.ZProfile('ZH2', pd.Series({1: 0.4}))
        out, rec = Z.zone_weights(w, {zsite: zp}, lambda p: m)
        for c in w:
            assert np.array_equal(out[c].to_numpy(), w[c].to_numpy()) == (c != cell)
        f = Z.compartment_factor(getattr(m, tab), np.array([0.0, 0.4]))
        assert np.allclose(out[cell].to_numpy(), w[cell].to_numpy() * f) and rec[0]['partition'] == 'ZH2'
    with pytest.raises(ValueError):
        Z.zone_weights(w, {'zaplclaw': Z.ZProfile('ZH2', pd.Series({2: 0.4}))}, lambda p: m)


def test_zprofile_files_keep_same_scores_refuse_others_and_carry_their_partition():
    name = Z.zprofile_label('ZQ4', 'zaplclaw', 2)
    assert name == 'E190z-ZQ4-zaplclaw-c2-x2'
    p, sha = Z.write_zprofile(name, 'zaplclaw', 'ZQ4', {2: np.log(2.0), 0: 0.0})
    assert Z.write_zprofile(name, 'zaplclaw', 'ZQ4', {2: np.log(2.0)}) == (p, sha)
    with pytest.raises(RuntimeError):
        Z.write_zprofile(name, 'zaplclaw', 'ZQ4', {2: np.log(3.0)})
    with pytest.raises(RuntimeError):
        Z.write_zprofile(name, 'zaplclaw', 'ZR3', {2: np.log(2.0)})
    zp = Z.load_zprofile(name, 'zaplclaw', sha)
    assert zp.partition == 'ZQ4' and zp.scores.to_dict() == {2: np.log(2.0)} and Z.is_zprofile(p)
    with pytest.raises(RuntimeError):
        Z.load_zprofile(name, 'zaplclaw', '0' * 64)
    with pytest.raises(ValueError):
        Z.write_zprofile('x', 'aplclaw', 'ZQ4', {0: 0.1})
    row = M._row('zmap', 'ZQ4', name, 'real', {'zaplclaw': (name, sha)}, site='zaplclaw', point='c2')
    assert json.loads(row['profiles']) == {'zaplclaw': [name, sha]}
    prof = M.row_profiles(row)
    assert isinstance(prof['zaplclaw'], Z.ZProfile)
    assert not M.row_gains(row).any()            # gains by glomerulus: none
    with pytest.raises(ValueError):
        Z.zone_point_weights('L0', 'real', {}, prof, lock={})
    with pytest.raises(ValueError):
        Z.zone_point_weights('ZH2', 'real', {}, prof, lock={})
    with pytest.raises(ValueError):
        Z.zone_point_weights('ZQ4', 'real', {'aplkc': pd.Series({'A': 0.1})}, prof, lock={})


def test_compartment_contexts_tag_and_parse():
    for ctx in M.Z_CONTEXTS:
        t = M.read_tag(ctx, 'base', 'megamat', 'P3')
        assert M.parse_tag(t) == (ctx, 'base', 'megamat', 'P3') and M.CONTEXT_BASE[ctx] == 'F'
    t = M.read_tag('ZK64', 'E190d-L0-joint-f0-x2', 'megamat', 'real')
    assert M.parse_tag(t) == ('ZK64', 'E190d-L0-joint-f0-x2', 'megamat', 'real')
    with pytest.raises(ValueError):
        M.read_tag('Z', 'base', 'megamat', 'P3')


# ---------------------------------------------------------------------------
# the read list: a2's own file, behind the others; the wave's budget and the cap

def _a2_rows(n, ctx='ZQ4', step='zbase'):
    ws = list(M.ALL_WIRINGS)
    return [M._row(step, ctx, f'base{i // len(ws)}' if i >= len(ws) else 'base', ws[i % len(ws)], {}, kind='base')
            for i in range(n)]


def test_a2_rows_go_to_their_own_file_and_the_list_gives_both(monkeypatch):
    monkeypatch.setattr(M, 'free_glomeruli', lambda: ['A', 'B'])
    lock = {'amendment_a1': {}, 'amendment_a2': {}}
    cap, budgets = M.limits(lock)
    assert cap == M.A2_CAP == 3400 and budgets[M.A2_WAVE] == 1020 and budgets['2'] == 447
    main = M.map_rows('kcapl')
    M.append_reads(main, cap, budgets)
    rl = M.append_reads(_a2_rows(5), cap, budgets)
    assert len(rl) == 9 and list(rl['order']) == list(range(9))
    a2 = pd.read_csv(M.out_dir() / M.READ_LIST_A2, dtype=str)
    m = pd.read_csv(M.out_dir() / M.READ_LIST, dtype=str)
    assert len(a2) == 5 and set(a2['wave']) == {'a2'} and len(m) == 4 and 'a2' not in set(m['wave'])
    rl = M.append_reads(M.map_rows('aplkc'), cap, budgets)
    assert len(rl) == 13 and len(pd.read_csv(M.out_dir() / M.READ_LIST_A2)) == 5
    assert list(M.read_list().sort_values('order')['order']) == list(range(13))
    with pytest.raises(RuntimeError):            # under a1's limits a2's wave has no budget
        M.append_reads(_a2_rows(8)[5:], *M.limits({'amendment_a1': {}}))
    with pytest.raises(RuntimeError):
        M.append_reads(_a2_rows(8)[5:], cap=14, budgets=budgets)
    with pytest.raises(RuntimeError):
        M.append_reads(_a2_rows(8)[5:], cap=cap, budgets=dict(budgets, a2=6))
    assert len(M.read_list()) == 13


def test_the_identities_gate_only_a2s_reads(monkeypatch):
    lock = {'sha256': 'a' * 64, 'amendment_a2': {}}
    rec = dict(lock_sha256='a' * 64, **{k: dict(exact=True) for k in M.IDENTITIES + (M.L1_IDENTITY,)})
    M._write_json(M.identity_path(), rec)
    monkeypatch.setattr(M, 'identities_of_record', lambda row: {})
    from experiments import E134_population_baseline as B
    monkeypatch.setattr(B, 'claim', lambda *a, **k: False)
    assert not M.a2_open(lock)
    assert M.read(dict(tag='L0-base_megamat_P1', context='L0', panel='megamat', wave='2'), 'x-1', lock) is None
    with pytest.raises(RuntimeError):
        M.read(dict(tag='ZQ4-base_megamat_P1', context='ZQ4', panel='megamat', wave='a2'), 'x-1', lock)
    with pytest.raises(RuntimeError):           # an a2 read in L1 waits on a2's identities as well
        M.read(dict(tag='L1-base_megamat_P1', context='L1', panel='megamat', wave='a2'), 'x-1', lock)
    rec.update(Zunits=dict(exact=True), Zhalves=dict(exact=False))
    M._write_json(M.identity_path(), rec)
    assert Z.identity_state(lock) == 'failed' and M.identity_state(lock) == 'exact'
    with pytest.raises(RuntimeError):
        M.read(dict(tag='ZQ4-base_megamat_P1', context='ZQ4', panel='megamat', wave='a2'), 'x-1', lock)
    rec['Zhalves'] = dict(exact=True)
    M._write_json(M.identity_path(), rec)
    assert M.a2_open(lock)
    assert M.read(dict(tag='ZQ4-base_megamat_P1', context='ZQ4', panel='megamat', wave='a2'), 'x-1', lock) is None
    with pytest.raises(RuntimeError):           # a lane whose lock does not hold a2
        M.read(dict(tag='ZQ4-base_megamat_P1', context='ZQ4', panel='megamat', wave='a2'), 'x-1',
               {'sha256': 'a' * 64})


def test_a_lane_takes_a2s_reads_behind_the_others_and_only_when_open(monkeypatch):
    monkeypatch.setattr(M, 'free_glomeruli', lambda: ['A', 'B'])
    lock = {'sha256': 'a' * 64, 'amendment_a1': {}, 'amendment_a2': {}}
    cap, budgets = M.limits(lock)
    M.append_reads(M.map_rows('kcapl'), cap, budgets)
    M.append_reads(_a2_rows(3), cap, budgets)
    M.append_reads(M.map_rows('aplkc'), cap, budgets)
    rec = dict(lock_sha256='a' * 64, **{k: dict(exact=True) for k in M.IDENTITIES + (M.L1_IDENTITY,)})
    M._write_json(M.identity_path(), rec)
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(M, 'check_listed', lambda rl, lock: None)
    seen = []

    def fake_read(row, lane, lock, reclaim=False, done=None):
        seen.append(row['tag'])
        return None
    monkeypatch.setattr(M, 'read', fake_read)
    M.part_read('x-1', log=lambda *a: None)
    assert len(seen) == 8 and not any(t.startswith('ZQ4') for t in seen)
    seen.clear()
    rec.update(Zunits=dict(exact=True), Zhalves=dict(exact=True))
    M._write_json(M.identity_path(), rec)
    M.part_read('x-1', log=lambda *a: None)
    assert len(seen) == 11 and all(t.startswith('ZQ4') for t in seen[-3:])
    seen.clear()
    M.part_read('x-1', reverse=True, log=lambda *a: None)
    assert [t.startswith('ZQ4') for t in seen] == [False] * 8 + [True] * 3
    assert seen[-3:] == [r['tag'] for r in _a2_rows(3)][::-1]


def test_a2s_first_rows_follow_their_rules(monkeypatch):
    monkeypatch.setattr(M, 'free_glomeruli', lambda: ['A', 'B'])
    rows = Z.zlmap_rows()
    assert len(rows) == 2 * 5 and {r['context'] for r in rows} == {'ZQ4'} and {r['wiring'] for r in rows} == {'real'}
    rows += Z.zmap_rows('ZH2', 2)
    assert sum(r['step'] == 'zmap' for r in rows) == 2 * 4 * 2
    rows += Z.zbase_rows(['ZQ4', 'ZC12'])
    assert sum(r['step'] == 'zbase' for r in rows) == 8 + 5 + 3
    Z.check_first_rows(rows)
    zm = next(r for r in rows if r['step'] == 'zmap')
    with pytest.raises(RuntimeError):
        Z.check_first_rows([dict(zm, point='c1')])
    with pytest.raises(RuntimeError):
        Z.check_first_rows([dict(rows[0], context='L0')])
    lock = {'amendment_a2': dict(reads=dict(listed=[{k: r.get(k, '') for k in Z.A2_LISTED_KEYS} for r in rows]))}
    Z.check_rows(rows, lock)
    with pytest.raises(RuntimeError):
        Z.check_rows([dict(zm, profiles=json.dumps({zm['site']: [zm['label'], '0' * 64]}))], lock)
    assert len(Z.plan_rows(lock)) == len(rows)


def test_the_fold_and_carried_points(monkeypatch):
    rl = pd.DataFrame([dict(label=f'E190d-L0-joint-f{i}-x2', step='fold', fit='L0-joint', point=f'fold{i}',
                            profiles=json.dumps({'aplkc': [f'E190d-L0-joint-f{i}-x2-aplkc', 'a' * 64]}))
                       for i in range(4)]
                      + [dict(label='E190f-L0-joint-s1-free-x2', step='fit', fit='L0-joint', point='',
                              profiles=json.dumps({'aplkc': ['p', 'b' * 64]}))])
    step = dict(k=1, accepted='E190f-L0-joint-s1-free-x2', labels={}, losses={})
    fits = dict(fits={'L0-joint': dict(status='ended', loss0=1.0, steps=[step])})
    pts = Z.fold_points(fits, rl)
    assert pts == {**{f'fold{i}': f'E190d-L0-joint-f{i}-x2' for i in range(4)}, 'step1': 'E190f-L0-joint-s1-free-x2'}
    rows = Z.fold_carry_rows(pts, rl, 'ZK64')
    assert len(rows) == 20 and {r['wiring'] for r in rows} == set(M.S_WIRINGS) and {r['half'] for r in rows} == {'fit'}
    assert json.loads(rows[0]['profiles']) == {'aplkc': ['E190d-L0-joint-f0-x2-aplkc', 'a' * 64]}
    Z.check_first_rows(rows)


# ---------------------------------------------------------------------------
# piece B: the compartment-gain cells, their steps, the controls' order, the carried folds and the classes

def _zone_cell(n=3, n_odors=10, per=4, seed=5, partition='ZR3'):
    """A planted compartment-gain cell: each site's columns summing to 0 (a common gain does nothing), the base's
    residuals at a planted optimum whose gains sum to 0 at each site."""
    rng = np.random.default_rng(seed)
    odors = [(f'o{i}',) for i in range(n_odors) for _ in range(per)]
    k = 4 * n
    names = [f'{z}:c{j}' for z in M.Z_SITES for j in range(n)]
    CM = M.CellMap(cell='zgR3', context=partition, names=names, to_gains=np.eye(k), A=np.zeros((len(odors), k)),
                   r0=np.zeros(len(odors)), r0_perm={}, odors=odors, stage=np.array(['kc_soma'] * len(odors)),
                   stages=('kc_soma',), space='compartment', partition=partition)
    P = Z.zero_sum_projection(CM)
    CM.A = rng.normal(size=(len(odors), k)) @ P * 0.1
    x = P @ rng.uniform(-0.6, 0.6, k)
    CM.r0 = -CM.A @ x
    CM.r0_perm = {i: rng.permutation(CM.r0) for i in range(20)}
    return CM, x


def test_a_compartment_gain_cell_reaches_the_planted_optimum():
    CM, x_true = _zone_cell()
    for idx in Z.site_blocks(CM).values():
        assert np.allclose(CM.A[:, idx].sum(axis=1), 0.0, atol=1e-12)
    one = lambda z, g, r: 1.0
    c = M.solve_candidates(CM, np.zeros(CM.k), np.atleast_2d(CM.r0), CM.A, 'true', scale_of=one)
    assert set(c) == {'ridge', 'free'}
    assert np.allclose(c['free']['x'], x_true, atol=1e-8)
    for idx in Z.site_blocks(CM).values():
        assert abs(c['free']['x'][idx].sum()) < 1e-10           # the minimum norm: no common gain at a site
    pts = M.candidate_points(CM, np.zeros(CM.k), c)
    assert np.allclose(pts['free'][1.0], x_true, atol=1e-8)
    loss_r = np.linalg.norm(CM.r0 + CM.A @ c['ridge']['x'])
    assert loss_r < np.linalg.norm(CM.r0)


def test_a_compartment_steps_free_scaling_is_by_site():
    CM, _ = _zone_cell()
    step = np.linspace(-1, 1, CM.k)
    seen = {}

    def scale_of(z, g, r):
        seen[z] = len(g)
        return 3.0 if z == 'zaplclaw' else 1.0
    out, rec = M.free_step_scale(CM, step, scale_of=scale_of)
    assert sorted(seen) == sorted(M.Z_SITES) and set(seen.values()) == {3}
    b = Z.site_blocks(CM)
    assert np.allclose(out[b['zaplclaw']], 3.0 * step[b['zaplclaw']]) and np.allclose(out[b['zaplbouton']],
                                                                                      step[b['zaplbouton']])


def test_an_a2_fit_lists_its_steps_in_wave_a2_with_files_by_compartment():
    CM, _ = _zone_cell()
    fit = M.new_fit('ZR3-zgR3', 'zgR3', 'true', 'true', CM, context='ZR3')
    fit['a2'] = True
    rows = M.list_step(fit, CM, CM.A, np.atleast_2d(CM.r0), scale_of=lambda z, g, r: 1.0)
    assert len(rows) == 24 and {r['step'] for r in rows} == {'zfit'} and {r['context'] for r in rows} == {'ZR3'}
    assert all(M.STEP_WAVE[r['step']] == 'a2' for r in rows)
    r = rows[0]
    prof = M.row_profiles(r)
    assert set(prof) <= set(M.Z_SITES) and all(isinstance(v, Z.ZProfile) and v.partition == 'ZR3'
                                                for v in prof.values())
    x = np.asarray(fit['steps'][0]['labels'][r['candidate']][M.mult_label(float(r['size']))]['x'])
    for z, idx in Z.site_blocks(CM).items():
        if z in prof:
            got = np.zeros(len(idx))
            got[prof[z].scores.index.to_numpy()] = prof[z].scores.to_numpy()
            assert np.allclose(got, x[idx])
    assert M.fit_step(fit, 'fold') == 'zfoldc' and M.fit_step(dict(), 'fold') == 'fold'
    rr = Z.zpoint_rows('E190f-ZR3-zgR3-s1-free-x1', x, CM, 'zrand', M.T_WIRINGS, 'held', 'ZD3r2', partition='ZD3r2')
    pr = json.loads(rr[0]['profiles'])
    assert all(v[0].endswith('-ZD3r2') for v in pr.values()) and rr[0]['context'] == 'ZD3r2'
    assert all(Z.load_zprofile(v[0], z, v[1]).partition == 'ZD3r2' for z, v in pr.items())


def test_the_carried_folds_use_the_contexts_own_base(monkeypatch):
    monkeypatch.setattr(M, 'point_residuals', lambda cm, v, t: np.atleast_2d(v))
    CM, _ = _zone_cell(n_odors=4)
    folds = [['o0'], ['o1'], ['o2'], ['o3']]
    base = CM.r0 * 1.2
    vals = {**{f'fold{i}': base * 0.8 for i in range(4)}, 'step1': base * 0.6}
    k = Z.carried_keep(base, CM, folds, vals)
    assert np.isclose(k['keep_share'], 0.2 / 0.4) and k['carries'] is True
    other = Z.carried_keep(CM.r0, CM, folds, vals)        # the family's base in its place gives another share
    assert not np.isclose(other['keep_share'], k['keep_share'])


def _ended(fid, cell, ctx, label='E190f-x-s1-free-x1', x=None):
    return dict(fit=fid, cell=cell, context=ctx, kind='true', status='ended', a2=True, loss0=1.0, loss=0.9, k=1,
                guarded=dict(status='none'),
                steps=[dict(k=1, accepted=label, labels={'free': {'1': dict(label=label, size=1.0, x=list(x or []))}},
                            losses={label: 0.9})])


def test_no_label_draw_or_permuted_fit_before_the_folds_hold(monkeypatch, planted_free_a2):
    CM, _ = _zone_cell(n=2, partition='ZH2')
    states = {}
    monkeypatch.setattr(Z, 'a2_fit_state', lambda f, CM_, lock, g, log=print: states.get(f['fit']))
    monkeypatch.setattr(M, 'row_gains_label', lambda lab: np.random.default_rng(3).normal(size=180) * 0.3)
    jid = 'ZQ4-joint'
    fits = dict(order=[jid], fits={jid: _ended(jid, 'joint', 'ZQ4', 'E190f-ZQ4-joint-s1-free-x1')})
    maps = {M.map_key('joint', 'ZQ4'): CM}
    g2 = {}
    lock = dict(sha256='a' * 64, amendment_a2=dict(contexts={'ZH2': dict(n=2), 'ZR3': dict(n=3), 'ZQ4': dict(n=4)}))
    rows = Z.a2_controls(fits, g2, maps, pd.DataFrame(columns=list(M.READ_COLUMNS)), lock, log=lambda *a: None)
    assert rows == [] and 'joint_controls' not in g2 and len(fits['order']) == 1          # the folds not read yet
    states[jid] = dict(label='E190f-ZQ4-joint-s1-free-x1', holds_on_T=True, holds_on_odors=False, change_T_a=-0.05)
    rows = Z.a2_controls(fits, g2, maps, pd.DataFrame(columns=list(M.READ_COLUMNS)), lock, log=lambda *a: None)
    assert rows == [] and g2['joint_controls']['listed'] is False and len(fits['order']) == 1
    g2.clear()
    states[jid]['holds_on_odors'] = True
    rows = Z.a2_controls(fits, g2, maps, pd.DataFrame(columns=list(M.READ_COLUMNS)), lock, log=lambda *a: None)
    assert len(rows) == M.N_LABEL_DRAWS * 4 and {r['step'] for r in rows} == {'zlabel'}
    assert {r['context'] for r in rows} == {'ZQ4'} and g2['joint_controls']['listed'] is True
    assert [f for f in fits['order'] if fits['fits'][f]['kind'] == 'perm'] == ['ZQ4-joint-pA', 'ZQ4-joint-pB']
    assert all(fits['fits'][f]['a2'] for f in fits['order'])
    # the compartment-gain points: only once every one's folds are read; the largest fall on T against half a
    for c, x in Z.GAIN_CELLS.items():
        fid = M.fit_id(c, context=x)
        n = lock['amendment_a2']['contexts'][x]['n']
        fits['fits'][fid] = _ended(fid, c, x, f'E190f-{fid}-s1-free-x1', list(np.linspace(-0.2, 0.2, 4 * n)))
        fits['order'].append(fid)
        maps[M.map_key(c, x)] = _zone_cell(n=n, partition=x)[0]
    states['ZH2-zgH2'] = dict(label='E190f-ZH2-zgH2-s1-free-x1', holds_on_T=True, holds_on_odors=True,
                              change_T_a=-0.03)
    rows = Z.a2_controls(fits, g2, maps, pd.DataFrame(columns=list(M.READ_COLUMNS)), lock, log=lambda *a: None)
    assert rows == [] and 'gain_controls' not in g2
    states['ZR3-zgR3'] = dict(label='E190f-ZR3-zgR3-s1-free-x1', holds_on_T=True, holds_on_odors=None,
                              change_T_a=-0.09)
    states['ZQ4-zgQ4'] = dict(label='E190f-ZQ4-zgQ4-s1-free-x1', holds_on_T=False, holds_on_odors=True,
                              change_T_a=-0.10)
    monkeypatch.setattr(Z, 'context_record', lambda ctx, lk: lk['amendment_a2']['contexts'][ctx])
    rows = Z.a2_controls(fits, g2, maps, pd.DataFrame(columns=list(M.READ_COLUMNS)), lock, log=lambda *a: None)
    assert g2['gain_controls']['fit'] == 'ZH2-zgH2' and g2['gain_controls']['random'] == ['ZD2r1', 'ZD2r2', 'ZD2r3']
    assert len(rows) == 3 * 8 and {r['step'] for r in rows} == {'zrand'}
    assert 'ZH2-zgH2-pA' in fits['fits'] and 'ZR3-zgR3-pA' not in fits['fits']


@pytest.fixture
def planted_free_a2(monkeypatch):
    free = [f'g{i:02d}' for i in range(36)]
    monkeypatch.setattr(M, 'free_glomeruli', lambda: list(free))
    return free


def _v(by_wiring):
    return {w: dict(stage=v) for w, v in by_wiring.items()}


def test_a2s_classes_on_planted_tables():
    F0 = M._e136()
    T = list(M.T_WIRINGS)
    fam = _v({w: 1.05 for w in T})
    nothing = _v({w: 1.05 + 0.005 * (i - 1.5) for i, w in enumerate(T)})
    moves = _v({w: 1.00 - 0.002 * i for i, w in enumerate(T)})
    noisy = _v({w: 1.05 + (0.1 if i % 2 else -0.16) for i, w in enumerate(T)})
    vals = {'T_b': {F0.FAMILY: fam, 'ZH2-base': nothing, 'ZQ4-base': moves, 'ZR3-base': noisy},
            'T_a': {F0.FAMILY: fam, 'ZH2-base': nothing, 'ZQ4-base': moves, 'ZR3-base': noisy}}
    assert Z.change_class(vals, 'ZH2-base', F0.FAMILY, 'T_b')['within'] is True
    assert Z.change_class(vals, 'ZQ4-base', F0.FAMILY, 'T_b')['beyond'] is True
    assert Z.change_class(vals, 'ZR3-base', F0.FAMILY, 'T_b')['beyond'] is False
    ctxs = {c: dict(read=True, partition=c[1:], n=2, reads_on=['real'] + T) for c in ('ZH2', 'ZQ4', 'ZR3')}
    ctxs['ZL4'] = dict(read=False, partition='L4', n=4, reads_on=[])
    lock = dict(amendment_a2=dict(contexts=ctxs))
    rows = {r['context']: r for r in Z.context_rows(vals, {}, {'ZQ4-base': dict(cls='improves', improves=True)}, {},
                                                    lock)}
    assert sorted(rows) == ['ZH2', 'ZQ4', 'ZR3']
    assert rows['ZH2']['does_nothing'] is True and rows['ZH2']['moves_megamat'] is False
    assert rows['ZQ4']['moves_megamat'] is True and rows['ZQ4']['toward_flies'] is True
    assert rows['ZR3']['does_nothing'] is False and rows['ZR3']['moves_megamat'] is False
    o = Z.order_class(_v({'real': 0.80, **{w: 0.95 for w in T}}), _v({'real': 0.95, **{w: 0.95 for w in T}}))
    assert o['orders'] is True
    o = Z.order_class(_v({'real': 0.94, **{w: 0.95 for w in T}}), _v({'real': 0.95, **{w: 0.95 for w in T}}))
    assert o['orders'] is False


def test_a2s_outcome_letters_on_planted_rows():
    crow = [dict(context='ZH2', does_nothing=True, moves_megamat=False, toward_flies=None),
            dict(context='ZQ4', does_nothing=True, moves_megamat=False, toward_flies=None)]
    joint = dict(fit='ZQ4-joint', kind='record', label='j', gains_space='glomerulus', falls_where_fitted=True,
                 holds_on_T=True, holds_on_odors=False, improves_and_holds=False, folds=dict(keep_share=-0.1))
    gain = dict(fit='ZH2-zgH2', kind='record', label='g', gains_space='compartment', falls_where_fitted=False,
                holds_on_T=False, holds_on_odors=None, improves_and_holds=False)
    frows = [dict(context='L0', carries=False), dict(context='L1', carries=False), dict(context='ZK64', carries=True)]
    ca, L = Z.a2_letters(crow, [joint, gain], frows, [False, False, False], 'exact', 'b')
    assert L['y'] is False and L['p'] is True and L['q'] == dict(moves=[], toward=[])
    assert L['r'] is True and L['s'] is False and L['t'] is True and L['u'] is True
    assert L['v'] == dict(falls=False, holds_on_T=False, holds_on_odors=None)
    assert L['a'] == dict(a2=False, entry='b')
    assert ca['coupled_units_carry'] is False and ca['merged_units_carry'] is True
    assert ca['larger_units_keep']['quadrants'] == -0.1 and ca['few_gains_fit_nothing'] is True
    crow[1].update(does_nothing=False, moves_megamat=True, toward_flies=True)
    ca, L = Z.a2_letters(crow, [joint], frows[:2], [True, None, False], 'failed', 'b')
    assert L['y'] is True and L['p'] is False and L['q'] == dict(moves=['ZQ4'], toward=['ZQ4'])
    assert L['t'] is None and L['u'] is None and L['v']['falls'] is None
