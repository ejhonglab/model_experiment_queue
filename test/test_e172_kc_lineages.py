"""E172, the hemibrain's KC lineages read in the wiring and among the model's co-responders
(experiments/E172_kc_lineages.py and kcq/kc_lineages.py), on planted values."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E172_kc_lineages as E
from kcq import kc_lineages as KL

LINS = KL.LINEAGES


def _kcs(n: int = 400, seed: int = 0) -> pd.DataFrame:
    """A planted population of KCs: lineage, type, sector, fine type and the strata, all independent."""
    rng = np.random.default_rng(seed)
    idx = pd.Index(np.arange(1000, 1000 + n, dtype=np.int64), name='kc_id')
    out = pd.DataFrame(index=idx)
    out['lineage'] = rng.choice(LINS, n)
    out['kc_type'] = rng.choice(['ab', 'g', "a'b'"], n)
    out['zone_sector'] = rng.choice(['a2_pos', 'a3_pos', 'a2_neg', 'a3_neg'], n)
    out['zone_radial'] = rng.choice(['core', 'middle', 'shell'], n)
    out['fine_type'] = out['kc_type'] + rng.choice(['-1', '-2'], n)
    out['kc_type_sector'] = out['kc_type'] + '|' + out['zone_sector']
    out['cell'] = out['zone_radial'] + '/' + out['zone_sector']
    out['kc_type_cell'] = out['kc_type'] + '|' + out['cell']
    return out


def test_loader(tmp_path):
    p = tmp_path / 'lin.csv'
    p.write_text('bodyId,Type,Instance,VH_Lineage\n11,KCab-c,KCab-c_R,MBp1\n12,KCg-m,KCg-m_R,MBp3\n13,KCg-d,KCg-d_R,\n')
    t = KL.load_kc_lineages(p)
    assert list(t.index) == [11, 12, 13] and t.index.name == 'kc_id'
    assert t.loc[11, 'lineage'] == 'MBp1' and t.loc[12, 'kc_subtype'] == 'KCg-m' and pd.isna(t.loc[13, 'lineage'])
    assert t.attrs['sha256'] == KL.file_sha256(p)
    assert KL.load_kc_lineages(p, expected_sha256=t.attrs['sha256']) is not None
    with pytest.raises(ValueError):
        KL.load_kc_lineages(p, expected_sha256='0' * 64)
    s = KL.kc_lineage([12, 99], t)
    assert s.loc[12] == 'MBp3' and pd.isna(s.loc[99])
    (tmp_path / 'bad.csv').write_text('bodyId,Type,Instance,VH_Lineage\n11,KCab-c,KCab-c_R,MBp9\n')
    with pytest.raises(ValueError):
        KL.load_kc_lineages(tmp_path / 'bad.csv')
    (tmp_path / 'dup.csv').write_text('bodyId,Type,Instance,VH_Lineage\n11,KCab-c,x,MBp1\n11,KCab-c,x,MBp2\n')
    with pytest.raises(ValueError):
        KL.load_kc_lineages(tmp_path / 'dup.csv')


def test_planted_class_share_and_permuted_none():
    """A planted class with a known share returns it; the class permuted among the KCs reads 'none' over eight
    wirings, and the planted class reads 'carries', standing within KC type and beyond place."""
    kcs = _kcs(400)
    # four lineages of 100 KCs each, means 1 to 4, within-lineage deviations +-1 balanced: share 500 / 900
    kcs['lineage'] = np.repeat(LINS, 100)
    kcs['n_odors'] = np.repeat([1.0, 2.0, 3.0, 4.0], 100) + np.tile([1.0, -1.0], 200)
    r = E.class_rows(kcs, 'lineage', None, counts=('record',), scopes=('all',), n_perm=50)[0]
    assert r['share'] == pytest.approx(500 / 900, abs=1e-12)
    assert r['within_share'] == pytest.approx(500 / 900, abs=1e-12)
    rows, null = [], []
    rng = np.random.default_rng(1)
    for i in range(8):
        rows.append(dict(wiring=f'w{i}', **E.class_rows(kcs, 'lineage', None, counts=('record',), scopes=('all',),
                                                        n_perm=100, seed=i)[0]))
        k2 = kcs.copy()
        k2['lineage'] = rng.permutation(k2['lineage'].to_numpy())
        null.append(dict(wiring=f'w{i}', **E.class_rows(k2, 'lineage', None, counts=('record',), scopes=('all',),
                                                        n_perm=100, seed=i)[0]))
    v = E.verdict_row(pd.DataFrame(rows))
    assert v['verdict'] == 'carries' and v['stands_within_type'] and v['stands_beyond_place']
    vn = E.verdict_row(pd.DataFrame(null))
    assert vn['verdict'] == 'none' and not vn['stands_within_type']


def test_permutations_within_strata_keep_counts():
    rng = np.random.default_rng(0)
    codes = rng.integers(0, 4, 500)
    strata = rng.choice(['a', 'b', 'c'], 500)
    groups = E.strata_groups(strata)
    for _ in range(5):
        p = E.permute_within(codes, groups, rng)
        for s in 'abc':
            m = strata == s
            assert np.array_equal(np.bincount(p[m], minlength=4), np.bincount(codes[m], minlength=4))
        assert not np.array_equal(p, codes)
    allp = E.permute_within(codes, None, rng)
    assert np.array_equal(np.bincount(allp, minlength=4), np.bincount(codes, minlength=4))
    with pytest.raises(ValueError):
        E.strata_groups(['a', None])


def _claws(kcs: pd.DataFrame, rng, favour: float = 0.0) -> pd.DataFrame:
    """Six claws per KC on 30 glomeruli; with `favour`, MBp1's claws go to G00 with that probability."""
    gl = np.array([f'G{i:02d}' for i in range(30)])
    kc = np.repeat(kcs.index.to_numpy(), 6)
    g = rng.choice(gl, len(kc))
    if favour:
        m = (kcs['lineage'].reindex(kc).to_numpy() == 'MBp1') & (rng.random(len(kc)) < favour)
        g[m] = 'G00'
    return pd.DataFrame({'kc_id': kc, 'glomerulus': g})


def _within_type(claws: pd.DataFrame, kcs: pd.DataFrame, seed: int) -> pd.DataFrame:
    """The claws' glomeruli permuted among the claws of each KC type (the P wirings' draw)."""
    rng = np.random.default_rng(seed)
    t = kcs['kc_type'].reindex(claws.kc_id).to_numpy()
    g = claws.glomerulus.to_numpy().copy()
    for tt in np.unique(t):
        m = np.flatnonzero(t == tt)
        g[m] = g[m][rng.permutation(len(m))]
    return claws.assign(glomerulus=g)


def test_planted_wiring_samples_differently_and_redrawn_blind():
    kcs = _kcs(600, seed=2)
    rng = np.random.default_rng(3)
    real = _claws(kcs, rng, favour=0.4)
    r = E.wiring_statistic(real, kcs, n_perm=200)
    assert r['n_claws'] == 3600 and r['n_kcs'] == 600
    names = E.sample_differently(r)
    assert names['sample_differently'] and names['beyond_place']
    redrawn = [E.wiring_statistic(_within_type(real, kcs, s), kcs, n_perm=200) for s in range(7)]
    assert E.lineage_blind(redrawn)['blind']
    # with no planted preference the real wiring does not sample differently
    flat = E.wiring_statistic(_claws(kcs, np.random.default_rng(4)), kcs, n_perm=200)
    assert not E.sample_differently(flat)['sample_differently']
    # a KC without a lineage takes no part
    k2 = kcs.copy()
    k2.loc[k2.index[:10], 'lineage'] = np.nan
    assert E.wiring_statistic(real, k2, n_perm=5)['n_claws'] == 3600 - 60


def test_v_codes_is_the_clone_proxys_cramers_v():
    from analyses import kc_clone_proxy as CP
    rng = np.random.default_rng(5)
    a, b = rng.choice(list('abcde'), 300), rng.choice(LINS, 300)
    assert E.cramers_v(a, b) == pytest.approx(CP.cramers_v(a, b), abs=1e-12)
    assert E.cramers_v(a, a) == pytest.approx(1.0)


def test_proxy_planted_relabelling_matches():
    kcs = _kcs(800, seed=6)
    perm = {'MBp1': 'u3', 'MBp2': 'u1', 'MBp3': 'u4', 'MBp4': 'u2'}
    groups = kcs['lineage'].map(perm)
    cls = pd.Series(np.random.default_rng(7).choice(E.PROXY_CLASSES, len(kcs)), index=kcs.index)
    conf = pd.Series(np.random.default_rng(8).random(len(kcs)) < 0.8, index=kcs.index)
    m = E.proxy_match(groups, kcs['lineage'], cls, conf)
    assert m['mapping'] == {u: g for g, u in perm.items()} and m['agreement'] == 1.0
    assert all(c['share'] == 1.0 and c['verdict'] == 'matches' and c['own_verdict'] == 'matches'
               for c in m['classes'].values())
    scrambled = pd.Series(np.random.default_rng(9).choice(E.PROXY_UNITS, len(kcs)), index=kcs.index)
    ms = E.proxy_match(scrambled, kcs['lineage'], cls, conf)
    assert all(c['verdict'] == 'does not match' for c in ms['classes'].values())
    assert E.proxy_verdict(0.8) == 'partly' and E.proxy_verdict(0.9) == 'matches'
    assert E.proxy_verdict(0.69) == 'does not match'


def test_count_rows_planted():
    rng = np.random.default_rng(10)
    n = 120
    table = pd.DataFrame({'kc_subtype': rng.choice(['KCab-c', 'KCg-m'], n), 'instance': 'x',
                          'lineage': np.repeat(LINS, 30)}, index=pd.Index(np.arange(n, dtype=np.int64), name='kc_id'))
    zones = pd.DataFrame({'zone_sector': rng.choice(['a2_pos', 'a3_pos', 'a2_neg', 'a3_neg'], 100),
                          'zone_radial': rng.choice(['core', 'middle', 'shell'], 100)},
                         index=pd.Index(np.arange(10, 110, dtype=np.int64), name='kc_id'))
    z = zones.assign(lineage=table.lineage.reindex(zones.index))
    counts = dict(n_kcs=n, per_lineage={g: 30 for g in LINS}, zone_table_kcs=100, zone_table_with_lineage=100,
                  table_not_in_zone_table=20)
    ct = {}
    for g in LINS:
        x = z[z.lineage == g]
        sec = x.zone_sector.value_counts()
        top = sec[sec == sec.max()].sort_index()
        th = x.zone_radial.value_counts()
        ct[g] = dict(n=len(x), largest_sector=top.index[0], largest_share=round(top.iloc[0] / len(x), 2),
                     thirds=tuple(int(th.get(t, 0)) for t in ('core', 'middle', 'shell')))
    rows = E.count_rows(table, zones, counts, ct, beside={})
    assert rows.passed.all() and (rows.role == 'identity').all()
    ct['MBp2'] = dict(ct['MBp2'], n=ct['MBp2']['n'] + 1)
    rows = E.count_rows(table, zones, counts, ct, beside={})
    assert rows.loc[~rows.passed, 'what'].tolist() == ['MBp2_in_zone_table']


def test_lock_sha_rule():
    rec = dict(a=1, b=[1, 2], time='x', host='y')
    s = E._lock_sha(rec)
    assert s == E._lock_sha(dict(rec, time='z', host='w', sha256='q'))
    assert s != E._lock_sha(dict(rec, a=2))
    import hashlib
    assert s == hashlib.sha256(json.dumps(dict(a=1, b=[1, 2]), sort_keys=True).encode()).hexdigest()


def test_kckc_within_lineage():
    from experiments import E167_calyx_neighbourhood_kckc as E167
    kcs = _kcs(200, seed=11)
    lin = kcs['lineage']
    codes, uniq = pd.factorize(lin, sort=True)
    rng = np.random.default_rng(12)
    A = rng.random((200, 200)) * (rng.random((200, 200)) < 0.1)
    z = E167.zone_summary(A, {'lineage': lin.to_numpy(dtype=object)})[0]
    assert E.within_weight_share(A, codes, len(uniq)) == pytest.approx(z['weight_share'], abs=1e-12)
    assert E.within_pair_share(codes, len(uniq)) == pytest.approx(z['pair_share'], abs=1e-12)
    same = (codes[:, None] == codes[None, :])
    B = A * same
    r = E.kckc_table(B, lin, {'within': kcs['kc_type'], 'place': kcs['kc_type_sector'], 'all': None}, n_perm=100)
    assert r['weight_share'] == pytest.approx(1.0) and r['within_above'] and r['place_above'] and r['all_above']
    rn = E.kckc_table(A, lin, {'within': kcs['kc_type']}, n_perm=100)
    assert rn['ratio'] == pytest.approx(rn['weight_share'] / rn['pair_share'])


def test_richest_lineage_and_outcome_letter():
    kcs = _kcs(400, seed=13)
    k = pd.Series(np.where(kcs.lineage == 'MBp3', 6.0, 1.0), index=kcs.index)
    assert E.richest_lineage(kcs['lineage'], k)[0] == 'MBp3'
    ok = dict(holds=False)
    assert E.outcome_letter(False, dict(verdict='carries'), ok) == 'z'
    assert E.outcome_letter(True, dict(verdict='carries'), ok) == 'a'
    assert E.outcome_letter(True, dict(verdict='a handle', stands_within_type=True), ok) == 'b'
    assert E.outcome_letter(True, dict(verdict='a handle', stands_within_type=False), ok) == 'd'
    assert E.outcome_letter(True, dict(verdict='none'), dict(holds=True)) == 'c'
    assert E.outcome_letter(True, dict(verdict='none'), ok) == 'd'


def test_own_wiring():
    rows = pd.DataFrame(dict(wiring=list(E.WIRINGS), share=[0.05] + [0.01] * 7, within_perm_p95=[0.02] * 8))
    o = E.own_wiring(rows)
    assert o['holds'] and o['read']
    assert not E.own_wiring(rows.assign(share=[0.05, 0.06] + [0.01] * 6))['holds']
    assert not E.own_wiring(rows[rows.wiring != E.REAL])['holds']
    r = E.on_its_own_wiring(o, {'a': dict(holds=True), 'b': dict(holds=True), 'c': dict(holds=False)})
    assert r['holds'] and r['n_other'] == 2
    assert not E.on_its_own_wiring(o, {'a': dict(holds=True), 'b': dict(holds=False), 'c': dict(holds=False)})['holds']


def test_lineage_and_axis_tables():
    kcs = _kcs(500, seed=14)
    # a lineage that follows the sector, and a coordinate that follows the lineage
    kcs['zone_sector'] = kcs['lineage'].map(dict(zip(LINS, ['a2_pos', 'a3_pos', 'a2_neg', 'a3_neg'])))
    kcs['kc_type_sector'] = kcs['kc_type'] + '|' + kcs['zone_sector']
    kcs['c1'] = kcs['lineage'].map(dict(zip(LINS, [0.0, 1.0, 2.0, 3.0]))) + np.random.default_rng(15).normal(0, .5, 500)
    v = E.lineage_v_table(kcs, 'zone_sector', n_perm=100)
    assert v['value'] == pytest.approx(1.0) and v['all_above'] and v['within_above']
    a = E.lineage_axis_table(kcs, 'c1', n_perm=100)
    assert a['value'] > 0.5 and a['all_above'] and a['within_above']
    n = E.lineage_v_table(kcs, 'zone_radial', n_perm=100)
    assert not n['all_above']


# ---------------------------------------------------------------------------
# the ruling's edits (notes/E172_rulings.md, edit 10)

def test_planted_wiring_by_fine_type_is_not_above_the_fine_types_permutations():
    """Lineages that differ only in their fine types: 'sample differently' (within KC type), and not above the fine
    type's permutations."""
    rng = np.random.default_rng(22)          # (seed 20 lies above the fine type's 95th percentile, 1 time in 20)
    kcs = _kcs(900, seed=23)
    fine1 = kcs['fine_type'].str.endswith('-1').to_numpy()
    lin = np.where(fine1 & (rng.random(900) < 0.7), 'MBp1', rng.choice(LINS[1:], 900))
    kcs['lineage'] = lin
    gl = np.array([f'G{i:02d}' for i in range(30)])
    kc = np.repeat(kcs.index.to_numpy(), 6)
    g = rng.choice(gl, len(kc))
    f1 = kcs['fine_type'].reindex(kc).str.endswith('-1').to_numpy()
    g[f1 & (rng.random(len(kc)) < 0.4)] = 'G00'
    claws = pd.DataFrame({'kc_id': kc, 'glomerulus': g})
    r = E.wiring_statistic(claws, kcs, n_perm=200)
    names = E.sample_differently(r)
    assert names['sample_differently'] and not names['above_fine']
    nt = E.near_ties('d', 'd', 'd', dict(verdict='none', need=6, n_wirings=8, n_carries=0, n_above_perm=0), {}, {},
                     None, names)
    assert any('fine type' in x for x in nt)


def test_cell_stratum_keeps_every_cells_counts():
    kcs = _kcs(300, seed=22)
    zones = kcs[['zone_radial', 'zone_sector']].copy()
    lt = pd.DataFrame({'lineage': kcs['lineage'], 'kc_subtype': kcs['fine_type']})
    fr = E.kcs_frame(list(kcs.index), kcs['kc_type'].to_numpy(), lt, zones)
    assert (fr['kc_type_cell'] == fr['kc_type'] + '|' + fr['zone_radial'] + '/' + fr['zone_sector']).all()
    assert E.stratum_column('cell') == 'kc_type_cell' and E.stratum_column('fine') == 'fine_type'
    assert E.stratum_column('all') is None
    codes, _ = pd.factorize(fr['lineage'], sort=True)
    groups = E.strata_groups(fr['kc_type_cell'].to_numpy())
    rng = np.random.default_rng(0)
    p = E.permute_within(codes, groups, rng)
    for c in pd.unique(fr['kc_type_cell']):
        m = (fr['kc_type_cell'] == c).to_numpy()
        assert np.array_equal(np.bincount(p[m], minlength=4), np.bincount(codes[m], minlength=4))


def test_wiring_classes_planted():
    ids = np.arange(100, 140, dtype=np.int64)
    n = np.array([(i % 12) + 1 for i in range(40)])
    claws = pd.DataFrame({'kc_id': np.repeat(ids, n), 'glomerulus': 'G'})
    apl = pd.Series(np.arange(40, dtype=float)[::-1], index=ids)
    wc = E.wiring_classes('x', claws=claws, apl=apl)
    assert list(wc.index) == list(ids)
    assert wc['n_claws'].tolist() == [('10plus' if v >= 10 else str(v)) for v in n]
    assert wc['apl_weight'].tolist() == ['q4'] * 10 + ['q3'] * 10 + ['q2'] * 10 + ['q1'] * 10


def test_own_wiring_by_stratum():
    rows = pd.DataFrame(dict(wiring=list(E.WIRINGS), share=[0.05] + [0.01] * 7, within_perm_p95=[0.02] * 8,
                             place_perm_p95=[0.06] * 8, cell_perm_p95=[0.04] * 8))
    assert E.own_wiring(rows)['holds'] and E.own_wiring(rows, 'cell')['holds']
    assert not E.own_wiring(rows, 'place')['holds']
    assert E.own_wiring(rows, 'place')['p95'] == pytest.approx(0.06)


def test_proxy_permuted_shares():
    kcs = _kcs(800, seed=23)
    cls = pd.Series(np.random.default_rng(24).choice(E.PROXY_CLASSES, len(kcs)), index=kcs.index)
    conf = pd.Series(True, index=kcs.index)
    planted = kcs['lineage'].map({'MBp1': 'u2', 'MBp2': 'u3', 'MBp3': 'u4', 'MBp4': 'u1'})
    m = E.proxy_match(planted, kcs['lineage'], cls, conf, n_perm=100)
    for c in m['classes'].values():
        assert c['share'] == 1.0 and c['perm_p95'] < 0.5 and not c['differ']
    ind = pd.Series(np.random.default_rng(25).choice(E.PROXY_UNITS, len(kcs)), index=kcs.index)
    mi = E.proxy_match(ind, kcs['lineage'], cls, conf, n_perm=100)
    for c in mi['classes'].values():
        assert 0.15 < c['perm_mean'] < 0.4 and 0.2 < c['own_perm_mean'] < 0.45
        assert c['share'] < 0.5


def test_part_o_guard_refuses_a_changed_value():
    saved = pd.DataFrame([dict(wiring=w, reading=rd, k0=100, rate0=0.1, co0=2.5, strength0=0.9, level0=0.7)
                          for w in ('real', 'P1') for rd in ('held', 'unheld')])
    base = [dict(wiring=w, k0=100, rate0=0.1, co0=2.5, strength0=0.9, level0=0.7) for w in ('real', 'P1')]
    assert E.part_o_guard(base, saved).passed.all()
    base[1] = dict(base[1], co0=2.5 + 1e-6)
    with pytest.raises(RuntimeError):
        E.part_o_guard(base, saved)


def test_near_ties_cases():
    rec = dict(verdict='none', need=6, n_wirings=8, n_carries=0, n_above_perm=2, n_above_within=0)
    assert E.near_ties('d', 'd', 'd', rec, {}, {}, 'none') == []
    assert any('raw counts' in x for x in E.near_ties('d', 'c', 'd', rec, {}, {}))
    assert any('1,000' in x for x in E.near_ties('d', 'd', 'b', rec, {}, {}))
    assert any('n_above_perm 5' in x for x in E.near_ties('d', 'd', 'd', dict(rec, n_above_perm=5), {}, {}))
    h = dict(rec, verdict='a handle', n_above_perm=8, n_above_within=6, stands_within_fine=False,
             stands_beyond_cell=True)
    nt = E.near_ties('b', 'b', 'b', h, {}, {})
    assert any('n_above_within 6' in x for x in nt) and any("fine type's" in x for x in nt)
    nt = E.near_ties('c', 'c', 'c', rec, dict(holds=True), dict(holds=False))
    assert nt == ["(c) not supported by the cell's permutations"]
    assert any("A1's class" in x for x in E.near_ties('d', 'd', 'd', rec, {}, {}, 'a handle'))
    g = dict(sample_differently=True, beyond_place=True, above_fine=True, above_cell=False)
    assert len(E.near_ties('d', 'd', 'd', rec, {}, {}, None, g)) == 2
    assert E.letter_written('b', dict(stands_within_fine=False), {}, {}) == "(b), the fine type's"
    assert E.letter_written('c', {}, dict(holds=True), dict(holds=True)) == '(c), on its own wiring, beyond place'
    assert E.letter_written('c', {}, dict(holds=True), dict(holds=False)) == "(c), the lead is place's"
    assert E.letter_written('d', dict(verdict='a handle'), {}, {}) == '(d), a handle that the KC type carries'


def test_require_all_refuses_a_changed_script(tmp_path):
    for f in E.AGAIN_FILES:
        (tmp_path / f).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / f).write_text('x')
    rec = dict(passed=True, files_sha256={f: KL.file_sha256(tmp_path / f) for f in E.AGAIN_FILES})
    E.check_identities_again(rec, tmp_path)
    with pytest.raises(PermissionError):
        E.check_identities_again(dict(rec, passed=False), tmp_path)
    with pytest.raises(PermissionError):
        E.check_identities_again(None, tmp_path)
    (tmp_path / E.SCRIPT).write_text('y')
    with pytest.raises(PermissionError):
        E.check_identities_again(rec, tmp_path)


def test_make_rulings_record_reads_the_points(tmp_path, monkeypatch):
    shared = tmp_path / 'shared'
    (shared / 'notes').mkdir(parents=True)
    lock = tmp_path / 'E172_lock.json'
    lock.write_text('{}')
    monkeypatch.setattr(E, 'require_lock', lambda check=True: {})
    monkeypatch.setattr(E, 'LOCK_COPY', lock)
    monkeypatch.setattr(E, 'RULINGS_COPY', tmp_path / 'E172_rulings.json')
    monkeypatch.setitem(E.DIRS, 'results', str(tmp_path / 'results'))
    monkeypatch.setattr(E.H, 'shared_dir', lambda: shared)
    monkeypatch.setattr(E.H, 'code_commits', lambda: {})
    with pytest.raises(PermissionError):           # the note is not in the shared directory
        E.make_rulings_record(log=lambda *a: None)
    (shared / E.RULINGS_NOTE).write_text('ruling')
    pts = dict(E.RULINGS['points'])
    pts.pop('6_table_permutations')
    monkeypatch.setattr(E, 'RULINGS', dict(E.RULINGS, points=pts))
    with pytest.raises(PermissionError):           # a point not ruled
        E.make_rulings_record(log=lambda *a: None)
    monkeypatch.undo()
    monkeypatch.setattr(E, 'require_lock', lambda check=True: {})
    monkeypatch.setattr(E, 'LOCK_COPY', lock)
    monkeypatch.setattr(E, 'RULINGS_COPY', tmp_path / 'E172_rulings.json')
    monkeypatch.setitem(E.DIRS, 'results', str(tmp_path / 'results'))
    monkeypatch.setattr(E.H, 'shared_dir', lambda: shared)
    monkeypatch.setattr(E.H, 'code_commits', lambda: {})
    rec = E.make_rulings_record(log=lambda *a: None)
    assert set(rec['rulings']['points']) == {p['id'] for p in E.OPEN_POINTS}
    assert (tmp_path / 'E172_rulings.json').read_bytes() == (tmp_path / 'results' / 'rulings.json').read_bytes()
    assert rec['note_sha256'] == KL.file_sha256(shared / E.RULINGS_NOTE)
    assert E.make_rulings_record(log=lambda *a: None)['rulings'] == rec['rulings']


def test_bouton_v_summary():
    rows = []
    for w in E.WIRINGS:
        rows.append(dict(glomerulus='DA1', n_boutons=3, n_claws=30, cramers_v=0.9 if w == E.REAL else 0.3, wiring=w))
        rows.append(dict(glomerulus='DM2', n_boutons=2, n_claws=10, cramers_v=0.2, wiring=w))
        rows.append(dict(glomerulus='VA1', n_boutons=1, n_claws=5, cramers_v=np.nan, wiring=w))
    s = E.bouton_v_summary(pd.DataFrame(rows))
    assert s['n_glomeruli'] == 2 and s['n_real_above_all'] == 1 and s['glomeruli_real_above_all'] == ['DA1']
    assert s['weighted_mean_real'] == pytest.approx((0.9 * 30 + 0.2 * 10) / 40)
    assert s['weighted_mean_redrawn_max'] == pytest.approx((0.3 * 30 + 0.2 * 10) / 40)


def test_lineage_frame_carries_every_stratum():
    """`lineage_frame` on a planted run carries every stratum part W reads (kc_type_cell was missing on 2026-12-09:
    part W stopped at its first wiring, before any table)."""
    from types import SimpleNamespace
    kcs = _kcs(60, seed=30)
    idx = pd.MultiIndex.from_arrays([kcs.index.to_numpy(), kcs['kc_type'].to_numpy()], names=['kc_id', 'kc_type'])
    run = SimpleNamespace(conditions={'on': {'spike_counts': pd.DataFrame(0.0, index=idx, columns=['a', 'b'])}},
                          tag='planted')
    rng = np.random.default_rng(31)
    responds = pd.DataFrame((rng.random((60, 2)) < 0.3).astype(float), index=kcs.index, columns=['a', 'b'])
    zones = kcs[['zone_radial', 'zone_sector']]
    fr = E.lineage_frame(run, responds, ['a', 'b'], kcs, zones)
    for st in E.W_STRATA_ALL:
        assert E.stratum_column(st) in fr.columns
    rows = E.class_rows(fr, E.CLASS, None, strata=E.W_STRATA_ALL, n_perm=5, counts=('record',), scopes=('all',))
    assert all(f'{st}_perm_p95' in rows[0] for st in E.W_STRATA_ALL)
    bad = kcs.copy()
    bad.loc[bad.index[0], 'kc_type'] = 'other'
    with pytest.raises(ValueError):
        E.lineage_frame(run, responds, ['a', 'b'], bad, zones)
