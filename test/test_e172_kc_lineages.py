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
