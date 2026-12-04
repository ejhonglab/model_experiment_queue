"""Tests of experiments/E160_calyx_zones.py (E160's part Z) on planted tables (no shared data)."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E160_calyx_zones as Z


def _rotation(seed=0):
    q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    return q


def _planted_synapses(n=20000, seed=0, sds=(30.0, 12.0, 5.0)):
    rng = np.random.default_rng(seed)
    R = _rotation(seed)
    P = rng.normal(size=(n, 3)) * np.asarray(sds) @ R.T + np.array([1000.0, 2000.0, 3000.0])
    return pd.DataFrame({'x': P[:, 0], 'y': P[:, 1], 'z': P[:, 2]}), R


def test_frame_recovers_axes_signs_and_scales():
    syn, R = _planted_synapses()
    f = Z.calyx_frame(syn, 'hemibrain')
    for k in range(3):
        assert abs(abs(f.axes[k] @ R[:, k]) - 1) < 1e-3          # the planted axes, by decreasing variance
        assert f.axes[k][np.argmax(np.abs(f.axes[k]))] > 0       # signed: largest component positive
    assert np.allclose(f.scales, [30.0, 12.0, 5.0], rtol=0.03)
    C = Z.frame_coordinates(syn[['x', 'y', 'z']].to_numpy(), f)
    assert np.allclose(C.std(axis=0, ddof=1), 1.0)
    assert np.allclose(C.mean(axis=0), 0.0, atol=1e-9)


def test_zones_thirds_halves_and_sectors():
    syn, _ = _planted_synapses(n=3000, seed=1)
    f = Z.calyx_frame(syn, 'hemibrain')
    P = syn[['x', 'y', 'z']].to_numpy()
    z = Z.zones(P, f)
    assert z['zone_radial'].value_counts().to_dict() == {'core': 1000, 'middle': 1000, 'shell': 1000}
    for k in (1, 2, 3):
        assert z[f'zone_half{k}'].value_counts().to_dict() == {'lo': 1500, 'hi': 1500}
    assert set(z['zone_sector']) == set(Z.SECTOR_LABELS)
    # a place at the median goes to lo; given cuts are used as given
    C = Z.frame_coordinates(P[:3], f)
    cuts = {'radial': [0.0, 1e9], 'half1': [C[0, 0]], 'half2': [C[0, 1]], 'half3': [C[0, 2]]}
    z3 = Z.zones(P[:3], f, cuts)
    assert z3.loc[0, ['zone_half1', 'zone_half2', 'zone_half3']].tolist() == ['lo', 'lo', 'lo']
    assert (z3['zone_radial'] == 'middle').all()


def test_sector_edges():
    a = np.array([-45.0, 44.999, 45.0, 134.999, 135.0, 180.0, -180.0, -135.0, -135.001, -45.001, 0.0, 90.0])
    assert Z.sector_of(a).tolist() == ['a2_pos', 'a2_pos', 'a3_pos', 'a3_pos', 'a2_neg', 'a2_neg', 'a2_neg', 'a3_neg',
                                       'a2_neg', 'a3_neg', 'a2_pos', 'a3_pos']


def _e97_form(rows):
    cols = ['kc_id', 'pn_id', 'pn_type', 'kc_subtype', 'claw_id', 'bouton_id', 'dist_to_root', 'roi_pre', 'roi_post',
            'region_post', 'side', 'x_post', 'y_post', 'z_post', 'confidence_pre', 'confidence_post']
    return pd.DataFrame(rows, columns=cols)


def test_calyx_rule_hemibrain_roi_and_male_side_only():
    rows = [
        [1, 10, 'DM1_lPN', 'KCab-m', 0, 0, 1.0, 'CA(R)', 'CA(R)', None, 'R', 0, 0, 0, 1, 1],
        [1, 10, 'DM1_lPN', 'KCab-m', 0, 0, 1.0, 'SLP(R)', 'CA(R)', None, 'R', 0, 0, 0, 1, 1],
        [2, 10, 'DM1_lPN', 'KCg-m', 0, 0, 1.0, 'CA(R)', 'SLP(R)', None, 'R', 0, 0, 0, 1, 1],
        [3, 10, 'DM1_lPN', 'KCg-m', 0, 0, 1.0, 'CentralBrain-unspecified', 'CentralBrain-unspecified', 'ACA', 'L',
         0, 0, 0, 1, 1],
        [4, 10, 'DM1_lPN', 'KCg-m', 0, 0, 1.0, 'CA(R)', 'CA(R)', 'CA', 'R', 0, 0, 0, 1, 1],
    ]
    t = _e97_form(rows)
    assert Z.calyx_rule(t, 'hemibrain')['kc_id'].tolist() == [1, 4]
    assert Z.calyx_rule(t, 'malecns_left')['kc_id'].tolist() == [3]          # no ROI rule on the male CNS
    assert Z.calyx_rule(t, 'malecns_right')['kc_id'].tolist() == [1, 1, 2, 4]
    with pytest.raises(ValueError):
        Z.calyx_rule(t, 'flywire')


def test_kc_places_and_claws():
    syn = pd.DataFrame({'kc_id': [1, 1, 1, 1, 2, 2], 'claw_id': [0, 0, 1, -1, np.nan, 3],
                        'x': [0.0, 2.0, 10.0, 100.0, 5.0, 7.0], 'y': 0.0, 'z': 0.0,
                        'kc_subtype': ['KCab-m'] * 4 + ['KCg-m'] * 2, 'kc_class': ['ab'] * 4 + ['g'] * 2})
    kcs, claws = Z.kc_places(syn)
    assert kcs.loc[1, 'x'] == pytest.approx(28.0) and kcs.loc[1, 'n_synapses'] == 4   # all synapses, unassigned too
    assert kcs.loc[1, 'n_claws'] == 2 and kcs.loc[2, 'n_claws'] == 1
    c = claws.set_index(['kc_id', 'claw_id'])
    assert c.loc[(1, 0), 'x'] == pytest.approx(1.0) and c.loc[(1, 1), 'x'] == pytest.approx(10.0)
    assert (1, -1) not in c.index and len(c) == 3


def _modules(rows):
    t = pd.DataFrame(rows, columns=['population', 'neuron', 'unit', 'n_synapses', 'r0.1_s0'])
    for m in Z.MODULES_BESIDE:
        t[m] = t['r0.1_s0']
    return t


def test_kc_modules_largest_sum_and_ties():
    rows = [
        ['KC', 1, '1:0', 10, 2], ['KC', 1, '1:1', 4, 3], ['KC', 1, '1:2', 3, 3],      # 2 by sum (10 > 7)
        ['KC', 2, '2:0', 6, 5], ['KC', 2, '2:1', 4, 5], ['KC', 2, '2:2', 7, 1], ['KC', 2, '2:3', 3, 1],  # tie 10:10,
        ['KC', 3, '3:0', 5, 4], ['KC', 3, '3:1', 5, 2],                               # tie, equal claws: lower
        ['PN', 9, '9:0', 50, 0],                                                       # not a KC
    ]
    m = Z.kc_modules('malecns_left', table=_modules(rows))
    assert m.loc[1, 'zone_module'] == '2' and m.loc[1, 'module_share'] == pytest.approx(10 / 17)
    assert m.loc[2, 'zone_module'] == '1'          # the tied module holding the largest claw (7)
    assert m.loc[3, 'zone_module'] == '2'          # then the lower label
    assert 9 not in m.index
    assert [c for c in m.columns if c.startswith('zone_')] == ['zone_module']
    assert all(f'module_{b}' in m.columns for b in Z.MODULES_BESIDE)
    with pytest.raises(ValueError):
        Z.kc_modules('hemibrain', table=_modules(rows))


def test_zone_table_families_are_kc_classes_families():
    from experiments import E160_coresponders as C
    syn, _ = _planted_synapses(n=4000, seed=2)
    syn['kc_id'] = np.repeat(np.arange(400), 10)
    syn['claw_id'] = np.tile(np.arange(10) % 4, 400).astype(float)
    syn['kc_subtype'] = 'KCab-m'
    syn['kc_class'] = 'ab'
    kz, frame, cuts, claws = Z.kc_zone_table('hemibrain', syn)
    assert Z.zone_families(kz) == list(C.ZONE_FAMILIES[:-1])
    mods = pd.DataFrame({'zone_module': '0', 'module_share': 1.0, 'module_k0.1_s0': '1'},
                        index=pd.Index(np.arange(400), name='kc_id'))
    kz2, *_ = Z.kc_zone_table('malecns_left', syn, mods)
    assert Z.zone_families(kz2) == list(C.ZONE_FAMILIES)
    assert len(kz) == 400 and not kz['kc_id'].duplicated().any()
    counts = Z.zone_counts(kz)
    assert counts.groupby('zone_family')['n_kcs'].sum().eq(400).all()
    t = Z.types_by_zone(kz)
    assert t.groupby('zone_family')['n'].sum().eq(400).all()


def test_write_refuses_stray_zone_columns(tmp_path, monkeypatch):
    monkeypatch.setitem(Z.DIRS, 'results', tmp_path)
    ok = pd.DataFrame({'kc_id': [1, 2], 'zone_radial': ['core', 'shell'], 'module_share': [0.5, 1.0]})
    p = Z.write_kc_zones('hemibrain', ok)
    assert p.name == 'zones_hemibrain.parquet' and pd.read_parquet(p).shape == (2, 3)
    with pytest.raises(ValueError):
        Z.write_kc_zones('hemibrain', ok.assign(zone_module_share=[0.5, 1.0]))
    with pytest.raises(ValueError):
        Z.write_kc_zones('hemibrain', pd.concat([ok, ok]))


def test_glomerulus_share_and_claw_spread_against_permutations():
    rng = np.random.default_rng(3)
    centres = rng.normal(size=(20, 3)) * 50
    g = np.repeat(np.arange(20), 15)
    P = centres[g] + rng.normal(size=(300, 3))
    b = pd.DataFrame({'x': P[:, 0], 'y': P[:, 1], 'z': P[:, 2], 'glomerulus': [f'G{i}' for i in g]})
    f = Z.calyx_frame(b, 'hemibrain')
    s = Z.glomerulus_position_share(b, f, n=50).set_index('axis')
    assert (s['share'] > 0.95).all() and (s['perm_p95'] < 0.2).all()
    claws = pd.DataFrame({'kc_id': np.repeat(np.arange(60), 5), 'x': P[:300, 0], 'y': P[:300, 1], 'z': P[:300, 2]})
    claws['kc_id'] = g      # claws of a KC together: tighter than claws permuted among KCs
    cs = Z.claw_spread(claws, n=50).iloc[0]
    assert cs['ratio'] < 0.1 and cs['spread_vox'] < cs['perm_p5_vox']


def test_lock_zones_are_the_codes():
    from experiments import E160_coresponders as C
    lock = json.loads(C.LOCK_COPY.read_text())
    Z.check_lock_zones(lock)
    bad = json.loads(json.dumps(lock))
    bad['zones']['radial']['cuts'] = 'quartiles'
    with pytest.raises(ValueError):
        Z.check_lock_zones(bad)
    with pytest.raises(NotImplementedError):
        Z.coresponders_by_zone(pd.DataFrame(), {})
