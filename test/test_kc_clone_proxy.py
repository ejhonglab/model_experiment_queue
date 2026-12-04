"""Tests of analyses/kc_clone_proxy.py on planted values (no shared data)."""
import numpy as np
import pandas as pd
import pytest

from analyses import kc_clone_proxy as K


def test_cramers_v_bounds():
    a = ['x', 'y'] * 50
    assert K.cramers_v(a, a) == pytest.approx(1.0)
    rng = np.random.default_rng(0)
    b = rng.choice(['p', 'q', 'r'], size=4000)
    c = rng.choice(['s', 't'], size=4000)
    assert K.cramers_v(b, c) < 0.05
    assert np.isnan(K.cramers_v(['x'] * 5, list('abcde')))


def test_match_and_order_units():
    ref = np.array([[10.0, 0], [0, 10], [-10, 0], [0, -10]])
    assert K.order_units(ref).tolist() == [0, 1, 2, 3]
    other = ref[[2, 0, 3, 1]] + 0.5
    assert K.match_to(ref, other).tolist() == [2, 0, 3, 1]


def test_by_class_recovers_planted_units_and_even_types():
    rng = np.random.default_rng(1)
    centres = np.array([[15.0, 5], [-5, 15], [-15, -5], [5, -15]])
    rows = []
    for typ in ['KCab-c', 'KCab-m', 'KCab-s', "KCa'b'-ap1", "KCa'b'-ap2", "KCa'b'-m", 'KCg-m', 'KCg-d']:
        for u in range(4):
            for _ in range(60):
                p = centres[u] + rng.normal(scale=2.5, size=2)
                rows.append(dict(kc_subtype=typ, u1=p[0], u2=p[1], u3=rng.normal(), truth=u))
    kz = pd.DataFrame(rows)
    U = kz[['u1', 'u2', 'u3']].to_numpy()
    lab, chk, match, ref = K.by_class(kz, U)
    main = kz['kc_subtype'].isin(K.MAIN_TYPES)
    assert lab.loc[~main, 'clone_proxy'].isna().all()          # g-d: no label
    assert K.ari(lab.loc[main, 'clone_proxy'], kz.loc[main, 'truth']) > 0.95
    comp = K.composition_checks(lab['clone_proxy'], kz['kc_subtype'])
    assert comp['cramers_v_group_by_type'] < 0.1 and comp['type_share_min'] > 0.2
    assert (chk['best_k_bic'] == 4).all() and (chk['ari_seeds_median'] > 0.9).all()
    assert (match['dist_to_reference_um'] < 2.0).all()


def test_composition_flags_types_split_by_place():
    lab = pd.Series(['u1'] * 50 + ['u2'] * 50 + ['u3'] * 50 + ['u4'] * 50)
    st = pd.Series(['KCab-c'] * 100 + ['KCab-m'] * 100)
    comp = K.composition_checks(lab, st)
    assert comp['cramers_v_group_by_type'] == pytest.approx(1.0) and comp['type_share_min'] == 0.0


def test_quadrants_mirror():
    kz = pd.DataFrame({'zone_half1': ['hi', 'lo', 'lo', 'hi'], 'zone_half2': ['hi', 'hi', 'lo', 'lo']})
    assert K.quadrants(kz).tolist() == ['q1', 'q2', 'q3', 'q4']
    assert K.quadrants(kz, np.array([-1.0, 1, 1])).tolist() == ['q2', 'q1', 'q4', 'q3']
