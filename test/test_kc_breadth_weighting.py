"""Tests of analyses/kc_breadth_weighting_report.py's pure functions on planted values (no shared data)."""
import numpy as np
import pandas as pd
import pytest

from analyses import kc_breadth_weighting_report as K


def test_breadth_factor_is_rebuilds_per_kc_factor():
    from pyolfsysm.rebuild import breadth_weights
    b = pd.Series([0.0, 1, 4, 20, 0, 7], index=pd.Index([11, 12, 13, 14, 15, 16], name='kc_id'))
    # two claws per KC, unit weights: breadth_weights' per-claw factor is the KC's
    idx = pd.MultiIndex.from_arrays([np.repeat(b.index, 2), np.tile([0, 1], len(b))], names=['kc_id', 'claw_id'])
    w = breadth_weights(pd.Series(1.0, index=idx), b, 2.0)
    f = K.breadth_factor(b, 2.0)
    assert np.allclose(w.to_numpy()[::2], f.to_numpy())
    assert K.breadth_factor(b, 0.0).eq(1.0).all()
    assert f.loc[14] / f.loc[11] == pytest.approx(21.0 ** 2)


def test_half_weight_set_lorenz_and_gini():
    w = pd.Series([10.0, 1, 1, 1, 1, 6], index=list('abcdef'))
    assert K.half_weight_set(w) == ['a']
    assert K.half_weight_set(w, 0.8) == ['a', 'f']
    assert K.half_weight_set(pd.Series([0.0, 0.0])) == []
    x, c = K.lorenz(w)
    assert x[0] == 0 and c[0] == 0 and c[-1] == pytest.approx(1.0)
    assert c[1] == pytest.approx(0.5)
    assert K.gini(np.ones(50)) == pytest.approx(0.0)
    assert K.gini([0] * 99 + [1]) == pytest.approx(0.99)


def test_odors_hist():
    h = K.odors_hist([0, 0, 1, 3, np.nan, 9], 4)
    assert len(h) == 5
    assert h.tolist() == pytest.approx([0.4, 0.2, 0.0, 0.2, 0.2])
    assert np.isnan(K.odors_hist([np.nan], 3)).all()


def test_permute_within_keeps_strata():
    rng = np.random.default_rng(0)
    strata = ['a', 'b', 'a', 'c', 'b', 'a', 'c', 'c']
    groups = K.strata_groups(strata)
    p = K.permute_within(len(strata), groups, rng)
    assert sorted(p) == list(range(len(strata)))
    assert [strata[i] for i in p] == strata
    assert sorted(K.permute_within(5, None, rng)) == list(range(5))


def test_variance_share_matches_e160():
    from experiments.E160_coresponders import variance_explained
    rng = np.random.default_rng(1)
    f = pd.Series(rng.choice(list('pqrs'), 300))
    y = pd.Series(rng.normal(size=300)) + f.map({'p': 0.0, 'q': 1.0, 'r': 2.0, 's': 0.5})
    codes, _ = pd.factorize(f, sort=True)
    assert K.variance_share(codes, y.to_numpy()) == pytest.approx(variance_explained(f, y, n_perm=0)['share'])


def test_categorical_test_and_its_nulls():
    rng = np.random.default_rng(2)
    n = 600
    strata = pd.Series(rng.choice(['ab', 'g'], n))
    y = pd.Series(np.where(strata == 'g', 2.0, 0.0) + rng.normal(scale=0.5, size=n))
    # a label that is the stratum: far above the plain null, and permuting it within strata changes nothing
    r = K.categorical_test(strata.copy(), y, strata, n_perm=50)
    assert r['value'] > 0.5 and r['value'] > r['null_p95']
    assert r['null_within_p95'] == pytest.approx(r['value'])
    # a label unrelated to y: inside both nulls
    junk = pd.Series(rng.choice(list('wxyz'), n))
    r = K.categorical_test(junk, y, strata, n_perm=50)
    assert r['value'] < 0.03


def test_numeric_test_within_strata():
    rng = np.random.default_rng(3)
    n = 800
    strata = pd.Series(rng.choice(['s1', 's2', 's3'], n))
    level = strata.map({'s1': 0.0, 's2': 5.0, 's3': 10.0})
    y = level + rng.normal(size=n)
    # carried by the strata alone: correlated, but inside the within-strata null
    x = level + rng.normal(scale=3.0, size=n)
    r = K.numeric_test(x, y, strata, n_perm=100)
    assert r['value'] > 0.5
    assert r['null_lo'] <= r['value'] <= r['null_hi'] or r['value'] - r['null_hi'] < 0.1
    # a within-stratum relation: outside the within-strata null
    x2 = y + rng.normal(scale=0.3, size=n)
    r2 = K.numeric_test(x2, y, strata, n_perm=100)
    assert r2['value'] > r2['null_hi']
    r0 = K.numeric_test(pd.Series(np.arange(10.0)), pd.Series(np.arange(10.0) ** 3), None, 0)
    assert r0['value'] == pytest.approx(1.0) and np.isnan(r0['null_hi'])
    assert np.isnan(K.categorical_test(strata, y, None, n_perm=0)['null_p95'])


def test_cv_scores_planted():
    rng = np.random.default_rng(4)
    n = 400
    X = rng.normal(size=(n, 3))
    t = (X[:, 0] > 1.0).astype(int)
    y = X[:, 0] * 2 + rng.normal(scale=0.1, size=n)
    auc, r2 = K.cv_scores(X, t, y)
    assert auc > 0.95 and r2 > 0.9
    auc0, r20 = K.cv_scores(rng.normal(size=(n, 3)), t, y)
    assert 0.3 < auc0 < 0.7 and r20 < 0.1


def test_b_class():
    b = pd.Series([0.0, 3, 15, 50, 0])
    h = pd.Series([False, False, False, True, False])
    h90 = pd.Series([False, False, True, True, False])
    assert K.b_class(b, h, h90).tolist() == ['b = 0', 'b > 0, outside H90', 'H90, outside H', 'H', 'b = 0']


def test_onhand_columns():
    cols = ['megamat|2h @ -3', 'megamat|aa @ -3', 'megamat|ms @ -3', 'control|ms @ -3', 'control|fur @ -4',
            'validation2|paa @ -4', 'validation2|ger @ -2', 'kiwi|IaA @ -3.7']
    assert K.stimulus_abbrev('validation2|-aPine @ -1.5') == ('validation2', '-aPine')
    assert K.session_columns(cols, 'control') == ['control|ms @ -3', 'control|fur @ -4']
    assert K.session_columns(cols, 'control', drop_apl16=True) == ['control|fur @ -4']
    assert K.session_columns(cols, 'kiwi', drop_apl16=True) == []
    with pytest.raises(RuntimeError):
        K.apl16_columns(cols)
    others = ['megamat|aa @ -3', 'control|ms @ -3', 'control|fur @ -4', 'validation2|ger @ -2', 'kiwi|IaA @ -3.7']
    full = [f'megamat|{o} @ -3' for o in K.APL16_MEGAMAT] + [f'validation2|{o} @ -2' for o in K.APL16_V2] + others
    assert len(K.apl16_columns(full)) == 16
