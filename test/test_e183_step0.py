"""Tests of analyses/E183_step0.py's pure functions on planted values (no shared data)."""
import numpy as np
import pandas as pd
import pytest

from analyses import E183_step0 as S0


KC_OF = [1, 1, 1, 2, 2, 3]
GLOM = ['DM1', 'DM1', 'VA2', 'DM2', 'VA2', 'DM4']


def test_claws_per_glomerulus():
    c = S0.claws_per_glomerulus(KC_OF, GLOM, kcs=[1, 2, 3, 4], glomeruli=['DM1', 'DM2', 'VA2', 'DM4', 'DA1'])
    assert c.loc[1].tolist() == [2, 0, 1, 0, 0]
    assert c.loc[2].tolist() == [0, 1, 1, 0, 0]
    assert c.loc[4].sum() == 0
    assert c['DA1'].sum() == 0
    assert c.sum().sum() == len(KC_OF)


def test_lead_glomerulus():
    drive = [1.0, 3.0, 2.0, 0.0, 0.0, 5.0]
    lead = S0.lead_glomerulus(KC_OF, GLOM, drive)
    assert lead.loc[1] == 'DM1'
    assert pd.isna(lead.loc[2])
    assert lead.loc[3] == 'DM4'
    # a tie goes to the first claw
    assert S0.lead_glomerulus([7, 7], ['VA2', 'DM2'], [1.0, 1.0]).loc[7] == 'VA2'


def test_pair_score():
    sim = pd.DataFrame([[1.0, 0.2, 0.5], [0.2, 1.0, np.nan], [0.5, np.nan, 1.0]],
                       index=['DM1', 'DM2', 'VA2'], columns=['DM1', 'DM2', 'VA2'])
    s = S0.pair_score(KC_OF, GLOM, sim)
    # KC 1: pairs (DM1, DM1) 1, (DM1, VA2) 0.5 twice
    assert s.loc[1] == pytest.approx((1.0 + 0.5 + 0.5) / 3)
    # KC 2: its one pair has no value
    assert np.isnan(s.loc[2])
    # KC 3: one claw, from a glomerulus the table lacks
    assert np.isnan(s.loc[3])


def test_coactivity_and_cosine():
    orn = pd.DataFrame([[1.0, 2, 3], [2.0, 4, 6], [3.0, 2, 1], [1.0, 1, 1]], index=['a', 'b', 'c', 'd'])
    c = S0.coactivity(orn)
    assert c.loc['a', 'b'] == pytest.approx(1.0)
    assert c.loc['a', 'c'] == pytest.approx(-1.0)
    assert np.isnan(c.loc['a', 'd'])
    sh = pd.DataFrame([[1.0, 0], [0.5, 0.5], [0.0, 0]], index=['x', 'y', 'z'])
    cs = S0.cosine_similarity(sh)
    assert cs.loc['x', 'y'] == pytest.approx(np.sqrt(0.5))
    assert cs.loc['x', 'x'] == pytest.approx(1.0)
    assert np.isnan(cs.loc['z', 'x'])


def test_profile_c_and_lead_shares():
    lead = pd.Series(['A', 'A', 'B', 'B', 'C', None, 'D', 'D'])
    co = pd.Series([3.0, 1.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0])
    sh = S0.lead_shares(lead, co)
    # 7 KCs with a lead, 8 co-responses in all
    assert sh.loc['A', 'share_kcs'] == pytest.approx(2 / 7)
    assert sh.loc['A', 'share_values'] == pytest.approx(4 / 8)
    c = S0.profile_c(lead, co)
    assert c.loc['A'] == pytest.approx(np.log((4 / 8) / (2 / 7)))
    # C: 4 / 8 over 1 / 7 is 3.5, under 4
    assert c.loc['C'] == pytest.approx(np.log(3.5))
    # B and D hold none: clipped at -ln 4
    assert c.loc['B'] == pytest.approx(-np.log(4.0)) and c.loc['D'] == pytest.approx(-np.log(4.0))
    assert S0.profile_c(lead, co, clip=np.log(2.0)).loc['C'] == pytest.approx(np.log(2.0))


def test_permuted_profile():
    c = pd.Series({'A': 1.0, 'B': -1.0, 'C': 0.5})
    driven = ['A', 'B', 'C', 'D']
    p = S0.permuted_profile(c, driven, 183)
    assert sorted(p.tolist()) == sorted([1.0, -1.0, 0.5, 0.0])
    assert list(p.index) == driven
    assert p.equals(S0.permuted_profile(c, driven, 183))


def test_matched_draw_and_top_by():
    claws = pd.Series({f'g{i}': float(10 * i) for i in range(1, 21)})
    pool = list(claws.index)
    d = S0.matched_draw(claws, pool, 4, 200.0, 0.05, 1)
    assert len(d) == 4 and len(set(d)) == 4 and set(d) <= set(pool)
    assert abs(claws[d].sum() - 200.0) <= 10.0
    assert d == S0.matched_draw(claws, pool, 4, 200.0, 0.05, 1)
    with pytest.raises(RuntimeError):
        S0.matched_draw(claws, pool, 2, 10_000.0, 0.01, 1, max_tries=100)
    v = pd.Series({'a': 3.0, 'b': 5.0, 'c': 5.0, 'd': 1.0, 'e': np.nan})
    assert S0.top_by(v, 2) == ['b', 'c']
    assert S0.top_by(v, 2, among=['a', 'd', 'e']) == ['a', 'd']


def test_top_share_and_auc():
    values = pd.Series([10.0, 0.0, 5.0, 5.0], index=list('wxyz'))
    score = pd.Series([0.9, 0.8, 0.1, np.nan], index=list('wxyz'))
    assert S0.top_share(score, values, 1) == pytest.approx(0.5)
    assert S0.top_share(score, values, 2) == pytest.approx(0.5)
    # the NaN score comes last
    assert S0.top_share(score, values, 3) == pytest.approx(0.75)
    assert S0.auc([0.1, 0.2, 0.8, 0.9], [False, False, True, True]) == pytest.approx(1.0)
    assert S0.auc([0.9, 0.8, 0.2, 0.1], [False, False, True, True]) == pytest.approx(0.0)
    assert np.isnan(S0.auc([1, 2], [True, True]))


def test_fit_logistic_on_planted_signal():
    rng = np.random.default_rng(0)
    n = 400
    X = rng.normal(size=(n, 3))
    y = X[:, 0] + 0.2 * rng.normal(size=n) > 1.0
    groups = np.repeat(['w1', 'w2', 'w3', 'w4'], n // 4)
    m, C, inner = S0.fit_logistic(X, y, groups, Cs=(0.01, 1.0))
    assert C in (0.01, 1.0) and set(inner) == {0.01, 1.0}
    assert inner[C] > 0.95
    Xt = rng.normal(size=(200, 3))
    yt = Xt[:, 0] > 1.0
    assert S0.auc(m.predict_proba(Xt)[:, 1], yt) > 0.95


def test_ridge_profile_recovers_planted_coefficients():
    rng = np.random.default_rng(1)
    X = pd.DataFrame(rng.poisson(1.0, size=(800, 4)).astype(float), columns=['DM1', 'DM2', 'VA2', 'D'])
    beta = np.array([1.0, -0.5, 0.0, 2.0])
    y = X.to_numpy() @ beta + 0.3 + 0.01 * rng.normal(size=800)
    groups = np.repeat(['a', 'b', 'c', 'd'], 200)
    coef, icpt, alpha, inner = S0.ridge_profile(X, y, groups, alphas=(0.01, 100.0))
    assert alpha == 0.01
    assert coef.to_numpy() == pytest.approx(beta, abs=0.01)
    assert icpt == pytest.approx(0.3, abs=0.02)


def test_log_breadth_factor_matches_the_family_factor():
    from analyses import kc_breadth_weighting_report as KB
    b = pd.Series([0.0, 3, 8, 1, 0, 4])
    w = pd.Series(['x', 'x', 'x', 'y', 'y', 'y'])
    lf = S0.log_breadth_factor(b, w)
    assert np.exp(lf[:3]).to_numpy() == pytest.approx(KB.breadth_factor(b[:3]).to_numpy())
    assert np.exp(lf[3:]).to_numpy() == pytest.approx(KB.breadth_factor(b[3:]).to_numpy())


def test_kc_score_profile_frame_and_indicator():
    claws = S0.claws_per_glomerulus(KC_OF, GLOM, kcs=[1, 2, 3])
    e = S0.indicator(['DM1', 'VA2'])
    s = S0.kc_score(claws, e)
    assert s.loc[1] == 3 and s.loc[2] == 1 and s.loc[3] == 0
    f = S0.profile_frame(pd.Series({'VA2': 0.5, 'DM1': -1.0}), ['VA2', 'DM4', 'DM1'])
    assert list(f.columns) == ['glomerulus', 'score']
    assert f['glomerulus'].tolist() == ['DM1', 'DM4', 'VA2']
    assert f['score'].tolist() == [-1.0, 0.0, 0.5]


def test_constants():
    assert S0.E_EIGHT == ('DM2', 'VM2', 'DM1', 'DM6', 'VM7d', 'DM4', 'VM3', 'VA2')
    assert not set(S0.S_WIRINGS) & set(S0.T_WIRINGS)
    assert S0.CLIP == pytest.approx(np.log(4.0))
    assert set(S0.TARGETS) == set(S0.TARGET_VALUES) == set(S0.TARGET_PANEL)


def test_residual_profile_and_bouton_shares():
    d = pd.Series([1.0, -1.0, 0.5, -0.5], index=['2h', 'eb', 'ms', 'pa'])
    shares = pd.DataFrame([[0.4, 0.1, 0.3, 0.2], [0.1, 0.4, 0.2, 0.3], [0.2, 0.2, 0.2, 0.2], [0.3, 0.3, 0.3, 0.3]],
                          index=['DM1', 'DM2', 'VA2', 'D'], columns=['2h', 'eb', 'ms', 'pa'])
    r = S0.residual_profile(d, shares)
    # DM1 follows the error, DM2 opposes it; the flat glomeruli have no correlation and stay 0
    assert r.loc['DM1'] == pytest.approx(1.0) and r.loc['DM2'] == pytest.approx(-1.0)
    assert r.loc['VA2'] == 0 and r.loc['D'] == 0
    # an odor the shares lack is left out
    assert S0.residual_profile(pd.concat([d, pd.Series({'aa': 9.0})]), shares).equals(r)
    X = pd.DataFrame([[2.0, -1.0], [2.0, 1.0], [-3.0, 3.0]], columns=['2h', 'eb'])
    b = S0.bouton_shares(X, ['DM1', 'DM1', 'VA2'])
    assert b.loc['DM1', '2h'] == pytest.approx(1.0) and b.loc['VA2', '2h'] == pytest.approx(0.0)
    assert b.loc['DM1', 'eb'] == pytest.approx(0.25) and b.loc['VA2', 'eb'] == pytest.approx(0.75)


def test_write_profile_file_refuses_changes(tmp_path):
    p = tmp_path / 'C.csv'
    f = S0.profile_frame(pd.Series({'DM1': 0.25}), ['DM1', 'VA2'])
    S0.write_profile_file(p, f)
    assert p.read_text().splitlines() == ['glomerulus,score', 'DM1,0.25', 'VA2,0']
    S0.write_profile_file(p, f)
    with pytest.raises(RuntimeError):
        S0.write_profile_file(p, S0.profile_frame(pd.Series({'DM1': 0.5}), ['DM1', 'VA2']))
    S0.write_profile_file(p, S0.profile_frame(pd.Series({'DM1': 0.5}), ['DM1', 'VA2']), overwrite=True)
    assert 'DM1,0.5' in p.read_text()
