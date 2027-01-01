"""Tests of experiments/E209_a1_sensitivity_rows.py on small planted tables: the one- and two-sided tests (a planted
correlation is found, dealt labels do not pass, the other sign does not pass one-sided), both rows end to end with
their verdicts (a quantity that predicts qualifies for step 3 and leaves E209 open; none leaves it complete at (d); a
pass at the family's normalization only is a lead), the glomerulus sets and their check, the identity against E209's
own functions on a planted connectome, the published table's loader and the lock's refusals. No connectome file, no
recording and no shared file is read."""
import numpy as np
import pandas as pd
import pytest

from experiments import E209_a1_sensitivity_rows as A
from experiments import E209_antennal_lobe_wiring as W
from test_e209_antennal_lobe_wiring import GLOMS, _built

pytestmark = pytest.mark.filterwarnings('ignore')

G28 = [f'G{i:02d}' for i in range(28)]
EXTRA = ['X1', 'X2', 'X3', 'X4', 'X5']
# the published table: 10 of the 28, five others the wiring names, and one it does not (as VA7)
PUB = G28[:10] + EXTRA + ['VA7']
N_DEALS = 300


def _wiring(orn, pn, seed=0, nan_hemibrain=()):
    """A planted E209 step-1 table: ln_orn_per_orn and ln_pn_per_pn by glomerulus (G28 then EXTRA) per dataset and
    variant (the hemibrain's combined and AL(R), the male CNS's combined and both sides), each a little off the
    planted values; `nan_hemibrain` not held whole in the hemibrain."""
    rng = np.random.default_rng(seed)
    gl = G28 + EXTRA
    rows = []
    for d, variants in (('hemibrain', ('combined', 'AL(R)')), ('malecns', ('combined', 'AL(R)', 'AL(L)'))):
        for v in variants:
            e = np.exp(rng.normal(scale=0.05, size=(2, len(gl))))
            for i, g in enumerate(gl):
                lo, lp = orn[i] * e[0, i], pn[i] * e[1, i]
                if d == 'hemibrain' and g in nan_hemibrain:
                    lo = lp = np.nan
                rows.append(dict(glomerulus=g, dataset=d, variant=v, ln_orn_per_orn=lo, ln_pn_per_pn=lp))
    return pd.DataFrame(rows)


def _e207(s_fitted, s_family, q_fitted, q_family, seed=1, noise=0.1):
    """Planted E207 values on G28: each half's and the all-flies value a little off the planted ones."""
    rng = np.random.default_rng(seed)
    rows = []
    for norm, s, q in (('family', s_family, q_family), ('fitted', s_fitted, q_fitted)):
        for rung, base in (('S', s), ('Q', q), ('H', s)):
            for i, g in enumerate(G28):
                v = base[i] * np.exp(rng.normal(scale=noise, size=3))
                rows.append(dict(norm=norm, rung=rung, which='q' if rung == 'Q' else 's', glomerulus=g, value=v[0],
                                 value_half_a=v[1], value_half_b=v[2]))
    return pd.DataFrame(rows)


def _published(values):
    return pd.Series(np.asarray(values, dtype=float), index=pd.Index(PUB, name='glomerulus'), name='published')


def _planted(seed=0):
    rng = np.random.default_rng(seed)
    n = len(G28) + len(EXTRA)
    orn, pn = rng.gamma(2.0, 1.0, n), rng.gamma(2.0, 1.0, n)
    return orn, pn, rng


def test_rho_test_one_and_two_sided():
    rng = np.random.default_rng(3)
    g = [f'g{i}' for i in range(15)]
    q = pd.Series(rng.gamma(2.0, 1.0, 15), index=g)
    y = q * np.exp(rng.normal(scale=0.1, size=15))
    rows, gl = A.rho_test(q, {'published': y}, g, (0, 1, 0, 0), one_sided=True, n_deals=N_DEALS)
    assert gl == g and rows[-1]['predicts'] and rows[0]['stat'] > 0.9 and rows[0]['two_sided_passes']
    # the other sign passes two-sided and not one-sided
    rows, _ = A.rho_test(q, {'published': -y}, g, (0, 1, 0, 0), one_sided=True, n_deals=N_DEALS)
    assert not rows[-1]['predicts'] and rows[0]['two_sided_passes'] and rows[0]['stat'] < -0.9
    # dealt labels do not pass
    qd = pd.Series(q.to_numpy()[np.random.default_rng(12).permutation(15)], index=g)
    assert not A.rho_test(qd, {'published': y}, g, (0, 1, 0, 0), one_sided=True, n_deals=N_DEALS)[0][-1]['predicts']
    # two-sided on two halves: both must pass, with one sign; a NaN drops its glomerulus; fewer than 3 reads nothing
    ys = {'half_a': y, 'half_b': -y}
    rows, _ = A.rho_test(q, ys, g, (0, 2, 0), n_deals=N_DEALS)
    assert rows[0]['passes'] and rows[1]['passes'] and not rows[-1]['predicts']
    y2 = y.copy()
    y2.iloc[0] = np.nan
    rows, gl = A.rho_test(q, {'half_a': y, 'half_b': y2}, g, (0, 2, 0), n_deals=N_DEALS)
    assert gl == g[1:] and rows[-1]['predicts'] and 0 <= rows[-1]['deals_rate_both'] <= 0.05
    rows, gl = A.rho_test(q, {'half_a': y}, g[:2], (0, 2, 0), n_deals=N_DEALS)
    assert len(gl) == 2 and not rows[-1]['predicts']
    # the same tag and size give the same deals (shared by halves, normalizations and pairings)
    r1, _ = A.rho_test(q, {'a': y}, g, (1, 2, 1), n_deals=50)
    r2, _ = A.rho_test(q, {'a': y * 2}, g, (1, 2, 1), n_deals=50)
    assert np.allclose(r1[0]['deals'], r2[0]['deals'])


def test_a_planted_row_e_predicts_and_leaves_e209_open():
    orn, pn, rng = _planted()
    wiring = _wiring(orn, pn, nan_hemibrain=('G05', 'G20', 'X2'))
    s = orn[:28] + 0.0
    e207 = _e207(s_fitted=s, s_family=rng.gamma(2.0, 1.0, 28), q_fitted=rng.gamma(2.0, 1.0, 28) * 0.01,
                 q_family=rng.gamma(2.0, 1.0, 28) * 0.01)
    pub = _published(rng.gamma(2.0, 1.0, len(PUB)))
    res = A.read_rows(wiring, pub, e207, G28, n_deals=N_DEALS)
    v = {x['test']: x for x in res['verdicts']}
    assert v['E_ln_orn_per_orn_S']['predicts'] and v['E_ln_orn_per_orn_S']['sign'] == 'as expected'
    assert not v['E_ln_pn_per_pn_Q']['predicts']
    assert not v['H_ln_orn_per_orn']['predicts'] and not v['H_ln_pn_per_pn']['predicts']
    s_ = res['summary']
    assert s_['qualifies_for_step3'] == ['ln_orn_per_orn'] and not s_['complete'] and s_['rows']['E']['predicts']
    assert s_['letter']['letter'] == 'd' and 'stays open' in s_['outcome'] and 'no rung is built' in s_['step3']
    t = res['tests']
    # the hemibrain's glomeruli not held whole are in no test; the male CNS's sides are read beside
    hb = t[(t.dataset == 'hemibrain') & (t.test == 'E_ln_orn_per_orn_S') & (t.half == 'both')]
    assert (hb.n == 26).all() and set(hb.variant) == {'combined'}
    mc = t[(t.dataset == 'malecns') & (t.half == 'both')]
    assert set(mc.variant) == {'combined', 'AL(L)', 'AL(R)'}
    assert set(t[t.role == 'primary'].test) == {'H_ln_orn_per_orn', 'H_ln_pn_per_pn', 'E_ln_orn_per_orn_S',
                                                'E_ln_pn_per_pn_Q'}
    assert set(t[(t.role == 'primary') & (t.row == 'E')].norm) == {A.NORM_OF_RECORD}
    # the lock's sets, and their check on every primary test
    sets = A.glomerulus_sets(wiring, pub, e207, G28)
    hb_pub = sets['hemibrain|combined']['H_published']
    assert 'VA7' not in hb_pub and 'G05' not in hb_pub and 'X2' not in hb_pub and len(hb_pub) == 13
    assert sets['malecns|combined']['H_recorded28'] == G28[:10] and len(sets['malecns|combined']['E']) == 28
    A.check_sets(t, sets)
    bad = {k: dict(v, E=v['E'][1:]) for k, v in sets.items()}
    with pytest.raises(RuntimeError):
        A.check_sets(t, bad)
    assert set(res['inputs'].columns) >= {'ln_orn_per_orn', 'published', 's_fitted_value_half_a', 'q_family_value'}


def test_dealt_labels_predict_nothing_and_e209_is_complete():
    orn, pn, rng = _planted()
    perm = np.random.default_rng(21).permutation(len(orn))
    wiring = _wiring(orn[perm], pn[perm])
    s = orn[:28] + 0.0
    q = pn[:28] * 0.01
    pub = _published(np.r_[pn[:10], pn[28:33], 0.5])
    res = A.read_rows(wiring, pub, _e207(s, s, q, q), G28, n_deals=N_DEALS)
    assert not any(x['predicts'] for x in res['verdicts'])
    s_ = res['summary']
    assert s_['complete'] and s_['qualifies_for_step3'] == [] and s_['outcome'].startswith('(d)')
    assert s_['step3'].startswith('no rung')
    # the undealt wiring predicts all four from the same values
    res = A.read_rows(_wiring(orn, pn), pub, _e207(s, s, q, q), G28, n_deals=N_DEALS)
    v = {x['test']: x for x in res['verdicts']}
    assert v['E_ln_orn_per_orn_S']['predicts'] and v['E_ln_pn_per_pn_Q']['predicts']
    assert v['H_ln_pn_per_pn']['predicts'] and v['E_ln_orn_per_orn_S']['at_both_norms']


def test_family_only_is_a_lead_and_the_other_sign_is_named():
    orn, pn, rng = _planted()
    wiring = _wiring(orn, pn)
    s = orn[:28] + 0.0
    noise = rng.gamma(2.0, 1.0, 28)
    q = rng.gamma(2.0, 1.0, 28) * 0.01
    res = A.read_rows(wiring, _published(rng.gamma(2.0, 1.0, len(PUB))), _e207(noise, s, q, q), G28, n_deals=N_DEALS)
    v = {x['test']: x for x in res['verdicts']}
    assert not v['E_ln_orn_per_orn_S']['predicts'] and v['E_ln_orn_per_orn_S']['at']['family']['predicts']
    assert any('family normalization only' in x for x in res['summary']['leads'])
    assert res['summary']['complete']
    # against the expected sign: E209's two-sided rule predicts, and the sign is named
    res = A.read_rows(wiring, _published(rng.gamma(2.0, 1.0, len(PUB))), _e207(1.0 / s, s, q, q), G28,
                      n_deals=N_DEALS)
    v = {x['test']: x for x in res['verdicts']}
    assert v['E_ln_orn_per_orn_S']['predicts'] and v['E_ln_orn_per_orn_S']['sign'] == 'against the expected sign'
    # row H is one-sided: the published values in the other sign predict nothing there
    pub = _published(-np.r_[pn[:10], pn[28:33], 0.5] + 10.0)
    res = A.read_rows(wiring, pub, _e207(noise, noise, q, q), G28, n_deals=N_DEALS)
    v = {x['test']: x for x in res['verdicts']}
    assert not v['H_ln_pn_per_pn']['predicts']
    t = res['tests']
    h = t[(t.test == 'H_ln_pn_per_pn') & (t.half == 'published') & (t.variant == 'combined')]
    assert h.two_sided_passes.all() and (h.stat < 0).all()


def test_identity_on_a_planted_connectome(tmp_path):
    built = {'hemibrain': _built('hemibrain', ('R',)), 'malecns': _built('malecns', ('R', 'L'))}
    gl = dict(recorded28=list(GLOMS), input36=list(GLOMS), wiring54=list(GLOMS))
    inv = W.part_inventory(built, write=False, model_gl=gl, min_matched=10)
    whole = W.whole_sets(inv['glomeruli'])
    cg = []
    for d in built:     # as E209's part_classes writes class_glomeruli.csv
        T = W.dataset_tables(built[d], whole=whole.get(d, {}))
        for vname, V in [('combined', T['combined'])] + [(f'AL({s})', v) for s, v in T['per_side'].items()]:
            tb = V['table'].copy()
            tb.insert(0, 'variant', vname)
            tb.insert(0, 'dataset', d)
            cg.append(tb.reset_index())
    p = tmp_path / 'class_glomeruli.csv'
    pd.concat(cg, ignore_index=True).to_csv(p, index=False)
    saved = A.load_wiring(p)
    ident = A.identity(saved, built, model_gl=gl, min_matched=10, check=False)
    assert ident['passes'] and set(ident['tables']) == {'hemibrain|combined', 'hemibrain|AL(R)', 'malecns|combined',
                                                        'malecns|AL(R)', 'malecns|AL(L)'}
    bad = saved.copy()
    i = bad.index[(bad.dataset == 'malecns') & (bad.variant == 'combined') & (bad.glomerulus == 'DM1')][0]
    bad.loc[i, 'ln_orn_per_orn'] = bad.loc[i, 'ln_orn_per_orn'] * 1.01
    assert not A.identity(bad, built, model_gl=gl, min_matched=10, check=False)['passes']
    bad = saved.copy()
    bad.loc[i, 'ln_pn_per_pn'] = np.nan
    assert not A.identity(bad, built, model_gl=gl, min_matched=10, check=False)['passes']


def test_published_loader(tmp_path):
    p = tmp_path / 'pub.csv'
    pd.DataFrame(dict(glomerulus=['D', 'VA7', 'DM6'], sensitivity=[0.4, 0.7, 0.45], n=[5, 1, 6])).to_csv(p, index=False)
    s = A.load_published(p)
    assert list(s.index) == ['D', 'VA7', 'DM6'] and s['VA7'] == 0.7
    pd.DataFrame(dict(glomerulus=['D', 'D'], sensitivity=[0.4, 0.5])).to_csv(p, index=False)
    with pytest.raises(RuntimeError):
        A.load_published(p)
    pd.DataFrame(dict(glomerulus=['D', 'DA2'], sensitivity=[0.4, -0.1])).to_csv(p, index=False)
    with pytest.raises(RuntimeError):
        A.load_published(p)
    assert 0.43 < A.approx_threshold(15) < 0.45 and A.approx_threshold(7) > 0.65


def test_lock_refuses_an_existing_file(tmp_path):
    p = tmp_path / 'E209_a1_lock.json'
    p.write_text('{}')
    with pytest.raises(RuntimeError):
        A.write_lock(p, copy=False)
    with pytest.raises(RuntimeError):
        A.require_lock(tmp_path / 'missing.json')
