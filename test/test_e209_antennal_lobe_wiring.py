"""Tests of experiments/E209_antennal_lobe_wiring.py on small planted tables: the class and name rules, a lobe's
quantities, the lateral matrix and the reach, the deals (a planted LN path is found, dealt labels do not pass), the
held-out residuals against E135's own functions, steps 1 and 2 end to end on planted connectomes and recordings, the
stop rule, the letter and the lock's refusal to be rewritten. No connectome file and no recording is read."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E135_antennal_lobe_dendrites as E135
from experiments import E209_antennal_lobe_wiring as W

pytestmark = pytest.mark.filterwarnings('ignore')

GLOMS = ['D', 'DA2', 'DC1', 'DL1', 'DL5', 'DM1', 'DM2', 'DM3', 'DM4', 'V', 'VA2', 'VA3']
# planted LN paths: LN k takes input from the ORNs of SOURCE[k] and synapses onto the ORNs of TARGET[k]
PATHS = [('DL1', 'DM1'), ('DL1', 'DM4'), ('V', 'DM2'), ('D', 'VA3'), ('DC1', 'DA2'), ('DM3', 'DL5')]
N_ORN = 8


# ---------------------------------------------------------------------------
# the rules

@pytest.mark.parametrize('t, want', [
    ('ORN_DA1', ('ORN', 'DA1', 'olfactory')), ('TRN_VP2', ('ORN', 'VP2', 'thermosensory')),
    ('HRN_VP1d', ('ORN', 'VP1d', 'hygrosensory')), ('DA1_lPN', ('uPN', 'DA1', None)), ('V_ilPN', ('uPN', 'V', None)),
    ('VP1d_il2PN', ('uPN', 'VP1d', None)), ('VC3l_adPN', ('uPN', 'VC3l', None)), ('M_vPNml50', ('mPN', None, None)),
    ('MZ_lv2PN', ('mPN', None, None)), ('Z_lvPNm1', ('mPN', None, None)), ('VP1m+VP2_lvPN1', ('mPN', None, None)),
    ('VP2+_adPN', ('mPN', None, None)), ('lLN2F_a', ('LN', None, None)), ('v2LN30', ('LN', None, None)),
    ('il3LN6', ('LN', None, None)), ('LN60', ('LN', None, None)), ('ALIN1', ('other', None, None)),
    ('mALB1', ('other', None, None)), (None, ('other', None, None)), ('', ('other', None, None))])
def test_class_by_name(t, want):
    assert W.class_by_name(t) == want


def test_names_follow_e97():
    from experiments.E97_glomerulus_claw_shares import BRAIN_RENAMES
    for d in W.DATASETS:
        r = W.renames(d)
        assert all(r[k] == v for k, v in BRAIN_RENAMES[d].items())
    assert W.model_name('hemibrain', 'VC3l') == 'VC3' and W.model_name('hemibrain', 'VC3m') == 'VC3'
    # one lookup, no chaining: the male CNS's VM6 -> VC5, and its VC5 -> VC3
    assert W.model_name('malecns', 'VM6') == 'VC5' and W.model_name('malecns', 'VC5') == 'VC3'
    assert W.model_name('malecns', 'VM6v') == 'VC5' and W.model_name('malecns', 'DM1') == 'DM1'
    assert W.model_name('malecns', None) is None


def test_classify_field_first():
    n = pd.DataFrame(dict(bodyId=[1, 2, 3, 4, 5, 6], type=['ORN_DM1', 'DM1_lPN', 'M_vPNml50', 'lLN2F_a', 'DM1_lPN', None],
                          **{'class': ['olfactory', 'ALPN', 'ALPN', 'ALLN', 'ALIN', 'ALLN']}))
    c = W.classify(n, 'malecns').set_index('bodyId')
    assert c.cls.tolist() == ['ORN', 'uPN', 'mPN', 'LN', 'other', 'LN']
    assert c.loc[1, 'glomerulus'] == 'DM1' and c.loc[2, 'glomerulus'] == 'DM1'
    # the field decides: a PN-named neuron of class ALIN is other, and its name rule beside says uPN
    assert c.loc[5, 'cls_name'] == 'uPN' and pd.isna(c.loc[5, 'glomerulus'])
    assert c.loc[6, 'ln_type'] == '<untyped>'
    h = W.classify(n.drop(columns=['class']), 'hemibrain').set_index('bodyId')
    assert h.loc[5, 'cls'] == 'uPN' and h.loc[6, 'cls'] == 'other'


# ---------------------------------------------------------------------------
# planted connectomes

def _planted(dataset='hemibrain', sides=('R',), gains=None, seed=0, orn_orn=('V', 'VA2')):
    """A small planted antennal lobe: N_ORN ORNs and one uPN per glomerulus, ORN -> uPN synapses per PN in proportion
    to `gains`, one LN per planted path (input from the source's ORNs, output onto the target's ORNs and PN), a weak
    background below MIN_PAIR_SYN, and ORN -> ORN synapses from `orn_orn`'s first glomerulus to its second."""
    rng = np.random.default_rng(seed)
    gains = np.ones(len(GLOMS)) if gains is None else np.asarray(gains, dtype=float)
    neurons, pairs = [], []
    bid = 100
    ids = {}
    for g in GLOMS:
        for k in range(N_ORN):
            ids.setdefault(('ORN', g), []).append(bid)
            neurons.append(dict(bodyId=bid, type=f'ORN_{g}', cls_field='olfactory'))
            bid += 1
        ids[('uPN', g)] = [bid]
        neurons.append(dict(bodyId=bid, type=f'{g}_adPN', cls_field='ALPN'))
        bid += 1
    for k, (a, b) in enumerate(PATHS):
        ids.setdefault('LN', []).append(bid)
        neurons.append(dict(bodyId=bid, type='lLN2F_a' if k % 2 == 0 else 'v2LN30', cls_field='ALLN'))
        bid += 1
    neurons.append(dict(bodyId=bid, type=None, cls_field=None))
    other = bid

    def add(pre, post, w):
        for s in sides:
            pairs.append(dict(bodyId_pre=pre, bodyId_post=post, roi=f'AL({s})', weight=int(w), weight_total=int(w)))
            pairs.append(dict(bodyId_pre=pre, bodyId_post=post, roi=f'AL-X({s})', weight=int(w), weight_total=int(w)))
    for gi, g in enumerate(GLOMS):
        per = max(3, int(round(30 * gains[gi])))
        for o in ids[('ORN', g)]:
            add(o, ids[('uPN', g)][0], per)
    for k, (a, b) in enumerate(PATHS):
        ln = ids['LN'][k]
        for o in ids[('ORN', a)]:
            add(o, ln, 6)
        for o in ids[('ORN', b)]:
            add(ln, o, 5)
        add(ln, ids[('uPN', b)][0], 10)
        for g in GLOMS:       # a background below the minimum: not counted
            add(ids[('ORN', g)][0], ln, 1)
    if orn_orn:
        for o in ids[('ORN', orn_orn[0])]:
            for p in ids[('ORN', orn_orn[1])][:4]:
                add(o, p, 3)
    add(other, ids[('uPN', 'DM1')][0], 4)
    nd = pd.DataFrame(neurons)
    P = pd.DataFrame(pairs)
    post = P[P.roi.str.match(r'^AL\(')].groupby(['bodyId_post', 'roi']).weight.sum()
    info = []
    for b in nd.bodyId:
        d = {}
        for s in sides:
            ps = int(post.get((b, f'AL({s})'), 0))
            d[f'AL({s})'] = dict(pre=60, post=max(ps, 1))
        info.append(json.dumps(d))
    nd['roiInfo_al'] = info
    if dataset == 'malecns':
        nd = nd.rename(columns={'cls_field': 'class'})
    else:
        nd = nd.drop(columns=['cls_field'])
    rois = dict(al_top=[f'AL({s})' for s in sides],
                al_all=[f'AL({s})' for s in sides] + [f'AL-{g}({s})' for g in GLOMS for s in sides])
    return nd, P, rois


def _built(dataset='hemibrain', sides=('R',), **kw):
    nd, P, rois = _planted(dataset, sides, **kw)
    cl = W.classify(nd, dataset)
    info = W.roi_info(nd)
    lobes = {s: W.make_lobe(dataset, s, cl, P, info, rois) for s in sides}
    return dict(neurons=nd.assign(status='Traced', statusLabel='Leaves'), pairs=P, rois=rois, classes=cl, info=info,
                lobes=lobes)


def test_lobe_quantities():
    gains = np.linspace(0.5, 2.0, len(GLOMS))
    B = _built(gains=gains)
    lb = B['lobes']['R']
    t = W.glomerulus_table(lb)
    assert (t.n_orn == N_ORN).all() and (t.n_upn == 1).all() and t.matched.all() and t.has_roi.all()
    want = np.array([N_ORN * max(3, round(30 * g)) for g in gains], dtype=float)
    assert np.allclose(t.loc[GLOMS, 'orn_pn_per_pn'], want)
    assert np.allclose(t.loc[GLOMS, 'orn_pn_per_pair'], want / N_ORN)
    # the background (1 synapse) is below the minimum and not counted; the 'other' neuron is not an LN
    assert t.loc['DM1', 'ln_orn_per_orn'] == pytest.approx(5.0)
    assert t.loc['VA2', 'ln_orn_per_orn'] == 0.0
    assert t.loc['DL1', 'orn_ln_per_orn'] == pytest.approx(12.0)   # two LNs take 6 from each DL1 ORN


def test_lateral_matrix_finds_the_planted_paths():
    lb = _built()['lobes']['R']
    M = W.lateral_matrices(lb, GLOMS)
    pre = M['pre']
    # each LN's input in the lobe: 6 from each of the source's ORNs and the background's 1 from each glomerulus (not
    # counted as a connection, but part of its input); it gives 5 synapses per target ORN and 10 to the target's PN
    share = N_ORN * 6 / (N_ORN * 6 + len(GLOMS))
    for a, b in PATHS:
        assert pre.loc[a, b] == pytest.approx(5.0 * share)
    off = pre.to_numpy().copy()
    for a, b in PATHS:
        off[GLOMS.index(a), GLOMS.index(b)] = 0
    assert np.allclose(off, 0)
    assert M['post'].loc['DL1', 'DM1'] == pytest.approx(10.0 * share)
    # per LN type: only lLN2F_a's paths (the even ones)
    ids = lb.members[lb.members.ln_type == 'lLN2F_a'].bodyId.tolist()
    Mt = W.lateral_matrices(lb, GLOMS, ids)['pre']
    assert Mt.loc['DL1', 'DM1'] == pytest.approx(5.0 * share) and Mt.loc['DL1', 'DM4'] == 0.0


def test_reach_and_matrix_helpers():
    assert W.reach_of(np.array([5, 3, 1, 1])) == 3      # 9 of 10 in the three largest
    assert W.reach_of(np.array([10, 0, 0])) == 1
    assert W.reach_of(np.zeros(3)) == 0
    lb = _built()['lobes']['R']
    r = W.ln_reach(lb, GLOMS)
    # each LN's synapses with ORNs and PNs lie in its source and its target (the background is not counted)
    assert (r.reach == 2).all() and (~r.broad).all()
    s = W.reach_summary(r, W.ln_reach_totals(lb, GLOMS))
    assert s['n_lns'] == len(PATHS) and s['share_output_broad'] == 0.0
    oo = W.pair_matrix(lb, 'ORN', 'ORN', GLOMS)
    assert oo.loc['V', 'VA2'] == pytest.approx(3 * N_ORN * 4 / (N_ORN * N_ORN))
    a = pd.DataFrame([[1.0, 2.0], [np.nan, 4.0]], index=['x', 'y'], columns=['x', 'y'])
    c = W.combine_sides([a, a * 3])
    assert c.loc['x', 'y'] == 4.0 and np.isnan(c.loc['y', 'x'])


# ---------------------------------------------------------------------------
# the deals

def test_place_and_deals():
    d = np.linspace(-1, 1, 1001)
    assert W.place(0.99, d)['passes'] and not W.place(0.5, d)['passes']
    assert W.place(-0.99, d)['passes'] and not W.place(-0.99, d, two_sided=False)['passes']
    p1, p2 = W.deal_perms(10, 5, (1, 2)), W.deal_perms(10, 5, (1, 2))
    assert np.array_equal(p1, p2) and not np.array_equal(p1, W.deal_perms(10, 5, (1, 3)))
    assert all(sorted(p) == list(range(10)) for p in p1)


def test_gain_test_passes_planted_and_not_dealt():
    rng = np.random.default_rng(3)
    g = [f'g{i}' for i in range(25)]
    q = pd.Series(rng.gamma(2.0, 1.0, 25), index=g)
    halves = {h: q * np.exp(rng.normal(scale=0.2, size=25)) for h in W.HALVES}
    res = W.gain_test(q, halves, n_deals=500, tag=(0,))
    assert res[-1]['predicts'] and res[0]['stat'] > 0.8
    # the deals' own rate of passing both halves: between the independent halves' 0.0025 and one half's 0.05
    assert 0.0 <= res[-1]['deals_rate_both'] <= 0.05
    dealt = pd.Series(q.to_numpy()[rng.permutation(25)], index=g)
    assert not W.gain_test(dealt, halves, n_deals=500, tag=(0,))[-1]['predicts']


def _lateral_data(seed=0, n_odors=17, c=1.0, noise=0.05):
    rng = np.random.default_rng(seed)
    S = [f'g{i}' for i in range(20)]
    M = np.zeros((20, 20))
    for t in range(20):
        M[rng.choice([i for i in range(20) if i != t], 2, replace=False), t] = rng.uniform(0.5, 1.5, 2)
    x = rng.gamma(1.5, 1.0, (20, n_odors))
    L = W.lateral_drive(M, x, np.arange(20))
    odors = [f'o{j}' for j in range(n_odors)]
    e = {h: pd.DataFrame(-c * L + rng.normal(scale=noise * L.std(), size=L.shape), index=S, columns=odors)
         for h in W.HALVES}
    return pd.DataFrame(M, index=S, columns=S), pd.DataFrame(x, index=S, columns=odors), e, S


def test_lateral_test_finds_planted_path_and_dealt_labels_fail():
    M, x, e, S = _lateral_data()
    res = W.lateral_test(M, x, e, S, n_deals=300, tag=(1,))
    assert res[-1]['predicts'] and res[0]['stat'] < -0.8
    # the same matrix with its labels dealt once: must not pass
    p = np.random.default_rng(11).permutation(len(S))
    Md = pd.DataFrame(M.to_numpy()[np.ix_(p, p)], index=S, columns=S)
    assert not W.lateral_test(Md, x, e, S, n_deals=300, tag=(1,))[-1]['predicts']
    # the shared pool (equal weights) is beside and decides nothing; it is finite
    assert np.isfinite(W.pool_stat(x, e['half_a'], S))


def test_pair_set_test():
    rng = np.random.default_rng(5)
    G = [f'g{i}' for i in range(30)]
    A = rng.gamma(1.0, 1.0, (30, 30))
    A[3, 7] = 50.0
    Q = pd.DataFrame(A, index=G, columns=G)
    r = W.pair_set_test(Q, [('g3', 'g7')], n_deals=500, tag=(2,))
    assert r['passes'] and r['pair_percentiles'][0] > 99.9
    r2 = W.pair_set_test(Q, [('g4', 'g9')], n_deals=500, tag=(2,))
    assert r2['pair_percentiles'][0] < 100.0
    # a zero among many zeros sits at its mean rank, not at the top
    Z = pd.DataFrame(np.zeros((30, 30)), index=G, columns=G)
    Z.iloc[0, 1] = 1.0
    rz = W.pair_set_test(Z, [('g4', 'g9')], n_deals=50, tag=(2,))
    assert 45 < rz['pair_percentiles'][0] < 55 and not rz['passes'] and rz['share_pairs_nonzero'] < 0.01
    # a glomerulus a lobe does not hold whole (NaN throughout) is left out of the deals
    Q2 = Q.copy()
    Q2.loc['g0', :] = np.nan
    Q2.loc[:, 'g0'] = np.nan
    assert 'g0' not in W.finite_glomeruli(Q2)
    oe = W.over_expected(pd.DataFrame(np.ones((4, 4)), index=list('abcd'), columns=list('abcd')))
    off = oe.to_numpy()[~np.eye(4, dtype=bool)]
    assert np.allclose(off, off[0])     # even margins: every pair alike


# ---------------------------------------------------------------------------
# the residuals, against E135's own functions

def test_cv_residuals_match_e135():
    rng = np.random.default_rng(2)
    G, O = 5, 8
    gl, od = [f'g{i}' for i in range(G)], [f'o{j}' for j in range(O)]
    orn = rng.gamma(1.5, 1.0, (4, G, O))
    pn = 2.0 * orn.mean(axis=0)[None] + rng.normal(scale=0.1, size=(3, G, O))
    folds = [['o0', 'o1'], ['o2', 'o3', 'o4'], ['o5', 'o6', 'o7']]
    cv = W.cv_residuals(orn, pn, gl, od, folds)
    t = [2, 3, 4, 5, 6, 7]
    st = E135.measured_step(orn[:, :, t], pn[:, :, t], gl, [od[i] for i in t])
    res = E135.residuals(orn[:, :, [0, 1]], pn[:, :, [0, 1]], st, gl, ['o0', 'o1'])
    assert np.allclose(cv[['o0', 'o1']].to_numpy(), res.to_numpy())
    assert np.isfinite(cv.to_numpy()).all()


# ---------------------------------------------------------------------------
# steps 1 and 2 end to end on planted data

def _planted_recordings(gains, seed=0, n_orn=6, n_pn=6, n_odors=17, c=0.6):
    """Planted terminals and dendrites on GLOMS: dendrites = gain x own terminal - c x the planted LN paths' drive."""
    rng = np.random.default_rng(seed)
    G = len(GLOMS)
    odors = [f'o{j}' for j in range(n_odors)]
    x = rng.gamma(1.5, 1.0, (G, n_odors))
    M = np.zeros((G, G))
    for a, b in PATHS:
        M[GLOMS.index(a), GLOMS.index(b)] = 1.0
    L = W.lateral_drive(M, x, np.arange(G))
    orn = x[None] + rng.normal(scale=0.02, size=(n_orn, G, n_odors))
    den = np.asarray(gains)[:, None] * x - c * L
    pn = den[None] + rng.normal(scale=0.02, size=(n_pn, G, n_odors))
    folds = [odors[i:i + 3] for i in range(0, n_odors, 3)]
    R = dict(orn=orn, pn=pn, orn_all=orn, partners=list(GLOMS), glomeruli=list(GLOMS), odors=odors,
             halves={'half_a': [0, 1, 2], 'half_b': [3, 4, 5]}, folds=folds, pn_flies=[f'f{i}' for i in range(n_pn)])
    total = E135._total(orn)
    rows = []
    for name, idx in (('all', list(range(n_pn))), ('half_a', [0, 1, 2]), ('half_b', [3, 4, 5])):
        st = E135.measured_step(orn, pn[idx], GLOMS, odors, total).reset_index()
        st.insert(0, 'flies', name)
        rows.append(st)
    saved = pd.concat(rows, ignore_index=True)
    return R, saved


def test_steps_1_and_2_on_planted_data(tmp_path, monkeypatch):
    monkeypatch.setattr(W, 'out_dir', lambda: tmp_path)
    gains = np.linspace(0.5, 2.5, len(GLOMS))[np.random.default_rng(4).permutation(len(GLOMS))]
    built = {'hemibrain': _built('hemibrain', ('R',), gains=gains),
             'malecns': _built('malecns', ('R', 'L'), gains=gains)}
    gl = dict(recorded28=list(GLOMS), input36=list(GLOMS), wiring54=list(GLOMS))
    inv = W.part_inventory(built, write=False, model_gl=gl, min_matched=10)
    s = inv['summary']
    assert s['matched_recorded'] == {'hemibrain': len(GLOMS), 'malecns': len(GLOMS)} and not s['stop_rule']['stop']
    assert inv['glomeruli'].held_whole.all()
    R, saved = _planted_recordings(gains)
    recs = {r: R for r in (W.GAIN_READING, *W.READINGS_BESIDE)}
    sv = {r: saved for r in recs}
    c = W.part_classes(built, recs=recs, n_deals=200, write=True, inventory=inv, lock_check=False, saved=sv)
    for name in ('step1_tests.csv', 'step1_deals.npz', 'class_glomeruli.csv', 'lateral_matrix.csv', 'orn_orn.csv',
                 'ln_reach.csv', 'ln_reach_summary.csv', 'step1_cv_residuals.csv', 'ln_ln_by_type.csv',
                 'step1_summary.json', 'e135_identity.json'):
        assert (tmp_path / name).exists(), name
    assert all(v['passes'] for v in c['summary']['identity'].values())
    prim = {p['test']: p for p in c['summary']['primary']}
    # the planted ORN -> PN synapses per PN follow the planted gains, and the planted LN paths drive the residual
    assert prim[f'T1_{W.GAIN_PRIMARY}']['predicts_class']
    assert prim['T2_lateral_pre']['predicts_class']
    assert c['summary']['letter']['letter'].startswith('c')
    t = c['tests']
    assert set(t[t.half == 'both'].variant) == {'combined', 'AL(R)', 'AL(L)'}
    p = W.part_pairs(built, tables=c['tables'], n_deals=200, write=True, inventory=inv, lock_check=False)
    assert (tmp_path / 'step2_pairs.csv').exists() and (tmp_path / 'step2_summary.json').exists()
    pr = p['pairs']
    z1 = pr[(pr.set == 'Z1_V_to_VA2') & (pr.matrix == 'orn_orn') & (pr.norm == 'raw') & (pr.variant == 'combined')]
    assert z1.passes.all() and len(z1) == 2
    m1 = pr[(pr.set == 'M1_DL1_to_DM1_DM4') & (pr.matrix == 'pre') & (pr.norm == 'raw') & (pr.variant == 'combined')]
    assert m1.passes.all()
    found = {(x['set'], x['matrix']): x['found'] for x in p['summary']['sets']}
    assert found[('Z1_V_to_VA2', 'orn_orn')] and found[('M1_DL1_to_DM1_DM4', 'pre')]
    # Z1 on the lateral matrix: no LN path from V to VA2 was planted
    assert not found[('Z1_V_to_VA2', 'pre')]


def test_dealt_planted_wiring_does_not_predict():
    """The same planted recordings against a connectome whose gains and LN paths are dealt to other glomeruli."""
    gains = np.linspace(0.5, 2.5, len(GLOMS))
    rng = np.random.default_rng(8)
    perm = rng.permutation(len(GLOMS))
    built = {'hemibrain': _built('hemibrain', ('R',), gains=gains[perm]),
             'malecns': _built('malecns', ('R', 'L'), gains=gains[perm])}
    gl = dict(recorded28=list(GLOMS), input36=list(GLOMS), wiring54=list(GLOMS))
    inv = W.part_inventory(built, write=False, model_gl=gl, min_matched=10)
    global PATHS
    keep = PATHS
    try:
        R, saved = _planted_recordings(gains)
        PATHS = [(GLOMS[perm[GLOMS.index(a)]], GLOMS[perm[GLOMS.index(b)]]) for a, b in keep]
        R2, saved2 = _planted_recordings(gains)
    finally:
        PATHS = keep
    recs = {r: R2 for r in (W.GAIN_READING, *W.READINGS_BESIDE)}
    c = W.part_classes(built, recs=recs, n_deals=200, write=False, inventory=inv, lock_check=False,
                       saved={r: saved2 for r in recs})
    prim = {p['test']: p for p in c['summary']['primary']}
    assert not prim[f'T1_{W.GAIN_PRIMARY}']['predicts_class']
    assert not prim['T2_lateral_pre']['predicts_class']


# ---------------------------------------------------------------------------
# the stop rule, the letter, the lock

def test_stop_rule_and_letter():
    s = W.stop_rule({'hemibrain': 19, 'malecns': 28})
    assert not s['stop'] and s['datasets_kept'] == ['malecns'] and s['datasets_dropped'] == ['hemibrain']
    s = W.stop_rule({'hemibrain': 19, 'malecns': 5})
    assert s['stop'] and s['letter'] == 'z'
    assert W.letter_so_far(True, [])['letter'] == 'z'
    assert W.letter_so_far(False, [dict(test='T1', predicts_class=False)])['letter'] == 'd'
    assert W.letter_so_far(False, [dict(test='T1', predicts_class=True)])['letter'].startswith('c')


def test_named_sets_on_the_matched_glomeruli():
    sets = {s['id']: s for s in W.named_sets(GLOMS)}
    assert sets['Z1_V_to_VA2']['pairs'] == [('V', 'VA2')]
    assert len(sets['Z2_into_DM1']['pairs']) == len(GLOMS) - 1
    assert sets['M2_DL5_to_DM2_DM3']['pairs'] == [('DL5', 'DM2'), ('DL5', 'DM3')]
    assert W.named_sets(['DM1', 'DL5'])[0]['pairs'] == []


def test_lock_refuses_an_existing_file(tmp_path):
    p = tmp_path / 'E209_lock.json'
    p.write_text('{}')
    with pytest.raises(RuntimeError):
        W.write_lock(p, copy=False)
    with pytest.raises(RuntimeError):
        W.require_lock(tmp_path / 'missing.json')
