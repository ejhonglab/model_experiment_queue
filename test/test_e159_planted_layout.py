"""E159's part P (experiments/E159_planted_layout.py) on planted values: no older fly, no saved run."""
import numpy as np
import pandas as pd
import pytest

from experiments import E159_planted_layout as P

ODORS = ['2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol']
NAMES = [f's{i}' for i in range(8)]


def _layout(full=False):
    """Six older flies: two recordings each, the first three odors in both (the complete block)."""
    rng = np.random.default_rng(0)
    flies = {}
    for k in range(6):
        if full:
            recs = [dict(recording='r0', odors=ODORS, n_cells=100 + 10 * k)]
        else:
            rest = [o for o in ODORS[3:]]
            pick = list(rng.permutation(rest))
            recs = [dict(recording='r0', odors=ODORS[:3] + pick[:3], n_cells=60 + 5 * k),
                    dict(recording='r1', odors=ODORS[:3] + pick[3:6], n_cells=40)]
        flies[f'old{k}'] = recs
    return P.layout_from_dict(dict(odors=ODORS, complete_block=ODORS[:3], flies=flies))


def _view(rng):
    return 0.5 + rng.random(len(ODORS))


def _cells(n_flies=8, n_cells=200, noise=0.05, uniform=False, seed=1):
    """Complete flies: one view of the odors times a factor per fly, each cell responding with the view's
    probability (or every cell alike with `uniform`), plus fly noise."""
    rng = np.random.default_rng(seed)
    view = _view(np.random.default_rng(99))
    out = {}
    for i in range(n_flies):
        fac = 0.5 + rng.random()
        v = view * fac * (1 + noise * rng.standard_normal(len(ODORS)))
        if uniform:
            vals = np.tile(v, (n_cells, 1))
            resp = np.tile(np.clip(v / v.max() * 0.3, 0, 1), (n_cells, 1))
        else:
            vals = v[None, :] * (0.5 + rng.random((n_cells, len(ODORS))))
            resp = (rng.random((n_cells, len(ODORS))) < np.clip(v / v.max() * 0.3, 0, 1)).astype(float)
        out[f'c{i}'] = P.Cells(values=vals, responds=resp, odors=list(ODORS))
    return out, view


def _model(view, spread=0.6):
    """Eight settings on the four T wirings: the view bent by a growing amount (s0 nearest), as multiples of a factor
    per row."""
    rng = np.random.default_rng(5)
    bend = rng.standard_normal(len(ODORS))
    rows, parts = [], {q: [] for q in P.STRENGTH_PARTS}
    for i, n in enumerate(NAMES):
        for j, w in enumerate(P.T_WIRINGS):
            rows.append((n, w))
            row = view * np.exp(spread * i / len(NAMES) * bend + 0.01 * rng.standard_normal(len(ODORS)))
            for q in P.STRENGTH_PARTS:
                parts[q].append(row * (1 + j))
    return P.Model(rows=rows, parts={q: np.vstack(v) for q, v in parts.items()}, odors=list(ODORS))


def test_proportional_counts():
    c = P.proportional_counts(101, [60, 40])
    assert c.sum() == 101 and list(c) == [61, 40]
    c = P.proportional_counts(5, [1000, 1, 1])
    assert c.sum() == 5 and (c >= 1).all()
    with pytest.raises(ValueError):
        P.proportional_counts(0, [1])


def test_assign_cells():
    lay = _layout()
    recs = lay.flies['old0']
    a = P.assign_cells(200, recs, np.random.default_rng(0))
    want = P.proportional_counts(200, [r.n_cells for r in recs])
    assert list(np.bincount(a, minlength=len(recs))) == list(want)


def test_layout_from_dict():
    d = dict(odors=ODORS, complete_block=['2h'], flies={'a': [dict(recording='r', odors=['2h', 'zz'], n_cells=3),
                                                             dict(recording='e', odors=['zz'], n_cells=3)]})
    lay = P.layout_from_dict(d)
    assert lay.flies['a'] == (P.Recording('r', ('2h',), 3),)
    with pytest.raises(ValueError, match='lacks'):
        P.layout_from_dict(dict(d, complete_block=['IaA']))


def test_dealt_raw_one_recording_is_complete():
    cells, _ = _cells(n_flies=1)
    c = cells['c0']
    rec = [P.Recording('r', tuple(ODORS), 5)]
    d = P.dealt_raw(c, np.zeros(c.values.shape[0], dtype=int), rec, ODORS)
    f = P.complete_raw(c, ODORS)
    for q in P.STRENGTH_PARTS:
        assert np.array_equal(d[q], f[q])
    assert np.allclose(f['strength/rate'], c.responds.mean(axis=0))


def test_every_odor_given_returns_complete_reading():
    """A layout with every odor given in one recording per fly: the anchor rule with every odor an anchor returns the
    complete reading exactly; a scale per fly (scales fitted onto the other flies' mean, not each row's own mean)
    orders the settings as the complete reading does, and the scale per recording is the whole fly's."""
    lay = _layout(full=True)
    cells, view = _cells(n_flies=6, uniform=True, noise=0.05)
    model = _model(view)
    deal = P.planted_deals(list(cells), lay, n=1, label='t')[0]
    cv = P.complete_values(cells, deal.flies, ODORS, model, NAMES)
    assert P.recording_anchors(lay, ODORS) == ODORS
    assert np.allclose(P.deal_values(cells, deal, lay, ODORS, model, 'anchor', NAMES), cv, atol=1e-12,
                       equal_nan=True)
    a = P.deal_values(cells, deal, lay, ODORS, model, 'fly_scale', NAMES)
    assert np.allclose(a, P.deal_values(cells, deal, lay, ODORS, model, 'fly_scale_whole', NAMES), atol=1e-12)
    assert P.rho(a, cv) > 0.95


def test_scale_per_recording_recovers_factor_per_recording():
    """Recordings planted as one view times a factor per recording: a scale per recording puts every fly's row on the
    view (up to one common factor), which one scale for the whole fly cannot."""
    rng = np.random.default_rng(3)
    view = _view(rng)
    rec_fly = np.array([0, 0, 1, 1, 2])
    masks = [ODORS[:6], ODORS[:3] + ODORS[6:], ODORS[:5], ODORS[:3] + ODORS[5:], ODORS]
    rec = {}
    for q in P.STRENGTH_PARTS:
        X = np.full((len(rec_fly), len(ODORS)), np.nan)
        for k, m in enumerate(masks):
            idx = [ODORS.index(o) for o in m]
            X[k, idx] = view[idx] * (0.3 + 2 * rng.random())
        rec[q] = X
    pooled = {q: np.full((3, len(ODORS)), np.nan) for q in P.STRENGTH_PARTS}
    Y = P.rule_rows(rec, rec_fly, pooled, 'fly_scale', [])
    for q in P.STRENGTH_PARTS:
        r = Y[q] / view[None, :]
        assert np.allclose(r, r[0, 0], rtol=1e-6)


def test_scale_per_fly_recovers_planted_order():
    """Flies one view times a factor per fly, dealt into partial layouts: a scale per fly finds the complete
    reading's order of the settings."""
    lay = _layout()
    cells, view = _cells(n_flies=8, noise=0.05, uniform=True)
    model = _model(view)
    df, classes = P.score_population('P3', cells, lay, model, NAMES, n=20)
    assert classes['fly_scale']['recovers'] and classes['fly_scale_whole']['recovers']
    assert df.loc[df.rule == 'fly_scale', 'rho'].min() > 0.9
    cv = P.complete_values(cells, list(cells), ODORS, model, NAMES)
    assert P.rho(cv, pd.Series(np.arange(len(NAMES)), index=NAMES)) > 0.9


def test_planted_deals_and_reading_of_record():
    lay = _layout()
    d = P.planted_deals([f'm{i}' for i in range(72)], lay, n=5, per_deal=14, label='P2')
    assert all(len(x.flies) == 14 == len(x.layouts) for x in d)
    assert d == P.planted_deals([f'm{i}' for i in range(72)], lay, n=5, per_deal=14, label='P2')
    d = P.planted_deals(['a', 'b', 'c'], lay, n=3, label='P3')
    assert all(len(set(x.layouts)) == 3 for x in d)
    cls = {'P1': {'fly_scale': {'recovers': True}, 'anchor': {'recovers': False}},
           'P2': {'fly_scale': {'recovers': False}, 'anchor': True}}
    assert P.usable(cls, 'fly_scale') == 'in doubt' and P.usable(cls, 'anchor') == 'not usable'
    assert P.reading_of_record('usable', None, True) == 'fly_scale'
    assert P.reading_of_record('not usable', 'usable', True) == 'complete_block'
    assert P.reading_of_record('not usable', 'not usable', False) == 'none'
