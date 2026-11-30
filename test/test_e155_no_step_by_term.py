"""Tests of experiments/E155_no_step_by_term.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E155_no_step_by_term as E

ODORS = [f'o{i}' for i in range(7)]
PAIRS = [f'{a}|{b}' for i, a in enumerate(ODORS) for b in ODORS[i + 1:]]


def _flies(rng, n, shift=0.0, scale=0.05, base=None):
    base = base if base is not None else {q: rng.uniform(0.3, 0.9, len(PAIRS if q.startswith('sharing') else ODORS))
                                          for q in E.PARTS}
    out = {}
    for q in E.PARTS:
        cols = PAIRS if q.startswith('sharing') else ODORS
        A = base[q][None, :] + shift + rng.normal(0, scale, (n, len(cols)))
        if q in E.STRENGTH_PARTS:
            A = A / A.mean(axis=1, keepdims=True)
        out[q] = pd.DataFrame(A, index=[f'f{i}' for i in range(n)], columns=cols)
    return out, base


@pytest.fixture
def planted(monkeypatch):
    rng = np.random.default_rng(0)
    parts = {}
    parts['up'], base = _flies(rng, 6)
    parts['same'] = {q: df.copy() for q, df in parts['up'].items()}
    parts['down'], _ = _flies(rng, 5, shift=0.25, base=base)
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: parts[source])
    monkeypatch.setattr(E, 'source_flies', lambda source: list(parts[source][E.PARTS[0]].index))
    monkeypatch.setattr(E, 'step_odors', lambda name: tuple(ODORS))
    monkeypatch.setitem(E.STEPS, 'up->same', E.Step('up->same', 'up', 'same', 'stage_before'))
    monkeypatch.setitem(E.STEPS, 'up->down', E.Step('up->down', 'up', 'down', 'stage_before'))
    monkeypatch.setattr(E, '_C', {})
    return parts


def test_same_stage_gives_zero(planted):
    y = E.yardstick('up->same')
    for c in ['strength', 'level', 'pattern', 'sharing'] + [f'{q}:{t}' for q in E.SHARING_PARTS
                                                           for t in ('level', 'spread', 'order', 'pattern')]:
        assert abs(y[c]) < 1e-6, c          # the order is a root of a difference of rounded products


def test_split_adds_up_and_classes(planted, monkeypatch):
    y = E.yardstick('up->down')
    assert y['level'] ** 2 + y['pattern'] ** 2 == pytest.approx(y['sharing'] ** 2)
    assert y['sharing/who:level'] < 0               # the upstream flies' distances sit below the downstream flies'
    ref = E.reference('up->down')
    down_mean = dict(ref.mean)
    up_mean = E.yardstick_views('up->down')
    monkeypatch.setitem(E._C, ('draws', 'down', 200, False),
                        np.random.default_rng(1).integers(0, 5, size=(200, 5)))
    monkeypatch.setitem(E._C, ('draws', 'up', 200, True), np.random.default_rng(2).integers(0, 6, size=(200, 6)))
    Wd, Wu = E.paired_weights('up->down', 200)
    assert Wd.shape == (200, 5) and Wu.shape == (200, 6) and np.allclose(Wd.sum(axis=1), 1)
    ys = [E.terms([E.yardstick_views('up->down', Wu[b])], ref, {q: m[b] for q, m in ref.means_of(Wd).items()}).iloc[0]
          for b in range(200)]
    ys = pd.DataFrame(ys)
    at_down, = E.resampled_terms([down_mean], 'up->down', Wd)
    for term in ('pattern', 'strength'):
        # a model equal to the downstream flies' mean is nearer; one equal to the yardstick on every resample is level
        assert E.classify(E.nearer_share(at_down, ys, term), E.further_share(at_down, ys, term)) == \
            'nearer than no step'
        assert E.classify(E.nearer_share(ys, ys, term), E.further_share(ys, ys, term)) == 'level with no step'
    assert E.classify(0.1, 0.85) == 'further than no step' and E.classify(0.5, 0.5) == 'level with no step'
    assert E.wording('nearer than no step', 'strength') == 'nearer than no step'
    assert 'a description' in E.wording('nearer than no step', 'pattern')


def test_own_change_equal_to_the_flies_gives_zero(planted):
    ref = E.reference('up->down')
    up_mean = E.yardstick_views('up->down')
    # a model whose own change is the flies' change, from a model upstream view of its own
    m_up = {q: up_mean[q] * 1.3 + 0.1 for q in up_mean}
    m_down = {q: m_up[q] + (ref.mean[q] - up_mean[q]) for q in up_mean}
    t = E.terms([E.own_change_views('up->down', m_up, m_down)], ref).iloc[0]
    for c in ('strength', 'level', 'pattern', 'sharing'):
        assert abs(t[c]) < 1e-6, c


def test_resample_modes(planted, monkeypatch):
    monkeypatch.setitem(E._C, ('draws', 'down', 300, False), np.random.default_rng(1).integers(0, 5, size=(300, 5)))
    monkeypatch.setitem(E._C, ('draws', 'up', 300, True), np.random.default_rng(2).integers(0, 6, size=(300, 6)))
    up_mean = E.yardstick_views('up->down')
    Wd, _ = E.paired_weights('up->down', 300)
    model, = E.resampled_terms([up_mean], 'up->down', Wd)
    for term in ('pattern', 'strength', 'sharing/who:level'):
        # under 'fixed' a model equal to the upstream flies' mean ties with the yardstick on every resample
        c = E.setting_class(model, 'up->down', 'fixed', term, 300)
        assert c['share_below'] == 0.0 and c['share_above'] == 0.0 and c['cls'] == 'level with no step'
        assert E.control_rows('up->down', 300)[term].equals(E.yardstick_rows('up->down', 'fixed', 300)[term])
    # under 'paired' the resampled yardstick carries the upstream flies' sampling: the control's share is reported
    c = E.setting_class(model, 'up->down', 'paired', 'pattern', 300)
    assert 0.0 < c['share_below'] < 1.0 and c['share_below'] + c['share_above'] == pytest.approx(1.0)
    # the vectorized split is E154's split_terms
    rng = np.random.default_rng(5)
    A, m = rng.uniform(0, 1, (4, 21)), rng.uniform(0, 1, 21)
    A[1, 3] = np.nan
    t, u = E.split_rows(A, m, 0.3), E.S4.split_terms(A, m, 0.3)
    for k in u:
        assert np.allclose(t[k], u[k], atol=1e-12, equal_nan=True), k
