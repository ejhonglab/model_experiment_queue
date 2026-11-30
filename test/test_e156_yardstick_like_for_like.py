"""Tests of experiments/E156_yardstick_like_for_like.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E155_no_step_by_term as E
from experiments import E156_yardstick_like_for_like as M

ODORS = [f'o{i}' for i in range(6)]
PAIRS = [f'{a}|{b}' for i, a in enumerate(ODORS) for b in ODORS[i + 1:]]


def _parts(rng, base, shift=0.0, scale=0.05):
    out = {}
    for q in E.PARTS:
        cols = PAIRS if q.startswith('sharing') else ODORS
        v = base[q] + shift + rng.normal(0, scale, len(cols))
        if q in E.STRENGTH_PARTS:
            v = v / v.mean()
        out[q] = pd.Series(v, index=cols)
    return out


@pytest.fixture
def planted(monkeypatch):
    rng = np.random.default_rng(0)
    base = {q: rng.uniform(0.3, 0.9, len(PAIRS if q.startswith('sharing') else ODORS)) for q in E.PARTS}
    orn = {f'orn{i}': _parts(rng, base) for i in range(3)}
    down = {f'd{i}': _parts(rng, base, shift=0.2) for i in range(4)}
    fp = {'orn/x': {q: pd.DataFrame({f: v[q] for f, v in orn.items()}).T for q in E.PARTS},
          'down/x': {q: pd.DataFrame({f: v[q] for f, v in down.items()}).T for q in E.PARTS}}
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: fp[source])
    monkeypatch.setattr(E, 'source_flies', lambda source: list(fp[source][E.PARTS[0]].index))
    monkeypatch.setattr(E, 'step_odors', lambda name: tuple(ODORS))
    monkeypatch.setitem(E.STEPS, 'orn->x', E.Step('orn->x', 'orn/x', 'down/x', 'from_orn'))
    monkeypatch.setattr(E, '_C', {})
    monkeypatch.setitem(E._C, ('draws', 'down/x', 200, False), np.random.default_rng(1).integers(0, 4, size=(200, 4)))
    model_input = _parts(rng, base, shift=0.05)
    dmean = {q: fp['down/x'][q].mean(axis=0) for q in E.PARTS}
    return model_input, dmean


def test_the_input_put_in_as_a_setting_reads_level(planted):
    model_input, dmean = planted
    p = M.pair(model_input, {q: s.copy() for q, s in model_input.items()}, 'orn->x', n_boot=200)
    for c in E.CLASS_TERMS:
        assert p[f'{c}:below'] == 0.0 and p[f'{c}:above'] == 0.0 and p[f'{c}:ties'] == 200
        assert p[f'{c}:cls'] == 'level with no step'
    q = M.pair(dmean, model_input, 'orn->x', n_boot=200)
    assert q['pattern:cls'] == 'nearer than no step' and 'a description' in q['pattern:wording']
    assert q['strength:wording'] == q['strength:cls']


def test_relation():
    n, f, lv = 'nearer than no step', 'further than no step', 'level with no step'
    assert M.relation(n, n) == 'agree' and M.relation(n, lv) == 'adjacent' and M.relation(n, f) == 'oppose'
    assert M.relation(n, 'no class') is None and M.relation(None, n) is None


def test_inputs_named():
    assert set(M.INPUT_PANEL) == set(M.ORN_STEPS)
    p = M.model_input_path('P3', 'validation2', 'validation2')
    assert p.name == 'validation2_fitted__C2__P3__orn__validation2__on.parquet'
