"""E164's part V (experiments/E164_part_v.py) on planted values: no saved run is read."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E164_part_v as V


def test_classify():
    sp = {'i': 0.03, 'j': 0.07}
    assert V.classify({'i': -0.05, 'j': -0.08}, sp, -1) == 'found again'
    assert V.classify({'i': -0.05, 'j': -0.05}, sp, -1) == 'in one set'
    assert V.classify({'i': 0.05, 'j': 0.08}, sp, -1) == "the six's alone"
    assert V.classify({'i': -0.01, 'j': np.nan}, sp, -1) == "the six's alone"


def test_view_values():
    sc = SimpleNamespace(views={'strength': 1.1, 'sharing': 0.9, 'breadth': 0.4}, error=0.8)
    assert V.view_values(sc) == {'strength': 1.1, 'sharing': 0.9, 'breadth': 0.4, 'all': 0.8}


def test_spread(monkeypatch):
    ws = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
    monkeypatch.setattr(V, 'wirings', lambda: ws)
    x = np.arange(8, dtype=float) / 10
    fam = pd.DataFrame(dict(wiring=list(ws), strength=x))
    assert V.spread(fam) == pytest.approx(np.std(x, ddof=1))
    assert np.isnan(V.spread(fam.iloc[:7]))
