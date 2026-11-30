"""Tests of experiments/E157_bouton_step_like_for_like.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E157_bouton_step_like_for_like as M


def test_units_of():
    t = pd.DataFrame([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]], index=['A', 'B', 'C'], columns=['o1', 'o2'])
    X, g = M.units_of(t)
    assert len(X) == 3 and list(g) == ['A', 'B', 'C']
    X, g = M.units_of(t, pd.Series({'A': 2, 'B': 0, 'C': 3}))
    assert list(g) == ['A', 'A', 'C', 'C', 'C'] and X.iloc[2].tolist() == [5.0, 6.0]
    X, g = M.units_of(t, pd.Series({'A': 1, 'B': 1, 'C': 1}))
    assert (X.to_numpy() == t.to_numpy()).all()          # every count at one: the table counted once


def test_rise_parts_add_up():
    terms = pd.DataFrame({'pattern': [0.70, 0.71, 0.95, 0.97], 'strength': [1.05, 1.00, 1.08, 1.06]},
                         index=[1, 2, 3, 4])
    p = M.rise_parts(terms)
    for c in ('pattern', 'strength'):
        assert p[c]['counting'] + p[c]['reading'] == pytest.approx(p[c]['rise'])
        assert p[c]['count_first']['counting'] + p[c]['count_first']['reading'] == pytest.approx(p[c]['rise'])
        assert p[c]['read_first']['counting'] + p[c]['read_first']['reading'] == pytest.approx(p[c]['rise'])
    assert p['pattern']['rise'] == pytest.approx(0.27) and p['pattern']['counting'] == pytest.approx(0.015)
    assert M.rise_class(p['pattern']['counting'], p['pattern']['rise']) == "the reading's"
    assert M.rise_class(0.2, 0.25) == "the counting's" and M.rise_class(0.1, 0.2) == 'both'
    assert M.rise_class(0.1, -0.2) == 'no class'
