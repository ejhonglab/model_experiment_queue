"""E160's zone read (experiments/E160_coresponders.py, `part_zone`'s pieces) on planted values."""
import numpy as np
import pandas as pd

from experiments import E160_coresponders as E


def test_variance_explained_within_type():
    """A zone that carries the number of odors only through the KC type explains much against plain permutations and
    nothing beyond the within-type permutations; a zone that carries it within each type explains it against both."""
    rng = np.random.default_rng(0)
    n = 600
    kc_type = pd.Series(np.repeat(['ab', 'g', "a'b'"], n // 3))
    by_type = kc_type.map({'ab': 0.0, 'g': 3.0, "a'b'": 1.0})
    zone_by_type = kc_type.map({'ab': 'core', 'g': 'shell', "a'b'": 'middle'})
    y = by_type + rng.normal(0, 0.3, n)
    plain = E.variance_explained(zone_by_type, y, 50, 0)
    within = E.variance_explained_within(zone_by_type, y, kc_type, 50, 0)
    assert plain['share'] > plain['perm_p95'] and abs(within['share'] - within['within_perm_p95']) < 1e-9
    zone_own = pd.Series(rng.permutation(np.repeat(['core', 'shell'], n // 2)))
    y2 = by_type + 2.0 * (zone_own == 'shell') + rng.normal(0, 0.3, n)
    w2 = E.variance_explained_within(zone_own, y2, kc_type, 50, 0)
    assert w2['share'] > w2['within_perm_p95']


def test_zone_verdict_order():
    assert max(['none', 'a handle', 'carries'], key=E.ZONE_ORDER.get) == 'carries'
    assert E.ZONE_ORDER[E.NOT_CLASSED] < E.ZONE_ORDER['none']
