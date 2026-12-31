"""analyses/spontaneous_rate_checks.py's statistics on made-up numbers, and Hallem's tables."""
import numpy as np
from scipy.stats import spearmanr

from analyses import spontaneous_rate_checks as S


def test_rank_correlations_match_scipy():
    rng = np.random.default_rng(1)
    p, x = rng.normal(size=(16, 5)), rng.integers(0, 6, size=(16, 3)).astype(float)
    got = S.rank_correlations(p, x)
    want = [[spearmanr(x[:, i], p[:, j])[0] for j in range(5)] for i in range(3)]
    assert np.allclose(got, want)


def test_r_squared():
    x = np.arange(10.)
    assert np.isclose(S.r_squared(x, 3 - 2 * x), 1)
    y = np.random.default_rng(0).normal(size=10)
    resid = y - np.polyval(np.polyfit(x, y, 1), x)
    assert np.isclose(S.r_squared(x, y), 1 - resid.var() / y.var())


def test_hallem_tables():
    rate, evoked = S.hallem()
    assert list(rate.index) == list(evoked.index) and rate.index.is_unique
    assert len(rate) == 23 and (rate > 0).all()
