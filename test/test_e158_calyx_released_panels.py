"""Tests of experiments/E158_calyx_released_panels.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E158_calyx_released_panels as M


def test_the_grid():
    assert len(M.CELLS) == 24 and len(M.NEW_CELLS) == 16 and len(M.SAVED_CELLS) == 8
    assert len({c.name for c in M.CELLS}) == 24
    assert [sum(c.part == p for c in M.NEW_CELLS) for p in (1, 2, 3)] == [6, 7, 3]
    parts = [c.part for c in M.NEW_CELLS]
    assert parts == sorted(parts)                                  # 314, then 31.4, then 1000
    for p in (1, 2, 3):
        ks = [c.kckc for c in M.NEW_CELLS if c.part == p]
        assert ks == sorted(ks, reverse=True)                      # each part from the highest dose down
    assert {c.saved for c in M.SAVED_CELLS} == set(M.SAVED.values())
    fam = M.cell('a31p4_k1_b1')
    assert fam.saved == 'family' and M.cell_z(fam) == dict(aplpn=0.0, kckc=0.0, inhadd=0.0, inhsc=0.0)
    d58 = next(c for c in M.CELLS if c.saved == 'E141:D5.8_inhadd1000')
    assert d58.kckc == pytest.approx(3.24 ** 1.5) and d58.aplpn == 0.155 and d58.pn_inhadd == 1000.0


def test_losses():
    e = {k: 1.0 for k in M.READINGS}
    e['pn_bouton/megamat/on'] = 2.0
    e['kc_soma/apl16/off'] = 3.0
    assert M.megamat_term(e) == pytest.approx(np.sqrt((1 + 4 + 1 + 1) / 4))
    assert M.megamat_term(e, without_boutons=True) == pytest.approx(1.0)
    assert M.apl16_term(e) == pytest.approx(np.sqrt(5.0))
    t = M.loss_terms(e)
    assert M.loss(e) == pytest.approx(np.sqrt((t['megamat'] ** 2 + 1 + 5) / 3))
    assert M.loss(e, 'per_reading') == pytest.approx(np.sqrt((1 + 4 + 1 + 1 + 1 + 1 + 9) / 7))


def test_consistency():
    rng = np.random.default_rng(0)
    base = rng.normal(size=24)
    a = pd.DataFrame({f's{i}': base + rng.normal(0, 0.05, 24) for i in range(10)})
    b = pd.DataFrame({f's{i}': base + rng.normal(0, 0.05, 24) for i in range(10)})
    assert M.consistency(a, b)['decides']
    c = pd.DataFrame({f's{i}': rng.normal(size=24) for i in range(10)})
    assert not M.consistency(a, c)['decides']
