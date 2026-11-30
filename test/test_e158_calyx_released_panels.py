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
    e['megamat/pn_bouton'] = 2.0
    e['apl16/off'] = 3.0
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


def test_lock_refuses_until_ruled():
    assert any(v is None for v in M.RULINGS.values())
    with pytest.raises(RuntimeError):
        M.lock_contents()
    with pytest.raises(RuntimeError):
        M.ruled('N1')
    assert M.prediction()['predicted_outcome'] == '(b) or (c), even'


def test_neighbours_and_steps():
    c = M.cell('a314_k3p24_b1')
    n = {x.name for x in M.neighbours(c, 'kckc')}
    assert n == {'a314_k1p8_b1', 'a314_k5p832_b1'}
    assert {x.name for x in M.neighbours(c, 'aplpn')} == {'a314_k3p24_b0p155'}
    assert {x.name for x in M.neighbours(c, 'pn_inhadd')} == {'a31p4_k3p24_b1', 'a1000_k3p24_b1'}
    assert M.step_apart(M.cell('a31p4_k1_b1'), M.cell('a1000_k1_b1'), 'pn_inhadd') == 2
    assert M.at_end('a1000_k5p832_b0p155') and not M.at_end('a314_k3p24_b1')


def test_a_planted_cell_is_chosen_twice_and_determined(monkeypatch):
    """A cell planted lowest on both fit halves is chosen twice and reads "determined" in every factor."""
    monkeypatch.setitem(M.RULINGS, 'N6', 'first_in_order')
    best = M.cell('a314_k3p24_b0p155')
    names = [c.name for c in M.CELLS]

    def dist(c):
        return (abs(np.log(c.pn_inhadd / best.pn_inhadd)) + abs(np.log(c.kckc / best.kckc))
                + abs(np.log(c.aplpn / best.aplpn)))
    loss = pd.Series({c.name: 0.8 + 0.1 * dist(c) for c in M.CELLS})
    ch = {side: M.choose(loss)['cell'] for side in M.CHOICE_SIDES}
    assert ch == {'S_a': best.name, 'T_b': best.name}
    rl = {side: loss for side in M.CHOICE_SIDES}
    for f in ('pn_inhadd', 'kckc', 'aplpn'):
        assert M.determined(ch, rl, f)['determined']
    flat = pd.Series(0.9, index=names)
    flat[best.name] = 0.895
    assert not M.determined(ch, {s: flat for s in M.CHOICE_SIDES}, 'kckc')['determined']


def test_the_family_planted_in_every_cell_does_not_improve(monkeypatch):
    monkeypatch.setitem(M.RULINGS, 'N2', 'twice_se')
    monkeypatch.setitem(M.RULINGS, 'N9', 'six_first')
    rng = np.random.default_rng(1)
    keys = ['stage', *M.MEGAMAT_READINGS, *M.RELEASED_READINGS, *M.TEST_READINGS, *M.BESIDE_READINGS]
    fam = {k: {w: float(1.0 + rng.normal(0, 0.02)) for w in M.T_WIRINGS} for k in keys}
    vals = {k: {n.name: dict(fam[k]) for n in M.CELLS} for k in keys}
    monkeypatch.setattr(M, 'read_side_values', lambda side, gate, perm=None: vals)
    for c in M.CELLS:
        assert M.classify_choice(c.name, 'S_a', 'strength', control_fall=0.0)['cls'] == 'does not improve'
    better = {k: {n: dict(v) for n, v in d.items()} for k, d in vals.items()}
    for k in ['stage', *M.MEGAMAT_READINGS]:
        better[k]['a314_k3p24_b1'] = {w: x - 0.2 for w, x in fam[k].items()}
    monkeypatch.setattr(M, 'read_side_values', lambda side, gate, perm=None: better)
    assert M.classify_choice('a314_k3p24_b1', 'S_a', 'strength', control_fall=0.0)['cls'] == 'holds'
    assert M.classify_choice('a314_k3p24_b1', 'S_a', 'strength', control_fall=0.5)['cls'] == 'does not improve'
    worse = {k: {n: dict(v) for n, v in d.items()} for k, d in better.items()}
    worse['validation2/i']['a314_k3p24_b1'] = {w: x + 0.5 for w, x in fam['validation2/i'].items()}
    monkeypatch.setattr(M, 'read_side_values', lambda side, gate, perm=None: worse)
    assert M.classify_choice('a314_k3p24_b1', 'S_a', 'strength', control_fall=0.0)['cls'] == "the six's alone"


def test_a_view_moved_to_the_flies_at_one_odor_returns_the_shares(monkeypatch):
    """A model view equal to the flies' mean but at one odor puts the whole squared error there."""
    from collections import namedtuple
    odors = ['o1', 'o2', 'o3', 'o4']
    flies = pd.DataFrame([[1.0, 1.2, 0.8, 1.0], [1.1, 1.0, 0.9, 1.0]], columns=odors, index=['f1', 'f2'])
    mu = flies.mean(axis=0)
    model = mu.copy()
    model['o3'] = 2.0
    T = namedtuple('T', 'fly_parts model_parts rows flies odors')
    t = T({'strength/rate': flies, 'strength/mean': flies}, {}, None, ['f1', 'f2'], tuple(odors))
    monkeypatch.setattr(M, '_p', lambda: type('P', (), {'table_of': staticmethod(lambda r: t)}))
    monkeypatch.setattr(M, '_mean_view_T', lambda r: {q: pd.DataFrame([model], index=['x']) for q in
                                                      ('strength/rate', 'strength/mean')})
    monkeypatch.setattr(M, 'step1_halves', lambda r: {'all': None})
    sh = M.odor_shares('validation2/k', ['x'])
    s = sh[(sh['part'] == 'strength/rate')].set_index('odor')['share']
    assert s['o3'] == pytest.approx(1.0) and s.drop('o3').abs().max() == pytest.approx(0.0)


def test_permute_parts():
    from kcq import population_fit as PF
    sep = PF.PAIR_SEP
    fp = {'strength/rate': pd.DataFrame([[1.0, 2.0, 3.0]], columns=['a', 'b', 'c']),
          'sharing/who': pd.DataFrame([[0.1, 0.2, 0.3]], columns=[f'a{sep}b', f'a{sep}c', f'b{sep}c'])}
    perm = {'a': 'b', 'b': 'c', 'c': 'a'}
    out = M.permute_parts(fp, perm)
    assert out['strength/rate'].iloc[0].tolist() == [3.0, 1.0, 2.0]       # a's value goes to label b
    assert out['sharing/who'].iloc[0].tolist() == [0.2, 0.3, 0.1]         # (a,b)->(b,c), (a,c)->(b,a), (b,c)->(c,a)


def test_require_step0(tmp_path, monkeypatch):
    import json
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    with pytest.raises(RuntimeError):
        M.require_step0()
    (tmp_path / 'step0.json').write_text(json.dumps(dict(identity_passed=False, identities=dict(
        probe=dict(passed=True), e152_parts=dict(passed=False)))))
    with pytest.raises(RuntimeError, match='e152_parts'):
        M.require_step0()
    assert M.require_step0(passed=False)['identity_passed'] is False
    (tmp_path / 'step0.json').write_text(json.dumps(dict(identity_passed=True, identities=dict(
        probe=dict(passed=True), e152_parts=dict(passed=True)))))
    assert M.require_step0()['identity_passed'] is True


def test_archive_dir(tmp_path, monkeypatch):
    assert M.archive_dir().parts[-3:] == ('data', 'model_outputs', M.EXPERIMENT)
    monkeypatch.setitem(M.DIRS, 'archive', tmp_path)
    assert M.archive_dir() == tmp_path


def test_lock_names_the_new_cells_and_the_runner(monkeypatch):
    from experiments import E158_calyx_grid_reads as G
    for k in M.RULINGS:
        monkeypatch.setitem(M.RULINGS, k, M.RULINGS[k] or 'planted')
    monkeypatch.setattr(M, 'RULING_PROVENANCE', 'planted')
    monkeypatch.setattr(M, 'lock_files', lambda: {})
    monkeypatch.setattr(M.H, 'code_commits', lambda: {})
    lock = M.lock_contents()
    assert lock['new_cells'] == [c.name for c in M.NEW_CELLS] and len(lock['new_cells']) == 16
    assert set(lock['calls']['runner']) >= {'run_location', 'read_held'}
    assert [c.name for c in G.new_cells()] == lock['new_cells']
    G.check_lock_cells(lock)
