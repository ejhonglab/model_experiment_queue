"""Tests of experiments/E153_classes_with_sharing.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E153_classes_with_sharing as G

B = G.B


def test_gate_error_and_views():
    e = pd.DataFrame(dict(strength=[1.0, 1.2], sharing=[1.0, np.sqrt(2.0 - 1.44)], breadth=[0.5, 0.5]))
    assert G.gate_error(e, 'strength').tolist() == [1.0, 1.2]
    sh = G.gate_error(e, 'strength_sharing')
    # a setting whose strength error rises as its sharing error falls (the same amount in the squared errors) changes
    # by nothing under strength with sharing
    assert sh[0] == pytest.approx(sh[1]) and sh[0] == pytest.approx(1.0)
    assert G.gate_error(e, 'sharing')[0] == 1.0 and G.gate_views('all') == ('strength', 'sharing', 'breadth')
    with pytest.raises(KeyError):
        G.gate_error(e[['strength']], 'sharing')


def test_wording():
    assert G.wording('holds', 'strength') == 'holds'
    assert G.wording('holds', 'strength_sharing') == 'would hold under strength with sharing'
    assert G.wording('megamat only', 'sharing') == 'would be megamat only under sharing alone'


def _cmp(change=0.0):
    return dict(complete=True, change=change, se=0.01, spread=0.02, improves=change < -0.02,
                worse_than_spread=change > 0.02)


def _planted(fall=0.1, panel_change=0.0, strength_rise=0.0, control=None):
    """A planted record and values: the family at 1 on every wiring (spread 0.01), the arm `fall` lower at megamat and
    its stages, `panel_change` at the held-out panels; the strength values' stages `strength_rise` higher."""
    W, T = G.WIRINGS, G.T_WIRINGS
    jit = {w: 0.01 * (i - 3.5) / 2.45 for i, w in enumerate(W)}
    fam = {('family', w): 1.0 + jit[w] for w in W}

    def stat(delta):
        d = dict(fam)
        d.update({('arm', w): 1.0 + jit[w] + delta for w in T})
        return d
    mega = {h: dict(stage=stat(-fall), downstream=stat(-fall), **{s: stat(-fall) for s in G.STAGES}) for h in 'ab'}
    panels = {r: stat(panel_change) for r in B.PANEL_READINGS.values()}
    v = B.Values(mega=mega, panels=panels, guard={r: None for r in panels}, parted=())
    smega = {h: dict(stage=stat(-fall), downstream=stat(-fall), **{s: stat(strength_rise) for s in G.STAGES})
             for h in 'ab'}
    sv = B.Values(mega=smega, panels=panels, guard={r: None for r in panels}, parted=())
    rec = dict(megamat=_cmp(-fall), stages={s: _cmp(-fall) for s in G.STAGES},
               panels={k: _cmp(0.0) for k in B.HOLDS_PANELS}, guard={}, guard_worse=[], reasons=[], cls='holds',
               control_fall=control)
    cr = B.ClassRecord('E139', 'arm', 'arm', 'arm', tuple(T), 'b', rec)
    return cr, v, sv


def test_a_planted_hold_is_classed_as_one():
    cr, v, sv = _planted()
    r = G.classify('strength_sharing', cr, v)
    assert r['cls'] == 'holds' and r['wording'] == 'would hold under strength with sharing'
    cr, v, sv = _planted(panel_change=0.1)                       # worse at a held-out panel: megamat only
    assert G.classify('strength_sharing', cr, v)['cls'] == 'megamat only'
    cr, v, sv = _planted(fall=0.0)
    assert G.classify('strength_sharing', cr, v)['cls'] == 'does not improve'


def test_control_and_sharing_marks():
    cr, v, sv = _planted(fall=0.05, control=0.2)                 # a fit's fall below its permuted control's
    assert G.classify('strength', cr, v)['cls'] == 'no class'
    r = G.classify('strength_sharing', cr, v)
    assert r['cls'] == 'holds' and any('no control fit' in m for m in r['marks'])
    r = G.classify('sharing', cr, v, _planted(strength_rise=0.1)[2])     # strength rises at every stage
    assert r['sharing_at_strength_cost'] == list(G.STAGES) and "sharing at strength's cost" in r['marks']
    rows = G.classes('strength_sharing', v, records=[cr])
    assert rows.loc[0, 'key'] == 'e139_arm__strength_sharing' and rows.loc[0, 'megamat:change'] == pytest.approx(-0.05)


def test_prediction_and_lock(tmp_path, monkeypatch):
    pr = G.prediction()
    assert pr['predicted_outcome'] == 'b' and pr['per_class']['g']['predicted'] == 'holds'
    assert pr['per_class']['b']['predicted'] == 'even' and pr['per_class']['a']['predicted'] == 'does not hold'
    monkeypatch.setitem(G.DIRS, 'results', tmp_path / 'r')
    copy = tmp_path / 'E153_lock.json'
    monkeypatch.setattr(G, 'LOCK_COPY', copy)
    monkeypatch.setattr(G, 'lock_contents', lambda: dict(experiment=G.EXPERIMENT, gates=list(G.GATES), files={},
                                                         time='t'))
    (tmp_path / 'r').mkdir()
    (tmp_path / 'r' / 'step0.json').write_text('{}')
    with pytest.raises(PermissionError):
        G.part_lock()
    (tmp_path / 'r' / 'step0.json').unlink()
    G.part_lock()
    assert copy.read_bytes() == (tmp_path / 'r' / 'lock.json').read_bytes()
    monkeypatch.setattr(G, 'lock_contents', lambda: dict(experiment=G.EXPERIMENT, gates=[], files={}, time='t'))
    with pytest.raises(RuntimeError):
        G.part_lock()
    with pytest.raises(PermissionError, match='not committed'):
        G.require_lock(copy=copy, shared=tmp_path / 'r' / 'lock.json')


def test_rule2_summary_and_step1_letters():
    rows = pd.DataFrame([dict(gate=g, reading=r, settings=s, split=i, rho=rho)
                         for g, rho in (('strength', 0.9), ('strength_sharing', 0.95), ('sharing', 0.5))
                         for r, s in (('megamat/stage_error', 'megamat19'), ('apl16/on', 'inhadd1000'))
                         for i in range(3)])
    s = G.rule2_summary(rows)
    assert s.set_index(['gate', 'reading'])['passes'].to_dict() == {
        ('strength', 'megamat/stage_error'): True, ('strength', 'apl16/on'): True,
        ('strength_sharing', 'megamat/stage_error'): True, ('strength_sharing', 'apl16/on'): True,
        ('sharing', 'megamat/stage_error'): False, ('sharing', 'apl16/on'): False}
    assert s['key'].str.match(r'^[a-z0-9_]+$').all()
    cl = pd.DataFrame([dict(gate='strength_sharing', table='E141', arm='K_inhadd1000', name='E139:K_inhadd1000',
                            cls='holds', fixed_scale=True),
                       dict(gate='strength_sharing', table='E136', arm='A1', name='E136:A1', cls='holds',
                            fixed_scale=False)])
    lt = G.step1_letters(cl, s, dict(identity_passed=True))
    assert not lt['c'] and lt['holds_once_fixed_scale'] == ['E141:K_inhadd1000'] and lt['h'] and not lt['i']
    assert ['sharing', 'apl16/on'] in lt['h_misses']
    cl.loc[0, 'cls'] = 'megamat only'
    assert G.step1_letters(cl, s, dict(identity_passed=False))['c'] and G.step1_letters(cl, s, {'identity_passed': False})['i']
