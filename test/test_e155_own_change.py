"""Tests of experiments/E155_own_change.py (E155's steps 4 and 5) on planted values (no simulation, no shared-directory
writes)."""
import json
from collections import namedtuple

import numpy as np
import pandas as pd
import pytest

from experiments import E155_no_step_by_term as E
from experiments import E155_own_change as M

ODORS = [f'o{i}' for i in range(7)]
PAIRS = [f'{a}|{b}' for i, a in enumerate(ODORS) for b in ODORS[i + 1:]]
N_BOOT = 300
STAGE_PARTS = M.stage_parts        # the module's own, before a fixture replaces it


def _cols(q):
    return PAIRS if q.startswith('sharing') else ODORS


def _flies(rng, n, base, scale=0.05):
    out = {}
    for q in E.PARTS:
        A = base[q][None, :] + rng.normal(0, scale, (n, len(_cols(q))))
        if q in E.STRENGTH_PARTS:
            A = A / A.mean(axis=1, keepdims=True)
        out[q] = pd.DataFrame(A, index=[f'f{i}' for i in range(n)], columns=_cols(q))
    return out


def _wirings(view):
    """A model's per-wiring parts with every T wiring the same row (so its mean view is `view`)."""
    return {q: pd.DataFrame([np.asarray(s, dtype=float)] * len(E.T_WIRINGS), index=list(E.T_WIRINGS),
                            columns=list(s.index)) for q, s in view.items()}


@pytest.fixture
def planted(monkeypatch):
    """Upstream flies 'up' (6) and downstream flies 'down' (5) whose pattern differs entry by entry, the step 'up->down',
    and a stage_parts that serves planted models."""
    rng = np.random.default_rng(0)
    base = {q: rng.uniform(0.3, 0.9, len(_cols(q))) for q in E.PARTS}
    change = {q: rng.normal(0, 0.3, len(_cols(q))) for q in E.PARTS}
    parts = {'up': _flies(rng, 6, base), 'down': _flies(rng, 5, {q: base[q] + 0.2 + change[q] for q in E.PARTS})}
    models = {}
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: parts[source])
    monkeypatch.setattr(E, 'source_flies', lambda source: list(parts[source][E.PARTS[0]].index))
    monkeypatch.setattr(E, 'step_odors', lambda name: tuple(ODORS))
    monkeypatch.setitem(E.STEPS, 'up->down', E.Step('up->down', 'up', 'down', 'stage_before'))
    monkeypatch.setattr(E, '_C', {})
    monkeypatch.setattr(M, '_C', {})
    monkeypatch.setitem(E._C, ('draws', 'down', N_BOOT, False), np.random.default_rng(1).integers(0, 5, (N_BOOT, 5)))
    monkeypatch.setitem(E._C, ('draws', 'up', N_BOOT, True), np.random.default_rng(2).integers(0, 6, (N_BOOT, 6)))
    monkeypatch.setattr(M, 'stage_parts', lambda name, reading, odors, wirings=E.T_WIRINGS: models[(name, reading)])
    return dict(parts=parts, models=models)


def _plant_models(models):
    """Three models: one whose own change is the flies' change, one with no change, one with the opposite change."""
    ref = E.reference('up->down')
    y = E.yardstick_views('up->down')
    fc = M.flies_change('up->down')
    m_up = {q: y[q] * 1.3 + 0.1 for q in fc}
    for name, sign in (('flies', 1.0), ('none', 0.0), ('opposite', -1.0)):
        models[(name, 'up')] = _wirings(m_up)
        models[(name, 'down')] = _wirings({q: m_up[q] + sign * fc[q] for q in fc})
    return ref


def test_planted_change_equal_to_the_flies_gives_zero(planted):
    ref = _plant_models(planted['models'])
    r, w = M.own_change_part('up->down', 'flies', ['fixed', 'paired'], n_boot=N_BOOT)
    for c in ('strength', 'level', 'pattern', 'sharing'):
        assert abs(r[f'own:{c}']) < 1e-6, c                 # the order is a root of a difference of rounded products
    assert len(w) == len(E.T_WIRINGS) and all(abs(x['pattern']) < 1e-6 for x in w)
    # the model's change and the flies' change are the same vector: r = 1 on every part
    for q in E.PARTS:
        assert r[f'r:{q}'] == pytest.approx(1.0)
    assert r['fixed:pattern:cls'] == 'nearer than no step' and r['fixed:pattern:makes_part']
    assert 'a description' in r['fixed:pattern:wording'] and 'a description' in r['fixed:pattern:makes_part_wording']
    assert r['fixed:strength:wording'] in ('nearer than no step', 'level with no step', 'further than no step')
    assert ref.odors == tuple(ODORS)


def test_no_change_ties_under_both_readings(planted):
    _plant_models(planted['models'])
    r, _ = M.own_change_part('up->down', 'none', ['fixed', 'paired'], n_boot=N_BOOT)
    y = E.yardstick('up->down')
    for c in ('pattern', 'strength'):
        assert r[f'own:{c}'] == pytest.approx(y[c], abs=1e-12)
        for m in ('fixed', 'paired'):
            assert r[f'{m}:{c}:below'] == 0.0 and r[f'{m}:{c}:above'] == 0.0
            assert r[f'{m}:{c}:cls'] == 'level with no step' and not r[f'{m}:{c}:makes_part']
        # the control (the upstream full mean as a fixed model against the paired yardstick) is reported beside
        assert 0.0 <= r[f'paired:{c}:control_below'] <= 1.0
        assert r[f'{c}:modes_differ'] is False
    # and the zero change reproduces the yardstick on the resamples, exactly
    zero = {q: pd.Series(0.0, index=s.index) for q, s in E.reference('up->down').mean.items()}
    for m in ('fixed', 'paired'):
        a, b = M.own_change_rows('up->down', zero, m, N_BOOT), E.yardstick_rows('up->down', m, N_BOOT)
        assert np.allclose(a['pattern'], b['pattern'], atol=1e-12, rtol=0)


def test_classes_nearer_level_further(planted):
    _plant_models(planted['models'])
    tab, wt = M.step4(['fixed', 'paired'], names=['flies', 'none', 'opposite'], steps=['up->down'], n_boot=N_BOOT)
    x = tab.set_index('name')
    assert x.loc['flies', 'fixed:pattern:cls'] == 'nearer than no step'
    assert x.loc['none', 'fixed:pattern:cls'] == 'level with no step'
    assert x.loc['opposite', 'fixed:pattern:cls'] == 'further than no step'
    assert x.loc['opposite', 'own:pattern'] > x.loc['none', 'own:pattern'] > x.loc['flies', 'own:pattern']
    assert x.loc['opposite', 'r:sharing/who'] == pytest.approx(-1.0)
    assert set(wt['name']) == {'flies', 'none', 'opposite'} and tab['key'].is_unique
    # a name without a class keeps its values and gets 'no class'
    nc, _ = M.step4(['fixed'], no_class=['flies'], names=['flies'], steps=['up->down'], n_boot=N_BOOT)
    assert nc.loc[0, 'fixed:pattern:cls'] == 'no class' and not nc.loc[0, 'fixed:pattern:makes_part']
    assert nc.loc[0, 'fixed:pattern:wording'] == 'no class' and np.isfinite(nc.loc[0, 'own:pattern'])


def test_unsaved_wiring_is_not_read(planted):
    _plant_models(planted['models'])
    m = planted['models']
    m[('short', 'up')] = {q: df.iloc[:3] for q, df in m[('flies', 'up')].items()}
    m[('short', 'down')] = m[('flies', 'down')]
    r, w = M.own_change_part('up->down', 'short', ['fixed'], n_boot=N_BOOT)
    assert r['read'] is False and not w


def test_letter_e():
    deciding, beside = ['family', 'E136:A1', 'E141:S_inhadd1000'], ['E135:imposed']
    rows = []
    for n in M.OWN_STEPS:
        for s in deciding + beside:
            cls = 'no class' if s == 'E141:S_inhadd1000' else 'further than no step'
            rows.append({'step': n, 'name': s, 'read': True, 'fixed:pattern:cls': cls, 'fixed:strength:cls': cls})
    tab = pd.DataFrame(rows)
    tab.loc[(tab['name'] == 'E135:imposed') & (tab['step'] == 'kc_claw->kc_soma'), 'fixed:pattern:cls'] = \
        'nearer than no step'
    e = M.letter_e(tab, 'fixed', deciding, beside)
    assert e['applies'] is True and e['makes_part_beside'] == ['E135:imposed@kc_claw->kc_soma']
    assert all(v == 2 for v in e['classed'].values())
    assert e['applies'] and 'holds' in M.reading_e(e) and "E135's arms beside" in M.reading_e(e)
    tab.loc[(tab['name'] == 'family') & (tab['step'] == 'pn_bouton->kc_claw'), 'fixed:pattern:cls'] = \
        'nearer than no step'
    e = M.letter_e(tab, 'fixed', deciding, beside)
    assert e['applies'] is False and e['makes_part'] == ['family@pn_bouton->kc_claw']
    assert 'does not hold' in M.reading_e(e)
    # no deciding setting classed at a step: (e) is not read
    tab.loc[tab['step'] == 'kc_claw->kc_soma', 'fixed:pattern:cls'] = 'no class'
    assert M.letter_e(tab, 'fixed', deciding, beside)['applies'] is None


def _terms_row(pattern, strength=1.0):
    s = pd.Series({c: 1.0 for c in E.TERM_COLUMNS})
    s['pattern'], s['strength'] = pattern, strength
    return s


def _stage(pattern, spread_steps, strength=1.0):
    wt = pd.DataFrame([_terms_row(pattern + d, strength) for d in spread_steps], index=list(E.T_WIRINGS))
    return _terms_row(pattern, strength), wt


def test_carries_downstream(monkeypatch):
    arms = [M.Arm5('E135:imposed', 'family', 'right', 'E135:imposed', 'E148', False),
            M.Arm5('E135:imposed_glom_perm', 'family', 'control', 'E135:imposed', 'E148', False)]
    vals = {('family', 'kc_claw'): _stage(1.0, [-0.05, 0.0, 0.05, 0.0]),       # spread about 0.041
            ('E135:imposed', 'kc_claw'): _stage(0.90, [0, 0, 0, 0]),           # below by 0.10: carries
            ('E135:imposed_glom_perm', 'kc_claw'): _stage(0.98, [0, 0, 0, 0]),  # below by 0.02: does not
            ('family', 'kc_soma'): _stage(1.0, [-0.05, 0.0, 0.05, 0.0]),
            ('E135:imposed', 'kc_soma'): _stage(0.97, [0, 0, 0, 0]),
            ('E135:imposed_glom_perm', 'kc_soma'): _stage(1.2, [0, 0, 0, 0])}
    monkeypatch.setattr(M, 'stage_values', lambda name, st: vals.get((name, st)))
    t5, cl, miss = M.step5(arms=arms, stages=('kc_claw', 'kc_soma'))
    c = cl.set_index(['name', 'stage'])
    spread = float(np.std([0.95, 1.0, 1.05, 1.0], ddof=1))
    assert c.loc[('E135:imposed', 'kc_claw'), 'pattern:base_spread'] == pytest.approx(spread)
    assert bool(c.loc[('E135:imposed', 'kc_claw'), 'carries'])
    assert c.loc[('E135:imposed', 'kc_claw'), 'cls'] == 'carries downstream'
    assert 'a description' in c.loc[('E135:imposed', 'kc_claw'), 'wording']
    assert not c.loc[('E135:imposed', 'kc_soma'), 'carries']
    assert not c.loc[('E135:imposed_glom_perm', 'kc_claw'), 'carries']
    assert not c.loc[('E135:imposed', 'kc_claw'), 'carries_with_a_control']
    assert not miss and t5['key'].is_unique and cl['key'].is_unique
    h = M.letter_h(cl, arms=['E135:imposed'])
    assert h['applies'] is False and h['carries'] == ['E135:imposed@kc_claw'] and 'does not hold' in M.reading_h(h)
    # a control that carries where its arm carries is marked; and an arm that carries nowhere past the boutons holds (h)
    vals[('E135:imposed_glom_perm', 'kc_claw')] = _stage(0.85, [0, 0, 0, 0])
    _, cl, _ = M.step5(arms=arms, stages=('kc_claw', 'kc_soma'))
    c = cl.set_index(['name', 'stage'])
    assert c.loc[('E135:imposed', 'kc_claw'), 'carries_with_a_control']
    assert c.loc[('E135:imposed', 'kc_claw'), 'controls_carrying'] == 'E135:imposed_glom_perm'
    vals[('E135:imposed', 'kc_claw')] = _stage(0.99, [0, 0, 0, 0])
    _, cl, _ = M.step5(arms=arms, stages=('kc_claw', 'kc_soma'))
    h = M.letter_h(cl, arms=['E135:imposed'])
    assert h['applies'] is True and h['carries_beside'] == ['E135:imposed_glom_perm@kc_claw']
    # a base without a class gives its arms no class
    _, cl, _ = M.step5(no_class=['family'], arms=arms, stages=('kc_claw',))
    assert set(cl['cls']) == {'no class'} and M.letter_h(cl, arms=['E135:imposed'])['applies'] is None


def test_stage_values_and_carries_through_planted_parts(planted, monkeypatch):
    """stage_values on planted parts: an arm at the flies' mean is below a base far from them by more than its
    spread."""
    fl = planted['parts']['down']
    monkeypatch.setattr(M, 'stage_odors', lambda st: tuple(ODORS))
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: fl)
    monkeypatch.setattr(E, 'source_flies', lambda source: list(fl[E.PARTS[0]].index))
    mean = {q: df.mean(axis=0) for q, df in fl.items()}
    rng = np.random.default_rng(3)
    far = {q: pd.DataFrame([s.to_numpy() + rng.normal(0, 0.3, len(s)) + 0.01 * i for i in range(4)],
                           index=list(E.T_WIRINGS), columns=s.index) for q, s in mean.items()}
    parts = {'arm': _wirings(mean), 'base': far}
    monkeypatch.setattr(M, 'stage_parts', lambda name, reading, odors, wirings=E.T_WIRINGS: parts[name])
    av, awt = M.stage_values('arm', 'kc_claw')
    assert av['pattern'] < 1e-6 and len(awt) == 4
    _, cl, _ = M.step5(arms=[M.Arm5('arm', 'base', 'right', 'arm', 'E148', False)], stages=('kc_claw',))
    assert bool(cl.loc[0, 'carries'])


def test_missing_e142_runs_named(planted, monkeypatch):
    fl = planted['parts']['down']
    T = namedtuple('T', 'fly_parts')
    monkeypatch.setattr(M.P, 'table_of', lambda reading: T(fly_parts=fl))
    monkeypatch.setattr(M, 'stage_odors', lambda st: tuple(ODORS))
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: fl)
    monkeypatch.setattr(E, 'source_flies', lambda source: list(fl[E.PARTS[0]].index))
    monkeypatch.setattr(M, '_e134_lock', lambda: {})
    monkeypatch.setattr(M, 'stage_parts', STAGE_PARTS)
    arm = M.E142_ARMS[0]

    def load(a, w):
        if w == 'P4' and a == arm:
            raise FileNotFoundError(f'{a}_{w}_run.json')
        return (a, w)

    def read(run, w, name, lock):
        rows = [pd.DataFrame(dict(name=name, wiring=w, stage=st, part=q, entry=list(df.columns),
                                  value=df.mean(axis=0).to_numpy()))
                for st in ('pn_dendrite', 'pn_bouton', 'kc_claw') for q, df in fl.items()]
        return pd.concat(rows, ignore_index=True), ['kc_soma']
    monkeypatch.setattr(M, '_load_e142_run', load)
    monkeypatch.setattr(M, '_read_run_rows', read)
    base = _wirings({q: df.mean(axis=0) + 0.1 for q, df in fl.items()})
    monkeypatch.setattr(E, 'setting_parts', lambda name, setting, wirings=E.T_WIRINGS, reading=None, odors=None: base)
    rows, missing = M.reread_e142()
    assert {(m['name'], m['wiring'], m['stage']) for m in missing if m['stage'] == 'all'} == {(arm, 'P4', 'all')}
    assert all(m['stage'] == 'kc_soma' for m in missing if m['stage'] != 'all')
    sp = M.e142_parts(M.E142_ARMS[1], 'megamat/kc_claw', ODORS)
    assert list(sp['sharing/who'].index) == list(E.T_WIRINGS) and list(sp['sharing/who'].columns) == PAIRS
    assert M.e142_parts(M.E142_ARMS[1], 'megamat/kc_soma', ODORS) == {}
    arms = [a for a in M.ARMS5 if a.source == 'E142'][:2]
    _, cl, miss = M.step5(arms=arms, stages=('kc_claw', 'kc_soma'))
    named = {(m['name'], m['stage']): m['reason'] for m in miss}
    assert 'run not saved' in named[(arm, 'kc_claw')] and 'P4' in named[(arm, 'kc_claw')]
    assert 'does not hold the stage' in named[(arms[1].name, 'kc_soma')]
    assert set(zip(cl['name'], cl['stage'])) == {(arms[1].name, 'kc_claw')}


def _lock():
    return dict(thresholds=dict(nearer=E.NEARER),
                resampling=dict(n_boot=E.N_BOOT, up_seed=E.UP_SEED, decides='fixed', beside='paired'),
                megamat_settings=list(E.MEGAMAT_23), e135_arms=list(E.E135_ARMS),
                no_class_band=list(E.NO_CLASS_BAND), class_terms=list(E.CLASS_TERMS),
                term_columns=list(E.TERM_COLUMNS), d_settings=list(E.D_SETTINGS), d_beside=list(E.D_BESIDE),
                steps={n: dict(up=E.STEPS[n].up, down=E.STEPS[n].down, kind=E.STEPS[n].kind) for n in M.OWN_STEPS},
                classes=dict(makes_part_of_a_step='x', carries_downstream='y'), definitions=dict(own_change='z'),
                sha256='abc')


def test_check_lock_and_names():
    assert M.check_lock(_lock()) == ('fixed', 'paired')
    bad = _lock()
    bad['thresholds']['nearer'] = 0.9
    with pytest.raises(RuntimeError, match='nearer'):
        M.check_lock(bad)
    bad = _lock()
    bad['megamat_settings'] = list(E.P.MEGAMAT_SETTINGS)
    with pytest.raises(RuntimeError, match='megamat_settings'):
        M.check_lock(bad)
    assert M.no_class_names({'no_class_settings': ['E136:A0']}, ['E142:x']) == sorted(
        set(E.NO_CLASS_BAND) | {'E136:A0', 'E142:x'})
    ids = pd.DataFrame([dict(kind='e148_parts', name='family', passed=True),
                        dict(kind='e154', name='E136:A1', passed=False),
                        dict(kind='e142_reread', name='E136:A1', passed=False)])
    assert M.failed_names(ids) == sorted({'E136:A1'} | set(M.E142_ARMS))
    assert set(M.H_ARMS) == {'E135:imposed', 'E142:a1stage_imposed'}
    assert M.describe('carries downstream', 'pattern').endswith('(a description; the pattern does not gate)')
    assert M.describe('nearer than no step', 'strength') == 'nearer than no step'


def test_score_reads_back_on_the_same_lock(monkeypatch, tmp_path):
    monkeypatch.setitem(E.DIRS, 'results', tmp_path)
    rec = dict(outcomes=['e'], readings=dict(e='(e) holds', h='(h) does not hold'), e={}, h={}, modes={},
               identity_passed=True, no_class=[], missing=[], tables=[], lock_sha256='abc')
    (tmp_path / M.CLASSES_FILE).write_text(json.dumps(rec))
    called = []
    monkeypatch.setattr(M, 'run_steps45', lambda lock, s0=None, n_boot=E.N_BOOT: called.append(1) or
                        dict(rec, outcomes=['e', 'h'], lock_sha256=lock['sha256']))
    monkeypatch.setattr(E, 'require_step0', lambda: {})
    assert M.score_steps_4_5({'sha256': 'abc'})['outcomes'] == ['e'] and not called
    assert M.score_steps_4_5({'sha256': 'other'})['outcomes'] == ['e', 'h'] and called
    json.dumps(M.score_steps_4_5({'sha256': 'abc'}))        # disco's classes.json takes it as it is
