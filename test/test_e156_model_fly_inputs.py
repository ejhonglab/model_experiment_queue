"""Tests of experiments/E156_model_fly_inputs.py (E156 step 3) on planted values (no simulation, no saved run, no
shared data)."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E155_model_flies_paired as S3
from experiments import E155_no_step_by_term as E
from experiments import E156_model_fly_inputs as M
from experiments import E156_yardstick_like_for_like as L

ODORS = [f'o{i}' for i in range(6)]
PAIRS = [f'{a}|{b}' for i, a in enumerate(ODORS) for b in ODORS[i + 1:]]
GLOMS = [f'g{i}' for i in range(8)]
N_BOOT = 200
STEP = 'orn->x'


def _parts(rng, base, shift=0.0, scale=0.05):
    out = {}
    for q in E.PARTS:
        cols = PAIRS if q.startswith('sharing') else ODORS
        v = base[q] + shift + rng.normal(0, scale, len(cols))
        if q in E.STRENGTH_PARTS:
            v = v / v.mean()
        out[q] = pd.Series(v, index=cols)
    return out


def _orn_values(rng):
    """One input fly's ORN stage (glomeruli x odors, about half the entries above the ORN criterion 2.0)."""
    return pd.DataFrame(rng.uniform(0.0, 4.0, (len(GLOMS), len(ODORS))), index=GLOMS, columns=ODORS)


def _rows(setting, f, w, views):
    return [dict(reading='down/x', part=q, entry=e, value=float(x), source='E150', setting=setting,
                 src_setting=setting, input='validation2', fly=f'f{f}', wiring=w, tag=f'{setting}_f{f}_{w}', held=True)
            for q in E.PARTS for e, x in views[q].items()]


@pytest.fixture
def planted(monkeypatch):
    """Three ORN flies and four downstream flies at a planted step; three input flies' ORN values; two settings of
    model flies on two wirings: 'own', whose views at the downstream stage are their own inputs' views, and 'near',
    at the downstream flies' mean."""
    rng = np.random.default_rng(0)
    base = {q: rng.uniform(0.3, 0.9, len(PAIRS if q.startswith('sharing') else ODORS)) for q in E.PARTS}
    orn = {f'orn{i}': _parts(rng, base) for i in range(3)}
    down = {f'd{i}': _parts(rng, base, shift=0.2) for i in range(4)}
    fp = {'orn/x': {q: pd.DataFrame({f: v[q] for f, v in orn.items()}).T for q in E.PARTS},
          'down/x': {q: pd.DataFrame({f: v[q] for f, v in down.items()}).T for q in E.PARTS}}
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: fp[source])
    monkeypatch.setattr(E, 'source_flies', lambda source: list(fp[source][E.PARTS[0]].index))
    monkeypatch.setattr(E, 'step_odors', lambda name: tuple(ODORS))
    monkeypatch.setitem(E.STEPS, STEP, E.Step(STEP, 'orn/x', 'down/x', 'from_orn'))
    monkeypatch.setattr(E, '_C', {})
    monkeypatch.setattr(M, '_C', {})
    monkeypatch.setitem(E._C, ('draws', 'down/x', N_BOOT, False),
                        np.random.default_rng(1).integers(0, 4, size=(N_BOOT, 4)))
    monkeypatch.setitem(E._C, ('draws', 'orn/x', N_BOOT, True),
                        np.random.default_rng(2).integers(0, 3, size=(N_BOOT, 3)))
    monkeypatch.setattr(S3, '_orn_name', lambda fly, input_: f'orn{fly[1:]}')
    monkeypatch.setattr(L, 'POPULATION_SETTINGS', {STEP: ('own', 'near')})
    monkeypatch.setitem(L.INPUT_PANEL, STEP, ('validation2', 'validation2'))
    monkeypatch.setattr(E, 'T_WIRINGS', ('P3', 'P4'))
    monkeypatch.setattr(E, 'WIRINGS', ('P3', 'P4', 'real'))
    vals = {f: _orn_values(rng) for f in range(3)}
    ownv = {f: M.own_input_views(vals[f], ODORS) for f in range(3)}
    dmean = {q: fp['down/x'][q].mean(axis=0) for q in E.PARTS}
    rows, orn_rows = [], []
    for setting in ('own', 'near'):
        for f in range(3):
            for w in ('P3', 'P4'):
                rows += _rows(setting, f, w, ownv[f] if setting == 'own' else dmean)
                o = M.values_long({'validation2': vals[f]})
                o['tag'] = f'{setting}_f{f}_{w}'
                orn_rows.append(o)
    return dict(pop=pd.DataFrame(rows), orn=pd.concat(orn_rows, ignore_index=True), vals=vals)


def test_values_long_and_wide_round_trip():
    rng = np.random.default_rng(3)
    V = _orn_values(rng).iloc[::-1, ::-1]                           # an order that is not sorted
    back = M.values_wide(M.values_long({'cmix': V, 'kmix': V * 2}), 'cmix')
    assert list(back.index) == list(V.index) and list(back.columns) == list(V.columns)
    assert np.array_equal(back.to_numpy(), V.to_numpy())
    assert M.values_wide(M.values_long({'cmix': V}), 'kmix') is None


def test_own_input_views_as_the_models_own_input():
    """A model fly's own input is read as L's `model_input_wiring_views` reads the model's own input."""
    from data_prep import stage_population_data as D
    from kcq import population_fit as PF
    V = _orn_values(np.random.default_rng(4))
    want = PF.population_views(PF.Population.from_criterion(V, float(D.CRITERIA['orn']), named_units=True),
                               ODORS[:4], parts=list(E.PARTS))
    got = M.own_input_views(V, ODORS[:4])
    assert set(got) == set(want)
    for q in want:
        assert got[q].equals(want[q])


def test_a_population_whose_views_are_its_own_inputs_reads_level(planted):
    own = {STEP: M.own_views_at(planted['orn'], STEP)}
    assert len(own[STEP]) == 12
    rows, summ = M.population_rows(planted['pop'], own, steps=(STEP,), n_boot=N_BOOT)
    r = rows[rows['wirings'] == 'T'].set_index(['setting', 'term'])
    for c in E.CLASS_TERMS:
        x = r.loc[('own', c)]
        assert x['value'] == pytest.approx(x['own_inputs'], abs=1e-12)
        assert x['below'] == 0.0 and x['above'] == 0.0 and x['ties'] == N_BOOT
        assert x['cls'] == 'level with no step'
        assert x['paired_below'] == 0.0 and x['paired_above'] == 0.0 and x['paired_ties'] == N_BOOT
        assert x['paired_cls'] == 'level with no step'
    near = r.loc[('near', 'pattern')]
    assert near['cls'] == 'nearer than no step' and near['ties'] == 0 and 'a description' in near['wording']
    assert r.loc[('near', 'strength'), 'wording'] == r.loc[('near', 'strength'), 'cls']
    s = summ.set_index(['wirings', 'setting'])
    assert s.loc[('T', 'own'), 'planned'] == 6 and s.loc[('T', 'own'), 'missing_planned'] == 0
    assert not (rows['wirings'] == 'all').any()                     # 'real' not saved: no all-wirings row
    # one row per step, setting and term on T (disco's step 4 indexes the rows so)
    assert not r.index.duplicated().any() and len(r) == 4


def test_the_guards_stop_on_a_planted_failure(planted):
    own = {STEP: M.own_views_at(planted['orn'], STEP)}
    _, summ = M._counts_only(planted['pop'], own)
    g = {'populations': M.guard_populations(summ), 'input_flies': M.guard_input_flies(planted['pop'], steps=(STEP,)),
         'reads': pd.DataFrame([dict(key='unheld', passed=True)])}
    no_global, failed, keys = M.judge_guards(g)
    assert not no_global and not failed and not keys
    # a model fly's own input missing: that population keeps no class, the other keeps its class
    del own[STEP]['own_f0_P3']
    _, summ = M._counts_only(planted['pop'], own)
    g['populations'] = M.guard_populations(summ)
    no_global, failed, keys = M.judge_guards(g)
    assert failed == {('T', STEP, 'own')} and keys and not no_global
    rows, _ = M.population_rows(planted['pop'], own, steps=(STEP,), n_boot=N_BOOT, failed=failed)
    r = rows.set_index(['setting', 'term'])
    assert (r.loc['own', 'cls'] == 'no class').all() and r.loc[('near', 'pattern'), 'cls'] == 'nearer than no step'
    # an unheld read classes nothing
    g['reads'] = pd.DataFrame([dict(key='unheld', passed=False)])
    no_global, failed, keys = M.judge_guards(g)
    assert no_global and 'reads:unheld' in keys
    rows, _ = M.population_rows(planted['pop'], own, steps=(STEP,), n_boot=N_BOOT, no_class_global=no_global)
    assert (rows['cls'] == 'no class').all() and (rows['wording'] == 'no class').all()
    # a deciding wiring's reading path failing classes nothing; an S wiring's only the all-eight rows
    g['reads'] = pd.DataFrame([dict(key='unheld', passed=True)])
    g['populations'] = M.guard_populations(M._counts_only(planted['pop'], {STEP: M.own_views_at(planted['orn'],
                                                                                                STEP)})[1])
    g['reading_path'] = pd.DataFrame([dict(key='path_x_real', deciding=False, passed=False)])
    no_global, failed, _ = M.judge_guards(g)
    assert not no_global and ('all', STEP, 'own') in failed and ('T', STEP, 'own') not in failed
    g['reading_path'] = pd.DataFrame([dict(key='path_x_P3', deciding=True, passed=False)])
    assert M.judge_guards(g)[0]


def test_s_keeps_no_class(planted, monkeypatch):
    monkeypatch.setattr(L, 'NO_CLASS', ('own',))
    rows, _ = M.population_rows(planted['pop'], {STEP: M.own_views_at(planted['orn'], STEP)}, steps=(STEP,),
                                n_boot=N_BOOT)
    r = rows.set_index(['setting', 'term'])
    assert (r.loc['own', 'cls'] == 'no class').all() and r.loc[('near', 'pattern'), 'cls'] != 'no class'


def test_guard_orn_reads():
    us = [S3.Unit(i, 'E150', 'family', 'family', inp, 'f0', 'P3', f't{i}', True)
          for i, inp in enumerate(['validation2', 'mixtures', 'mixtures'])]
    t = pd.DataFrame([dict(tag='t0', panel='validation2'), dict(tag='t1', panel='cmix'), dict(tag='t1', panel='kmix'),
                      dict(tag='t2', panel='missing')])
    r = M.guard_orn_reads(t, us).set_index('tag')
    assert r.loc['t0', 'passed'] and r.loc['t1', 'passed'] and not r.loc['t2', 'passed']


def test_units_list_published_once_and_checked(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'units', tmp_path / 'u')
    us = [S3.Unit(i, 'E150', 'family', 'family', 'validation2', 'f0', 'P3', f't{i}', True) for i in range(3)]
    p = M.publish_units_list(us)
    assert [x['tag'] for x in json.loads(p.read_text())['units']] == ['t0', 't1', 't2']
    assert not list((tmp_path / 'u').glob('.*.tmp'))
    M.publish_units_list(us)                                       # again: kept as written
    with pytest.raises(RuntimeError, match='other units'):
        M.publish_units_list(us[:2])


def test_claims_and_unit_table(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'units', tmp_path / 'u')
    monkeypatch.setitem(M.DIRS, 'claims', tmp_path / 'c')
    us = [S3.Unit(i, 'E150', 'family', 'family', 'validation2', 'f0', 'P3', f't{i}', True) for i in range(5)]
    assert [u.index for u in M.shard_of(us, 1, 2)] == [1, 3]
    assert M.claim(us[0]) and not M.claim(us[0])
    c = json.loads((tmp_path / 'c' / 'u0000.json').read_text())
    c['pid'], c['epoch'] = 999999999, 0.0
    (tmp_path / 'c' / 'u0000.json').write_text(json.dumps(c))
    assert M.claim(us[0])
    with pytest.raises(RuntimeError, match='not done yet'):
        M.unit_table(us)
    for u in us:
        pd.DataFrame([dict(panel='validation2', glomerulus='g', odor='o', value=1.0, tag=u.tag)]).to_parquet(
            M.unit_path(u))
    assert len(M.unit_table(us)) == 5


def test_score_step_3_reads_its_own_lock(tmp_path, monkeypatch):
    monkeypatch.setitem(L.DIRS, 'results', tmp_path)
    with pytest.raises(RuntimeError, match='has not run'):
        M.score_step_3(dict(sha256='a'))
    pd.DataFrame([dict(key='k', step=STEP, setting='family', term='pattern', cls='level with no step')]).to_csv(
        tmp_path / 'step3_populations.csv', index=False)
    (tmp_path / 'step3.json').write_text(json.dumps(dict(lock_sha256='a', guards_failed=['reads:unheld'])))
    out = M.score_step_3(dict(sha256='a'))
    assert out['outcomes'] == [] and out['guards_failed'] == ['reads:unheld']
    assert out['populations'][0]['cls'] == 'level with no step'
    with pytest.raises(RuntimeError, match='another lock'):
        M.score_step_3(dict(sha256='b'))


def test_the_steps_are_the_locks():
    assert set(M.STEPS) == set(L.POPULATION_SETTINGS) and set(M.STEPS) <= set(L.ORN_STEPS)
    assert all(L.INPUT_PANEL[n][0] in M.INPUT_PANELS for n in M.STEPS)
    assert all(L.INPUT_PANEL[n][1] in M.INPUT_PANELS[L.INPUT_PANEL[n][0]] for n in M.STEPS)
