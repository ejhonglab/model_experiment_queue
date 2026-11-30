"""Tests of experiments/E155_model_flies_paired.py on planted values (no simulation, no saved run, no shared data)."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E155_model_flies_paired as S
from experiments import E155_no_step_by_term as E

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
    monkeypatch.setitem(E._C, ('draws', 'orn/x', 200, True), np.random.default_rng(2).integers(0, 3, size=(200, 3)))
    monkeypatch.setattr(S, '_orn_name', lambda fly, input_: f'orn{fly[1:]}')
    # model flies: two settings, each fly on two wirings; 'near' sits at the downstream mean, 'orn' at its own ORN fly
    dmean = {q: fp['down/x'][q].mean(axis=0) for q in E.PARTS}
    rows = []
    for setting in ('near', 'orn'):
        for f in range(3):
            for w in ('P3', 'P4'):
                v = dmean if setting == 'near' else orn[f'orn{f}']
                for q in E.PARTS:
                    for e, x in v[q].items():
                        rows.append(dict(reading='down/x', part=q, entry=e, value=float(x), source='E150',
                                         setting=setting, src_setting=setting, input='validation2', fly=f'f{f}',
                                         wiring=w, tag=f'{setting}_f{f}_{w}', held=True))
    return pd.DataFrame(rows)


def test_model_fly_against_its_own_orn_fly(planted):
    r = S.step_rows(planted, 'orn->x')
    assert len(r) == 12
    own = r[r['setting'] == 'orn']
    for c in ('pattern', 'strength', 'level'):
        assert np.allclose(own[f'diff:{c}'], 0, atol=1e-6)        # a model fly equal to its own ORN fly
    near = r[r['setting'] == 'near']
    assert (near['diff:pattern'] < 0).all() and (near['model:sharing'] < 1e-9).all()
    p = S.paired_rows(r, wirings=('P3', 'P4'), tag='T')
    x = p[(p['setting'] == 'near') & (p['term'] == 'pattern')].iloc[0]
    by_f = near.groupby('fly')['diff:pattern'].mean()
    by_w = near.groupby('wiring')['diff:pattern'].mean()
    want = max(by_f.std(ddof=1) / np.sqrt(3), by_w.std(ddof=1) / np.sqrt(2))
    assert x['n'] == 6 and x['mean_difference'] == pytest.approx(near['diff:pattern'].mean())
    assert x['se'] == pytest.approx(want, nan_ok=True)


def test_mean_view_classes_and_agreement(planted, monkeypatch):
    monkeypatch.setattr(E, 'N_BOOT', 200)
    mv = S.mean_view_classes(planted, 'orn->x', ['fixed', 'paired'], wirings=('P3', 'P4'), tag='T', n_boot=200)
    assert mv['planned'].iloc[0] == 6
    m = mv.set_index('setting')
    # the model flies' mean view equal to their ORN flies' mean view (to rounding) is level with it under 'fixed'
    for c in ('pattern', 'strength'):
        assert m.loc['orn', f'value:{c}'] == pytest.approx(m.loc['orn', f'orn:{c}'], abs=1e-12)
    assert m.loc['orn', 'fixed:pattern:cls'] == 'level with no step'
    assert m.loc['orn', 'fixed:strength:below'] == 0.0 and m.loc['orn', 'fixed:strength:above'] == 0.0
    # 'paired' redraws every model fly with its own ORN fly: the two mean views still tie on every resample
    for c in ('pattern', 'strength'):
        assert m.loc['orn', f'paired:{c}:below'] == 0.0 and m.loc['orn', f'paired:{c}:above'] == 0.0
        assert m.loc['orn', f'paired:{c}:ties'] == 200 and m.loc['near', f'fixed:{c}:ties'] == 0
    assert m.loc['near', 'paired:pattern:cls'] == 'nearer than no step'
    assert (mv['missing_planned'] == 0).all()                       # 3 ORN flies on the 2 planted wirings
    assert m.loc['near', 'fixed:pattern:cls'] == 'nearer than no step'
    assert m.loc['orn', 'orn_mean_vs_yardstick'] < 1e-12
    monkeypatch.setattr(S, 'DECIDING_WIRINGS', 'T')
    sh = {f'fixed:{c}:{k}': 0.5 for c in ('pattern', 'strength') for k in ('below', 'above')}
    st2 = pd.DataFrame([dict(step='orn->x', name='near', **sh, **{'fixed:pattern:cls': 'nearer than no step',
                                                                  'fixed:strength:cls': 'level with no step'}),
                        dict(step='orn->x', name='orn', **sh, **{'fixed:pattern:cls': 'nearer than no step',
                                                                 'fixed:strength:cls': 'level with no step'})])
    ag = S.agree_rows(mv, st2, 'fixed').set_index(['setting', 'term'])
    assert ag.loc[('near', 'pattern'), 'agree'] is True or ag.loc[('near', 'pattern'), 'agree'] == True  # noqa: E712
    assert ag.loc[('orn', 'pattern'), 'readable'] == 'not readable'


def _agree(cells):
    rows = []
    for (st, setting, term), ok in cells.items():
        rows.append(dict(step=st, setting=setting, term=term, agree=ok))
    return pd.DataFrame(rows)


def test_letters_f_per_term_and_as_one():
    cells = {(st, s, t): True for st in S.F_STEPS for s in S.F_SETTINGS for t in E.CLASS_TERMS}
    cells[('orn->validation2/k', 'E136:A1', 'strength')] = False
    ag = _agree(cells)
    f = S.letters_f(ag, per_term=True)
    assert f['f_pattern']['applies'] and not f['f_strength']['applies'] and f['f_strength']['complete']
    assert f['f_pattern']['status'] == 'holds' and f['f_strength']['status'] == 'does not hold'
    one = S.letters_f(ag, per_term=False)
    assert list(one) == ['f'] and not one['f']['applies']
    cells[('orn->kc_soma', 'family', 'pattern')] = None             # a reading without a class
    f = S.letters_f(_agree(cells), per_term=True)
    assert not f['f_pattern']['applies'] and not f['f_pattern']['complete'] and f['f_pattern']['status'] == 'not read'


def test_shards_claims_and_the_final_pass(tmp_path, monkeypatch):
    monkeypatch.setitem(S.DIRS, 'units', tmp_path / 'u')
    monkeypatch.setitem(S.DIRS, 'claims', tmp_path / 'c')
    us = [S.Unit(i, 'E150', 'family', 'family', 'validation2', f'f{i % 6}', 'P3', f't{i}', True) for i in range(10)]
    monkeypatch.setattr(S, 'units', lambda: us)
    assert [u.index for u in S.shard_of(us, 1, 3)] == [1, 4, 7]
    assert sorted(u.index for k in range(3) for u in S.shard_of(us, k, 3)) == list(range(10))
    assert S.claim(us[0])
    assert not S.claim(us[0])                                       # held by this live process
    c = json.loads((tmp_path / 'c' / 'u0000.json').read_text())
    c['pid'], c['epoch'] = 999999999, 0.0                            # a stale claim is taken over
    (tmp_path / 'c' / 'u0000.json').write_text(json.dumps(c))
    assert S.claim(us[0])
    with pytest.raises(RuntimeError, match='not read yet'):
        S.unit_table()
    for u in us:
        pd.DataFrame([dict(reading='r', part='p', entry='e', value=1.0, tag=u.tag)]).to_parquet(S.unit_path(u))
    assert len(S.unit_table()) == 10


def test_score_step_3_reads_its_own_lock(tmp_path, monkeypatch):
    monkeypatch.setitem(E.DIRS, 'results', tmp_path)
    with pytest.raises(RuntimeError, match='has not run'):
        S.score_step_3(dict(sha256='a'))
    (tmp_path / 'step3.json').write_text(json.dumps(dict(lock_sha256='a', outcomes=['f_pattern'], f={})))
    assert S.score_step_3(dict(sha256='a'))['outcomes'] == ['f_pattern']
    with pytest.raises(RuntimeError, match='another lock'):
        S.score_step_3(dict(sha256='b'))
    assert S.F_PER_TERM and S.DECIDING_WIRINGS == 'T' and len(S.CHOICES) >= 7


def test_units_list_read_while_its_creator_writes(tmp_path):
    import threading
    p = tmp_path / 'units.json'
    p.write_text('')                                                # created, not yet written
    body = json.dumps(dict(units=[dict(index=0, tag='t0')]))

    def later():
        import time
        time.sleep(0.3)
        p.write_text(body[:10])                                     # cut short first
        time.sleep(0.2)
        p.write_text(body)
    th = threading.Thread(target=later)
    th.start()
    got = S.read_units_list(p, tries=40, wait=0.05)
    th.join()
    assert got['units'][0]['tag'] == 't0'
    q = tmp_path / 'never.json'
    q.write_text('')
    with pytest.raises(RuntimeError, match='stayed empty'):
        S.read_units_list(q, tries=3, wait=0.01)


def test_letters_on_marked_cells():
    ag = pd.DataFrame([dict(step='orn->validation2/k', setting='family', term='pattern', averaged_input='further',
                            model_flies='level', readable='not readable'),
                       dict(step='orn->validation2/k', setting='family', term='strength', averaged_input='further',
                            model_flies='further', readable='readable'),
                       dict(step='orn->pn_bouton', setting='E136:A1', term='pattern', averaged_input='further',
                            model_flies='further', readable='readable')])
    m = S.letters_on_marked(ag)
    assert set(m) == {'a', 'b', 'c'} and m['a'][0]['model_flies'] == 'level'


def test_identity_reads_planted(monkeypatch):
    us = [S.Unit(i, 'E150', 'family', 'family', 'validation2', f'f{i % 6}', w, f't{i}', True)
          for i, w in enumerate([w for w in E.T_WIRINGS for _ in range(6)])]
    monkeypatch.setattr(S, 'units', lambda: us)
    monkeypatch.setattr(E, 'source_flies', lambda source: [f'o{i}' for i in range(6 if 'validation2' in source else 9)])
    r = S.identity_reads().set_index('key')
    assert r.loc['unheld', 'passed'] and r.loc['planned_family_validation2', 'passed']
    us[0] = us[0]._replace(held=False)
    us.pop()
    r = S.identity_reads().set_index('key')
    assert not r.loc['unheld', 'passed'] and not r.loc['planned_family_validation2', 'passed']
