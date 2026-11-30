"""Tests of experiments/E154_sharing_level_pattern.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E154_sharing_level_pattern as S


def test_split_adds_up_and_moves_by_term():
    rng = np.random.default_rng(0)
    mean = rng.uniform(0.2, 0.9, 45)
    model = mean + rng.normal(0, 0.1, (5, 45))
    t = S.split_terms(model, mean, 0.3)
    # level^2 + spread^2 + order^2 is the part's error^2, and level^2 + pattern^2 too
    assert np.allclose(t['level'] ** 2 + t['spread'] ** 2 + t['order'] ** 2, t['error'] ** 2)
    assert np.allclose(t['level'] ** 2 + t['pattern'] ** 2, t['error'] ** 2)
    # every pair moved by one constant: the level only changes
    u = S.split_terms(model + 0.05, mean, 0.3)
    assert np.allclose(u['level'] - t['level'], 0.05 / 0.3) and np.allclose(u['pattern'], t['pattern'])
    # the pairs reordered with their mean kept: the pattern only changes
    shuffled = model[:, rng.permutation(45)]
    v = S.split_terms(shuffled, mean, 0.3)
    assert np.allclose(v['level'], t['level']) and not np.allclose(v['pattern'], t['pattern'])
    assert np.allclose(v['spread'], t['spread'])           # the model's spread is the same, its order is not
    # the level keeps its sign; too few entries give NaN
    assert S.split_terms(mean[None, :] - 0.1, mean, 1.0)['level'][0] == pytest.approx(-0.1)
    assert np.isnan(S.split_terms(np.array([[1.0, np.nan]]), np.array([0.5, 0.5]), 1.0)['level'][0])


def _planted(rng, odors, n_flies=5, rows=('m0', 'm1')):
    pairs = [f'{a}|{b}' for i, a in enumerate(odors) for b in odors[i + 1:]]
    fl = {q: pd.DataFrame(rng.uniform(0.2, 1.0, (n_flies, len(c))), index=[f'f{i}' for i in range(n_flies)],
                          columns=c) for q, c in (('strength/rate', odors), ('strength/mean', odors),
                                                   ('sharing/who', pairs), ('sharing/how_strongly', pairs))}
    md = {q: pd.DataFrame(rng.uniform(0.2, 1.0, (len(rows), df.shape[1])), index=list(rows), columns=df.columns)
          for q, df in fl.items()}
    return fl, md


def test_part_split_sums_to_the_sharing_error():
    rng = np.random.default_rng(1)
    odors = [f'o{i}' for i in range(8)]
    fl, md = _planted(rng, odors)
    for part, w in ((odors[:6], None), (odors, np.array([0.5, 0.5, 0, 0, 0]))):
        e = S.part_split(fl, md, part, fly_weights=w)
        assert np.allclose(e['level'] ** 2 + e['pattern'] ** 2, e['sharing'] ** 2)
        for q in S.SHARING_PARTS:
            assert np.allclose(e[f'{q}:level'] ** 2 + e[f'{q}:spread'] ** 2 + e[f'{q}:order'] ** 2,
                               e[f'{q}:error'] ** 2)
    pv = S.P.part_view(fl, md, odors[:6], views=('sharing',))
    assert np.allclose(np.sqrt(np.mean([pv.views[q] ** 2 for q in S.SHARING_PARTS], axis=0)),
                       S.part_split(fl, md, odors[:6])['sharing'])


def test_gates():
    e = pd.DataFrame(dict(strength=[1.0], sharing=[np.sqrt(2.0)], level=[1.0], pattern=[1.0], breadth=[0.5]))
    assert S.gate_error(e, 'strength_pattern')[0] == pytest.approx(1.0)
    assert S.gate_error(e, 'strength_sharing')[0] == pytest.approx(np.sqrt(1.5))
    assert S.gate_error(e, 'level')[0] == 1.0 and set(S.GATES) >= {'strength_pattern', 'strength_level', 'pattern'}
    assert S.wording('holds', 'strength_pattern') == 'would hold under strength with the pattern of sharing'
    assert S.wording('holds', 'strength') == 'holds'
    with pytest.raises(KeyError):
        S.gate_error(e[['strength']], 'pattern')


def test_prediction_and_lock(tmp_path, monkeypatch):
    pr = S.prediction()
    assert pr['predicted_outcome'] == 'b' and pr['per_class']['e']['predicted'] == 'holds'
    assert pr['per_class']['f']['predicted'] == 'even'
    monkeypatch.setitem(S.DIRS, 'results', tmp_path / 'r')
    copy = tmp_path / 'E154_lock.json'
    monkeypatch.setattr(S, 'LOCK_COPY', copy)
    monkeypatch.setattr(S, 'lock_contents', lambda: dict(experiment=S.EXPERIMENT, gates=list(S.GATES), files={},
                                                         spreads_rule=S.SPREADS_RULE, time='t'))
    (tmp_path / 'r').mkdir()
    (tmp_path / 'r' / 'step0.json').write_text('{}')
    with pytest.raises(PermissionError):
        S.part_lock()
    (tmp_path / 'r' / 'step0.json').unlink()
    S.part_lock()
    assert copy.read_bytes() == (tmp_path / 'r' / 'lock.json').read_bytes()
    with pytest.raises(PermissionError, match='not committed'):
        S.require_lock(copy=copy, shared=tmp_path / 'r' / 'lock.json')
    assert 'recomputed per resample decide' in S.SPREADS_RULE and 'beside' in S.DEFINITIONS['spreads_through_the_flies']


def test_shared_responders_and_diff():
    t = np.array([[1, 1, 0, 1], [0, 1, 1, 0], [1, 1, 1, 1], [0, 0, 0, 0]])
    a, b = S.shared_responders(t)
    assert a == b == 3 + 1 + 6
    assert S.identity_shared_responders(5)['passed']
    assert S._diff(np.nan, np.nan) == 0.0 and S._diff(np.nan, 1.0) == float('inf') and S._diff(1.0, 1.5) == 0.5


def _r2s(passes):
    rows = []
    for (g, r), p in passes.items():
        sn = 'megamat19' if r.startswith('megamat/') else S.P.NINE
        rows.append(dict(gate=g, reading=r, settings=sn, median=0.9 if p else 0.5, passes=p))
    return pd.DataFrame(rows)


def test_my_letters_planted():
    readings = ('megamat/kc_claw',) + S.SOMA_READINGS
    os_ = pd.DataFrame([dict(reading=r, part=q, reading_one_sided=r in ('validation2/k', 'cmix'))
                        for r in readings for q in S.SHARING_PARTS])
    # the pattern passes everywhere; the level passes at exactly the one-sided readings
    p = {('pattern', r): True for r in readings}
    p.update({('level', r): r in ('validation2/k', 'cmix') for r in readings})
    ml = S.my_letters(_r2s(p), os_, dict(identity_passed=True))
    assert ml['f'] and ml['g'] and not ml['j']
    # the pattern misses at the APL16 somata with APL off; the level passes at a reading that is not one-sided
    p[('pattern', 'apl16/off')] = False
    p[('level', 'megamat/kc_soma')] = True
    ml = S.my_letters(_r2s(p), os_, dict(identity_passed=False))
    assert not ml['f'] and ml['f_by']['apl16/off'] is False and not ml['g'] and ml['j']
    assert S.rule2_passes(_r2s(p), 'level', 'megamat/kc_soma') is True
    assert S.rule2_passes(_r2s(p), 'strength', 'cmix') is None


def test_reread_split_planted(monkeypatch):
    from types import SimpleNamespace
    rng = np.random.default_rng(3)
    pairs = [f'p{i}' for i in range(10)]
    mean = {q: pd.Series(rng.uniform(0.3, 0.9, 10), index=pairs) for q in S.SHARING_PARTS}
    views = {q: mean[q] + 0.1 + pd.Series(rng.normal(0, 0.05, 10), index=pairs) for q in S.SHARING_PARTS}
    unit = {q: 0.2 for q in S.SHARING_PARTS}
    err = {q: float(np.sqrt(np.mean((views[q] - mean[q]) ** 2)) / unit[q]) for q in S.SHARING_PARTS}
    sharing = float(np.sqrt(np.mean([v ** 2 for v in err.values()])))
    sc = SimpleNamespace(views=dict(strength=1.0, sharing=sharing, breadth=0.5), error=1.2)
    monkeypatch.setattr(S.P, 'reread', lambda *a, **k: (views, sc))
    monkeypatch.setattr(S, 'reread_reference', lambda *a, **k: SimpleNamespace(mean=mean, one_fly=unit))
    r = S.reread_split(None, 'P3', 'validation2/k', ['a', 'b', 'c'])
    assert r['sharing'] == sharing and r['level'] ** 2 + r['pattern'] ** 2 == pytest.approx(sharing ** 2)
    for q in S.SHARING_PARTS:
        assert r[f'{q}:error'] == pytest.approx(err[q]) and r[f'{q}:level'] > 0
    assert S.gate_error(pd.DataFrame([r]), 'strength_pattern')[0] == pytest.approx(np.sqrt((1 + r['pattern'] ** 2) / 2))


def test_setting_levels_adds_e149_picks_at_megamat(monkeypatch):
    from types import SimpleNamespace
    import numpy as np
    import pandas as pd
    from experiments import E154_sharing_level_pattern as M

    def tab(names):
        idx = pd.MultiIndex.from_tuples([(n, 'P3', 'all') for n in names], names=['name', 'wiring', 'half'])
        return SimpleNamespace(rows=idx, model_parts={'sharing/who': pd.DataFrame(np.arange(len(names) * 3, dtype=float
                                                                                              ).reshape(-1, 3), index=idx)})
    reading = next(r for r, v in M.P.READINGS.items() if v.panel == 'megamat' and r != 'megamat/stage_error')
    monkeypatch.setattr(M.P, 'table_of', lambda r: tab(['family', 'E139:F_inhadd314']))
    monkeypatch.setattr(M.G3, 'e149_tables', lambda: {M.P.READINGS[reading].stage: tab(['family', 'E149_A1e46'])})
    s = M.setting_levels(reading)
    assert list(s.index.get_level_values('name')) == ['family', 'E139:F_inhadd314', 'E149_A1e46']
    assert s.loc[('family', 'P3')] == 1.0 and s.loc[('E149_A1e46', 'P3')] == 4.0
