"""Tests of experiments/E152_odor_sampling.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E152_odor_sampling as P


def test_readings_and_odors():
    assert len(P.reading_odors('megamat/kc_soma')) == 17 and len(P.reading_odors('validation2/k')) == 15
    assert len(P.reading_odors('validation2/i')) == 10 and len(P.reading_odors('apl16/on')) == 16
    assert P.mixture_group('cmix') == ('cmix0', 'cmix-1', 'cmix-2') and P.mixture_group('apl16/on') == ()
    assert set(P.VERDICT_READINGS) <= set(P.READINGS) and len(P.MEGAMAT_SETTINGS) == 23
    assert len(P.MEGAMAT_SETTINGS_WITHOUT_E135) == 19


def test_draws_are_deterministic_and_well_formed():
    lo = P.leave_one_out('cmix')
    assert len(lo) == 9 and lo[-1] == ('mixture', ('ms', 'va', 'fur', '2h', '1o3ol'))
    h = P.halves('cmix')
    assert len(h) == 35 and all(len(a) == len(b) == 4 and not set(a) & set(b) for a, b in h)
    h = P.halves('megamat/kc_soma')
    assert len(h) == P.N_HALVES and h == P.halves('megamat/kc_soma') and h == P.halves('megamat/pn_dendrite')
    assert all(len(a) == 8 and len(b) == 9 and not set(a) & set(b) for a, b in h)
    assert P.halves('apl16/on') == P.halves('apl16/off') and P.halves('validation2/i') != P.halves('validation2/j')
    assert [len(P.by_size('validation2/k', s)) for s in P.SIZES] == [200, 200, 200]
    assert P.by_size('cmix', 9) == [] and all(len(x) == 6 for x in P.by_size('cmix', 6))
    tt = P.two_thirds()
    assert len(tt) == P.N_TWO_THIRDS and tt == P.two_thirds()
    assert len(tt[0]['megamat/kc_soma']) == 11 and tt[0]['megamat/kc_soma'] == tt[0]['megamat/pn_bouton']
    assert len(tt[0]['validation2/k']) == 10 and len(tt[0]['apl16/on']) == 11


def test_deals(monkeypatch):
    six = P.E151.SETS_OF_FLIES['k']['flies']
    monkeypatch.setattr(P, 'reading_flies', lambda r: six if r == 'validation2/k' else tuple(f'f{i}' for i in range(4)))
    ds = P.deals('validation2/k', n=50)
    assert len(ds) == 50 and ds == P.deals('validation2/k', n=50)
    od = set(P.reading_odors('validation2/k'))
    for d in ds:
        assert d.anchors == P.VALIDATION2_ANCHORS and len(d.sets) == 3
        assert sorted(f for s in d.sets for f in s.flies) == sorted(six)
        assert set().union(*(s.odors for s in d.sets)) == od                  # every odor in one set at least
        assert all(set(d.anchors) <= set(s.odors) and len(s.odors) == 3 + 6 for s in d.sets)
    s2 = P.deals('megamat/kc_soma', n=20)
    assert all(len(d.sets) == 2 and len(d.anchors) == 3 for d in s2) and len({d.anchors for d in s2}) > 1
    assert len({d.anchors for d in P.deals('validation2/k', n=20, anchors='seeded')}) > 1


def _planted_parts(rng, odors, n_flies=5, rows=('m0', 'm1')):
    pairs = [f'{a}|{b}' for i, a in enumerate(odors) for b in odors[i + 1:]]
    fl = {q: pd.DataFrame(rng.gamma(2.0, 0.5, (n_flies, len(cols))), index=[f'f{i}' for i in range(n_flies)],
                          columns=cols) for q, cols in (('strength/rate', odors), ('strength/mean', odors),
                                                         ('sharing/who', pairs), ('sharing/how_strongly', pairs))}
    md = {q: pd.DataFrame(rng.gamma(2.0, 0.5, (len(rows), df.shape[1])), index=list(rows), columns=df.columns)
          for q, df in fl.items()}
    return fl, md


def test_part_view_own_and_entries():
    from kcq import population_fit as PF
    rng = np.random.default_rng(0)
    odors = [f'o{i}' for i in range(8)]
    fl, md = _planted_parts(rng, odors)
    part = odors[:5]
    v = P.part_view(fl, md, part)
    assert set(v.errors.columns) == {'strength', 'sharing'} and len(v.views['sharing/who'].index) == 2
    assert list(v.mean['sharing/who'].index) == [f'o{i}|o{j}' for i in range(5) for j in range(i + 1, 5)]
    # strength in the part's own view: a row's values scaled by any factor read the same
    md2 = {q: (df * 3.7 if q.startswith('strength/') else df) for q, df in md.items()}
    assert np.allclose(P.part_view(fl, md2, part).errors['strength'], v.errors['strength'])
    assert not np.allclose(P.part_view(fl, md2, part, mode='entries').errors['strength'],
                           P.part_view(fl, md, part, mode='entries').errors['strength'])
    # the part's units are the flies' on the part, and a model at the flies' mean reads 0
    X = P.restrict(fl['strength/rate'], 'strength/rate', part)
    assert v.units['strength/rate'] == pytest.approx(PF._one_fly_unit(X.to_numpy()))
    md3 = {q: pd.DataFrame([P.restrict(df, q, part).mean(axis=0)], index=['flat']).reindex(columns=df.columns)
           for q, df in fl.items()}
    assert P.part_view(fl, md3, part).errors.loc['flat'].max() == pytest.approx(0.0, abs=1e-12)
    # a half's mean by weights
    w = np.array([0.5, 0.5, 0, 0, 0])
    vh = P.part_view(fl, md, part, fly_weights=w)
    assert np.allclose(vh.mean['strength/rate'], X.iloc[:2].mean(axis=0))


def test_pn_dedup():
    rows = [dict(name=n, wiring=w, part='strength/rate', entry=e, value=v)
            for n, base in (('a', 1.0), ('b', 1.0), ('c', 2.0)) for w in ('P3', 'P4') for e, v in (('x', base),
                                                                                                    ('y', base + 1))]
    t = pd.DataFrame(rows)
    assert P.pn_dedup('pn_dendrite', ['a', 'b', 'c'], t) == ['a', 'c']
    assert P.pn_dedup('kc_soma', ['a', 'b', 'c'], t) == ['a', 'b', 'c']


def test_lock_constants_and_require_lock(tmp_path, monkeypatch):
    import json
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(P.DIRS, 'local', tmp_path / 'l')
    lock = dict(readings={r: dict(key=rd.key, odors=list(P.reading_odors(r))) for r, rd in P.READINGS.items()},
                settings=dict(megamat=list(P.MEGAMAT_SETTINGS), heldout=list(P.SETTINGS)),
                draws=dict(halves=dict(sha256=P.draws_record()['halves']['sha256'])), files={}, time='t')
    P.check_lock_constants(lock)
    bad = json.loads(json.dumps(lock))
    bad['draws']['halves']['sha256'] = 'x'
    with pytest.raises(ValueError, match='draws halves'):
        P.check_lock_constants(bad)
    copy = tmp_path / 'E152_lock.json'
    monkeypatch.setattr(P, 'LOCK_COPY', copy)
    monkeypatch.setattr(P, 'lock_contents', lambda: lock)
    (tmp_path / 'r').mkdir()
    (tmp_path / 'r' / 'step0.json').write_text('{}')
    with pytest.raises(PermissionError):
        P.part_lock()
    (tmp_path / 'r' / 'step0.json').unlink()
    P.part_lock()
    assert copy.read_bytes() == (tmp_path / 'r' / 'lock.json').read_bytes()
    monkeypatch.setattr(P, 'lock_contents', lambda: dict(lock, settings={}))
    with pytest.raises(RuntimeError):
        P.part_lock()
    with pytest.raises(PermissionError, match='not committed'):
        P.require_lock(copy=copy, shared=tmp_path / 'r' / 'lock.json')


def test_loaders_on_a_planted_table(monkeypatch):
    rng = np.random.default_rng(3)
    odors = list(P.reading_odors('cmix'))
    fl, md = _planted_parts(rng, odors, n_flies=4, rows=range(6))
    flies = pd.DataFrame({'fly': [f'f{i}' for i in range(4)],
                          **{f'{q}:{e}': fl[q][e].to_numpy() for q in fl for e in fl[q].columns}})
    halves = ['all', 'sub:0-1', 'sub:2-3']
    rows = pd.DataFrame({'name': ['family', 'E136:A1'] * 3, 'wiring': ['P3'] * 6, 'half': np.repeat(halves, 2),
                         **{f'{q}:{e}': md[q][e].to_numpy() for q in md for e in md[q].columns}})
    fp = P._split_wide(flies, ['fly'])
    mp = P._split_wide(rows, ['name', 'wiring', 'half'])
    assert list(fp['sharing/who'].columns) == list(fl['sharing/who'].columns) and mp['strength/rate'].shape == (6, 8)
    t = P.Table(fly_parts=fp, model_parts=mp, rows=mp['strength/rate'].index, flies=list(flies['fly']), odors=odors)
    monkeypatch.setitem(P._C, ('table', 'cmix'), t)
    part = odors[:5]
    e = P.rows_errors('cmix', part)
    assert list(e.index) == [('family', 'P3'), ('E136:A1', 'P3')]
    pv = P.part_view(fp, {q: d.iloc[:2].set_axis(e.index) for q, d in mp.items()}, part)
    assert np.allclose(e['strength'], pv.errors['strength'])
    eh = P.rows_errors('cmix', part, half='sub:2-3')
    w = P.half_weights(t, 'sub:2-3')
    assert list(w) == [0, 0, 0.5, 0.5]
    ph = P.part_view(fp, {q: d.iloc[4:6].set_axis(e.index) for q, d in mp.items()}, part, fly_weights=w)
    assert np.allclose(eh['sharing'], ph.errors['sharing'])
    v = P.setting_values(e, 'strength', ['family', 'E136:A1', 'E139:K_inhadd1000'], wirings=['P3'])
    assert np.isfinite(v['family']) and np.isnan(v['E139:K_inhadd1000'])
    wo = P.rows_errors('cmix', odors[1:], mode='without')
    assert wo.shape == (2, 1)
