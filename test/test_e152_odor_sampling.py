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


# ---------------------------------------------------------------------------
# part A on planted values: a common order carries, a trade reverses

def _planted_values(patterns, seed=0):
    """A `_values` stand-in: per reading a pattern, 'common' (setting s's value s times the part's size: the same order
    on every part), 'trade' (the sum over the part's odors of positive weights whose total over the panel is the same
    for every setting: what a setting gains on one half it loses on the other) or 'random'."""
    rng = np.random.default_rng(seed)
    w = {}

    def values(reading, odors, half, view, names, wirings=P.T_WIRINGS):
        names = list(names)
        pat = patterns.get(reading, 'random')
        allod = list(P.reading_odors(reading))
        key = (reading, view)
        if key not in w:
            W = rng.gamma(1.0, 1.0, (len(P.SETTINGS) + 40, len(allod)))
            w[key] = W / W.sum(axis=1, keepdims=True)
        idx = [allod.index(o) for o in odors]
        out = {}
        for n in names:
            s = (list(P.SETTINGS) + list(P.MEGAMAT_SETTINGS)).index(n)
            if pat == 'common':
                out[n] = (s + 1.0) * len(odors)
            elif pat == 'trade':
                out[n] = float(w[key][s, idx].sum())
            else:
                out[n] = float(np.random.default_rng(abs(hash((reading, tuple(odors), n, view))) % 2 ** 32).random())
        return pd.Series(out)
    return values


def test_common_order_carries_and_trade_reverses(monkeypatch):
    pats = {'validation2/k': 'common', 'megamat/kc_soma': 'trade', 'cmix': 'trade'}
    monkeypatch.setattr(P, '_values', _planted_values(pats))
    monkeypatch.setattr(P, 'reread_values', lambda r, lab, view, names: pd.Series(np.nan, index=list(names)))
    monkeypatch.setattr(P, 'sets_of', lambda r: {P.NINE: P.SETTING_SETS[P.NINE]})
    readings = ('validation2/k', 'megamat/kc_soma', 'cmix', 'apl16/on')
    _, s1 = P.step1_halves(readings)
    s = s1[(s1['half'] == 'all') & (s1['view'] == 'strength')].set_index('reading')
    assert s.loc['validation2/k', 'cls'] == 'carries' and s.loc['validation2/k', 'reaches_rule2']
    assert s.loc['megamat/kc_soma', 'cls'] == 'reverses' and s.loc['megamat/kc_soma', 'median'] == pytest.approx(-1.0)
    assert s.loc['cmix', 'cls'] == 'reverses' and s.loc['apl16/on', 'cls'] == 'neither'
    falls = pd.DataFrame([dict(against='all', setting='A1', stands=True), dict(against='all', setting='F', stands=False)])
    s1f = pd.concat([s1, pd.DataFrame([dict(reading=r, half='all', view='strength', settings=P.NINE, median=0.0,
                                            share_above=0.5, share_below=0.5, cls='neither')
                                       for r in P.VERDICT_READINGS if r not in readings])], ignore_index=True)
    c = P.part_a_classes(s1f, pd.DataFrame(), falls, pd.DataFrame(), dict(identity_passed=True,
                                                                          reread_check=dict(passed=True)))
    assert c['first_of_a_to_d'] == 'b' and c['carries'] == ['validation2/k'] and 'f' not in c['outcomes']
    assert set(c['reverses']) == {'megamat/kc_soma', 'cmix'}
    # validation2 trades too: no reading carries and some reverse -> (d)
    monkeypatch.setattr(P, '_values', _planted_values({'validation2/k': 'trade', 'megamat/kc_soma': 'trade'}))
    _, s1 = P.step1_halves(readings)
    s1f = pd.concat([s1, s1f[~s1f['reading'].isin(readings)]], ignore_index=True)
    c = P.part_a_classes(s1f, pd.DataFrame(), falls.assign(stands=True), pd.DataFrame(),
                         dict(identity_passed=False))
    assert c['first_of_a_to_d'] == 'd' and 'f' in c['outcomes'] and 'j' in c['outcomes']
    # nothing carries or reverses -> (c); a carry at another reading alone -> no letter of (a) to (d)
    monkeypatch.setattr(P, '_values', _planted_values({}))
    _, s1 = P.step1_halves(readings)
    s1f = pd.concat([s1, s1f[~s1f['reading'].isin(readings)]], ignore_index=True)
    assert P.part_a_classes(s1f, pd.DataFrame(), falls, pd.DataFrame())['first_of_a_to_d'] == 'c'
    monkeypatch.setattr(P, '_values', _planted_values({'cmix': 'common'}))
    _, s1 = P.step1_halves(readings)
    s1f = pd.concat([s1, s1f[~s1f['reading'].isin(readings)]], ignore_index=True)
    c = P.part_a_classes(s1f, pd.DataFrame(), falls, pd.DataFrame())
    assert c['first_of_a_to_d'] is None and c['carry_without_validation2'] == ['cmix']


def test_carry_class_and_summary():
    assert P.carry_class(dict(median=0.6, share_above=0.96, share_below=0.04)) == 'carries'
    assert P.carry_class(dict(median=-0.6, share_above=0.02, share_below=0.98)) == 'reverses'
    assert P.carry_class(dict(median=0.6, share_above=0.9, share_below=0.1)) == 'neither'
    s = P._summary([0.9] * 19 + [-0.1])
    assert s['cls'] == 'carries' and s['reaches_rule2'] and s['n'] == 20


def test_reread_units_shards_and_claims(tmp_path, monkeypatch):
    import json
    monkeypatch.setattr(P, '_C', {})
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    six = P.E151.SETS_OF_FLIES['k']['flies']
    monkeypatch.setattr(P, 'reading_flies', lambda r: six if r.startswith('validation2') else tuple(f'f{i}' for i in range(4)))
    monkeypatch.setattr(P, 'fly_splits', lambda r: [((0, 1), (2, 3))] if not r.startswith('validation2')
                        else P.E151.set_splits(r.split('/')[1]))
    it = P.reread_items('odor', 'cmix')
    assert it[0].part == 'whole' and len(it) == 1 + 2 * (35 - P.N_REREAD_SPLITS) + 200
    lh = P.reread_items('loo_halves', 'validation2/k')
    assert len(lh) == (1 + 15) * 20 + 1 and lh[-1].half == 'own_all'
    cr = P.reread_items('crossed', 'cmix')
    assert len({(x.half, x.part) for x in cr}) == len(cr) and all(x.part.startswith('split') for x in cr)
    us = P.reread_units('odor')
    assert all(len(u.items) <= P.UNIT_SIZE for u in us) and [u.index for u in us] == list(range(len(us)))
    groups = {u.group for u in us}
    assert len(groups) == len(P.SETTINGS) * 3 * 4
    sg = P.shard_groups('odor', 7)
    assert sorted(g for x in sg for g in x) == sorted(groups) and sg == P.shard_groups('odor', 7)
    loads = P._C[('shard_cost', 'odor', 7)]
    assert max(loads) - min(loads) <= max(P.REREAD_SECONDS.values()) * P.UNIT_SIZE * 8
    u = us[0]
    assert P.claim(u) and not P.claim(u)                     # exclusive while its holder lives
    c = json.loads(P.claim_path(u).read_text())
    c['pid'], c['epoch'] = 999999999, 0
    P.claim_path(u).write_text(json.dumps(c))
    assert P.claim(u)                                         # stale: taken over

    class SC:
        views, error = dict(strength=1.0, sharing=2.0, breadth=3.0), 2.16
    monkeypatch.setattr(P, 'reread', lambda run, w, reading, odors, half=None, mode='part': ({}, SC))
    monkeypatch.setattr(P, '_setting_runs', lambda name, inp, ws: {w: object() for w in ws})
    small = P.Unit(u.index, u.kind, u.group, u.name, u.input, u.wiring, u.chunk, u.items[:3])
    r = P.run_unit(small)
    assert r['rows'] == 3 and P.unit_path(small).exists()
    df = pd.read_parquet(P.unit_path(small))
    assert list(df['part'][:1]) == ['whole'] and set(df.columns) >= {'name', 'wiring', 'reading', 'part', 'half'}
    assert not list((tmp_path / 'r' / 'reread' / 'odor').glob('.*tmp'))
