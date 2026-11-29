"""Tests of experiments/E151_validation2_other_flies.py on planted values (no simulation, no shared data)."""
import json

import pandas as pd
import pytest

from experiments import E151_validation2_other_flies as P


def test_points_and_tags():
    six = P.planned_points(6)
    assert len(six) == 6 and [p.setting for p in six] == list(P.PART_B_SETTINGS)
    assert all(p.fly == 'zero' and p.wiring == 'P3' and p.input == 'validation2' for p in six)
    pts = P.planned_points(7)
    assert len(pts) == 144 and len({P.point_tag(p.setting, p.fly, p.wiring) for p in pts}) == 144
    assert [p.setting for p in pts[:72]] == ['B'] * 24 + ['D1.8'] * 24 + ['D5.8'] * 24
    assert {p.wiring for p in pts} == set(P.T_WIRINGS) and {p.fly for p in pts} == set(P.input_fly_labels())
    for p in six + pts:
        assert P.parse_tag(P.point_tag(p.setting, p.fly, p.wiring)) == (p.setting, 'validation2', p.fly, p.wiring)
    assert P.point_tag('D1.8', 'f3', 'P3') == 'D1.8_validation2_f3_P3'
    with pytest.raises(ValueError):
        P.parse_tag('F1000_validation2_f3_P3')
    with pytest.raises(ValueError):
        P.point_tag('B', 'f9', 'P3')
    with pytest.raises(ValueError):
        P.planned_points(5)


def test_sets_and_sources():
    assert {k: len(v['flies']) for k, v in P.SETS_OF_FLIES.items()} == {'k': 6, 'i': 8, 'j': 6}
    assert len(P.SETS_OF_FLIES['i']['odors']) == 10 and len(P.SETS_OF_FLIES['j']['odors']) == 10
    flies = [f for v in P.SETS_OF_FLIES.values() for f in v['flies']]
    assert len(flies) == len(set(flies)) == 20
    for (a, b), odors in P.SHARED_ODORS.items():
        for s in (a, b):
            if P.SETS_OF_FLIES[s]['odors']:
                assert set(odors) <= set(P.SETS_OF_FLIES[s]['odors'])
    assert P.setting_source('B') == ('E139', 'B_inhadd1000') and P.setting_source('G') == ('E141', 'G_inhadd1000')
    assert set(P.NINE_PART_B) == set(P.PART_B_SETTINGS) | {'F', 'K', 'A1'}


def test_folders_and_reads(tmp_path, monkeypatch):
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(P.DIRS, 'local', tmp_path / 'l')
    monkeypatch.setitem(P.DIRS, 'archive', tmp_path / 'a')
    loc, arch = P.run_dirs(7, 'D5.8', 'validation2', 'M2', 'f1')
    assert loc == tmp_path / 'l' / 'step7' / 'D5.8' / 'validation2' / 'M2' / 'f1' and loc.is_dir()
    assert arch == tmp_path / 'a' / 'step7' / 'D5.8' / 'validation2' / 'M2' / 'f1' and not arch.exists()
    assert P.reads_table().empty
    pd.DataFrame([dict(tag='B_validation2_f0_P3', rate_on=0.05), dict(tag='B_validation2_f0_P3', rate_on=0.06)]
                 ).to_csv(tmp_path / 'r' / 'reads_h_h.csv', index=False)
    assert P.reads_table()['rate_on'].tolist() == [0.06]
    assert P.read_extra(P.planned_points(6)[0])['input_variant'] == 'zero'


def _counts():
    """The recorded counts the code's constants imply (a planted `recorded_counts`)."""
    sets = {s: dict(flies=list(v['flies']), odors_all_given=list(v['odors']), n_kcs=100) for s, v in
            P.SETS_OF_FLIES.items()}
    return dict(sets=sets, shared={f'{a}|{b}': list(v) for (a, b), v in P.SHARED_ODORS.items()},
                all20=[f for v in P.SETS_OF_FLIES.values() for f in v['flies']],
                e134_six=list(P.SETS_OF_FLIES['k']['flies']), e134_odors=list(P.SETS_OF_FLIES['k']['odors']))


def test_constants_against_planted_counts():
    c = _counts()
    P.check_constants(c)
    c['sets']['i']['odors_all_given'] = c['sets']['i']['odors_all_given'][:-1]
    with pytest.raises(ValueError, match='set i'):
        P.check_constants(c)
    c = _counts()
    c['e134_odors'] = c['e134_odors'][::-1]                  # set k's odors are E134's, in its order
    with pytest.raises(ValueError, match='set k'):
        P.check_constants(c)
    c = _counts()
    c['shared']['k|j'] = ['PEA', 'paa']
    with pytest.raises(ValueError, match='k\\|j'):
        P.check_constants(c)


def test_splits_halves_and_draws():
    assert [len(P.set_splits(s)) for s in ('k', 'i', 'j')] == [10, 35, 10]
    assert [len(P.set_halves(s)) for s in ('k', 'i', 'j')] == [20, 70, 20]
    sp = P.set_splits(P.ALL20)
    assert len(sp) == 200 and all(len(a) == len(b) == 10 and not set(a) & set(b) for a, b in sp)
    assert len(P.set_halves(P.ALL20)) == 400


def test_prediction_is_mechanical():
    pr = P.prediction()
    assert pr['predicted_outcome'] == 'b'                    # the most likely of (a) to (d): 1 in 3
    assert pr['per_class']['order_stands_through_input_flies']['predicted'] == 'holds'
    assert pr['per_class']['e']['predicted'] == 'even' and pr['per_class']['a']['predicted'] == 'does not hold'


def _planted_lock():
    pa = dict(sets={s: dict(flies=list(v['flies']), odors=list(v['odors']),
                            splits=[[list(a), list(b)] for a, b in P.set_splits(s)]) for s, v in
                    P.SETS_OF_FLIES.items()},
              shared_odors={f'{a}|{b}': list(v) for (a, b), v in P.SHARED_ODORS.items()},
              settings=list(P.SETTINGS), nine=P.NINE, setting_sets={P.NINE: list(P.SETTING_SETS[P.NINE])},
              thresholds=dict(decided_median=P.DECIDED_MEDIAN, decided_min=P.DECIDED_MIN, agree_median=P.AGREE_MEDIAN,
                              agree_share=P.AGREE_SHARE, places_share=P.PLACES_SHARE,
                              order_stands_rho=P.ORDER_STANDS_RHO, identity_tol=P.IDENTITY_TOL),
              max_draws=P.MAX_DRAWS, boot_seed=P.BOOT_SEED)
    pb = dict(settings=list(P.PART_B_SETTINGS), input_frames=dict(inputs_sha256={'f0': 'x'}),
              points={str(s): [P.point_tag(p.setting, p.fly, p.wiring) for p in P.planned_points(s)] for s in (6, 7)})
    return dict(experiment=P.EXPERIMENT, part_a=pa, part_b=pb, files={}, time='t', host='h', commits={})


def test_lock_constants_check():
    lk = _planted_lock()
    P.check_lock_constants(lk)
    lk['part_a']['sets']['j']['odors'] = lk['part_a']['sets']['j']['odors'][1:]
    with pytest.raises(ValueError, match='set j'):
        P.check_lock_constants(lk)
    lk = _planted_lock()
    lk['part_b']['points']['7'] = lk['part_b']['points']['7'][:-1]
    with pytest.raises(ValueError, match='part B'):
        P.check_lock_constants(lk)


def test_part_lock_and_require_lock(tmp_path, monkeypatch):
    import json
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(P.DIRS, 'local', tmp_path / 'l')
    copy = tmp_path / 'E151_lock.json'
    monkeypatch.setattr(P, 'LOCK_COPY', copy)
    monkeypatch.setattr(P, 'lock_contents', _planted_lock)
    (tmp_path / 'r').mkdir()
    (tmp_path / 'r' / 'step0.json').write_text('{}')         # a statistic before the lock: refused
    with pytest.raises(PermissionError):
        P.part_lock()
    (tmp_path / 'r' / 'step0.json').unlink()
    lock = P.part_lock()
    assert copy.read_bytes() == (tmp_path / 'r' / 'lock.json').read_bytes() and lock['part_a']['nine'] == P.NINE
    monkeypatch.setattr(P, 'lock_contents', lambda: dict(_planted_lock(), time='later'))
    assert P.part_lock()['time'] == 't'                      # kept as it is, not rewritten
    monkeypatch.setattr(P, 'lock_contents', lambda: dict(_planted_lock(), part_a={}))
    with pytest.raises(RuntimeError):                        # a different lock is refused
        P.part_lock()
    with pytest.raises(PermissionError, match='not committed'):
        P.require_lock('A', copy=copy, shared=tmp_path / 'r' / 'lock.json')
    with pytest.raises(PermissionError, match='no lock'):
        P.require_lock('A', copy=tmp_path / 'none.json', shared=tmp_path / 'r' / 'lock.json')


def test_part_b_section_as_the_runner_reads_it():
    """part_b as lock_contents writes it, on a planted E150 section and manifest: hal's runner's checks accept it."""
    from experiments import E151_reads as RR
    sha = {f: f'{i:064x}' for i, f in enumerate(P.input_fly_labels())}
    v2 = dict(flies={f: f'2023-11-2{i}/1' for i, f in enumerate(P.input_fly_labels())}, inputs_sha256=sha,
              lab_input_sha256='a' * 64, zero_deviation_sha256='a' * 64, source_sha256='b' * 64, slope=107.3)
    man = dict(labels=list(P.input_fly_labels()), sha256=dict(sha), zero_sha256='a' * 64, file_sha256={'f0': 'c'})
    lock = dict(part_b=P.part_b_section(dict(input_flies=dict(validation2=v2)), man))
    assert lock['part_b']['input_flies'] == v2 and lock['part_b']['input_fly_labels'] == list(P.input_fly_labels())
    assert RR.lock_input_section(lock)['inputs_sha256'] == sha
    for step in (6, 7):
        RR.check_lock_points(step, P.planned_points(step), lock)
    with pytest.raises(ValueError):                          # the manifest must be E150's section's
        P.part_b_section(dict(input_flies=dict(validation2=v2)), dict(man, zero_sha256='d' * 64))


# ---------------------------------------------------------------------------
# a set's reading on a planted population (no shared data)

def _planted_flies(seed=0):
    """Planted per-fly populations of the 20 flies: each on the odors all its set's flies were given, NaN elsewhere."""
    import numpy as np
    from data_prep import stage_population_data as D
    from kcq import population_fit as PF
    rng = np.random.default_rng(seed)
    panel = list(D.panel_odors('validation2'))
    out = {}
    for s, v in P.SETS_OF_FLIES.items():
        for f in v['flies']:
            X = pd.DataFrame(rng.gamma(1.0, 2.0, (40, len(panel))), columns=panel)
            X.loc[:, [o for o in panel if o not in v['odors']]] = np.nan
            out[f] = PF.Population.from_criterion(X, 3.0, name=f)
    return out


def test_set_reading_on_planted_flies(monkeypatch):
    import numpy as np
    from kcq import population_fit as PF
    monkeypatch.setattr(P, '_CACHE', {'fly_pops': _planted_flies()})
    monkeypatch.setattr(P, '_fly_cache', lambda names: ('cache', names))
    r = P.set_reading('i')
    assert r.odors == tuple(o for o in P.reading_odors('i')) and set(r.odors) == set(P.SETS_OF_FLIES['i']['odors'])
    assert r.flies == P.SETS_OF_FLIES['i']['flies'] and r.cache == ('cache', r.flies) and r.half is None
    sh = P.set_reading('i', P.SHARED_ODORS[('k', 'i')])
    assert set(sh.odors) == set(P.SHARED_ODORS[('k', 'i')]) and P.odors_label('i', sh.odors) == 'k|i'
    h = P.set_reading('i', half=(0, 2, 5, 7))
    assert h.flies == tuple(P.SETS_OF_FLIES['i']['flies'][x] for x in (0, 2, 5, 7))
    assert h.ref.one_fly == r.ref.one_fly                     # the set's one-fly units
    q = 'strength/rate'
    assert np.allclose(h.ref.mean[q].to_numpy(), r.ref.parts[q].iloc[[0, 2, 5, 7]].mean(axis=0).to_numpy())
    # a planted model population read through the reading: its error against the half's mean in the set's units
    pop = _planted_flies(1)['2023-10-16/2']
    pop = PF.Population.from_criterion(pop.values.fillna(1.0), 3.0, name='model')
    monkeypatch.setattr(P, 'read_population', lambda run, w, cache: pop)
    views, sc = P.read_run_at_set(None, 'P3', h)
    assert list(views[q].index) == list(r.odors)
    d = views[q] - h.ref.mean[q]
    assert sc.parts[q] == pytest.approx(float(np.sqrt((d ** 2).mean())) / r.ref.one_fly[q])
    with pytest.raises(ValueError):
        P.set_reading(P.ALL20)                                # all 20 need a rule


# ---------------------------------------------------------------------------
# part A's steps on planted tables

def _planted_errors(order_i=None, order_j=None, noise=0.0, seed=0):
    """Rows of a planted views table: every set's 'all' and halves on its own odors, each setting's value its rank in a
    planted order plus noise (the same on every wiring), on every view."""
    import numpy as np
    rng = np.random.default_rng(seed)
    base = {n: float(i) for i, n in enumerate(P.SETTINGS)}
    orders = dict(k=base, i=order_i or base, j=order_j or base)
    rows = []
    for s in P.PRIMARY_SETS:
        for half in [P.HALF_ALL] + [P.sub_name(h) for h in P.set_halves(s)]:
            eps = {n: rng.normal(0, noise) for n in P.SETTINGS}
            for n in P.SETTINGS:
                for w in P.T_WIRINGS:
                    v = orders[s][n] + eps[n]
                    rows.append(dict(name=n, wiring=w, set=s, odors=P.OWN, half=half, strength=v, sharing=v,
                                     breadth=v, all=v))
    return pd.DataFrame(rows)


def test_value_tables_and_consistency():
    err = _planted_errors()
    tabs = P.value_tables(err)
    v = P.values(tabs, 'k', P.OWN, 'strength', P.HALF_ALL, ['family', 'E136:A1'])
    assert v['family'] == 0.0 and v['E136:A1'] == float(P.SETTINGS.index('E136:A1'))
    one = err[~((err.name == 'family') & (err.wiring == 'P3'))]
    assert pd.isna(P.values(P.value_tables(one), 'k', P.OWN, 'strength', P.HALF_ALL, ['family'])['family'])
    cons, summ = P.consistency_table(tabs, [(s, P.OWN) for s in P.PRIMARY_SETS])
    assert len(cons) == (10 + 35 + 10) * len(P.VIEWS) * len(P.SETTING_SETS)
    s9 = summ[summ.settings == P.NINE]
    assert s9['decided'].all() and (s9.loc[s9.set == 'i', 'n_splits'] == 35).all()


def test_draw_pairs():
    assert len(P.draw_pairs(20, 20)) == 400 and len(set(P.draw_pairs(20, 20))) == 400
    d = P.draw_pairs(20, 70)
    assert len(d) == P.MAX_DRAWS and len(set(d)) == P.MAX_DRAWS and d == P.draw_pairs(20, 70)   # seeded
    assert all(0 <= i < 20 and 0 <= j < 70 for i, j in d)


def _agree(tabs):
    rows = []
    for sn in (P.NINE, 'all'):
        names = list(P.SETTING_SETS[sn])
        for a, b in P.SET_PAIRS:
            for view in P.VIEWS:
                rec = P.agreement_row(P.values(tabs, a, P.OWN, view, P.HALF_ALL, names),
                                      P.values(tabs, b, P.OWN, view, P.HALF_ALL, names),
                                      P.halves_matrix(tabs, a, P.OWN, view, names),
                                      P.halves_matrix(tabs, b, P.OWN, view, names))
                rows.append(dict(settings=sn, kind='own', a=f'{a}/own', b=f'{b}/own', view=view, **rec))
    return pd.DataFrame(rows)


def test_agreement_and_outcomes_on_planted_orders():
    nine = list(P.SETTING_SETS[P.NINE])
    rev = {n: float(i) for i, n in enumerate(P.SETTINGS)}
    for i, n in enumerate(nine):                              # set j reverses the nine
        rev[n] = float(len(P.SETTINGS) + len(nine) - i)
    shuf = {n: float(i) for i, n in enumerate(P.SETTINGS)}
    perm = [nine[x] for x in (4, 0, 7, 2, 8, 1, 6, 3, 5)]   # an order unrelated to the six's
    for i, n in enumerate(perm):
        shuf[n] = float(100 + i)
    summ = pd.DataFrame([dict(set=s, odors=P.OWN, view=v, settings=P.NINE, decided=True) for s in P.PRIMARY_SETS
                         for v in P.VIEWS] + [dict(set=P.ALL20, odors=r, view=v, settings=P.NINE, decided=True)
                                              for r in P.ALL20_RULES for v in P.VIEWS])
    lad = pd.DataFrame([dict(ladder='dose', set=s, full=P.HALF_ALL, view='strength', cls='pushes', direction='up')
                        for s in P.PRIMARY_SETS] +
                       [dict(ladder='additive_term', set=s, full=P.HALF_ALL, view='strength', cls='pushes',
                             direction='down') for s in P.PRIMARY_SETS])
    # both found again
    ag = _agree(P.value_tables(_planted_errors(noise=0.05)))
    assert set(ag[ag.settings == P.NINE]['cls']) == {'agree'}
    c = P.part_a_classes(summ, ag, lad, dict(identity_passed=True, e137_passed=True))
    assert c['outcomes'][0] == 'a' and {'e', 'f'} <= set(c['outcomes']) and 'j' not in c['outcomes']
    # set j opposes: (d), (b) read as excluding it
    ag = _agree(P.value_tables(_planted_errors(order_j=rev, noise=0.05)))
    assert P._cls(ag, 'k/own', 'j/own', 'strength') == 'oppose'
    c = P.part_a_classes(summ, ag, lad, dict(identity_passed=False))
    assert c['outcomes'][0] == 'd' and c['literal_conditions'] == dict(a=False, b=True, c=False, d=True)
    assert 'j' in c['outcomes'] and 'e' not in c['outcomes']
    # set j unrelated: (b)
    ag = _agree(P.value_tables(_planted_errors(order_j=shuf, noise=0.05)))
    assert P._cls(ag, 'k/own', 'j/own', 'strength') == 'unrelated'
    assert P.part_a_classes(summ, ag, lad)['outcomes'][0] == 'b'
    # neither: (c)
    ag = _agree(P.value_tables(_planted_errors(order_i=shuf, order_j=shuf, noise=0.05)))
    assert P.part_a_classes(summ, ag, lad)['outcomes'][0] == 'c'


def test_ladders_and_picks_on_planted_values(monkeypatch):
    import numpy as np
    lad = P.LADDERS['dose']
    names = [s for s, _ in lad]
    rows = []
    for s in P.PRIMARY_SETS:
        for half in [P.HALF_ALL] + [P.sub_name(h) for h in P.set_halves(s)]:
            for i, n in enumerate(names + ['family'] + [x for x in P.SETTING_SETS[P.NINE] if x not in names]):
                v = (1.2 - 0.05 * i if n in names else 1.3 if n == 'family' else 1.25)
                for w in P.WIRINGS:
                    rows.append(dict(name=n, wiring=w, set=s, odors=P.OWN, half=half, strength=v + (
                        0.01 * P.WIRINGS.index(w) if n == 'family' else 0.0), sharing=v, breadth=v, all=v))
    err = pd.DataFrame(rows)
    tabs = P.value_tables(err)
    monkeypatch.setattr(P.E150, 'spread_as_scored', lambda r: 0.02)
    assert P.set_spread(tabs, err, 'i', 'strength') == pytest.approx(np.std(0.01 * np.arange(8), ddof=1))
    assert P.set_spread(tabs, err, 'i', 'sharing') is None and P.set_spread(tabs, err, 'k', 'all') == 0.02
    boot = P.halves_matrix(tabs, 'i', P.OWN, 'strength', names)
    c = P.E150.ladder_class(boot, P.values(tabs, 'i', P.OWN, 'strength', P.HALF_ALL, names).to_numpy(),
                            P.set_spread(tabs, err, 'i', 'strength'))
    assert c['cls'] == 'pushes' and c['direction'] == 'up'
    monkeypatch.setattr(P, '_class_as_scored', lambda: {'E141:D5.8_inhadd1000': dict(cls='holds')})
    tabs = P.value_tables(err[err.wiring.isin(P.T_WIRINGS)])
    pk = P.picks_table(tabs)
    x = pk[(pk['set'] == 'i') & (pk['view'] == 'strength') & (pk['at'] == 'j')].iloc[0]
    assert x['pick'] == 'E141:D5.8_inhadd1000' and x['regret'] == pytest.approx(0.0) and x['class_as_scored'] == 'holds'


def test_write_variants_on_a_planted_archive(tmp_path, monkeypatch):
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(P.DIRS, 'archive', tmp_path / 'a')
    runs = [(6, 'B', 'zero', 'P3'), (7, 'D1.8', 'f3', 'M2'), (7, 'G', 'f5', 'P4')]
    rows = []
    for step, s, fly, w in runs:
        tag = P.point_tag(s, fly, w)
        d = tmp_path / 'a' / f'step{step}' / s / 'validation2' / w / fly
        d.mkdir(parents=True)
        (d / f'{tag}_run.json').write_text(json.dumps(dict(
            tag=tag, model='C2', arm='A1', z=dict(aplpn=0.1), params=dict(fixed_thr=150.0, wKCKC_scale=149.0),
            params_off=dict(fixed_thr=150.0), pn_inhadd=1000.0, host='hal')))
        rows.append(dict(tag=tag, step=step, setting=s, input='validation2', fly=fly, wiring=w, fixed_thr=151.0,
                         rate_on=0.05, input_variant='zero' if fly == 'zero' else 'repro', host='viki', lane='viki',
                         time='t'))
    (tmp_path / 'r').mkdir()
    pd.DataFrame(rows).to_csv(tmp_path / 'r' / 'reads_viki_viki.csv', index=False)
    df = P.write_variants()
    assert len(df) == 3 and df.tag.is_unique and set(df.part) == {'step6', 'step7'}
    r = df.set_index('tag').loc['D1.8_validation2_f3_M2']
    assert r['fixed_thr'] == 151.0 and r['wKCKC_scale'] == 149.0 and r['off_fixed_thr'] == 150.0
    assert r['source'] == 'E141:D1.8_inhadd1000' and r['reading'] == 'read' and r['pn_inhadd'] == 1000.0
    assert df.set_index('tag').loc['B_validation2_zero_P3', 'reading'] == 'identity'
    pd.DataFrame(rows[:2]).to_csv(tmp_path / 'r' / 'reads_viki_viki.csv', index=False)
    with pytest.raises(ValueError, match='no row in the reads'):
        P.write_variants()
