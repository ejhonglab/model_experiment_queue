"""Tests of experiments/E151_validation2_other_flies.py on planted values (no simulation, no shared data)."""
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
