"""Tests of experiments/E150_heldout_panels_calyx.py on planted values (no simulation; shared data only where marked)."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E150_heldout_panels_calyx as P


def test_tags_round_trip():
    assert P.point_tag('family', 'validation2', 'f3', 'P3') == 'family_validation2_f3_P3'
    assert P.parse_tag('A1_mixtures_f8_M1') == ('A1', 'mixtures', 'f8', 'M1')
    assert P.parse_tag('family_mixtures_zero_P3') == ('family', 'mixtures', 'zero', 'P3')
    for bad in ('family_validation2_f6_P3', 'B_validation2_f0_P3', 'family_apl16_f0_P3', 'family_validation2_f0_Q'):
        with pytest.raises(ValueError):
            P.parse_tag(bad)


def test_planned_points(tmp_path, monkeypatch):
    monkeypatch.setitem(P.DIRS, 'results', tmp_path)
    s5 = P.planned_points(5)
    assert [(p.input, p.fly, p.wiring) for p in s5] == [('validation2', 'zero', 'P3'), ('mixtures', 'zero', 'P3')]
    s6 = P.planned_points(6)
    assert len(s6) == 180 and len({P.point_tag(p.setting, p.input, p.fly, p.wiring) for p in s6}) == 180
    assert [p.input for p in s6[:72]] == ['validation2'] * 72 and s6[72].input == 'mixtures'
    v = [p for p in s6 if p.input == 'validation2']
    assert sum(p.setting == 'family' for p in v) == 48 and sum(p.setting == 'A1' for p in v) == 24
    m = [p for p in s6 if p.input == 'mixtures']
    assert sum(p.setting == 'family' for p in m) == 72 and sum(p.setting == 'A1' for p in m) == 36
    assert s6[0].wiring == 'P3' and {p.wiring for p in s6 if p.setting == 'A1'} == set(P.T_WIRINGS)
    with pytest.raises(RuntimeError):
        P.planned_points(7)
    (tmp_path / 'part_a_classes.json').write_text(json.dumps(
        {'reads_calyx': {'kc_soma/validation2/on': {'strength': True}}}))
    s7 = P.planned_points(7)
    assert len(s7) == 48 and {p.setting for p in s7} == {'F1000', 'K1000'} and {p.input for p in s7} == {'validation2'}
    assert P.read_extra(s6[0]) == dict(step=6, setting='family', input='validation2', fly='f0', input_variant='repro')
    assert P.read_extra(s5[0])['input_variant'] == 'zero'


def test_folders_and_rows(tmp_path, monkeypatch):
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(P.DIRS, 'local', tmp_path / 'l')
    monkeypatch.setitem(P.DIRS, 'archive', tmp_path / 'a')
    d = P.run_dirs(6, 'A1', 'mixtures', 'P3', 'f2')
    assert d[0] == tmp_path / 'l' / 'step6' / 'A1' / 'mixtures' / 'P3' / 'f2' and d[0].is_dir()
    assert d[1] == tmp_path / 'a' / 'step6' / 'A1' / 'mixtures' / 'P3' / 'f2'
    assert P.reads_table().empty
    r = dict(rate_on=0.0504, frac_on_target=0.0504, rate_off=0.11, frac_off_target=0.1102, at_bound_thr=False,
             at_bound_apl=False)
    assert P.is_held(r) and not P.is_held(dict(r, rate_off=0.1)) and not P.is_held(dict(r, at_bound_thr='True'))
    assert set(P.SETS['inhadd1000']) <= set(P.SETTINGS) and len(P.SETTINGS) == 27 and len(P.SETS['inhadd1000']) == 9
    assert [s for s, _ in P.LADDERS['additive_term']][0] == 'family'


def test_lock_input_flies_section(tmp_path, monkeypatch):
    import sys
    import types
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(P.DIRS, 'local', tmp_path / 'l')
    monkeypatch.setitem(P.DIRS, 'archive', tmp_path / 'a')
    copy = tmp_path / 'E150_lock.json'
    copy.write_text(json.dumps(dict(experiment=P.EXPERIMENT, input_flies=None, revisions=[])))
    monkeypatch.setattr(P, 'LOCK_COPY', copy)
    fake = types.ModuleType('experiments.E150_input_flies')
    fake.lock_section = lambda: dict(validation2=dict(flies=['f0'], slope=1.1))
    monkeypatch.setitem(sys.modules, 'experiments.E150_input_flies', fake)
    lock = P.part_lock_input_flies()
    assert lock['input_flies']['validation2']['slope'] == 1.1 and len(lock['revisions']) == 1
    assert (tmp_path / 'r' / 'lock.json').read_bytes() == copy.read_bytes()
    assert P.part_lock_input_flies()['revisions'] == lock['revisions']          # kept as it is
    copy.write_text(json.dumps(dict(experiment=P.EXPERIMENT, input_flies=None, revisions=[])))
    (tmp_path / 'r' / 'reads_hal_hal.csv').write_text('tag\nfamily_validation2_f0_P3\n')
    with pytest.raises(PermissionError):
        P.part_lock_input_flies()
    with pytest.raises(PermissionError):                                      # not committed
        P.require_lock('B', copy=copy, shared=tmp_path / 'r' / 'lock.json')
