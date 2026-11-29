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
