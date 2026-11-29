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
    import experiments                     # the package attribute too, in case the real module was imported earlier
    monkeypatch.setattr(experiments, 'E150_input_flies', fake, raising=False)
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


def test_decided_and_least():
    assert P.decided([0.9, 0.85, 0.6]) and not P.decided([0.9, 0.85, 0.4]) and not P.decided([0.7, 0.75, 0.9])
    r = list(np.linspace(0.3, 1.0, 200))
    assert P.least(r) == pytest.approx(np.percentile(r, 5)) and P.least([0.4, 0.9]) == 0.4


def test_agreement_and_ladder_classes():
    assert P.agreement_class(dict(median=0.7, share_above=0.97, share_below=0.03)) == 'agree'
    assert P.agreement_class(dict(median=-0.6, share_above=0.02, share_below=0.98)) == 'oppose'
    assert P.agreement_class(dict(median=0.7, share_above=0.9, share_below=0.1)) == 'unrelated'
    rng = np.random.default_rng(0)
    boot = np.column_stack([np.full(100, 1.0), np.full(100, 0.5), np.full(100, 0.9)]) + rng.normal(0, 0.01, (100, 3))
    c = P.ladder_class(boot, np.array([1.0, 0.5, 0.9]), 0.05)
    assert c['cls'] == 'places' and c['share_interior'] == 1.0
    c = P.ladder_class(boot[:, [1, 0, 2]], np.array([0.5, 1.0, 0.9]), 0.05)
    assert c['cls'] == 'pushes' and c['direction'] == 'down'
    assert P.ladder_class(boot, np.array([1.0, 0.98, 0.99]), 0.05)['cls'] == 'silent'


def _summ(decided_keys):
    rows = []
    for k in P.PANELS:
        for v in P.VIEWS:
            rows.append(dict(key=k, view=v, set='inhadd1000', n_splits=3, median=0.9, least=0.6,
                             decided=(k, v) in decided_keys))
    return pd.DataFrame(rows)


def test_part_a_classes_outcomes():
    v2s, cms = 'kc_soma/validation2/on|strength', 'kc_soma/cmix/on|all'
    summ = _summ({('kc_soma/validation2/on', 'strength'), ('kc_soma/cmix/on', 'all')})
    agree = pd.DataFrame([dict(set='inhadd1000', a=v2s, b=cms, median=0.7, share_above=0.99, share_below=0.01),
                          dict(set='inhadd1000', a=v2s, b='megamat/kc_soma/sharing', median=0.6, share_above=0.97,
                               share_below=0.03)])
    lad = pd.DataFrame([dict(ladder='additive_term', reading='megamat/pn_dendrite/strength', cls='pushes', direction='up'),
                        dict(ladder='additive_term', reading='megamat/pn_bouton/strength', cls='pushes', direction='up'),
                        dict(ladder='additive_term', reading='kc_soma/validation2/on|strength', cls='pushes',
                             direction='down'),
                        dict(ladder='additive_term', reading='kc_soma/apl16/on|strength', cls='pushes', direction='down')])
    check = pd.DataFrame([dict(key='kc_soma/cmix/on', passed=False), dict(key='kc_soma/validation2/on', passed=True)])
    c = P.part_a_classes(summ, agree, lad, check)
    assert c['reads_calyx']['kc_soma/validation2/on']['strength'] and c['agree'] == [[v2s, cms]]
    assert c['outcomes'] == ['a', 'e', 'f', 'i'] and c['megamat_sharing_agrees'] == [v2s]
    agree.loc[0, ['median', 'share_above', 'share_below']] = [-0.7, 0.0, 1.0]
    assert P.part_a_classes(summ, agree, lad, check)['outcomes'][0] == 'b'
    c = P.part_a_classes(_summ({('kc_soma/validation2/on', 'strength')}), agree.iloc[1:], lad, check)
    assert c['outcomes'][0] == 'c'
    assert P.part_a_classes(_summ({('kc_soma/cmix/on', 'all')}), agree.iloc[1:], lad, check)['outcomes'][0] == 'd'


def test_setting_values_mean_over_t():
    err = pd.DataFrame([dict(name='family', wiring=w, key='kc_soma/cmix/on', reading='all', strength=1.0 + i)
                        for i, w in enumerate(P.T_WIRINGS)] +
                       [dict(name='E136:A1', wiring='P3', key='kc_soma/cmix/on', reading='all', strength=0.5)])
    v = P.setting_values(err, 'kc_soma/cmix/on', 'all', 'strength', ['family', 'E136:A1'])
    assert v['family'] == pytest.approx(2.5) and np.isnan(v['E136:A1'])


def test_pair_index():
    assert P.pair_index(1000, 1000, ('resamples', 'resamples')) == [(k, k) for k in range(1000)]
    assert len(P.pair_index(20, 6, ('halves', 'halves'))) == 120
    pi = P.pair_index(20, 1000, ('halves', 'resamples'))
    assert len(pi) == P.N_BOOT and pi[21] == (1, 21) and len({i for i, _ in pi}) == 20
    assert P.pair_index(None, 20, ('none', 'halves')) == [(0, j) for j in range(20)]


def test_write_variants_on_a_planted_archive(tmp_path, monkeypatch):
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(P.DIRS, 'archive', tmp_path / 'a')
    runs = [(5, 'family', 'validation2', 'zero', 'P3'), (6, 'A1', 'mixtures', 'f6', 'P4'),
            (7, 'K1000', 'validation2', 'f2', 'M3')]
    rows = []
    for step, s, inp, fly, w in runs:
        tag = P.point_tag(s, inp, fly, w)
        d = tmp_path / 'a' / f'step{step}' / s / inp / w / fly
        d.mkdir(parents=True)
        (d / f'{tag}_run.json').write_text(json.dumps(dict(
            tag=tag, model='C2', arm='A1', z=dict(aplpn=0.1), params=dict(fixed_thr=150.0, wKCKC_scale=149.0),
            params_off=dict(fixed_thr=150.0), pn_inhadd=1017.3, host='hal')))
        rows.append(dict(tag=tag, step=step, setting=s, input=inp, fly=fly, wiring=w, fixed_thr=151.0, rate_on=0.05,
                         input_variant='zero' if fly == 'zero' else 'repro', host='viki', lane='viki', time='t'))
    (tmp_path / 'r').mkdir()
    pd.DataFrame(rows).to_csv(tmp_path / 'r' / 'reads_viki_viki.csv', index=False)
    df = P.write_variants()
    assert len(df) == 3 and df.tag.is_unique and set(df.part) == {'step5', 'step6', 'step7'}
    r = df.set_index('tag').loc['A1_mixtures_f6_P4']
    assert r['fixed_thr'] == 151.0 and r['wKCKC_scale'] == 149.0 and r['off_fixed_thr'] == 150.0
    assert r['pn_inhadd'] == 1017.3 and r['z_aplpn'] == 0.1 and r['reading'] == 'read' and r['host'] == 'viki'
    assert df.set_index('tag').loc['family_validation2_zero_P3', 'reading'] == 'identity'
    assert (tmp_path / 'r' / 'variants.csv').exists()
    pd.DataFrame(rows[:2]).to_csv(tmp_path / 'r' / 'reads_viki_viki.csv', index=False)
    with pytest.raises(ValueError, match='no row in the reads'):
        P.write_variants()
