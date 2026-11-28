"""Tests of experiments/E149_two_view_picks.py on planted values (no simulation; shared data only where marked)."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E149_two_view_picks as P

SHARED = Path('/mnt/tensor/Tom/claude_kc_remapping/results/E148_megamat_other_views/losses_picks.csv')


def _pick(cell, i, loss, steps, searched, read, fit_half, read_half):
    z = dict(aplpn=-1.0, kckc=1.0, inhadd=3.5, inhsc=0.1)
    return dict(name=f'{cell}e{i}', cell=cell, eval=i, loss=loss, z=z, factors={k: float(np.exp(v)) for k, v in z.items()},
                pn_kws=dict(pn_inhadd=1000.0, pn_inhsc=500.0), searched=list(searched), read=list(read),
                fit_half=fit_half, read_half=read_half, steps=list(steps), arm='A1')


S, T = list(P.S_WIRINGS), list(P.T_WIRINGS)
LOCK = dict(picks=[_pick('A1', 46, 'L1', (1, 2), S, T, 'a', 'b'), _pick('X', 21, 'L1', (1, 2), T, S, 'b', 'a'),
                   _pick('F', 86, 'L1', (1, 2), S, T, 'b', 'a'), _pick('W', 24, 'L1', (1, 2), T, S, 'a', 'b'),
                   _pick('F', 116, 'L0', (2,), S, T, 'b', 'a'),
                   _pick('A1', 45, 'L0_stopped', (3,), S, T, 'a', 'b'), _pick('X', 14, 'L0_stopped', (3,), T, S, 'b', 'a'),
                   _pick('F', 80, 'L0_stopped', (3,), S, T, 'b', 'a'), _pick('W', 15, 'L0_stopped', (3,), T, S, 'a', 'b')])


def test_tags_round_trip():
    assert P.point_tag('Xe21', 'megamat', 'real') == 'Xe21_megamat_real'
    assert P.parse_tag('A1e46_validation2_P3') == ('A1e46', 'validation2', 'P3')
    assert P.parse_tag('Fe116_extended_M1') == ('Fe116', 'extended', 'M1')
    assert P.parse_pick('We24') == ('W', 24)
    for bad in ('Ye1_megamat_real', 'Xe21_apl99_real', 'Xe21_megamat_Q1', 'X21_megamat_real'):
        with pytest.raises(ValueError):
            P.parse_tag(bad)


def test_planned_points():
    s1 = P.planned_points(1, lock=LOCK)
    assert len(s1) == 112 and len({p.tag for p in s1}) == 112
    assert [p.panel for p in s1[:16]] == ['megamat'] * 16
    assert [p.wiring for p in s1[:4]] == T and [p.wiring for p in s1[4:8]] == S   # A1 read on T, X on S
    assert [p.panel for p in s1[16:48]] == ['apl16'] * 32 and s1[-1].panel == 'mixtures'
    s2 = P.planned_points(2, lock=LOCK)
    assert len(s2) == 60 and [p.panel for p in s2[:32]] == ['extended'] * 32
    assert all(p.pick == 'Fe116' for p in s2[32:]) and [p.wiring for p in s2[32:36]] == T
    s3 = P.planned_points(3, cells=['A1', 'W'], lock=LOCK)
    assert len(s3) == 56 and {p.pick for p in s3} == {'A1e45', 'We15'}
    assert not {p.tag for p in s1} & {p.tag for p in s2} and not {p.tag for p in s3} & {p.tag for p in s1 + s2}
    pt = s1[0]
    assert (pt.cell, pt.eval, pt.half) == ('A1', 46, 'held') and s1[20].half is None
    ex = P.read_extra(pt, lock=LOCK)
    assert ex == dict(step=1, pick='A1e46', cell='A1', eval=46, loss='L1', searched='S', fit_half='a', read_half='b')
    assert P.read_extra(s1[20], lock=LOCK)['read_half'] is None
    assert P.point_step('Fe116_megamat_P3', lock=LOCK) == 2 and P.point_step('A1e46_extended_P3', lock=LOCK) == 2
    assert P.point_step('We15_apl16_real', lock=LOCK) == 3 and P.point_step('We24_apl16_real', lock=LOCK) == 1


def test_folders(tmp_path, monkeypatch):
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(P.DIRS, 'local', tmp_path / 'l')
    monkeypatch.setitem(P.DIRS, 'archive', tmp_path / 'a')
    d = P.run_dirs(P.Point(1, 'Xe21', 'megamat', 'real'))
    assert d[0] == tmp_path / 'l' / 'step1' / 'Xe21' / 'megamat' / 'real' and d[0].is_dir()
    assert d[1] == tmp_path / 'a' / 'step1' / 'Xe21' / 'megamat' / 'real' and not d[1].exists()
    e = P.extended_dir('Xe21', 'local', lock=LOCK)
    assert e.parent.name == 'B' and e.parent.parent == tmp_path / 'l' / 'step2' / 'Xe21' / 'extended'
    assert P.extended_dir('Xe21', 'archive', lock=LOCK).parts[-4:-2] == ('Xe21', 'extended')
    assert P.reads_table().empty
    pd.DataFrame([dict(tag='Xe21_megamat_real', rate_on=0.09)]).to_csv(tmp_path / 'r' / 'reads_h_h.csv', index=False)
    pd.DataFrame([dict(tag='Xe21_megamat_real', rate_on=0.1)]).to_csv(tmp_path / 'r' / 'reads_v_v.csv', index=False)
    assert len(P.reads_table()) == 1


def test_is_held():
    r = dict(rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2004, at_bound_thr=False,
             at_bound_apl='False')
    assert P.is_held(r)
    assert not P.is_held(dict(r, rate_off=0.19))
    assert not P.is_held(dict(r, at_bound_apl=True))
    assert not P.is_held(dict(r, frac_on_target=np.nan))


@pytest.mark.skipif(not SHARED.exists(), reason='the shared directory is not mounted')
def test_pick_table_from_the_saved_tables():
    t = P.pick_table()
    assert [p.eval for p in P.l1_picks(t)] == [46, 21, 86, 24]
    assert sorted(p.eval for p in t.values() if p.loss == 'L0_stopped') == [14, 15, 45, 80]
    assert t['Fe116'].loss == 'L0'
    x = t['Xe21']
    assert x.read == P.S_WIRINGS and x.read_half == 'a' and np.isclose(x.pn_kws['pn_inhadd'], 2272.5, atol=0.1)


def _picks():
    return P.picks(LOCK)


def test_pick_loader_leaves_out_unheld_and_counts():
    p = _picks()['Xe21']
    held = dict(rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2, at_bound_thr=False,
                at_bound_apl=False)
    rows = {P.point_tag('Xe21', 'megamat', w): dict(held) for w in S[:3]}
    rows[P.point_tag('Xe21', 'megamat', 'M1')] = dict(held, rate_off=0.15)            # unheld
    rows[P.point_tag('Xe21', 'apl16', 'P3')] = dict(held)
    seen = []
    load = P.pick_loader(p, rows, load=lambda q: seen.append(q.tag) or q.tag)
    pt = lambda panel, w: type('RP', (), dict(panel=panel, wiring=w))()
    assert load(pt('megamat', 'real')) == 'Xe21_megamat_real'
    assert load(pt('megamat', 'M1')) is None                       # unheld: left out
    assert load(pt('megamat', 'P3')) is None                       # not a read wiring of X's megamat reads
    assert load(pt('apl16', 'P3')) == 'Xe21_apl16_P3' and load(pt('apl16', 'P4')) is None
    assert P.megamat_held(p, rows) == (S[:3], ['M1'], [])


def test_class_rules():
    c = dict(complete=True, change=-0.20, se=0.04)
    assert P.sharing_transfers(c, 0.085) and not P.sharing_transfers(dict(c, change=-0.07), 0.085)
    assert not P.sharing_transfers(dict(c, se=0.11), 0.085) and P.sharing_transfers({}, 0.085) is None
    c1, c0 = dict(complete=True, change=-0.05, se=0.01), dict(complete=True, change=0.015, se=0.01)
    assert P.better_where_neither_chosen(c1, c0)
    assert not P.better_where_neither_chosen(c1, dict(c0, change=0.03))
    assert not P.better_where_neither_chosen(dict(c1, change=-0.01), c0)


def _rec(loss, read_half, fall, sh, holds, part, worse=()):
    return dict(loss=loss, read_half=read_half, realism_together=dict(flag='', each={}),
                classes=dict(fall_transfers=fall, sharing_transfers=sh, holds=holds, holds_part=part,
                             panel_worse=list(worse), better_where_neither_chosen=None))


def test_experiment_classes_and_outcomes():
    recs = {'A1e46': _rec('L1', 'b', True, True, True, True), 'We24': _rec('L1', 'b', True, True, True, True),
            'Xe21': _rec('L1', 'a', False, True, False, False, ['validation2/validation2/on']),
            'Fe86': _rec('L1', 'a', True, True, False, False, ['apl16/apl16/on']),
            'Fe116': _rec('L0', 'a', True, False, False, False)}
    ex = P.experiment_classes(recs)
    assert ex['n_picks'] == 4 and ex['holds'] == 2 and ex['hold_found_twice'] and ex['read_half']
    assert ex['outcomes'] == ['a', 'e'] and not ex['megamat_only_under_l1']
    recs['A1e46']['classes'].update(holds=False)
    ex = P.experiment_classes(recs)
    assert ex['outcomes'] == ['b', 'e']
    for k in ('A1e46', 'We24'):
        recs[k]['classes'].update(sharing_transfers=False)
    assert P.experiment_classes(recs)['outcomes'][0] == 'c'
    recs['A1e46']['classes'].update(sharing_transfers=True, fall_transfers=False)
    recs['We24']['classes'].update(sharing_transfers=True, fall_transfers=False)
    assert P.experiment_classes(recs)['outcomes'][0] == 'd'
    recs['Xe21']['realism_together'] = dict(flag='', each={'P3': 'rate_on'})
    assert 'f' in P.experiment_classes(recs)['outcomes']


def test_realism_together():
    apl = pd.DataFrame([dict(wiring=w, rate_on=0.068, rate_off=0.15, rate_rho_on=0.5, opk_on_tv=0.1, opk_off_tv=0.1,
                             realism_flag='') for w in P.WIRINGS])
    r = P.realism_together(apl)
    assert r['n'] == 8 and r['flag'] == '' and np.isclose(r['ratio'], 0.15 / 0.068)
    bad = apl.assign(rate_on=0.2)
    assert P.realism_together(bad)['flag']
    assert P.realism_together(pd.DataFrame())['flag'] is None


def test_silences_and_extended_readings(tmp_path, monkeypatch):
    assert P.silences(dict(low_class_on='further', low_class_off='about the same'))
    assert P.silences(dict(low_class_on='nearer', low_class_off='further'))
    assert not P.silences(dict(low_class_on='about the same', low_class_off='nearer'))
    assert P.silences(dict(low_class_on=np.nan)) is None
    monkeypatch.setitem(P.DIRS, 'local', tmp_path / 'l')
    monkeypatch.setitem(P.DIRS, 'archive', tmp_path / 'a')
    d = P.extended_dir('Xe21', 'archive', lock=LOCK)
    d.mkdir(parents=True)
    calls = []

    def fake(names, root_of=None, source='E139:beside', e102_rows=True):
        calls.append((list(names), source, e102_rows, [str(root_of(n, 'archive')) for n in names] if root_of else None))
        rows = [dict(variant=n, source=source, low_class_on='further' if n == 'Xe21' else 'about the same',
                     low_class_off='about the same', low_on=0.001) for n in names]
        return pd.DataFrame(rows), pd.DataFrame([dict(variant=n, wiring='P3') for n in names])
    ext, ext_w = P.extended_readings(lock=LOCK, readings=fake)
    assert calls[0][:3] == (['Xe21'], 'E149:step2', False) and calls[0][3] == [str(d.parent.parent)]
    assert calls[1][0] == ['B_inhadd1000', 'A1']
    assert ext.attrs['missing'] == ['A1e46', 'Fe86', 'We24']
    assert ext.set_index('variant').loc['Xe21', 'silences'] and not ext.set_index('variant').loc['A1', 'silences']
    recs = {'A1e46': _rec('L1', 'b', True, True, False, False), 'We24': _rec('L1', 'b', True, True, False, False),
            'Xe21': _rec('L1', 'a', True, True, False, False), 'Fe86': _rec('L1', 'a', True, True, False, False)}
    assert 'f' not in P.experiment_classes(recs)['outcomes']
    recs['Xe21']['low_concentration'] = dict(silences=True)
    assert 'f' in P.experiment_classes(recs)['outcomes']


def test_write_variants_on_a_planted_archive(tmp_path, monkeypatch):
    import json
    monkeypatch.setitem(P.DIRS, 'results', tmp_path / 'r')
    arch = tmp_path / 'arch'
    params = dict(fixed_thr=30.0, wAPLKC_scale=0.3, wKCAPL_scale=1e-4, wAPLPN_scale=0.27, wPNAPL_scale=2e-3,
                  wKCKC_scale=43.0)
    off = dict(params, wAPLKC_scale=0.0, wAPLPN_scale=0.0)
    z = dict(aplpn=-0.3, kckc=0.5, inhadd=4.3, inhsc=-0.6)

    def put(path, d):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(d))
    put(arch / 'identity/Xe21/identity_Xe21_P3_run.json',
        dict(tag='identity_Xe21_P3', pick='Xe21', cell='X', loss='L1', panel='megamat', wiring='P3', reading='identity',
             arm='A1', z=z, params=params, params_off=off, pn_inhadd=2272.5, pn_inhsc=406.4, host='hal', lane='hal'))
    put(arch / 'step1/Xe21/megamat/real/Xe21_megamat_real_run.json',
        dict(tag='Xe21_megamat_real', pick='Xe21', cell='X', loss='L1', step=1, panel='megamat', wiring='real',
             reading='read', arm='A1', z=z, params=params, params_off=off, pn_inhadd=2272.5, pn_inhsc=406.4))
    put(arch / 'step2/Xe21/extended/B/inhadd2272.46/real_point.json',
        dict(tag='Xe21_extended_real', variant='Xe21', arm='A1', wiring='real', z=z, params=params, params_off=off,
             pn_kws=dict(pn_inhadd=2272.5, pn_inhsc=406.4)))
    put(arch / 'step2/Xe21/extended/B/inhadd2272.46/P1_point.json',
        dict(tag='Xe21_extended_P1', variant='Xe21', arm='A1', wiring='P1', z=z, params=params, params_off=off,
             pn_kws=dict(pn_inhadd=2272.5, pn_inhsc=406.4)))
    pd.DataFrame([dict(tag='Xe21_megamat_real', rate_on=0.0915, rate_off=0.2, thr_factor=1.1, apl_factor=0.9)]).to_csv(
        P.results_dir() / 'reads_hal_hal.csv', index=False)
    df = P.write_variants(arch)
    assert len(df) == 4 and set(df.reading) == {'identity', 'read', 'extended'}
    x = df.set_index('tag')
    assert x.loc['Xe21_megamat_real', 'rate_on'] == 0.0915 and x.loc['Xe21_megamat_real', 'step'] == 1
    assert x.loc['real', 'panel'] == 'extended' and x.loc['real', 'pn_inhadd'] == 2272.5 and x.loc['real', 'step'] == 2
    assert x.loc['real', 'subdir'] == 'step2/Xe21/extended/B/inhadd2272.46'
    assert x.loc['identity_Xe21_P3', 'off_wAPLKC_scale'] == 0.0 and x.loc['identity_Xe21_P3', 'cell'] == 'X'
    assert (P.results_dir() / 'variants.csv').exists()
    assert not df.duplicated(['subdir', 'tag']).any()
