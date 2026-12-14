"""Tests of experiments/E181_descriptions.py (E181's descriptions beside the classes, notes/E181_rulings.md, edit 5) on
planted values: the module stays outside E181's code state; the score's tables read back; the own change on the
held-out readings and on megamat; the hold's factors against the base's; E84's late-over-early ratio and its three
words; the price with eight wirings and on T only; every kind of near-tie; the fall and its form by E179's tables or
E175's model_fall; the refusals of a classes.json under another lock or rulings, and classes.json left byte for byte
by the part. No model is built or run."""
import contextlib
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E175_flies_pulse_stages as P
from experiments import E181_bound_and_depletion_terms as X
from experiments import E181_descriptions as Dd

W8 = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
T4 = ('P3', 'P4', 'M2', 'M3')
S4 = ('real', 'P1', 'P2', 'M1')
STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
REFS = {'flies': {'family': 'E175:family@record', 'fitted': 'E175:fitted@record',
                  'fitted-dep0.01': 'E177:fitted-dep0.01@record', 'BK-a3141-g1': 'E178:BK-a3141-g1@record'},
        'half': {'family': 'family', 'fitted': 'A1', 'fitted-dep0.01': 'E177:fitted-dep0.01-p05@record',
                 'BK-a3141-g1': 'BK_a3141_g1'}}


def _F():
    from experiments import E136_stage_population_fit as F
    return F


def _vals(stage, soma=1.0, ws=W8):
    return {w: dict(stage=stage, downstream=stage, pn_dendrite=0.9, pn_bouton=1.0, kc_claw=0.95, kc_soma=soma)
            for w in ws}


# ---------------------------------------------------------------------------
# the module and the score's tables

def test_module_is_outside_e181s_code_state():
    assert Dd.SCRIPT not in X.CODE_FILES and not any('descriptions' in f for f in X.CODE_FILES)
    assert Dd.SCRIPT == 'experiments/E181_descriptions.py' and Dd.EXPERIMENT == X.EXPERIMENT
    # the lock names the descriptions beside, with the tables this module writes
    for k in ('holds', 'tnt_ratio', 'megamat_views'):
        assert Dd.TABLES[k] in X.DESCRIPTIONS_TEXT
    assert 'E181_bound_and_depletion_terms --external-only' in Dd.E179_COMMAND


def test_megamat_and_panels_from_the_score_tables():
    F = _F()
    rows = []
    for n, s in (('E181:fitted-ceil3@record', 1.0), ('E175:fitted@record', 1.01)):
        for half in ('held', 'all'):
            rows += [dict(pulse='flies', name=n, half=half, views='measure', wiring=w, stage=s, downstream=s,
                          pn_dendrite=0.9, pn_bouton=1.1, kc_claw=0.95, kc_soma=0.98) for w in T4]
            rows.append(dict(pulse='flies', name=n, half=half, views='measure', wiring='common', stage=9.0))
        rows += [dict(pulse='flies', name=n, half='held', views='all', wiring=w, stage=7.0) for w in T4]
    rows.append(dict(pulse='half', name='A1', half='held', views='measure', wiring='P3', stage=0.93))
    mega = Dd.megamat_from_table(pd.DataFrame(rows), 'flies', STAGES, W8)
    assert set(mega) == {'E181:fitted-ceil3@record', 'E175:fitted@record'}
    assert set(mega['E175:fitted@record']) == set(T4) and mega['E175:fitted@record']['P3']['stage'] == 1.01
    assert mega['E181:fitted-ceil3@record']['M3']['kc_soma'] == 0.98
    half = Dd.megamat_from_table(pd.DataFrame(rows), 'half', STAGES, W8)
    assert list(half) == ['A1'] and half['A1']['P3']['stage'] == 0.93 and np.isnan(half['A1']['P3']['kc_soma'])
    assert Dd.megamat_from_table(pd.DataFrame(), 'flies', STAGES, W8) == {}
    prow = [dict(pulse='flies', views_kind=vk, arm='E175:fitted@record', input='validation2', stage='kc_soma',
                 panel='validation2', condition='on', wiring=w, error=e) for vk, e in (('measure', 1.1), ('all', 2.0))
            for w in W8]
    prow += [dict(pulse='flies', views_kind='measure', arm='E175:fitted@record', input='validation2', stage='kc_soma',
                  panel='validation2', condition='on', wiring='mean', error=5.0)]
    pv = Dd.panels_from_table(F, pd.DataFrame(prow), 'flies')
    assert pv['E175:fitted@record'][('validation2', 'validation2', 'on')] == {w: 1.1 for w in W8}
    assert pv['E175:fitted@record'][('apl16', 'apl16', 'on')] == {}
    assert Dd.panels_from_table(F, pd.DataFrame(prow), 'half') == {}


def test_require_classes(tmp_path):
    lock, rul = dict(sha256='L'), dict(sha256='R')
    p = tmp_path / 'classes.json'
    with pytest.raises(PermissionError):
        Dd.require_classes(lock, rul, p)
    p.write_text(json.dumps(dict(lock_sha256='X', rulings_sha256='R')))
    with pytest.raises(PermissionError):
        Dd.require_classes(lock, rul, p)
    p.write_text(json.dumps(dict(lock_sha256='L', rulings_sha256='X')))
    with pytest.raises(PermissionError):
        Dd.require_classes(lock, rul, p)
    p.write_text(json.dumps(dict(lock_sha256='L', rulings_sha256='R', x=1)))
    c, raw = Dd.require_classes(lock, rul, p)
    assert c['x'] == 1 and raw == p.read_bytes()


# ---------------------------------------------------------------------------
# the own change

def _pv(v, ws=W8):
    return {('validation2', 'validation2', 'on'): {w: v for w in ws}, ('mixtures', 'cmix', 'on'): {w: v for w in ws},
            ('apl16', 'apl16', 'on'): {w: v for w in ws}, ('apl16', 'apl16', 'off'): {w: v for w in ws}}


def test_own_change_readings():
    F = _F()
    sp = {k: 0.02 for k in ('validation2/validation2/on', 'mixtures/cmix/on', 'apl16/apl16/on')}
    sp['apl16/apl16/off'] = None    # a NaN as classes.json writes it
    classes = dict(refs=REFS, spreads=dict(flies=sp))
    pv = {'E178:BK-a3141-g1@record': _pv(1.0), 'E181:BK-a3141-g1-dep0.01@record': _pv(0.9),
          'E181:BK-a3141-g1-ceil3@record': _pv(1.1), 'E181:BK-a3141-g1-a500t@record': _pv(1.01),
          'E181:BK-a3141-g1-dep0.03@record': _pv(0.9, ws=T4),
          'E177:fitted-dep0.01@record': _pv(1.0), 'E181:fitted-dep0.01-ceil3@record': _pv(0.9)}
    rec = Dd.own_changes(F, classes, pv)
    assert set(rec) == set(X.ARM_NAMES)
    r = rec['BK-a3141-g1-dep0.01']
    assert r['base'] == 'BK-a3141-g1' and r['base_name'] == 'E178:BK-a3141-g1@record'
    assert r['readings']['validation2/validation2/on']['reading'] == 'nearer'
    assert r['readings']['validation2/validation2/on']['n_under'] == 8
    assert rec['BK-a3141-g1-ceil3']['readings']['mixtures/cmix/on']['reading'] == 'further'
    assert rec['BK-a3141-g1-a500t']['readings']['apl16/apl16/on']['reading'] == 'within'
    # a panel on T alone, and an arm or a base without reads: not read
    assert rec['BK-a3141-g1-dep0.03']['readings']['apl16/apl16/on']['reading'] == P.NOT_READ
    assert rec['fitted-ceil3']['readings']['apl16/apl16/on']['status'] == P.NOT_READ
    # the arms of a bound with the depletion at 0.01 against E177's fitted-dep0.01
    assert rec['fitted-dep0.01-ceil3']['base'] == 'fitted-dep0.01'
    assert rec['fitted-dep0.01-ceil3']['readings']['validation2/validation2/on']['reading'] == 'nearer'
    # with no spread (null in classes.json) a worse value is not 'further'
    assert rec['BK-a3141-g1-ceil3']['readings']['apl16/apl16/off']['reading'] == 'within'
    rows = Dd.own_change_rows(rec)
    assert len(rows) == 4 * len(X.ARM_NAMES)
    x = [r for r in rows if r['arm'] == 'BK-a3141-g1-dep0.01' and r['reading_of'] == 'validation2/validation2/on'][0]
    assert x['reading'] == 'nearer' and abs(x['change'] + 0.1) < 1e-12 and x['base'] == 'BK-a3141-g1'


def test_own_megamat_at_both_pulses():
    F = _F()
    sp = dict(stage=0.03, pn_dendrite=0.05, pn_bouton=0.05, kc_claw=0.05, kc_soma=0.06)
    classes = dict(refs=REFS, spreads=dict(flies=sp, half=sp), step3=dict(arms=['fitted-dep0.01-ceil3']))
    mega = {'E181:fitted-ceil3@record': _vals(0.95, ws=T4), 'E175:fitted@record': _vals(1.009),
            'E181:BK-a3141-g1-dep0.01@record': _vals(1.0, ws=T4)}
    rec = Dd.own_megamat(F, classes, mega, 'flies', X.ARM_NAMES, STAGES)
    r = rec['fitted-ceil3']
    assert r['status'] == 'read' and r['base'] == 'fitted' and abs(r['stage']['change'] + 0.059) < 1e-12
    assert r['stage']['improves'] and r['kc_soma']['change'] == 0.0
    assert rec['BK-a3141-g1-dep0.01']['status'] == P.NOT_READ    # the cell's values not on hand
    assert rec['fitted-dep0.02']['status'] == P.NOT_READ
    halves = Dd.half_arms(classes)
    assert halves == ['fitted-dep0.01-ceil3-p05']
    mh = {'E181:fitted-dep0.01-ceil3-p05@record': _vals(0.90, ws=W8), 'E177:fitted-dep0.01-p05@record': _vals(0.929)}
    rh = Dd.own_megamat(F, classes, mh, 'half', halves, STAGES)['fitted-dep0.01-ceil3-p05']
    assert rh['status'] == 'read' and rh['base_name'] == 'E177:fitted-dep0.01-p05@record'
    assert abs(rh['stage']['change'] + 0.029) < 1e-12
    rows = Dd.own_megamat_rows(dict(flies=rec, half={'fitted-dep0.01-ceil3-p05': rh}), STAGES)
    assert len([x for x in rows if x['arm'] == 'fitted-ceil3']) == 5
    assert [x['status'] for x in rows if x['arm'] == 'fitted-dep0.02'] == [P.NOT_READ]
    assert {x['pulse'] for x in rows} == {'flies', 'half'}


# ---------------------------------------------------------------------------
# the hold's factors

def _hold(arm, panel, wiring, thr, apl, pulse=None, col='arm'):
    r = {col: arm, 'panel': panel, 'wiring': wiring, 'thr_factor': thr, 'apl_factor': apl}
    if pulse is not None:
        r['pulse'] = pulse
    return r


def test_hold_rows_ratios_and_not_on_hand():
    reads = pd.DataFrame([_hold('fitted-ceil3', 'megamat', 'P3', 1.2, 0.5, 3.0),
                          _hold('fitted-ceil3', 'apl16', 'P3', 1.1, 0.4, 2.0),
                          _hold('fitted-dep0.01-a500t', 'megamat', 'P4', 0.9, 2.0, 3.0),
                          _hold('BK-a3141-g1-dep0.01', 'megamat', 'M2', 1.0, 1.0, 3.0),
                          _hold('fitted-dep0.01-ceil3-p05', 'megamat', 'P3', 1.5, 0.3, 0.5),
                          _hold('BK-a3141-g1-ceil3-p05', 'megamat', 'real', 1.0, 1.0, 0.5)])
    bases = {('flies', 'fitted'): (pd.DataFrame([_hold('fitted', 'megamat', 'P3', 1.0, 0.25, 3.0),
                                                 _hold('fitted', 'megamat', 'P3', 9.0, 9.0, 0.5),
                                                 _hold('fitted', 'apl16', 'P3', 1.1, 0.5, 2.0)]), "E175's"),
             ('flies', 'fitted-dep0.01'): (pd.DataFrame([_hold('fitted-dep0.01', 'megamat', 'P4', 0.9, 1.0, 3.0)]),
                                           "E177's"),
             ('half', 'fitted-dep0.01'): (pd.DataFrame([_hold('fitted-dep0.01-p05', 'megamat', 'P3', 1.0, 0.6,
                                                              0.5)]), "E177's p05"),
             ('half', 'BK-a3141-g1'): (pd.DataFrame([_hold('BK_a3141_g1', 'megamat', 'P3', 1.0, 1.0,
                                                           col='variant')]), "E174's")}
    t = Dd.hold_rows(reads, bases).set_index(['arm', 'panel', 'wiring'])
    r = t.loc[('fitted-ceil3', 'megamat', 'P3')]
    assert r.pulse == 'flies' and r.base == 'fitted' and r.base_source == "E175's"
    assert r.thr_ratio == 1.2 and r.apl_ratio == 2.0         # the base's at the flies' pulse, not its 0.5 s row
    assert t.loc[('fitted-ceil3', 'apl16', 'P3')].apl_ratio == 0.8
    r = t.loc[('fitted-dep0.01-a500t', 'megamat', 'P4')]
    assert r.base == 'fitted-dep0.01' and r.thr_ratio == 1.0 and r.apl_ratio == 2.0
    # no table of the cell's reads at the flies' pulses: not on hand
    r = t.loc[('BK-a3141-g1-dep0.01', 'megamat', 'M2')]
    assert r.base_source == Dd.NOT_ON_HAND and np.isnan(r.thr_ratio) and np.isnan(r.base_apl_factor)
    r = t.loc[('fitted-dep0.01-ceil3-p05', 'megamat', 'P3')]
    assert r.pulse == 'half' and r.base == 'fitted-dep0.01' and r.apl_ratio == 0.5
    # E174's table records no pulse; its row of another wiring is not this read's
    assert t.loc[('BK-a3141-g1-ceil3-p05', 'megamat', 'real')].base_source == Dd.NOT_ON_HAND
    assert Dd.hold_rows(pd.DataFrame(columns=['tag']), bases).empty


def test_base_hold_sources():
    assert Dd.BASE_HOLD_SOURCES[('half', 'BK-a3141-g1')] == ('E174_pn_gain_ladder', 'variant', 'BK_a3141_g1')
    assert Dd.BASE_HOLD_SOURCES[('half', 'fitted')][2] == 'A1'
    assert Dd.BASE_HOLD_SOURCES[('half', 'fitted-dep0.01')][2] == 'fitted-dep0.01-p05'
    assert {b for _, b in Dd.BASE_HOLD_SOURCES} == set(Dd.OWN_BASES)


# ---------------------------------------------------------------------------
# E84's late-over-early ratio

FLIES_TNT = dict(value=1.07, lo=0.94, hi=1.23, rise=1.29, decay=20.7)


def _tnt(arm, v, ws=T4):
    return [dict(arm=arm, wiring=w, status='read', ratio=v, ratio_resp=v) for w in ws]


def test_tnt_records_three_words():
    rows = pd.DataFrame(_tnt('fitted', 1.40, W8) + _tnt('fitted-ceil3', 1.50) + _tnt('fitted-dep0.01', 1.00, W8)
                        + _tnt('fitted-dep0.01-ceil3', 1.50) + _tnt('BK-a3141-g1', 1.30, W8)
                        + _tnt('BK-a3141-g1-ceil3', 1.00)
                        + [dict(arm='fitted-a500t', wiring='P3', status='not read: the run is not on hand')])
    rec = Dd.tnt_records(rows, X.ARM_NAMES, FLIES_TNT, T4)
    a = rec['arms']
    assert a['BK-a3141-g1-ceil3']['words'] == 'inside' and a['BK-a3141-g1-ceil3']['base'] == 'BK-a3141-g1'
    assert a['fitted-ceil3']['words'] == 'outside, as its base is'
    assert a['fitted-dep0.01-ceil3']['words'] == 'outside, where its base is inside'
    assert abs(a['fitted-ceil3']['change'] - 0.10) < 1e-12 and a['fitted-ceil3']['status'] == 'read'
    assert a['fitted-a500t']['status'] == P.NOT_READ and 'words' not in a['fitted-a500t']
    assert rec['bases']['fitted']['outside'] and not rec['bases']['fitted-dep0.01']['outside']
    assert set(rec['bases']) == set(Dd.OWN_BASES)


class _Run:
    def __init__(self, resp):
        self.conditions = {c: dict(responses=resp) for c in ('on', 'off')}


def test_tnt_rows_from_saved_runs(monkeypatch, tmp_path):
    from experiments import E180_building_inhibition as E180
    resp = pd.DataFrame(np.array([[1.0, 0.0], [1.0, 1.0]]))
    spikes = {'on': pd.DataFrame(dict(kc=[0, 1, 1], odor=[0, 0, 1], time_s=[0.1, 0.5, 5.0])),
              'off': pd.DataFrame(dict(kc=[0, 0, 1, 1], odor=[0, 0, 0, 1], time_s=[0.1, 4.5, 6.0, 5.0]))}
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: None if 'M3' in tag else _Run(resp))
    monkeypatch.setattr(P, 'load_spike_times', lambda tag, dirs=None: spikes)
    names = {'fitted-ceil3': [tmp_path], 'fitted': [tmp_path]}
    have = {'fitted-ceil3_apl16_P3', 'fitted-ceil3_apl16_M3', 'fitted_apl16_P3', 'fitted_megamat_P4'}
    t = Dd.tnt_rows(names, have, FLIES_TNT, W8, log=lambda *a: None)
    assert len(t) == 3 and set(t.tag) == {'fitted-ceil3_apl16_P3', 'fitted-ceil3_apl16_M3', 'fitted_apl16_P3'}
    r = t.set_index('tag').loc['fitted-ceil3_apl16_P3']
    rr = {c: resp for c in ('on', 'off')}
    assert r.status == 'read' and r.ratio == E180.tnt_ratio(rr, spikes, 1.29, 20.7)
    assert r.ratio_resp == E180.tnt_ratio(rr, spikes, 1.29, 20.7, 'resp')
    assert t.set_index('tag').loc['fitted-ceil3_apl16_M3'].status.startswith('not read')
    # E84's table not on hand: nothing is read
    assert Dd.tnt_rows(names, have, None, W8, log=lambda *a: None).empty


def test_tnt_names_are_the_arms_and_their_bases(monkeypatch, tmp_path):
    monkeypatch.setattr(X, 'read_dirs', lambda archive=True: [tmp_path / 'e181'])
    monkeypatch.setattr(X, 'source_dirs', lambda e: [tmp_path / e])
    n = Dd.tnt_names()
    assert set(n) == set(X.ARM_NAMES) | set(Dd.OWN_BASES)
    assert n['fitted-dep0.01'] == [tmp_path / 'E177_bouton_depletion_pulses']
    assert n['BK-a3141-g1'] == [tmp_path / 'E178_additive_term_pulses'] and n['fitted-ceil3'] == [tmp_path / 'e181']


# ---------------------------------------------------------------------------
# the price on the APL effect

def _parts(v, ws=W8):
    from experiments import E139_normalization_ladder as E139
    return {w: {f'{t}_pattern': v for t in E139.PRICE_TARGETS} for w in ws}


def test_prices_on_the_eight_and_on_t_only():
    from experiments import E139_normalization_ladder as E139
    parts = {'fam': _parts(0.10), 'E181:fitted-ceil3@record': _parts(0.11, T4),
             'E181:BK-a3141-g1-dep0.01@record': _parts(0.101), 'E175:fitted@record': _parts(0.12),
             'E181:fitted-a500t@record': _parts(0.2, ('P3',))}
    names = {'fitted-ceil3': 'E181:fitted-ceil3@record', 'BK-a3141-g1-dep0.01': 'E181:BK-a3141-g1-dep0.01@record',
             'fitted': 'E175:fitted@record', 'fitted-a500t': 'E181:fitted-a500t@record',
             'fitted-dep0.02': 'E181:fitted-dep0.02@record'}
    rec = Dd.prices(parts, names, 'fam', W8, T4)
    r = rec['BK-a3141-g1-dep0.01']
    assert r['on'] == 'the eight wirings' and r['complete'] and not r['price']
    assert r == dict(E139.price_of(parts, 'E181:BK-a3141-g1-dep0.01@record', 'fam'), on='the eight wirings',
                     name='E181:BK-a3141-g1-dep0.01@record', status='read')
    assert rec['fitted']['price'] and abs(rec['fitted']['price_value'] - 0.02) < 1e-12
    r = rec['fitted-ceil3']
    assert r['on'] == 'on T only' and r['price'] and abs(r['price_value'] - 0.01) < 1e-12
    assert abs(r['by_target'][E139.PRICE_TARGETS[0]]['change_T'] - 0.01) < 1e-12
    assert r['by_target'][E139.PRICE_TARGETS[0]]['family_T'] == 0.10
    assert rec['fitted-a500t']['status'] == P.NOT_READ and rec['fitted-dep0.02']['status'] == P.NOT_READ
    # nulls in classes.json's parts read as NaN
    classes = dict(apl_effect=dict(flies={'fam': {'P3': {'z8_pattern': None, 'n_pairs': 120}}}))
    assert np.isnan(Dd._parts_of(classes, 'flies')['fam']['P3']['z8_pattern'])
    pn = Dd.price_names(dict(refs=REFS, step3=dict(arms=['fitted-ceil3'])), 'half')
    assert pn == {'fitted-ceil3-p05': 'E181:fitted-ceil3-p05@record', 'fitted': 'A1',
                  'fitted-dep0.01': 'E177:fitted-dep0.01-p05@record', 'BK-a3141-g1': 'BK_a3141_g1'}
    assert len(Dd.price_names(dict(refs=REFS), 'flies')) == len(X.ARM_NAMES) + 3


# ---------------------------------------------------------------------------
# megamat on each view

def test_view_names_are_the_references_and_the_arms_on_eight():
    classes = dict(refs=REFS, step3=dict(arms=['fitted-ceil3']))
    mega = {'E181:fitted-ceil3@record': _vals(1.0), 'E181:fitted-a500t@record': _vals(1.0, ws=T4),
            'E181:fitted-ceil3-p05@record': _vals(1.0)}
    n = Dd.view_names(classes, mega, 'flies', W8)
    assert n == dict(REFS['flies'], **{'fitted-ceil3': 'E181:fitted-ceil3@record'})
    assert Dd.view_names(classes, mega, 'half', W8) == dict(REFS['half'], **{
        'fitted-ceil3-p05': 'E181:fitted-ceil3-p05@record'})


def test_megamat_views_rows(monkeypatch):
    from experiments import E174_pn_gain_ladder as L
    seen = []

    def fake(F, name, stages, half):
        seen.append((name, half))
        return [] if name == 'A1' else [dict(variant=name, half='held', stage='kc_soma', wiring='P3', error=1.0)]

    monkeypatch.setattr(L, 'megamat_view_rows', fake)
    t = Dd.megamat_views(None, {'flies': {'fitted': 'E175:fitted@record'}, 'half': {'fitted': 'A1'}}, STAGES,
                         log=lambda *a: None)
    assert seen == [('E175:fitted@record', 'held'), ('A1', 'held')]
    assert len(t) == 1 and t.iloc[0].pulse == 'flies' and t.iloc[0].arm == 'fitted'


# ---------------------------------------------------------------------------
# the near-ties

def _carry(n_up, n_down, near):
    mv = dict(n_up=n_up, n_down=n_down)
    return dict(status='read', stage=mv, apl16_on=dict(n_up=0, n_down=0), near_tie=near)


def test_every_kind_of_near_tie():
    flies = {
        'fitted-ceil3': dict(status='read', e139=dict(status='read', cls='does not improve', cls_without_bar='holds'),
                             adds=dict(status='read', adds=False, near_tie=True, under_bar=True, beyond_se=False),
                             free=dict(free=True), free_8=dict(free=False), free_near_tie=True,
                             bounds_late=dict(bounds=True, near_tie=True, n_wirings_bound=2),
                             bounds_late_8=dict(bounds=False), bounds_late_near_tie=True),
        'fitted-a500t': dict(status='read', e139=dict(status='read', cls='holds', cls_without_bar='holds'),
                             adds=dict(near_tie=False), free=dict(free=True), free_near_tie=False,
                             bounds_late=dict(bounds=True, near_tie=False, n_wirings_bound=4)),
        'fitted-dep0.02': dict(status=P.NOT_READ)}
    half = {'fitted-ceil3-p05': dict(status='read', e139=dict(status='read', cls='does not improve',
                                                              cls_without_bar='megamat only'))}
    classes = dict(classes=dict(flies=flies, half=half),
                   carries=dict(_carry(5, 0, ['stage']), on_T=_carry(0, 3, ['stage'])),
                   step2=dict(named=True, arms=['a', 'b'], named_by_fit=['a', 'c'], named_by_all=['a', 'b'],
                              order_near_tie=True))
    ties = Dd.near_ties(classes)
    assert {t['code'] for t in ties} == set(Dd.NEAR_TIE_CODES)
    by = {(t['code'], t['pulse'], str(t.get('on'))): t for t in ties}
    t = by[('bar', 'flies', 'None')]
    assert t['arm'] == 'fitted-ceil3' and t['readings'] == {'with the bar': 'does not improve',
                                                            'without the bar': 'holds'}
    assert by[('bar', 'half', 'None')]['arm'] == 'fitted-ceil3-p05'
    assert list(by[('adds', 'flies', 'None')]['readings'].values()) == [True, False]
    assert by[('free_T_eight', 'flies', 'None')]['readings'] == {'on T': True, 'on the eight': False}
    assert by[('bounds_late_T_eight', 'flies', 'None')]['readings'] == {'on T': True, 'on the eight': False}
    t = by[('bounds_late_count', 'flies', 'None')]
    assert t['readings'] == {'the class': True, '3 of T bound': False} and t['n_wirings_bound'] == 2
    t = by[('carries', 'flies', 'the eight wirings')]
    assert t['arm'] == 'fitted-dep0.01-r0.2' and t['readings'] == {'count': 5, 'need': 6}
    assert by[('carries', 'flies', 'T')]['readings'] == {'count': 3, 'need': 3}
    t = by[('step2_order', 'flies', 'None')]
    assert t['arm'] == ['b', 'c'] and t['readings'] == dict(held=['a', 'b'], fit=['a', 'c'], all=['a', 'b'])
    assert len(ties) == 9
    # none in a record without them, and none from a time course not read
    assert Dd.near_ties(dict(classes=dict(flies={'fitted-a500t': flies['fitted-a500t']}),
                             carries=dict(status=P.NOT_READ, near_tie=['stage'], on_T=dict(status=P.NOT_READ)),
                             step2=dict(order_near_tie=False))) == []


# ---------------------------------------------------------------------------
# the fall and its form

def test_e179_state(monkeypatch, tmp_path):
    from experiments import E179_fall_form as E179m

    def refuse():
        raise PermissionError('E179_lock.json is not committed')

    monkeypatch.setattr(E179m, '_gate', refuse)
    st = Dd.e179_state()
    assert not st['admits'] and not st['current'] and 'E179_lock.json is not committed' in st['reason']
    monkeypatch.setattr(E179m, '_gate', lambda: ({}, {}, {}))
    rows = pd.DataFrame(dict(tag=['fitted-ceil3_megamat_P3', 'fitted-ceil3_megamat_P4'], arm=['fitted-ceil3'] * 2,
                             wiring=['P3', 'P4']))
    monkeypatch.setattr(E179m, 'external_arm_reads', lambda e: rows if e == X.EXPERIMENT else None)
    ip, fp = tmp_path / 'models_index_E181.csv', tmp_path / 'models_fall_E181.csv'
    monkeypatch.setattr(Dd, 'e179_tables', lambda: (ip, fp))
    st = Dd.e179_state()
    assert st['admits'] and not st['current'] and st['n_in_tables'] == 0 and Dd.E179_COMMAND in st['reason']
    pd.DataFrame(dict(tag=['fitted-ceil3_megamat_P3'])).to_csv(ip, index=False)
    pd.DataFrame(dict(tag=['fitted-ceil3_megamat_P3'])).to_csv(fp, index=False)
    st = Dd.e179_state()
    assert not st['current'] and st['n_in_tables'] == 1 and '1 of its 2' in st['reason']
    pd.DataFrame(dict(tag=list(rows.tag))).to_csv(ip, index=False)
    st = Dd.e179_state()
    assert st['current'] and st['reason'] is None
    monkeypatch.setattr(E179m, 'external_arm_reads', lambda e: pd.DataFrame(columns=['tag', 'arm', 'wiring']))
    st = Dd.e179_state()
    assert st['admits'] and not st['current'] and st['reason'] == 'no megamat read of E181 at 3 s on hand'


def test_fall_and_form_by_e179_or_model_fall(monkeypatch, tmp_path):
    fall179 = pd.DataFrame(dict(arm=['fitted-ceil3'], wiring=['P3'], stage=['pn_bouton'], ratio=[0.9]))
    fp = tmp_path / 'models_fall.csv'
    fall179.to_csv(fp, index=False)
    monkeypatch.setattr(Dd, 'e179_tables', lambda: (tmp_path / 'models_index.csv', fp))
    monkeypatch.setattr(Dd, 'e179_state', lambda: dict(admits=True, current=True, reason=None))
    monkeypatch.setattr(Dd, 'form_from_e179', lambda reads: dict(status='read', classes={'x': 1}))
    monkeypatch.setattr(Dd, 'fall_rows', lambda *a, **k: pytest.fail('the fall is E179s here'))
    rec, fall = Dd.fall_and_form(pd.DataFrame(), set(), W8, log=lambda *a: None)
    assert rec['form']['status'] == 'read' and rec['fall']['source'].startswith("E179's") and len(fall) == 1
    # not admitted (or E179's tables not current): the fall by model_fall, the form not read with the reason
    monkeypatch.setattr(Dd, 'e179_state', lambda: dict(admits=False, current=False, reason="E179's gate refuses"))
    monkeypatch.setattr(X, 'read_dirs', lambda archive=True: [tmp_path])
    monkeypatch.setattr(X, 'source_dirs', lambda e: [tmp_path / e])
    got = {}

    def fake_fall(names, have, wirings, log=print):
        got.update(names)
        return pd.DataFrame([dict(arm=a, wiring='P3', stage='pn_bouton', ratio=1.0) for a in names])

    monkeypatch.setattr(Dd, 'fall_rows', fake_fall)
    have = {'fitted-ceil3_megamat_P3', 'BK-a3141-g1-dep0.01_megamat_P4', 'fitted-a500t_apl16_P3'}
    rec, fall = Dd.fall_and_form(pd.DataFrame(), have, W8, log=lambda *a: None)
    assert rec['form']['status'] == "not read: E179's gate refuses" and rec['fall']['status'] == 'read'
    assert rec['fall']['source'].startswith("E175's model_fall")
    # the arms with a megamat read and their own bases
    assert set(got) == {'fitted-ceil3', 'BK-a3141-g1-dep0.01', 'fitted', 'BK-a3141-g1'}
    assert got['BK-a3141-g1'] == [tmp_path / 'E178_additive_term_pulses']


def test_fall_rows_records_a_reading_that_fails(monkeypatch, tmp_path):
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: None if 'P4' in tag else object())

    def fake_fall(run, stage, i, flies):
        if stage == 'kc_claw':
            raise ValueError('regions')
        return dict(early=0.4, late=0.3, ratio=0.75, wiring_index=i)

    monkeypatch.setattr(P, 'model_fall', fake_fall)
    from kcq import stage_readings as R
    monkeypatch.setattr(R, 'FlyCache', lambda: None)
    t = Dd.fall_rows({'fitted-ceil3': [tmp_path]}, {'fitted-ceil3_megamat_P3', 'fitted-ceil3_megamat_P4'}, W8,
                     log=lambda *a: None)
    assert len(t) == 4
    r = t[(t.wiring == 'P3') & (t.stage == 'pn_bouton')].iloc[0]
    assert r.ratio == 0.75 and r.wiring_index == W8.index('P3')
    assert t[(t.wiring == 'P3') & (t.stage == 'kc_claw')].iloc[0].note.startswith('not read')
    assert (t[t.wiring == 'P4'].note == 'not read: the run is not on hand').all()


# ---------------------------------------------------------------------------
# the part

def _planted_score(d, lock_sha='L', rul_sha='R'):
    sp = dict(stage=0.03, pn_dendrite=0.05, pn_bouton=0.05, kc_claw=0.05, kc_soma=0.06,
              **{k: 0.02 for k in ('validation2/validation2/on', 'mixtures/cmix/on', 'apl16/apl16/on',
                                   'apl16/apl16/off')})
    classes = dict(lock_sha256=lock_sha, rulings_sha256=rul_sha, stages=list(STAGES), refs={'flies': REFS['flies']},
                   spreads=dict(flies=sp), step3=dict(arms=[]),
                   classes=dict(flies={'fitted-ceil3': dict(status='read', e139=dict(
                       status='read', cls='does not improve', cls_without_bar='holds'))}, half={}),
                   apl_effect=dict(flies={'E175:family@record': _parts(0.1),
                                          'E181:fitted-ceil3@record': _parts(0.12, T4)}),
                   carries=dict(status=P.NOT_READ), step2=dict(named=False))
    (d / 'classes.json').write_text(json.dumps(classes, indent=1) + '\n')
    rows = [dict(pulse='flies', name=n, half='held', views='measure', wiring=w, **_vals(s)['P3'])
            for n, s in (('E181:fitted-ceil3@record', 0.95), ('E175:fitted@record', 1.009),
                         ('E175:family@record', 1.19)) for w in (T4 if n.startswith('E181') else W8)]
    pd.DataFrame(rows).to_csv(d / 'score_megamat.csv', index=False)
    prow = [dict(pulse='flies', views_kind='measure', arm=n, input='validation2', stage='kc_soma',
                 panel='validation2', condition='on', wiring=w, error=e)
            for n, e in (('E175:fitted@record', 1.1), ('E175:family@record', 1.09)) for w in W8]
    pd.DataFrame(prow).to_csv(d / 'score_panels.csv', index=False)
    return classes


def _patch_part(monkeypatch, tmp_path, lock_sha='L', rul_sha='R'):
    from experiments import E180_building_inhibition as E180
    d = tmp_path / 'results'
    d.mkdir()
    monkeypatch.setitem(X.DIRS, 'results', d)
    monkeypatch.setattr(X, 'require_lock', lambda: dict(sha256=lock_sha))
    monkeypatch.setattr(X, 'require_rulings', lambda lock: dict(sha256=rul_sha))
    reads = pd.DataFrame([dict(tag='fitted-ceil3_megamat_P3', **_hold('fitted-ceil3', 'megamat', 'P3', 1.2, 0.5,
                                                                      3.0))])
    monkeypatch.setattr(X, 'reads_table', lambda root=None: reads)
    monkeypatch.setattr(X, 'reference_reads', lambda: pd.DataFrame(dict(tag=['fitted_megamat_P3'])))
    monkeypatch.setattr(X, 'register_references', lambda F: None)
    monkeypatch.setattr(X, 'register', lambda F, arms: None)
    monkeypatch.setattr(X, 'read_dirs', lambda archive=True: [tmp_path / 'read'])
    monkeypatch.setattr(X, 'source_dirs', lambda e: [tmp_path / e])

    @contextlib.contextmanager
    def e136():
        yield _F()

    monkeypatch.setattr(P, 'e136', e136)
    monkeypatch.setattr(Dd, 'base_hold_tables', lambda F: {('flies', 'fitted'): (pd.DataFrame(
        [_hold('fitted', 'megamat', 'P3', 1.0, 0.25, 3.0)]), "E175's")})
    monkeypatch.setattr(Dd, 'megamat_views', lambda F, names, stages, log=print: pd.DataFrame(
        [dict(pulse='flies', arm='fitted', stage='kc_soma', wiring='P3', error=1.0)]))
    monkeypatch.setattr(E180, 'e84_interval', lambda path=None: (None, dict(path='results/E84/x.csv', sha256=None)))
    monkeypatch.setattr(Dd, 'fall_and_form', lambda reads, have, wirings, log=print: (
        dict(e179=dict(admits=False), fall=dict(status=P.NOT_READ), form=dict(status='not read: planted')),
        pd.DataFrame()))
    return d


def test_part_describe_writes_its_tables_and_leaves_classes_json(monkeypatch, tmp_path):
    d = _patch_part(monkeypatch, tmp_path)
    _planted_score(d)
    before = (d / 'classes.json').read_bytes()
    rec = Dd.part_describe(log=lambda *a: None)
    assert (d / 'classes.json').read_bytes() == before
    got = json.loads((d / Dd.DESCRIPTIONS_NAME).read_text())
    assert got['classes_sha256'] == Dd._sha256_bytes(before) and got['lock_sha256'] == 'L'
    assert got['rulings_sha256'] == 'R' and got['script'] == Dd.SCRIPT
    for f in Dd.TABLES.values():
        assert (d / f).exists()
    # the own change on megamat, the holds, the price on T only, the trace ratio not read, the near-tie of the bar
    assert rec['own_megamat']['flies']['fitted-ceil3']['status'] == 'read'
    om = pd.read_csv(d / Dd.TABLES['own_megamat'])
    assert set(om[(om.arm == 'fitted-ceil3')].value) == {'stage', *STAGES}
    h = pd.read_csv(d / Dd.TABLES['holds'])
    assert len(h) == 1 and h.iloc[0].apl_ratio == 2.0 and h.iloc[0].base == 'fitted'
    assert rec['price']['flies']['fitted-ceil3']['on'] == 'on T only'
    assert rec['price']['flies']['fitted']['status'] == P.NOT_READ
    assert rec['tnt_ratio']['status'].startswith("not read: E84's table is not on hand")
    assert [t['code'] for t in rec['near_ties']] == ['bar']
    oc = pd.read_csv(d / Dd.TABLES['own_change'])
    assert set(oc.arm) == set(X.ARM_NAMES) and (oc.status == P.NOT_READ).all()
    assert rec['fall_and_form']['form']['status'] == 'not read: planted'


def test_part_describe_refuses_another_lock_or_rulings(monkeypatch, tmp_path):
    d = _patch_part(monkeypatch, tmp_path)
    with pytest.raises(PermissionError):
        Dd.part_describe(log=lambda *a: None)          # no classes.json yet
    for lk, rl in (('X', 'R'), ('L', 'X')):
        _planted_score(d, lk, rl)
        before = (d / 'classes.json').read_bytes()
        with pytest.raises(PermissionError):
            Dd.part_describe(log=lambda *a: None)
        assert (d / 'classes.json').read_bytes() == before and not (d / Dd.DESCRIPTIONS_NAME).exists()


def test_cli():
    with pytest.raises(SystemExit):
        Dd.main(['--part', 'score'])
