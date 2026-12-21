"""Tests of experiments/E195_apl_drive_stages.py (E195, APL driven by the KCs' spikes under the stage target, with and
without the boutons' input to APL), on planted lists, records, tables and a stand-in for olfsysm's parameters, with no
model fit: the arms' drives and parameters against the bases', E10's record of the spike drive, the names, the read
list's 4 + 12 + 12 rows and their order, the budget and the cap, the bars (megamat's 0.063), the classes, the gates and
the letters on planted numbers, the read path's steps with its heavy steps replaced, the lock's checks, part I's state,
the lanes and their claims, a refusal by olfsysm, the archive's registration and variants; where the shared directory is
on hand, that the committed lock is the shared copy and its planned reads are the code's; and, not with QUICK=1, the
claws' reader under the spike drive against olfsysm's own claws on two odors (it runs the model, as E191's test of its
claws check does)."""
import json
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E195_apl_drive_stages as E

QUICK = bool(os.environ.get('QUICK'))


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results folders are temporary ones."""
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(E.DIRS, 'local', tmp_path / 'local')


def _lock(rows=None):
    rows = E.planned_rows() if rows is None else rows
    return dict(sha256='L', reads=dict(planned=[{k: r[k] for k in E.LIST_KEYS} for r in rows]))


def _shared(p: Path) -> bool:
    try:
        return p.exists()
    except OSError:
        return False


def _mp(pn_claw_to_apl=True, one_row=True, wpnapl=True):
    """A stand-in for olfsysm's ModelParams with the switches set_drive reads."""
    kc = SimpleNamespace(pn_claw_to_apl=pn_claw_to_apl, apl_inh_divisive=False, wPNKC_one_row_per_claw=one_row,
                         claw_dynamics=False, apl_curve_claws=False, apl_curve_boutons=False, apl_spike_ref_dt=1e-4,
                         tau_apl2kc=0.01, apl_taum=0.05)
    pn = SimpleNamespace(bouton_inh_divisive=False, preset_wPNAPL=wpnapl, preset_wAPLPN=wpnapl)
    return SimpleNamespace(kc=kc, pn=pn)


BASE_P = dict(fixed_thr=40.0, wAPLKC_scale=0.2, wKCAPL_scale=1e-4, wAPLPN_scale=0.37, wPNAPL_scale=0.0014,
              wKCKC_scale=26.0)


# ---------------------------------------------------------------------------
# the arms and their drives

def test_the_arms_drives_and_parameters_against_the_bases():
    assert E.ARMS == ('S', 'Sb', 'C') and E.BASES == ('A1', 'F') and E.SPIKE_ARMS == ('S', 'Sb')
    assert E.ARM_DRIVES['Sb'] == dict(pn_claw_to_apl=False, boutons_to_apl=True)
    assert E.ARM_DRIVES['S'] == dict(pn_claw_to_apl=False, boutons_to_apl=False)
    assert E.ARM_DRIVES['C'] == dict(pn_claw_to_apl=True, boutons_to_apl=False)
    assert E.ARM_DRIVES['base'] == dict(pn_claw_to_apl=True, boutons_to_apl=True)
    for arm in ('base', 'Sb'):
        assert E.arm_params(arm, BASE_P) == BASE_P
    for arm in ('S', 'C'):
        p = E.arm_params(arm, BASE_P)
        assert p['wPNAPL_scale'] == 0.0 and {k: v for k, v in p.items() if k != 'wPNAPL_scale'} == \
            {k: v for k, v in BASE_P.items() if k != 'wPNAPL_scale'}
    assert BASE_P['wPNAPL_scale'] == 0.0014        # the base's parameters are not changed
    with pytest.raises(ValueError):
        E.arm_params('X', BASE_P)
    with pytest.raises(ValueError):
        E.arm_params('S', {k: v for k, v in BASE_P.items() if k != 'wPNAPL_scale'})


def test_set_drive_sets_the_switch_and_keeps_every_other_option():
    for arm in ('S', 'Sb', 'C', 'base'):
        mp = _mp()
        rec = E.set_drive(mp, arm)
        assert mp.kc.pn_claw_to_apl is E.ARM_DRIVES[arm]['pn_claw_to_apl']
        assert rec['pn_claw_to_apl'] == E.ARM_DRIVES[arm]['pn_claw_to_apl']
        assert rec['boutons_to_apl'] == E.ARM_DRIVES[arm]['boutons_to_apl']
        assert rec['apl_inh_divisive'] is False and rec['bouton_inh_divisive'] is False
        assert rec['apl_curve_claws'] is False and rec['apl_spike_ref_dt'] == 1e-4
    # not a base: APL already driven by the spikes, or not the family's form
    for mp in (_mp(pn_claw_to_apl=False), _mp(one_row=False), _mp(wpnapl=False)):
        with pytest.raises(RuntimeError):
            E.set_drive(mp, 'S')


def test_check_drive_refuses_a_changed_drive_or_a_bouton_scale_left_on():
    mp = _mp()
    rec = E.set_drive(mp, 'S')
    built = SimpleNamespace(vars=lambda: (mp, None, None))
    E.check_drive(built, rec, dict(BASE_P, wPNAPL_scale=0.0))
    with pytest.raises(RuntimeError, match='wPNAPL_scale'):
        E.check_drive(built, rec, BASE_P)
    mp.kc.pn_claw_to_apl = True
    with pytest.raises(RuntimeError, match='pn_claw_to_apl'):
        E.check_drive(built, rec, dict(BASE_P, wPNAPL_scale=0.0))
    mp2 = _mp()
    rec2 = E.set_drive(mp2, 'Sb')
    mp2.kc.apl_inh_divisive = True
    with pytest.raises(RuntimeError, match='apl_inh_divisive'):
        E.check_drive(SimpleNamespace(vars=lambda: (mp2, None, None)), rec2, BASE_P)


def test_e10s_base_kws_is_the_record_of_the_spike_drive():
    from experiments import E10_joint_fit as J
    spikes, claws = J.base_kws(None, 'spikes'), J.base_kws(None, 'claws')
    assert spikes['pn_claw_to_apl'] is False and claws['pn_claw_to_apl'] is True
    assert {k for k in set(spikes) | set(claws) if str(spikes.get(k)) != str(claws.get(k))} == {'pn_claw_to_apl'}
    assert J.base_kws(None, 'spikes_only') == spikes            # E37's: the bouton->APL input removed by its scale


# ---------------------------------------------------------------------------
# names and the planned reads

def test_tags_and_names():
    t = E.read_tag('A1', 'S', 'megamat', 'real')
    assert t == 'A1-S_megamat_real' and E.parse_tag(t) == ('A1', 'S', 'megamat', 'real')
    assert E.parse_tag('F-base_apl16_M1') == ('F', 'base', 'apl16', 'M1')
    for bad in (('K', 'S', 'megamat', 'real'), ('F', 'X', 'megamat', 'real'), ('F', 'S', 'kiwi', 'real'),
                ('F', 'S', 'megamat', 'Q9')):
        with pytest.raises(ValueError):
            E.read_tag(*bad)
    assert E.name_of('A1', 'Sb') == 'A1-Sb'
    with pytest.raises(ValueError):
        E.name_of('A1', 'base')            # 'A1-base' is E192's fitted model's name
    assert E.FITTED_NAME == 'A1-base'


def test_the_read_list_is_four_and_twelve_and_twelve_in_the_entrys_order():
    assert E.IDENTITY_WIRING == 'real' and E.SCREEN_WIRINGS == ('real', 'M1')
    assert E.OTHER_WIRINGS == ('P1', 'P2', 'P3', 'P4', 'M2', 'M3')
    ids = E.identity_rows()
    assert list(ids) == ['Fmegamat', 'Fapl16', 'A1megamat', 'A1apl16'] and set(ids) == set(E.IDENTITIES)
    assert {r['tag'] for r in ids.values()} == {'F-base_megamat_real', 'F-base_apl16_real', 'A1-base_megamat_real',
                                                'A1-base_apl16_real'}
    rows = E.planned_rows()
    assert len(rows) == 24 and len(ids) == E.N_IDENTITY_READS == 4
    m, a = rows[:12], rows[12:]
    assert {r['wave'] for r in m} == {'M'} and {r['panel'] for r in m} == {'megamat'}
    assert {r['wave'] for r in a} == {'A'} and {r['panel'] for r in a} == {'apl16'}
    order = [(r['arm'], r['base'], r['wiring']) for r in m]
    assert order[:4] == [('S', 'A1', 'real'), ('S', 'A1', 'M1'), ('S', 'F', 'real'), ('S', 'F', 'M1')]
    assert [x[0] for x in order] == ['S'] * 4 + ['Sb'] * 4 + ['C'] * 4
    assert [(r['arm'], r['base'], r['wiring']) for r in a] == order
    assert len({r['tag'] for r in rows}) == 24


def test_a_candidates_gated_reads_and_the_budget():
    g = E.gated_rows('A1', 'S')
    assert len(g) == E.GATE_READS == 28 and {r['gate'] for r in g} == {'A1-S'} and {r['wave'] for r in g} == {'gated'}
    by = pd.DataFrame(g).groupby('panel')['wiring'].apply(list).to_dict()
    assert by['megamat'] == list(E.OTHER_WIRINGS) and by['apl16'] == list(E.OTHER_WIRINGS)
    assert by['validation2'] == list(E.ALL_WIRINGS) and by['mixtures'] == list(E.ALL_WIRINGS)
    assert E.BUDGET == 84 and E.READ_CAP == 80
    assert E.N_IDENTITY_READS + sum(d['budget'] for d in E.WAVES.values()) == 84
    assert E.WAVES['M']['budget'] == 12 and E.WAVES['A']['budget'] == 12 and E.WAVES['gated']['budget'] == 56


def test_the_cap_the_budgets_and_the_gates_refuse_a_read_beyond_them():
    rows = E.planned_rows()
    E.append_reads(rows)
    assert len(E.read_list()) == 24
    E.append_reads(rows)
    assert len(E.read_list()) == 24
    g = E.gated_rows('A1', 'S') + E.gated_rows('F', 'S')
    rl = E.append_reads(g)
    assert len(rl) == 80 and (E.out_dir() / E.READ_LIST_GATED).exists()
    assert len(pd.read_csv(E.out_dir() / E.READ_LIST)) == 24
    with pytest.raises(RuntimeError, match='cap|budget'):
        E.append_reads([dict(E.gated_rows('A1', 'C')[0])])
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads([dict(E._row('M', 'F', 'C', 'megamat', 'P1'))])
    assert len(E.read_list()) == 80


def test_a_third_gate_and_a_gate_past_its_28_are_refused():
    E.append_reads(E.gated_rows('A1', 'S')[:2] + E.gated_rows('F', 'S')[:2])
    with pytest.raises(RuntimeError, match='gates'):
        E.append_reads(E.gated_rows('A1', 'C')[:1])
    extra = dict(E.gated_rows('A1', 'S')[0], tag='A1-S_megamat_real')
    rows = E.gated_rows('A1', 'S')[2:] + [extra]
    with pytest.raises(RuntimeError, match='gate A1-S'):
        E.append_reads(rows)


# ---------------------------------------------------------------------------
# the bars

def test_the_bars_are_the_entrys():
    assert E.MEGAMAT_BAR == 0.063 and E.STAND_IN_BAR == 0.020 and E.SE_TIMES == 2.0
    assert E.STAGE_BARS == {'pn_dendrite': 0.045, 'pn_bouton': 0.015, 'kc_claw': 0.017, 'kc_soma': 0.057}
    assert E.PAY_STAGES == ('pn_bouton', 'kc_claw', 'kc_soma')
    assert E.APL16_BARS == {'on': 0.051, 'off': 0.090}
    assert E.PANEL_BARS['validation2'] == 0.038 and E.PANEL_BARS['mixtures (control)'] == 0.027
    assert E.N.GAIN_APL_BRACKET == (0.01, 10.0)


# ---------------------------------------------------------------------------
# the classes on planted numbers

def _pw(vals, key='stage', wirings=E.SCREEN_WIRINGS):
    return {w: {key: float(v)} for w, v in zip(wirings, vals)}


def _changes(a_real, a_m1, b_real, b_m1):
    base = _pw([1.0, 1.0])
    return {'a': E.per_wiring_changes(_pw([1 + a_real, 1 + a_m1]), base, 'stage', E.SCREEN_WIRINGS),
            'b': E.per_wiring_changes(_pw([1 + b_real, 1 + b_m1]), base, 'stage', E.SCREEN_WIRINGS)}


def test_per_wiring_changes():
    c = E.per_wiring_changes(_pw([1.1, 0.9]), _pw([1.0, 1.0]), 'stage', E.SCREEN_WIRINGS)
    assert c['changes'] == pytest.approx({'real': 0.1, 'M1': -0.1}) and c['change'] == pytest.approx(0.0)
    assert c['se'] == pytest.approx(np.std([0.1, -0.1], ddof=1) / np.sqrt(2))
    assert E.per_wiring_changes(_pw([1.1]), _pw([1.0, 1.0]), 'stage', E.SCREEN_WIRINGS) is None


def test_megamat_falls_rises_and_their_near_ties():
    f = E.megamat_class(_changes(-0.07, -0.08, -0.064, -0.1))
    assert f['falls'] and not f['rises'] and not f['near_ties']
    r = E.megamat_class(_changes(0.07, 0.08, 0.064, 0.1))
    assert r['rises'] and not r['falls']
    n = E.megamat_class(_changes(-0.07, -0.08, -0.05, -0.1))           # a half disagrees: a near-tie, no class
    assert n['falls'] is False and n['near_ties'] == ['falls']
    z = E.megamat_class(_changes(0.01, -0.02, 0.0, 0.03))
    assert z['falls'] is False and z['rises'] is False and not z['near_ties']
    assert E.megamat_class({'a': None, 'b': None})['falls'] is None
    # the bar is 0.063, not E190's 0.020
    assert E.megamat_class(_changes(-0.05, -0.05, -0.05, -0.05))['falls'] is False


def test_a_stage_pays_gains_and_its_near_ties():
    base = {s: _pw([1.0, 1.0], s) for s in E.PAY_STAGES}

    def ch(**d):
        return {s: E.per_wiring_changes(_pw([1 + d.get(s, (0, 0))[0], 1 + d.get(s, (0, 0))[1]], s), base[s], s,
                                        E.SCREEN_WIRINGS) for s in E.PAY_STAGES}
    p = E.stage_class(ch(pn_bouton=(0.02, 0.03)))
    assert p['pays'] and p['pays_on'] == ['pn_bouton'] and not p['gains']
    g = E.stage_class(ch(kc_claw=(-0.02, -0.03)))
    assert g['gains'] and g['gains_on'] == ['kc_claw'] and not g['pays']
    both = E.stage_class(ch(kc_claw=(-0.02, -0.03), kc_soma=(0.06, 0.07)))
    assert both['pays'] and both['gains'] is False                      # a gain only with no stage paying
    n = E.stage_class(ch(kc_soma=(0.06, 0.05)))                        # one wiring beyond 0.057: a near-tie
    assert not n['pays'] and n['near_ties'] == ['kc_soma pays']
    assert E.stage_class({s: None for s in E.PAY_STAGES})['pays'] is None


def test_the_apl16_somata_pay():
    base = {'on': {'real': 1.0, 'M1': 1.0}, 'off': {'real': 1.0, 'M1': 1.0}}
    c = E.apl16_class({'on': {'real': 1.06, 'M1': 1.052}, 'off': {'real': 1.0, 'M1': 1.0}}, base)
    assert c['pays'] and c['pays_on'] == ['on']
    c = E.apl16_class({'on': {'real': 1.04, 'M1': 1.04}, 'off': {'real': 1.08, 'M1': 1.08}}, base)
    assert not c['pays'] and not c['near_ties']                         # off within 0.090
    c = E.apl16_class({'on': {'real': 1.0, 'M1': 1.0}, 'off': {'real': 1.1, 'M1': 1.0}}, base)
    assert not c['pays'] and c['near_ties'] == ['APL off pays']
    assert E.apl16_class({'on': {'real': 1.0}, 'off': {}}, base)['pays'] is None


def test_bands_and_may_stand_in():
    assert E.bands_class({'real': '', 'M1': float('nan')}) == dict(kept=True, flags={}, read=True)
    assert E.bands_class({'real': 'rate_on', 'M1': ''})['kept'] is False
    assert E.bands_class({'real': ''})['kept'] is None
    mega = E.megamat_class(_changes(0.01, -0.02, 0.0, 0.03))
    stages = dict(pays=False, gains=False, near_ties=[], read=True)
    apl = dict(pays=False, near_ties=[], read=True)
    bands = dict(kept=True, read=True)
    r = E.screen_row('A1-S', mega, stages, apl, bands, False)
    assert r['complete'] and r['may_stand_in'] is True and r['spike']
    assert E.screen_row('A1-C', mega, stages, apl, bands, False)['may_stand_in'] is None     # C: not the spikes
    assert E.screen_row('F-Sb', mega, dict(stages, pays=True), apl, bands, False)['may_stand_in'] is False
    assert E.screen_row('F-Sb', mega, stages, apl, dict(kept=False, read=True), False)['may_stand_in'] is False
    nc = E.screen_row('F-S', mega, stages, apl, bands, True)
    assert nc['complete'] and nc['no_class'] and nc['falls'] is None and nc['may_stand_in'] is None
    part = E.screen_row('F-S', mega, stages, dict(read=False), bands, False)
    assert not part['complete'] and part['may_stand_in'] is None


def _rows(falls=(), rises=(), stand=(), no_class=(), pays=(), changes=None):
    out = {}
    for b in E.BASES:
        for a in E.ARMS:
            n = E.name_of(b, a)
            out[n] = dict(name=n, base=b, arm=a, spike=a in E.SPIKE_ARMS, complete=True, no_class=n in no_class,
                          falls=n in falls, rises=n in rises, may_stand_in=(n in stand) if a in E.SPIKE_ARMS else None,
                          stage_pays=n in pays, stage_gains=False, apl16_pays=False, near_ties=[],
                          megamat=dict(mean_change=(changes or {}).get(n, 0.0)))
    return out


def test_the_gates_choice():
    assert E.gate_choice(dict(_rows(), **{'A1-S': dict(complete=False)})) is None
    c = E.gate_choice(_rows())
    assert c['chosen'] == [] and not c['open']
    c = E.gate_choice(_rows(stand=('F-Sb', 'F-S', 'A1-Sb')))
    assert c['chosen'] == ['F-S', 'A1-Sb']                      # S before Sb, then the fitted model first
    c = E.gate_choice(_rows(stand=('F-S', 'A1-S'), falls=('F-C', 'A1-Sb'),
                            changes={'F-C': -0.10, 'A1-Sb': -0.08}))
    assert c['chosen'] == ['F-C', 'A1-Sb'] and c['falls'] == ['F-C', 'A1-Sb']    # an arm that falls first
    c = E.gate_choice(_rows(stand=('F-S', 'A1-S'), falls=('F-C',), changes={'F-C': -0.10}))
    assert c['chosen'] == ['F-C', 'A1-S']


def test_t_fall_and_the_eight_wirings_classes():
    tf = E.t_fall(dict(change=-0.10, se=0.01))
    assert tf['falls'] and not tf['near_tie']
    nt = E.t_fall(dict(change=-0.07, se=0.02))
    assert nt['falls'] and nt['near_tie']                       # 0.007 beyond the bar, inside 2 SE
    assert not E.t_fall(dict(change=-0.07, se=0.04))['falls']      # not beyond twice its standard error
    assert E.t_fall(dict(change=-0.05, se=0.001))['falls'] is False
    flags = {w: '' for w in E.ALL_WIRINGS}
    guard = dict(cls='inside', stage_worse=[], guard_worse=[], strength=dict(change=-0.01, se=0.005),
                 stages={'pn_bouton': dict(change=0.0, se=0.002, spread=0.015)})
    panels = dict(read=True, pays=False, pays_on=[], near_ties=[])
    h = E.eight_class('falls', tf, guard, panels, flags)
    assert h['cls'] == 'holds' and h['value'] is True and not h['near_ties']
    assert E.eight_class('falls', tf, dict(guard, stage_worse=['kc_claw']), panels, flags)['value'] is False
    assert E.eight_class('falls', tf, guard, dict(panels, pays=True, pays_on=['validation2']), flags)['value'] is False
    assert E.eight_class('falls', tf, guard, panels, dict(flags, P3='rate_on'))['value'] is False
    s = E.eight_class('may stand in', None, guard, panels, flags)
    assert s['cls'] == 'stands in' and s['value'] is True
    s = E.eight_class('may stand in', None, dict(guard, strength=dict(change=0.03, se=0.002)), panels, flags)
    assert s['value'] is False                                   # megamat higher beyond the wirings' 0.020
    s = E.eight_class('may stand in', None, dict(guard, strength=dict(change=0.019, se=0.002)), panels, flags)
    assert s['value'] is True and 'megamat on the eight wirings at the cost bar' in s['near_ties']
    assert E.eight_class('falls', tf, guard, dict(read=False), flags)['cls'] is None
    assert E.eight_class('falls', tf, guard, panels, {'real': ''})['cls'] is None


def test_the_letters():
    L = E.outcome_letters
    assert L('failed', [], _rows(), None, {}, [])['first'] == 'z'
    assert L('exact', [dict(tag='A1-S_megamat_real')], _rows(), None, {}, [])['first'] == 'z'
    assert L('missing', [], _rows(), None, {}, [])['first'] is None
    rows = _rows()
    rows['F-C']['complete'] = False
    assert 'waits on the screen' in L('exact', [], rows, None, {}, [])['why']
    b = L('exact', [], _rows(stand=('A1-S',)), {'chosen': ['A1-S']}, {}, [])
    assert b['first'] == 'b' and b['beside']['h']['value'] is False
    c = L('exact', [], _rows(rises=('F-Sb',), pays=('F-Sb',)), {'chosen': []}, {}, ['A1-S_apl16_real: rate_on'])
    assert c['first'] == 'c' and c['beside']['e']['arms'] == ['F-Sb'] and c['beside']['i']['value']
    # C rises (not the spikes) and nothing falls: none of (a), (b), (c)
    assert L('exact', [], _rows(rises=('F-C',)), {'chosen': []}, {}, [])['first'] is None
    w = L('exact', [], _rows(falls=('A1-S',)), None, {}, [])
    assert w['first'] == 'waits on the gates'
    w = L('exact', [], _rows(falls=('A1-S',)), {'chosen': ['A1-S']}, {'A1-S': dict(value=None)}, [])
    assert w['first'] == 'waits on the gated wave'
    a = L('exact', [], _rows(falls=('A1-S',)), {'chosen': ['A1-S']},
          {'A1-S': dict(cls='holds', value=True, near_ties=[])}, [])
    assert a['first'] == 'a'
    nt = L('exact', [], _rows(falls=('A1-S',)), {'chosen': ['A1-S']},
           {'A1-S': dict(cls='holds', value=True, near_ties=['the fall on T against half b'])}, [])
    assert nt['first'] is None                                    # a near-tie turns no letter
    d = L('exact', [], _rows(stand=('A1-S',)), {'chosen': ['A1-S']},
          {'A1-S': dict(cls='stands in', value=True, near_ties=[])}, [])
    assert d['first'] == 'b' and d['beside']['d']['value'] is True
    h = L('exact', [], _rows(no_class=('F-S',)), {'chosen': []}, {}, [])
    assert h['first'] == 'b' and h['beside']['h']['arms'] == ['F-S']


def test_the_split():
    rows = _rows(falls=('A1-C',), changes={'A1-Sb': -0.01, 'A1-C': -0.07, 'A1-S': -0.08})
    for n in rows:
        rows[n]['megamat']['mean_change'] = {'A1-Sb': -0.01, 'A1-C': -0.07, 'A1-S': -0.08}.get(n, 0.0)
    g = E.split_reading(rows, 'A1')
    assert g['carries'] == 'boutons' and g['beyond_bar'] == ['boutons'] and g['claws']['arm'] == 'Sb'
    assert E.split_reading(_rows(), 'F')['carries'] == 'neither'


def test_predictions_follow_the_entrys_row():
    s0 = dict(bases={'F': dict(megamat={h: {w: dict(stage=1.0, pn_dendrite=1.0, pn_bouton=1.2, kc_claw=0.9,
                                                    kc_soma=1.0) for w in E.SCREEN_WIRINGS} for h in E.HALVES})})
    p = E.predictions(s0)
    assert set(p['arms']) == {'F-S', 'F-Sb', 'F-C'}
    iv = p['arms']['F-S']['intervals']['b']['real']
    assert iv['stage'] == pytest.approx([0.97, 1.03]) and iv['pn_dendrite'] == [1.0, 1.0]
    assert iv['pn_bouton'] == pytest.approx([1.15, 1.25]) and iv['kc_soma'] == pytest.approx([0.94, 1.06])


# ---------------------------------------------------------------------------
# the read path, with its heavy steps replaced

def _stub_path(monkeypatch, calls, base='F', panel='megamat'):
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E171, E183, F0 = M._e161(), M._e171(), M._e183(), M._e136()
    st = SimpleNamespace(tag='start', conditions={c: dict(responses=pd.DataFrame(np.eye(3)),
                                                          spike_counts=pd.DataFrame(2 * np.eye(3)))
                                                  for c in ('on', 'off')})
    mp = _mp()
    rv = SimpleNamespace(kc=SimpleNamespace(thr=np.full(3, 7.0)))
    built = SimpleNamespace(vars=lambda: (mp, rv, None), info={})

    monkeypatch.setattr(R, 'require_lock', lambda: {'lock': 1})
    monkeypatch.setattr(B, 'panel_input', lambda p: pd.DataFrame(np.zeros((5, 3))))
    monkeypatch.setattr(F0, 'read_targets', lambda w, p, n, lk: (5, 3, 0.4, 0.25))
    monkeypatch.setattr(E171, 'start_of', lambda b, w, p: calls.append(('start_of', b, w, p)) or (dict(BASE_P), st))
    monkeypatch.setattr(E.Q, 'fitted_panel_start', lambda w, p: calls.append(('fitted_panel_start', w, p)) or
                        (dict(BASE_P), st))
    monkeypatch.setattr(E183, 'base_weights', lambda b, w: ({c: pd.Series([1.0]) for c in E183.CELLS}, 'W'))

    def build_context(context, wiring, panel_, params, weights, W, lock190=None):
        calls.append(('build', context, wiring, panel_, dict(params), mp.kc.pn_claw_to_apl))
        return built, None, None

    def hold(b, params, targets, size, label, gain):
        calls.append(('hold', dict(params), tuple(targets), size, gain, mp.kc.pn_claw_to_apl))
        c = st.conditions
        return dict(params=dict(params, wAPLKC_scale=params['wAPLKC_scale'] * 2), params_off=dict(params),
                    thr_factor=1.0, apl_factor=2.0, n_sims=4, at_bound_thr=False, at_bound_apl=False,
                    on=(c['on']['responses'], c['on']['spike_counts']),
                    off=(c['off']['responses'], c['off']['spike_counts']))

    def run_stages(point, b, p, poff, claw_reader=None):
        calls.append(('run', tuple(point), dict(p), claw_reader, mp.kc.pn_claw_to_apl))
        return {c: dict(responses=st.conditions[c]['responses'], spike_counts=st.conditions[c]['spike_counts'])
                for c in ('on', 'off')}
    monkeypatch.setattr(E.N, 'build_context', build_context)
    monkeypatch.setattr(E.N, 'hold', hold)
    monkeypatch.setattr(B, 'run_stages', run_stages)
    monkeypatch.setattr(M._e187(), '_peak_rss_gb', lambda: 0.5)
    return st, mp


def test_the_read_path_builds_the_base_sets_the_drive_then_holds_with_the_wider_range(monkeypatch):
    calls = []
    st, mp = _stub_path(monkeypatch, calls)
    rr = E.hold_and_run_drive('F', 'S', 'real', 'megamat', 'E195 x')
    kinds = [c[0] for c in calls]
    assert kinds == ['start_of', 'build', 'hold', 'run']
    assert calls[0] == ('start_of', 'F', 'real', 'megamat')
    assert calls[1][4] == BASE_P and calls[1][5] is True                 # built at the base's own parameters
    hold = calls[2]
    assert hold[1] == dict(BASE_P, wPNAPL_scale=0.0) and hold[2] == (3, 3) and hold[4] is True   # E136's range
    assert hold[5] is False and calls[3][4] is False                    # the spike drive set before the hold
    assert rr['form']['pn_claw_to_apl'] is False and rr['params']['wPNAPL_scale'] == 0.0
    assert rr['start_run'] is st and rr['targets'][:2] == (3, 3)
    # the fitted model off megamat starts from E192's fitted_panel_start
    calls.clear()
    _stub_path(monkeypatch, calls)
    E.hold_and_run_drive('A1', 'C', 'M1', 'apl16', 'E195 y')
    assert calls[0] == ('fitted_panel_start', 'M1', 'apl16') and calls[1][1] == 'A1'
    assert calls[2][1]['wPNAPL_scale'] == 0.0 and calls[2][5] is True   # C keeps the claws' drive
    calls.clear()
    _stub_path(monkeypatch, calls)
    E.hold_and_run_drive('A1', 'Sb', 'real', 'megamat', 'E195 z')
    assert calls[0] == ('start_of', 'A1', 'real', 'megamat') and calls[2][1] == BASE_P and calls[2][5] is False


def test_a_spike_reads_claws_wait_on_the_claws_check(monkeypatch):
    lock = dict(sha256='A')
    with pytest.raises(RuntimeError, match='claws check'):
        E.claw_reader_for('S', lock)
    assert E.claw_reader_for('C', lock) is None
    M._write_json(E.identity_path(), dict(lock_sha256='A', claws=dict(exact=True)))
    assert E.claw_reader_for('S', lock) is None and E.claws_state(lock) == 'exact'


# ---------------------------------------------------------------------------
# the lock, part I and the lanes

def test_identity_state_by_the_lock():
    lock = dict(sha256='A')
    assert E.identity_state(lock) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True) for k in E.IDENTITIES}))
    assert E.identity_state(lock) == 'exact' and E.identity_state(dict(sha256='B')) == 'missing'
    assert E.claws_state(lock) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True) for k in E.IDENTITIES[:3]}))
    assert E.identity_state(lock) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', Fapl16=dict(exact=False)))
    assert E.identity_state(lock) == 'failed'


def test_reads_refuse_without_a_lock(monkeypatch, tmp_path):
    monkeypatch.setattr(E, 'LOCK_COPY', tmp_path / 'none.json')
    with pytest.raises(PermissionError):
        E.require_lock()
    E.LOCK_COPY.write_text(json.dumps(dict(a=1)) + '\n')
    with pytest.raises(PermissionError):
        E.require_lock(check_git=False)
    E.lock_path().write_text(E.LOCK_COPY.read_text())
    assert E.require_lock(check_git=False)['a'] == 1


def test_listed_reads_must_be_the_locks_and_gated_ones_their_gates():
    lock = _lock()
    rl = pd.DataFrame(E.planned_rows())
    E.check_listed(rl, lock)
    for col, val in (('wiring', 'P4'), ('arm', 'C'), ('panel', 'apl16')):
        bad = rl.copy()
        bad.loc[0, col] = val
        with pytest.raises(RuntimeError):
            E.check_listed(bad, lock)
    g = pd.DataFrame(E.gated_rows('A1', 'S'))
    with pytest.raises(RuntimeError, match='gate'):
        E.check_listed(g, lock)
    M._write_json(E.gates_path(), dict(chosen=['A1-S'], candidates={'A1-S': dict(tags=list(g['tag']))}))
    E.check_listed(g, lock)
    with pytest.raises(RuntimeError, match='gate'):
        E.check_listed(pd.DataFrame(E.gated_rows('F', 'S')), lock)


def test_row_ready(monkeypatch):
    lock = dict(sha256='A')
    monkeypatch.setattr(E, 'identities_of_record', lambda row: {})
    row_s, row_c = E.planned_rows()[0], E.planned_rows()[8]
    assert row_s['arm'] == 'S' and row_c['arm'] == 'C'
    assert E.row_ready(row_c, lock) == (False, 'part I is missing')
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True) for k in E.IDENTITIES}))
    assert E.row_ready(row_c, lock) == (True, '')
    ok, why = E.row_ready(row_s, lock)
    assert not ok and 'claws check' in why
    rec = E._read_json(E.identity_path())
    rec['claws'] = dict(exact=True)
    M._write_json(E.identity_path(), rec)
    assert E.row_ready(row_s, lock) == (True, '')
    g = E.gated_rows('F', 'C')[0]
    assert E.row_ready(g, lock) == (False, 'its gate has not listed it')
    monkeypatch.setattr(E, 'identities_of_record', lambda row: {'E171 real': 'missing'})
    assert E.row_ready(row_c, lock) == (False, 'E171 real is missing')


def test_identities_of_record(monkeypatch):
    seen = []
    monkeypatch.setattr(M, 'identities_of_record', lambda row: seen.append(dict(row)) or {'x': 'exact'})
    monkeypatch.setattr(E.Q, 'require_lock', lambda check_git=True: {})
    monkeypatch.setattr(E.Q, 'identity_state', lambda lock, which: 'exact')
    assert E.identities_of_record(dict(base='F', panel='megamat')) == {}
    assert E.identities_of_record(dict(base='F', panel='apl16')) == {}
    assert E.identities_of_record(dict(base='F', panel='validation2')) == {'x': 'exact'}
    assert E.identities_of_record(dict(base='A1', panel='apl16')) == {'x': 'exact'}
    assert E.identities_of_record(dict(base='A1', panel='mixtures')) == {'x': 'exact', 'E192 a1': 'exact'}


def _lane(monkeypatch, rows, fail=()):
    """A lane over planted rows with the reads replaced: run_read returns a marker, save_read records a row."""
    lock = _lock(E.planned_rows())
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.IDENTITIES: 'exact')
    monkeypatch.setattr(E, 'row_ready', lambda row, lock: (True, ''))
    E.append_reads(rows)
    seen = []

    def run_read(row, lock=None):
        if row['tag'] in fail:
            raise RuntimeError('planted failure')
        return dict(tag=row['tag'])

    def save_read(row, rr, lane, lock):
        seen.append(row['tag'])
        rec = dict(tag=row['tag'], seconds=1.0, peak_rss_gb=0.5, rate_on=0.09, rate_off=0.2, thr_factor=1.0,
                   apl_factor=1.3, hold_n_sims=1, at_bound_thr=False, at_bound_apl=False)
        pd.DataFrame([rec]).to_csv(E.out_dir() / f'reads_h_{lane}.csv', index=False, mode='a',
                                   header=not (E.out_dir() / f'reads_h_{lane}.csv').exists())
        return rec
    monkeypatch.setattr(E, 'run_read', run_read)
    monkeypatch.setattr(E, 'save_read', save_read)
    return lock, seen


def test_a_lane_takes_its_rows_by_claims_in_order(monkeypatch, capsys):
    rows = E.planned_rows()[:4]
    lock, seen = _lane(monkeypatch, rows)
    claim = E.out_dir() / 'claims' / rows[1]['tag']
    claim.mkdir(parents=True)
    n = E.part_read('viki-1', max_rss_gb=None)
    assert n == 3 and seen == [rows[0]['tag'], rows[2]['tag'], rows[3]['tag']]
    out = capsys.readouterr().out
    assert f"E195 {rows[0]['tag']}: 1 s, peak 0.5 GB" in out and 'claimed by another process' in out
    assert 'E195 lane viki-1: 3 reads made, ' in out
    c = json.loads((E.out_dir() / 'claims' / rows[0]['tag'] / 'claim.json').read_text())
    assert set(c) >= {'tag', 'host', 'lane', 'pid', 'time'} and c['lane'] == 'viki-1' and c['pid'] == os.getpid()
    assert E.part_read('viki-2', max_rss_gb=None, log=lambda *_: None) == 0
    assert set(E.reads_table()['tag']) == {rows[0]['tag'], rows[2]['tag'], rows[3]['tag']}


def test_a_lane_releases_a_failed_claim_and_exits_for_memory(monkeypatch):
    rows = E.planned_rows()[:3]
    lock, seen = _lane(monkeypatch, rows, fail=(rows[0]['tag'],))
    with pytest.raises(RuntimeError, match='planted'):
        E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None)
    assert not (E.out_dir() / 'claims' / rows[0]['tag']).exists()
    assert not E.refusals()                               # not raised inside pyolfsysm: no refusal
    monkeypatch.setattr(E, 'rss_gb', lambda: 99.0)
    with pytest.raises(SystemExit) as ex:
        E.part_read('viki-1', reverse=True, max_rss_gb=8.0, log=lambda *_: None)
    assert ex.value.code == E.EXIT_RESTART == 75 and seen == [rows[2]['tag']]


def test_no_read_runs_before_part_i(monkeypatch):
    rows = E.planned_rows()[:2]
    lock, seen = _lane(monkeypatch, rows)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.IDENTITIES: 'missing')
    assert E.part_read('viki-1', log=lambda *_: None) == 0 and not seen
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.IDENTITIES: 'failed')
    with pytest.raises(RuntimeError, match=r'\(z\)'):
        E.part_read('viki-1', log=lambda *_: None)


def test_a_refusal_by_olfsysm_under_the_spike_drive_is_recorded_and_stops_the_lanes(monkeypatch):
    rows = E.planned_rows()[:2]
    lock, seen = _lane(monkeypatch, rows)
    code = compile("def refuse():\n    assert False, 'pn_claw_to_apl=False is not supported here'\n",
                   '/x/olfsysm/pyolfsysm/mb_model.py', 'exec')
    ns = {}
    exec(code, ns)
    monkeypatch.setattr(E, 'run_read', lambda row, lock=None: ns['refuse']())
    with pytest.raises(AssertionError):
        E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None)
    ref = E.refusals()
    assert len(ref) == 1 and ref[0]['tag'] == rows[0]['tag'] and 'not supported' in ref[0]['error']
    assert not (E.out_dir() / 'claims' / rows[0]['tag']).exists()
    with pytest.raises(RuntimeError, match=r'\(z\)'):
        E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None)
    assert E.outcome_letters('exact', ref, _rows(), None, {}, [])['first'] == 'z'


def test_the_plan_lists_the_locks_reads(monkeypatch):
    lock = _lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.IDENTITIES: 'missing')
    rl = E.part_plan(log=lambda *_: None)
    assert list(rl['tag']) == [r['tag'] for r in E.planned_rows()]


def test_part_gates_lists_the_candidates_once(monkeypatch):
    lock = _lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    rows = _rows(stand=('A1-S', 'F-S', 'A1-Sb'))

    @__import__('contextlib').contextmanager
    def registered(loaders):
        yield None
    monkeypatch.setattr(E, 'all_loaders', lambda: {})
    monkeypatch.setattr(E, 'registered', registered)
    monkeypatch.setattr(E, 'screen_rows', lambda F, rt, log=print: (rows, None, None))
    E.append_reads(E.planned_rows())
    g = E.part_gates(log=lambda *_: None)
    assert g['chosen'] == ['A1-S', 'F-S'] and set(g['candidates']) == {'A1-S', 'F-S'}
    rl = E.read_list()
    assert len(rl) == 24 + 56 and set(rl[rl['wave'] == 'gated']['gate']) == {'A1-S', 'F-S'}
    monkeypatch.setattr(E, 'screen_rows', lambda F, rt, log=print: (_rows(), None, None))
    assert E.part_gates(log=lambda *_: None)['chosen'] == ['A1-S', 'F-S']     # decided once
    assert len(E.read_list()) == 80


def test_part_gates_waits_on_an_incomplete_screen(monkeypatch):
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: _lock())
    rows = _rows()
    rows['F-C']['complete'] = False

    @__import__('contextlib').contextmanager
    def registered(loaders):
        yield None
    monkeypatch.setattr(E, 'all_loaders', lambda: {})
    monkeypatch.setattr(E, 'registered', registered)
    monkeypatch.setattr(E, 'screen_rows', lambda F, rt, log=print: (rows, None, None))
    assert E.part_gates(log=lambda *_: None) == {} and not E.gates_path().exists()


def test_no_class_from_the_reads_table():
    rt = pd.DataFrame([dict(tag='A1-S_megamat_real', at_bound_thr=False, at_bound_apl=False),
                       dict(tag='A1-S_apl16_M1', at_bound_thr=False, at_bound_apl=True),
                       dict(tag='F-S_megamat_real', at_bound_thr=False, at_bound_apl=False)])
    assert E.no_class_of(rt, 'A1', 'S') and not E.no_class_of(rt, 'F', 'S')
    assert not E.no_class_of(pd.DataFrame(columns=['tag']), 'F', 'S')


# ---------------------------------------------------------------------------
# the archive

def test_archive_registers_e195():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[E.EXPERIMENT] == ('variants.csv',)
    assert E.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[E.EXPERIMENT]
    for c in ('base', 'arm', 'panel', 'wiring', 'wave', 'start', 'pn_claw_to_apl', 'boutons_to_apl', 'hold_form',
              'apl_bracket', 'start_run', 'apl_factor', 'thr_factor', 'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale',
              'wAPLPN_scale', 'wPNAPL_scale'):
        assert c in A.PARAM_COLS, c
    assert len(A.PARAM_COLS) == len(set(A.PARAM_COLS)), 'a column named twice is written twice in params.csv'


def test_variants_from_planted_archive_rows(tmp_path):
    rows = E.planned_rows()[:2]
    E.append_reads(rows)
    arch = tmp_path / 'arch'
    (arch / 'read').mkdir(parents=True)
    for r in rows:
        (arch / 'read' / f"{r['tag']}_run.json").write_text(json.dumps(dict(
            tag=r['tag'], hold_form='E139', model='C2', start_run='A1_e122_real',
            drive=dict(pn_claw_to_apl=False, boutons_to_apl=False))))
    pd.DataFrame([dict(tag=r['tag'], apl_factor=1.2, thr_factor=1.0, wPNAPL_scale=0.0, host='h', lane='l')
                  for r in rows]).to_csv(E.out_dir() / 'reads_h_l.csv', index=False)
    v = E.write_variants(arch)
    assert sorted(v['tag']) == sorted(r['tag'] for r in rows) and set(v['wave']) == {'M'}
    assert (v['pn_claw_to_apl'] == False).all() and (v['arm'] == 'S').all() and set(v['base']) == {'A1'}  # noqa: E712
    assert 'apl_factor' in v and 'factor_min' not in v and 'factor_max' not in v    # E190's gains' bounds: no gains
    (arch / 'read' / 'F-C_megamat_P3_run.json').write_text('{}')
    with pytest.raises(ValueError, match='no row'):
        E.write_variants(arch)


# ---------------------------------------------------------------------------
# the committed lock (where on hand)

def test_the_locks_contents_from_a_planted_step0(monkeypatch):
    try:
        note = E.H.shared_dir() / E.SPEC_NOTE
    except Exception:
        pytest.skip('the shared directory is not on hand')
    if not _shared(note):
        pytest.skip("the planner's note is not on hand")
    monkeypatch.setattr(E, 'entry_text', lambda path=None: '2. **E195 — planted**\n')
    s0 = dict(bases={'F': dict(megamat={})}, predictions={})
    lk = E.lock_contents(s0)
    assert lk['step0'] == s0 and lk['bars']['megamat'] == 0.063 and lk['budget'] == 84
    assert lk['hold']['apl_bracket'] == [0.01, 10.0] and lk['hold']['apl_bracket_e139'] == [0.1, 10.0]
    assert lk['hold']['tied_on'] == ['wAPLKC_scale', 'wKCAPL_scale', 'wPNAPL_scale']
    assert lk['spike_drive_record']['differs_from_claws'] == {'pn_claw_to_apl': [True, False]}
    assert lk['reads']['per_wave'] == {'M': 12, 'A': 12} and len(lk['reads']['gated_form']) == 28
    assert lk['wirings']['screen'] == ['real', 'M1'] and lk['identities']['wiring'] == 'real'
    json.dumps(lk)


def test_the_committed_lock_is_the_shared_copy(monkeypatch):
    monkeypatch.delitem(E.DIRS, 'results')
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    try:
        p = E.lock_path()
    except Exception:
        pytest.skip('the shared directory is not on hand')
    if not _shared(p):
        pytest.skip('no shared lock')
    assert M.amended_from(p.read_text(), E.LOCK_COPY.read_text())


def test_the_locks_planned_reads_and_bars_are_the_codes():
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    lock = json.loads(E.LOCK_COPY.read_text())
    assert lock['reads']['planned'] == [{k: r[k] for k in E.LIST_KEYS} for r in E.planned_rows()]
    assert lock['reads']['per_wave'] == {'M': 12, 'A': 12}
    assert lock['bars']['megamat'] == 0.063 and lock['bars']['stand_in'] == 0.020
    assert lock['budget'] == 84 and lock['read_cap'] == 80
    assert lock['arms'] == {a: dict(words=E.ARM_WORDS[a], **E.ARM_DRIVES[a]) for a in ('base',) + E.ARMS}
    assert lock['identities']['which'] == list(E.IDENTITIES) and lock['identities']['wiring'] == 'real'
    s0 = lock['step0']['bases']
    assert set(s0) == {'A1', 'F'}
    for b in s0:
        for h in E.HALVES:
            assert set(s0[b]['megamat'][h]) == set(E.SCREEN_WIRINGS)
        assert set(s0[b]['apl16']['on']) == set(E.SCREEN_WIRINGS)
    assert set(lock['step0']['predictions']['arms']) == {E.name_of(b, a) for b in E.BASES for a in E.ARMS}


# ---------------------------------------------------------------------------
# the model (not with QUICK=1)

@pytest.mark.skipif(QUICK, reason='runs the model')
def test_claws_reader_matches_olfsysm_under_the_spike_drive():
    """E90's claws, read from the run's boutons and APL's activity, equal olfsysm's own under the spike drive (S and Sb,
    two odors, the family on the hemibrain's wiring), with the KC->APL synapse current nonzero (the spikes drive APL)."""
    r = E.claws_check_one()
    assert r['exact'], r
    for arm in E.SPIKE_ARMS:
        a = r['arms'][arm]
        assert a['drive']['pn_claw_to_apl'] is False and a['steps_compared'] > 0
        assert isinstance(a['Is_sims_max_abs'], float) and a['Is_sims_max_abs'] > 0 and a['apl_max'] > 0
    assert r['arms']['S']['params']['wPNAPL_scale'] == 0.0


def test_score_values_with_tuple_keys_serialize(tmp_path):
    """score.json's values hold the panels keyed by (panel, stage, APL) tuples; json.dumps refused them (01:46,
    2026-12-21). `_str_keys` joins them with '|' and the record writes."""
    vals = {'panels': {'A1-base': {('apl16', 'apl16', 'on'): {'P1': 1.0}, ('apl16', 'apl16', 'off'): [np.float64(2.0)]}},
            'megamat': {1: 'x'}}
    with pytest.raises(TypeError):
        json.dumps(vals)
    out = E._str_keys(vals)
    assert set(out['panels']['A1-base']) == {'apl16|apl16|on', 'apl16|apl16|off'}
    assert out['megamat'] == {'1': 'x'}
    E._write_json(tmp_path / 'score.json', out)
    back = json.loads((tmp_path / 'score.json').read_text())
    assert back['panels']['A1-base']['apl16|apl16|off'] == [2.0]


# ---------------------------------------------------------------------------
# the write-up's tables (pure on planted score records)

def _mega(levels):
    """values.megamat as score.json holds it: name -> half -> wiring -> {stage, pn_dendrite, ...}."""
    return {n: {h: {w: {k: float(v) + (0.01 if h == 'b' else 0.0) + (0.1 if w == 'M1' else 0.0)
                        for k, v in dict(stage=lv, pn_dendrite=lv, pn_bouton=lv, kc_claw=lv, kc_soma=lv).items()}
                    for w in E.SCREEN_WIRINGS} for h in E.HALVES} for n, lv in levels.items()}


def test_writeup_base_of_names_the_scores_bases():
    assert E.writeup_base_of('A1-S') == E.FITTED_NAME and E.writeup_base_of('F-C') == 'family'
    assert E.writeup_base_of('A1-base') is None and E.writeup_base_of('family') is None


def test_stage_rows_levels_and_changes_from_the_base():
    mega = _mega({'A1-base': 1.0, 'A1-Sb': 1.2, 'family': 2.0})
    df = E.stage_rows(mega, E.SCREEN_WIRINGS, 'screen', per_wiring=True)
    assert set(df['reading']) == {'screen_a', 'screen_b'} and set(df['wiring']) == {'real', 'M1', 'mean'}
    r = df[(df['name'] == 'A1-Sb') & (df['reading'] == 'screen_b') & (df['wiring'] == 'mean')].iloc[0]
    assert r['base'] == E.FITTED_NAME and r['stage'] == pytest.approx(1.2 + 0.01 + 0.05)
    assert r['change_stage'] == pytest.approx(0.2) and r['se_stage'] == pytest.approx(0.0)
    b = df[(df['name'] == 'family') & (df['wiring'] == 'mean')]
    assert (b['base'] == '').all() and b['change_stage'].isna().all()
    # a half whose wirings are not all read is left out
    del mega['A1-Sb']['a']['M1']
    df2 = E.stage_rows(mega, E.SCREEN_WIRINGS, 'screen')
    assert not ((df2['name'] == 'A1-Sb') & (df2['reading'] == 'screen_a')).any()
    assert set(df2['wiring']) == {'mean'}


def test_final_stage_rows_from_the_guard():
    v = lambda arm, ref: dict(arm=arm, ref=ref, change=arm - ref, se=0.01, spread=0.02)  # noqa: E731
    finals = {'A1-Sb': dict(guard=dict(against='A1-base', wirings=list(E.ALL_WIRINGS), strength=v(0.82, 0.81),
                                       stages={s: v(0.9, 0.8) for s in E.STAGES},
                                       guard={s: v(1.0, 1.1) for s in E.STAGES}))}
    df = E.final_stage_rows(finals)
    assert set(zip(df['name'], df['reading'])) == {('A1-base', 'all8'), ('A1-Sb', 'all8'), ('A1-base', 'all8_views'),
                                                   ('A1-Sb', 'all8_views')}
    r = df[(df['name'] == 'A1-Sb') & (df['reading'] == 'all8')].iloc[0]
    assert r['stage'] == 0.82 and r['change_stage'] == pytest.approx(0.01) and r['spread_pn_bouton'] == 0.02
    b = df[(df['name'] == 'A1-base') & (df['reading'] == 'all8')].iloc[0]
    assert b['stage'] == 0.81 and b['n'] == 8
    assert E.final_stage_rows({'A1-Sb': dict(cls=None)}).empty


def test_apl16_summary_by_reading_with_the_bases_named():
    rows = []
    for w in E.ALL_WIRINGS:
        rows.append(dict(tag=f'base:A1_apl16_{w}', name='base:A1', wiring=w, rate_on=0.068, rate_rho_on=0.6,
                         cal_loss=0.07, realism_flag=np.nan))
    for w in E.SCREEN_WIRINGS:
        rows.append(dict(tag=f'F-S_apl16_{w}', name='F-S', wiring=w, rate_on=0.067, rate_rho_on=0.5 if w == 'real'
                         else 0.3, cal_loss=0.06, realism_flag='response rate rho' if w == 'M1' else np.nan))
    s = E.apl16_summary(E.apl16_names(pd.DataFrame(rows)))
    assert set(zip(s['name'], s['reading'])) == {(E.FITTED_NAME, 'screen'), (E.FITTED_NAME, 'all8'), ('F-S', 'screen')}
    r = s[(s['name'] == 'F-S')].iloc[0]
    assert r['rate_rho_on_min'] == 0.3 and r['rate_rho_on_mean'] == pytest.approx(0.4) and r['n_flagged'] == 1
    assert json.loads(r['flags']) == {'M1': 'response rate rho'} and r['base'] == 'family'
    assert s[(s['name'] == E.FITTED_NAME) & (s['reading'] == 'all8')].iloc[0]['n'] == 8


def test_hold_rows_factors_bounds_and_the_boutons_share():
    reads = pd.DataFrame([dict(base='A1', arm='S', panel='megamat', wiring=w, thr_factor=1.0, apl_factor=f,
                               at_bound_thr=False, at_bound_apl=b, hold_n_sims=n, rate_on=0.0915, rate_off=0.2,
                               bouton_share=0.35, seconds=100.0, peak_rss_gb=11.0)
                          for w, f, b, n in (('M1', 1.6, False, 5), ('real', 2.1, 'True', 13))])
    share = {'A1-S_real': 0.35, 'A1-S_M1': 0.33, 'A1-base_real': 0.43, 'A1-base_M1': 0.39, 'F-base_real': 0.75,
             'F-base_M1': 0.71}
    f = E.hold_rows(reads.assign(base='F'), share).iloc[0]
    assert f['name'] == 'F-S' and f['base'] == 'family' and f['base_bouton_share_screen'] == pytest.approx(0.73)
    h = E.hold_rows(reads, share).iloc[0]
    assert h['name'] == 'A1-S' and h['base'] == E.FITTED_NAME and h['wirings'] == 'real,M1'
    assert h['apl_factor_real'] == 2.1 and h['apl_factor_M1'] == 1.6 and h['apl_factor_min'] == 1.6
    assert h['thr_factor_min'] == h['thr_factor_max'] == 1.0 and h['at_bound'] and h['hold_n_sims_max'] == 13
    assert h['bouton_share_screen'] == pytest.approx(0.34) and h['base_bouton_share_screen'] == pytest.approx(0.41)


def test_prediction_rows_against_the_entrys_row():
    mega = _mega({'A1-base': 1.0, 'A1-C': 1.02, 'family': 2.0, 'F-S': 2.1})
    p = E.prediction_rows(mega)
    assert set(p['name']) == {'A1-C', 'F-S'} and set(p['key']) == set(E.PREDICTION_TOLERANCES)
    assert len(p) == 2 * len(E.HALVES) * len(E.SCREEN_WIRINGS) * len(E.PREDICTION_TOLERANCES)
    c = p[(p['name'] == 'A1-C') & (p['key'] == 'stage')]
    assert c['within'].all() and c['change'].round(6).eq(0.02).all()
    assert not p[(p['name'] == 'A1-C') & (p['key'] == 'pn_dendrite')]['within'].any()   # 'unchanged' is 0 exactly
    assert not p[(p['name'] == 'F-S') & (p['key'] == 'stage')]['within'].any()


def test_lane_summary():
    reads = pd.DataFrame([dict(lane='viki-1', wave='M', host='viki', time='2026-12-21 01:20', threads=16,
                               queue_commit='c1'),
                          dict(lane='viki-1', wave='M', host='viki', time='2026-12-21 01:42', threads=16,
                               queue_commit='c1'),
                          dict(lane='hal-1', wave='gated', host='hal', time='2026-12-21 01:58', threads=16,
                               queue_commit='c2')])
    s = E.lane_summary(reads)
    assert [(x['lane'], x['wave'], x['n']) for x in s] == [('hal-1', 'gated', 1), ('viki-1', 'M', 2)]
    assert s[1]['first'] == '2026-12-21 01:20' and s[1]['last'] == '2026-12-21 01:42' and s[1]['threads'] == [16]
    assert E.lane_summary(pd.DataFrame()) == []


def test_part_writeup_waits_on_the_score(monkeypatch):
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(sha256='L'))
    with pytest.raises(FileNotFoundError, match='no score'):
        E.part_writeup(log=lambda *a: None)
