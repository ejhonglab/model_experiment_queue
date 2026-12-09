"""Tests of experiments/E167_score.py (E167's score, its rulings' record, the score identity and step 0's side table) on
planted values: the classes' ladder and its agreement with E136's, ruling 7's near-ties, a form's class from its two
draws, "told apart", the step-1 pattern table, "carries a hold" on a male calyx, the outcomes, the score identity's
rule with its near-ties of record, the references' shares against the shares of record, the rulings' record round
trip (with the first rulings' text checked) and the score refusing without it. The checks against the shared results (the
classes of record, the note's texts) skip where the shared directory is not mounted. No model is built or run."""
import hashlib
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E136_stage_population_fit as F
from experiments import E167_calyx_neighbourhood_kckc as M
from experiments import E167_score as S

STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
T = list(M.HEMI_WIRINGS)


def _cmp(changes, spread):
    return F.compare({w: c for w, c in zip(T, changes)}, {w: 0.0 for w in T}, spread, T)


def _rec(m=(-0.10, -0.11, -0.09, -0.10), stage=0.0, panels=None, guard=0.0, spread=0.05, cls=None, reasons=()):
    """A class record as E136's `classify` writes it: the megamat change, each stage's, each held-out panel's (or
    `panels`: key -> changes) and the guard's, all against spread `spread`."""
    pn = {'/'.join(k): _cmp((panels or {}).get('/'.join(k), [0.0] * 4), spread) for k in F.HOLDS_PANELS}
    st = {s: _cmp([stage] * 4, spread) for s in STAGES}
    gd = {s: _cmp([guard] * 4, spread) for s in STAGES}
    gd.update({'/'.join(k): _cmp([0.0] * 4, spread) for k in F.SCORED_PANELS})
    rec = dict(megamat=_cmp(m, spread), stages=st, panels=pn, guard=gd, panel_missing=[], reasons=list(reasons))
    stage_worse = any(x['worse_than_spread'] for x in st.values())
    guard_worse = any(gd[s]['worse_than_spread'] for s in STAGES)
    panel_worse = any(x['worse_than_spread'] for x in pn.values())
    rec['cls'] = cls or S.ladder(bool(reasons), rec['megamat']['improves'], stage_worse, guard_worse, panel_worse, False)
    return rec


# ---------------------------------------------------------------------------
# the ladder and near-ties

def test_ladder_is_e136s():
    assert S.ladder(False, True, False, False, False, False) == 'holds'
    assert S.ladder(False, True, False, False, True, False) == 'megamat only'
    assert S.ladder(False, True, False, False, False, True) == 'improves (held-out panels not all read)'
    assert S.ladder(False, True, True, False, False, False) == "one stage at another's cost"
    assert S.ladder(False, True, False, True, False, False) == "strength at another view's cost"
    assert S.ladder(False, False, False, False, True, False) == 'does not improve'
    assert S.ladder(True, True, False, False, False, False) == 'no class'
    # the planted records' classes are E136's ladder on their outcomes
    for r in (_rec(), _rec(panels={'validation2/validation2/on': [0.08] * 4}), _rec(stage=0.06), _rec(m=(0.0,) * 4)):
        assert S.as_scored(r, STAGES) == r['cls']
        assert S.near_tie_of(r, STAGES)['ladder_agrees']


def test_near_tie_on_the_deciding_margin():
    # holds by a wide margin everywhere: no near-tie
    r = _rec()
    nt = S.near_tie_of(r, STAGES)
    assert r['cls'] == 'holds' and nt['near_tie'] is False
    assert {d['name'] for d in nt['deciding']} >= {'megamat', 'stage/kc_soma', 'panel/apl16/apl16/on'}
    # a held-out panel just inside its spread (0.045 against 0.05) with changes that spread over the wirings: the
    # margin 0.005 is under the SE over the wirings, a near-tie
    r = _rec(panels={'apl16/apl16/on': [0.0, 0.03, 0.06, 0.09]})
    nt = S.near_tie_of(r, STAGES)
    assert r['cls'] == 'holds' and nt['near_tie'] is True
    assert nt['closest']['name'] == 'panel/apl16/apl16/on'
    d = [x for x in nt['deciding'] if x['name'] == 'panel/apl16/apl16/on'][0]
    assert d['margin'] == pytest.approx(0.005) and d['se_wirings'] == pytest.approx(np.std([0, .03, .06, .09], ddof=1) / 2)
    assert d['flipped_class'] == 'megamat only'
    # 'megamat only' on one panel: only that panel decides among the panels
    r = _rec(panels={'validation2/validation2/on': [0.2] * 4})
    names = {d['name'] for d in S.near_tie_of(r, STAGES)['deciding'] if d['role'] == 'panel'}
    assert r['cls'] == 'megamat only' and names == {'panel/validation2/validation2/on'}
    # no class: no near-tie is read
    assert S.near_tie_of(_rec(reasons=('a hold fails: x',)), STAGES)['near_tie'] is None


# ---------------------------------------------------------------------------
# two draws, told apart, the pattern table

def test_form_class_from_two_draws():
    h = dict(cls='holds', near_tie=False)
    assert S.form_class([h, h])['state'] == S.HOLDS_BEYOND == 'holds beyond a near-tie'
    fc = S.form_class([h, dict(cls='megamat only', near_tie=False)])
    assert fc['cls'] is None and fc['state'] == 'undetermined' and fc['near_tie'] is True
    d = dict(cls='does not improve', near_tie=False)
    assert S.form_class([d, d])['state'] == 'does not hold'
    # another class as a near-tie in a draw: neither holds nor does not hold (the second rulings' point 3)
    assert S.form_class([d, dict(d, near_tie=True)])['state'] == 'undetermined'
    nc = S.form_class([dict(cls='no class', near_tie=None, as_scored='holds')] * 2)
    assert nc['state'] == 'no class' and nc['as_scored'] == ['holds', 'holds']
    assert S.form_class([h, None])['state'] == 'reads missing'
    assert S.form_class([h, dict(cls='reads missing')])['state'] == 'reads missing'
    assert S.form_class([h])['state'] == S.HOLDS_BEYOND                # one draw (x1, a male feature)


def test_form_class_holds_as_a_near_tie():
    """The second rulings' point 1: a hold shared by every draw is beyond a near-tie in every draw or as a near-tie;
    both read as holding, and a near-tie in one draw is enough for the second."""
    h, hn = dict(cls='holds', near_tie=False), dict(cls='holds', near_tie=True)
    for recs in ([h, hn], [hn, h], [hn, hn], [hn]):
        fc = S.form_class(recs)
        assert fc['state'] == S.HOLDS_NEAR == 'holds as a near-tie'
        assert fc['cls'] == 'holds' and fc['near_tie'] is True and fc['state'] in S.HOLDING
    assert S.form_class([h, h])['near_tie'] is False and S.form_class([h, h])['state'] in S.HOLDING
    # the class 'holds' in one draw only: the draws differ, whatever the near-ties
    assert S.form_class([hn, dict(cls='megamat only', near_tie=True)])['state'] == 'undetermined'


def _vals(diffs, spread=0.05):
    """Per-wiring values of names 'a' (0 everywhere) and 'b' (a + diff on each panel of TOLD_PANELS)."""
    mega = {'a': {w: dict(stage=0.0, **{s: 0.0 for s in STAGES}) for w in T},
            'b': {w: dict(stage=diffs.get('megamat', 0.0), **{s: 0.0 for s in STAGES}) for w in T}}
    pv = {'a': {k: {w: 0.0 for w in T} for k in F.SCORED_PANELS},
          'b': {k: {w: diffs.get('/'.join(k), 0.0) for w in T} for k in F.SCORED_PANELS}}
    spreads = {'stage': spread, **{s: spread for s in STAGES}, **{'/'.join(k): spread for k in F.SCORED_PANELS}}
    return dict(mega=mega, pv=pv), spreads


def test_told_apart_needs_the_same_panel_and_direction_in_both_draws():
    v1, sp = _vals({'apl16/apl16/on': 0.08})
    v2, _ = _vals({'apl16/apl16/on': 0.06})
    v3, _ = _vals({'apl16/apl16/on': -0.08})
    v4, _ = _vals({'validation2/validation2/on': 0.08})
    a = [S.versus(v, 'b', 'a', T, sp, S.TOLD_PANELS) for v in (v1, v2, v3, v4)]
    assert a[0]['apl16/apl16/on']['beyond'] and a[0]['apl16/apl16/on']['diff'] == pytest.approx(0.08)
    assert S.told_apart([a[0], a[1]]) == dict(told_apart=True, panels=['apl16/apl16/on'], complete=True)
    assert S.told_apart([a[0], a[2]])['told_apart'] is False             # opposite directions
    assert S.told_apart([a[0], a[3]])['told_apart'] is False             # different panels
    assert S.told_apart([a[0]])['told_apart'] is True                    # x1: one draw
    inside, _ = _vals({'apl16/apl16/on': 0.04})
    assert S.told_apart([S.versus(inside, 'b', 'a', T, sp, S.TOLD_PANELS)])['told_apart'] is False
    # a name not read on a panel: not complete, no answer
    part = dict(mega=v1['mega'], pv={'a': v1['pv']['a'], 'b': {}})
    assert S.told_apart([S.versus(part, 'b', 'a', T, sp, S.TOLD_PANELS)])['told_apart'] is None


def test_pattern_rows():
    H_, HN, N_ = dict(state=S.HOLDS_BEYOND), dict(state=S.HOLDS_NEAR), dict(state='does not hold')
    yes, no = dict(told_apart=True), dict(told_apart=False)
    assert [p[2] for p in S.PATTERNS] == ['a', 'a', 'a', 'neither', 'b', 'neither, or (d)']
    for h in (H_, HN):                                                  # either hold state reads as "holds"
        assert S.pattern_row(h, N_, yes, no, no) == (0, 'a')
        assert S.pattern_row(h, H_, no, no, no) == (1, 'a')
        assert S.pattern_row(h, HN, no, no, no) == (1, 'a')
        assert S.pattern_row(N_, h, no, no, no) == (3, 'neither')
    assert S.pattern_row(N_, N_, no, yes, yes) == (4, 'b')
    assert S.pattern_row(N_, N_, no, yes, no) == (5, 'neither, or (d)')
    assert S.pattern_row(dict(state='undetermined'), H_, no, no, no)[0] == 5
    assert S.pattern_row(dict(state='undetermined'), HN, no, no, no)[0] == 5
    assert S.pattern_row(dict(state='no class'), N_, yes, yes, yes)[0] == 5


def test_pattern_added_row():
    """The second rulings' point 5: DA holds and ZP anything else is (a), checked after the first two rows."""
    yes, no = dict(told_apart=True), dict(told_apart=False)
    i, letter = S.PATTERNS[2][:2], S.PATTERNS[2][2]
    assert i == ('holds', 'anything else') and letter == 'a'
    for da in (dict(state=S.HOLDS_BEYOND), dict(state=S.HOLDS_NEAR)):
        # ZP does not hold but is not told apart from DA (or that test not complete), draws that differ, no class,
        # another class as a near-tie, reads missing
        for zp, vs in ((dict(state='does not hold'), no), (dict(state='does not hold'), dict(told_apart=None)),
                       (dict(state='undetermined'), yes), (dict(state='no class'), yes),
                       (dict(state='reads missing'), no)):
            assert S.pattern_row(da, zp, vs, no, no) == (2, 'a')
        # the first two rows come first
        assert S.pattern_row(da, dict(state='does not hold'), yes, no, no)[0] == 0
        assert S.pattern_row(da, dict(state=S.HOLDS_NEAR), no, no, no)[0] == 1
    # with DA not read as holding, the last row stands
    for da in ('undetermined', 'no class'):
        assert S.pattern_row(dict(state=da), dict(state='undetermined'), no, yes, yes)[0] == 5


def test_pattern_firmness():
    """The second rulings' point 1: a row's reading is "as a near-tie" where the counted matrix's hold is a near-tie or
    a form the row reads as holding holds as one, with its texts."""
    H_, HN, N_ = dict(state=S.HOLDS_BEYOND), dict(state=S.HOLDS_NEAR), dict(state='does not hold')
    c_near, c_firm = dict(cls='holds', near_tie=True), dict(cls='holds', near_tie=False)
    f = S.pattern_firmness(1, H_, H_, c_near)
    assert f['as_near_tie'] and f['text'] == S.FIRMNESS_TEXTS['holding']
    f = S.pattern_firmness(S.ROW_B, N_, N_, c_near)
    assert f['as_near_tie'] and f['text'] == S.FIRMNESS_TEXTS['b']
    assert S.pattern_firmness(S.ROW_B, N_, N_, c_firm) == dict(as_near_tie=False, why=[], text=None)
    # a form read as holding that holds as a near-tie, with the counted matrix's hold beyond one
    f = S.pattern_firmness(2, HN, N_, c_firm)
    assert f['as_near_tie'] and f['why'] == ['DA holds as a near-tie'] and f['text'] is None
    # ZP's near-tie does not count where the row does not read ZP as holding
    assert not S.pattern_firmness(0, H_, HN, c_firm)['as_near_tie']
    assert S.pattern_firmness(3, N_, HN, c_firm)['why'] == ['ZP holds as a near-tie']
    # every row is "as a near-tie" with these references (the counted matrix's holds are near-ties); the last row has
    # no text
    assert all(S.pattern_firmness(i, N_, N_, c_near)['as_near_tie'] for i in range(len(S.PATTERNS)))
    assert S.pattern_firmness(5, N_, N_, c_near)['text'] is None


def _form(state, cls=None):
    return dict(state=state, cls=cls, near_tie=state == S.HOLDS_NEAR)


def _reading(letter='b', row=5, as_near_tie=True, refs_near=True):
    text = S.FIRMNESS_TEXTS['b' if letter == 'b' else 'holding'] if as_near_tie else None
    return dict(patterns={S.DECIDES: dict(letter=letter, row=row, as_near_tie=as_near_tie, firmness_text=text),
                          S.DESCRIBES: dict(letter=None, row=6)},
                forms={'DA-D5.8': _form('does not hold'), 'ZP-D5.8': _form('does not hold')},
                counted={d: dict(name=c, cls='holds' if d != 'D1' else 'megamat only', near_tie=refs_near)
                         for d, c in S.COUNTED.items()})


def test_outcomes_and_carries():
    reading = _reading()
    carry = {'L-KD-D1.8': dict(calyx='L', feature='KD', form=_form(S.HOLDS_BEYOND, 'holds'), carries=True,
                               own=dict(name='L_D1.8', cls='megamat only', near_tie=True), beside=['x']),
             'R-KS-D5.8': dict(calyx='R', feature='KS', form=_form('does not hold'), carries=False,
                               own=dict(name='R_D5.8', cls='holds', near_tie=True))}
    oc = S.outcomes(reading, carry, {}, {})
    assert oc['step1'] == 'b' and oc['step1_as_near_tie'] is True and oc['step1_text'] == S.FIRMNESS_TEXTS['b']
    assert oc['c'] is True and oc['d'] is False and oc['c_through'] == ['KD'] and oc['c_beside'] == {'L-KD-D1.8': ['x']}
    assert oc['kd_text'] == list(S.KD_TEXT) and oc['kd_right_alone'] is False
    assert oc['references_holding_beyond_near_tie'] == []
    assert set(oc['references_holding_as_near_tie']) == {'H/D1.8_inhadd1000', 'H/D5.8_inhadd1000', 'R/R_D5.8'}
    assert oc['not_thereby_better'] == S.NOT_THEREBY_BETTER and 'd_beside_letter' not in oc
    # nothing holds among the arms beyond a near-tie (a male feature holding as one does not count): (d), beside the
    # letter with its text
    carry['L-KD-D1.8'].update(form=_form(S.HOLDS_NEAR, 'holds'), carries=False)
    oc = S.outcomes(reading, carry, {}, {})
    assert oc['c'] is False and oc['d'] is True and oc['d_arms_only'] is True
    assert oc['holds_as_near_tie'] == ['L-KD-D1.8'] and oc['holds_beyond_near_tie'] == []
    assert oc['d_beside_letter'] == S.D_BESIDE_LETTER and 'not_thereby_better' not in oc
    # a read missing: (d) not given yet
    reading['forms']['ZP-D5.8'] = _form('reads missing')
    assert S.outcomes(reading, carry, {}, {})['d'] is None


def test_d_of_record_counts_the_references():
    """The second rulings' point 2: (d) of record is the value with the references counted ('d', the same as
    'd_with_references'); the value over E167's arms alone beside."""
    carry = {'L-KD-D1.8': dict(calyx='L', feature='KD', form=_form('does not hold'), carries=False,
                               own=dict(name='L_D1.8', cls='megamat only', near_tie=False))}
    # the references as ruled: every hold a near-tie, so the two values agree
    oc = S.outcomes(_reading(letter='neither, or (d)', row=6), carry, {}, {})
    assert oc['d'] is True and oc['d_with_references'] is True and oc['d_arms_only'] is True
    assert oc['d_of_record'] == 'd_with_references' and oc['step1'] == 'neither' and oc['step1_as_near_tie'] is None
    # planted: the counted matrix holds beyond a near-tie, so (d) of record does not apply while the arms alone give it
    oc = S.outcomes(_reading(letter='neither, or (d)', row=6, refs_near=False), carry, {}, {})
    assert oc['d'] is False and oc['d_with_references'] is False and oc['d_arms_only'] is True
    assert oc['references_holding_beyond_near_tie'] == ['H/D1.8_inhadd1000', 'H/D5.8_inhadd1000']
    # a male calyx's own matrix holding beyond a near-tie does the same
    carry['L-KD-D1.8']['own'] = dict(name='L_D1.8', cls='holds', near_tie=False)
    oc = S.outcomes(_reading(letter='neither, or (d)', row=6), carry, {}, {})
    assert oc['d'] is False and oc['d_arms_only'] is True and oc['references_holding_beyond_near_tie'] == ['L/L_D1.8']
    # an arm holding beyond a near-tie: not (d) either way
    carry['L-KD-D1.8'].update(own=dict(name='L_D1.8', cls='megamat only', near_tie=False),
                              form=_form(S.HOLDS_BEYOND, 'holds'), carries=True)
    oc = S.outcomes(_reading(letter='neither, or (d)', row=6), carry, {}, {})
    assert oc['d'] is False and oc['d_arms_only'] is False


def test_ruling_9_follow_up_rows():
    """Ruling 9's follow-up for the second row and the added row, with (d) said beside it where it applies."""
    oc = S.outcomes(_reading(letter='a', row=2), {}, {}, {})
    assert oc['ruling_9_follow_up'].startswith('both forms hold') and oc['d'] is True
    assert oc['ruling_9_follow_up'].endswith('(d) applies, and is said beside it')
    assert oc['d_beside_letter'] == S.D_BESIDE_LETTER and oc['step1_text'] == S.FIRMNESS_TEXTS['holding']
    oc = S.outcomes(_reading(letter='a', row=3), {}, {}, {})
    assert 'ZP, the form nearest that shuffle, gave no reading' in oc['ruling_9_follow_up']
    assert 'ruling_9_follow_up' not in S.outcomes(_reading(letter='a', row=1), {}, {}, {})


def test_carries_reads_the_own_matrix(monkeypatch):
    """Ruling 8: a feature carries a hold where it holds beyond a near-tie and the own matrix does not; where the own
    matrix holds, only the difference is read."""
    v, sp = _vals({})
    vals = dict(v, parts={})
    vals['mega']['L-KD-D1.8'] = vals['mega'].pop('b')
    vals['pv']['L-KD-D1.8'] = vals['pv'].pop('b')
    vals['mega']['L_D1.8'] = vals['mega'].pop('a')
    vals['pv']['L_D1.8'] = vals['pv'].pop('a')
    for k in ('mega', 'pv'):
        vals[k]['R-KD-D1.8'] = vals[k]['L-KD-D1.8']
        vals[k]['R_D1.8'] = vals[k]['L_D1.8']
    classes = {'L-KD-D1.8': dict(cls='holds', near_tie=False), 'L_D1.8': dict(cls='megamat only', near_tie=True),
               'R-KD-D1.8': dict(cls='holds', near_tie=False), 'R_D1.8': dict(cls='holds', near_tie=False)}
    male = {c: dict(classes={k: x for k, x in classes.items() if k.startswith(c)}, vals=vals, wirings=T)
            for c in ('L', 'R')}
    out = S.carries(male, sp, STAGES)
    assert out['L-KD-D1.8']['carries'] is True and out['L-KD-D1.8']['read'] == 'carries a hold'
    # said beside the carry: the own matrix's class a near-tie, the feature not told apart from it (no difference)
    assert out['L-KD-D1.8']['beside'] == ["the own matrix's class (megamat only) is itself a near-tie",
                                          'the feature is not told apart from the own matrix']
    assert out['R-KD-D1.8']['carries'] is False and out['R-KD-D1.8']['read'] == 'difference only'
    assert out['L-KS-D5.8']['carries'] is None                          # reads missing
    # every arm with reads is compared with its own matrix on every panel, not only the first arm (the bug of 12-09)
    for arm in ('L-KD-D1.8', 'R-KD-D1.8'):
        vo = out[arm]['versus_own']
        assert set(S.TOLD_PANELS) <= set(vo['by_panel']) and vo['complete'] and vo['told_apart'] is False
    # a feature that holds as a near-tie does not carry (the second rulings' point 1)
    classes['L-KD-D1.8'] = dict(cls='holds', near_tie=True)
    male['L']['classes'] = {k: x for k, x in classes.items() if k.startswith('L')}
    out = S.carries(male, sp, STAGES)
    assert out['L-KD-D1.8']['carries'] is False and out['L-KD-D1.8']['form']['state'] == S.HOLDS_NEAR
    assert out['L-KD-D1.8']['why'] == 'holds as a near-tie: does not carry' and out['L-KD-D1.8']['beside'] == []


# ---------------------------------------------------------------------------
# the score identity, the rulings' record

def test_score_identity_rule(monkeypatch):
    rec = {v: dict(experiment=e, ruled=c, classes_json=c, agree=True) for v, (e, c) in S.RECORD_CLASSES.items()}
    monkeypatch.setattr(S, 'record_classes', lambda: rec)
    monkeypatch.setattr(S, 'value_checks', lambda h, m: pd.DataFrame(dict(diff=[0.0, 1e-12])))
    got = {v: dict(cls=c, near_tie=S.RECORD_NEAR_TIES.get(v, False)) for v, (_, c) in S.RECORD_CLASSES.items()}
    hemi = dict(classes={v: x for v, x in got.items() if not v.startswith(('L_', 'R_'))})
    male = {c: dict(classes={v: x for v, x in got.items() if v.startswith(c + '_')}) for c in ('L', 'R')}
    out = S.score_identity_of(hemi, male)
    assert out['passes'] and out['values']['within_tol']
    assert out['classes']['D5.8_inhadd1000']['near_tie'] is True and out['classes']['B_inhadd1000']['near_tie_ruled'] is None
    # the references that hold do so as a near-tie (the second rulings' point 1): a hold beyond one fails
    hemi['classes']['D5.8_inhadd1000'] = dict(cls='holds', near_tie=False)
    out = S.score_identity_of(hemi, male)
    assert not out['passes'] and not out['classes']['D5.8_inhadd1000']['passes']
    assert not out['classes']['D5.8_inhadd1000']['near_tie_passes']
    hemi['classes']['D5.8_inhadd1000'] = dict(cls='megamat only', near_tie=True)
    out = S.score_identity_of(hemi, male)
    assert not out['passes'] and not out['classes']['D5.8_inhadd1000']['passes']


def test_record_near_ties_are_the_second_rulings():
    """Every reference whose class of record is 'holds' has a near-tie of record (all near-ties: no reference holds
    beyond one)."""
    holds = {v for v, (_, c) in S.RECORD_CLASSES.items() if c == 'holds'}
    assert set(S.RECORD_NEAR_TIES) == holds and all(S.RECORD_NEAR_TIES.values())


def test_share_check_against_the_shares_of_record():
    krows = [dict(setting=v, calyx='H', wirings='P3', cls_scored='holds', cls_all_flies='holds', share_scored=want,
                  shares={'holds': want}) for v, (_, want) in S.RECORD_SHARES.items()]
    chk = S.share_check(krows)
    assert list(chk.reference) == list(S.RECORD_SHARES) and chk.within_tol.all()
    assert chk.set_index('reference').loc['D5.8_inhadd1000', 'share_of_record'] == 0.260
    krows[2] = dict(krows[2], share_scored=0.262)
    krows = krows[:-1]
    chk = S.share_check(krows).set_index('reference')
    assert not chk.loc['D5.8_inhadd1000', 'within_tol'] and chk.loc['D5.8_inhadd1000', 'diff'] == pytest.approx(0.002)
    assert chk.loc['R_D5.8', 'within_tol'] is None and pd.isna(chk.loc['R_D5.8', 'share_scored'])


def test_record_classes_are_the_rulings():
    """The classes of record (the edits' point 8) are those in E141's and E144's classes.json."""
    try:
        rec = S.record_classes()
    except (FileNotFoundError, OSError):
        pytest.skip('shared results not mounted')
    if any(x['classes_json'] is None for x in rec.values()):
        pytest.skip('classes.json not readable')
    assert all(x['agree'] for x in rec.values()), rec


def test_note_texts_are_verbatim():
    try:
        text = S.edits_text()
    except (FileNotFoundError, OSError):
        pytest.skip('shared directory not mounted')
    assert S.sha256_text(text) == S.EDITS_SHA256
    assert S.sha256_text(S.first_part(text)) == S.EDITS_FIRST_SHA256  # the first rulings unchanged
    assert S.texts_in(text)


def test_first_part():
    text = 'first\n\n' + S.SECOND_HEADING + '\n\nsecond\n'
    assert S.first_part(text) == 'first\n'
    for bad in ('no heading\n', text + S.SECOND_HEADING + '\n'):
        with pytest.raises(ValueError, match='not in it once'):
            S.first_part(bad)


@pytest.fixture
def rulings_paths(monkeypatch, tmp_path):
    first = '# planted edits\n\n' + '\n'.join(S.KD_TEXT) + '\n' + '\n'.join(p[3] for p in S.PATTERNS) + '\n'
    text = first + '\n' + S.SECOND_HEADING + '\n\n' + '\n'.join(S.FIRMNESS_TEXTS.values()) + '\n'
    note = tmp_path / 'edits.md'
    note.write_text(text)
    monkeypatch.setitem(S.PATHS, 'rulings_copy', tmp_path / 'E167_rulings.json')
    monkeypatch.setitem(S.PATHS, 'edits', note)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    (tmp_path / 'results').mkdir()
    monkeypatch.setattr(S, 'EDITS_SHA256', hashlib.sha256(text.encode()).hexdigest())
    monkeypatch.setattr(S, 'EDITS_FIRST_SHA256', hashlib.sha256(first.encode()).hexdigest())
    return text


def test_rulings_record_round_trip(rulings_paths, monkeypatch):
    lock = dict(sha256='l' * 64)
    rec = S.write_rulings(lock_sha256=lock['sha256'])
    assert rec['rulings']['text'] == rulings_paths and rec['lock_sha256'] == lock['sha256']
    assert rec['rulings']['first_part']['sha256'] == S.EDITS_FIRST_SHA256
    assert rec['rulings']['added_predictions'] == list(S.ADDED_PREDICTIONS)
    assert set(rec) >= {'experiment', 'rulings', 'lock_sha256', 'host', 'time', 'commits'}
    got = S.require_rulings(check_git=False, lock=lock)
    assert len(got['sha256']) == 64 and got['rulings']['applied'] == S.APPLIED
    assert (S.results_dir() / S.RULINGS_NAME).read_bytes() == S.rulings_copy().read_bytes()
    with pytest.raises(PermissionError, match='another lock'):
        S.require_rulings(check_git=False, lock=dict(sha256='x' * 64))
    monkeypatch.setitem(S.APPLIED, 'lock', 'changed')
    with pytest.raises(ValueError, match='APPLIED'):
        S.require_rulings(check_git=False, lock=lock)


def test_rulings_refuse_a_changed_note(rulings_paths):
    lock = dict(sha256='l' * 64)
    S.write_rulings(lock_sha256=lock['sha256'])
    S.edits_path().write_text(rulings_paths + 'an added line\n')
    with pytest.raises(PermissionError, match='changed since'):
        S.require_rulings(check_git=False, lock=lock)
    with pytest.raises(ValueError, match='not the one ruled'):
        S.rulings_contents(lock_sha256=lock['sha256'])


def test_rulings_refuse_changed_first_rulings(rulings_paths, monkeypatch):
    """The text above the second rulings' heading must be the first rulings as ruled at 10:30."""
    changed = rulings_paths.replace('# planted edits', '# planted edits, changed')
    S.edits_path().write_text(changed)
    monkeypatch.setattr(S, 'EDITS_SHA256', hashlib.sha256(changed.encode()).hexdigest())
    with pytest.raises(ValueError, match="not the first rulings'"):
        S.rulings_contents(lock_sha256='l' * 64)


def test_score_refuses_without_the_rulings(monkeypatch, tmp_path):
    monkeypatch.setitem(S.PATHS, 'rulings_copy', tmp_path / 'E167_rulings.json')
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(sha256='abc'))
    with pytest.raises(PermissionError, match='no rulings record'):
        S.require_rulings()
    with pytest.raises(PermissionError, match='no rulings record'):
        S.part_score()


# ---------------------------------------------------------------------------
# step 0's side table

def test_kc_row_reads_rows_as_inputs():
    ids = pd.Index([10, 11, 12, 13])
    A = np.array([[0, 2, 2, 0], [1, 0, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0]], dtype=float)
    X = pd.DataFrame(A, index=ids, columns=ids)
    t = pd.Series(['g', 'ab', 'ab', 'g'], index=ids)
    r = S.kc_row(X, t, 10)
    assert r == dict(kc_id=10, kc_type='g', inputs=2, outputs=2, summed_input=4.0, times_mean=pytest.approx(4 / 1.5),
                     share_of_total=pytest.approx(4 / 6))
    assert list(S._partners(X)) == [2, 1, 1, 0]
