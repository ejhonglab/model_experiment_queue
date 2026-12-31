"""Tests of the Summary's stage-target progress plot (reports/summary_stage_progress_plot.py) on planted points: the
stage error's root mean square, each experiment's point (lowest filled, else lowest hollow), the staircase over filled
points only, no point for undrawn variants, and the figure's data; each adapter from E139 on, on small planted tables
in its experiment's layout; the table route against E139's own classes, E161's all-eight records, E162's gates and
E163's and E164's classes against their tables, and E163's and E164's points, on the shared tables (skipped where they
are not mounted)."""
import html
import json
import re
from datetime import datetime

import numpy as np
import pandas as pd
import pytest

from reports import summary_progress_plot as SP
from reports import summary_stage_progress_plot as S


def test_per_wiring():
    rows = pd.DataFrame([dict(wiring=w, stage=s, view_strength=v) for w, vals in (('real', (1, 1, 1, 1)),
                                                                                   ('P1', (2, 2, 2, 2)))
                         for s, v in zip(S.STAGES, vals)])
    p = S._per_wiring(rows)
    assert p.loc['P1', 'stage_error'] == pytest.approx(2.0) and p.kc_soma.mean() == pytest.approx(1.5)
    rows.loc[(rows.wiring == 'real') & (rows.stage == 'pn_dendrite'), 'view_strength'] = 3.0
    assert S._per_wiring(rows).loc['real', 'stage_error'] == pytest.approx(np.sqrt((9 + 3) / 4))
    assert S._per_wiring(rows[rows.stage != 'kc_soma']).empty


def test_collect_and_figure(monkeypatch, tmp_path):
    idx = pd.DataFrame([dict(exp='E134', name='the models as populations (design)', completed=datetime(2026, 11, 24, 15)),
                        dict(exp='E135', name='the antennal lobe (design)', completed=datetime(2026, 11, 25, 7)),
                        dict(exp='E139', name='the ladder (design)', completed=datetime(2026, 11, 26, 10))])
    monkeypatch.setattr(SP, 'experiment_index', lambda: idx)
    # the series' spreads, from E136's classes.json
    (tmp_path / 'classes.json').write_text(json.dumps(dict(spreads=dict(stage=0.02, kc_soma=0.057))))
    monkeypatch.setattr(S, '_e136_dir', lambda: tmp_path)
    P = S._point
    monkeypatch.setattr(S, 'ADAPTERS', {
        'E134': lambda: [P('E134', 'family', 'stage_error', 0.92, 'all'), P('E134', 'family', 'kc_soma', 0.84, 'all'),
                         P('E134', 'family', 'apl_loss', 0.06, 'all'),
                         P('E134', 'reference', 'stage_error', np.nan, 'one wiring', drawn=False)],
        'E135': lambda: [P('E135', 'imposed', 'stage_error', 0.97, 'all', filled=False, why='dendrites set'),
                         P('E135', 'route 2', 'stage_error', 0.90, 'real', drawn=False, why='one wiring'),
                         P('E135', 'imposed', 'kc_soma', 1.06, 'all'), P('E135', 'R1', 'kc_soma', 1.56, 'all')],
        # new bests: inside the stage error's spread, beyond the KC somata's, and on the APL effect, which has none
        'E139': lambda: [P('E139', 'B', 'stage_error', 0.91, 'T'), P('E139', 'B', 'kc_soma', 0.70, 'T'),
                         P('E139', 'B', 'apl_loss', 0.05, 'T')],
        'E136': lambda: [P('E136', 'A0', 'stage_error', 0.908, 'T', filled=False, why='no class', arm=1.039,
                           family=1.049, change=-0.010, se=0.010, bar=-0.020, cls='no class', control_fall=0.04,
                           where='T'),
                         P('E136', 'A3', 'stage_error', 0.95, 'T', arm=1.08, family=1.049, change=0.03, se=0.01,
                           bar=-0.02, cls='does not improve', control_fall=0.04, where='T')]})
    pts = S.collect()
    assert set(pts.exp) == {'E134', 'E135', 'E139'}         # E136 is not completed
    nb = pts[pts.new_best].set_index(['exp', 'series'])
    # a series' first best has no step; a step inside the spread is a near-tie, one beyond it is not; no spread, no tie
    assert np.isnan(nb.loc[('E134', 'stage_error'), 'step']) and nb.loc[('E134', 'stage_error'), 'near_tie_step'] is None
    s = nb.loc[('E139', 'stage_error')]
    assert s.step == pytest.approx(0.01) and s.spread == pytest.approx(0.02) and s.near_tie_step is True
    s = nb.loc[('E139', 'kc_soma')]
    assert s.step == pytest.approx(0.14) and s.spread == pytest.approx(0.057) and s.near_tie_step is False
    s = nb.loc[('E139', 'apl_loss')]
    assert s.step == pytest.approx(0.01) and np.isnan(s.spread) and s.near_tie_step is None
    assert pts[pts.exp == 'E134'].name.iloc[0] == 'the models as populations'
    b = pts[pts.best_of_exp].set_index(['exp', 'series'])
    assert ('E134', 'stage_error') in b.index and b.loc[('E134', 'stage_error'), 'new_best']
    # route 2 has no point; the hollow imposed arm is E135's point, and the staircase does not step on it
    assert b.loc[('E135', 'stage_error'), 'variant'] == 'imposed' and not b.loc[('E135', 'stage_error'), 'filled']
    assert not b.loc[('E135', 'stage_error'), 'new_best']
    assert b.loc[('E135', 'stage_error'), 'running_best'] == pytest.approx(0.92)
    assert b.loc[('E135', 'kc_soma'), 'variant'] == 'imposed'
    pts = S.collect(include=['E136'])
    e = pts[(pts.exp == 'E136') & pts.best_of_exp].iloc[0]
    # the filled A3 is E136's point although the hollow A0 is lower; it is not a new best (0.95 > 0.91)
    assert e.variant == 'A3' and e['name'].endswith('(running)') and not e.new_best
    fig = S.plot_html(pts, dict(stage_error=0.32, stage_min=0.30, stage_max=0.34, apl_loss=0.039, apl_pattern=0.029),
                      dict(stage_error=0.918, kc_soma=0.84))
    panels = json.loads(html.unescape(re.search(r"data-panels='(.*?)'>", fig, re.S).group(1)))
    assert [p['key'] for p in panels] == ['stage', 'apl']
    st = {s['key']: s for p in panels for s in p['series']}
    pe = st['stage_error']['points']
    assert [p['value'] for p in pe] == [0.92, 0.97, 0.91, 0.95] and [p['filled'] for p in pe] == [True, False, True,
                                                                                                    True]
    assert pe[3]['fit']['cls'] == 'does not improve' and pe[3]['level'] == pytest.approx(0.918)
    assert [r['y'] for r in panels[0]['refs']] == [1.0, 0.32]
    # the popup's words for each new best, and the table's step for each series' latest
    assert pe[0]['new_words'] == 'a new best at the time' and pe[1]['new_words'] == pe[3]['new_words'] == ''
    assert pe[2]['new_words'] == ("a new best at the time, by 0.010: inside the family's spread there (0.020), a "
                                  "near-tie with the best before it")
    ks = [p for p in st['kc_soma']['points'] if p['new']][-1]
    assert ks['new_words'] == "a new best at the time, by 0.140: beyond the family's spread there (0.057)"
    al = [p for p in st['apl_loss']['points'] if p['new']][-1]
    assert al['new_words'] == 'a new best at the time, by 0.010'
    assert '<th>step from the best before it</th>' in fig
    for label, cell in (('the megamat stage error, strength by odor',
                         "0.010, inside the family's spread (0.020): a near-tie"),
                        ('KC somata, strength by odor', "0.140, beyond the family's spread (0.057)"),
                        ('the APL-effect loss, calibrated readout', '0.010')):
        assert re.search(re.escape(f'<tr><td>{html.escape(label)}</td>') + r'(?:(?!</tr>).)*<td>'
                         + re.escape(html.escape(cell)) + '</td></tr>', fig), label
    assert "a near-tie with the best before it; the popups and the table say which each step is." in fig


# ---------------------------------------------------------------------------
# the adapters from E139 on, on small planted tables in the layout of each experiment's results folder

LV = dict(stage_error=0.9, pn_dendrite=0.9, pn_bouton=1.0, kc_claw=0.8, kc_soma=0.8, validation2=1.0, cmix=0.7,
          apl16_on=1.0, apl16_off=1.1, apl_loss=0.06, apl_pattern=0.05)
SPREADS = dict(stage=0.02, pn_dendrite=0.04, pn_bouton=0.015, kc_claw=0.017, kc_soma=0.057,
               **{'validation2/validation2/on': 0.04, 'mixtures/cmix/on': 0.03, 'apl16/apl16/on': 0.05,
                  'apl16/apl16/off': 0.09})


@pytest.fixture
def results(monkeypatch, tmp_path):
    monkeypatch.setattr(S, 'RESULTS', tmp_path)
    monkeypatch.setattr(S, 'levels', lambda: dict(LV))
    monkeypatch.setattr(S, '_e136_dir', lambda: tmp_path / 'E136_stage_population_fit' / 'measure_strength')
    return tmp_path


def _cmp(change, se=0.01, arm=1.0, ref=1.1):
    return dict(n=4, complete=True, changes=[change] * 4, change=change, se=se, spread=2 * se, arm=arm, ref=ref)


def _class_rec(change, cls='megamat only', **extra):
    return dict(megamat=_cmp(change), stages={s: _cmp(change / 2) for s in S.STAGES},
                panels={k: _cmp(0.01) for k in S.E136_PANELS.values()}, cls=cls, reasons=[], control_fall=None,
                **extra)


def _mega(rows, key='variant', halves=('all', 'held')):
    """score_megamat rows: per variant a value per wiring ('stage' and every stage), plus the summary rows."""
    out = []
    for name, val in rows.items():
        for half in halves:
            for w in [*S.WIRINGS, 'mean_T', 'common']:
                v = val(w) if callable(val) else val
                out.append({key: name, 'half': half, 'wiring': w, 'stage': v, **{s: v for s in S.STAGES}})
    return pd.DataFrame(out)


def _panels(rows, key='arm', wirings=S.WIRINGS):
    return pd.DataFrame([{key: name, 'stage': 'kc_soma', 'panel': pan, 'condition': cond, 'wiring': w,
                          'error': v(w) if callable(v) else v}
                         for name, v in rows.items() for pan, cond in S.PANEL_SERIES.values()
                         for w in [*wirings, 'mean']])


def _apl(rows, key='arm', wirings=S.WIRINGS, flags=None):
    flags = flags or {}
    return pd.DataFrame([{key: name, 'wiring': w, 'cal_loss': v(w) if callable(v) else v,
                          'cal_pattern': (v(w) if callable(v) else v) - 0.01,
                          'realism_flag': flags.get((name, w), np.nan)}
                         for name, v in rows.items() for w in [*wirings, 'mean']])


def _write(folder, files):
    folder.mkdir(parents=True, exist_ok=True)
    for name, obj in files.items():
        if isinstance(obj, pd.DataFrame):
            obj.to_csv(folder / name, index=False)
        else:
            (folder / name).write_text(json.dumps(obj))


def _pt(pts, variant, series):
    x = [p for p in pts if p['variant'] == variant and p['series'] == series]
    assert len(x) == 1, (variant, series, len(x))
    return x[0]


def test_e139_unfitted_rungs_on_all_wirings_and_fitted_settings_on_t(results):
    cl = dict(variants=['F_inhadd1000', 'B_inhadd1000', 'K_inhadd1000'], fitted=['A0_inhadd314'],
              reference='family', beside_arm='A1', spreads=SPREADS,
              classes={'F_inhadd1000': _class_rec(-0.09, setting='F'), 'B_inhadd1000': _class_rec(-0.11, setting='B'),
                       'K_inhadd1000': _class_rec(-0.10, setting='K'),
                       'A0_inhadd314': _class_rec(-0.06, cls='no class', setting='A0')})
    cl['classes']['A0_inhadd314']['reasons'] = ['a hold fails']
    # F is 0.1 below the family on every wiring against all flies (0.2 on the held-out half: not read for F)
    mega = _mega({'family': 1.0, 'F_inhadd1000': lambda w: 0.9}, halves=('all',))
    mega = pd.concat([mega, _mega({'family': 1.1, 'F_inhadd1000': 0.9}, halves=('held',))])
    apl = _apl({'family': 0.06, 'F_inhadd1000': 0.07,
                # B: +0.01 on T, +0.05 on S (S is not read for a fitted setting)
                'B_inhadd1000': lambda w: 0.07 if w in S.T_WIRINGS else 0.11, 'K_inhadd1000': 0.06},
               flags={('K_inhadd1000', 'P3'): 'response rate ρ, APL on, 0.36 (below 0.37)'})
    _write(results / 'E139_normalization_ladder',
           {'classes.json': cl, 'score_megamat.csv': mega, 'score_apl16.csv': apl,
            'score_panels.csv': _panels({'family': 1.0, 'F_inhadd1000': 1.03})})
    pts = S.e139_points()
    f = _pt(pts, "the family's calyx, pn_inhadd 1000", 'stage_error')
    # 'megamat only' is not a hold (rule 3), so every E139 setting is hollow
    assert f['value'] == pytest.approx(0.9 - 0.1) and f['drawn'] and not f['filled'] and f['reading'] == S.ALL8
    assert f['why'].startswith('megamat only: not a hold')
    fp = json.loads(f['popup'])
    assert fp['bar'] is None and fp['family'] == pytest.approx(1.0) and 'read on T' in fp['cls']
    assert _pt(pts, "the family's calyx, pn_inhadd 1000", 'validation2')['value'] == pytest.approx(1.03)
    assert _pt(pts, "the family's calyx, pn_inhadd 1000", 'apl_loss')['value'] == pytest.approx(0.07)
    b = _pt(pts, 'APL→bouton ×0.155, pn_inhadd 1000', 'stage_error')
    assert b['value'] == pytest.approx(0.9 - 0.11) and not b['filled'] and b['reading'] == S.T_HELD
    assert json.loads(b['popup'])['bar'] == pytest.approx(-0.02)
    assert _pt(pts, 'APL→bouton ×0.155, pn_inhadd 1000', 'kc_soma')['value'] == pytest.approx(0.8 - 0.055)
    assert _pt(pts, 'APL→bouton ×0.155, pn_inhadd 1000', 'apl_loss')['value'] == pytest.approx(0.07)
    a0 = [p for p in pts if p['variant'] == 'A0 refitted at pn_inhadd 314']
    # a hold that fails: not at the operating point, so no point
    assert a0 and not any(p['drawn'] for p in a0) and a0[0]['why'].startswith(S.NOT_HELD)
    assert not any(p['drawn'] for p in pts if p['variant'] == 'KC–KC ×3.24, pn_inhadd 1000')
    assert not _pt(pts, 'A1 (beside)', 'stage_error')['drawn']


def test_e141_arms_on_t_and_the_arms_without_a_point(results):
    cl = dict(variants=['D1.8_inhadd1000', 'S_inhadd1000', 'T_inhadd1000'], reference='family',
              beside_e139=['B_inhadd1000'], beside_arm='A1',
              classes={'D1.8_inhadd1000': _class_rec(-0.12, cls='holds', flagged_wirings={}),
                       'S_inhadd1000': _class_rec(-0.10, cls='no class',
                                                  flagged_wirings={'P3': 'response rate ρ, APL on, 0.36'}),
                       'T_inhadd1000': dict(cls='no class', reasons=['a hold fails: T_inhadd1000_megamat_real'])})
    _write(results / 'E141_kckc_rise_forms',
           {'classes.json': cl, 'score_apl16.csv': _apl({'family': 0.06, 'D1.8_inhadd1000': 0.075})})
    pts = S.e141_points()
    d = _pt(pts, "D1.8: KC–KC ×1.8, on E139's B at 1000", 'stage_error')
    assert d['drawn'] and d['filled'] and d['value'] == pytest.approx(0.9 - 0.12)
    assert json.loads(d['popup'])['cls'] == 'holds'
    assert _pt(pts, "D1.8: KC–KC ×1.8, on E139's B at 1000", 'apl_pattern')['value'] == pytest.approx(0.05 + 0.015)
    s = [p for p in pts if p['variant'].startswith('S:')]
    assert s and not any(p['drawn'] for p in s) and 'realism' in s[0]['why']
    t = _pt(pts, "T: one neuron per KC type, on E139's B at 1000", 'stage_error')
    assert not t['drawn'] and t['why'].startswith(S.NOT_HELD) and 'a hold fails' in t['why']
    assert not _pt(pts, 'B_inhadd1000 (beside)', 'stage_error')['drawn']


def test_e142_imposed_arms_hollow_at_the_dendrites_and_without_a_class(results):
    holds = [dict(panel='megamat', variant=v, n_read=n) for v, n in
             (('E142_a1stage_imposed', 8), ('E142_imposed_a1', 8), ('E142_imposed_aplpn_none', 1),
              ('E142_a1stage_imposed_glom_perm', 8))]
    sc = dict(variants=['family', 'A1', 'E135_imposed', 'E142_imposed_a1', 'E142_a1stage_imposed',
                        'E142_a1stage_imposed_glom_perm', 'E142_imposed_aplpn_none'],
              classes=dict(dendrites_carry=dict(arm='E142_a1stage_imposed', cls='does not hold'),
                           apl_hides_step=dict(kept=[], cls='does not hold')),
              holds_failed={'E142_imposed_a1': [f'megamat_imposed_a1_{w}' for w in S.WIRINGS]},
              holds_table=holds, spreads=dict(stage=0.02, **{s: 0.02 for s in S.STAGES}))
    # the main arm: +0.2 at every stage on T against the held-out half (and -0.5 on S, not read)
    main = lambda w: 1.2 if w in S.T_WIRINGS else 0.5
    mega = _mega({'family': 1.0, 'E142_a1stage_imposed': main, 'E142_imposed_a1': 0.95}, halves=('held',))
    mega = pd.concat([mega, _mega({'family': 2.0, 'E142_a1stage_imposed': 0.0}, halves=('all',))])
    pan = _panels({'family': 1.0, 'E142_a1stage_imposed': 1.1, 'E142_imposed_a1': 1.2})
    pan = pan[pan.panel == 'apl16']
    apl = _apl({'family': 0.06, 'E142_a1stage_imposed': 0.08, 'E142_imposed_a1': 0.09}, key='variant')
    apl.loc[apl.wiring == 'mean', 'cal_loss'] = 9.0               # the mean row is not a wiring
    _write(results / 'E142_dendrite_bouton_step',
           {'step1_classes.json': sc, 'score_step1_megamat.csv': mega, 'score_step1_panels.csv': pan,
            'score_step1_apl16.csv': apl})
    _write(S._e136_dir(), {'classes.json': dict(spreads=SPREADS)})
    pts = S.e142_points()
    m = "the dendrites imposed on A1's own PN stage (the amended main arm)"
    bo = _pt(pts, m, 'pn_bouton')
    # scored with the step's own classes, not rule 3's: hollow at every series
    assert bo['drawn'] and not bo['filled'] and bo['value'] == pytest.approx(1.0 + 0.2)
    assert 'does not hold' in json.loads(bo['popup'])['cls']
    for k in ('pn_dendrite', 'stage_error'):
        p = _pt(pts, m, k)
        assert p['drawn'] and not p['filled'] and 'imposed' in p['why']
    assert _pt(pts, m, 'apl16_on')['value'] == pytest.approx(1.0 + 0.1) and not _pt(pts, m, 'apl16_on')['filled']
    assert _pt(pts, m, 'apl_loss')['value'] == pytest.approx(0.06 + 0.02)
    assert not [p for p in pts if p['variant'] == m and p['series'] in ('validation2', 'cmix')]
    lock = [p for p in pts if p['variant'].endswith("(the lock's main arm)")]
    assert lock and not any(p['drawn'] for p in lock) and lock[0]['why'].startswith(S.NOT_HELD)
    assert not _pt(pts, 'E135_imposed', 'stage_error')['drawn']
    assert 'permuted' in _pt(pts, 'E142_a1stage_imposed_glom_perm', 'stage_error')['why']
    assert 'read on 1 of 8' in _pt(pts, 'E142_imposed_aplpn_none', 'stage_error')['why']


def test_e144_settings_from_their_calyx_familys_own_value(results):
    ws = ['real', 'P1', 'P2', 'P3']
    rec = lambda ch, cls, cx, st: dict(_class_rec(ch, cls=cls), calyx=cx, setting=st, wirings=ws,
                                       reference=f'{cx}_family', flagged_wirings={})
    cl = dict(classes={'L_A1': rec(-0.15, "strength at another view's cost", 'L', 'A1'),
                       'L_D5.8': dict(rec(-0.16, 'no class', 'L', 'D5.8'), reasons=['a hold fails: L_D5.8_megamat_real']),
                       'R_D5.8': rec(-0.12, 'holds', 'R', 'D5.8'),
                       'H_A1': dict(rec(-0.11, 'megamat only', 'H', 'A1'), wirings=['real'])})
    # the male calyces' wirings are named as the hemibrain's are; each setting is read against its own calyx's family,
    # and drawn from that family's own value against all the flies (half 'all'), not from the hemibrain family's level
    apl = _apl({'L_family': 0.10, 'L_A1': 0.09, 'R_family': 0.05, 'R_D5.8': 0.07, 'L_D5.8': 0.10}, key='variant',
               wirings=ws)
    mega = _mega({'L_family': lambda w: 1.1 + 0.02 * ws.index(w) if w in ws else 9.0, 'R_family': 1.0})
    mega.loc[mega.half == 'held', ['stage', *S.STAGES]] = 5.0     # the held-out half is not the family's level
    pan = _panels({'L_family': 1.3, 'R_family': 1.2}, key='variant', wirings=ws)
    _write(results / 'E144_a1_malecns_calyces', {'classes.json': cl, 'score_apl16.csv': apl,
                                                 'score_megamat.csv': mega, 'score_panels.csv': pan})
    pts = S.e144_points()
    la = "the male CNS's left calyx: A1 (B with the calyx's KC–KC ×3.24)"
    p = _pt(pts, la, 'stage_error')
    assert p['drawn'] and not p['filled'] and "another brain's wiring" in p['why']
    assert p['value'] == pytest.approx(1.13 - 0.15) and "left calyx's 4 wirings" in p['reading']
    fit = json.loads(p['popup'])
    assert fit['level'] == pytest.approx(1.13) and 'own family' in fit['level_note']
    assert _pt(pts, la, 'kc_soma')['value'] == pytest.approx(1.13 - 0.075)
    assert _pt(pts, la, 'validation2')['value'] == pytest.approx(1.3 + 0.01)
    assert _pt(pts, la, 'apl_loss')['value'] == pytest.approx(0.10 - 0.01)
    rd = "the male CNS's right calyx: D5.8 (B with the calyx's KC–KC ×5.83)"
    assert _pt(pts, rd, 'stage_error')['value'] == pytest.approx(1.0 - 0.12)
    assert _pt(pts, rd, 'apl_loss')['value'] == pytest.approx(0.05 + 0.02)
    assert all(not p['filled'] for p in pts)
    # L's D5.8's hold fails on its real wiring, so no point; H's settings are read on one wiring
    ld = [p for p in pts if p['variant'].startswith("the male CNS's left calyx: D5.8")]
    assert ld and not any(p['drawn'] for p in ld) and ld[0]['why'].startswith(S.NOT_HELD)
    h = _pt(pts, "the hemibrain with 'argmax' claws: A1 (B with the calyx's KC–KC ×3.24)", 'stage_error')
    assert not h['drawn'] and h['why'] == 'read on 1 wiring'
    assert not _pt(pts, "the male CNS's left calyx: the family", 'stage_error')['drawn']


def test_e145_cells_on_their_read_wirings_and_halves(results):
    S_W = list(S.S_WIRINGS)
    cell = lambda c, ws, half, ch, cls, reasons=(): dict(
        cell=c, label=f'cell {c}', variant=f'E145_{c}', read_wirings=ws, read_half=half,
        cls=dict(_class_rec(ch, cls=cls), reasons=list(reasons)))
    cl = dict(control_fall=0.04,
              cells={'A1': cell('A1', list(S.T_WIRINGS), 'b', -0.115, 'holds'),
                     'X': cell('X', S_W, 'a', -0.09, 'no class', ['at a bound: kckc high']),
                     'F': cell('F', list(S.T_WIRINGS), 'a', -0.05, "one stage at another's cost"),
                     'W': cell('W', S_W, 'b', -0.11, "strength at another view's cost",
                               ['a hold fails: E145_W_megamat_real'])})
    # the APL effect is read on each cell's own read wirings: X on S (+0.02 there, +0.5 on T, not read)
    apl = _apl({'family': 0.06, 'E145_X': lambda w: 0.08 if w in S_W else 0.56, 'E145_F': 0.07})
    _write(results / 'E145_stage_fit_replication', {'classes.json': cl, 'score_apl16.csv': apl})
    pts = S.e145_points()
    x = _pt(pts, 'X: cell X', 'stage_error')
    assert x['drawn'] and not x['filled'] and x['value'] == pytest.approx(0.9 - 0.09)
    assert x['why'] == 'no class: at a bound: kckc high' and x['reading'].startswith('the read wirings (S)')
    xp = json.loads(x['popup'])
    assert xp['control_fall'] == pytest.approx(0.04) and xp['bar'] == pytest.approx(-0.02)
    assert _pt(pts, 'X: cell X', 'apl_loss')['value'] == pytest.approx(0.06 + 0.02)
    f = _pt(pts, 'F: cell F', 'kc_soma')
    assert f['drawn'] and not f['filled'] and f['why'].startswith("one stage at another's cost: not a hold")
    assert 'held-out half (a)' in f['reading'] and '(T)' in f['reading']
    assert _pt(pts, 'F: cell F', 'apl_pattern')['value'] == pytest.approx(0.05 + 0.01)
    # a hold that fails: no point; cell A1 is E136's arm
    w = [p for p in pts if p['variant'] == 'W: cell W']
    assert w and not any(p['drawn'] for p in w) and w[0]['why'].startswith(S.NOT_HELD)
    assert not _pt(pts, 'A1 (beside)', 'stage_error')['drawn']
    assert all(not p['filled'] for p in pts)


def test_e149_picks_by_their_final_class(results):
    S_W = list(S.S_WIRINGS)
    pick = lambda n, c, ws, half, ch, cls, loss='L1', final=None, reasons=None: dict(
        cell=c, label=f'cell {c}', variant=f'E149_{n}', read_wirings=ws, read_half=half, loss=loss, eval=7,
        cls=dict(_class_rec(ch, cls=cls), control_fall=0.04), cls_final=final or cls, no_class_reasons=reasons or [])
    cl = dict(picks={'A1e46': pick('A1e46', 'A1', list(S.T_WIRINGS), 'b', -0.125, 'megamat only'),
                     'Fe86': pick('Fe86', 'F', list(S.T_WIRINGS), 'a', -0.033, 'improves', final='no class',
                                  reasons=['no better than the permuted control']),
                     'Fe116': pick('Fe116', 'F', list(S.T_WIRINGS), 'a', -0.05, "one stage at another's cost",
                                   loss='L0'),
                     'We24': pick('We24', 'W', S_W, 'b', -0.13, 'holds')})
    # We24's APL16 reads carry a realism flag on one wiring: no point
    apl = _apl({'family': 0.06, 'E149_A1e46': 0.08, 'E149_We24': 0.07},
               flags={('E149_We24', 'P1'): 'response rate ρ, APL on, 0.36 (below 0.37)'})
    _write(results / 'E149_two_view_picks', {'classes.json': cl, 'score_apl16.csv': apl})
    pts = S.e149_points()
    a = _pt(pts, "A1e46: cell A1's pick under strength and sharing, evaluation 7 (cell A1)", 'stage_error')
    assert a['drawn'] and not a['filled'] and a['value'] == pytest.approx(0.9 - 0.125)
    assert a['why'].startswith('megamat only: not a hold') and a['reading'].startswith('the read wirings (T)')
    assert json.loads(a['popup'])['control_fall'] == pytest.approx(0.04)
    assert _pt(pts, "A1e46: cell A1's pick under strength and sharing, evaluation 7 (cell A1)",
               'apl_loss')['value'] == pytest.approx(0.08)
    # the final class decides, with its reasons: Fe86 has no class, though its E136 class read 'improves'
    f = _pt(pts, "Fe86: cell F's pick under strength and sharing, evaluation 7 (cell F)", 'stage_error')
    assert not f['filled'] and f['why'] == 'no class: no better than the permuted control'
    assert not _pt(pts, "Fe116: cell F's pick under strength, evaluation 7 (cell F)", 'kc_claw')['filled']
    w = [p for p in pts if p['variant'].startswith('We24')]
    assert w and not any(p['drawn'] for p in w) and 'realism' in w[0]['why']
    assert all(not p['filled'] for p in pts)


def test_e161_gain_arms_on_all_eight_wirings_and_the_controls_without_a_point(results):
    W8 = list(S.WIRINGS)
    arm = lambda desc, rec, ws=W8, **extra: {**dict(spec=dict(description=desc), wirings=list(ws), held=True,
                                                     holds_failed=[], cls=rec.get('cls') if rec else None,
                                                     on_T=_class_rec(-0.5), **({'all_eight': rec} if rec else {})),
                                             **extra}
    dl_fail = dict(_class_rec(-0.03, cls='no class'), reasons=['a hold fails: DL_megamat_P3'])
    cl = dict(gain_arms=['D2', 'DL', 'T1', 'B2'], control_arms=['K0', 'KP2'], reference='family',
              dl_choice=dict(arm='D2', power=1.0),
              classes={'D2': arm("each KC's threshold times (drive / mean drive) ** 1 over the odors on hand",
                                 _class_rec(-0.02, cls='does not improve')),
                       'DL': arm("the better of D1 and D2 with the drive leaving the read panel's odors out", dl_fail,
                                 holds_failed=['DL_megamat_P3']),
                       'T1': arm("KC->APL times the family's breadth factor at exponent 1, APL->KC kept",
                                 _class_rec(0.01, cls='does not improve')),
                       # an arm read on T only: no all-eight record and no class, read on T against all the flies
                       'B2': dict(arm('the breadth without the read panel', None, ws=S.T_WIRINGS),
                                  on_T=_class_rec(-0.04, cls='does not improve')),
                       'K0': arm('no breadth weighting of APL->KC (exponent 0)', _class_rec(-0.2)),
                       'KP2': arm("the family's breadth permuted, draw 2", _class_rec(-0.2, cls='no class'))})
    # D2's APL effect is read on all eight wirings: +0.03 on T and +0.01 on S, +0.02 over the eight
    apl = _apl({'family': 0.06, 'D2': lambda w: 0.09 if w in S.T_WIRINGS else 0.07, 'T1': 0.06, 'K0': 0.05,
                'KP2': 0.05, 'B2': lambda w: 0.07 if w in S.T_WIRINGS else 0.5},
               flags={('T1', 'P1'): 'response rate ρ, APL on, 0.36 (below 0.37)',
                      ('KP2', 'M3'): 'odors per KC, APL on, 0.16 from the flies (band 0.16)'})
    _write(results / 'E161_kc_specific_gains', {'classes.json': cl, 'score_apl16.csv': apl})
    pts = S.e161_points()
    d2 = "D2: each KC's threshold times (drive / mean drive) ** 1 over the odors on hand"
    p = _pt(pts, d2, 'stage_error')
    # fitted to no flies: all eight wirings against all the flies, hollow by its class, no bar
    assert p['drawn'] and not p['filled'] and p['value'] == pytest.approx(0.9 - 0.02) and p['reading'] == S.ALL8
    assert p['why'].startswith('does not improve: not a hold')
    fp = json.loads(p['popup'])
    assert fp['bar'] is None and fp['family'] == pytest.approx(1.1) and 'all eight wirings' in fp['cls']
    assert _pt(pts, d2, 'kc_soma')['value'] == pytest.approx(0.8 - 0.01)
    assert _pt(pts, d2, 'validation2')['value'] == pytest.approx(1.0 + 0.01)
    assert _pt(pts, d2, 'validation2')['reading'] == S.ALL8_PANEL
    assert _pt(pts, d2, 'apl_loss')['value'] == pytest.approx(0.06 + 0.02)
    b2 = _pt(pts, 'B2: the breadth without the read panel', 'stage_error')
    assert b2['drawn'] and not b2['filled'] and b2['value'] == pytest.approx(0.9 - 0.04)
    assert b2['reading'].startswith('the held-out wirings (T)') and b2['why'].startswith('no class')
    assert _pt(pts, 'B2: the breadth without the read panel', 'apl_loss')['value'] == pytest.approx(0.07)
    # a hold that fails: no point; DL is labelled with the power its choice took
    dl = _pt(pts, "DL: each KC's threshold times (drive / mean drive) ** 1, the drive leaving the read panel's odors "
                  "out (D2's power, the better of D1 and D2 on T)", 'stage_error')
    assert not dl['drawn'] and dl['why'].startswith(S.NOT_HELD) and 'DL_megamat_P3' in dl['why']
    t1 = [p for p in pts if p['variant'].startswith('T1: KC→APL')]
    assert t1 and not any(p['drawn'] for p in t1) and 'realism' in t1[0]['why']
    # the controls are yardsticks: no point, KP2's realism flag named
    k0 = _pt(pts, 'K0: no breadth weighting of APL→KC (exponent 0)', 'stage_error')
    assert not k0['drawn'] and k0['why'].startswith('a control')
    kp2 = _pt(pts, "KP2: the family's breadth permuted, draw 2", 'stage_error')
    assert not kp2['drawn'] and 'realism' in kp2['why'] and 'M3' in kp2['why']
    assert all(not p['filled'] for p in pts)


@pytest.mark.skipif(not (S.RESULTS / 'E161_kc_specific_gains' / 'classes.json').exists(),
                    reason='the shared results are not mounted')
def test_e161_all_eight_records_are_its_score_tables():
    """On E161's own tables, its classes' all-eight comparisons (the adapter's route) are those read from the score
    tables on all eight wirings against all the flies (E139's route for its rungs F)."""
    d = S.RESULTS / 'E161_kc_specific_gains'
    cl = json.loads((d / 'classes.json').read_text())
    mega, pan = pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_panels.csv')
    for v in cl['gain_arms']:
        comps = S._table_comps(mega, pan, pd.DataFrame(), v, 'family', S.WIRINGS, 'all', cl['spreads'], 'a', 'b', 'c',
                               key='arm')
        for k, (c, _) in S._class_comps(cl['classes'][v]['all_eight']).items():
            assert comps[k][0]['change'] == pytest.approx(c['change'], abs=1e-12), (v, k)
            assert comps[k][0]['se'] == pytest.approx(c['se'], abs=1e-12), (v, k)


E162_U = ['real', 'P3', 'P4', 'M2', 'M3']
E162_WHERE = "its five wirings (the hemibrain's and four re-drawn), against all the flies (fitted to none)"


def test_e162_couplings_on_their_five_wirings_and_the_permuted_units_without_a_point(results):
    def arm(name, c, val, change=-0.01, tables='hemibrain', ws=E162_U, **extra):
        gate = dict(_class_rec(change, cls='does not improve'), **extra.pop('gate', {}))
        return {name: dict(dict(name=name, coupling=c, coupling_value=val, tables=tables, wirings=list(ws),
                                holds_failed=[], failed_wirings=[], gate=gate if tables == 'hemibrain' else {},
                                gate_cls=gate['cls'] if tables == 'hemibrain' else None, realism_flags={}),
                           **extra)}
    cl = dict(arms=['U0', 'U0.3', 'U1', 'U2', 'U3', 'Umax', 'U0_perm1'], reference='family',
              wirings=dict(U=E162_U, hemibrain='real', redrawn=E162_U[1:]),
              couplings={'0': dict(cls='nothing'), '0.3': dict(cls='between'), '1': dict(cls='nothing'),
                         '2': dict(cls='nothing'), '3': dict(cls='nothing'), 'max': dict(cls='nothing')},
              arms_detail={**arm('U0', '0', 0.0, -0.02), **arm('U0.3', '0.3', 0.3, 0.01),
                           # a realism flag, a read on three wirings and a hold that fails: no point
                           **arm('U1', '1', 1.0, realism_flags={'M2': 'response rate ρ, APL on, 0.36 (below 0.37)'}),
                           **arm('U2', '2', 2.0, failed_wirings=['P3', 'P4']),
                           **arm('U3', '3', 3.0, gate=dict(reasons=['a hold fails: U3_megamat_P4'])),
                           **arm('Umax', 'max', 15.829), **arm('U0_perm1', '0', 0.0, tables='perm1', ws=['real'])})
    # U0's APL effect over its five wirings: 0.08 on the hemibrain's, 0.065 on the four re-drawn (+0.008 over the
    # five); its values on P1, P2 and M1, where the units were not read, are not used
    apl = _apl({'family': 0.06, 'U0': lambda w: 0.08 if w == 'real' else 0.065 if w in E162_U else 0.5,
                'U0.3': 0.06, 'Umax': 0.06, 'U0_perm1': 0.04})
    _write(results / 'E162_local_apl', {'classes.json': cl, 'score_apl16.csv': apl})
    pts = S.e162_points()
    u0 = "U0: coupling 0 between APL's arbor units (the units uncoupled)"
    p = _pt(pts, u0, 'stage_error')
    # fitted to no flies: the level plus the mean change over the five wirings, hollow by E139's gate, no bar
    assert p['drawn'] and not p['filled'] and p['value'] == pytest.approx(0.9 - 0.02) and p['reading'] == E162_WHERE
    assert p['why'].startswith('does not improve: not a hold')
    fp = json.loads(p['popup'])
    assert fp['bar'] is None and fp['family'] == pytest.approx(1.1)
    assert "E139's gate" in fp['cls'] and fp['cls'].endswith("the experiment's own class: nothing")
    assert _pt(pts, u0, 'kc_soma')['value'] == pytest.approx(0.8 - 0.01)
    assert _pt(pts, u0, 'validation2')['value'] == pytest.approx(1.0 + 0.01)
    assert "the panel's flies" in _pt(pts, u0, 'validation2')['reading']
    assert _pt(pts, u0, 'apl_loss')['value'] == pytest.approx(0.06 + 0.008)
    assert _pt(pts, u0, 'apl_pattern')['value'] == pytest.approx(0.05 + 0.008)
    u03 = json.loads(_pt(pts, "U0.3: coupling 0.3 between APL's arbor units", 'stage_error')['popup'])
    assert 'values and no class' in u03['cls']
    um = _pt(pts, "Umax: coupling 15.8 between APL's arbor units, the largest the time step allows", 'stage_error')
    assert um['drawn'] and not um['filled'] and um['value'] == pytest.approx(0.9 - 0.01)
    u1 = [p for p in pts if p['variant'].startswith('U1:')]
    assert u1 and not any(p['drawn'] for p in u1) and 'realism' in u1[0]['why'] and 'M2' in u1[0]['why']
    assert _pt(pts, "U2: coupling 2 between APL's arbor units", 'stage_error')['why'] == 'read on 3 wirings'
    u3 = _pt(pts, "U3: coupling 3 between APL's arbor units", 'stage_error')
    assert not u3['drawn'] and u3['why'].startswith(S.NOT_HELD) and 'U3_megamat_P4' in u3['why']
    # the permuted units are controls: no point
    perm = [p for p in pts if p['variant'].startswith('U0_perm1')]
    assert len(perm) == 1 and not perm[0]['drawn'] and perm[0]['why'].startswith('a control')
    assert 'draw 1' in perm[0]['variant']
    assert all(not p['filled'] for p in pts)


@pytest.mark.skipif(not (S.RESULTS / 'E162_local_apl' / 'classes.json').exists(),
                    reason='the shared results are not mounted')
def test_e162_gates_are_its_score_tables_on_its_five_wirings():
    """On E162's own tables, each coupling's gate (the adapter's route) is the comparison read from the score tables on
    its five wirings against all the flies (half 'all')."""
    d = S.RESULTS / 'E162_local_apl'
    cl = json.loads((d / 'classes.json').read_text())
    mega, pan = pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_panels.csv')
    U = cl['wirings']['U']
    arms = [v for v, r in cl['arms_detail'].items() if r.get('tables') == 'hemibrain']
    assert len(arms) == 5
    for v in arms:
        comps = S._table_comps(mega, pan, pd.DataFrame(), v, 'family', U, 'all', cl['spreads'], 'a', 'b', 'c',
                               key='name')
        for k, (c, _) in S._class_comps(cl['arms_detail'][v]['gate']).items():
            assert c['complete'] and c['n'] == len(U), (v, k)
            assert comps[k][0]['change'] == pytest.approx(c['change'], abs=1e-12), (v, k)
            assert comps[k][0]['se'] == pytest.approx(c['se'], abs=1e-12), (v, k)


def test_e163_variants_from_the_family_on_all_eight_wirings_and_the_rest_without_a_point(results, monkeypatch):
    W8 = list(S.WIRINGS)

    def var(name, rec, ref, ws=W8, realism=None, **extra):
        arm, base = name.split('_', 1)
        return {name: dict(dict(name=name, arm=arm, base=base, reference=ref, wirings=list(ws), held=True,
                                holds_failed=[], failed_wirings=[], cls=rec.get('cls') if rec else None,
                                on_T=_class_rec(-0.5), realism=realism or {w: '' for w in ws},
                                **({'all_eight': rec} if rec else {})), **extra)}
    T = list(S.T_WIRINGS)
    cl = dict(variants=['C1_fam', 'C2_fam', 'G1_inhadd314', 'G2a_fam'], references=dict(fam='family',
                                                                                       inhadd314='F_inhadd314'),
              n2='not read: not an existing option at the bases', spreads=SPREADS,
              hemibrain_g1=[dict(name='G1_inhadd314', quantity='megamat/stage')] * 2,
              classes={**var('C1_fam', _class_rec(0.07, cls='no class'), 'family',
                             realism={**{w: '' for w in W8}, 'P1': 'response rate ρ, APL on, 0.30 (below 0.37)'}),
                       **var('C2_fam', None, 'family', ws=T, held=False, cls='not held',
                             holds_failed=[f'C2_fam_megamat_{w}' for w in T], failed_wirings=T,
                             why_no_class='holds fail on 4 of the T wirings at fam: it stops there (point 15)'),
                       # G1 at 314: its class against its own base (-0.005 there), drawn from the family
                       **var('G1_inhadd314', _class_rec(-0.005, cls='does not improve'), 'F_inhadd314'),
                       **var('G2a_fam', _class_rec(0.05, cls='does not improve'), 'family')})
    lock = dict(quantile_rule=dict(pooled=dict(C1=dict(level_fam=40.0, level_weak=38.13))))
    # against all the flies: the base at 314 is 0.04 below the family, G1 at 314 0.005 below its base; the held-out
    # half is not read for a variant fitted to no flies
    mega = _mega({'family': 1.0, 'F_inhadd314': 0.96, 'G1_inhadd314': 0.955, 'G2a_fam': 1.05, 'C1_fam': 1.07},
                 key='name', halves=('all',))
    mega = pd.concat([mega, _mega({'family': 2.0, 'G1_inhadd314': 0.0}, key='name', halves=('held',))])
    pan = _panels({'family': 1.0, 'F_inhadd314': 1.02, 'G1_inhadd314': 0.99, 'G2a_fam': 1.03})
    apl = _apl({'family': 0.06, 'F_inhadd314': 0.065, 'G1_inhadd314': 0.07, 'G2a_fam': 0.062, 'C1_fam': 0.05},
               key='name')
    _write(results / 'E163_claw_forms', {'classes.json': cl, 'lock.json': lock, 'score_megamat.csv': mega,
                                         'score_panels.csv': pan, 'score_apl16.csv': apl})
    pts = S.e163_points()
    g1 = "G1: claw weights by synapse count, at the family's calyx with the additive term 314"
    p = _pt(pts, g1, 'stage_error')
    # fitted to no flies: the level plus its change from the family on all eight wirings, its own value; hollow by its
    # class, no bar, and its change from its own base (the class's) beside in the popup
    assert p['drawn'] and not p['filled'] and p['value'] == pytest.approx(0.9 - 0.045) and p['reading'] == S.ALL8
    assert p['why'].startswith('does not improve: not a hold')
    fp = json.loads(p['popup'])
    assert fp['bar'] is None and fp['family'] == pytest.approx(1.0) and fp['change'] == pytest.approx(-0.045)
    assert fp['own_change'] == pytest.approx(-0.005) and "normalization ladder's setting" in fp['own_base']
    assert 'against its own base' in fp['cls'] and 'all eight wirings' in fp['cls']
    assert _pt(pts, g1, 'kc_soma')['value'] == pytest.approx(0.8 - 0.045)
    assert json.loads(_pt(pts, g1, 'kc_soma')['popup'])['own_change'] == pytest.approx(-0.0025)
    assert _pt(pts, g1, 'validation2')['value'] == pytest.approx(1.0 - 0.01)
    assert _pt(pts, g1, 'validation2')['reading'] == S.ALL8_PANEL
    a = _pt(pts, g1, 'apl_loss')
    assert a['value'] == pytest.approx(0.06 + 0.01) and json.loads(a['popup'])['own_change'] == pytest.approx(0.005)
    g2 = _pt(pts, 'G2a: the drive normalization from the ORN recordings at power 0.5, at the family', 'stage_error')
    assert g2['drawn'] and not g2['filled'] and g2['value'] == pytest.approx(0.9 + 0.05)
    assert 'own_change' not in json.loads(g2['popup'])
    # outside a realism band on one wiring, or not held: no point
    c1 = _pt(pts, 'C1: a per-claw threshold of 40 Hz, at the family', 'stage_error')
    assert not c1['drawn'] and 'realism' in c1['why'] and 'P1' in c1['why']
    c2 = _pt(pts, 'C2: a per-claw threshold of 70 Hz, at the family', 'stage_error')
    assert not c2['drawn'] and c2['why'].startswith(S.NOT_HELD) and 'C2_fam_megamat_M3' in c2['why']
    # part I's bases, N2 and G1's hemibrain-only reads: no point
    undrawn = [p for p in pts if not p['drawn']]
    assert len([p for p in undrawn if p['variant'].startswith('B: ')]) == 2
    assert 'not read' in _pt(pts, 'N2: the claw coincidence rule at two claws', 'stage_error')['why']
    hb = [p for p in undrawn if p['variant'].endswith("on the hemibrain's wiring alone (beside)")]
    assert len(hb) == 1 and 'one wiring of its eight' in hb[0]['why']
    assert all(not p['filled'] for p in pts)
    assert {p['variant'] for p in pts if p['drawn']} == {g1, g2['variant']}
    # E163's point on a series is the lower of its two hollow points, and no staircase steps on it
    idx = pd.DataFrame([dict(exp='E163', name='the feedforward forms at the claws (design)',
                             completed=datetime(2026, 12, 4, 9, 10))])
    monkeypatch.setattr(SP, 'experiment_index', lambda: idx)
    monkeypatch.setattr(S, 'ADAPTERS', {'E163': S.e163_points})
    b = S.collect()
    b = b[b.best_of_exp].set_index('series')
    assert b.loc['stage_error', 'variant'] == g1 and not b.new_best.any() and not b.filled.any()
    assert b.loc['apl_loss', 'variant'] == g2['variant']


@pytest.mark.skipif(not (S.RESULTS / 'E163_claw_forms' / 'classes.json').exists(),
                    reason='the shared results are not mounted')
def test_e163_on_its_shared_tables():
    """On E163's own tables: each variant's classes (against its own base) are the comparisons read from the score
    tables on its wirings against all the flies; two variants have points, G1 at 314 and G2a at the family, both
    hollow, each at the level plus its change from the family there, G1 at 314 with its class's change beside."""
    d = S.RESULTS / 'E163_claw_forms'
    cl = json.loads((d / 'classes.json').read_text())
    mega, pan = pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_panels.csv')
    for v, r in cl['classes'].items():
        if not r.get('all_eight'):
            continue
        comps = S._table_comps(mega, pan, pd.DataFrame(), v, r['reference'], S.WIRINGS, 'all', cl['spreads'], 'a',
                               'b', 'c', key='name')
        for k, (c, _) in S._class_comps(r['all_eight']).items():
            assert comps[k][0]['change'] == pytest.approx(c['change'], abs=1e-12), (v, k)
            assert comps[k][0]['se'] == pytest.approx(c['se'], abs=1e-12), (v, k)
    pts = pd.DataFrame(S.e163_points())
    drawn = pts[pts.drawn]
    assert sorted(drawn.variant.unique()) == [
        "G1: claw weights by synapse count, at the family's calyx with the additive term 314",
        'G2a: the drive normalization from the ORN recordings at power 0.5, at the family']
    assert not pts.filled.any() and (drawn.groupby('series').size() == 2).all()
    assert set(drawn.series) == set(S.SERIES)
    lv = S.levels()
    for r in drawn.itertuples():
        fit = json.loads(r.popup)
        assert r.value == pytest.approx(lv[r.series] + fit['change'], abs=1e-12)
    g1 = json.loads(drawn[drawn.variant.str.startswith('G1') & (drawn.series == 'stage_error')].popup.iloc[0])
    assert g1['own_change'] == pytest.approx(cl['classes']['G1_inhadd314']['all_eight']['megamat']['change'])
    assert len(pts[~pts.drawn].variant.unique()) == 8 + 2 + 1 + 2


def test_e164_arms_on_all_eight_wirings_r3_on_t_and_the_controls_without_a_point(results, monkeypatch):
    W8, T = list(S.WIRINGS), list(S.T_WIRINGS)

    def arm(name, rec, ws=W8, desc='', **extra):
        return {name: dict(dict(arm=name, spec=dict(name=name, description=desc or name), wirings=list(ws), held=True,
                                holds_failed=[], failed_wirings=[], cls=rec.get('cls') if rec else None,
                                on_T=_class_rec(-0.5), **({'all_eight': rec} if rec else {})), **extra)}
    worse = lambda change, spread: dict(_cmp(change), spread=spread, worse_than_spread=True)
    d1l = dict(_class_rec(0.01, cls='does not improve'), panel_worse=['apl16/apl16/on', 'apl16/apl16/off'],
               guard={'apl16/apl16/on': worse(0.036, 0.031), 'apl16/apl16/off': worse(0.254, 0.029),
                      'kc_soma': _cmp(-0.02)})
    cl = dict(arms=['Q2', 'R3', 'X1', 'Q1', 'Y3', 'QP1', 'D1L'], letter_arms=['Q2', 'R3', 'X1', 'Q1', 'Y3'],
              control_arms=['QP1'], reference='family', spreads=SPREADS,
              classes={**arm('Q2', _class_rec(-0.02, cls='does not improve')),
                       # read on T only: no all-eight record and no class, read on T against all the flies
                       **arm('R3', None, ws=T, on_T=_class_rec(-0.04, cls='does not improve'),
                             why_no_class="read on T only (the entry's part S: an arm that moved neither keeps no "
                                          "class)"),
                       # outside a realism band on one wiring, a hold that fails, read on three wirings: no point
                       **arm('X1', _class_rec(-0.03, cls='does not improve')),
                       **arm('Q1', _class_rec(-0.03, cls='no class'), holds_failed=['Q1_megamat_P3']),
                       **arm('Y3', None, ws=T[:3], desc='an arm on three wirings'),
                       **arm('QP1', _class_rec(-0.2, cls='does not improve'),
                             desc="each KC's counted claw weights exchanged, draw 1"),
                       **arm('D1L', d1l)})
    # Q2's APL effect on all eight wirings, +0.02 on T and 0 on S (+0.01 over the eight); R3's on T only, +0.01 (its S
    # values are not read)
    apl = _apl({'family': 0.06, 'Q2': lambda w: 0.08 if w in T else 0.06, 'R3': lambda w: 0.07 if w in T else 0.5,
                'X1': 0.06, 'QP1': 0.05, 'D1L': 0.1},
               flags={('X1', 'P1'): 'response rate ρ, APL on, 0.36 (below 0.37)'})
    _write(results / 'E164_apl_evenness_stages', {'classes.json': cl, 'score_apl16.csv': apl})
    pts = S.e164_points()
    p = _pt(pts, S.E164_LABELS['Q2'], 'stage_error')
    # fitted to no flies: all eight wirings against all the flies (not its record on T), hollow by its class, no bar
    assert p['drawn'] and not p['filled'] and p['value'] == pytest.approx(0.9 - 0.02) and p['reading'] == S.ALL8
    assert p['why'].startswith('does not improve: not a hold')
    fp = json.loads(p['popup'])
    assert fp['bar'] is None and fp['family'] == pytest.approx(1.1) and 'all eight wirings' in fp['cls']
    assert 'its cost' not in fp['cls']
    assert _pt(pts, S.E164_LABELS['Q2'], 'kc_soma')['value'] == pytest.approx(0.8 - 0.01)
    assert _pt(pts, S.E164_LABELS['Q2'], 'validation2')['reading'] == S.ALL8_PANEL
    assert _pt(pts, S.E164_LABELS['Q2'], 'apl_loss')['value'] == pytest.approx(0.06 + 0.01)
    # R3: the level plus its mean change on T, with no class and the note "read on T against all the flies"
    r3 = _pt(pts, S.E164_LABELS['R3'], 'stage_error')
    assert r3['drawn'] and not r3['filled'] and r3['value'] == pytest.approx(0.9 - 0.04)
    assert r3['reading'].startswith('the held-out wirings (T)') and r3['why'].startswith('no class: read on T only')
    assert json.loads(r3['popup'])['cls'].endswith('read on T against all the flies')
    assert _pt(pts, S.E164_LABELS['R3'], 'apl_loss')['value'] == pytest.approx(0.06 + 0.01)
    assert _pt(pts, S.E164_LABELS['R3'], 'apl16_on')['reading'] == S.T_PANEL
    # D1L's popup names its cost on the APL16 panel, over all three views, with APL on and off
    d = json.loads(_pt(pts, S.E164_LABELS['D1L'], 'stage_error')['popup'])['cls']
    assert d.startswith('does not improve (its class')
    assert ('its cost: the error over all three views rises beyond its spread on the APL16 panel with APL on (+0.036 '
            'against a spread of 0.031) and the APL16 panel with APL off (+0.254 against a spread of 0.029)') in d
    assert _pt(pts, S.E164_LABELS['D1L'], 'apl_loss')['value'] == pytest.approx(0.06 + 0.04)
    x1 = [q for q in pts if q['variant'] == S.E164_LABELS['X1']]
    assert x1 and not any(q['drawn'] for q in x1) and 'realism' in x1[0]['why'] and 'P1' in x1[0]['why']
    q1 = _pt(pts, S.E164_LABELS['Q1'], 'stage_error')
    assert not q1['drawn'] and q1['why'].startswith(S.NOT_HELD) and 'Q1_megamat_P3' in q1['why']
    assert _pt(pts, 'Y3: an arm on three wirings', 'stage_error')['why'] == 'read on 3 wirings'
    # the control is a yardstick: no point
    qp = _pt(pts, S.E164_LABELS['QP1'], 'stage_error')
    assert not qp['drawn'] and qp['why'] == 'a control of the arms (a yardstick, not a model)'
    assert all(not q['filled'] for q in pts)
    assert {q['variant'] for q in pts if q['drawn']} == {S.E164_LABELS[a] for a in ('Q2', 'R3', 'D1L')}
    # E164's point on a series is its lowest hollow one, and no staircase steps on it
    idx = pd.DataFrame([dict(exp='E164', name="the evenness of APL's weights (design)",
                             completed=datetime(2026, 12, 4, 21, 5))])
    monkeypatch.setattr(SP, 'experiment_index', lambda: idx)
    monkeypatch.setattr(S, 'ADAPTERS', {'E164': S.e164_points})
    b = S.collect()
    b = b[b.best_of_exp].set_index('series')
    assert b.loc['stage_error', 'variant'] == S.E164_LABELS['R3'] and not b.new_best.any() and not b.filled.any()
    assert b.loc['apl_loss', 'variant'] in {S.E164_LABELS['Q2'], S.E164_LABELS['R3']}


@pytest.mark.skipif(not (S.RESULTS / 'E164_apl_evenness_stages' / 'classes.json').exists(),
                    reason='the shared results are not mounted')
def test_e164_on_its_shared_tables():
    """On E164's own tables: each arm's comparisons (all eight wirings, or T for an arm read there only) are those read
    from the score tables against all the flies; its seven arms but the controls are drawn, all hollow, each at the
    level plus its change from the family on every series; QP1 and QP2 have no point; D1L's popup names its cost on the
    APL16 panel."""
    d = S.RESULTS / 'E164_apl_evenness_stages'
    cl = json.loads((d / 'classes.json').read_text())
    mega, pan = pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_panels.csv')
    for v in cl['arms']:
        r = cl['classes'][v]
        rec, ws = (r['all_eight'], S.WIRINGS) if r.get('all_eight') else (r['on_T'], S.T_WIRINGS)
        comps = S._table_comps(mega, pan, pd.DataFrame(), v, 'family', ws, 'all', cl['spreads'], 'a', 'b', 'c',
                               key='arm')
        for k, (c, _) in S._class_comps(rec).items():
            assert c['complete'] and c['n'] == len(ws), (v, k)
            assert comps[k][0]['change'] == pytest.approx(c['change'], abs=1e-12), (v, k)
            assert comps[k][0]['se'] == pytest.approx(c['se'], abs=1e-12), (v, k)
    pts = pd.DataFrame(S.e164_points())
    drawn = pts[pts.drawn]
    arms = [a for a in cl['arms'] if a not in cl['control_arms']]
    assert sorted(arms) == ['D1L', 'Q1', 'Q2', 'Q3', 'R3', 'X1', 'X2']
    assert set(drawn.variant) == {S.E164_LABELS[a] for a in arms}
    assert not pts.filled.any() and (drawn.groupby('series').size() == len(arms)).all()
    assert set(drawn.series) == set(S.SERIES)
    lv = S.levels()
    for r in drawn.itertuples():
        assert r.value == pytest.approx(lv[r.series] + json.loads(r.popup)['change'], abs=1e-12)
    r3 = drawn[drawn.variant == S.E164_LABELS['R3']]
    assert r3.reading.str.startswith('the held-out wirings (T)').all() and r3.why.str.startswith('no class').all()
    assert (drawn[drawn.variant != S.E164_LABELS['R3']].why.str.startswith('does not improve')).all()
    d1l = json.loads(drawn[(drawn.variant == S.E164_LABELS['D1L']) & (drawn.series == 'stage_error')].popup.iloc[0])
    assert ('its cost: the error over all three views rises beyond its spread on the APL16 panel with APL on'
            in d1l['cls'])
    undrawn = pts[~pts.drawn]
    assert set(undrawn.variant) == {S.E164_LABELS['QP1'], S.E164_LABELS['QP2']}
    assert (undrawn.why == 'a control of the arms (a yardstick, not a model)').all()


def test_e167_hemibrain_arms_on_t_and_male_arms_from_their_calyx_familys_own_value(results):
    ws = ['real', 'P1', 'P2', 'P3']
    hemi = lambda ch, cls, form, draw, dose, **x: dict(_class_rec(ch, cls=cls), source='E167', form=form, draw=draw,
                                                       dose=dose, **{'flagged_wirings': {}, **x})
    male = lambda ch, cls, cx, form, dose, **x: dict(_class_rec(ch, cls=cls), source='E167', form=form, draw=0,
                                                     dose=dose, wirings=ws, reference=f'{cx}_family',
                                                     **{'flagged_wirings': {}, **x})
    sc = dict(classes={
        'D5.8_inhadd1000': dict(_class_rec(-0.11, cls='holds'), source='E141'),
        'DA0-D1.8': hemi(-0.14, 'megamat only', 'DA', 0, 'D1.8', near_tie=True),
        'DA1-D1.8': hemi(-0.12, 'holds', 'DA', 1, 'D1.8', near_tie=True),
        'ZP0-D1.8': hemi(-0.05, 'holds', 'ZP', 0, 'D1.8'),
        'ZP1-D1.8': hemi(-0.06, 'holds', 'ZP', 1, 'D1.8'),
        'DA0-D1': hemi(-0.04, 'holds', 'DA', 0, 'D1'),
        'ZP0-D1': hemi(-0.03, 'holds', 'ZP', 0, 'D1'),
        'DA0-D5.8': hemi(-0.13, "strength at another view's cost", 'DA', 0, 'D5.8'),
        'ZP0-D5.8': dict(hemi(-0.11, 'no class', 'ZP', 0, 'D5.8', flagged_wirings={'P4': 'response rate ρ, APL on'}),
                         reasons=['leaves a realism band on P4']),
        'R_D5.8': dict(_class_rec(-0.12, cls='holds'), source='E144', wirings=ws, reference='R_family'),
        'R-KD-D5.8': male(-0.12, 'holds', 'R', 'KD', 'D5.8'),
        'L-KS-D5.8': dict(male(-0.16, 'no class', 'L', 'KS', 'D5.8'), reasons=['a hold fails: L-KS-D5.8_megamat_real'])},
        # each hemibrain form at its dose, its draws' classes in draw order (ZP at D1 has no reading)
        reading=dict(forms={'DA-D1.8': dict(draws=['megamat only', 'holds']), 'ZP-D1.8': dict(draws=['holds', 'holds']),
                            'DA-D1': dict(draws=['holds']),
                            'DA-D5.8': dict(draws=["strength at another view's cost"])}))
    hw = [*S.T_WIRINGS, *ws]
    apl = _apl({'family': 0.06, 'DA1-D1.8': 0.065, 'DA0-D5.8': 0.07, 'R_family': 0.05, 'R-KD-D5.8': 0.06},
               key='variant', wirings=sorted(set(hw)))
    mega = _mega({'R_family': lambda w: 1.0 if w in ws else 9.0})
    mega.loc[mega.half == 'held', ['stage', *S.STAGES]] = 5.0     # the held-out half is not the family's level
    pan = _panels({'R_family': 1.2}, key='variant', wirings=ws)
    _write(results / 'E167_calyx_neighbourhood_kckc', {'score.json': sc, 'score_apl16.csv': apl,
                                                       'score_megamat.csv': mega, 'score_panels.csv': pan})
    pts = S.e167_points()
    lab = {v: S._e167_label(v, sc['classes'][v]) for v in sc['classes']}
    assert lab['DA1-D1.8'] == "DA1-D1.8: the matrix by claw distance alone, second draw, KC–KC ×1.8, on E139's B at 1000"
    assert lab['R-KD-D5.8'].startswith("the male CNS's right calyx: D5.8 (B with the calyx's KC–KC ×5.83), its matrix "
                                       "given the hemibrain's density")
    # a hemibrain arm is read as fitted on T against the held-out half; one that holds while its form's other draw
    # does not is hollow (the form has no class), its popup the draw's own class with the near-tie
    d = _pt(pts, lab['DA1-D1.8'], 'stage_error')
    assert d['drawn'] and not d['filled'] and d['value'] == pytest.approx(0.9 - 0.12) and d['reading'] == S.T_HELD
    assert d['why'] == S.E167_DRAWS_DIFFER.format(draws='first draw megamat only, second draw holds')
    assert d['why'].startswith('no class for the form at this dose: its draws differ (first draw megamat only, '
                               'second draw holds)')
    assert json.loads(d['popup'])['cls'] == 'holds, a near-tie (this draw)'
    assert _pt(pts, lab['DA1-D1.8'], 'apl_loss')['value'] == pytest.approx(0.06 + 0.005)
    d0 = _pt(pts, lab['DA0-D1.8'], 'stage_error')
    assert not d0['filled'] and d0['why'].startswith('megamat only: not a hold')
    assert json.loads(d0['popup'])['cls'] == 'megamat only, a near-tie (this draw)'
    # a form whose two draws both hold fills both; a one-draw form that holds fills, its popup without "this draw"
    for v in ('ZP0-D1.8', 'ZP1-D1.8', 'DA0-D1'):
        p = _pt(pts, lab[v], 'stage_error')
        assert p['drawn'] and p['filled'] and p['why'] == '', v
    assert json.loads(_pt(pts, lab['ZP1-D1.8'], 'stage_error')['popup'])['cls'] == 'holds (this draw)'
    assert json.loads(_pt(pts, lab['DA0-D1'], 'stage_error')['popup'])['cls'] == 'holds'
    # a hold whose form has no reading is hollow
    zd = _pt(pts, lab['ZP0-D1'], 'stage_error')
    assert zd['drawn'] and not zd['filled'] and zd['why'] == S.E167_NO_FORM
    a = _pt(pts, lab['DA0-D5.8'], 'stage_error')
    assert a['drawn'] and not a['filled'] and a['why'].startswith("strength at another view's cost: not a hold")
    z = [p for p in pts if p['variant'] == lab['ZP0-D5.8']]
    assert z and not any(p['drawn'] for p in z) and 'realism' in z[0]['why']
    # a male arm is drawn from its calyx's own family against all the flies, hollow even where it holds
    r = _pt(pts, lab['R-KD-D5.8'], 'stage_error')
    assert r['drawn'] and not r['filled'] and "another brain's wiring" in r['why']
    assert r['value'] == pytest.approx(1.0 - 0.12) and "right calyx's 4 wirings" in r['reading']
    assert json.loads(r['popup'])['level'] == pytest.approx(1.0)
    assert _pt(pts, lab['R-KD-D5.8'], 'validation2')['value'] == pytest.approx(1.2 + 0.01)
    assert _pt(pts, lab['R-KD-D5.8'], 'apl_loss')['value'] == pytest.approx(0.05 + 0.01)
    lk = [p for p in pts if p['variant'] == lab['L-KS-D5.8']]
    assert lk and not any(p['drawn'] for p in lk) and lk[0]['why'].startswith(S.NOT_HELD)
    # the reads beside and the references have no point
    for v in ('D5.8_inhadd1000 (beside)', 'R_D5.8 (beside)', 'family (reference)', 'R_family (reference)'):
        assert not _pt(pts, v, 'stage_error')['drawn']
    drawn = ('DA0-D1.8', 'DA1-D1.8', 'ZP0-D1.8', 'ZP1-D1.8', 'DA0-D1', 'ZP0-D1', 'DA0-D5.8', 'R-KD-D5.8')
    assert {p['variant'] for p in pts if p['drawn']} == {lab[v] for v in drawn}
    assert {p['variant'] for p in pts if p['filled']} == {lab[v] for v in ('ZP0-D1.8', 'ZP1-D1.8', 'DA0-D1')}


@pytest.mark.skipif(not (S.RESULTS / 'E167_calyx_neighbourhood_kckc' / 'score.json').exists(),
                    reason='the shared results are not mounted')
def test_e167_on_its_shared_tables():
    """On E167's own score: its arms but those outside a realism band on a wiring (ZP0 at D5.8) and those whose hold
    fails (L's KD and KS at D5.8) are drawn at their level plus their change, the hemibrain's on T against the
    held-out half; none fills, since the one hemibrain arm classed as holding (DA1 at D1.8) is a draw of a form whose
    draws differ."""
    sc = json.loads((S.RESULTS / 'E167_calyx_neighbourhood_kckc' / 'score.json').read_text())
    own = {v: r for v, r in sc['classes'].items() if r.get('source') == 'E167'}
    pts = pd.DataFrame(S.e167_points())
    drawn = pts[pts.drawn]
    lab = {v: S._e167_label(v, r) for v, r in own.items()}
    assert set(drawn.variant) == {lab[v] for v in own if v not in ('ZP0-D5.8', 'L-KD-D5.8', 'L-KS-D5.8')}
    assert not drawn.filled.any()
    da = drawn[drawn.variant == lab['DA1-D1.8']]
    assert len(da) and not da.filled.any()
    assert da.why.str.contains('its draws differ (first draw megamat only, second draw holds)', regex=False).all()
    for v in (lab['DA1-D1.8'], lab['DA0-D5.8']):
        x = drawn[(drawn.variant == v) & (drawn.series == 'stage_error')].iloc[0]
        assert x.reading == S.T_HELD
        assert x.value == pytest.approx(S.levels()['stage_error'] + json.loads(x.popup)['change'], abs=1e-12)


def _e174_rec(change, cls, calyx, term, gain, ratio=None, **extra):
    return dict(_class_rec(change, cls=cls), labels=dict(calyx=calyx, term=term, gain=gain, ratio=ratio),
                **{'flagged_wirings': {}, **extra})


def test_e174_fitted_calyx_on_t_family_calyx_on_all_wirings_and_the_rest_without_a_point(results):
    cl = dict(reference='family', fitted='A1', ratio_arms=['A1_r1p6', 'BK_a1000_g1_r2p9'], spreads=SPREADS,
              classes={
                  'BK_a1000_g1': _e174_rec(-0.11, 'holds', 'BK', 1000.0, 1.0),
                  'BK_a1000_g0p36': _e174_rec(-0.12, 'megamat only', 'BK', 1000.0, 0.36),
                  'BK_a1000_g2p4': dict(_e174_rec(-0.09, 'no class', 'BK', 1000.0, 2.4,
                                                  flagged_wirings={'P3': 'response rate ρ, APL on, 0.36'}),
                                        reasons=['leaves a realism band on P3']),
                  'F_a1000_g0p36': _e174_rec(-0.10, 'improves (held-out panels not all read)', 'F', 1000.0, 0.36),
                  'F_a1000_g1': _e174_rec(-0.09, 'megamat only', 'F', 1000.0, 1.0),
                  'F_a10000_g6': dict(_e174_rec(0.12, 'no class', 'F', 10000.0, 6.0),
                                      reasons=['a hold fails: F_a10000_g6_megamat_P3']),
                  'A1_r1p6': _e174_rec(-0.10, 'improves (held-out panels not all read)', 'A1', 1017.3, 1.09, 1.6),
                  'BK_a1000_g1_r2p9': dict(_e174_rec(-0.10, 'no class', 'BK', 1000.0, 1.0, 2.9),
                                           reasons=['a hold fails: BK_a1000_g1_r2p9_megamat_real'])})
    cl['variants'] = [v for v in cl['classes']]
    cl['classes']['A1'] = _e174_rec(-0.11, 'holds', 'A1', 1017.3, 1.09)
    mega = _mega({'family': 1.0, 'F_a1000_g0p36': 0.95, 'F_a1000_g1': 0.96})
    mega.loc[mega.half == 'held', ['stage', *S.STAGES]] = 5.0     # the family's calyx is read on the 'all' half
    apl = _apl({'family': 0.06, 'BK_a1000_g1': 0.07, 'BK_a1000_g0p36': 0.08, 'BK_a1000_g2p4': 0.05})
    _write(results / 'E174_pn_gain_ladder', {'classes.json': cl, 'score_megamat.csv': mega, 'score_apl16.csv': apl})
    pts = S.e174_points()
    lab = {v: S._e174_label(v, r) for v, r in cl['classes'].items()}
    assert lab['BK_a1000_g1'] == ("the fitted model's calyx (APL→bouton ×0.155, KC–KC ×3.24), pn_inhadd 1,000, "
                                  "PN gain ×1 (BK_a1000_g1), E158's grid cell on record")
    assert lab['F_a10000_g6'] == "the family's calyx, pn_inhadd 10,000, PN gain ×6 (F_a10000_g6)"
    assert lab['A1_r1p6'] == 'the fitted model (A1), the ratio of the response rates with APL off and on 1.6 (A1_r1p6)'
    # the fitted model's calyx is read as fitted, on T against the held-out half; only the cell that holds fills
    b = _pt(pts, lab['BK_a1000_g1'], 'stage_error')
    assert b['drawn'] and b['filled'] and b['value'] == pytest.approx(0.9 - 0.11) and b['reading'] == S.T_HELD
    assert json.loads(b['popup'])['bar'] == pytest.approx(-2 * 0.01)
    assert _pt(pts, lab['BK_a1000_g1'], 'validation2')['value'] == pytest.approx(1.0 + 0.01)
    assert _pt(pts, lab['BK_a1000_g1'], 'apl_loss')['value'] == pytest.approx(0.06 + 0.01)
    h = _pt(pts, lab['BK_a1000_g0p36'], 'stage_error')
    assert h['drawn'] and not h['filled'] and h['why'].startswith('megamat only: not a hold')
    # the family's calyx is fitted to no flies: all eight wirings against all the flies, megamat's series only, hollow
    f = [p for p in pts if p['variant'] == lab['F_a1000_g0p36']]
    assert {p['series'] for p in f} == {'stage_error', *S.STAGES}
    f0 = _pt(pts, lab['F_a1000_g0p36'], 'stage_error')
    assert f0['drawn'] and not f0['filled'] and f0['value'] == pytest.approx(0.9 - 0.05) and f0['reading'] == S.ALL8
    assert json.loads(f0['popup'])['bar'] is None
    assert json.loads(f0['popup'])['cls'] == ('improves (held-out panels not all read) (its class, read on T against '
                                              'the held-out half)')
    # E139's two settings, the cell outside a band, the failed hold, the ratio arms, A1 and the family: no point
    assert _pt(pts, lab['F_a1000_g1'], 'stage_error')['why'] == "E139's F_inhadd1000, drawn under E139"
    assert 'realism' in _pt(pts, lab['BK_a1000_g2p4'], 'stage_error')['why']
    assert _pt(pts, lab['F_a10000_g6'], 'stage_error')['why'].startswith(S.NOT_HELD)
    assert _pt(pts, lab['A1_r1p6'], 'stage_error')['why'] == S.E174_RATIO
    assert _pt(pts, lab['BK_a1000_g1_r2p9'], 'stage_error')['why'] == S.E174_RATIO + '; ' + S.NOT_HELD
    for v in ('A1 (beside)', 'family (reference)'):
        assert not _pt(pts, v, 'stage_error')['drawn']
    assert {p['variant'] for p in pts if p['drawn']} == {lab[v] for v in ('BK_a1000_g1', 'BK_a1000_g0p36',
                                                                         'F_a1000_g0p36')}
    assert {p['variant'] for p in pts if p['filled']} == {lab['BK_a1000_g1']}


@pytest.mark.skipif(not (S.RESULTS / 'E174_pn_gain_ladder' / 'classes.json').exists(),
                    reason='the shared results are not mounted')
def test_e174_on_its_shared_tables():
    """On E174's own classes: 20 of its 24 cells are drawn (not E139's two settings on record, the cell outside a
    realism band nor the one whose hold fails), none of the ten ratio arms, and only the fitted model's calyx at 1000
    and ×1 fills; its fitted cells are at the level plus classes.json's change on T."""
    cl = json.loads((S.RESULTS / 'E174_pn_gain_ladder' / 'classes.json').read_text())
    pts = pd.DataFrame(S.e174_points())
    lab = {v: S._e174_label(v, cl['classes'][v]) for v in cl['variants']}
    drawn = pts[pts.drawn]
    out = {'F_a1000_g1', 'F_a3141_g1', 'BK_a1000_g2p4', 'F_a10000_g6', *cl['ratio_arms']}
    assert set(drawn.variant) == {lab[v] for v in cl['variants'] if v not in out}
    assert set(drawn[drawn.filled].variant) == {lab['BK_a1000_g1']}
    x = drawn[(drawn.variant == lab['BK_a1000_g1']) & (drawn.series == 'stage_error')].iloc[0]
    assert x.reading == S.T_HELD
    assert x.value == pytest.approx(S.levels()['stage_error'] + cl['classes']['BK_a1000_g1']['megamat']['change'],
                                    abs=1e-12)


def _e177_rec(arm, base, cls, pulse=0.5, steady=0.01, slowed=False, reasons=()):
    tau = 3.0 if slowed else 1.0
    return dict(name=f'E177:{arm}@record', base=base, steady_product=steady, bouton_ves_p=steady / tau,
                bouton_tau_r=tau, pulse=pulse, slowed=slowed, status='read',
                e139=dict(cls=cls, reasons=list(reasons)))


def test_e177_calyx_depletions_at_half_on_all_wirings_and_the_rest_without_a_point(results):
    def n(a):
        return f'E177:{a}@record'
    half = {'calyx1000-dep0.01-p05': _e177_rec('calyx1000-dep0.01-p05', 'calyx1000', 'megamat only'),
            'calyx1000-dep0.03-p05': _e177_rec('calyx1000-dep0.03-p05', 'calyx1000', 'megamat only', steady=0.03),
            # planted: one outside a realism band, one whose hold fails
            'calyx1000-dep0.02-p05': _e177_rec('calyx1000-dep0.02-p05', 'calyx1000', 'megamat only', steady=0.02),
            'calyx1000-dep0.04-p05': _e177_rec('calyx1000-dep0.04-p05', 'calyx1000', 'no class', steady=0.04),
            'fitted-dep0.01-p05': _e177_rec('fitted-dep0.01-p05', 'fitted', "strength at another view's cost")}
    flies = {'calyx1000-dep0.01': _e177_rec('calyx1000-dep0.01', 'calyx1000', 'megamat only', pulse=None),
             'fitted-dep0.01': _e177_rec('fitted-dep0.01', 'fitted', 'holds', pulse=None)}
    slowed = {'calyx1000-dep0.01-r3': _e177_rec('calyx1000-dep0.01-r3', 'calyx1000', 'megamat only', pulse=None,
                                                slowed=True)}
    cl = dict(spreads=dict(half=SPREADS, flies=SPREADS), classes=dict(half=half, flies=flies), slowed=slowed,
              refs=dict(half=dict(family='family', calyx1000='F_inhadd1000', fitted='A1'),
                        flies=dict(family=n('family'), calyx1000=n('calyx1000'), fitted=n('fitted'))),
              base_twin_half='calyx1000-p05', failed_holds=['calyx1000-dep0.04-p05_megamat_P3'],
              realism_flags=dict(flies={}, half={n('calyx1000-dep0.02-p05'): {'P1': 'response rate ρ, APL on, 0.30'}}))
    d1, d3 = n('calyx1000-dep0.01-p05'), n('calyx1000-dep0.03-p05')
    # pulse 'half' in the measure's view on the 'all' half is read; the held-out half, the flies' pulses and the view
    # over all three are not
    rows = {'family': 1.0, 'F_inhadd1000': 0.96, d1: 0.94, d3: 0.92}
    mega = pd.concat([_mega(rows, key='name', halves=('all',)).assign(pulse='half', views='measure'),
                      _mega({k: 5.0 for k in rows}, key='name', halves=('held',)).assign(pulse='half', views='measure'),
                      _mega({'family': 1.0, d1: 0.3}, key='name', halves=('all',)).assign(pulse='half', views='all'),
                      _mega({'family': 1.0, d1: 0.5}, key='name', halves=('all',)).assign(pulse='flies',
                                                                                          views='measure')])
    pan = pd.concat([_panels({'family': 1.0, 'F_inhadd1000': 1.02, d1: 1.05, d3: 1.01}).assign(pulse='half',
                                                                                               views='strength'),
                     _panels({'family': 1.0, d1: 2.0}).assign(pulse='half', views='all'),
                     _panels({'family': 1.0, d1: 0.2}).assign(pulse='flies', views='strength')])
    apl = pd.concat([_apl({'family': 0.06, 'F_inhadd1000': 0.065, d1: 0.07, d3: 0.08}).assign(pulse='half'),
                     _apl({'family': 0.06, d1: 0.2}).assign(pulse='flies')])
    _write(results / 'E177_bouton_depletion_pulses', {'classes.json': cl, 'score_megamat.csv': mega,
                                                      'score_panels.csv': pan, 'score_apl16.csv': apl})
    pts = S.e177_points()
    lab = {a: S._e177_label(a, r) for a, r in [*half.items(), *flies.items(), *slowed.items()]}
    assert lab['calyx1000-dep0.01-p05'] == ("the family's calyx at the additive term 1000, with the depletion at 0.01, "
                                            "at the 0.5 s pulse (calyx1000-dep0.01-p05)")
    assert lab['calyx1000-dep0.01-r3'] == ("the family's calyx at the additive term 1000, with the depletion at 0.01, "
                                           "its recovery slowed to 3 s, at the flies' pulses (calyx1000-dep0.01-r3)")
    # fitted to no flies: all eight wirings against all the flies, the level plus the change from the family; hollow by
    # its class, no bar, and its change from its own base (E139's F at 1000) beside in the popup
    p = _pt(pts, lab['calyx1000-dep0.01-p05'], 'stage_error')
    assert p['drawn'] and not p['filled'] and p['value'] == pytest.approx(0.9 - 0.06) and p['reading'] == S.ALL8
    assert p['why'].startswith('megamat only: not a hold')
    fp = json.loads(p['popup'])
    assert fp['bar'] is None and fp['family'] == pytest.approx(1.0) and fp['change'] == pytest.approx(-0.06)
    assert fp['own_change'] == pytest.approx(-0.02) and "E139's F at 1000" in fp['own_base']
    assert fp['cls'] == 'megamat only (its class, read on T against the held-out half)'
    assert _pt(pts, lab['calyx1000-dep0.01-p05'], 'kc_soma')['value'] == pytest.approx(0.8 - 0.06)
    v = _pt(pts, lab['calyx1000-dep0.01-p05'], 'validation2')
    assert v['value'] == pytest.approx(1.0 + 0.05) and v['reading'] == S.ALL8_PANEL
    assert json.loads(v['popup'])['own_change'] == pytest.approx(0.03)
    assert _pt(pts, lab['calyx1000-dep0.01-p05'], 'apl_loss')['value'] == pytest.approx(0.06 + 0.01)
    assert _pt(pts, lab['calyx1000-dep0.03-p05'], 'stage_error')['value'] == pytest.approx(0.9 - 0.08)
    # outside a realism band, a hold that fails, the fitted model at 0.5 s, the flies' pulses, the slowed arms, the
    # base's twin and the references: no point
    assert 'realism' in _pt(pts, lab['calyx1000-dep0.02-p05'], 'stage_error')['why']
    assert _pt(pts, lab['calyx1000-dep0.04-p05'], 'stage_error')['why'].startswith(S.NOT_HELD)
    assert _pt(pts, lab['fitted-dep0.01-p05'], 'stage_error')['why'] == S.E177_FITTED_HALF
    for a in (*flies, *slowed):
        assert _pt(pts, lab[a], 'stage_error')['why'] == S.E177_FLIES
    twin = [p for p in pts if p['variant'].endswith('(calyx1000-p05)')]
    assert len(twin) == 1 and twin[0]['why'] == S.E177_BASE_TWIN and not twin[0]['drawn']
    refs = [p for p in pts if '(reference' in p['variant']]
    assert len(refs) == 6 and not any(p['drawn'] for p in refs)
    assert {p['variant'] for p in pts if p['drawn']} == {lab['calyx1000-dep0.01-p05'], lab['calyx1000-dep0.03-p05']}
    assert not any(p['filled'] for p in pts)


@pytest.mark.skipif(not (S.RESULTS / 'E177_bouton_depletion_pulses' / 'classes.json').exists(),
                    reason='the shared results are not mounted')
def test_e177_on_its_shared_tables():
    """On E177's own tables: its score tables on T against the held-out half at 0.5 s reproduce its classes there (the
    route of E139's settings); the two depletions at the calyx at 1000 at 0.5 s are drawn, both hollow ('megamat
    only'), each at the level plus its change from the family on all eight wirings; the other 15 rows have no point."""
    d = S.RESULTS / 'E177_bouton_depletion_pulses'
    cl = json.loads((d / 'classes.json').read_text())
    mega, pan = pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_panels.csv')
    mega = mega[(mega.pulse == 'half') & (mega.views == 'measure')]
    pan = pan[(pan.pulse == 'half') & (pan.views == 'strength')]
    arms = [a for a, r in cl['classes']['half'].items() if r['base'] == S.E177_CALYX]
    assert sorted(arms) == ['calyx1000-dep0.01-p05', 'calyx1000-dep0.03-p05']
    for a in arms:
        r = cl['classes']['half'][a]
        comps = S._table_comps(mega, pan, pd.DataFrame(), r['name'], 'family', S.T_WIRINGS, 'held',
                               cl['spreads']['half'], 'T', 'T', 'T', key='name')
        for k, (c, _) in S._class_comps(r['e139']).items():
            assert comps[k][0]['change'] == pytest.approx(c['change'], abs=1e-12), (a, k)
            assert comps[k][0]['se'] == pytest.approx(c['se'], abs=1e-12), (a, k)
    pts = pd.DataFrame(S.e177_points())
    drawn = pts[pts.drawn]
    lab = {a: S._e177_label(a, cl['classes']['half'][a]) for a in arms}
    assert set(drawn.variant) == set(lab.values()) and not pts.filled.any()
    assert set(drawn.series) == set(S.SERIES) and (drawn.groupby('variant').size() == len(S.SERIES)).all()
    assert all(w.startswith('megamat only: not a hold') for w in drawn.why)
    lv = S.levels()
    for r in drawn.itertuples():
        assert r.value == pytest.approx(lv[r.series] + json.loads(r.popup)['change'], abs=1e-12)
    assert len(pts[~pts.drawn].variant.unique()) == 2 + 4 + 2 + 1 + 3 + 3


def _e181_rec(arm, base, depletion='', bound='', pulse=0.5, panels_read=False, cls='holds', change=-0.12,
              status='read'):
    p, tau = {'': (None, None), 'dep0.01': (0.01, 1.0), 'dep0.02': (0.02, 1.0), 'dep0.03': (0.03, 1.0),
              'dep0.01-r0.2': (0.05, 0.2)}[depletion]
    kws = dict(bouton_ves_p=p, bouton_tau_r=tau) if p is not None else {}
    if bound:
        kws['kc_adapt_tau'] = 3.0
    e = _class_rec(change, cls=cls) if status == 'read' else None
    return dict(name=arm, base=base, depletion=depletion, bound=bound, pulse=pulse, kws=kws, status=status, e139=e,
                panels_read=panels_read)


def test_e181_arm_at_half_with_its_panels_as_fitted_and_the_rest_without_a_point(results):
    def n(a):
        return f'E181:{a}@record'
    half = {'fitted-dep0.01-ceil3-p05': _e181_rec('fitted-dep0.01-ceil3-p05', 'fitted', 'dep0.01', 'ceil3',
                                                  panels_read=True),
            'fitted-dep0.02-p05': _e181_rec('fitted-dep0.02-p05', 'fitted', 'dep0.02',
                                            cls="strength at another view's cost"),
            'fitted-dep0.01-a500t-p05': _e181_rec('fitted-dep0.01-a500t-p05', 'fitted', 'dep0.01', 'a500t',
                                                  status='no class: a hold fails'),
            'BK-a3141-g1-dep0.03-p05': _e181_rec('BK-a3141-g1-dep0.03-p05', 'BK-a3141-g1', 'dep0.03',
                                                 cls="strength at another view's cost"),
            # planted: read at its panels, one outside a realism band and one whose hold fails
            'BK-a3141-g1-dep0.01-p05': _e181_rec('BK-a3141-g1-dep0.01-p05', 'BK-a3141-g1', 'dep0.01',
                                                 panels_read=True),
            'fitted-dep0.03-p05': _e181_rec('fitted-dep0.03-p05', 'fitted', 'dep0.03', panels_read=True)}
    flies = {'fitted-dep0.01-ceil3': _e181_rec('fitted-dep0.01-ceil3', 'fitted', 'dep0.01', 'ceil3', pulse=None),
             'fitted-dep0.01-r0.2': _e181_rec('fitted-dep0.01-r0.2', 'fitted', 'dep0.01-r0.2', pulse=None,
                                              cls="strength at another view's cost"),
             'BK-a3141-g1-a500t': _e181_rec('BK-a3141-g1-a500t', 'BK-a3141-g1', bound='a500t', pulse=None,
                                            cls='improves (held-out panels not all read)')}
    cl = dict(spreads=dict(half=SPREADS, flies=SPREADS), classes=dict(half=half, flies=flies),
              refs=dict(half={'family': 'family', 'fitted': 'A1', 'fitted-dep0.01': 'E177:fitted-dep0.01-p05@record',
                              'BK-a3141-g1': 'BK_a3141_g1'},
                        flies={'family': 'E175:family@record', 'fitted': 'E175:fitted@record',
                               'fitted-dep0.01': 'E177:fitted-dep0.01@record',
                               'BK-a3141-g1': 'E178:BK-a3141-g1@record'}),
              failed_holds=['fitted-dep0.01-a500t-p05_megamat_P2', 'fitted-dep0.03-p05_validation2_M1'],
              realism_flags=dict(flies={}, half={n('BK-a3141-g1-dep0.01-p05'): {'P3': 'response rate ρ, APL on, 0.30'}}))
    # pulse 'half' on T is read; the flies' pulses and S's wirings are not
    held = n('fitted-dep0.01-ceil3-p05')
    apl = pd.concat([_apl({'family': 0.06, 'A1': 0.075, held: lambda w: 0.07 if w in S.T_WIRINGS else 0.5},
                          wirings=S.WIRINGS).assign(pulse='half'),
                     _apl({'E175:family@record': 0.06, n('fitted-dep0.01-ceil3'): 0.2}).assign(pulse='flies')])
    _write(results / 'E181_bound_and_depletion_terms', {'classes.json': cl, 'score_apl16.csv': apl})
    pts = S.e181_points()
    lab = {a: S._e181_label(a, r) for a, r in [*half.items(), *flies.items()]}
    assert lab['fitted-dep0.01-ceil3-p05'] == ('the fitted model (A1) with the depletion at 0.01 and the firing '
                                               'ceiling, at the 0.5 s pulse (fitted-dep0.01-ceil3-p05)')
    assert lab['fitted-dep0.01-r0.2'] == ("the fitted model (A1) with the depletion at 0.01, its recovery over 0.2 s, "
                                          "at the flies' pulses (fitted-dep0.01-r0.2)")
    assert lab['BK-a3141-g1-a500t'] == ("the fitted model's calyx at the additive term 3141 (E178's BK-a3141-g1) with "
                                        "the rising threshold, at the flies' pulses (BK-a3141-g1-a500t)")
    # as fitted: on T against the held-out half, the level plus the class's change, with its bar; filled (holds)
    p = _pt(pts, lab['fitted-dep0.01-ceil3-p05'], 'stage_error')
    assert p['drawn'] and p['filled'] and p['value'] == pytest.approx(0.9 - 0.12) and p['reading'] == S.T_HELD
    fp = json.loads(p['popup'])
    assert fp['bar'] == pytest.approx(-0.02) and fp['cls'] == 'holds'
    assert _pt(pts, lab['fitted-dep0.01-ceil3-p05'], 'kc_soma')['value'] == pytest.approx(0.8 - 0.06)
    v = _pt(pts, lab['fitted-dep0.01-ceil3-p05'], 'validation2')
    assert v['value'] == pytest.approx(1.0 + 0.01) and v['reading'] == S.T_PANEL
    a = _pt(pts, lab['fitted-dep0.01-ceil3-p05'], 'apl_loss')
    assert a['value'] == pytest.approx(0.06 + 0.01) and a['reading'] == 'the held-out wirings (T)'
    assert {p['series'] for p in pts if p['drawn']} == set(S.SERIES)
    # a read outside a realism band, a hold that fails, megamat alone at 0.5 s, the flies' pulses, the references: no
    # point
    assert _pt(pts, lab['BK-a3141-g1-dep0.01-p05'], 'stage_error')['why'].startswith('outside the realism bands: P3')
    x = _pt(pts, lab['fitted-dep0.03-p05'], 'stage_error')
    assert x['why'].startswith(S.NOT_HELD) and 'validation2_M1' in x['why']
    for arm in ('fitted-dep0.02-p05', 'BK-a3141-g1-dep0.03-p05'):
        assert _pt(pts, lab[arm], 'stage_error')['why'] == S.E181_MEGAMAT_HALF
    assert _pt(pts, lab['fitted-dep0.01-a500t-p05'], 'stage_error')['why'] == (S.E181_MEGAMAT_HALF
                                                                               + ' (no class: a hold fails)')
    for arm in flies:
        assert _pt(pts, lab[arm], 'stage_error')['why'] == S.E177_FLIES
    refs = [p for p in pts if '(reference' in p['variant']]
    assert len(refs) == 8 and not any(p['drawn'] for p in refs)
    assert {p['variant'] for p in pts if p['drawn']} == {lab['fitted-dep0.01-ceil3-p05']}
    # hollow by any class but a hold
    half['fitted-dep0.01-ceil3-p05']['e139']['cls'] = 'megamat only'
    _write(results / 'E181_bound_and_depletion_terms', {'classes.json': cl})
    p = _pt(S.e181_points(), lab['fitted-dep0.01-ceil3-p05'], 'stage_error')
    assert p['drawn'] and not p['filled'] and p['why'].startswith('megamat only: not a hold')


@pytest.mark.skipif(not (S.RESULTS / 'E181_bound_and_depletion_terms' / 'classes.json').exists(),
                    reason='the shared results are not mounted')
def test_e181_on_its_shared_tables():
    """On E181's own tables: the one arm at 0.5 s read at every held-out panel (the twin of step 3p's arm,
    'fitted-dep0.01-ceil3-p05') is drawn on every series, filled (it holds), at the level plus its class's change on T
    (the APL effect: score_apl16.csv's rows at pulse 'half' on T, against the family's); its four other arms at 0.5 s,
    its ten at the flies' pulses and its eight references have no point."""
    d = S.RESULTS / 'E181_bound_and_depletion_terms'
    cl = json.loads((d / 'classes.json').read_text())
    arm = 'fitted-dep0.01-ceil3-p05'
    assert [a for a, r in cl['classes']['half'].items() if r.get('panels_read')] == [arm]
    e = cl['classes']['half'][arm]['e139']
    assert e['cls'] == 'holds'
    pts = pd.DataFrame(S.e181_points())
    drawn = pts[pts.drawn]
    assert set(drawn.variant) == {S._e181_label(arm, cl['classes']['half'][arm])} and drawn.filled.all()
    assert set(drawn.series) == set(S.SERIES) and len(drawn) == len(S.SERIES)
    lv = S.levels()
    x = drawn.set_index('series')
    for k, (c, _) in S._class_comps(e).items():
        assert x.loc[k, 'value'] == pytest.approx(lv[k] + c['change'], abs=1e-12), k
    a = pd.read_csv(d / 'score_apl16.csv')
    a = a[a.pulse == 'half'].set_index(['arm', 'wiring'])
    for k, col in S.APL_SERIES.items():
        ch = np.mean([a.loc[(f'E181:{arm}@record', w), col] - a.loc[('family', w), col] for w in S.T_WIRINGS])
        assert x.loc[k, 'value'] == pytest.approx(lv[k] + ch, abs=1e-12), k
    assert len(pts[~pts.drawn].variant.unique()) == 4 + 10 + 8


def _e184_tables(results, at_bound=(), flags=None, bands_kept=True):
    """E184's results folder in its layout: the score of its one round, its stage and APL16 write-up tables and the
    point of record's reads in variants.csv (`at_bound`: (panel, wiring) whose hold failed)."""
    per = {n: dict(change_T=[0.05] * 4, change_T_mean=0.05, stage_change={s: 0.05 for s in S.STAGES})
           for n in ('ridge', 'structured', 'constrained', 'permA', 'permB', 'label1', 'label2')}
    per['sparse'] = dict(change_T=[0.01, 0.02, 0.0, 0.01], change_T_mean=0.01,
                         stage_change={'pn_dendrite': 0.0, 'pn_bouton': 0.02, 'kc_claw': 0.03, 'kc_soma': -0.01})
    sc = dict(site='aplbouton', base='F', point_of_record='sparse',
              points={n: dict(multiple=m) for n, m in (('ridge', 2.0), ('structured', 1.5), ('sparse', 1.0),
                                                       ('constrained', 1.0), ('permA', 2.0), ('permB', 2.0))},
              per_point=per, panel_change={'validation2/validation2/on': 0.05, 'mixtures/cmix/on': 0.0,
                                           'apl16/apl16/on': 0.08, 'apl16/apl16/off': -0.002},
              bands_kept=bands_kept, folds=dict(keep=-1.7),
              controls=dict(permA=-0.08, permB=-0.1, label1=-0.003, label2=0.006),
              classes=dict(se=0.01, megamat_only=True, improves_and_holds=False))
    st = pd.DataFrame([dict(point='family', T_stage=1.05, **{f'T_{s}': 1.0 for s in S.STAGES}),
                       dict(point='sparse', T_stage=1.06, **{f'T_{s}': 1.0 + c for s, c in
                                                             per['sparse']['stage_change'].items()})])
    var = pd.DataFrame([dict(solution='sparse', part=part, panel=pan, wiring=w, at_bound_thr=(pan, w) in at_bound,
                             at_bound_apl=False)
                        for part, pans, ws in (('record_T', ('megamat',), S.T_WIRINGS),
                                               ('record_panel', ('validation2', 'mixtures', 'apl16'), S.WIRINGS))
                        for pan in pans for w in ws])
    _write(results / 'E184_glomerulus_apl_fit',
           {'score_F_aplbouton.json': sc, 'writeup_stages.csv': st, 'variants.csv': var,
            'writeup_apl16.csv': _apl({'family': 0.06, 'sparse': 0.07}, key='point', flags=flags)})


def test_e184_point_of_record_at_its_changes_and_the_rest_without_a_point(results):
    _e184_tables(results)
    pts = S.e184_points()
    rec = ('the sparse solution at ×1, the point of record (gains at APL→bouton by glomerulus, fitted on S against the '
           'fit half)')
    # megamat on T against the held-out half: the level plus the change, with the classes' standard error and bar on
    # the stage error, and the readings beside from the write-up's stages
    p = _pt(pts, rec, 'stage_error')
    assert p['drawn'] and not p['filled'] and p['value'] == pytest.approx(0.9 + 0.01) and p['reading'] == S.T_HELD
    assert p['why'].startswith('megamat only: it falls where fitted') and 'not a hold' in p['why']
    fp = json.loads(p['popup'])
    assert fp['se'] == pytest.approx(0.01) and fp['bar'] == pytest.approx(-0.02)
    assert fp['arm'] == pytest.approx(1.06) and fp['family'] == pytest.approx(1.05)
    k = _pt(pts, rec, 'kc_claw')
    assert k['value'] == pytest.approx(0.8 + 0.03) and json.loads(k['popup'])['se'] is None
    assert _pt(pts, rec, 'pn_dendrite')['value'] == pytest.approx(0.9)
    # the held-out panels on the eight wirings, as its experiment scored them; the APL effect from its APL16 reads
    v = _pt(pts, rec, 'validation2')
    assert v['value'] == pytest.approx(1.0 + 0.05) and v['reading'] == S.E184_PANEL_WHERE
    assert 'no panel entered the fit' in v['reading']
    assert _pt(pts, rec, 'apl16_on')['value'] == pytest.approx(1.0 + 0.08)
    a = _pt(pts, rec, 'apl_loss')
    assert a['value'] == pytest.approx(0.06 + 0.01) and a['reading'] == S.E184_APL_WHERE
    assert {p['series'] for p in pts if p['drawn']} == set(S.SERIES)
    assert not any(p['filled'] for p in pts)
    # the other solutions (megamat alone on T) and the yardsticks: no point
    for name in ('the ridge over 36 gains', 'the structured solution', 'the constrained twin'):
        assert _pt(pts, name, 'stage_error')['why'] == S.E184_MEGAMAT_ALONE
    for name in [*S.E184_CONTROLS.values(), 'the odor folds (the ridge fitted without a part of the odors)']:
        x = _pt(pts, name, 'stage_error')
        assert not x['drawn'] and x['why'] == S.E184_YARDSTICK
    assert {p['variant'] for p in pts if p['drawn']} == {rec}


def test_e184_point_of_record_without_a_point_when_not_held_or_flagged(results):
    rec = ('the sparse solution at ×1, the point of record (gains at APL→bouton by glomerulus, fitted on S against the '
           'fit half)')
    _e184_tables(results, at_bound=[('apl16', 'P2')])
    x = _pt(S.e184_points(), rec, 'stage_error')
    assert not x['drawn'] and x['why'].startswith(S.NOT_HELD) and 'apl16 P2' in x['why']
    _e184_tables(results, flags={('sparse', 'M1'): 'response rate ρ, APL on, 0.30'})
    x = _pt(S.e184_points(), rec, 'stage_error')
    assert not x['drawn'] and x['why'].startswith('outside the realism bands: M1')
    _e184_tables(results, bands_kept=False)
    assert not _pt(S.e184_points(), rec, 'stage_error')['drawn']


@pytest.mark.skipif(not (S.RESULTS / 'E184_glomerulus_apl_fit' / 'score_F_aplbouton.json').exists(),
                    reason='the shared results are not mounted')
def test_e184_on_its_shared_tables():
    """On E184's own tables: its point of record (the sparse solution at ×1) is drawn on every series, hollow ('megamat
    only'), each at the level plus its change: score_F_aplbouton.json's on megamat and the panels, the APL16 reads'
    mean change from the family's on the eight wirings; the three other solutions and the five yardsticks have none."""
    d = S.RESULTS / 'E184_glomerulus_apl_fit'
    sc = json.loads((d / 'score_F_aplbouton.json').read_text())
    assert sc['point_of_record'] == 'sparse' and sc['classes']['megamat_only']
    pts = pd.DataFrame(S.e184_points())
    drawn = pts[pts.drawn]
    assert drawn.variant.nunique() == 1 and not pts.filled.any()
    assert set(drawn.series) == set(S.SERIES)
    lv = S.levels()
    x = drawn.set_index('series')
    assert x.loc['stage_error', 'value'] == pytest.approx(lv['stage_error'] + sc['per_point']['sparse']['change_T_mean'])
    for s in S.STAGES:
        assert x.loc[s, 'value'] == pytest.approx(lv[s] + sc['per_point']['sparse']['stage_change'][s])
    for k, key in S.E136_PANELS.items():
        assert x.loc[k, 'value'] == pytest.approx(lv[k] + sc['panel_change'][key])
    a = pd.read_csv(d / 'writeup_apl16.csv').set_index(['point', 'wiring'])
    ch = np.mean([a.loc[('sparse', w), 'cal_pattern'] - a.loc[('family', w), 'cal_pattern'] for w in S.WIRINGS])
    assert x.loc['apl_pattern', 'value'] == pytest.approx(lv['apl_pattern'] + ch)
    assert len(pts[~pts.drawn].variant.unique()) == 3 + 5


def test_e186_rules_on_all_eight_wirings_or_on_t_and_the_controls_without_a_point(results, monkeypatch):
    W8, T = list(S.WIRINGS), list(S.T_WIRINGS)
    no_step2 = 'not read on the eight wirings with every panel (step 2)'

    def arm(name, desc, rec=None, on_t=None, ws=W8, **extra):
        return {name: dict(dict(arm=name, spec=dict(name=name, description=desc), wirings=list(ws), held=True,
                                holds_failed=[], cls=rec.get('cls') if rec else None,
                                on_T=on_t or _class_rec(-0.5), **({'all_eight': rec} if rec else {})), **extra)}
    # an arm read on T alone: megamat and the APL16 input, validation2 and the mixtures not read
    t_rec = lambda change: dict(_class_rec(change, cls=None), panels={
        **{k: _cmp(0.01) for k in ('apl16/apl16/on', 'apl16/apl16/off')},
        **{k: dict(n=0, complete=False) for k in ('validation2/validation2/on', 'mixtures/cmix/on')}})
    classes = {**arm('G-A', 'rule G over experience A', ws=[], why_no_class=no_step2,
                     steady={'P3': dict(settled=False), 'P4': dict(settled=False), 'M2': dict(settled=True),
                             'M3': dict(settled=True)}),
               **arm('G-B', 'rule G over experience B', _class_rec(0.02, cls='does not improve')),
               **arm('V-A', 'rule V over experience A', on_t=t_rec(0.01), ws=T, why_no_class=no_step2),
               # outside a realism band on one wiring (score.json's realism_flags), a hold that fails: no point
               **arm('Vf-B', "rule V over experience B, from the family's factors",
                     _class_rec(0.03, cls='does not improve')),
               **arm('N1-A', 'form N at exponent 1 over experience A', on_t=t_rec(0.01), ws=T,
                     holds_failed=['N1-A_megamat_P3'], why_no_class=no_step2),
               **arm('C100', "the family's factors with the largest held to 100 times the smallest", on_t=t_rec(0.0),
                     ws=T, why_no_class=no_step2),
               **arm('X1', "the family's form at exponent 1", _class_rec(0.004, cls='does not improve'))}
    sc = dict(arms=list(classes), classes=classes,
              realism_flags={'Vf-B': {'M3': 'response rate ρ, APL on, 0.36 (below 0.37)'}})
    # G-B's APL effect on all eight wirings, +0.02 on T and 0 on S (+0.01 over the eight); V-A's on T only, +0.01
    apl = _apl({'family': 0.06, 'G-B': lambda w: 0.08 if w in T else 0.06, 'V-A': lambda w: 0.07 if w in T else 0.5,
                'Vf-B': 0.07, 'X1': 0.06, 'C100': 0.06})
    _write(results / 'E186_apl_plasticity_rule', {'score.json': sc, 'lock.json': dict(control_arms=['C100', 'X1']),
                                                   'score_apl16.csv': apl})
    pts = S.e186_points()
    gb = 'G-B: rule G over experience B'
    p = _pt(pts, gb, 'stage_error')
    # fitted to no flies: all eight wirings against all the flies, hollow by its class, no bar
    assert p['drawn'] and not p['filled'] and p['value'] == pytest.approx(0.9 + 0.02) and p['reading'] == S.ALL8
    assert p['why'].startswith('does not improve: not a hold')
    fp = json.loads(p['popup'])
    assert fp['bar'] is None and fp['cls'] == 'does not improve (its class, read on all eight wirings against all the flies)'
    assert _pt(pts, gb, 'kc_soma')['value'] == pytest.approx(0.8 + 0.01)
    assert _pt(pts, gb, 'cmix')['reading'] == S.ALL8_PANEL
    assert _pt(pts, gb, 'apl_loss')['value'] == pytest.approx(0.06 + 0.01)
    # V-A on T: megamat's series and the APL16 input's only, with no class of record
    va = 'V-A: rule V over experience A'
    v = _pt(pts, va, 'stage_error')
    assert v['drawn'] and not v['filled'] and v['value'] == pytest.approx(0.9 + 0.01)
    assert v['reading'].startswith('the held-out wirings (T)') and v['why'] == 'no class: ' + no_step2
    assert json.loads(v['popup'])['cls'] == f'no class: {no_step2}; read on T against all the flies'
    assert {q['series'] for q in pts if q['variant'] == va} == set(S.SERIES) - {'validation2', 'cmix'}
    assert _pt(pts, va, 'apl16_on')['reading'] == S.T_PANEL
    assert _pt(pts, va, 'apl_loss')['value'] == pytest.approx(0.06 + 0.01)
    # G-A on no wiring (its steady state settled on two of four), a realism flag, a hold that fails: no point
    ga = _pt(pts, 'G-A: rule G over experience A', 'stage_error')
    assert not ga['drawn'] and ga['why'] == 'read on 0 wirings; its steady state settled on 2 of 4 wirings'
    vf = [q for q in pts if q['variant'].startswith('Vf-B: ')]
    assert vf and not any(q['drawn'] for q in vf) and vf[0]['why'].startswith('outside the realism bands: M3: ')
    n1 = _pt(pts, 'N1-A: form N at exponent 1 over experience A', 'stage_error')
    assert not n1['drawn'] and n1['why'].startswith(S.NOT_HELD) and 'N1-A_megamat_P3' in n1['why']
    # the lock's controls of the range are yardsticks: no point, whatever their class
    for c in ("C100: the family's factors with the largest held to 100 times the smallest",
              "X1: the family's form at exponent 1"):
        x = _pt(pts, c, 'stage_error')
        assert not x['drawn'] and x['why'] == S.E186_CONTROL
    assert {q['variant'] for q in pts if q['drawn']} == {gb, va}
    assert all(not q['filled'] for q in pts)
    # E186's points are hollow: its point on a series is its lowest hollow one, and no staircase steps on it
    idx = pd.DataFrame([dict(exp='E186', name="a plasticity rule for APL's weights onto the KCs (design)",
                             completed=datetime(2026, 12, 15, 13, 0))])
    monkeypatch.setattr(SP, 'experiment_index', lambda: idx)
    monkeypatch.setattr(S, 'ADAPTERS', {'E186': S.e186_points})
    b = S.collect()
    b = b[b.best_of_exp].set_index('series')
    assert b.loc['stage_error', 'variant'] == va and not b.new_best.any() and not b.filled.any()


@pytest.mark.skipif(not (S.RESULTS / 'E186_apl_plasticity_rule' / 'score.json').exists(),
                    reason='the shared results are not mounted')
def test_e186_on_its_shared_tables():
    """On E186's own tables: each arm's comparisons (all eight wirings, or T for an arm read there only) are those read
    from the score tables against all the flies; nine arms are drawn, all hollow, each at the level plus its change from
    the family: G-B, V-B and Vf-B on every series, by their class (does not improve), and the six read on T on
    megamat's and the APL16 input's series, with no class; G-A and the controls C100, C10 and X1 have no point."""
    d = S.RESULTS / 'E186_apl_plasticity_rule'
    sc = json.loads((d / 'score.json').read_text())
    mega, pan = pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_panels.csv')
    # its megamat table holds the measure's view (strength by odor) and all three views
    mega = mega[mega.views.astype(str) == sc['measure']]
    for v, r in sc['classes'].items():
        if not r.get('wirings'):
            continue
        rec, ws = (r['all_eight'], S.WIRINGS) if r.get('all_eight') else (r['on_T'], S.T_WIRINGS)
        comps = S._table_comps(mega, pan, pd.DataFrame(), v, 'family', ws, 'all', sc['spreads'], 'a', 'b', 'c',
                               key='arm')
        for k, (c, _) in S._class_comps(rec).items():
            if not c.get('complete'):
                continue
            assert c['n'] == len(ws), (v, k)
            assert comps[k][0]['change'] == pytest.approx(c['change'], abs=1e-12), (v, k)
            assert comps[k][0]['se'] == pytest.approx(c['se'], abs=1e-12), (v, k)
    pts = pd.DataFrame(S.e186_points())
    drawn = pts[pts.drawn]
    label = lambda a: S._e186_label(a, sc['classes'][a])
    eight, on_t = ['G-B', 'V-B', 'Vf-B'], ['V-A', 'Vf-A', 'N1-A', 'N2-A', 'N1-B', 'N2-B']
    assert set(drawn.variant) == {label(a) for a in eight + on_t} and not pts.filled.any()
    lv = S.levels()
    for r in drawn.itertuples():
        assert r.value == pytest.approx(lv[r.series] + json.loads(r.popup)['change'], abs=1e-12)
    for a in eight:
        x = drawn[drawn.variant == label(a)]
        assert set(x.series) == set(S.SERIES) and x.why.str.startswith('does not improve').all()
    for a in on_t:
        x = drawn[drawn.variant == label(a)]
        assert set(x.series) == set(S.SERIES) - {'validation2', 'cmix'}
        assert x.reading.str.startswith('the held-out wirings (T)').all() and x.why.str.startswith('no class').all()
    undrawn = pts[~pts.drawn].set_index('variant').why
    assert set(undrawn.index) == {label(a) for a in ('G-A', 'C100', 'C10', 'X1')}
    assert undrawn[label('G-A')].startswith('read on 0 wirings; its steady state settled on 2 of')
    assert (undrawn.drop(label('G-A')) == S.E186_CONTROL).all()


def test_e188_step2_arm_on_all_eight_wirings_and_the_rest_without_a_point(results, monkeypatch):
    W8 = list(S.WIRINGS)
    arm = 'F-C-aplkc-d2'
    arms = {arm: dict(arm=arm, role='record', description='C at APL->KC, dose 2', scored=True),
            'F-Cr-kcapl-d2': dict(arm='F-Cr-kcapl-d2', role='test', description='C reversed at KC->APL, dose 2',
                                  scored=True),
            'L0-Cr-kcapl-d1': dict(arm='L0-Cr-kcapl-d1', role='record', description='C reversed at KC->APL in L0',
                                   scored=True),
            'F-P1-aplkc-d2': dict(arm='F-P1-aplkc-d2', role='draw', description='P1 at APL->KC, dose 2', scored=True),
            'F-P5-aplkc-d2': dict(arm='F-P5-aplkc-d2', role='draw', description='P5 at APL->KC, dose 2', scored=True),
            'F-P-aplkc-d2': dict(arm='F-P-aplkc-d2', role='control of record', description='P at APL->KC, dose 2',
                                 scored=True),
            'A1-Cr-kcapl-d1': dict(arm='A1-Cr-kcapl-d1', role='test', description='at the fitted model', scored=False)}
    rec = dict(_class_rec(0.02, cls='does not improve'), megamat=dict(_cmp(0.02), n=8))
    step2 = {arm: dict(arm=arm, complete=True, cls='does not improve', all_eight=rec, apl16=dict(flags={}),
                       draw_at_validation2=dict(draw='F-P5-aplkc-d2', change_arm=-0.03, change_draw=-0.01))}
    # its APL effect on all eight wirings, +0.02 on T and 0 on S (+0.01 over the eight), from the write-up's table
    apl = _apl({'family': 0.06, arm: lambda w: 0.08 if w in S.T_WIRINGS else 0.06}, key='name')
    _write(results / 'E188_permuted_control_redrawn', {'score.json': dict(arms=arms, step2=step2),
                                                       'writeup_apl16.csv': apl})
    pts = S.e188_points()
    label = 'F-C-aplkc-d2: C at APL→KC, dose 2'
    p = _pt(pts, label, 'stage_error')
    # fitted to no flies: all eight wirings against all the flies, hollow by its class, no bar
    assert p['drawn'] and not p['filled'] and p['value'] == pytest.approx(0.9 + 0.02) and p['reading'] == S.ALL8
    assert p['why'].startswith('does not improve: not a hold')
    fp = json.loads(p['popup'])
    assert fp['bar'] is None and fp['cls'] == 'does not improve (its class, read on all eight wirings against all the flies)'
    assert _pt(pts, label, 'kc_soma')['value'] == pytest.approx(0.8 + 0.01)
    assert _pt(pts, label, 'validation2')['reading'] == S.ALL8_PANEL
    a = _pt(pts, label, 'apl_loss')
    assert a['value'] == pytest.approx(0.06 + 0.01) and a['reading'] == S.ALL8_APL
    assert {q['series'] for q in pts if q['drawn']} == set(S.SERIES)
    # its other arms: the draws and P of record are controls (the draw at validation2 beside said so), the arms on T
    # alone are megamat alone; an arm not scored has no row
    why = {q['variant']: q['why'] for q in pts if not q['drawn']}
    assert why == {'F-Cr-kcapl-d2: C reversed at KC→APL, dose 2': S.E188_MEGAMAT_ALONE,
                   'L0-Cr-kcapl-d1: C reversed at KC→APL in L0': S.E188_MEGAMAT_ALONE,
                   'F-P1-aplkc-d2: P1 at APL→KC, dose 2': S.E188_CONTROL,
                   'F-P5-aplkc-d2: P5 at APL→KC, dose 2': S.E188_CONTROL + '; read at validation2 beside',
                   'F-P-aplkc-d2: P at APL→KC, dose 2': S.E188_CONTROL}
    # hollow: no staircase steps on it
    idx = pd.DataFrame([dict(exp='E188', name='the permuted control of the per-glomerulus gains drawn again (design)',
                             completed=datetime(2026, 12, 15, 19, 6))])
    monkeypatch.setattr(SP, 'experiment_index', lambda: idx)
    monkeypatch.setattr(S, 'ADAPTERS', {'E188': S.e188_points})
    b = S.collect()
    b = b[b.best_of_exp].set_index('series')
    assert b.loc['stage_error', 'variant'] == label and not b.new_best.any() and not b.filled.any()
    # a realism flag on the APL16 input, a hold that fails, or step 2 not done: no point
    step2[arm]['apl16'] = dict(flags={'M3': 'response rate ρ, APL on, 0.36 (below 0.37)'})
    _write(results / 'E188_permuted_control_redrawn', {'score.json': dict(arms=arms, step2=step2)})
    x = [q for q in S.e188_points() if q['variant'] == label]
    assert x and not any(q['drawn'] for q in x) and x[0]['why'].startswith('outside the realism bands: M3: ')
    step2[arm]['apl16'] = dict(flags={})
    step2[arm]['all_eight'] = dict(rec, reasons=['a hold fails: F-C-aplkc-d2_apl16_P3'])
    _write(results / 'E188_permuted_control_redrawn', {'score.json': dict(arms=arms, step2=step2)})
    x = _pt(S.e188_points(), label, 'stage_error')
    assert not x['drawn'] and x['why'].startswith(S.NOT_HELD) and 'F-C-aplkc-d2_apl16_P3' in x['why']
    step2[arm] = dict(arm=arm, complete=False, cls=None, reads_missing=['F-C-aplkc-d2_apl16_P3'])
    _write(results / 'E188_permuted_control_redrawn', {'score.json': dict(arms=arms, step2=step2)})
    x = _pt(S.e188_points(), label, 'stage_error')
    assert not x['drawn'] and x['why'] == 'read on 0 wirings in step 2 (its reads not all done)'


@pytest.mark.skipif(not (S.RESULTS / 'E188_permuted_control_redrawn' / 'writeup_apl16.csv').exists(),
                    reason='the shared results are not mounted')
def test_e188_on_its_shared_tables():
    """On E188's own tables: its one step 2 arm (C at APL→KC at dose 2) is drawn on every series, hollow by its class
    (does not improve), each at the level plus its change from the family on the eight wirings against all the flies:
    score.json's `step2[arm].all_eight` on megamat and the panels, writeup_apl16.csv's mean change from the family on
    the APL effect; every one of its points lies above its line's staircase as the shared tables stand, so no staircase
    steps; its other scored arms (the draws and controls, and the arms read on megamat on T alone) have none."""
    d = S.RESULTS / 'E188_permuted_control_redrawn'
    sc = json.loads((d / 'score.json').read_text())
    arm = 'F-C-aplkc-d2'
    rec = sc['step2'][arm]['all_eight']
    assert list(sc['step2']) == [arm] and sc['step2'][arm]['cls'] == 'does not improve'
    pts = pd.DataFrame(S.e188_points())
    drawn = pts[pts.drawn]
    assert drawn.variant.nunique() == 1 and not pts.filled.any() and set(drawn.series) == set(S.SERIES)
    assert drawn.why.str.startswith('does not improve').all()
    lv = S.levels()
    x = drawn.set_index('series')
    assert x.loc['stage_error', 'value'] == pytest.approx(lv['stage_error'] + rec['megamat']['change'])
    for s in S.STAGES:
        assert x.loc[s, 'value'] == pytest.approx(lv[s] + rec['stages'][s]['change'])
    for k, key in S.E136_PANELS.items():
        assert x.loc[k, 'value'] == pytest.approx(lv[k] + rec['panels'][key]['change'])
    a = pd.read_csv(d / 'writeup_apl16.csv').set_index(['name', 'wiring'])
    for k, col in S.APL_SERIES.items():
        ch = np.mean([a.loc[(arm, w), col] - a.loc[('family', w), col] for w in S.WIRINGS])
        assert x.loc[k, 'value'] == pytest.approx(lv[k] + ch)
    # the values that the planner's tool change named (megamat's stage error 0.925 against the family's 0.918; the
    # APL-effect loss 0.063 and its pattern part 0.061)
    assert round(x.loc['stage_error', 'value'], 3) == 0.925 and round(rec['megamat']['ref'], 3) == 0.918
    assert (round(x.loc['apl_loss', 'value'], 3), round(x.loc['apl_pattern', 'value'], 3)) == (0.063, 0.061)
    undrawn = pts[~pts.drawn]
    assert set(undrawn.why.str.split(';').str[0]) <= {S.E188_CONTROL, S.E188_MEGAMAT_ALONE}
    assert len(undrawn) == sum(1 for v, r in sc['arms'].items() if r.get('scored') and v not in sc['step2'])
    p = S.RESULTS / 'summary_progress' / 'stage_progress_best.csv'
    if p.exists():
        best = pd.read_csv(p)
        best = best[best.exp.astype(str) != 'E188'].groupby('series').value.min()
        for r in drawn.itertuples():
            assert r.value > best[r.series], r.series


E192_PAIRS = ('F-J', 'F-B', 'A1-J', 'A1-B')
E192_KEYS = ('validation2/validation2/on', 'mixtures/cmix/on', 'apl16/apl16/on', 'apl16/apl16/off')


def _e192_tables(results, at_bound=(), flagged=None):
    """E192's results folder in its layout: score.json's levels on T against the held-out half, score_points.csv's
    four pairs, writeup_panels_summary.csv (strength and all views, readings 'all8' and 'T'), writeup_apl16.csv and
    score_arms.csv's part D arms (`at_bound`: pairs held at a bound; `flagged`: {(pair, reading): flags})."""
    flagged = flagged or {}
    stage = {'family': 1.05, 'A1-base': 0.93, 'F-J': 1.02, 'F-B': 1.01, 'A1-J': 0.90, 'A1-B': 0.91}
    lt = {n: dict(stage=v, pn_dendrite=1.0 if n in ('family',) or n.startswith('F-') else 0.86,
                  pn_bouton=v + 0.1, kc_claw=v - 0.1, kc_soma=v - 0.05) for n, v in stage.items()}
    sc = dict(levels=dict(T_b=lt, T_a={}, all8={}))
    pts = pd.DataFrame([dict(name=n, point=n[-1], base=n.split('-')[0], se_T_b=0.004 if n.startswith('F-') else 0.003,
                             change_T_b=stage[n] - (stage['family'] if n.startswith('F-') else stage['A1-base']),
                             at_bound=n in at_bound,
                             e139_class='megamat only' if n.startswith('F-') else np.nan) for n in E192_PAIRS])
    # the panels: each name's level by key and reading; the pairs' change from their own base (the family or A1)
    lvl = {'family': 1.0, 'A1-base': 0.98, 'F-J': 1.04, 'F-B': 1.01, 'A1-J': 1.00, 'A1-B': 0.99,
           'F-Jd1': 1.03, 'F-Jd2': 1.02, 'F-Bd1': 1.0, 'F-Bd2': 1.05}
    rows = []
    for n, v in lvl.items():
        base = None if n in ('family', 'A1-base') else ('A1-base' if n.startswith('A1-') else 'family')
        for i, key in enumerate(E192_KEYS):
            for reading, shift in (('all8', 0.0), ('T', 0.01)):
                if n.startswith('F-') and n[-2] == 'd' and reading == 'all8':
                    continue
                for views in ('strength', 'all'):
                    lev = v + i * 0.1 + shift + (0.3 if views == 'all' else 0.0)
                    bl = (lvl[base] + i * 0.1 + shift + (0.3 if views == 'all' else 0.0)) if base else np.nan
                    rows.append(dict(name=n, key=key, views=views, reading=reading, n=8 if reading == 'all8' else 4,
                                     level=lev, base=base, base_level=bl, change=lev - bl if base else np.nan,
                                     se=0.01 if base else np.nan))
    pan = pd.DataFrame(rows)
    apl = pd.DataFrame([dict(name=n, reading=r, n=8 if r == 'all8' else 4, cal_loss_mean=v + (0.002 if r == 'T' else 0),
                             cal_pattern_mean=v - 0.005, n_flagged=1 if (n, r) in flagged else 0,
                             flags=json.dumps(flagged.get((n, r), {})))
                        for n, v in (('family', 0.057), ('A1-base', 0.075), ('F-J', 0.074), ('F-B', 0.067),
                                     ('A1-J', 0.077), ('A1-B', 0.078))
                        for r in ('all8', 'T')])
    arms = pd.DataFrame([dict(context=c, arm=a, name=f'{c}-{a}', start=s, exponent=k)
                         for c, s, k in (('Fk1', 'F', 1.0), ('Fk0p5', 'F', 0.5), ('A1k0', 'A1', 0.0),
                                         ('C3141k2', 'C3141', 2.0), ('C3141k0', 'C3141', 0.0))
                         for a in ('base', 'D-c')])
    _write(results / 'E192_fitted_gains_panels',
           {'score.json': sc, 'score_points.csv': pts, 'writeup_panels_summary.csv': pan,
            'writeup_apl16.csv': apl, 'score_arms.csv': arms})
    return lt, pan


def test_e192_pairs_at_their_changes_and_the_draws_and_part_d_without_a_point(results):
    lt, pan = _e192_tables(results)
    pts = S.e192_points()
    for name, label in S.E192_PAIRS.items():
        on_family = name.startswith('F-')
        # megamat and its stages on T against the held-out half: score.json's levels.T_b, the pair's minus the
        # family's, with score_points.csv's standard error on the family's pairs' stage error alone
        p = _pt(pts, label, 'stage_error')
        assert p['drawn'] and not p['filled'] and p['reading'] == S.T_HELD
        assert p['value'] == pytest.approx(LV['stage_error'] + lt[name]['stage'] - lt['family']['stage'])
        fp = json.loads(p['popup'])
        assert fp['arm'] == pytest.approx(lt[name]['stage']) and fp['family'] == pytest.approx(lt['family']['stage'])
        if on_family:
            assert fp['se'] == pytest.approx(0.004) and fp['bar'] == pytest.approx(-0.008)
            assert p['why'].startswith('megamat only: not a hold') and 'own_base' not in fp
        else:
            assert fp['se'] is None and fp['bar'] is None
            assert p['why'] == S.E192_FITTED_HOLLOW and fp['cls'] == S.E192_FITTED_CLASS
            # the change from the fitted model beside the one drawn
            assert fp['own_base'] == 'the fitted model'
            assert fp['own_change'] == pytest.approx(lt[name]['stage'] - lt['A1-base']['stage'])
            assert fp['own_ref'] == pytest.approx(lt['A1-base']['stage'])
        k = _pt(pts, label, 'kc_claw')
        assert k['value'] == pytest.approx(LV['kc_claw'] + lt[name]['kc_claw'] - lt['family']['kc_claw'])
        assert json.loads(k['popup'])['se'] is None
        # the panels on strength: the family's pairs on the eight wirings ('all8', the table's change from the
        # family), the fitted model's on T (the pair's level less the family's), with its own change beside
        for i, (series, key) in enumerate(S.E136_PANELS.items()):
            v = _pt(pts, label, series)
            reading = 'all8' if on_family else 'T'
            row = pan[(pan.name == name) & (pan.key == key) & (pan.views == 'strength') & (pan.reading == reading)]
            fam = pan[(pan.name == 'family') & (pan.key == key) & (pan.views == 'strength')
                      & (pan.reading == reading)]
            assert v['value'] == pytest.approx(LV[series] + float(row.level.iloc[0]) - float(fam.level.iloc[0]))
            vp = json.loads(v['popup'])
            if on_family:
                assert v['reading'] == S.E184_PANEL_WHERE and vp['se'] == pytest.approx(0.01)
            else:
                assert v['reading'] == S.T_PANEL and vp['se'] is None
                assert vp['own_change'] == pytest.approx(float(row.change.iloc[0]))
        # the APL effect: the pair's mean less the family's, at the pair's reading
        a = _pt(pts, label, 'apl_loss')
        mean = {'F-J': 0.074, 'F-B': 0.067, 'A1-J': 0.077, 'A1-B': 0.078}[name]
        assert a['value'] == pytest.approx(LV['apl_loss'] + mean - 0.057)
        assert a['reading'] == (S.E184_APL_WHERE if on_family else S.E192_APL_T)
    assert {p['series'] for p in pts if p['drawn']} == set(S.SERIES)
    assert not any(p['filled'] for p in pts)
    assert {p['variant'] for p in pts if p['drawn']} == set(S.E192_PAIRS.values())
    # the label draws (controls) and part D's ten arms: no point
    undrawn = [p for p in pts if not p['drawn']]
    assert sum(p['why'] == S.E192_CONTROL for p in undrawn) == 4
    assert sum(p['why'] == S.E192_MEGAMAT_ALONE for p in undrawn) == 10
    assert len(undrawn) == 14
    assert _pt(pts, "Fk0p5-D-c: part D, the gain at the claws at the family with the breadth weighting's exponent 0.5",
               'stage_error')['why'] == S.E192_MEGAMAT_ALONE


def test_e192_pair_without_a_point_when_at_a_bound_or_flagged(results):
    _e192_tables(results, at_bound=('F-B',))
    pts = S.e192_points()
    x = _pt(pts, S.E192_PAIRS['F-B'], 'stage_error')
    assert not x['drawn'] and x['why'].startswith(S.NOT_HELD)
    assert _pt(pts, S.E192_PAIRS['F-J'], 'stage_error')['drawn']
    _e192_tables(results, flagged={('A1-J', 'T'): {'P3': 'response rate ρ, APL on, 0.27 (below 0.37)'}})
    pts = S.e192_points()
    x = _pt(pts, S.E192_PAIRS['A1-J'], 'stage_error')
    assert not x['drawn'] and x['why'].startswith('outside the realism bands: P3: response rate ρ')
    assert len([p for p in pts if p['variant'] == S.E192_PAIRS['A1-J']]) == 1
    assert _pt(pts, S.E192_PAIRS['A1-B'], 'stage_error')['drawn']


@pytest.mark.skipif(not (S.RESULTS / 'E192_fitted_gains_panels' / 'score_points.csv').exists(),
                    reason='the shared results are not mounted')
def test_e192_on_its_shared_tables():
    """On E192's own tables: its four pairs are drawn on every series, all hollow, megamat's stage error at the values
    that the planner's tool change named (0.885, 0.876, 0.772 and 0.774); the four label draws and part D's ten arms
    have none."""
    d = S.RESULTS / 'E192_fitted_gains_panels'
    sc = json.loads((d / 'score.json').read_text())
    pts = pd.DataFrame(S.e192_points())
    drawn = pts[pts.drawn]
    assert drawn.variant.nunique() == 4 and not pts.filled.any()
    for label in S.E192_PAIRS.values():
        assert set(drawn[drawn.variant == label].series) == set(S.SERIES)
    lv, lt = S.levels(), sc['levels']['T_b']
    x = drawn[drawn.series == 'stage_error'].set_index('variant').value
    for name, label in S.E192_PAIRS.items():
        assert x[label] == pytest.approx(lv['stage_error'] + lt[name]['stage'] - lt['family']['stage'])
    assert [round(x[S.E192_PAIRS[n]], 3) for n in E192_PAIRS] == [0.885, 0.876, 0.772, 0.774]
    assert len(pts[~pts.drawn]) == 4 + 10


E193_FITS = (('Pb', 'E193f-Pb-s1-free-x2', 'E193f-Pb-s1-ridge-x2'),
             ('Pk', 'E193f-Pk-s2-free-x1', 'E193f-Pk-s1-ridge-x1'),
             ('Pbk', 'E193f-Pbk-s2-free-x0p5', 'E193f-Pbk-s1-ridge-x2'))
E193_FITTED = ('E193f-Pbk-s2-free-x0p5', 'E193f-Pb-s1-free-x2')
E193_NAMES = tuple(f'F-{lab}' for _, rec, ridge in E193_FITS for lab in (rec, ridge)) + tuple(f'A1-{lab}'
                                                                                             for lab in E193_FITTED)


def _e193_tables(results, at_bound=(), flagged=None, bands_lost=()):
    """E193's results folder in its layout: score.json's points, fitted model, cells and part G, score_points.csv,
    writeup_stages_T.csv (reading 'T_b'), writeup_panels_summary.csv (strength and all views, readings 'all8' and 'T'),
    writeup_apl16.csv and variants.csv, with E192's writeup_apl16.csv for the family's APL effect (`at_bound`: names
    held at a bound; `flagged`: {(name, reading): flags}; `bands_lost`: names whose bands are not kept)."""
    flagged = flagged or {}
    points = [dict(fit=fit, role=role, label=lab, name=f'F-{lab}', t_read=True, bands_kept=f'F-{lab}' not in bands_lost)
              for fit, rec, ridge in E193_FITS for role, lab in (('record', rec), ('ridge', ridge))]
    stage = {'family': 1.05, 'A1-base': 0.93, **{n: 1.04 - 0.01 * i for i, n in enumerate(E193_NAMES[:6])},
             E193_NAMES[6]: 0.91, E193_NAMES[7]: 0.92}
    fm = [dict(name=f'A1-{lab}', label=lab, change_T_b=stage[f'A1-{lab}'] - stage['A1-base'], se_T_b=0.007,
               e139_class_vs_fitted='does not improve', bands_kept=f'A1-{lab}' not in bands_lost)
          for lab in E193_FITTED]
    cells = {'W-Pbk': dict(cell='Pbk', kind='mega', target='true'), 'Pb': dict(cell='Pb', kind='true', target='true'),
             'Pbk-pA': dict(cell='Pbk', kind='perm', target='pA'), 'Pbk-pB': dict(cell='Pbk', kind='perm', target='pB')}
    sc = dict(points=points, fitted_model=fm, cells=cells, part_g=dict(arm='Fk0p5-D-c', base='Fk0p5-base'))
    classes = {'Pb': 'does not improve', 'Pk': 'improves (held-out panels not all read)',
               'Pbk': "strength at another view's cost"}
    pts = pd.DataFrame([dict(name=p['name'], fit=p['fit'], label=p['label'], megamat_se_T_b=0.006,
                             e139_class=classes[p['fit']], bands_kept=p['bands_kept']) for p in points])
    st = pd.DataFrame([dict(name=n, reading=r, stage=v + (0.0 if r == 'T_b' else -0.05), pn_dendrite=1.0,
                            pn_bouton=v + 0.1, kc_claw=v - 0.1, kc_soma=v - 0.05)
                       for n, v in stage.items() for r in ('T_b', 'T_a')])
    lvl = {'family': 1.0, 'A1-base': 0.98, **{n: 0.95 + 0.01 * i for i, n in enumerate(E193_NAMES)}}
    rows = []
    for n, v in lvl.items():
        base = None if n in ('family', 'A1-base') else ('A1-base' if n.startswith('A1-') else 'family')
        for i, key in enumerate(E192_KEYS):
            for reading, shift in (('all8', 0.0), ('T', 0.01)):
                for views in ('strength', 'all'):
                    lev = v + i * 0.1 + shift + (0.3 if views == 'all' else 0.0)
                    bl = (lvl[base] + i * 0.1 + shift + (0.3 if views == 'all' else 0.0)) if base else np.nan
                    rows.append(dict(name=n, key=key, views=views, reading=reading, n=8 if reading == 'all8' else 4,
                                     level=lev, base=base, base_level=bl, change=lev - bl if base else np.nan,
                                     se=0.01 if base else np.nan))
    pan = pd.DataFrame(rows)
    apl_v = {n: 0.06 + 0.001 * i for i, n in enumerate(E193_NAMES)}
    apl = pd.DataFrame([dict(name=n, reading=r, n=8 if r == 'all8' else 4, cal_loss_mean=v + (0.002 if r == 'T' else 0),
                             cal_pattern_mean=v - 0.005, n_flagged=1 if (n, r) in flagged else 0,
                             flags=json.dumps(flagged.get((n, r), {})))
                        for n, v in apl_v.items() for r in ('all8', 'T')])
    var = pd.DataFrame([dict(context=n.split('-')[0], label=n.split('-', 1)[1], panel=panel, wiring=w,
                             at_bound_thr=False, at_bound_apl=n in at_bound and w == 'P3')
                        for n in E193_NAMES for panel in ('megamat', 'apl16') for w in S.WIRINGS])
    _write(results / 'E193_pooled_glomerulus_gains',
           {'score.json': sc, 'score_points.csv': pts, 'writeup_stages_T.csv': st,
            'writeup_panels_summary.csv': pan, 'writeup_apl16.csv': apl, 'variants.csv': var})
    apl192 = pd.DataFrame([dict(name=n, reading=r, n=8 if r == 'all8' else 4,
                                cal_loss_mean=v + (0.001 if r == 'T' else 0), cal_pattern_mean=v - 0.002,
                                n_flagged=0, flags='{}')
                           for n, v in (('family', 0.057), ('A1-base', 0.075)) for r in ('all8', 'T')])
    _write(results / 'E192_fitted_gains_panels', {'writeup_apl16.csv': apl192})
    return stage, pan, apl_v, fm


def test_e193_points_at_their_changes_all_hollow_and_the_controls_w_and_part_g_without_a_point(results):
    stage, pan, apl_v, fm = _e193_tables(results)
    pts = S.e193_points()
    drawn = [p for p in pts if p['drawn']]
    assert len({p['variant'] for p in drawn}) == 8
    assert {p['series'] for p in drawn} == set(S.SERIES)
    assert not any(p['filled'] for p in pts)
    for name in E193_NAMES:
        on_family = name.startswith('F-')
        fit = name.split('-')[2]
        role = 'record' if not on_family or name[2:] in {r for _, r, _ in E193_FITS} else 'ridge'
        label = S._e193_label(name, fit, role)
        # megamat and its stages on T against the held-out half: writeup_stages_T.csv's 'T_b', the name's minus the
        # family's, with score_points.csv's megamat standard error on the family's points' stage error alone
        p = _pt(pts, label, 'stage_error')
        assert p['reading'] == S.T_HELD and p['why'] == S.E193_HOLLOW
        assert p['value'] == pytest.approx(LV['stage_error'] + stage[name] - stage['family'])
        fp = json.loads(p['popup'])
        assert fp['arm'] == pytest.approx(stage[name]) and fp['family'] == pytest.approx(stage['family'])
        if on_family:
            assert fp['se'] == pytest.approx(0.006) and fp['bar'] == pytest.approx(-0.012)
            assert 'own_base' not in fp and fp['cls'] in ('does not improve', "strength at another view's cost",
                                                          'improves (held-out panels not all read)')
        else:
            assert fp['se'] is None and fp['bar'] is None and fp['cls'] == 'does not improve'
            assert fp['own_base'] == 'the fitted model'
            assert fp['own_change'] == pytest.approx(stage[name] - stage['A1-base'])
            assert fp['own_ref'] == pytest.approx(stage['A1-base'])
        k = _pt(pts, label, 'kc_claw')
        assert k['value'] == pytest.approx(LV['kc_claw'] + stage[name] - stage['family'])
        assert json.loads(k['popup'])['se'] is None and k['why'] == S.E193_HOLLOW
        # the panels on strength at reading 'T': the name's level less the family's; the family's points carry the
        # row's standard error, the fitted model's give the change from A1 beside
        for series, key in S.E136_PANELS.items():
            v = _pt(pts, label, series)
            row = pan[(pan.name == name) & (pan.key == key) & (pan.views == 'strength') & (pan.reading == 'T')]
            fam = pan[(pan.name == 'family') & (pan.key == key) & (pan.views == 'strength') & (pan.reading == 'T')]
            assert v['value'] == pytest.approx(LV[series] + float(row.level.iloc[0]) - float(fam.level.iloc[0]))
            assert v['reading'] == S.T_PANEL
            assert v['why'] == (S.E193_HOLLOW if series == 'cmix' else S.E193_IN_LOSS)
            vp = json.loads(v['popup'])
            if on_family:
                assert vp['se'] == pytest.approx(0.01)
            else:
                assert vp['se'] is None and vp['own_change'] == pytest.approx(float(row.change.iloc[0]))
        # the APL effect at 'T', less the family's in E192's writeup_apl16.csv
        a = _pt(pts, label, 'apl_loss')
        assert a['value'] == pytest.approx(LV['apl_loss'] + (apl_v[name] + 0.002) - (0.057 + 0.001))
        assert a['reading'] == S.E192_APL_T and a['why'] == S.E193_IN_LOSS
    undrawn = [p for p in pts if not p['drawn']]
    assert sum(p['why'] == S.E193_CONTROL for p in undrawn) == 2
    assert sum(p['why'] == S.E193_MEGAMAT_ALONE for p in undrawn) == 3
    assert len(undrawn) == 5
    assert _pt(pts, "Fk0p5-D-c: part G, the gain at the claws at the family with the breadth weighting's exponent 0.5",
               'stage_error')['why'] == S.E193_MEGAMAT_ALONE
    assert _pt(pts, "W-Pbk: megamat's own fit at both sites", 'stage_error')['why'] == S.E193_MEGAMAT_ALONE


def test_e193_point_without_a_point_when_at_a_bound_flagged_or_out_of_the_bands(results):
    rec = S._e193_label('F-E193f-Pb-s1-free-x2', 'Pb', 'record')
    ridge = S._e193_label('F-E193f-Pb-s1-ridge-x2', 'Pb', 'ridge')
    a1 = S._e193_label('A1-E193f-Pbk-s2-free-x0p5', 'Pbk', 'record')
    _e193_tables(results, at_bound=('F-E193f-Pb-s1-free-x2',))
    pts = S.e193_points()
    x = _pt(pts, rec, 'stage_error')
    assert not x['drawn'] and x['why'].startswith(S.NOT_HELD)
    assert _pt(pts, ridge, 'stage_error')['drawn']
    _e193_tables(results, flagged={('A1-E193f-Pbk-s2-free-x0p5', 'T'): {'P3': 'response rate ρ, APL on, 0.27 (below '
                                                                             '0.37)'}})
    pts = S.e193_points()
    x = _pt(pts, a1, 'stage_error')
    assert not x['drawn'] and x['why'].startswith('outside the realism bands: P3: response rate ρ')
    assert len([p for p in pts if p['variant'] == a1]) == 1
    assert _pt(pts, rec, 'stage_error')['drawn']
    _e193_tables(results, bands_lost=('F-E193f-Pb-s1-ridge-x2',))
    pts = S.e193_points()
    x = _pt(pts, ridge, 'stage_error')
    assert not x['drawn'] and x['why'].startswith('outside the realism bands')
    assert _pt(pts, a1, 'stage_error')['drawn']


@pytest.mark.skipif(not (S.RESULTS / 'E193_pooled_glomerulus_gains' / 'score_points.csv').exists(),
                    reason='the shared results are not mounted')
def test_e193_on_its_shared_tables():
    """On E193's own tables: its eight points are drawn on every series, all hollow, megamat's stage error at the values
    that the planner's tool change named (0.902, 0.915, 0.880, 0.891, 0.872, 0.890 at the family, 0.777 and 0.800 at
    the fitted model); the two permuted fits, W and part G's two arms have none."""
    pts = pd.DataFrame(S.e193_points())
    drawn = pts[pts.drawn]
    assert drawn.variant.nunique() == 8 and not pts.filled.any()
    for v in drawn.variant.unique():
        assert set(drawn[drawn.variant == v].series) == set(S.SERIES)
    x = drawn[drawn.series == 'stage_error'].set_index('variant').value
    want = {('F-E193f-Pb-s1-free-x2', 'Pb', 'record'): 0.902, ('F-E193f-Pb-s1-ridge-x2', 'Pb', 'ridge'): 0.915,
            ('F-E193f-Pk-s2-free-x1', 'Pk', 'record'): 0.880, ('F-E193f-Pk-s1-ridge-x1', 'Pk', 'ridge'): 0.891,
            ('F-E193f-Pbk-s2-free-x0p5', 'Pbk', 'record'): 0.872, ('F-E193f-Pbk-s1-ridge-x2', 'Pbk', 'ridge'): 0.890,
            ('A1-E193f-Pbk-s2-free-x0p5', 'Pbk', 'record'): 0.777, ('A1-E193f-Pb-s1-free-x2', 'Pb', 'record'): 0.800}
    for args, v in want.items():
        assert round(x[S._e193_label(*args)], 3) == v, args
    assert len(pts[~pts.drawn]) == 2 + 1 + 2


E195_NAMES = ('A1-S', 'A1-Sb', 'A1-C', 'F-S', 'F-Sb', 'F-C')


def _e195_tables(results, at_bound=False, flags=None, bands_kept=True):
    """E195's results folder in its layout: score.json's `finals` (A1-Sb read) and `rows` (its six read sets),
    writeup_stages.csv (A1-Sb and A1-base at 'T_b', the read sets on the screen's two wirings), score_apl16.csv (A1-Sb
    on all eight wirings, the others on two) and writeup_holds.csv; with E192's score.json levels on T against the
    held-out half, writeup_panels_summary.csv and writeup_apl16.csv for the family and the fitted model (`at_bound`:
    A1-Sb held at a bound on one wiring; `flags`: A1-Sb's realism flags by wiring; `bands_kept`: A1-Sb's)."""
    changes = {key: {w: -0.02 * (i + 1) + 0.001 * j for j, w in enumerate(S.WIRINGS)}
               for i, key in enumerate(E192_KEYS)}
    finals = {'A1-Sb': dict(read=True, flags=flags or {}, bands_kept=bands_kept, kind='may stand in',
                            guard=dict(cls='does not improve', against='A1-base'),
                            panel_changes={k: dict(changes=v) for k, v in changes.items()})}
    sc = dict(finals=finals, rows={n: dict(name=n) for n in E195_NAMES})
    stage = {'A1-base': 0.93, 'A1-Sb': 0.94}
    rows = []
    for n, v in stage.items():
        rows.append(dict(name=n, reading='T_b', wiring='mean', n=4, stage=v, pn_dendrite=0.86, pn_bouton=v + 0.1,
                         kc_claw=v - 0.1, kc_soma=v - 0.05,
                         **({f'change_{c}': d for c, d in (('stage', 0.01), ('pn_dendrite', 0.0), ('pn_bouton', 0.01),
                                                            ('kc_claw', 0.01), ('kc_soma', 0.01))}
                            if n == 'A1-Sb' else {}),
                         **({f'se_{c}': 0.005 for c in ('stage',) + S.STAGES} if n == 'A1-Sb' else {})))
    for n in E195_NAMES:
        for w in ('real', 'M1', 'mean'):
            rows.append(dict(name=n, reading='screen_b', wiring=w, n=2, stage=1.0, pn_dendrite=1.0, pn_bouton=1.0,
                             kc_claw=1.0, kc_soma=1.0))
    st = pd.DataFrame(rows)
    a16 = pd.DataFrame([dict(name=n, wiring=w, cal_loss=0.07 + (0.004 if w in S.T_WIRINGS else 0.0),
                             cal_pattern=0.06 + (0.002 if w in S.T_WIRINGS else 0.0))
                        for n in E195_NAMES for w in (S.WIRINGS if n == 'A1-Sb' else ('real', 'M1'))])
    holds = pd.DataFrame([dict(name=n, panel=p, at_bound=at_bound and n == 'A1-Sb' and p == 'apl16')
                          for n in E195_NAMES for p in ('megamat', 'apl16')])
    _write(results / 'E195_apl_drive_stages', {'score.json': sc, 'writeup_stages.csv': st,
                                               'score_apl16.csv': a16, 'writeup_holds.csv': holds})
    fam = dict(stage=1.05, pn_dendrite=1.0, pn_bouton=1.15, kc_claw=0.95, kc_soma=1.0)
    lvl = {'family': 1.0, 'A1-base': 0.98}
    pan = pd.DataFrame([dict(name=n, key=key, views=views, reading=reading, n=8 if reading == 'all8' else 4,
                             level=v + i * 0.1 + (0.01 if reading == 'T' else 0.0) + (0.3 if views == 'all' else 0.0))
                        for n, v in lvl.items() for i, key in enumerate(E192_KEYS) for reading in ('all8', 'T')
                        for views in ('strength', 'all')])
    apl192 = pd.DataFrame([dict(name=n, reading=r, n=8 if r == 'all8' else 4,
                                cal_loss_mean=v + (0.001 if r == 'T' else 0), cal_pattern_mean=v - 0.002,
                                n_flagged=0, flags='{}')
                           for n, v in (('family', 0.057), ('A1-base', 0.075)) for r in ('all8', 'T')])
    _write(results / 'E192_fitted_gains_panels',
           {'score.json': dict(levels=dict(T_b={'family': fam})), 'writeup_panels_summary.csv': pan,
            'writeup_apl16.csv': apl192})
    return stage, fam, pan, changes


def test_e195_final_candidate_hollow_on_every_series_and_the_other_read_sets_without_a_point(results):
    stage, fam, pan, changes = _e195_tables(results)
    pts = S.e195_points()
    label = S._e195_label('A1-Sb')
    assert label == "A1-Sb: the KCs' spikes with the boutons' input, at the fitted model"
    drawn = [p for p in pts if p['drawn']]
    assert {p['variant'] for p in drawn} == {label}
    assert {p['series'] for p in drawn} == set(S.SERIES)
    assert not any(p['filled'] for p in pts) and all(p['why'] == S.E195_HOLLOW for p in drawn)
    # megamat and its stages on T against the held-out half: writeup_stages.csv's 'T_b' row less E192's family
    p = _pt(pts, label, 'stage_error')
    assert p['reading'] == S.T_HELD
    assert p['value'] == pytest.approx(LV['stage_error'] + stage['A1-Sb'] - fam['stage'])
    fp = json.loads(p['popup'])
    assert fp['se'] is None and fp['bar'] is None
    assert fp['arm'] == pytest.approx(stage['A1-Sb']) and fp['family'] == pytest.approx(fam['stage'])
    assert fp['cls'].startswith('does not improve') and "the lock's kind: may stand in" in fp['cls']
    # the change from the fitted model beside: the row's change and standard error, against A1-base's row
    assert fp['own_base'] == 'the fitted model' and fp['own_change'] == pytest.approx(0.01)
    assert fp['own_ref'] == pytest.approx(stage['A1-base'])
    k = _pt(pts, label, 'kc_claw')
    assert k['value'] == pytest.approx(LV['kc_claw'] + stage['A1-Sb'] - 0.1 - fam['kc_claw'])
    # the panels on T: A1-base's level plus the mean over T of the panel changes, less the family's level
    for series, key in S.E136_PANELS.items():
        v = _pt(pts, label, series)
        a1 = float(pan[(pan.name == 'A1-base') & (pan.key == key) & (pan.views == 'strength')
                       & (pan.reading == 'T')].level.iloc[0])
        f = float(pan[(pan.name == 'family') & (pan.key == key) & (pan.views == 'strength')
                      & (pan.reading == 'T')].level.iloc[0])
        d_t = np.mean([changes[key][w] for w in S.T_WIRINGS])
        assert v['value'] == pytest.approx(LV[series] + a1 + d_t - f)
        assert v['reading'] == S.T_PANEL
        vp = json.loads(v['popup'])
        assert vp['se'] is None and vp['own_change'] == pytest.approx(d_t) and vp['own_ref'] == pytest.approx(a1)
    # the APL effect: the mean of score_apl16.csv over T less the family's at 'T' in E192's writeup_apl16.csv
    a = _pt(pts, label, 'apl_loss')
    assert a['value'] == pytest.approx(LV['apl_loss'] + 0.074 - 0.058) and a['reading'] == S.E192_APL_T
    assert _pt(pts, label, 'apl_pattern')['value'] == pytest.approx(LV['apl_pattern'] + 0.062 - 0.055)
    # the five other read sets: no point, read on the screen's two wirings
    undrawn = [p for p in pts if not p['drawn']]
    assert {p['variant'] for p in undrawn} == {S._e195_label(n) for n in E195_NAMES if n != 'A1-Sb'}
    assert all(p['why'] == 'read on 2 wirings' for p in undrawn) and len(undrawn) == 5


def test_e195_final_candidate_without_a_point_when_at_a_bound_flagged_or_out_of_the_bands(results):
    label = S._e195_label('A1-Sb')
    _e195_tables(results, at_bound=True)
    pts = S.e195_points()
    x = _pt(pts, label, 'stage_error')
    assert not x['drawn'] and x['why'].startswith(S.NOT_HELD)
    assert len([p for p in pts if p['variant'] == label]) == 1
    _e195_tables(results, flags={'P3': 'response rate ρ, APL on, 0.27 (below 0.37)'})
    x = _pt(S.e195_points(), label, 'stage_error')
    assert not x['drawn'] and x['why'].startswith('outside the realism bands: P3: response rate ρ')
    _e195_tables(results, bands_kept=False)
    pts = S.e195_points()
    x = _pt(pts, label, 'stage_error')
    assert not x['drawn'] and x['why'] == 'outside the realism bands: the bands not kept'
    assert not any(p['drawn'] for p in pts) and len(pts) == 6


@pytest.mark.skipif(not (S.RESULTS / 'E195_apl_drive_stages' / 'writeup_stages.csv').exists(),
                    reason='the shared results are not mounted')
def test_e195_on_its_shared_tables():
    """On E195's own tables: its final candidate is drawn on every series, hollow, at the values that the planner's
    tool change named (0.812 on megamat's stage error, 0.777, 0.900, 0.772 and 0.782 at the stages, 0.956 at
    validation2, 0.756 at the control mixtures, 1.073 and 1.112 on the APL16 panel, 0.073 on the APL-effect loss); its
    five other read sets have none."""
    pts = pd.DataFrame(S.e195_points())
    drawn = pts[pts.drawn]
    assert drawn.variant.nunique() == 1 and not pts.filled.any()
    assert set(drawn.series) == set(S.SERIES)
    x = drawn.set_index('series').value
    want = dict(stage_error=0.812, pn_dendrite=0.777, pn_bouton=0.900, kc_claw=0.772, kc_soma=0.782,
                validation2=0.956, cmix=0.756, apl16_on=1.073, apl16_off=1.112, apl_loss=0.073)
    for k, v in want.items():
        assert round(x[k], 3) == v, k
    assert len(pts[~pts.drawn]) == 5 and set(pts[~pts.drawn].why) == {'read on 2 wirings'}


def test_only_a_hold_fills():
    assert S._class_hollow('holds') is None
    for cls in ('megamat only', "one stage at another's cost", "strength at another view's cost", 'does not improve'):
        assert S._class_hollow(cls).startswith(cls + ': not a hold')
    assert S._class_hollow('no class', ['no better than the permuted control']) == \
        'no class: no better than the permuted control'
    assert S._class_hollow(None) == 'no class'
    assert S._hold_fails(['a hold fails: x', 'reads stopped']) == ['a hold fails: x']


def test_compare_is_e136s():
    a = {w: 1.0 + 0.01 * i for i, w in enumerate(S.T_WIRINGS)}
    b = {w: 1.1 for w in S.T_WIRINGS}
    c = S._compare(a, b, 0.02, S.T_WIRINGS)
    ch = [a[w] - b[w] for w in S.T_WIRINGS]
    assert c['change'] == pytest.approx(np.mean(ch)) and c['se'] == pytest.approx(max(0.01, np.std(ch, ddof=1) / 2))
    assert not S._compare(a, b, 0.02, S.WIRINGS)['complete']


@pytest.mark.skipif(not (S.RESULTS / 'E139_normalization_ladder' / 'classes.json').exists(),
                    reason='the shared results are not mounted')
def test_table_route_reproduces_e139s_classes_on_the_shared_tables():
    """On E139's own tables, the comparisons read from the score tables on T against the held-out half (E142's route)
    are those of its classes.json (E136's `compare`)."""
    d = S.RESULTS / 'E139_normalization_ladder'
    cl = json.loads((d / 'classes.json').read_text())
    mega, pan = pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_panels.csv')
    for v in ('B_inhadd1000', 'F_inhadd314'):
        comps = S._table_comps(mega, pan, pd.DataFrame(), v, 'family', S.T_WIRINGS, 'held', cl['spreads'], 'T', 'T',
                               'T')
        for k, (c, _) in S._class_comps(cl['classes'][v]).items():
            assert comps[k][0]['change'] == pytest.approx(c['change'], abs=1e-12), (v, k)
            assert comps[k][0]['se'] == pytest.approx(c['se'], abs=1e-12), (v, k)


def test_verdict_text_words_only_what_is_shown():
    """The drawn text says "verdict" for a variant's result; the points' logic and file names keep their words."""
    pts = pd.DataFrame([dict(why='no class: its holds fail', name='the classes at the flies\' pulses',
                             variant='A1', reading='T', popup=json.dumps({'cls': 'no class', 'note': 'its class, '
                             "classes.json's cells", 'n': 3, 'cls_list': ['megamat only', 'no class']})),
                        dict(why='', name='x', variant='B', reading='T', popup='')])
    out = S.verdict_text(pts)
    assert out.loc[0, 'why'] == 'no verdict: its holds fail'
    assert out.loc[0, 'name'] == "the verdicts at the flies' pulses"
    pop = json.loads(out.loc[0, 'popup'])
    assert pop == {'cls': 'no verdict', 'note': "its verdict, classes.json's cells", 'n': 3,
                   'cls_list': ['megamat only', 'no verdict']}
    assert out.loc[1, 'popup'] == ''
    assert pts.loc[0, 'why'] == 'no class: its holds fail'     # the input is not changed


@pytest.mark.parametrize('name, expected', [
    ("the ladder, classed as an equal, better or a price", "the ladder, judged as an equal, better or a price"),
    ("re-draws; classes fixed beforehand; nothing", "re-draws; verdicts fixed beforehand; nothing"),
    ("by E123's classes, fixed beforehand", "by E123's verdicts, fixed beforehand"),
    ("E123's and E126's classes, fixed", "E123's and E126's verdicts, fixed"),
    ("paa's start set by E108's class; each input", "paa's start set by E108's verdict; each input"),
    ("fits with a class-resolved APL-effect term", "fits with a class-resolved APL-effect term"),
    ("in the breadth-2 fits, by class of KC", "in the breadth-2 fits, by class of KC"),
    ("latent classes after deconvolution", "latent classes after deconvolution"),
])
def test_progress_plot_verdict_names(name, expected):
    """The APL16 Summary's progress plot says "verdict" for a variant's result in the experiments' names."""
    out = SP.verdict_names(pd.DataFrame([dict(name=name, exp='E1')]))
    assert out.loc[0, 'name'] == expected
