"""Tests of experiments/E180_step0.py (E180's step 0, two forms before the calyx read at the PN stage alone) on planted
values: the cells and their coordinates against E178's, the adapting input's profile, the forms in the port (bit for bit
without a form and at their neutral values, and the planted forms' directions), the kernel, the windows, the boutons'
counting and their PN-only run, the reader on a planted run against planted bouton flies (a planted scaling and a
planted subtraction at the PN stage), the spread of strength, the class "a form passes at the PN stage", E178's
comparison, the identity summary, the lock and the rulings. No model is built and no shared data is read."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E180_step0 as M

W8 = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
GL = ['DA1', 'VA1v', 'DL5']


def _stage(stim_end=3.0, pre_start=-1.0):
    sp = AL.StageParams(pre_start=pre_start, start=-0.5, end=stim_end + 0.25, stim_end=stim_end)
    delta = pd.DataFrame([[80.0, 10.0], [20.0, 150.0], [0.0, 40.0]], index=GL, columns=['eb', 'ms'])
    spont = pd.Series([5.0, 8.0, 3.0], index=GL)
    return AL.PNStage(delta, spont, sp)


def _cell(kind='', value=None, term=31.4088, pn_kws=None):
    f = {'lateral': 'latx', 'input': 'inx', '': ''}[kind]
    return dict(name=f'{f}_a{term}' if f else f'a{term}', form=f, kind=kind, value=value, term=term, gain=1.0,
                pn_kws=dict(pn_kws or {}), e178_point='x', no_form=f'a{term}')


# ---------------------------------------------------------------------------
# the definitions and the cells

def test_definitions_are_the_stubs():
    d = M.step0_definitions()
    assert d['terms'] == [31.4088, 1000.0, 3141.0] and d['gain'] == 1.0 and d['n_cells'] == 15
    assert d['lateral'] == dict(olfsysm_ln_tauGB=0.4, values=[1.2, 4.0])
    assert d['input'] == dict(plateaus=[0.7, 0.5], fall_s=1.0, mean_window=[0.0, 3.0])
    assert [f['name'] for f in d['forms']] == ['lat1p2', 'lat4', 'in0p7', 'in0p5']
    assert d['passes'] == dict(terms=[1000.0, 3141.0], min_wirings=6, pn_dendrite_spread=0.098)


def test_cells_and_their_coordinates_are_e178s():
    from experiments import E178_additive_term_pulses as E178
    cs = M.cells()
    assert len(cs) == 15
    assert list(cs)[:3] == ['lat1p2_a31p4088', 'lat1p2_a1000', 'lat1p2_a3141']
    assert list(cs)[-3:] == ['a31p4088', 'a1000', 'a3141']
    assert M.cell_name(M.FORMS[2], 3141.0) == 'in0p7_a3141' and M.cell_name(M.NO_FORM, 1000.0) == 'a1000'
    lock175 = dict(bases={b: dict(z={'inhadd': 1.0}, pn_kws=dict(pn_inhadd=100.0, pn_inhsc=400.0))
                          for b in E178.STEP0_BASES})
    pts = E178.step0_points(lock175)
    for name, c in cs.items():
        p = pts[c['e178_point']]
        assert c['pn_kws'] == p['pn_kws'] and c['z'] == p['z'], name
        assert c['no_form'] == M.cell_name(M.NO_FORM, c['term'])
    assert cs['a31p4088']['pn_kws'] == {} and cs['lat4_a31p4088']['e178_point'] == 'a31p4088_g1'
    assert cs['in0p5_a3141']['kind'] == 'input' and cs['in0p5_a3141']['value'] == 0.5
    # E180's point 'step0_gain': its option, both of E178's gains, names the other gain's cells
    assert M.CELL_GAINS == (1.0,) and list(M.cells()) == list(M.cells((1.0,)))
    both = M.cells((0.36, 1.0))
    assert len(both) == 30 and 'lat4_a1000_g0p36' in both and 'a3141_g0p36' in both and 'a3141' in both
    for name, c in both.items():
        p = pts[c['e178_point']]
        assert c['pn_kws'] == p['pn_kws'] and c['z'] == p['z'], name
    assert both['in0p7_a1000_g0p36']['no_form'] == 'a1000_g0p36'
    n = M.neutral_cell(cs['lat4_a1000'])
    assert n['value'] == 0.4 and n['kind'] == 'lateral' and M.neutral_cell(cs['in0p7_a1000'])['value'] == 1.0


# ---------------------------------------------------------------------------
# the adapting input

def test_input_profile():
    t = np.round(-1.0 + np.arange(8500) * 0.0005, 9)
    on = (t >= 0) & (t < 3.0)
    assert M.INPUT_FALL_FORM == 'linear'                       # E180's draft
    for c in (0.7, 0.5):
        for form, a, at3 in (('linear', 6.0 / (1 + 5 * c), c),
                             ('exponential', 1.0 / (c + (1 - c) * (1 - np.exp(-3.0)) / 3.0),
                              c + (1 - c) * np.exp(-3.0))):
            p = M.input_profile(t, c, form=form)
            assert np.all(p[t < 0] == 1.0)
            assert p[on].mean() == pytest.approx(1.0, abs=1e-12)
            assert np.all(np.diff(p[t >= 0]) <= 1e-15)           # falls from the onset
            assert p[t == 0][0] == pytest.approx(a, rel=1e-3)
            assert p[np.flatnonzero(t < 3.0)[-1]] / p[t == 0][0] == pytest.approx(at3, rel=1e-3)
        lin = M.input_profile(t, c)
        assert np.allclose(lin[(t >= 1.0) & (t < 3.0)], lin[t == 0][0] * c)   # the linear fall's plateau, held
    assert M.input_profile(t, 0.7)[t == 0][0] == pytest.approx(4.0 / 3.0, rel=1e-3)
    assert M.input_profile(t, 0.5)[t == 0][0] == pytest.approx(12.0 / 7.0, rel=1e-3)   # not the draft's 1.5
    for form in M.INPUT_FALL_FORMS:
        assert np.array_equal(M.input_profile(t, 1.0, form=form), np.ones_like(t))
    with pytest.raises(ValueError):
        M.input_profile(np.array([-1.0, -0.5]), 0.7)
    with pytest.raises(ValueError):
        M.input_profile(t, 0.7, form='other')


def test_orn_layer_input_is_e135s_and_keeps_the_input_over_the_pulse():
    st = _stage()
    sp, d = st.sp, st.delta.to_numpy()
    ref = AL.orn_layer(sp, st.spont, d)
    assert np.array_equal(M.orn_layer_input(sp, st.spont, d), ref)
    assert np.array_equal(M.orn_layer_input(sp, st.spont, d, np.ones(AL.n_steps(sp))), ref)
    t = AL.step_times(sp)
    f = M.input_profile(t, 0.5)
    s = AL.stim_row(sp)
    assert float((s * f).sum()) == pytest.approx(float(s.sum()), rel=1e-12)   # the summed odor part is the recorded
    x = M.orn_layer_input(sp, st.spont, d, f)
    early, late = (t >= 0.5) & (t <= 1.0), (t >= 2.0) & (t <= 3.0)
    g = 0                                                                     # DA1 to eb
    assert x[0, g, early].mean() > ref[0, g, early].mean() and x[0, g, late].mean() < ref[0, g, late].mean()
    with pytest.raises(ValueError):
        M.orn_layer_input(sp, st.spont, d, np.ones(3))


# ---------------------------------------------------------------------------
# the slowed lateral term

def test_ln_layer_slowed():
    import dataclasses
    st = _stage()
    sp = st.sp
    orn = st.orn()
    a0, b0 = AL.ln_layer(sp, orn)
    for start in ('olfsysm', 'onset'):
        a1, b1 = M.ln_layer_slowed(sp, orn, sp.ln_tauGB, start)
        assert np.array_equal(a0, a1) and np.array_equal(b0, b1)
    # 'olfsysm': E135's layer at the slowed time constant, bit for bit
    a4, b4 = M.ln_layer_slowed(sp, orn, 4.0, 'olfsysm')
    r4 = AL.ln_layer(dataclasses.replace(sp, ln_tauGB=4.0), orn)
    assert np.array_equal(a4, r4[0]) and np.array_equal(b4, r4[1])
    assert M.LATERAL_START == 'onset' and M.BESIDE_START == 'olfsysm'     # E180's rulings, edit 8
    # 'onset': the same before the onset
    k = M.onset_step(sp)
    a5, b5 = M.ln_layer_slowed(sp, orn, 4.0, 'onset')
    assert np.array_equal(b5[:, :k], b0[:, :k]) and np.array_equal(a5, a0)
    assert np.array_equal(M.ln_layer_slowed(sp, orn, 4.0)[1], b5)          # the default start
    assert np.flatnonzero(AL.stim_row(sp))[0] == k
    with pytest.raises(ValueError):
        M.ln_layer_slowed(sp, orn, 4.0, 'other')


def test_the_slow_parts_start_before_the_odor():
    st, _ = _stage51()
    sp = st.sp
    orn = st.orn()
    k = M.onset_step(sp)
    pre = slice(k - 500, k)                                   # the settled pre-odor window, -0.25 to 0 s
    _, b0 = AL.ln_layer(sp, orn)
    _, bo = M.ln_layer_slowed(sp, orn, 4.0, 'olfsysm')
    _, bs = M.ln_layer_slowed(sp, orn, 4.0, 'settled')
    _, bn = M.ln_layer_slowed(sp, orn, 4.0, 'onset')
    lvl = bs[:, 0]                                            # the LNs' spontaneous response
    # started at its spontaneous level, it stays there (to the LNs' own transient at the run's start)
    assert np.allclose(bs[:, k - 1], lvl, rtol=0.01) and np.all(np.abs(np.diff(bs[:, pre], axis=1)) < 1e-3 * lvl[:, None])
    # olfsysm's 0.4 s is near it at the onset; olfsysm's start leaves the slowed slow part far under it, still rising
    assert np.allclose(b0[:, k - 1], lvl, rtol=0.02)
    assert np.all(bo[:, k - 1] < 0.8 * lvl) and np.all(bo[:, pre][:, -1] - bo[:, pre][:, 0] > 0.01 * lvl)
    assert np.array_equal(bn[:, :k], b0[:, :k])


# ---------------------------------------------------------------------------
# the port with the forms

def test_port_without_a_form_is_e178s_and_the_neutral_forms_return_it():
    from experiments import E178_additive_term_pulses as E178
    st = _stage()
    wins = dict(M.STEP0_WINDOWS, **M.BOUTON_READ_WINDOWS)
    for kws in ({}, dict(pn_inhadd=1000.0, pn_inhsc=544.4)):
        ref = E178.port_windows(st, kws, wins)
        mine = M.port_windows_form(st, _cell(pn_kws=kws), wins)
        assert set(ref) == set(mine)
        for k in ref:
            assert np.array_equal(ref[k].to_numpy(), mine[k].to_numpy()) and list(ref[k].index) == list(mine[k].index)
    a, _ = M.port_traces(st, _cell())
    for kind, v in (('lateral', 0.4), ('input', 1.0)):
        for opt in M.NEUTRAL_OPTIONS[kind]:
            kw = dict(lateral_start=opt) if kind == 'lateral' else dict(input_form=opt)
            b, _ = M.port_traces(st, _cell(kind, v), **kw)
            assert np.array_equal(a, b)
    assert M.NEUTRAL_OPTIONS['lateral'] == ('olfsysm', 'onset')
    with pytest.raises(ValueError):
        M.port_traces(st, dict(_cell(), kind='other'))


def _stage51(seed=0):
    """A planted stage of 51 glomeruli (the LN layer's own count, so that it responds as olfsysm's does), two odors
    each driving about a third of them, at megamat's 3 s pulse."""
    rng = np.random.default_rng(seed)
    gl = [f'G{i}' for i in range(51)]
    sp = AL.StageParams(pre_start=-2.0, start=-0.5, end=3.25, stim_end=3.0)
    d = pd.DataFrame(np.where(rng.random((51, 2)) < 0.3, rng.uniform(5, 120, (51, 2)), 0.0), index=gl,
                     columns=['eb', 'ms'])
    return AL.PNStage(d, pd.Series(rng.uniform(5, 15, 51), index=gl), sp), d.to_numpy() > 0


def test_planted_forms_move_the_pn_stage_as_named():
    st, driven = _stage51()
    wins = dict(M.STEP0_WINDOWS, **M.BOUTON_READ_WINDOWS)
    cs = M.cells()

    def fall(w):
        return ((w['late'] - w['pre_settled']) / (w['early'] - w['pre_settled'])).to_numpy()[driven]

    for term in (31.4088, 3141.0):
        base = M.port_windows_form(st, cs[M.cell_name(M.NO_FORM, term)], wins)
        for f in M.FORMS:
            c = cs[M.cell_name(f, term)]
            if f.kind == 'lateral':
                w = M.port_windows_form(st, c, wins, lateral_start='onset')
                # from the onset the pre-odor is the cell's without the form, bit for bit; a slower lateral term
                # inhibits less while it builds: every PN higher early, the driven ones falling further
                assert np.array_equal(w['pre_settled'].to_numpy(), base['pre_settled'].to_numpy())
                assert np.all(w['early'].to_numpy() > base['early'].to_numpy())
                assert np.mean(fall(w) < fall(base)) >= 0.95
                # from olfsysm's start the slow part is still low before the odor: every PN's pre-odor level higher
                wo = M.port_windows_form(st, c, wins, lateral_start='olfsysm')
                assert np.all(wo['pre_settled'].to_numpy() > base['pre_settled'].to_numpy())
            else:
                for form in M.INPUT_FALL_FORMS:
                    w = M.port_windows_form(st, c, wins, input_form=form)
                    assert np.array_equal(w['pre_settled'].to_numpy(), base['pre_settled'].to_numpy())
                    if term == 3141.0:
                        # an adapting input under the weaker normalization: every driven PN falls further
                        assert np.all(fall(w) < fall(base))
    # under olfsysm's strong normalization the LN layer adapts with the input, and the PN stage does not fall with it
    base = M.port_windows_form(st, cs['a31p4088'], wins)
    for form in M.INPUT_FALL_FORMS:
        w = M.port_windows_form(st, cs['in0p5_a31p4088'], wins, input_form=form)
        assert float(np.median(fall(w))) > float(np.median(fall(base)))


def test_kernel_and_windows():
    x = np.zeros((1, 1, 4001))
    x[..., 1000:] = 1.0                                  # a step at k = 1000
    y = M.exp_kernel(x, 0.0005, 0.5)
    assert y[0, 0, 999] == 0.0 and y[0, 0, 2000] == pytest.approx(1 - np.exp(-1.0), abs=2e-3)
    c = M.exp_kernel(np.full((2, 3, 50), 7.0), 0.0005)
    assert np.allclose(c, 7.0, rtol=0, atol=1e-12)
    try:
        from scipy.signal import lfilter
        a = np.exp(-0.0005 / 0.53)
        z = np.random.default_rng(0).random((2, 3, 200))
        ref = lfilter([1 - a], [1, -a], z, axis=-1, zi=(a * z[..., :1]))[0]
        assert np.allclose(M.exp_kernel(z, 0.0005), ref, atol=1e-12)
    except ImportError:
        pass
    t = np.round(np.arange(-0.5, 1.0001, 0.25), 9)       # -0.5 .. 1.0
    full = np.broadcast_to(t, (1, 1, len(t))).copy()
    w = M.trace_windows(full, t, {'a': (0.0, 0.5)}, ['g'], ['o'], prefix='p_')
    assert w['p_a'].iloc[0, 0] == pytest.approx(0.25)     # 0, 0.25, 0.5: closed
    assert w['p_pre_settled'].iloc[0, 0] == pytest.approx(-0.25)   # -0.25 only: open on the right


# ---------------------------------------------------------------------------
# the boutons

def test_counted_and_the_pn_only_run():
    from kcq import stage_readings as R
    od = ['eb', 'ms']
    win = {k: pd.DataFrame(np.arange(6.0).reshape(3, 2) + i, index=GL, columns=od)
           for i, k in enumerate(('record', 'early', 'late'))}
    win['pre_settled'] = pd.DataFrame(np.ones((3, 2)), index=GL, columns=od)
    lay = ['DA1', 'DA1', 'DL5', 'VA1v']
    X = M.counted(win['record'], lay)
    assert list(X.index) == [0, 1, 2, 3] and X.iloc[2].tolist() == [4.0, 5.0]
    with pytest.raises(KeyError):
        M.counted(win['record'], ['DA1', 'DM6'])
    run = M.bouton_run(win, lay, 'P3')
    assert 'pn_bouton' in run.stages() and 'kc_claw' not in run.stages()
    assert run.wiring == 'P3' and run.settled
    U = R.stage_changes(run, 'pn_bouton', 'on', od)
    assert U.iloc[3].tolist() == [1.0, 2.0]               # VA1v's record (2, 3) less 1
    st = run.conditions['on']
    assert {'claw_early_win', 'claw_late_win'} <= set(st) and 'claw_win' not in st
    from experiments import E175_flies_pulse_stages as P
    v = P.window_view(run, 'late')                         # E179's reader swaps the windows
    assert v.conditions['on']['bouton_win'].iloc[0, 0] == 2.0
    kwin = {M.KERNEL_PREFIX + k: v * 10 for k, v in win.items()}
    rk = M.bouton_run(dict(win, **kwin), lay, 'P3', prefix=M.KERNEL_PREFIX)
    assert rk.conditions['on']['bouton_win'].iloc[0, 0] == 0.0 and rk.conditions['on']['bouton_pre'].iloc[0, 0] == 10.0


def _planted_bouton_flies(monkeypatch, glomeruli, odors, seed=0):
    """Two planted bouton flies on megamat's odors, with trials; the shared glomeruli planted."""
    from data_prep import stage_population_data as D
    from experiments import E179_fall_form as E179
    from experiments import E90_model_stages as E90
    from kcq import stage_readings as R
    monkeypatch.setattr(E90, 'shared_glomeruli', lambda: list(glomeruli))
    monkeypatch.setattr(E179, '_SHARED_GLOMERULI', list(glomeruli))
    rng = np.random.default_rng(seed)
    tables, trials = {}, {}
    for f in ('f0', 'f1'):
        T = rng.lognormal(0.5, 1.0, size=(3, 30, len(odors))) + rng.normal(0, 0.5, size=(3, 30, len(odors)))
        cols = pd.MultiIndex.from_tuples([(o, r) for o in odors for r in range(3)], names=['odor', 'repeat'])
        trials[f] = pd.DataFrame(np.concatenate([T[:, :, j].T for j in range(len(odors))], axis=1),
                                 index=[str(i) for i in range(30)], columns=cols)
        tables[f] = pd.DataFrame(T.mean(axis=0), index=[str(i) for i in range(30)], columns=list(odors))
    pop = D.Population(stage='pn_bouton', panel='megamat', cohort='wild_type', odors=tuple(odors), flies=('f0', 'f1'),
                       tables=tables, criterion=2.0, units='x', trials=trials)
    return R.FlyCache(fixed={('pn_bouton', 'megamat', 'on'): pop, ('pn_bouton', 'megamat', 'off'): None},
                      fallback=False)


def _planted_pn_windows(odors, form, seed=1):
    rng = np.random.default_rng(seed)
    gl = [f'G{i}' for i in range(8)]
    early = pd.DataFrame(rng.lognormal(2.5, 1.0, size=(8, len(odors))), index=gl, columns=list(odors))
    late = early * 0.6 if form == 'scaling' else (early - 6.0).clip(lower=0.0)
    rec = (early + 2 * late) / 3.0
    pre = pd.DataFrame(0.0, index=gl, columns=list(odors))
    return dict(record=rec, early=early, late=late, pre_settled=pre), gl


def test_reader_on_a_planted_run_names_the_planted_forms(monkeypatch):
    from data_prep import stage_population_data as D
    odors = list(D.panel_odors('megamat'))
    got = {}
    for form in ('scaling', 'subtraction'):
        wins, gl = _planted_pn_windows(odors, form)
        flies = _planted_bouton_flies(monkeypatch, gl, odors)
        lay = [g for g in gl for _ in range(4)]
        r = M.bouton_readings(wins, 'P3', False, flies, layout=lay)
        assert r['regions_same'] and r['mean_vs_reading'] <= M.READER_TOL and r['kernel'] is False
        assert set(r['_entries']) == {'early', 'late'} and len(r['_entries']['early']) == len(odors)
        assert np.isfinite(r['spread_early']) and np.isfinite(r['ratio'])
        got[form] = r
    # in the model's own values a scaling's index is 1 and a subtraction's above it
    assert got['scaling']['own_units'] == pytest.approx(1.0, abs=1e-12)
    assert got['subtraction']['own_units'] > 1.2
    assert got['subtraction']['status'] == 'read' and np.isfinite(got['subtraction']['index'])


def test_strength_spread_is_e173s():
    trials = np.array([[[3.0, 0.0, 5.0], [3.0, 3.0, 0.0]]] * 3)    # 3 trials x 2 units x 3 odors
    s, e = M.strength_spread(trials, ['eb', 'ms', 'pa'], 2.0)
    rates = np.array([1.0, 0.5, 0.5])
    rel = rates / rates.mean()
    assert np.allclose(e.to_numpy(), rel) and s == pytest.approx(float(np.std(rel)))
    with pytest.raises(ValueError):
        M.strength_spread(trials, ['eb', 'ms'], 2.0)
    assert M.mean_view_spread([e, e]) == pytest.approx(s) and np.isnan(M.mean_view_spread([]))


# ---------------------------------------------------------------------------
# the class

FALL = dict(lo=0.62, hi=0.73, fly_min=0.6, fly_max=0.8)
INDEX = dict(lo=1.17, hi=1.38, fly_range=[1.1, 1.56])


def _rows(inside):
    """Every cell on the eight wirings, the reading of record and the kernel; `inside` (cell -> (n_fall, n_index)):
    the first n_fall wirings inside the fall's interval, the first n_index inside the index's."""
    rows = []
    for c in M.cells():
        nfall, nidx = inside.get(c, (0, 0))
        for i, w in enumerate(W8):
            for k in (False, True):
                rows.append(dict(cell=c, wiring=w, kernel=k, status='read', regions_same=True,
                                 ratio=0.70 if i < nfall else 0.95, index=1.25 if i < nidx else 0.85,
                                 own_units=1.0))
    return pd.DataFrame(rows)


def test_passes_at_pn_stage():
    errs = {c: 1.0 for c in M.cells()}
    errs.update({'lat1p2_a1000': 1.05, 'in0p7_a3141': 1.2})
    rows = _rows({'lat1p2_a1000': (6, 6), 'lat4_a3141': (8, 5), 'in0p7_a3141': (7, 7), 'lat4_a31p4088': (8, 8),
                  'in0p5_a1000': (7, 6)})
    rows.loc[(rows.cell == 'in0p5_a1000') & (rows.wiring == 'P1'), 'status'] = 'not read: x'
    out = M.passes_at_pn_stage(rows, FALL, INDEX, errs, 0.098)
    a = out['lat1p2']
    assert a['passes'] and a['passing_terms'] == ['1000'] and a['terms']['1000']['inside_both'] == 6
    assert a['terms']['1000']['dendrites_hold'] and a['terms']['1000']['near_tie']
    assert a['terms']['1000']['pn_dendrite_change'] == pytest.approx(0.05)
    # 5 of 8 inside the index: no
    assert not out['lat4']['passes'] and out['lat4']['terms']['3141']['inside_fall'] == 8
    # the term 31.4 is not a term of the class
    assert '31p4088' not in out['lat4']['terms']
    # the dendrites pay beyond the spread: no
    assert not out['in0p7']['passes'] and not out['in0p7']['terms']['3141']['dendrites_hold']
    assert out['in0p7']['terms']['3141']['boutons_inside']
    # a wiring not read counts as neither
    t = out['in0p5']['terms']['1000']
    assert t['inside_both'] == 5 and t['not_read'] == ['P1'] and not out['in0p5']['passes']
    assert out['kind:lateral'] == dict(passes=True, values=['lat1p2']) and not out['kind:input']['passes']
    assert out['any']['outcome_f'] and out['any']['forms'] == ['lat1p2']
    assert t['kernel']['inside_both'] == 5 and 'inside_both_fly_range' in t
    none = M.passes_at_pn_stage(_rows({}), FALL, INDEX, errs, 0.098)
    assert not none['any']['outcome_f']
    # the other gain's cells, by name
    r36 = _rows({}).assign(cell=lambda d: d.cell + '_g0p36')
    r36.loc[r36.cell == 'lat4_a3141_g0p36', ['ratio', 'index']] = (0.7, 1.25)
    e36 = {f'{k}_g0p36': v for k, v in errs.items()}
    g = M.passes_at_pn_stage(r36, FALL, INDEX, e36, 0.098, gain=0.36)
    assert g['lat4']['passes'] and g['lat4']['terms']['3141']['cell'] == 'lat4_a3141_g0p36'
    assert not M.passes_at_pn_stage(r36, FALL, INDEX, e36, 0.098)['any']['outcome_f']


def test_pn_errors_and_summaries():
    rows = []
    for c in ('a1000', 'lat4_a1000'):
        for i, w in enumerate(W8):
            for win in M.STEP0_WINDOWS:
                for h in ('held', 'fit', 'all'):
                    rows.append(dict(cell=c, form='lat4' if 'lat' in c else '', term=1000.0, window=win, half=h,
                                     wiring=w, pn_dendrite=float(i) + (0.5 if 'lat' in c else 0.0)))
    sc = pd.DataFrame(rows)
    e = M.pn_errors_of(sc, W8)
    assert e == {'a1000': pytest.approx(3.5), 'lat4_a1000': pytest.approx(4.0)}
    assert M.pn_errors_of(sc, ('P3', 'P4', 'M2', 'M3'))['a1000'] == pytest.approx(5.5)
    b = _rows({}).assign(form='', term=1000.0, rate_early=0.4, rate_late=0.3, noise_free=0.9, spread_early=0.3,
                         spread_late=0.4)
    b = b[b.cell.isin(['a1000', 'lat4_a1000'])]
    ent = {(c, '', k, w): {'early': pd.Series([1.0, 2.0]), 'late': pd.Series([1.0, 1.0])}
           for c in ('a1000', 'lat4_a1000') for k in (False, True) for w in W8}
    s = M.summaries(sc, b, ent)
    x = s[(s.part == 'pn_dendrite') & (s.cell == 'a1000') & (s.window == 'to3') & (s.half == 'held')]
    assert float(x.mean_8.iloc[0]) == pytest.approx(3.5)
    y = s[(s.part == 'bouton') & (s.cell == 'a1000') & (s.kernel == False) & (s.value == 'spread_early_mean_view')]
    assert float(y.mean_8.iloc[0]) == pytest.approx(np.std([1.0, 2.0]))
    # the rows beside under olfsysm's start: out of the errors of record, theirs on asking, apart in the summary
    sc2 = pd.concat([sc.assign(start=np.where(sc.cell == 'lat4_a1000', 'onset', '')),
                     sc[sc.cell == 'lat4_a1000'].assign(start='olfsysm', pn_dendrite=lambda d: d.pn_dendrite + 10)])
    assert M.pn_errors_of(sc2, W8) == e
    assert M.pn_errors_of(sc2, W8, start='olfsysm') == {'lat4_a1000': pytest.approx(14.0)}
    s2 = M.summaries(sc2, b, ent)
    z = s2[(s2.part == 'pn_dendrite') & (s2.cell == 'lat4_a1000') & (s2.window == 'to3') & (s2.half == 'held')]
    assert sorted(z.start) == ['olfsysm', 'onset'] and float(z[z.start == 'olfsysm'].mean_8.iloc[0]) == 14.0


def test_rows_beside_enter_no_class():
    errs = {c: 1.0 for c in M.cells()}
    rows = _rows({'lat1p2_a1000': (6, 6)}).assign(start='')
    rows.loc[rows.cell.str.startswith('lat'), 'start'] = 'onset'
    before = M.passes_at_pn_stage(rows, FALL, INDEX, errs, 0.098)
    # a planted row beside (olfsysm's start) inside both intervals on every wiring, for a value that does not pass
    side = _rows({'lat4_a3141': (8, 8)})
    side = side[side.cell.str.startswith('lat')].assign(start='olfsysm')
    both = pd.concat([rows, side], ignore_index=True)
    after = M.passes_at_pn_stage(both, FALL, INDEX, errs, 0.098)
    assert json.dumps(after, default=str) == json.dumps(before, default=str)
    assert after['any']['forms'] == ['lat1p2'] and not after['lat4']['passes']
    # read on the rows beside alone, as a description
    b = M.passes_at_pn_stage(both, FALL, INDEX, errs, 0.098, start='olfsysm')
    assert b['lat4']['passes'] and not b['lat1p2']['passes']


def test_default_start_keeps_the_pre_odor():
    st, _ = _stage51()
    wins = dict(M.STEP0_WINDOWS, **M.BOUTON_READ_WINDOWS)
    cs = M.cells()
    base = M.port_windows_form(st, cs['a1000'], wins, kernel_windows=M.BOUTON_READ_WINDOWS)
    for f in ('lat1p2', 'lat4'):
        w = M.port_windows_form(st, cs[f'{f}_a1000'], wins, kernel_windows=M.BOUTON_READ_WINDOWS)
        assert np.array_equal(w['pre_settled'].to_numpy(), base['pre_settled'].to_numpy())
        assert np.array_equal(w['kernel_pre_settled'].to_numpy(), base['kernel_pre_settled'].to_numpy())
        for k in (False, True):                                    # edit 3: the two pre-odor means
            assert M.pre_settled_mean(w, k) == M.pre_settled_mean(base, k)
        o = M.port_windows_form(st, cs[f'{f}_a1000'], wins, lateral_start=M.BESIDE_START)
        assert not np.array_equal(o['pre_settled'].to_numpy(), base['pre_settled'].to_numpy())


def test_pre_settled_mean_is_the_spontaneous_mean(monkeypatch):
    from experiments import E178_additive_term_pulses as E178
    st, _ = _stage51()
    wins = M.port_windows_form(st, M.cells()['a3141'], dict(M.STEP0_WINDOWS, **M.BOUTON_READ_WINDOWS),
                               kernel_windows=M.BOUTON_READ_WINDOWS)
    assert M.pre_settled_mean(wins) == float(wins['pre_settled'].to_numpy().mean())
    assert M.pre_settled_mean(wins, True) == float(wins['kernel_pre_settled'].to_numpy().mean())
    monkeypatch.setattr(E178, 'pn_dendrite_errors', lambda F, runs, flies, lock: {w: 0.0 for w in runs})
    rows = M.pn_dendrite_rows(st, M.cells()['a3141'], wins, {h: None for h in M.STEP0_HALVES}, None, {})
    assert {r['pn_spont_mean'] for r in rows} == {M.pre_settled_mean(wins)}
    assert len(rows) == 3 * 3 * 8


def _term(both=0, fall=0, index=0, kernel_both=None, change=0.0, change_t=None, spread=0.098, m=6):
    r = dict(inside_both=both, inside_fall=fall, inside_index=index, boutons_inside=both >= m,
             pn_dendrite_change=change, dendrites_hold=change <= spread, spread=spread,
             kernel={} if kernel_both is None else dict(inside_both=kernel_both))
    if change_t is not None:
        r['pn_dendrite_change_t'] = change_t
    return r


def _passes(term_rec, form='lat4', term='1000'):
    p = {f.name: dict(passes=False, terms={t: _term() for t in ('1000', '3141')}) for f in M.FORMS}
    p[form]['terms'][term] = term_rec
    return p


def test_near_ties():
    kinds = lambda p: [(x['form'], x['term'], x['kind']) for x in M.near_ties_of(p)]
    assert kinds(_passes(_term(6, 6, 6, 6))) == [('lat4', '1000', 'count')]
    assert kinds(_passes(_term(5, 7, 5, 5))) == [('lat4', '1000', 'count')]
    assert kinds(_passes(_term(4, 6, 6, 4))) == [('lat4', '1000', 'apart')]
    k = M.near_ties_of(_passes(_term(7, 8, 7, 4)))
    assert [x['kind'] for x in k] == ['kernel'] and k[0]['inside_both_kernel'] == 4
    d = M.near_ties_of(_passes(_term(8, 8, 8, 8, change=0.09, change_t=0.11)))
    assert [x['kind'] for x in d] == ['dendrites'] and d[0]['pn_dendrite_change_t'] == 0.11
    for rec in (_term(8, 8, 8, 8, change=0.0, change_t=0.0), _term(0, 0, 0, 0)):
        p = _passes(rec)
        before = json.dumps(p, sort_keys=True)
        assert M.near_ties_of(p) == [] and json.dumps(p, sort_keys=True) == before
    # on the class's own output
    errs = {c: 1.0 for c in M.cells()}
    out = M.passes_at_pn_stage(_rows({'lat1p2_a1000': (6, 6), 'in0p7_a3141': (6, 7)}), FALL, INDEX, errs, 0.098)
    got = kinds(out)
    assert ('lat1p2', '1000', 'count') in got and ('in0p7', '3141', 'count') in got


# ---------------------------------------------------------------------------
# the identities

def test_compare_e178_and_the_summary():
    theirs = pd.DataFrame([dict(point='a1000_g1', window=w, half=h, wiring=x, pn_dendrite=0.5 + i * 0.01,
                                pn_inhadd=1000.0, pn_inhsc=544.4, pn_spont_mean=9.2)
                           for i, (w, h, x) in enumerate((w, h, x) for w in M.STEP0_WINDOWS for h in ('held', 'all')
                                                         for x in W8)])
    mine = theirs.rename(columns={'point': 'cell'}).assign(cell='a1000')
    t = M.compare_e178(mine, theirs, {'a1000': 'a1000_g1'})
    assert len(t) == 3 * 2 * 8 * 4 and t.equal.all() and (t.abs_diff == 0).all()
    four = pd.DataFrame([dict(identity='2_neutral', equal=True, abs_diff=0.0),
                         dict(identity='3_boutons', rel_diff=1e-15, within=True),
                         dict(identity='4_reader', abs_diff=0.0, within=True)])
    s = M.identity_summary(pd.concat([t, four], ignore_index=True))
    assert s['exact'] and s['1_e178']['n_unequal'] == 0
    off = mine.copy()
    off.loc[0, 'pn_dendrite'] = np.nextafter(off.loc[0, 'pn_dendrite'], 2.0)
    t2 = M.compare_e178(off, theirs, {'a1000': 'a1000_g1'})
    s2 = M.identity_summary(pd.concat([t2, four], ignore_index=True))
    assert not s2['exact'] and s2['1_e178']['n_unequal'] == 1 and s2['1_e178']['max_abs_diff'] > 0
    t3 = M.compare_e178(mine.iloc[1:], theirs, {'a1000': 'a1000_g1'})
    assert (t3.status == 'missing').sum() == 4 and not M.identity_summary(pd.concat([t3, four]))['exact']
    assert not M.identity_summary(t)['exact']                 # every identity is needed


def test_e178_rows_are_read_exactly(tmp_path):
    rng = np.random.default_rng(3)
    v = rng.random(2000) * np.array([1.0, 1000.0, 14.0, 544.0] * 500)
    v[0] = 1000.0000000000001
    pd.DataFrame(dict(point='a1000_g1', wiring=[str(i) for i in range(len(v))], pn_dendrite=v)).to_csv(
        tmp_path / 'step0.csv', index=False)
    got = M.e178_rows(tmp_path / 'step0.csv')
    assert np.array_equal(got.pn_dendrite.to_numpy(), v) and got.wiring.iloc[7] == '7'


def test_compare_counted():
    od = ['eb', 'ms']
    win = {k: pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=['DA1', 'VA1v'], columns=od)
           for k in ('early', 'late', 'record', 'pre_settled')}
    lay = ['VA1v', 'DA1', 'DA1']
    saved = {k: M.counted(v, lay) for k, v in win.items()}
    rows = M.compare_counted(win, lay, saved, 'P3')
    assert len(rows) == 4 and all(r['within'] and r['rel_diff'] == 0 for r in rows)
    saved['late'] = saved['late'] * (1 + 1e-6)
    assert not [r for r in M.compare_counted(win, lay, saved, 'P3') if r['window'] == 'late'][0]['within']


# ---------------------------------------------------------------------------
# the intervals, the lock and the rulings

def test_intervals_of_record(tmp_path):
    p = tmp_path / 'classes.json'
    p.write_text(json.dumps(dict(stages=dict(pn_bouton=dict(index=1.256, lo=1.168, hi=1.380, fly_range=[1.1, 1.5])),
                                 spreads_pulse=dict(pn_dendrite=0.09757))))
    assert M.index_interval(p) == dict(index=1.256, lo=1.168, hi=1.38, fly_range=[1.1, 1.5])
    assert M.pn_dendrite_spread(p) == 0.09757
    p.write_text(json.dumps(dict(spreads_pulse=dict(pn_dendrite=0.0991))))
    with pytest.raises(ValueError):
        M.pn_dendrite_spread(p)
    c = tmp_path / 'part_change_summary.csv'
    pd.DataFrame([dict(criterion='stage', stage='pn_bouton', late_over_early=0.68, lo=0.62, hi=0.73, fly_min=0.6,
                       fly_max=0.8),
                  dict(criterion='stage', stage='kc_claw', late_over_early=0.5, lo=0.46, hi=0.58, fly_min=0.4,
                       fly_max=0.6)]).to_csv(c, index=False)
    assert M.fall_interval(c) == dict(lo=0.62, hi=0.73, fly_min=0.6, fly_max=0.8)


def _planted_lock():
    from experiments import E175_flies_pulse_stages as P
    rec = dict(experiment=M.EXPERIMENT, definitions=M.step0_definitions(), cell_order=list(M.cells()),
               implementation=dict(kernel_form=M.KERNEL_FORM),
               e180_points=dict(options=dict(input_profile_form=list(M.INPUT_FALL_FORMS),
                                             ln_slow_start=list(M.LATERAL_STARTS))),
               open_points=[dict(p) for p in M.OPEN_POINTS], intervals=dict(fall=FALL, index=INDEX,
                                                                              pn_dendrite_spread=0.0976),
               host='x', time='t')
    rec['sha256'] = P._lock_sha(rec)
    return rec


def test_lock_written_once_and_checked(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E180_step0_lock.json')
    rec = _planted_lock()
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(rec))
    got = M.make_lock(log=lambda *a: None)
    assert got['sha256'] == rec['sha256']
    assert M.LOCK_COPY.read_bytes() == M.lock_path().read_bytes()
    assert M.make_lock(log=lambda *a: None)['sha256'] == rec['sha256']     # the same contents: not rewritten
    other = dict(rec, host='y', cell_order=[])
    from experiments import E175_flies_pulse_stages as P
    other['sha256'] = P._lock_sha(other)
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(other))
    with pytest.raises(RuntimeError):
        M.make_lock(log=lambda *a: None)
    M.check_lock_constants(rec)
    with pytest.raises(ValueError):
        M.check_lock_constants(dict(rec, cell_order=['a1000']))
    with pytest.raises(ValueError):
        M.check_lock_constants(dict(rec, definitions=dict(M.step0_definitions(), gain=0.36)))
    with pytest.raises(ValueError):
        M.check_lock_constants(dict(rec, e180_points=dict(options=dict(input_profile_form=['exponential'],
                                                                         ln_slow_start=['olfsysm']))))
    gopts = dict(rec['e180_points']['options'], step0_gain=[[1.0], [0.36, 1.0]])
    M.check_lock_constants(dict(rec, e180_points=dict(options=gopts)))
    monkeypatch.setattr(M, 'CELL_GAINS', (0.5,))
    with pytest.raises(ValueError):
        M.check_lock_constants(dict(rec, e180_points=dict(options=gopts)))
    with pytest.raises(PermissionError):                   # not committed (a tmp path is not in the repository)
        M.require_lock(copy=M.LOCK_COPY, shared=M.lock_path())


def test_lock_refuses_after_step0_outputs(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E180_step0_lock.json')
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: _planted_lock())
    (M.out_dir() / 'step0_identity_abc.json').write_text('{}')
    with pytest.raises(PermissionError):
        M.make_lock(log=lambda *a: None)
    assert not M.LOCK_COPY.exists()


def test_rulings_must_rule_every_open_point():
    lock = _planted_lock()
    pts = {p['id']: 'as chosen' for p in M.OPEN_POINTS}
    M.check_rulings(dict(lock_sha256=lock['sha256'], planner='a planner', points=pts), lock)
    with pytest.raises(PermissionError):
        M.check_rulings(dict(lock_sha256='0' * 64, planner='a planner', points=pts), lock)
    with pytest.raises(PermissionError):
        M.check_rulings(dict(lock_sha256=lock['sha256'], planner='a planner',
                             points={k: v for k, v in pts.items() if k != 'kernel'}), lock)
    with pytest.raises(PermissionError):
        M.check_rulings(dict(lock_sha256=lock['sha256'], planner='', points=pts), lock)
    with pytest.raises(PermissionError):
        M.check_rulings(dict(lock_sha256=lock['sha256'], planner='p', points=dict(pts, other='x')), lock)


def test_open_points_are_complete():
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids))
    for p in M.OPEN_POINTS:
        assert set(p) == {'id', 'point', 'chosen', 'why'} and all(p[k] for k in p)


def test_step0_result_reads_a_quotable_record_only(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    assert M.step0_result() is None
    p = tmp_path / 'step0.json'
    p.write_text(json.dumps(dict(passes=dict(any=dict(outcome_f=False)))))           # no 'quotable'
    assert M.step0_result() is None and M.step0_result(quotable_only=False)['passes']['any']['outcome_f'] is False
    p.write_text(json.dumps(dict(quotable=False, passes=dict(any=dict(outcome_f=True)))))
    assert M.step0_result() is None and M.step0_result(quotable_only=False)['quotable'] is False
    p.write_text(json.dumps(dict(quotable=True, passes=dict(any=dict(outcome_f=True)))))
    assert M.step0_result()['passes']['any']['outcome_f'] is True


def test_step0_waits_for_the_lock(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'none.json')
    with pytest.raises(PermissionError):
        M.part_step0(log=lambda *a: None)
    with pytest.raises(PermissionError):
        M.part_identity(log=lambda *a: None)
