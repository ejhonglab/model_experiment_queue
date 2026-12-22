"""Tests of experiments/E200_diagnostic_odors_pn_stage.py (E200, the antennal lobe's stage on the diagnostic odors at
the ORN terminals and the PN dendrites), on planted tables and records, with no read of the recordings' values: step
0's labels-only inventory, the lock's guards (a draft refuses every read of a response value), the recordings' path
and its units, readability and step R's verdict, "nearer" with its near-tie and its tie, the outcome letters, the
identity check, reading (iii)'s ratios, step 2's ratio, the PN stage alone at both pulses (each odor independent of
the others) and the settings' parameters; where the shared directory is on hand, the committed lock against the
code."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E200_diagnostic_odors_pn_stage as E

MEG = list(E.megamat_stimuli())
DIAG = ['2h @ -6', 't2h @ -6', 'ms @ -3', 'va @ -4', '3mtp @ -5', 'geos @ -5']
GLOMS = ['DA2', 'DL5', 'DM1', 'DM2', 'VA2', 'VM2']


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results folder and the lock's copy are temporary ones."""
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setattr(E, 'LOCK_COPY', tmp_path / 'E200_lock.json')


def _shared(*parts):
    try:
        p = E.H.shared_dir().joinpath(*parts)
        return p if p.exists() else None
    except (OSError, FileNotFoundError):
        return None


def planted_table(n_flies=7, seed=0, diag_sd=1.0, meg_sd=1.0, respond=None, gloms=GLOMS, megamat_conc=-3,
                  missing=()):
    """A sent_to_remy-shaped table: rows (panel, is_pair, odor1, odor2, repeat), columns (date, fly_num, roi), dF/F;
    `respond` per stimulus name the planted mean of the first two glomeruli (else 0); `missing` (fly index, label)
    pairs left NaN."""
    rng = np.random.default_rng(seed)
    respond = respond or {}
    rows, cols = [], []
    for panel, labs in ((E.MEGAMAT, [f'{o} @ {megamat_conc}' for o in MEG]), (E.DIAG, DIAG)):
        for lab in labs:
            for r in range(3):
                rows.append((panel, False, lab, 'solvent', r))
    for i in range(n_flies):
        for g in gloms:
            cols.append((pd.Timestamp(f'2023-06-{10 + i}'), 1, g))
    idx = pd.MultiIndex.from_tuples(rows, names=['panel', 'is_pair', 'odor1', 'odor2', 'repeat'])
    cix = pd.MultiIndex.from_tuples(cols, names=['date', 'fly_num', 'roi'])
    X = np.zeros((len(rows), len(cols)))
    for j, (panel, _, lab, _, _) in enumerate(rows):
        name = E.stimulus_name(panel, lab)
        sd = meg_sd if panel == E.MEGAMAT else diag_sd
        X[j] = rng.normal(0.0, sd, len(cols))
        if name in respond:
            for k, (_, _, g) in enumerate(cols):
                if g in gloms[:2]:
                    X[j, k] += respond[name]
    t = pd.DataFrame(X, index=idx, columns=cix)
    for fi, lab in missing:
        panel = E.MEGAMAT if lab in MEG else E.DIAG
        lab_ = f'{lab} @ {megamat_conc}' if lab in MEG else lab
        t.loc[(panel, False, lab_), [c for c in cix if c[0] == pd.Timestamp(f'2023-06-{10 + fi}')]] = np.nan
    return t


def write_lock_file(status):
    E.LOCK_COPY.write_text(json.dumps(dict(status=status, open_points=[{}] * 3)) + '\n')
    E.lock_path().write_text(E.LOCK_COPY.read_text())


# ---------------------------------------------------------------------------
# step 0 and the lock's guards

def test_parse_and_names():
    assert E.parse_label('2h @ -6') == ('2h', -6.0)
    assert E.parse_label('CO2 @ 0') == ('CO2', 0.0)
    assert E.stimulus_name(E.MEGAMAT, '2h @ -3') == '2h'
    assert E.stimulus_name(E.DIAG, '2h @ -6') == '2h @ -6'


def test_labels_only_gives_no_values():
    t = planted_table(n_flies=2, missing=[(1, '2h @ -6')])
    lab = E.labels_only('GH146', t)
    assert set(lab) == {'rows', 'cols', 'present'}
    assert lab['present'].dtypes.eq(bool).all()
    assert list(lab['cols'].fly.unique()) == ['2023-06-10/1', '2023-06-11/1']
    g = E._given(lab)
    row = g[(g.label == '2h @ -6') & (g.fly == '2023-06-11/1')].iloc[0]
    assert row.n_trials == 0 and row.n_rois == 0
    row = g[(g.label == '2h @ -6') & (g.fly == '2023-06-10/1')].iloc[0]
    assert row.n_trials == 3 and row.n_rois == len(GLOMS)


def test_inventory_planted():
    tp = planted_table(n_flies=3)
    to = planted_table(n_flies=4, gloms=GLOMS[1:] + ['VC2'], missing=[(0, 'va @ -4')])
    labs = {'pn_dendrite': E.labels_only('GH146', tp), 'orn': E.labels_only('pebbled', to)}
    flies_o = list(labs['orn']['cols'].fly.unique())
    inv = E.inventory(labs, with_input=False, shared=GLOMS[:4] + ['VC2'], model_glomeruli=GLOMS + ['VC2'],
                      halves={'pn_dendrite': {'fit': ['2023-06-10/1'], 'held': ['2023-06-11/1', '2023-06-12/1']}},
                      orn_labels=flies_o)
    fl = inv['flies']
    assert set(fl.stage) == {'pn_dendrite', 'orn'}
    assert fl.loc[(fl.stage == 'pn_dendrite') & (fl.fly == '2023-06-10/1'), 'half'].item() == 'fit'
    assert list(fl.loc[fl.stage == 'orn', 'e147_label']) == ['f0', 'f1', 'f2', 'f3']
    od = inv['odors']
    va = od[(od.panel == E.DIAG) & (od.label == 'va @ -4')].iloc[0]
    assert va.n_flies_pn_dendrite == 3 and va.n_flies_orn == 3 and va.both_stages
    gl = inv['glomeruli'].set_index('glomerulus')
    assert gl.loc['DA2', 'every_fly_pn_dendrite'] and not gl.loc['DA2', 'every_fly_orn']
    assert gl.loc['VC2', 'every_fly_orn'] and gl.loc['VC2', 'n_flies_pn_dendrite'] == 0
    pr = inv['pairs'].set_index('odor')
    assert pr.loc['2h', 'kind'] == 'pair' and pr.loc['ms', 'kind'] == 'repeat'
    assert pr.loc['va', 'n_flies_both_orn'] == 3 and pr.loc['va', 'log10_conc_diagnostics'] == -4
    assert set(inv['order'].order) == {'not in the tables'}
    s = E.inventory_summary(inv)
    assert s[f'{E.DIAG}_both_stages'] == DIAG


def test_draft_lock_refuses_reads(monkeypatch):
    write_lock_file(E.STATUS_DRAFT)
    with pytest.raises(PermissionError, match='open points'):
        E.require_lock(final=True, check_git=False)
    assert E.require_lock(final=False, check_git=False)['status'] == E.STATUS_DRAFT

    def no_read(*a, **k):
        raise AssertionError('a response value was read before the lock is final')
    monkeypatch.setattr(E.pd, 'read_pickle', no_read)
    with pytest.raises(PermissionError):
        E.trials_long('GH146', E.DIAG)
    with pytest.raises(PermissionError):
        E.part_readability()
    with pytest.raises(PermissionError):
        E.diag_deviations(DIAG, F={})


def test_uncommitted_or_mismatched_lock_refused():
    write_lock_file(E.STATUS_FINAL)
    with pytest.raises(PermissionError, match='not committed'):
        E.require_lock(final=True)
    E.lock_path().write_text('{}\n')
    with pytest.raises(PermissionError):
        E.require_lock(final=True, check_git=False)


def test_final_lock_not_rewritten():
    write_lock_file(E.STATUS_FINAL)
    with pytest.raises(PermissionError, match='final'):
        E.write_lock()


@pytest.mark.skipif(_shared(E.SPEC_NOTE) is None, reason='the spec note is not on hand')
def test_lock_status_follows_open_points(monkeypatch):
    inv = dict(summary={}, sources={})
    monkeypatch.setattr(E, 'setting_params_record', lambda: {})
    monkeypatch.setattr(E, 'entry_text', lambda: 'entry')
    rec = E.lock_contents(inv)
    assert rec['status'] == (E.STATUS_DRAFT if E.OPEN_POINTS else E.STATUS_FINAL)
    monkeypatch.setattr(E, 'OPEN_POINTS', [])
    assert E.lock_contents(inv)['status'] == E.STATUS_FINAL


# ---------------------------------------------------------------------------
# the recordings' path and its units

def test_trials_long_and_units():
    t = planted_table(n_flies=2, diag_sd=3.0, meg_sd=1.0)
    d = E.trials_long('GH146', E.DIAG, t)
    assert set(d.odor) == set(DIAG) and set(d.repeat) == {0, 1, 2}
    m = E.trials_long('GH146', E.MEGAMAT, t)
    assert set(m.odor) == set(MEG)
    tables = {'GH146': t, 'pebbled': t}
    own = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_OWN, DIAG, tables)
    meg = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_MEGAMAT, DIAG, tables)
    assert list(own.odors) == DIAG and len(own.flies) == 2
    fly = own.flies[0]
    # the same dF/F over a 3x larger SD in the diagnostics' own unit
    r = (meg.tables[fly] / own.tables[fly]).to_numpy().ravel()
    assert np.nanmedian(r) == pytest.approx(3.0, rel=0.35)
    # the megamat unit is the one of record: dF/F over robust_trial_sd of megamat's trials
    from data_prep import stage_population_data as D
    X, units = D.trials_from_long(m[m.fly == fly], MEG)
    sd = pd.Series(D.robust_trial_sd(X), index=units)
    want = d[d.fly == fly].groupby(['unit', 'odor']).value.mean().unstack('odor')
    got = meg.tables[fly]
    np.testing.assert_allclose(got.loc[want.index, DIAG].to_numpy(),
                               (want[DIAG].div(sd.reindex(want.index), axis=0)).to_numpy(), atol=1e-12)
    both = E.recorded_population('pn_dendrite', [E.MEGAMAT, E.DIAG], E.UNIT_MEGAMAT, DIAG, tables)
    assert list(both.odors) == MEG + DIAG
    assert both.has_trials and both.criterion == E.CRITERION
    with pytest.raises(ValueError):
        E.recorded_population('pn_dendrite', [E.MEGAMAT, E.DIAG], E.UNIT_OWN, DIAG, tables)


def test_readings_spec_defaults():
    sp = E.readings_spec(DIAG)
    assert sp['i'] == dict(panels=[E.DIAG], odors=DIAG, unit=E.UNIT_OWN)
    assert sp['ii']['odors'] == MEG + DIAG and sp['ii']['unit'] == E.UNIT_MEGAMAT


# ---------------------------------------------------------------------------
# readability and step R

def test_readable_rule():
    ok = E.readable([0.5, 0.9], 12)
    assert ok['step_r'] and ok['readable'] and ok['order'] is None
    assert not E.readable([0.5, 1.0], 20)['step_r']           # under 1, not at it
    assert not E.readable([0.5, np.nan], 20)['step_r']
    assert not E.readable([0.5, 0.5], 11)['step_r']
    r = E.readable([0.5, 0.5], 12, order_agreement=0.79)
    assert r['step_r'] and r['order'] is False and not r['readable']
    assert E.readable([0.5, 0.5], 12, order_agreement=0.8)['readable']


def test_responding_flies():
    t = planted_table(n_flies=7, respond={'2h @ -6': 10.0, 't2h @ -6': 10.0}, diag_sd=0.05, meg_sd=0.05,
                      missing=[(0, 't2h @ -6'), (1, 't2h @ -6'), (2, 't2h @ -6')])
    pop = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_MEGAMAT, DIAG, {'GH146': t, 'pebbled': t})
    n = E.responding_flies(pop, DIAG)
    assert n['2h @ -6'] == 7 and n['t2h @ -6'] == 4 and n['geos @ -5'] == 0


def test_step_r_record_planted():
    respond = {o: 6.0 + 2 * i for i, o in enumerate(DIAG)}
    respond.update({o: 2.0 + i for i, o in enumerate(MEG)})
    t = planted_table(n_flies=7, respond=respond, diag_sd=0.3, meg_sd=0.3, seed=1)
    tables = {'GH146': t, 'pebbled': planted_table(n_flies=9, respond=respond, diag_sd=0.3, meg_sd=0.3, seed=2)}
    spec = E.readings_spec(DIAG)
    pops = {st: {rd: E.recorded_population(st, sp['panels'], sp['unit'], DIAG, tables) for rd, sp in spec.items()}
            for st in E.KINDS}
    fl = {st: list(pops[st]['i'].flies) for st in E.KINDS}
    halves = {st: {'fit': f[:len(f) // 2], 'held': f[len(f) // 2:]} for st, f in fl.items()}
    rec = E.step_r_record(pops, halves, {rd: sp['odors'] for rd, sp in spec.items()}, n_boot=20)
    d = rec['pn_dendrite']['i']
    assert set(d['halves']) == {'fit->held', 'held->fit'}
    assert d['min_flies'] == E.READABLE_MIN_FLIES and rec['orn']['i']['min_flies'] == 7
    assert d['n_responding'] == len(DIAG)
    # 6 planted stimuli are fewer than 12: not readable, outcome (z)
    assert not d['readable']['odors'] and rec['verdict'] == dict(step_r=False, decides="the dendrites' reading (i)",
                                                                  outcome='z')


# ---------------------------------------------------------------------------
# nearer, the spread, the order, the letters

def test_nearer_rule():
    sp = dict(fit=0.1, held=0.2)
    assert E.nearer(dict(fit=1.0, held=1.0), dict(fit=1.2, held=1.3), sp) == 'a'
    assert E.nearer(dict(fit=1.2, held=1.3), dict(fit=1.0, held=1.0), sp) == 'b'
    assert E.nearer(dict(fit=1.0, held=1.0), dict(fit=1.05, held=1.15), sp) == 'tie'
    # beyond the spread against one half only: a near-tie, no letter
    assert E.nearer(dict(fit=1.0, held=1.0), dict(fit=1.2, held=1.1), sp) == 'near_tie'
    # opposite directions beyond the spread
    assert E.nearer(dict(fit=1.0, held=1.5), dict(fit=1.2, held=1.0), sp) == 'near_tie'
    # at the spread exactly is not beyond it
    assert E.nearer(dict(fit=1.0, held=1.0), dict(fit=1.25, held=1.5), dict(fit=0.25, held=0.5)) == 'tie'


def test_spread_and_order():
    errs = {f'f{i}': dict(fit=dict(strength=float(i)), held=dict(strength=2.0 * i)) for i in range(4)}
    s = E.spread_of(errs)
    assert s['fit'] == pytest.approx(np.std([0, 1, 2, 3], ddof=1))
    assert s['held'] == pytest.approx(2 * s['fit'])
    settings = {n: dict(fit=dict(strength=v), held=dict(strength=w))
                for n, v, w in (('a', 1, 10), ('b', 2, 20), ('c', 3, 30), ('d', 4, 25))}
    assert E.order_agreement(settings) == pytest.approx(0.8)


def test_outcome_letters():
    ok = dict(step_r=True)
    near = lambda i, ii: dict(i=i, ii=ii)
    assert E.outcome_letters(dict(step_r=False), True, {})['letter'] == 'z'
    assert E.outcome_letters(ok, False, {})['letter'] == 'z'
    assert E.outcome_letters(ok, True, {}, order_ok=False)['letter'] == 'z'
    a = E.outcome_letters(ok, True, near(dict(fitted_vs_family='a'), dict(fitted_vs_family='a')))
    assert a['letter'] == 'a'
    # (a) needs both readings
    assert E.outcome_letters(ok, True, near(dict(fitted_vs_family='a'), dict(fitted_vs_family='tie')))['letter'] == 'c'
    assert E.outcome_letters(ok, True, near({}, dict(family_vs_fitted='a')))['letter'] == 'b'
    assert E.outcome_letters(ok, True, near({}, dict(a100_vs_fitted='a')))['letter'] == 'b'
    c = E.outcome_letters(ok, True, near(dict(fitted_vs_family='near_tie'), dict(fitted_vs_family='near_tie')))
    assert c['letter'] == 'c' and len(c['near_ties']) == 2
    d = E.outcome_letters(ok, True, near(dict(R3_vs_R1='a'), {}), ratio=dict(model=0.2, lo=0.3))
    assert d['beside'] == ['d', 'e']
    assert E.outcome_letters(ok, True, near({}, {}), ratio=dict(model=0.3, lo=0.3))['beside'] == []


def test_comparisons_name_the_entry_settings():
    assert E.COMPARISONS['fitted_vs_family'] == (E.FITTED_SETTING, E.FAMILY_SETTING)
    assert E.COMPARISONS['a100_vs_fitted'] == (E.TERM_100, E.FITTED_SETTING)
    assert all(a in E.SETTING_NAMES and b in E.SETTING_NAMES for a, b in E.COMPARISONS.values())


# ---------------------------------------------------------------------------
# the identity

def test_identity_check():
    rec = dict(x=1.012, y=0.858)
    assert E.identity_check(dict(x=1.0124, y=0.8576), rec, 0.0005)['passed']
    r = E.identity_check(dict(x=1.0126, y=0.858), rec, 0.0005)
    assert not r['passed'] and not r['rows']['x']['ok'] and r['rows']['y']['ok']
    assert not E.identity_check(dict(x=1.012), rec, 0.0005)['passed']           # y missing
    assert not E.identity_check(dict(x=np.nan, y=0.858), rec, 0.0005)['passed']
    assert not E.identity_check({}, {}, 0.0005)['passed']


def test_part_identity_needs_readable(monkeypatch, tmp_path):
    monkeypatch.setattr(E, 'require_lock', lambda **k: dict(sha256='L'))
    (E.out_dir() / 'readability.json').write_text(json.dumps(dict(verdict=dict(step_r=False))))
    with pytest.raises(PermissionError, match='outcome \\(z\\)'):
        E.part_identity()
    with pytest.raises(PermissionError, match='Part I has not run'):
        E.require_identity()
    (E.out_dir() / 'identity.json').write_text(json.dumps(dict(passed=False)))
    with pytest.raises(PermissionError, match='Part I failed'):
        E.require_identity()


# ---------------------------------------------------------------------------
# reading (iii) and step 2's ratio

def _pairs_pop(ratio, n_flies=5, jitter=0.0, seed=0):
    from data_prep import stage_population_data as D
    rng = np.random.default_rng(seed)
    odors = ['2h', '2h @ -6', 'ms', 'ms @ -3', 'va', 'va @ -4']
    tables = {}
    for i in range(n_flies):
        t = pd.DataFrame(0.0, index=['A', 'B', 'C'], columns=odors)
        t.loc['A', '2h'], t.loc['B', '2h'] = 10.0, 6.0
        t.loc['A', '2h @ -6'] = 10.0 * (ratio + jitter * rng.normal())
        t.loc['B', '2h @ -6'] = 6.0 * (ratio + jitter * rng.normal())
        t.loc['A', 'ms'] = t.loc['A', 'ms @ -3'] = 8.0
        t.loc['C', 'va'], t.loc['C', 'va @ -4'] = 5.0, 5.0 * ratio
        tables[f'f{i}'] = t
    return D.Population(stage='pn_dendrite', panel='x', cohort='wild_type', odors=tuple(odors),
                        flies=tuple(tables), tables=tables, criterion=2.0, units=D.UNITS_TRIAL, graded=True,
                        trials=None, has_trials=False, unit_kind='glomerulus', named_units=True,
                        recording_site='', window={}, exclusions=[], files=[], notes=[])


def test_pair_ratios_and_error():
    pop = _pairs_pop(0.5, jitter=0.05)
    f = E.pair_ratios_flies(pop)
    pr = f[f.kind == 'pair']
    assert set(zip(pr.odor, pr.glomerulus)) == {('2h', 'A'), ('2h', 'B'), ('va', 'C')}
    rep = f[f.kind == 'repeat']
    assert set(rep.glomerulus) == {'A'} and np.allclose(rep.ratio, 1.0)
    mean = pr.groupby(['odor', 'glomerulus']).ratio.mean()
    assert E.pair_ratio_error(mean, f)['error'] == pytest.approx(0.0, abs=1e-12)
    worse = E.pair_ratio_error(mean + 0.2, f)
    better = E.pair_ratio_error(mean + 0.05, f)
    assert worse['error'] > better['error'] > 0 and worse['n_entries'] == 3
    # the glomeruli read can be kept to a list
    assert set(E.pair_ratios_flies(pop, glomeruli=['C']).glomerulus) == {'C'}


def test_pair_entries_model():
    pop = _pairs_pop(0.5)
    f = E.pair_ratios_flies(pop)
    V = pd.DataFrame({'2h': [4.0, 2.0, 0.0], '2h @ -6': [1.0, 1.0, 0.0], 'va': [0.0, 0.0, 0.0],
                      'va @ -4': [0.0, 0.0, 1.0]}, index=['A', 'B', 'C'])
    m = E.pair_entries_model(V, f)
    assert m[('2h', 'A')] == 0.25 and m[('2h', 'B')] == 0.5 and ('va', 'C') not in m.index    # no high response


def test_panel_ratio():
    pop = _pairs_pop(0.5)
    for t in pop.tables.values():
        for o in MEG:
            t[o] = 4.0
        for o in DIAG:
            t[o] = 1.0
    r = E.panel_ratio_flies(pop, DIAG, n_boot=50)
    assert r['mean'] == pytest.approx(0.25) and r['lo'] == pytest.approx(0.25) and r['hi'] == pytest.approx(0.25)
    V = pd.DataFrame({**{o: [2.0] for o in MEG}, **{o: [1.0] for o in DIAG}}, index=['A'])
    assert E.panel_ratio_model(V, DIAG) == pytest.approx(0.5)


# ---------------------------------------------------------------------------
# the PN stage alone and the settings

def test_setting_params():
    p = E.setting_params(E.FAMILY_SETTING)
    assert p['terms'] is None
    assert p['params']['pn_inhadd'] == pytest.approx(31.4088)
    assert p['params']['pn_inhsc'] == pytest.approx(368.6631, abs=1e-3)
    g = E.setting_params('a1000_g2.4')['params']
    assert g['pn_inhadd'] == 1000.0
    assert g['pn_inhsc'] == pytest.approx(2.4 * E.setting_params('a1000')['params']['pn_inhsc'])
    with pytest.raises(ValueError):
        E.setting_params('a999')


@pytest.mark.skipif(_shared('results', 'E135_antennal_lobe_dendrites', 'step1_fits.json') is None,
                    reason='E135 step-1 fits not on hand')
def test_setting_params_rungs():
    r1, r3 = E.setting_params('R1'), E.setting_params('R3')
    assert r1['terms'] is None and r1['params'] == r3['params']
    assert r1['params']['pn_inhadd'] == pytest.approx(3642.890, abs=1e-3)
    assert len(r3['terms']['gains']) == 28 and len(r3['terms']['laterals']) == 4


def _small_stage():
    from experiments import E135_antennal_lobe_dendrites as E135
    gl = ['A', 'B', 'C', 'D']
    delta = pd.DataFrame([[50.0, 0.0, 120.0], [10.0, 80.0, 0.0], [0.0, 30.0, 60.0], [5.0, 5.0, 5.0]],
                         index=gl, columns=['o1', 'o2 @ -6', 'o3'])
    return E135.PNStage(delta, pd.Series([8.0, 4.0, 12.0, 6.0], index=gl))


def test_stage_rates_half_second_is_e135_reading():
    st = _small_stage()
    p = E.setting_params('a100')
    pd.testing.assert_frame_equal(E.stage_rates(st, 'a100', E.HALF_SECOND), st.run(p['params']))


@pytest.mark.parametrize('pulse', [E.HALF_SECOND, E.FLIES_PULSE])
def test_stage_rates_odors_independent(pulse):
    """Part I's (1) rests on this: an odor's PN rates do not depend on the other odors run with it."""
    from experiments import E135_antennal_lobe_dendrites as E135
    st = _small_stage()
    U = E.stage_rates(st, 'a100', pulse, chunk=2)
    for o in st.odors:
        one = E135.PNStage(st.delta[[o]], pd.Series(st.spont, index=st.glomeruli), st.sp)
        np.testing.assert_allclose(E.stage_rates(one, 'a100', pulse)[o].to_numpy(), U[o].to_numpy(), atol=1e-9)


def test_stage_rates_flies_pulse_window():
    """At 3 s the simulation runs to 3.25 s, the window is 0 to 3 s, and a longer stimulus moves the reading."""
    st = _small_stage()
    sp = E.pulse_params(st.sp, E.FLIES_PULSE)
    assert sp.stim_end == 3.0 and sp.end == pytest.approx(3.25)
    assert E.pulse_params(st.sp, E.HALF_SECOND) is st.sp
    a = E.stage_rates(st, 'a100', E.HALF_SECOND)
    b = E.stage_rates(st, 'a100', E.FLIES_PULSE)
    assert a.shape == b.shape and not np.allclose(a.to_numpy(), b.to_numpy())


# ---------------------------------------------------------------------------
# the committed lock against the code

@pytest.mark.skipif(not (E.H.HERE / 'experiments' / 'E200_lock.json').exists(), reason='no lock')
def test_committed_lock_matches_code():
    lock = json.loads((E.H.HERE / 'experiments' / 'E200_lock.json').read_text())
    assert lock['status'] in (E.STATUS_DRAFT, E.STATUS_FINAL)
    assert lock['settings']['names'] == list(E.SETTING_NAMES)
    assert lock['readable'] == dict(half_max=E.READABLE_HALF_MAX, min_odors=E.READABLE_MIN_ODORS,
                                    min_flies=E.READABLE_MIN_FLIES, order_min=E.READABLE_ORDER_MIN)
    assert len(lock['inventory']['summary'][f'{E.DIAG}_both_stages']) == 24
    if lock['status'] == E.STATUS_DRAFT:
        assert lock['open_points']


def test_diag_deviations_planted(monkeypatch):
    """Open point 2's proposal (A): E147's 'repro' rule on the diagnostic rows (scaled as E147 scales megamat's)."""
    from experiments import E147_megamat_input_flies as A147
    gl = ['A', 'B']
    labs = ['2h @ -6', 'ms @ -3']
    F = dict(keys=['2023-01-01/1', '2023-01-02/1', '2023-01-03/2'], gloms=gl, fly_max=np.array([1.0, 2.0, 1.0]),
             avg_flymax=3.0, slope=2.0)
    vals = {0: 1.0, 1: 4.0, 2: 2.0}
    rows = []
    for i, k in enumerate(F['keys']):
        d, f = k.split('/')
        for r in range(3):
            rows.append(dict(date=d, fly_num=int(f), roi='A', panel='diagnostics', odor1='2h @ -6', repeat=r,
                             value=vals[i] + 0.1 * (r - 1)))
            if i < 2:
                rows.append(dict(date=d, fly_num=int(f), roi='B', panel='diagnostics', odor1='ms @ -3', repeat=r,
                                 value=1.0))
            rows.append(dict(date=d, fly_num=int(f), roi='A', panel='megamat', odor1='2h @ -3', repeat=r, value=9.0))
    monkeypatch.setattr(A147, 'reliabilities', lambda F_: np.array([0.5, 1.0]))
    D = E.diag_deviations(labs, df=pd.DataFrame(rows), F=F)
    assert D.shape == (3, 2, 2)
    scaled = np.array([1.0 / 1.0, 4.0 / 2.0, 2.0 / 1.0]) * 3.0 * 2.0          # trial means, scaled
    np.testing.assert_allclose(D[:, 0, 0], 0.5 * (scaled - scaled.mean()))
    # ms @ -3 at B: the third fly did not measure it (0), the others' scaled values differ by their fly_max
    sb = np.array([1.0 / 1.0, 1.0 / 2.0]) * 6.0
    np.testing.assert_allclose(D[:2, 1, 1], sb - sb.mean())
    assert D[2, 1, 1] == 0.0 and np.allclose(D.sum(axis=0), 0.0)
