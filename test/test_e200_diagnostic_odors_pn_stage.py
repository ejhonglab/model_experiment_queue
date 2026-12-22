"""Tests of experiments/E200_diagnostic_odors_pn_stage.py (E200, the antennal lobe's stage on the diagnostic odors at
the ORN terminals and the PN dendrites), on planted tables and records, with no read of the recordings' values: step
0's labels-only inventory and the rulings' label sets, the lock's guards (a draft refuses every read of a response
value), the recordings' path and its units, readability and step R (a response among the 28 shared, the ORN flies on
the stimuli all were given), the no-step yardstick with ORN flies that lack a stimulus, "nearer" with its near-tie and
its tie, the bar (the larger of the two SDs), the 28's reversal, the order test's gates and the outcome letters (the
(a) guard by 100, (d) against R1 and the family), the identity check, reading (iii)'s entries, model and error, step
2's ratio, the ms check, steps 1 and 2 end to end, the PN stage alone at both pulses (each odor independent of the
others) and the settings' parameters; where the shared directory is on hand, the committed lock against the code."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E200_diagnostic_odors_pn_stage as E

MEG = list(E.megamat_stimuli())
DIAG = ['2h @ -6', 't2h @ -6', 'ms @ -3', 'va @ -4', '3mtp @ -5', 'geos @ -5']
GLOMS = ['DA2', 'DL5', 'DM1', 'DM2', 'VA2', 'VM2']
APHE = 'aphe @ -4'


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


def test_label_sets_planted():
    """The rulings' lists from labels only: aphe @ -4's ORN flies, the stimuli every ORN fly was given, each stage's
    every-fly glomeruli within the model's, the common ones within the 28, and each half's every-fly glomeruli."""
    diag = DIAG + [APHE]
    meg_labels = [f'{o} @ -3' for o in MEG]

    def table(n, gloms, missing, seed):
        t = planted_table(n_flies=n, gloms=gloms, missing=missing, seed=seed)
        rows = [(E.DIAG, False, APHE, 'solvent', r) for r in range(3)]
        extra = pd.DataFrame(np.ones((3, t.shape[1])), index=pd.MultiIndex.from_tuples(rows, names=t.index.names),
                             columns=t.columns)
        return pd.concat([t, extra])

    tp = table(4, GLOMS, [], 0)
    to = table(5, GLOMS[1:] + ['VC2'], [(0, 'va @ -4'), (0, 'va'), (0, 'aa')], 1)
    # the ORN flies 2, 3 and 4 were not given aphe @ -4; the dendrite fly 3 lacks VM2 (its column all NaN)
    for fi in (2, 3, 4):
        to.loc[(E.DIAG, False, APHE), [c for c in to.columns if c[0] == pd.Timestamp(f'2023-06-{10 + fi}')]] = np.nan
    tp.loc[:, [c for c in tp.columns if c[0] == pd.Timestamp('2023-06-13') and c[2] == 'VM2']] = np.nan
    labs = {'pn_dendrite': E.labels_only('GH146', tp), 'orn': E.labels_only('pebbled', to)}
    halves = {'pn_dendrite': {'fit': ['2023-06-10/1', '2023-06-11/1'], 'held': ['2023-06-12/1', '2023-06-13/1']}}
    shared = GLOMS[:5] + ['VC2']
    model = GLOMS + ['VC2']
    out = E.label_sets(labs, halves, shared, model, diag, meg_labels)
    assert out['aphe4_orn_flies'] == ['2023-06-10/1', '2023-06-11/1']
    assert out['orn_every_fly_stimuli'][E.MEGAMAT] == [m for m in MEG if m not in ('va', 'aa')]
    assert out['orn_every_fly_stimuli'][E.DIAG] == [x for x in DIAG if x != 'va @ -4']
    assert out['every_fly']['pn_dendrite'] == sorted(GLOMS[:5]) and out['every_fly']['orn'] == sorted(GLOMS[1:5] + ['VC2'])
    assert out['every_fly_model']['orn'] == sorted(GLOMS[1:] + ['VC2'])      # VM2 is outside the 28
    assert out['common19'] == sorted(GLOMS[1:5])
    assert out['every_fly_halves']['pn_dendrite']['fit']['i'] == sorted(GLOMS)
    assert out['every_fly_halves']['pn_dendrite']['held']['ii'] == sorted(GLOMS[:5])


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


def test_responding_flies_within_28():
    """Ruling 5: a response counts only where one of the fly's glomeruli among the 28 shared is above 2.0; a glomerulus
    outside them (VA4 at the dendrites) is counted beside only."""
    t = planted_table(n_flies=7, respond={'2h @ -6': 10.0}, diag_sd=0.05, meg_sd=0.05, gloms=['VA4', 'DL5', 'DM1'])
    pop = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_OWN, DIAG, {'GH146': t, 'pebbled': t})
    # the planted response is on the first two glomeruli: VA4 and DL5; DL5 alone in the 28 still responds
    assert E.responding_flies(pop, DIAG, ['DL5', 'DM1'])['2h @ -6'] == 7
    t2 = planted_table(n_flies=7, respond={'2h @ -6': 10.0}, diag_sd=0.05, meg_sd=0.05, gloms=['VA4', 'VA4b', 'DM1'])
    pop2 = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_OWN, DIAG, {'GH146': t2, 'pebbled': t2})
    assert E.responding_flies(pop2, DIAG)['2h @ -6'] == 7                   # all the fly's glomeruli (beside)
    assert E.responding_flies(pop2, DIAG, ['DL5', 'DM1'])['2h @ -6'] == 0  # among the 28: none


def _step_r_lock(orn_lacking=('va @ -4', APHE)):
    """A planted lock's inventory summary for step R (labels only)."""
    meg = list(E.megamat_stimuli())
    return dict(sha256='L', inventory=dict(summary={
        f'{E.DIAG}_both_stages': DIAG, 'shared28': GLOMS,
        'every_fly': {'pn_dendrite': GLOMS, 'orn': GLOMS},
        'orn_every_fly_stimuli': {E.MEGAMAT: [m for m in meg if m not in ('va', 'aa')],
                                  E.DIAG: [x for x in DIAG if x not in orn_lacking]}}))



def test_step_r_record_planted():
    respond = {o: 6.0 + 2 * i for i, o in enumerate(DIAG)}
    respond.update({o: 2.0 + i for i, o in enumerate(MEG)})
    t = planted_table(n_flies=7, respond=respond, diag_sd=0.3, meg_sd=0.3, seed=1)
    # two ORN flies lack va @ -4 (and va, aa on megamat), as f0 and f1 do
    to = planted_table(n_flies=9, respond=respond, diag_sd=0.3, meg_sd=0.3, seed=2,
                       missing=[(0, 'va @ -4'), (1, 'va @ -4'), (0, 'va'), (1, 'va'), (0, 'aa'), (1, 'aa')])
    tables = {'GH146': t, 'pebbled': to}
    lock = _step_r_lock(orn_lacking=('va @ -4',))
    pops, odors = E.step_r_inputs(lock, tables)
    assert odors['orn']['i'] == [x for x in DIAG if x != 'va @ -4'] and len(odors['orn']['ii']) == 15 + 5
    assert odors['pn_dendrite']['i'] == DIAG and 'i_noaphe' in odors['pn_dendrite']
    fl = {st: list(pops[st]['i'].flies) for st in E.KINDS}
    halves = {st: {'fit': f[:len(f) // 2], 'held': f[len(f) // 2:]} for st, f in fl.items()}
    gl = {st: dict(shared28=GLOMS, every_fly=GLOMS) for st in E.KINDS}
    rec = E.step_r_record(pops, halves, odors, gl, n_boot=20)
    d = rec['pn_dendrite']['i']
    assert set(d['halves']) == {'fit->held', 'held->fit'}
    assert d['min_flies'] == E.READABLE_MIN_FLIES and rec['orn']['i']['min_flies'] == 7
    assert d['n_responding']['shared28'] == len(DIAG)
    assert set(d['responding']) == {'shared28', 'all', 'every_fly'}
    assert rec['orn']['i']['n_stimuli'] == len(DIAG) - 1
    # 6 planted stimuli are fewer than 12: not readable, outcome (z)
    assert not d['readable']['odors'] and rec['verdict']['outcome'] == 'z' and not rec['verdict']['step_r']


def test_half_to_half_one_number():
    """Ruling 4: in all flies' units the two directions of one half as the prediction for the other are one number."""
    t = planted_table(n_flies=7, respond={o: 2.5 + 0.3 * i for i, o in enumerate(DIAG)}, diag_sd=1.0, seed=5)
    pop = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_OWN, DIAG, {'GH146': t, 'pebbled': t})
    fl = list(pop.flies)
    hh = E.half_to_half(pop, {'fit': fl[:3], 'held': fl[3:]}, DIAG)
    a, b = hh['fit->held']['strength'], hh['held->fit']['strength']
    assert np.isfinite(a) and a == pytest.approx(b)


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
    passed = dict(i=0.9, ii=0.9)
    assert E.outcome_letters(dict(step_r=False), True, {})['letter'] == 'z'
    assert E.outcome_letters(ok, False, {})['letter'] == 'z'
    a = E.outcome_letters(ok, True, near(dict(fitted_vs_family='a'), dict(fitted_vs_family='a')), passed)
    assert a['letter'] == 'a' and a['by'] is None
    # (a) needs both readings
    assert E.outcome_letters(ok, True, near(dict(fitted_vs_family='a'), dict(fitted_vs_family='tie')),
                             passed)['letter'] == 'c'
    b = E.outcome_letters(ok, True, near({}, dict(family_vs_fitted='a')), passed)
    assert b['letter'] == 'b' and b['by'] == 'the family'
    b = E.outcome_letters(ok, True, near({}, dict(a100_vs_fitted='a')), passed)
    assert b['letter'] == 'b' and b['by'] == '100'
    c = E.outcome_letters(ok, True, near(dict(fitted_vs_family='near_tie'), dict(fitted_vs_family='near_tie')), passed)
    assert c['letter'] == 'c' and len(c['near_ties']) == 2
    assert E.outcome_letters(ok, True, near({}, {}), passed, ratio=dict(model=0.3, lo=0.3))['beside'] == []
    assert E.outcome_letters(ok, True, near({}, {}), passed, ratio=dict(model=0.2, lo=0.3))['beside'] == ['e']


def test_letters_a_guard_by_100():
    """(a) is not given where 100 is nearer than 1017 on reading (ii): the letter is (b), "by 100"."""
    ok = dict(step_r=True)
    n = dict(i=dict(fitted_vs_family='a'), ii=dict(fitted_vs_family='a', a100_vs_fitted='a'))
    r = E.outcome_letters(ok, True, n, dict(i=0.9, ii=0.9))
    assert r['letter'] == 'b' and r['by'] == '100' and 'by 100' in r['why']


def test_letters_order_test_gates():
    """Ruling 3: reading (ii) failing the order test gives (z) after step 1; reading (i) failing removes (a) and (d)
    but leaves (b)."""
    ok = dict(step_r=True)
    n = dict(i=dict(fitted_vs_family='a', R3_vs_R1='a', R3_vs_family='a'),
             ii=dict(fitted_vs_family='a'))
    r = E.outcome_letters(ok, True, n, dict(i=0.9, ii=0.79), ratio=dict(model=0.1, lo=0.3))
    assert r['letter'] == 'z' and 'by the order test, after step 1' in r['why']
    assert r['beside'] == []                                      # no (d) or (e) with (z)
    r = E.outcome_letters(ok, True, n, dict(i=0.5, ii=0.9))
    assert r['letter'] == 'c' and 'd' not in r['beside'] and r['order_passed'] == dict(i=False, ii=True)
    nb = dict(i=dict(), ii=dict(family_vs_fitted='a'))
    assert E.outcome_letters(ok, True, nb, dict(i=0.5, ii=0.9))['letter'] == 'b'
    assert E.outcome_letters(ok, True, nb, dict(i=0.9, ii=np.nan))['letter'] == 'z'
    # all passed: (a) and (d)
    r = E.outcome_letters(ok, True, n, dict(i=0.8, ii=0.8))
    assert r['letter'] == 'a' and r['beside'] == ['d']


def test_letters_d_needs_r1_and_family():
    """Ruling 12: (d) is R3 nearer than R1 and nearer than a31.4 on reading (i)."""
    ok, passed = dict(step_r=True), dict(i=0.9, ii=0.9)
    assert E.outcome_letters(ok, True, dict(i=dict(R3_vs_R1='a'), ii={}), passed)['beside'] == []
    assert E.outcome_letters(ok, True, dict(i=dict(R3_vs_family='a'), ii={}), passed)['beside'] == []
    assert E.outcome_letters(ok, True, dict(i=dict(R3_vs_R1='a', R3_vs_family='a'), ii={}), passed)['beside'] == ['d']
    # not on reading (ii)
    assert E.outcome_letters(ok, True, dict(i={}, ii=dict(R3_vs_R1='a', R3_vs_family='a')), passed)['beside'] == []
    # no (d) or (e) where step R or Part I gives (z)
    z = E.outcome_letters(dict(step_r=False), True, dict(i=dict(R3_vs_R1='a', R3_vs_family='a')), passed,
                          ratio=dict(model=0.0, lo=1.0))
    assert z['letter'] == 'z' and z['beside'] == []


def test_comparisons_name_the_entry_settings():
    assert E.COMPARISONS['fitted_vs_family'] == (E.FITTED_SETTING, E.FAMILY_SETTING)
    assert E.COMPARISONS['a100_vs_fitted'] == (E.TERM_100, E.FITTED_SETTING)
    assert E.COMPARISONS['R3_vs_family'] == ('R3', E.FAMILY_SETTING)
    assert E.COMPARISONS['R1_vs_family'] == ('R1', E.FAMILY_SETTING)
    assert E.COMPARISONS['R3_vs_fitted'] == ('R3', E.FITTED_SETTING)
    assert all(a in E.SETTING_NAMES and b in E.SETTING_NAMES for a, b in E.COMPARISONS.values())


def test_bar_is_the_larger_sd():
    """Ruling 2: the bar per half is the larger of the reading's SD over the model flies and megamat's alone."""
    assert E.bar_of(dict(fit=0.1, held=0.3), dict(fit=0.2, held=0.2)) == dict(fit=0.2, held=0.3)
    assert E.bar_of(dict(fit=np.nan, held=0.3), dict(fit=0.2, held=np.nan)) == dict(fit=0.2, held=0.3)
    assert np.isnan(E.bar_of(dict(fit=np.nan), dict(fit=np.nan))['fit'])
    # a comparison inside the reading's own spread but beyond megamat's is not told apart
    errs_a, errs_b = dict(fit=1.0, held=1.0), dict(fit=1.15, held=1.15)
    own = dict(fit=0.1, held=0.1)
    assert E.nearer(errs_a, errs_b, own) == 'a'
    assert E.nearer(errs_a, errs_b, E.bar_of(own, dict(fit=0.2, held=0.2))) == 'tie'
    assert E.bar_reading('ii_noaphe_28') == 'megamat_28' and E.bar_reading('i') == 'megamat'


def test_shared28_reversal_is_a_near_tie():
    """Ruling 6: a comparison the 28 reverse turns no letter; anything else keeps the reading of record's verdict."""
    assert E.with_shared28('a', 'b') == 'near_tie' and E.with_shared28('b', 'a') == 'near_tie'
    assert E.with_shared28('a', 'tie') == 'a' and E.with_shared28('a', 'near_tie') == 'a'
    assert E.with_shared28('tie', 'b') == 'tie' and E.with_shared28('a', None) == 'a'
    assert E.reading_of('shared28').glomeruli == 'shared28' and E.reading_of().glomeruli == 'every_fly'


def test_step1_readings():
    rd = E.step1_readings(DIAG + [APHE])
    assert {'i', 'ii', 'i_28', 'ii_28', 'i_noaphe', 'ii_noaphe', 'i_noaphe_28', 'ii_noaphe_28', 'i_megamat_unit',
            'ii_both_unit', 'megamat', 'megamat_28'} == set(rd)
    assert rd['i']['unit'] == E.UNIT_OWN and rd['ii']['unit'] == E.UNIT_MEGAMAT and rd['ii_both_unit']['unit'] == 'both'
    assert APHE in rd['i']['odors'] and APHE not in rd['i_noaphe']['odors'] and rd['i_noaphe']['unit'] == E.UNIT_OWN
    assert rd['ii']['odors'] == MEG + DIAG + [APHE] and rd['megamat']['odors'] == MEG
    assert rd['i_28']['glomeruli'] == 'shared28' and rd['i']['role'] == 'record' and rd['megamat']['role'] == 'bar'


def test_subset_stimuli_keeps_the_unit():
    """A reading without a stimulus keeps the reading's unit (the unit is set on the panel's stimuli first)."""
    t = planted_table(n_flies=3, diag_sd=1.0, meg_sd=1.0)
    tables = {'GH146': t, 'pebbled': t}
    full = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_OWN, DIAG, tables)
    sub = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_OWN, DIAG, tables, read=DIAG[:-1])
    assert list(sub.odors) == DIAG[:-1]
    for f in full.flies:
        pd.testing.assert_frame_equal(sub.tables[f], full.tables[f][DIAG[:-1]])
        assert set(sub.trials[f].columns.get_level_values(0)) == set(DIAG[:-1])
    with pytest.raises(KeyError):
        E.subset_stimuli(full, ['nope @ -1'])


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

def _pop(stage, tables, odors=None):
    from data_prep import stage_population_data as D
    odors = list(next(iter(tables.values())).columns) if odors is None else odors
    return D.Population(stage=stage, panel='x', cohort='wild_type', odors=tuple(odors), flies=tuple(tables),
                        tables=tables, criterion=2.0, units=D.UNITS_TRIAL, graded=True, trials=None,
                        has_trials=False, unit_kind='glomerulus', named_units=True, recording_site='', window={},
                        exclusions=[], files=[], notes=[])


def _pair_tables(n_flies, stage, lack_va=()):
    """Planted reading-(ii) tables: glomerulus A responds to 2h at both stages; B only at the dendrites; C in three
    dendrite flies only; D to va, which the flies in `lack_va` were not given at either concentration."""
    odors = ['2h', '2h @ -6', 'va', 'va @ -4', 'ms', 'ms @ -3']
    out = {}
    for i in range(n_flies):
        t = pd.DataFrame(0.0, index=['A', 'B', 'C', 'D'], columns=odors)
        t.loc['A', '2h'], t.loc['A', '2h @ -6'] = 10.0, 5.0
        t.loc['B', '2h'], t.loc['B', '2h @ -6'] = (10.0 if stage == 'pn_dendrite' else 1.0), 1.0
        t.loc['C', '2h'], t.loc['C', '2h @ -6'] = (3.0 if i < 3 else 1.0), 1.0
        t.loc['D', 'va'], t.loc['D', 'va @ -4'] = 10.0, 2.0
        t.loc[['A', 'D'], 'ms'], t.loc[['A', 'D'], 'ms @ -3'] = 4.0, (6.0 if stage == 'pn_dendrite' else 4.0)
        if i in lack_va:
            t[['va', 'va @ -4']] = np.nan
        out[f'{stage[0]}{i}'] = t
    if stage == 'pn_dendrite':
        out['p4'].loc['A', '2h'] = 1.5                       # this fly's own high is not above 2: not read
    return out


def test_pair_entries_both_stages():
    """Ruling 7: entries respond at both stages in the flies' mean, with 4 dendrite flies and 5 ORN flies reading them
    (a fly reads an entry where its own high value is above 2.0); ORN flies not given va are passed over."""
    pn = _pop('pn_dendrite', _pair_tables(5, 'pn_dendrite'))
    orn = _pop('orn', _pair_tables(7, 'orn', lack_va=(0, 1)))
    gl = ['A', 'B', 'C', 'D']
    pf = {'pn_dendrite': E.pair_flies(pn, gl), 'orn': E.pair_flies(orn, gl)}
    assert not pf['pn_dendrite'].set_index(['fly', 'odor', 'glomerulus']).loc[('p4', '2h', 'A'), 'read']
    assert len(pf['orn'][(pf['orn'].odor == 'va')]) == 4 * 5      # two ORN flies not given va
    ent = E.pair_entries(pf)
    E_ = set(ent.index[ent.entry])
    assert E_ == {('2h', 'A'), ('va', 'D')}                         # B: not at the ORN terminals; C: 3 dendrite flies
    assert ent.loc[('2h', 'A'), 'n_read_pn_dendrite'] == 4 and ent.loc[('va', 'D'), 'n_read_orn'] == 5
    assert ent.loc[('2h', 'A'), 'mean_ratio_pn_dendrite'] == pytest.approx(0.5)
    # five ORN flies are needed: with three lacking va, (va, D) is no entry
    orn3 = _pop('orn', _pair_tables(7, 'orn', lack_va=(0, 1, 2)))
    ent3 = E.pair_entries({'pn_dendrite': pf['pn_dendrite'], 'orn': E.pair_flies(orn3, gl)})
    assert set(ent3.index[ent3.entry]) == {('2h', 'A')}
    # each stage's own entries beside
    own = E.pair_entries({'pn_dendrite': pf['pn_dendrite']})
    assert set(own.index[own.entry]) == {('2h', 'A'), ('2h', 'B'), ('va', 'D')}


def test_pair_model_and_listing():
    """Ruling 7: a model entry whose high value after the curve is at or under 2.0 is left out and counted; fewer than
    8 entries give no error and are listed."""
    pn = _pop('pn_dendrite', _pair_tables(5, 'pn_dendrite'))
    orn = _pop('orn', _pair_tables(7, 'orn', lack_va=(0, 1)))
    gl = ['A', 'B', 'C', 'D']
    pr = E.pair_reading(pn, orn, dict(common19=gl, pn_every_fly=gl, orn_every_fly=gl))
    ent = pr['entries']
    V = pd.DataFrame({'2h': [4.0, 9.0, 9.0, 0.0], '2h @ -6': [1.0, 1.0, 1.0, 0.0], 'va': [0.0, 0.0, 0.0, 2.0],
                      'va @ -4': [0.0, 0.0, 0.0, 1.0]}, index=gl)
    pm = E.pair_model(V, list(ent.index[ent.entry]))
    assert pm['left_out'] == [('va', 'D')] and pm['ratio'][('2h', 'A')] == 0.25
    err = E.pair_error(pm['ratio'], ent, pr['flies']['pn_dendrite'])
    assert err['error'] is None and err['listed'] and err['n_entries'] == 2 and err['n_read'] == 1
    assert pr['yardstick']['error'] is None and pr['yardstick']['n_entries'] == 2
    lst = E.pair_listing(ent, {'m': pm['ratio']})
    assert [(r['odor'], r['glomerulus']) for r in lst] == [('2h', 'A'), ('va', 'D')]
    assert lst[0]['model']['m'] == 0.25 and np.isnan(lst[1]['model']['m'])


def test_pair_error_with_enough_entries():
    """Eight entries or more: the error in one-fly units (kcq.population_fit's `_one_fly_unit` over flies and
    entries), zero for the flies' mean ratios, larger the further the model is."""
    from kcq import population_fit as P
    rng = np.random.default_rng(0)
    gl = [f'G{k}' for k in range(10)]
    tabs = {}
    for i in range(5):
        t = pd.DataFrame(0.0, index=gl, columns=['2h', '2h @ -6'])
        t['2h'] = 10.0
        t['2h @ -6'] = 10.0 * (0.5 + 0.1 * rng.normal(size=len(gl)))
        tabs[f'p{i}'] = t
    pn = _pop('pn_dendrite', tabs)
    orn = _pop('orn', {f'o{i}': tabs[f'p{i % 5}'] for i in range(6)})
    pf = {'pn_dendrite': E.pair_flies(pn, gl), 'orn': E.pair_flies(orn, gl)}
    ent = E.pair_entries(pf)
    assert int(ent.entry.sum()) == 10
    mean = ent['mean_ratio_pn_dendrite']
    e0 = E.pair_error(mean, ent, pf['pn_dendrite'])
    assert e0['error'] == pytest.approx(0.0, abs=1e-12) and not e0['listed']
    W = pf['pn_dendrite'].pivot_table(index='fly', columns=['odor', 'glomerulus'], values='ratio')
    assert e0['one_fly'] == pytest.approx(P._one_fly_unit(W.to_numpy()))
    e1, e2 = E.pair_error(mean + 0.05, ent, pf['pn_dendrite']), E.pair_error(mean + 0.2, ent, pf['pn_dendrite'])
    assert e2['error'] > e1['error'] > 0
    assert e1['error'] == pytest.approx(0.05 / e0['one_fly'])
    # the model's left-out entries are not read, and the unit is on the entries it keeps (ruling 7: the same entries)
    part = (mean + 0.2).iloc[:9]
    e3 = E.pair_error(part, ent, pf['pn_dendrite'])
    W9 = W.reindex(columns=part.index)
    assert e3['n_read'] == 9 and e3['one_fly'] == pytest.approx(P._one_fly_unit(W9.to_numpy()))
    assert e3['error'] == pytest.approx(0.2 / e3['one_fly'])
    # fewer than 8 kept: no error, listed
    e4 = E.pair_error((mean + 0.2).iloc[:7], ent, pf['pn_dendrite'])
    assert e4['error'] is None and e4['listed'] and e4['n_entries'] == 10


def test_no_step_reads_the_stimuli_every_orn_fly_has():
    """Ruling 10 (the bug before step 1): `P.no_step_score` raises where an ORN fly lacks a stimulus of the reference;
    `no_step` takes the stimuli every ORN fly was given, and the ORN flies on the 28 shared (ruling 6), E134's way
    beside."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as P
    respond = {o: 2.5 + 0.3 * i for i, o in enumerate(DIAG)}
    tp = planted_table(n_flies=7, respond=respond, diag_sd=1.0, seed=3)
    to = planted_table(n_flies=9, respond=respond, diag_sd=1.0, seed=4, gloms=GLOMS + ['VC4'],
                       missing=[(0, 'va @ -4'), (1, 'va @ -4')])
    tables = {'GH146': tp, 'pebbled': to}
    pn = E.recorded_population('pn_dendrite', [E.DIAG], E.UNIT_OWN, DIAG, tables)
    orn = E.recorded_population('orn', [E.DIAG], E.UNIT_OWN, DIAG, tables)
    every = E.every_fly_stimuli(orn, DIAG)
    assert every == [x for x in DIAG if x != 'va @ -4']
    fu, _ = B.fly_side_read(orn)
    with pytest.raises(ValueError, match='lack'):
        P.no_step_score(fu, E.reference_of(pn, DIAG))
    with pytest.raises(ValueError, match='lack'):
        E.no_step(orn, pn, DIAG)
    half = list(pn.flies)[:3]
    r28 = E.no_step(orn, pn, every, half, glomeruli=GLOMS)
    r134 = E.no_step(orn, pn, every, half)
    assert np.isfinite(r28['strength']) and np.isfinite(r134['strength'])
    # the 28: the ORN flies' glomerulus outside them is dropped
    sub = E.restrict_units(orn, GLOMS)
    assert all('VC4' not in t.index for t in sub.tables.values()) and all('VC4' in t.index for t in orn.tables.values())
    assert all('VC4' not in t.index for t in sub.trials.values())


def test_ms_check_and_flag():
    pn = _pop('pn_dendrite', _pair_tables(5, 'pn_dendrite'))
    orn = _pop('orn', _pair_tables(7, 'orn'))
    a = E.ms_check(pn, ['A', 'B', 'D'], n_boot=50)
    b = E.ms_check(orn, ['A', 'B', 'D'], n_boot=50)
    # only A and D have megamat ms above 2.0
    assert a['mean'] == pytest.approx(1.5) and a['n_glomeruli']['p0'] == 2 and b['mean'] == pytest.approx(1.0)
    f = E.ms_flag(a, b)
    assert f['overlap'] is False and f['favours'] == ['b', 'e']
    assert E.ms_flag(b, a)['favours'] == ['a']
    assert E.ms_flag(a, dict(a, lo=1.0))['overlap'] is True
    assert E.ms_flag(a, dict(lo=np.nan, hi=np.nan))['overlap'] is None
    assert E.ms_check(pn, ['B'])['n_flies'] == 0


def test_panel_ratio():
    pop = _pop('pn_dendrite', _pair_tables(5, 'pn_dendrite'))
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
    summ = lock['inventory']['summary']
    assert len(summ[f'{E.DIAG}_both_stages']) == 24
    if lock['status'] == E.STATUS_DRAFT:
        assert lock['open_points']
        return
    # the final lock: the rulings in place of the open points, the rulings' lists, the code's constants
    assert lock['open_points'] == [] and len(lock['rulings']) == len(E.RULINGS) and lock['departures'] == E.DEPARTURES
    assert [r['id'] for r in lock['rulings']][:13] == list(range(1, 14))
    assert lock['definitions'] == E.DEFINITIONS and lock['outcomes_text'] == E.OUTCOMES_TEXT
    assert len(summ['aphe4_orn_flies']) == 2 and len(summ['common19']) == 19
    assert len(summ['orn_every_fly_stimuli'][E.MEGAMAT]) == 15 and len(summ['orn_every_fly_stimuli'][E.DIAG]) == 22
    assert all(len(summ['every_fly'][st]) == 22 for st in E.KINDS) and len(summ['every_fly_model']['orn']) == 29
    assert summ['every_fly']['pn_dendrite'] == summ['every_fly_model']['pn_dendrite']
    assert set(summ['every_fly_halves']['pn_dendrite']) == {'fit', 'held'}
    c = lock['constants']
    assert c['pair_min_flies'] == E.PAIR_MIN_FLIES and c['pair_min_entries'] == E.PAIR_MIN_ENTRIES
    assert c['comparisons'] == {k: list(v) for k, v in E.COMPARISONS.items()} and c['criterion'] == E.CRITERION
    assert '19:57' in lock['reads_before_lock'][0]['when']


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


def test_step1_record_planted():
    """Steps 1 and 2 end to end on planted flies and PN tables (one pulse, one seed, five settings, four model flies):
    every reading is read, the bar is at least the reading's own spread, settings with the same table are not told
    apart, and the no-step yardstick reads with two ORN flies lacking va (megamat and @ -4)."""
    rng = np.random.default_rng(7)
    respond = {o: 2.0 + 0.3 * i for i, o in enumerate(DIAG)}             # near the criterion, so that the flies
    respond.update({o: 2.0 + 0.15 * i for i, o in enumerate(MEG)})     # differ in their response rates
    tp = planted_table(n_flies=7, respond=respond, diag_sd=1.0, meg_sd=1.0, seed=11)
    to = planted_table(n_flies=9, respond=respond, diag_sd=1.0, meg_sd=1.0, seed=12,
                       missing=[(0, 'va @ -4'), (1, 'va @ -4'), (0, 'va'), (1, 'va'), (0, 'aa'), (1, 'aa')])
    tables = {'GH146': tp, 'pebbled': to}
    diag = DIAG
    readings = E.step1_readings(diag)
    pn, orn = E.step1_populations(readings, diag, tables)
    fl = list(pn['i'].flies)
    halves = {'fit': fl[:3], 'held': fl[3:]}
    gl = dict(shared28=GLOMS, pn_every_fly=GLOMS, orn_every_fly=GLOMS, common19=GLOMS)
    every_orn = [x for x in diag if x != 'va @ -4']
    orn_stim = dict(i=every_orn, ii=[m for m in MEG if m not in ('va', 'aa')] + every_orn)
    E.check_label_sets(pn['ii'], orn['ii'], gl, orn_stim, diag)
    cols = MEG + diag
    mk = lambda s: pd.DataFrame(np.abs(rng.normal(20.0, s, (len(GLOMS), len(cols)))), index=GLOMS, columns=cols)
    base = mk(8.0)
    tabs = {E.FAMILY_SETTING: mk(8.0), E.FITTED_SETTING: base, E.TERM_100: base.copy(), 'R1': mk(8.0)}
    tabs['R3'] = tabs['R1'].copy()
    flies_t = {f'f{i}': base + np.abs(rng.normal(0.0, 2.0, base.shape)) for i in range(4)}
    rec = E.step1_record({E.HALF_SECOND: tabs}, {E.HALF_SECOND: flies_t}, pn, orn, halves, readings, diag, [0],
                         dict(step_r=True), gl, orn_stim, n_boot=20)
    d = rec['pulses'][E.HALF_SECOND]
    assert set(d['errors']) == set(readings) and set(d['errors']['i'][E.FITTED_SETTING]) == {'fit', 'held', 'all'}
    for rd, b in d['bar'].items():
        for h in ('fit', 'held'):
            assert b[h] >= d['spread'][rd][h] - 1e-12 and b[h] >= d['spread'][E.bar_reading(rd)][h] - 1e-12
    for rd in ('i', 'ii', 'i_noaphe', 'ii_noaphe'):
        assert d['near'][rd]['a100_vs_fitted'] == 'tie' and d['near'][rd]['R3_vs_R1'] == 'tie'
    assert d['letters']['letter'] in ('a', 'b', 'c', 'z') and 'd' not in d['letters']['beside']
    assert np.isfinite(rec['no_step']['ii']['shared28']['held']['strength'])
    assert set(rec['no_step']) == {'i', 'ii'} and set(rec['no_step']['i']) == {'shared28', 'e134'}
    assert set(d['ratios'][E.FITTED_SETTING]) >= {'after_curve', 'raw_hz', 'noaphe', 'common19'}
    assert d['e']['model'] == d['ratios'][E.FITTED_SETTING]['after_curve']
    assert rec['ms_check']['flag']['overlap'] in (True, False, None)
    assert set(d['iii']) == set(tabs)
    # step 2 and the score from the record as step 1 writes it
    E._write_json(E.out_dir() / 'step1.json', rec)
    s2 = E.part_step2()
    assert set(s2['pulses'][E.HALF_SECOND]['d']['i']['near']) == {'R3_vs_R1', 'R3_vs_family', 'R1_vs_family',
                                                                  'R3_vs_fitted'}
    sc = E.part_score()
    assert sc['outcome']['letter'] == d['letters']['letter'] and sc['outcome']['letter_3s'] is None
    from experiments import E202_pulse_stage_fit as E202
    assert E202.letter_in(json.loads((E.out_dir() / 'score.json').read_text())) == (True, d['letters']['letter'])
    tab = pd.read_csv(E.out_dir() / 'score_table.csv')
    assert set(tab.setting) >= set(tabs) and (tab.bar >= 0).all()
