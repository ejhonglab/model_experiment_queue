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


def test_variant_rows():
    """The archive's rows: a setting's parameters over the family's, the model flies at the family's setting, the
    pulse in seconds; a name with no pulse or no setting refused."""
    fam = dict(pn_inhsc=368.6631, pn_inhadd=31.4088, ln_inhsc=500.0, ln_inhadd=200.0, pn_tanhsc=5.3395)
    df = E.variant_rows(['a3141_g6_flies', 'a31.4_half_second', 'fly_f3_flies', 'flyB_f0_half_second'], fam)
    r = df.set_index('tag')
    assert list(r.index) == ['a3141_g6_flies', 'a31.4_half_second', 'fly_f3_flies', 'flyB_f0_half_second']
    assert r.loc['a3141_g6_flies', 'setting'] == 'a3141_g6' and r.loc['a3141_g6_flies', 'pulse'] == 3.0
    assert r.loc['a3141_g6_flies', 'pn_inhadd'] == 3141.0
    assert r.loc['a3141_g6_flies', 'pn_inhsc'] == pytest.approx(E.setting_params('a3141_g6')['params']['pn_inhsc'])
    assert r.loc['a3141_g6_flies', 'ln_inhsc'] == 500.0 and r.loc['a3141_g6_flies', 'pn_tanhsc'] == 5.3395
    assert r.loc['a31.4_half_second', 'pulse'] == 0.5 and r.loc['a31.4_half_second', 'pn_terms'] == ''
    assert (r.loc['fly_f3_flies', 'kind'], r.loc['fly_f3_flies', 'fly'], r.loc['fly_f3_flies', 'setting']) == \
        ('fly', 'f3', E.FAMILY_SETTING)
    assert r.loc['flyB_f0_half_second', 'kind'] == 'fly_b' and 'input (B)' in r.loc['flyB_f0_half_second', 'input']
    for bad in ('a31.4', 'a999_flies'):
        with pytest.raises(ValueError):
            E.variant_rows([bad], fam)


@pytest.mark.skipif(_shared('results', 'E135_antennal_lobe_dendrites', 'step1_fits.json') is None,
                    reason='E135 step-1 fits not on hand')
def test_variant_rows_rungs():
    fam = dict(pn_inhsc=368.6631, pn_inhadd=31.4088, ln_inhsc=500.0, ln_inhadd=200.0, pn_tanhsc=5.3395)
    r = E.variant_rows(['R1_half_second', 'R3_flies'], fam).set_index('tag')
    assert r.loc['R1_half_second', 'ln_inhsc'] == pytest.approx(E.setting_params('R1')['params']['ln_inhsc'])
    assert r.loc['R1_half_second', 'pn_terms'] == ''
    t = json.loads(r.loc['R3_flies', 'pn_terms'])
    assert len(t['gains']) == 28 and len(t['laterals']) == 4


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
    if E.A1_KEY in lock:
        a1 = dict(lock[E.A1_KEY])
        w = a1.pop('writing')
        assert a1 == E.AMENDMENT_A1 and list(lock)[-1] == E.A1_KEY
        assert w['previous_lock_sha256'] == '3141b56822cce4c9b4d4a0bf98d10bdcf58c0534e0e047c40b6c0395612d61b7'
        assert w['queue_dirty'] is False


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


@pytest.mark.parametrize('a1', [False, True])
def test_step1_record_planted(a1):
    """Steps 1 and 2 end to end on planted flies and PN tables (one pulse, one seed, five settings, four model flies):
    every reading is read, the bar is at least the reading's own spread, settings with the same table are not told
    apart, and the no-step yardstick reads with two ORN flies lacking va (megamat and @ -4); under amendment a1 every
    letter, step 2's and the score's records and the score's table carry a1's marking."""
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
    mk = E.a1_marking(dict(amendment='a1', passed_as_locked=False)) if a1 else None
    rec = E.step1_record({E.HALF_SECOND: tabs}, {E.HALF_SECOND: flies_t}, pn, orn, halves, readings, diag, [0],
                         dict(step_r=True), gl, orn_stim, n_boot=20, marking=mk)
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
    mark = ' under amendment a1' if a1 else ''
    for lt in (d['letters'], d['letters_noaphe']):
        assert lt['text'] == f"({lt['letter']})" + (f" by {lt['by']}" if lt['by'] else '') + mark
        assert ('amendment' in lt) == a1 and lt['beside_text'] == [f'({x}){mark}' for x in lt['beside']]
    assert sc['outcome']['text'] == d['letters']['text']
    if a1:
        assert rec['amendment'] == 'a1' and rec['as_locked'] == E.A1_AS_LOCKED and d['letters']['as_locked'] == \
            E.A1_AS_LOCKED
        assert s2['amendment'] == sc['amendment'] == sc['outcome']['amendment'] == 'a1'
        assert sc['outcome']['as_locked'] == E.A1_AS_LOCKED and sc['outcome']['as_locked_words'] == \
            E.A1_AS_LOCKED_WORDS
        assert (tab.amendment == 'a1').all() and (tab.as_locked_letter == 'z').all()
    else:
        assert 'amendment' not in rec and 'amendment' not in sc['outcome'] and 'amendment' not in tab.columns


# ---------------------------------------------------------------------------
# lock amendment a1: Part I's check (0) at the ORN terminals (notes/E200_part_i_ruling_planner.md, section 2)

def test_a1_record_is_the_notes_word_for_word():
    a1 = E.AMENDMENT_A1
    assert list(a1) == ['id', 'provenance', 'applied', 'note', 'amends', 'in_view', 'written', 'sequence', 'values',
                        'tolerance', 'text', 'verdict_as_locked', 'verdict', 'reason', 'no_new_rule',
                        'if_values_differ', 'if_it_fails', 'marking', 'may_not']
    assert a1['id'] == E.A1_ID == 'a1' and a1['applied'] == 'by hal 2026-12-21 21:51, as returned'
    assert a1['provenance'] == '(ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 21:43)'
    assert a1['note'] == dict(path=E.A1_NOTE, sha256=E.A1_NOTE_SHA256)
    assert a1['sequence']['the ruling'] == 'planner spawned 2026-12-21 21:43; returned 2026-12-21 21:50'
    assert a1['sequence']['this lock final'].endswith('3141b56822cce4c9b4d4a0bf98d10bdcf58c0534e0e047c40b6c0395612d61b7')
    assert a1['text'] == E.A1_TEXT and a1['verdict_as_locked']['letter'] == E.A1_AS_LOCKED['letter'] == 'z'
    assert a1['tolerance']['orn'] == dict(trials_dff=1e-6, trials_all_matched=True, entries_relative=1e-5,
                                          relative_floor_sd=1.0)
    assert E.A1_AS_LOCKED_WORDS in a1['marking'] and E.A1_MARK in a1['marking']
    assert not any(s in E.A1_RECORD_TEXT for s in ('<TIME>', '<sha256', '<the lock'))
    # the lock's tolerances as locked are unchanged
    assert E.IDENTITY_RECORDINGS_TOL == {'pn_dendrite': 1e-9, 'orn': 1e-5}
    note = _shared(*E.A1_NOTE.split('/'))
    if note is not None:
        import hashlib
        text = note.read_text()
        assert hashlib.sha256(note.read_bytes()).hexdigest() == E.A1_NOTE_SHA256
        quoted = [s[2:] for s in text.splitlines() if s.startswith('> Part I, check (0)')]
        assert quoted == [E.A1_TEXT]
        blk = text.split('```json\n', 1)[1].split('\n```', 1)[0]
        for a, b in E.A1_FILLS:
            assert blk.count(a) == 1
            blk = blk.replace(a, b)
        assert blk == E.A1_RECORD_TEXT


def _gl_pop(stage, vals, flies=('f1', 'f2')):
    """A population of glomeruli A, B (and C) x odors x, y, the same table `vals` in every fly of `flies`."""
    v = np.asarray(vals, dtype=float)
    return _pop(stage, {f: pd.DataFrame(v.copy(), index=['A', 'B', 'C'][:len(v)], columns=['x', 'y']) for f in flies})


GOOD_TRIALS = dict(n_matched=12, n_olfdb=12, n_al=12, max_abs_diff=2e-7, passed=True, tol=1e-6, all_matched=True,
                   ok=True)


def _a1_identity(monkeypatch, mine_orn, rec_orn, trials=GOOD_TRIALS, pn_off=0.0, a1=E.AMENDMENT_A1):
    pn, pn_rec = _gl_pop('pn_dendrite', [[1.0, 2.0], [3.0, 4.0]]), _gl_pop('pn_dendrite', [[1.0, 2.0 + pn_off],
                                                                                          [3.0, 4.0]])
    mine = {'pn_dendrite': pn, 'orn': mine_orn}
    monkeypatch.setattr(E, 'recorded_population', lambda st, *a, **k: mine[st])
    return E.recordings_identity(a1=a1, records={'pn_dendrite': pn_rec, 'orn': rec_orn}, trials=trials)


def test_a1_entries_relative_with_its_floor(monkeypatch):
    rec = _gl_pop('orn', [[25.0, 0.5], [3.0, -1.0]])
    # an entry of 25 SD off by a relative 2e-6: passes under a1, not as locked
    r = _a1_identity(monkeypatch, _gl_pop('orn', [[25.0 * (1 + 2e-6), 0.5], [3.0, -1.0]]), rec)
    o = r['orn']
    assert o['max_abs_diff'] == pytest.approx(5e-5) and o['at_record'] == 25.0
    assert o['max_rel_diff'] == pytest.approx(2e-6) and o['ok'] and not o['ok_as_locked']
    assert o['tol_as_locked'] == 1e-5 and o['rel_tol'] == 1e-5 and o['trials'] == GOOD_TRIALS
    assert r['passed'] and r['passed_as_locked'] is False and r['pn_dendrite']['ok']
    # as locked (no a1): the same tables fail
    r0 = _a1_identity(monkeypatch, _gl_pop('orn', [[25.0 * (1 + 2e-6), 0.5], [3.0, -1.0]]), rec, a1=None)
    assert not r0['passed'] and 'passed_as_locked' not in r0 and set(r0['orn']) == {'max_abs_diff', 'missing', 'tol',
                                                                                     'ok'}
    # an entry of 0.5 SD off by 2e-5: the floor of 1 SD holds it to 2e-5, beyond 1e-5
    r = _a1_identity(monkeypatch, _gl_pop('orn', [[25.0, 0.5 + 2e-5], [3.0, -1.0]]), rec)
    assert r['orn']['max_rel_diff'] == pytest.approx(2e-5) and not r['orn']['ok'] and not r['passed']
    # within the floor: 0.5 SD off by 8e-6 passes (relative to 0.5 it would be 1.6e-5)
    assert _a1_identity(monkeypatch, _gl_pop('orn', [[25.0, 0.5 + 8e-6], [3.0, -1.0]]), rec)['orn']['ok']


def test_a1_errors_of_the_path_fail(monkeypatch):
    rec = _gl_pop('orn', [[25.0, 0.5], [3.0, -1.0]])
    # two glomeruli of a fly exchanged
    sw = _gl_pop('orn', [[25.0, 0.5], [3.0, -1.0]])
    sw.tables['f2'].index = ['B', 'A']
    r = _a1_identity(monkeypatch, sw, rec)
    assert not r['orn']['ok'] and r['orn']['max_rel_diff'] > 0.1 and not r['passed']
    # a fly missing
    r = _a1_identity(monkeypatch, _gl_pop('orn', [[25.0, 0.5], [3.0, -1.0]], flies=('f1',)), rec)
    assert r['orn']['missing'] == ['f2'] and not r['orn']['ok'] and not r['passed']
    # an entry missing
    r = _a1_identity(monkeypatch, _gl_pop('orn', [[25.0, np.nan], [3.0, -1.0]]), rec)
    assert r['orn']['missing'] == ['f1: entries differ', 'f2: entries differ'] and not r['passed']
    # the trials failing, or not all matched
    for bad in (dict(GOOD_TRIALS, max_abs_diff=2e-6, passed=False, ok=False),
                dict(GOOD_TRIALS, n_matched=11, n_olfdb=11, all_matched=False, ok=False)):
        r = _a1_identity(monkeypatch, _gl_pop('orn', [[25.0, 0.5], [3.0, -1.0]]), rec, trials=bad)
        assert not r['orn']['ok'] and not r['passed'] and r['orn']['ok_as_locked']
    # the dendrites stay absolute at 1e-9: 2e-9 fails, under a1 too
    r = _a1_identity(monkeypatch, _gl_pop('orn', [[25.0, 0.5], [3.0, -1.0]]), rec, pn_off=2e-9)
    assert r['orn']['ok'] and not r['pn_dendrite']['ok'] and r['pn_dendrite']['tol'] == 1e-9 and not r['passed']
    assert r['passed_as_locked'] is False


def _trial_files(monkeypatch, tmp_path, off=0.0, drop=None):
    """Planted olfdb dataset 1 rows (megamat and one diagnostic) and pebbled megamat trials for
    `D.check_orn_megamat_vs_pebbled`; `off` added to one pebbled trial, `drop` 'olfdb' / 'al' leaves one trial out."""
    from data_prep import stage_population_data as D
    rows = [dict(date='2023-04-26', fly_num=f, roi=g, panel='megamat', odor1=f'{o} @ -3', odor2='solvent', repeat=r,
                 value=round(0.1 * f + 0.01 * r + (0.3 if g == 'DL5' else 0.0), 6))
            for f in (1, 2) for g in ('DA2', 'DL5') for o in ('2h', 'ms') for r in range(3)]
    a = pd.DataFrame(rows)
    b = pd.DataFrame(dict(fly=[f'2023-04-26/{f}' for f in a.fly_num], unit=a.roi.astype(str),
                          odor=a.odor1.str.split(' @ ').str[0], repeat=a.repeat, value=a.value.astype(float)))
    b.loc[3, 'value'] += off
    if drop == 'olfdb':
        a = a.iloc[1:]
    if drop == 'al':
        b = b.iloc[1:]
    a = pd.concat([a, pd.DataFrame([dict(rows[0], panel='diagnostics', odor1='2h @ -6')])], ignore_index=True)
    p = tmp_path / 'ds1_long.csv'
    a.to_csv(p, index=False)
    monkeypatch.setattr(D, 'olfdb_path', lambda ds: p)
    monkeypatch.setattr(D, 'al_trials_long', lambda kind: b.reset_index(drop=True))


def test_a1_trials_check_of_record(monkeypatch, tmp_path):
    tol = E.AMENDMENT_A1['tolerance']['orn']['trials_dff']
    _trial_files(monkeypatch, tmp_path, off=2e-7)
    r = E.orn_trials_check(tol)
    assert r['ok'] and r['all_matched'] and r['n_matched'] == r['n_olfdb'] == r['n_al'] == 24 and r['tol'] == 1e-6
    assert r['max_abs_diff'] == pytest.approx(2e-7, abs=1e-12)
    _trial_files(monkeypatch, tmp_path, off=2e-6)               # a trial off by 2e-6 dF/F
    r = E.orn_trials_check(tol)
    assert not r['ok'] and not r['passed'] and r['all_matched']
    for side in ('olfdb', 'al'):                                 # a trial unmatched on either side
        _trial_files(monkeypatch, tmp_path, drop=side)
        r = E.orn_trials_check(tol)
        assert r['passed'] and not r['all_matched'] and not r['ok'] and r['n_matched'] == 23


def _identity_rec(orn_abs=4.55e-5, rate=0.0, ok_rel=True, others=True):
    return dict(
        recordings=dict(pn_dendrite=dict(max_abs_diff=0.0, missing=[], tol=1e-9, ok=True),
                        orn=dict(max_abs_diff=orn_abs, missing=[], tol_as_locked=1e-5, ok_as_locked=orn_abs <= 1e-5,
                                 max_rel_diff=1.95e-6, rel_tol=1e-5, ok=ok_rel),
                        passed=ok_rel, passed_as_locked=orn_abs <= 1e-5),
        rates=dict(max_abs_diff={'a31.4/half_second': rate}, tol=1e-9, passed=True),
        e135=dict(rows=dict(point=dict(value=0.998, record=0.998, diff=0.0, ok=True)), tol=1e-9, passed=True),
        record=dict(rows=dict(x=dict(value=1.0118, record=1.012, diff=0.0002, ok=others)), tol=0.0005, passed=others),
        passed=None, stage_identity=dict(max_abs_diff=dict(pn=1e-13), tol=1e-9, ok=True), lock_sha256='NEW',
        time='t', host='h', queue_commit='c', queue_dirty=False)


def _as_locked_rec():
    r = _identity_rec()
    o = r['recordings']['orn']
    r['recordings']['orn'] = dict(max_abs_diff=o['max_abs_diff'], missing=[], tol=1e-5, ok=False)
    for k in ('passed_as_locked',):
        r['recordings'].pop(k)
    r['recordings']['passed'] = False
    return dict(r, passed=False, lock_sha256='OLD', time='2026-12-21 21:41', sha256='S')


def test_a1_identity_verdict():
    al = _as_locked_rec()
    v = E.identity_verdict(_identity_rec(), E.AMENDMENT_A1, al)
    assert v['passed'] is True and v['passed_as_locked'] is False and v['amendment'] == 'a1'
    assert v['if_values_differ']['differ'] == [] and v['if_values_differ']['n_compared'] >= 10
    assert v['as_locked'] == dict(file=E.IDENTITY_AS_LOCKED, sha256='S', time='2026-12-21 21:41', lock_sha256='OLD',
                                  passed=False)
    # an as-locked number differs by more than 1e-9: Part I waits for planning
    v = E.identity_verdict(_identity_rec(rate=2e-9), E.AMENDMENT_A1, al)
    assert v['passed'] is None and 'planning' in v['waits']
    assert v['if_values_differ']['differ'] == [dict(path='rates.max_abs_diff.a31.4/half_second', as_locked=0.0,
                                                    now=2e-9)]
    assert E.identity_verdict(_identity_rec(orn_abs=4.56e-5), E.AMENDMENT_A1, al)['passed'] is None
    # within 1e-9 it does not wait
    assert E.identity_verdict(_identity_rec(rate=5e-10), E.AMENDMENT_A1, al)['passed'] is True
    # a failure under a1, on any check, is (z)
    assert E.identity_verdict(_identity_rec(ok_rel=False), E.AMENDMENT_A1, al)['passed'] is False
    assert E.identity_verdict(_identity_rec(others=False), E.AMENDMENT_A1, al)['passed'] is False
    # a number of the record as locked missing from the new record
    al2 = dict(al, extra=dict(n=1.0))
    assert E.identity_verdict(_identity_rec(), E.AMENDMENT_A1, al2)['if_values_differ']['differ'] == [
        dict(path='extra.n', as_locked=1.0, now=None)]
    with pytest.raises(ValueError):
        E.identity_verdict(_identity_rec(), E.AMENDMENT_A1, None)


def test_a1_keeps_the_record_as_locked():
    lock = {E.A1_KEY: dict(writing=dict(previous_lock_sha256='OLD'))}
    f = E.out_dir() / 'identity.json'
    with pytest.raises(PermissionError, match='no record'):
        E.keep_as_locked(lock)
    f.write_text(json.dumps(dict(passed=False, lock_sha256='OTHER')) + '\n')
    with pytest.raises(PermissionError, match='not made under the lock before a1'):
        E.keep_as_locked(lock)
    data = json.dumps(dict(passed=False, lock_sha256='OLD', x=4.554823903291094e-05), indent=1) + '\n'
    f.write_text(data)
    kept = E.keep_as_locked(lock)
    assert (E.out_dir() / E.IDENTITY_AS_LOCKED).read_text() == data and kept['x'] == 4.554823903291094e-05
    # never overwritten: Part I made again rewrites identity.json, the kept record stays
    f.write_text(json.dumps(dict(passed=True, lock_sha256='NEW')) + '\n')
    assert E.keep_as_locked(lock)['sha256'] == kept['sha256']
    assert (E.out_dir() / E.IDENTITY_AS_LOCKED).read_text() == data


def test_a1_require_identity():
    lock = dict(sha256='NEW', **{E.A1_KEY: {}})
    f = E.out_dir() / 'identity.json'

    def put(**k):
        f.write_text(json.dumps(k) + '\n')
    put(passed=False, lock_sha256='OLD', time='2026-12-21 21:41')             # the 21:41 record
    with pytest.raises(PermissionError, match='Part I failed'):
        E.require_identity(lock)
    put(passed=True, lock_sha256='OLD')                                        # under the earlier lock
    with pytest.raises(PermissionError, match='under the lock OLD'):
        E.require_identity(lock)
    put(passed=None, waits='planning: x', lock_sha256='NEW', amendment='a1', passed_as_locked=False)
    with pytest.raises(PermissionError, match='waits for planning'):
        E.require_identity(lock)
    put(passed=True, lock_sha256='NEW', passed_as_locked=False)                # not as locked, not under a1
    with pytest.raises(PermissionError, match='not under amendment a1'):
        E.require_identity(lock)
    put(passed=True, lock_sha256='NEW', passed_as_locked=False, amendment='a1')
    with pytest.raises(PermissionError, match='not under amendment a1'):
        E.require_identity(dict(sha256='NEW'))                                 # the lock without a1
    rec = E.require_identity(lock)
    assert E.a1_marking(rec) == dict(amendment='a1', as_locked=E.A1_AS_LOCKED)
    put(passed=True, lock_sha256='NEW')                                        # passed as locked: no marking
    assert E.a1_marking(E.require_identity(lock)) is None


def test_a1_amended_lock_keeps_every_entry(monkeypatch):
    import hashlib
    old = json.dumps(dict(experiment='E200', status=E.STATUS_FINAL, definitions={'order': 'Spearman\'s ρ'},
                          identity=dict(recordings_tol=dict(E.IDENTITY_RECORDINGS_TOL)), x=[1.5, None]),
                     indent=1) + '\n'
    E.LOCK_COPY.write_text(old)
    E.lock_path().write_text('{}\n')
    with pytest.raises(RuntimeError, match='not amended'):
        E.write_amendment(E.AMENDMENT_A1)
    E.lock_path().write_text(old)
    rec = E.write_amendment(E.AMENDMENT_A1)
    new = E.LOCK_COPY.read_text()
    assert E.lock_path().read_text() == new and new.startswith(old.rstrip()[:-1].rstrip())
    a, b = json.loads(old), json.loads(new)
    assert list(b) == list(a) + [E.A1_KEY] and all(json.dumps(a[k]) == json.dumps(b[k]) for k in a)
    w = dict(b[E.A1_KEY]).pop('writing')
    assert {k: v for k, v in b[E.A1_KEY].items() if k != 'writing'} == E.AMENDMENT_A1 and rec == b
    assert w['previous_lock_sha256'] == hashlib.sha256(old.encode()).hexdigest() and w['host'] and w['time']
    with pytest.raises(RuntimeError, match='already'):
        E.write_amendment(E.AMENDMENT_A1)
    monkeypatch.setattr(E, 'require_lock', lambda **k: dict(b, sha256='x'))
    with pytest.raises(RuntimeError, match='already'):
        E.part_amend_a1()
    assert E.LOCK_COPY.read_text() == new


def test_a1_letters_carry_the_marking():
    mk = E.a1_marking(dict(amendment='a1', passed_as_locked=False))
    near = {'i': {'fitted_vs_family': 'a', 'R3_vs_R1': 'a', 'R3_vs_family': 'a'},
            'ii': {'fitted_vs_family': 'a', 'a100_vs_fitted': 'a'}}
    lt = E.outcome_letters(dict(step_r=True), True, near, dict(i=0.9, ii=0.9), dict(model=0.5, lo=0.8), marking=mk)
    assert lt['letter'] == 'b' and lt['by'] == '100' and lt['beside'] == ['d', 'e']
    assert lt['text'] == '(b) by 100 under amendment a1'
    assert lt['beside_text'] == ['(d) under amendment a1', '(e) under amendment a1']
    assert lt['amendment'] == 'a1' and lt['as_locked'] == dict(letter='z', why=E.A1_AS_LOCKED['why'])
    assert lt['as_locked']['why'] == ('Part I failed on check (0) at the ORN terminals: 4.55e-5 trial-noise SD against '
                                      '1e-5')
    z = E.outcome_letters(dict(step_r=True), True, near, dict(i=0.9, ii=0.5), marking=mk)
    assert z['letter'] == 'z' and z['text'] == '(z) under amendment a1'
    plain = E.outcome_letters(dict(step_r=True), True, near, dict(i=0.9, ii=0.9), dict(model=0.5, lo=0.8))
    assert plain['text'] == '(b) by 100' and plain['beside_text'] == ['(d)', '(e)'] and 'amendment' not in plain
    assert E.a1_marking(dict(passed=True)) is None
