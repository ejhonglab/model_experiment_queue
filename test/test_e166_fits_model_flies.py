"""Tests of experiments/E166_fits_model_flies.py (the megamat fits made again read on model flies) on planted values: the
points and tags (X never read), a planted paired fall with its standard error, a fall under the control's 0.040 that
does not stand, the near-ties and the cost, the outcomes' order, a zero-deviation input fly equal to the lab's input,
a read's row, run and provenance on a planted model, the identity's comparison, the score's assembly on planted model
flies, and the reads and the score refusing without the committed rulings. No model is built or run."""
import json
import types

import numpy as np
import pandas as pd
import pytest

from experiments import E147_megamat_input_flies as M
from experiments import E147_reads as E147R
from experiments import E166_fits_model_flies as E
from kcq import harness as H
from kcq import stage_readings as R

from test_e136_stage_population_fit import _out_and_built

COMMITS = dict(queue_commit='q', queue_dirty=False, pyolfsysm_commit='p', pyolfsysm_dirty=False)
P = dict(fixed_thr=40.0, wAPLKC_scale=0.2, wKCAPL_scale=1e-4, wAPLPN_scale=0.4, wPNAPL_scale=1e-3, wKCKC_scale=26.0)


def planted_changes(m, a_f, b_w, wirings=E.T_WIRINGS):
    """Paired changes -m + a_f + b_w on the wirings x the nine input flies (index (wiring, fly), column 'change')."""
    idx = pd.MultiIndex.from_product([list(wirings), list(E.FLY_LABELS)], names=['wiring', 'fly'])
    v = [-m + a_f[E.FLY_LABELS.index(f)] + b_w[list(wirings).index(w)] for w, f in idx]
    return pd.DataFrame({'change': v}, index=idx)


def test_points_and_tags():
    pts = E.planned_points()
    assert len(pts) == 72 and len({E.point_tag(*p) for p in pts}) == 72
    assert {(f, w) for f, _, w in pts[:36]} == {('F', w) for w in E.T_WIRINGS}
    assert {(f, w) for f, _, w in pts[36:]} == {('W', w) for w in E.S_WIRINGS}
    assert [fl for _, fl, _ in pts[:9]] == list(E.FLY_LABELS) and len({w for _, _, w in pts[:9]}) == 1
    assert E.planned_points(reverse=True) == pts[::-1]
    assert E.planned_points(('W',), ['real', 'T']) == [('W', f, 'real') for f in E.FLY_LABELS]
    assert E.parse_tag('F_megamat_f3_P4') == ('F', 'f3', 'P4')
    for bad in (('X', 'f0', 'P3'), ('F', 'f0', 'real'), ('W', 'f0', 'P3'), ('F', 'f9', 'P3')):
        with pytest.raises(ValueError):
            E.point_tag(*bad)
    with pytest.raises(ValueError, match='not read'):
        E.get_fit('X')
    assert E.FITS['F'].read_half == 'a' and E.FITS['F'].e136_half == 'fit'
    assert E.FITS['W'].read_half == 'b' and E.FITS['W'].e136_half == 'held'


def test_paired_fall_and_its_standard_error():
    """A planted fall of 0.08 with an input-fly term and a wiring term returns, its standard error the larger of the
    two (SD of the per-fly means over 3, SD of the per-wiring means over 2)."""
    a_f = np.array([0.03, -0.02, 0.05, -0.04, 0.0, 0.01, -0.03, 0.02, -0.02])
    a_f = a_f - a_f.mean()
    b_w = np.array([0.004, -0.002, 0.001, -0.003])
    r = E.paired_fall(planted_changes(0.08, a_f, b_w))
    assert r['n'] == 36 and r['n_flies'] == 9 and r['n_wirings'] == 4
    assert r['fall'] == pytest.approx(0.08 - b_w.mean(), abs=1e-12)
    assert r['se_over_input_flies'] == pytest.approx(np.std(a_f, ddof=1) / 3.0)
    assert r['se_over_wirings'] == pytest.approx(np.std(b_w, ddof=1) / 2.0)
    assert r['se'] == pytest.approx(max(r['se_over_input_flies'], r['se_over_wirings']))
    assert r['per_fly']['f2'] == pytest.approx(-0.08 + a_f[2] + b_w.mean())
    assert r['n_model_flies_falling'] == 36 and r['stands']
    # the same as E147's rule (`a1_fall`)
    a1 = M.a1_fall(planted_changes(0.08, a_f, b_w))
    for k in ('fall', 'se', 'se_over_input_flies', 'se_over_wirings', 'n_model_flies_falling', 'stands'):
        assert r[k] == pytest.approx(a1[k]) if isinstance(r[k], float) else r[k] == a1[k]
    # the wirings' term larger: it sets the standard error
    big_w = np.array([0.05, -0.05, 0.04, -0.04])
    r2 = E.paired_fall(planted_changes(0.08, a_f * 0.1, big_w))
    assert r2['se'] == pytest.approx(r2['se_over_wirings']) and r2['se_over_wirings'] > r2['se_over_input_flies']


def test_fall_under_the_control_does_not_stand():
    rng = np.random.default_rng(3)
    tiny = 1e-4 * rng.standard_normal(9)
    zero_w = np.zeros(4)
    under = E.paired_fall(planted_changes(0.035, tiny, zero_w))
    assert under['se'] < 1e-3 and under['fall'] > 2 * under['se'] and not under['stands']   # under 0.040 only
    assert E.readings(under, under)['stands'] is False
    over = E.paired_fall(planted_changes(0.045, tiny, zero_w))
    assert over['stands'] and not E.paired_fall(planted_changes(0.045, tiny, zero_w), control=0.050)['stands']
    noisy = E.paired_fall(planted_changes(0.045, np.linspace(-0.2, 0.2, 9), zero_w))
    assert not noisy['stands'] and noisy['fall'] > E.CONTROL_FALL                            # under two SEs only
    assert E.stands(0.0401, 0.001) and not E.stands(0.0399, 0.001) and E.stands(None, 0.1) is None


def test_readings_near_ties_and_cost():
    r = E.readings(dict(fall=0.045, se=0.005), dict(fall=0.045, se=0.005))
    assert r['stands'] and r['near_tie'] and 'four-factor' in r['near_tie_why'][0]
    r = E.readings(dict(fall=0.07, se=0.01), dict(fall=0.03, se=0.01))
    assert r['stands'] and r['stands_all_flies'] is False and r['near_tie']
    r = E.readings(dict(fall=0.07, se=0.01), dict(fall=0.07, se=0.01))
    assert r['stands'] and r['stands_all_flies'] and r['near_tie'] is False and r['near_tie_why'] == []
    r = E.readings(dict(fall=0.03, se=0.001))
    assert r['stands'] is False and r['near_tie'] is None
    ch = planted_changes(-0.05, np.linspace(-0.01, 0.01, 9), np.zeros(4))          # a rise of 0.05
    c = E.cost_reading(ch, 0.017)
    assert c['rise'] == pytest.approx(0.05) and c['stands'] and c['n_model_flies_rising'] == 36
    assert not E.cost_reading(ch, 0.052)['stands']                                 # within the spread
    assert not E.cost_reading(planted_changes(-0.05, np.linspace(-0.5, 0.5, 9), np.zeros(4)), 0.017)['stands']


def test_outcomes_in_order():
    o = E.outcomes(dict(F=dict(stands=True, stopped=True, stopped_why='x'), W=dict(stands=False, stopped=False)))
    assert o['letter'] == 'z' and o['stopped'] == ['F'] and o['beside'] == {'W': False}
    assert E.outcomes(dict(F=dict(stands=True), W=dict(stands=False)))['letter'] == 'c'
    assert E.outcomes(dict(F=dict(stands=False), W=dict(stands=False)))['letter'] == 'c'
    assert E.outcomes(dict(F=dict(stands=False), W=dict(stands=True)))['letter'] == 'b'
    assert E.outcomes(dict(F=dict(stands=True), W=dict(stands=True)))['letter'] == 'a'
    assert E.outcomes(dict(F=dict(stands=None), W=dict(stands=True)))['letter'] is None


def test_prediction_on_planted_numbers():
    nums = dict(a1_model_flies=dict(fall=0.0821, se=0.0182),
                cells=dict(A1=dict(fall=0.1150), F=dict(fall=0.0472), W=dict(fall=0.1063)))
    p = E.prediction(nums)
    assert p['a1_ratio'] == pytest.approx(0.0821 / 0.1150)
    assert p['fits']['F']['fall'] == pytest.approx(0.0472 * 0.0821 / 0.1150) and not p['fits']['F']['stands']
    assert p['fits']['W']['stands'] and p['fits']['W']['near_tie'] is False and p['outcome'] == 'b'


def test_zero_deviation_input_fly_is_the_lab_input():
    z = E.input_of('zero')
    lab = M.lab_input('megamat')
    assert z.index.equals(lab.index) and z.columns.equals(lab.columns)
    assert np.array_equal(z.to_numpy(dtype=float), lab.to_numpy(dtype=float))
    assert E.input_of('f0', 'zero').equals(z)


def test_fit_points_are_e145s():
    """F's and W's points as E145 stored them agree with the entry's values to its digits, and E136's normalization
    of them is E145's stored pn_kws."""
    for f in E.READ_FITS:
        pt = E.fit_point(f)
        assert pt['differs_from_entry'] == [], (f, pt['entry_check'])
        for k, v in pt['pn_kws_stored'].items():
            assert pt['pn_kws'][k] == pytest.approx(v, rel=1e-12)
        assert set(pt['e145_reads']) == set(E.FITS[f].read_wirings) and all(pt['e145_reads'].values())
    assert E.fit_point('F')['classed_z']['aplpn'] == 0.0


@pytest.fixture
def planted(monkeypatch, tmp_path):
    """E166's folders under tmp_path, the host 'hal', the E134 lock, the commits and the provenance planted;
    `E.simulate` replaced by a planted model fly that records its calls."""
    from experiments import E134_population_baseline as B
    res, loc, arch = tmp_path / 'res', tmp_path / 'loc', tmp_path / 'arch'
    monkeypatch.setattr(E, 'DIRS', dict(results=res, local=loc, archive=arch))
    for mod in (E, E147R, B):
        monkeypatch.setattr(mod, '_host', lambda: 'hal')
    monkeypatch.setattr(R, 'require_lock', lambda: {})
    monkeypatch.setattr(E, 'commits', lambda: dict(COMMITS))
    monkeypatch.setattr(H, 'model_provenance', lambda orn_deltas=None: {'planted': True})
    calls = []

    def sim(fit, wiring, orn, lock134, z=None, label='E166', miss=0):
        calls.append((fit, wiring))
        out, built = _out_and_built()
        built.info = {'model': 'C2'}
        n_on, n_off = E.n_responses(out['on']['responses']), E.n_responses(out['off']['responses'])
        hold = dict(thr_factor=0.9, apl_factor=1.1, at_bound_thr=False, at_bound_apl=False, n_sims=7, history=[])
        return dict(out=out, built=built, params=dict(P), params_off=dict(P, wAPLKC_scale=0.0, wAPLPN_scale=0.0),
                    hold=hold, kws=dict(pn_inhadd=1632.6, pn_inhsc=468.5), targets=(n_off, n_on + miss, 0.2, 0.1),
                    z=dict(aplpn=0.0, kckc=0.93, inhadd=3.95, inhsc=-0.34), p_start=dict(P))
    monkeypatch.setattr(E, 'simulate', sim)
    lock = dict(sha256='abc', points=dict(F=dict(e145_reads=dict(P4=dict(tag='F_A1_megamat_P4', fixed_thr=50.0,
                                                                            wAPLKC_scale=0.25)))))
    return types.SimpleNamespace(res=res, loc=loc, arch=arch, calls=calls, sim=sim, lock=lock)


def _orn():
    _, built = _out_and_built()
    return built.orn


def test_read_one_row_run_and_provenance(planted):
    tag = E.point_tag('F', 'f3', 'P4')
    dirs = E.run_dirs('F', 'P4', 'f3')
    row = E.read_one(tag, 'F', 'f3', 'P4', _orn, 'hal', planted.res, dirs, planted.lock)
    assert row['held'] and row['held_exact'] and row['fit'] == 'F' and row['read_half'] == 'a'
    assert row['thr_vs_own'] == pytest.approx(40.0 / 50.0) and row['apl_vs_own'] == pytest.approx(0.2 / 0.25)
    assert row['own_source'] == 'F_A1_megamat_P4' and row['lock_sha256'] == 'abc' and row['queue_commit'] == 'q'
    assert row['pn_inhadd'] == 1632.6 and row['z_kckc'] == 0.93 and row['off_wAPLKC_scale'] == 0.0
    assert list(E.reads_table().tag) == [tag]
    for d in dirs:
        run = R.load_step3_run(tag, dirs=[d])
        assert (run.info['fit'], run.info['fly'], run.info['wiring'], run.info['lock_sha256']) == ('F', 'f3', 'P4', 'abc')
        assert run.info['input_sha256'] == row['input_sha256']
    prov = json.loads((planted.res / 'provenance_reads_hal.json').read_text())
    assert set(prov['points']) == {tag} and prov['points'][tag]['model'] == {'planted': True}
    n = len(planted.calls)
    assert E.read_one(tag, 'F', 'f3', 'P4', _orn, 'hal', planted.res, dirs, planted.lock, done={tag}) is None
    assert E147R.claim(E.point_tag('F', 'f4', 'P4'), 'hal-2', planted.res)
    assert E.read_one(E.point_tag('F', 'f4', 'P4'), 'F', 'f4', 'P4', _orn, 'hal', planted.res, dirs,
                      planted.lock) is None
    assert len(planted.calls) == n


def test_unheld_read_is_kept_and_a_failed_read_releases_its_claim(planted, monkeypatch):
    monkeypatch.setattr(E, 'simulate', lambda *a, **k: planted.sim(*a, miss=50, **k))
    tag = E.point_tag('W', 'f0', 'real')
    row = E.read_one(tag, 'W', 'f0', 'real', _orn, 'hal', planted.res, E.run_dirs('W', 'real', 'f0'), planted.lock)
    assert not row['held'] and np.isnan(row['thr_vs_own'])
    assert E.lock_reads(dict(sha256='abc')).held.tolist() == [False]

    def boom(*a, **k):
        raise RuntimeError('planted failure')
    monkeypatch.setattr(E, 'simulate', boom)
    with pytest.raises(RuntimeError, match='planted failure'):
        E.read_one(E.point_tag('W', 'f1', 'real'), 'W', 'f1', 'real', _orn, 'hal', planted.res,
                   E.run_dirs('W', 'real', 'f1'), planted.lock)
    assert not (planted.res / 'claims' / E.point_tag('W', 'f1', 'real')).exists()


def test_identity_compare_on_planted_runs(planted, monkeypatch):
    out, built = _out_and_built()
    ref_dir, run_dir = planted.loc / 'ref', planted.loc / 'run'
    info = dict(model='C2', wiring='P3', panel='megamat', reading='read', params=dict(P), params_off=dict(P))
    R.save_step3_run('ref', out, built.meta, built.orn, dict(info, tag='ref'), [ref_dir])
    R.save_step3_run('t', out, built.meta, built.orn, dict(info, tag='t'), [run_dir])
    monkeypatch.setattr(E, 'e145_read', lambda fit, wiring: R.load_step3_run('ref', dirs=[ref_dir]))
    r = E.identity_compare('F', 'P3', 't', [run_dir])
    assert r['exact'] and r['n_frames'] > 0 and all(v == 0 for v in r['counts'].values())
    out2 = {c: dict(v) for c, v in out.items()}
    sc = out2['off']['spike_counts'].copy()
    sc.iloc[0, 0] += 1.0
    out2['off']['spike_counts'] = sc
    R.save_step3_run('u', out2, built.meta, built.orn, dict(info, tag='u'), [run_dir])
    r = E.identity_compare('F', 'P3', 'u', [run_dir])
    assert not r['exact'] and r['counts']['off/spike_counts'] == 1


def test_identity_records_and_gate(planted):
    E._record('hal', '1a', dict(exact=True))
    with pytest.raises(RuntimeError, match='not yet recorded'):
        E.require_identity()
    for k in ('1b/F', '1b/W', '2'):
        E._record('hal', k, dict(exact=True))
    E.require_identity()
    with pytest.raises(RuntimeError, match='3/F/P3'):
        E.require_identity('F', 'P3')
    E._record('hal-2', '3/F/P3', dict(exact=False))
    E._record('hal', '3/F/P3', dict(exact=True))
    with pytest.raises(RuntimeError, match='fails'):                    # one lane's failure stays a failure
        E.require_identity('F', 'P3')


def _values(m, wirings, noise=0.0, seed=0):
    """Planted per-model-fly values of every quantity: the family at 1.0 (+ planted noise), shifted by -m."""
    rng = np.random.default_rng(seed)
    idx = pd.MultiIndex.from_product([list(wirings), list(E.FLY_LABELS)], names=['wiring', 'fly'])
    return {q: pd.Series(1.0 - m + noise * rng.standard_normal(len(idx)), index=idx) for q in E.QUANTITIES}


def _score_planted(monkeypatch, fit_m=0.07, noise=0.001, cost_rise=0.14, bad_tags=()):
    """`score_fit`'s inputs planted: the reads saved, their inputs their twins' except `bad_tags`, E147's family rows,
    and `model_fly_values` returning planted values (the fit's falling by `fit_m`); records the family runs read."""
    fit = E.FITS['F']
    seen = {}
    monkeypatch.setattr(E, 'saved', lambda tag: True)
    monkeypatch.setattr(E, 'e147_runs', lambda setting, wirings: {E.family_tag(f, w): (w, f, None)
                                                                  for w in wirings for f in E.FLY_LABELS})
    monkeypatch.setattr(E, 'pair_inputs', lambda rows: (
        [dict(tag=t, twin='x', why='beyond INPUT_ATOL', max_abs_diff=1e-6) for t in rows.tag if t in bad_tags],
        dict(n_bitwise=int((~rows.tag.isin(bad_tags)).sum()), n_within_atol=0, max_abs_diff=0.0,
             n_bad=int(rows.tag.isin(bad_tags).sum()))))
    fam_rows = pd.DataFrame([dict(wiring=w, fly=f, host='disco', n_on=2694, n_off=5939, held_exact=f != 'f0',
                                  thr_factor=1.0, apl_factor=1.0) for w in fit.read_wirings for f in E.FLY_LABELS])
    monkeypatch.setattr(E, 'family_rows', lambda wirings: fam_rows.set_index(['wiring', 'fly']))
    fit_vals = _values(fit_m, fit.read_wirings, noise, seed=1)
    fit_vals['kc_claw'] = fit_vals['kc_claw'] + cost_rise
    fam_vals = _values(0.0, fit.read_wirings)

    def mfv(runs, halves):
        keys = [(w, f) for w, f, _ in runs.values()]
        is_fam = all(str(t).startswith('family_') for t in runs)
        if is_fam:
            seen['family'] = keys
        src = fam_vals if is_fam else fit_vals
        vals = {q: v.loc[keys] for q, v in src.items()}
        pop = {st: dict(strength=0.9, all=1.0) for st in E.LOSS_STAGES}
        pop['stage'] = dict(strength=0.9 if is_fam else 0.85)
        return {h: dict(values=vals, population=pop, sides={}) for h in halves}
    monkeypatch.setattr(E, 'model_fly_values', mfv)
    lock = dict(sha256='abc', stored=dict(cost=dict(F=dict(spread=0.0167, entry_spread=0.017)),
                                          control_fall_stored=0.04029272444686488,
                                          control_fall_4_stored=0.05002434755854923),
                prediction=dict(fits=dict(F={})))
    rows = pd.DataFrame([dict(tag=E.point_tag('F', f, w), fit='F', fly=f, wiring=w, held=True, held_exact=True)
                         for w in fit.read_wirings for f in E.FLY_LABELS])
    return rows, lock, seen


def test_score_fit_on_planted_model_flies(planted, monkeypatch):
    """The score's assembly: a fit whose planted values fall by 0.07 against the family on every quantity stands;
    its cost (a quantity planted to rise) stands; an unheld model fly is left out and counted, the family's population
    is read over the fit's held pairs and the fall over the input flies held on all four wirings goes beside; more
    than half unheld stops the fit (the rulings' edits 5 and 6)."""
    rows, lock, seen = _score_planted(monkeypatch)
    rows.loc[0, 'held'] = False                                                    # P3 f0
    s = E.score_fit('F', rows, lock)
    assert s['n_unheld'] == 1 and s['n_used'] == 35 and not s['stopped'] and not s['e147_no_class']
    assert s['complete'] and not s['population_no_reading'] and s['all_flies_half'] == 'b'
    assert s['fall'] == pytest.approx(0.07, abs=2e-3) and s['stands'] and s['near_tie'] is False
    assert s['stands_stored'] and s['above_control_4_stored']
    det = s['readings_detail']['read_half']
    assert det['falls']['stage']['n'] == 35 and det['cost']['stands'] and det['cost']['quantity'] == 'kc_claw'
    assert det['cost']['stands_rounded'] and det['family_population_pairs'] == 35
    assert det['population_fall']['stage']['strength'] == pytest.approx(0.05)
    assert len(seen['family']) == 35 and ('P3', 'f0') not in seen['family']
    assert s['balanced']['flies'] == list(E.FLY_LABELS[1:]) and s['balanced']['read_half']['n'] == 32
    assert s['balanced']['stands'] and not s['balanced']['stands_differs']
    assert s['holds_exact'] == dict(fit=36, fit_of=36, family=32, family_of=36)
    assert s['lost_flies'] == dict(not_above_control=[], at_or_above_zero=[])
    assert set(s['model_flies'].reading) == {'read_half', 'all'} and len(s['model_flies']) == 2 * 35 * len(E.QUANTITIES)
    rows['held'] = [i >= 5 for i in range(36)]                                     # 5 of 36 unheld
    s = E.score_fit('F', rows, lock)
    assert s['population_no_reading'] and not s['stopped'] and s['readings_detail']['all']['population_no_reading']
    rows['held'] = [i >= 19 for i in range(36)]                                    # 19 of 36 unheld
    s = E.score_fit('F', rows, lock)
    assert s['stopped'] and '19 of 36' in s['stopped_why'] and s['e147_no_class']


def test_score_fit_leaves_out_pairs_whose_inputs_differ(planted, monkeypatch):
    """The rulings' edit 3: a pair whose inputs differ is left out of every value and listed."""
    bad = E.point_tag('F', 'f4', 'M2')
    rows, lock, seen = _score_planted(monkeypatch, bad_tags=(bad,))
    s = E.score_fit('F', rows, lock)
    assert s['n_bad_inputs'] == 1 and s['n_used'] == 35 and [b['tag'] for b in s['bad_inputs']] == [bad]
    assert ('M2', 'f4') not in seen['family'] and s['readings_detail']['read_half']['falls']['stage']['n'] == 35
    assert E.score_outcome({'F': dict(s, complete=True), 'W': dict(stands=True, complete=True)})['why'] == \
        'inputs differ'


def test_readings_under_the_stored_controls(planted, monkeypatch):
    """The rulings' edit 5: a fall of 0.0402 with a tiny standard error stands under the entry's 0.040 and not under
    the stored 0.0403, and (g) names it; a cost rise of 0.0168 stands under the stored spread 0.0167 and not under the
    entry's 0.017."""
    rows, lock, _ = _score_planted(monkeypatch, fit_m=0.0402, noise=1e-6, cost_rise=0.0402 + 0.0168)
    s = E.score_fit('F', rows, lock)
    assert s['stands'] and s['stands_stored'] is False and s['near_tie']
    c = s['readings_detail']['read_half']['cost']
    assert c['stands'] and not c['stands_rounded']
    s['readings_detail_summary'] = {n: dict(cost=d['cost']) for n, d in s['readings_detail'].items()}
    d = E.differs_under_stored('F', s)
    assert any("'the fall stands'" in x for x in d) and any('cost stands' in x for x in d)
    assert not any('four-factor' in x for x in d)


def test_score_outcome_letter_once_provisional_and_c_word():
    """The rulings' edits 4, 6 and 8: no letter while a fit that is not stopped lacks reads or any pair's inputs
    differ; provisional beyond four unheld; (z) for every fit on an identity outside the fits'; (z) stopping F alone
    with W's fall not standing says what (c) asks is done."""
    full = dict(complete=True, stopped=False, n_bad_inputs=0)
    oc = E.score_outcome(dict(F=dict(full, stands=False), W=dict(full, stands=True)))
    assert oc['letter'] == 'b' and 'provisional' not in oc
    oc = E.score_outcome(dict(F=dict(full, stands=False, complete=False), W=dict(full, stands=True)))
    assert oc['letter'] is None and oc['why'] == 'reads incomplete' and oc['incomplete'] == ['F']
    assert oc['as_read']['letter'] == 'b'
    oc = E.score_outcome(dict(F=dict(full, stopped=True, stopped_why='x', complete=False), W=dict(full, stands=False)))
    assert oc['letter'] == 'z' and oc['c_word'] and oc['beside'] == {'W': False}
    oc = E.score_outcome(dict(F=dict(full, stands=True), W=dict(full, stands=True, population_no_reading=True)))
    assert oc['letter'] == 'a' and oc['provisional']
    oc = E.score_outcome(dict(F=dict(full, stands=True), W=dict(full, stands=True)), identities_bad=['2'])
    assert oc['letter'] == 'z' and oc['stopped'] == ['F', 'W']
    assert 'c_word' not in E.outcomes(dict(F=dict(stopped=True), W=dict(stands=True)))
    assert 'c_word' not in E.outcomes(dict(F=dict(stopped=True), W=dict(stopped=True)))


def test_lost_flies_and_a1s():
    """The rulings' edit 7: (f) lists the input flies whose mean change is at or above minus 0.040, those at or above
    zero marked; A1's f2 and f3 (falls 0.007 and 0.004) are listed."""
    per_fly = dict(f0=-0.09, f1=-0.041, f2=-0.007, f3=-0.004, f4=0.0, f5=0.02, f6=-0.04)
    r = E.lost_flies(per_fly)
    assert r == dict(not_above_control=['f2', 'f3', 'f4', 'f5', 'f6'], at_or_above_zero=['f4', 'f5'])
    assert E.a1_lost_flies() == dict(not_above_control=['f2', 'f3'], at_or_above_zero=[])


def test_pair_inputs_on_saved_inputs(planted, monkeypatch, tmp_path):
    """The rulings' edit 3: each read's saved input against its family twin's: the same hash, or every entry within
    1e-9 Hz; beyond it, or not saved, the pair fails."""
    orn = _orn().astype(float)
    fam_dir = tmp_path / 'fam'
    fam_dir.mkdir()
    monkeypatch.setattr(E, 'e147_dirs', lambda tag: [fam_dir])
    rows = []
    for i, (fly, shift) in enumerate((('f0', 0.0), ('f1', 1e-12), ('f2', 1e-6), ('f3', None))):
        tag = E.point_tag('F', fly, 'P3')
        rows.append(dict(tag=tag, fit='F', fly=fly, wiring='P3'))
        orn.to_parquet(fam_dir / f'{E.family_tag(fly, "P3")}_orn.parquet')
        if shift is not None:
            d = E.run_dirs('F', 'P3', fly)[0]
            x = orn.copy()
            x.iloc[0, 0] += shift
            x.to_parquet(d / f'{tag}_orn.parquet')
    bad, check = E.pair_inputs(pd.DataFrame(rows))
    assert check['n_bitwise'] == 1 and check['n_within_atol'] == 1 and check['n_bad'] == 2
    assert 0 < check['max_abs_diff'] <= 1e-9
    assert [(b['tag'][-5:], b['why']) for b in bad] == [('f2_P3', 'beyond INPUT_ATOL'), ('f3_P3', 'input not saved')]


def test_realism_rows_carry_the_family_twin():
    """The rulings' edit 9: score_realism.csv's rows carry the read's host and the family twin's host, counts,
    exactness and hold factors."""
    rows = pd.DataFrame([dict(tag='F_megamat_f0_P3', fit='F', wiring='P3', fly='f0', host='hal', held=True, n_on=2694,
                              n_off=5939, target_on=2694, target_off=5939, held_exact=True)])
    fam = pd.DataFrame([dict(wiring='P3', fly='f0', host='disco', n_on=2694, n_off=5941, held_exact=False,
                             thr_factor=0.98, apl_factor=1.02)]).set_index(['wiring', 'fly'])
    r = E.realism_rows(rows, fam).iloc[0]
    assert r['host'] == 'hal' and r['family_host'] == 'disco' and r['family_n_off'] == 5941
    assert not r['family_held_exact'] and r['family_apl_factor'] == 1.02 and r['flies_rate'] == E.FLIES_RATE
    assert 'family_thr_factor' in E.realism_rows(rows.iloc[:0]).columns


def test_reads_and_score_refuse_without_the_rulings(planted, monkeypatch, tmp_path):
    monkeypatch.setattr(E, 'RULINGS_COPY', tmp_path / 'E166_rulings.json')
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(sha256='abc', files={}))
    with pytest.raises(PermissionError, match='no rulings record'):
        E.require_rulings()
    with pytest.raises(PermissionError, match='no rulings record'):
        E.part_score()
    with pytest.raises(PermissionError, match='no rulings record'):
        E.part_read('hal')
    monkeypatch.setattr(E, 'RULINGS', None)
    with pytest.raises(PermissionError, match='no rulings yet'):
        E.write_rulings()


def test_rulings_record_round_trip(planted, monkeypatch, tmp_path):
    lock_copy = tmp_path / 'E166_lock.json'
    lock_copy.write_text('{"x": 1}\n')
    monkeypatch.setattr(E, 'LOCK_COPY', lock_copy)
    monkeypatch.setattr(E, 'RULINGS_COPY', tmp_path / 'E166_rulings.json')
    monkeypatch.setattr(E, 'RULINGS', {'1': 'accepted as locked'})
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(sha256=E.sha256_file(lock_copy)))
    E.write_rulings()
    rec = E.require_rulings(check_git=False)
    assert rec['rulings'] == {'1': 'accepted as locked'} and len(rec['sha256']) == 64
    monkeypatch.setattr(E, 'RULINGS', {'1': 'changed'})
    with pytest.raises(ValueError, match='differ'):
        E.require_rulings(check_git=False)


def test_part_read_writes_the_rulings_sha256(planted, monkeypatch):
    """The rulings' edit 2: a lane's reads carry the committed rulings record's sha256 at the top level of
    provenance_reads_<lane>.json; an identity read (no rulings) does not."""
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(planted.lock, files={}))
    monkeypatch.setattr(E, 'require_rulings', lambda check_git=True: dict(sha256='r' * 64))
    monkeypatch.setattr(E, 'check_files', lambda lock: None)
    monkeypatch.setattr(E, 'require_identity', lambda fit=None, wiring=None: {})
    monkeypatch.setattr(E, 'identity_records', lambda: {'3/F/P3': dict(exact=True)})
    monkeypatch.setattr(E147R, 'input_checks', lambda panel: {})
    monkeypatch.setattr(E, 'input_of', lambda fly, variant=None: _orn())
    s = E.part_read('hal', fits=('F',), wirings=['P3'], max_reads=2, archive=False)
    assert s['made_here'] == 2 and s['planned'] == 9
    prov = json.loads((planted.res / 'provenance_reads_hal.json').read_text())
    assert prov['rulings_sha256'] == 'r' * 64
    assert set(prov['points']) == {E.point_tag('F', 'f0', 'P3'), E.point_tag('F', 'f1', 'P3')}
    assert not (planted.arch / 'read').exists()                                    # --no-archive
    root = E.identity_root()
    E.read_one(E.identity_tag('W', 'real'), 'W', 'zero', 'real', _orn, 'hal', root, E.identity_dirs('W', 'real'),
               planted.lock)
    assert 'rulings_sha256' not in json.loads((root / 'provenance_reads_hal.json').read_text())


def test_rulings_are_the_planners():
    """RULINGS is the dict of notes/E166_rulings_edits.md (edit 1): every open point ruled, its source and the
    lock's sha256 named."""
    assert E.RULINGS is not None and sorted(E.RULINGS['points'], key=int) == [str(i) for i in range(1, 19)]
    assert len(E.OPEN_POINTS) == 18
    assert E.RULINGS['lock'].startswith('the lock stands byte for byte (sha256 6091328a5974')
    assert 'claude-fable-5-2' in E.RULINGS['source']
    assert all(v.startswith('accepted') for v in E.RULINGS['points'].values())


def test_write_variants_from_planted_reads(planted):
    """variants.csv has one row per archived read (read/<fit>/<wiring>/<fly>/<tag>_run.json, as `read_one` saves it):
    its parameters, hold and coordinates from its read's row, the run's own record where the row lacks one, the cell,
    read set and half, the model's keyword arguments and the rulings' sha256 from the lane's provenance; an archived
    run with no row in the reads is refused."""
    tags = []
    for fit, fly, wiring in (('F', 'f3', 'P4'), ('W', 'f8', 'real')):
        tag = E.point_tag(fit, fly, wiring)
        E.read_one(tag, fit, fly, wiring, _orn, 'hal', planted.res, E.run_dirs(fit, wiring, fly), planted.lock,
                   rulings_sha256='r' * 64)
        tags.append(tag)
    pp = planted.res / 'provenance_reads_hal.json'
    prov = json.loads(pp.read_text())
    prov['points'][tags[0]]['info'].update(kws=dict(kc_kc_tau=0.05, multibouton_claws='first', prat_claws=True),
                                           fit_folder='E72_wiring_population', fit_tag='w4')
    pp.write_text(json.dumps(prov))
    rp = planted.res / 'reads_hal.csv'
    rows = pd.read_csv(rp)
    rows.loc[rows.tag == tags[1], ['fixed_thr', 'z_kckc', 'target_on']] = np.nan
    rows.to_csv(rp, index=False)
    df = E.write_variants().set_index('tag')
    assert (planted.res / 'variants.csv').exists() and list(df.index) == tags
    f, w = df.loc[tags[0]], df.loc[tags[1]]
    assert (f.cell, f.arm, f.read_set, f.read_half, f.subdir) == ('F', 'A1', 'T', 'a', 'read/F/P4/f3')
    assert (w.cell, w.read_set, w.read_half, w.subdir, w.fly, w.wiring) == ('W', 'S', 'b', 'read/W/real/f8', 'f8', 'real')
    assert f.fixed_thr == P['fixed_thr'] and f.off_wAPLKC_scale == 0.0 and f.thr_vs_own == pytest.approx(0.8)
    assert w.fixed_thr == P['fixed_thr'] and w.z_kckc == 0.93 and w.target_on == f.target_on   # from the run's record
    assert bool(f.held) and bool(f.held_exact) and f.hold_n_sims == 7 and f.lock_sha256 == 'abc'
    assert f.pn_inhadd == 1632.6 and f.start_fixed_thr == P['fixed_thr'] and f.input_deviation == 'repro'
    assert f.multibouton_claws == 'first' and f.fit_tag == 'w4' and pd.isna(w.fit_tag) and pd.isna(w.kc_kc_tau)
    assert f.rulings_sha256 == 'r' * 64 and f.queue_commit == 'q' and f.host == 'hal'
    assert "against the other flies" in f.kind and 'f3' in f.kind and 'half a' in f.kind
    q = planted.arch / 'read' / 'F' / 'M2' / 'f0'
    q.mkdir(parents=True)
    (q / 'F_megamat_f0_M2_run.json').write_text(json.dumps(dict(tag='F_megamat_f0_M2')))
    with pytest.raises(ValueError, match='no row in the reads'):
        E.write_variants()
