"""Tests of experiments/E171_oracle_coresponders_stages.py (E171, the oracle co-responder suppression under the stage
target), on planted tables: the set rules and their ties (N, X, V's cut, E14's ester rule), the draws' strata and
their fallback, the fill and the dose, the rescale (none of record; F-Nsum's beside), the arms' list (504 reads; a
further arm one entry), the read tags and indices. No model is run, except the identity with E171_RUN_IDENTITY=1."""
import dataclasses
import os

import numpy as np
import pandas as pd
import pytest

from experiments import E171_oracle_coresponders_stages as M


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch):
    """No test here runs the model unless E171_RUN_IDENTITY=1: the simulator builders raise."""
    if os.environ.get('E171_RUN_IDENTITY') == '1':
        return
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as PM

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (B, 'build_family'), (PM, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)


def _table(rows, odors=None, ids=None):
    a = np.asarray(rows, dtype=float)
    odors = odors or [f'o{j}' for j in range(a.shape[1])]
    ids = ids if ids is not None else list(range(100, 100 + a.shape[0]))
    return pd.DataFrame(a, index=pd.Index(ids, name='kc_id'), columns=odors)


# ---------------------------------------------------------------------------
# the set rules

def test_n_takes_four_or_more_odors():
    r = _table([[1, 1, 1, 1, 0], [1, 1, 1, 0, 0], [1, 1, 1, 1, 1], [0, 0, 0, 0, 0]])
    assert M.set_n(r) == [100, 102]
    assert M.set_n(r, 3) == [100, 101, 102]
    # a multi-index (kc_id, kc_type) reads the same
    r2 = r.copy()
    r2.index = pd.MultiIndex.from_arrays([r.index, ['g'] * 4], names=['kc_id', 'kc_type'])
    assert M.set_n(r2) == [100, 102]


def test_responses_are_two_or_more_spikes():
    s = _table([[0, 1, 2, 3], [5, 0, 1.9, 2]])
    assert M.responds(s).to_numpy().tolist() == [[0, 0, 1, 1], [1, 0, 0, 1]]


def test_x_order_breaks_ties_by_spikes_then_id():
    resp = _table([[1, 1, 0], [1, 1, 0], [1, 1, 1], [1, 1, 0], [1, 0, 0]], ids=[7, 3, 9, 5, 1])
    sp = _table([[2, 2, 0], [3, 3, 0], [2, 2, 2], [2, 2, 0], [9, 0, 0]], ids=[7, 3, 9, 5, 1])
    # 9 (3 odors), then the 2-odor KCs by summed spikes (3: 6; 7 and 5: 4, by id 5 then 7), then 1
    assert M.x_order(resp, sp) == [9, 3, 5, 7, 1]


def test_x_is_the_fewest_from_the_top_holding_half_the_coresponses():
    # co-responses k (k - 1) / 2: 6 (k=4), 3 (k=3), 1, 1, 1, 0 -> total 12, half 6: the first KC alone
    resp = _table([[1, 1, 1, 1], [1, 1, 1, 0], [1, 1, 0, 0], [0, 1, 1, 0], [1, 0, 0, 1], [1, 0, 0, 0]])
    sp = resp * 2
    assert M.set_x(resp, sp) == [100]
    # a share just above half takes the next
    assert M.set_x(resp, sp, share=0.51) == [100, 101]
    # ties at the cut go by summed spikes, then id: three 2-odor KCs, the cut takes the one with more spikes
    resp2 = _table([[1, 1, 0], [0, 1, 1], [1, 0, 1]], ids=[4, 2, 6])
    sp2 = _table([[2, 2, 0], [0, 2, 2], [2, 0, 5]], ids=[4, 2, 6])
    assert M.set_x(resp2, sp2, share=0.3) == [6]
    sp3 = _table([[2, 2, 0], [0, 2, 2], [2, 0, 2]], ids=[4, 2, 6])
    assert M.set_x(resp2, sp3, share=0.3) == [2]
    # no co-response: no set
    assert M.set_x(_table([[1, 0], [0, 1]]), _table([[2, 0], [0, 2]])) == []


def test_v_is_cut_to_n_size_only_beyond_twice():
    rows = [[1] * 5] * 3 + [[1, 1, 1, 1, 0]] * 4 + [[1, 1, 0, 0, 0]] * 3
    resp = _table(rows)
    sp = resp * 2
    sp.iloc[4, 0] = 9          # KC 104 the strongest of the 4-odor KCs
    v, rec = M.set_v(resp, sp, n_size=4)
    assert rec['n_rule'] == 7 and not rec['cut'] and v == list(range(100, 107))
    v, rec = M.set_v(resp, sp, n_size=3)
    assert rec['cut'] and rec['n'] == 3 and v == [100, 101, 102]
    v, rec = M.set_v(resp, sp, n_size=2, cut_ratio=2.0)
    assert rec['cut'] and v == [100, 101]
    # at exactly twice no cut
    v, rec = M.set_v(resp.iloc[:6], sp.iloc[:6], n_size=3)
    assert rec['n_rule'] == 6 and not rec['cut']
    # the cut goes broadest first, then by summed spikes: 3 five-odor KCs, then 104
    v, rec = M.set_v(resp, sp, n_size=2.0 + 1)
    assert v == [100, 101, 102]
    v, rec = M.set_v(resp.iloc[3:], sp.iloc[3:], n_size=1)
    assert rec['cut'] and v == [104]


def test_ester_rule_needs_one_of_each_group():
    od = ['2h @ -3', 'IaA @ -3', 'pa @ -3', '2-but @ -3', 'eb @ -3', 'ep @ -3', 'aa @ -3']
    r = _table([[1, 0, 0, 0, 1, 0, 0], [1, 1, 1, 0, 0, 0, 1], [0, 0, 0, 1, 1, 1, 0], [0, 0, 1, 0, 0, 1, 0]], odors=od)
    assert M.ester_set(r) == [100, 103]


def test_coresponse_share():
    r = _table([[1, 1, 1], [1, 1, 0], [1, 0, 0]])
    assert M.coresponse_share([100], r) == pytest.approx(3 / 4)
    assert M.coresponse_share([102], r) == 0.0


# ---------------------------------------------------------------------------
# the draws

def _meta(n=300, seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame({'kc_type': rng.choice(['ab', "a'b'", 'g'], n), 'n_claws': rng.integers(2, 9, n)},
                        index=pd.Index(range(1000, 1000 + n), name='kc_id'))


def test_draws_match_type_and_claws_outside_the_set():
    meta = _meta(3000)
    within = list(meta.index[::5])
    d1, rec1 = M.draw_matched(within, meta, within, [171, 1, 0, 0])
    d1b, _ = M.draw_matched(within, meta, within, [171, 1, 0, 0])
    d2, _ = M.draw_matched(within, meta, within, [171, 2, 0, 0])
    assert d1 == d1b and d1 != d2
    assert len(d1) == len(within) and not set(d1) & set(within) and len(set(d1)) == len(d1)
    key = ['kc_type', 'n_claws']
    a = meta.loc[within].groupby(key).size().sort_index()
    b = meta.loc[d1].groupby(key).size().sort_index()
    assert rec1['n_short'] == 0 and a.equals(b)


def test_a_short_stratum_draws_from_the_nearest_claw_number_of_its_type():
    meta = pd.DataFrame({'kc_type': ['g'] * 10 + ['ab'] * 4,
                         'n_claws': [5, 5, 5, 4, 4, 6, 6, 6, 3, 3, 5, 5, 5, 5]},
                        index=pd.Index(range(14), name='kc_id'))
    within = [0, 1, 2]                 # three g KCs with 5 claws; none left outside at 5
    d, rec = M.draw_matched(within, meta, within, 0)
    assert len(d) == 3 and rec['n_short'] == 3
    # the nearest claw numbers, the lower first on a tie: 4 (two KCs) then 6 (one of three)
    assert set(d) >= {3, 4} and len(set(d) & {5, 6, 7}) == 1
    assert all(meta.loc[k, 'kc_type'] == 'g' for k in d)
    with pytest.raises(ValueError):
        M.draw_matched(list(range(10)), meta, list(range(10)), 0)


# ---------------------------------------------------------------------------
# the fill, the dose and the rescale

def _claws():
    kc = np.repeat([10, 11, 12, 13], [3, 2, 4, 1])
    kept = np.array([2., 0., 4., 0., 0., 1., 1., 0., 3., 5.])
    idx = pd.MultiIndex.from_arrays([kc, np.arange(len(kc))], names=['kc_id', 'claw_id'])
    unit = 0.25
    w0 = pd.Series(kept * unit, index=idx, name='weight')
    m_g = np.array([1.5] * 3 + [2.0] * 2 + [1.5] * 4 + [3.0])
    return w0, kept, m_g, unit


def test_dose_one_without_the_fill_is_the_base_exactly():
    w0, kept, m_g, _ = _claws()
    for kcs in ([], [10, 12], [11]):
        w = M.oracle_weights(w0, kept, m_g, kcs, 1.0, fill=False)
        assert np.array_equal(w.to_numpy(), w0.to_numpy()) and w.index.equals(w0.index)
    # an empty set at any dose, with the fill, is the base too
    assert np.array_equal(M.oracle_weights(w0, kept, m_g, [], 1000.0).to_numpy(), w0.to_numpy())


def test_the_fill_and_the_dose_act_on_the_set_only():
    w0, kept, m_g, unit = _claws()
    w = M.oracle_weights(w0, kept, m_g, [10, 11], 4.0, fill=True, rescale='none')
    exp = w0.to_numpy().copy()
    exp[1] = m_g[1] * unit           # KC 10's zero claw filled with its group's m_G
    exp[3:5] = m_g[3:5] * unit       # KC 11 had no counted synapse: both claws filled
    exp[:5] *= 4.0
    assert np.allclose(w.to_numpy(), exp, rtol=0, atol=1e-15)
    # KC 12's zero claw (outside the set) stays zero
    assert w.to_numpy()[7] == 0.0
    # E14's form: no fill, the zeros stay zeros at any dose
    w14 = M.oracle_weights(w0, kept, m_g, [10, 11], 1000.0, fill=False, rescale='none')
    assert w14.to_numpy()[1] == 0.0 and (w14.to_numpy()[3:5] == 0).all()
    assert np.allclose(w14.to_numpy()[[0, 2]], w0.to_numpy()[[0, 2]] * 1000)
    assert np.array_equal(w14.to_numpy()[5:], w0.to_numpy()[5:])


def test_fill_values():
    kept = np.array([0., 2., 0.])
    assert M.fill_values(kept, np.array([1.5, 9., 3.])).tolist() == [1.5, 2.0, 3.0]


def test_the_rescale_keeps_the_sum_and_the_set_over_the_rest():
    w0, kept, m_g, _ = _claws()
    a = M.oracle_weights(w0, kept, m_g, [12], 1000.0, fill=True, rescale='none')
    b = M.oracle_weights(w0, kept, m_g, [12], 1000.0, fill=True, rescale='pre_breadth_sum')
    assert b.sum() == pytest.approx(w0.sum(), rel=1e-12)
    assert np.allclose(b.to_numpy() * a.sum() / b.sum(), a.to_numpy(), rtol=1e-12)
    with pytest.raises(ValueError):
        M.oracle_weights(w0, kept, m_g, [12], 2.0, rescale='other')


def test_without_the_rescale_the_rest_keeps_the_base_weights_exactly():
    w0, kept, m_g, unit = _claws()
    kc = w0.index.get_level_values('kc_id')
    for kcs, dose in (([12], 1000.0), ([10, 11], 4.0), ([13], 32.0)):
        w = M.oracle_weights(w0, kept, m_g, kcs, dose)          # RESCALE, 'none'
        rest = ~np.isin(kc, kcs)
        assert np.array_equal(w.to_numpy()[rest], w0.to_numpy()[rest])
        # the set's claws: the counts (or m_G where none) in the weights' unit, times the dose
        exp = M.fill_values(kept, m_g)[~rest] * unit * dose
        assert np.allclose(w.to_numpy()[~rest], exp, rtol=1e-15, atol=0)


def _parts():
    """A toy wiring's pieces for `weights_of` (`wiring_weights`' keys that the form reads)."""
    w0, kept, m_g, _ = _claws()
    br = pd.Series([3., 10., 0., 50.], index=pd.Index([10, 11, 12, 13], name='kc_id'))
    wk = pd.Series(np.linspace(0.1, 1.0, len(w0)), index=w0.index, name='wKCAPL')
    return dict(wAPLKC0=w0, wKCAPL0=wk, kept=kept, m_g=m_g, breadth=br)


def test_arm_weights_use_the_arms_own_form():
    from experiments import E161_kc_specific_gains as E161
    parts, sets = _parts(), {'N': [10, 12]}
    base = E161.weighted(parts['wAPLKC0'], parts['breadth'], M.FAMILY_EXP).to_numpy()
    rest = ~np.isin(parts['wAPLKC0'].index.get_level_values('kc_id'), sets['N'])
    n, wk = M.arm_weights('F-N', 1000, 'real', sets, parts)
    s, wk2 = M.arm_weights('F-Nsum', 1000, 'real', sets, parts)
    none = M.weights_of('F', 'real', sets['N'], 1000, True, 'none', parts)[0].to_numpy()
    fixed = M.weights_of('F', 'real', sets['N'], 1000, True, 'pre_breadth_sum', parts)[0].to_numpy()
    # F-N: no rescale, so after the breadth factor the rest's weights are the base's exactly
    assert np.array_equal(n.to_numpy(), none) and np.array_equal(n.to_numpy()[rest], base[rest])
    # F-Nsum: its own form, the rescale
    assert np.array_equal(s.to_numpy(), fixed) and not np.allclose(s.to_numpy(), n.to_numpy())
    # a form passed overrides the arm's (the probes pass both)
    assert np.array_equal(M.arm_weights('F-N', 1000, 'real', sets, parts, rescale='pre_breadth_sum')[0].to_numpy(),
                          fixed)
    assert np.array_equal(M.arm_weights('F-Nsum', 1000, 'real', sets, parts, rescale='none')[0].to_numpy(), none)
    assert wk.equals(parts['wKCAPL0']) and wk2.equals(parts['wKCAPL0'])


def test_f_nsum_keeps_the_sum():
    spec = M.ARMS['F-Nsum']
    assert (spec.base, spec.set, spec.doses, spec.panels, spec.fill, spec.rescale, spec.role) == (
        'F', 'N', (1000.0,), ('megamat',), True, 'pre_breadth_sum', 'beside')
    parts, sets = _parts(), {'N': [10, 12]}
    w0 = parts['wAPLKC0']
    pre_none = M.oracle_weights(w0, parts['kept'], parts['m_g'], sets['N'], 1000.0, True, 'none')
    pre_sum = M.oracle_weights(w0, parts['kept'], parts['m_g'], sets['N'], 1000.0, True, 'pre_breadth_sum')
    assert pre_sum.sum() == pytest.approx(w0.sum(), rel=1e-12)
    assert pre_none.sum() > 100 * w0.sum()
    # the breadth factor is per KC, so F-Nsum's weights are F-N's times one constant, the base's sum over F-N's
    # before the breadth factor
    n, _ = M.arm_weights('F-N', 1000, 'real', sets, parts)
    s, _ = M.arm_weights('F-Nsum', 1000, 'real', sets, parts)
    assert np.allclose(s.to_numpy(), n.to_numpy() * (w0.sum() / pre_none.sum()), rtol=1e-12, atol=0)


def test_the_fill_refuses_weights_not_proportional_to_the_counts():
    w0, kept, m_g, _ = _claws()
    bad = w0.copy()
    bad.iloc[0] *= 1.5
    with pytest.raises(ValueError):
        M.oracle_weights(bad, kept, m_g, [10], 4.0, fill=True)
    # without the fill nothing needs the unit
    M.oracle_weights(bad, kept, m_g, [10], 4.0, fill=False)


def test_breadth_at_exponent_zero_leaves_the_weights():
    from experiments import E161_kc_specific_gains as E161
    w0, kept, m_g, _ = _claws()
    br = pd.Series([3., 10., 0., 50.], index=pd.Index([10, 11, 12, 13], name='kc_id'))
    w = M.oracle_weights(w0, kept, m_g, [10], 4.0)
    assert np.array_equal(E161.weighted(w, br, 0.0).to_numpy(), w.to_numpy())
    f = E161.weighted(w, br, 2.0) / w.where(w != 0)
    spread = f.dropna().groupby(level='kc_id').agg(lambda x: x.max() / x.min() - 1)
    assert (spread.abs() < 1e-12).all()


# ---------------------------------------------------------------------------
# the arms, the reads and their names

def test_the_arms_make_504_reads_and_their_tags():
    from experiments import E136_stage_population_fit as F
    jobs = M.planned_reads()
    assert len(jobs) == 504 and len(set(jobs)) == 504
    assert [j[3] for j in jobs[:4]] == [F.T_WIRINGS[0]] * 4      # the held-out wirings first
    per = pd.Series([a for a, *_ in jobs]).value_counts().to_dict()
    assert per == {'F-N': 160, 'F-X': 64, 'K-N': 64, 'K-X': 64, 'F-R1': 16, 'F-R2': 16, 'K-R1': 16, 'K-R2': 16,
                   'F-V': 32, 'F-Ne14': 16, 'F-Nsum': 8, 'S-N': 16, 'A1-N': 16}
    assert M.ARMS['F-N'].doses == (2.0, 4.0, 8.0, 32.0, 1000.0)
    assert M.read_tag('F-N', 32, 'apl16', 'M3') == 'F-N_x32_apl16_M3'
    assert M.read_tag('F-N', 1000, 'megamat', 'P3') == 'F-N_x1000_megamat_P3'
    assert M.parse_tag('K-X_x4_apl16_real') == ('K-X', 4.0, 'apl16', 'real')
    with pytest.raises(ValueError):
        M.read_tag('F-R1', 4, 'apl16', 'real')          # the draws read megamat only
    with pytest.raises(ValueError):
        M.read_tag('F-X', 2, 'megamat', 'real')         # F-X has no x2
    assert all(M.ARMS[a].base in M.BASES for a in M.ARMS)
    assert all(M.ARMS[a].set in M.SETS for a in M.ARMS)


def test_a1_and_a_further_arm_are_one_entry_each(monkeypatch):
    assert M.ARMS['A1-N'].base == 'A1' and M.ARMS['A1-N'].panels == ('megamat',)
    assert M.ARMS['A1-N'].doses == (4.0, 1000.0) and M.BASES['A1'].source == 'E136:A1'
    assert M.RULINGS['A1']['words'] == 'go with your recommendation, add A1 as an extra arm'
    monkeypatch.setitem(M.BASES, 'Z', M.BaseSpec('Z', M.FAMILY_EXP, 'E136:A1', panels=('megamat',), seed=4))
    monkeypatch.setitem(M.ARMS, 'Z-X', M.ArmSpec('Z-X', 'Z', 'X', panels=('megamat',), role='beside'))
    assert len(M.planned_reads()) == 520
    assert M.read_tag('Z-X', 4, 'megamat', 'M2') == 'Z-X_x4_megamat_M2'


def test_the_specs_are_frozen_and_named():
    for a, s in M.ARMS.items():
        assert s.name == a and dataclasses.is_dataclass(s)
        assert all(np.isfinite(s.doses)) and min(s.doses) > 1
    assert M.ARMS['F-Ne14'].fill is False and all(s.fill for a, s in M.ARMS.items() if a != 'F-Ne14')
    assert M.RESCALE == 'none' and set(M.RESCALES) == {'none', 'pre_breadth_sum'}
    assert {a: s.rescale for a, s in M.ARMS.items() if s.rescale != M.RESCALE} == {'F-Nsum': 'pre_breadth_sum'}
    assert M.BASES['K'].apl_exp == 0.0 and M.BASES['F'].apl_exp == M.FAMILY_EXP == 2.0
    assert len({b.seed for b in M.BASES.values()}) == len(M.BASES)


def test_read_indices_and_the_locks_arms():
    import json
    assert M.parse_indices(['3', '0-2', '2-4'], 504) == [3, 0, 1, 2, 4]
    assert M.parse_indices(['503'], 504) == [503]
    for bad in (['500-504'], ['5-4'], ['-1']):
        with pytest.raises(ValueError):
            M.parse_indices(bad, 504)
    # each wiring holds 63 reads, F-N's 20 first
    jobs = M.planned_reads()
    for k in range(8):
        blk = jobs[63 * k:63 * (k + 1)]
        assert len({j[3] for j in blk}) == 1 and [j[0] for j in blk[:20]] == ['F-N'] * 20 and blk[20][0] == 'F-X'

    def arms():
        return json.loads(json.dumps({a: dataclasses.asdict(s) for a, s in M.ARMS.items()}))
    M._same_arms(dict(arms=arms(), n_reads=504))
    changed = arms()
    changed['F-Nsum']['rescale'] = 'none'
    with pytest.raises(RuntimeError):
        M._same_arms(dict(arms=changed, n_reads=504))
    with pytest.raises(RuntimeError):
        M._same_arms(dict(arms=arms(), n_reads=464))


def test_reads_refuse_without_the_lock(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E171_lock.json')
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    with pytest.raises(PermissionError):
        M.read('F-N', 4, 'P3', 'megamat', 'test')
    with pytest.raises(PermissionError):
        M.part_read('test', ['F-N'], ('P3',))


def test_the_read_list():
    rl = M.read_list()
    assert {'megamat', 'validation2', 'mixtures', 'apl16'} <= set(rl.panel)
    assert rl.reading.str.contains('co-response').sum() >= 3


def _plant_read(arch, res, tag, lane, kws, extra_kws=None, row=None):
    import json
    (arch / 'read').mkdir(parents=True, exist_ok=True)
    arm, dose, panel, wiring = M.parse_tag(tag)
    (arch / 'read' / f'{tag}_run.json').write_text(json.dumps(dict(
        tag=tag, model='C2', reading='read', arm=arm, dose=dose, rescale=M.ARMS[arm].rescale, start_run='start',
        hold_form='E139', params=dict(fixed_thr=27.9, wAPLKC_scale=0.25), params_off=dict(wAPLKC_scale=0.0),
        hold=dict(thr_factor=1.0, apl_factor=0.8, target_on=2694, target_off=5939))))
    r = dict(tag=tag, arm=arm, dose=dose, panel=panel, wiring=wiring, fixed_thr=27.9, wAPLKC_scale=0.25,
             off_wAPLKC_scale=0.0, apl_factor=0.8, n_set=273, set_rate_on=0.3, rest_rate_on=0.05, host='h', lane=lane,
             time='t', lock_sha256='abc', queue_commit='q', pyolfsysm_commit='p', **(row or {}))
    f = res / f'reads_h_{lane}.csv'
    pd.concat([pd.read_csv(f), pd.DataFrame([r])] if f.exists() else [pd.DataFrame([r])]).to_csv(f, index=False)
    pf = res / f'provenance_read_h_{lane}.json'
    prov = json.loads(pf.read_text()) if pf.exists() else dict(points={})
    info = dict(kws=kws, fit_folder='E72', fit_tag='fit', **{f'extra_kws.{k}': v for k, v in (extra_kws or {}).items()})
    prov['points'][tag] = dict(info=info)
    pf.write_text(json.dumps(prov))


def test_write_variants_one_row_per_archived_read(monkeypatch, tmp_path):
    """`write_variants` writes one row per archived read with its arm's definition, its read row's parameters and its
    lane's keyword arguments (the PN normalization's terms from extra_kws where kws has none), and refuses a run with no
    read row."""
    arch, res = tmp_path / 'arch', tmp_path / 'results'
    res.mkdir()
    monkeypatch.setitem(M.DIRS, 'results', res)
    _plant_read(arch, res, 'F-N_x4_megamat_P3', '1', dict(kc_kc_inh=42.7, one_row_per_claw=True),
                extra_kws=dict(pn_inhadd=31.4, pn_inhsc=100.0))
    _plant_read(arch, res, 'F-Nsum_x1000_megamat_P4', '2', dict(kc_kc_inh=40.0, pn_inhadd=1000.0, pn_inhsc=544.4))
    v = M.write_variants(arch).set_index('tag')
    assert (res / 'variants.csv').exists() and len(v) == 2
    a = v.loc['F-N_x4_megamat_P3']
    assert (a.variant, a.arm, a.base, a.kc_set, a.dose, a.fill, a.rescale, a.role) == \
        ('F-N_x4', 'F-N', 'F', 'N', 4.0, True, 'none', 'letter')
    assert (a.fixed_thr, a.wAPLKC_scale, a.off_wAPLKC_scale, a.apl_factor, a.n_set) == (27.9, 0.25, 0.0, 0.8, 273)
    assert (a.target_on, a.thr_factor) == (2694, 1.0)          # from the run's hold where the read row has none
    assert (a.kc_kc_inh, a.pn_inhadd, a.pn_inhsc, a.fit_folder) == (42.7, 31.4, 100.0, 'E72')
    b = v.loc['F-Nsum_x1000_megamat_P4']
    assert (b.rescale, b.pn_inhadd, b.apl_exp) == ('pre_breadth_sum', 1000.0, M.FAMILY_EXP)
    assert 'multiplied by 1000' in b.kind
    import json
    (arch / 'read' / 'K-N_x4_megamat_P3_run.json').write_text(json.dumps(dict(tag='K-N_x4_megamat_P3')))
    with pytest.raises(ValueError):
        M.write_variants(arch)


@pytest.mark.skipif(os.environ.get('E171_RUN_IDENTITY') != '1',
                    reason='a model run (F and K on four panels, S and A1 on megamat; about an hour on 16 threads): '
                           'set E171_RUN_IDENTITY=1 on a lane')
def test_identity_against_the_saved_runs(monkeypatch, tmp_path):
    """Every base through the arms' path at dose 1 without the fill gives its saved runs exactly on the hemibrain, on
    every panel it has (S and A1 on megamat), with the record in a temporary folder."""
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    rec = M.identity_on('real')
    assert rec['exact'], rec
