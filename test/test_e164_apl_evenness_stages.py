"""Tests of experiments/E164_apl_evenness_stages.py (E164, the evenness of APL's weights under the stage target), on
planted count tables and the committed lock: Q2 and Q3 keep each group's total, QP keeps the amounts within type and
claw number, X1's and X2's sums per KC are the counts', D1L's drive never holds the read panel's odors, Q1 x Q2 / Q3 is
the counted weights, the classes and the letter on planted records, the lanes' order. No model is run."""
import dataclasses
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E164_apl_evenness_stages as G


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch):
    """No test here runs the model: the simulator builders raise."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as M

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (B, 'build_family'), (M, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)


def _planted(n_kc=200, seed=0, zero_kcs=6):
    """A per-KC table (kc_id, kc_type, n_claws, kept, no_claw, peduncle) and a per-claw table (kc_id, claw_id, kc_type,
    kept), with claw numbers 1 to 12 (so that small groups pool), many claws at zero and `zero_kcs` KCs with none."""
    rng = np.random.default_rng(seed)
    ids = np.arange(5000, 5000 + n_kc)
    n = rng.choice(np.arange(1, 13), n_kc, p=np.r_[[0.04] * 2, [0.12] * 6, [0.06] * 2, [0.02] * 2] /
                   np.sum(np.r_[[0.04] * 2, [0.12] * 6, [0.06] * 2, [0.02] * 2]))
    types = rng.choice(['ab', "a'b'", 'g'], n_kc)
    rows = []
    for i, (k, nk, t) in enumerate(zip(ids, n, types)):
        for j in range(nk):
            c = 0.0 if (i < zero_kcs or rng.random() < 0.3) else float(rng.integers(1, 6))
            rows.append(dict(kc_id=k, claw_id=j, kc_type=t, kept=c))
    claws = pd.DataFrame(rows)
    kept = claws.groupby('kc_id').kept.sum().reindex(ids)
    kc = pd.DataFrame(dict(kc_id=ids, kc_type=types, n_claws=n, kept=kept.to_numpy(),
                           no_claw=rng.integers(0, 8, n_kc).astype(float),
                           peduncle=rng.integers(0, 10, n_kc).astype(float)))
    return kc, claws


def test_groups_pool_small_claw_numbers():
    kc, _ = _planted()
    g = G.claw_groups(kc['n_claws'].to_numpy())
    vc = pd.Series(g).value_counts()
    assert (vc >= G.GROUP_MIN).all()
    # a group is labelled by its lowest claw number, and every KC's claw number is at or above its label
    assert (kc['n_claws'].to_numpy() >= g).all()


def test_q2_and_q3_keep_each_groups_total():
    kc, claws = _planted()
    k, kc_of = G._per_kc(kc, claws)
    grp = k['group'].reindex(kc_of).to_numpy()
    counted = pd.Series(G.aplkc_shape('counted', kc, claws, normalize=False)).groupby(grp).sum()
    for s in ('Q1', 'Q2', 'Q3'):
        tot = pd.Series(G.aplkc_shape(s, kc, claws, normalize=False)).groupby(grp).sum()
        assert np.allclose(tot.to_numpy(), counted.to_numpy(), rtol=1e-12, atol=0), s
    # Q3 has one value per group, Q2 one amount per claw within a group, and a KC with none gets m_G on each claw
    q3 = G.aplkc_shape('Q3', kc, claws, normalize=False)
    assert (pd.Series(q3).groupby(grp).nunique() == 1).all()
    q2 = pd.Series(G.aplkc_shape('Q2', kc, claws, normalize=False))
    per_claw = (q2.groupby(kc_of).sum() / k['n_claws'].astype(float)).reindex(k.index)
    mG = G.group_mean_per_claw(kc, claws)
    assert np.allclose(per_claw.to_numpy(), mG.to_numpy(), rtol=1e-12)
    none = k.index[k['c'] == 0]
    assert len(none) and np.allclose(q2[np.isin(kc_of, none)].to_numpy(), q3[np.isin(kc_of, none)])


def test_q1_q2_shapes_reproduce_the_counted_weights():
    kc, claws = _planted()
    s = {x: G.aplkc_shape(x, kc, claws) for x in ('counted', 'Q1', 'Q2', 'Q3')}
    assert all(np.isclose(v.mean(), 1.0) for v in s.values())
    assert np.allclose(s['Q1'] * s['Q2'] / s['Q3'], s['counted'], rtol=1e-12, atol=1e-15)
    # Q1 evens the placement only: within a KC one value, and the KC's sum is c_k
    k, kc_of = G._per_kc(kc, claws)
    q1 = pd.Series(G.aplkc_shape('Q1', kc, claws, normalize=False))
    assert (q1.groupby(kc_of).nunique() == 1).all()
    assert np.allclose(q1.groupby(kc_of).sum().reindex(k.index).to_numpy(), k['c'].to_numpy())


def test_x1_and_x2_sums_per_kc_are_the_counts():
    kc, claws = _planted()
    k, kc_of = G._per_kc(kc, claws)
    for s, tot in (('X1', k['kept'] + k['no_claw']), ('X2', k['kept'] + k['no_claw'] + k['peduncle'])):
        x = pd.Series(G.aplkc_shape(s, kc, claws, normalize=False))
        assert np.allclose(x.groupby(kc_of).sum().reindex(k.index).to_numpy(), tot.to_numpy(dtype=float))
        assert (x.groupby(kc_of).nunique() == 1).all()


def test_qp_keeps_the_amounts_within_type_and_claw_number():
    kc, claws = _planted()
    v = claws['kept'].to_numpy(dtype=float) * 0.7
    for draw in (1, 2):
        out = G.exchanged(v, kc, claws, [G.QP_SEED, draw, 3])
        rec = G.qp_check(v, out, kc, claws)
        assert rec['kept'] and rec['changed'] and rec['share_kcs_changed'] > 0.3
        assert np.isclose(out.sum(), v.sum()) and sorted(out) == sorted(v)
        # each KC's amount is one of its own group's amounts (type and claw number)
        k, kc_of = G._per_kc(kc, claws)
        a0 = pd.Series(v).groupby(kc_of).sum().reindex(k.index)
        a1 = pd.Series(out).groupby(kc_of).sum().reindex(k.index)
        for _, ids in k.groupby([k['kc_type'], k['n_claws']]).groups.items():
            assert sorted(a0[ids]) == sorted(a1[ids])
    # the same seed draws the same exchange; another draw another
    a = G.exchanged(v, kc, claws, [G.QP_SEED, 1, 3])
    assert np.array_equal(a, G.exchanged(v, kc, claws, [G.QP_SEED, 1, 3]))
    assert not np.array_equal(a, G.exchanged(v, kc, claws, [G.QP_SEED, 2, 3]))


def test_d1l_drive_never_holds_the_read_panels_odors(monkeypatch):
    from experiments import E161_kc_specific_gains as E161
    st = pd.DataFrame(dict(key=['m|eb @ -3', 'm|IaA @ -3', 'v|eb @ -2', 'v|paa @ -4', 'k|kmix @ 0', 'c|cmix @ 0',
                                'k|pfo @ 0'],
                           session=['m', 'm', 'v', 'v', 'k', 'c', 'k'],
                           abbrev=['eb', 'IaA', 'eb', 'paa', 'kmix', 'cmix', 'pfo']))
    ids = pd.Index([1, 2, 3], name='kc_id')
    win = pd.DataFrame(np.arange(21, dtype=float).reshape(3, 7) + 1.0, index=ids, columns=st.key)
    big = win.copy()
    big['m|eb @ -3'] = 1e6                                   # a panel odor with a huge drive: never in the mean
    monkeypatch.setattr(E161, 'on_hand', lambda: (None, st))
    monkeypatch.setattr(E161, 'panel_abbrevs', lambda p: {'megamat': ['eb', 'IaA'], 'validation2': ['paa']}[p])
    monkeypatch.setattr(E161, 'kc_meta', lambda w: pd.DataFrame(index=ids))
    monkeypatch.setattr(E161, 'drive_table', lambda w: {'win': big, 'evoked': big})
    keep, drive, _ = G.d1l_drive('P3', 'megamat')
    # megamat's eb and IaA at any concentration out, and the kiwi mixture (its session holds a megamat odor? no: the
    # kiwi session 'k' holds pfo only, so kmix stays); validation2's eb out too
    assert keep == ['v|paa @ -4', 'k|kmix @ 0', 'c|cmix @ 0', 'k|pfo @ 0']
    assert np.allclose(drive.to_numpy(), big[keep].mean(axis=1).to_numpy())
    assert drive.max() < 1e5
    keep2, _, _ = G.d1l_drive('P3', 'validation2')
    assert 'v|paa @ -4' not in keep2 and 'm|eb @ -3' in keep2
    # a mixture goes with a single odor of its session
    st2 = st.copy()
    st2.loc[st2.key == 'k|pfo @ 0', 'abbrev'] = 'eb'
    assert 'k|kmix @ 0' not in G.d1l_kept(st2, ['eb'])
    # the guard: a kept stimulus with a panel odor's abbreviation is refused
    monkeypatch.setattr(E161, 'kept_stimuli', lambda s, ex: list(s.key))
    with pytest.raises(RuntimeError):
        G.d1l_kept(st, ['eb'])


def test_fifths_and_the_coresponse_shift():
    kc, claws = _planted()
    f = G.counted_fifths(kc, claws)
    assert sorted(f.unique()) == [1, 2, 3, 4, 5]
    assert abs(f.value_counts().max() - f.value_counts().min()) <= 1
    k, _ = G._per_kc(kc, claws)
    assert (f[k.index[k['c'] == 0]] == 1).all()
    # inhibition on the broad KCs raises the index; even weights give 1; a direction needs PREDICTION_MIN_SHIFT
    n_odors = pd.Series([0, 1, 2, 6, 9], index=list('abcde'), dtype=float)
    even = G.coresponse_shift(pd.Series(1.0, index=n_odors.index), n_odors)
    assert np.isclose(even['index'], 1.0) and np.isclose(even['co'], 1.0)
    broad = G.coresponse_shift(pd.Series([1, 1, 1, 2, 3], index=n_odors.index, dtype=float), n_odors)
    assert broad['index'] > 1
    assert G.predict_direction(G.PREDICTION_MIN_SHIFT) == 'falls (toward the flies)'
    assert G.predict_direction(-0.5) == 'rises (away from the flies)'
    assert G.predict_direction(0.001) == 'no clear direction'
    assert G.predict_direction(np.nan) == 'not predicted'


def test_predict_takes_part_as_shifts_and_the_fixed_ones():
    rows = [dict(wiring=w, reading=r, arm=a, shift=s) for w in ('P3', 'P4') for r in ('record', 'raw')
            for a, s in (('Q3', 0.1), ('Q1', -0.05), ('QP1', 0.001), ('R3', 0.0), ('X1', 0.03), ('Q2', 0.04),
                         ('X2', 0.02), ('QP2', -0.001))]
    p = G.predict(pd.DataFrame(rows))
    assert set(p) == set(G.ARMS) - {'F'}
    assert p['Q3']['direction'] == 'falls (toward the flies)' and p['Q1']['direction'] == 'rises (away from the flies)'
    assert p['QP1']['direction'] == 'no clear direction'
    assert p['R3']['direction'] == 'no clear direction' and p['R3']['rule'] == 'fixed beforehand'
    assert p['D1L']['direction'] == 'falls (toward the flies)' and p['D1L']['rule'] == 'fixed beforehand'


def test_arms_parts_and_lanes():
    assert set(G.PART_ARMS['E']) == set(G.LETTER_ARMS) | set(G.CONTROL_ARMS)
    assert G.PART_ARMS['L'] == ('D1L',) and G.ARMS['D1L'].thr_power == 0.5
    assert set(G.APL_OFF_FAMILY_ARMS) == set(G.PART_ARMS['E'])
    jobs = G.planned_reads(['Q1', 'Q2'], ['P3', 'P4'])
    assert len(jobs) == 16 and jobs[:4] == [('Q1', p, 'P3') for p in G.PANELS] and jobs[4][0] == 'Q2'
    assert jobs[8][2] == 'P4'
    with pytest.raises(ValueError):
        G.planned_reads(['F'], ['P3'])
    state = {'P3': 'exact', 'P4': 'missing'}
    now, missing, failed = G.lane_plan(jobs, {G.read_tag('Q1', 'megamat', 'P3')}, state)
    assert len(now) == 7 and missing == ['P4'] and failed == []
    assert G.read_tag('QP1', 'apl16', 'M3') == 'QP1_apl16_M3'


def test_the_entrys_classes_on_planted_moves():
    m = dict(Q1=False, Q2=True, Q3=True)
    assert G.class_amounts_or_placement(m) == "the amounts'"
    assert G.class_amounts_or_placement(dict(Q1=True, Q2=False, Q3=True)) == "the placement's"
    assert G.class_amounts_or_placement(dict(Q1=True, Q2=True, Q3=True)) == 'both together'
    assert G.class_amounts_or_placement(dict(Q1=True, Q2=False, Q3=False)) == 'Q3 does not move it'
    assert G.class_amounts_or_placement(dict(Q1=None, Q2=True, Q3=True)) == 'not read'
    assert G.class_weight_or_assignment(True, dict(QP1=False, QP2=False)) == "the weight's"
    assert G.class_weight_or_assignment(True, dict(QP1=False, QP2=True)) == "the assignment's"
    assert G.class_weight_or_assignment(False, dict(QP1=False, QP2=False)) == 'neither'
    assert G.class_weight_or_assignment(None, dict(QP1=False, QP2=False)) == 'not read'
    assert G.class_counted_anatomy(dict(X1=False, X2=True)) is True
    assert G.class_counted_anatomy(dict(X1=False, X2=False)) is False
    assert G.class_counted_anatomy(dict(X1=False, X2=None)) is None
    d1 = {'megamat/kc_soma': True, 'validation2/k': True}
    assert G.class_part_l({'megamat/kc_soma': False, 'validation2/k': True}, d1) == 'the move stays'
    assert G.class_part_l({'megamat/kc_soma': False, 'validation2/k': False}, d1) == "the panel's own odors'"
    assert G.class_part_l({}, {'megamat/kc_soma': False}) == 'D1 moved it at neither'
    assert G.class_part_l({'megamat/kc_soma': None, 'validation2/k': True}, d1) == 'not read'


def test_the_letter_comes_from_the_letter_arms_only():
    base = dict(held=True, holds_failed=[], apl_off_is_family=True, cls='does not improve', free_on_the_gate=False,
                moves_toward=False)
    cl = {a: dict(base) for a in G.LETTER_ARMS}
    cl['QP1'] = dict(base, cls='holds')                       # a control never carries the letter
    assert G.letter_over(cl, False)['letter'] == 'd'
    cl['X1'] = dict(base, moves_toward=True)
    assert G.letter_over(cl, False)['letter'] == 'c' and G.letter_over(cl, False)['carrying'] == ['X1']
    cl['Q2'] = dict(base, free_on_the_gate=True)
    assert G.letter_over(cl, False)['letter'] == 'b'
    cl['Q3'] = dict(base, cls='holds', holds_failed=['Q3_megamat_P3'])   # a failed hold is not counted
    assert G.letter_over(cl, False)['letter'] == 'b'
    assert G.letter_over(cl, True)['letter'] == 'z'
    assert G.letter_over(cl, False, waits=['x'])['letter'] is None
    notheld = {a: dict(base, held=False) for a in G.LETTER_ARMS}
    assert G.letter_over(notheld, False)['letter'] == 'z'


def test_reads_wait_for_an_exact_identity(monkeypatch, tmp_path):
    monkeypatch.setattr(G, 'out_dir', lambda: tmp_path)
    lock = {'sha256': 'L'}
    assert 'part I is not done' in G.identity_waits('P1', lock)
    (tmp_path / 'identity_P1.json').write_text(json.dumps(dict(lock_sha256='L', exact=True)))
    assert G.identity_waits('P1', lock) is None
    (tmp_path / 'identity_P2.json').write_text(json.dumps(dict(lock_sha256='old', exact=True)))
    assert 'part I is not done' in G.identity_waits('P2', lock)
    (tmp_path / 'identity_M1.json').write_text(json.dumps(dict(lock_sha256='L', exact=False)))
    assert 'not exact' in G.identity_waits('M1', lock)


def test_predictions_are_refused_after_a_read(monkeypatch, tmp_path):
    monkeypatch.setattr(G, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(G, 'PREDICTIONS_COPY', tmp_path / 'E164_predictions.json')
    monkeypatch.setattr(G, 'require_lock', lambda check_git=True: {'sha256': 'L'})
    monkeypatch.setattr(G, '_commits', lambda: dict(queue_commit='x'))
    summary = dict(shifts={}, strongest_claw={}, fifths={})
    rec = G.write_predictions_file({'Q3': dict(direction='falls (toward the flies)')}, summary)
    assert (tmp_path / G.PREDICTIONS_NAME).read_bytes() == (tmp_path / 'E164_predictions.json').read_bytes()
    assert G.require_predictions(check_git=False)['predictions'] == rec['predictions']
    pd.DataFrame([dict(tag='Q3_megamat_P3', lock_sha256='L')]).to_csv(tmp_path / 'reads_h_1.csv', index=False)
    with pytest.raises(PermissionError):
        G.write_predictions_file({}, summary)


def test_part_v_waits_without_atlas_reading_this_experiment(monkeypatch, tmp_path):
    monkeypatch.setattr(G, 'out_dir', lambda: tmp_path)
    rec = G.part_v_status([])
    assert 'waiting on part V' in rec['e161'] and 'no arm' in rec['e164']
    import sys
    import types
    fake = types.ModuleType('experiments.E164_part_v')

    def part_v(arms, arm_run=None, source='E161', write=True):
        raise NotImplementedError(f'{source=}')
    fake.part_v = part_v
    monkeypatch.setitem(sys.modules, 'experiments.E164_part_v', fake)
    assert G.part_v_status(['Q3'])['e164'].startswith('waiting on part V')


@pytest.mark.skipif(not G.LOCK_COPY.exists(), reason='no lock written yet')
def test_the_lock_matches_the_code():
    lock = json.loads(G.LOCK_COPY.read_text())
    assert lock['arms'] == json.loads(json.dumps({k: dataclasses.asdict(v) for k, v in G.ARMS.items()}))
    assert lock['classes'] == G.CLASSES and lock['outcomes'] == G.OUTCOMES and lock['chances'] == G.ENTRY_CHANCES
    assert lock['open_points'] == list(G.OPEN_POINTS)
    assert [p.split('.')[0] for p in lock['open_points']] == [str(i + 1) for i in range(len(G.OPEN_POINTS))]
    assert lock['part_a']['prediction_rule'] == G.PREDICTION_RULE
    for s, rec in lock['shapes'].items():
        assert np.isclose(rec['mean'], 1.0), s
    for s, part in (('Q3', 'within'), ('Q3', 'among'), ('Q1', 'within'), ('Q2', 'among')):
        assert abs(lock['shapes'][s][part]) < 1e-12, (s, part)
