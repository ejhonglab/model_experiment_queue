"""Tests of experiments/E163_claw_forms.py (E163, the claw forms under the stage target), on planted values and the
committed lock: the identities' code path (a threshold of 0 and a power of 0 give the base's settings, N2 refuses), G2
keeps the typical peak at any power, G1 keeps the mean claw weight, the quantile rule, the single-claw share, the
classes and the outcome, the lanes' order. No model is run."""
import dataclasses
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E163_claw_forms as G


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch):
    """No test here runs the model: the simulator builders raise unless a test plants its own."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as M

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (E83, 'wiring_parts'), (B, 'build_family'),
                      (M, 'make_fixed_param_kc_simulator'), (M, 'fit_mb_model')):
        monkeypatch.setattr(mod, name, refuse)


def _planted_wiring(n_kc=40, seed=0):
    """A claw x bouton matrix of presence weights (one 1 per claw row), rows (kc_id, claw_id), columns (glomerulus,
    bouton_id); and per claw a synapse weight with mean 1."""
    rng = np.random.default_rng(seed)
    gl = ['DM1', 'DM2', 'VA2', 'DL5', 'VM7d', 'X1']
    cols = pd.MultiIndex.from_tuples([(g, f'{g}_{i}') for g in gl for i in range(2)], names=['glomerulus', 'bouton_id'])
    rows = [(k, c) for k in range(n_kc) for c in range(int(rng.integers(3, 8)))]
    idx = pd.MultiIndex.from_tuples(rows, names=['kc_id', 'claw_id'])
    M = np.zeros((len(rows), len(cols)))
    M[np.arange(len(rows)), rng.integers(0, len(cols), len(rows))] = 1.0
    syn = rng.gamma(5.0, 1.0, len(rows))
    return pd.DataFrame(M, index=idx, columns=cols), pd.Series(syn / syn.mean(), index=idx)


def test_names_and_tags_round_trip():
    for a in G.ARMS:
        for b in G.BASES:
            v = G.variant_name(a, b)
            assert G.parse_variant(v) == (a, b)
            for p in G.PANELS:
                t = G.read_tag(a, b, p, 'P3')
                assert t == f'{a}_{b}_{p}_P3' and t.count('_') == 3
    with pytest.raises(ValueError):
        G.variant_name('C9', 'fam')
    with pytest.raises(ValueError):
        G.parse_variant('C1_inhadd100')


def test_the_arms_and_their_options():
    assert {a: s.part for a, s in G.ARMS.items()} == {'B': 'I', 'C0': 'I', 'G0': 'I', 'C1': 'C', 'C2': 'C', 'N2': 'C',
                                                       'G1': 'G', 'G2a': 'G', 'G2b': 'G'}
    assert (G.ARMS['C1'].level, G.ARMS['C2'].level, G.ARMS['C0'].level) == (40.0, 70.0, 0.0)
    assert (G.ARMS['G2a'].power, G.ARMS['G2b'].power, G.ARMS['G0'].power) == (0.5, 1.0, 0.0)
    # the levels at the family's base are the arm's own, a threshold of 0 is 0 at both bases, and the weaker
    # normalization's come from the lock's quantile rule
    lock = dict(quantile_rule=dict(levels=dict(fam={'C1': 40.0, 'C2': 70.0}, inhadd314={'C1': 33.3, 'C2': 61.5})))
    assert G.claw_level('C1', 'fam', lock) == 40.0 and G.claw_level('C2', 'fam', lock) == 70.0
    assert G.claw_level('C0', 'fam', lock) == 0.0 and G.claw_level('C0', 'inhadd314', lock) == 0.0
    assert G.claw_level('C1', 'inhadd314', lock) == 33.3 and G.claw_level('C2', 'inhadd314', lock) == 61.5
    with pytest.raises(ValueError):
        G.claw_level('G1', 'fam', lock)
    # N2 is not an existing option at the bases: its model refuses before anything is built or loaded
    with pytest.raises(G.NotAnOption):
        G.build_arm('N2', 'fam', 'real', 'megamat', {})
    # the bases' references for E136's score functions
    assert G.BASES['inhadd314'].reference == G.E139_VARIANT == 'F_inhadd314'


def test_power_0_and_threshold_0_return_the_base():
    W, _ = _planted_wiring()
    peaks = pd.Series([40.0, 90.0, 140.0, 210.0, 275.0], index=['DM1', 'DM2', 'VA2', 'DL5', 'VM7d'])
    g0 = G.drive_norm_gains_of(peaks, 0.0)
    assert (g0 == 1.0).all()
    W0 = G.scale_columns(W, g0)
    assert W0.index.equals(W.index) and W0.columns.equals(W.columns)
    assert np.array_equal(W0.to_numpy(), W.to_numpy())
    # a weight of 1 per claw likewise
    W1 = G.scale_rows(W, pd.Series(1.0, index=W.index))
    assert np.array_equal(W1.to_numpy(), W.to_numpy())


def test_g2_keeps_the_typical_peak_at_any_power():
    rng = np.random.default_rng(3)
    peaks = pd.Series(rng.uniform(40, 275, 36), index=[f'g{i}' for i in range(36)])
    typ = G.typical_peak(peaks)
    for power in (0.0, 0.25, 0.5, 1.0, 1.5, 2.0):
        g = G.drive_norm_gains_of(peaks, power)
        assert np.isclose(G.typical_peak(peaks * g), typ, rtol=1e-12, atol=0)
    # at power 1 every glomerulus's peak is the typical one
    assert np.allclose(peaks * G.drive_norm_gains_of(peaks, 1.0), typ, rtol=1e-12, atol=0)
    with pytest.raises(ValueError):
        G.typical_peak(pd.Series([10.0, 0.0]))
    # on a wiring, each glomerulus's columns take its gain and a glomerulus without one (no ORN input) keeps 1
    W, _ = _planted_wiring()
    pk = pd.Series([40.0, 90.0, 140.0, 210.0, 275.0], index=['DM1', 'DM2', 'VA2', 'DL5', 'VM7d'])
    g = G.drive_norm_gains_of(pk, 0.5)
    Wg = G.scale_columns(W, g)
    for (gl, b) in W.columns:
        want = W[(gl, b)].to_numpy() * (g[gl] if gl in g.index else 1.0)
        assert np.array_equal(Wg[(gl, b)].to_numpy(), want)
    assert ((Wg.to_numpy() > 0) == (W.to_numpy() > 0)).all()


def test_g1_keeps_the_mean_claw_weight():
    W, syn = _planted_wiring()
    Wg = G.scale_rows(W, syn)
    v0, v1 = W.to_numpy()[W.to_numpy() > 0], Wg.to_numpy()[Wg.to_numpy() > 0]
    assert ((Wg.to_numpy() > 0) == (W.to_numpy() > 0)).all()
    assert np.isclose(v0.mean(), 1.0) and np.isclose(v1.mean(), v0.mean(), rtol=1e-12, atol=0)
    assert np.allclose(Wg.to_numpy().sum(axis=1), syn.to_numpy())
    # a re-drawn wiring (same claws, other boutons) keeps each claw's weight
    rng = np.random.default_rng(1)
    M = np.zeros_like(W.to_numpy())
    M[np.arange(len(W)), rng.integers(0, W.shape[1], len(W))] = 1.0
    Wr = pd.DataFrame(M, index=W.index, columns=W.columns)
    assert np.allclose(G.scale_rows(Wr, syn).to_numpy().sum(axis=1), syn.to_numpy())
    with pytest.raises(ValueError):
        G.scale_rows(W, syn.iloc[1:])


def test_the_quantile_rule():
    rng = np.random.default_rng(0)
    fam = rng.gamma(4.0, 12.0, 20000)
    lv = G.quantile_levels(fam, fam + 10.0, {'C1': 40.0, 'C2': 70.0, 'C0': 0.0})
    assert np.isclose(lv['C1']['share'], np.mean(fam <= 40.0)) and np.isclose(lv['C2']['share'], np.mean(fam <= 70.0))
    assert abs(lv['C1']['level_weak'] - 50.0) < 0.5 and abs(lv['C2']['level_weak'] - 80.0) < 0.5
    assert lv['C0']['level_weak'] == 0.0
    # the same drive at both bases returns the family's levels (to the data's resolution)
    same = G.quantile_levels(fam, fam, {'C1': 40.0})
    assert abs(same['C1']['level_weak'] - 40.0) < 0.2
    with pytest.raises(ValueError):
        G.quantile_levels(np.array([1.0, np.nan]), fam, {'C1': 40.0})


def test_the_single_claw_share():
    # three KCs: KC 10 one strong claw (single), KC 11 three equal claws (not), KC 12 no positive drive (not)
    kc_of = np.array([10, 10, 10, 11, 11, 11, 12, 12])
    D = np.array([[90.0, 5.0], [5.0, 5.0], [5.0, 5.0],
                  [20.0, 20.0], [20.0, 20.0], [20.0, 20.0],
                  [-3.0, 0.0], [0.0, -1.0]])
    responds = np.array([[1, 0], [1, 1], [1, 0]], dtype=float)
    r = G.single_claw_counts(D, kc_of, np.array([10, 11, 12]), responds)
    assert r == dict(n_responses=4, n_single=1, share=0.25)
    # exactly half by one claw counts as carried by one claw
    r2 = G.single_claw_counts(np.array([[10.0], [5.0], [5.0]]), np.array([1, 1, 1]), np.array([1]), np.array([[1.0]]))
    assert r2['n_single'] == 1
    assert np.isnan(G.single_claw_counts(D, kc_of, np.array([10, 11, 12]), np.zeros((3, 2)))['share'])


def test_the_classes_and_the_outcome():
    assert G.through_single_claws(True, 0.30, 0.40)
    assert not G.through_single_claws(True, 0.31, 0.40)
    assert not G.through_single_claws(False, 0.10, 0.40)
    assert not G.through_single_claws(True, float('nan'), 0.40)
    assert G.same_at_both_bases({'fam': 'does not improve', 'inhadd314': 'does not improve'},
                                {'fam': True, 'inhadd314': True})
    assert not G.same_at_both_bases({'fam': 'holds', 'inhadd314': 'does not improve'},
                                    {'fam': True, 'inhadd314': True})
    assert not G.same_at_both_bases({'fam': 'holds', 'inhadd314': 'holds'}, {'fam': True, 'inhadd314': False})
    assert G.same_at_both_bases({'fam': 'holds', 'inhadd314': None}, {'fam': True, 'inhadd314': True}) is None
    hold = dict(cls='holds', free_on_the_gate=True, moves_toward=True)
    free = dict(cls='does not improve', free_on_the_gate=True, moves_toward=True)
    cost = dict(cls='megamat only', free_on_the_gate=False, moves_toward=True)
    none = dict(cls='does not improve', free_on_the_gate=False, moves_toward=False)
    assert G.outcome_letter(True, {'a': hold}) == 'z'
    assert G.outcome_letter(False, {'a': none, 'b': hold}) == 'a'
    assert G.outcome_letter(False, {'a': none, 'b': free, 'c': cost}) == 'b'
    assert G.outcome_letter(False, {'a': none, 'c': cost}) == 'c'
    assert G.outcome_letter(False, {'a': none}) == 'd'
    assert G.outcome_letter(False, {}) == 'd'


def test_lanes_and_part_g_waits(monkeypatch, tmp_path):
    jobs = G.planned_reads(['C1', 'C2', 'G1'], ['fam', 'inhadd314'], ('P3', 'P4'))
    assert len(jobs) == 3 * 2 * 2 * 4
    # per base, per arm, per wiring, the four panels: part G of a base comes after part C of that base
    assert jobs[0] == ('C1', 'fam', 'megamat', 'P3') and jobs[4] == ('C1', 'fam', 'megamat', 'P4')
    fam = [j for j in jobs if j[1] == 'fam']
    assert jobs[:len(fam)] == fam
    assert max(i for i, j in enumerate(fam) if j[0] != 'G1') < min(i for i, j in enumerate(fam) if j[0] == 'G1')
    with pytest.raises(ValueError):
        G.planned_reads(['C1'], ['inhadd100'], ('P3',))
    monkeypatch.setattr(G, 'out_dir', lambda: tmp_path)
    T = ('P3', 'P4', 'M2', 'M3')
    done = {G.read_tag(a, 'fam', p, w) for a in ('C1', 'C2') for p in G.PANELS for w in T}
    # part C on T at the base is the condition, whatever wiring the G read is on (the hemibrain's included)
    assert G.part_g_waits('fam', done) is None
    assert 'not read' in G.part_g_waits('inhadd314', done)
    assert 'not read' in G.part_g_waits('fam', done - {G.read_tag('C2', 'fam', 'apl16', 'M3')})
    (tmp_path / G.PART_G_DROPPED).write_text('{}\n')
    assert 'dropped' in G.part_g_waits('fam', done)


def test_one_wiring_and_groups():
    assert G.wirings_of('T') == ('P3', 'P4', 'M2', 'M3') and G.wirings_of('S') == ('real', 'P1', 'P2', 'M1')
    assert len(G.wirings_of('all')) == 8
    assert G.wirings_of('real') == ('real',) and G.wirings_of('real,P3') == ('real', 'P3')
    for bad in ('hemibrain', 'real,P9', ''):
        with pytest.raises(ValueError):
            G.wirings_of(bad)


def _identity(tmp_path, wiring, exact=True, lock='L', bases=('fam', 'inhadd314'), drop=None):
    rec = dict(wiring=wiring, lock_sha256=lock, exact=exact,
               bases={b: {f'B/{p}': dict(exact=True) for p in G.PANELS if (b, p) != drop} for b in bases})
    (tmp_path / f'identity_{wiring}.json').write_text(json.dumps(rec) + '\n')


def test_reads_wait_for_the_wirings_identity(monkeypatch, tmp_path):
    lock = dict(sha256='L')
    monkeypatch.setattr(G, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(G, 'require_lock', lambda check_git=True: lock)
    assert 'not done' in G.identity_waits('P3', 'fam', lock)
    _identity(tmp_path, 'P3')
    assert G.identity_waits('P3', 'fam', lock) is None and G.identity_waits('P3', 'inhadd314', lock) is None
    _identity(tmp_path, 'P4', exact=False)
    assert 'not exact' in G.identity_waits('P4', 'fam', lock)
    _identity(tmp_path, 'M2', lock='other')
    assert 'another lock' in G.identity_waits('M2', 'fam', lock)
    _identity(tmp_path, 'M3', bases=('fam',))
    assert G.identity_waits('M3', 'fam', lock) is None and 'no exact B check' in G.identity_waits('M3', 'inhadd314', lock)
    _identity(tmp_path, 'real', drop=('fam', 'apl16'))
    assert "['apl16']" in G.identity_waits('real', 'fam', lock)
    # read refuses before any claim or model; part_read skips those wirings and reads the others
    with pytest.raises(RuntimeError, match='not exact'):
        G.read('C1', 'fam', 'P4', 'megamat', 'test')
    assert not (tmp_path / 'claims').exists()
    called = []
    monkeypatch.setattr(G, 'reads_table', lambda: pd.DataFrame(columns=['tag']))
    monkeypatch.setattr(G, 'read', lambda a, b, w, p, lane, reclaim, done: called.append((a, b, p, w)))
    G.part_read('test', ['C1', 'N2'], ['fam', 'inhadd314'], ('P3', 'P4', 'M2', 'M3'))
    assert {(a, b, w) for a, b, p, w in called} == {('C1', 'fam', 'P3'), ('C1', 'inhadd314', 'P3'),
                                                     ('C1', 'fam', 'M3')}
    assert len(called) == 3 * len(G.PANELS)


def test_the_hold_of_record_is_e161s():
    from experiments import E161_kc_specific_gains as E161
    assert E161.HOLD_FORM == 'E139'
    assert E161.HOLD_FORMS['E139']['tied_on'] == ('wAPLKC_scale', 'wKCAPL_scale', 'wPNAPL_scale')


@pytest.mark.skipif(not G.LOCK_COPY.exists(), reason='no lock written yet')
def test_the_lock_matches_the_code():
    lock = json.loads(G.LOCK_COPY.read_text())
    assert lock['arms'] == json.loads(json.dumps({k: dataclasses.asdict(v) for k, v in G.ARMS.items()}))
    assert lock['bases'] == {k: dataclasses.asdict(v) for k, v in G.BASES.items()}
    assert lock['quantile_rule']['levels']['fam'] == G.FAMILY_LEVELS
    lv = lock['quantile_rule']['levels']['inhadd314']
    assert set(lv) == set(G.FAMILY_LEVELS) and all(0 < v < 400 for v in lv.values())
    assert lock['classes'] == G.CLASSES and lock['outcomes'] == G.OUTCOMES and lock['predictions'] == G.PREDICTIONS
    assert lock['open_points'] == list(G.OPEN_POINTS)
    assert np.isclose(lock['g1']['mean'], 1.0)
    g2 = lock['g2']
    peaks = pd.Series(g2['peaks'])
    assert np.isclose(g2['typical_peak'], G.typical_peak(peaks))
    for a, gains in g2['gains'].items():
        assert np.isclose(G.typical_peak(peaks * pd.Series(gains)), g2['typical_peak'], rtol=1e-12, atol=0)


def test_the_rulings_record(monkeypatch, tmp_path):
    (tmp_path / 'notes').mkdir()
    for n in G.RULINGS_NOTES:
        (tmp_path / n).write_text(f'# {n}\n')
    res = tmp_path / 'results'
    res.mkdir()
    monkeypatch.setattr(G.H, 'shared_dir', lambda: tmp_path)
    monkeypatch.setattr(G, 'out_dir', lambda: res)
    monkeypatch.setattr(G, 'RULINGS_COPY', tmp_path / 'E163_rulings.json')
    monkeypatch.setattr(G, '_commits', lambda: dict(queue_commit='x'))
    with pytest.raises(PermissionError):
        G.require_rulings(check_git=False)
    rec = G.write_rulings()
    assert (res / G.RULINGS_NAME).read_bytes() == G.RULINGS_COPY.read_bytes()
    assert rec['rulings'] == json.loads(json.dumps(G.RULINGS)) and set(rec['notes_sha256']) == set(G.RULINGS_NOTES)
    got = G.require_rulings(check_git=False)
    assert len(got['sha256']) == 64
    # never the lock, and a changed copy refuses
    assert G.RULINGS_COPY != G.LOCK_COPY and G.RULINGS_NAME != G.LOCK_NAME
    (res / G.RULINGS_NAME).write_text('{}\n')
    with pytest.raises(PermissionError):
        G.require_rulings(check_git=False)
    # the points the score applies are all there
    assert set(G.RULINGS['points']) == {str(i) for i in range(1, 17)}
    assert G.RULINGS['n2'] == G.N2_NOT_READ


@pytest.mark.skipif(not G.RULINGS_COPY.exists(), reason='no rulings record written yet')
def test_the_committed_rulings_record_is_the_codes():
    rec = json.loads(G.RULINGS_COPY.read_text())
    assert rec['rulings'] == json.loads(json.dumps(G.RULINGS))
    assert rec['lock_sha256'] == G._sha256_file(G.LOCK_COPY)


WIRINGS8 = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')


def _co(arm_err, ref_err, reading='megamat/kc_soma', matched=None, flies=1.0):
    """A planted co-response table: per wiring the variant's and the base's errors (and matched errors)."""
    rows = []
    for name, errs in (('V', arm_err), ('REF', ref_err)):
        for w, e in errs.items():
            rows.append(dict(name=name, reading=reading, wiring=w, error=e, flies_max_error=flies,
                             matched_error=(matched or {}).get((name, w), e), matched_flies_max_error=flies))
    return pd.DataFrame(rows)


def test_coresponse_classes_count_a_failed_hold_as_not_fallen():
    rng = np.random.default_rng(0)
    ref = {w: 3.0 + 0.05 * rng.standard_normal() for w in WIRINGS8}
    arm = {w: ref[w] - 1.0 for w in WIRINGS8}
    co = _co(arm, ref)
    c = G.coresponse_classes(co, 'V', 'REF')['megamat/kc_soma']
    assert c['n_fall'] == 8 and c['moves_toward'] and c['moves_toward_on_T'] and c['moved_beyond_spread_T']
    # three failed wirings: 5 of 8 fall, under E161's six
    c = G.coresponse_classes(co, 'V', 'REF', failed={'P3', 'real', 'M1'})['megamat/kc_soma']
    assert c['n_fall'] == 5 and not c['moves_toward'] and not c['moves_toward_on_T']
    assert c['failed_wirings'] == ['M1', 'P3', 'real']
    # a variant read on T with its hemibrain read beside is classed on T alone
    t_only = _co({w: arm[w] for w in ('P3', 'P4', 'M2', 'M3', 'real')}, ref)
    c = G.coresponse_classes(t_only, 'V', 'REF', wirings=('P3', 'P4', 'M2', 'M3'))['megamat/kc_soma']
    assert c['n_wirings'] == 4 and not c['moves_toward'] and c['moves_toward_on_T']
    # at matched response rates the class may differ: a near-tie
    m = {('V', w): ref[w] for w in WIRINGS8}
    co2 = _co(arm, ref, matched=m)
    rec = G.coresponse_classes(co2, 'V', 'REF')
    mat = G.coresponse_classes(co2, 'V', 'REF', value='matched_error', flies='matched_flies_max_error')
    assert rec['megamat/kc_soma']['moves_toward'] and not mat['megamat/kc_soma']['moves_toward']
    assert G.coresponse_near_ties(rec, mat) == {'megamat/kc_soma': True}
    assert G.coresponse_near_ties(rec, rec) == {'megamat/kc_soma': False}
    assert G.failed_wirings(['C1_fam_megamat_P3', 'C1_fam_apl16_P3', 'C1_fam_mixtures_real']) == {'P3', 'real'}


def test_the_letters_over_c1_and_c2():
    def v(cls='does not improve', held=True, failed=(), free=False, moves=False):
        return dict(cls=cls, held=held, holds_failed=list(failed), free_on_the_gate=free, moves_toward=moves)
    base = {G.variant_name(a, b): v() for a in ('C1', 'C2') for b in G.BASES}
    assert G.claw_letters(base, False)['letter'] == 'd'
    assert G.claw_letters(base, True)['letter'] == 'z'
    assert G.claw_letters(dict(base, C2_inhadd314=v(cls='holds')), False)['letter'] == 'a'
    assert G.claw_letters(dict(base, C1_fam=v(free=True, moves=True)), False)['letter'] == 'b'
    assert G.claw_letters(dict(base, C1_fam=v(cls='megamat only', moves=True)), False)['letter'] == 'c'
    # a variant with a failed hold is not counted: its 'holds' gives no (a)
    got = G.claw_letters(dict(base, C1_fam=v(cls='holds', failed=['C1_fam_megamat_P3'])), False)
    assert got['letter'] == 'd' and 'C1_fam' not in got['counted']
    # no claw arm held at either base: no letter, a planner is asked
    none = {k: v(cls='not held', held=False) for k in base}
    got = G.claw_letters(none, False)
    assert got['letter'] is None and 'planner' in got['why'] and got['n2'] == G.N2_NOT_READ
    # held but every one with a failed hold: no letter either
    got = G.claw_letters({k: v(failed=['x_fam_megamat_P3']) for k in base}, False)
    assert got['letter'] is None and 'planner' in got['why']
    # N2 is never among the variants the letter reads
    assert all(not k.startswith('N2') for k in G.claw_letters(base, False)['variants'])


def test_the_same_at_both_bases_only_with_a_class_at_both():
    def rec(cls, moves, change):
        return dict(cls=cls, moves_toward=moves, on_T=dict(megamat=dict(change=change, se=0.01)),
                    coresponse={'megamat/kc_soma': dict(changes={'P3': -0.5, 'P4': -0.3, 'real': -9.0})},
                    coresponse_matched={'megamat/kc_soma': dict(changes={'P3': -0.1})})
    cls = {'C1_fam': rec('does not improve', True, 0.03), 'C1_inhadd314': rec('does not improve', True, 0.01)}
    assert G.bases_side_by_side(cls, 'C1') == dict(same=True, classes={'fam': 'does not improve',
                                                                       'inhadd314': 'does not improve'})
    cls['C1_inhadd314'] = rec('megamat only', True, -0.05)
    assert G.bases_side_by_side(cls, 'C1')['same'] is False
    cls['C1_inhadd314'] = rec(None, True, -0.05)
    got = G.bases_side_by_side(cls, 'C1')
    assert got['same'] is None and set(got['side_by_side']) == set(G.BASES)
    assert got['side_by_side']['fam']['megamat_change_T'] == 0.03
    assert np.isclose(got['side_by_side']['fam']['coresponse_change_T_record'], -0.4)
    assert np.isclose(got['side_by_side']['fam']['coresponse_change_T_matched'], -0.1)
    cls['C1_inhadd314'] = rec('no class', True, -0.05)
    assert G.bases_side_by_side(cls, 'C1')['same'] is None


def test_write_variants_from_planted_runs(monkeypatch, tmp_path):
    """variants.csv has one row per archived run, its parameters from its read's row (the run's own record where the row
    lacks one): a threshold arm's run with the claws after the threshold and an APL16 read's run on the extended input
    take their read's row, part I's base runs are
    rows with the role 'identity', a failed hold reads as not held, the builder's kwargs come from the lane's provenance
    (the weaker base's normalization from the run's record where the lane lacks it); an archived run with no row in the
    reads is refused."""
    res, arch = tmp_path / 'res', tmp_path / 'arch'
    (arch / 'read').mkdir(parents=True)
    res.mkdir()
    monkeypatch.setattr(G, 'out_dir', lambda: res)
    p = {k: float(i + 1) for i, k in enumerate(G.VARIANT_PARAM_KEYS)}
    poff = dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0)
    runs = (('C1', 'fam', 'megamat', 'P3', 'C1_fam_megamat_P3', dict(claw_thr=40.0)),
            ('C1', 'fam', 'megamat', 'P3', 'C1_fam_megamat_P3_clawafter', dict(claw_thr=40.0)),
            ('G2b', 'inhadd314', 'apl16', 'M1', 'G2b_inhadd314_apl16_M1', dict(pn_inhadd=314.0, pn_inhsc=420.0)),
            ('B', 'fam', 'megamat', 'real', 'B_fam_megamat_real', {}),
            ('C2', 'fam', 'megamat', 'P4', 'C2_fam_megamat_P4', dict(claw_thr=70.0)))
    for arm, base, panel, wiring, tag, kw in runs:
        hold = dict(thr_factor=1.2, apl_factor=5.6, at_bound_thr=False, at_bound_apl=False, target_on=10,
                    target_off=20, n_sims=37)
        (arch / 'read' / f'{tag}_run.json').write_text(json.dumps(dict(
            model='C2', wiring=wiring, panel=panel, arm=arm, base=base, spec=dataclasses.asdict(G.ARMS[arm]),
            reading='read, claws after the threshold' if tag.endswith('_clawafter') else 'read', params=p,
            params_off=poff, hold=hold, start_run=f'{panel}_held_{wiring}', start_source='E134:step3',
            e163=dict(arm=arm, base=base, form=G.ARMS[arm].form, claw_thr=kw.get('claw_thr'), power=G.ARMS[arm].power,
                      W_sha256='w' if arm == 'G2b' else None, kws=kw, breadth_source='lab'), tag=tag)))
    rows = [dict(tag='C1_fam_megamat_P3', arm='C1', base='fam', part='C', panel='megamat', wiring='P3', claw_thr=40.0,
                 fixed_thr=7.0, rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2,
                 at_bound_thr=False, at_bound_apl=False, host='h', lane='l', time='t'),
            dict(tag='G2b_inhadd314_apl16_M1', arm='G2b', base='inhadd314', part='G', panel='apl16', wiring='M1',
                 power=1.0, rate_on=0.068, frac_on_target=0.068, rate_off=0.15, frac_off_target=0.15,
                 at_bound_thr=False, at_bound_apl=False, host='h', lane='l', time='t'),
            dict(tag='C2_fam_megamat_P4', arm='C2', base='fam', part='C', panel='megamat', wiring='P4', claw_thr=70.0,
                 rate_on=0.0916, frac_on_target=0.0915, rate_off=0.175, frac_off_target=0.191, at_bound_thr=True,
                 at_bound_apl=True, host='h', lane='l', time='t')]
    pd.DataFrame(rows).to_csv(res / 'reads_h_l.csv', index=False)
    pd.DataFrame([dict(tag='B_fam_megamat_real', arm='B', base='fam', part='I', panel='megamat', wiring='real',
                       rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2, at_bound_thr=False,
                       at_bound_apl=False, host='h', lane='identity', time='t')]).to_csv(res / 'reads_h_identity.csv',
                                                                                          index=False)
    kws = dict(kc_kc_tau=0.05, multibouton_claws='first', prat_claws=True, claw_thr=40.0)
    (res / 'provenance_read_h_l.json').write_text(json.dumps(dict(points={'C1_fam_megamat_P3': dict(info=dict(
        kws=kws, fit_folder='E72_wiring_population', fit_tag='w3'))})))
    (arch / 'read' / 'G2b_inhadd314_apl16_M1_extended_on_spike_counts.parquet').write_bytes(b'')
    df = G.write_variants(arch).set_index('tag')
    assert (res / 'variants.csv').exists() and len(df) == 6
    c1, ca, g2, b, c2 = (df.loc[t] for t in ('C1_fam_megamat_P3', 'C1_fam_megamat_P3_clawafter',
                                             'G2b_inhadd314_apl16_M1', 'B_fam_megamat_real', 'C2_fam_megamat_P4'))
    assert c1.fixed_thr == 7.0 and ca.fixed_thr == 7.0 and g2.fixed_thr == p['fixed_thr'] and c1.off_wAPLKC_scale == 0.0
    assert (c1.claws, ca.claws, pd.isna(g2.claws)) == ('before the threshold', 'after the threshold', True)
    assert ca.reading == 'read, claws after the threshold' and ca.claw_thr == 40.0 and ca.arm == 'C1'
    assert (c1.role, g2.role, b.role) == ('claw', 'glomerulus gain', 'identity') and b.part == 'I'
    assert g2.power == 1.0 and g2.W_sha256 == 'w' and g2.pn_inhadd == 314.0 and g2.base_reference == 'F_inhadd314'
    assert c1.multibouton_claws == 'first' and c1.fit_tag == 'w3' and pd.isna(g2.fit_tag)
    assert bool(c1.held) and bool(g2.held) and bool(b.held) and not bool(c2.held)
    assert c1.thr_factor == 1.2 and c1.hold_n_sims == 37 and c1.start_source == 'E134:step3'
    ext = df.loc['G2b_inhadd314_apl16_M1_extended']
    assert ext.reading.startswith('extended input') and ext.power == 1.0 and ext.arm == 'G2b'
    assert ext.role == 'glomerulus gain' and ext.fixed_thr == g2.fixed_thr
    # a run with no row in the reads, or a run after the threshold whose read has none, is refused
    for tag in ('G1_fam_megamat_P4', 'C1_fam_megamat_M2_clawafter'):
        q = arch / 'read' / f'{tag}_run.json'
        q.write_text(json.dumps(dict(tag=tag, arm=tag.split('_')[0])))
        with pytest.raises(ValueError):
            G.write_variants(arch)
        q.unlink()
