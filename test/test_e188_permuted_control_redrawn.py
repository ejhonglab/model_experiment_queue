"""Tests of experiments/E188_permuted_control_redrawn.py (E188, the permuted control of the per-glomerulus gains drawn
again), on planted values, wirings and files: the draw rule (it returns the screen's P for seed 183 and refuses it),
the draws' records and the count over uniform draws, the arms and reads, 'specific against the draws', 'the draws do it
too', the near-tie, the gates, the outcome, the record check, an arm's weights against the screen's, part I's record
and the score's refusal on a done read that does not load. No model is run."""
import json
from contextlib import contextmanager
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E188_permuted_control_redrawn as M

T = ('P3', 'P4', 'M2', 'M3')


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch, tmp_path):
    """No test here runs the model (the simulator builders raise); the results folders are temporary ones."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as PM

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (E83, 'wiring_parts'), (B, 'build_family'),
                      (PM, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')


def _planted_c(n=36, seed=7):
    """A profile like C: most glomeruli at -ln 4, a few graded, four positive."""
    rng = np.random.default_rng(seed)
    g = [f'G{i:02d}' for i in range(n)]
    v = np.full(n, -np.log(4.0))
    v[:9] = rng.uniform(-1.0, 0.0, 9)
    v[9:13] = [0.17, 0.63, 0.65, 0.78]
    return pd.Series(v, index=g), g


# ---------------------------------------------------------------------------
# the draws

def test_draw_profile_is_the_screens_permutation():
    from analyses import E183_step0 as S0
    c, g = _planted_c()
    for seed in (183, M.FIRST_SEED):
        assert M.draw_profile(c, g, seed).equals(S0.permuted_profile(c, g, seed))
        perm = M.permutation_of(len(g), seed)
        assert np.array_equal(M.draw_profile(c, g, seed).to_numpy(), c.reindex(g).to_numpy()[perm])


def test_draw_rule_keeps_within_the_band_and_records_every_seed():
    c, g = _planted_c()
    draws, tried = M.draw_rule(c, g, first_seed=1000, n=3, band=0.25, names=('Q1', 'Q2', 'Q3'))
    assert list(draws) == ['Q1', 'Q2', 'Q3']
    assert [t['seed'] for t in tried] == list(range(1000, 1000 + len(tried)))
    assert sum(t['kept'] for t in tried) == 3 and tried[-1]['kept']
    for t in tried:
        assert t['kept'] == (abs(t['r']) <= 0.25)
        if t['kept']:
            assert draws[t['name']].equals(M.draw_profile(c, g, t['seed']))
    # a band no draw can meet stops at max_seeds
    with pytest.raises(RuntimeError):
        M.draw_rule(c, g, first_seed=1, n=1, band=-1.0, max_seeds=5)
    assert M.kept_draw(0.25) and M.kept_draw(-0.25) and not M.kept_draw(0.2500001) and not M.kept_draw(np.nan)


def _e183_profiles():
    from experiments import E183_glomerulus_apl_screen as E183
    try:
        d = E183.profiles_dir()
    except Exception:
        return None
    if not (d / 'C.csv').exists() or not (d / 'P.csv').exists() or not (d / 'profiles.json').exists():
        return None
    driven = json.loads((d / 'profiles.json').read_text())['driven']
    return E183.load_profile('C'), E183.load_profile('P'), [str(x) for x in driven]


def test_the_draw_rule_returns_p_for_seed_183_and_refuses_it():
    """On the screen's own files (skipped where the shared directory is not mounted): seed 183 gives P's scores
    exactly, at a correlation of 0.62 with C, which the +-0.25 rule does not keep."""
    got = _e183_profiles()
    if got is None:
        pytest.skip("the screen's profile files are not on hand")
    c, p, driven = got
    assert len(driven) == 36
    d = M.draw_profile(c, driven, M.SEED_OF_RECORD)
    assert np.array_equal(d.to_numpy(), p.reindex(driven).to_numpy())
    r = M.pearson_over(c, d, driven)
    assert abs(r - 0.62) < 0.005 and not M.kept_draw(r)
    draws, tried = M.draw_rule(c, driven, first_seed=M.SEED_OF_RECORD, n=1)
    assert tried[0]['seed'] == M.SEED_OF_RECORD and tried[0]['kept'] is False and tried[0]['name'] is None
    assert len(tried) >= 2 and draws['P1'].equals(M.draw_profile(c, driven, tried[-1]['seed']))
    # P's record: five fixed points, VM2 and VM7d exchanged, C's three largest on the same glomeruli, 21 keep a value
    rec = M.draw_record(c, p, driven, M.SEED_OF_RECORD)
    assert rec['n_fixed'] == 5 and rec['n_keep_value'] == 21 and rec['top_kept']
    assert rec['positive_gains_land']['VM2'] == 'VM7d' and rec['positive_gains_land']['VM7d'] == 'VM2'
    # the file format: seed 183's draw written as the screen wrote P
    text = M.draw_file_text(d, c.index)
    assert text == (E183_p_text := (M._e183().profiles_dir() / 'P.csv').read_text()), E183_p_text[:80]


def test_draw_record_and_uniform_counts():
    c, g = _planted_c()
    p = M.draw_profile(c, g, 11)
    rec = M.draw_record(c, p, g, 11)
    perm = M.permutation_of(len(g), 11)
    assert rec['n_fixed'] == int(sum(perm[i] == i for i in range(len(g))))
    assert len(rec['positive_gains_land']) == 4 and set(rec['positive_gains_land']) == {'G09', 'G10', 'G11', 'G12'}
    for src, dst in rec['positive_gains_land'].items():
        assert p[dst] == c[src]
    with pytest.raises(ValueError):
        M.draw_record(c, p, g, 12)                     # not this seed's draw
    u = M.uniform_counts(c, g, r_ref=0.6, n=20_000, seed=3)
    assert u['top_kept_one_in'] == pytest.approx(7140.0)
    assert u['share_top_kept'] < 0.002 and 0 < u['share_inside_band'] < 1 and abs(u['r_mean']) < 0.02


def test_kc_correlations_on_planted_claws():
    g = ['A', 'B', 'C', 'D', 'E', 'F']
    c = pd.Series([0.5, -1.0, 0.2, -1.386, 0.7, -0.3], index=g)
    claws = pd.DataFrame(np.eye(6)[[0, 1, 2, 3, 4, 5, 0, 1]], columns=g, index=pd.Index(range(8), name='kc_id'))
    out = M.kc_correlations({'P3': claws}, {'C': c, 'same': c, 'flip': -c})
    r = out.set_index('profile')['r']
    assert r['same'] == pytest.approx(1.0) and r['flip'] == pytest.approx(-1.0)


# ---------------------------------------------------------------------------
# the arms and reads

def test_arms_steps_and_reads():
    assert len(M.planned_reads('1')) == 92
    jobs = M.planned_reads('1')
    order = [a for a, _, _ in jobs[::4]]
    assert order[:5] == [f'F-P{k}r-kcapl-d1' for k in range(1, 6)] and order[5] == 'F-Cr-kcapl-d2'
    assert order[6:11] == [f'F-P{k}r-kcapl-d2' for k in range(1, 6)]
    assert order[11:16] == [f'F-P{k}-aplkc-d2' for k in range(1, 6)]
    assert order[16:21] == [f'F-P{k}-aplkc-d1' for k in range(1, 6)]
    assert order[21:] == ['F-P1-aplbouton-d1', 'F-P2-aplbouton-d1']
    assert {w for _, _, w in jobs} == set(T) and {p for _, p, _ in jobs} == {'megamat'}
    assert M.planned_reads('1b') == [] and M.planned_reads('2') == []
    assert len(M.planned_reads('1b', gates={'1b': {'open': True}})) == 24
    assert M.planned_reads('1b', gates={'1b': {'open': False}}) == []
    gates = {'2': {'cr': {'reads': [['F-Cr-kcapl-d1', 'validation2', 'P1']]}}}
    assert M.planned_reads('2', gates=gates) == [('F-Cr-kcapl-d1', 'validation2', 'P1')]
    for a in M.ARMS:
        assert M.parse_tag(M.read_tag(a, 'P3')) == (a, 'megamat', 'P3')
    assert M.read_tag('F-Cr-kcapl-d1', 'real', 'mixtures') == 'F-Cr-kcapl-d1_mixtures_real'
    with pytest.raises(ValueError):
        M.read_tag('L0-P1r-kcapl-d1', 'P3', 'validation2')        # panels only under one APL
    with pytest.raises(ValueError):
        M.read_tag('A1-Cr-kcapl-d1', 'P3', 'apl16')
    # the draws at a site and dose, and how many 'specific' asks
    assert M.draws_of('F-Cr-kcapl-d1') == tuple(f'F-P{k}r-kcapl-d1' for k in range(1, 6))
    assert M.draws_of('L0-Cr-kcapl-d1') == ('L0-P1r-kcapl-d1', 'L0-P2r-kcapl-d1', 'L0-P3r-kcapl-d1')
    assert M.specific_of_n('F-C-aplkc-d2') == 4 and M.specific_of_n('G-Cr-kcapl-d1') == 3
    assert M.specific_of_n('F-C-aplbouton-d1') == 2
    assert M.draws_of('A1-Cr-kcapl-d1') == ()


def test_arms_of_record_are_their_sources_specs():
    from experiments import E183_glomerulus_apl_screen as E183
    from experiments import E187_glomerulus_gains_local_apl as E187
    for a, s in M.ARMS.items():
        if s.source == 'E183':
            assert M.gain_spec(a).parts == E183.ARMS[a].parts
        elif s.source == 'E187':
            assert M.gain_spec(a).parts == E187.gain_spec(E187.ARMS[a].gain).parts
    assert set(M.CONTROL_OF_RECORD) == set(M.RECORD)
    assert all(c in M.CONTROLS_OF_RECORD for c in M.CONTROL_OF_RECORD.values())


# ---------------------------------------------------------------------------
# an arm's weights against the screen's (planted wiring, E183's test wiring)

GLOMS = ['A', 'A', 'B', 'B', 'C', 'D']
CLAW_BOUTON = [0, 2, 4, 1, 3, 5, 0, 2, 2, 3, 4, 5]
CLAW_KC = [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6]


def _wiring():
    cols = pd.MultiIndex.from_arrays([GLOMS, list(range(10, 16)), list(range(6))],
                                     names=['glomerulus', 'pn_id', 'bouton_id'])
    idx = pd.MultiIndex.from_arrays([CLAW_KC, list(range(12)), ['g'] * 12], names=['kc_id', 'claw_id', 'kc_type'])
    a = np.zeros((12, 6))
    a[np.arange(12), CLAW_BOUTON] = 1.0
    W = pd.DataFrame(a, index=idx, columns=cols)
    rng = np.random.default_rng(0)
    bw = {'wAPLKC_unscaled': pd.Series(rng.uniform(0.5, 2, 12), index=idx),
          'wKCAPL_unscaled': pd.Series(rng.uniform(0.5, 2, 12), index=idx),
          'wAPLPN_unscaled': pd.Series(rng.uniform(0.5, 2, 6), index=cols),
          'wPNAPL_unscaled': pd.Series(rng.uniform(0.5, 2, 6), index=cols)}
    return W, bw


def test_an_arms_weights_are_the_screens_for_the_same_profile(monkeypatch):
    from experiments import E183_glomerulus_apl_screen as E183
    from experiments import E187_glomerulus_gains_local_apl as E187
    W, bw = _wiring()
    monkeypatch.setattr(E183, 'base_weights', lambda base, wiring: (bw, W))
    c = pd.Series({'A': 0.7, 'B': -0.3, 'C': 0.2, 'D': -1.1})
    p = pd.Series({'A': -0.3, 'B': 0.2, 'C': 0.7, 'D': -1.1})
    # C's arms of record: E188's weights are the screen's own arm's
    for a in ('F-C-aplkc-d1', 'F-C-aplkc-d2', 'F-Cr-kcapl-d1', 'F-C-aplbouton-d1'):
        mine, _, _, rec = M.arm_weights(a, 'P3', profiles={'C': c})
        theirs, rec2 = E183.arm_weights(E183.ARMS[a], bw, W, {'C': c})
        for cell in E183.CELLS:
            assert np.array_equal(mine[cell].to_numpy(), theirs[cell].to_numpy()), (a, cell)
        assert rec['parts'][0]['applied_multiplier'] == rec2['parts'][0]['applied_multiplier']
    # a draw with P's scores: the screen's P arms, and E187's P reversed at KC->APL
    for mine_arm, spec in (('F-P1-aplkc-d1', E183.ARMS['F-P-aplkc-d1']),
                           ('F-P2-aplkc-d2', E183.ARMS['F-P-aplkc-d2']),
                           ('F-P1-aplbouton-d1', E183.ARMS['F-P-aplbouton-d1']),
                           ('F-P3r-kcapl-d1', E187.gain_spec('F-Pr-kcapl-d1')),
                           ('L0-P1r-kcapl-d1', E187.gain_spec('F-Pr-kcapl-d1'))):
        prof = M.ARMS[mine_arm].profile
        mine, _, _, _ = M.arm_weights(mine_arm, 'P3', profiles={prof: p})
        theirs, _ = E183.arm_weights(spec, bw, W, {'P': p})
        for cell in E183.CELLS:
            assert np.array_equal(mine[cell].to_numpy(), theirs[cell].to_numpy()), (mine_arm, cell)
    # C reversed at dose 2: C's scores times -1 at C's dose-2 multiplier
    w2, _, _, r2 = M.arm_weights('F-Cr-kcapl-d2', 'P3', profiles={'C': c})
    wc, _, _, rc = M.arm_weights('F-C-aplkc-d2', 'P3', profiles={'C': c})
    assert r2['parts'][0]['applied_multiplier'] == pytest.approx(-rc['parts'][0]['applied_multiplier'])
    assert r2['cells'] == ['wKCAPL_unscaled']


# ---------------------------------------------------------------------------
# the classes

def _co(errors):
    return {w: dict(error=float(e), matched_error=float(e)) for w, e in zip(T, errors)}


def test_specific_against_the_draws_on_planted_tables():
    arm = dict(d_stage=-0.05)
    draws = [dict(d_stage=x) for x in (-0.01, -0.02, -0.04, 0.0, 0.01)]
    arm_co = _co([4.0, 4.0, 4.0, 4.0])
    far, near = _co([5.0, 5.0, 5.0, 4.5]), _co([4.5, 4.5, 4.5, 4.5])
    draws_co = [far, far, far, near, far]
    s = M.specific_against_draws(arm, draws, arm_co, draws_co)
    assert s['beaten_strength'] == [True, True, False, True, True] and s['specific_strength_draws'] is True
    assert s['beaten_coresponse'] == [True, True, True, False, True] and s['specific_coresponse_draws'] is True
    assert s['specific_draws'] is True
    # three read, one missed: four of five still reachable on strength (None); on the co-response two beaten
    s = M.specific_against_draws(arm, draws[1:4], arm_co, draws_co[1:4])
    assert s['n_beaten_strength'] == 2 and s['specific_strength_draws'] is None
    # two missed: four of five no longer reachable
    s = M.specific_against_draws(arm, [dict(d_stage=-0.04), dict(d_stage=-0.06)], arm_co, [near, near])
    assert s['specific_strength_draws'] is False and s['specific_coresponse_draws'] is False
    assert s['specific_draws'] is False
    # exactly at the bar is not beyond it
    s = M.specific_against_draws(dict(d_stage=-0.04), [dict(d_stage=-0.02)] * 5, arm_co, [near] * 5)
    assert s['specific_strength_draws'] is False
    # three draws in a local APL: beyond every one
    s = M.specific_against_draws(arm, draws[:3], arm_co, draws_co[:3], n_total=3, n_of=3)
    assert s['specific_strength_draws'] is False
    s = M.specific_against_draws(arm, [draws[0], draws[1], draws[3]], arm_co, [far, far, far], n_total=3, n_of=3)
    assert s['specific_strength_draws'] is True and s['specific_coresponse_draws'] is True


def test_draws_do_it_too_and_the_near_tie():
    assert M.draws_do_it_too(-0.02, [-0.015, -0.01, -0.012, -0.008, -0.01]) is True      # mean -0.011 <= -0.01
    assert M.draws_do_it_too(-0.02, [-0.005, -0.01, 0.0, -0.008, -0.01]) is False
    assert M.draws_do_it_too(-0.02, [-0.01] * 4) is None                                  # a draw unread
    assert M.draws_do_it_too(0.06, [0.05, 0.04]  , n_total=2) is True
    assert M.draws_do_it_too(0.06, [0.01, 0.02], n_total=2) is False
    assert M.draws_do_it_too(0.0, [0.0] * 5) is None
    assert M.near_tie(False, False) is True and M.near_tie(True, False) is False
    assert M.near_tie(False, True) is False and M.near_tie(None, False) is None


def test_nearest_median_and_the_gates():
    assert M.nearest_median({'P1': -0.03, 'P2': -0.01, 'P3': 0.0, 'P4': -0.02, 'P5': 0.01}) == 'P2'
    assert M.nearest_median({'P1': 1.0, 'P2': 3.0}) == 'P1'                               # a tie to the first
    assert M.gate_1b({'draws_too_strength': None}) is None
    assert M.gate_1b({'draws_too_strength': False})['open'] is True
    assert M.gate_1b({'draws_too_strength': True})['open'] is False
    row = lambda **k: {**dict(scored=True, moves_strength=False, moves_coresponse=False, costs=False), **k}
    rows = {'F-Cr-kcapl-d1': row(moves_strength=True, specific_strength_draws=None),
            'F-Cr-kcapl-d2': row(), 'F-C-aplkc-d1': row(), 'F-C-aplkc-d2': row()}
    ch = M.step2_choice(rows)
    assert ch['cr'] is None                                      # dose 1 moves; its draws are not all read
    assert ch['ck'] == dict(arm=None, dose=None, why=ch['ck']['why'])
    rows['F-Cr-kcapl-d1'] = row(moves_strength=True, specific_strength_draws=False)
    rows['F-Cr-kcapl-d2'] = row(moves_strength=True, specific_strength_draws=True)
    rows['F-C-aplkc-d2'] = row(moves_coresponse=True, costs=True, specific_coresponse_draws=True)
    rows['F-C-aplkc-d1'] = row(moves_coresponse=True, specific_coresponse_draws=True)
    ch = M.step2_choice(rows)
    assert ch['cr']['arm'] == 'F-Cr-kcapl-d2' and ch['ck']['arm'] == 'F-C-aplkc-d1'
    reads = M.step2_reads('F-Cr-kcapl-d2', 'F-P4r-kcapl-d2', True, ('real', 'P1', 'P2', 'M1'),
                          ('real', 'P1', 'P2', 'M1') + T, T)
    assert len(reads) == 36
    assert ('A1-Cr-kcapl-d2', 'megamat', 'M3') in reads and ('F-P4r-kcapl-d2', 'validation2', 'P3') in reads
    assert sum(1 for a, p, _ in reads if p in M.STEP2_PANELS and a == 'F-Cr-kcapl-d2') == 24
    assert len(M.step2_reads('F-C-aplkc-d1', 'F-P2-aplkc-d1', False, ('real', 'P1', 'P2', 'M1'),
                             ('real', 'P1', 'P2', 'M1') + T, T)) == 32


def test_outcome_letter():
    row = lambda **k: {**dict(scored=True, moves_strength=False), **k}
    rows = {'F-Cr-kcapl-d1': row(draws_too_strength=True), 'F-Cr-kcapl-d2': row(draws_too_strength=False)}
    assert M.outcome_letter(True, True, rows, {})['letter'] == 'z'
    assert M.outcome_letter(False, False, rows, {})['letter'] == 'z'
    assert M.outcome_letter(False, True, rows, {})['letter'] == 'c'                 # dose 1 when neither moves
    rows['F-Cr-kcapl-d1'] = row(draws_too_strength=False)
    assert M.outcome_letter(False, None, rows, {})['letter'] == 'd'
    rows['F-Cr-kcapl-d1'] = row(draws_too_strength=None)
    assert M.outcome_letter(False, True, rows, {})['letter'] == 'waits on step 1'
    rows['F-Cr-kcapl-d1'] = row(moves_strength=True, specific_strength_draws=True)
    assert M.outcome_letter(False, True, rows, {})['letter'] == 'waits on step 2'
    assert M.outcome_letter(False, True, rows, {'F-Cr-kcapl-d1': dict(cls='holds')})['letter'] == 'a'
    assert M.outcome_letter(False, True, rows, {'F-Cr-kcapl-d1': dict(cls='megamat only')})['letter'] == 'b'
    rows['F-Cr-kcapl-d1'] = row(moves_strength=True, specific_strength_draws=False, draws_too_strength=False)
    assert M.outcome_letter(False, True, rows, {})['letter'] == 'd'
    rows['F-Cr-kcapl-d2'] = dict(scored=False)
    assert M.outcome_letter(False, True, rows, {})['letter'] == 'waits on step 1'


def test_record_check_and_the_readings_of_record():
    recorded = {'F-Cr-kcapl-d1': dict(stage_error=1.0335, d_stage=-0.0159, specific=None),
                'L0-Cr-kcapl-d1': dict(stage_error=1.0288, d_stage=-0.0230, specific=False)}
    here = {'F-Cr-kcapl-d1': dict(stage_error=1.03355, d_stage=-0.0159),
            'L0-Cr-kcapl-d1': dict(stage_error=1.0288, d_stage=-0.0230)}
    rc = M.record_check(here, recorded)
    assert rc['ok'] is True and rc['max_abs_diff'] == pytest.approx(5e-5)
    here['L0-Cr-kcapl-d1']['d_stage'] = -0.0250
    assert M.record_check(here, recorded)['ok'] is False
    assert M.record_check({}, recorded)['ok'] is None
    r = M.reading_of_record('L0-Cr-kcapl-d1', dict(specific_record=False, specific_draws=True), recorded['L0-Cr-kcapl-d1'])
    assert r['verdict'] == 'turns' and r['control_of_record'] == 'L0-Pr-kcapl-d1'
    r = M.reading_of_record('F-Cr-kcapl-d1', dict(specific_record=False, specific_draws=False), recorded['F-Cr-kcapl-d1'])
    assert r['verdict'] == 'stands' and r['specific_of_record'] is None and r['specific_of_record_here'] is False
    assert M.reading_of_record('F-Cr-kcapl-d1', dict(specific_record=False, specific_draws=None), {})['verdict'] == 'waits'


# ---------------------------------------------------------------------------
# part I's record

def test_identity_record():
    idx = pd.Index([11, 12], name='kc_id')
    frame = lambda x: pd.DataFrame(x, index=idx, columns=['2h', 'IaA'])
    out = {c: {'spike_counts': frame([[1, 0], [2, 3]]), 'responses': frame([[1, 0], [1, 1]])} for c in ('on', 'off')}
    built = SimpleNamespace(info={'e183_weights_sha256': {'wKCAPL_unscaled': 'a', 'wAPLKC_unscaled': 'b'}})
    rr = dict(out=out, params={'x': 1.0}, params_off={'x': 2.0}, hold=dict(thr_factor=1.0, apl_factor=1.01, n_sims=7),
              built=built)
    saved = SimpleNamespace(tag='F-Cr-kcapl-d1_megamat_P3', source='disco', conditions=out,
                            info=dict(params={'x': 1.0}, params_off={'x': 2.0}, host='disco',
                                      hold=dict(thr_factor=1.0, apl_factor=1.01, n_sims=7),
                                      e183_weights_sha256={'wKCAPL_unscaled': 'a', 'wAPLKC_unscaled': 'c'}))
    rec = M.identity_record(rr, saved)
    assert rec['exact'] and all(v == 0 for v in rec['differ'].values())
    assert rec['weights_sha256_equal_saved'] == {'wAPLKC_unscaled': False, 'wKCAPL_unscaled': True}
    out2 = {c: dict(out[c]) for c in out}
    out2['on'] = dict(out['on'], spike_counts=frame([[1, 0], [2, 4]]))
    assert not M.identity_record(dict(rr, out=out2), saved)['exact']
    assert not M.identity_record(dict(rr, params={'x': 1.5}), saved)['exact']


def test_identity_state_keyed_by_the_lock(monkeypatch):
    monkeypatch.setattr(M, 'fresh', lambda *d: None)
    lock = dict(sha256='abc')
    assert M.identity_state(lock) == 'missing'
    M._write_json(M.identity_path(), dict(lock_sha256='abc', exact=True))
    assert M.identity_state(lock) == 'exact'
    assert M.identity_state(dict(sha256='other')) == 'missing'
    M._write_json(M.identity_path(), dict(lock_sha256='abc', exact=False))
    assert M.identity_state(lock) == 'failed'


def test_lane_needs_the_lock_and_part_i(monkeypatch):
    with pytest.raises(PermissionError):
        M.part_read('atlas-1')
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(sha256='abc', arms=M._arms_json(),
                                                                         step1=list(M.STEP1), step1b=list(M.STEP1B)))
    monkeypatch.setattr(M, 'fresh', lambda *d: None)
    logs = []
    assert M.part_read('atlas-1', log=logs.append) == 0 and 'part I' in logs[0]
    M._write_json(M.identity_path(), dict(lock_sha256='abc', exact=False))
    with pytest.raises(RuntimeError):
        M.part_read('atlas-1')


# ---------------------------------------------------------------------------
# the score's refusal on a done read that does not load

def test_unloaded_lists_done_reads_without_values():
    done = {M.read_tag('F-P1r-kcapl-d1', w) for w in T} | {M.read_tag('F-P2r-kcapl-d1', w) for w in T[:2]}
    got = {w: dict(stage=1.0) for w in T}
    assert M.unloaded(done, {'F-P1r-kcapl-d1': got}, T) == []
    assert M.unloaded(done, {}, T) == [M.read_tag('F-P1r-kcapl-d1', w) for w in T]   # P2r half read: not yet asked
    assert M.arms_with_reads(done) == ['F-P1r-kcapl-d1', 'F-P2r-kcapl-d1']


def test_the_score_refuses_on_an_unloaded_done_read(monkeypatch):
    """A read done in the reads table whose run does not load (atlas's cached 'not found') stops the score before
    anything is written."""
    from experiments import E187_glomerulus_gains_local_apl as E187
    done = [M.read_tag('F-P1r-kcapl-d1', w) for w in T]
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(sha256='abc', record={}))
    monkeypatch.setattr(M, 'reads_table', lambda: pd.DataFrame({'tag': done}))
    monkeypatch.setattr(M, 'fresh', lambda *d: None)
    monkeypatch.setattr(E187, 'load_base_run', lambda pt, claw_after=False: None)

    class FakeF:
        VARIANT_LOADERS = {}

        @staticmethod
        @contextmanager
        def paths(out=None):
            yield

        @classmethod
        def register_variant(cls, name, loader):
            cls.VARIANT_LOADERS[name] = loader

    @contextmanager
    def family():
        yield FakeF
    monkeypatch.setattr(M, '_family_module', family)
    # every name scores but the draw read on T, whose runs do not load
    monkeypatch.setattr(M, 'megamat_scores', lambda F, names, log=print: ({n: {w: dict(stage=1.0) for w in T}
                                                                           for n in names if n != 'F-P1r-kcapl-d1'},
                                                                          {}, {}, {}))
    with pytest.raises(RuntimeError, match='did not load'):
        M.part_score(log=lambda *a: None)
    assert not (M.out_dir() / 'score.json').exists() and not (M.out_dir() / 'gates.json').exists()
    assert FakeF.VARIANT_LOADERS == {}                        # the loaders are taken out again


def test_loader_freshens_and_refuses_another_lock(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    calls = []
    monkeypatch.setattr(M, 'fresh', lambda *d: calls.append(tuple(map(str, d))))
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(sha256='abc', arms=M._arms_json()))
    run = SimpleNamespace(info=dict(lock_sha256='other', spec=M._arms_json()['F-P1r-kcapl-d1']))
    monkeypatch.setattr(R, 'load_step3_run', lambda tag, dirs=None: run)
    pt = SimpleNamespace(arm='F-P1r-kcapl-d1', panel='megamat', wiring='P3', half='held')
    assert M.load_variant_run(pt) is None and calls[0] == tuple(map(str, M.read_dirs()))
    run.info['lock_sha256'] = 'abc'
    assert M.load_variant_run(pt) is run


def test_lock_json_of_arms_round_trips():
    assert json.loads(json.dumps(M._arms_json())) == M._arms_json()
    assert all('_' not in a for a in M.ARMS)


def test_entry_text(tmp_path):
    p = tmp_path / 'experiment_priorities.md'
    p.write_text('## Priority list\n\n1. **E188 — The permuted control.**\n\n   body\n\n   Status: claimed\n\n'
                 '2. **E999 — next**\n')
    assert M.entry_text(p) == '1. **E188 — The permuted control.**\n\n   body\n'


def test_write_variants_one_row_per_archived_run(tmp_path):
    """The archive's table: one row per read/<tag>_run.json, with the step it was read in, a draw's seed and its file's
    sha256, and the reads' columns; a run with no row in the reads is refused."""
    arch = tmp_path / 'archive'
    (arch / 'read').mkdir(parents=True)
    tags = [M.read_tag('F-P1r-kcapl-d1', 'P3'), M.read_tag('L0-P2r-kcapl-d1', 'M2'), M.read_tag('F-C-aplkc-d2', 'real'),
            M.read_tag('F-C-aplkc-d2', 'P1', 'apl16'), M.read_tag('F-P5-aplkc-d2', 'M3', 'validation2')]
    for t in tags:
        (arch / 'read' / f'{t}_run.json').write_text(json.dumps(dict(
            tag=t, model='C2', reading='read', hold_form='E139', start_run=t.rsplit('_', 1)[1])))
    tried = [dict(seed=11, kept=True, name='P1'), dict(seed=12, kept=False), dict(seed=13, kept=True, name='P2'),
             dict(seed=14, kept=True, name='P3'), dict(seed=15, kept=True, name='P4'), dict(seed=16, kept=True, name='P5')]
    M._write_json(M.out_dir() / 'draws.json', dict(tried=tried))
    prof = {t: json.dumps({M.parse_tag(t)[0].split('-')[1].rstrip('r'): 'sha-' + t}) for t in tags}
    reads = pd.DataFrame(dict(tag=tags, apl_factor=[1.1, 0.9, 1.0, 1.02, 1.05], fixed_thr=50.0, host='h', lane='h-1',
                              profiles_sha256=[prof[t] for t in tags]))
    reads.to_csv(M.out_dir() / 'reads_h_h-1.csv', index=False)
    df = M.write_variants(arch).set_index('tag')
    assert sorted(df.index) == sorted(tags) and (M.out_dir() / 'variants.csv').exists()
    assert df['step'].to_dict() == {tags[0]: '1', tags[1]: '1b', tags[2]: '2', tags[3]: '2', tags[4]: '2'}
    assert df.loc[tags[0], 'sign'] == -1 and df.loc[tags[2], 'sign'] == 1
    assert df.loc[tags[0], 'seed'] == 11 and df.loc[tags[1], 'seed'] == 13 and df.loc[tags[4], 'seed'] == 16
    assert pd.isna(df.loc[tags[2], 'seed'])                     # C is no draw
    assert df.loc[tags[1], 'context'] == 'L0' and df.loc[tags[3], 'panel'] == 'apl16'
    assert df.loc[tags[0], 'profile_sha256'] == 'sha-' + tags[0] and df.loc[tags[1], 'apl_factor'] == 0.9
    assert 'seed 11' in df.loc[tags[0], 'kind_words'] and 'in L0' in df.loc[tags[1], 'kind_words']
    (arch / 'read' / 'F-P2r-kcapl-d1_megamat_P4_run.json').write_text(json.dumps(dict(tag='F-P2r-kcapl-d1_megamat_P4')))
    with pytest.raises(ValueError, match='no row in the reads'):
        M.write_variants(arch)


def test_write_writeup_from_saved_reads(monkeypatch):
    """The write-up's two tables: the family's and each step 2 arm's (score.json's `step2`, read in full) APL16 rows
    with `name`, and the APL effect per name and wiring, on the eight wirings, from saved reads; score.json is not
    written again; a name whose eight reads do not all load is refused with nothing written, and so is a score with no
    step 2 arm read in full."""
    from experiments import E136_stage_population_fit as F0
    from experiments import E139_normalization_ladder as E139
    W8 = M._wirings('all')
    arm = 'F-C-aplkc-d2'
    sc = dict(step2={arm: dict(arm=arm, complete=True), 'F-Cr-kcapl-d1': dict(arm='F-Cr-kcapl-d1', complete=False)})
    M._write_json(M.out_dir() / 'score.json', sc)
    before = (M.out_dir() / 'score.json').read_bytes()
    missing = set()

    class FakeF:
        FAMILY = F0.FAMILY
        VARIANT_LOADERS = {}
        ReadPoint = F0.ReadPoint

        @staticmethod
        @contextmanager
        def paths(out=None):
            yield

        @classmethod
        def register_variant(cls, name, loader):
            cls.VARIANT_LOADERS[name] = loader

        @staticmethod
        def load_read(pt):
            assert pt.panel == 'apl16' and pt.half is None
            return None if (pt.arm, pt.wiring) in missing else SimpleNamespace(arm=pt.arm, wiring=pt.wiring)

        @classmethod
        def apl16_rows(cls, v):
            assert v == F0.FAMILY or v in cls.VARIANT_LOADERS
            return pd.DataFrame([dict(arm=v, wiring=w, rate_on=0.068, rate_rho_on=0.5 + 0.01 * i, cal_loss=0.06)
                                 for i, w in enumerate(W8) if (v, w) not in missing])

    @contextmanager
    def family():
        yield FakeF
    monkeypatch.setattr(M, '_family_module', family)
    monkeypatch.setattr(E139, 'run_outputs', lambda run: run)
    monkeypatch.setattr(E139, 'apl_effect_parts', lambda o: dict(
        mean_effect=0.17, z8_pattern=0.05 + (0.01 if o.arm == arm else 0.0), z8_sd_ratio=1.0))
    out = M.write_writeup(log=lambda *a: None)
    apl, eff = pd.read_csv(out['apl16']), pd.read_csv(out['apl_effect'])
    assert out['apl16'].name == 'writeup_apl16.csv' and out['apl_effect'].name == 'writeup_apl_effect.csv'
    assert len(apl) == 16 and apl.groupby('name').size().to_dict() == {'family': 8, arm: 8}
    assert list(apl.columns[:2]) == ['arm', 'wiring'] and apl.columns[-1] == 'name'
    assert (apl.arm == apl.name).all() and list(apl[apl.name == arm].wiring) == list(W8)
    assert list(eff.columns[:2]) == ['name', 'wiring'] and len(eff) == 16
    assert eff[eff.name == arm].z8_pattern.tolist() == pytest.approx([0.06] * 8)
    assert FakeF.VARIANT_LOADERS == {}                        # the loader is taken out again
    assert (M.out_dir() / 'score.json').read_bytes() == before
    # a read that does not load: refused, the tables of before kept
    for p in out.values():
        p.unlink()
    missing.add((arm, 'M2'))
    with pytest.raises(RuntimeError, match='not 8 wirings loaded'):
        M.write_writeup(log=lambda *a: None)
    assert not any(p.exists() for p in out.values())
    M._write_json(M.out_dir() / 'score.json', dict(step2={arm: dict(arm=arm, complete=False)}))
    with pytest.raises(FileNotFoundError, match='no step 2 arm'):
        M.write_writeup(log=lambda *a: None)
