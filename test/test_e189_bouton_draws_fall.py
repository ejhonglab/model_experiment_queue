"""Tests of experiments/E189_bouton_draws_fall.py (E189, the permuted draws' fall at APL->bouton read on the other flies,
wirings and panels), on planted values, wirings, simulators and files: the counted profiles (Ev evens the means, Sh
squares them, a K draw is a permutation of them), the hold at the boutons (zero scores give factors of 1; it moves only
the APL->bouton scale), the classes, gates and outcome on planted tables, a draw's weights against E188's and the
screen's, the lock check and step 1's read list. No model is run."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E189_bouton_draws_fall as M

T = ('P3', 'P4', 'M2', 'M3')
S = ('real', 'P1', 'P2', 'M1')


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


# ---------------------------------------------------------------------------
# the counted profiles

def _boutons(n_glom=36, seed=3):
    """Planted APL->bouton weights: n_glom driven glomeruli 'G00'.. with 2 to 9 boutons each ('G00' with all weights 0,
    as DC4), and two undriven glomeruli; indexed (glomerulus, pn_id, bouton_id) as the family's wAPLPN."""
    rng = np.random.default_rng(seed)
    glom, w = [], []
    names = [f'G{i:02d}' for i in range(n_glom)] + ['U1', 'U2']
    for i, g in enumerate(names):
        k = int(rng.integers(2, 10))
        glom += [g] * k
        w += [0.0] * k if g == 'G00' else list(rng.uniform(0.0, 3.0, k) * rng.uniform(0.2, 3.0))
    idx = pd.MultiIndex.from_arrays([glom, list(range(len(glom))), list(range(len(glom)))],
                                    names=['glomerulus', 'pn_id', 'bouton_id'])
    return pd.Series(w, index=idx), names[:n_glom]


def test_ev_makes_the_36_means_equal_and_sh_squares_them():
    w, driven = _boutons()
    m = M.counted_means(w, driven)
    assert len(m) == 36 and m['G00'] == 0.0 and (m.drop('G00') > 0).all()
    ev = M.evened_profile(m)
    after = M.means_after(w, ev)
    have = [g for g in driven if m[g] > 0]
    x = after.reindex(have).to_numpy()
    assert np.allclose(x, x[0], rtol=1e-12) and after['G00'] == 0.0 and ev['G00'] == 0.0
    sh = M.sharpened_profile(m)
    after = M.means_after(w, sh)
    ratio = after.reindex(have).to_numpy() / m.reindex(have).to_numpy() ** 2
    assert np.allclose(ratio, ratio[0], rtol=1e-12) and sh['G00'] == 0.0
    # undriven glomeruli score 0: their boutons keep their weights up to the one normalizing constant
    after_u = M.means_after(w, ev)[['U1', 'U2']].to_numpy()
    before_u = w.groupby(level='glomerulus').mean()[['U1', 'U2']].to_numpy()
    assert np.allclose(after_u / before_u, (after_u / before_u)[0])


def test_a_k_draw_is_a_permutation_of_the_36_means():
    from analyses import E183_step0 as S0
    w, driven = _boutons()
    m = M.counted_means(w, driven)
    for seed in M.K_SEEDS.values():
        d = M.dealt_means(m, driven, seed)
        assert sorted(d.to_numpy()) == sorted(m.to_numpy())          # the 36 means, dealt again
        assert d['G00'] == 0.0                                       # DC4's zero stays where it is
        have = [g for g in driven if m[g] > 0]
        assert d.reindex(have).equals(S0.permuted_profile(m, have, seed).reindex(have).rename('mean'))
        assert (d.reindex(have).to_numpy() != m.reindex(have).to_numpy()).sum() > 25    # dealt to other glomeruli
        after = M.means_after(w, M.dealt_profile(m, driven, seed))
        ratio = after.reindex(have).to_numpy() / d.reindex(have).to_numpy()
        assert np.allclose(ratio, ratio[0], rtol=1e-12) and after['G00'] == 0.0
    assert not M.dealt_means(m, driven, M.K_SEEDS['K1']).equals(M.dealt_means(m, driven, M.K_SEEDS['K2']))


def test_drive_profile_and_own_profiles():
    w, driven = _boutons()
    m = M.counted_means(w, driven)
    drive = pd.Series(np.linspace(1.0, 8.0, 38), index=driven + ['U1', 'U2'])
    d = M.drive_profile(drive, driven)
    assert list(d.index) == driven and abs(d.mean()) < 1e-12 and abs(d.std(ddof=0) - 1.0) < 1e-12
    own = M.own_profiles(m, drive, driven)
    assert list(own) == ['D', 'Ev', 'Sh', 'K1', 'K2']
    # files in the screen's format read back exactly
    from experiments import E183_glomerulus_apl_screen as E183
    files = M.write_own_profiles(own, driven + ['U1', 'U2'])
    for n, p in own.items():
        back = E183.load_profile(n, root=M.profiles_dir())
        assert np.allclose(back.reindex(driven).to_numpy(), p.reindex(driven).to_numpy(), rtol=1e-13, atol=1e-15)
        assert back[['U1', 'U2']].eq(0.0).all() and files[n]['sha256']
        assert files[n]['scores'] == {str(g): float(v) for g, v in back.items()}
    with pytest.raises(RuntimeError):                               # a file of record is not overwritten
        M.write_own_profiles({'Ev': own['Sh']}, driven + ['U1', 'U2'])


# ---------------------------------------------------------------------------
# the hold at the boutons

class _Sim:
    """A planted simulator: responses fall with the threshold and with each APL scale (APL->bouton more weakly); the
    calls are recorded."""
    def __init__(self):
        self.calls = []

    def __call__(self, p):
        self.calls.append(dict(p))
        drive = 1.0 / (p['fixed_thr'] * (1.0 + p['wAPLKC_scale'] + 0.5 * p['wAPLPN_scale'] + 0.1 * p['wKCAPL_scale']))
        x = np.linspace(0.0, 1.0, 400).reshape(40, 10)
        r = pd.DataFrame((x < drive).astype(float))
        return r, r * 3


P0 = dict(fixed_thr=2.0, wAPLKC_scale=0.6, wKCAPL_scale=0.8, wAPLPN_scale=0.4, wPNAPL_scale=0.7)


def _counts(sim, p):
    on = int(sim(p)[0].to_numpy().sum())
    off = int(sim(dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0))[0].to_numpy().sum())
    return off, on


def test_held_at_the_boutons_with_zero_scores_gives_a_factor_of_1():
    sim = _Sim()
    off, on = _counts(sim, P0)
    h = M.hold_boutons(SimpleNamespace(sim=sim), P0, (off, on), 400, label='test')
    assert h['thr_factor'] == 1.0 and h['apl_factor'] == 1.0 and h['params'] == P0
    assert not h['at_bound_thr'] and not h['at_bound_apl']


def test_the_bouton_hold_moves_only_the_apl_to_bouton_scale():
    from experiments import E161_kc_specific_gains as E161
    hf = M.hold_form('bouton')
    assert hf['tied_on'] == ('wAPLPN_scale',)
    assert {k: v for k, v in hf.items() if k != 'tied_on'} == \
        {k: v for k, v in E161.HOLD_FORMS['E139'].items() if k != 'tied_on'}
    assert M.hold_form('family') == E161.HOLD_FORMS['E139']
    sim = _Sim()
    off, on = _counts(sim, P0)
    h = M.hold_boutons(SimpleNamespace(sim=sim), P0, (off, on - 15), 400, label='test')
    p = h['params']
    assert h['apl_factor'] > 1.0 and p['wAPLPN_scale'] == pytest.approx(P0['wAPLPN_scale'] * h['apl_factor'])
    for k in ('wAPLKC_scale', 'wKCAPL_scale', 'wPNAPL_scale'):
        assert p[k] == P0[k]
    assert h['params_off']['wAPLKC_scale'] == 0.0 and h['params_off']['wAPLPN_scale'] == 0.0


def test_identity_b_record():
    idx = pd.Index([11, 12], name='kc_id')
    frame = lambda x: pd.DataFrame(x, index=idx, columns=['2h', 'IaA'])
    out = {c: {'spike_counts': frame([[1, 0], [2, 3]]), 'responses': frame([[1, 0], [1, 1]])} for c in ('on', 'off')}
    start = SimpleNamespace(tag='megamat_held_P3', source='E134:step3', conditions=out)
    rr = dict(out=out, start_run=start, targets=(3, 3, 0.75, 0.75), params=dict(x=1.0), start_params=dict(x=1.0),
              hold=dict(thr_factor=1.0, apl_factor=1.0, n_sims=2))
    rec = M.identity_b_record(rr, True)
    assert rec['exact'] and all(v == 0 for v in rec['differ'].values())
    assert not M.identity_b_record(rr, False)['exact']
    assert not M.identity_b_record(dict(rr, hold=dict(thr_factor=1.0, apl_factor=1.0000001, n_sims=3)), True)['exact']
    out2 = {c: dict(out[c]) for c in out}
    out2['off'] = dict(out['off'], responses=frame([[1, 1], [1, 1]]))
    assert not M.identity_b_record(dict(rr, out=out2), True)['exact']


# ---------------------------------------------------------------------------
# the arms, step 1's reads, the weights

def test_step1_has_80_reads_in_the_entrys_order():
    jobs = M.planned_reads('1')
    assert len(jobs) == 80 and {p for _, p, _ in jobs} == {'megamat'}
    assert jobs[:8] == [(a, 'megamat', w) for a in ('F-P1-aplbouton-d1', 'F-P2-aplbouton-d1') for w in S]
    order = [a for a, _, _ in jobs[8::4]]
    assert order[:2] == ['Fb-P1-aplbouton-d1', 'Fb-P2-aplbouton-d1']
    assert order[2:5] == [f'F-P{k}-aplbouton-d1' for k in (3, 4, 5)]
    assert order[5:10] == [f'F-P{k}r-aplbouton-d1' for k in range(1, 6)]
    assert order[10:12] == ['F-Cr-aplbouton-d1', 'F-Dr-aplbouton-d1']
    assert order[12:16] == ['F-Ev-aplbouton-raw', 'F-Sh-aplbouton-raw', 'F-K1-aplbouton-raw', 'F-K2-aplbouton-raw']
    assert order[16:] == ['F-P1-aplbouton-d2', 'F-P2-aplbouton-d2']
    assert [w for _, _, w in jobs[8:]] == list(T) * 18
    assert M.planned_reads('1b') == [] and M.planned_reads('2') == []
    g = {'1b': {'reads': [['F-P3-aplbouton-d1', 'megamat', 'real']]},
         '2': {'reads': [['F-P3-aplbouton-d1', 'apl16', 'M3'], ['A1-P3-aplbouton-d1', 'megamat', 'P3']]}}
    assert M.planned_reads('1b', gates=g) == [('F-P3-aplbouton-d1', 'megamat', 'real')]
    assert M.planned_reads('2', gates=g)[1] == ('A1-P3-aplbouton-d1', 'megamat', 'P3')
    for a, p, w in jobs:
        assert M.parse_tag(M.read_tag(a, w, p)) == (a, p, w)
    with pytest.raises(ValueError):
        M.read_tag('F-C-aplbouton-d1', 'P3')                         # an arm of record is not read again
    with pytest.raises(ValueError):
        M.read_tag('A1-P3-aplbouton-d1', 'P3', 'apl16')               # twins on megamat only
    # the arms: holds, profiles, signs, the twins
    a = M.ARMS
    assert a['Fb-P1-aplbouton-d1'].hold == 'bouton' and a['F-P1-aplbouton-d1'].hold == 'family'
    assert a['F-Cr-aplbouton-d1'].profile == 'C' and a['F-Cr-aplbouton-d1'].sign == -1
    assert a['F-Dr-aplbouton-d1'].profile == 'D' and a['F-Dr-aplbouton-d1'].dose == 'd1'
    assert a['F-Ev-aplbouton-raw'].dose == 'raw'
    assert M.TWINS['Fb-P2-aplbouton-d1'] == 'A1b-P2-aplbouton-d1' and M.ARMS['A1b-P2-aplbouton-d1'].hold == 'bouton'
    assert len(M.step2_reads('F-P3-aplbouton-d1', S + T, T)) == 28


def test_arms_of_record_are_their_sources_specs():
    from experiments import E183_glomerulus_apl_screen as E183
    from experiments import E187_glomerulus_gains_local_apl as E187
    from experiments import E188_permuted_control_redrawn as E188
    n = 0
    for a, s in M.ARMS.items():
        if s.source == 'E183':
            assert M.gain_spec(a).parts == E183.ARMS[a].parts
            n += 1
        elif s.source == 'E187':
            assert M.gain_spec(a).parts == E187.gain_spec(E187.ARMS[a].gain).parts
            n += 1
        elif s.source == 'E188':
            e = E188.ARMS[a]
            assert (e.profile, e.site, e.dose, e.sign, e.base, e.context) == (s.profile, s.site, s.dose, s.sign, s.base,
                                                                               'one')
            assert M.gain_spec(a).parts == E188.gain_spec(a).parts
            n += 1
    assert n == 9 + 1 + 22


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


def test_a_draws_weights_are_e188s_for_the_same_profile_site_and_dose(monkeypatch):
    from experiments import E183_glomerulus_apl_screen as E183
    from experiments import E188_permuted_control_redrawn as E188
    W, bw = _wiring()
    monkeypatch.setattr(E183, 'base_weights', lambda base, wiring: (bw, W))
    prof = {f'P{k}': pd.Series(dict(zip('ABCD', np.random.default_rng(k).normal(0, 1, 4)))) for k in range(1, 6)}
    prof['C'] = pd.Series({'A': 0.7, 'B': -0.3, 'C': 0.2, 'D': -1.1})
    # E188's two draws at APL->bouton: the same weights
    for a in ('F-P1-aplbouton-d1', 'F-P2-aplbouton-d1'):
        mine, _, _, rec = M.arm_weights(a, 'P3', profiles=prof)
        theirs, _, _, rec2 = E188.arm_weights(a, 'P3', profiles=prof)
        for cell in E183.CELLS:
            assert np.array_equal(mine[cell].to_numpy(), theirs[cell].to_numpy()), (a, cell)
        assert rec == rec2
    # every draw, reversed or not, at either dose, and held at the boutons: the screen's arm_weights of the same part
    for a in ('F-P3-aplbouton-d1', 'F-P4r-aplbouton-d1', 'F-P2-aplbouton-d2', 'Fb-P1-aplbouton-d1', 'F-Cr-aplbouton-d1',
              'A1-P5r-aplbouton-d1'):
        s = M.ARMS[a]
        spec = E183.ArmSpec(a, s.base, (E183.Part(s.profile, 'aplbouton', s.dose, s.sign),), 'x')
        mine, _, _, _ = M.arm_weights(a, 'P3', profiles=prof)
        theirs, _ = E183.arm_weights(spec, bw, W, prof)
        for cell in E183.CELLS:
            assert np.array_equal(mine[cell].to_numpy(), theirs[cell].to_numpy()), (a, cell)
        # only APL->bouton changes
        for cell in ('wAPLKC_unscaled', 'wKCAPL_unscaled', 'wPNAPL_unscaled'):
            assert np.array_equal(mine[cell].to_numpy(), bw[cell].to_numpy())
    # C reversed at the bouton site: C's multiplier with its sign changed; the held arm's weights are the draw's
    wr, _, _, rr = M.arm_weights('F-Cr-aplbouton-d1', 'P3', profiles=prof)
    wc, rc = E183.arm_weights(E183.ARMS['F-C-aplbouton-d1'], bw, W, prof)
    assert rr['parts'][0]['applied_multiplier'] == pytest.approx(-rc['parts'][0]['applied_multiplier'])
    wh, _, _, _ = M.arm_weights('Fb-P1-aplbouton-d1', 'P3', profiles=prof)
    wd, _, _, _ = M.arm_weights('F-P1-aplbouton-d1', 'P3', profiles=prof)
    assert np.array_equal(wh['wAPLPN_unscaled'].to_numpy(), wd['wAPLPN_unscaled'].to_numpy())


# ---------------------------------------------------------------------------
# the classes on planted tables

def _vals(stages):
    return {w: dict(stage=float(x)) for w, x in zip(T, stages)}


def test_fall_class_and_adds_to_the_fitted_model():
    base = _vals([1.05, 1.04, 1.06, 1.05])
    c = M.fall_class(_vals([1.02, 1.01, 1.03, 1.02]), base)
    assert c['change'] == pytest.approx(-0.03) and c['confirmed'] is True
    c = M.fall_class(_vals([1.04, 1.03, 1.05, 1.04]), base)          # -0.010: under the bar
    assert c['confirmed'] is False
    c = M.fall_class(_vals([0.92, 1.05, 1.07, 1.06]), base)          # -0.025 but noisy: not beyond twice the SE
    assert c['change'] == pytest.approx(-0.025) and c['confirmed'] is False
    assert M.fall_class({w: dict(stage=1.0) for w in T[:3]}, base)['confirmed'] is None
    a1 = _vals([0.93, 0.94, 0.935, 0.93])
    x = M.adds_to_fitted(_vals([0.90, 0.905, 0.91, 0.90]), a1)
    assert x['adds'] is True and x['value'] == pytest.approx(0.90375)
    assert M.adds_to_fitted(_vals([0.92, 0.92, 0.92, 0.92]), a1)['adds'] is False
    assert M.adds_to_fitted({}, a1) is None


def test_the_set_classes():
    assert M.falls_as_a_set([-0.027, -0.042, -0.01, 0.005, -0.03]) is True
    assert M.falls_as_a_set([-0.027, -0.042, 0.01, 0.005, -0.03]) is False     # only three below zero
    assert M.falls_as_a_set([-0.01, -0.01, -0.01, -0.01, -0.01]) is False     # mean -0.010
    assert M.falls_as_a_set([-0.05, -0.05, None, -0.05, -0.05]) is None
    assert M.a_direction([-0.03, -0.04, -0.01, 0.01, -0.02], [0.02, 0.01, 0.01, -0.01, -0.01]) is True
    assert M.a_direction([-0.03, -0.04, -0.01, 0.01, -0.02], [-0.02, 0.01, 0.01, -0.01, -0.01]) is False
    assert M.a_direction([-0.03, None, -0.01, 0.01, -0.02], [0.02] * 5) is None
    # the hold's: keeps less than half of its fall of record
    assert M.keeps_less_than_half(-0.010, -0.027) is True
    assert M.keeps_less_than_half(-0.020, -0.027) is False
    assert M.keeps_less_than_half(0.005, -0.042) is True
    assert M.keeps_less_than_half(-0.02, 0.01) is None and M.keeps_less_than_half(None, -0.03) is None
    # the scalar does as much: its fall at least the arm's less the bar
    assert M.scalar_does_as_much(-0.013, -0.030) is True
    assert M.scalar_does_as_much(-0.005, -0.030) is False
    assert M.scalar_does_as_much(-0.005, 0.01) is None


def _row(d_stage, d_a=None, moves=False, costs=False, no_class=False):
    return dict(scored=True, d_stage=d_stage, d_stage_T_a=d_a if d_a is not None else d_stage, moves_strength=moves,
                costs=costs, no_class=no_class)


def test_gates_on_planted_rows():
    rows = {a: _row(0.0) for a in M.STEP1_T}
    assert M.gate_1b({a: r for a, r in list(rows.items())[:-1]}) is None             # one arm not scored yet
    g = M.gate_1b(rows)
    assert g['open'] is False and g['arms'] == []
    movers = ['F-P3-aplbouton-d1', 'F-P1r-aplbouton-d1', 'F-Cr-aplbouton-d1', 'F-Ev-aplbouton-raw',
              'F-K1-aplbouton-raw', 'F-P1-aplbouton-d2', 'F-P2-aplbouton-d2', 'Fb-P1-aplbouton-d1']
    for i, a in enumerate(movers):
        rows[a] = _row(-0.03, d_a=-0.01 * i, moves=True)
    rows['F-P2-aplbouton-d2'] = _row(-0.03, d_a=-0.5, moves=True, costs=True)          # costs: not read on S
    rows['Fb-P1-aplbouton-d1'] = _row(-0.03, d_a=-0.6, moves=True, no_class=True)      # a hold at a bound
    g = M.gate_1b(rows)
    assert g['n_qualified'] == 6 and g['arms'] == ['F-P1-aplbouton-d2', 'F-K1-aplbouton-raw', 'F-Ev-aplbouton-raw',
                                                   'F-Cr-aplbouton-d1', 'F-P1r-aplbouton-d1', 'F-P3-aplbouton-d1']
    rows['F-P4-aplbouton-d1'] = _row(-0.03, d_a=-0.9, moves=True)
    g = M.gate_1b(rows)
    assert len(g['arms']) == 6 and g['arms'][0] == 'F-P4-aplbouton-d1' and 'F-P3-aplbouton-d1' not in g['arms']
    # step 2's gate: improves on the eight wirings and confirmed on the other half, the largest falls on S against a
    cands = ['F-P1-aplbouton-d1', 'F-P2-aplbouton-d1', 'F-P3-aplbouton-d1', 'F-Ev-aplbouton-raw', 'F-K1-aplbouton-raw']
    r2 = {'F-P1-aplbouton-d1': dict(improves_8=True, confirmed_T_a=True, d_stage_S_a=-0.01),
          'F-P2-aplbouton-d1': dict(improves_8=True, confirmed_T_a=False, d_stage_S_a=-0.09),
          'F-P3-aplbouton-d1': dict(improves_8=True, confirmed_T_a=True, d_stage_S_a=-0.03),
          'F-Ev-aplbouton-raw': dict(improves_8=False, confirmed_T_a=True, d_stage_S_a=-0.08),
          'F-K1-aplbouton-raw': dict(improves_8=True, confirmed_T_a=True, d_stage_S_a=-0.02)}
    g2 = M.gate_2(r2, cands)
    assert g2['arms'] == ['F-P3-aplbouton-d1', 'F-K1-aplbouton-raw', 'F-P1-aplbouton-d1']
    assert M.gate_2(r2, cands, n_max=2)['arms'] == ['F-P3-aplbouton-d1', 'F-K1-aplbouton-raw']
    assert M.gate_2({a: dict(improves_8=False) for a in cands}, cands)['open'] is False


def test_outcome_letter():
    assert M.outcome_letter(True, True, {}, {})['letter'] == 'z'
    assert M.outcome_letter(False, False, {}, {})['letter'] == 'z'
    assert M.outcome_letter(False, None, {}, {})['letter'] == 'waits on step 1'
    g = {'1b': dict(arms=['F-P3-aplbouton-d1'])}
    assert M.outcome_letter(False, True, g, {})['letter'] == 'waits on step 1b'
    g['2'] = dict(arms=[], why='none')
    assert M.outcome_letter(False, True, g, {})['letter'] == 'c'
    g['2'] = dict(arms=['F-P3-aplbouton-d1', 'F-K1-aplbouton-raw'])
    assert M.outcome_letter(False, True, g, {'F-P3-aplbouton-d1': dict(cls='megamat only')})['letter'] == \
        'waits on step 2'
    assert M.outcome_letter(False, True, g, {'F-P3-aplbouton-d1': dict(cls='megamat only'),
                                             'F-K1-aplbouton-raw': dict(cls='holds')})['letter'] == 'a'
    assert M.outcome_letter(False, True, g, {'F-P3-aplbouton-d1': dict(cls='megamat only'),
                                             'F-K1-aplbouton-raw': dict(cls='no change')})['letter'] == 'b'


def test_set_classes_and_e188s_sentence_on_planted_rows():
    rows = {a: dict(scored=True, d_stage=x) for a, x in zip(M.DRAW_ARMS, (-0.027, -0.042, -0.025, 0.004, -0.03))}
    rows.update({a: dict(scored=True, d_stage=x) for a, x in zip(M.REVERSE_ARMS, (0.01, -0.03, 0.02, -0.01, 0.015))})
    rows['Fb-P1-aplbouton-d1'] = dict(scored=True, d_stage=-0.005)
    rows['Fb-P2-aplbouton-d1'] = dict(scored=True, d_stage=-0.030)
    rows[M.EV_ARM] = dict(scored=True, d_stage=-0.03, moves_strength=True)
    rows['F-Cr-aplbouton-d1'] = dict(scored=True, d_stage=-0.03, moves_strength=True, confirmed_T_a=False)
    rows['F-Dr-aplbouton-d1'] = dict(scored=True, d_stage=0.0, moves_strength=False, confirmed_T_a=False)
    s = M.set_classes(rows, dict(scored=True, d_stage=-0.013))
    assert s['draws']['falls_as_a_set'] is True and s['reverses']['falls_as_a_set'] is False
    assert s['a_direction'] is True
    assert s['the_holds']['per_draw'] == {'F-P1-aplbouton-d1': True, 'F-P2-aplbouton-d1': False}
    assert s['the_holds']['both'] is False and s['ev_moves_strength'] is True
    assert s['directed']['F-Cr-aplbouton-d1']['moves_and_confirmed'] is False
    assert s['scalar']['does_as_much']['F-P1-aplbouton-d1'] is True
    assert s['scalar']['does_as_much']['F-P2-aplbouton-d1'] is False
    # (j): C costs and the draws fall: E188's sentence stands; where the draws cost too it turns
    j = M.cost_is_cs(0.064, [-0.027, -0.042, -0.025, 0.004, -0.03])
    assert j['verdict'] == 'stands' and j['draws_do_it_too'] is False
    assert M.cost_is_cs(0.064, [0.05, 0.04, 0.03, 0.06, 0.02])['verdict'] == 'turns'
    assert M.cost_is_cs(0.010, [-0.027, -0.042, -0.025, 0.004, -0.03])['verdict'] == 'turns'
    assert M.cost_is_cs(0.064, [-0.027, None, -0.025, 0.004, -0.03])['verdict'] == 'waits'


def test_record_check_is_e188s():
    rec = {'F-P1-aplbouton-d1': dict(stage_error=1.0225, d_stage=-0.0269, source='E188'),
           'E184-label1-aplbouton-x2': dict(d_stage=0.0026, source='E184')}
    here = {'F-P1-aplbouton-d1': dict(stage_error=1.0229, d_stage=-0.0270),
            'E184-label1-aplbouton-x2': dict(d_stage=0.0027)}
    r = M.record_check(here, rec)
    assert r['ok'] is True and r['missing'] == []
    here['F-P1-aplbouton-d1']['stage_error'] = 1.025
    assert M.record_check(here, rec)['ok'] is False
    assert M.record_check({}, rec)['ok'] is None


# ---------------------------------------------------------------------------
# the lock

def test_the_lock_check_refuses_a_differing_lock(monkeypatch, tmp_path):
    copy = tmp_path / 'E189_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    monkeypatch.setattr(M, 'fresh', lambda *d: None)
    with pytest.raises(PermissionError):
        M.require_lock(check_git=False)                             # no lock yet
    copy.write_text('{"a": 1}\n')
    with pytest.raises(PermissionError):
        M.require_lock(check_git=False)                             # no copy in the results folder
    M.lock_path().write_text('{"a": 1} \n')
    with pytest.raises(PermissionError):
        M.require_lock(check_git=False)                             # one byte differs
    M.lock_path().write_text('{"a": 1}\n')
    lk = M.require_lock(check_git=False)
    assert lk['a'] == 1 and len(lk['sha256']) == 64
    with pytest.raises(PermissionError):
        M.require_lock(check_git=True)                              # not committed


def test_a_lane_needs_the_lock_and_part_i(monkeypatch):
    with pytest.raises(PermissionError):
        M.part_read('viki-1')
    lock = dict(sha256='abc', arms=M._arms_json(), step1=list(M.STEP1),
                step1_reads=[list(x) for x in M.step1_reads()])
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(M, 'fresh', lambda *d: None)
    logs = []
    assert M.part_read('viki-1', log=logs.append) == 0 and 'part I' in logs[0]
    M._write_json(M.identity_path(), dict(lock_sha256='abc', A=dict(exact=True), B=dict(exact=False)))
    assert M.identity_state(lock) == 'failed'
    with pytest.raises(RuntimeError):
        M.part_read('viki-1')
    M._write_json(M.identity_path(), dict(lock_sha256='abc', A=dict(exact=True)))
    assert M.identity_state(lock) == 'missing'
    M._write_json(M.identity_path(), dict(lock_sha256='abc', A=dict(exact=True), B=dict(exact=True)))
    assert M.identity_state(lock) == 'exact' and M.identity_state(dict(sha256='other')) == 'missing'
    with pytest.raises(RuntimeError):                                # the lock's arms are not the code's
        M._same_arms(dict(lock, step1=list(M.STEP1)[::-1]))


def test_unloaded_lists_done_reads_without_values():
    done = {M.read_tag('F-P3-aplbouton-d1', w) for w in T} | {M.read_tag('F-P1-aplbouton-d1', w) for w in S}
    sc = dict(vals={'T_b': {'F-P3-aplbouton-d1': {}}, 'S_a': {}})
    assert M.unloaded(done, sc) == [M.read_tag('F-P1-aplbouton-d1', w) for w in S]
    sc['vals']['S_a']['F-P1-aplbouton-d1'] = {}
    assert M.unloaded(done, sc) == []


def test_lock_json_of_arms_round_trips():
    import json
    assert json.loads(json.dumps(M._arms_json())) == M._arms_json()


def test_entry_text(tmp_path):
    p = tmp_path / 'experiment_priorities.md'
    p.write_text('## Priority list\n\n1. **E189 — The draws.**\n   body\n\n   Status: claimed.\n'
                 '2. **E190 — next**\n')
    assert M.entry_text(p) == '1. **E189 — The draws.**\n   body\n'


# ---------------------------------------------------------------------------
# the score on planted values (no run is loaded)

STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')


def _planted_scores(names, changes, on_s=('family',)):
    """Planted readings: each name's per-wiring stage error 1.049 + its change (+0.001 per wiring, the same for every
    name, so that the per-wiring changes are equal), its stages 1 + its change; on S and the eight wirings only the names
    of `on_s`."""
    sc = dict(vals={}, level={}, common={}, co={})
    for rd, (wset, half) in M.READINGS.items():
        ws = {'T': T, 'S': S, 'all': S + T}[wset]
        sc['vals'][rd], sc['level'][rd], sc['common'][rd] = {}, {}, {}
        for n in names:
            if wset != 'T' and n not in on_s:
                continue
            d = changes.get(n, 0.0)
            v = {w: dict(stage=1.049 + d + 0.001 * i, **{s: 1.0 + d for s in STAGES}) for i, w in enumerate(ws)}
            sc['vals'][rd][n] = v
            sc['level'][rd][n] = {k: float(np.mean([v[w][k] for w in ws])) for k in ('stage', *STAGES)}
            sc['common'][rd][n] = dict(sc['level'][rd][n])
    sc['co'] = {n: {w: dict(error=5.3, matched_error=5.3, value=0.0) for w in T} for n in names}
    return sc


def test_the_score_writes_gate_1b_and_waits(monkeypatch):
    from contextlib import contextmanager
    done = [M.read_tag(a, w) for a in M.STEP1_T for w in T]
    changes = {a: 0.0 for a in M.STEP1_T}
    changes.update({'F-P1-aplbouton-d1': -0.027, 'F-P2-aplbouton-d1': -0.042, 'F-P3-aplbouton-d1': -0.031,
                    'F-P4-aplbouton-d1': -0.025, 'F-P5-aplbouton-d1': 0.004, 'Fb-P1-aplbouton-d1': -0.005,
                    'Fb-P2-aplbouton-d1': -0.03, 'F-Ev-aplbouton-raw': -0.05, 'F-K1-aplbouton-raw': 0.03,
                    'F-C-aplbouton-d1': 0.064, M.SCALAR: -0.013})
    lock = dict(sha256='abc', record=dict(values={'F-C-aplbouton-d1': dict(d_stage=0.064)}, tolerance=1e-3))
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(M, 'reads_table', lambda: pd.DataFrame({'tag': done}))
    monkeypatch.setattr(M, 'fresh', lambda *d: None)
    monkeypatch.setattr(M, 'identity_state', lambda lock=None: 'exact')
    monkeypatch.setattr(M, 'all_scores', lambda F, names, readings=None, log=print: _planted_scores(names, changes))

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
    res = M.part_score(log=lambda *a: None)
    assert FakeF.VARIANT_LOADERS == {}
    g = M._read_json(M.gates_path())
    # the movers at no cost on T against half b, largest falls on T against half a first (the same planted changes)
    assert g['1b']['arms'] == ['F-Ev-aplbouton-raw', 'F-P3-aplbouton-d1', 'Fb-P2-aplbouton-d1', 'F-P4-aplbouton-d1']
    assert g['1b']['reads'][:4] == [['F-Ev-aplbouton-raw', 'megamat', w] for w in S] and '2' not in g
    assert res['outcome']['letter'] == 'waits on step 1b' and res['record_check']['ok'] is True
    assert res['letters']['d'] is True and res['letters']['g'] is True
    assert res['sets']['the_holds']['per_draw'] == {'F-P1-aplbouton-d1': True, 'F-P2-aplbouton-d1': False}
    assert res['beside']['j']['T_b']['verdict'] == 'stands'
    assert res['arms'][M.SCALAR]['d_stage'] == pytest.approx(-0.013)
    for f in ('score.json', 'score_arms.csv', 'score_record.csv', 'score_sets.csv'):
        assert (M.out_dir() / f).exists()
    # the gate is not rewritten by a later score with other values
    changes['F-Ev-aplbouton-raw'] = 0.0
    M.part_score(log=lambda *a: None)
    assert M._read_json(M.gates_path())['1b']['arms'][0] == 'F-Ev-aplbouton-raw'


# ---------------------------------------------------------------------------
# the write-up: the archive's table and the table of every view

def test_write_variants_one_row_per_archived_run(tmp_path):
    """The archive's table: one row per read/<tag>_run.json, with the step it was read in, the hold, a draw's or a K
    draw's seed and its file's sha256, and the reads' columns; a run with no row in the reads is refused."""
    import json
    arch = tmp_path / 'archive'
    (arch / 'read').mkdir(parents=True)
    tags = [M.read_tag('F-P1-aplbouton-d1', 'real'), M.read_tag('Fb-P2-aplbouton-d1', 'M2'),
            M.read_tag('F-P3r-aplbouton-d1', 'P4'), M.read_tag('F-K1-aplbouton-raw', 'M3'),
            M.read_tag('F-P2-aplbouton-d2', 'P1')]
    for t in tags:
        (arch / 'read' / f'{t}_run.json').write_text(json.dumps(dict(
            tag=t, model='C2', reading='read', info=dict(hold_form='E139', start_run=t.rsplit('_', 1)[1]))))
    prof = {t: json.dumps({M.ARMS[M.parse_tag(t)[0]].profile: 'sha-' + t}) for t in tags}
    reads = pd.DataFrame(dict(tag=tags, apl_factor=[1.27, 1.5, 0.94, 1.45, 1.9], fixed_thr=50.0, host='h',
                              lane='h-1', profiles_sha256=[prof[t] for t in tags]))
    reads.to_csv(M.out_dir() / 'reads_h_h-1.csv', index=False)
    df = M.write_variants(arch).set_index('tag')
    assert sorted(df.index) == sorted(tags) and (M.out_dir() / 'variants.csv').exists()
    # P1 at dose 1 on S is step 1's; an arm of T read on S is step 1b's
    assert df['step'].to_dict() == {tags[0]: '1', tags[1]: '1', tags[2]: '1', tags[3]: '1', tags[4]: '1b'}
    assert df.loc[tags[1], 'hold'] == 'bouton' and df.loc[tags[0], 'hold'] == 'family'
    assert df.loc[tags[2], 'sign'] == -1 and df.loc[tags[0], 'sign'] == 1
    assert df.loc[tags[3], 'seed'] == M.K_SEEDS['K1'] and df.loc[tags[0], 'seed'] == 2026121501
    assert df.loc[tags[0], 'profile_sha256'] == 'sha-' + tags[0] and df.loc[tags[1], 'apl_factor'] == 1.5
    assert df.loc[tags[0], 'hold_form'] == 'E139' and df.loc[tags[1], 'start_run'] == 'M2'
    assert 'held at the boutons' in df.loc[tags[1], 'kind_words']
    (arch / 'read' / 'F-P4-aplbouton-d1_megamat_P4_run.json').write_text(json.dumps(dict(tag='F-P4-aplbouton-d1_megamat_P4')))
    with pytest.raises(ValueError, match='no row in the reads'):
        M.write_variants(arch)


def test_archive_registers_e189():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[M.EXPERIMENT] == ('variants.csv',)
    assert M.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[M.EXPERIMENT]
    assert {'hold', 'sign', 'profile', 'profile_sha256', 'site', 'dose', 'apl_factor', 'multipliers'} <= set(A.PARAM_COLS)


def test_views_rows_on_planted_values():
    """Every view's mean over the wirings, the mean of the per-wiring changes, its standard error, the wirings lower and
    the family's own SD; a name missing a wiring at a column leaves that row out."""
    W = ('w1', 'w2', 'w3', 'w4')
    fam = {'kc_soma': {w: dict(error=1.0 + 0.01 * i, view_strength=0.8, view_sharing=1.4, view_breadth=0.7)
                       for i, w in enumerate(W)}}
    arm = {'kc_soma': {w: dict(error=1.1 + 0.01 * i + (0.02 if i == 3 else 0.0), view_strength=0.75,
                               view_sharing=1.6, view_breadth=0.9 if i else 0.6) for i, w in enumerate(W)}}
    gap = {'kc_soma': {w: dict(error=1.0) for w in W[:3]}}
    df = M.views_rows({'family': fam, 'A': arm, 'B': gap}, 'family', W).set_index(['name', 'stage', 'column'])
    r = df.loc[('A', 'kc_soma', 'error')]
    assert r['family'] == pytest.approx(1.015) and r['value'] == pytest.approx(1.12)
    assert r['change'] == pytest.approx(0.105) and r['wirings_lower'] == 0 and r['n_wirings'] == 4
    assert r['se'] == pytest.approx(np.std([0.1, 0.1, 0.1, 0.12], ddof=1) / 2)
    assert r['family_sd'] == pytest.approx(np.std([1.0, 1.01, 1.02, 1.03], ddof=1))
    assert df.loc[('A', 'kc_soma', 'view_strength'), 'change'] == pytest.approx(-0.05)
    assert df.loc[('A', 'kc_soma', 'view_strength'), 'wirings_lower'] == 4
    assert df.loc[('A', 'kc_soma', 'view_breadth'), 'wirings_lower'] == 1
    assert ('B', 'kc_soma', 'error') not in df.index and 'family' not in df.index.get_level_values('name')
