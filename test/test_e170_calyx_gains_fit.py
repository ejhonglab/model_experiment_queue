"""Tests of experiments/E170_calyx_gains_fit.py (E170, the calyx's gains fitted in combination with megamat's
co-response held under a ceiling, its twin under strength alone and the control) on planted values: the coordinates,
their bounds and the first simplex; the arm at its start equal to E139's step-3 arm; the KC factors set in place and
restored; the matched co-response, the ceiling, the excess and the constraint's reading on planted soma tables; the
wall (the constrained point among the evaluations that meet the ceiling, none where none does); the liveness line; the
outcome letters; the lock's sha256 and its checks; and the fit's loop on a planted model and loss (the first simplex in
order, the start check, a resume with no simulation, the memory restart, no value in the log). No model is built or
run."""
import contextlib
import json
import types

import numpy as np
import pandas as pd
import pytest

from experiments import E136_stage_population_fit as F
from experiments import E170_calyx_gains_fit as M


# ---------------------------------------------------------------------------
# the coordinates

def test_coordinates_bounds_and_first_steps():
    assert M.COORDS == ('aplpn', 'kckc', 'power', 'claw_thr', 'bexp')
    vals = {k: [M.coord_value(k, v) for v in M.BOUNDS[k]] for k in M.COORDS}
    assert vals['aplpn'] == pytest.approx([1 / 30, 1.07]) and vals['kckc'] == pytest.approx([0.1, 5.83])
    assert vals['power'] == [0.0, 1.0] and vals['claw_thr'] == [0.0, 50.0] and vals['bexp'] == [0.0, 3.0]
    first = {k: M.coord_value(k, v) for k, v in M.FIRST_STEP.items()}
    assert first == pytest.approx(dict(aplpn=0.155, kckc=3.24, power=0.5, claw_thr=40.0, bexp=1.0))
    assert M.CLAW_THR_UNIT == F.CLAW_THR_UNIT and len(M.COORDS) + len(F.HELD) <= F.MAX_FREE
    assert {k: M.coord_value(k, 0.0) for k in M.COORDS} == dict(aplpn=1.0, kckc=1.0, power=0.0, claw_thr=0.0,
                                                                  bexp=2.0)
    s = M.first_simplex()
    assert s.shape == (6, 5) and not s[0].any()
    # the first three evaluations are E139's settings at the rung, bit for bit: the start, B, K
    assert [tuple(s[i]) for i in range(3)] == [M.setting_coords(x) for x in M.START_SETTINGS]
    assert s[3][2] == 0.5 and s[4][3] * M.CLAW_THR_UNIT == 40.0 and s[5][4] + M.FAMILY_EXP == 1.0
    zc, pen = M.clip_coords([0.0, 0.0, 1.3, -0.1, 0.0])
    assert zc == (0.0, 0.0, 1.0, 0.0, 0.0) and pen == pytest.approx((0.3 + 0.1) / F.BOUND_PENALTY_PER)
    assert M.clip_coords(s[1]) == (tuple(s[1]), 0.0)


def test_at_bound():
    z = dict.fromkeys(M.COORDS, 0.0)
    assert M.at_bound(z) == []          # power 0 and 0 Hz are the start, fitted away, not bounds
    z.update(kckc=float(np.log(5.8)), power=0.99, claw_thr=48.5 / 50, bexp=-1.95)
    assert M.at_bound(z) == ['kckc high', 'power high', 'claw_thr high', 'bexp low']
    z.update(kckc=0.0, power=0.5, claw_thr=0.5, bexp=0.97)
    assert M.at_bound(z) == ['bexp high']
    assert M.at_bound(z, ['power']) == []


def test_arm_at_its_start_is_e139s_step3_arm():
    from experiments import E139_normalization_ladder as E139
    ref = E139.fit_arm_def(M.RUNG)
    arms = M.arm_defs()
    assert [a.name for a in arms] == [s.arm for s in M.FITS.values()]
    for a in arms:
        assert a.kws == ref.kws and a.searched == M.COORDS and set(ref.searched) < set(a.searched)
    assert M.rung_kws(M.RUNG) == ref.kws and M.rung_kws(None) == {}
    # the model's parameters at the start are the wiring's own (E136's params_for, the new coordinates no parameter)
    m = F.ArmModel.__new__(F.ArmModel)
    m.arm, m.searched, m.wirings = 'E170twin', M.COORDS, ('real',)
    p = dict(fixed_thr=40.0, wAPLKC_scale=0.2, wKCAPL_scale=1e-4, wAPLPN_scale=0.4, wPNAPL_scale=1e-3, wKCKC_scale=26.0)
    m.base = {'real': p}
    m.base_off = {'real': dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0)}
    on, off, ct = m.params_for('real', dict.fromkeys(M.COORDS, 0.0))
    assert on == p and off == m.base_off['real'] and ct == 0.0
    on, _, ct = m.params_for('real', dict(aplpn=np.log(0.5), kckc=0.0, power=0.7, claw_thr=0.8, bexp=1.0))
    assert on['wAPLPN_scale'] == pytest.approx(0.2) and on['fixed_thr'] == 40.0 and ct == pytest.approx(40.0)


# ---------------------------------------------------------------------------
# the KC factors

def _planted_parts(n_kc=5, claws=2):
    idx = pd.MultiIndex.from_tuples([(k, c) for k in range(n_kc) for c in range(claws)], names=['kc_id', 'claw'])
    w = pd.Series(np.linspace(1.0, 2.0, len(idx)), index=idx)
    breadth = pd.Series([0.0, 3.0, 1.0, 7.0, 2.0][:n_kc], index=pd.Index(range(n_kc), name='kc_id'))
    return dict(wnorm=dict(wAPLKC=w), breadth=breadth)


def test_kc_factors_at_the_start_and_off_it(monkeypatch):
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E161_kc_specific_gains as E161
    parts = _planted_parts()
    monkeypatch.setattr(E83, 'wiring_parts', lambda w: parts)
    fac = M.kc_factors('real', 0.0, 0.0)
    assert fac['thr_factor'] is None and fac['wAPLKC'] is None and fac['breadth'].equals(parts['breadth']) \
        and fac['prepass'] is None
    # the exponent alone: the family's breadth at k, E161's `weighted` (k = 0: the counted weights themselves)
    fac = M.kc_factors('real', 0.0, -2.0)
    assert fac['thr_factor'] is None and np.array_equal(fac['wAPLKC'].to_numpy(), parts['wnorm']['wAPLKC'].to_numpy())
    fac = M.kc_factors('real', 0.0, 1.0)
    want = E161.weighted(parts['wnorm']['wAPLKC'], parts['breadth'], 3.0)
    assert np.allclose(fac['wAPLKC'].to_numpy(), want.to_numpy()) and fac['record']['exponent'] == 3.0
    # the power: the drive's factor and the breadth taken again under it by E161's pre-pass, cached by its tag
    drive = pd.Series([1.0, 2.0, 4.0, 1.0, 2.0], index=parts['breadth'].index)
    seen = {}
    monkeypatch.setattr(M, 'kc_drive_at', lambda w, panel, rung=M.RUNG: drive)
    monkeypatch.setattr(E161, 'kc_meta', lambda w: pd.DataFrame(index=parts['breadth'].index))

    def prepass(w, thr, tag, root=None, label=''):
        seen.update(tag=tag, thr=thr)
        return parts['breadth'] + 1.0, dict(n_sims=3, at_bound=False, history=[1, 2])
    monkeypatch.setattr(E161, 'prepass_breadth', prepass)
    fac = M.kc_factors('real', 0.5, 0.0, rung=1000.0)
    assert seen['tag'] == 'drive0.5_inhadd1000_without_megamat'
    assert np.allclose(fac['thr_factor'].to_numpy(), (drive / drive.mean()).to_numpy() ** 0.5)
    want = E161.weighted(parts['wnorm']['wAPLKC'], parts['breadth'] + 1.0, 2.0)
    assert np.allclose(fac['wAPLKC'].to_numpy(), want.to_numpy())
    assert fac['record']['prepass'] == dict(n_sims=3, at_bound=False)
    # E164's D1L tag at the family's antennal lobe, so that its cache is hit
    assert M.prepass_tag(0.5, 'megamat', None) == 'drive0.5_without_megamat'
    assert M.prepass_tag(0.3127, 'apl16', 1000.0) == 'drive0.3127_inhadd1000_without_apl16'


def _planted_sim(n=10):
    wAPLKC_unscaled = np.arange(1.0, n + 1.0).reshape(-1, 1)

    def sim(params, kc_thr_factor=None):
        return wAPLKC_unscaled.sum(), kc_thr_factor
    return sim


def test_apply_kc_in_place_and_back():
    sim0 = _planted_sim()
    cell = M._closure(sim0)['wAPLKC_unscaled'].cell_contents
    w0 = cell.copy()
    built = types.SimpleNamespace(sim=sim0)
    idx = pd.Index(range(10), name='kc_id')
    thr = pd.Series(np.linspace(0.5, 1.5, 10), index=idx[::-1])
    fac = dict(wAPLKC=pd.Series(np.full(10, 2.0)), thr_factor=thr, meta_index=idx)
    M.apply_kc(built, fac, w0, sim0)
    assert (cell == 2.0).all() and built.sim is not sim0
    s, f = built.sim({})
    assert s == 20.0 and np.array_equal(f, thr.reindex(idx).to_numpy())
    M.apply_kc(built, dict(wAPLKC=None, thr_factor=None), w0, sim0)
    assert built.sim is sim0 and cell.tobytes() == w0.tobytes() and sim0({}) == (55.0, None)
    with pytest.raises(RuntimeError):
        M.apply_kc(built, dict(wAPLKC=pd.Series(np.ones(3)), thr_factor=None), w0, sim0)


# ---------------------------------------------------------------------------
# the constraint

def _values(seed=0, n=400, odors=8):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(rng.gamma(1.5, 2.0, size=(n, odors)), columns=[f'o{i}' for i in range(odors)])


def test_matched_coresponse_returns_each_planted_fly_rate():
    from experiments import E160_coresponders as E160
    v = _values()
    rates = {'f1': 0.0625, 'f2': 0.125, 'f3': 0.25}
    m = M.matched_coresponse(v, rates)
    for f, r in rates.items():
        assert m[f]['rate'] == pytest.approx(r, abs=0.5 / v.size)
        assert m[f]['co'] == pytest.approx(E160.co_response(E160.responses(v, m[f]['criterion'])))
    # a planted table whose responders co-respond more than chance
    x = np.zeros((100, 4))
    x[:10, :] = 5.0
    x[10:20, 0] = 5.0
    t = pd.DataFrame(x + np.linspace(0, 0.01, 400).reshape(100, 4))
    m = M.matched_coresponse(t, {'f': 50 / 400})
    assert m['f']['rate'] == pytest.approx(50 / 400) and m['f']['co'] > 1.5


def test_ceiling_excess_and_the_constrained_loss():
    co = {'2022-10-10/1': 2.06, '2022-10-10/2': 2.04, '2022-10-11/1': 1.89, '2022-11-10/1': 1.75}
    c = M.ceiling_of(co, ['2022-10-10/1', '2022-10-11/1'])
    x = np.array(list(co.values()))
    loo = [abs(x[i] - np.delete(x, i).mean()) for i in range(4)]
    assert c['half_mean'] == pytest.approx(1.975) and c['atyp'] == pytest.approx(max(loo))
    assert c['ceiling'] == pytest.approx(1.975 + max(loo)) and c['range'] == [1.75, 2.06]
    assert c['atyp_units'] == pytest.approx(c['atyp'] / c['unit'])
    with pytest.raises(ValueError):
        M.ceiling_of(co, ['nobody'])
    # a planted evaluation above the ceiling gets its excess, one under it none
    assert M.excess_of(c['ceiling'] + 0.5 * c['unit'], c['ceiling'], c['unit']) == pytest.approx(0.5)
    assert M.excess_of(c['ceiling'] - 0.1, c['ceiling'], c['unit']) == 0.0
    assert M.excess_of(c['ceiling'], c['ceiling'], c['unit']) == 0.0
    assert np.isnan(M.excess_of(float('nan'), 2.0, 0.1))
    assert M.constrained_loss(0.93, 0.0) == 0.93 and M.constrained_loss(0.93, 2.5) == pytest.approx(3.43)


def _co_rec():
    co = {'a1': 2.0, 'a2': 1.9, 'b1': 2.1, 'b2': 1.8}
    halves = dict(a=['a1', 'a2'], b=['b1', 'b2'])
    return dict(rates={'a1': 0.0625, 'a2': 0.125, 'b1': 0.09375, 'b2': 0.25}, co=co, halves=halves, criterion=4.0,
                unit=0.2, ceilings={h: M.ceiling_of(co, halves[h]) for h in halves})


def test_constraint_reading_on_planted_soma_tables(monkeypatch):
    from experiments import E160_coresponders as E160
    monkeypatch.setitem(E160._C, 'lock_checked', True)
    rec = _co_rec()
    tabs = {'real': _values(1), 'P1': _values(2)}
    cr = M.ConstraintReading(rec)
    monkeypatch.setattr(cr, 'wiring_values', lambda run, w: tabs[w])
    out = cr({w: object() for w in tabs})
    per = {w: M.matched_coresponse(t, rec['rates']) for w, t in tabs.items()}
    for h, flies in rec['halves'].items():
        each = [np.mean([per[w][f]['co'] for f in flies]) for w in tabs]
        assert out[f'co_matched_{h}'] == pytest.approx(np.mean(each))
        assert out[f'co_matched_{h}_real'] == pytest.approx(each[0])
        ce = rec['ceilings'][h]['ceiling']
        assert out[f'excess_{h}'] == pytest.approx(max(0.0, (np.mean(each) - ce) / 0.2))
    for w in tabs:
        for f in rec['rates']:
            assert out[f'rate_attained_{w}_{M.fly_key(f)}'] == pytest.approx(rec['rates'][f], abs=1 / 3200)
        assert out[f'co_record_{w}'] == pytest.approx(E160.co_response(E160.responses(tabs[w], 4.0)))
    assert out['co_record'] == pytest.approx(np.mean([out['co_record_real'], out['co_record_P1']]))
    assert M.fly_key('2022-10-10/1') == '2022-10-10_1'


# ---------------------------------------------------------------------------
# the wall, the restart and the letters

def _hist(rows):
    return pd.DataFrame([dict(eval=i, loss_sim=l, excess_a=e, loss_fit=l + e) for i, (l, e) in enumerate(rows)])


def test_the_constrained_point_is_the_lowest_strength_that_meets_the_ceiling():
    h = _hist([(0.95, 3.0), (0.90, 0.4), (0.97, 0.0), (0.99, 0.0), (0.97, 0.0)])
    assert M.fitted_point(h, True)['eval'] == 2           # the lowest loss among those meeting; the earlier on a tie
    assert M.fitted_point(h, False)['eval'] == 1          # the twin's: the lowest loss
    assert M.restart_row(h, True)['eval'] == 2 and M.restart_row(h, False)['eval'] == 1
    none = _hist([(0.95, 3.0), (0.90, 0.4), (0.97, 0.2)])
    assert M.fitted_point(none, True) is None             # "none meets it"
    assert M.restart_row(none, True)['eval'] == 2         # the lowest constrained loss (0.97 + 0.2 < 0.90 + 0.4)
    assert M.lowest_excess(none)['eval'] == 2
    assert M.meets(dict(excess_a=0.0)) and not M.meets(dict(excess_a=1e-9)) and not M.meets(dict(excess_a=np.nan))


def test_liveness_line_shows_no_value():
    s = M.liveness_line('con', 12, 812.4, 7, 8, 6.04, 7.31)
    assert s.startswith('E170 con eval 12: 812 s, holds met 7/8, memory 6.0 GB (peak 7.3 GB), ')
    assert 'loss' not in s and 'excess' not in s and 'co' not in s.split(':', 1)[1].split(',')[0]


def test_outcome_letters_from_planted_classes():
    good = dict(any_meets=True, met_where_fitted=True, inside_where_read=True, price_within_bar=True,
                bands_kept=True, at_bound_determined=False)
    assert M.outcome_letter(False, **good) == 'a'
    assert M.outcome_letter(True, **good) == 'z'
    assert M.outcome_letter(False, **dict(good, any_meets=False)) == 'c'
    assert M.outcome_letter(False, **dict(good, inside_where_read=False)) == 'd'
    for k, v in (('price_within_bar', False), ('bands_kept', False), ('at_bound_determined', True)):
        assert M.outcome_letter(False, **dict(good, **{k: v})) == 'b'
    assert M.OUTCOME_ORDER == ('z', 'c', 'd', 'b', 'a')


def test_start_check():
    want = dict(loss_stages=0.95, co_matched_a=3.1)
    assert M.start_check(dict(loss_stages=0.95 + 5e-5, co_matched_a=3.1), want) == []
    assert M.start_check(dict(loss_stages=0.951, co_matched_a=3.1), want) == ['loss_stages']
    assert M.start_check(dict(loss_stages=np.nan), want) == ['loss_stages', 'co_matched_a']


# ---------------------------------------------------------------------------
# the lock

def test_lock_sha256_and_its_checks(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    rec = dict(experiment=M.EXPERIMENT, coords=dict(names=list(M.COORDS),
                                                    bounds={k: list(v) for k, v in M.BOUNDS.items()},
                                                    first_steps=dict(M.FIRST_STEP)),
               search=dict(maxfev=M.MAXFEV), open_points=[dict(p) for p in M.OPEN_POINTS],
               model=dict(claw_mode=M.CLAW_MODE), host='h', time='t')
    rec = json.loads(json.dumps(M._jsonable(rec)))
    rec['sha256'] = M._lock_sha(rec)
    assert M._lock_sha(dict(rec, host='other', time='later')) == rec['sha256']
    copy, shared = tmp_path / 'E170_lock.json', tmp_path / 'lock.json'
    txt = json.dumps(rec, indent=1) + '\n'
    copy.write_text(txt)
    shared.write_text(txt)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert M.require_lock(copy=copy, shared=shared)['sha256'] == rec['sha256']
    shared.write_text(txt + ' ')
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    bad = dict(rec, search=dict(maxfev=99))
    copy.write_text(json.dumps(bad, indent=1) + '\n')
    shared.write_text(copy.read_text())
    with pytest.raises(ValueError):           # its sha256 no longer matches its contents
        M.require_lock(copy=copy, shared=shared)
    bad['sha256'] = M._lock_sha(bad)
    copy.write_text(json.dumps(bad, indent=1) + '\n')
    shared.write_text(copy.read_text())
    with pytest.raises(ValueError):           # the code's budget differs from the lock's
        M.require_lock(copy=copy, shared=shared)
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    assert [p['id'] for p in M.OPEN_POINTS] == list(dict.fromkeys(p['id'] for p in M.OPEN_POINTS))
    assert all(set(p) == {'id', 'point', 'chosen', 'why'} for p in M.OPEN_POINTS)


# ---------------------------------------------------------------------------
# the fit's loop on a planted model and loss

CO_REC = dict(_co_rec(), unit=0.17)
CEILING = CO_REC['ceilings']['a']['ceiling']


def planted_loss(z):
    """A planted megamat stage error and constraint reading: the strength loss lowest at aplpn -0.5, kckc 0.3, power
    0.1 and the co-response falling with the power and the per-claw threshold (above the ceiling at the start)."""
    s = 0.9 + (z['aplpn'] + 0.5) ** 2 + (z['kckc'] - 0.3) ** 2 + (z['power'] - 0.1) ** 2 + 0.2 * z['claw_thr'] ** 2 \
        + 0.05 * z['bexp'] ** 2
    co = CEILING + 0.3 - 0.4 * z['power'] - 0.3 * z['claw_thr']
    out = dict(loss_stages=s, stage_error=s, kc_soma_error=s / 2, hold_penalty=0.0, loss_sim=s, co_matched_a=co,
               co_matched_b=co + 0.01, co_record=co + 0.2)
    for h in ('a', 'b'):
        out[f'excess_{h}'] = M.excess_of(out[f'co_matched_{h}'], CO_REC['ceilings'][h]['ceiling'], CO_REC['unit'])
        out[f'excess_record_{h}'] = M.excess_of(out['co_record'], CO_REC['ceilings'][h]['ceiling'], CO_REC['unit'])
    return out


class FakeModel:
    runs = 0

    def __init__(self, arm, wirings, lock=None, **kw):
        self.arm, self.searched, self.wirings = arm, M.COORDS, tuple(wirings)
        self.memory = {w: [] for w in self.wirings}
        self.slopes = {w: {} for w in self.wirings}
        self.seeded = []

    def seed(self, seeds):
        self.seeded = list(seeds)

    def run(self, z, tag_prefix=''):
        FakeModel.runs += 1
        hold = dict(x_thr=0.1, x_apl=-0.2, off=dict(slope=-3.0, n_sims=1, ok=True, at_end=False),
                    on=dict(slope=-1.0, n_sims=1, ok=True, at_end=False))
        return {w: types.SimpleNamespace(info=dict(z=dict(z), params=dict(fixed_thr=40.0), hold=hold, claw_thr=None,
                                                   e170=dict(power=z['power'])),
                                         conditions={'on': {'spike_counts': pd.DataFrame([[3.0, 1.0]])}})
                for w in self.wirings}


class FakeLoss:
    def __init__(self, spec, stages, lock134, co_rec, check_pn=True):
        self.spec = spec

    def __call__(self, runs):
        z = next(iter(runs.values())).info['z']
        out = planted_loss(z)
        out['loss_fit'] = M.constrained_loss(out['loss_sim'], out['excess_a']) if self.spec.constrained \
            else out['loss_sim']
        return out


def _fake_e136(tmp_path, saved, archived):
    def save_eval(arm, i, runs):
        saved.append((arm, i))
        return []

    def archive_best(arm, i):
        archived.append((arm, i))
        return [tmp_path / f'{arm}_e{i}']
    return types.SimpleNamespace(S_WIRINGS=('real', 'P1'), XATOL=F.XATOL, FATOL=F.FATOL,
                                 RESTART_MIN_LEFT=F.RESTART_MIN_LEFT, restore_memory=F.restore_memory,
                                 save_eval=save_eval, archive_best=archive_best,
                                 require_gate=lambda: dict(gate={}, classes={}),
                                 readable_stages=lambda classes=None: ('kc_soma',))


@pytest.fixture
def planted_fit(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    saved, archived, log = [], [], []
    fake = _fake_e136(tmp_path, saved, archived)

    @contextlib.contextmanager
    def ctx():
        yield fake
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'loc')
    monkeypatch.setitem(M.DIRS, 'archive', tmp_path / 'arch')
    monkeypatch.setattr(M, 'context', ctx)
    monkeypatch.setattr(M, 'require_lock', lambda **kw: dict(sha256='abc', constraint=CO_REC))
    monkeypatch.setattr(M, 'require_identity', lambda lock: dict(exact=True))
    monkeypatch.setattr(M, 'require_rulings', lambda **kw: dict(sha256='rul'))
    starts = {s: dict(coords=list(M.setting_coords(s)), fits={
        n: {k: planted_loss(dict(zip(M.COORDS, M.setting_coords(s))))[k] for k in M.START_KEYS}
        for n in M.FITS}) for s in M.START_SETTINGS}
    monkeypatch.setattr(M, 'require_start_values', lambda lock: dict(settings=starts))
    monkeypatch.setattr(M, 'FitModel', FakeModel)
    monkeypatch.setattr(M, 'FitLoss', FakeLoss)
    monkeypatch.setattr(M, 'start_seeds', lambda wirings: [dict(setting='F')])
    monkeypatch.setattr(M, '_commits', lambda: {})
    monkeypatch.setattr(R, 'require_lock', lambda: {})
    FakeModel.runs = 0
    return types.SimpleNamespace(saved=saved, archived=archived, log=log, starts=starts, tmp=tmp_path)


def test_fit_loop_on_a_planted_model(planted_fit):
    pf = planted_fit
    M.fit('con', 'lane1', maxfev=60, log=pf.log.append)
    h = pd.read_csv(pf.tmp / 'res' / 'fit_history_E170con.csv', float_precision='round_trip')
    zs = h[[f'z_{k}' for k in M.COORDS]].to_numpy()
    assert np.array_equal(zs[:6], M.first_simplex())          # the start, B, K, power 0.5, 40 Hz, exponent 1
    assert list(h.start_check[:3]) == ['pass'] * 3 and h.start_check[3:].isna().all()
    assert FakeModel.runs == len(h) and pf.saved == [('E170con', i) for i in range(len(h))]
    rec = json.loads((pf.tmp / 'res' / 'fit_E170con.json').read_text())
    best = M.fitted_point(h, True)
    assert rec['best_eval'] == int(best['eval']) and rec['any_meets'] and best['excess_a'] == 0.0
    assert rec['n_calls'] <= 60 and rec['restarted'] in (True, False)
    assert pf.archived and all(a == 'E170con' for a, _ in pf.archived)
    # the log: one liveness line per evaluation and no value
    lines = [s for s in pf.log if ' eval ' in s]
    assert len(lines) == len(h)
    for s, (_, r) in zip(lines, h.iterrows()):
        assert f"{r['loss_sim']:.4f}" not in s and 'loss' not in s and 'excess' not in s
    # a resume retraces through the history with no simulation
    FakeModel.runs = 0
    (pf.tmp / 'res' / 'fit_E170con.json').unlink()
    M.fit('con', 'lane1', maxfev=60, log=pf.log.append)
    assert FakeModel.runs == 0
    assert json.loads((pf.tmp / 'res' / 'fit_E170con.json').read_text())['best_eval'] == rec['best_eval']


def test_fit_the_twin_and_the_wall(planted_fit):
    pf = planted_fit
    M.fit('twin', 'lane1', maxfev=60, log=pf.log.append)
    h = pd.read_csv(pf.tmp / 'res' / 'fit_history_E170twin.csv')
    rec = json.loads((pf.tmp / 'res' / 'fit_E170twin.json').read_text())
    assert rec['best_eval'] == int(h.loss_sim.idxmin()) and rec['constrained'] is False
    assert (h.loss_fit == h.loss_sim).all()


def test_fit_stops_on_a_failed_start_check(planted_fit):
    pf = planted_fit
    pf.starts['B']['fits']['con']['co_matched_a'] += 1e-3
    with pytest.raises(RuntimeError) as e:
        M.fit('con', 'lane1', maxfev=60, log=pf.log.append)
    assert 'eval 1' in str(e.value) and 'co_matched_a' in str(e.value)
    assert str(planted_loss(dict(zip(M.COORDS, M.setting_coords('B'))))['co_matched_a'])[:6] not in str(e.value)
    assert (pf.tmp / 'res' / 'start_check_failed_E170con.json').exists()


def test_fit_exits_for_its_memory_and_resumes(planted_fit, monkeypatch):
    pf = planted_fit
    monkeypatch.setattr(M, 'rss_gb', lambda: 13.0)
    with pytest.raises(M.MemoryRestart):
        M.fit('perm', 'lane1', maxfev=60, max_rss_gb=12.0, log=pf.log.append)
    assert len(pd.read_csv(pf.tmp / 'res' / 'fit_history_E170perm.csv')) == 1
    monkeypatch.setattr(M, 'rss_gb', lambda: 1.0)
    FakeModel.runs = 0
    M.fit('perm', 'lane1', maxfev=60, max_rss_gb=12.0, log=pf.log.append)
    h = pd.read_csv(pf.tmp / 'res' / 'fit_history_E170perm.csv')
    assert FakeModel.runs == len(h) - 1


def test_history_row_restores_the_holds_memory():
    z = dict(zip(M.COORDS, (0.1, -0.2, 0.3, 0.4, -0.5)))
    runs = FakeModel('E170twin', ('real', 'P1')).run(z)
    row = M.history_row(0, z, planted_loss(z), runs, 12.3, 'lane1')
    assert row['value_claw_thr'] == pytest.approx(20.0) and row['value_bexp'] == pytest.approx(1.5)
    assert row['hold_ok_real'] and row['x_thr_P1'] == 0.1 and row['max_count_on_real'] == 3.0
    m = FakeModel('E170twin', ('real', 'P1'))
    F.restore_memory(m, pd.DataFrame([row]))
    assert m.memory['real'] == [(tuple(z[k] for k in M.COORDS), 0.1, -0.2)]
    assert M.holds_met(runs) == 4


def test_planned_reads_and_tags():
    pts = M.planned_reads()
    assert len(pts) == 68 and len({M.read_tag(p) for p in pts}) == 68
    assert sum(p.point == 'con' for p in pts) == 28 and sum(p.point == 'twin' for p in pts) == 28
    assert [p.wiring for p in pts if p.point == 'perm'] == list(F.T_WIRINGS)
    assert {(p.panel, p.wiring) for p in pts if p.point == 'start'} == {('apl16', w) for w in F.WIRINGS}
    assert M.read_tag(M.ReadPt('con', 'megamat', 'P3')) == 'con_megamat_P3'
    with pytest.raises(ValueError):
        M.read_tag(M.ReadPt('A1', 'megamat', 'P3'))


# ---------------------------------------------------------------------------
# the score's pure pieces

def test_inside_where_read():
    v = dict(P3=2.30, P4=2.10, M2=2.20, M3=2.00)
    r = M.inside_where_read(v, 2.14)
    assert r['above'] == ['M2', 'P3'] and r['need'] == 3 and r['inside'] and r['complete']
    r = M.inside_where_read(dict(v, M3=2.5), 2.14)
    assert r['n_above'] == 3 and not r['inside']
    assert not M.inside_where_read(dict(P3=2.0, P4=2.0, M2=2.0), 2.14)['inside']     # three wirings: incomplete


def test_constraint_price():
    stages = ('kc_claw', 'kc_soma')
    twin = {w: dict(stage=0.90, kc_claw=0.8, kc_soma=0.9) for w in F.T_WIRINGS}
    con = {w: dict(stage=0.90 + d, kc_claw=0.8, kc_soma=0.9 + d) for w, d in zip(F.T_WIRINGS, (0.01, 0.0, 0.005, 0.005))}
    sp = dict(stage=0.020, kc_claw=0.03, kc_soma=0.04)
    r = M.constraint_price(con, twin, sp, stages, F.T_WIRINGS)
    assert r['price'] == pytest.approx(0.005) and r['bar'] == pytest.approx(F.IMPROVE_SE * 0.010) and r['within_bar']
    con2 = {w: dict(x, stage=x['stage'] + 0.05, kc_soma=x['kc_soma'] + 0.05) for w, x in con.items()}
    r = M.constraint_price(con2, twin, sp, stages, F.T_WIRINGS)
    assert not r['within_bar'] and r['stage_worse'] == ['kc_soma']
    assert M.constraint_price({}, twin, sp, stages, F.T_WIRINGS)['within_bar'] is None


def test_classed_tag(monkeypatch):
    rec = dict(best_eval=17, best_z=dict(aplpn=-1.0, kckc=0.5, power=0.3, claw_thr=0.0, bexp=0.0))
    monkeypatch.setattr(M, 'fit_record', lambda spec: rec)
    rec['classed_z'] = dict(rec['best_z'])
    assert M.classed_tag('twin', 'real') == 'E170twin_e17_real'
    rec['classed_z'] = dict(rec['best_z'], power=0.0)
    assert M.classed_tag('con', 'P1') == 'E170con_det_power0_P1'
    rec['classed_z'] = dict(rec['best_z'], power=0.0, kckc=0.0)
    assert M.classed_tag('con', 'P1') == 'E170con_det_none_P1'
    assert M.classed_tag('perm', 'M1') == 'E170perm_e17_M1'


# ---------------------------------------------------------------------------
# the rulings' edits 1 to 5

def _held_hist(rows):
    """Planted history rows (loss, excess, holds met on the two wirings)."""
    return pd.DataFrame([dict(eval=i, loss_sim=l, excess_a=e, loss_fit=l + e, hold_ok_real=h[0], hold_ok_P1=h[1])
                         for i, (l, e, h) in enumerate(rows)])


def test_meets_needs_both_holds():
    h = _held_hist([(0.95, 2.0, (True, True)), (0.90, 0.0, (True, False)), (0.97, 0.0, (True, True)),
                    (0.93, 0.0, ('False', 'True'))])
    rows = h.to_dict('records')
    assert not M.meets(rows[1]) and M.no_excess(rows[1]) and M.meets(rows[2]) and not M.meets(rows[3])
    assert M.meets(dict(excess_a=0.0, hold_ok_real='True', hold_ok_P1=True))
    # the constrained point skips the rows with no excess and a missed hold
    assert M.fitted_point(h, True)['eval'] == 2 and M.restart_row(h, True)['eval'] == 2
    assert M.meets_counts(h) == dict(n_no_excess=3, n_no_excess_missed_hold=2, n_missed_hold=2, n_meets=1)
    # "none meets" where only rows with a missed hold have no excess
    none = _held_hist([(0.95, 2.0, (True, True)), (0.90, 0.0, (True, False)), (0.92, 0.5, (True, True))])
    # none meets: the restart from the lowest constrained loss (the search's loss, its holds' penalty in it)
    assert M.fitted_point(none, True) is None and M.restart_row(none, True)['eval'] == 1
    # the lowest excess among the held evaluations, and over all beside
    assert M.lowest_excess(none)['eval'] == 2 and M.lowest_excess(none, held_only=False)['eval'] == 1
    assert M.outcome_letter(False, any(M.meets(r) for r in none.to_dict('records')), None, None, None, None,
                            None) == 'c'


def _identity_rows(lock, builder_wirings=None, drive=0, start=True):
    from kcq import stage_readings as R
    items = [f'{c}/{k}' for c in R.CONDITIONS for k in ('spike_counts', 'responses')]
    rows = [dict(identity='constraint reading', wiring=w, item=f'matched co {f}', differ=0)
            for w in F.WIRINGS for f in lock['constraint']['flies']]
    if start:
        rows += [dict(identity='start', wiring=w, item=x, differ=0) for w in F.S_WIRINGS for x in items + ['hold_sims']]
        rows += [dict(identity='start', wiring='S', item='start values', differ=0)]
    for n in M.BUILDER_IDENTITIES:
        rows += [dict(identity=f'builder {n}', wiring=w, item=x, differ=0)
                 for w in (builder_wirings or F.S_WIRINGS) for x in items]
    rows += [dict(identity='drive chunks', wiring='real', item=k, differ=drive) for k in ('win', 'evoked')]
    df = pd.DataFrame(rows)
    df['lock_sha256'], df['host'], df['time'] = lock['sha256'], 'atlas', '2026-12-07 12:00:00'
    return df


def test_require_identity_reads_the_table(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = dict(sha256='abc', constraint=dict(flies=['f1', 'f2', 'f3', 'f4']))
    with pytest.raises(RuntimeError):
        M.require_identity(lock)
    full = _identity_rows(lock)
    full.to_csv(tmp_path / 'identity.csv', index=False)
    assert M.require_identity(lock)['exact']
    # the builder on the hemibrain only (the flag of 12:18 turned true so)
    _identity_rows(lock, builder_wirings=['real']).to_csv(tmp_path / 'identity.csv', index=False)
    with pytest.raises(RuntimeError):
        M.require_identity(lock)
    # a -1 (the drive's comparison of 12:01)
    _identity_rows(lock, drive=-1).to_csv(tmp_path / 'identity.csv', index=False)
    with pytest.raises(RuntimeError):
        M.require_identity(lock)
    # ... replaced by a later batch of the same identity and wiring
    later = full[full.identity == 'drive chunks'].assign(time='2026-12-07 15:00:00', host='viki')
    pd.concat([_identity_rows(lock, drive=-1), later]).to_csv(tmp_path / 'identity.csv', index=False)
    assert M.require_identity(lock)['exact']
    # rows under another lock do not count; the flag in identity.json opens nothing
    full.assign(lock_sha256='old').to_csv(tmp_path / 'identity.csv', index=False)
    (tmp_path / 'identity.json').write_text(json.dumps(dict(lock_sha256='abc', exact=True)))
    with pytest.raises(RuntimeError):
        M.require_identity(lock)


def test_identity_rows_of_two_hosts(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = dict(sha256='abc', constraint=dict(flies=['f1', 'f2', 'f3', 'f4']))
    full = _identity_rows(lock)
    # rows of before the per-host files (atlas's), then viki's batches, then atlas's again
    old = full[~full.identity.isin(['start', 'drive chunks'])]
    old = pd.concat([old, full[full.identity == 'drive chunks'].assign(differ=-1)])
    old.to_csv(tmp_path / 'identity.csv', index=False)
    monkeypatch.setattr(M, '_host', lambda: 'viki')
    M.write_identity_rows(full[full.identity == 'start'].assign(host='viki', time='2026-12-07 15:00:00'))
    M.write_identity_rows(full[full.identity == 'drive chunks'].assign(host='viki', time='2026-12-07 15:10:00'))
    assert (tmp_path / 'identity_atlas.csv').exists() and (tmp_path / 'identity_viki.csv').exists()
    assert len(pd.read_csv(tmp_path / 'identity_viki.csv')) == int((full.identity.isin(['start', 'drive chunks'])).sum())
    union = pd.read_csv(tmp_path / 'identity.csv')
    assert M.identity_status(union, lock)['exact']
    monkeypatch.setattr(M, '_host', lambda: 'atlas')
    b = full[full.identity == 'builder E161:K0'].assign(host='atlas', time='2026-12-07 15:20:00', differ=1)
    M.write_identity_rows(b)
    st = M.identity_status(pd.read_csv(tmp_path / 'identity.csv'), lock)
    assert not st['exact'] and len(st['failed']) == len(b) and not (tmp_path / 'identity.lock').exists()
    assert len(pd.read_csv(tmp_path / 'identity_viki.csv')) == int((full.identity.isin(['start', 'drive chunks'])).sum())


def test_step0_seen_check(monkeypatch, tmp_path):
    t = pd.DataFrame(dict(setting=['family', 'start'], stage_error=[0.975, 0.931], co=[3.054, 2.79]))
    seen = tmp_path / 'step0_table.seen.csv'
    t.to_csv(seen, index=False)
    monkeypatch.setitem(M.RULINGS['seen'], 'step0_table_csv', M._sha256_file(seen))
    new = tmp_path / 'step0_table.csv'
    t.to_csv(new, index=False)
    assert M.seen_check('step0_table_csv', new, seen)['verdict'] == 'same bytes'
    t.assign(stage_error=t.stage_error + 1e-14).to_csv(new, index=False, float_format='%.17g')
    assert M.seen_check('step0_table_csv', new, seen)['verdict'] == 'equal within 1e-12'
    t.assign(stage_error=t.stage_error + 1e-9).to_csv(new, index=False)
    assert not M.seen_check('step0_table_csv', new, seen)['ok']
    assert not M.seen_check('step0_table_csv', new, None)['ok']
    assert not M.same_table(t, t.assign(setting=['family', 'B']))


def test_rulings_record_and_its_checks(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    copy = tmp_path / 'E170_rulings.json'
    monkeypatch.setattr(M, 'RULINGS_COPY', copy)
    monkeypatch.setattr(M, 'require_lock', lambda **kw: dict(sha256='abc'))
    rec = dict(experiment=M.EXPERIMENT, rulings=json.loads(json.dumps(M._jsonable(M.RULINGS))), lock_sha256='abc',
               host='h', time='t')
    rec['sha256'] = M._lock_sha(rec)
    txt = json.dumps(rec, indent=1) + '\n'
    copy.write_text(txt)
    M.rulings_path().write_text(txt)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert M.require_rulings()['sha256'] == rec['sha256']
    with pytest.raises(RuntimeError):         # never written again
        M.make_rulings()
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError):
        M.require_rulings()
    monkeypatch.setattr(R, '_committed', lambda p: True)
    bad = dict(rec, rulings=dict(rec['rulings'], lock='another'))
    bad['sha256'] = M._lock_sha(bad)
    copy.write_text(json.dumps(bad, indent=1) + '\n')
    M.rulings_path().write_text(copy.read_text())
    with pytest.raises(ValueError):
        M.require_rulings()
    copy.unlink()
    with pytest.raises(PermissionError):
        M.require_rulings()


def test_identity_skips_what_is_done(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = dict(sha256='abc', constraint=dict(flies=['f1', 'f2', 'f3', 'f4']))
    monkeypatch.setattr(M, 'require_lock', lambda **kw: lock)
    monkeypatch.setattr(M, '_commits', lambda: {})
    full = _identity_rows(lock)
    full[~((full.identity.str.startswith('builder')) & (full.wiring == 'P1'))].to_csv(tmp_path / 'identity.csv',
                                                                                    index=False)
    calls = []
    monkeypatch.setattr(M, 'identity_co', lambda log=print: calls.append('co') or [])
    monkeypatch.setattr(M, 'identity_start', lambda log=print: calls.append('start') or [])
    monkeypatch.setattr(M, 'identity_drive', lambda log=print: calls.append('drive') or [])
    monkeypatch.setattr(M, 'identity_builder', lambda ws, log=print: calls.append(('builder', ws))
                        or full[full.identity.str.startswith('builder') & (full.wiring.isin(ws))]
                        [['identity', 'wiring', 'item', 'differ']].to_dict('records'))
    rec = M.part_identity(skip_done=True, log=lambda *a: None)
    assert calls == [('builder', ('P1',))] and rec['exact']
    calls.clear()
    assert M.part_identity(skip_done=True, log=lambda *a: None)['skipped'] and calls == []


# ---------------------------------------------------------------------------
# the rulings' edits 6 to 9 (the score's pieces)

def test_inside_where_read_counts_failed_holds():
    v = dict(P3=2.30, P4=2.10, M2=2.00, M3=2.00)
    assert M.inside_where_read(v, 2.14)['inside']
    r = M.inside_where_read(v, 2.14, failed=['M2', 'M3'])
    assert r['above'] == ['M2', 'M3', 'P3'] and not r['inside'] and r['failed_holds'] == ['M2', 'M3']
    # a failed read with no reading still counts, and completes the four
    r = M.inside_where_read(dict(P3=2.0, P4=2.0, M2=2.0), 2.14, failed=['M3'])
    assert r['complete'] and r['n_above'] == 1 and r['inside']


def test_letter_needs_both_points_classed():
    good = dict(any_meets=True, met_where_fitted=True, inside_where_read=True, price_within_bar=True,
                bands_kept=True, at_bound_determined=False)
    assert M.outcome_letter(False, **good, both_classed=True) == 'a'
    assert M.outcome_letter(False, **good, both_classed=False) == 'b'
    assert M.outcome_letter(False, **dict(good, inside_where_read=False), both_classed=False) == 'd'
    assert M.is_classed(dict(cls='holds')) and not M.is_classed(dict(cls='no class')) and not M.is_classed(None)


def _resampled(share_improves, K=101, seed=0):
    """A planted E143 Resampled: per reference the name's stage error below the reference's by 0.05 on a share of
    the resamples (and on all the flies, the last reference), by 0 on the rest."""
    from experiments import E143_megamat_fly_sampling as E143
    rng = np.random.default_rng(seed)
    ref = 1.0 + 0.01 * rng.standard_normal((K, 8))
    good = np.zeros(K, bool)
    good[:int(round(share_improves * (K - 1)))] = True
    good[-1] = True
    name = ref - np.where(good, 0.05, 0.0)[:, None]
    return E143.Resampled(mega={'stage': {'E170:con': name, 'E170:start': ref, 'family': ref + 0.1}}, guard={},
                          panels={}, guard_panels={})


def test_class_shares_and_the_near_tie():
    rec = dict(cls='holds', megamat=dict(complete=True, se=0.01, spread=0.02, change=-0.05), stages={}, panels={},
               reasons=[], control_fall=None)
    krow, rows = M.class_shares(rec, 'E170:con', 'E170:start', _resampled(0.9), F.T_WIRINGS)
    assert krow['share_scored'] == pytest.approx(0.9) and not krow['near_tie'] and krow['cls_all_flies'] == 'holds'
    assert krow['reference'] == 'E170:start' and rows and rows[0]['statistic'] == 'megamat'
    krow, _ = M.class_shares(rec, 'E170:con', 'E170:start', _resampled(0.7), F.T_WIRINGS)
    assert krow['share_scored'] == pytest.approx(0.7) and krow['near_tie']
    # against the family the same name improves on every resample
    krow, _ = M.class_shares(rec, 'E170:con', 'family', _resampled(0.7), F.T_WIRINGS)
    assert krow['share_scored'] == 1.0
    sub = M.restrict_to(_resampled(0.5), 'E170:con', 'E170:start', F.T_WIRINGS)
    assert set(sub.mega['stage']) == {'E170:con', 'family'} and sub.mega['stage']['family'].shape == (101, 4)


def test_constraint_rows_and_meets_both():
    rec = _co_rec()
    cr = dict(co_matched_a=rec['ceilings']['a']['ceiling'] + 0.1, co_matched_b=1.0, excess_a=0.5, excess_b=0.0,
              co_record=2.5, excess_record_a=1.0, excess_record_b=2.0)
    df = M.constraint_rows({('start', 'S'): cr, ('con', 'T'): cr}, rec)
    assert len(df) == 4 and set(df.half) == {'a', 'b'}
    b = df[(df.point == 'start') & (df.half == 'b')].iloc[0]
    assert b.floor == pytest.approx(rec['ceilings']['b']['half_mean'] - rec['ceilings']['b']['atyp'])
    assert b.mark == "below the flies' range" and df[df.half == 'a'].mark.eq('').all()
    h = pd.DataFrame([dict(eval=0, loss_sim=0.95, excess_a=0.0, excess_b=0.0, hold_ok_real=True),
                      dict(eval=1, loss_sim=0.90, excess_a=0.0, excess_b=0.0, hold_ok_real=False),
                      dict(eval=2, loss_sim=0.93, excess_a=0.0, excess_b=0.3, hold_ok_real=True),
                      dict(eval=3, loss_sim=0.97, excess_a=0.0, excess_b=0.0, hold_ok_real=True)])
    assert M.meets_both(h) == dict(n_meet_both=2, lowest_strength=0.95, lowest_strength_eval=0)
    assert M.meets_both(h.iloc[1:3])['n_meet_both'] == 0


def test_claws_after_beside():
    stages = ('kc_claw', 'kc_soma')
    sp = dict(stage=0.020, kc_claw=0.03, kc_soma=0.04)
    twin = {w: dict(stage=0.90, kc_claw=0.8, kc_soma=0.9) for w in F.T_WIRINGS}
    con = {w: dict(stage=0.905, kc_claw=0.8, kc_soma=0.9) for w in F.T_WIRINGS}
    con_after = {w: dict(stage=0.95, kc_claw=0.85, kc_soma=0.9) for w in F.T_WIRINGS}
    r = M.claws_after_beside(dict(con=con, twin=twin), dict(con=con_after, twin=twin), sp, stages, F.T_WIRINGS)
    assert r['con']['stage_before'] == pytest.approx(0.905) and r['con']['stage_after'] == pytest.approx(0.95)
    assert r['price']['within_bar_before'] and not r['price']['within_bar_after'] and r['price']['near_tie']
    r = M.claws_after_beside(dict(con=con, twin=twin), dict(con=con, twin=twin), sp, stages, F.T_WIRINGS)
    assert not r['price']['near_tie']


# ---------------------------------------------------------------------------
# the claims and the confirming read (edit 11)

def test_moves_class_claims_and_confirmed():
    ws = list(F.WIRINGS)
    start = {w: 2.0 for w in ws}
    toward = {w: (1.0 if i < 6 else 2.0) for i, w in enumerate(ws)}
    c = M.moves_class(toward, start, 0.5)
    assert c['classed'] and c['n_toward'] == 6 and c['moves_toward'] and not c['moves_away'] and c['need'] == 6
    assert M.claim_holds(M.MOVES_TOWARD, c) and M.claim_holds(M.NOT_AWAY, c)
    away = {w: (3.0 if i < 6 else 2.0) for i, w in enumerate(ws)}
    c = M.moves_class(away, start, 0.5)
    assert c['moves_away'] and not M.claim_holds(M.NOT_AWAY, c) and not M.claim_holds(M.MOVES_TOWARD, c)
    # absolute errors: a point that crosses below the flies by as much as the start sits above does not move
    c = M.moves_class({w: -2.0 for w in ws}, start, 0.5)
    assert c['n_toward'] == 0 and c['n_away'] == 0
    assert M.claim_holds(M.NOT_AWAY, M.moves_class({w: 2.0 for w in ws[:7]}, start, 0.5)) is None
    assert M.confirmed_of({'a': True, 'b': None, 'c': True}) and not M.confirmed_of({'a': True, 'b': None, 'c': False})


def test_confirm_refuses_without_committed_claims_and_a_second_time(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setattr(M, 'CLAIMS_COPY', tmp_path / 'E170_claims.json')
    with pytest.raises(PermissionError):
        M.part_confirm(log=lambda *a: None)
    (tmp_path / 'classes.json').write_text('{}')
    rec = dict(points={}, classes_sha256=M._sha256_file(tmp_path / 'classes.json'))
    rec['sha256'] = M._lock_sha(rec)
    txt = json.dumps(rec)
    M.CLAIMS_COPY.write_text(txt)
    (tmp_path / M.CLAIMS_NAME).write_text(txt)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert M.require_claims()['sha256'] == rec['sha256']
    (tmp_path / 'classes.json').write_text('{"changed": 1}')
    with pytest.raises(ValueError):
        M.require_claims()
    with pytest.raises(RuntimeError):
        M.make_claims(log=lambda *a: None)          # never written again
    (tmp_path / M.CONFIRM_RECORD).write_text('{}')
    with pytest.raises(RuntimeError):
        M.part_confirm(log=lambda *a: None)
