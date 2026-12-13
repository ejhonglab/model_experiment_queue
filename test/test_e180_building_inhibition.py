"""Tests of experiments/E180_building_inhibition.py (E180, an inhibition that builds during the pulse: APL slowed) on
planted values: the arms as data (names, kwargs, E175's Arm), step 1's 32 reads and their order, step 2's reads from
the gate (32 an arm, at most 64), a read's claim and its check of olfsysm's time constant, `apl_taum`'s path from the
arm to fit_mb_model (each link with a mock: E175's simulate_read, E136's hold_at, E83's build_simulator, pyolfsysm's
make_fixed_param_kc_simulator, and olfsysm's own parameter), part I's spec and its comparison, the identities' record,
the lock (its draft, its sha256, the committed draft's constants), the rulings, the lanes, the classes (the fall and
falls past it, the bracket, the gate on the base and its panels, an arm's record), step 2's rule, the outcomes, and the
flies' traces' ratio against E84's own reading. No model is built or run."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E175_flies_pulse_stages as P
from experiments import E180_building_inhibition as M

T4 = ('P3', 'P4', 'M2', 'M3')
S4 = ('real', 'P1', 'P2', 'M1')
W8 = S4 + T4
STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
IVALS = {'pn_bouton': dict(lo=0.62, hi=0.73), 'kc_claw': dict(lo=0.46, hi=0.58)}


# ---------------------------------------------------------------------------
# the arms as data


def test_specs_names_and_kwargs():
    s = M.make_spec('family', 1.0)
    assert s.name == 'family-taum1' and s.kwargs() == {'apl_taum': 1.0} and s.pulse_key == 'flies'
    a = s.arm()
    assert isinstance(a, P.Arm) and a.base == 'family' and a.adaptation == 'taum1' and a.kwargs() == {'apl_taum': 1.0}
    assert '_' not in a.name and a.name not in P.ARM_BY_NAME
    assert [x.name for x in M.step1_specs()] == ['family-taum1', 'family-taum3', 'fitted-taum1', 'fitted-taum3']
    h = M.make_spec('fitted', 3.0, pulse=0.5)
    assert h.name == 'fitted-taum3-p05' and h.pulse_key == 'half' and h.arm().kwargs() == {'apl_taum': 3.0}
    assert h.base_name() == 'A1' and M.make_spec('family', 3.0).base_name() == 'family'
    i = M.make_spec('fitted', 0.05)
    assert i.name == 'fitted-taum0.05' and i.identity and i.kwargs() == {'apl_taum': 0.05}
    for n in ('family-taum1', 'family-taum3', 'fitted-taum1', 'fitted-taum3', 'fitted-taum3-p05', 'family-taum0.05'):
        assert M.parse_spec(n).name == n
    for bad in (dict(base='calyx1000', taum=1.0), dict(base='family', taum=2.0), dict(base='family', taum=1.0, pulse=3.0),
                dict(base='family', taum=0.05, pulse=0.5)):
        with pytest.raises(ValueError):
            M.make_spec(**bad)
    for bad in ('family', 'family-taum2', 'family-dep0.01', 'family-taum1-r3', 'calyx1000-taum1', 'family-taumx'):
        with pytest.raises(ValueError):
            M.parse_spec(bad)
    # olfsysm's default is the one the code names
    assert M.TAUM_DEFAULT == 0.05 and M.TAUM_VALUES == (1.0, 3.0)


def test_step1_reads_and_order():
    pts = M.planned_reads('step1')
    assert len(pts) == M.STEP1_COUNT == 32
    tags = [P.read_tag(pt) for _, pt in pts]
    assert len(set(tags)) == 32 and all(pt.wiring in T4 for _, pt in pts)
    assert {pt.panel for _, pt in pts} == {'megamat', 'apl16'} and all(s.name == pt.arm for s, pt in pts)
    assert all(not s.identity and s.pulse is None for s, _ in pts)
    # per arm, per panel (megamat first), T's wirings
    assert [P.read_tag(pt) for _, pt in pts[:8]] == ([f'family-taum1_megamat_{w}' for w in T4]
                                                     + [f'family-taum1_apl16_{w}' for w in T4])
    assert pts[-1][1] == P.ReadPt('fitted-taum3', 'apl16', 'M3')
    with pytest.raises(ValueError):
        M.planned_reads('A')


def test_step2_reads_from_the_gate():
    assert M.planned_reads('step2', {}) == [] and M.planned_reads('step2', None) == []
    one = M.planned_reads('step2', {'arms': ['fitted-taum3']})
    assert len(one) == 32 == M.STEP2_PER_ARM
    by = {}
    for s, pt in one:
        by.setdefault((s.name, pt.panel), []).append(pt.wiring)
    assert by == {('fitted-taum3', 'megamat'): list(S4), ('fitted-taum3', 'apl16'): list(S4),
                  ('fitted-taum3', 'validation2'): list(W8), ('fitted-taum3', 'mixtures'): list(W8),
                  ('fitted-taum3-p05', 'megamat'): list(W8)}
    assert M.twin_kws(M.parse_spec('fitted-taum3-p05')) == dict(pulse=0.5, windows={'onset': (0.0, 0.5)}, record={})
    assert M.twin_kws(M.parse_spec('fitted-taum3')) == {}
    two = M.planned_reads('step2', {'arms': ['family-taum1', 'fitted-taum3']})
    assert len(two) == 64 == M.STEP2_MAX and len({P.read_tag(pt) for _, pt in two}) == 64
    # step 1's tags and step 2's do not meet
    assert not {P.read_tag(pt) for _, pt in two} & {P.read_tag(pt) for _, pt in M.planned_reads('step1')}
    with pytest.raises(RuntimeError):
        M.planned_reads('step2', {'arms': ['family-taum1', 'family-taum3', 'fitted-taum1']})
    for bad in ('fitted-taum3-p05', 'family-taum0.05'):
        with pytest.raises(ValueError):
            M.step2_groups(bad)


# ---------------------------------------------------------------------------
# the read, its claim and olfsysm's time constant


class _Kc:
    def __init__(self, taum):
        self.apl_taum = taum


class _Mp:
    def __init__(self, taum):
        self.kc = _Kc(taum)


class _Built:
    def __init__(self, taum):
        self._mp = _Mp(taum)

    def vars(self):
        return self._mp, None, None


def test_read_claims_and_checks_the_time_constant(monkeypatch, tmp_path):
    from experiments import E134_population_baseline as B
    ctx = P.Ctx(M.EXPERIMENT, M.SCRIPT, tmp_path, (tmp_path / 'read',), 'lock-sha-planted', label='E180')
    calls = []
    ran = {'taum': None}

    def sim(arm, panel, wiring, z, label='', **kw):
        calls.append((arm.name, arm.kwargs(), dict(z), kw))
        return dict(built=_Built(arm.kwargs()['apl_taum'] if ran['taum'] is None else ran['taum']))
    monkeypatch.setattr(P, 'simulate_read', sim)
    monkeypatch.setattr(P, 'save_read', lambda pt, arm, z, rr, lane, ctx: dict(
        tag=P.read_tag(pt), seconds=1.0, peak_rss_gb=1.0, hold_n_sims=2, lock_sha256=ctx.lock_sha256,
        apl_taum=arm.kwargs()['apl_taum']))
    monkeypatch.setattr(M, 'check_memory', lambda *a: None)
    s = M.make_spec('fitted', 3.0)
    row = M.read(s, P.ReadPt(s.name, 'megamat', 'P3'), 'viki', ctx, {'kckc': 1.17}, log=lambda *a: None)
    assert row['tag'] == 'fitted-taum3_megamat_P3' and row['lock_sha256'] == 'lock-sha-planted'
    assert row['apl_taum'] == 3.0
    assert calls[-1] == ('fitted-taum3', {'apl_taum': 3.0}, {'kckc': 1.17}, {})
    assert json.loads((tmp_path / 'claims' / row['tag'] / 'claim.json').read_text())['lane'] == 'viki'
    # the half-second pulse: E134's reading
    h = M.make_spec('fitted', 3.0, pulse=0.5)
    M.read(h, P.ReadPt(h.name, 'megamat', 'P3'), 'viki', ctx, {}, log=lambda *a: None)
    assert calls[-1][3] == dict(pulse=0.5, windows={'onset': (0.0, 0.5)}, record={})
    # claimed, done, another arm's point, part I's arm
    assert M.read(s, P.ReadPt(s.name, 'megamat', 'P3'), 'hal', ctx, {}, log=lambda *a: None) is None
    assert M.read(s, P.ReadPt(s.name, 'apl16', 'P3'), 'hal', ctx, {}, done={'fitted-taum3_apl16_P3'}) is None
    with pytest.raises(ValueError):
        M.read(s, P.ReadPt('family-taum3', 'apl16', 'P3'), 'hal', ctx, {})
    i = M.make_spec('family', 0.05)
    with pytest.raises(ValueError):
        M.read(i, P.ReadPt(i.name, 'megamat', 'P3'), 'hal', ctx, {})
    # olfsysm ran with another time constant: refused, nothing saved, the claim released
    ran['taum'] = 0.05
    with pytest.raises(RuntimeError, match='apl_taum'):
        M.read(s, P.ReadPt(s.name, 'apl16', 'M2'), 'hal', ctx, {}, log=lambda *a: None)
    assert B.claim('fitted-taum3_apl16_M2', 'other', root=tmp_path)
    assert M.check_taum(s, dict(built=_Built(3.0))) == 3.0


# ---------------------------------------------------------------------------
# apl_taum's path from the arm to fit_mb_model (each link with a mock; no model is built)


def test_apl_taum_reaches_hold_at_and_the_build(monkeypatch):
    """E175's simulate_read passes the arm's kwargs to E136's hold_at (extra_kws) and the hold's kws to E134's
    build_family, so the run is built again with apl_taum."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    r = pd.DataFrame(np.zeros((3, 2)), columns=['a', 'b'])
    seen = {}

    def hold_at(arm, z, wiring, panel, label='', extra_kws=None, **kw):
        seen['hold_extra'] = dict(extra_kws)
        hold = dict(params={'fixed_thr': 1.0}, params_off={'fixed_thr': 1.0}, on=(r, r), off=(r, r))
        return dict(hold=hold, kws=dict(extra_kws), orn=None, targets=(1, 1, 0.1, 0.1), p0={})

    def build_family(wiring, panel, params, orn=None, extra_kws=None):
        seen['build_extra'] = dict(extra_kws)
        return _Built(extra_kws['apl_taum'])
    monkeypatch.setattr(F, 'hold_at', hold_at)
    monkeypatch.setattr(B, 'build_family', build_family)
    monkeypatch.setattr(P, 'run_conditions', lambda built, p, poff, windows, record, claw_reader=None: (
        {c: dict(spike_counts=r, responses=r) for c in ('on', 'off')}, {'on': None, 'off': None}))
    s = M.make_spec('family', 3.0)
    rr = P.simulate_read(s.arm(), 'megamat', 'P3', {}, label='test')
    assert seen['hold_extra'] == dict(apl_taum=3.0, time_stim_end=3.0, time_end=3.25)
    assert seen['build_extra']['apl_taum'] == 3.0 and M.check_taum(s, rr) == 3.0
    rr = P.simulate_read(M.make_spec('family', 1.0).arm(), 'apl16', 'P3', {}, label='test')
    assert seen['hold_extra'] == dict(apl_taum=1.0, time_stim_end=2.0, time_end=2.25)


def test_hold_at_passes_apl_taum_to_the_simulator(monkeypatch):
    """E136's hold_at adds `extra_kws` last to the model kwargs that E83's build_simulator gets, and returns them."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments import E77_input_screen as E77
    from experiments import E83_cross_wiring_fit as E83
    seen = {}
    monkeypatch.setattr(F, 'start_params', lambda wiring, panel='megamat': (
        dict(fixed_thr=1.0, wAPLKC_scale=1.0, wKCAPL_scale=1.0, wAPLPN_scale=1.0, wPNAPL_scale=1.0,
             wKCKC_scale=0.0), {}))
    monkeypatch.setattr(B, 'panel_input', lambda panel: pd.DataFrame(np.ones((2, 3))))
    monkeypatch.setattr(E83, 'wiring_parts', lambda wiring: dict(breadth='planted-breadth'))
    monkeypatch.setattr(F, 'read_targets', lambda wiring, panel, n, lock=None: (10, 5, 0.1, 0.05))

    def build_simulator(label, orn=None, breadth=None, params=None, extra_kws=None, input_tag=None):
        seen['extra'] = dict(extra_kws)
        seen['breadth'] = breadth
        return None, {}

    def hold_rates(build, **kw):
        build()
        return dict(planted=True)
    monkeypatch.setattr(E83, 'build_simulator', build_simulator)
    monkeypatch.setattr(E77, 'hold_rates', hold_rates)
    h = F.hold_at('family', {}, 'P3', 'megamat', label='test', lock={}, extra_kws=dict(apl_taum=3.0, time_end=3.25))
    assert seen['extra']['apl_taum'] == 3.0 and seen['extra']['time_end'] == 3.25
    assert h['kws']['apl_taum'] == 3.0 and seen['breadth'] == 'planted-breadth'


def test_build_simulator_passes_apl_taum_to_pyolfsysm(monkeypatch):
    """E83's build_simulator passes its extra_kws to make_fixed_param_kc_simulator."""
    from experiments import E10_joint_fit as J
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as MB
    seen = {}

    class Stop(Exception):
        pass

    def mfp(orn, initial_params=None, **kws):
        seen.update(kws)
        raise Stop()
    w = pd.Series([1.0, 2.0])
    monkeypatch.setattr(E83, 'wiring_parts', lambda label: dict(
        p=dict(wKCKC_scale=0.0), W=pd.DataFrame(np.ones((2, 2))), breadth=w,
        wnorm=dict(wAPLKC=w, wKCAPL=w, wAPLPN=w, wPNAPL=w)))
    monkeypatch.setattr(J, 'breadth_weights', lambda a, b, k: a)
    monkeypatch.setattr(MB, 'make_fixed_param_kc_simulator', mfp)
    with pytest.raises(Stop):
        E83.build_simulator('P3', orn=pd.DataFrame(np.ones((2, 2))), breadth=w, extra_kws=dict(apl_taum=3.0))
    assert seen['apl_taum'] == 3.0


def test_pyolfsysm_passes_apl_taum_to_fit_mb_model_and_olfsysm(monkeypatch):
    """make_fixed_param_kc_simulator passes apl_taum to fit_mb_model (also with its parameters fixed), and
    fit_mb_model's own setter puts it in olfsysm's mp.kc.apl_taum (0.05 by default)."""
    from pyolfsysm import mb_model as MB
    seen = {}

    class Stop(Exception):
        pass

    def fit(orn, **kws):
        seen.update(kws)
        raise Stop()
    monkeypatch.setattr(MB, 'fit_mb_model', fit)
    orn = pd.DataFrame(np.ones((3, 2)), columns=['a', 'b'])
    with pytest.raises(Stop):
        MB.make_fixed_param_kc_simulator(orn, apl_taum=3.0)
    assert seen['apl_taum'] == 3.0 and seen['return_olfsysm_vars']
    assert 'apl_taum' not in MB._tuning_only_kws and 'apl_taum' in MB.APL_DYNAMICS_PARAMS
    kept = MB._fixed_param_model_kws(dict(apl_taum=3.0, target_sparsity=0.1), dict(fixed_thr=1.0, wAPLKC_scale=1.0,
                                                                                  wKCAPL_scale=1.0))
    assert kept['apl_taum'] == 3.0 and 'target_sparsity' not in kept
    mp = MB.osm.ModelParams()
    assert mp.kc.apl_taum == M.TAUM_DEFAULT
    for t in (*M.TAUM_VALUES, M.TAUM_DEFAULT):
        MB.set_apl_dynamics_params(mp, MB.apl_dynamics_param_dict(apl_taum=t))
        assert mp.kc.apl_taum == t


# ---------------------------------------------------------------------------
# part I and the identities' record


def test_identity_spec():
    spec = M.identity_spec()
    assert [(s.name, p, tag) for s, p, tag in spec] == [
        ('family-taum0.05', 'megamat', 'family_megamat_P3'), ('fitted-taum0.05', 'megamat', 'fitted_megamat_P3'),
        ('family-taum0.05', 'apl16', 'family_apl16_P3')]
    assert all(s.kwargs() == {'apl_taum': 0.05} for s, _, _ in spec)
    assert M.IDENTITY_CHECKS == ('e175|family|megamat', 'e175|fitted|megamat', 'e175|family|apl16')
    # the code a read rests on
    assert M.CODE_FILES[0] == M.SCRIPT and set(P.CODE_FILES) <= set(M.CODE_FILES)
    assert 'experiments/E175_lock.json' in M.CODE_FILES and 'experiments/E180_step0.py' not in M.CODE_FILES


def test_identity_e175_compares_with_e175s_read(monkeypatch):
    from kcq import stage_readings as R
    r = pd.DataFrame(np.array([[0.0, 1.0], [1.0, 0.0]]), columns=['2h', 'IaA'])
    c = pd.DataFrame(np.array([[0.0, 3.0], [2.0, 0.0]]), columns=['2h', 'IaA'])
    sp = pd.DataFrame(dict(odor=[1, 0, 0], kc=[0, 1, 1], step=[5, 6, 9], time_s=[0.1, 0.2, 0.3]))

    class Run:
        info = dict(params={'fixed_thr': 1.5, 'wAPLKC_scale': 2.0}, params_off={'fixed_thr': 1.5, 'wAPLKC_scale': 0.0})
        conditions = {cc: dict(spike_counts=c, responses=r) for cc in R.CONDITIONS}
    seen = {}

    def sim(arm, panel, wiring, z, label=''):
        seen['arm'], seen['z'] = arm, z
        return dict(out={cc: dict(spike_counts=c.copy(), responses=r.copy()) for cc in R.CONDITIONS},
                    spikes={cc: sp.copy() for cc in R.CONDITIONS}, built=_Built(0.05), seconds=1.0, peak_rss_gb=1.0,
                    hold=dict(params=dict(Run.info['params']), params_off=dict(Run.info['params_off'])))
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: Run())
    monkeypatch.setattr(P, 'load_spike_times', lambda tag, dirs=None: {cc: sp for cc in R.CONDITIONS})
    monkeypatch.setattr(P, 'simulate_read', sim)
    monkeypatch.setattr(M, 'check_memory', lambda *a: None)
    lock175 = dict(bases={'fitted': dict(z={'kckc': 1.17}), 'family': dict(z={})})
    rows = M.identity_e175('fitted', 'megamat', lock175, log=lambda *a: None)
    assert seen['arm'].kwargs() == {'apl_taum': 0.05} and seen['z'] == {'kckc': 1.17}
    assert all(x['differ'] == 0 for x in rows) and {x['check'] for x in rows} == {'e175|fitted|megamat'}
    items = {x['item'] for x in rows}
    assert {'olfsysm apl_taum', 'on spike_counts', 'off responses', 'on spike times', 'hold fixed_thr',
            'hold off_wAPLKC_scale'} <= items

    def sim2(arm, panel, wiring, z, label=''):
        out = sim(arm, panel, wiring, z, label)
        out['out']['off']['spike_counts'].iloc[0, 1] = 4.0
        out['built'] = _Built(1.0)
        return out
    monkeypatch.setattr(P, 'simulate_read', sim2)
    bad = {x['item']: x['differ'] for x in M.identity_e175('family', 'apl16', lock175, log=lambda *a: None)}
    assert bad['off spike_counts'] == 1 and bad['olfsysm apl_taum'] == 1 and bad['on spike_counts'] == 0
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: None)
    nr = M.identity_e175('family', 'megamat', lock175, log=lambda *a: None)
    assert len(nr) == 1 and nr[0]['differ'] is None


def test_identity_summary_and_records(monkeypatch, tmp_path):
    lock = dict(sha256='L')
    rows = [dict(check=c, wiring='P3', item='on spike_counts', differ=0, seconds=1.0, peak_rss_gb=1.0)
            for c in M.IDENTITY_CHECKS]
    s = M.identity_summary(pd.DataFrame(rows), lock)
    assert s['complete'] and s['exact'] and s['lock_sha256'] == 'L'
    s = M.identity_summary(pd.DataFrame(rows[:2]), lock)
    assert not s['complete'] and s['missing'] == ['e175|family|apl16']
    s = M.identity_summary(pd.DataFrame(rows + [dict(rows[0], item='x', differ=3)]), lock)
    assert s['complete'] and not s['exact'] and s['failed'][0]['item'] == 'x'
    s = M.identity_summary(pd.DataFrame(rows + [dict(rows[0], item='y', differ=None)]), lock)
    assert not s['complete']
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    with pytest.raises(PermissionError):
        M.identity_record(lock, 'abc')
    P._write_json(M.identity_paths('abc')[1], dict(code_state=dict(digest='abc'), lock_sha256='L', complete=True,
                                                   exact=False, failed=['x']))
    with pytest.raises(RuntimeError):
        M.identity_record(lock, 'abc')
    reads = pd.DataFrame(dict(tag=['t1'], code_digest=['abc']))
    assert M.require_identity_of_reads(lock, reads)['exact'] is False
    P._write_json(M.identity_paths('abc')[1], dict(code_state=dict(digest='abc'), lock_sha256='L', complete=True,
                                                   exact=True))
    assert M.require_identity_of_reads(lock, reads)['exact'] is True
    with pytest.raises(PermissionError):
        M.identity_record(dict(sha256='other'), 'abc')
    with pytest.raises(PermissionError):
        M.require_identity_of_reads(lock, pd.DataFrame(dict(tag=['t1'], code_digest=[None])))


# ---------------------------------------------------------------------------
# the lock and the rulings


def _lock():
    """A planted lock with the code's constants."""
    rec = dict(experiment=M.EXPERIMENT, host='viki', time='now',
               arms=dict(taum_values=list(M.TAUM_VALUES), taum_default=M.TAUM_DEFAULT, bases=list(M.BASES_READ)),
               reads=dict(step1=dict(n_reads=32), step2=dict(max_reads=64, per_arm=32)),
               classes=dict(gate_bar=0.030, step2_bar=0.020, min_wirings_t=3, bound_level=79),
               open_points=[dict(p) for p in M.OPEN_POINTS])
    rec['sha256'] = P._lock_sha(rec)
    return rec


def test_open_points_have_point_chosen_why():
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids)) >= 10
    for p in M.OPEN_POINTS:
        assert set(p) == {'id', 'point', 'chosen', 'why'} and all(p[k] for k in p)
    assert {'apl_pre_odor', 'step2_rule', 'form_reader', 'tnt_ratio', 'step0_gain', 'ln_slow_start'} <= set(ids)


def test_lock_constants_and_its_sha256(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    lock = _lock()
    M.check_lock_constants(lock)
    assert P._lock_sha(dict(lock, time='later', host='hal')) == lock['sha256']
    for change in (dict(open_points=lock['open_points'][:-1]), dict(classes=dict(lock['classes'], gate_bar=0.02)),
                   dict(reads=dict(lock['reads'], step1=dict(n_reads=30))),
                   dict(arms=dict(lock['arms'], taum_values=[1.0, 2.0]))):
        with pytest.raises(ValueError):
            M.check_lock_constants(dict(lock, **change))
    copy, shared = tmp_path / 'E180_lock.json', tmp_path / 'lock.json'
    txt = json.dumps(lock, indent=1) + '\n'
    copy.write_text(txt)
    shared.write_text(txt)
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert M.require_lock(copy=copy, shared=shared)['sha256'] == lock['sha256']
    shared.write_text(txt.replace('viki', 'hal'))
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    d = dict(lock, draft=True)
    d['sha256'] = P._lock_sha(d)
    copy.write_text(json.dumps(d))
    shared.write_text(json.dumps(d))
    with pytest.raises(PermissionError, match='draft'):
        M.require_lock(copy=copy, shared=shared)


def test_make_lock_draft_then_lock(monkeypatch, tmp_path):
    copy, out = tmp_path / 'E180_lock.json', tmp_path / 'res'
    out.mkdir()
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    monkeypatch.setattr(M, 'out_dir', lambda: out)
    rec = _lock()
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(rec))
    d = M.make_lock(draft=True, log=lambda *a: None)
    assert d['draft'] and json.loads(copy.read_text())['draft'] and not (out / 'lock.json').exists()
    assert d['sha256'] == P._lock_sha(d) != rec['sha256']
    lk = M.make_lock(log=lambda *a: None)
    assert lk['sha256'] == rec['sha256'] and copy.read_bytes() == (out / 'lock.json').read_bytes()
    assert 'draft' not in json.loads(copy.read_text())
    assert M.make_lock(log=lambda *a: None)['sha256'] == rec['sha256']
    with pytest.raises(RuntimeError):
        M.make_lock(draft=True, log=lambda *a: None)
    rec2 = dict(rec, classes=dict(rec['classes'], bound_level=80))
    rec2['sha256'] = P._lock_sha(rec2)
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(rec2))
    with pytest.raises(RuntimeError):
        M.make_lock(log=lambda *a: None)
    (out / 'lock.json').unlink()
    copy.write_text(json.dumps(dict(rec, draft=True)))
    (out / 'reads_viki_viki.csv').write_text('tag\n')
    with pytest.raises(PermissionError):
        M.make_lock(log=lambda *a: None)


def test_the_committed_draft():
    """The committed lock (or its draft), where it exists: its sha256 is its contents', the code's constants are its,
    and a draft is refused."""
    if not M.LOCK_COPY.exists():
        pytest.skip('no lock committed yet')
    lock = json.loads(M.LOCK_COPY.read_text())
    assert lock['sha256'] == P._lock_sha(lock)
    M.check_lock_constants(lock)
    assert lock['reads']['step1']['n_reads'] == 32 and lock['reads']['step2']['max_reads'] == 64
    assert [p['id'] for p in lock['open_points']] == [p['id'] for p in M.OPEN_POINTS]
    assert lock['arms']['specs'][0]['kws'] == {'apl_taum': 1.0}
    assert lock['fall']['intervals']['pn_bouton']['lo'] < lock['fall']['intervals']['pn_bouton']['hi']
    assert lock['traces']['flies']['kernel'] == M.E84_KERNEL and lock['step0']['definitions']['n_cells'] == 15
    if lock.get('draft'):
        with pytest.raises(PermissionError):
            M.require_lock()


def test_check_rulings():
    lock = dict(sha256='L')
    rec = dict(lock_sha256='L', planner='a Fable subagent', points={p['id']: 'stands' for p in M.OPEN_POINTS})
    M.check_rulings(rec, lock)
    for bad in (dict(rec, lock_sha256='X'), dict(rec, planner=''), dict(rec, points={'apl_pre_odor': 'x'}),
                dict(rec, points=dict(rec['points'], other='x'))):
        with pytest.raises(PermissionError):
            M.check_rulings(bad, lock)


# ---------------------------------------------------------------------------
# the lanes


def test_lanes(monkeypatch, tmp_path):
    lock = dict(sha256='the-lock-sha')
    seen = []
    monkeypatch.setattr(M, 'require_lock', lambda: lock)
    monkeypatch.setattr(M, 'require_rulings', lambda lk: dict(sha256='r'))
    monkeypatch.setattr(P, 'require_lock', lambda: dict(bases={'fitted': dict(z={'kckc': 1.0}),
                                                               'family': dict(z={})}))
    monkeypatch.setattr(M, 'lane_code_state', lambda: dict(digest='D'))
    monkeypatch.setattr(M, 'require_identity', lambda lk, st: {})
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'read_dirs', lambda archive=True: [tmp_path / 'read'])

    def rd(spec, pt, lane, ctx, z, reclaim=False, done=None, log=print):
        seen.append((pt, ctx.lock_sha256, ctx.code_digest, z, ctx.experiment))
        return dict(tag=P.read_tag(pt))
    monkeypatch.setattr(M, 'read', rd)
    monkeypatch.setattr(P, 'rss_gb', lambda: 1.0)
    assert M.part_lane('step1', 'viki', log=lambda *a: None) == 32
    assert {x[1] for x in seen} == {'the-lock-sha'} and {x[2] for x in seen} == {'D'}
    assert {x[4] for x in seen} == {M.EXPERIMENT}
    assert seen[0][3] == {} and seen[-1][3] == {'kckc': 1.0}
    seen.clear()
    assert M.part_lane('step1', 'atlas', reverse=True, log=lambda *a: None) == 32
    assert seen[0][0] == P.ReadPt('fitted-taum3', 'apl16', 'M3') and seen[-1][0] == P.ReadPt('family-taum1',
                                                                                              'megamat', 'P3')
    # step 2 before the score: nothing; after it, the gate's arms
    assert M.part_lane('step2', 'viki', log=lambda *a: None) == 0
    (tmp_path / 'classes.json').write_text(json.dumps(dict(step2=dict(arms=['fitted-taum1']))))
    seen.clear()
    assert M.part_lane('step2', 'viki', log=lambda *a: None) == 32
    assert {x[0].arm for x in seen} == {'fitted-taum1', 'fitted-taum1-p05'}
    monkeypatch.setattr(P, 'rss_gb', lambda: 30.0)
    with pytest.raises(SystemExit) as e:
        M.part_lane('step1', 'viki', max_rss_gb=20.0, log=lambda *a: None)
    assert e.value.code == P.EXIT_RESTART
    with pytest.raises(NotImplementedError):
        M.part_step3()


# ---------------------------------------------------------------------------
# the classes on planted values


def _fall_rows(arm, ratios_b, ratios_c, wirings=T4):
    rows = []
    for s, rs in (('pn_bouton', ratios_b), ('kc_claw', ratios_c)):
        for w, r in zip(wirings, rs):
            rows.append(dict(arm=arm, wiring=w, stage=s, ratio=r, regions_differ=False))
    return pd.DataFrame(rows)


def test_fall_classes():
    # gives at the boutons (3 of 4 inside), falls past at the claws (3 of 4 under 0.46)
    f = M.fall_classes(_fall_rows('a', [0.65, 0.70, 0.72, 0.90], [0.40, 0.30, 0.45, 0.50]), IVALS, T4)
    assert f['status'] == 'read' and f['gives_at'] == ['pn_bouton'] and f['falls_past_at'] == ['kc_claw']
    assert not f['gives_both'] and f['stages']['pn_bouton']['inside'] == 3 and f['stages']['kc_claw']['below'] == 3
    assert f['stages']['pn_bouton']['t_mean'] == pytest.approx(np.mean([0.65, 0.70, 0.72, 0.90]))
    # the bounds are inside (inclusive), and under is strict
    f = M.fall_classes(_fall_rows('a', [0.62, 0.73, 0.70, 0.95], [0.46, 0.58, 0.5, 0.9]), IVALS, T4)
    assert f['gives_both'] and f['falls_past_at'] == []
    # regions that differ count as neither; 2 of 4 gives nothing, a near-tie
    rows = _fall_rows('a', [0.65, 0.70, 0.72, 0.90], [0.50, 0.50, 0.50, 0.90])
    rows.loc[(rows.stage == 'pn_bouton') & (rows.wiring == 'P3'), 'regions_differ'] = True
    f = M.fall_classes(rows, IVALS, T4)
    assert f['stages']['pn_bouton']['inside'] == 2 and f['stages']['pn_bouton']['not_read'] == ['P3']
    assert f['gives_at'] == ['kc_claw'] and f['stages']['pn_bouton']['near_tie']
    assert f['stages']['pn_bouton']['t_mean'] is None
    # no fall to the flies: the family's 0.94
    f = M.fall_classes(_fall_rows('a', [0.94] * 4, [0.94] * 4), IVALS, T4)
    assert f['gives_at'] == [] and f['falls_past_at'] == [] and f['stages']['kc_claw']['above'] == 4
    assert M.fall_classes(_fall_rows('a', [0.7] * 3, [0.5] * 3, T4[:3]), IVALS, T4)['status'] == P.NOT_READ
    assert 'waits' in M.fall_classes(_fall_rows('a', [0.7] * 4, [0.5] * 4), None, T4)['status']


def test_bracket():
    iv = IVALS['pn_bouton']
    assert M.bracket({1.0: 0.9, 3.0: 0.5}, iv) == 'brackets'
    assert M.bracket({1.0: 0.9, 3.0: 0.7}, iv) == 'inside'
    assert M.bracket({1.0: 0.9, 3.0: 0.8}, iv) == 'above'
    assert M.bracket({1.0: 0.5, 3.0: 0.4}, iv) == 'under'
    assert M.bracket({1.0: 0.9, 3.0: None}, iv) is None


def _vals(stage_t, extra=None):
    st = dict(zip(T4, stage_t))
    return {w: dict(stage=st.get(w, 1.0), downstream=st.get(w, 1.0), **{s: (extra or {}).get(s, 1.0) for s in STAGES})
            for w in W8}


def _spreads(stage=0.030, panel=0.05):
    from experiments import E136_stage_population_fit as F
    sp = dict(stage=stage, downstream=stage, **{s: 0.05 for s in STAGES})
    sp.update({'/'.join(k): panel for k in F.SCORED_PANELS})
    return sp


def test_improves_on_base_and_its_panels():
    from experiments import E136_stage_population_fit as F
    base = _vals([1.0, 1.0, 1.0, 1.0])
    # 0.040 under, a spread of 0.030: two standard errors 0.030, the bar 0.030: improves
    g = M.improves_on_base(F, _vals([0.96] * 4), base, _spreads(), STAGES, T4)
    assert g['improves'] and g['change'] == pytest.approx(-0.04)
    # 0.025 under: inside the bar
    assert not M.improves_on_base(F, _vals([0.975] * 4), base, _spreads(), STAGES, T4)['improves']
    # a stage worse beyond its spread
    g = M.improves_on_base(F, _vals([0.96] * 4, extra={'kc_soma': 1.06}), base, _spreads(), STAGES, T4)
    assert not g['improves'] and g['stage_worse'] == ['kc_soma']
    assert M.improves_on_base(F, None, base, _spreads(), STAGES, T4)['status'] == P.NOT_READ
    # the panels: missing before step 2; worse beyond the spread after
    pv = {k: {w: 1.0 for w in W8} for k in F.SCORED_PANELS}
    only_apl = {k: (v if k[0] == 'apl16' else {}) for k, v in pv.items()}
    p = M.panels_against_base(F, only_apl, pv, _spreads(), T4)
    assert p['status'] == P.NOT_READ and set(p['missing']) == {'validation2/validation2/on', 'mixtures/cmix/on'}
    worse = {k: ({w: 1.1 for w in W8} if k[0] == 'validation2' else v) for k, v in pv.items()}
    p = M.panels_against_base(F, worse, pv, _spreads(), T4)
    assert p['status'] == 'read' and p['worse'] == ['validation2/validation2/on']


def test_arm_record_on_planted_values(monkeypatch):
    from experiments import E136_stage_population_fit as F
    names = {a: M.variant_name(a) for a in ['family', 'fitted'] + [s.name for s in M.step1_specs()]}
    pv = {k: {w: 1.0 for w in W8} for k in F.SCORED_PANELS}
    pv_t = {k: ({w: 1.0 for w in T4} if k[0] == 'apl16' else {}) for k in F.SCORED_PANELS}
    mega = {names['family']: _vals([1.0] * 4), names['fitted']: _vals([1.0] * 4),
            names['family-taum1']: _vals([0.95] * 4), names['family-taum3']: _vals([1.01] * 4)}
    flags = {n: {w: '' for w in (W8 if n in (names['family'], names['fitted']) else T4)} for n in names.values()}
    flags[names['family-taum3']]['P4'] = 'rate_on'
    S = dict(names=names, mega=mega, pv={n: (pv if n in (names['family'], names['fitted']) else pv_t)
                                         for n in names.values()},
             flags=flags, spreads=_spreads(), guard={}, g_pv={}, g_spreads={})
    have = set(M._tags(('family', 'megamat', W8), ('family', 'apl16', W8), ('family-taum1', 'megamat', T4),
                       ('family-taum1', 'apl16', T4), ('family-taum3', 'megamat', T4), ('family-taum3', 'apl16', T4),
                       ('fitted-taum1', 'megamat', T4[:2])))
    fall = pd.concat([_fall_rows('family-taum1', [0.65, 0.70, 0.72, 0.90], [0.40, 0.30, 0.45, 0.50]),
                      _fall_rows('family-taum3', [0.65, 0.70, 0.72, 0.70], [0.50, 0.50, 0.52, 0.50])])
    reads = pd.DataFrame([dict(arm=a, panel='apl16', wiring=w, late_share_off=ls, max_count_off=mc)
                          for a, ls, mc in (('family', 0.3, 100), ('family-taum1', 0.1, 50), ('family-taum3', 0.3, 90))
                          for w in W8])
    form = dict(status='read', classes={f'{M.EXPERIMENT}|family-taum1': {'pn_bouton': dict(has=True),
                                                                         'kc_claw': dict(has=False)}})
    spec = M.parse_spec('family-taum1')
    r = M.arm_record(F, spec, STAGES, S, have, set(), 79.0, IVALS, fall, form, reads, pd.DataFrame(), None)
    assert r['status'] == 'read' and r['stage_change'] == pytest.approx(-0.05)
    assert r['gate']['improves'] and r['gate']['panels']['status'] == P.NOT_READ
    assert r['fall']['gives_at'] == ['pn_bouton'] and r['fall']['falls_past_at'] == ['kc_claw']
    assert r['form']['pn_bouton']['has'] and r['free']['status'] == 'read' and r['free']['bands_read']
    assert r['bounds_late']['status'] == 'read' and r['bounds_late']['bounds'] and r['bounds_late']['n_wirings'] == 4
    assert r['e139']['status'] == P.NOT_READ and not r['bands']['outside']
    # a flagged APL16 read: no class of the gate; the fall stands
    r3 = M.arm_record(F, M.parse_spec('family-taum3'), STAGES, S, have, set(), 79.0, IVALS, fall, dict(status='x'),
                      reads, pd.DataFrame(), None)
    assert r3['bands']['outside'] and r3['gate']['improves'] is False and r3['fall']['gives_both']
    assert r3['form']['status'] == 'x'
    # a failed hold: no class; reads missing: not read
    rf = M.arm_record(F, spec, STAGES, S, have, {'family-taum1_apl16_M2'}, 79.0, IVALS, fall, form, reads,
                      pd.DataFrame(), None)
    assert rf['status'] == P.HOLD_FAILS
    rn = M.arm_record(F, M.parse_spec('fitted-taum1'), STAGES, S, have, set(), 79.0, IVALS, fall, form, reads,
                      pd.DataFrame(), None)
    assert rn['status'] == P.NOT_READ and len(rn['reads']) == 2


# ---------------------------------------------------------------------------
# step 2's rule and the outcomes


def _rec(change, gives=(), past=(), form=(), e=False, status='read'):
    st = {s: dict(has=s in form) for s in P.FALL_STAGES}
    return dict(status=status, stage_change=change, gate=dict(improves=e),
                fall=dict(status='read', gives_at=list(gives), falls_past_at=list(past),
                          gives_both=len(gives) == 2), form=st)


def test_step2_rule():
    recs = {'family-taum1': _rec(0.010, gives=['pn_bouton']), 'family-taum3': _rec(0.030, gives=['pn_bouton']),
            'fitted-taum1': _rec(-0.005, form=['kc_claw']), 'fitted-taum3': _rec(0.0, past=['kc_claw'])}
    s = M.step2_rule(recs)
    assert s['complete'] and s['arms'] == ['fitted-taum1', 'family-taum1'] and s['n_reads'] == 64
    # above the bar with the fall: out; falls past: out
    assert set(s['qualified']) == {'fitted-taum1', 'family-taum1'}
    # (e) enters with a stage error above... no: (e) improves, so its change is negative
    recs['fitted-taum3'] = _rec(-0.05, e=True)
    s = M.step2_rule(recs)
    assert s['arms'] == ['fitted-taum3', 'fitted-taum1'] and s['qualified']['fitted-taum3']['e']
    # a failed hold does not qualify, and the rule does not wait on it
    recs['fitted-taum3'] = dict(status=P.HOLD_FAILS)
    assert M.step2_rule(recs)['arms'] == ['fitted-taum1', 'family-taum1']
    # an arm not read: the rule waits
    recs['family-taum3'] = dict(status=P.NOT_READ)
    s = M.step2_rule(recs)
    assert not s['complete'] and s['arms'] == [] and s['waits'] == ['family-taum3']
    # none qualifies
    s = M.step2_rule({a: _rec(0.0) for a in recs})
    assert s['complete'] and s['arms'] == [] and s['n_reads'] == 0
    # ties by name
    s = M.step2_rule({'b': _rec(0.0, gives=['kc_claw']), 'a': _rec(0.0, gives=['kc_claw']),
                      'c': _rec(0.0, gives=['kc_claw'])})
    assert s['arms'] == ['a', 'b']


def test_outcome_letters():
    base = {'family-taum1': _rec(0.0), 'family-taum3': _rec(0.0), 'fitted-taum1': _rec(0.0),
            'fitted-taum3': _rec(0.0)}
    o = M.outcome_letters(True, base, None)
    assert o['letter'] == 'c' and o['beside'] == [] and o['step0_passes'] is None
    one = dict(base, **{'family-taum3': _rec(0.0, gives=['kc_claw'])})
    assert M.outcome_letters(True, one, None)['letter'] == 'b'
    past = dict(base, **{'fitted-taum3': _rec(0.0, past=['pn_bouton'])})
    assert M.outcome_letters(True, past, None)['letter'] == 'b'
    both = dict(base, **{'fitted-taum1': _rec(0.0, gives=['pn_bouton', 'kc_claw'], form=['kc_claw'], e=True)})
    o = M.outcome_letters(True, both, {'passes': {'lat4': dict(passes=True)}})
    assert o['letter'] == 'a' and o['beside'] == ['d', 'e', 'f'] and o['step0_passes'] is True
    assert M.outcome_letters(False, both, None)['letter'] == 'z'
    # a failed hold: (g), the letter does not wait on it
    hf = dict(base, **{'fitted-taum3': dict(status=P.HOLD_FAILS)})
    o = M.outcome_letters(True, hf, {'passes': {'lat4': dict(passes=False)}})
    assert o['letter'] == 'c' and o['beside'] == ['g'] and o['hold_failed'] == ['fitted-taum3']
    assert o['step0_passes'] is False
    # an arm not read, or its fall not read: the letter waits; a base's failed hold: it waits too
    nr = dict(base, **{'family-taum1': dict(status=P.NOT_READ)})
    assert M.outcome_letters(True, nr, None)['letter'] is None
    nf = dict(base, **{'family-taum1': dict(_rec(0.0), fall=dict(status=P.NOT_READ))})
    o = M.outcome_letters(True, nf, None)
    assert o['letter'] is None and o['waits'] == ['family-taum1']
    assert M.outcome_letters(True, base, None, ['family_megamat_P3'])['letter'] is None
    assert set(M.OUTCOMES) == set(M.OUTCOME_ORDER) | set(M.OUTCOMES_BESIDE)


# ---------------------------------------------------------------------------
# the flies' traces with APL output blocked (TNT)


def _planted_spikes(seed, n_kc=6, n_odor=3, n=80, late=1.0):
    rng = np.random.default_rng(seed)
    t = np.concatenate([rng.uniform(0.0, 0.5, n), rng.uniform(0.5, 2.0, int(n * late))])
    return pd.DataFrame(dict(kc=rng.integers(0, n_kc, len(t)), odor=rng.integers(0, n_odor, len(t)),
                             step=np.arange(len(t)), time_s=t))


def test_tnt_ratio_against_e84s_reading():
    """`trace_window_means` gives E84's predicted_window_means (its 'resp' and 'all' rows) on planted spikes, and
    `tnt_ratio` its ratio; a slower APL (fewer late spikes with APL on) raises it."""
    rng = np.random.default_rng(0)
    resp = {c: pd.DataFrame((rng.uniform(size=(6, 3)) > 0.4).astype(float)) for c in ('on', 'off')}
    sp = {'on': _planted_spikes(1, late=0.5), 'off': _planted_spikes(2, late=1.0)}
    k = (1.29, 20.7)
    try:
        from experiments import E84_trace_time_course as E84
    except Exception as e:   # E84's module reads nothing at import; skip only where it cannot be imported
        pytest.skip(f'E84 not importable: {e!r}')
    o = {c: (resp[c], None) for c in ('on', 'off')}
    ref = E84.predicted_window_means(o, sp, k)
    for c in ('on', 'off'):
        mine = M.trace_window_means(resp[c], sp[c], *k)
        for kind in ('resp', 'all'):
            for a, b in M.TRACE_WINDOWS:
                assert mine[(kind, a, b)] == pytest.approx(ref[(c, kind, a, b)], rel=1e-12, abs=1e-15)
    r = M.tnt_ratio(resp, sp, *k)
    want = ((ref[('off', 'all', 4.0, 8.1)] / ref[('on', 'all', 4.0, 8.1)])
            / (ref[('off', 'all', 0.0, 2.0)] / ref[('on', 'all', 0.0, 2.0)]))
    assert r == pytest.approx(want, rel=1e-12)
    sp_slow = {'on': _planted_spikes(1, late=0.2), 'off': sp['off']}
    assert M.tnt_ratio(resp, sp_slow, *k) > r
    rec = M.tnt_record(pd.DataFrame([dict(arm='a', wiring=w, status='read', ratio=1.3) for w in T4]), 'a', T4,
                       dict(lo=0.94, hi=1.23))
    assert rec['t_mean'] == pytest.approx(1.3) and rec['outside']


def test_records_of_the_flies_on_hand():
    """The lock's intervals, where their files are on hand: E173's at the boutons and claws, E179's index, E84's 1.07
    (0.94 to 1.23) and its kernel."""
    e84, _ = M.e84_interval()
    if e84 is None:
        pytest.skip("E84's table not on hand")
    assert e84['value'] == pytest.approx(1.07, abs=0.005) and e84['lo'] == pytest.approx(0.94, abs=0.005)
    assert e84['hi'] == pytest.approx(1.23, abs=0.005) and e84['rise'] > 0 and e84['decay'] > 0
    iv, _ = M.e173_intervals()
    if iv is not None:
        assert iv['pn_bouton']['lo'] == pytest.approx(0.62, abs=0.005) and iv['kc_claw']['hi'] == pytest.approx(
            0.58, abs=0.005)
    fl, _ = M.e179_flies_index()
    if fl is not None:
        assert fl['pn_bouton']['lo'] == pytest.approx(1.17, abs=0.005) and fl['kc_claw']['hi'] == pytest.approx(
            1.52, abs=0.005)


def test_variant_names():
    assert M.variant_name('family-taum3') == 'E180:family-taum3@record'
    assert M.parse_variant_name('E180:fitted-taum1@record') == 'fitted-taum1'
    with pytest.raises(ValueError):
        M.parse_variant_name('E177:family@record')
    assert M.dirs_of('family') == P.read_dirs() and 'apl_taum' in M.VARIANT_COLUMNS
