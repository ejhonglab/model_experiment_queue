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
# the ruling on part I's first record (notes/E180_identity_ruling.md): the hold to a relative 1e-12

# the first record's three last-bit pairs (identity_6f480d376b46, the family's hold on megamat, P3, APL on), as the
# ruling's table writes them: (this path on viki, E175's read on hal)
FIRST_RECORD_PAIRS = {'wAPLKC_scale': (0.27559259822210208, 0.27559259822210214),
                      'wKCAPL_scale': (0.00015911812830367512, 0.00015911812830367514),
                      'wPNAPL_scale': (0.00074916204279478816, 0.00074916204279478827)}
HAL_FACTORS = dict(thr_factor=1.232981739208441, apl_factor=0.8571549742398693)
_ROW = dict(check='e175|family|megamat', wiring='P3', against='E175:family_megamat_P3', arm='family-taum0.05',
            ref_host='hal', ref_time='2026-12-11 11:08')


def _hold_items(mine, ref, mine_off=None, ref_off=None, factors=None, ref_factors=None, row=None):
    hold = dict(params=dict(mine), params_off=dict(mine_off or {}), **(factors or {}))
    info = dict(params=dict(ref), params_off=dict(ref_off or {}))
    if ref_factors is not None:
        info['hold'] = dict(ref_factors, n_sims=32)
    return {r['item']: r for r in M._hold_rows(dict(_ROW if row is None else row), hold, info)}


def test_ruling_the_first_records_three_pairs():
    assert M.HOLD_PARAM_RTOL == 1e-12
    mine = {k: a for k, (a, _) in FIRST_RECORD_PAIRS.items()}
    ref = {k: b for k, (_, b) in FIRST_RECORD_PAIRS.items()}
    mine['fixed_thr'] = ref['fixed_thr'] = 34.457503824764977
    rows = _hold_items(mine, ref)
    for k, (a, b) in FIRST_RECORD_PAIRS.items():
        r = rows[f'hold {k}']
        assert a != b and np.nextafter(a, b) == b
        assert r['differ'] == 0 and r['last_bits'] == 1 and 1e-16 < r['rel_diff'] < 3e-16
        assert r['value'] == f'{a:.17g} / {b:.17g}' and r['ref_host'] == 'hal' and r['check'] == 'e175|family|megamat'
    r = rows['hold fixed_thr']
    assert r['differ'] == 0 and r['last_bits'] == 0 and r['rel_diff'] == 0
    assert M.hold_rel_diff(np.nan, 1.0) != M.hold_rel_diff(np.nan, 1.0)
    assert M.hold_rel_diff(2.0, 1.0) == M.hold_rel_diff(1.0, 2.0) == 0.5


def test_ruling_the_tolerance():
    x = 0.8571549742398693
    mine = dict(fixed_thr=x, wAPLKC_scale=x, wKCAPL_scale=x, wAPLPN_scale=0.0, wPNAPL_scale=0.0, wKCKC_scale=42.7)
    ref = dict(fixed_thr=x * (1 + 5e-13), wAPLKC_scale=x * (1 + 2e-12), wKCAPL_scale=x * (1 + 5e-11),
               wAPLPN_scale=0.0, wPNAPL_scale=0.5)
    rows = _hold_items(mine, ref, mine_off={}, ref_off=dict(wKCKC_scale=42.7))
    d = {k: (r['differ'], r['last_bits']) for k, r in rows.items()}
    assert d['hold fixed_thr'] == (0, 1)                      # 5e-13 apart: the same point
    assert d['hold wAPLKC_scale'] == (1, 0)                   # 2e-12 apart
    assert d['hold wKCAPL_scale'] == (1, 0)                   # 5e-11 apart: two points of the bisection
    assert d['hold wAPLPN_scale'] == (0, 0) and rows['hold wAPLPN_scale']['rel_diff'] == 0   # 0 against 0
    assert d['hold wPNAPL_scale'] == (1, 0)                   # 0 against a nonzero value
    assert d['hold wKCKC_scale'] == (1, 0) and np.isnan(rows['hold wKCKC_scale']['rel_diff'])  # this side only
    assert d['hold off_wKCKC_scale'] == (1, 0)                # E175's side only
    assert len(rows) == 7 and not {'hold thr_factor', 'hold apl_factor'} & set(rows)


def test_ruling_the_holds_two_factors():
    p = dict(fixed_thr=1.5)
    viki = dict(HAL_FACTORS, apl_factor=float(np.nextafter(HAL_FACTORS['apl_factor'], 1.0)))
    rows = _hold_items(p, p, factors=viki, ref_factors=HAL_FACTORS)
    assert rows['hold thr_factor']['differ'] == 0 and rows['hold thr_factor']['last_bits'] == 0
    assert rows['hold apl_factor']['differ'] == 0 and rows['hold apl_factor']['last_bits'] == 1
    assert rows['hold apl_factor']['value'] == f"{viki['apl_factor']:.17g} / {HAL_FACTORS['apl_factor']:.17g}"
    # no factor on a side: no factor rows
    for f, rf in ((None, HAL_FACTORS), (HAL_FACTORS, None), (HAL_FACTORS, {}), (dict(thr_factor=None), HAL_FACTORS)):
        assert not {'hold thr_factor', 'hold apl_factor'} & set(_hold_items(p, p, factors=f, ref_factors=rf))
    rows = _hold_items(p, p, factors=dict(thr_factor=2.0), ref_factors=HAL_FACTORS)
    assert 'hold thr_factor' in rows and 'hold apl_factor' not in rows and rows['hold thr_factor']['differ'] == 1
    rows = _hold_items(p, p, factors=dict(HAL_FACTORS, apl_factor=HAL_FACTORS['apl_factor'] * (1 + 1e-9)),
                       ref_factors=HAL_FACTORS)
    assert rows['hold apl_factor']['differ'] == 1 and rows['hold apl_factor']['last_bits'] == 0


def test_ruling_identity_e175_rows_carry_the_reads_host(monkeypatch):
    from kcq import stage_readings as R
    r = pd.DataFrame(np.array([[0.0, 1.0], [1.0, 0.0]]), columns=['2h', 'IaA'])
    c = pd.DataFrame(np.array([[0.0, 3.0], [2.0, 0.0]]), columns=['2h', 'IaA'])
    sp = pd.DataFrame(dict(odor=[1, 0, 0], kc=[0, 1, 1], step=[5, 6, 9], time_s=[0.1, 0.2, 0.3]))
    ref = {k: b for k, (_, b) in FIRST_RECORD_PAIRS.items()}
    mine = {k: a for k, (a, _) in FIRST_RECORD_PAIRS.items()}

    class Run:
        info = dict(params=ref, params_off={'fixed_thr': 1.5, 'wAPLKC_scale': 0.0}, hold=dict(HAL_FACTORS, n_sims=32),
                    host='hal', time='2026-12-11 11:08')
        conditions = {cc: dict(spike_counts=c, responses=r) for cc in R.CONDITIONS}

    viki = dict(HAL_FACTORS, apl_factor=float(np.nextafter(HAL_FACTORS['apl_factor'], 1.0)))

    def sim(arm, panel, wiring, z, label=''):
        return dict(out={cc: dict(spike_counts=c.copy(), responses=r.copy()) for cc in R.CONDITIONS},
                    spikes={cc: sp.copy() for cc in R.CONDITIONS}, built=_Built(0.05), seconds=1.0, peak_rss_gb=1.0,
                    hold=dict(params=dict(mine), params_off=dict(Run.info['params_off']), **viki))
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: Run())
    monkeypatch.setattr(P, 'load_spike_times', lambda tag, dirs=None: {cc: sp for cc in R.CONDITIONS})
    monkeypatch.setattr(P, 'simulate_read', sim)
    monkeypatch.setattr(M, 'check_memory', lambda *a: None)
    lock175 = dict(bases={'family': dict(z={})})
    rows = M.identity_e175('family', 'megamat', lock175, log=lambda *a: None)
    assert all(x['ref_host'] == 'hal' and x['ref_time'] == '2026-12-11 11:08' for x in rows)
    assert all(x['differ'] == 0 for x in rows)
    last = sorted(x['item'] for x in rows if x.get('last_bits'))
    assert last == ['hold apl_factor', 'hold wAPLKC_scale', 'hold wKCAPL_scale', 'hold wPNAPL_scale']
    assert {'hold thr_factor', 'hold apl_factor'} <= {x['item'] for x in rows}
    # E175's read not on hand: its row carries no host
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: None)
    nr = M.identity_e175('family', 'megamat', lock175, log=lambda *a: None)
    assert len(nr) == 1 and nr[0]['differ'] is None and nr[0]['ref_host'] is None


def test_ruling_identity_summary_with_last_bit_rows():
    lock = dict(sha256='L')
    rows = [dict(check=ck, wiring='P3', item='on spike_counts', differ=0, seconds=1.0, peak_rss_gb=1.0, host='viki')
            for ck in M.IDENTITY_CHECKS]
    mine = {k: a for k, (a, _) in FIRST_RECORD_PAIRS.items()}
    ref = {k: b for k, (_, b) in FIRST_RECORD_PAIRS.items()}
    viki = dict(HAL_FACTORS, apl_factor=float(np.nextafter(HAL_FACTORS['apl_factor'], 1.0)))
    hold = list(_hold_items(mine, ref, factors=viki, ref_factors=HAL_FACTORS, row=dict(_ROW, host='viki')).values())
    s = M.identity_summary(pd.DataFrame(rows + hold), lock)
    assert s['complete'] and s['exact'] and not s['bitwise'] and s['failed'] == []
    assert s['hold_rtol'] == 1e-12 and 'notes/E180_identity_ruling.md' in s['gate']
    assert sorted(x['item'] for x in s['last_bits']) == ['hold apl_factor', 'hold wAPLKC_scale', 'hold wKCAPL_scale',
                                                         'hold wPNAPL_scale']
    assert all(x['check'] == 'e175|family|megamat' and x['wiring'] == 'P3' and x['ref_host'] == 'hal'
               and x['host'] == 'viki' and 1e-16 < x['rel_diff'] < 3e-16 and ' / ' in x['value']
               for x in s['last_bits'])
    # every row to the last bit: bitwise; a table without the new columns reads as having no last-bit row
    s = M.identity_summary(pd.DataFrame(rows), lock)
    assert s['exact'] and s['bitwise'] and s['last_bits'] == []
    # one row beyond the tolerance: not exact, and in 'failed'
    beyond = list(_hold_items(dict(wAPLKC_scale=0.3), dict(wAPLKC_scale=0.3 * (1 + 2e-12)),
                              row=dict(_ROW, check='e175|fitted|megamat')).values())
    s = M.identity_summary(pd.DataFrame(rows + hold + beyond), lock)
    assert s['complete'] and not s['exact'] and not s['bitwise']
    assert s['failed'] == [dict(check='e175|fitted|megamat', wiring='P3', item='hold wAPLKC_scale')]
    assert len(s['last_bits']) == 4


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


def _rec(change, gives=(), past=(), form=(), e=False, status='read', outside=False, opn=None, not_classed=()):
    """An arm's record as `arm_record` gives it after the rulings (its eight step-1 reads on hand, the bands and the
    form read)."""
    from experiments import E179_fall_form as E179m
    st = {s: dict(status='read', has=s in form,
                  written=(E179m.WRITTEN['has'] if s in gives else E179m.WRITTEN['no_fall']) if s in form
                  else E179m.WRITTEN['not']) for s in P.FALL_STAGES}
    opn = e if opn is None else opn
    return dict(status=status, step1_complete=True, stage_change=change,
                gate=dict(megamat=e, e=e, open=opn, improves=opn,
                          state=('its panels wait on step 2' if opn else 'the APL16 somata with APL on pay') if e
                          else None),
                bands=dict(status='read', outside=outside),
                fall=dict(status='read', gives_at=list(gives), falls_past_at=list(past),
                          gives_both=len(gives) == 2, not_classed=list(not_classed)), form=st)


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
    # the letter is written with the clause of APL's start
    o = M.outcome_letters(True, base, None)
    assert o['letter_written'] == f'(c), {M.AS_RUN}' and o['as_run'] == M.AS_RUN
    assert M.outcome_letters(False, base, None)['letter_written'] == '(z)'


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


def test_archive_registers_e180():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[M.EXPERIMENT] == ('variants.csv',)
    assert M.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[M.EXPERIMENT]
    # APL's time constant and the pulse are among params.csv's columns
    assert {'apl_taum', 'pulse'} <= set(A.PARAM_COLS)


# ---------------------------------------------------------------------------
# the rulings on the lock's open points (notes/E180_rulings_draft.md, section 3, edits 1 to 7)


def test_edit1_the_locks_text():
    """The input profile's numbers at the plateau 0.5 corrected (6 / (1 + 5 c)), APL's level before the odor in the
    realism text, and the code's constants still the planted lock's."""
    p = {x['id']: x for x in M.OPEN_POINTS}['input_profile_form']
    assert '1.714' in p['chosen'] and '0.857' in p['chosen'] and '6 / (1 + 5 c)' in p['chosen']
    assert 'plateau 0.75' not in p['chosen'] and 'start 1.5 ' not in p['chosen']
    for c in (0.7, 0.5):
        start = 6.0 / (1.0 + 5.0 * c)
        # a linear fall over 1 s to the plateau, held to 3 s: its mean over 0 to 3 s is 1
        assert (start * (1.0 + c) / 2.0 + 2.0 * start * c) / 3.0 == pytest.approx(1.0)
    assert round(6.0 / 3.5, 3) == 1.714 and round(6.0 / 3.5 * 0.5, 3) == 0.857
    assert "APL's level before the odor" in M.REALISM_TEXT and '39 %' in M.REALISM_TEXT and '15 %' in M.REALISM_TEXT
    M.check_lock_constants(_lock())
    assert [x['id'] for x in M.OPEN_POINTS][-3:] == ['step0_gain', 'input_profile_form', 'ln_slow_start']


def test_edit2_reached():
    for tau, want in ((1.0, (0.3109, 0.7105, 0.9481)), (3.0, (0.1173, 0.3400, 0.6304))):
        got = [M.reached(tau, a, b) for a, b in ((-0.25, 0.0), (0.5, 1.0), (2.0, 3.0))]
        assert got == pytest.approx(list(want), abs=1e-4)
    assert min(M.reached(0.05, a, b) for a, b in ((-0.25, 0.0), (0.5, 1.0), (2.0, 3.0))) > 0.998
    # the check's expected ratio of the two pre-odor windows' means, and the settling's factor on the pre-odor mean
    for tau, ratio, factor in ((1.0, 1.459, 0.76), (3.0, 1.486, 2.48)):
        assert M.reached(tau, -0.25, 0.0) / M.reached(tau, -0.5, 0.0) == pytest.approx(ratio, abs=1e-3)
        assert (M.reached(tau, 2.0, 3.0) - M.reached(tau, 0.5, 1.0)) / M.reached(tau, -0.25, 0.0) == pytest.approx(
            factor, abs=0.01)
    # at the onset: 39 % at 1 s, 15 % at 3 s (the lock's numbers)
    assert 1 - np.exp(-0.5 / 1.0) == pytest.approx(0.39, abs=0.005)
    assert 1 - np.exp(-0.5 / 3.0) == pytest.approx(0.15, abs=0.005)
    for bad in ((0.0, 0.0, 1.0), (1.0, 1.0, 0.5), (1.0, -1.0, 0.0)):
        with pytest.raises(ValueError):
            M.reached(*bad)
    # KC_START is olfsysm's time.start, where it imports
    try:
        from pyolfsysm import mb_model as MB
        mp = MB.osm.ModelParams()
    except Exception as e:   # the check needs the built model's parameters
        pytest.skip(f'olfsysm not importable: {e!r}')
    assert mp.time_start == M.KC_START


def _apl_table(tau, late='late', level=10.0, odor=None, n=3):
    """An 'apl' table planted from the filter's equation: a spontaneous level `level` started at 0 at -0.5 s, and an odor
    part (early, late) added where given."""
    W = P.E173_WINDOWS
    r = {k: level * M.reached(tau, *ab) for k, ab in (('pre', (-0.5, 0.0)), ('pre_settled', (-0.25, 0.0)),
                                                      ('early', W['early']), (late, W[late]))}
    d = pd.DataFrame({k: [v] * n for k, v in r.items()}, index=['2h', 'IaA', 'pa'][:n])
    d['win'] = d[late]
    if odor is not None:
        d['early'] += odor[0]
        d[late] += odor[1]
    return d


def test_edit2_settling_of_planted_tables():
    for tau in (1.0, 3.0):
        for panel in ('megamat', 'apl16'):
            early, late = M.SETTLING_WINDOWS[panel]
            s = M.settling_of(_apl_table(tau, late), tau, early, late)
            assert s['status'] == 'read' and s['level'] == pytest.approx(10.0)
            assert s['settling_share'] == pytest.approx(1.0)
            assert s['pre_ratio'] == pytest.approx(s['pre_ratio_expected'])
            # an odor part that rises by as much as the settling: half of the rise
            sr = 10.0 * (M.reached(tau, *P.E173_WINDOWS[late]) - M.reached(tau, *P.E173_WINDOWS[early]))
            s = M.settling_of(_apl_table(tau, late, odor=(5.0, 5.0 + sr)), tau, early, late)
            assert s['settling_share'] == pytest.approx(0.5) and s['level'] == pytest.approx(10.0)
    assert M.settling_of(_apl_table(1.0), 1.0)['pre_ratio_expected'] == pytest.approx(1.459, abs=1e-3)
    assert M.settling_of(_apl_table(3.0), 3.0)['pre_ratio_expected'] == pytest.approx(1.486, abs=1e-3)
    # a rise at or under 0: no share
    flat = _apl_table(1.0)
    flat['late'] = flat['early']
    assert M.settling_of(flat, 1.0)['settling_share'] is None
    assert M.settling_of(_apl_table(1.0, odor=(50.0, 0.0)), 1.0)['settling_share'] is None
    # olfsysm's 0.05 s: no settling between the windows
    assert M.settling_of(_apl_table(0.05, odor=(5.0, 3.0)), 0.05)['settling_share'] is None
    assert abs(M.settling_of(_apl_table(0.05, odor=(5.0, 8.0)), 0.05)['settling_share']) < 1e-6
    assert M.settling_of(_apl_table(1.0).drop(columns='late'), 1.0)['status'] == P.NOT_READ
    assert M.settling_of(None, 1.0)['status'] == P.NOT_READ


def test_edit2_apl_pre_rows_and_the_settling_record(monkeypatch):
    class Run:
        def __init__(self, apl):
            self.conditions = {'on': dict(apl=apl, bouton_pre=pd.DataFrame(np.ones((2, 3))))}
            self.info = {}
    tabs = {}
    for w in T4:
        tabs[f'family-taum1_megamat_{w}'] = _apl_table(1.0, 'late')
        tabs[f'family-taum1_apl16_{w}'] = _apl_table(1.0, 'mid', odor=(1.0, 1.0))
        tabs[f'family_megamat_{w}'] = _apl_table(0.05, 'late', odor=(5.0, 4.0))
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: Run(tabs[tag]) if tag in tabs
                        else None)
    pre = M.apl_pre_rows({'family': 'family', 'family-taum1': 'family-taum1'}, set(tabs), log=lambda *a: None)
    assert len(pre) == 12 and {'apl_early', 'apl_pre', 'apl_pre_settled', 'settling_share', 'pre_ratio',
                               'pre_ratio_expected', 'apl_level'} <= set(pre.columns)
    m = pre[(pre.arm == 'family-taum1') & (pre.panel == 'megamat')]
    assert m.settling_share.to_numpy() == pytest.approx(1.0) and set(m.settling_windows) == {'early/late'}
    a = pre[(pre.arm == 'family-taum1') & (pre.panel == 'apl16')]
    assert 'apl_mid' in pre and set(a.settling_windows) == {'early/mid'}
    assert pre[pre.arm == 'family'].apl_taum.unique().tolist() == [0.05]
    rec = M.settling_record(pre, 'family-taum1', T4)
    assert rec['as_run'] == M.AS_RUN and rec['megamat']['settling_share']['t_mean'] == pytest.approx(1.0)
    assert rec['megamat']['pre_ratio']['per_wiring']['P3'] == pytest.approx(1.459, abs=1e-3)
    assert rec['megamat']['pre_ratio_expected'] == pytest.approx(1.459, abs=1e-3)
    assert rec['apl16']['windows'] == ['early', 'mid']
    # a wiring missing: no mean on T
    assert M.settling_record(pre[pre.wiring != 'M3'], 'family-taum1', T4)['megamat']['settling_share']['t_mean'] is None


def test_edit3_gate_record():
    from experiments import E136_stage_population_fit as F
    unread = dict(status=P.NOT_READ, outside=None)
    inside, outside = dict(status='read', outside=False), dict(status='read', outside=True)
    wait = dict(worse=[], missing=['validation2/validation2/on', 'mixtures/cmix/on'])
    g = M.gate_record(True, unread, wait)
    assert g['e'] is None and g['improves'] is None and g['open'] is None and g['state'] is None
    g = M.gate_record(True, inside, wait)
    assert g['e'] and g['open'] and g['improves'] and g['met'] is False and g['state'] == 'its panels wait on step 2'
    g = M.gate_record(True, inside, dict(worse=['apl16/apl16/on'], missing=wait['missing']))
    assert g['e'] and g['open'] is False and g['improves'] is False and g['state'] == 'the APL16 somata with APL on pay'
    g = M.gate_record(True, inside, dict(worse=[], missing=[]))
    assert g['met'] is True and g['state'] == 'the gate is met'
    g = M.gate_record(True, inside, dict(worse=[], missing=[]), ['family-taum1_validation2_P1'])
    assert g['met'] == P.HOLD_FAILS and g['state'] == P.HOLD_FAILS
    assert M.gate_record(True, outside, wait)['e'] is False and M.gate_record(False, inside, wait)['e'] is False
    assert M.gate_record(None, inside, wait)['e'] is None
    assert set(M.READING_WORDS) == {'/'.join(k) for k in F.HOLDS_PANELS}


def _planted_score(fam_change=-0.05, flagged=False):
    """E136's F, the names, S and a fall table of a planted score: the bases on the eight, family-taum1 megamat values
    `fam_change` from its base, family-taum3 +0.01, fitted-taum1 and fitted-taum3 at the base."""
    from experiments import E136_stage_population_fit as F
    names = {a: M.variant_name(a) for a in ['family', 'fitted'] + [s.name for s in M.step1_specs()]}
    pv = {k: {w: 1.0 for w in W8} for k in F.SCORED_PANELS}
    pv_t = {k: ({w: 1.0 for w in T4} if k[0] == 'apl16' else {}) for k in F.SCORED_PANELS}
    mega = {names['family']: _vals([1.0] * 4), names['fitted']: _vals([1.0] * 4),
            names['family-taum1']: _vals([1.0 + fam_change] * 4), names['family-taum3']: _vals([1.01] * 4),
            names['fitted-taum1']: _vals([1.0] * 4), names['fitted-taum3']: _vals([1.0] * 4)}
    flags = {n: {w: '' for w in (W8 if n in (names['family'], names['fitted']) else T4)} for n in names.values()}
    if flagged:
        flags[names['family-taum1']]['P4'] = 'rate_on'
    S = dict(names=names, mega=mega, pv={n: (pv if n in (names['family'], names['fitted']) else pv_t)
                                         for n in names.values()},
             flags=flags, spreads=_spreads(), guard={}, g_pv={}, g_spreads={})
    fall = pd.concat([_fall_rows('family-taum1', [0.65, 0.70, 0.72, 0.90], [0.40, 0.30, 0.45, 0.50]),
                      _fall_rows('family-taum3', [0.65, 0.70, 0.72, 0.70], [0.50, 0.50, 0.52, 0.50])])
    reads = pd.DataFrame([dict(tag=P.read_tag(P.ReadPt(a, 'apl16', w)), arm=a, panel='apl16', wiring=w,
                               late_share_off=0.3, max_count_off=90, apl_factor=2.5, thr_factor=1.0)
                          for a in ('family', 'family-taum1', 'family-taum3') for w in W8])
    return F, names, S, fall, reads


def _have(*groups):
    return set(M._tags(*groups))


_FORM = dict(status='read', classes={f'{M.EXPERIMENT}|family-taum1': {
    'pn_bouton': dict(status='read', has=True, written="has the flies' form"),
    'kc_claw': dict(status='read', has=False, written="does not have the flies' form")}})


def test_edit3_arm_record_bands_and_the_gate():
    F, names, S, fall, reads = _planted_score()
    spec = M.parse_spec('family-taum1')
    base = _have(('family', 'megamat', W8), ('family', 'apl16', W8))
    # megamat's four reads alone: the bands not read, (e) and the gate not given, 'free' not read
    have = base | _have(('family-taum1', 'megamat', T4))
    S1 = dict(S, flags=dict(S['flags'], **{names['family-taum1']: {}}))
    r = M.arm_record(F, spec, STAGES, S1, have, set(), 79.0, IVALS, fall, _FORM, reads, pd.DataFrame(), None)
    assert r['status'] == 'read' and not r['step1_complete'] and r['bands']['status'] == P.NOT_READ
    assert r['gate']['megamat'] and r['gate']['e'] is None and r['gate']['improves'] is None
    assert r['free']['status'] == P.NOT_READ and r['as_run'] == M.AS_RUN
    assert len(r['step1_missing']) == 4
    s2 = M.step2_rule({'family-taum1': r, 'family-taum3': _rec(0.0), 'fitted-taum1': _rec(0.0),
                       'fitted-taum3': _rec(0.0)})
    assert not s2['complete'] and s2['waits'] == ['family-taum1']
    # all eight: (e), its panels wait on step 2
    have |= _have(('family-taum1', 'apl16', T4))
    r = M.arm_record(F, spec, STAGES, S, have, set(), 79.0, IVALS, fall, _FORM, reads, pd.DataFrame(), None)
    assert r['step1_complete'] and r['bands']['status'] == 'read' and r['bands']['outside'] is False
    assert r['gate']['e'] and r['gate']['open'] and r['gate']['improves'] and r['gate']['met'] is False
    assert r['gate']['state'] == 'its panels wait on step 2'
    # outside a band: no (e)
    F, names, S, fall, reads = _planted_score(flagged=True)
    r = M.arm_record(F, spec, STAGES, S, have, set(), 79.0, IVALS, fall, _FORM, reads, pd.DataFrame(), None)
    assert r['bands']['outside'] and r['gate']['e'] is False and r['gate']['improves'] is False
    assert r['fall']['gives_at'] == ['pn_bouton']


def test_edit3_step2_rule_as_ruled():
    # an arm of (e) with a higher change comes before two arms with a lower one
    recs = {'family-taum1': _rec(-0.035, e=True), 'family-taum3': _rec(-0.06, gives=['pn_bouton']),
            'fitted-taum1': _rec(-0.07, form=['kc_claw']), 'fitted-taum3': _rec(0.0)}
    s = M.step2_rule(recs)
    assert s['complete'] and s['arms'] == ['family-taum1', 'fitted-taum1']
    assert s['order'] == ['family-taum1', 'fitted-taum1', 'family-taum3']
    assert s['qualified']['family-taum1']['tier'] == 0 and s['qualified']['fitted-taum1']['tier'] == 1
    # an arm outside a band comes after an arm inside, whatever its change
    recs = {'family-taum1': _rec(-0.06, gives=['kc_claw'], outside=True),
            'family-taum3': _rec(0.015, gives=['kc_claw']), 'fitted-taum1': _rec(0.0), 'fitted-taum3': _rec(0.0)}
    s = M.step2_rule(recs)
    assert s['arms'] == ['family-taum3', 'family-taum1'] and s['qualified']['family-taum1']['tier'] == 2
    # (e) whose APL16 somata pay: (e) beside, not open; it enters only by the fall or the form
    paid = _rec(-0.05, e=True, opn=False)
    recs = {'family-taum1': paid, 'family-taum3': _rec(0.0), 'fitted-taum1': _rec(0.0), 'fitted-taum3': _rec(0.0)}
    assert M.step2_rule(recs)['arms'] == []
    o = M.outcome_letters(True, recs, None)
    assert 'e' in o['beside'] and o['e_state'] == {'family-taum1': 'the APL16 somata with APL on pay'}
    recs['family-taum1'] = _rec(-0.05, e=True, opn=False, gives=['pn_bouton'])
    s = M.step2_rule(recs)
    assert s['arms'] == ['family-taum1'] and s['qualified']['family-taum1']['tier'] == 1
    assert not s['qualified']['family-taum1']['e']
    # a form not read: the rule waits
    recs['fitted-taum3'] = dict(_rec(0.0), form=dict(status="not read: E179's gate (planted)"))
    s = M.step2_rule(recs)
    assert not s['complete'] and s['waits'] == ['fitted-taum3']
    recs['fitted-taum3'] = dict(_rec(0.0), form={'pn_bouton': dict(status='read', has=False),
                                                 'kc_claw': dict(status='not read: planted')})
    assert M.step2_rule(recs)['waits'] == ['fitted-taum3']


def test_edit3_step2_named_once():
    recs = {'family-taum1': _rec(0.010, gives=['pn_bouton']), 'family-taum3': _rec(0.0),
            'fitted-taum1': _rec(-0.005, form=['kc_claw']), 'fitted-taum3': _rec(0.0)}
    first, now = M.step2_record({}, M.step2_rule(recs), '2026-12-14 10:00')
    assert now is None and first['arms'] == ['fitted-taum1', 'family-taum1'] and first['named_at'] == '2026-12-14 10:00'
    # a second score with other values keeps the first arms and writes the rule computed now beside
    recs['family-taum3'] = _rec(-0.01, gives=['kc_claw'])
    recs['fitted-taum1'] = _rec(0.05, form=['kc_claw'])
    kept, now = M.step2_record(first, M.step2_rule(recs), '2026-12-15 10:00')
    assert kept['arms'] == ['fitted-taum1', 'family-taum1'] and kept['named_at'] == '2026-12-14 10:00'
    assert now['arms'] == ['family-taum3', 'family-taum1']
    # a rule that waits is not named
    waiting, now = M.step2_record({}, M.step2_rule(dict(recs, **{'fitted-taum3': dict(status=P.NOT_READ)})), 'x')
    assert not waiting['complete'] and 'named_at' not in waiting and now is None


def test_edit4_the_letter_waits_for_the_eight_reads():
    F, names, S, fall, reads = _planted_score()
    base = _have(('family', 'megamat', W8), ('family', 'apl16', W8))
    recs = {}
    for a in ('family-taum1', 'family-taum3', 'fitted-taum1', 'fitted-taum3'):
        have = base | _have((a, 'megamat', T4))
        recs[a] = M.arm_record(F, M.parse_spec(a), STAGES, S, have, set(), 79.0, IVALS, fall, _FORM, reads,
                               pd.DataFrame(), None)
    assert all(r['status'] == 'read' and not r['step1_complete'] for r in recs.values() if 'fall' in r)
    o = M.outcome_letters(True, recs, None)
    assert o['letter'] is None and o['letter_written'] is None and 'family-taum1' in o['waits']


def test_edit4_a_failed_hold_on_the_apl16_input():
    F, names, S, fall, reads = _planted_score()
    have = _have(('family', 'megamat', W8), ('family', 'apl16', W8), ('family-taum1', 'megamat', T4),
                 ('family-taum1', 'apl16', T4))
    spec = M.parse_spec('family-taum1')
    reads = reads.copy()
    reads.loc[reads.tag == 'family-taum1_apl16_M2', ['apl_factor', 'at_bound_apl']] = [10.0, True]
    r = M.arm_record(F, spec, STAGES, S, have, {'family-taum1_apl16_M2'}, 79.0, IVALS, fall, _FORM, reads,
                     pd.DataFrame(), None)
    assert r['status'] == P.HOLD_FAILS and r['step1_complete'] and r['reads'] == ['family-taum1_apl16_M2']
    h = r['hold_failed_on']
    assert len(h) == 1 and h[0]['panel'] == 'apl16' and h[0]['wirings'] == ['M2']
    assert h[0]['apl_factor'] == {'M2': 10.0} and h[0]['at_bound_apl'] == {'M2': True}
    d = r['described']
    assert d['fall']['gives_at'] == ['pn_bouton'] and d['fall']['falls_past_at'] == ['kc_claw']
    assert d['form']['pn_bouton']['has'] and 'gate' not in r and 'fall' not in r
    # a failed hold among megamat's reads: nothing described
    r2 = M.arm_record(F, spec, STAGES, S, have, {'family-taum1_megamat_M2'}, 79.0, IVALS, fall, _FORM, reads,
                      pd.DataFrame(), None)
    assert r2['status'] == P.HOLD_FAILS and 'described' not in r2
    # a failed hold before megamat's reads are on hand: the arm is complete, no class
    r3 = M.arm_record(F, M.parse_spec('fitted-taum3'), STAGES, S, {'fitted-taum3_apl16_M3'},
                      {'fitted-taum3_apl16_M3'}, 79.0, IVALS, fall, _FORM, reads, pd.DataFrame(), None)
    assert r3['status'] == P.HOLD_FAILS and r3['step1_complete'] and 'described' not in r3
    recs = {'family-taum1': r, 'family-taum3': _rec(0.0), 'fitted-taum1': _rec(0.0), 'fitted-taum3': _rec(0.0)}
    o = M.outcome_letters(True, recs, None)
    assert o['letter'] == 'c' and 'g' in o['beside'] and o['hold_failed'] == ['family-taum1']
    assert o['qualifiers']['described'] == {'family-taum1': dict(gives_at=['pn_bouton'], falls_past_at=['kc_claw'],
                                                                 hold_fails_on=['apl16'])}
    assert o['letter_written'] == (f'(c), {M.AS_RUN}; with family-taum1 giving the fall at the boutons and falling '
                                   'past it at the claws on megamat while its hold fails on the APL16 input')
    # the rule names no arm without a class, and does not wait on it
    assert M.step2_rule(recs)['complete']


def test_edit4_a_failed_hold_among_step_2s_reads():
    F, names, S, fall, reads = _planted_score()
    have = _have(('family', 'megamat', W8), ('family', 'apl16', W8), ('family-taum1', 'megamat', W8),
                 ('family-taum1', 'apl16', W8), ('family-taum1', 'validation2', W8), ('family-taum1', 'mixtures', W8))
    fall8 = pd.concat([fall, _fall_rows('family-taum1', [0.65, 0.70, 0.72, 0.90], [0.40, 0.30, 0.45, 0.50], S4)])
    spec = M.parse_spec('family-taum1')
    ok = M.arm_record(F, spec, STAGES, S, have, set(), 79.0, IVALS, fall8, _FORM, reads, pd.DataFrame(), None)
    bad = M.arm_record(F, spec, STAGES, S, have, {'family-taum1_validation2_P1'}, 79.0, IVALS, fall8, _FORM, reads,
                       pd.DataFrame(), None)
    assert bad['status'] == 'read' and bad['step2_hold_failed'] == ['family-taum1_validation2_P1']
    assert bad['e139']['status'] == P.HOLD_FAILS and bad['gate']['met'] == P.HOLD_FAILS
    assert bad['fall'] == ok['fall'] and bad['gate']['e'] == ok['gate']['e'] and bad['form'] == ok['form']
    recs = {'family-taum1': bad, 'family-taum3': _rec(0.0), 'fitted-taum1': _rec(0.0), 'fitted-taum3': _rec(0.0)}
    o = M.outcome_letters(True, recs, None)
    assert o['letter'] == 'b' and o['hold_failed'] == [] and 'g' not in o['beside']
    # the eight's count beside: 6 of 8 (the S rows repeat T's pattern: 6 inside at the boutons, 6 under at the claws)
    f8 = bad['fall_eight']
    assert f8['min_wirings'] == 6 and f8['gives_at'] == ['pn_bouton'] and f8['falls_past_at'] == ['kc_claw']
    assert bad['fall']['differs_eight'] == []


def test_edit4_a_stage_not_classed():
    rows = _fall_rows('a', [0.65, 0.70, 0.72, 0.90], [0.50, 0.50, 0.52, 0.50])
    rows.loc[(rows.stage == 'kc_claw') & rows.wiring.isin(['P3', 'P4']), 'regions_differ'] = True
    f = M.fall_classes(rows, IVALS, T4)
    c = f['stages']['kc_claw']
    assert c['n_read'] == 2 and not c['classed'] and not c['gives'] and not c['falls_past']
    assert f['not_classed'] == ['kc_claw'] and f['gives_at'] == ['pn_bouton'] and f['stages']['pn_bouton']['classed']
    recs = {'family-taum1': dict(_rec(0.0), fall=f), 'family-taum3': _rec(0.0), 'fitted-taum1': _rec(0.0),
            'fitted-taum3': _rec(0.0)}
    o = M.outcome_letters(True, recs, None)
    assert o['letter'] == 'b' and o['qualifiers']['not_classed'] == {'family-taum1': ['kc_claw']}
    assert o['letter_written'] == f"(b), {M.AS_RUN}; with family-taum1's claws not classed"
    # with every wiring read the stage is classed
    assert M.fall_classes(_fall_rows('a', [0.7] * 4, [0.5] * 4), IVALS, T4)['not_classed'] == []


def test_edit4_a_half_second_failed_hold_changes_nothing_at_the_flies_pulses(monkeypatch):
    F, names, S, fall, reads = _planted_score()
    have = _have(('family', 'megamat', W8), ('family', 'apl16', W8), ('family-taum1', 'megamat', T4),
                 ('family-taum1', 'apl16', T4), ('family-taum1-p05', 'megamat', W8))
    spec = M.parse_spec('family-taum1')
    ok = M.arm_record(F, spec, STAGES, S, have, set(), 79.0, IVALS, fall, _FORM, reads, pd.DataFrame(), None)
    hf = M.arm_record(F, spec, STAGES, S, have, {'family-taum1-p05_megamat_P3'}, 79.0, IVALS, fall, _FORM, reads,
                      pd.DataFrame(), None)
    assert hf == ok and hf['status'] == 'read' and hf['step2_hold_failed'] == []
    monkeypatch.setattr(M, 'values_of', lambda F_, n, stages, ws, views='measure', half='held': None)
    h = M.half_values(F, ['family-taum1-p05'], STAGES, {'family-taum1-p05_megamat_P3', 'family-taum1_megamat_P4'},
                      log=lambda *a: None)
    assert h['family-taum1-p05']['hold_failed'] == ['P3'] and h['family-taum1-p05']['status'] == P.NOT_READ


def _form_rows(arm, idx_by_wiring, reading='record', exp=M.EXPERIMENT):
    """E179's index rows (its model_reads' layout) with each wiring's thirds giving the arm's index 0.75."""
    from experiments import E179_fall_form as E179m
    e, l_ = [3.0, 6.0, 12.0], [2.4, 4.5, 7.2]
    rows = []
    for w, v in idx_by_wiring.items():
        for s in E179m.STAGES:
            row = dict(experiment=exp, arm=arm, wiring=w, tag=f'{arm}_megamat_{w}', stage=s, reading=reading, index=v,
                       status='read', noise_free=v, own_units=v)
            for k, nm in E179m.THIRD_NAMES.items():
                row.update({f'early_{nm}': e[k], f'late_{nm}': l_[k], f'n_{nm}': 10, f'fall_{nm}': l_[k] / e[k]})
            rows.append(row)
    return rows


def test_edit5_the_form_on_t_with_e179s_words():
    from experiments import E179_fall_form as E179m
    fl = {s: dict(lo=0.7, hi=0.8, fly_range=[0.68, 0.85]) for s in E179m.STAGES}
    iv = {s: dict(lo=0.6, hi=0.7) for s in E179m.STAGES}
    # read on the eight: 3 of T's 4 inside, 3 of S's 4: the class of record T's 3 of 4, the eight's 6 of 8 beside
    v = {'P3': 0.75, 'P4': 0.75, 'M2': 0.75, 'M3': 1.5, 'real': 0.75, 'P1': 0.75, 'P2': 0.75, 'M1': 1.5}
    idx = pd.DataFrame(_form_rows('family-taum1', v) + _form_rows('family-taum1', v, 'windows_own_noise'))
    falls = pd.DataFrame([dict(experiment=M.EXPERIMENT, arm='family-taum1', wiring=w, stage=s, ratio=0.9)
                          for w in W8 for s in E179m.STAGES])
    fc = M.form_classes(E179m, idx, falls, fl, {M.EXPERIMENT: {}}, iv)
    k = f'{M.EXPERIMENT}|family-taum1'
    r = fc['classes'][k]['pn_bouton']
    assert r['on'] == "T's four" and r['inside'] == 3 and r['min_wirings'] == 3 and r['has']
    assert fc['classes_eight'][k]['pn_bouton']['inside'] == 6 and fc['classes_eight'][k]['pn_bouton']['min_wirings'] == 6
    assert r['has_eight'] and r['inside_eight'] == 6 and r['has_own']
    # the index without the fall: E179's words
    assert r['written'] == E179m.WRITTEN['no_fall'] and r['gives_fall'] is False
    # with the fall on T: has the flies' form
    fc2 = M.form_classes(E179m, idx, falls.assign(ratio=0.65), fl, {M.EXPERIMENT: {}}, iv)
    assert fc2['classes'][k]['pn_bouton']['written'] == E179m.WRITTEN['has']
    # read on T only: no count on the eight
    fct = M.form_classes(E179m, idx[idx.wiring.isin(T4)], falls, fl, {M.EXPERIMENT: {}}, iv)
    assert fct['classes_eight'] == {} and 'has_eight' not in fct['classes'][k]['pn_bouton']
    # all four of T inside (no near-tie of E179's own); under the windows' own noise 2 of 4: a near-tie
    v4 = dict(v, M3=0.75)
    own = dict(v4, P3=1.5, P4=1.5)
    idx2 = pd.DataFrame(_form_rows('family-taum1', {w: v4[w] for w in T4})
                        + _form_rows('family-taum1', {w: own[w] for w in T4}, 'windows_own_noise'))
    r = M.form_classes(E179m, idx2, falls, fl, {M.EXPERIMENT: {}}, iv)['classes'][k]['pn_bouton']
    assert r['has'] and r['has_own'] is False and r['near_tie']
    idx3 = pd.DataFrame(_form_rows('family-taum1', {w: v4[w] for w in T4})
                        + _form_rows('family-taum1', {w: v4[w] for w in T4}, 'windows_own_noise'))
    assert not M.form_classes(E179m, idx3, falls, fl, {M.EXPERIMENT: {}}, iv)['classes'][k]['pn_bouton']['near_tie']
    # (d) lists the arm with E179's words
    rec = dict(_rec(0.0), form={s: fc['classes'][k][s] for s in P.FALL_STAGES})
    o = M.outcome_letters(True, {'family-taum1': rec, 'family-taum3': _rec(0.0), 'fitted-taum1': _rec(0.0),
                                 'fitted-taum3': _rec(0.0)}, None, form_status='read')
    assert 'd' in o['beside'] and o['d_status'] == 'read'
    assert dict(arm='family-taum1', stage='pn_bouton', written=E179m.WRITTEN['no_fall']) in o['d']


def test_edit5_a_refused_gate(monkeypatch):
    from experiments import E179_fall_form as E179m

    def refuse(exact=True):
        raise PermissionError('planted: no identity record')
    monkeypatch.setattr(E179m, '_gate', refuse)
    f = M.form_reads(pd.DataFrame(), log=lambda *a: None)
    assert f['status'].startswith("not read: E179's gate")
    recs = {'family-taum1': _rec(0.0, form=['pn_bouton']), 'family-taum3': _rec(0.0), 'fitted-taum1': _rec(0.0),
            'fitted-taum3': _rec(0.0)}
    o = M.outcome_letters(True, recs, None, form_status=f['status'])
    assert o['d_status'].startswith('not read') and 'd' not in o['beside'] and o['d'] == []
    # from the arms' records where the status is not passed
    recs['family-taum3'] = dict(_rec(0.0), form=dict(status=f['status']))
    o = M.outcome_letters(True, recs, None)
    assert o['d_status'].startswith('not read: family-taum3') and 'd' not in o['beside']


def test_edit6_the_flies_traces_against_the_base():
    flies = dict(lo=0.94, hi=1.23)

    def rows(arm, v):
        return pd.DataFrame([dict(arm=arm, wiring=w, status='read', ratio=v) for w in T4])
    for a, b, words in ((1.10, 1.30, 'inside'), (1.35, 1.30, 'outside, as its base is'),
                        (1.35, 1.10, 'outside, where its base is inside')):
        tab = pd.concat([rows('family-taum1', a), rows('family', b)])
        base = M.tnt_record(tab, 'family', T4, flies)
        r = M.tnt_record(tab, 'family-taum1', T4, flies, base=base)
        assert r['words'] == words and r['change'] == pytest.approx(a - b) and r['base_t_mean'] == pytest.approx(b)
        assert r['base_outside'] == (not 0.94 <= b <= 1.23)
    # no words while either mean is missing
    tab = pd.concat([rows('family-taum1', 1.3).iloc[:3], rows('family', 1.1)])
    assert 'words' not in M.tnt_record(tab, 'family-taum1', T4, flies, base=M.tnt_record(tab, 'family', T4, flies))
    tab = rows('family-taum1', 1.3)
    r = M.tnt_record(tab, 'family-taum1', T4, flies, base=M.tnt_record(tab, 'family', T4, flies))
    assert 'words' not in r and r['base_t_mean'] is None and 'change' not in r
    assert 'base_t_mean' not in M.tnt_record(tab, 'family-taum1', T4, flies)


def test_edit7_apl_off_against_the_base(monkeypatch):
    from kcq import stage_readings as R
    sc = pd.DataFrame(np.array([[0.0, 3.0], [2.0, 5.0]]), columns=['2h', 'IaA'])
    rs = (sc >= 2).astype(float)

    class Run:
        def __init__(self, counts, thr=140.25, host='hal'):
            self.conditions = {c: dict(spike_counts=counts.copy(), responses=(counts >= 2).astype(float))
                               for c in R.CONDITIONS}
            self.info = dict(params_off=dict(fixed_thr=thr, wAPLKC_scale=0.0), host=host)
    runs = {f'{a}_{p}_{w}': Run(sc) for a in ('family', 'family-taum1') for p in ('megamat', 'apl16') for w in T4}
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: runs.get(tag))
    have = set(runs) | {'fitted-taum3_megamat_P3'}
    tab = M.off_identity_rows(['family-taum1', 'fitted-taum3'], have, log=lambda *a: None)
    ok = tab[tab.arm == 'family-taum1']
    assert len(ok) == 8 and (ok.differ == 0).all() and ok.thr_equal.all() and M.off_identity_differ(ok) == []
    assert ok.thr_same_point.all() and not ok.thr_last_bits.any() and M.off_identity_last_bits(ok) == []
    assert tab[tab.arm == 'fitted-taum3'].differ.isna().all()
    # one changed APL-off count (3 to 4: the responses stay): 1, and the read's tag
    c2 = sc.copy()
    c2.iloc[0, 1] = 4.0
    runs['family-taum1_apl16_M2'] = Run(c2)
    runs['family-taum1_apl16_M2'].conditions['on'] = dict(spike_counts=sc, responses=rs)
    logged = []
    tab = M.off_identity_rows(['family-taum1'], set(runs), log=logged.append)
    assert tab.set_index('tag').loc['family-taum1_apl16_M2', 'differ'] == 1
    assert M.off_identity_differ(tab) == ['family-taum1_apl16_M2'] and logged
    # a threshold one ulp off (the same point of the hold's bisection, notes/E180_identity_ruling.md): 0 differing, not
    # equal, a last bit; listed among the last bits and not among the reads that differ
    runs['family-taum1_apl16_M2'] = Run(sc, thr=140.25000000000003, host='viki')
    logged = []
    tab = M.off_identity_rows(['family-taum1'], set(runs), log=logged.append)
    x = tab.set_index('tag').loc['family-taum1_apl16_M2']
    assert x['differ'] == 0 and not x['thr_equal'] and x['thr_last_bits'] and x['thr_same_point']
    assert 1e-16 < x['thr_rel_diff'] < 3e-16 and x['host'] == 'viki' and x['base_host'] == 'hal'
    assert M.off_identity_differ(tab) == [] and M.off_identity_last_bits(tab) == ['family-taum1_apl16_M2'] and logged
    # a threshold beyond the tolerance: 1
    runs['family-taum1_apl16_M2'] = Run(sc, thr=140.2500001)
    tab = M.off_identity_rows(['family-taum1'], set(runs), log=lambda *a: None)
    assert M.off_identity_differ(tab) == ['family-taum1_apl16_M2'] and M.off_identity_last_bits(tab) == []
    x = tab.set_index('tag').loc['family-taum1_apl16_M2']
    assert x['differ'] == 1 and not x['thr_equal'] and not x['thr_same_point'] and not x['thr_last_bits']


def test_edit7_the_holds_factors_over_the_bases():
    rows = [dict(arm='family', panel='megamat', wiring=w, pulse=3.0, apl_factor=1.2, thr_factor=2.0) for w in T4]
    rows += [dict(arm='family', panel='apl16', wiring='P3', pulse=2.0, apl_factor=1.5, thr_factor=4.0)]
    rows += [dict(arm='family-taum1', panel='megamat', wiring=w, pulse=3.0, apl_factor=3.6, thr_factor=2.0)
             for w in T4]
    rows += [dict(arm='family-taum1', panel='apl16', wiring=w, pulse=2.0, apl_factor=6.0, thr_factor=4.0)
             for w in ('P3', 'P4')]
    rows += [dict(arm='family-taum1', panel='validation2', wiring='P1', pulse=3.0, apl_factor=2.0, thr_factor=1.0)]
    d = M.late_rows(pd.DataFrame(rows), ['family', 'family-taum1'])
    x = d.set_index(['arm', 'panel', 'wiring'])
    assert x.loc[('family-taum1', 'megamat', 'P3'), 'apl_factor_over_base'] == pytest.approx(3.0)
    assert x.loc[('family-taum1', 'megamat', 'P3'), 'thr_factor_over_base'] == pytest.approx(1.0)
    assert x.loc[('family-taum1', 'apl16', 'P3'), 'apl_factor_over_base'] == pytest.approx(4.0)
    assert x.loc[('family', 'megamat', 'M2'), 'apl_factor_over_base'] == pytest.approx(1.0)
    # the base's row missing: NaN (the APL16 input on P4; validation2, read at step 2)
    assert np.isnan(x.loc[('family-taum1', 'apl16', 'P4'), 'apl_factor_over_base'])
    assert np.isnan(x.loc[('family-taum1', 'validation2', 'P1'), 'thr_factor_over_base'])
