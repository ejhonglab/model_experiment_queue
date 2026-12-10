"""Tests of experiments/E176_threshold_accommodation.py (E176, threshold accommodation in the KCs) on planted values:
the arms' specs and names, the option's kwargs, the ladder's grid, its naming rule and its loop on a planted simulator,
the steps' reads and tags, a read's claim and its twin's pulse, the lock's sha256 and checks, the identities' records,
step 1's classes and gate, step 2's point and class, and the outcomes. No model is built or run."""
import json
import math

import numpy as np
import pandas as pd
import pytest

from experiments import E175_flies_pulse_stages as P
from experiments import E176_threshold_accommodation as M

T4 = ('P3', 'P4', 'M2', 'M3')
W8 = ('real', 'P1', 'P2', 'M1') + T4
STAGES = ('pn_bouton', 'kc_soma')


# ---------------------------------------------------------------------------
# the specs and the option


def test_specs_and_names():
    s = M.make_spec('calyx1000', 0.3, 0.15, 'h', 'x0')
    assert s.name == 'calyx1000-kk0-a150h' and s.kwargs() == dict(kc_accom_k=0.3, kc_accom_tau=0.15)
    assert M.make_spec('family', 2.0, 0.05, 't', pulse=0.5).name == 'family-a50t-p05'
    assert M.make_spec('calyx1000', 1.0, 0.5, 'h').name == 'calyx1000-a500h'
    # the option off: E175's own family arm
    f = M.make_spec('family')
    assert f.name == 'family' and f.kwargs() == {} and f.arm() == P.ARM_BY_NAME['family']
    assert M.FITTED_SPEC.arm() == P.ARM_BY_NAME['fitted']
    a = s.arm()
    assert a.base == 'calyx1000' and a.adaptation == 'accommodation' and a.kwargs() == s.kwargs()
    assert '_' not in a.name and 'KC-KC at zero' in a.description
    for bad in (dict(base='nope'), dict(base='family', k=0.3), dict(base='family', k=0.3, tau=0.15),
                dict(base='family', kckc='x2'), dict(base='family', k=0.3, tau=0.15, target='h', pulse=1.0)):
        with pytest.raises(ValueError):
            M.make_spec(**bad)
    with pytest.raises(ValueError):
        M.point_name(0.1234, 'h')
    assert M.point_name(0.05, 't') == 'a50t'


def test_accom_kws_and_kckc_zero():
    assert M.accom_kws(0, 0.5) == dict(kc_accom_k=0.0, kc_accom_tau=0.5)
    for k, tau in ((-0.1, 0.15), (np.nan, 0.15), (np.inf, 0.15), (0.1, 0.0), (0.1, -1.0), (0.1, np.nan)):
        with pytest.raises(ValueError):
            M.accom_kws(k, tau)
    lock175 = dict(bases=dict(calyx1000=dict(z=dict(aplpn=0.0, kckc=0.0, inhadd=3.46, inhsc=0.0)),
                              family=dict(z={})))
    z = M.make_spec('calyx1000', 0.3, 0.15, 'h', 'x0').z(lock175)
    assert z['kckc'] == -math.inf and z['inhadd'] == 3.46
    assert M.make_spec('calyx1000', 0.3, 0.15, 'h').z(lock175)['kckc'] == 0.0
    assert M.make_spec('family', 0.3, 0.15, 'h').z(lock175) == {}
    # E136's hold_at applies a log factor as exp(z) on the wiring's own scale: -inf is the factor 0
    assert 2.7 * float(np.exp(z['kckc'])) == 0.0


def test_ladder_constants():
    assert M.TAUS == (0.05, 0.15, 0.5)
    assert M.LADDER_GRID[0] == 0.0 and M.LADDER_GRID[1] == pytest.approx(0.01) and M.LADDER_GRID[-1] == 1000.0
    ks = np.array(M.LADDER_GRID[1:])
    assert np.allclose(np.diff(np.log10(ks)), 0.25)
    assert M.TARGETS == {'h': 0.5, 't': 0.1} and M.N_BISECT == 4
    assert M.LADDER_POINT == 'B1_C2' and M.LADDER_WIRING == 'real' and M.LADDER_PULSE == P.PULSES['apl16']
    # the step-1 classes on T's four, E175's T rule
    assert M.BOUND_MIN_WIRINGS_T == P.MOVE_MIN_WIRINGS_T and M.STANDS_IN_BAR == P.FREE_BAR == 0.020


# ---------------------------------------------------------------------------
# the ladder's rule

def _rows(ks, counts):
    return pd.DataFrame(dict(option='set', k=ks, max_count=counts))


def test_named_k_and_bracket():
    r = _rows([0, 0.1, 0.3, 1, 3], [200, 180, 90, 30, 10])
    assert M.named_k(r, 100) == 0.3 and M.bracket(r, 100) == (0.1, 0.3)
    assert M.named_k(r, 20) == 3 and M.bracket(r, 20) == (1, 3)
    assert M.named_k(r, 5) is None and M.bracket(r, 5) is None
    # a count that rises again above the level after a lower k: the named k is past it
    r = _rows([0, 0.1, 0.3, 1, 3], [200, 90, 110, 30, 10])
    assert M.named_k(r, 100) == 1 and M.bracket(r, 100) == (0.3, 1)
    # unordered rows, a repeated k (its last row), the option unset left out
    r = pd.concat([_rows([3, 0.3, 1, 0], [10, 90, 30, 200]), _rows([1], [120]),
                   pd.DataFrame(dict(option=['unset'], k=[np.nan], max_count=[200]))], ignore_index=True)
    assert M.named_k(r, 100) == 3 and M.bracket(r, 100) == (1, 3)
    # the grid's stop: the last two k > 0 at or under the tenth's level
    assert M._ladder_done(_rows([0, 1, 3], [200, 20, 10]), 20)
    assert not M._ladder_done(_rows([0, 1, 3], [200, 21, 10]), 20)
    assert not M._ladder_done(_rows([0, 3], [200, 10]), 20)


class _PlantedSim:
    """A ladder simulator whose largest count falls as 236 / (1 + k / (tau / 0.15)), with a fixed late share; the
    option unset and k = 0 give the same outputs."""

    def __init__(self):
        self.calls = []

    def counts(self, k, tau):
        mx = 236 if not k else int(np.floor(236 / (1.0 + k * 0.15 / tau)))
        return pd.DataFrame([[mx, 3], [0, 2]], index=pd.Index([1, 2], name='kc'), columns=['2h', 'IaA'])

    def __call__(self, params, spike_times=False, kc_spiking=None):
        k = (kc_spiking or {}).get('kc_accom_k', 0.0)
        tau = (kc_spiking or {}).get('kc_accom_tau', 0.15)
        self.calls.append((k, tau))
        c = self.counts(k, tau)
        r = (c >= 2).astype(float)
        rows = []
        for i in range(c.shape[0]):
            for j in range(c.shape[1]):
                n = int(c.iat[i, j])
                ts = np.linspace(0.05, 1.95, n) if n else []
                rows += [dict(kc=i, odor=j, step=int(t * 1e4), time_s=float(t)) for t in ts]
        sp = pd.DataFrame(rows, columns=['kc', 'odor', 'step', 'time_s'])
        return (r, c, sp) if spike_times else (r, c)


def test_part_ladder_on_a_planted_simulator(monkeypatch, tmp_path):
    sim = _PlantedSim()
    saved = {c: ((sim.counts(0, 0.15) >= 2).astype(float), sim.counts(0, 0.15)) for c in ('on', 'off')}
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'has_option', lambda: True)
    monkeypatch.setattr(M, 'check_memory', lambda *a: None)
    monkeypatch.setattr(M, 'ladder_simulator', lambda: (sim, dict(params={'fixed_thr': 1.0},
                                                                  params_off={'fixed_thr': 1.0}),
                                                        dict(orn=pd.DataFrame([[1.0]]), kws={})))
    monkeypatch.setattr(P, 'load_e82_point', lambda pid: (saved, {}, [dict(path='planted')]))
    monkeypatch.setattr(M.H, 'model_provenance', lambda **k: dict(planted=True))
    monkeypatch.setattr(P, '_commits', lambda: dict(queue_commit='abc', queue_dirty=False))
    rec = M.part_ladder(log=lambda *a: None)
    assert rec['exact'] and rec['k0_max_count'] == 236
    assert rec['levels'] == {'h': 118.0, 't': 23.6}
    lad = pd.read_csv(tmp_path / 'ladder.csv')
    assert len(lad) == rec['n_simulations'] == len(sim.calls)
    for tau in M.TAUS:
        x = lad[lad.tau == tau]
        for t, level in rec['levels'].items():
            v = rec['named'][f'{tau:g}'][t]
            # the smallest k on the ladder at or under the level, everything above it too
            assert v['k'] == M.named_k(x, level) and v['max_count'] <= level
            below = x[(x.option == 'set') & (x.k < v['k'])]
            assert (below.max_count > level).all()
            # four bisections: the bracket is a sixty-fourth of a decade
            lo, hi = v['bracket']
            assert np.log10(hi / lo) == pytest.approx(0.25 / 2 ** M.N_BISECT)
        # the grid stopped two values after the tenth's level was reached
        on_grid = x.k.map(lambda k: bool(np.isclose(k, M.LADDER_GRID, rtol=1e-12, atol=0).any()))
        grid = x[(x.option == 'set') & on_grid]
        assert (grid.max_count.iloc[-2:] <= rec['levels']['t']).all()
        assert (grid.max_count.iloc[:-2] > rec['levels']['t']).all() or len(grid) == 3
    pts = M.ladder_points(rec)
    assert [p[1:] for p in pts] == [(t, x) for t in M.TAUS for x in ('h', 't')]
    assert all(p[0] > 0 for p in pts)
    # a ladder whose k = 0 differs from the option unset stops
    class Bad(_PlantedSim):
        def counts(self, k, tau):
            c = super().counts(k, tau)
            if k == 0.0 and tau == 0.05:
                c.iat[1, 1] = 5
            return c
    monkeypatch.setattr(M, 'ladder_simulator', lambda: (Bad(), dict(params={}, params_off={}),
                                                        dict(orn=pd.DataFrame([[1.0]]), kws={})))
    with pytest.raises(RuntimeError, match='k = 0'):
        M.part_ladder(log=lambda *a: None)


# ---------------------------------------------------------------------------
# the steps' reads

def _ladder(ks=None):
    ks = ks or {0.05: (0.6, 4.0), 0.15: (0.3, 2.0), 0.5: (0.2, 1.5)}
    return dict(named={f'{tau:g}': dict(h=dict(k=h), t=dict(k=t)) for tau, (h, t) in ks.items()})


def test_steps_reads_and_tags():
    lock = dict(ladder=_ladder())
    s1 = M.step1_specs(lock)
    assert [s.name for s in s1[:4]] == ['family-a50h', 'calyx1000-a50h', 'family-a50t', 'calyx1000-a50t']
    assert len(s1) == 12 and {s.k for s in s1} == {0.6, 4.0, 0.3, 2.0, 0.2, 1.5}
    r1 = M.planned_reads('1', lock)
    tags = [P.read_tag(pt) for _, pt in r1]
    assert len(r1) == 96 == len(set(tags))
    assert tags[:5] == ['family-a50h_apl16_P3', 'family-a50h_apl16_P4', 'family-a50h_apl16_M2',
                        'family-a50h_apl16_M3', 'family-a50h_megamat_P3']
    assert {pt.wiring for _, pt in r1} == set(T4) and {pt.panel for _, pt in r1} == {'apl16', 'megamat'}
    point = (0.3, 0.15, 'h')
    r2 = M.planned_reads('2', lock, point)
    t2 = [P.read_tag(pt) for _, pt in r2]
    assert len(r2) == 96 == len(set(t2))
    assert sum(1 for s, _ in r2 if s.pulse == M.TWIN_PULSE) == 16
    assert sum(1 for s, _ in r2 if s.name == 'fitted') == 16
    assert {s.name for s, _ in r2} == {'calyx1000-a150h', 'calyx1000-kk0-a150h', 'calyx1000-a150h-p05',
                                      'calyx1000-kk0-a150h-p05', 'fitted'}
    # T's wirings first; the x1 arm's T reads on megamat and the APL16 input are step 1's
    assert r2[0][1].wiring in T4 and set(t2) & set(tags) == {f'calyx1000-a150h_{p}_{w}' for p in ('megamat', 'apl16')
                                                              for w in T4}
    # the fitted model's reads E175 has made are left out
    done = [P.read_tag(P.ReadPt('fitted', 'validation2', w)) for w in W8]
    assert len(M.planned_reads('2', lock, point, done)) == 88
    with pytest.raises(ValueError):
        M.planned_reads('2', lock)
    with pytest.raises(RuntimeError):
        M.step1_specs(dict(ladder=dict(named={'0.05': dict(h=dict(k=None), t=dict(k=1.0))})))


def test_read_claims_and_twin_pulse(monkeypatch, tmp_path):
    from experiments import E134_population_baseline as B
    ctx = P.Ctx(M.EXPERIMENT, M.SCRIPT, tmp_path, (tmp_path / 'read',), 'abc', label='E176')
    calls = []

    def sim(arm, panel, wiring, z, label='', **kw):
        calls.append((arm.name, arm.kwargs(), z, kw))
        return {}
    monkeypatch.setattr(P, 'simulate_read', sim)
    monkeypatch.setattr(P, 'save_read', lambda pt, arm, z, rr, lane, ctx: dict(
        tag=P.read_tag(pt), seconds=1.0, peak_rss_gb=1.0, hold_n_sims=2))
    monkeypatch.setattr(M, 'check_memory', lambda *a: None)
    s = M.make_spec('calyx1000', 0.3, 0.15, 'h')
    row = M.read(s, P.ReadPt(s.name, 'megamat', 'P3'), 'hal-1', ctx, {'kckc': 0.0}, log=lambda *a: None)
    assert row['tag'] == 'calyx1000-a150h_megamat_P3'
    assert calls[-1] == ('calyx1000-a150h', dict(kc_accom_k=0.3, kc_accom_tau=0.15), {'kckc': 0.0}, {})
    assert json.loads((tmp_path / 'claims' / row['tag'] / 'claim.json').read_text())['lane'] == 'hal-1'
    # the twin at the 0.5 s pulse, with E134's reading
    tw = M.make_spec('calyx1000', 0.3, 0.15, 'h', pulse=0.5)
    M.read(tw, P.ReadPt(tw.name, 'megamat', 'P3'), 'hal-1', ctx, {}, log=lambda *a: None)
    assert calls[-1][3] == dict(pulse=0.5, windows={'onset': (0.0, 0.5)}, record={})
    # claimed, done, another arm's point
    assert M.read(s, P.ReadPt(s.name, 'megamat', 'P3'), 'viki', ctx, {}, log=lambda *a: None) is None
    assert M.read(s, P.ReadPt(s.name, 'apl16', 'P3'), 'viki', ctx, {}, done={'calyx1000-a150h_apl16_P3'}) is None
    with pytest.raises(ValueError):
        M.read(s, P.ReadPt('family', 'apl16', 'P3'), 'viki', ctx, {})

    def boom(*a, **k):
        raise RuntimeError('planted')
    monkeypatch.setattr(P, 'simulate_read', boom)
    with pytest.raises(RuntimeError):
        M.read(s, P.ReadPt(s.name, 'apl16', 'M2'), 'viki', ctx, {})
    assert B.claim('calyx1000-a150h_apl16_M2', 'other', root=tmp_path)


# ---------------------------------------------------------------------------
# the lock

def _lock():
    lad = _ladder()
    points = M.ladder_points(lad)
    lock = dict(ladder=dict(lad, grid=list(M.LADDER_GRID), n_bisect=M.N_BISECT, targets=dict(M.TARGETS)),
                points=[dict(name=M.point_name(tau, t), k=k, tau=tau, target=t) for k, tau, t in points],
                step1=dict(arms=[M.spec_record(s) for s in M.step1_specs(dict(ladder=lad))]),
                classes=dict(bounds_the_late_firing=dict(min_wirings_beside=3, factor=0.5, level=79),
                             free=dict(bar=0.02), stands_in_for_the_rise=dict(bar=0.02)),
                open_points=[dict(p) for p in M.OPEN_POINTS], host='atlas', time='now')
    lock['sha256'] = P._lock_sha(lock)
    return lock


def test_lock_sha256_and_its_checks(monkeypatch, tmp_path):
    lock = _lock()
    M.check_lock_constants(lock)
    # E168's rule: the sha256 ignores 'time' and 'host'
    assert P._lock_sha(dict(lock, time='later', host='hal')) == lock['sha256']
    for change in (dict(open_points=lock['open_points'][:-1]),
                   dict(classes=dict(lock['classes'], free=dict(bar=0.03))),
                   dict(ladder=dict(lock['ladder'], n_bisect=3)),
                   dict(step1=dict(arms=lock['step1']['arms'][::-1]))):
        with pytest.raises(ValueError):
            M.check_lock_constants(dict(lock, **change))
    # the committed copy and the shared copy
    copy, shared = tmp_path / 'E176_lock.json', tmp_path / 'lock.json'
    txt = json.dumps(lock, indent=1) + '\n'
    copy.write_text(txt)
    shared.write_text(txt)
    from kcq import stage_readings as R
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert M.require_lock(copy=copy, shared=shared)['sha256'] == lock['sha256']
    shared.write_text(txt.replace('atlas', 'hal'))
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    bad = dict(lock, sha256='0' * 64)
    copy.write_text(json.dumps(bad))
    shared.write_text(json.dumps(bad))
    with pytest.raises(ValueError):
        M.require_lock(copy=copy, shared=shared)


def test_open_points_have_point_chosen_why():
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids)) >= 10
    for p in M.OPEN_POINTS:
        assert set(p) == {'id', 'point', 'chosen', 'why'} and all(p[k] for k in p)
    by = {p['id']: p for p in M.OPEN_POINTS}
    assert M.NAMED_RULE == by['ladder_rule']['chosen']
    assert 'improves_reference' in by and 'kckc_zero' in by and 'step2_reads' in by


def test_code_files():
    assert M.CODE_FILES[0] == M.SCRIPT
    assert set(P.CODE_FILES) <= set(M.CODE_FILES)
    assert {'experiments/E175_lock.json', 'experiments/E175_rulings.json'} <= set(M.CODE_FILES)
    assert len(M.CODE_FILES) == len(set(M.CODE_FILES))


# ---------------------------------------------------------------------------
# the identities' records

def test_identity_summary_and_records(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    lock = dict(sha256='L' * 64)
    rows = [dict(check='off_e134_held', wiring=w, item='on spike_counts', differ=0, seconds=1.0, peak_rss_gb=1.0)
            for w in W8]
    rows += [dict(check='off_e90_b5', wiring='real', item='on spike_counts', differ=0),
             dict(check='k0_ladder', wiring='real', item='off tau 0.05 spike_counts', differ=0),
             dict(check='k0_read_family', wiring='P3', item='on spike_counts', differ=0),
             dict(check='k0_read_calyx1000', wiring='P3', item='on spike_counts', differ=0)]
    tab = pd.DataFrame(rows)
    s = M.identity_summary(tab, lock)
    assert s['complete'] and s['exact'] and not s['failed']
    s = M.identity_summary(tab.iloc[1:], lock)
    assert not s['complete'] and not s['exact'] and s['missing'] == ['off_e134_held|real']
    t2 = tab.copy()
    t2.loc[len(t2) - 1, 'differ'] = None
    s = M.identity_summary(t2, lock)
    assert not s['complete'] and s['not_on_hand']
    t3 = tab.copy()
    t3.loc[0, 'differ'] = 3
    s = M.identity_summary(t3, lock)
    assert s['complete'] and not s['exact'] and s['failed'][0]['wiring'] == 'real'
    # the record by code state
    d = 'd' * 64
    with pytest.raises(PermissionError):
        M.identity_record(lock, d)
    _, jp = M.identity_paths(d)
    jp.write_text(json.dumps(dict(code_state=dict(digest=d), lock_sha256=lock['sha256'], complete=True, exact=True)))
    assert M.identity_record(lock, d)['exact']
    assert M.require_identity(lock, dict(digest=d))['exact']
    with pytest.raises(PermissionError):
        M.identity_record(dict(sha256='other'), d)
    jp.write_text(json.dumps(dict(code_state=dict(digest=d), lock_sha256=lock['sha256'], complete=True, exact=False)))
    with pytest.raises(RuntimeError):
        M.identity_record(lock, d)
    reads = pd.DataFrame(dict(tag=['a', 'b'], code_digest=[d, d]))
    r = M.require_identity_of_reads(lock, reads)
    assert not r['exact'] and r['digests'][d]['n_reads'] == 2
    with pytest.raises(PermissionError):
        M.require_identity_of_reads(lock, pd.DataFrame(dict(tag=['a'], code_digest=[None])))
    assert M.require_identity_of_reads(lock, pd.DataFrame(columns=['tag']))['exact']


def test_identity_k0_read(monkeypatch):
    import types
    counts = pd.DataFrame([[3, 0], [1, 2]], columns=['2h', 'IaA'])
    resp = (counts >= 2).astype(float)
    spikes = pd.DataFrame(dict(kc=[0, 0, 0, 1, 1, 1], odor=[0, 0, 0, 0, 1, 1], step=[1, 2, 3, 4, 5, 6]))
    params = dict(fixed_thr=80.05438824540857, wAPLKC_scale=0.1957842675216906, wKCKC_scale=42.7)
    params_off = dict(params, wAPLKC_scale=0.0)
    run = types.SimpleNamespace(conditions={c: dict(spike_counts=counts, responses=resp) for c in ('on', 'off')},
                                info=dict(params=params, params_off=params_off))
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: run)
    monkeypatch.setattr(P, 'load_spike_times', lambda tag, dirs=None: {c: spikes for c in ('on', 'off')})
    monkeypatch.setattr(P, 'require_lock', lambda **kw: dict(bases={b: dict(z={}) for b in P.BASES}))
    monkeypatch.setattr(M, 'check_memory', lambda *a: None)
    seen = []

    def sim(arm, panel, wiring, z, label='', **kw):
        seen.append((arm.kwargs(), panel, wiring, kw))
        return dict(out={c: dict(spike_counts=counts, responses=resp) for c in ('on', 'off')},
                    spikes={c: spikes.iloc[::-1] for c in ('on', 'off')}, seconds=1.0, peak_rss_gb=1.0,
                    hold=dict(params=dict(params), params_off=dict(params_off)))
    monkeypatch.setattr(P, 'simulate_read', sim)
    rows = M.identity_k0_read('calyx1000', log=lambda *a: None)
    assert seen == [(dict(kc_accom_k=0.0, kc_accom_tau=M.IDENTITY_TAU), 'apl16', M.IDENTITY_WIRING, {})]
    assert rows and all(r['differ'] == 0 for r in rows) and {r['check'] for r in rows} == {'k0_read_calyx1000'}
    assert sum(r['item'].startswith('hold') for r in rows) == 6

    def sim2(*a, **k):
        r = sim(*a, **k)
        r['hold']['params']['fixed_thr'] = np.nextafter(params['fixed_thr'], 100)
        return r
    monkeypatch.setattr(P, 'simulate_read', sim2)
    rows = M.identity_k0_read('family', log=lambda *a: None)
    assert [r['item'] for r in rows if r['differ']] == ['hold fixed_thr']
    monkeypatch.setattr(P, 'load_read_run', lambda tag, dirs=None, windows=True: None)
    rows = M.identity_k0_read('family', log=lambda *a: None)
    assert len(rows) == 1 and rows[0]['differ'] is None


# ---------------------------------------------------------------------------
# the classes

def _vals(stage, wirings=T4, **stage_values):
    return {w: dict(stage=stage[i], downstream=stage[i], **{s: (stage_values.get(s) or [1.0] * len(wirings))[i]
                                                           for s in STAGES})
            for i, w in enumerate(wirings)}


SPREADS = dict(stage=0.02, downstream=0.02, pn_bouton=0.05, kc_soma=0.05)


def _late(shares, counts, wirings=T4):
    return pd.DataFrame(dict(wiring=list(wirings), late_share_off=shares, max_count_off=counts))


def _classes(arm_stage, shares, counts, flags_arm=None, status=('read', [])):
    from experiments import E136_stage_population_fit as F
    ok = {w: '' for w in T4}
    base = _vals([1.0] * 4)
    return M.step1_point_classes(F, 'E176:x@record', STAGES, _vals(arm_stage), base, _vals([1.1] * 4), SPREADS,
                                 dict(arm=flags_arm or ok, base=ok, family=ok), _late(shares, counts),
                                 _late([0.4] * 4, [200] * 4), 79.0, status)


def test_step1_point_classes():
    # bounds and free, not an improvement
    c = _classes([1.0] * 4, [0.1] * 4, [50] * 4)
    assert c['status'] == 'read' and c['bounds_and_free'] and c['passes'] and not c['improves']
    assert c['bounds_late']['n_wirings'] == 4 and c['free']['free'] and c['stage_t'] == pytest.approx(1.0)
    # against the family (1.1) it would improve: a near-tie, the class reads its base
    assert c['improves_vs_family']['improves'] and c['near_ties']
    # an improvement on its base, without the bound
    c = _classes([0.9] * 4, [0.4] * 4, [200] * 4)
    assert c['improves'] and not c['bounds_and_free'] and c['passes']
    # bounds at a cost: not free, no improvement
    c = _classes([1.05] * 4, [0.1] * 4, [50] * 4)
    assert not c['free']['free'] and c['bounds_late']['bounds'] and not c['passes']
    # a band left on a wiring its base keeps: not free
    c = _classes([1.0] * 4, [0.1] * 4, [50] * 4, flags_arm=dict({w: '' for w in T4}, P3='rate on'))
    assert not c['free']['free'] and not c['passes']
    # the largest count at the level is not under it; 3 of 4 one by one
    c = _classes([1.0] * 4, [0.1] * 4, [50, 50, 50, 79])
    assert not c['bounds_late']['bounds'] and c['bounds_late']['n_wirings_bound'] == 3 and c['bounds_late']['near_tie']
    # a missing read or a failed hold
    c = _classes([1.0] * 4, [0.1] * 4, [50] * 4, status=(P.NOT_READ, ['x_apl16_P3']))
    assert c['status'] == P.NOT_READ and c['passes'] is None
    c = _classes([1.0] * 4, [0.1] * 4, [50] * 4, status=(P.HOLD_FAILS, ['x_apl16_P3']))
    assert c['status'] == P.HOLD_FAILS


def test_passing_point():
    lock = dict(ladder=_ladder())
    specs = M.step1_specs(lock)
    cl = {s.name: dict(status='read', passes=False, stage_t=1.0) for s in specs}
    assert M.passing_point(cl, specs) is None
    cl['family-a50h'].update(passes=True, stage_t=0.9)
    p = M.passing_point(cl, specs)
    assert p['passed_at'] == 'family' and p['point'] == 'a50h' and (p['k'], p['tau']) == (0.6, 0.05)
    # the calyx at 1000 first; the lowest stage error among its passing points
    cl['calyx1000-a150t'].update(passes=True, stage_t=0.95)
    cl['calyx1000-a500h'].update(passes=True, stage_t=0.93)
    p = M.passing_point(cl, specs)
    assert p['passed_at'] == 'calyx1000' and p['point'] == 'a500h' and p['k'] == 0.2
    assert p['candidates'] == ['calyx1000-a150t', 'calyx1000-a500h']
    # not before every class is read
    cl['family-a50t'].update(status=P.NOT_READ)
    assert M.passing_point(cl, specs) is None


def test_stands_in():
    from experiments import E136_stage_population_fit as F
    keys = F.HOLDS_PANELS
    fit_p = {k: {w: 1.0 for w in W8} for k in keys}
    sp = {'/'.join(k): 0.05 for k in keys}
    arm_p = {k: {w: 1.0 for w in W8} for k in keys}
    r = M.stands_in(F, _vals([0.95] * 4), _vals([0.94] * 4), arm_p, fit_p, sp)
    assert r['status'] == 'read' and r['stands'] and r['within_bar'] and r['change'] == pytest.approx(0.01)
    # above the fitted model's by more than the bar
    r = M.stands_in(F, _vals([0.97] * 4), _vals([0.94] * 4), arm_p, fit_p, sp)
    assert not r['stands'] and not r['within_bar']
    # below is not a failure
    assert M.stands_in(F, _vals([0.8] * 4), _vals([0.94] * 4), arm_p, fit_p, sp)['stands']
    # a held-out panel worse than the fitted model's by more than its spread
    worse = {**arm_p, keys[0]: {w: 1.1 for w in W8}}
    r = M.stands_in(F, _vals([0.95] * 4), _vals([0.94] * 4), worse, fit_p, sp)
    assert not r['stands'] and r['panel_worse'] == ['/'.join(keys[0])]
    # a panel without its reads, or without a spread: not read
    r = M.stands_in(F, _vals([0.95] * 4), _vals([0.94] * 4), {k: v for k, v in arm_p.items() if k != keys[1]}, fit_p,
                    sp)
    assert r['status'] == P.NOT_READ and r['stands'] is None and r['panel_missing'] == ['/'.join(keys[1])]
    r = M.stands_in(F, _vals([0.95] * 4), _vals([0.94] * 4), arm_p, fit_p, dict(sp, **{'/'.join(keys[2]): np.nan}))
    assert r['status'] == P.NOT_READ
    assert M.stands_in(F, None, _vals([0.94] * 4), arm_p, fit_p, sp)['status'] == P.NOT_READ


def test_outcome_letters():
    read = lambda bf, imp: dict(status='read', bounds_and_free=bf, improves=imp)
    s1 = {'a': read(False, False), 'b': read(False, False)}
    assert M.outcome_letters(True, False, s1, None) == dict(letters=['d'], complete=True, a=False, b=False, c=None)
    assert M.outcome_letters(False, False, s1, None)['letters'] == ['z']
    assert M.outcome_letters(True, True, s1, None)['letters'] == ['z']
    assert M.outcome_letters(True, False, dict(s1, b=dict(status=P.NOT_READ)), None)['letters'] is None
    s1 = {'a': read(True, False), 'b': read(False, True)}
    L = M.outcome_letters(True, False, s1, None)
    assert L['letters'] == ['a', 'b'] and not L['complete']
    s2 = {'x1': dict(status='read', stands=False), 'x0': dict(status='read', stands=True)}
    L = M.outcome_letters(True, False, s1, s2)
    assert L['letters'] == ['a', 'b', 'c'] and L['complete'] and L['c']
    L = M.outcome_letters(True, False, {'a': read(True, False)}, dict(s2, x0=dict(status='read', stands=False)))
    assert L['letters'] == ['a'] and L['complete'] and L['c'] is False
    L = M.outcome_letters(True, False, {'a': read(True, False)}, dict(s2, x0=dict(status=P.NOT_READ)))
    assert L['letters'] == ['a'] and not L['complete']


def test_variant_names():
    assert M.variant_name('calyx1000-kk0-a150h') == 'E176:calyx1000-kk0-a150h@record'
    assert M.parse_variant_name(M.variant_name('fitted')) == 'fitted'
    for bad in ('E175:family@record', 'E176:family@onset'):
        with pytest.raises(ValueError):
            M.parse_variant_name(bad)


# ---------------------------------------------------------------------------
# the lane and the score on planted values

def test_lane_refuses_and_reads(monkeypatch, tmp_path):
    lock = dict(sha256='L', ladder=_ladder())
    lock175 = dict(sha256='L175', bases={b: dict(z={}) for b in P.BASES})
    monkeypatch.setattr(M, 'has_option', lambda: False)
    with pytest.raises(RuntimeError, match='reinstall'):
        M.part_lane('1', 'hal-1', log=lambda *a: None)
    monkeypatch.setattr(M, 'has_option', lambda: True)
    monkeypatch.setattr(M, 'require_lock', lambda **kw: lock)
    # not before the rulings on the open points
    monkeypatch.setattr(M, 'RULINGS_COPY', tmp_path / 'E176_rulings.json')
    with pytest.raises(PermissionError, match='rulings'):
        M.part_lane('1', 'hal-1', log=lambda *a: None)
    monkeypatch.setattr(M, 'require_rulings', lambda lock, copy=None: dict(sha256='r'))
    monkeypatch.setattr(P, 'require_lock', lambda **kw: lock175)
    monkeypatch.setattr(M, 'lane_code_state', lambda: dict(digest='d' * 64))
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    # without the identities of its code state
    with pytest.raises(PermissionError):
        M.part_lane('1', 'hal-1', log=lambda *a: None)
    monkeypatch.setattr(M, 'require_identity', lambda lock, state=None: dict(exact=True))
    monkeypatch.setattr(M, 'reads_table', lambda root=None: pd.DataFrame(columns=['tag']))
    made = []
    monkeypatch.setattr(M, 'read', lambda spec, pt, lane, ctx, z, reclaim=False, done=None, log=print: made.append(
        (spec.name, P.read_tag(pt), z, ctx.code_digest)) or dict(tag=P.read_tag(pt)))
    monkeypatch.setattr(P, 'rss_gb', lambda: 1.0)
    assert M.part_lane('1', 'hal-1', reverse=True, log=lambda *a: None) == 96
    assert made[0][1] == 'calyx1000-a500t_megamat_M3' and made[0][3] == 'd' * 64
    # step 2 waits for the score's point
    assert M.part_lane('2', 'hal-1', log=lambda *a: None) == 0
    (tmp_path / 'classes.json').write_text(json.dumps(dict(step2_point=dict(k=0.3, tau=0.15, target='h'))))
    monkeypatch.setattr(M, 'fitted_read_by_e175', lambda: [])
    made.clear()
    assert M.part_lane('2', 'hal-1', log=lambda *a: None) == 96
    kk0 = [m for m in made if '-kk0-' in m[0]]
    assert len(kk0) == 40 and all(m[2] == {'kckc': -math.inf} for m in kk0)
    assert all(m[2] == {} for m in made if '-kk0-' not in m[0])
    (tmp_path / 'classes.json').write_text(json.dumps(dict(step2_point=dict(k=0.31, tau=0.15, target='h'))))
    with pytest.raises(ValueError):
        M.part_lane('2', 'hal-1', log=lambda *a: None)
    # a lane exits to be restarted once its memory passes the limit
    monkeypatch.setattr(P, 'rss_gb', lambda: 30.0)
    with pytest.raises(SystemExit) as e:
        M.part_lane('1', 'hal-1', max_rss_gb=20.0, log=lambda *a: None)
    assert e.value.code == P.EXIT_RESTART


class _PlantedE136:
    """E136's module with its score functions planted (classify, compare, megamat_values, panel_values, realism_of and
    the rest are E136's)."""

    def __init__(self, values, panels):
        from experiments import E136_stage_population_fit as F
        self._real, self._values, self._panels = F, values, panels

    def __getattr__(self, k):
        return getattr(self._real, k)

    def require_gate(self):
        return {}

    def register_variant(self, name, loader):
        pass

    def score_megamat(self, name, stages, half='held', wirings=None, perms=False, claw_after=False, views='measure'):
        v = self._values(name)
        if v is None:
            return None
        ws = tuple(wirings)
        sc = dict(stage_error=float(np.mean([v[w]['stage'] for w in ws])))
        for w in ws:
            sc[f'stage_error_{w}'] = v[w]['stage']
            for s in stages:
                sc[f'{s}_error_{w}'] = v[w][s]
        return sc

    def score_panels(self, arm, flies=None, views='measure', wirings=None):
        keys = self._panels(arm)
        return pd.DataFrame([dict(arm=arm, input=i, panel=p, condition=c, wiring=w, error=1.0 + 0.01 * n)
                             for i, p, c in keys for n, w in enumerate(W8)])

    def apl16_rows(self, arm):
        return pd.DataFrame([dict(arm=arm, wiring=w, realism_flag='', max_count_on=30.0, max_count_off=60.0)
                             for w in W8])

    def load_read(self, pt, claw_after=False):
        return None


def _e176_reads(tags_extra=()):
    rows = []
    lock = dict(ladder=_ladder())
    for spec, pt in M.planned_reads('1', lock):
        bound = spec.name.endswith('a150h')
        rows.append(dict(tag=P.read_tag(pt), arm=spec.name, panel=pt.panel, wiring=pt.wiring, rate_on=0.1,
                         rate_off=0.2, frac_on_target=0.1, frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False,
                         late_share_off=0.1 if bound else 0.4, max_count_off=50 if bound else 200, code_digest='d'))
    for spec, pt in tags_extra:
        rows.append(dict(tag=P.read_tag(pt), arm=spec.name, panel=pt.panel, wiring=pt.wiring, rate_on=0.1,
                         rate_off=0.2, frac_on_target=0.1, frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False,
                         late_share_off=0.1, max_count_off=50, code_digest='d'))
    return pd.DataFrame(rows).drop_duplicates('tag', keep='last')


def _e175_reads():
    rows = []
    for a in ('family', 'calyx1000', 'fitted'):
        for p in ('megamat', 'apl16'):
            for w in W8:
                rows.append(dict(tag=P.read_tag(P.ReadPt(a, p, w)), arm=a, panel=p, wiring=w, rate_on=0.1,
                                 rate_off=0.2, frac_on_target=0.1, frac_off_target=0.2, at_bound_thr=False,
                                 at_bound_apl=False, late_share_off=0.4, max_count_off=200))
    return pd.DataFrame(rows)


def test_the_score_end_to_end_on_planted_values(monkeypatch, tmp_path):
    import contextlib
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    at = {'family': 1.0, 'calyx1000': 0.97, 'fitted': 0.96}

    def values(name):
        if name.startswith('E175:'):
            arm = P.parse_variant_name(name)[0]
        elif name.startswith('E176:'):
            arm = M.parse_variant_name(name)
            if arm == 'fitted':
                return None
        else:
            arm = 'calyx1000' if name == 'F_inhadd1000' else None
        if arm is None:
            return None
        v = at[arm.split('-')[0]]
        return {w: dict(stage=v, downstream=v, pn_bouton=1.0, kc_soma=1.0) for w in W8}

    def panels(name):
        if name in ('E175:family@record', 'E175:fitted@record'):
            return [k for k in F.SCORED_PANELS if k[0] == 'apl16']
        if name == 'E176:fitted@record':
            return [k for k in F.SCORED_PANELS if k[0] != 'apl16']
        return list(F.SCORED_PANELS) if name.startswith('E176:calyx1000') else []

    fake = _PlantedE136(values, panels)

    @contextlib.contextmanager
    def e136():
        yield fake

    lock = dict(sha256='L', ladder=_ladder(), classes=dict(bounds_the_late_firing=dict(level=79)))
    reads = {'t': _e176_reads()}
    for k, v in (('out_dir', lambda: tmp_path), ('require_lock', lambda **kw: lock),
                 ('reads_table', lambda root=None: reads['t']), ('stages_read', lambda F: STAGES),
                 ('require_identity_of_reads', lambda lock, r: dict(exact=True, n_reads=len(r), digests={'d': {}}))):
        monkeypatch.setattr(M, k, v)
    monkeypatch.setattr(P, 'e136', e136)
    monkeypatch.setattr(P, 'require_lock', lambda **kw: dict(sha256='L175'))
    monkeypatch.setattr(P, 'reads_table', lambda root=None: _e175_reads())
    monkeypatch.setattr(R, 'require_lock', lambda: dict(sha256='e134'))
    out = M.part_score(log=lambda *a: None)
    cl = json.loads((tmp_path / 'classes.json').read_text())
    assert cl['step1_read'] and sorted(cl['gate1']['passes']) == ['calyx1000-a150h', 'family-a150h']
    assert cl['step1']['family-a150h']['bounds_and_free'] and not cl['step1']['family-a150h']['improves']
    assert not cl['step1']['family-a50h']['passes']
    assert cl['step2_point']['point'] == 'a150h' and cl['step2_point']['passed_at'] == 'calyx1000'
    assert out['outcome']['letters'] == ['a'] and not out['outcome']['complete']
    assert cl['step2']['calyx1000-a150h']['status'] == P.NOT_READ
    # with step 2's reads: within 0.010 of the fitted model's and no panel worse, (c)
    pts = M.planned_reads('2', lock, (0.3, 0.15, 'h'))
    reads['t'] = _e176_reads(pts)
    out = M.part_score(log=lambda *a: None)
    cl = json.loads((tmp_path / 'classes.json').read_text())
    s2 = cl['step2']['calyx1000-kk0-a150h']
    assert s2['status'] == 'read' and s2['stands'] and s2['change'] == pytest.approx(0.01)
    assert set(s2['spread_source'].values()) == {"E175's family", 'the fitted model'}
    assert out['outcome']['letters'] == ['a', 'c'] and out['outcome']['complete']
    assert cl['twins']['calyx1000-a150h-p05']['change_t'] == pytest.approx(0.0)
    mm = pd.read_csv(tmp_path / 'score_megamat.csv')
    assert {'E175:family', 'calyx1000-a150h-p05', 'E139:F_inhadd1000'} <= set(mm.arm)
    # a failed hold of E176's own: (z)
    t = reads['t'].copy()
    t.loc[0, 'at_bound_thr'] = True
    reads['t'] = t
    assert M.part_score(log=lambda *a: None)['outcome']['letters'] == ['z']


def test_require_rulings(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    lock = dict(sha256='L' * 64)
    copy = tmp_path / 'E176_rulings.json'
    with pytest.raises(PermissionError):
        M.require_rulings(lock, copy)
    rec = dict(lock_sha256=lock['sha256'], planner='a Fable subagent', points={p['id']: 'stands' for p in M.OPEN_POINTS})
    copy.write_text(json.dumps(rec))
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError, match='committed'):
        M.require_rulings(lock, copy)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert M.require_rulings(lock, copy)['planner'] == 'a Fable subagent'
    for bad in (dict(rec, lock_sha256='other'), dict(rec, planner=''),
                dict(rec, points={k: v for k, v in list(rec['points'].items())[1:]}),
                dict(rec, points=dict(rec['points'], extra='x'))):
        copy.write_text(json.dumps(bad))
        with pytest.raises(PermissionError):
            M.require_rulings(lock, copy)
