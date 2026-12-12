"""Tests of experiments/E177_bouton_depletion_pulses.py (E177, the depletion at the PN boutons under the weaker
normalization, at both pulses) on planted values: the arms' specs, names and kwargs, the parts' reads (64, 80, 32; part
D at most 112) and their sources, a read's claim and its pulse, step 0 on planted tables (the probe within 0.001), the
lock (its draft, its sha256, the committed file read and its sha256 recorded), the identities' record, the classes on
planted tables with the gate at each pulse apart, the time course, part D's rule and the outcomes. No model is built
or run."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E175_flies_pulse_stages as P
from experiments import E177_bouton_depletion_pulses as M

T4 = ('P3', 'P4', 'M2', 'M3')
S4 = ('real', 'P1', 'P2', 'M1')
W8 = S4 + T4
STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')


# ---------------------------------------------------------------------------
# the arms


def test_specs_names_and_kwargs():
    s = M.make_spec('calyx1000', 'dep0.01')
    assert s.name == 'calyx1000-dep0.01' and s.kwargs() == dict(bouton_ves_p=0.01, bouton_tau_r=1.0)
    # E175's own arms where they exist
    for n in ('calyx1000-dep0.01', 'calyx1000-dep0.03', 'family', 'calyx1000', 'fitted'):
        sp = M.parse_spec(n)
        assert sp.arm() is P.ARM_BY_NAME[n]
    f = M.make_spec('fitted', 'dep0.03')
    a = f.arm()
    assert f.name not in P.ARM_BY_NAME and a.base == 'fitted' and a.adaptation == 'dep0.03'
    assert a.kwargs() == dict(bouton_ves_p=0.03, bouton_tau_r=1.0) and '_' not in a.name
    # the slowed arms keep the twin's steady state exactly (OPEN_POINTS slowed_release_probability)
    for steady, p in (('dep0.01', 0.01 / 3), ('dep0.03', 0.01)):
        sl = M.make_spec('calyx1000', steady, slowed=True)
        assert sl.name == f'calyx1000-{steady}-r3' and sl.slowed and sl.tau_r == 3.0
        assert sl.ves_p == pytest.approx(p, rel=1e-15) and sl.ves_p * sl.tau_r == pytest.approx(M.STEADY[steady])
        assert sl.twin() == f'calyx1000-{steady}' and sl.arm().adaptation == f'{steady}-r3'
        assert sl.arm().kwargs()['bouton_tau_r'] == 3.0
    h = M.make_spec('calyx1000', 'dep0.03', pulse=0.5)
    assert h.name == 'calyx1000-dep0.03-p05' and h.pulse_key == 'half' and h.arm().kwargs() == M.make_spec(
        'calyx1000', 'dep0.03').kwargs()
    assert M.make_spec('calyx1000', pulse=0.5).name == 'calyx1000-p05'
    assert M.parse_spec('calyx1000-dep0.01-r3') == M.make_spec('calyx1000', 'dep0.01', True)
    assert M.parse_spec('fitted-dep0.03-p05') == M.make_spec('fitted', 'dep0.03', pulse=0.5)
    for bad in (dict(base='nope'), dict(base='calyx1000', steady='dep0.5'), dict(base='calyx1000', slowed=True),
                dict(base='calyx1000', steady='dep0.01', pulse=2.0)):
        with pytest.raises(ValueError):
            M.make_spec(**bad)
    for bad in ('calyx1000-x', 'calyx1000-dep0.01-dep0.03', 'nope-dep0.01'):
        with pytest.raises(ValueError):
            M.parse_spec(bad)
    assert M.extra_spec('flies').name == 'calyx1000-dep0.02' and M.extra_spec('half').name == 'calyx1000-dep0.02-p05'
    assert M.extra_spec('flies').ves_p == 0.02


def test_read_counts_and_sources():
    counts = {p: len(M.planned_reads(p)) for p in 'ABC'}
    assert counts == {'A': 64, 'B': 80, 'C': 32} == M.PART_COUNTS
    for part in 'ABC':
        pts = M.planned_reads(part)
        tags = [P.read_tag(pt) for _, pt in pts]
        assert len(set(tags)) == len(tags)
        # T first: the first half of every part is on T's wirings
        assert all(pt.wiring in T4 for _, pt in pts[:len(pts) // 2])
        assert all(pt.wiring in S4 for _, pt in pts[len(pts) // 2:])
        # no read of E175's is made again
        assert all(M.source_of(pt.arm, pt.panel) == 'E177' for _, pt in pts)
        assert all(s.name == pt.arm for s, pt in pts)
    a = {(pt.arm, pt.panel) for _, pt in M.planned_reads('A')}
    assert a == {('calyx1000-dep0.01', 'validation2'), ('calyx1000-dep0.01', 'mixtures'),
                 ('calyx1000-dep0.03', 'validation2'), ('calyx1000-dep0.03', 'mixtures'),
                 ('fitted-dep0.01', 'megamat'), ('fitted-dep0.01', 'apl16'),
                 ('fitted-dep0.03', 'megamat'), ('fitted-dep0.03', 'apl16')}
    b = {(pt.arm, pt.panel) for _, pt in M.planned_reads('B')}
    assert {x for x in b if x[0].startswith('fitted')} == {('fitted-dep0.01-p05', 'megamat'),
                                                            ('fitted-dep0.03-p05', 'megamat')}
    assert all(s.pulse == 0.5 for s, _ in M.planned_reads('B'))
    c = {(pt.arm, pt.panel) for _, pt in M.planned_reads('C')}
    assert c == {(f'calyx1000-{d}-r3', p) for d in M.MAIN_STEADY for p in ('megamat', 'apl16')}
    # E175's reads
    assert M.source_of('calyx1000-dep0.01', 'megamat') == 'E175' and M.source_of('fitted', 'validation2') == 'E175'
    assert M.source_of('calyx1000-dep0.01', 'validation2') == 'E177'
    with pytest.raises(ValueError):
        M.planned_reads('E')


def test_read_claims_pulse_and_lock_sha(monkeypatch, tmp_path):
    from experiments import E134_population_baseline as B
    ctx = P.Ctx(M.EXPERIMENT, M.SCRIPT, tmp_path, (tmp_path / 'read',), 'lock-sha-planted', label='E177')
    calls = []

    def sim(arm, panel, wiring, z, label='', **kw):
        calls.append((arm.name, arm.kwargs(), z, kw))
        return {}
    monkeypatch.setattr(P, 'simulate_read', sim)
    monkeypatch.setattr(P, 'save_read', lambda pt, arm, z, rr, lane, ctx: dict(
        tag=P.read_tag(pt), seconds=1.0, peak_rss_gb=1.0, hold_n_sims=2, lock_sha256=ctx.lock_sha256))
    monkeypatch.setattr(M, 'check_memory', lambda *a: None)
    s = M.make_spec('fitted', 'dep0.01')
    row = M.read(s, P.ReadPt(s.name, 'megamat', 'P3'), 'viki', ctx, {'kckc': 1.17}, log=lambda *a: None)
    assert row['tag'] == 'fitted-dep0.01_megamat_P3' and row['lock_sha256'] == 'lock-sha-planted'
    assert calls[-1] == ('fitted-dep0.01', dict(bouton_ves_p=0.01, bouton_tau_r=1.0), {'kckc': 1.17}, {})
    assert json.loads((tmp_path / 'claims' / row['tag'] / 'claim.json').read_text())['lane'] == 'viki'
    # the half-second pulse: E134's reading
    h = M.make_spec('calyx1000', 'dep0.03', pulse=0.5)
    M.read(h, P.ReadPt(h.name, 'validation2', 'P3'), 'viki', ctx, {}, log=lambda *a: None)
    assert calls[-1][3] == dict(pulse=0.5, windows={'onset': (0.0, 0.5)}, record={})
    assert M.twin_kws(M.make_spec('calyx1000', 'dep0.03', True)) == {}
    # claimed, done, another arm's point, E175's read
    assert M.read(s, P.ReadPt(s.name, 'megamat', 'P3'), 'hal', ctx, {}, log=lambda *a: None) is None
    assert M.read(s, P.ReadPt(s.name, 'apl16', 'P3'), 'hal', ctx, {}, done={'fitted-dep0.01_apl16_P3'}) is None
    with pytest.raises(ValueError):
        M.read(s, P.ReadPt('family', 'apl16', 'P3'), 'hal', ctx, {})
    e175 = M.make_spec('calyx1000', 'dep0.01')
    with pytest.raises(ValueError):
        M.read(e175, P.ReadPt(e175.name, 'megamat', 'P3'), 'hal', ctx, {})

    def boom(*a, **k):
        raise RuntimeError('planted')
    monkeypatch.setattr(P, 'simulate_read', boom)
    with pytest.raises(RuntimeError):
        M.read(s, P.ReadPt(s.name, 'apl16', 'M2'), 'hal', ctx, {})
    assert B.claim('fitted-dep0.01_apl16_M2', 'other', root=tmp_path)


# ---------------------------------------------------------------------------
# step 0 on planted tables


def _plant_e175_tables(root, probe, megamat_stage=None):
    """E175's three score tables and its classes.json, planted: each arm's APL16 somata on / off equal to `probe` on T
    (each wiring the same value), megamat's stage error per arm (`megamat_stage`, default 1.0) on every wiring."""
    arms = [a.name for a in P.ARMS]
    mrows, prow, arow = [], [], []
    for a in arms:
        st = (megamat_stage or {}).get(a, 1.0)
        for i, w in enumerate(W8):
            mrows.append(dict(arm=a, window=P.RECORD, pn_window=P.LAB, half='held', wiring=w, stage=st + 0.001 * i,
                              downstream=st, **{s: st + 0.002 * i for s in STAGES}))
            for c, v in zip(('on', 'off'), probe.get(a, (1.0, 1.0))):
                prow.append(dict(arm=P.variant_name(a), input='apl16', stage='kc_soma', panel='apl16', condition=c,
                                 wiring=w, error=v + (0.01 * (i % 2) if w in S4 else 0.0)))
            if a in P.BASES:
                prow.append(dict(arm=P.variant_name(a), input='validation2', stage='kc_soma', panel='validation2',
                                 condition='on', wiring=w, error=1.1 + 0.01 * i))
                prow.append(dict(arm=P.variant_name(a), input='mixtures', stage='kc_soma', panel='cmix',
                                 condition='on', wiring=w, error=0.8 + 0.01 * i))
            arow.append(dict(arm=a, wiring=w, realism_flag=''))
    pd.DataFrame(mrows).to_csv(root / 'score_megamat.csv', index=False)
    pd.DataFrame(prow).to_csv(root / 'score_panels.csv', index=False)
    pd.DataFrame(arow).to_csv(root / 'score_apl16.csv', index=False)
    (root / 'classes.json').write_text(json.dumps(dict(stages=list(STAGES), spreads_pulse={}, classes={},
                                                       failed_holds={'family-dep0.03': {'megamat': ['P3']}},
                                                       lock_sha256='l175', rulings_sha256='r175')))


def test_step0_on_planted_tables(monkeypatch, tmp_path):
    root, out = tmp_path / 'e175', tmp_path / 'out'
    root.mkdir()
    probe = {'family': (1.0227, 1.1770), 'calyx1000-dep0.03': (1.0087, 0.9988)}
    _plant_e175_tables(root, probe)
    monkeypatch.setattr(M, 'PROBE', dict(probe))
    monkeypatch.setattr(M, 'ENTRY_TABLE', {'family': (1.0055, None, None, None, 1.023, 1.177, None, None)})
    draft = tmp_path / 'E177_lock.json'
    draft.write_text(json.dumps(dict(draft=True, sha256='d')))
    monkeypatch.setattr(M, 'LOCK_COPY', draft)
    s = M.part_step0(root=root, out=out, log=lambda *a: None)
    assert s['probe']['all_within'] and len(s['probe']['rows']) == 4
    assert all(abs(r['diff']) < 1e-12 for r in s['probe']['rows'])
    assert s['entry_table']['all_within']
    assert s['values']['family']['stage'] == pytest.approx(np.mean([1.0 + 0.001 * i for i in range(4, 8)]))
    # the classes: against the family, with E175's failed hold of record taking the arm's class
    assert set(s['classes']) == {a.name for a in P.ARMS if a.adaptation} | {'calyx1000', 'fitted'}
    assert s['classes']['family-dep0.03']['status'] == P.HOLD_FAILS
    assert s['classes']['calyx1000-dep0.03']['status'] == 'read'
    assert s['classes']['calyx1000']['panel_missing'] == []
    assert 'validation2/validation2/on' in s['classes']['calyx1000-dep0.01']['panel_missing']
    for f in ('step0.json', 'step0_values.csv', 'step0_classes.csv', 'provenance_step0.json'):
        assert (out / f).exists()
    prov = json.loads((out / 'provenance_step0.json').read_text())
    assert prov['lock_draft']['sha256'] == P._sha256_file(draft) and prov['tables']['score_panels.csv']['sha256']
    assert 'queue_commit' in prov
    # a value off by more than 0.001 is not reproduced
    _plant_e175_tables(root, {'family': (1.0240, 1.1770), 'calyx1000-dep0.03': (1.0087, 0.9988)})
    s = M.part_step0(root=root, out=out, log=lambda *a: None)
    assert not s['probe']['all_within']
    assert [r['within'] for r in s['probe']['rows']] == [False, True, True, True]
    # a table missing
    (root / 'score_apl16.csv').unlink()
    with pytest.raises(FileNotFoundError):
        M.part_step0(root=root, out=out, log=lambda *a: None)


def test_probe_and_entry_checks():
    vals = {'a': dict(apl16_on=1.00049, apl16_off=0.9991), 'b': dict(apl16_on=None, apl16_off=1.0)}
    r = M.probe_check(vals, {'a': (1.0, 1.0)})
    assert r['all_within'] and r['rows'][0]['diff'] == pytest.approx(0.00049)
    r = M.probe_check(vals, {'a': (1.0, 1.0011)})
    assert not r['all_within'] and [x['within'] for x in r['rows']] == [True, False]
    assert not M.probe_check(vals, {'b': (1.0, 1.0)})['all_within']
    e = M.entry_check({'x': dict(stage=1.0225, kc_soma=0.9)}, {'stage': 0.0298},
                      {'x': (1.022, None, None, None, None, None, None, None),
                       'spread': (0.030, None, None, None, None, None, None, None)})
    assert e['all_within'] and len(e['rows']) == 2
    assert not M.entry_check({'x': dict(stage=1.0226)}, {}, {'x': (1.022,) + (None,) * 7})['all_within']
    # the probe of record is the planner's note's, nine arms, within 0.001
    assert set(M.PROBE) == {a.name for a in P.ARMS} and M.PROBE_TOL == 0.001
    assert M.PROBE['calyx1000-dep0.03'] == (1.0087, 0.9988)


# ---------------------------------------------------------------------------
# the lock


def _lock():
    lock = dict(arms=dict(steady=dict(M.STEADY), recovery=1.0, slow_recovery=3.0),
                reads=dict(A=dict(n_reads=64), B=dict(n_reads=80), C=dict(n_reads=32), D=dict(max_reads=112)),
                classes=dict(bars=dict(M.BARS), stands_in_bar=0.02, carry_min_wirings=6, bound_level=79),
                probe=dict(values={k: list(v) for k, v in M.PROBE.items()}, tol=0.001),
                open_points=[dict(p) for p in M.OPEN_POINTS], host='viki', time='now')
    lock['sha256'] = P._lock_sha(lock)
    return lock


def test_lock_read_and_its_sha256(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    lock = _lock()
    M.check_lock_constants(lock)
    assert P._lock_sha(dict(lock, time='later', host='hal')) == lock['sha256']
    for change in (dict(open_points=lock['open_points'][:-1]), dict(classes=dict(lock['classes'], bars={'flies': 0.03})),
                   dict(reads=dict(lock['reads'], B=dict(n_reads=79))), dict(probe=dict(lock['probe'], tol=0.01)),
                   dict(arms=dict(lock['arms'], slow_recovery=2.0))):
        with pytest.raises(ValueError):
            M.check_lock_constants(dict(lock, **change))
    copy, shared = tmp_path / 'E177_lock.json', tmp_path / 'lock.json'
    txt = json.dumps(lock, indent=1) + '\n'
    copy.write_text(txt)
    shared.write_text(txt)
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    # the committed file is read, and its sha256 is the one the reads record
    assert M.require_lock(copy=copy, shared=shared)['sha256'] == lock['sha256']
    shared.write_text(txt.replace('viki', 'hal'))
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    # a draft is no lock
    d = dict(lock, draft=True)
    d['sha256'] = P._lock_sha(d)
    copy.write_text(json.dumps(d))
    shared.write_text(json.dumps(d))
    with pytest.raises(PermissionError, match='draft'):
        M.require_lock(copy=copy, shared=shared)
    bad = dict(lock, sha256='0' * 64)
    copy.write_text(json.dumps(bad))
    shared.write_text(json.dumps(bad))
    with pytest.raises(ValueError):
        M.require_lock(copy=copy, shared=shared)


def test_make_lock_draft_then_lock(monkeypatch, tmp_path):
    copy, out = tmp_path / 'E177_lock.json', tmp_path / 'res'
    out.mkdir()
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    monkeypatch.setattr(M, 'out_dir', lambda: out)
    rec = _lock()
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(rec))
    d = M.make_lock(draft=True, log=lambda *a: None)
    assert d['draft'] and json.loads(copy.read_text())['draft'] and not (out / 'lock.json').exists()
    assert d['sha256'] == P._lock_sha(d) != rec['sha256']
    # the lock replaces the draft: both copies, the same bytes
    lk = M.make_lock(log=lambda *a: None)
    assert lk['sha256'] == rec['sha256'] and copy.read_bytes() == (out / 'lock.json').read_bytes()
    assert 'draft' not in json.loads(copy.read_text())
    # not rewritten; no draft over a lock; a different lock refused
    assert M.make_lock(log=lambda *a: None)['sha256'] == rec['sha256']
    with pytest.raises(RuntimeError):
        M.make_lock(draft=True, log=lambda *a: None)
    rec2 = dict(rec, classes=dict(rec['classes'], bound_level=80))
    rec2['sha256'] = P._lock_sha(rec2)
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(rec2))
    with pytest.raises(RuntimeError):
        M.make_lock(log=lambda *a: None)
    # a read before the lock: refused
    (out / 'lock.json').unlink()
    copy.write_text(json.dumps(dict(rec, draft=True)))
    (out / 'reads_viki_viki.csv').write_text('tag\n')
    with pytest.raises(PermissionError):
        M.make_lock(log=lambda *a: None)


def test_open_points_have_point_chosen_why():
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids)) >= 10
    for p in M.OPEN_POINTS:
        assert set(p) == {'id', 'point', 'chosen', 'why'} and all(p[k] for k in p)
    assert 'pool_settling' in ids and 'part_d_count' in ids and 'slowed_release_probability' in ids


def test_code_files():
    assert M.CODE_FILES[0] == M.SCRIPT and 'experiments/E175_flies_pulse_stages.py' in M.CODE_FILES
    assert 'experiments/E175_lock.json' in M.CODE_FILES and set(P.CODE_FILES) <= set(M.CODE_FILES)
    # the score's imports (E176, E174) are not part of the read path's state
    assert not any('E176' in f or 'E174' in f for f in M.CODE_FILES)


def test_check_lock_constants_on_the_committed_lock():
    """The committed lock (or its draft), where it exists: its sha256 is its contents' and the code's constants are
    its."""
    if not M.LOCK_COPY.exists():
        pytest.skip('no lock committed yet')
    lock = json.loads(M.LOCK_COPY.read_text())
    assert lock['sha256'] == P._lock_sha(lock)
    M.check_lock_constants(lock)
    assert lock['reads']['A']['n_reads'] == 64 and lock['reads']['B']['n_reads'] == 80
    assert lock['reads']['C']['n_reads'] == 32 and lock['reads']['D']['max_reads'] == 112


# ---------------------------------------------------------------------------
# the identities, the rulings


def test_identity_summary_and_records(monkeypatch, tmp_path):
    lock = dict(sha256='L')
    rows = [dict(check=c, wiring='P3', item='on spike_counts', differ=0, seconds=1.0, peak_rss_gb=1.0)
            for c in M.IDENTITY_CHECKS]
    s = M.identity_summary(pd.DataFrame(rows), lock)
    assert s['complete'] and s['exact'] and s['lock_sha256'] == 'L'
    s = M.identity_summary(pd.DataFrame(rows[:2]), lock)
    assert not s['complete'] and s['missing'] == ['e139_half|megamat']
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
        M.require_identity_of_reads(lock, pd.DataFrame(dict(tag=['t1'], code_digest=[None])))


def test_check_rulings():
    lock = dict(sha256='L')
    rec = dict(lock_sha256='L', planner='a Fable subagent', points={p['id']: 'stands' for p in M.OPEN_POINTS})
    M.check_rulings(rec, lock)
    for bad in (dict(rec, lock_sha256='X'), dict(rec, planner=''), dict(rec, points={'pool_settling': 'x'}),
                dict(rec, points=dict(rec['points'], other='x'))):
        with pytest.raises(PermissionError):
            M.check_rulings(bad, lock)


def test_lane_records_the_lock_sha(monkeypatch, tmp_path):
    lock = dict(sha256='the-lock-sha', bases={})
    seen = []
    monkeypatch.setattr(M, 'require_lock', lambda: lock)
    monkeypatch.setattr(M, 'require_rulings', lambda lk: dict(sha256='r'))
    monkeypatch.setattr(P, 'require_lock', lambda: dict(bases={'fitted': dict(z={'kckc': 1.0}),
                                                               'calyx1000': dict(z={'kckc': 0.0})}))
    monkeypatch.setattr(M, 'lane_code_state', lambda: dict(digest='D'))
    monkeypatch.setattr(M, 'require_identity', lambda lk, st: {})
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'read_dirs', lambda archive=True: [tmp_path / 'read'])

    def rd(spec, pt, lane, ctx, z, reclaim=False, done=None, log=print):
        seen.append((pt, ctx.lock_sha256, ctx.code_digest, z))
        return dict(tag=P.read_tag(pt))
    monkeypatch.setattr(M, 'read', rd)
    monkeypatch.setattr(P, 'rss_gb', lambda: 1.0)
    assert M.part_lane('C', 'viki', log=lambda *a: None) == 32
    assert {x[1] for x in seen} == {'the-lock-sha'} and {x[2] for x in seen} == {'D'}
    assert seen[0][3] == {'kckc': 0.0}
    seen.clear()
    assert M.part_lane('A', 'viki', reverse=True, log=lambda *a: None) == 64
    assert seen[0][0].wiring == 'M1' and seen[-1][0].wiring == 'P3'
    # part D before the score: nothing
    assert M.part_lane('D', 'viki', log=lambda *a: None) == 0
    # the memory limit: exit 75 after a read
    monkeypatch.setattr(P, 'rss_gb', lambda: 30.0)
    with pytest.raises(SystemExit) as e:
        M.part_lane('B', 'viki', max_rss_gb=20.0, log=lambda *a: None)
    assert e.value.code == P.EXIT_RESTART


# ---------------------------------------------------------------------------
# the classes on planted tables


def _vals(stage_t, stage_s=None, extra=None):
    """Per wiring megamat values: the stage error on T's four (`stage_t`) and S's (`stage_s`, default 1.0), the stages
    at 1.0 (or `extra`)."""
    st = dict(zip(T4, stage_t))
    st.update(dict(zip(S4, stage_s or [1.0] * 4)))
    return {w: dict(stage=st[w], downstream=st[w], **{s: (extra or {}).get(s, 1.0) for s in STAGES}) for w in W8}


def _spreads(stage, panel=0.05):
    from experiments import E136_stage_population_fit as F
    sp = dict(stage=stage, downstream=stage, **{s: 0.05 for s in STAGES})
    sp.update({'/'.join(k): panel for k in F.SCORED_PANELS})
    return sp


def _panels(v=1.0):
    from experiments import E136_stage_population_fit as F
    return {k: {w: v for w in W8} for k in F.SCORED_PANELS}


def test_the_gate_at_each_pulse_apart():
    """The same fall of megamat's stage error (0.025 on T) improves at 0.5 s (spread 0.020: two standard errors 0.020)
    and not at the flies' pulse (spread 0.030: 0.030)."""
    from experiments import E136_stage_population_fit as F
    fam, arm = _vals([1.0] * 4), _vals([0.975] * 4)
    half = M.e139_class(F, 'calyx1000-dep0.01-p05', STAGES, arm, fam, _panels(), _panels(), _spreads(0.020), {}, {})
    flies = M.e139_class(F, 'calyx1000-dep0.01', STAGES, arm, fam, _panels(), _panels(), _spreads(0.030), {}, {})
    assert half['status'] == flies['status'] == 'read'
    assert half['improves'] and half['cls'] == 'holds' and half['megamat']['se'] == pytest.approx(0.010)
    assert not flies['improves'] and flies['cls'] == 'does not improve' and flies['megamat']['se'] == pytest.approx(0.015)
    # a held-out panel worse beyond its spread: megamat only; one not read: improves with the panels not all read
    worse = _panels()
    worse[('validation2', 'validation2', 'on')] = {w: 1.1 for w in W8}
    assert M.e139_class(F, 'x', STAGES, arm, fam, worse, _panels(), _spreads(0.020), {}, {})['cls'] == 'megamat only'
    part = {k: v for k, v in _panels().items() if k[0] != 'mixtures'}
    c = M.e139_class(F, 'x', STAGES, arm, fam, part, _panels(), _spreads(0.020), {}, {})
    assert c['cls'].startswith('improves (held-out') and c['improves']
    # a stage worse beyond its spread: one stage at another's cost
    arm2 = _vals([0.95] * 4, extra={'kc_soma': 1.2})
    assert M.e139_class(F, 'x', STAGES, arm2, fam, _panels(), _panels(), _spreads(0.020), {}, {})['cls'] \
        == "one stage at another's cost"
    # a band left that the family keeps: no class
    c = M.e139_class(F, 'x', STAGES, arm, fam, _panels(), _panels(), _spreads(0.020), {'P3': 'rate_on'}, {'P3': ''})
    assert c['cls'] == 'no class' and c['improves']
    assert M.e139_class(F, 'x', STAGES, None, fam, {}, {}, _spreads(0.02), {}, {})['status'] == P.NOT_READ
    assert M.BARS == {'flies': 0.030, 'half': 0.020}


def test_carries():
    from experiments import E136_stage_population_fit as F
    twin, tp = _vals([1.0] * 4), _panels()
    # megamat's stage error up by 0.04 on 6 of 8 wirings (bar 0.030)
    sl = _vals([1.04] * 4, [1.04, 1.04, 1.0, 1.0])
    r = M.carries(sl, twin, _panels(), tp, 0.030, 0.0547, W8)
    assert r['status'] == 'read' and r['carries'] and r['stage']['n_up'] == 6 and r['stage']['sign'] == '+'
    assert 'stage' in r['near_tie']
    # under the bar on every wiring, the APL16 somata with APL on down by 0.06 on 7 of 8 (spread 0.0547)
    sp = _panels()
    sp[M.APL16_ON] = {w: (0.94 if w != 'real' else 1.0) for w in W8}
    r = M.carries(_vals([1.02] * 4, [1.02] * 4), twin, sp, tp, 0.030, 0.0547, W8)
    assert r['carries'] and not r['stage']['moves'] and r['apl16_on']['n_down'] == 7 and r['near_tie'] == []
    # neither: 5 of 8
    sl = _vals([1.04] * 4, [1.04, 1.0, 1.0, 1.0])
    r = M.carries(sl, twin, _panels(), tp, 0.030, 0.0547, W8)
    assert r['carries'] is False and r['near_tie'] == ['stage']
    assert M.carries(None, twin, _panels(), tp, 0.03, 0.05, W8)['status'] == P.NOT_READ
    assert M.carries(sl, twin, {}, tp, 0.03, 0.05, W8)['status'] == P.NOT_READ


def _S(pk, arms, mega, pv=None, flags=None):
    refs = M.ref_names(pk)
    names = {a: M.variant_name(a) for a in arms}
    allm = {**{refs[k]: v for k, v in mega.items() if k in refs}, **{names[a]: mega[a] for a in arms if a in mega}}
    pv = pv or {}
    allp = {**{refs[k]: v for k, v in pv.items() if k in refs}, **{names[a]: pv[a] for a in arms if a in pv}}
    if flags is None:
        flags = {n: {w: '' for w in W8} for n in list(refs.values()) + list(names.values())}
    return dict(refs=refs, arm_names=names, mega=allm, guard={}, pv=allp, g_pv={}, flags=flags,
                spreads=_spreads(0.030 if pk == 'flies' else 0.020), g_spreads={})


def test_arm_record_statuses_and_classes():
    from experiments import E136_stage_population_fit as F
    fam, cal, fit = _vals([1.19] * 4), _vals([1.02] * 4), _vals([1.0] * 4)
    a = 'calyx1000-dep0.03'
    S = _S('flies', [a], {'family': fam, 'calyx1000': cal, 'fitted': fit, a: _vals([1.0] * 4)},
           pv={'family': _panels(1.0), 'fitted': _panels(1.0), a: _panels(1.0)})
    have = set(M._tags((a, 'megamat', W8), (a, 'apl16', W8), ('calyx1000', 'apl16', W8)))
    fall = pd.DataFrame()
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have, set(), 79, None, fall, pd.DataFrame())
    assert rec['status'] == 'read' and rec['e139']['cls'] == 'holds' and rec['e139']['improves']
    assert rec['free']['status'] == 'read' and rec['free']['base_name'] == M.variant_name('calyx1000')
    assert rec['stands_in']['status'] == 'read' and rec['stands_in']['stands']
    assert rec['gives_the_fall']['status'] == "waits for E173's intervals"
    assert rec['bounds_late']['status'] == P.NOT_READ    # the APL16 rows are not planted
    # a failed hold among its reads: no class (outcome (i))
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have, {f'{a}_apl16_P4'}, 79, None, fall, pd.DataFrame())
    assert rec['status'] == P.HOLD_FAILS and rec['reads'] == [f'{a}_apl16_P4']
    # its megamat reads not all on hand: not read
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have - {f'{a}_megamat_M3'}, set(), 79, None, fall,
                       pd.DataFrame())
    assert rec['status'] == P.NOT_READ and rec['reads'] == [f'{a}_megamat_M3']
    # the fitted model's depletion: no 'stands in'; at 0.5 s no late firing, no fall
    b = 'fitted-dep0.01-p05'
    S = _S('half', [b], {'family': fam, 'fitted': fit, b: _vals([0.97] * 4)}, flags={})
    have = set(M._tags((b, 'megamat', W8)))
    rec = M.arm_record(F, M.parse_spec(b), STAGES, S, have, set(), 79, None, fall, pd.DataFrame())
    assert rec['status'] == 'read' and rec['stands_in']['status'] == M.NOT_APPLICABLE
    assert rec['bounds_late']['status'] == rec['gives_the_fall']['status'] == M.NOT_APPLICABLE
    assert rec['e139']['cls'].startswith('improves (held-out') and rec['free']['status'] == P.NOT_READ


def _rec(cls, improves=None, status='read', **kw):
    e = dict(status='read', cls=cls, improves=bool(improves if improves is not None else cls in (
        'holds', 'megamat only') or str(cls).startswith('improves')), panel_worse=kw.pop('panel_worse', []))
    return dict(status=status, e139=e, **kw)


def test_first_letter_and_outcomes():
    flies = {'calyx1000-dep0.01': _rec('megamat only', panel_worse=['apl16/apl16/on']),
             'calyx1000-dep0.03': _rec('holds'), 'fitted-dep0.01': _rec('does not improve'),
             'fitted-dep0.03': _rec(None, status=P.HOLD_FAILS)}
    assert M.first_letter(True, flies)['letter'] == 'a'
    assert M.first_letter(False, flies)['letter'] == 'z'
    flies2 = dict(flies, **{'calyx1000-dep0.03': _rec('does not improve')})
    r = M.first_letter(True, flies2)
    assert r['letter'] == 'b' and r['panels'] == {'calyx1000-dep0.01': ['apl16/apl16/on']}
    flies3 = {k: _rec('does not improve') for k in flies}
    assert M.first_letter(True, flies3)['letter'] == 'c'
    # an arm that improves with its held-out panels not all read: the letter waits (part D)
    flies4 = dict(flies3, **{'fitted-dep0.01': _rec('improves (held-out panels not all read)')})
    assert M.first_letter(True, flies4) == dict(letter=None, complete=False, waits=['fitted-dep0.01'])
    flies5 = dict(flies3, **{'fitted-dep0.01': dict(status=P.NOT_READ)})
    assert M.first_letter(True, flies5)['letter'] is None
    # improves with its hold met and no class (a band left): for the planner
    flies6 = dict(flies3, **{'fitted-dep0.01': _rec('no class', improves=True)})
    r = M.first_letter(True, flies6)
    assert r['letter'] is None and r['improves_without_class'] == ['fitted-dep0.01']
    half = {'calyx1000-dep0.01-p05': _rec('holds', stands_in=dict(stands=True)),
            'fitted-dep0.03-p05': _rec(None, status=P.HOLD_FAILS)}
    flies7 = dict(flies, **{'fitted-dep0.01': _rec('holds'), 'calyx1000-dep0.01': _rec(
        'megamat only', stands_in=dict(stands=False))})
    slowed = {'calyx1000-dep0.01-r3': dict(status='read', carries=dict(carries=True),
                                           gives_the_fall=dict(status='read', gives=False)),
              'calyx1000-dep0.03-r3': dict(status=P.HOLD_FAILS)}
    o = M.outcome_letters(True, flies7, half, slowed)
    assert o['letter'] == 'a'
    b = o['beside']
    assert b['d'] == ['calyx1000-dep0.01-p05'] and b['e'] == {'flies': [], 'half': ['calyx1000-dep0.01-p05']}
    assert b['f'] == ['fitted-dep0.01'] and b['g'] == ['calyx1000-dep0.01-r3'] and b['h'] == []
    assert b['i'] == {'flies': ['fitted-dep0.03', 'calyx1000-dep0.03-r3'], 'half': ['fitted-dep0.03-p05']}
    # a reference's failed hold: the letter waits, not (z)
    o = M.outcome_letters(True, flies7, half, slowed, waits=['fitted_megamat_P3'])
    assert o['letter'] is None and o['letter_waits'] == ['fitted_megamat_P3']
    assert M.outcome_letters(False, flies7, half, slowed, waits=['x'])['letter'] == 'z'


def test_part_d_rule_at_most_112():
    def recs(pk, fitted_improves, c01, c03):
        p = '' if pk == 'flies' else '-p05'
        return {f'calyx1000-dep0.01{p}': _rec(c01), f'calyx1000-dep0.03{p}': _rec(c03),
                f'fitted-dep0.01{p}': _rec('megamat only' if fitted_improves else 'does not improve',
                                           improves=fitted_improves),
                f'fitted-dep0.03{p}': _rec('does not improve', improves=fitted_improves)}
    # everything qualifies at both pulses: the fitted arms' held-out panels at both, 0.02 at the flies' pulse only
    r = M.part_d_rule(recs('flies', True, 'megamat only', 'holds'), recs('half', True, 'does not improve', 'holds'))
    assert r['n_reads'] == 112 == M.D_MAX and r['extra_at'] == 'flies'
    assert len(M.planned_reads('D', r)) == 112
    arms = {(e['arm'], tuple(e['panels'])) for e in r['entries']}
    assert ('fitted-dep0.01', ('validation2', 'mixtures')) in arms
    assert ('fitted-dep0.03-p05', ('validation2', 'mixtures', 'apl16')) in arms
    assert ('calyx1000-dep0.02', tuple(M.PANELS)) in arms and not any(a == 'calyx1000-dep0.02-p05' for a, _ in arms)
    # 0.02 at 0.5 s where the flies' pulse does not qualify (0.01 holds there too)
    r = M.part_d_rule(recs('flies', False, 'holds', 'holds'), recs('half', False, 'megamat only', 'holds'))
    assert r['extra_at'] == 'half' and r['n_reads'] == 32
    assert {pt.arm for _, pt in M.planned_reads('D', r)} == {'calyx1000-dep0.02-p05'}
    assert all(s.pulse == 0.5 for s, _ in M.planned_reads('D', r))
    # nothing qualifies
    r = M.part_d_rule(recs('flies', False, 'megamat only', 'megamat only'), recs('half', False, 'holds', 'holds'))
    assert r['entries'] == [] and r['n_reads'] == 0 and M.planned_reads('D', r) == []
    # a failed hold of 0.01 counts as 'does not hold'; a fitted arm with a failed hold is not read
    f = recs('flies', True, 'holds', 'holds')
    f['calyx1000-dep0.01'] = dict(status=P.HOLD_FAILS)
    f['fitted-dep0.01'] = dict(status=P.HOLD_FAILS)
    r = M.part_d_rule(f, {})
    assert r['extra_at'] == 'flies' and {e['arm'] for e in r['entries']} == {'fitted-dep0.03', 'calyx1000-dep0.02'}
    # undecided while a fitted arm is not read
    r = M.part_d_rule({'fitted-dep0.01': dict(status=P.NOT_READ)}, {})
    assert r['decided'] == {'flies': False, 'half': False} and r['entries'] == []
    # the cap
    with pytest.raises(RuntimeError):
        M.planned_reads('D', dict(entries=[dict(arm='calyx1000-dep0.02', panels=list(M.PANELS)),
                                           dict(arm='calyx1000-dep0.02-p05', panels=list(M.PANELS)),
                                           dict(arm='fitted-dep0.01-p05', panels=['validation2', 'mixtures', 'apl16']),
                                           dict(arm='fitted-dep0.03-p05', panels=['validation2', 'mixtures', 'apl16']),
                                           dict(arm='fitted-dep0.01', panels=['validation2']),
                                           dict(arm='fitted-dep0.03', panels=['validation2'])]))


def test_variant_names_and_sources():
    n = M.variant_name('fitted-dep0.01-p05')
    assert n == 'E177:fitted-dep0.01-p05@record' and M.parse_variant_name(n) == 'fitted-dep0.01-p05'
    with pytest.raises(ValueError):
        M.parse_variant_name('E175:fitted@record')
    assert M.dirs_of('calyx1000-dep0.03', 'megamat') == P.read_dirs()
    assert M.ref_names('half') == {'family': 'family', 'calyx1000': 'F_inhadd1000', 'fitted': 'A1'}
    assert M.ref_names('flies')['fitted'] == 'E177:fitted@record'
