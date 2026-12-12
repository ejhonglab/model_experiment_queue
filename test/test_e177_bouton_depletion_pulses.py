"""Tests of experiments/E177_bouton_depletion_pulses.py (E177, the depletion at the PN boutons under the weaker
normalization, at both pulses) on planted values: the arms' specs, names and kwargs, the parts' reads (64, 88, 32; part
D at most 112) and their sources, a read's claim and its pulse, step 0 on planted tables (the probe within 0.001), the
lock (its draft, its sha256, the committed file read and its sha256 recorded), the identities' record, the classes on
planted tables with the gate at each pulse apart, the time course, part D's rule and the outcomes; and what the
rulings added (notes/E177_rulings.md, 'The edits'): part B's eight reads of the calyx at 1000 on the APL16 input at
0.5 s, 'free' at 0.5 s on them with E102's beside, the own change, the letter, the time course's sign, the share kept,
the pre-odor output and the pool's gap, the hold's factors, the price and the guard's spreads of record, and the score
end to end. No model is built or run."""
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
    assert counts == {'A': 64, 'B': 88, 'C': 32} == M.PART_COUNTS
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
    # the rulings' eight reads (point half_calyx_apl16): the calyx at 1000 with the depletion off on the APL16 input at
    # 0.5 s, last in each wiring group, T first, E177's own, no kwargs
    assert M.BASE_TWIN_HALF == 'calyx1000-p05'
    tw = [(s, pt) for s, pt in M.planned_reads('B') if pt.arm == M.BASE_TWIN_HALF]
    assert len(tw) == 8 and {pt.panel for _, pt in tw} == {'apl16'} and {pt.wiring for _, pt in tw} == set(W8)
    assert all(s.pulse == 0.5 and s.kwargs() == {} and not s.steady and s.base == 'calyx1000' for s, _ in tw)
    assert all(M.source_of(pt.arm, pt.panel) == 'E177' for _, pt in tw)
    assert [pt.wiring for _, pt in tw] == list(T4) + list(S4)
    pts = M.planned_reads('B')
    assert [pt.arm for _, pt in pts[40:44]] == [M.BASE_TWIN_HALF] * 4 and pts[-1][1].arm == M.BASE_TWIN_HALF
    assert M.twin_kws(tw[0][0]) == dict(pulse=0.5, windows={'onset': (0.0, 0.5)}, record={})
    # part I's arm
    assert M.make_spec('calyx1000', pulse=0.5) == tw[0][0]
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
                reads=dict(A=dict(n_reads=64), B=dict(n_reads=88), C=dict(n_reads=32), D=dict(max_reads=112)),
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
                   dict(reads=dict(lock['reads'], B=dict(n_reads=80))), dict(probe=dict(lock['probe'], tol=0.01)),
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
    assert lock['reads']['A']['n_reads'] == 64 and lock['reads']['B']['n_reads'] == 88
    assert lock['reads']['C']['n_reads'] == 32 and lock['reads']['D']['max_reads'] == 112
    # the rulings' edit 1: part B's last group, and the 0.5 s reference of the calyx at 1000
    assert lock['reads']['B']['groups'][-1] == dict(arm=M.BASE_TWIN_HALF, panels=['apl16'])
    assert M.BASE_TWIN_HALF in lock['references']['half']['calyx1000'] and "E102's" in \
        lock['references']['half']['calyx1000']
    assert [p['id'] for p in lock['open_points']] == [p['id'] for p in M.OPEN_POINTS]


def test_require_lock_refuses_the_committed_draft(monkeypatch):
    """The committed copy, while a draft, is refused (the lock's record is made after hal's fix to E136's
    _append_row)."""
    from kcq import stage_readings as R
    if not M.LOCK_COPY.exists() or not json.loads(M.LOCK_COPY.read_text()).get('draft'):
        pytest.skip('no draft committed')
    with pytest.raises(PermissionError):
        M.require_lock()
    monkeypatch.setattr(R, '_committed', lambda p: True)
    with pytest.raises(PermissionError, match='draft'):
        M.require_lock()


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
    # the rulings' sign in words: the slowed arm's error the higher, further from the flies
    assert r['signs'] == {'stage': 'further', 'apl16_on': None} and r['sign'] == 'further'
    assert r['g_text'] == M.G_TEXT['further'] and 'as olfsysm starts the pool' in r['g_text']
    # without the APL-off spread, its count is not read; it changes nothing of the class
    assert r['apl16_off']['status'] == P.NOT_READ
    # under the bar on every wiring, the APL16 somata with APL on down by 0.06 on 7 of 8 (spread 0.0547)
    sp = _panels()
    sp[M.APL16_ON] = {w: (0.94 if w != 'real' else 1.0) for w in W8}
    r = M.carries(_vals([1.02] * 4, [1.02] * 4), twin, sp, tp, 0.030, 0.0547, W8)
    assert r['carries'] and not r['stage']['moves'] and r['apl16_on']['n_down'] == 7 and r['near_tie'] == []
    assert r['signs'] == {'stage': None, 'apl16_on': 'nearer'} and r['sign'] == 'nearer'
    assert r['g_text'] == M.G_TEXT['nearer'] == 'nearer the flies with the slower recovery, as olfsysm starts the pool'
    # the APL16 somata with APL off counted beside by their spread: up by 0.2 on 6 of 8 (spread 0.123)
    sp[M.APL16_OFF] = {w: (1.2 if w not in ('real', 'P1') else 1.0) for w in W8}
    r2 = M.carries(_vals([1.02] * 4, [1.02] * 4), twin, sp, tp, 0.030, 0.0547, W8, apl_off_spread=0.123)
    assert r2['apl16_off']['status'] == 'read' and r2['apl16_off']['n_up'] == 6 and r2['apl16_off']['moves']
    assert r2['apl16_off']['sign_word'] == 'further'
    assert {k: r2[k] for k in ('carries', 'sign', 'near_tie')} == {k: r[k] for k in ('carries', 'sign', 'near_tie')}
    # both readings move with opposite signs: mixed
    sl = _vals([1.04] * 4, [1.04, 1.04, 1.0, 1.0])
    r = M.carries(sl, twin, sp, tp, 0.030, 0.0547, W8)
    assert r['signs'] == {'stage': 'further', 'apl16_on': 'nearer'} and r['sign'] == 'mixed'
    # neither: 5 of 8; (g) not given, both readings read
    sl = _vals([1.04] * 4, [1.04, 1.0, 1.0, 1.0])
    r = M.carries(sl, twin, _panels(), tp, 0.030, 0.0547, W8)
    assert r['carries'] is False and r['near_tie'] == ['stage']
    assert r['sign'] is None and r['g_text'] == 'not at the two recoveries read'
    assert M.carries(None, twin, _panels(), tp, 0.03, 0.05, W8)['status'] == P.NOT_READ
    assert M.carries(sl, twin, {}, tp, 0.03, 0.05, W8)['status'] == P.NOT_READ
    assert 'g_text' not in M.carries(sl, twin, {}, tp, 0.03, 0.05, W8)


def test_kept_share():
    base, twin = {w: 1.0 for w in T4}, {w: 0.9 for w in T4}
    assert M.kept_share({w: 0.95 for w in T4}, twin, base, 0.030, T4) == pytest.approx(0.5)
    assert M.kept_share({w: 0.88 for w in T4}, twin, base, 0.030, T4) == pytest.approx(1.2)
    # the twin's own change inside the threshold (the bar, or the spread): None
    assert M.kept_share({w: 0.95 for w in T4}, {w: 0.98 for w in T4}, base, 0.030, T4) is None
    assert M.kept_share({w: 0.95 for w in T4}, {w: 0.975 for w in T4}, base, 0.030, T4) is None
    assert M.kept_share({w: 0.95 for w in T4}, twin, base, 0.0547, T4) == pytest.approx(0.5)
    assert M.kept_share({w: 0.95 for w in T4}, twin, base, 0.11, T4) is None
    # on T's mean, a wiring missing: None
    assert M.kept_share({w: 0.95 for w in T4[:3]}, twin, base, 0.030, T4) is None


def _out(rate, p, tau):
    """A bouton's steady output at rate `rate` (Hz): r / (1 + p tau r)."""
    return rate / (1.0 + p * tau * rate)


def test_pool_gap_between_the_twins():
    """Outputs planted from rates of 9.16 Hz (APL off) and 6.96 Hz (APL on), the lock's open point: the slowed arm
    starts the odor about 0.005 (steady state 0.01) and 0.012 (0.03) of the pool under its twin."""
    diffs = {}
    for steady in ('dep0.01', 'dep0.03'):
        sp, tw = M.make_spec('calyx1000', steady, True), M.make_spec('calyx1000', steady)
        assert sp.ves_p * sp.tau_r == pytest.approx(tw.ves_p * tw.tau_r)
        o_off, o_on = _out(9.16, tw.ves_p, tw.tau_r), _out(6.96, tw.ves_p, tw.tau_r)
        a = M.pool_gap(sp.ves_p, sp.tau_r, o_off, o_on)
        b = M.pool_gap(tw.ves_p, tw.tau_r, o_off, o_on)
        assert a['rate_on'] == pytest.approx(6.96) and b['rate_on'] == pytest.approx(6.96)
        assert a['gap_start'] == pytest.approx(b['gap_start'])
        # about 84 % of the gap left at the onset at a recovery of 3 s, about 57 % at 1 s
        assert 0.80 < a['share_left'] < 0.86 and 0.53 < b['share_left'] < 0.60
        diffs[steady] = a['gap_onset'] - b['gap_onset']
        # the gap at -0.5 s: about 2 % of the pool at 0.01, about 4 to 5 % at 0.03
        assert {'dep0.01': (0.015, 0.025), 'dep0.03': (0.035, 0.05)}[steady][0] < b['gap_start'] \
            < {'dep0.01': (0.015, 0.025), 'dep0.03': (0.035, 0.05)}[steady][1]
    assert diffs['dep0.01'] == pytest.approx(0.005, abs=0.0006)
    assert diffs['dep0.03'] == pytest.approx(0.012, abs=0.0006)
    # through the pre-odor rows: per wiring and on T's mean outputs
    rows = []
    for steady in ('dep0.01', 'dep0.03'):
        for arm in (f'calyx1000-{steady}', f'calyx1000-{steady}-r3'):
            s = M.parse_spec(arm)
            for w in W8:
                for c, r in (('off', 9.16), ('on', 6.96)):
                    rows.append(dict(arm=arm, panel='megamat', wiring=w, condition=c, pre_025=_out(r, s.ves_p, s.tau_r),
                                     pre_05=_out(r, s.ves_p, s.tau_r)))
    pre = pd.DataFrame(rows)
    for steady in ('dep0.01', 'dep0.03'):
        sl, tw = M.parse_spec(f'calyx1000-{steady}-r3'), M.parse_spec(f'calyx1000-{steady}')
        a, b = M.pool_gap_record(sl, pre, T4), M.pool_gap_record(tw, pre, T4)
        assert a['status'] == 'read' and set(a['panels']['megamat']['wirings']) == set(W8)
        g = M.pool_gap_twins(a, b)['panels']['megamat']
        assert g['difference'] == pytest.approx(diffs[steady]) and g['own'] > g['twin']
    # no depletion; no rows
    assert M.pool_gap_record(M.parse_spec('calyx1000'), pre, T4)['status'] == M.NOT_APPLICABLE
    assert M.pool_gap_record(M.parse_spec('fitted-dep0.01'), pre, T4)['status'] == P.NOT_READ


class _Run:
    """A planted saved run with the boutons' pre-odor windows (as kcq.stage_readings loads them, the settled level in
    place: 'bouton_pre' over -0.25 to 0 s, 'bouton_pre_e90' over -0.5 to 0 s)."""

    def __init__(self, off_05, off_025, on_05, on_025, settled=True):
        def fr(v):
            return pd.DataFrame(np.full((3, 2), float(v)), columns=['eb', 'IaA'])
        self.settled = settled
        if settled:
            self.conditions = {'on': dict(bouton_pre_e90=fr(on_05), bouton_pre=fr(on_025)),
                               'off': dict(bouton_pre_e90=fr(off_05), bouton_pre=fr(off_025))}
        else:
            self.conditions = {'on': dict(bouton_pre=fr(on_05), bouton_pre_settled=fr(on_025)),
                               'off': dict(bouton_pre=fr(off_05), bouton_pre_settled=fr(off_025))}


def test_pre_odor_rows_on_a_planted_run():
    runs = {('E177:calyx1000-dep0.03@record', 'megamat', 'P3'): _Run(8.0, 7.5, 6.0, 5.5),
            ('F_inhadd1000', 'megamat', 'P3'): _Run(9.0, 8.5, 7.0, 6.5, settled=False),
            ('F_inhadd1000', 'apl16', 'P3'): type('E102', (), dict(conditions={'on': {}, 'off': {}}, settled=True))()}

    def load(n, p, w):
        return runs.get((n, p, w))
    rows = M.pre_odor_rows({'calyx1000-dep0.03': 'E177:calyx1000-dep0.03@record', 'F_inhadd1000': 'F_inhadd1000'},
                           load, 'flies', wirings=('P3', 'P4'))
    df = pd.DataFrame(rows).set_index(['arm', 'panel', 'condition'])
    assert len(df) == 4 and set(df.wiring) == {'P3'} and set(df.pulse) == {'flies'}
    assert df.loc[('calyx1000-dep0.03', 'megamat', 'off'), 'pre_05'] == 8.0
    assert df.loc[('calyx1000-dep0.03', 'megamat', 'on'), 'pre_025'] == 5.5
    # loaded without the settled level in place: the same two windows
    assert df.loc[('F_inhadd1000', 'megamat', 'on'), 'pre_05'] == 7.0
    assert df.loc[('F_inhadd1000', 'megamat', 'on'), 'pre_025'] == 6.5
    assert df.loc[('F_inhadd1000', 'megamat', 'on'), 'n_boutons_pre_05'] == 3
    # E102's somata-only run gives no row
    assert ('F_inhadd1000', 'apl16', 'on') not in df.index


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


def test_own_change_readings():
    from experiments import E136_stage_population_fit as F
    base = _panels(1.0)
    arm = _panels(1.0)
    arm[('validation2', 'validation2', 'on')] = {w: 0.9 for w in W8}                  # under by 0.1: nearer
    arm[('mixtures', 'cmix', 'on')] = {w: (1.1 if w != 'real' else 0.99) for w in W8}  # above by 0.1 on T: further
    arm[('apl16', 'apl16', 'on')] = {w: (1.01 if w in T4 else 0.99) for w in W8}       # within
    del arm[('apl16', 'apl16', 'off')]                                                 # not read
    oc = M.own_change(F, arm, base, _spreads(0.02, panel=0.05), T4)
    assert set(oc) == {'/'.join(k) for k in F.HOLDS_PANELS}
    assert oc['validation2/validation2/on']['reading'] == 'nearer' and oc['validation2/validation2/on']['n_under'] == 8
    assert oc['mixtures/cmix/on']['reading'] == 'further' and oc['mixtures/cmix/on']['n_under'] == 1
    assert oc['apl16/apl16/on']['reading'] == 'within' and oc['apl16/apl16/on']['n_under'] == 4
    assert oc['apl16/apl16/off']['status'] == P.NOT_READ and oc['apl16/apl16/off']['reading'] == P.NOT_READ
    assert oc['validation2/validation2/on']['change'] == pytest.approx(-0.1)
    # a panel read on fewer than the eight wirings is not read
    short = {('validation2', 'validation2', 'on'): {w: 0.9 for w in T4}}
    assert M.own_change(F, short, base, _spreads(0.02), T4, keys=[('validation2', 'validation2', 'on')])[
        'validation2/validation2/on']['status'] == P.NOT_READ


def test_free_at_half_and_the_own_change_on_the_twin():
    """At 0.5 s at the calyx at 1000 'free' reads its bands against BASE_TWIN_HALF's flags and 'free_e102' E102's,
    with the near-tie; 'not read' before the twin's eight reads; E102's flags on a failed hold among them. The own
    change's APL16 keys read the twin, E102's beside."""
    from experiments import E136_stage_population_fit as F
    a, tw = 'calyx1000-dep0.03-p05', M.BASE_TWIN_HALF
    fam, cal, arm = _vals([1.05] * 4), _vals([0.956] * 4), _vals([0.95] * 4)
    pv_arm, pv_twin, pv_e102 = _panels(1.0), {k: v for k, v in _panels(1.0).items() if k[0] == 'apl16'}, _panels(1.0)
    pv_e102[M.APL16_ON] = {w: 1.2 for w in W8}
    tn, e102 = M.variant_name(tw), 'F_inhadd1000'
    flags = {'family': {w: '' for w in W8}, e102: dict({w: '' for w in W8}, P3='rate_on'),
             tn: {w: '' for w in W8}, M.variant_name(a): dict({w: '' for w in W8}, P3='rate_on')}
    S = _S('half', [a, tw], {'family': fam, 'calyx1000': cal, a: arm},
           pv={'family': _panels(1.0), 'calyx1000': pv_e102, a: pv_arm, tw: pv_twin}, flags=flags)
    assert S['mega'].get(tn) is None
    have = set(M._tags((a, 'megamat', W8), (a, 'apl16', W8), (tw, 'apl16', W8)))
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have, set(), 79, None, pd.DataFrame(), pd.DataFrame())
    # E139's class reads the family, which keeps the band on P3: no class (an improvement outside a band)
    assert rec['status'] == 'read' and rec['e139']['cls'] == 'no class' and rec['e139']['improves']
    # the arm leaves on P3 a band the twin keeps: not free; E102's flags have it too: free there; a near-tie
    assert rec['free']['status'] == 'read' and rec['free']['bands_base'] == tn and rec['free']['leaves_band'] == ['P3']
    assert rec['free']['free'] is False and rec['free_e102']['free'] is True and rec['free']['near_tie'] is True
    assert rec['free']['base_name'] == e102 and rec['free_e102']['base_name'] == e102
    # the own change: the APL16 keys against the twin (within), E102's beside (nearer: E102's is higher)
    assert rec['own_change']['apl16/apl16/on']['reading'] == 'within'
    assert rec['own_change_e102']['apl16/apl16/on']['reading'] == 'nearer'
    assert set(rec['own_change_e102']) == {'apl16/apl16/on', 'apl16/apl16/off'}
    assert rec['own_change']['validation2/validation2/on']['reading'] == 'within'
    assert rec['own_change_base'] == dict(base=e102, apl16=tn)
    # before the twin's eight reads: not read, naming them
    miss = M.P.read_tag(P.ReadPt(tw, 'apl16', 'M3'))
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have - {miss}, set(), 79, None, pd.DataFrame(), pd.DataFrame())
    assert rec['free']['status'] == P.NOT_READ and rec['free']['reads'] == [miss] and rec['free']['near_tie'] is False
    assert rec['free_e102']['status'] == 'read'
    # a failed hold among the twin's: E102's flags, named as two read paths
    bad = M.P.read_tag(P.ReadPt(tw, 'apl16', 'P4'))
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have, {bad}, 79, None, pd.DataFrame(), pd.DataFrame())
    assert rec['status'] == 'read' and rec['free']['free'] is True and 'two read paths' in rec['free']['bands_fallback']
    assert rec['free']['twin_failed_holds'] == [bad] and rec['free']['near_tie'] is False
    # at the flies' pulse the calyx's arms read 'free' against E175's base as before, and the own change likewise
    b = 'calyx1000-dep0.03'
    S2 = _S('flies', [b], {'family': fam, 'calyx1000': cal, b: arm}, pv={'calyx1000': _panels(1.0), b: _panels(0.9)})
    rec = M.arm_record(F, M.parse_spec(b), STAGES, S2, set(M._tags((b, 'megamat', W8))), set(), 79, None,
                       pd.DataFrame(), pd.DataFrame())
    assert 'free_e102' not in rec and 'own_change_e102' not in rec and rec['free']['base_name'] == 'E177:calyx1000@record'
    assert {v['reading'] for v in rec['own_change'].values()} == {'nearer'}
    # the own change is recorded whatever the arm's status
    rec = M.arm_record(F, M.parse_spec(b), STAGES, S2, set(), set(), 79, None, pd.DataFrame(), pd.DataFrame())
    assert rec['status'] == P.NOT_READ and rec['own_change']['mixtures/cmix/on']['reading'] == 'nearer'


def test_half_class_with_the_recomputed_spreads():
    """At 0.5 s E139's class is read again with the recomputed spreads; a class that differs is a near-tie."""
    from experiments import E136_stage_population_fit as F
    a = 'calyx1000-dep0.01-p05'
    S = _S('half', [a], {'family': _vals([1.0] * 4), 'calyx1000': _vals([0.98] * 4), a: _vals([0.975] * 4)},
           pv={'family': _panels(1.0), a: _panels(1.0)})
    have = set(M._tags((a, 'megamat', W8)))
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have, set(), 79, None, pd.DataFrame(), pd.DataFrame())
    assert 'e139_recomputed_spreads' not in rec and rec['e139']['cls'] == 'holds'
    S['spreads_computed'] = _spreads(0.020)
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have, set(), 79, None, pd.DataFrame(), pd.DataFrame())
    assert rec['e139_recomputed_spreads']['cls'] == 'holds' and rec['e139']['near_tie_spreads'] is False
    S['spreads_computed'] = _spreads(0.030)
    rec = M.arm_record(F, M.parse_spec(a), STAGES, S, have, set(), 79, None, pd.DataFrame(), pd.DataFrame())
    assert rec['e139']['cls'] == 'holds' and rec['e139_recomputed_spreads']['cls'] == 'does not improve'
    assert rec['e139']['near_tie_spreads'] is True


def test_base_paths():
    from experiments import E136_stage_population_fit as F
    tw = M.BASE_TWIN_HALF
    pv_e102 = _panels(1.0)
    pv_e102[M.APL16_ON] = {w: 1.2 for w in W8}
    S = _S('half', [tw], {}, pv={'calyx1000': pv_e102, tw: _panels(1.0)},
           flags={M.variant_name(tw): {w: '' for w in W8}, 'F_inhadd1000': dict({w: '' for w in W8}, P3='rate_on')})
    bp = M.base_paths(F, S, T4)
    on, off = bp['readings']['apl16/apl16/on'], bp['readings']['apl16/apl16/off']
    assert on['this_path'] == 1.0 and on['e102'] == pytest.approx(1.2) and on['compare']['change'] == pytest.approx(-0.2)
    assert on['compare']['improves'] and off['compare']['change'] == pytest.approx(0.0)
    assert bp['flags_e102']['P3'] == 'rate_on' and bp['flags_this_path']['P3'] == ''
    assert bp['this_path'] == 'E177:calyx1000-p05@record' and bp['e102'] == 'F_inhadd1000'


def test_hold_beside_on_planted_rows():
    def row(arm, panel, wiring, thr, apl):
        return dict(tag=P.read_tag(P.ReadPt(arm, panel, wiring)), arm=arm, panel=panel, wiring=wiring, thr_factor=thr,
                    apl_factor=apl)
    reads = pd.DataFrame([row('calyx1000', 'megamat', 'P3', 1.0, 1.0), row('calyx1000-dep0.03', 'megamat', 'P3', 0.36, 2.2),
                          row('calyx1000-dep0.03-r3', 'megamat', 'P3', 0.5, 2.0),
                          row('calyx1000-dep0.01-p05', 'megamat', 'P3', 0.8, 1.1),
                          row('calyx1000-dep0.01-p05', 'apl16', 'P3', 0.9, 1.3),
                          row(M.BASE_TWIN_HALF, 'apl16', 'P3', 1.8, 0.65),
                          row('fitted-dep0.01-p05', 'megamat', 'P3', 0.7, 1.5),
                          row('fitted-dep0.01-p05', 'megamat', 'real', 0.7, 1.5)])
    e139 = pd.DataFrame([dict(variant='F_inhadd1000', arm='A1', panel='megamat', wiring='P3', thr_factor=2.0,
                              apl_factor=0.9)])
    e136 = pd.DataFrame([dict(arm='A1', panel='megamat', wiring='P3', thr_factor=1.4, apl_factor=1.0),
                         dict(arm='A0', panel='megamat', wiring='real', thr_factor=9.0, apl_factor=9.0)])
    bases = M.half_base_tables(e139, e136)
    h = M.hold_beside(reads, ['calyx1000-dep0.03', 'calyx1000-dep0.03-r3', 'calyx1000-dep0.01-p05',
                              'fitted-dep0.01-p05', 'fitted-dep0.03-p05'], bases,
                      twin_half=reads[reads.arm == M.BASE_TWIN_HALF]).set_index(['arm', 'panel', 'wiring'])
    r = h.loc[('calyx1000-dep0.03', 'megamat', 'P3')]
    assert r.thr_ratio == pytest.approx(0.36) and r.apl_ratio == pytest.approx(2.2) and r.pulse == 'flies'
    assert r.base_source == "E175's reads of calyx1000"
    r = h.loc[('calyx1000-dep0.03-r3', 'megamat', 'P3')]
    assert r.twin == 'calyx1000-dep0.03' and r.thr_ratio_twin == pytest.approx(0.5 / 0.36)
    assert r.apl_ratio_twin == pytest.approx(2.0 / 2.2) and r.thr_ratio == pytest.approx(0.5)
    r = h.loc[('calyx1000-dep0.01-p05', 'megamat', 'P3')]
    assert r.base_thr_factor == 2.0 and r.thr_ratio == pytest.approx(0.4) and 'E139' in r.base_source
    assert np.isnan(r.twin_half_thr_factor)
    # the calyx at 1000's APL16 runs at 0.5 s are E102's, not in E139's table: not on hand; the twin's beside
    r = h.loc[('calyx1000-dep0.01-p05', 'apl16', 'P3')]
    assert r.base_source == 'not on hand' and np.isnan(r.thr_ratio)
    assert r.twin_half == M.BASE_TWIN_HALF and r.thr_ratio_twin_half == pytest.approx(0.5)
    r = h.loc[('fitted-dep0.01-p05', 'megamat', 'P3')]
    assert r.base_thr_factor == 1.4 and r.apl_ratio == pytest.approx(1.5) and 'E136' in r.base_source
    # A1's S wirings on megamat are its fit's best evaluation, not reads
    assert h.loc[('fitted-dep0.01-p05', 'megamat', 'real')].base_source == 'not on hand'
    # an arm without reads gives no row
    assert 'fitted-dep0.03-p05' not in set(h.index.get_level_values(0))


def test_price_record_on_planted_parts():
    from experiments import E139_normalization_ladder as E139

    def parts(t_val, s_val=0.10, wirings=W8):
        return {w: {f'{t}_pattern': (t_val if w in T4 else s_val) for t in E139.PRICE_TARGETS} for w in wirings}
    p = {'family': parts(0.10), 'a': parts(0.105), 'b': parts(0.102), 'c': parts(0.2, wirings=W8[:7])}
    r = M.price_record(p, ['family', 'a', 'b', 'c'], 'family')
    assert set(r) == {'a', 'b', 'c'}
    assert r['a']['price'] is True and r['a']['price_value'] == pytest.approx(0.005)
    assert r['b']['price'] is False and r['b']['price_value'] == pytest.approx(0.002)
    assert r['c']['price'] is None and r['c']['missing'] == ['M3']
    assert r['a']['threshold'] == E139.PRICE == 0.003


def test_guard_spreads_from_the_record(tmp_path):
    rec = dict(spreads={'stage': 0.0199}, beside=dict(spreads_all_views={'stage': 0.03, 'kc_soma': 0.05,
                                                                         'apl16/apl16/on': None}))
    p = tmp_path / 'classes.json'
    p.write_text(json.dumps(rec))
    g = M.e139_guard_spreads(p)
    assert g == {'stage': 0.03, 'kc_soma': 0.05}
    assert M.e139_guard_spreads(tmp_path / 'none.json') == {}
    sp, diff = M.spreads_against(g, {'stage': 0.03 + 2e-9, 'kc_soma': 0.05, 'pn_bouton': 0.01})
    assert sp == {'stage': 0.03, 'kc_soma': 0.05, 'pn_bouton': 0.01} and diff == pytest.approx(2e-9)
    assert diff > M.SPREAD_POST_TOL
    sp, diff = M.spreads_against(g, {'pn_bouton': 0.01})
    assert diff is None and sp['pn_bouton'] == 0.01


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
    # under (b), each arm's panels not yet read (the rulings' point letter_complete)
    assert r['panels_missing'] == {'calyx1000-dep0.01': []}
    flies2b = dict(flies2, **{'calyx1000-dep0.01': dict(_rec('megamat only', panel_worse=['apl16/apl16/on']),
                                                         e139=dict(_rec('megamat only')['e139'],
                                                                   panel_worse=['apl16/apl16/on'],
                                                                   panel_missing=['mixtures/cmix/on']))})
    assert M.first_letter(True, flies2b)['panels_missing'] == {'calyx1000-dep0.01': ['mixtures/cmix/on']}
    flies3 = {k: _rec('does not improve') for k in flies}
    assert M.first_letter(True, flies3) == dict(letter='c', complete=True, outside_band=[])
    # an arm that improves with its held-out panels not all read: the letter waits (part D)
    flies4 = dict(flies3, **{'fitted-dep0.01': _rec('improves (held-out panels not all read)')})
    assert M.first_letter(True, flies4) == dict(letter=None, complete=False, waits=['fitted-dep0.01'])
    flies5 = dict(flies3, **{'fitted-dep0.01': dict(status=P.NOT_READ)})
    assert M.first_letter(True, flies5)['letter'] is None
    # improves with its hold met and no class (a band left the family keeps): (c), outside a band (letter_complete)
    flies6 = dict(flies3, **{'fitted-dep0.01': _rec('no class', improves=True)})
    r = M.first_letter(True, flies6)
    assert r['letter'] == 'c' and r['complete'] and r['outside_band'] == ['fitted-dep0.01']
    assert r['text'] == '(c), with fitted-dep0.01 under the family outside a band'
    # ... unless another arm holds or is megamat only
    assert M.first_letter(True, dict(flies6, **{'calyx1000-dep0.03': _rec('holds')}))['letter'] == 'a'
    assert M.first_letter(True, dict(flies6, **{'calyx1000-dep0.03': _rec('megamat only')}))['letter'] == 'b'
    # 'no class' without an improvement is no arm that improves: (c), none outside a band
    assert M.first_letter(True, dict(flies3, **{'fitted-dep0.01': _rec('no class', improves=False)}))[
        'outside_band'] == []
    # release probability 0.02 never makes the letter wait (letter_arms): unread, (a) stands
    fx = dict(flies, **{'calyx1000-dep0.02': dict(status=P.NOT_READ)})
    r = M.first_letter(True, fx)
    assert r['letter'] == 'a' and r['complete'] and r['arms'] == ['calyx1000-dep0.03']
    # once read and holding, it is listed with (a)'s arms; it gives no letter by itself
    fx = dict(flies, **{'calyx1000-dep0.02': _rec('holds')})
    assert M.first_letter(True, fx)['arms'] == ['calyx1000-dep0.03', 'calyx1000-dep0.02']
    assert M.first_letter(True, dict(flies3, **{'calyx1000-dep0.02': _rec('holds')}))['letter'] == 'c'
    assert M.first_letter(True, dict(flies3, **{'calyx1000-dep0.02': _rec('improves (held-out panels not all '
                                                                          'read)')}))['letter'] == 'c'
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
    assert b['d_fitted'] == []
    # (d) reads the arms at the calyx at 1000 (letter_arms): a fitted-model arm that holds at 0.5 s is in d_fitted
    half2 = dict(half, **{'fitted-dep0.03-p05': _rec('holds'), 'calyx1000-dep0.03-p05': _rec('megamat only')})
    b = M.outcome_letters(True, flies7, half2, slowed)['beside']
    assert b['d'] == ['calyx1000-dep0.01-p05'] and b['d_fitted'] == ['fitted-dep0.03-p05']
    assert b['d_fitted_text'] == "keeps the fitted model's hold at the half-second pulse"
    b = M.outcome_letters(True, flies7, {'fitted-dep0.01-p05': _rec('holds')}, slowed)['beside']
    assert b['d'] == [] and b['d_fitted'] == ['fitted-dep0.01-p05']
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


# the rulings record's points (notes/E177_rulings_draft.md, section 2; planned by a Fable subagent, claude-fable-5-2,
# spawned from viki 2026-12-12 04:46)
RULED_POINTS = ('pool_settling', 'slowed_release_probability', 'half_pulse_readings', 'half_calyx_apl16',
                'flies_only_classes', 'stands_in_arms', 'letter_arms', 'letter_complete', 'part_d_improves',
                'part_d_count', 'time_course_reading', 'failed_holds', 'spreads_half', 'step0_guard')


def test_check_rulings_accepts_the_records_content():
    """The rulings record's content, with a planted sha256 of the lock, rules on the lock's 14 open points exactly."""
    assert len(RULED_POINTS) == 14 and set(RULED_POINTS) == {p['id'] for p in M.OPEN_POINTS}
    lock = dict(sha256='f' * 64)
    rec = dict(experiment=M.EXPERIMENT, record="the planner's rulings on the lock's open points (not the lock)",
               planner='a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-12 04:46',
               points={k: 'ruled' for k in RULED_POINTS}, departures=dict(own_change='added'),
               notes=['notes/E177_rulings.md'], lock_sha256='f' * 64)
    M.check_rulings(rec, lock)
    with pytest.raises(PermissionError):
        M.check_rulings(dict(rec, lock_sha256='<LOCK_SHA256>'), lock)
    with pytest.raises(PermissionError):
        M.check_rulings(dict(rec, points={k: 'x' for k in RULED_POINTS[:-1]}), lock)


class _PlantedE136:
    """E136's module with its score functions planted (classify, compare, megamat_values, panel_values, realism_of and
    the rest are E136's)."""

    def __init__(self, values, panels, flags):
        from experiments import E136_stage_population_fit as F
        self._real, self._values, self._panels, self._flags = F, values, panels, flags
        self.asked = []

    def __getattr__(self, k):
        return getattr(self._real, k)

    def require_gate(self):
        return {}

    def register_variant(self, name, loader):
        pass

    def score_megamat(self, name, stages, half='held', wirings=None, perms=False, claw_after=False, views='measure'):
        self.asked.append(name)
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
        return pd.DataFrame([dict(arm=arm, input=i, panel=p, condition=c, wiring=w, error=1.0 + 0.01 * n)
                             for i, p, c in self._panels(arm) for n, w in enumerate(W8)])

    def apl16_rows(self, arm):
        fl = self._flags(arm)
        if fl is None:
            return pd.DataFrame()
        return pd.DataFrame([dict(arm=arm, wiring=w, realism_flag=fl.get(w, ''), max_count_on=30.0,
                                  max_count_off=60.0) for w in W8])

    def load_read(self, pt, claw_after=False):
        return None

    def megamat_runs(self, arm, wirings, half='held', claw_after=False):
        return None

    def stage_without_odor(self, *a, **k):
        return None


def _planted_reads(parts='ABC'):
    rows = []
    for part in parts:
        for s, pt in M.planned_reads(part):
            rows.append(dict(tag=P.read_tag(pt), arm=s.name, panel=pt.panel, wiring=pt.wiring, rate_on=0.1,
                             rate_off=0.2, frac_on_target=0.1, frac_off_target=0.2, at_bound_thr=False,
                             at_bound_apl=False, thr_factor=0.5, apl_factor=2.0, late_share_off=0.2,
                             max_count_off=60, code_digest='d'))
    return pd.DataFrame(rows)


def _planted_e175_reads():
    rows = []
    for a, panels in (('family', M.PANELS), ('calyx1000', M.PANELS), ('fitted', M.PANELS),
                      ('calyx1000-dep0.01', ('megamat', 'apl16')), ('calyx1000-dep0.03', ('megamat', 'apl16'))):
        for p in panels:
            for w in W8:
                rows.append(dict(tag=P.read_tag(P.ReadPt(a, p, w)), arm=a, panel=p, wiring=w, rate_on=0.1,
                                 rate_off=0.2, frac_on_target=0.1, frac_off_target=0.2, at_bound_thr=False,
                                 at_bound_apl=False, thr_factor=1.0 if '-' not in a else 0.4, apl_factor=1.0,
                                 late_share_off=0.4, max_count_off=200))
    return pd.DataFrame(rows)


def test_the_score_end_to_end_on_planted_values(monkeypatch, tmp_path):
    import contextlib
    from experiments import E136_stage_population_fit as F
    from experiments import E174_pn_gain_ladder as E174
    from kcq import stage_readings as R
    at = {'flies': {'family': 1.19, 'calyx1000': 1.02, 'fitted': 1.0, 'calyx1000-dep0.01': 1.0,
                    'calyx1000-dep0.03': 1.0, 'fitted-dep0.01': 0.98, 'fitted-dep0.03': 0.98,
                    'calyx1000-dep0.01-r3': 1.0, 'calyx1000-dep0.03-r3': 1.0},
          'half': {'family': 1.05, 'F_inhadd1000': 0.956, 'A1': 0.934, 'calyx1000-dep0.01-p05': 0.95,
                   'calyx1000-dep0.03-p05': 0.95, 'fitted-dep0.01-p05': 0.93, 'fitted-dep0.03-p05': 0.93}}
    all_keys, a16 = list(F.SCORED_PANELS), [k for k in F.SCORED_PANELS if k[0] == 'apl16']

    def arm_of(name):
        return M.parse_variant_name(name) if name.startswith('E177:') else name

    def values(name):
        a = arm_of(name)
        assert a != M.BASE_TWIN_HALF, "BASE_TWIN_HALF's megamat values are not read (E139's read at 0.5 s)"
        v = at['half'].get(a) if (a.endswith('-p05') or not name.startswith('E177:')) else at['flies'].get(a)
        if v is None:
            return None
        return {w: dict(stage=v + 0.001 * i, downstream=v, **{s: 1.0 for s in STAGES}) for i, w in enumerate(W8)}

    def panels(name):
        a = arm_of(name)
        if a in ('family', 'calyx1000', 'fitted', 'F_inhadd1000', 'A1') or a.startswith('calyx1000-dep'):
            return a16 if a.endswith('-r3') else all_keys
        if a == M.BASE_TWIN_HALF or a in ('fitted-dep0.01', 'fitted-dep0.03'):
            return a16
        return []

    def flags(name):
        """Every name with APL16 reads is inside every band, but E102's runs of the calyx at 1000 leave one on P3."""
        if arm_of(name) == 'F_inhadd1000':
            return dict(P3='rate_on')
        return {} if set(a16) <= set(panels(name)) else None

    fake = _PlantedE136(values, panels, flags)

    @contextlib.contextmanager
    def e136():
        yield fake

    lock = dict(sha256='L', classes=dict(bound_level=79))
    logs = []
    for k, v in (('out_dir', lambda: tmp_path), ('require_lock', lambda **kw: lock),
                 ('reads_table', lambda root=None: _planted_reads()), ('stages_read', lambda F: STAGES),
                 ('require_identity_of_reads', lambda lock, r: dict(exact=True, n_reads=len(r), digests={'d': {}})),
                 ('fall_rows', lambda F, arms, log=print: pd.DataFrame()), ('part_d_gate', lambda: {}),
                 ('e139_spreads', lambda: _spreads(0.020)),
                 ('e139_guard_spreads', lambda path=None: dict(_spreads(0.020), stage=0.025)),
                 ('base_reads_tables', lambda F: (
                     pd.DataFrame([dict(variant='F_inhadd1000', panel='megamat', wiring=w, thr_factor=2.0,
                                        apl_factor=0.9) for w in W8]),
                     pd.DataFrame([dict(arm='A1', panel='megamat', wiring=w, thr_factor=1.4, apl_factor=1.0)
                                   for w in T4])))):
        monkeypatch.setattr(M, k, v)
    # the score refuses without the rulings' record
    monkeypatch.setattr(M, 'RULINGS_COPY', tmp_path / 'E177_rulings.json')
    with pytest.raises(PermissionError, match='rulings'):
        M.part_score(log=logs.append)
    monkeypatch.setattr(M, 'require_rulings', lambda lock, copy=None, shared=None: dict(sha256='R177'))
    monkeypatch.setattr(P, 'e136', e136)
    monkeypatch.setattr(P, 'require_lock', lambda **kw: dict(sha256='L175'))
    monkeypatch.setattr(P, 'reads_table', lambda root=None: _planted_e175_reads())
    monkeypatch.setattr(P, 'e173_fall_intervals', lambda path=None: None)
    monkeypatch.setattr(R, 'require_lock', lambda: dict(sha256='e134'))
    monkeypatch.setattr(E174, 'coresponse_rows', lambda F, names: pd.DataFrame(dict(variant=list(names))))
    out = M.part_score(log=logs.append)
    cl = json.loads((tmp_path / 'classes.json').read_text())
    assert cl['rulings_sha256'] == 'R177' and cl['base_twin_half'] == 'calyx1000-p05' and cl['letter_waits'] == []
    tn = M.variant_name(M.BASE_TWIN_HALF)
    assert tn not in fake.asked and cl['refs']['half']['calyx1000'] == 'F_inhadd1000'
    # the fitted-model arms improve at the flies' pulse with their held-out panels not read: the letter waits for
    # part D, which names their panels at both pulses (80 reads); 0.02 is not read (0.01 holds)
    o = out['outcome']
    assert o['letter'] is None and sorted(o['waits']) == ['fitted-dep0.01', 'fitted-dep0.03']
    assert cl['part_d']['n_reads'] == 80 and cl['part_d']['extra_at'] is None
    # (d) the calyx's arms that hold at 0.5 s; the fitted-model arms improve there without their panels
    assert sorted(o['beside']['d']) == ['calyx1000-dep0.01-p05', 'calyx1000-dep0.03-p05'] and o['beside']['d_fitted'] == []
    h = cl['classes']['half']['calyx1000-dep0.01-p05']
    assert h['e139']['cls'] == 'holds' and h['free']['bands_base'] == tn and h['free']['free'] is True
    assert h['free_e102']['free'] is True and h['free']['near_tie'] is False
    assert h['own_change']['apl16/apl16/on']['reading'] == 'within' and h['own_change_base']['apl16'] == tn
    assert h['e139_recomputed_spreads']['cls'] == 'holds' and h['e139']['near_tie_spreads'] is False
    assert h['price']['price'] is None and h['price_base_twin'] is not None and h['price_base_e102'] is not None
    assert cl['classes']['half']['fitted-dep0.01-p05']['free']['status'] == P.NOT_READ
    # the calyx's arms at the flies' pulses hold; the own change against E175's calyx at 1000
    f = cl['classes']['flies']['calyx1000-dep0.03']
    assert f['e139']['cls'] == 'holds' and f['own_change']['validation2/validation2/on']['reading'] == 'within'
    assert f['stands_in']['stands'] and 'free_e102' not in f
    # the two readings of the calyx at 1000's APL16 somata at 0.5 s, a description
    bp = cl['base_paths']
    assert bp['this_path'] == tn and bp['readings']['apl16/apl16/on']['compare']['change'] == pytest.approx(0.0)
    assert bp['flags_e102']['P3'] == 'rate_on'
    # the time course: the slowed arms equal their twins, (g) not given; nothing kept (the twins' change inside)
    s = cl['slowed']['calyx1000-dep0.01-r3']
    assert s['carries']['status'] == 'read' and s['carries']['carries'] is False
    assert s['carries']['g_text'] == 'not at the two recoveries read' and s['carries']['apl16_off']['status'] == 'read'
    assert 'as olfsysm starts the pool' in s['carries']['pool_settling']
    assert s['kept_share']['stage'] is None and s['kept_share']['apl16_on'] is None
    assert s['pool_gap']['status'] == P.NOT_READ and 'panels' in s['pool_gap_twins']
    assert o['beside']['g'] == [] and o['beside']['g_text']['calyx1000-dep0.01-r3'] == 'not at the two recoveries read'
    # the guard's spreads at 0.5 s from E139's record, the recomputed beside, the difference logged for a post
    assert cl['g_spreads']['half']['stage'] == 0.025 and 'spreads_all_views' in cl['g_spreads_source']['half']
    assert cl['g_spreads_max_abs_diff']['half'] > M.SPREAD_POST_TOL
    assert any("guard's spreads" in str(x) and 'chat.md' in str(x) for x in logs)
    # the hold's factors beside the base's
    hb = pd.read_csv(tmp_path / 'score_holds.csv')
    r = hb[(hb.arm == 'calyx1000-dep0.01') & (hb.panel == 'megamat') & (hb.wiring == 'P3')].iloc[0]
    assert r.thr_ratio == pytest.approx(0.4) and r.base_source == "E175's reads of calyx1000"
    r = hb[(hb.arm == 'calyx1000-dep0.01-p05') & (hb.panel == 'megamat') & (hb.wiring == 'P3')].iloc[0]
    assert r.thr_ratio == pytest.approx(0.25) and 'E139' in r.base_source
    r = hb[(hb.arm == 'calyx1000-dep0.01-p05') & (hb.panel == 'apl16') & (hb.wiring == 'P3')].iloc[0]
    assert r.base_source == 'not on hand' and r.thr_ratio_twin_half == pytest.approx(1.0)
    r = hb[(hb.arm == 'calyx1000-dep0.01-r3') & (hb.panel == 'megamat') & (hb.wiring == 'P3')].iloc[0]
    assert r.thr_ratio_twin == pytest.approx(0.5 / 0.4)
    for fn in ('score_pre_odor.csv', 'score_megamat.csv', 'score_panels.csv', 'score_apl16.csv',
               'provenance_score.json'):
        assert (tmp_path / fn).exists()
    # BASE_TWIN_HALF is out of the co-response and has no megamat rows
    assert tn not in set(pd.read_csv(tmp_path / 'score_coresponse.csv').variant)
    assert tn not in set(pd.read_csv(tmp_path / 'score_megamat.csv')['name'])
    assert set(cl['price']) == {'flies', 'half'}
    # with part D read and the fitted-model arms holding at the flies' pulse: (a)
    gate = M.part_d_rule(cl['classes']['flies'], cl['classes']['half'])
    rd = pd.concat([_planted_reads(), pd.DataFrame([
        dict(tag=P.read_tag(pt), arm=s.name, panel=pt.panel, wiring=pt.wiring, rate_on=0.1, rate_off=0.2,
             frac_on_target=0.1, frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False, thr_factor=0.5,
             apl_factor=2.0, code_digest='d') for s, pt in M.planned_reads('D', gate)])], ignore_index=True)
    monkeypatch.setattr(M, 'reads_table', lambda root=None: rd)
    monkeypatch.setattr(M, 'part_d_gate', lambda: gate)
    panels_before = panels

    def panels2(name):
        a = arm_of(name)
        return all_keys if a.startswith('fitted-dep') else panels_before(name)
    fake._panels = panels2
    out = M.part_score(log=logs.append)
    assert out['outcome']['letter'] == 'a' and sorted(out['outcome']['arms']) == sorted(
        ['calyx1000-dep0.01', 'calyx1000-dep0.03', 'fitted-dep0.01', 'fitted-dep0.03'])
    assert sorted(out['outcome']['beside']['d_fitted']) == ['fitted-dep0.01-p05', 'fitted-dep0.03-p05']
    assert sorted(out['outcome']['beside']['f']) == ['fitted-dep0.01', 'fitted-dep0.03']
