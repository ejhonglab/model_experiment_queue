"""Tests of experiments/E178_additive_term_pulses.py (E178, the antennal lobe's additive term read again at the flies'
pulse) on planted values: the cells, arms and reads, the cells' coordinates against E174's lock, the lock's checks and
refusals, the entry's numbers, step 0's points and the port's saved-run form, part I's comparison and records, the
rulings, a lane's restart exit, and the classes, part P's cells and the letter. No model is built or run."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E175_flies_pulse_stages as P
from experiments import E178_additive_term_pulses as M

W8 = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
T4 = ('P3', 'P4', 'M2', 'M3')
STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
SPREADS_P = dict(stage=0.02, downstream=np.nan, pn_dendrite=0.05, pn_bouton=0.05, kc_claw=0.05, kc_soma=0.05)
D1 = 'a' * 64


# ---------------------------------------------------------------------------
# the cells, the arms and the reads

def test_cells_and_arm_names():
    assert M.CELLS == ('F_a3141_g1', 'F_a10000_g1', 'BK_a3141_g0p36', 'BK_a3141_g1', 'BK_a10000_g0p36',
                       'BK_a10000_g1')
    assert M.parse_cell('BK_a10000_g0p36') == ('BK', 10000.0, 0.36)
    for c in M.CELLS:
        a = M.arm_name(c)
        assert '_' not in a and M.cell_of_arm(a) == c and a.isascii()
        assert M.ARMS[a].base == M.CALYX_BASE[c.split('_')[0]] and M.ARMS[a].base in P.BASES
        assert M.ARMS[a].kws == () and P.read_tag(P.ReadPt(a, 'megamat', 'P3')) == f'{a}_megamat_P3'
    assert M.ARMS['F-a3141-g1'].base == 'calyx1000' and M.ARMS['BK-a10000-g1'].base == 'fitted'
    with pytest.raises(ValueError):
        M.parse_cell('X_a1_g1')
    with pytest.raises(ValueError):
        M.arm_name('F_a3141')


def test_planned_reads():
    pts = M.planned_reads('M')
    assert len(pts) == 48 and len({P.read_tag(p) for p in pts}) == 48
    # T first, then S; per cell, its wirings together
    assert [p.wiring for p in pts[:4]] == list(T4) and {p.wiring for p in pts[:24]} == set(T4)
    assert pts[0] == P.ReadPt('F-a3141-g1', 'megamat', 'P3') and pts[-1] == P.ReadPt('BK-a10000-g1', 'megamat', 'M1')
    assert {p.panel for p in pts} == {'megamat'}
    # part P: the score's cells on the three held-out panels, at most 48
    pp = M.planned_reads('P', ['BK_a3141_g0p36', 'F_a3141_g1'])
    assert len(pp) == 48 and {p.panel for p in pp} == {'validation2', 'mixtures', 'apl16'}
    assert pp[0].arm == 'BK-a3141-g0p36' and len(M.planned_reads('P', ['F_a3141_g1'])) == 24
    assert M.planned_reads('P', []) == []
    with pytest.raises(ValueError):
        M.planned_reads('Y')


def test_cells_are_e174s():
    from experiments import E174_pn_gain_ladder as L
    cells = M.e174_cells()
    assert list(cells) == list(M.CELLS)
    for c, rec in cells.items():
        assert rec['z'] == L.CELLS[c].z() and rec['pn_inhadd'] == pytest.approx(rec['term'])
        assert rec['base'] == M.CALYX_BASE[rec['calyx']]
    assert cells['F_a3141_g1']['on_record'] == ['E139', 'F_inhadd3141']
    # part I's 3 s check of the family's calyx at 1000 goes through E174's F_a1000_g1, at E175's calyx1000 coordinates
    lk = json.loads(P.LOCK_COPY.read_text())
    assert L.CELLS['F_a1000_g1'].z() == {k: float(v) for k, v in lk['bases']['calyx1000']['z'].items()}
    assert M.IDENTITY_BASES == {'calyx1000': 'F_a1000_g1', 'fitted': ''}


def test_arm_z_from_the_lock():
    lock = dict(cells={'F_a3141_g1': dict(z=dict(inhadd=4.6, inhsc=0))}, references={'fitted': dict(z=dict(aplpn=-1))})
    assert M.arm_z(lock, 'F-a3141-g1') == dict(inhadd=4.6, inhsc=0.0)
    assert M.arm_z(lock, 'fitted') == dict(aplpn=-1.0)


# ---------------------------------------------------------------------------
# the lock

def _vals(stage, d=None):
    d = [1.0] * 8 if d is None else d
    return {w: dict(stage=stage[i], downstream=stage[i], pn_dendrite=d[i], pn_bouton=0.0, kc_claw=0.0, kc_soma=0.0)
            for i, w in enumerate(W8)}


def _planted_tables():
    """The half-second values and the references' values at the entry's quoted numbers, on every wiring."""
    def at(name, when):
        q = M.QUOTED
        v = {k: q.get(f'{name}@{when}:{k}', 0.5) for k in ('pn_dendrite', 'pn_bouton')}
        return {w: dict(stage=q[f'{name}@{when}'], downstream=1.0, kc_claw=0.0, kc_soma=0.0, **v) for w in W8}

    half = {c: at(c, '0.5s') for c in M.CELLS}
    refs = {b: {'pulse': at(b, 'pulse'), '0.5s': at(b, '0.5s')} for b in M.REFERENCES}
    return half, refs


def test_reference_costs_and_the_entry_check():
    half, refs = _planted_tables()
    costs = M.reference_costs(refs)
    assert costs == {'calyx1000': pytest.approx(0.066), 'fitted': pytest.approx(0.075)}
    chk = M.entry_check(half, refs, costs)
    assert chk['all_within'] and len(chk['numbers']) == len(M.QUOTED)
    half['F_a3141_g1'] = {w: dict(v, stage=0.980) for w, v in half['F_a3141_g1'].items()}
    chk = M.entry_check(half, refs, costs)
    assert not chk['all_within'] and not chk['numbers']['F_a3141_g1@0.5s']['within']
    assert chk['numbers']['F_a3141_g1@0.5s:pn_dendrite']['within']
    refs['fitted']['pulse'] = {w: dict(v, pn_bouton=1.2) for w, v in refs['fitted']['pulse'].items()}
    assert not M.entry_check(half, refs, costs)['numbers']['fitted@pulse:pn_bouton']['within']
    # the means are over T
    v = _vals([1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0])
    assert M.t_mean(v) == 2.0 and M.t_mean(v, wirings=W8) == 1.5


def test_tables_of_record_read_from_planted_csvs(monkeypatch, tmp_path):
    rows = []
    for c in M.CELLS:
        for h in ('held', 'all'):
            for w in W8 + ('mean_T', 'common'):
                rows.append(dict(variant=c, half=h, wiring=w, stage=0.9 if h == 'held' else 0.5, downstream=0.8,
                                 pn_dendrite=1.0, pn_bouton=0.7, kc_claw=0.6, kc_soma=0.5))
    p174 = tmp_path / 'e174.csv'
    pd.DataFrame(rows).to_csv(p174, index=False)
    h = M.half_second_values(p174)
    assert set(h) == set(M.CELLS) and set(h['F_a3141_g1']) == set(W8) and h['F_a3141_g1']['P3']['stage'] == 0.9
    rows = []
    for b in M.REFERENCES:
        for w in W8:
            rows.append(dict(arm=b, window='record', pn_window='lab', half='held', wiring=w, stage=1.0, downstream=1,
                             pn_dendrite=1, pn_bouton=1, kc_claw=1, kc_soma=1))
            rows.append(dict(arm=b, window='record', pn_window='onset', half='held', wiring=w, stage=9.0,
                             downstream=1, pn_dendrite=1, pn_bouton=1, kc_claw=1, kc_soma=1))
            rows.append(dict(arm=f'{b}@0.5s', window='model 0 to 0.5 s', pn_window='lab', half='held', wiring=w,
                             stage=0.9, downstream=1, pn_dendrite=1, pn_bouton=1, kc_claw=1, kc_soma=1))
    p175 = tmp_path / 'e175.csv'
    pd.DataFrame(rows).to_csv(p175, index=False)
    r = M.reference_values(p175)
    assert r['fitted']['pulse']['M2']['stage'] == 1.0 and r['fitted']['0.5s']['M2']['stage'] == 0.9
    # a reference missing a wiring is refused
    pd.DataFrame(rows[3:]).to_csv(p175, index=False)
    with pytest.raises(RuntimeError, match='lacks'):
        M.reference_values(p175)


def _planted_lock():
    return dict(cell_order=list(M.CELLS), arms=[dict(name=a.name, base=a.base) for a in M.ARMS.values()],
                runner=dict(pulses=dict(P.PULSES)),
                classes=dict(adds=dict(bar=M.ADDS_BAR, improve_se=M.IMPROVE_SE),
                             shrinks=dict(share=M.SHRINK_SHARE, min_wirings=M.SHRINK_MIN_WIRINGS)),
                open_points=[dict(p) for p in M.OPEN_POINTS],
                reads=dict(parts={k: list(v) for k, v in M.PART_PANELS.items()}))


def test_lock_checks_and_refusals(tmp_path):
    lock = _planted_lock()
    M.check_lock_constants(lock)
    for change in (dict(cell_order=list(M.CELLS)[:-1]), dict(arms=lock['arms'][:-1]),
                   dict(runner=dict(pulses=dict(P.PULSES, megamat=0.5))),
                   dict(classes=dict(lock['classes'], adds=dict(bar=0.02, improve_se=2.0))),
                   dict(classes=dict(lock['classes'], shrinks=dict(share=0.5, min_wirings=5))),
                   dict(open_points=lock['open_points'][:-1]), dict(reads=dict(parts=dict(M=['megamat'])))):
        with pytest.raises(ValueError):
            M.check_lock_constants(dict(lock, **change))
    with pytest.raises(PermissionError, match='no lock yet'):
        M.require_lock(copy=tmp_path / 'none.json', shared=tmp_path / 'none.json')
    p = tmp_path / 'E178_lock.json'
    p.write_text(json.dumps(dict(lock, sha256=P._lock_sha(lock))))
    with pytest.raises(PermissionError, match='not committed'):
        M.require_lock(copy=p, shared=p)


def test_lock_written_once_and_before_the_reads(monkeypatch, tmp_path):
    res = tmp_path / 'results'
    res.mkdir()
    monkeypatch.setattr(M, 'out_dir', lambda: res)
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E178_lock.json')
    rec = dict(_planted_lock(), host='h', time='t')
    rec['sha256'] = P._lock_sha(rec)
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(rec))
    (res / 'reads_hal_hal-1.csv').write_text('tag\n')
    with pytest.raises(PermissionError, match='the lock comes first'):
        M.make_lock(log=lambda *a: None)
    (res / 'reads_hal_hal-1.csv').unlink()
    M.make_lock(log=lambda *a: None)
    assert (tmp_path / 'E178_lock.json').read_bytes() == (res / 'lock.json').read_bytes()
    assert M.make_lock(log=lambda *a: None)['sha256'] == rec['sha256']
    other = dict(rec, cell_order=['x'])
    other['sha256'] = P._lock_sha(other)
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: other)
    with pytest.raises(RuntimeError, match='differs'):
        M.make_lock(log=lambda *a: None)


def test_committed_lock_where_it_exists():
    if not M.LOCK_COPY.exists():
        pytest.skip('the lock is not made yet')
    lock = json.loads(M.LOCK_COPY.read_text())
    M.check_lock_constants(lock)
    assert lock['sha256'] == P._lock_sha(lock) and lock['entry_check']['all_within']
    assert lock['reads']['counts']['M'] == 48
    assert {c: r['z'] for c, r in lock['cells'].items()} == {c: r['z'] for c, r in M.e174_cells().items()}
    assert lock['costs']['by_calyx']['F'] == pytest.approx(0.066124, abs=1e-6)
    assert lock['costs']['by_calyx']['BK'] == pytest.approx(0.074605, abs=1e-6)


# ---------------------------------------------------------------------------
# step 0

def test_step0_points():
    from experiments import E136_stage_population_fit as F
    lock175 = dict(bases={b: dict(z={'inhadd': 1.0}, pn_kws=dict(pn_inhadd=100.0, pn_inhsc=400.0))
                          for b in M.STEP0_BASES})
    pts = M.step0_points(lock175)
    assert len(pts) == len(M.STEP0_TERMS) * len(M.STEP0_GAINS) + 3
    assert M.step0_name(31.4088, 0.36) == 'a31p4088_g0p36' and M.step0_name(31416, 1) == 'a31416_g1'
    d = pts['a31p4088_g1']
    # olfsysm's defaults: no kwargs
    assert d['z'] == dict(inhadd=0.0, inhsc=0.0) and d['pn_kws'] == {}
    x = pts['a3141_g0p36']
    assert x['pn_kws'] == F.pn_norm_kws(x['z']) and x['pn_kws']['pn_inhadd'] == pytest.approx(3141.0)
    assert pts['base-fitted']['pn_kws'] == dict(pn_inhadd=100.0, pn_inhsc=400.0)
    assert M.STEP0_WINDOWS == {'to0p5': (0.0, 0.5), 'to2': (0.0, 2.0), 'to3': (0.0, 3.0)}


def test_port_run_is_a_pn_only_saved_run():
    win = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=['DA1', 'VA1v'], columns=['eb', 'ms'])
    run = M.port_run(win, win * 0.1, 'P3', 'x')
    st = run.conditions['on']
    assert set(st) == {'pn_win', 'pn_pre', 'spike_counts'} and run.settled and run.wiring == 'P3'
    assert list(st['spike_counts'].columns) == ['eb', 'ms'] and st['pn_pre'].loc['VA1v', 'ms'] == pytest.approx(0.4)


# ---------------------------------------------------------------------------
# part I

def _frames(seed=0):
    rng = np.random.default_rng(seed)
    kcs, odors = [f'k{i}' for i in range(5)], ['eb', 'ms', 'pa']
    counts = pd.DataFrame(rng.integers(0, 3, (5, 3)).astype(float), index=kcs, columns=odors)
    resp = (counts >= 2).astype(float)
    pn = pd.DataFrame(rng.random((4, 3)), index=['DA1', 'DL5', 'VA1v', 'DM6'], columns=odors)
    return counts, resp, pn


def _plant_saved(d, tag, counts, resp, pn, params):
    from kcq import stage_readings as R
    d.mkdir(parents=True, exist_ok=True)
    for c in R.CONDITIONS:
        cc = R.CONDITION_FILE[c]
        counts.to_parquet(d / f'{tag}_{cc}_spike_counts.parquet')
        resp.to_parquet(d / f'{tag}_{cc}_responses.parquet')
        pn.to_parquet(d / f'{tag}_{cc}_pn_win.parquet')
    (d / f'{tag}_run.json').write_text(json.dumps(dict(tag=tag, params=params, params_off=params)))


def _rr(counts, resp, pn, params):
    n = int(counts.to_numpy().sum())
    spikes = pd.DataFrame(dict(kc=np.zeros(n, int), odor=np.zeros(n, int), step=np.arange(n)))
    st = dict(spike_counts=counts, responses=resp, pn_win=pn, pn_onset_win=pn)
    return dict(out={'on': dict(st), 'off': dict(st)}, spikes={'on': spikes, 'off': spikes},
                hold=dict(params=params, params_off=params))


def test_compare_run(tmp_path):
    counts, resp, pn = _frames()
    params = dict(fixed_thr=10.0, wAPLKC_scale=1.0)
    _plant_saved(tmp_path, 'x_megamat_P3', counts, resp, pn, params)
    rows = M.compare_run(_rr(counts, resp, pn, params), 'x_megamat_P3', [tmp_path], dict(check='e174', name='x'))
    tab = pd.DataFrame(rows)
    assert (tab.differ == 0).all() and tab.gate.sum() == 4
    assert set(tab['item']) >= {'on spike_counts', 'off responses', 'on pn_win', 'hold params', 'hold params_off'}
    # a count differs: the gate fails; a stage matrix differs beyond E175's tolerance: beside, not the gate
    c2 = counts.copy()
    c2.iloc[0, 0] += 1
    tab = pd.DataFrame(M.compare_run(_rr(c2, resp, pn * 1.001, params), 'x_megamat_P3', [tmp_path], {}))
    g = tab[tab.gate]
    assert g[g['item'] == 'on spike_counts'].differ.iloc[0] == 1 and g[g['item'] == 'on responses'].differ.iloc[0] == 0
    assert tab[tab['item'] == 'on pn_win'].differ.iloc[0] == 1 and not tab[tab['item'] == 'on pn_win'].gate.iloc[0]
    # the hold's parameters differ: beside
    tab = pd.DataFrame(M.compare_run(_rr(counts, resp, pn, dict(params, fixed_thr=11.0)), 'x_megamat_P3',
                                     [tmp_path], {}))
    assert tab[tab['item'] == 'hold params'].differ.iloc[0] == 1 and (tab[tab.gate].differ == 0).all()
    # no saved run: the gate fails
    tab = M.compare_run(_rr(counts, resp, pn, params), 'none', [tmp_path], {})
    assert tab[0]['gate'] and tab[0]['differ'] == 1


def _identity_rows(differ=0, beside=0):
    rows = []
    for k in M.IDENTITY_CHECKS:
        check, name = k.split('|')
        rows.append(dict(check=check, name=name, item='on spike_counts', gate=True, differ=differ, value=None,
                         seconds=10.0, peak_rss_gb=2.0))
        rows.append(dict(check=check, name=name, item='on pn_win', gate=False, differ=beside, value=0.0,
                         seconds=10.0, peak_rss_gb=2.0))
    return pd.DataFrame(rows)


def test_identity_summary():
    s = M.identity_summary(_identity_rows(), dict(sha256='L1'))
    assert s['complete'] and s['exact'] and s['all_equal'] and s['failed'] == []
    s = M.identity_summary(_identity_rows(beside=1), dict(sha256='L1'))
    assert s['exact'] and not s['all_equal'] and len(s['beside_differ']) == 4
    s = M.identity_summary(_identity_rows(differ=2), dict(sha256='L1'))
    assert s['complete'] and not s['exact'] and len(s['failed']) == 4
    s = M.identity_summary(_identity_rows().iloc[2:], dict(sha256='L1'))
    assert not s['complete'] and not s['exact']
    # read back from the CSV, the gate is text
    s = M.identity_summary(_identity_rows().assign(gate=lambda d: d.gate.astype(str)), dict(sha256='L1'))
    assert s['exact']


def test_identity_records(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    lock = dict(sha256='L1')
    with pytest.raises(PermissionError, match='not made'):
        M.identity_record(lock, D1)
    _, jp = M.identity_paths(D1)
    assert jp.name == f'identity_{D1[:12]}.json'

    def plant(**k):
        rec = dict(lock_sha256='L1', complete=True, exact=True, failed=[], code_state=dict(digest=D1))
        rec.update(k)
        jp.write_text(json.dumps(rec))

    plant(lock_sha256='L0')
    with pytest.raises(PermissionError, match='another lock'):
        M.identity_record(lock, D1)
    plant(complete=False)
    with pytest.raises(PermissionError, match='not complete'):
        M.identity_record(lock, D1)
    plant(code_state=dict(digest='b' * 64))
    with pytest.raises(PermissionError, match='another code state'):
        M.identity_record(lock, D1)
    plant(exact=False)
    with pytest.raises(RuntimeError, match='identity fails'):
        M.identity_record(lock, D1)
    plant()
    assert M.require_identity(lock, dict(digest=D1))['exact']
    # the reads' digests: each needs its record
    reads = pd.DataFrame(dict(tag=['a', 'b'], code_digest=[D1, D1]))
    assert M.require_identity_of_reads(lock, reads)['digests'][D1]['n_reads'] == 2
    with pytest.raises(PermissionError, match='without a code digest'):
        M.require_identity_of_reads(lock, pd.DataFrame(dict(tag=['a'], code_digest=[None])))
    with pytest.raises(PermissionError):
        M.require_identity_of_reads(lock, pd.DataFrame(dict(tag=['a'], code_digest=['c' * 64])))
    plant(exact=False)
    with pytest.raises(RuntimeError, match=r'outcome \(z\)'):
        M.require_identity_of_reads(lock, reads)
    assert M.require_identity_of_reads(lock, pd.DataFrame(columns=['tag']))['n_reads'] == 0


# ---------------------------------------------------------------------------
# the rulings

def test_rulings(monkeypatch, tmp_path):
    lock = dict(sha256='L1')
    ok = dict(lock_sha256='L1', planner='a Fable subagent', points={p['id']: 'as read' for p in M.OPEN_POINTS})
    M.check_rulings(ok, lock)
    for bad in (dict(ok, lock_sha256='L0'), dict(ok, planner=''),
                dict(ok, points={k: v for k, v in list(ok['points'].items())[1:]}),
                dict(ok, points=dict(ok['points'], other='x'))):
        with pytest.raises(PermissionError):
            M.check_rulings(bad, lock)
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'RULINGS_COPY', tmp_path / 'E178_rulings.json')
    with pytest.raises(PermissionError, match='no rulings'):
        M.require_rulings(lock)
    monkeypatch.setattr(M, 'require_lock', lambda check=True, copy=None, shared=None: lock)
    src = tmp_path / 'src.json'
    src.write_text(json.dumps(ok))
    M.make_rulings_record(src, log=lambda *a: None)
    assert (tmp_path / 'E178_rulings.json').read_bytes() == (tmp_path / 'rulings.json').read_bytes()
    # not committed (a planted copy outside the repository): refused
    with pytest.raises(PermissionError, match='not committed'):
        M.require_rulings(lock)
    src.write_text(json.dumps(dict(ok, planner='another')))
    with pytest.raises(RuntimeError, match='differs'):
        M.make_rulings_record(src, log=lambda *a: None)


# ---------------------------------------------------------------------------
# the lanes

def test_lane_reads_and_exits_for_its_memory(monkeypatch, tmp_path):
    lock = dict(sha256='L1', cells={c: dict(z=dict(inhadd=float(i))) for i, c in enumerate(M.CELLS)},
                references={})
    monkeypatch.setattr(M, 'require_lock', lambda check=True, copy=None, shared=None: lock)
    monkeypatch.setattr(M, 'lane_code_state', lambda: dict(digest=D1))
    asked = []
    monkeypatch.setattr(M, 'require_identity', lambda lock, state=None: asked.append(state['digest']) or {})
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'read_dirs', lambda archive=True: [tmp_path / 'read'])
    got, seen = [], []
    monkeypatch.setattr(P, 'read', lambda pt, lane, ctx, z, arm=None, **k: seen.append(
        (ctx.experiment, ctx.code_digest, ctx.label, arm.base, z)) or got.append(P.read_tag(pt)) or
        dict(tag=P.read_tag(pt)))
    monkeypatch.setattr(P, 'rss_gb', lambda: 3.0)
    assert M.part_lane('M', 'hal-1', max_rss_gb=20.0, log=lambda *a: None) == 48
    assert got[0] == 'F-a3141-g1_megamat_P3' and asked == [D1]
    assert seen[0] == ('E178_additive_term_pulses', D1, 'E178', 'calyx1000', dict(inhadd=0.0))
    assert {s[3] for s in seen if s[4] == dict(inhadd=2.0)} == {'fitted'}
    got.clear()
    monkeypatch.setattr(P, 'rss_gb', lambda: 30.0)
    with pytest.raises(SystemExit) as e:
        M.part_lane('M', 'hal-2', reverse=True, max_rss_gb=20.0, log=lambda *a: None)
    assert e.value.code == M.EXIT_RESTART == 75 and got == ['BK-a10000-g1_megamat_M1']
    # part P with no cell from the score reads nothing; with the score's cells it reads them
    assert M.part_lane('P', 'hal-1', log=lambda *a: None) == 0
    (tmp_path / 'classes.json').write_text(json.dumps(dict(part_p_cells=['BK_a3141_g0p36'])))
    got.clear()
    monkeypatch.setattr(P, 'rss_gb', lambda: 3.0)
    assert M.part_lane('P', 'hal-1', log=lambda *a: None) == 24 and got[0] == 'BK-a3141-g0p36_validation2_P3'


def test_lane_refuses_without_part_i(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'require_lock', lambda check=True, copy=None, shared=None: dict(sha256='L1'))
    monkeypatch.setattr(M, 'lane_code_state', lambda: dict(digest=D1))
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    with pytest.raises(PermissionError, match='part I is not made'):
        M.part_lane('M', 'hal-1', log=lambda *a: None)


# ---------------------------------------------------------------------------
# the classes

def test_adds_to_fitted():
    fitted = _vals([1.009] * 8)
    a = M.adds_to_fitted(_vals([0.95] * 8), fitted, 0.02)
    assert a['adds'] and a['status'] == 'read' and a['change'] == pytest.approx(-0.059) and not a['near_tie']
    # under the spread's two standard errors but not under the bar: no, and a near-tie
    a = M.adds_to_fitted(_vals([0.985] * 8), fitted, 0.02)
    assert not a['adds'] and a['beyond_se'] and not a['under_bar'] and a['near_tie']
    # under the bar but within two standard errors (a large spread): no, and a near-tie
    a = M.adds_to_fitted(_vals([0.97] * 8), fitted, 0.05)
    assert not a['adds'] and a['under_bar'] and not a['beyond_se'] and a['near_tie']
    # a wiring of T missing: not read
    v = _vals([0.9] * 8)
    del v['M3']
    assert M.adds_to_fitted(v, fitted, 0.02)['status'] == P.NOT_READ


def test_cost_shrinks():
    half = _vals([0.95] * 8)
    # half of the reference's +0.066 is 0.033: +0.02 on every wiring shrinks
    r = M.cost_shrinks(_vals([0.97] * 8), half, 0.066)
    assert r['shrinks'] and r['n_under'] == 8 and r['level'] == pytest.approx(0.033) and not r['near_tie']
    # on 6 of 8: shrinks, a near-tie; on 5: does not, a near-tie
    six = [0.97] * 6 + [1.0] * 2
    r = M.cost_shrinks(_vals(six), half, 0.066)
    assert r['shrinks'] and r['n_under'] == 6 and r['near_tie']
    r = M.cost_shrinks(_vals([0.97] * 5 + [1.0] * 3), half, 0.066)
    assert not r['shrinks'] and r['near_tie']
    # strictly under: at the level it does not count
    r = M.cost_shrinks(_vals([0.95 + 0.033] * 8), half, 0.066)
    assert r['n_under'] == 0
    # beside: each wiring's own reference cost
    r = M.cost_shrinks(_vals([0.97] * 8), half, 0.066, {w: 0.03 for w in W8})
    assert r['shrinks'] and r['n_under_own_reference'] == 0 and not r['shrinks_own_reference']
    v = _vals([0.97] * 8)
    del v['real']
    assert M.cost_shrinks(v, half, 0.066)['status'] == P.NOT_READ


def test_part_p_rule():
    adds = {c: dict(status='read', adds=False) for c in M.CELLS}
    t = {c: 1.0 for c in M.CELLS}
    assert M.part_p_rule(adds, t) == []
    adds.update({'BK_a3141_g1': dict(status='read', adds=True), 'BK_a3141_g0p36': dict(status='read', adds=True),
                 'F_a3141_g1': dict(status='read', adds=True)})
    t.update(BK_a3141_g1=0.93, BK_a3141_g0p36=0.95, F_a3141_g1=0.94)
    assert M.part_p_rule(adds, t) == ['BK_a3141_g1', 'F_a3141_g1']
    # a failed hold counts as read; a cell not read leaves part P unnamed
    adds['F_a10000_g1'] = dict(status=P.HOLD_FAILS, adds=False)
    assert M.part_p_rule(adds, t) == ['BK_a3141_g1', 'F_a3141_g1']
    adds['BK_a10000_g1'] = dict(status=P.NOT_READ, adds=False)
    assert M.part_p_rule(adds, t) is None


def test_letter_of():
    no = {c: dict(status='read', adds=False) for c in M.CELLS}
    assert M.letter_of(False, no, [], {})['letter'] == 'z'
    assert M.letter_of(True, no, [], {})['letter'] == 'c'
    assert M.letter_of(True, dict(no, F_a3141_g1=dict(status=P.NOT_READ)), None, {})['letter'] is None
    assert M.letter_of(True, no, [], {}, waits=['fitted_megamat_P3'])['letter'] is None
    yes = dict(no, BK_a3141_g1=dict(status='read', adds=True))
    cells = ['BK_a3141_g1']
    # part P not read: waits
    assert M.letter_of(True, yes, cells, {'BK_a3141_g1': dict(status='read', cls='holds', panels_read=False)}
                       )['letter'] is None
    assert M.letter_of(True, yes, cells, {'BK_a3141_g1': dict(status='read', cls='holds', panels_read=True)}
                       )['letter'] == 'a'
    assert M.letter_of(True, yes, cells, {'BK_a3141_g1': dict(status='read', cls='megamat only',
                                                              panels_read=True)})['letter'] == 'b'
    # one of two holds: (a); a failed hold on the other leaves it without a class
    yes2 = dict(yes, F_a3141_g1=dict(status='read', adds=True))
    e = {'BK_a3141_g1': dict(status='read', cls='megamat only', panels_read=True),
         'F_a3141_g1': dict(status=P.HOLD_FAILS, panels_read=True)}
    assert M.letter_of(True, yes2, ['BK_a3141_g1', 'F_a3141_g1'], e)['letter'] == 'b'
    e['BK_a3141_g1'] = dict(status=P.HOLD_FAILS, panels_read=True)
    L = M.letter_of(True, yes2, ['BK_a3141_g1', 'F_a3141_g1'], e)
    assert L['letter'] is None and len(L['waits']) == 2


def _reads(arms, panels=('megamat',), **change):
    rows = []
    for a in arms:
        for p in panels:
            for w in W8:
                tag = P.read_tag(P.ReadPt(a, p, w))
                row = dict(tag=tag, arm=a, panel=p, wiring=w, rate_on=0.1, rate_off=0.2, frac_on_target=0.1,
                           frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False, max_count_on=20,
                           max_count_off=60)
                row.update(change.get(tag, {}))
                rows.append(row)
    return pd.DataFrame(rows)


def _class_lock():
    half = {c: _vals([0.95] * 8) for c in M.CELLS}
    _, refs = _planted_tables()
    return dict(half_second=dict(values=half), costs=dict(by_calyx=dict(F=0.066, BK=0.075)),
                reference_values=dict(values=refs))


def _S(at=None, pv=None):
    at = dict({M.arm_name(c): 1.02 for c in M.CELLS}, **(at or {}))
    mega = {a: _vals([v] * 8) for a, v in at.items()}
    mega.update(family=_vals([1.19] * 8), calyx1000=_vals([1.022] * 8), fitted=_vals([1.009] * 8))
    spreads = dict(SPREADS_P)
    from experiments import E136_stage_population_fit as F
    for key in F.SCORED_PANELS:
        spreads['/'.join(key)] = 0.05
    return dict(stages=STAGES, mega=mega, mega_pn=dict(mega), spreads=spreads, spreads_pn=spreads, guard={},
                g_spreads={}, pv=pv or {}, g_pv={}, flags={})


def _pv(value):
    from experiments import E136_stage_population_fit as F
    return {key: {w: value for w in W8} for key in F.SCORED_PANELS}


def test_classes_no_cell_adds():
    from experiments import E136_stage_population_fit as F
    arms = list(M.ARMS)
    K = M.classes_of(F, _S(), _reads(arms), _reads(list(M.REFERENCES)), _class_lock(), True)
    assert K['outcome'] == 'c' and K['part_p_named'] and K['part_p_cells'] == []
    assert K['adds'] == {c: False for c in M.CELLS}
    # +0.07 from the half-second values: not under half of 0.066 or of 0.075
    assert K['outcomes_beside'] == dict(d=[], e=[])
    assert K['classes']['F_a3141_g1']['shrinks']['n_under'] == 0
    K = M.classes_of(F, _S(), _reads(arms), _reads(list(M.REFERENCES)), _class_lock(), False)
    assert K['outcome'] == 'z'


def test_classes_a_cell_adds_then_part_p():
    from experiments import E136_stage_population_fit as F
    arms = list(M.ARMS)
    at = {'BK-a3141-g0p36': 0.95, 'BK-a3141-g1': 0.96, 'F-a3141-g1': 0.97}
    refs = _reads(list(M.REFERENCES), panels=('megamat', 'validation2', 'mixtures', 'apl16'))
    K = M.classes_of(F, _S(at), _reads(arms), refs, _class_lock(), True)
    # three add (-0.059, -0.049, -0.039 against the fitted model's 1.009); part P the two lowest
    assert K['adds']['BK_a3141_g0p36'] and K['adds']['BK_a3141_g1'] and K['adds']['F_a3141_g1']
    assert K['part_p_cells'] == ['BK_a3141_g0p36', 'BK_a3141_g1'] and K['outcome'] is None
    # the pulse's cost shrinks: +0.00 and +0.01 and +0.02 against 0.0375 and 0.033
    assert set(K['outcomes_beside']['d']) == {'BK_a3141_g0p36', 'BK_a3141_g1', 'F_a3141_g1'}
    # part P read, and the panels hold against the family: (a)
    reads = pd.concat([_reads(arms), _reads(['BK-a3141-g0p36', 'BK-a3141-g1'],
                                            panels=('validation2', 'mixtures', 'apl16'))], ignore_index=True)
    pv = {k: _pv(1.0) for k in ['family', 'BK-a3141-g0p36', 'BK-a3141-g1']}
    K = M.classes_of(F, _S(at, pv), reads, refs, _class_lock(), True)
    assert K['outcome'] == 'a' and K['letter']['holding'] == ['BK_a3141_g0p36', 'BK_a3141_g1']
    assert K['classes']['BK_a3141_g0p36']['e139']['cls'] == 'holds'
    # a held-out panel worse than its spread on both: (b)
    pv = dict(pv, **{'BK-a3141-g0p36': _pv(1.2), 'BK-a3141-g1': _pv(1.2)})
    K = M.classes_of(F, _S(at, pv), reads, refs, _class_lock(), True)
    assert K['outcome'] == 'b' and K['classes']['BK_a3141_g1']['e139']['cls'] == 'megamat only'


def test_classes_failed_holds():
    from experiments import E136_stage_population_fit as F
    arms = list(M.ARMS)
    # a cell at 10,000 whose hold fails: no class, outcome (e) beside; the others still give (c)
    reads = _reads(arms, **{'F-a10000-g1_megamat_P3': dict(at_bound_thr=True)})
    K = M.classes_of(F, _S(), reads, _reads(list(M.REFERENCES)), _class_lock(), True)
    assert K['classes']['F_a10000_g1']['adds']['status'] == P.HOLD_FAILS
    assert K['outcomes_beside']['e'] == ['F_a10000_g1'] and K['outcome'] == 'c'
    # the fitted model's hold fails on megamat: the letter waits and names it
    refs = _reads(list(M.REFERENCES), **{'fitted_megamat_M2': dict(rate_on=0.101)})
    K = M.classes_of(F, _S(), _reads(arms), refs, _class_lock(), True)
    assert K['outcome'] is None and K['letter_waits'] == ['fitted_megamat_M2']
    assert K['classes']['BK_a3141_g1']['adds']['status'] == P.HOLD_FAILS
    # a cell's read on T missing: its classes are not read, and part P is not named
    K = M.classes_of(F, _S(), _reads(arms).drop(index=4), _reads(list(M.REFERENCES)), _class_lock(), True)
    assert K['classes']['F_a3141_g1']['adds']['status'] == P.NOT_READ and not K['part_p_named']
    assert K['classes']['F_a3141_g1']['shrinks']['status'] == P.NOT_READ and K['outcome'] is None
    # on S: 'adds' (on T) is read, 'the pulse's cost shrinks' (on the eight) is not
    K = M.classes_of(F, _S(), _reads(arms).iloc[1:], _reads(list(M.REFERENCES)), _class_lock(), True)
    assert K['classes']['F_a3141_g1']['adds']['status'] == 'read' and K['outcome'] == 'c'
    assert K['classes']['F_a3141_g1']['shrinks']['status'] == P.NOT_READ


def test_near_ties():
    adds = {c: dict(status='read', adds=False, near_tie=False) for c in M.CELLS}
    adds_pn = dict(adds, F_a3141_g1=dict(status='read', adds=True, near_tie=False))
    shr = {c: dict(status='read', near_tie=c == 'BK_a3141_g1', n_under=6, n_wirings=8) for c in M.CELLS}
    nt = M.near_ties_of(adds, adds_pn, shr, 'c', 'a')
    assert any('letter differs' in x for x in nt) and any("'adds' for F_a3141_g1 differs" in x for x in nt)
    assert any("shrinks' for BK_a3141_g1" in x for x in nt) and len(nt) == 3


# ---------------------------------------------------------------------------
# the score's names and the archive

def test_variant_names_and_views():
    n = M.variant_name('F-a3141-g1')
    assert n == 'E178:F-a3141-g1@record' and M.parse_variant_name(n) == ('F-a3141-g1', 'record')
    assert M.variant_name('BK-a10000-g1', P.pn_view('record')) == 'E178:BK-a10000-g1@pn-record'
    assert M.VIEWS == ('record', 'pn-record')
    with pytest.raises(ValueError):
        M.parse_variant_name('E175:fitted@record')


def test_archive_registers_e178():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[M.EXPERIMENT] == ('variants.csv',)
    assert set(M.VARIANT_COLUMNS) <= set(P.VARIANT_COLUMNS)
