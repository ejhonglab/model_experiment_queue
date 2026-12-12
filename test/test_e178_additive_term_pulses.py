"""Tests of experiments/E178_additive_term_pulses.py (E178, the antennal lobe's additive term read again at the flies'
pulse) on planted values: the cells, arms and reads, the cells' coordinates against E174's lock, the lock's checks and
refusals, the entry's numbers, step 0's points and the port's saved-run form, part I's comparison and records, the
rulings, a lane's restart exit, the classes, part P's cells and the letter, and the rulings' edits (the record's check,
the cost of the pulse beside, a failed hold described, (b) by its class and the fitted model beside, part P's order,
the descriptions, the archive's parameters from run.json, the score end to end). No model is built or run."""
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
    assert (tab.differ == 0).all() and tab.gate.sum() == 4 and (tab.gate == (tab.kind == 'gate')).all()
    assert set(tab['item']) >= {'on spike_counts', 'off responses', 'on pn_win', 'hold params', 'hold params_off'}
    kinds = dict(zip(tab['item'], tab['kind']))
    assert kinds['on spike_counts'] == 'gate' and kinds['on pn_win'] == 'window' and kinds['hold params'] == 'beside'
    assert kinds['on spike times add up to the counts'] == 'beside'
    # a count differs: the gate fails; a stage matrix differs beyond E175's tolerance: a 'window' row, not the gate
    c2 = counts.copy()
    c2.iloc[0, 0] += 1
    tab = pd.DataFrame(M.compare_run(_rr(c2, resp, pn * 1.001, params), 'x_megamat_P3', [tmp_path], {}))
    g = tab[tab.gate]
    assert g[g['item'] == 'on spike_counts'].differ.iloc[0] == 1 and g[g['item'] == 'on responses'].differ.iloc[0] == 0
    x = tab[tab['item'] == 'on pn_win'].iloc[0]
    assert x.differ == 1 and not x.gate and x.kind == 'window'
    # within E175's tolerance a matrix is equal
    tab = pd.DataFrame(M.compare_run(_rr(counts, resp, pn * (1 + 1e-12), params), 'x_megamat_P3', [tmp_path], {}))
    assert (tab[tab.kind == 'window'].differ == 0).all()
    # the hold's parameters differ: beside
    tab = pd.DataFrame(M.compare_run(_rr(counts, resp, pn, dict(params, fixed_thr=11.0)), 'x_megamat_P3',
                                     [tmp_path], {}))
    x = tab[tab['item'] == 'hold params'].iloc[0]
    assert x.differ == 1 and x.kind == 'beside' and (tab[tab.kind != 'beside'].differ == 0).all()
    # a saved matrix the new path lacks: beside
    rr = _rr(counts, resp, pn, params)
    for c in ('on', 'off'):
        del rr['out'][c]['pn_win']
    tab = pd.DataFrame(M.compare_run(rr, 'x_megamat_P3', [tmp_path], {}))
    x = tab[tab['item'] == 'on saved matrices the new path lacks'].iloc[0]
    assert x.kind == 'beside' and x.differ == 1
    # no saved run: the gate fails
    tab = M.compare_run(_rr(counts, resp, pn, params), 'none', [tmp_path], {})
    assert tab[0]['gate'] and tab[0]['kind'] == 'gate' and tab[0]['differ'] == 1


def _identity_rows(differ=0, window=0, beside=0):
    rows = []
    for k in M.IDENTITY_CHECKS:
        check, name = k.split('|')
        rows.append(dict(check=check, name=name, item='on spike_counts', kind='gate', gate=True, differ=differ,
                         value=None, seconds=10.0, peak_rss_gb=2.0))
        rows.append(dict(check=check, name=name, item='on pn_win', kind='window', gate=False, differ=window,
                         value=0.0, seconds=10.0, peak_rss_gb=2.0))
        rows.append(dict(check=check, name=name, item='hold params', kind='beside', gate=False, differ=beside,
                         value='{}', seconds=10.0, peak_rss_gb=2.0))
    return pd.DataFrame(rows)


def test_identity_summary():
    s = M.identity_summary(_identity_rows(), dict(sha256='L1'))
    assert s['complete'] and s['exact'] and s['windows_equal'] and s['all_equal'] and s['failed'] == []
    # a beside row that differs stops nothing
    s = M.identity_summary(_identity_rows(beside=1), dict(sha256='L1'))
    assert s['exact'] and s['windows_equal'] and not s['all_equal'] and len(s['beside_differ']) == 4
    # a stage matrix that differs: exact, and not windows_equal
    s = M.identity_summary(_identity_rows(window=1), dict(sha256='L1'))
    assert s['exact'] and not s['windows_equal'] and len(s['windows_differ']) == 4 and s['beside_differ'] == []
    s = M.identity_summary(_identity_rows(differ=2), dict(sha256='L1'))
    assert s['complete'] and not s['exact'] and len(s['failed']) == 4
    s = M.identity_summary(_identity_rows().iloc[3:], dict(sha256='L1'))
    assert not s['complete'] and not s['exact'] and not s['windows_equal']
    # read back from the CSV, the gate is text
    s = M.identity_summary(_identity_rows().assign(gate=lambda d: d.gate.astype(str)), dict(sha256='L1'))
    assert s['exact'] and s['windows_equal']


def test_identity_records(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    lock = dict(sha256='L1')
    with pytest.raises(PermissionError, match='not made'):
        M.identity_record(lock, D1)
    _, jp = M.identity_paths(D1)
    assert jp.name == f'identity_{D1[:12]}.json'

    def plant(**k):
        rec = dict(lock_sha256='L1', complete=True, exact=True, windows_equal=True, failed=[],
                   code_state=dict(digest=D1))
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
    # exact, a stage matrix that differs: the lanes stop, as an error of the path and not (z)
    plant(windows_equal=False, windows_differ=[dict(item='on claw_win')])
    with pytest.raises(PermissionError, match='a stage matrix differs'):
        M.identity_record(lock, D1)
    with pytest.raises(PermissionError, match='a stage matrix differs'):
        M.require_identity_of_reads(lock, pd.DataFrame(dict(tag=['a'], code_digest=[D1])))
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
    b = K['outcomes_beside']
    assert b['d'] == [] and b['e'] == [] and b['holds_fail_other'] == [] and b['c_cost_not_terms'] is True
    assert b['c_past_1000'] == dict(F=True, BK=True) and b['d_pn_stages'] == {}
    assert b['d_with_term']['F_g1']['falls_in_order'] is False
    assert set(b['d_with_term']) == {'F_g1', 'BK_g0p36', 'BK_g1'}
    assert K['classes']['F_a3141_g1']['shrinks']['n_under'] == 0
    assert K['letter']['unclassed'] == [] and K['against_fitted'] == {} and K['record_check'] is None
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


# ---------------------------------------------------------------------------
# the rulings' edits (notes/E178_rulings.md, "The edits"): 2 to 8

def _record_lock():
    """A lock with the references' values (the family's spread over the eight not 0) and their means over T."""
    _, refs = _planted_tables()
    refs['family']['pulse'] = {w: dict(v, stage=v['stage'] + (0.03 if i % 2 else -0.03))
                               for i, (w, v) in enumerate(refs['family']['pulse'].items())}
    tm = {b: {k: M.t_mean(refs[b][k]) for k in ('pulse', '0.5s')} for b in M.REFERENCES}
    return dict(_class_lock(), reference_values=dict(values=refs, t_means=tm))


def _checks(value=0.0):
    return {f'{n}@0.5s': value for n in list(M.CELLS) + list(M.REFERENCES)}


def test_record_check():
    lock = _record_lock()
    refs = lock['reference_values']['values']
    mega = {b: refs[b]['pulse'] for b in M.REFERENCES}
    sd = float(np.std([refs['family']['pulse'][w]['stage'] for w in W8], ddof=1))
    r = M.record_check(lock, mega, dict(stage=sd), _checks())
    assert r['passes'] and r['failed'] == [] and len(r['items']) == 3 + 1 + 9
    # a reference 0.002 off, the spread 0.002 off, a value made again missing or 0.002 off: it fails
    off = dict(mega, fitted={w: dict(v, stage=v['stage'] + 0.002) for w, v in mega['fitted'].items()})
    assert M.record_check(lock, off, dict(stage=sd), _checks())['failed'] == ['fitted at the pulse, mean over T']
    assert M.record_check(lock, mega, dict(stage=sd + 0.002), _checks())['failed'] == [
        "the family's spread at the pulse"]
    assert not M.record_check(lock, mega, dict(stage=sd), dict(_checks(), **{'F_a3141_g1@0.5s': None}))['passes']
    assert not M.record_check(lock, mega, dict(stage=sd), _checks(0.002))['passes']
    assert not M.record_check(lock, {b: v for b, v in mega.items() if b != 'family'}, dict(stage=sd),
                              _checks())['passes']
    # the letter waits where it fails, and is (c) where it passes
    from experiments import E136_stage_population_fit as F
    arms = list(M.ARMS)
    bad = M.record_check(lock, off, dict(stage=sd), _checks())
    K = M.classes_of(F, _S(), _reads(arms), _reads(list(M.REFERENCES)), lock, True, bad)
    assert K['outcome'] is None and K['letter_waits'] == ["the record's check fails: fitted at the pulse, mean over T"]
    assert K['record_check']['passes'] is False
    good = M.record_check(lock, mega, dict(stage=sd), _checks())
    assert M.classes_of(F, _S(), _reads(arms), _reads(list(M.REFERENCES)), lock, True, good)['outcome'] == 'c'


def test_cost_shrinks_beside_readings():
    half = _vals([0.95] * 8)
    # a BK cell: under 0.0373 on 6 of 8 and under 0.0331 on 5
    cell = _vals([0.98] * 5 + [0.985] + [1.0] * 2)
    r = M.cost_shrinks(cell, half, 0.0746, wirings=W8, other_ref_cost=0.0661)
    assert r['n_under'] == 6 and r['shrinks'] and r['n_under_other_reference'] == 5
    assert not r['shrinks_other_reference'] and r['other_level'] == pytest.approx(0.03305)
    adds = {c: dict(status='read', adds=False, near_tie=False) for c in M.CELLS}
    nt = M.near_ties_of(adds, adds, {'BK_a3141_g1': r}, 'c', 'c')
    assert any("differs between the fitted model's cost" in x for x in nt) and len(nt) == 2
    # the fixed cost and each wiring's own differ: a near-tie
    r = M.cost_shrinks(_vals([1.0] * 8), half, 0.066, {w: 0.2 for w in W8}, W8)
    assert not r['shrinks'] and r['shrinks_own_reference'] and r['n_under_own_reference'] == 8
    assert 'n_under_other_reference' not in r
    nt = M.near_ties_of(adds, adds, {'F_a3141_g1': r}, 'c', 'c')
    assert nt == ["'the pulse's cost shrinks' for F_a3141_g1 differs between the fixed cost (0 of 8) and each "
                  "wiring's own (8)"]
    # a change below zero counts as under
    assert M.cost_shrinks(_vals([0.9] * 8), half, 0.066, wirings=W8)['n_under'] == 8


def test_cost_by_stage_and_against_reference():
    cell, half = _vals([1.0] * 8, [1.04] * 8), _vals([0.95] * 8, [1.0] * 8)
    rp, rh = _vals([1.022] * 8, [1.3] * 8), _vals([0.956] * 8, [1.2] * 8)
    r = M.cost_by_stage(cell, half, rp, rh)
    assert r['status'] == 'read' and set(r) == {'status', *M.VALUE_KEYS}
    assert r['stage'] == dict(cell=pytest.approx(0.05), reference=pytest.approx(0.066), under_half=False)
    assert r['pn_dendrite']['cell'] == pytest.approx(0.04) and r['pn_dendrite']['under_half']
    assert M.cost_by_stage({w: v for w, v in cell.items() if w != 'M2'}, half, rp, rh)['status'] == P.NOT_READ
    # under its own reference by both of "adds"' conditions, and not
    a = M.against_reference(_vals([0.97] * 8), rp, 0.02, 'calyx1000')
    assert a['under_reference'] and a['change'] == pytest.approx(-0.052) and a['reference'] == 'calyx1000'
    assert not M.against_reference(_vals([1.0] * 8), rp, 0.02, 'calyx1000')['under_reference']


def test_classes_c_and_d_sentences():
    from experiments import E136_stage_population_fit as F
    arms = list(M.ARMS)
    lock = _class_lock()
    # F_a10000_g1's cost is +0.02 (under half of 0.066 on every wiring) and it does not add: (c) with (d)
    lock['half_second']['values']['F_a10000_g1'] = _vals([1.0] * 8)
    # F_a3141_g1 at 0.985: under its own reference (1.022) by both conditions, not under the fitted model by the bar
    K = M.classes_of(F, _S({'F-a3141-g1': 0.985}), _reads(arms), _reads(list(M.REFERENCES)), lock, True)
    b = K['outcomes_beside']
    assert K['outcome'] == 'c' and b['d'] == ['F_a10000_g1'] and b['c_cost_not_terms'] is False
    assert b['c_past_1000'] == dict(F=False, BK=True)
    assert K['classes']['F_a3141_g1']['against_reference']['under_reference']
    assert not K['adds']['F_a3141_g1']
    # the F calyx's costs fall in order: 0.066, then 0.035 at 3141, then 0.02 at 10,000
    w = b['d_with_term']['F_g1']
    assert w['falls_in_order'] and w['cells'] == dict(F_a3141_g1=pytest.approx(0.035), F_a10000_g1=pytest.approx(0.02))
    # the PN stages: the cell's own costs 0 against the reference's +0.083 and +0.131
    assert b['d_pn_stages'] == dict(F_a10000_g1=dict(pn_dendrite=True, pn_bouton=True, both=True))
    assert K['classes']['F_a10000_g1']['cost_by_stage']['pn_bouton']['reference'] == pytest.approx(0.131)
    # 'the pulse's cost shrinks' not read on every cell: c_cost_not_terms is not written
    K = M.classes_of(F, _S(), _reads(arms).iloc[1:], _reads(list(M.REFERENCES)), lock, True)
    assert K['outcomes_beside']['c_cost_not_terms'] is None


def test_classes_failed_hold_described():
    from experiments import E136_stage_population_fit as F
    arms = list(M.ARMS)
    refs = _reads(list(M.REFERENCES))
    reads = _reads(arms, **{'BK-a3141-g1_megamat_P3': dict(at_bound_thr=True)})
    # under the fitted model by 0.049 as read: no (c), the letter waits for a planner's word
    K = M.classes_of(F, _S({'BK-a3141-g1': 0.96}), reads, refs, _class_lock(), True)
    c = K['classes']['BK_a3141_g1']
    assert c['adds']['status'] == P.HOLD_FAILS and not K['adds']['BK_a3141_g1']
    assert c['adds_described']['status'] == 'described' and c['adds_described']['under_bar']
    assert K['outcome'] is None and len(K['letter_waits']) == 1 and 'BK_a3141_g1' in K['letter_waits'][0]
    # not under the bar: (c), with the cell unclassed and its reads; a failed hold at 3141 is listed beside, not (e)
    K = M.classes_of(F, _S(), reads, refs, _class_lock(), True)
    assert K['outcome'] == 'c' and K['letter']['unclassed'][0]['cell'] == 'BK_a3141_g1'
    assert K['letter']['unclassed'][0]['reads'] == ['BK-a3141-g1_megamat_P3']
    assert K['outcomes_beside']['holds_fail_other'] == ['BK_a3141_g1'] and K['outcomes_beside']['e'] == []
    # a failed hold off T: 'adds' is read, nothing is described
    reads = _reads(arms, **{'BK-a3141-g1_megamat_P1': dict(at_bound_thr=True)})
    K = M.classes_of(F, _S(), reads, refs, _class_lock(), True)
    assert K['classes']['BK_a3141_g1']['adds']['status'] == 'read'
    assert 'adds_described' not in K['classes']['BK_a3141_g1'] and K['outcome'] == 'c'


def test_b_reading():
    assert M.b_reading(dict(cls='megamat only')) == 'a panel pays'
    assert M.b_reading(dict(cls="one stage at another's cost")) == 'a stage pays'
    assert M.b_reading(dict(cls="strength at another view's cost")) == 'a view pays'
    assert M.b_reading(dict(cls='no class', reasons=['leaves a realism band on P3, M2'])) == 'outside a band'
    assert M.b_reading(dict(cls='no class', reasons=['reads missing'])) == 'no class'
    assert M.b_reading(dict(cls='does not improve')) == 'does not improve'


def test_against_fitted_and_the_letters_beside():
    from experiments import E136_stage_population_fit as F
    arms = list(M.ARMS)
    at = {'BK-a3141-g0p36': 0.95, 'BK-a3141-g1': 0.96, 'F-a3141-g1': 0.97}
    refs = _reads(list(M.REFERENCES), panels=('megamat', 'validation2', 'mixtures', 'apl16'))
    reads = pd.concat([_reads(arms), _reads(['BK-a3141-g0p36', 'BK-a3141-g1'],
                                            panels=('validation2', 'mixtures', 'apl16'))], ignore_index=True)
    pv = {k: _pv(1.0) for k in ['family', 'BK-a3141-g0p36', 'BK-a3141-g1']}
    # (a), and the fitted model's panels 0.1 better than the cells': (a), at a cost against the fitted model
    K = M.classes_of(F, _S(at, dict(pv, fitted=_pv(0.9))), reads, refs, _class_lock(), True)
    assert K['outcome'] == 'a' and K['a_at_a_cost'] == ['BK_a3141_g0p36', 'BK_a3141_g1']
    af = K['against_fitted']['BK_a3141_g1']
    assert set(K['against_fitted']) == {'BK_a3141_g0p36', 'BK_a3141_g1', 'F_a3141_g1'}
    assert af['stage_worse'] == [] and len(af['panel_worse']) == 4 and af['panels_missing'] == []
    assert af['megamat']['change'] == pytest.approx(-0.049)
    # F_a3141_g1 has no panels: missing, not worse
    assert len(K['against_fitted']['F_a3141_g1']['panels_missing']) == 4
    K = M.classes_of(F, _S(at, dict(pv, fitted=_pv(1.0))), reads, refs, _class_lock(), True)
    assert K['outcome'] == 'a' and K['a_at_a_cost'] == [] and K['b_no_worse_than_fitted'] == []
    # (b) "megamat only", no worse than the fitted model on any stage or panel
    pv = dict(pv, **{'BK-a3141-g0p36': _pv(1.2), 'BK-a3141-g1': _pv(1.2)})
    K = M.classes_of(F, _S(at, dict(pv, fitted=_pv(1.2))), reads, refs, _class_lock(), True)
    assert K['outcome'] == 'b' and K['letter']['b_reading'] == dict(BK_a3141_g0p36='a panel pays',
                                                                    BK_a3141_g1='a panel pays')
    assert K['b_no_worse_than_fitted'] == ['BK_a3141_g0p36', 'BK_a3141_g1']
    # worse than the fitted model's panels, or the fitted model's panels not on hand: not named
    K = M.classes_of(F, _S(at, dict(pv, fitted=_pv(1.0))), reads, refs, _class_lock(), True)
    assert K['outcome'] == 'b' and K['b_no_worse_than_fitted'] == []
    K = M.classes_of(F, _S(at, pv), reads, refs, _class_lock(), True)
    assert K['b_no_worse_than_fitted'] == [] and len(K['against_fitted']['BK_a3141_g1']['panels_missing']) == 4


def test_part_p_order():
    adds = {c: dict(status='read', adds=c in ('F_a3141_g1', 'BK_a3141_g0p36', 'BK_a3141_g1')) for c in M.CELLS}
    held = {'BK_a3141_g0p36': 0.95, 'BK_a3141_g1': 0.96, 'F_a3141_g1': 0.97}
    p = M.part_p_rule(adds, dict(held, **{c: 1.0 for c in M.CELLS if c not in held}))
    assert p == ['BK_a3141_g0p36', 'BK_a3141_g1']
    o = M.part_p_order(adds, held, dict(held, F_a3141_g1=0.90), p)
    assert o['order_held'] == ['BK_a3141_g0p36', 'BK_a3141_g1', 'F_a3141_g1'] and o['unread_adders'] == ['F_a3141_g1']
    assert o['order_fit'] == ['F_a3141_g1', 'BK_a3141_g0p36', 'BK_a3141_g1'] and o['near_tie']
    o = M.part_p_order(adds, held, dict(held, BK_a3141_g1=0.90), p)
    assert not o['near_tie'] and o['order_fit'][0] == 'BK_a3141_g1'
    assert M.part_p_order(adds, held, {}, p)['order_fit'] is None
    # through the classes: part P still reads the lock's two, and the near-tie is written
    from experiments import E136_stage_population_fit as F
    at = {'BK-a3141-g0p36': 0.95, 'BK-a3141-g1': 0.96, 'F-a3141-g1': 0.97}
    S = _S(at)
    S['mega_fit'] = dict(S['mega'], **{'F-a3141-g1': _vals([0.90] * 8)})
    K = M.classes_of(F, S, _reads(list(M.ARMS)), _reads(list(M.REFERENCES)), _class_lock(), True)
    assert K['part_p_cells'] == ['BK_a3141_g0p36', 'BK_a3141_g1']
    assert K['part_p_order']['unread_adders'] == ['F_a3141_g1'] and K['part_p_order']['near_tie']
    assert any("part P's two lowest differ between the halves" in x for x in K['near_ties'])


def test_write_variants_from_run_json(monkeypatch, tmp_path):
    tag = 'F-a3141-g1_megamat_P3'
    d = dict(tag=tag, reading='read', model='E175 runner', z=dict(aplpn=0.0, kckc=0.0, inhadd=8.05, inhsc=-9.2),
             params=dict(fixed_thr=12.345678901234567, wAPLKC_scale=0.5),
             params_off=dict(fixed_thr=12.3, wAPLKC_scale=0.0),
             model_kws=dict(pn_inhadd=3141.0, pn_inhsc=0.0, time_stim_end=3.0, time_end=3.25), pulse=3.0,
             timing=dict(time_stim_end=3.0, time_end=3.25),
             hold=dict(thr_factor=0.25, apl_factor=1.5, target_on=2694, target_off=5939, at_bound_thr=False,
                       at_bound_apl=False, n_sims=31, kws={}, seconds=10.0))
    (tmp_path / 'read').mkdir()
    (tmp_path / 'read' / f'{tag}_run.json').write_text(json.dumps(d))
    # the reads' row with rounded parameters: run.json's digits win, the rest is the row's
    row = dict(tag=tag, fixed_thr=12.35, off_fixed_thr=12.0, wAPLKC_scale=0.5, rate_on=0.1, max_count_off=60,
               hold_n_sims=5, host='hal', input_sha256='x')
    monkeypatch.setattr(M, 'reads_table', lambda root=None: pd.DataFrame([row]))
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    v = M.write_variants(tmp_path)
    r = v.iloc[0]
    assert r.fixed_thr == 12.345678901234567 and r.off_fixed_thr == 12.3 and r.off_wAPLKC_scale == 0.0
    assert r.z_inhadd == 8.05 and r.pn_inhadd == 3141.0 and r.time_end == 3.25 and r.pulse == 3.0
    assert r.hold_n_sims == 31 and r.thr_factor == 0.25 and r.target_on == 2694
    assert r.rate_on == 0.1 and r.host == 'hal' and r.input_sha256 == 'x' and r.cell == 'F_a3141_g1'
    assert (tmp_path / 'variants.csv').exists()


class _PlantedE136:
    """E136's module with its score functions planted (the rest, compare and classify among them, is E136's)."""

    def __init__(self, values, out, without):
        from experiments import E136_stage_population_fit as F
        self._real, self._values, self._out, self._without = F, values, out, without

    def __getattr__(self, k):
        return getattr(self._real, k)

    def require_gate(self):
        return {}

    def register_variant(self, name, loader):
        pass

    def score_megamat(self, name, stages, half='held', wirings=None, perms=False, claw_after=False, views='measure'):
        v = self._values(name, half)
        if v is None:
            return None
        sc = dict(stage_error=float(np.mean([x['stage'] for x in v.values()])))
        for w, x in v.items():
            sc[f'stage_error_{w}'] = x['stage']
            sc[f'stage_error_downstream_{w}'] = x['downstream']
            for s in stages:
                sc[f'{s}_error_{w}'] = x[s]
        for s in stages:
            sc[f'{s}_error'] = float(np.mean([x[s] for x in v.values()]))
        return sc

    def score_panels(self, arm, flies=None, views='measure', wirings=None):
        return pd.DataFrame()

    def apl16_rows(self, arm):
        return pd.DataFrame([dict(arm=arm, wiring=w, realism_flag='', max_count_on=30.0, max_count_off=60.0)
                             for w in W8])

    def load_read(self, pt, claw_after=False):
        return None

    def megamat_runs(self, arm, wirings, half='held', claw_after=False):
        return None

    def stage_without_odor(self, arm, stage='kc_soma', odor='aa', half='held', wirings=None):
        if self._without['raise']:
            raise KeyError(f'{odor!r} is not among the {stage} odors')
        return pd.DataFrame([dict(arm=arm, stage=stage, odor=odor, half=half, row=w, view_error=1.0,
                                  view_error_without=self._without['value']) for w in T4])


def test_the_score_end_to_end_on_planted_values(monkeypatch, tmp_path):
    import contextlib
    from experiments import E174_pn_gain_ladder as L
    lock = dict(_record_lock(), sha256='L1', entry_check=dict(all_within=True))
    refs, half = lock['reference_values']['values'], lock['half_second']['values']
    twins = {'family': 'family', 'F_inhadd1000': 'calyx1000', 'A1': 'fitted'}
    at = {a: 1.02 for a in M.ARMS}
    without = {'value': 0.5, 'raise': False}

    def values(name, half_):
        if name.startswith('E178:'):
            return _vals([at[M.parse_variant_name(name)[0]]] * 8)
        if name.startswith('E175:'):
            return refs[P.parse_variant_name(name)[0]]['pulse']
        if name in half:
            return half[name]
        return refs[twins[name]]['0.5s'] if name in twins else None

    fake = _PlantedE136(values, tmp_path / 'e136', without)

    @contextlib.contextmanager
    def e136():
        yield fake

    view_rows = dict(value=2.0)
    for k, v in (('out_dir', lambda: tmp_path), ('require_lock', lambda *a, **kw: lock),
                 ('require_rulings', lambda lock=None, **kw: dict(sha256='R1')),
                 ('reads_table', lambda root=None: _reads(list(M.ARMS))),
                 ('require_identity_of_reads', lambda lock, reads: dict(exact=True, n_reads=len(reads),
                                                                         digests={D1: {}})),
                 ('stages_read', lambda F: STAGES), ('read_dirs', lambda archive=True: [])):
        monkeypatch.setattr(M, k, v)
    for k, v in (('e136', e136), ('reads_table', lambda root=None: _reads(list(M.REFERENCES))),
                 ('out_dir', lambda: tmp_path / 'e175'), ('load_read_run', lambda tag, dirs=None, windows=True: None)):
        monkeypatch.setattr(P, k, v)
    monkeypatch.setattr(L, 'megamat_view_rows', lambda F, name, stages, half: [
        dict(variant=name, half=half, stage=s, wiring=w, error=view_rows['value']) for s in stages for w in W8])
    out = M.part_score(log=lambda *a: None)
    cl = json.loads((tmp_path / 'classes.json').read_text())
    assert cl['outcome'] == out['outcome'] == 'c' and cl['rulings_sha256'] == 'R1' and cl['record_check']['passes']
    assert cl['letter_waits'] == [] and cl['part_p_named'] and cl['part_p_cells'] == []
    for k in ('against_fitted', 'a_at_a_cost', 'b_no_worse_than_fitted', 'part_p_order', 'outcomes_beside',
              'descriptions'):
        assert k in cl
    assert set(cl['outcomes_beside']) >= {'d', 'e', 'd_with_term', 'd_pn_stages', 'c_past_1000', 'c_cost_not_terms',
                                          'holds_fail_other'}
    vt = pd.read_csv(tmp_path / 'score_megamat_views.csv')
    assert set(vt.name) == set(M.ARMS) | set(M.REFERENCES) and set(vt.error) == {2.0}
    wa = pd.read_csv(tmp_path / 'score_without_aa.csv')
    assert set(wa.name) == set(M.ARMS) | set(M.REFERENCES) and set(wa.view_error_without) == {0.5}
    assert set(pd.read_csv(tmp_path / 'score_megamat.csv').half) == {'held', 'all', 'fit'}
    # the descriptions enter no class: other values, or a description that cannot be read, the same classes
    view_rows['value'], without['value'] = 9.0, 0.1
    M.part_score(log=lambda *a: None)
    cl2 = json.loads((tmp_path / 'classes.json').read_text())
    without['raise'] = True
    M.part_score(log=lambda *a: None)
    cl3 = json.loads((tmp_path / 'classes.json').read_text())
    for key in ('classes', 'outcome', 'letter_pn_record', 'near_ties', 'part_p_cells', 'outcomes_beside', 'letter'):
        assert cl2[key] == cl[key] and cl3[key] == cl[key]
    assert pd.read_csv(tmp_path / 'score_without_aa.csv').note.str.startswith('not read').all()
    # a reference made again 0.002 off the lock's: the record's check fails and the letter waits
    tm = {b: dict(v, pulse=v['pulse'] - (0.002 if b == 'calyx1000' else 0))
          for b, v in lock['reference_values']['t_means'].items()}
    lock2 = dict(lock, reference_values=dict(lock['reference_values'], t_means=tm))
    monkeypatch.setattr(M, 'require_lock', lambda *a, **kw: lock2)
    out = M.part_score(log=lambda *a: None)
    assert out['outcome'] is None and out['letter_waits'] == [
        "the record's check fails: calyx1000 at the pulse, mean over T"]


def test_step0_scoring_check_within(tmp_path):
    rows = []
    for w in W8 + ('common',):
        for pw in (P.LAB, 'onset'):
            rows.append(dict(arm='family', window=P.RECORD, half='held', pn_window=pw, wiring=w, pn_dendrite=1.0))
    pd.DataFrame(rows).to_csv(tmp_path / 's.csv', index=False)
    sc = pd.DataFrame([dict(point='base-family', window=mw, half='held', wiring=w, pn_dendrite=1.0005)
                       for mw in ('to3', 'to0p5') for w in W8 + ('common',)])
    r = M.step0_scoring_check(sc, tmp_path / 's.csv')
    assert r['to3']['within'] and r['to0p5']['within'] and r['to3']['n_wirings'] == 8
    sc.loc[(sc.window == 'to0p5') & (sc.wiring == 'M3'), 'pn_dendrite'] = 1.002
    r = M.step0_scoring_check(sc, tmp_path / 's.csv')
    assert r['to3']['within'] and not r['to0p5']['within'] and r['to0p5']['max_abs_diff'] == pytest.approx(0.002)
    r = M.step0_scoring_check(sc[sc.wiring != 'P1'], tmp_path / 's.csv')
    assert not r['to3']['within'] and r['to3']['n_wirings'] == 7


def test_pn_dendrite_errors_read_a_pn_only_run_as_stage_loss_reads_a_full_one():
    from experiments import E136_stage_population_fit as F
    from test_e136_stage_population_fit import LOCK, _planted_runs, planted_full
    runs = _planted_runs()
    flies = F.Flies('fit', ('pn_dendrite',), full=planted_full())
    want = F.StageLoss(('pn_dendrite',), flies, LOCK, split=False)(runs)
    got = M.pn_dendrite_errors(F, runs, flies, LOCK)
    assert set(got) == set(runs) | {'common'} and got['common'] == want['pn_dendrite_error']
    assert all(got[w] == want[f'pn_dendrite_error_{w}'] for w in runs)
    # the port's PN-only runs of the same windows: E136's StageLoss stops on the KC response rates (step 0's failure
    # at d6f9151), and pn_dendrite_errors reads them as the full runs
    ports = {w: M.port_run(r.conditions['on']['pn_win'], r.conditions['on']['pn_pre'], w, f'x_{w}')
             for w, r in runs.items()}
    with pytest.raises(KeyError, match='responses'):
        F.StageLoss(('pn_dendrite',), flies, LOCK, split=False)(ports)
    assert M.pn_dendrite_errors(F, ports, flies, LOCK) == got
