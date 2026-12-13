"""Tests of experiments/E181_bound_and_depletion_terms.py (E181, a bound on the late firing and the depletion at the
fitted model's calyx, at two additive terms) on planted values: the arms, their kwargs against E175's, E176's and
E177's, part I's arms against the reads they return, the reads of each part and a lane's order with the arms at 3141
closed, the lock's checks, step 0's tables of record, the quoted values and E178's score of record, the gate's bar,
"takes back the somata's cost", step 2's and step 3's rules, the letter and the outcomes beside, part I's record, the
rulings, the gated parts' arms and the archive's variants; and the edits of the rulings on the lock's open points
(notes/E181_rulings.md, edits 1 to 4): the lock's texts, part I's hold and spike times, the letter once it cannot
change, step 2's order and the time course on T, beside. No model is built or run."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E175_flies_pulse_stages as P
from experiments import E181_bound_and_depletion_terms as M

W8 = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
T4 = ('P3', 'P4', 'M2', 'M3')
S4 = ('real', 'P1', 'P2', 'M1')
STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')


# ---------------------------------------------------------------------------
# the arms

def test_arms_and_names():
    assert M.ARM_NAMES == ('fitted-dep0.01-r0.2', 'fitted-dep0.02', 'fitted-ceil3', 'fitted-a500t',
                           'fitted-dep0.01-ceil3', 'fitted-dep0.01-a500t', 'BK-a3141-g1-dep0.01',
                           'BK-a3141-g1-dep0.03', 'BK-a3141-g1-ceil3', 'BK-a3141-g1-a500t')
    for s in M.ARMS:
        assert '_' not in s.name and s.name.isascii() and M.parse_spec(s.name) == s
        assert s.arm().base == 'fitted' and s.arm().kwargs() == s.kwargs()
        assert P.read_tag(P.ReadPt(s.name, 'megamat', 'P3')) == f'{s.name}_megamat_P3'
        h = s.half()
        assert h.name == f'{s.name}-p05' and M.parse_spec(h.name) == h and h.twin() == s.name
    # the references: E177's fitted-dep0.01 for the bounds built on it, else the arm's base
    ref = {s.name: M.reference_of(s) for s in M.ARMS}
    assert ref['fitted-dep0.01-ceil3'] == ref['fitted-dep0.01-a500t'] == 'fitted-dep0.01'
    assert ref['fitted-ceil3'] == ref['fitted-dep0.02'] == 'fitted' and ref['BK-a3141-g1-dep0.01'] == 'BK-a3141-g1'
    with pytest.raises(ValueError):
        M.parse_spec('fitted-dep0.05')
    with pytest.raises(ValueError):
        M.make_spec('family', 'dep0.01')
    with pytest.raises(ValueError):
        M.make_spec('fitted', pulse=2.0)


def test_kwargs_of_the_arms():
    k = {s.name: s.kwargs() for s in M.ARMS}
    # release probability 0.05 written as such (0.01 / 0.2 is not 0.05 in floating point), olfsysm's default 0.2 s
    assert k['fitted-dep0.01-r0.2'] == dict(bouton_ves_p=0.05, bouton_tau_r=0.2)
    assert 0.01 / 0.2 != 0.05 and abs(0.05 * 0.2 - 0.01) < 1e-12
    assert k['BK-a3141-g1-dep0.03'] == dict(bouton_ves_p=0.03, bouton_tau_r=1.0)
    assert k['fitted-ceil3'] == dict(kc_refractory_period=0.003, kc_adapt_inc=0.1113973859994802, kc_adapt_tau=3.0)
    assert k['fitted-a500t'] == dict(kc_accom_k=5.424690937011326, kc_accom_tau=0.5)
    assert k['fitted-dep0.01-a500t'] == dict(bouton_ves_p=0.01, bouton_tau_r=1.0, kc_accom_k=5.424690937011326,
                                             kc_accom_tau=0.5)
    assert M.make_spec('BK-a3141-g1').kwargs() == {}


def test_kwargs_against_their_sources():
    from experiments import E176_threshold_accommodation as A
    from experiments import E177_bouton_depletion_pulses as D
    for d in ('dep0.01', 'dep0.02', 'dep0.03'):
        assert M.make_spec('fitted', d).kwargs() == D.make_spec('fitted', d).kwargs()
    assert dict(M.BOUNDS['ceil3']) == P.ADAPTATIONS['ceil3'].kwargs()
    lock176 = json.loads(A.LOCK_COPY.read_text())
    pt = {x['name']: x for x in lock176['points']}['a500t']
    assert dict(M.BOUNDS['a500t']) == A.accom_kws(pt['k'], pt['tau'])
    assert round(M.ACCOM_K, 2) == 5.42 and M.ACCOM_TAU == 0.5
    # the 0.5 s reading is E177's twin_kws
    assert M.half_kws(M.make_spec('fitted', 'dep0.01', pulse=0.5)) == \
        D.twin_kws(D.make_spec('fitted', 'dep0.01', pulse=0.5))
    assert M.half_kws(M.make_spec('fitted', 'dep0.01')) == {}
    rec = M.kwargs_checks(json.loads(P.LOCK_COPY.read_text()), lock176)
    assert all(v['same'] for v in rec.values()) and rec['a500t']['rounds_to_entry']


def test_identity_arms_are_the_reads_they_return():
    from experiments import E176_threshold_accommodation as A
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E178_additive_term_pulses as E178
    got = {c: (s, p) for c, s, p, _ in M.IDENTITY}
    assert [c for c, _, _, _ in M.IDENTITY] == ['e177', 'e176', 'e175', 'e178']
    s, p = got['e177']
    assert (s.name, p) == ('fitted-dep0.01', 'megamat') and s.arm().kwargs() == D.make_spec('fitted', 'dep0.01').arm(
    ).kwargs() and s.arm().base == 'fitted'
    s, p = got['e176']
    a176 = A.Spec('calyx1000-a500t', 'calyx1000', M.ACCOM_K, M.ACCOM_TAU, 't').arm()
    assert (s.name, p) == ('calyx1000-a500t', 'megamat') and s.arm().kwargs() == a176.kwargs()
    assert s.arm().base == a176.base == 'calyx1000'
    s, p = got['e175']
    assert (s.name, p) == ('calyx1000-ceil3', 'apl16') and s.arm().kwargs() == P.ARM_BY_NAME['calyx1000-ceil3'].kwargs()
    s, p = got['e178']
    a178 = E178.ARMS['BK-a3141-g1']
    assert (s.name, p) == ('BK-a3141-g1', 'megamat') and s.arm().kwargs() == a178.kwargs() == {}
    assert s.arm().base == a178.base == 'fitted'
    assert M.IDENTITY_CHECKS == ('e177|fitted-dep0.01', 'e176|calyx1000-a500t', 'e175|calyx1000-ceil3',
                                 'e178|BK-a3141-g1')


def test_cell_coordinates_are_e174s():
    from experiments import E174_pn_gain_ladder as L
    from experiments import E178_additive_term_pulses as E178
    lock178 = json.loads(E178.LOCK_COPY.read_text())
    lock175 = json.loads(P.LOCK_COPY.read_text())
    b = M.base_coordinates(lock175, lock178)
    assert b['BK-a3141-g1']['z'] == {k: float(v) for k, v in L.CELLS['BK_a3141_g1'].z().items()}
    assert b['fitted']['z'] == P.lock_z(lock175, 'fitted') and b['calyx1000']['z'] == P.lock_z(lock175, 'calyx1000')
    assert b['BK-a3141-g1']['e175_base'] == 'fitted'
    lock178['cells']['BK_a3141_g1']['z'] = dict(lock178['cells']['BK_a3141_g1']['z'], inhadd=0.0)
    with pytest.raises(ValueError):
        M.base_coordinates(lock175, lock178)


# ---------------------------------------------------------------------------
# the reads and the lanes

def test_planned_reads():
    pts = M.planned_reads('step1')
    tags = [P.read_tag(pt) for _, pt in pts]
    assert len(pts) == 80 == M.COUNTS['step1'] and len(set(tags)) == 80
    assert tags[:8] == [f'fitted-dep0.01-r0.2_{p}_{w}' for p in ('megamat', 'apl16') for w in T4]
    assert {pt.wiring for _, pt in pts} == set(T4) and {pt.panel for _, pt in pts} == {'megamat', 'apl16'}
    # the fitted model's arms first, the arms at 3141 last
    assert all(s.base == 'fitted' for s, _ in pts[:48]) and all(s.base == 'BK-a3141-g1' for s, _ in pts[48:])
    five = ['BK-a3141-g1-dep0.01', 'BK-a3141-g1-ceil3', 'fitted-dep0.02', 'fitted-a500t', 'fitted-ceil3']
    s2 = M.planned_reads('step2', five)
    assert len(s2) == 120 and len(M.planned_reads('step2', five[:1])) == 24
    one = [pt for _, pt in M.planned_reads('step2', five[:1])]
    assert {(pt.panel, pt.wiring) for pt in one if pt.panel in ('megamat', 'apl16')} == \
        {(p, w) for p in ('megamat', 'apl16') for w in S4}
    assert {(pt.panel, pt.wiring) for pt in one if pt.panel not in ('megamat', 'apl16')} == \
        {(p, w) for p in ('validation2', 'mixtures') for w in W8}
    s3 = M.planned_reads('step3', five)
    assert len(s3) == 40 and {pt.arm for _, pt in s3} == {f'{a}-p05' for a in five}
    assert {pt.panel for _, pt in s3} == {'megamat'} and all(s.pulse == 0.5 for s, _ in s3)
    s3p = M.planned_reads('step3p', five[:2])
    assert len(s3p) == 48 and {pt.panel for _, pt in s3p} == {'validation2', 'mixtures', 'apl16'}
    assert M.planned_reads('step2', []) == []
    with pytest.raises(ValueError):
        M.planned_reads('step2', five + ['fitted-dep0.01-ceil3'])
    with pytest.raises(ValueError):
        M.planned_reads('step2', ['fitted-dep0.03'])
    with pytest.raises(ValueError):
        M.planned_reads('M')


def test_lane_points_with_the_cell_closed():
    pts = M.planned_reads('step1')
    fwd, why = M.lane_points('step1', pts, False, False)
    assert len(fwd) == 48 and why.startswith('stops at BK-a3141-g1-dep0.01_megamat_P3')
    rev, why = M.lane_points('step1', pts, False, True)
    assert len(rev) == 48 and why is None and rev[0][1].arm == 'fitted-dep0.01-a500t'
    assert all(s.base == 'fitted' for s, _ in rev)
    opn, why = M.lane_points('step1', pts, True, True)
    assert len(opn) == 80 and opn[0][1].arm == 'BK-a3141-g1-a500t' and why is None


def test_gate_of_reads_the_score_under_the_lock_and_rulings():
    lock = dict(sha256='L')
    c = dict(lock_sha256='L', rulings_sha256='R', step2=dict(arms=['fitted-ceil3']), step3p=dict(arms=[]))
    assert M.gate_of('step2', lock, dict(sha256='R'), c) == ['fitted-ceil3']
    assert M.gate_of('step2', lock, dict(sha256='X'), c) == []
    assert M.gate_of('step2', dict(sha256='Y'), None, c) == []
    assert M.gate_of('step3p', lock, dict(sha256='R'), c) == [] and M.gate_of('step3', lock, None, {}) == []


def test_cell_open_reads_step0():
    assert M.cell_open(dict(cell_open=True)) == (True, 'open')
    ok, why = M.cell_open(dict(cell_open=False, closed_because=["E178's score is not of record"]))
    assert not ok and 'E178' in why


def test_require_step0(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    lock = dict(sha256='L')
    with pytest.raises(PermissionError):
        M.require_step0(lock)
    (tmp_path / M.STEP0_NAME).write_text(json.dumps(dict(lock_sha256='X', quoted_ok=True)))
    with pytest.raises(PermissionError):
        M.require_step0(lock)
    (tmp_path / M.STEP0_NAME).write_text(json.dumps(dict(lock_sha256='L', quoted_ok=False, quoted=dict(rows=[]))))
    with pytest.raises(PermissionError):
        M.require_step0(lock)
    (tmp_path / M.STEP0_NAME).write_text(json.dumps(dict(lock_sha256='L', quoted_ok=True, cell_open=False)))
    assert M.require_step0(lock)['quoted_ok']


def test_lane_reads_skips_the_closed_cell_and_exits_for_its_memory(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'require_lock', lambda: dict(sha256='L', bases={b: dict(z=dict(aplpn=0.0))
                                                                         for b in M.BASES}))
    monkeypatch.setattr(M, 'require_step0', lambda lock: dict(cell_open=False, closed_because=['closed']))
    monkeypatch.setattr(M, 'lane_code_state', lambda: dict(digest='d' * 64))
    monkeypatch.setattr(M, 'require_identity', lambda lock, state: {})
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'read_dirs', lambda archive=True: [tmp_path / 'read'])
    monkeypatch.setattr(M, 'reads_table', lambda root=None: pd.DataFrame(columns=['tag']))
    seen = []

    def fake_read(spec, pt, lane, ctx, z, reclaim=False, done=None, log=print):
        seen.append(pt.arm)
        return dict(tag=P.read_tag(pt))

    monkeypatch.setattr(M, 'read', fake_read)
    monkeypatch.setattr(P, 'rss_gb', lambda: 1.0)
    assert M.part_lane('step1', 'hal-1', reverse=True, log=lambda *a: None) == 48
    assert all(not a.startswith('BK') for a in seen)
    monkeypatch.setattr(P, 'rss_gb', lambda: 99.0)
    with pytest.raises(SystemExit) as e:
        M.part_lane('step1', 'hal-1', log=lambda *a: None)
    assert e.value.code == M.EXIT_RESTART == 75
    # a gated part with no arm named reads nothing
    monkeypatch.setattr(M, 'require_rulings', lambda lock: dict(sha256='R'))
    assert M.part_lane('step2', 'hal-1', log=lambda *a: None) == 0


# ---------------------------------------------------------------------------
# the lock

def _planted_lock() -> dict:
    return dict(arm_order=list(M.ARM_NAMES), arms=[s.record() for s in M.ARMS],
                depletions={k: dict(bouton_ves_p=p, bouton_tau_r=t) for k, (p, t) in M.DEPLETIONS.items()},
                bounds={k: dict(kws=dict(v)) for k, v in M.BOUNDS.items()}, runner=dict(pulses=dict(P.PULSES)),
                classes=dict(bars=dict(M.BARS), adds_bar=M.ADDS_BAR, step2_bar=M.STEP2_BAR,
                             takes_back_bar=M.TAKES_BACK_BAR, improve_se=M.IMPROVE_SE),
                reads=M.reads_record(), quoted=dict(values=M.QUOTED, tol=M.QUOTED_TOL),
                open_points=[dict(p) for p in M.OPEN_POINTS],
                identity=dict(checks=[dict(arm=s.name) for _, s, _, _ in M.IDENTITY]))


def test_lock_constants_and_refusals(tmp_path):
    lock = _planted_lock()
    M.check_lock_constants(lock)
    for edit in (lambda x: x['arm_order'].pop(), lambda x: x['arms'][0]['kws'].update(bouton_ves_p=0.049),
                 lambda x: x['bounds']['a500t']['kws'].update(kc_accom_k=5.42),
                 lambda x: x['classes'].update(step2_bar=0.03), lambda x: x['quoted']['values'].update(flies={}),
                 lambda x: x['open_points'].pop(), lambda x: x['identity']['checks'].pop()):
        bad = json.loads(json.dumps(lock))
        edit(bad)
        with pytest.raises(ValueError):
            M.check_lock_constants(bad)
    with pytest.raises(PermissionError):
        M.require_lock(copy=tmp_path / 'none.json', shared=tmp_path / 'none.json')
    p = tmp_path / 'E181_lock.json'
    p.write_text('{}')
    with pytest.raises(PermissionError):
        M.require_lock(copy=p, shared=p)


def test_lock_written_once_and_before_anything_else(monkeypatch, tmp_path):
    res = tmp_path / 'results'
    res.mkdir()
    monkeypatch.setattr(M, 'out_dir', lambda: res)
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E181_lock.json')
    rec = dict(experiment=M.EXPERIMENT, x=1)
    rec['sha256'] = P._lock_sha(rec)
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(rec))
    # a draft first, then the lock over it
    d = M.make_lock(draft=True, log=lambda *a: None)
    assert d['draft'] and not (res / 'lock.json').exists()
    M.make_lock(log=lambda *a: None)
    assert (tmp_path / 'E181_lock.json').read_bytes() == (res / 'lock.json').read_bytes()
    assert M.make_lock(log=lambda *a: None)['sha256'] == rec['sha256']
    with pytest.raises(RuntimeError):
        M.make_lock(draft=True, log=lambda *a: None)
    other = dict(rec, x=2)
    other['sha256'] = P._lock_sha(other)
    monkeypatch.setattr(M, 'lock_contents', lambda log=print: dict(other))
    with pytest.raises(RuntimeError):
        M.make_lock(log=lambda *a: None)
    # the lock comes before step 0, identities, reads and scores
    (tmp_path / 'E181_lock.json').unlink()
    (res / 'lock.json').unlink()
    (res / 'step0.json').write_text('{}')
    with pytest.raises(PermissionError):
        M.make_lock(log=lambda *a: None)


def test_committed_skeleton_is_a_draft_or_the_lock():
    lk = json.loads(M.LOCK_COPY.read_text())
    if lk.get('draft'):
        assert lk['experiment'] == M.EXPERIMENT
    else:
        M.check_lock_constants(lk)
        assert lk['sha256'] == P._lock_sha(lk)


# ---------------------------------------------------------------------------
# step 0

def _rows(name_cols: dict, vals: dict, wirings=W8) -> list:
    return [dict(name_cols, wiring=w, **vals) for w in wirings]


def test_record_values_from_planted_tables():
    v = dict(stage=1.0, downstream=1.1, pn_dendrite=0.9, pn_bouton=1.2, kc_claw=0.95, kc_soma=1.01)
    e175 = pd.DataFrame(_rows(dict(arm='fitted', window='record', pn_window='lab', half='held'), v)
                        + _rows(dict(arm='fitted', window='early', pn_window='lab', half='held'), dict(v, stage=9.0))
                        + _rows(dict(arm='fitted@0.5s', window='record', pn_window='lab', half='held'),
                                dict(v, stage=0.9)))
    e176 = pd.DataFrame(_rows(dict(arm='calyx1000-a500t', panel='megamat', pulse='flies', half='held'), v, T4)
                        + _rows(dict(arm='calyx1000-a500t-p05', panel='megamat', pulse='0.5 s', half='held'),
                                dict(v, kc_soma=0.97)))
    e177 = pd.DataFrame(_rows(dict(name='E177:fitted-dep0.01@record', pulse='flies', half='held', views='measure'), v)
                        + _rows(dict(name='E177:fitted-dep0.01@record', pulse='flies', half='held', views='all'),
                                dict(v, stage=5.0))
                        + _rows(dict(name='E177:fitted-dep0.01-p05@record', pulse='half', half='held',
                                     views='measure'), dict(v, stage=0.929)))
    e178 = pd.DataFrame(_rows(dict(name='BK-a3141-g1', view='record', half='held', pulse='flies'), dict(v, stage=0.975))
                        + [dict(name='BK-a3141-g1', view='record', half='held', pulse='flies', wiring='common',
                                **dict(v, stage=7.0))]
                        + _rows(dict(name='BK-a3141-g1', view='pn-record', half='held', pulse='flies'), dict(v, stage=3.0)))
    lock178 = dict(half_second=dict(values=dict(BK_a3141_g1={w: dict(v, stage=0.947) for w in W8})))
    out = M.record_values({M.E175_RESULTS: e175, M.E176_RESULTS: e176, M.E177_RESULTS: e177, M.E178_RESULTS: e178},
                          lock178)
    assert M._t_mean(out['fitted']['flies'], 'stage', T4) == 1.0 and M._t_mean(out['fitted']['half'], 'stage', T4) == 0.9
    assert set(out['calyx1000-a500t']['flies']) == set(T4) and out['calyx1000-a500t']['half']['P3']['kc_soma'] == 0.97
    assert out['fitted-dep0.01']['flies']['M3']['stage'] == 1.0 and out['fitted-dep0.01']['half']['P3']['stage'] == 0.929
    assert set(out['BK-a3141-g1']['flies']) == set(W8) and out['BK-a3141-g1']['flies']['P3']['stage'] == 0.975
    assert out['BK-a3141-g1']['half']['P4']['stage'] == 0.947 and out['family']['flies'] == {}


def test_largest_counts():
    r175 = pd.DataFrame([dict(arm='family', panel='apl16', pulse=2.0, max_count_off=c, wiring=w)
                         for c, w in zip(range(230, 238), W8)]
                        + [dict(arm='family', panel='megamat', pulse=3.0, max_count_off=999, wiring='P3')])
    out = M.largest_counts({M.E175_RESULTS: r175})
    assert out['family'] == 237.0 and out['fitted'] is None and out['calyx1000-a500t'] is None


def test_quoted_check():
    vals = {'fitted': dict(flies={w: dict(stage=1.0094, kc_soma=0.980, pn_bouton=1.140) for w in T4},
                           half={w: dict(stage=0.934, kc_soma=0.961) for w in T4})}
    q = {'flies': {'stage': 0.856}, 'fitted': {'stage@flies': 1.009, 'stage@half': 0.934, 'kc_soma@flies': 0.980,
                                                'max_count_off': 334}}
    c = M.quoted_check(vals, {'fitted': 334.0}, dict(stage=0.8564), T4, q)
    assert c['all_within'] and c['rows_within'] == {'flies': True, 'fitted': True}
    c = M.quoted_check(vals, {'fitted': 334.0}, dict(stage=0.8575), T4, q)
    assert not c['all_within'] and not c['others_within'] and c['cell_within']
    # the cell's row gates the arms at 3141 only
    q2 = dict(q, **{'BK-a3141-g1': {'stage@flies': 0.975}})
    vals2 = dict(vals, **{'BK-a3141-g1': dict(flies={w: dict(stage=0.9775) for w in T4})})
    c = M.quoted_check(vals2, {'fitted': 334.0}, dict(stage=0.8564), T4, q2)
    assert c['others_within'] and not c['cell_within'] and not c['all_within']
    # a value missing does not return
    c = M.quoted_check({}, {}, None, T4, q)
    assert not c['others_within']


def test_quoted_values_are_the_entrys():
    assert M.QUOTED['BK-a3141-g1'] == {'stage@half': 0.947, 'stage@flies': 0.975, 'kc_soma@half': 1.033,
                                       'kc_soma@flies': 1.125, 'pn_bouton@flies': 0.985}
    assert M.QUOTED['flies'] == {'stage': 0.856, 'kc_soma': 0.970, 'pn_bouton': 0.817}
    assert M.QUOTED['fitted']['stage@flies'] == 1.009 and M.QUOTED['fitted-dep0.01']['stage@flies'] == 1.000
    assert M.QUOTED_TOL == 0.001 and M.CELL_ROWS == ('BK-a3141-g1',)


def test_e178_record_state():
    from experiments import E178_additive_term_pulses as E178
    cells = ['BK_a3141_g1', 'BK_a3141_g0p36']
    tags = [P.read_tag(pt) for pt in E178.planned_reads('M')] + [P.read_tag(pt) for pt in E178.planned_reads('P', cells)]
    reads = pd.DataFrame(dict(tag=tags))
    c = dict(part_p_named=True, part_p_cells=cells, identity_of_reads=dict(n_reads=96), outcome='b',
             classes=dict(BK_a3141_g1=dict(e139=dict(cls="one stage at another's cost"))))
    s = M.e178_record_state(reads, c)
    assert s['complete'] and s['of_record'] and s['n_planned'] == 96 and s['cell_class'] == "one stage at another's cost"
    s = M.e178_record_state(reads.iloc[:-1], c)
    assert not s['complete'] and not s['of_record'] and s['n_missing'] == 1
    s = M.e178_record_state(reads, dict(c, identity_of_reads=dict(n_reads=90)))
    assert s['complete'] and not s['of_record']
    s = M.e178_record_state(reads, dict(c, part_p_named=False))
    assert not s['of_record']


# ---------------------------------------------------------------------------
# the classes

def _F():
    from experiments import E136_stage_population_fit as F
    return F


def test_apply_bar():
    c = dict(cls='holds', improves=True, megamat=dict(change=-0.025), reasons=[])
    out = M.apply_bar(c, 0.030)
    assert out['cls'] == 'does not improve' and not out['improves'] and out['cls_without_bar'] == 'holds'
    assert not out['under_bar'] and 'bar' in out['reasons'][-1]
    out = M.apply_bar(c, 0.020)
    assert out['cls'] == 'holds' and out['improves'] and out['under_bar']
    for cls in ('megamat only', "one stage at another's cost", "strength at another view's cost"):
        assert M.apply_bar(dict(c, cls=cls), 0.03)['cls'] == 'does not improve'
    assert M.apply_bar(dict(c, cls='no class'), 0.03)['cls'] == 'no class'
    assert M.apply_bar(dict(c, cls='does not improve', megamat=dict(change=0.1)), 0.03)['cls'] == 'does not improve'


def _vals(stage, soma, ws=W8):
    return {w: dict(stage=stage, downstream=stage, pn_dendrite=0.9, pn_bouton=1.0, kc_claw=0.95, kc_soma=soma)
            for w in ws}


def test_takes_back():
    F = _F()
    sp = dict(kc_soma=0.06)
    fam, cell = _vals(1.19, 1.015), _vals(0.975, 1.125)
    r = M.takes_back(F, _vals(0.99, 1.05), fam, cell, _vals(0.99, 1.05), fam, sp, sp, T4)
    assert r['takes_back'] and abs(r['megamat_above_cell'] - 0.015) < 1e-12
    # megamat above the cell's by more than 0.020
    assert not M.takes_back(F, _vals(1.0, 1.05), fam, cell, _vals(1.0, 1.05), fam, sp, sp, T4)['takes_back']
    # the somata worse on strength, or on every view
    assert not M.takes_back(F, _vals(0.98, 1.09), fam, cell, _vals(0.98, 1.05), fam, sp, sp, T4)['takes_back']
    assert not M.takes_back(F, _vals(0.98, 1.05), fam, cell, _vals(0.98, 1.09), fam, sp, sp, T4)['takes_back']
    assert M.takes_back(F, None, fam, cell, None, fam, sp, sp, T4)['status'] == P.NOT_READ


def _S(mega, flags=None, spreads=None):
    refs = {'family': 'fam', 'fitted': 'fit', 'fitted-dep0.01': 'dep', 'BK-a3141-g1': 'cell'}
    return dict(refs=refs, arm_names={a: f'E181:{a}@record' for a in M.ARM_NAMES}, mega=mega,
                flags=flags or {}, spreads=spreads or dict(stage=0.03, kc_soma=0.06), guard={}, g_pv={}, pv={},
                g_spreads={})


def _have(*arms, panels=('megamat', 'apl16'), ws=T4):
    return {P.read_tag(P.ReadPt(a, p, w)) for a in arms for p in panels for w in ws}


def _apl_rows(arm, late, mx, ws=T4):
    return [dict(arm=arm, panel='apl16', wiring=w, late_share_off=late, max_count_off=mx) for w in ws]


def test_step2_record():
    F = _F()
    s = M.parse_spec('fitted-dep0.01-ceil3')
    mega = {'E181:fitted-dep0.01-ceil3@record': _vals(1.01, 1.0), 'dep': _vals(1.0, 0.98), 'fam': _vals(1.19, 1.015),
            'fit': _vals(1.009, 0.98)}
    have = _have('fitted-dep0.01-ceil3', 'fitted-dep0.01') | _have('family', panels=('megamat',))
    reads = pd.DataFrame(_apl_rows('fitted-dep0.01-ceil3', 0.1, 20) + _apl_rows('fitted-dep0.01', 0.5, 241))
    r = M.step2_record(F, s, _S(mega), have, set(), 79, reads, STAGES)
    assert r['status'] == 'read' and r['passes'] and r['reference'] == 'fitted-dep0.01'
    assert r['bounds_late']['bounds'] and 'somata_vs_family' in r
    # not read without the base's reads; a failed hold; megamat above its base's; not bounding; a band left
    assert M.step2_record(F, s, _S(mega), _have('fitted-dep0.01-ceil3'), set(), 79, reads, STAGES)['passes'] is None
    bad = {P.read_tag(P.ReadPt('fitted-dep0.01-ceil3', 'apl16', 'P3'))}
    assert M.step2_record(F, s, _S(mega), have, bad, 79, reads, STAGES)['status'] == P.HOLD_FAILS
    m2 = dict(mega, **{'E181:fitted-dep0.01-ceil3@record': _vals(1.03, 1.0)})
    assert not M.step2_record(F, s, _S(m2), have, set(), 79, reads, STAGES)['passes']
    r2 = pd.DataFrame(_apl_rows('fitted-dep0.01-ceil3', 0.1, 90) + _apl_rows('fitted-dep0.01', 0.5, 241))
    assert not M.step2_record(F, s, _S(mega), have, set(), 79, r2, STAGES)['passes']
    fl = {'E181:fitted-dep0.01-ceil3@record': {'P3': 'APL-on response rate'}, 'dep': {}}
    r = M.step2_record(F, s, _S(mega, fl), have, set(), 79, reads, STAGES)
    assert not r['passes'] and r['leaves_band'] == ['P3']
    # a depletion arm whose somata are worse than the family's beyond their spread
    d = M.parse_spec('BK-a3141-g1-dep0.01')
    m3 = {'E181:BK-a3141-g1-dep0.01@record': _vals(0.97, 1.10), 'cell': _vals(0.975, 1.125), 'fam': _vals(1.19, 1.015)}
    h3 = _have('BK-a3141-g1-dep0.01', 'BK-a3141-g1') | _have('family', panels=('megamat',))
    r = M.step2_record(F, d, _S(m3), h3, set(), 79, pd.DataFrame(), STAGES)
    assert not r['passes'] and 'bounds_late' not in r and r['somata_vs_family']['worse_than_spread']


def test_step2_rule():
    recs = {a: dict(status='read', passes=True, megamat_T=1.0 - i / 100) for i, a in enumerate(M.ARM_NAMES)}
    r = M.step2_rule(recs)
    # the arms at 3141 first, the lowest megamat first; at most five
    assert r['named'] and r['arms'] == ['BK-a3141-g1-a500t', 'BK-a3141-g1-ceil3', 'BK-a3141-g1-dep0.03',
                                        'BK-a3141-g1-dep0.01', 'fitted-dep0.01-a500t']
    assert r['n_reads'] == 120 and len(r['not_named']) == 5
    recs['BK-a3141-g1-a500t'] = dict(status=P.HOLD_FAILS, passes=False, reasons=['a hold fails on T'])
    recs['fitted-ceil3'] = dict(status='read', passes=False, megamat_T=0.5, reasons=['x'])
    r = M.step2_rule(recs)
    assert 'BK-a3141-g1-a500t' not in r['arms'] and 'fitted-ceil3' in r['failing']
    recs['fitted-dep0.02'] = dict(status=P.NOT_READ)
    r = M.step2_rule(recs)
    assert not r['named'] and r['arms'] == [] and r['waits'] == ['fitted-dep0.02']


def test_step3p_rule():
    half = {'fitted-ceil3-p05': dict(status='read', e139=dict(status='read', improves=True)),
            'fitted-a500t-p05': dict(status='read', e139=dict(status='read', improves=False)),
            'BK-a3141-g1-ceil3-p05': dict(status=P.NOT_READ)}
    r = M.step3p_rule(['fitted-ceil3', 'fitted-a500t', 'BK-a3141-g1-ceil3'], half)
    assert r['arms'] == ['fitted-ceil3'] and r['n_reads'] == 24
    assert r['decided'] == {'fitted-ceil3': True, 'fitted-a500t': True, 'BK-a3141-g1-ceil3': False}


def _cell(adds=False, tb=False, cls='does not improve', panels=True, status='read'):
    return dict(status=status, adds=dict(status='read', adds=adds), takes_back=dict(status='read', takes_back=tb),
                e139=dict(status='read', cls=cls), panels_read=panels)


def test_letter_of():
    names = [s.name for s in M.CELL_ARMS]
    base = {a: _cell() for a in names}
    assert M.letter_of(False, base, [], True)['letter'] == 'z'
    assert M.letter_of(True, base, [], True, waits=['family_megamat_P3'])['letter'] is None
    assert M.letter_of(True, base, [], True)['letter'] == 'c'
    # (a): adds and holds with its panels
    x = dict(base, **{names[0]: _cell(adds=True, tb=True, cls='holds')})
    L = M.letter_of(True, x, [names[0]], True)
    assert L['letter'] == 'a' and L['arms'] == [names[0]] and L['beside'] == []
    # (b): takes back the cost, a panel or a view pays
    x = dict(base, **{names[1]: _cell(tb=True, cls='megamat only')})
    assert M.letter_of(True, x, [names[1]], True)['pays'][names[1]]['reading'] == 'a panel pays'
    x = dict(base, **{names[1]: _cell(tb=True, cls="strength at another view's cost")})
    assert M.letter_of(True, x, [names[1]], True)['letter'] == 'b'
    # a stage pays is not (b): the gap, in fixed words
    x = dict(base, **{names[1]: _cell(tb=True, cls="one stage at another's cost")})
    L = M.letter_of(True, x, [names[1]], True)
    assert L['letter'] is None and L['gap'][0]['arm'] == names[1] and 'waits' not in L
    # takes it back on megamat, not among step 2's arms and its panels not read: the gap's words, no wait
    x = dict(base, **{names[2]: _cell(tb=True, cls='improves (held-out panels not all read)', panels=False)})
    L = M.letter_of(True, x, [], True)
    assert L['letter'] is None and 'waits' not in L and L['gap'][0]['words'] == M.GAP_WORDS[
        'improves (held-out panels not all read)']
    # a reading not read yet waits; a failed hold does not
    x = dict(base, **{names[3]: dict(status=P.NOT_READ)})
    assert M.letter_of(True, x, [], False)['waits'] == [names[3]]
    x = dict(base, **{names[3]: dict(status=P.HOLD_FAILS)})
    assert M.letter_of(True, x, [], True)['letter'] == 'c'
    # adds without taking it back, outside step 2 and its panels unread: (c), the arm among the adders
    x = dict(base, **{names[0]: _cell(adds=True, cls='improves (held-out panels not all read)', panels=False)})
    L = M.letter_of(True, x, [], True)
    assert L['letter'] == 'c' and L['adders'] == [dict(arm=names[0], cls='improves (held-out panels not all read)')]


def test_beside_letters():
    def rec(cls='holds', free=None, bounds=None, panels=True, status='read'):
        r = dict(status=status, e139=dict(status='read', cls=cls), panels_read=panels)
        if free is not None:
            r['free'] = dict(free=free)
        if bounds is not None:
            r['bounds_late'] = dict(bounds=bounds)
        return r

    flies = {'fitted-ceil3': rec('does not improve', free=True, bounds=True),
             'fitted-a500t': rec('does not improve', free=False, bounds=True),
             'fitted-dep0.01-ceil3': rec('holds', bounds=True), 'fitted-dep0.01-a500t': rec('holds', bounds=False),
             'fitted-dep0.01-r0.2': rec('holds'), 'fitted-dep0.02': rec('megamat only', panels=False),
             'BK-a3141-g1-dep0.03': dict(status=P.HOLD_FAILS)}
    half = {'fitted-ceil3-p05': rec('holds'), 'fitted-a500t-p05': rec('does not improve')}
    b = M.beside_letters(flies, half, ['fitted-ceil3', 'fitted-a500t'])
    assert b['d'] == ['fitted-ceil3'] and b['e'] == ['fitted-dep0.01-ceil3']
    assert b['e_read'] == {'fitted-dep0.01-ceil3': True, 'fitted-dep0.01-a500t': False}
    # 'megamat only' cannot become 'holds' whatever panels are still to be read (notes/E181_rulings.md, edit 3)
    assert b['f'] is True and b['g'] is False and b['h'] == ['fitted-ceil3']
    assert b['i'] == {'flies': ['BK-a3141-g1-dep0.03'], 'half': []}


# ---------------------------------------------------------------------------
# part I's record, the rulings, the names, the archive

def test_identity_summary():
    lock = dict(sha256='L')
    rows = []
    for chk in M.IDENTITY_CHECKS:
        c, n = chk.split('|')
        rows += [dict(check=c, name=n, kind='gate', gate=True, item='on spike_counts', differ=0, seconds=1.0,
                      peak_rss_gb=2.0),
                 dict(check=c, name=n, kind='window', gate=False, item='on bouton_record_win', differ=0, value=0.0),
                 dict(check=c, name=n, kind='beside', gate=False, item='arm kwargs', differ=0)]
    tab = pd.DataFrame(rows)
    s = M.identity_summary(tab, lock)
    assert s['complete'] and s['exact'] and s['windows_equal'] and s['all_equal']
    t2 = tab.copy()
    t2.loc[1, 'differ'] = 1
    s = M.identity_summary(t2, lock)
    assert s['exact'] and not s['windows_equal'] and len(s['windows_differ']) == 1
    t3 = tab.copy()
    t3.loc[0, 'differ'] = 3
    assert not M.identity_summary(t3, lock)['exact']
    assert not M.identity_summary(tab.iloc[3:], lock)['complete']


def test_definition_rows():
    s = M.make_spec('calyx1000', bound='a500t')
    info = dict(arm_kws=dict(kc_accom_k=M.ACCOM_K, kc_accom_tau=0.5), z=dict(aplpn=0.0, inhadd=3.46))
    rows = M.definition_rows(s, dict(aplpn=0.0, inhadd=3.46), info, dict(check='e176'))
    assert [r['differ'] for r in rows] == [0, 0] and all(r['kind'] == 'beside' for r in rows)
    rows = M.definition_rows(s, dict(aplpn=0.1, inhadd=3.46), dict(info, arm_kws={}), dict(check='e176'))
    assert [r['differ'] for r in rows] == [2, 1]
    assert M.definition_rows(s, {}, {}, {})[0]['value'] == 'not in the saved run'


def test_identity_record_refusals(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    lock, dg = dict(sha256='L'), 'a' * 64
    with pytest.raises(PermissionError):
        M.identity_record(lock, dg)
    _, jp = M.identity_paths(dg)
    good = dict(code_state=dict(digest=dg), lock_sha256='L', complete=True, exact=True, windows_equal=True,
                hold_same_point=True, spikes_equal=True)
    jp.write_text(json.dumps(good))
    assert M.identity_record(lock, dg)['exact']
    jp.write_text(json.dumps(dict(good, exact=False)))
    with pytest.raises(RuntimeError):
        M.identity_record(lock, dg)
    jp.write_text(json.dumps(dict(good, windows_equal=False)))
    with pytest.raises(PermissionError):
        M.identity_record(lock, dg)
    jp.write_text(json.dumps(good))
    r = M.require_identity_of_reads(lock, pd.DataFrame(dict(tag=['x'], code_digest=[dg])))
    assert r['exact'] and r['digests'][dg]['n_reads'] == 1
    with pytest.raises(PermissionError):
        M.require_identity_of_reads(lock, pd.DataFrame(dict(tag=['x'], code_digest=[None])))


def test_rulings(monkeypatch, tmp_path):
    lock = dict(sha256='L')
    ok = dict(lock_sha256='L', planner='a planner', points={p['id']: 'stands' for p in M.OPEN_POINTS})
    M.check_rulings(ok, lock)
    for bad in (dict(ok, lock_sha256='X'), dict(ok, planner=''), dict(ok, points={})):
        with pytest.raises(PermissionError):
            M.check_rulings(bad, lock)
    monkeypatch.setattr(M, 'require_lock', lambda: lock)
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'RULINGS_COPY', tmp_path / 'E181_rulings.json')
    src = tmp_path / 'src.json'
    src.write_text(json.dumps(ok))
    M.make_rulings_record(src, log=lambda *a: None)
    assert (tmp_path / 'E181_rulings.json').read_bytes() == (tmp_path / 'rulings.json').read_bytes()
    src.write_text(json.dumps(dict(ok, planner='another')))
    with pytest.raises(RuntimeError):
        M.make_rulings_record(src, log=lambda *a: None)


def test_open_points_are_complete():
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids))
    assert all(p['point'] and p['chosen'] and p['why'] for p in M.OPEN_POINTS)
    assert {'identity_gate', 'e178_score_of_record', 'combined_reference', 'letter_gap', 'b_pays', 'gate_bar'} <= set(ids)


def test_names():
    assert M.variant_name('fitted-ceil3') == 'E181:fitted-ceil3@record'
    assert M.parse_variant_name('E181:fitted-ceil3@record') == 'fitted-ceil3'
    with pytest.raises(ValueError):
        M.parse_variant_name('E178:fitted-ceil3@record')
    assert M._arm_of('E177:fitted-dep0.01@record') == 'fitted-dep0.01' and M._arm_of('A1') == 'A1'
    assert M.ref_names('flies') == {'family': 'E175:family@record', 'fitted': 'E175:fitted@record',
                                    'fitted-dep0.01': 'E177:fitted-dep0.01@record',
                                    'BK-a3141-g1': 'E178:BK-a3141-g1@record'}
    assert M.ref_names('half') == {'family': 'family', 'fitted': 'A1', 'fitted-dep0.01':
                                   'E177:fitted-dep0.01-p05@record', 'BK-a3141-g1': 'BK_a3141_g1'}


def test_write_variants_from_run_json(monkeypatch, tmp_path):
    tag = 'fitted-dep0.01-a500t_megamat_P3'
    d = dict(tag=tag, reading='read', model='E175 runner', z=dict(aplpn=-1.86, kckc=1.17, inhadd=3.48, inhsc=0.09),
             params=dict(fixed_thr=12.345678901234567, wAPLKC_scale=0.5), params_off=dict(fixed_thr=12.3),
             arm_kws=dict(bouton_ves_p=0.01, bouton_tau_r=1.0, kc_accom_k=M.ACCOM_K, kc_accom_tau=0.5),
             model_kws=dict(pn_inhadd=1017.0, pn_inhsc=400.0), pulse=3.0, timing=dict(time_stim_end=3.0, time_end=3.25),
             hold=dict(thr_factor=0.25, apl_factor=1.5, target_on=2694, target_off=5939, at_bound_thr=False,
                       at_bound_apl=False, n_sims=31))
    (tmp_path / 'read').mkdir()
    (tmp_path / 'read' / f'{tag}_run.json').write_text(json.dumps(d))
    row = dict(tag=tag, fixed_thr=12.35, rate_on=0.1, max_count_off=60, host='hal')
    monkeypatch.setattr(M, 'reads_table', lambda root=None: pd.DataFrame([row]))
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    v = M.write_variants(tmp_path)
    r = v.iloc[0]
    assert r.fixed_thr == 12.345678901234567 and r.kc_accom_k == M.ACCOM_K and r.bouton_ves_p == 0.01
    assert r.base == 'fitted' and r.depletion == 'dep0.01' and r.bound == 'a500t' and r.rate_on == 0.1
    assert r.hold_n_sims == 31 and r.pn_inhadd == 1017.0 and (tmp_path / 'variants.csv').exists()
    (tmp_path / 'read' / 'fitted-ceil3_megamat_P4_run.json').write_text(json.dumps(dict(tag='fitted-ceil3_megamat_P4')))
    with pytest.raises(RuntimeError):
        M.write_variants(tmp_path)


def test_cli_refusals():
    with pytest.raises(SystemExit):
        M.main(['--part', 'step1'])
    with pytest.raises(SystemExit):
        M.main(['--part', 'score', '--draft'])
    with pytest.raises(SystemExit):
        M.main(['--part', 'rulings'])
    with pytest.raises(SystemExit):
        M.main(['--part', 'M'])


# ---------------------------------------------------------------------------
# the score's halves (the shortcut reading against all the flies kept beside the held-out half)

class _FakeF:
    """E136's score functions, planted: runs on T only for 'tonly', on the eight for 'eight'."""
    WIRINGS, T_WIRINGS = W8, T4

    def __init__(self):
        self.calls = []

    def score_megamat(self, name, stages, half, ws, views='measure'):
        self.calls.append((name, half, tuple(ws), views))
        if name == 'tonly' and tuple(ws) != T4:
            return None
        if name == 'none':
            return None
        off = {'held': 0.0, None: 0.1, 'fit': 0.2}[half] + (0.5 if views is None else 0.0)
        sc = dict(stage_error=1.0 + off, stage_error_downstream=0.9 + off,
                  **{f'{s}_error': 0.8 + off for s in STAGES})
        for i, w in enumerate(ws):
            sc[f'stage_error_{w}'] = 1.0 + off + i / 100
            sc[f'stage_error_downstream_{w}'] = 0.9
            sc.update({f'{s}_error_{w}': 0.8 + off for s in STAGES})
        return sc

    @staticmethod
    def megamat_values(sc, stages, wirings):
        from experiments import E136_stage_population_fit as F
        return F.megamat_values(sc, stages, wirings)


def test_score_on_falls_back_to_t():
    F = _FakeF()
    sc, ws = M.score_on(F, 'eight', STAGES)
    assert ws == W8 and sc['stage_error'] == 1.0
    sc, ws = M.score_on(F, 'tonly', STAGES, None)
    assert ws == T4 and sc['stage_error'] == 1.1
    assert M.score_on(F, 'none', STAGES) == (None, ())
    assert M.common_of(F.score_megamat('eight', STAGES, 'fit', W8), STAGES) == dict(
        stage=1.2, downstream=1.1, **{s: 0.8 + 0.2 for s in STAGES})


def test_halves_kept_in_score_megamat_rows():
    assert M.HALVES == ('held', None, 'fit')
    F = _FakeF()
    halves, guard = {}, {}
    for n in ('E181:fitted-ceil3@record', 'E175:fitted@record'):
        halves[n] = {}
        for half in M.HALVES:
            sc, ws = M.score_on(F, 'tonly' if n.startswith('E181') else 'eight', STAGES, half)
            halves[n][half or 'all'] = dict(values=F.megamat_values(sc, STAGES, ws), wirings=list(ws),
                                            common=M.common_of(sc, STAGES))
        sc, ws = M.score_on(F, 'tonly' if n.startswith('E181') else 'eight', STAGES, 'held', views=None)
        guard[n] = F.megamat_values(sc, STAGES, ws)
    rows = pd.DataFrame(M.megamat_rows('flies', dict(halves=halves, guard=guard)))
    m = rows[rows.views == 'measure']
    assert set(m.half) == {'held', 'all', 'fit'}
    a = m[(m.name == 'E181:fitted-ceil3@record') & (m.half == 'all')]
    assert set(a.wiring) == set(T4) | {'common'} and set(a.scored_on) == {'T'} and set(a.arm) == {'fitted-ceil3'}
    assert a[a.wiring == 'common'].stage.iloc[0] == 1.1 and a[a.wiring == 'P3'].stage.iloc[0] == 1.1
    r = m[(m.name == 'E175:fitted@record') & (m.half == 'all')]
    assert len(r) == 9 and set(r.scored_on) == {'eight'} and set(r.arm) == {'fitted'}
    g = rows[rows.views == 'all']
    assert set(g.half) == {'held'} and 'common' not in set(g.wiring) and abs(g.stage.min() - 1.5) < 1e-12


def test_record_values_against_all_the_flies():
    v = dict(stage=1.0, downstream=1.1, pn_dendrite=0.9, pn_bouton=1.2, kc_claw=0.95, kc_soma=1.01)
    e178 = pd.DataFrame(_rows(dict(name='BK-a3141-g1', view='record', half='held', pulse='flies'), v)
                        + _rows(dict(name='BK-a3141-g1', view='record', half='all', pulse='flies'), dict(v, stage=0.9)))
    e175 = pd.DataFrame(_rows(dict(arm='fitted', window='record', pn_window='lab', half='all'), dict(v, stage=0.8)))
    lock178 = dict(half_second=dict(values=dict(BK_a3141_g1={w: dict(v, stage=0.947) for w in W8})))
    out = M.record_values({M.E175_RESULTS: e175, M.E178_RESULTS: e178}, lock178, half='all')
    assert out['BK-a3141-g1']['flies']['P3']['stage'] == 0.9 and out['BK-a3141-g1']['half'] == {}
    assert out['fitted']['flies']['P3']['stage'] == 0.8
    assert M.record_values({M.E175_RESULTS: e175}, lock178)['fitted']['flies'] == {}
    assert M.path_diffs(out['fitted']['flies'], {w: dict(stage=0.7) for w in T4}, ('stage', 'kc_soma'), T4) == \
        dict(stage=pytest.approx(0.1), kc_soma=None)


# ---------------------------------------------------------------------------
# the rulings on the lock's open points (notes/E181_rulings.md), edit 1: the lock's texts

def test_edit1_outcomes_realism_gate():
    o = M.OUTCOMES
    assert '1 in 6' in o['a'] and '1 in 4' in o['b'] and '1 in 2' in o['c']
    assert 'accommodation 1 in 2, the ceiling 1 in 5' in o['d'] and '1 in 5' in o['e'] and '1 in 2' in o['f']
    assert '1 in 3' in o['g'] and '1 in 8' in o['h']
    assert o['c'].startswith("No arm at 3141 takes back the somata's cost (1 in 2).")
    assert 'No base is named.' in o['a'] and 'The note names what pays.' in o['b']
    assert 'every release probability' in M.REALISM_TEXT and "Tom's and Yang's to weigh" in M.REALISM_TEXT
    assert M.GATE_TEXT.endswith('No bound and no base is named.')
    assert 'in no class and no letter' in M.DESCRIPTIONS_TEXT
    assert set(o) == set(M.OUTCOME_ORDER) | set(M.OUTCOMES_BESIDE)
    M.check_lock_constants(_planted_lock())


def test_edit1_the_lock_record_takes_them():
    lk = json.loads(M.LOCK_COPY.read_text())
    if lk.get('draft'):
        pytest.skip("the lock's record is not made yet")
    assert lk['outcomes'] == M.OUTCOMES and lk['realism'] == M.REALISM_TEXT and lk['gate'] == M.GATE_TEXT
    assert lk['descriptions'] == M.DESCRIPTIONS_TEXT


# ---------------------------------------------------------------------------
# edit 2: part I's hold to a relative 1e-12 and its spike times

# E180's first record's three last-bit pairs (identity_6f480d376b46, the family's hold on megamat, P3, APL on; this
# path on viki, E175's read on hal), as the ruling on E180's part I writes them
FIRST_RECORD_PAIRS = {'wAPLKC_scale': (0.27559259822210208, 0.27559259822210214),
                      'wKCAPL_scale': (0.00015911812830367512, 0.00015911812830367514),
                      'wPNAPL_scale': (0.00074916204279478816, 0.00074916204279478827)}
_BASE = dict(check='e177', name='fitted-dep0.01', wiring='P3', against='E177:fitted-dep0.01_megamat_P3',
             ref_host='hal', ref_time='2026-12-12 10:00', host='viki')


def _hold_by_item(hold, info):
    return {r['item']: r for r in M.hold_rows(hold, info, _BASE)}


def test_edit2_hold_rows_last_bits():
    mine = dict(params={k: a for k, (a, _) in FIRST_RECORD_PAIRS.items()}, params_off={})
    ref = dict(params={k: b for k, (_, b) in FIRST_RECORD_PAIRS.items()}, params_off={})
    mine['params']['fixed_thr'] = ref['params']['fixed_thr'] = 34.457503824764977
    rows = _hold_by_item(mine, ref)
    for k, (a, b) in FIRST_RECORD_PAIRS.items():
        r = rows[f'hold params {k}']
        assert a != b and np.nextafter(a, b) == b
        assert r['differ'] == 0 and r['last_bits'] == 1 and 1e-16 < r['rel_diff'] < 3e-16
        assert r['kind'] == 'hold' and r['gate'] is False and r['value'] == f'{a:.17g} / {b:.17g}'
        assert r['ref_host'] == 'hal' and r['host'] == 'viki'
    r = rows['hold params fixed_thr']
    assert r['differ'] == 0 and r['last_bits'] == 0 and r['rel_diff'] == 0


def test_edit2_hold_rows_tolerance_and_factors():
    x = 140.25
    hold = dict(params=dict(a=x * (1 + 5e-13), b=x * (1 + 2e-12), c=x * (1 + 5e-11), d=1.0, z=0.0),
                params_off=dict(z=0.0), thr_factor=1.2, apl_factor=0.8)
    info = dict(params=dict(a=x, b=x, c=x, e=2.0, z=0.0), params_off=dict(z=0.0), hold=dict(thr_factor=1.2))
    rows = _hold_by_item(hold, info)
    assert rows['hold params a']['differ'] == 0 and rows['hold params a']['last_bits'] == 1
    assert rows['hold params b']['differ'] == 1 and rows['hold params c']['differ'] == 1
    # a parameter on one side only
    assert rows['hold params d']['differ'] == 1 and rows['hold params e']['differ'] == 1
    assert np.isnan(rows['hold params d']['rel_diff'])
    assert rows['hold params z']['differ'] == 0 and rows['hold params_off z']['rel_diff'] == 0
    # a factor's row only where both sides record it
    assert rows['hold thr_factor']['differ'] == 0 and 'hold apl_factor' not in rows
    assert 'hold thr_factor' not in _hold_by_item(dict(hold, thr_factor=None), info)
    assert M.HOLD_PARAM_RTOL == 1e-12 and M.hold_rel_diff(0.0, 0.0) == 0.0 and M.hold_rel_diff(0.0, 1.0) == 1.0


def _identity_rows(hold_rows=(), spikes_differ=0, count_differ=0):
    rows = []
    for chk in M.IDENTITY_CHECKS:
        c, n = chk.split('|')
        b = dict(check=c, name=n, wiring='P3', ref_host='hal', host='hal', seconds=1.0, peak_rss_gb=2.0)
        rows += [dict(b, kind='gate', gate=True, item=f'{cc} {k}', differ=count_differ if c == 'e176' else 0)
                 for cc in ('on', 'off') for k in ('spike_counts', 'responses')]
        rows += [dict(b, kind='window', gate=False, item='on bouton_record_win', differ=0, value=0.0)]
        rows += [dict(b, kind='beside', gate=False, item=f'{cc} spike times add up to the counts', differ=0)
                 for cc in ('on', 'off')]
        rows += [dict(b, kind='beside', gate=False, item=f'{cc} spike times',
                      differ=spikes_differ if c == 'e178' and cc == 'on' else 0) for cc in ('on', 'off')]
        rows += [dict(b, kind='beside', gate=False, item='arm kwargs', differ=0)]
        rows += [dict(r, check=c, name=n) for r in hold_rows]
    return rows


def _write_identity(tmp_path, monkeypatch, tab, dg='a' * 64):
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    lock = dict(sha256='L')
    s = M.identity_summary(pd.DataFrame(tab), lock)
    _, jp = M.identity_paths(dg)
    jp.write_text(json.dumps(dict(s, code_state=dict(digest=dg)), default=float))
    return lock, dg, s


def test_edit2_summary_and_record_with_last_bits(monkeypatch, tmp_path):
    a, b = FIRST_RECORD_PAIRS['wAPLKC_scale']
    hold = M.hold_rows(dict(params=dict(wAPLKC_scale=a, fixed_thr=3.0), params_off={}, thr_factor=1.0),
                       dict(params=dict(wAPLKC_scale=b, fixed_thr=3.0), params_off={}, hold=dict(thr_factor=1.0)),
                       dict(ref_host='hal', host='viki'))
    lock, dg, s = _write_identity(tmp_path, monkeypatch, _identity_rows(hold))
    assert s['complete'] and s['exact'] and s['windows_equal'] and s['hold_same_point'] and s['spikes_equal']
    assert not s['bitwise'] and s['hold_rtol'] == 1e-12 and s['hold_differ'] == []
    assert len(s['last_bits']) == len(M.IDENTITY_CHECKS)
    assert {(x['ref_host'], x['host']) for x in s['last_bits']} == {('hal', 'viki')}
    assert M.identity_record(lock, dg)['exact']
    # every row equal: bitwise
    lock, dg, s = _write_identity(tmp_path, monkeypatch, _identity_rows())
    assert s['bitwise'] and s['last_bits'] == [] and M.identity_record(lock, dg)['bitwise']


def test_edit2_record_refusals(monkeypatch, tmp_path):
    x = 140.25
    beyond = M.hold_rows(dict(params=dict(fixed_thr=x * (1 + 5e-11)), params_off={}),
                         dict(params=dict(fixed_thr=x), params_off={}), {})
    lock, dg, s = _write_identity(tmp_path, monkeypatch, _identity_rows(beyond))
    assert s['exact'] and s['windows_equal'] and not s['hold_same_point'] and s['hold_differ']
    with pytest.raises(PermissionError, match='fixed_thr'):
        M.identity_record(lock, dg)
    lock, dg, s = _write_identity(tmp_path, monkeypatch, _identity_rows(spikes_differ=1))
    assert s['exact'] and not s['spikes_equal'] and s['spikes_differ'][0]['item'] == 'on spike times'
    with pytest.raises(PermissionError, match='spike times'):
        M.identity_record(lock, dg)
    # a differing count is (z)
    lock, dg, s = _write_identity(tmp_path, monkeypatch, _identity_rows(count_differ=2))
    assert not s['exact']
    with pytest.raises(RuntimeError):
        M.identity_record(lock, dg)
    # a record without the flags is refused
    _, jp = M.identity_paths(dg)
    jp.write_text(json.dumps(dict(code_state=dict(digest=dg), lock_sha256='L', complete=True, exact=True,
                                  windows_equal=True)))
    with pytest.raises(PermissionError):
        M.identity_record(lock, dg)


def test_edit2_spike_times_rows():
    assert M.is_spike_times_row('on spike times') and M.is_spike_times_row('off spike times')
    assert not M.is_spike_times_row('on spike times add up to the counts')
    assert not M.is_spike_times_row('hold params fixed_thr')


# ---------------------------------------------------------------------------
# edit 3: the letter once it cannot change, the gap's words, the outcomes beside

def _cell3(adds=False, tb=False, cls='does not improve', panels=True, **e139):
    r = _cell(adds=adds, tb=tb, cls=cls, panels=panels)
    r['e139'].update(e139)
    return r


def test_edit3_letter_no_longer_waits_for_adders():
    names = [s.name for s in M.CELL_ARMS]
    base = {a: _cell3() for a in names}
    x = dict(base, **{names[0]: _cell3(adds=True, cls="one stage at another's cost", panels=False)})
    L = M.letter_of(True, x, [names[1]], True)
    assert L['letter'] == 'c' and L['adders'] == [dict(arm=names[0], cls="one stage at another's cost")]
    # step 2 not named and an arm that adds: waits
    L = M.letter_of(True, x, [], False)
    assert L['letter'] is None and L['to_read'] == [names[0]] and 'step 2 not named' in L['waits'][0]


def test_edit3_b_with_its_panels_unread_and_base_pays():
    names = [s.name for s in M.CELL_ARMS]
    base = {a: _cell3() for a in names}
    arm = _cell3(tb=True, cls='megamat only', panels=False, panel_worse=['apl16/apl16/on'],
                 panel_missing=['validation2/validation2', 'mixtures/control'], guard_worse=[])
    x = dict(base, **{names[1]: arm})
    cell_class = dict(status='read', cls="one stage at another's cost",
                      panel_worse=['validation2/validation2', 'mixtures/control', 'apl16/apl16/on'], guard_worse=[])
    L = M.letter_of(True, x, [], True, cell_class=cell_class)
    assert L['letter'] == 'b' and L['arms'] == [names[1]]
    p = L['pays'][names[1]]
    assert p['reading'] == 'a panel pays' and p['panel_missing'] == ['validation2/validation2', 'mixtures/control']
    assert p['base_pays'] == ['apl16/apl16/on'] and L['cell_class'] == "one stage at another's cost"
    # without the cell's class, base_pays is not read
    assert M.letter_of(True, x, [], True)['pays'][names[1]]['base_pays'] is None
    # the same arm among step 2's arms with a panel unread: waits
    L = M.letter_of(True, x, [names[1]], True)
    assert L['letter'] is None and L['to_read'] == [names[1]] and names[1] in L['waits'][0]
    # a second arm that takes back the cost is listed beside under (b)
    y = dict(x, **{names[2]: _cell3(tb=True, cls='holds')})
    L = M.letter_of(True, y, [], True)
    assert L['letter'] == 'b' and [g['arm'] for g in L['beside']] == [names[2]]
    assert L['beside'][0]['words'] == M.GAP_WORDS['holds']


def test_edit3_gap_words():
    names = [s.name for s in M.CELL_ARMS]
    base = {a: _cell3() for a in names}
    extra = {"one stage at another's cost": dict(stage_worse=['kc_soma']), 'no class': dict(reasons=['a band left']),
             'improves (held-out panels not all read)': {}, 'holds': {}, 'does not improve': {}}
    for cls, words in M.GAP_WORDS.items():
        x = dict(base, **{names[3]: _cell3(tb=True, cls=cls, panels=cls != 'improves (held-out panels not all read)',
                                           **extra[cls])})
        L = M.letter_of(True, x, [], True, step2_failing={names[3]: ['megamat above its base']})
        assert L['letter'] is None and 'waits' not in L, cls
        g = L['gap'][0]
        assert g['words'] == words and L['written'] == f'{names[3]} {words}'
        if cls == "one stage at another's cost":
            assert g['stage_worse'] == ['kc_soma']
        if cls == 'no class':
            assert g['reasons'] == ['a band left']
        if cls == 'improves (held-out panels not all read)':
            assert g['step2_reasons'] == ['megamat above its base']
    assert M.GAP_WORDS['holds'] == "takes back the somata's cost and holds, without adding to the fitted model"


def test_edit3_failed_holds():
    names = [s.name for s in M.CELL_ARMS]
    x = {a: dict(status=P.HOLD_FAILS) for a in names}
    L = M.letter_of(True, x, [], True)
    assert L['letter'] is None and L['all_without_class'] and L['no_class'] == names
    x = dict({a: _cell3() for a in names}, **{names[0]: dict(status=P.HOLD_FAILS)})
    L = M.letter_of(True, x, [], True)
    assert L['letter'] == 'c' and L['no_class'] == [names[0]]


def test_edit3_beside_letters():
    def rec(cls='holds', free=None, bounds=None, panels=True, status='read', tb=None, **tbx):
        r = dict(status=status, e139=dict(status='read', cls=cls), panels_read=panels)
        if free is not None:
            r['free'] = dict(free=free)
        if bounds is not None:
            r['bounds_late'] = dict(bounds=bounds)
        if tb is not None:
            r['takes_back'] = dict(status='read', takes_back=tb, **tbx)
        return r

    flies = {'fitted-ceil3': rec('holds', free=True, bounds=True),
             'fitted-a500t': rec('does not improve', free=True, bounds=False),
             'fitted-dep0.01-r0.2': rec('improves (held-out panels not all read)', panels=False),
             'fitted-dep0.02': rec('megamat only', panels=False),
             'BK-a3141-g1-ceil3': rec("one stage at another's cost", bounds=True, tb=False),
             'BK-a3141-g1-a500t': rec("one stage at another's cost", bounds=False, tb=False),
             'BK-a3141-g1-dep0.01': rec('megamat only', tb=False, megamat_above_cell=0.01,
                                        somata_strength=dict(change=0.2)),
             'BK-a3141-g1-dep0.03': rec('holds', tb=True)}
    half = {'fitted-ceil3-p05': rec('holds'), 'fitted-a500t-p05': rec('holds')}
    b = M.beside_letters(flies, half, ['fitted-ceil3', 'fitted-a500t'])
    assert b['d'] == ['fitted-ceil3', 'fitted-a500t']
    assert b['d_words'] == {'fitted-ceil3': 'free, and bounds the late firing',
                            'fitted-a500t': 'free, without bounding the late firing'}
    # the open class stays None; 'megamat only' without its panels is False
    assert b['f'] is None and b['g'] is False
    assert b['h'] == ['fitted-ceil3', 'fitted-a500t'] and b['h_both'] == ['fitted-ceil3']
    assert b['c_clauses']['late_firing'] == ['BK-a3141-g1-ceil3']
    assert b['c_clauses']['compression'] == ['BK-a3141-g1-dep0.01']
    assert b['c_clauses']['compression_values']['BK-a3141-g1-dep0.01'] == dict(
        megamat_above_cell=0.01, somata_change=0.2, cls='megamat only')


# ---------------------------------------------------------------------------
# edit 4: step 2's order beside, the time course on T

def test_edit4_step2_order_beside():
    arms = [a for a in M.ARM_NAMES if a.startswith('fitted')]
    recs = {a: dict(status='read', passes=False, reasons=['x']) for a in M.ARM_NAMES}
    for i, a in enumerate(arms):
        recs[a] = dict(status='read', passes=True, megamat_T=1.0 + i / 100, megamat_T_all=1.0 + i / 100,
                       megamat_T_fit=1.0 - i / 100)
    r = M.step2_rule(recs)
    assert r['arms'] == arms[:5] and r['named_by_all'] == arms[:5]
    assert r['named_by_fit'] == arms[::-1][:5] and r['order_near_tie']
    assert r['order_beside'][arms[0]] == dict(held=1.0, fit=1.0, all=1.0)
    # the same five, in another order: no near-tie
    for i, a in enumerate(arms[:5]):
        recs[a]['megamat_T_fit'] = 0.5 - i / 100
    r = M.step2_rule(recs)
    assert r['arms'] == arms[:5] and set(r['named_by_fit']) == set(arms[:5]) and not r['order_near_tie']
    # a mean not kept: that order is not read
    recs[arms[0]].pop('megamat_T_fit')
    r = M.step2_rule(recs)
    assert r['named_by_fit'] is None and not r['order_near_tie']


class _F4:
    WIRINGS, T_WIRINGS = W8, T4


def _carry_S(arm_stage, twin_stage, arm_a16, twin_a16):
    a, t = 'E181:fitted-dep0.01-r0.2@record', 'dep'
    return dict(arm_names={x: f'E181:{x}@record' for x in M.ARM_NAMES},
                refs={'family': 'fam', 'fitted': 'fit', 'fitted-dep0.01': t, 'BK-a3141-g1': 'cell'},
                mega={a: {w: dict(stage=v) for w, v in arm_stage.items()},
                      t: {w: dict(stage=v) for w, v in twin_stage.items()}},
                pv={a: {('apl16', 'apl16', 'on'): dict(arm_a16)}, t: {('apl16', 'apl16', 'on'): dict(twin_a16)}},
                spreads={'apl16/apl16/on': 0.055, 'apl16/apl16/off': 0.12})


def test_edit4_carries_on_t_and_words():
    have = _have('fitted-dep0.01-r0.2', 'fitted-dep0.01', ws=W8)
    twin = {w: 1.0 for w in W8}
    # megamat 0.05 lower on 3 of T's 4 wirings: on T it carries, nearer
    arm = dict(twin, P3=0.95, P4=0.95, M2=0.95)
    S = _carry_S(arm, twin, {w: 1.0 for w in W8}, {w: 1.0 for w in W8})
    r = M.carries_record(_F4(), S, [], have, set())
    assert r['status'] == P.NOT_READ and r['carries'] is None
    t = r['on_T']
    assert t['status'] == 'read' and t['carries'] and t['stage']['n_down'] == 3
    assert t['words'] == M.CARRY_WORDS['nearer'] and 'g_text' not in t
    # further on the eight, among step 2's
    arm8 = {w: 1.05 for w in W8}
    r = M.carries_record(_F4(), _carry_S(arm8, twin, {w: 1.0 for w in W8}, {w: 1.0 for w in W8}),
                         ['fitted-dep0.01-r0.2'], have, set())
    assert r['carries'] and r['words'] == M.CARRY_WORDS['further'] and 'g_text' not in r
    # mixed: megamat nearer, the APL16 somata further
    r = M.carries_record(_F4(), _carry_S({w: 0.95 for w in W8}, twin, {w: 1.1 for w in W8}, {w: 1.0 for w in W8}),
                         ['fitted-dep0.01-r0.2'], have, set())
    assert r['words'] == M.CARRY_WORDS['mixed'] == 'nearer on one reading and further on the other'
    # nothing moves: no words
    r = M.carries_record(_F4(), _carry_S(twin, twin, {w: 1.0 for w in W8}, {w: 1.0 for w in W8}),
                         ['fitted-dep0.01-r0.2'], have, set())
    assert r['status'] == 'read' and not r['carries'] and r['words'] is None
    # without a read on T: not read
    r = M.carries_record(_F4(), S, [], _have('fitted-dep0.01-r0.2', ws=W8), set())
    assert r['on_T']['status'] == P.NOT_READ and r['on_T']['carries'] is None
