"""Tests of experiments/E198_pulse_bar_panels.py (E198, megamat's bar at the flies' pulses, and the held-out panels of
accommodation at the additive term 3141), on planted lists, records and tables, with no model run: the read list's 4 +
36 + 24 rows and their order (P3 and P4 first in part B, E181's step-2 order in part P), the budget, the bar on planted
numbers and on E147's saved table (its 0.063), the stop rule, the holds, step I's records and states, the readiness of a
row, the lanes and their claims, the classes and outcomes on planted numbers, the lock's checks, part B's hold against
E147's (its steps with the heavy ones replaced), the tuple-keyed score's serialization and the archive's variants; where
the shared directory is on hand, the record's numbers against the entry's, and the committed lock against the code."""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E175_flies_pulse_stages as P
from experiments import E181_bound_and_depletion_terms as E181
from experiments import E198_pulse_bar_panels as E


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results, local and archive folders are temporary ones; the code state is planted."""
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(E.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setitem(E.DIRS, 'archive', tmp_path / 'archive')
    monkeypatch.setattr(E, '_STATE', dict(digest='D' * 64))


def _shared(*parts) -> Path:
    try:
        p = E.H.shared_dir().joinpath(*parts)
        return p if p.exists() else None
    except (OSError, FileNotFoundError):
        return None


def _lock(budget=E.BUDGET):
    return dict(sha256='L', budget=budget,
                reads=dict(planned=[{k: r[k] for k in E.LIST_KEYS} for r in E.planned_rows()]),
                part_p=dict(z={E181.CELL_ARM: dict(aplpn=-1.0, kckc=1.0, inhadd=4.6, inhsc=0.0)}),
                record=dict(changes={'cell': -0.0343, 'dep0.01': -0.0666, 'dep0.03': -0.0936, 'accom': -0.0702}))


def _row(tag, rate_on=0.0915, rate_off=0.2, t_on=0.0915, t_off=0.2, bound=False, **k):
    return dict(tag=tag, rate_on=rate_on, rate_off=rate_off, frac_on_target=t_on, frac_off_target=t_off,
                at_bound_thr=bound, at_bound_apl=False, seconds=1.0, peak_rss_gb=0.5, thr_factor=1.0, apl_factor=1.0,
                hold_n_sims=3, **k)


def _write_reads(rows, lane='viki-1'):
    pd.DataFrame(rows).to_csv(E.out_dir() / f'reads_h_{lane}.csv', index=False)


# ---------------------------------------------------------------------------
# the read list

def test_the_read_lists_rows_and_their_order():
    rows = E.planned_rows()
    assert len(rows) == 64 == 4 + 36 + 24 and len({r['tag'] for r in rows}) == 64
    assert [r['wave'] for r in rows] == ['I'] * 4 + ['B'] * 36 + ['P'] * 24
    assert [r['check'] for r in rows[:4]] == ['e147', 'e181', 'e181apl16', 'e181v2']
    b = rows[4:40]
    assert E.B_WIRINGS == ('P3', 'P4', 'M2', 'M3') == tuple(P.ReadPt(*P.parse_tag(r['tag'])).wiring
                                                            for r in b[::9])
    # P3 and P4 first: the first 18 of part B are P3's and P4's nine model flies, f0 to f8 each
    assert [(r['wiring'], r['fly']) for r in b[:18]] == [(w, f'f{i}') for w in ('P3', 'P4') for i in range(9)]
    assert E.b_first_tags() == [r['tag'] for r in b[:18]]
    assert all(r['panel'] == 'megamat' and r['pulse'] == 3.0 and r['arm'] == f"family-{r['fly']}" for r in b)
    assert b[0]['tag'] == 'family-f0_megamat_P3' and b[-1]['tag'] == 'family-f8_megamat_M3'
    # part P: E181's step 2 of the arm, in its order
    p = rows[40:]
    assert [r['tag'] for r in p] == [P.read_tag(pt) for _, pt in E181.planned_reads('step2', [E.ACCOM_ARM])]
    assert E.ACCOM_ARM == 'BK-a3141-g1-a500t' and E.ACCOM_SPEC.kwargs() == dict(kc_accom_k=E181.ACCOM_K,
                                                                                   kc_accom_tau=0.5)
    assert [(r['panel'], r['wiring']) for r in p[:8]] == [(pn, w) for pn in ('megamat', 'apl16')
                                                          for w in E.S_WIRINGS]
    assert {r['panel'] for r in p[8:]} == {'validation2', 'mixtures'} and len(p[8:]) == 16
    assert all(r['pulse'] == (2.0 if r['panel'] == 'apl16' else 3.0) for r in p)


def test_names_and_tags():
    assert E.fly_arm_name('f3') == 'family-f3' and E.parse_fly_arm('family-f3') == 'f3'
    for bad in ('f9', 'x'):
        with pytest.raises(ValueError):
            E.fly_arm_name(bad)
    with pytest.raises(ValueError):
        E.parse_fly_arm('BK-a3141-g1-a500t')
    assert E.b_tag('f2', 'M2') == 'family-f2_megamat_M2' and P.parse_tag(E.b_tag('f2', 'M2')).arm == 'family-f2'
    a = E.fly_arm('f4')
    assert a.name == 'family-f4' and a.base == 'family' and a.kwargs() == {}
    assert E.identity_tag('e147') == 'identity-e147'
    with pytest.raises(ValueError):
        E.identity_tag('x')
    assert E.T_WIRINGS == tuple(__import__('experiments.E136_stage_population_fit',
                                           fromlist=['T_WIRINGS']).T_WIRINGS)


def test_the_budget_and_the_waves_budgets():
    assert E.BUDGET == 68 and sum(d['budget'] for d in E.WAVES.values()) == 64 <= E.BUDGET
    rl = E.append_reads(E.planned_rows())
    assert len(rl) == 64 and list(rl['order']) == list(range(64))
    assert len(E.append_reads(E.planned_rows())) == 64            # listed again: a no-op
    back = E.read_list()
    assert list(back['tag']) == [r['tag'] for r in E.planned_rows()] and back['pulse'].dtype == float
    extra = [dict(E.b_rows()[0], tag=f'family-f0_megamat_{w}', wiring=w) for w in ('real', 'P1')]
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads(extra)                                       # part B's 36 is its budget
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads([dict(E.p_rows()[0], tag='X_megamat_P3', wave='P')], budget=64)


def test_check_listed_refuses_a_row_not_the_locks():
    lock = _lock()
    rl = E.append_reads(E.planned_rows()[:6])
    E.check_listed(E.read_list(), lock)
    bad = rl.copy()
    bad.loc[5, 'wiring'] = 'M3'
    with pytest.raises(RuntimeError, match='not the lock'):
        E.check_listed(bad, lock)
    with pytest.raises(RuntimeError, match='budget'):
        E.check_listed(E.read_list(), dict(lock, budget=3))


# ---------------------------------------------------------------------------
# the holds, the stop rule and the bar

def test_hold_fails_is_e175s_rule():
    rows = [_row('family-f0_megamat_P3'), _row('family-f1_megamat_P3', rate_on=0.0915 * 1.006),
            _row('family-f2_megamat_P3', bound=True), _row('family-f3_megamat_P3', rate_off=0.2 * 0.996)]
    got = {r['tag']: E.hold_fails(r) for r in rows}
    assert got == {'family-f0_megamat_P3': False, 'family-f1_megamat_P3': True, 'family-f2_megamat_P3': True,
                   'family-f3_megamat_P3': False}
    df = pd.DataFrame([dict(r, arm=P.parse_tag(r['tag']).arm, panel='megamat', wiring='P3') for r in rows])
    assert set(P.failed_tags(P.failed_holds(df))) == {t for t, v in got.items() if v}
    assert E.hold_fails(dict(_row('x'), at_bound_apl='True')) and E.hold_fails({'tag': 'x'})


def test_the_stop_rule_on_the_first_18():
    first = E.b_first_tags()
    later = [r['tag'] for r in E.b_rows()[18:]]
    fails = {t: (i < 6) for i, t in enumerate(first)}
    s = E.b_stop(fails, first)
    assert s['n_failed'] == 6 and not s['stopped'] and s['complete']
    s = E.b_stop(dict(fails, **{first[6]: True}), first)
    assert s['n_failed'] == 7 and s['stopped']
    # it stops as soon as a seventh fails, before the 18 are done
    s = E.b_stop({t: True for t in first[:7]}, first)
    assert s['stopped'] and not s['complete'] and s['n_done'] == 7
    # failures after the first 18 do not count
    s = E.b_stop(dict({t: False for t in first}, **{t: True for t in later}), first)
    assert not s['stopped'] and s['n_failed'] == 0
    assert E.B_FIRST == 18 and E.B_MAX_FAILED == 6


def test_the_bar_on_planted_numbers():
    tags = [r['tag'] for r in E.b_rows()]
    rng = np.random.default_rng(0)
    vals = {t: float(1.1 + 0.07 * rng.standard_normal()) for t in tags}
    fails = {t: False for t in tags}
    go = dict(stopped=False)
    b = E.bar_of(vals, fails, tags, go)
    assert b['readable'] and b['n'] == 36 and b['bar'] == pytest.approx(np.std(list(vals.values()), ddof=1))
    # an unheld read is left out and named
    fails2 = dict(fails, **{tags[3]: True})
    b2 = E.bar_of({t: v for t, v in vals.items() if t != tags[3]}, fails2, tags, go)
    assert b2['n'] == 35 and b2['unheld'] == [tags[3]] and b2['bar'] == pytest.approx(
        np.std([v for t, v in vals.items() if t != tags[3]], ddof=1))
    # waiting on reads: not read yet
    b3 = E.bar_of(vals, {t: False for t in tags[:20]}, tags, go)
    assert b3['readable'] is None and len(b3['missing']) == 16
    # the stop rule: not readable at 3 s
    st = E.b_stop({t: True for t in E.b_first_tags()[:7]}, E.b_first_tags())
    b4 = E.bar_of(vals, fails, tags, st)
    assert b4['readable'] is False and 'not readable at 3 s' in b4['why'] and b4['bar'] is None


def test_the_bar_against_e147s_0063():
    p = _shared('results', 'E147_megamat_input_flies', 'score_model_flies.csv')
    if p is None:
        pytest.skip('E147 score_model_flies.csv not on hand')
    rec = E.e147_bar_record(pd.read_csv(p))
    assert rec['held']['n'] == 36 and round(rec['held']['bar'], 3) == 0.063 == E.BAR_HALF_SECOND
    assert rec['held']['bar'] == pytest.approx(0.06339, abs=5e-5)
    assert round(rec['all']['bar'], 3) == 0.053                     # E194's planner's second identity


# ---------------------------------------------------------------------------
# step I

def _gate_rows(differ=0, window=0, hold=0, spikes=0, last=0):
    rows = [dict(kind='gate', gate=True, item=f'{c} {k}', differ=differ if c == 'on' else 0)
            for c in ('on', 'off') for k in ('spike_counts', 'responses')]
    rows.append(dict(kind='window', gate=False, item='on pn_win', differ=window, value=0.0))
    rows.append(dict(kind='hold', gate=False, item='hold params fixed_thr', differ=hold, last_bits=last,
                     rel_diff=1e-14 if last else 0.0, value='1 / 1'))
    rows.append(dict(kind='beside', gate=False, item='on spike times', differ=spikes))
    rows.append(dict(kind='beside', gate=False, item='coordinates', differ=0))
    return [dict(r, seconds=10.0, peak_rss_gb=1.0) for r in rows]


def test_identity_summary_and_states():
    ex = E.identity_summary(_gate_rows())
    assert ex['exact'] and ex['windows_equal'] and ex['hold_same_point'] and ex['spikes_equal']
    assert E.check_state(ex) == 'exact'
    assert E.check_state(E.identity_summary(_gate_rows(differ=3))) == 'failed'
    for k in ('window', 'hold', 'spikes'):
        s = E.identity_summary(_gate_rows(**{k: 1}))
        assert s['exact'] and E.check_state(s) == 'differs'
    lb = E.identity_summary(_gate_rows(last=1))
    assert E.check_state(lb) == 'exact' and len(lb['last_bits']) == 1
    assert E.check_state({}) == 'missing'
    assert not E.identity_summary([dict(kind='beside', item='x', differ=0)])['exact']   # no gate row
    rec = dict(checks={'e147': dict(ex, lock_sha256='L', code_digest='D'),
                       'e181': dict(ex, lock_sha256='old', code_digest='D'),
                       'e181apl16': dict(ex, lock_sha256='L', code_digest='other')})
    st = E.states_of(rec, {'L'}, 'D')
    assert st == {'e147': 'exact', 'e181': 'missing', 'e181apl16': 'missing', 'e181v2': 'missing'}
    assert E.combine_states(st) == 'missing'
    assert E.combine_states({k: 'exact' for k in E.IDENTITY_KEYS}) == 'exact'
    assert E.combine_states(dict(st, e181='failed', e181v2='differs')) == 'failed'
    assert E.combine_states(dict(st, e181v2='differs')) == 'differs'


def test_identity_state_reads_the_record_of_the_code_state(monkeypatch):
    lock = dict(sha256='L')
    assert E.identity_state(lock) == 'missing'
    ex = E.identity_summary(_gate_rows())
    rec = dict(checks={k: dict(ex, lock_sha256='L', code_digest='D' * 64) for k in E.IDENTITY_KEYS})
    E._write_json(E.identity_paths('D' * 64)[1], rec)
    assert E.identity_state(lock) == 'exact'
    assert E.identity_state(lock, digest='E' * 64) == 'missing'          # another code state
    assert E.identity_state(dict(sha256='M')) == 'missing'               # another lock
    rec['checks']['e181'] = dict(E.identity_summary(_gate_rows(differ=1)), lock_sha256='L', code_digest='D' * 64)
    E._write_json(E.identity_paths('D' * 64)[1], rec)
    assert E.identity_state(lock) == 'failed'


def test_part_identity_records_each_check_and_an_error(monkeypatch):
    lock = _lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(E, 'lane_code_state', lambda: dict(digest='D' * 64))
    calls = []

    def one(key, lock, log=print):
        calls.append(key)
        if key == 'e181v2':
            raise FileNotFoundError('planted: the saved run is missing')
        return [dict(r, check=key) for r in _gate_rows()]
    monkeypatch.setattr(E, 'identity_one', one)
    monkeypatch.setattr(E.H, 'model_provenance', lambda **k: dict(planted=True))
    import experiments.E134_population_baseline as B
    monkeypatch.setattr(B, 'panel_input', lambda panel: pd.DataFrame([[1.0]]))
    rec = E.part_identity(log=lambda *a: None)
    assert calls == list(E.IDENTITY_KEYS)
    assert rec['states'] == dict(e147='exact', e181='exact', e181apl16='exact', e181v2='failed')
    assert rec['state'] == 'failed' and 'planted' in rec['checks']['e181v2']['error']
    assert E.identity_state(lock) == 'failed'
    # made again: the exact checks are not made again, the failed one is, its earlier record kept
    monkeypatch.setattr(E, 'identity_one', lambda key, lock, log=print: calls.append(key) or
                        [dict(r, check=key) for r in _gate_rows()])
    rec = E.part_identity(log=lambda *a: None)
    assert calls[-1] == 'e181v2' and len(calls) == 5 and rec['state'] == 'exact'
    assert 'error' in rec['checks']['e181v2']['before']
    assert E.identity_state(lock) == 'exact'
    tab = pd.read_csv(E.identity_paths('D' * 64)[0])
    assert set(tab['check']) == set(E.IDENTITY_KEYS)


# ---------------------------------------------------------------------------
# readiness and the lanes

def test_row_ready(monkeypatch):
    lock = _lock()
    b, p, i = E.b_rows()[0], E.p_rows()[0], E.identity_rows()[0]
    state = {'s': 'missing'}
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, digest=None, which=E.IDENTITY_KEYS: state['s'])
    assert E.row_ready(i, lock) == (False, 'step I is made by --part identity')
    for s in ('missing', 'failed', 'differs'):
        state['s'] = s
        assert E.row_ready(b, lock) == (False, f'step I is {s}') and not E.row_ready(p, lock)[0]
    state['s'] = 'exact'
    assert E.row_ready(b, lock) == (True, '') and E.row_ready(p, lock) == (True, '')
    # part B stops: seven failed holds among its first 18; part P goes on
    _write_reads([_row(t, bound=True) for t in E.b_first_tags()[:7]])
    ok, why = E.row_ready(E.b_rows()[20], lock)
    assert not ok and 'part B stopped' in why and 'not readable at 3 s' in why
    assert E.row_ready(p, lock) == (True, '')


def _lane(monkeypatch, rows, fail=()):
    lock = _lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(E, 'lane_code_state', lambda: dict(digest='D' * 64))
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, digest=None, which=E.IDENTITY_KEYS: 'exact')
    import experiments.E177_bouton_depletion_pulses as D
    monkeypatch.setattr(D, 'check_memory', lambda *a, **k: None)
    E.append_reads(rows)
    seen = []

    def save(tag, lane):
        seen.append(tag)
        rec = _row(tag, lane=lane)
        p = E.out_dir() / f'reads_h_{lane}.csv'
        pd.DataFrame([rec]).to_csv(p, index=False, mode='a', header=not p.exists())
        return rec

    def sim(fly, wiring, pulse, label=''):
        if E.b_tag(fly, wiring) in fail:
            raise RuntimeError('planted failure')
        return dict(fly=fly)
    monkeypatch.setattr(E, 'simulate_fly', sim)
    monkeypatch.setattr(E, 'save_fly_read', lambda row, rr, lane, ctx: save(row['tag'], lane))

    def e181_read(spec, pt, lane, ctx, z, reclaim=False, done=None, log=print):
        from experiments import E134_population_baseline as B
        tag = P.read_tag(pt)
        assert z == lock['part_p']['z'][E181.CELL_ARM] and spec.name == E.ACCOM_ARM and ctx.root == E.out_dir()
        if not B.claim(tag, lane, reclaim, root=ctx.root):
            return None
        return save(tag, lane)
    monkeypatch.setattr(E181, 'read', e181_read)
    return lock, seen


def test_a_lane_takes_its_rows_by_claims_in_order(monkeypatch, capsys):
    rows = E.planned_rows()
    lock, seen = _lane(monkeypatch, rows)
    b, p = E.b_rows(), E.p_rows()
    (E.out_dir() / 'claims' / b[1]['tag']).mkdir(parents=True)
    (E.out_dir() / 'claims' / p[0]['tag']).mkdir(parents=True)
    n = E.part_read('viki-1', max_rss_gb=None)
    assert n == 58 and seen[0] == b[0]['tag'] and seen[1] == b[2]['tag'] and seen[35] == p[1]['tag']
    assert not any(t.startswith('identity-') for t in seen)               # step I is not a lane's
    out = capsys.readouterr().out
    assert f"E198 {b[0]['tag']}: 1 s, peak 0.5 GB, rate on 0.0915" in out and 'claimed by another process' in out
    assert 'E198 lane viki-1: 58 reads made, ' in out
    c = json.loads((E.out_dir() / 'claims' / b[0]['tag'] / 'claim.json').read_text())
    assert set(c) >= {'tag', 'host', 'lane', 'pid', 'time'} and c['lane'] == 'viki-1' and c['pid'] == os.getpid()
    assert E.part_read('viki-2', max_rss_gb=None, log=lambda *_: None) == 0


def test_a_lane_by_waves_and_panels_and_reversed(monkeypatch):
    lock, seen = _lane(monkeypatch, E.planned_rows())
    assert E.part_read('viki-1', reverse=True, waves=['P'], panels=['apl16'], max_rss_gb=None,
                       log=lambda *_: None) == 4
    assert seen == [r['tag'] for r in E.p_rows() if r['panel'] == 'apl16'][::-1]


def test_a_lane_releases_a_failed_claim_and_exits_for_memory(monkeypatch):
    rows = E.identity_rows() + E.b_rows()[:3]
    lock, seen = _lane(monkeypatch, rows, fail=(E.b_rows()[0]['tag'],))
    with pytest.raises(RuntimeError, match='planted'):
        E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None)
    assert not (E.out_dir() / 'claims' / E.b_rows()[0]['tag']).exists()
    monkeypatch.setattr(E, 'rss_gb', lambda: 99.0)
    with pytest.raises(SystemExit) as ex:
        E.part_read('viki-1', reverse=True, max_rss_gb=8.0, log=lambda *_: None)
    assert ex.value.code == E.EXIT_RESTART == 75 and seen == [E.b_rows()[2]['tag']]


def test_no_read_runs_before_step_i(monkeypatch):
    lock, seen = _lane(monkeypatch, E.planned_rows())
    for s in ('missing',):
        monkeypatch.setattr(E, 'identity_state', lambda lock=None, digest=None, which=E.IDENTITY_KEYS: s)
        assert E.part_read('viki-1', log=lambda *_: None) == 0 and not seen
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, digest=None, which=E.IDENTITY_KEYS: 'failed')
    with pytest.raises(RuntimeError, match=r'\(z\)'):
        E.part_read('viki-1', log=lambda *_: None)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, digest=None, which=E.IDENTITY_KEYS: 'differs')
    with pytest.raises(RuntimeError, match='error of the path'):
        E.part_read('viki-1', log=lambda *_: None)
    assert not seen


def test_part_b_stops_in_a_lane_and_part_p_goes_on(monkeypatch):
    first = E.b_first_tags()
    lock, seen = _lane(monkeypatch, E.planned_rows())
    _write_reads([_row(t, bound=True) for t in first[:7]], lane='hal-1')
    E.part_read('viki-1', max_rss_gb=None, log=lambda *_: None)
    assert not any(t.startswith('family-') for t in seen) and len(seen) == 24


def test_the_plan_lists_the_locks_rows(monkeypatch):
    lock = _lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    rl = E.part_plan(log=lambda *_: None)
    assert list(rl['tag']) == [r['tag'] for r in E.planned_rows()]
    st = E.part_list(log=lambda *_: None)
    assert set(st['state']) == {'open'}


# ---------------------------------------------------------------------------
# part B's hold against E147's

def test_hold_fly_is_e147s_hold_with_the_pulses_timing_last(monkeypatch):
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E136_stage_population_fit as F
    from experiments import E147_reads as R147
    import experiments.E77_input_screen as E77
    monkeypatch.setattr(E83, 'wiring_parts', lambda w: dict(breadth=f'breadth-{w}'))
    monkeypatch.setattr(F, 'read_targets', lambda w, panel, n, lock=None: (500, 250, 0.2, 0.1))
    got = []

    def hold_rates(build, target_off, target_on, params, label, apl_bracket, off_extra):
        got.append(dict(target_off=target_off, target_on=target_on, params=params, apl_bracket=apl_bracket,
                        off_extra=off_extra))
        return dict(ok=True)
    monkeypatch.setattr(E77, 'hold_rates', hold_rates)
    orn = pd.DataFrame(np.ones((3, 17)))
    p0 = dict(fixed_thr=40.0, wAPLKC_scale=0.2, wKCAPL_scale=1e-4, wAPLPN_scale=0.4, wPNAPL_scale=0.001,
              wKCKC_scale=0.0)
    mine = E.hold_fly(F.FAMILY, {}, 'P3', orn, p0, {}, P.timing_kws(3.0))
    theirs = R147.hold_with_input(F.FAMILY, {}, 'P3', 'megamat', orn, p0, {})
    assert got[0] == got[1]
    assert mine['kws'] == dict(theirs['kws'], time_stim_end=3.0, time_end=3.25)
    assert mine['p0'] == theirs['p0'] and mine['targets'] == theirs['targets'] == (500, 250, 0.2, 0.1)
    assert mine['breadth'] == theirs['breadth'] == 'breadth-P3'
    # at the half-second pulse the timing is olfsysm's default (E175's part I)
    assert P.timing_kws(E.IDENTITY_PULSE) == dict(time_stim_end=0.5, time_end=0.75)


# ---------------------------------------------------------------------------
# the classes and the outcomes

def test_abc_and_the_falls_beyond_the_bar():
    assert [E.abc_of(x) for x in (0.05, 0.070, 0.0701, 0.094, 0.0941, 0.2)] == ['a', 'a', 'b', 'b', 'c', 'c']
    ch = {'dep0.01': -0.0666, 'dep0.03': -0.0936, 'accom': -0.0702}
    assert E.falls_beyond(ch, 0.060) == {'dep0.01': True, 'dep0.03': True, 'accom': True}
    assert E.falls_beyond(ch, 0.080) == {'dep0.01': False, 'dep0.03': True, 'accom': False}
    assert E.falls_beyond(ch, 0.100) == {'dep0.01': False, 'dep0.03': False, 'accom': False}
    assert E.falls_beyond(ch, None) == {'dep0.01': None, 'dep0.03': None, 'accom': None}
    assert E.abc_near_tie('a', E.falls_beyond(ch, 0.060)) == []
    # a bar between a fall's exact value and its rounded threshold: named
    assert E.abc_near_tie('a', E.falls_beyond(ch, 0.068)) == ['dep0.01']
    assert E.abc_near_tie('b', E.falls_beyond(ch, 0.080)) == []
    # (b) at 0.0937 says the depletion at 0.03 is beyond the bar; its exact fall, 0.0936, is not: a near-tie
    assert E.abc_of(0.0937) == 'b' and E.abc_near_tie('b', E.falls_beyond(ch, 0.0937)) == ['dep0.03']
    assert E.abc_of(0.095) == 'c' and E.abc_near_tie('c', E.falls_beyond(ch, 0.095)) == []
    assert E.abc_near_tie(None, {}) == []


def _p_rec(cls, status='read'):
    return dict(status=status, panels_read=True,
                e139=dict(status='read', cls=cls, panel_worse=[], stage_worse=[], guard_worse=[]))


def test_the_outcomes_on_planted_numbers():
    ch = {'dep0.01': -0.0666, 'dep0.03': -0.0936, 'accom': -0.0702}
    a16 = [r['tag'] for r in E.p_rows() if r['panel'] == 'apl16']
    go = dict(readable=True, bar=0.08)
    po = E.p_outcomes(_p_rec('megamat only'), True)
    o = E.outcome_letters('exact', go, po, {t: '' for t in a16}, a16, changes=ch)
    assert o['first'] == 'b' and o['d'] is False and o['e'] is True and o['f'] is False
    assert o['falls_beyond_bar'] == {'dep0.01': False, 'dep0.03': True, 'accom': False}
    o = E.outcome_letters('exact', dict(readable=True, bar=0.05), E.p_outcomes(_p_rec('holds'), True),
                          dict({t: '' for t in a16}, **{a16[1]: 'APL-on rate 0.031 below 0.045'}), a16, changes=ch)
    assert o['first'] == 'a' and o['d'] is True and o['e'] is False and o['f'] is True and o['flagged'] == [a16[1]]
    assert E.outcome_letters('exact', dict(readable=True, bar=0.11), po, {}, a16, changes=ch)['first'] == 'c'
    # (z): an identity fails, or the bar is not readable
    assert E.outcome_letters('failed', go, po, {}, a16)['first'] == 'z'
    z = E.outcome_letters('exact', dict(readable=False, why='not readable at 3 s: ...'), po, {}, a16)
    assert z['first'] == 'z' and 'not readable' in z['why']
    # waiting: no first letter, (d) to (f) not read
    w = E.outcome_letters('missing', go, E.p_outcomes(_p_rec('holds'), False), {a16[0]: ''}, a16)
    assert w['first'] is None and w['d'] is None and w['e'] is None and w['f'] is None
    assert E.outcome_letters('exact', dict(readable=None, why='waits'), po, {}, a16)['first'] is None
    hf = E.p_outcomes(dict(status=P.HOLD_FAILS, reads=['x']), True)
    assert hf['d'] is False and hf['e'] is False and hf['cls'] == P.HOLD_FAILS
    assert E.p_outcomes(_p_rec("one stage at another's cost"), True)['d'] is False


def test_classes_at_the_bars_and_adds():
    raw = dict(status='read', cls='holds', improves=True, megamat=dict(change=-0.25), reasons=[])
    at = E.classes_at_bars(raw, {'of record (0.030)': 0.030, 'half-second (0.063)': 0.063, 'at 3 s': 0.3})
    assert at['of record (0.030)']['cls'] == 'holds' and at['half-second (0.063)']['cls'] == 'holds'
    assert at['at 3 s']['cls'] == 'does not improve' and at['at 3 s']['cls_without_bar'] == 'holds'
    assert set(E.classes_at_bars(raw, {'x': 0.03, 'none': None})) == {'x'}
    assert E.classes_at_bars(dict(status='not read'), {'x': 0.03})['x']['status'] == 'not read'
    adds = dict(status='read', change=-0.0702, improves=True, se=0.0149)
    assert E.adds_at(adds, 0.030)['adds'] and E.adds_at(adds, 0.063)['adds'] and not E.adds_at(adds, 0.08)['adds']
    assert E.adds_at(adds, 0.08)['near_tie'] and E.adds_at(adds, None)['adds'] is None
    assert E.adds_at(dict(status='not read'), 0.03)['adds'] is None


def test_score_values_with_tuple_keys_serialize(tmp_path):
    """score.json's values hold the panels keyed by (input, panel, condition) tuples; json.dumps refuses them (E195's
    score, 01:46, 2026-12-21). `_str_keys` joins them with '|' and the record writes."""
    vals = {'pv': {'E198:x@record': {('apl16', 'apl16', 'on'): {'P1': 1.0},
                                     ('mixtures', 'cmix', 'on'): [np.float64(2.0)]}}, 'n': {1: 'x'}}
    with pytest.raises(TypeError):
        json.dumps(vals)
    out = E._str_keys(vals)
    assert set(out['pv']['E198:x@record']) == {'apl16|apl16|on', 'mixtures|cmix|on'} and out['n'] == {'1': 'x'}
    E._write_json(tmp_path / 'score.json', E._js(out))
    back = json.loads((tmp_path / 'score.json').read_text())
    assert back['pv']['E198:x@record']['mixtures|cmix|on'] == [2.0]


def test_b_spreads():
    vals = pd.DataFrame([dict(tag=E.b_tag('f0', 'P3'), reading='held', quantity='stage', value=1.0),
                         dict(tag=E.b_tag('f1', 'P3'), reading='held', quantity='stage', value=1.2),
                         dict(tag=E.b_tag('f2', 'P3'), reading='held', quantity='stage', value=9.0)])
    s = E.b_spreads(vals, {E.b_tag(f, 'P3'): f == 'f2' for f in ('f0', 'f1', 'f2')})
    assert s['held']['stage']['n'] == 2 and s['held']['stage']['sd'] == pytest.approx(np.std([1.0, 1.2], ddof=1))
    assert E.b_spreads(pd.DataFrame(), {}) == {}


# ---------------------------------------------------------------------------
# the record, step 0 and the lock

def _tables():
    names = E.RECORD_NAMES
    lv = dict(family=1.193, fitted=1.009, cell=0.975, **{'dep0.01': 0.9425, 'dep0.03': 0.9154, 'accom': 0.9389})
    mega = pd.DataFrame([dict(pulse='flies', half=h, views='measure', name=names[k], wiring=w,
                              stage=v + (0.0 if h == 'held' else 0.5))
                         for k, v in lv.items() for h in ('held', 'all') for w in E.T_WIRINGS + ('real', 'common')])
    panels = pd.DataFrame([dict(arm=names[k], input='mixtures', panel='cmix', condition='on', views='strength',
                                wiring=w, error=v) for k, v in (('dep0.03', 0.8459), ('family', 0.766))
                           for w in E.T_WIRINGS])
    classes = dict(spreads=dict(flies={'stage': 0.0298, 'mixtures/cmix/on': 0.0274}), g_spreads=dict(flies={}),
                   classes=dict(flies={E.ACCOM_ARM: dict(e139=dict(cls='improves (held-out panels not all read)'),
                                                         adds=dict(se=0.0149, adds=True), panels_read=False)}))
    return mega, panels, classes


def test_record_values_and_the_quoted_check():
    rec = E.record_values(*_tables())
    assert rec['values']['fitted'] == pytest.approx(1.009) and rec['values']['accom'] == pytest.approx(0.9389)
    assert rec['changes']['dep0.03'] == pytest.approx(-0.0936) and rec['changes']['cell'] == pytest.approx(-0.034)
    assert rec['cmix'] == {'dep0.03': pytest.approx(0.8459), 'family': pytest.approx(0.766)}
    assert rec['accom_class'] == 'improves (held-out panels not all read)' and rec['accom_adds'] is True
    qc = E.quoted_check(rec, 0.8564, 0.0634)
    bad = [r['item'] for r in qc if not r['ok']]
    assert bad == [] and len(qc) == len(E.QUOTED)
    rec2 = dict(rec, values=dict(rec['values'], accom=0.95))
    assert [r['item'] for r in E.quoted_check(rec2, 0.8564, 0.0634) if not r['ok']] == ['accom']


def test_the_record_against_the_entry_from_e181s_saved_score():
    d = _shared('results', E.E181_RESULTS)
    if d is None or not (d / 'score_megamat.csv').exists():
        pytest.skip("E181's saved score not on hand")
    rec = E.record_values(pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_panels.csv'),
                          json.loads((d / 'classes.json').read_text()))
    flies = json.loads((d / 'step0.json').read_text())['flies']['stage']
    qc = E.quoted_check(rec, flies, 0.0634)
    assert [r for r in qc if not r['ok']] == []
    assert rec['accom_adds'] is True and rec['spreads']['stage'] == pytest.approx(0.030, abs=5e-4)


def test_check_lock_and_require_lock(monkeypatch, tmp_path):
    good = dict(reads=dict(planned=[{k: r[k] for k in E.LIST_KEYS} for r in E.planned_rows()]), budget=68,
                waves={w: dict(budget=d['budget']) for w, d in E.WAVES.items()},
                bars=dict(of_record_3s=0.030, half_second=0.063, thresholds=[0.070, 0.094]),
                part_b=dict(first=18, max_failed=6, pulse=3.0, wirings=list(E.B_WIRINGS), flies=list(E.FLIES)),
                part_p=dict(arm=E.ACCOM_ARM, kws=E.ACCOM_SPEC.kwargs()),
                identities=dict(checks={k: {} for k in E.IDENTITY_KEYS}))
    E.check_lock(good)
    for change in (dict(budget=70), dict(bars=dict(good['bars'], half_second=0.020)),
                   dict(part_b=dict(good['part_b'], max_failed=5)),
                   dict(reads=dict(planned=good['reads']['planned'][:-1])),
                   dict(identities=dict(checks={'e147': {}}))):
        with pytest.raises(ValueError):
            E.check_lock(dict(good, **change))
    monkeypatch.setattr(E, 'LOCK_COPY', tmp_path / 'E198_lock.json')
    with pytest.raises(PermissionError, match='no lock'):
        E.require_lock(check_git=False)
    (tmp_path / 'E198_lock.json').write_text(json.dumps(good, indent=1) + '\n')
    with pytest.raises(PermissionError, match='neither'):
        E.require_lock(check_git=False)
    assert E.copy_lock(check_git=False) == E._sha256_file(tmp_path / 'E198_lock.json')
    lock = E.require_lock(check_git=False)
    assert lock['sha256'] == lock['results_sha256'] and lock['budget'] == 68


def test_the_committed_lock_is_the_codes():
    if not E.LOCK_COPY.exists():
        pytest.skip('no lock yet')
    lock = json.loads(E.LOCK_COPY.read_text())
    E.check_lock(lock)
    assert lock['reads']['n_planned'] == 64 and lock['budget'] == 68
    assert lock['part_p']['z'][E181.CELL_ARM] and set(lock['record']['changes']) == {'cell', 'dep0.01', 'dep0.03',
                                                                                     'accom'}
    assert lock['step0']['quoted_ok'] is True
    assert lock['code_files'] == list(E.CODE_FILES)


def test_the_identities_saved_runs_are_in_the_archive():
    a = _shared('data', 'model_outputs')
    if a is None:
        pytest.skip('the archive is not on hand')
    for k, d in E.IDENTITIES.items():
        if d['kind'] == 'fly':
            p = a / E.E147_RESULTS / 'step1' / 'family' / d['wiring'] / d['fly'] / f"{d['against_tag']}_run.json"
        else:
            p = a / E.E181_RESULTS / 'read' / f"{d['against_tag']}_run.json"
        assert p.exists(), p


# ---------------------------------------------------------------------------
# the archive's variants

def test_write_variants_from_run_json():
    rd = E.archive_dir() / 'read'
    rd.mkdir(parents=True)
    tb, tp = E.b_rows()[0]['tag'], E.p_rows()[0]['tag']
    for t, extra in ((tb, dict(input_variant='repro', e147_tag='family_megamat_f0_P3', start='fit')), (tp, {})):
        (rd / f'{t}_run.json').write_text(json.dumps(dict(
            tag=t, model='family', reading='read', params=dict(fixed_thr=1.0), params_off=dict(fixed_thr=1.0),
            pulse=3.0, timing=dict(time_stim_end=3.0, time_end=3.25), arm_kws={}, hold=dict(thr_factor=1.0),
            **extra)))
    _write_reads([_row(tb, host='viki', lane='viki-1'), _row(tp, host='viki', lane='viki-1')])
    df = E.write_variants()
    assert list(df['tag']) == sorted([tb, tp]) and set(df['wave']) == {'B', 'P'}
    b = df[df['tag'] == tb].iloc[0]
    assert b['fly'] == 'f0' and b['e147_tag'] == 'family_megamat_f0_P3' and b['pulse'] == 3.0
    p = df[df['tag'] == tp].iloc[0]
    assert p['bound'] == 'a500t' and p['base'] == E181.CELL_ARM
    (rd / 'X_megamat_P3_run.json').write_text(json.dumps(dict(tag='X_megamat_P3')))
    with pytest.raises(ValueError, match='no row'):
        E.write_variants()


def test_the_cli_parts():
    assert set(E.PARTS) >= {'step0', 'copy-lock', 'identity', 'plan', 'list', 'read', 'score', 'variants'}
    with pytest.raises(SystemExit):
        E.main(['--part', 'read'])


def test_archive_registers_e198():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[E.EXPERIMENT] == ('variants.csv',)
    assert E.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[E.EXPERIMENT]
    for c in ('variant', 'base', 'kind', 'arm', 'panel', 'wiring', 'wave', 'fly', 'setting', 'start',
              'input_deviation', 'pulse', 'time_stim_end', 'kc_accom_k', 'kc_accom_tau', 'thr_factor', 'apl_factor',
              'fixed_thr', 'wAPLKC_scale'):
        assert c in A.PARAM_COLS, c


def test_input_gate_follows_e147s_rule():
    """The 'e147' input row passes on a hash match, or on last-bit differences within E147's INPUT_ATOL of the saved
    input (another host's BLAS); a larger difference, another shape or no saved input fails."""
    from experiments import E147_megamat_input_flies as A147
    orn = pd.DataFrame(np.arange(12.0).reshape(3, 4))
    assert E.input_gate('a' * 64, 'a' * 64, orn, None)['differ'] == 0
    last_bits = orn + 8.5e-14
    g = E.input_gate('a' * 64, 'b' * 64, orn, last_bits)
    assert g['differ'] == 0 and 'largest difference' in g['value']
    assert E.input_gate('a' * 64, 'b' * 64, orn, orn + 10 * A147.INPUT_ATOL)['differ'] == 1
    assert E.input_gate('a' * 64, 'b' * 64, orn, orn.iloc[:2])['differ'] == 1
    assert E.input_gate('a' * 64, 'b' * 64, orn, None)['differ'] == 1
