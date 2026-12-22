"""Tests of experiments/E202_pulse_stage_fit.py (E202, megamat's stage fit made at the flies' pulses), on planted
records, tables and losses, with no model run: the planned rows and their budgets, the points and arms, the five
factors' bounds, E136's search and its deterministic replay from the call record (the driver end to end with the reads
and the score replaced, stopped mid-call and started again), the claims, step 0's stop rule and its readers of E201's
and E200's records, the falls, holds and near-ties, the outcome letters, each gate (steps 2, 3 and 3h, the twin), the
lock's checks and the archive's registration; where the shared directory is on hand, the committed lock against the
code."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E202_pulse_stage_fit as E

START = dict(aplpn=-1.8640963510369546, kckc=1.1748794887777576, inhadd=3.477822174445807, inhsc=0.08950048164176685,
             dep=0.0)
TARGET = np.array([-1.6, 1.0, 3.9, 0.2, 0.9])
STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results, local and archive folders, and E200's and E201's results, are temporary ones; the code state is
    planted; git is not asked for commits."""
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(E.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setitem(E.DIRS, 'archive', tmp_path / 'archive')
    monkeypatch.setitem(E.DIRS, f'results_{E.E200_RESULTS}', tmp_path / 'e200')
    monkeypatch.setitem(E.DIRS, f'results_{E.E201_RESULTS}', tmp_path / 'e201')
    monkeypatch.setattr(E, '_STATE', dict(digest='D' * 64))
    monkeypatch.setattr(E.H, 'code_commits', lambda *a, **k: dict(queue_commit='c0ffee', queue_dirty=False))


def _shared(*parts):
    try:
        p = E.H.shared_dir().joinpath(*parts)
        return p if p.exists() else None
    except (OSError, FileNotFoundError):
        return None


def _lock():
    return dict(sha256='L', results_sha256='L', budget=E.BUDGET, budget_twin=E.BUDGET_TWIN,
                reads=dict(planned=[{k: r[k] for k in E.LIST_KEYS} for r in E.planned_rows()]),
                fit=dict(start=dict(START), first_steps=dict(zip(E.COORDS, [float(x) for x in E.first_steps()])),
                         max_calls=E.MAX_CALLS),
                bars=dict(bar=E.BAR, bar_3s=0.07418040891615504))


def _quad(z) -> float:
    return float(np.sum((np.array([float(z[c]) for c in E.COORDS]) - TARGET) ** 2))


# ---------------------------------------------------------------------------
# the plan

def test_planned_rows_waves_and_budgets():
    rows = E.planned_rows()
    assert len(rows) == 388 and len({r['tag'] for r in rows}) == 388
    n = pd.Series([r['wave'] for r in rows]).value_counts().to_dict()
    assert n == dict(I=2, F=160, P=8, G=26, H=24, W=160, X=8)
    assert {w: d['budget'] for w, d in E.WAVES.items()} == n
    assert 2 + 160 + 8 + 26 + 24 <= E.BUDGET == 230 and 388 <= E.BUDGET_TWIN == 400
    f = [r for r in rows if r['wave'] == 'F']
    assert [r['tag'] for r in f[:4]] == ['fitp000_megamat_real', 'fitp000_megamat_M1', 'fitp001_megamat_real',
                                         'fitp001_megamat_M1']
    assert all(r['pulse'] == 3.0 and r['panel'] == 'megamat' for r in f)
    w = [r for r in rows if r['wave'] == 'W']
    assert w[0]['tag'] == 'twinp000-p05_megamat_real' and all(r['pulse'] == 0.5 for r in w)
    p = [r for r in rows if r['wave'] == 'P']
    assert [(r['arm'], r['wiring'], r['pulse']) for r in p] == (
        [('fitpt', x, 3.0) for x in E.T_WIRINGS] + [('fitpt-p05', x, 0.5) for x in E.T_WIRINGS])
    g = [r for r in rows if r['wave'] == 'G']
    assert [(r['panel'], r['wiring']) for r in g[:2]] == [('megamat', 'P1'), ('megamat', 'P2')]
    assert sorted({r['panel'] for r in g[2:]}) == ['apl16', 'mixtures', 'validation2']
    assert all(len([r for r in g if r['panel'] == pn]) == 8 for pn in ('apl16', 'mixtures', 'validation2'))
    assert all(r['pulse'] == (2.0 if r['panel'] == 'apl16' else 3.0) for r in g)
    h = [r for r in rows if r['wave'] == 'H']
    assert all(r['pulse'] == 0.5 and r['arm'] == 'fitpt-p05' for r in h) and 'megamat' not in {r['panel'] for r in h}
    # the budgets refuse a list past them
    E.append_reads([r for r in rows if r['wave'] == 'F'][:4])
    with pytest.raises(RuntimeError):
        E.append_reads([r for r in rows if r['wave'] == 'G'], budgets={'F': 160, 'G': 20})
    with pytest.raises(RuntimeError):
        E.check_budget(pd.DataFrame(dict(wave=['F'] * 160 + ['G'] * 26 + ['H'] * 24 + ['P'] * 8 + ['I'] * 13)),
                       budgets={'F': 160, 'G': 26, 'H': 24, 'P': 8, 'I': 13})


def test_points_arms_and_pulses():
    assert E.call_arm(5) == 'fitp005' and E.call_arm(5, twin=True) == 'twinp005-p05'
    assert E.point_of_arm('twinp005-p05') == ('twinp005', 0.5) and E.point_of_arm('fitpt') == ('fitpt', None)
    with pytest.raises(ValueError):
        E.call_point(80)
    pt = E.make_point('fitp000', START)
    assert pt['p'] == 0.01 and pt['tau'] == 1.0
    a = E.make_arm('fitp000', pt)
    assert a.base == 'fitted' and a.adaptation == 'dep' and a.kwargs() == dict(bouton_ves_p=0.01, bouton_tau_r=1.0)
    # step I's e181: the release probability exactly 0.03, as E181 wrote it; e175: no depletion
    e181 = E.make_point('identity-e181', {k: START[k] for k in E.E136_COORDS}, 0.03)
    assert e181['p'] == 0.03 and E.arm_kws(e181) == dict(bouton_ves_p=0.03, bouton_tau_r=1.0)
    e175 = E.make_point('identity-e175', {k: START[k] for k in E.E136_COORDS})
    assert e175['p'] is None and E.arm_kws(e175) == {} and E.make_arm('fitted', e175).adaptation == ''
    assert E.pulse_kws(None) == {} and E.pulse_kws(0.5)['pulse'] == 0.5 and E.pulse_kws(0.5)['record'] == {}
    # a point is written once
    E.write_point(pt)
    E.write_point(dict(pt))
    with pytest.raises(RuntimeError):
        E.write_point(E.make_point('fitp000', dict(START, dep=0.1)))


def test_bounds_and_clip():
    lo, hi = E.DEP_BOUNDS
    assert np.isclose(E.DEP_START * np.exp(lo), 0.003) and np.isclose(E.DEP_START * np.exp(hi), 0.05)
    zc, pen = E.clip([START[c] for c in E.COORDS])
    assert pen == 0.0 and zc == tuple(START[c] for c in E.COORDS)
    zc, pen = E.clip([START[c] for c in E.E136_COORDS] + [hi + 0.5])
    assert zc[-1] == hi and np.isclose(pen, 0.5 / 0.1)
    assert 'dep high' in E.at_bound(zc)
    assert list(E.first_steps())[-1] == pytest.approx(np.log(3.0))


# ---------------------------------------------------------------------------
# the search and its record

def test_search_restarts_at_half_the_steps_from_the_first_runs_best():
    """A loss that the first run settles on early: one restart from its best point at half the steps, the 80 calls
    kept."""
    x0 = [START[c] for c in E.COORDS]
    pts = []

    def ev(k, zc, run, call):
        pts.append((k, run))
        return float(np.sum(np.abs(np.array(zc) - TARGET)) ** 0.5)

    res = E.search(ev, x0, E.first_steps(), 80)
    assert res['n_calls'] <= 80 and [k for k, _ in pts] == list(range(len(pts)))
    if res['restarted']:
        first = [o for o in res['order'] if o['run'] == 'first']
        assert res['restart_from'] == min(first, key=lambda o: o['loss'])['k']
        assert any(o['run'] == 'restart' for o in res['order'])


def test_call_record_replays_without_reading_and_stops_on_divergence(tmp_path):
    x0 = [START[c] for c in E.COORDS]
    path = tmp_path / 'calls.json'
    rec = E.CallRecord(path, 'fit')
    n = {'read': 0}

    def ev(k, zc, run, call):
        r = rec.expect(k, zc, run)
        if r is not None and r['state'] == 'scored':
            return r['loss']
        if r is None:
            rec.add(k, zc, run, call, E.call_point(k))
        n['read'] += 1
        v = _quad(dict(zip(E.COORDS, zc)))
        rec.score(k, dict(loss=v))
        return v

    first = E.search(ev, x0, E.first_steps(), 80)
    assert n['read'] == first['n_points'] == len(json.loads(path.read_text())['points'])
    rec2 = E.CallRecord(path, 'fit')

    def replay(k, zc, run, call):
        r = rec2.expect(k, zc, run)
        assert r is not None and r['state'] == 'scored', 'a recorded call was read again'
        return r['loss']

    again = E.search(replay, x0, E.first_steps(), 80)
    assert again['best'] == first['best'] and again['order'] == first['order']
    # a record that the search does not propose again stops it
    d = json.loads(path.read_text())
    d['points'][3]['z_clipped'][0] += 1e-9
    path.write_text(json.dumps(d))
    rec3 = E.CallRecord(path, 'fit')
    with pytest.raises(E.Diverged):
        E.search(lambda k, zc, run, call: rec3.expect(k, zc, run)['loss'], x0, E.first_steps(), 80)


def _driver_env(monkeypatch, reads, fail_at=None):
    """The driver's heavy parts replaced: the lock, the code state, step 0, step I and the stages planted; a read
    writes its row (counted in `reads`; `fail_at` a tag whose read raises); a call's loss the quadratic of its point."""
    lock = _lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(E, 'lane_start', lambda lane, log=print: (lock, dict(digest='D' * 64)))
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, digest=None, which=E.IDENTITY_KEYS: 'exact')
    monkeypatch.setattr(E, 'check_stages', lambda log=print: tuple(STAGES))
    monkeypatch.setattr(E, 'POLL_S', 0.0)
    E._write_json(E.out_dir() / 'step0.json', dict(open=True, why='planted'))

    def fake_read(row, lane, lock, ctx, reclaim=False, done=None, log=print):
        tag = str(row['tag'])
        if fail_at and tag == fail_at[0]:
            fail_at.clear()
            raise RuntimeError('a planted stop')
        ok, why = E.row_ready(row, lock, ctx.code_digest)
        assert ok, why
        reads.append(tag)
        q = E.out_dir() / f'reads_h_{lane}.csv'
        old = pd.read_csv(q) if q.exists() else pd.DataFrame()
        r = dict(tag=tag, arm=row['arm'], panel=row['panel'], wiring=row['wiring'], rate_on=0.0915,
                 rate_off=0.2, frac_on_target=0.0915, frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False,
                 max_count_on=9, max_count_off=12, late_share_on=0.1, late_share_off=0.2, code_digest='D' * 64)
        pd.concat([old, pd.DataFrame([r])], ignore_index=True).to_csv(q, index=False)
        return r

    def fake_score(arm, log=print):
        z = E.load_point(E.point_of_arm(arm)[0])['z']
        rt = E.reads_table()
        rows = [rt[rt.tag == E.tag_of(arm, 'megamat', w)].iloc[-1].to_dict() for w in E.FIT_WIRINGS]
        sc = dict(stage_error=_quad(z), stage_error_real=_quad(z) + 0.01, stage_error_M1=_quad(z) - 0.01,
                  **{f'{s}_error': 1.0 for s in STAGES},
                  **{f'{s}_error_{w}': 1.0 for s in STAGES for w in E.FIT_WIRINGS})
        return E.call_values(rows, sc, STAGES)

    monkeypatch.setattr(E, 'read', fake_read)
    monkeypatch.setattr(E, 'score_call', fake_score)
    return lock


def test_the_driver_replays_its_calls_after_a_stop(monkeypatch):
    """The fit by claims end to end (reads and scores planted): stopped during a call's read, the driver started again
    replays every recorded call without reading it again, reads only what is missing, and ends at the same point as
    an uninterrupted fit; step 2's rows are listed at the end."""
    reads = []
    _driver_env(monkeypatch, reads, fail_at=['fitp012_megamat_M1'])
    with pytest.raises(RuntimeError, match='planted stop'):
        E.part_fit(lane='t-1')
    rec = json.loads(E.calls_path('fit').read_text())
    assert [p['state'] for p in rec['points']][-1] == 'listed' and len(rec['points']) == 13
    assert len(reads) == 25 and not (E.out_dir() / 'claims' / 'driver-fit').exists()
    out = E.part_fit(lane='t-1')
    assert len(reads) == len(set(reads)) == 2 * out['n_points']
    assert reads[25] == 'fitp012_megamat_M1'
    # an uninterrupted fit in other folders reaches the same point
    res = E.search(lambda k, zc, run, call: _quad(dict(zip(E.COORDS, zc))), [START[c] for c in E.COORDS],
                   E.first_steps(), 80)
    assert out['best_k'] == res['best']['k'] and out['n_points'] == res['n_points']
    assert out['best_z'] == dict(zip(E.COORDS, res['best']['z']))
    rl = E.read_list()
    assert set(rl[rl.wave == 'P'].tag) == {r['tag'] for r in E.point_rows('fit')}
    assert E.load_point('fitpt')['z'] == out['best_z']
    rec = json.loads(E.calls_path('fit').read_text())
    assert all(p['state'] == 'scored' for p in rec['points']) and rec['result']['best_k'] == out['best_k']
    assert all('max_count_on' in p and 'late_share_on' in p for p in rec['points'])
    # a third start replays the whole record and reads nothing
    n = len(reads)
    assert E.part_fit(lane='t-1')['best_k'] == out['best_k'] and len(reads) == n


def test_the_fit_is_not_made_when_e200_reported_b_before_its_first_call(monkeypatch):
    reads = []
    _driver_env(monkeypatch, reads)
    E._write_json(E._results(E.E200_RESULTS) / 'score.json', dict(letters=dict(first='b')))
    with pytest.raises(RuntimeError, match=r'E200'):
        E.part_fit(lane='t-1')
    assert not reads and not E.load_point('fitp000')


# ---------------------------------------------------------------------------
# claims

def test_claims_no_double_read_and_release_on_failure(monkeypatch):
    from experiments import E134_population_baseline as B
    from experiments import E177_bouton_depletion_pulses as D
    lock = _lock()
    monkeypatch.setattr(E, 'row_ready', lambda row, lock, digest=None: (True, ''))
    monkeypatch.setattr(D, 'check_memory', lambda *a, **k: None)
    ctx = E.ctx_of(lock, 'D' * 64)
    row = E.call_rows(0)[0]
    calls = []

    def boom(row, label=''):
        calls.append(row['tag'])
        raise RuntimeError('planted')

    monkeypatch.setattr(E, 'simulate_row', boom)
    # claimed by another process: not read
    assert B.claim(row['tag'], 'other-1', root=E.out_dir())
    assert E.read(row, 't-1', lock, ctx) is None and not calls
    B.release(row['tag'], root=E.out_dir())
    # done already: not read
    assert E.read(row, 't-1', lock, ctx, done={row['tag']}) is None and not calls
    # a failed read releases its own claim
    with pytest.raises(RuntimeError, match='planted'):
        E.read(row, 't-1', lock, ctx)
    assert calls == [row['tag']] and not (E.out_dir() / 'claims' / row['tag']).exists()
    # the driver's claim: one at a time
    assert E.driver_claim('fit', 't-1')
    c = json.loads((E.out_dir() / 'claims' / 'driver-fit' / 'claim.json').read_text())
    assert c['lane'] == 't-1'
    assert not E.driver_claim('fit', 't-2')     # this process holds it
    B.release('driver-fit', root=E.out_dir())


def test_rows_are_ready_only_under_step0_step_i_and_a_written_point(monkeypatch):
    lock = _lock()
    row = E.call_rows(0)[0]
    st = {'v': 'missing'}
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, digest=None, which=E.IDENTITY_KEYS: st['v'])
    assert not E.row_ready(dict(E.identity_rows()[0]), lock)[0]
    assert 'step 0' in E.row_ready(row, lock)[1]
    E._write_json(E.out_dir() / 'step0.json', dict(open=True))
    assert 'step I' in E.row_ready(row, lock)[1]
    st['v'] = 'exact'
    assert 'not written' in E.row_ready(row, lock)[1]
    E.write_point(E.make_point('fitp000', START))
    assert E.row_ready(row, lock) == (True, '')


def test_drivers_running_reads_the_heartbeat():
    assert E.drivers_running() == []
    E._heartbeat('fit', done=False)
    assert E.drivers_running() == ['fit']
    E._heartbeat('fit', done=True)
    assert E.drivers_running() == []


# ---------------------------------------------------------------------------
# step 0

def test_step0_rule_on_planted_shares():
    firm = dict.fromkeys(E.STEP0_SETTINGS, 0.9)
    assert E.step0_rule(firm, False)['open'] is False
    one = dict(firm, accom=0.79)
    r = E.step0_rule(one, False)
    assert r['open'] is True and r['under'] == ['accom']
    assert E.step0_rule(dict(firm, accom=0.8), False)['open'] is False       # "fewer than 0.8"
    assert E.step0_rule(dict(firm, accom=None), False)['open'] is None
    assert E.step0_rule(one, True)['open'] is False                           # E200's (b) first
    assert E.step0_rule(dict(firm, accom=None), True)['open'] is False


def _e201_table(shares):
    rows = []
    for k, arm in E.STEP0_SETTINGS.items():
        sh = shares[k]
        rows.append(dict(setting=f'{arm}@flies', pulse='flies', kind='e139@0.030', what='e139', bar='0.030',
                         cls_scored='megamat only', read_as='of record', share_scored=sh, stands=sh >= 0.8,
                         near_tie=sh < 0.8, at_threshold=abs(sh - 0.8) <= 0.025,
                         shares=json.dumps({'megamat only': sh, 'holds': 1 - sh})))
        rows.append(dict(rows[-1], kind='e139@0.063', bar='0.063', share_scored=0.1,
                         shares=json.dumps({'megamat only': 0.1, 'does not improve': 0.9})))
    rows.append(dict(rows[-1], setting='fitted@flies', kind='e139@0.030'))
    return pd.DataFrame(rows)


def test_step0_reads_e201s_shares_and_its_letter(monkeypatch):
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: _lock())
    d = E._results(E.E201_RESULTS)
    d.mkdir(parents=True)
    assert E.part_step0()['open'] is None                       # E201's score not out: step 0 waits
    _e201_table(dict.fromkeys(E.STEP0_SETTINGS, 0.9)).to_csv(d / 'class_shares.csv', index=False)
    (d / 'classes.json').write_text(json.dumps(dict(outcome=dict(letter='a'), lock_sha256='x')))
    rec = E.part_step0()
    assert rec['open'] is False and rec['e201_letter_agrees'] is True and rec['shares']['dep0.01'] == 0.9
    t = pd.read_csv(E.out_dir() / 'step0_shares.csv')
    assert list(t.key) == list(E.STEP0_SETTINGS) and not t.under.any()
    _e201_table(dict(dict.fromkeys(E.STEP0_SETTINGS, 0.9), **{'dep0.03': 0.46})).to_csv(d / 'class_shares.csv',
                                                                                     index=False)
    (d / 'classes.json').write_text(json.dumps(dict(outcome=dict(letter='b'))))
    rec = E.part_step0()
    assert rec['open'] is True and rec['rule']['under'] == ['dep0.03']
    # a letter that disagrees with the shares' rule: step 0 waits for planning
    (d / 'classes.json').write_text(json.dumps(dict(outcome=dict(letter='a'))))
    assert E.part_step0()['open'] is None
    # E200's (b) stops it; an unreadable E200 record makes it wait
    (d / 'classes.json').write_text(json.dumps(dict(outcome=dict(letter='b'))))
    E._write_json(E._results(E.E200_RESULTS) / 'score.json', dict(outcome=dict(letter='b')))
    assert E.part_step0()['open'] is False
    E._write_json(E._results(E.E200_RESULTS) / 'score.json', dict(something='else'))
    assert E.part_step0()['open'] is None


def test_shares_from_e182s_form_and_letters():
    t = _e201_table(dict.fromkeys(E.STEP0_SETTINGS, 0.7))
    t182 = t[t.kind == 'e139@0.030'].drop(columns=['bar', 'what']).assign(kind='e139')
    s = E.shares_from_table(t182)
    assert set(s) == set(E.STEP0_SETTINGS) and all(v['share'] == 0.7 for v in s.values())
    assert E.megamat_only_share(dict(cls_scored='megamat only', share_scored=0.4)) == 0.4
    assert E.megamat_only_share(dict(shares=json.dumps({'holds': 1.0}))) == 0.0
    assert E.letter_in(dict(letters=dict(first='c'))) == (True, 'c')
    assert E.letter_in(dict(outcome=dict(letter='b'))) == (True, 'b')
    assert E.letter_in(dict(letter=None)) == (True, None)
    assert E.letter_in(dict(x=1)) == (False, None)


# ---------------------------------------------------------------------------
# the falls, the letters and the gates

def test_falls_holds_and_near_ties():
    b3 = 0.07418040891615504
    assert E.falls_of(None)['read'] is False
    f = E.falls_of(-0.05, E.BAR, b3)
    assert f['falls'] is False and f['near_tie'] is False
    f = E.falls_of(-0.063, E.BAR, b3)
    assert f['falls'] is False                                   # "by more than 0.063"
    f = E.falls_of(-0.07, E.BAR, b3)
    assert f['falls'] and f['near_tie'] and not f['beyond_both']
    f = E.falls_of(-0.08, E.BAR, b3)
    assert f['falls'] and f['beyond_both'] and not f['near_tie']
    assert E.pulse_only(-0.15, -0.05) is True and E.pulse_only(-0.10, -0.05) is False and E.pulse_only(None, 0) is None


def test_outcome_letters():
    b3 = 0.07418040891615504
    s0 = dict(open=True, why='')
    big, tie, none = E.falls_of(-0.09, E.BAR, b3), E.falls_of(-0.07, E.BAR, b3), E.falls_of(-0.01, E.BAR, b3)
    holds = dict(status='read', cls='holds')
    pays = dict(status='read', cls='megamat only', panel_worse=['mixtures/cmix/on'])
    stage = dict(status='read', cls="one stage at another's cost", stage_worse=['kc_soma'])
    L = E.outcome_letters
    assert L(dict(open=False, why='firm'), 'missing', dict(read=False), None, None, None)['first'] == 'z'
    assert L(s0, 'failed', big, holds, [], False)['first'] == 'z'
    assert L(dict(open=None, why='w'), 'exact', big, holds, [], False)['first'] is None
    assert L(s0, 'missing', big, holds, [], False)['first'] is None
    assert L(s0, 'exact', dict(read=False), None, None, None)['first'] is None
    c = L(s0, 'exact', none, None, None, False)
    assert c['first'] == 'c' and c['d'] is False
    a = L(s0, 'exact', big, holds, [], False)
    assert a['first'] == 'a' and a['d'] is False and a['e'] is False
    b = L(s0, 'exact', big, pays, ['real: band'], False)
    assert b['first'] == 'b' and b['pays'] == ['mixtures/cmix/on'] and b['e'] is True
    assert L(s0, 'exact', tie, stage, [], False)['first'] == 'b'
    gap = L(s0, 'exact', tie, holds, [], False)
    assert gap['first'] is None and gap['d'] is True and 'both bars' in gap['why']
    assert L(s0, 'exact', big, dict(status='read', cls='does not improve'), [], False)['first'] is None
    assert L(s0, 'exact', big, dict(status='not read'), None, False)['first'] is None
    assert L(s0, 'exact', none, None, None, True)['d'] is True               # halves that disagree


def test_each_gate():
    g = E.gates_of(dict())
    assert g == dict(P=False, G=None, W=None, H=None, X=None)
    g = E.gates_of(dict(fit_done=True, fall=E.falls_of(-0.01, E.BAR, 0.074)))
    assert g['P'] is True and g['G'] is False and g['W'] is False and g['X'] is False and g['H'] is None
    fall = E.falls_of(-0.09, E.BAR, 0.074)
    g = E.gates_of(dict(fit_done=True, fall=fall))
    assert g['G'] is True and g['W'] is True and g['H'] is None and g['X'] is False
    assert E.gates_of(dict(fit_done=True, fall=fall, holds=False))['H'] is False
    assert E.gates_of(dict(fit_done=True, fall=fall, holds=True))['H'] is True
    assert E.gates_of(dict(fit_done=True, fall=fall, holds=True, twin_done=True))['X'] is True


def test_release_lists_only_the_open_waves_and_the_twin_waits_for_a_fall(monkeypatch):
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: _lock())
    E._write_json(E.out_dir() / 'step0.json', dict(open=True))
    assert E.gate_open('fit') == (True, '')
    assert not E.gate_open('twin')[0]
    rl = E.part_release(score=False)
    assert not len(rl)                                            # nothing done: nothing listed
    E._write_json(E.calls_path('fit'), dict(run='fit', points=[], result=dict(best_k=3, best_loss=0.9,
                                                                               best_z=dict(START))))
    rl = E.part_release(score=False)
    assert set(rl.wave) == {'P'} and len(rl) == 8 and E.load_point('fitpt')['p'] == 0.01
    E._write_json(E.out_dir() / 'score.json', dict(gates=dict(P=True, G=False, W=False, H=None, X=False)))
    assert set(E.part_release(score=False).wave) == {'P'}
    E._write_json(E.out_dir() / 'score.json', dict(gates=dict(P=True, G=True, W=True, H=None, X=False)))
    assert E.gate_open('twin') == (True, '')
    rl = E.part_release(score=False)
    assert set(rl.wave) == {'P', 'G'} and len(rl) == 8 + 26
    E._write_json(E.out_dir() / 'score.json', dict(gates=dict(P=True, G=True, W=True, H=True, X=False)))
    rl = E.part_release(score=False)
    assert set(rl.wave) == {'P', 'G', 'H'} and len(rl) == 8 + 26 + 24
    assert E.best_arms() == dict(fitpt='fitp003')
    assert E.tag_for('fitpt', 'megamat', 'real', E.best_arms()) == 'fitp003_megamat_real'
    assert E.tag_for('fitpt', 'megamat', 'P3', E.best_arms()) == 'fitpt_megamat_P3'
    assert E.tag_for('fitpt', 'apl16', 'real', E.best_arms()) == 'fitpt_apl16_real'


# ---------------------------------------------------------------------------
# the readings of a call

def test_hold_penalty_and_call_values():
    ok = dict(rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2, wiring='real')
    miss = dict(ok, rate_on=0.0915 * 1.02, wiring='M1')
    assert E.hold_penalty([ok]) == 0.0
    assert E.hold_penalty([ok, miss]) == pytest.approx(0.02 / 0.1)
    st = ('a', 'b')
    sc = dict(stage_error=1.0, stage_error_real=1.1, stage_error_M1=0.95, a_error=0.5, b_error=0.6,
              **{f'{s}_error_{w}': 0.5 for s in st for w in E.FIT_WIRINGS})
    v = E.call_values([dict(ok, max_count_on=7, max_count_off=9, late_share_on=0.1, late_share_off=0.3),
                       dict(miss, max_count_on=8, max_count_off=11, late_share_on=0.2, late_share_off=0.1)], sc, st)
    assert v['loss'] == pytest.approx(1.0 + 0.2) and v['stage_error_mean_wirings'] == pytest.approx(1.025)
    assert v['max_count_on'] == 8 and v['max_count_off'] == 11 and v['late_share_on'] == pytest.approx(0.15)
    assert v['reads']['M1']['hold_fails'] is True and v['reads']['real']['hold_fails'] is False


# ---------------------------------------------------------------------------
# the lock and the archive

def test_check_lock_refuses_changed_constants():
    lock = dict(_lock(), waves={w: dict(budget=d['budget']) for w, d in E.WAVES.items()},
                fit=dict(_lock()['fit'], coords=list(E.COORDS), bounds=dict(dep=list(E.DEP_BOUNDS)),
                         dep_start=E.DEP_START, wirings=list(E.FIT_WIRINGS)),
                bars=dict(bar=E.BAR, bar_3s_quoted=E.BAR_3S_QUOTED),
                step0=dict(settings=E.STEP0_SETTINGS, firm=E.FIRM_SHARE),
                identities=dict(checks={k: {} for k in E.IDENTITIES}))
    E.check_lock(lock)
    for bad in (dict(budget=231), dict(bars=dict(bar=0.06, bar_3s_quoted=0.074)),
                dict(fit=dict(lock['fit'], max_calls=81)), dict(step0=dict(settings=E.STEP0_SETTINGS, firm=0.9))):
        with pytest.raises(ValueError):
            E.check_lock(dict(lock, **bad))


def test_the_committed_lock_against_the_code():
    if not E.LOCK_COPY.exists():
        pytest.skip('no lock committed yet')
    lock = json.loads(E.LOCK_COPY.read_text())
    E.check_lock(lock)
    assert lock['fit']['start']['dep'] == 0.0 and lock['fit']['max_calls'] == 80
    assert lock['bars']['bar'] == 0.063 and abs(lock['bars']['bar_3s'] - 0.074) <= 0.001
    assert lock['record']['ok'] is True
    assert {p['id'] for p in lock['open_points']} >= {'loss_mean', 'step0_source', 'gap_letter', 'class_letters'}
    assert lock['reads']['n_planned'] == 388
    shared = _shared('results', E.EXPERIMENT, 'lock.json')
    if shared is not None:
        from experiments import E190_glomerulus_apl_site_fits as M
        assert M.amended_from(shared.read_text(), E.LOCK_COPY.read_text())


def test_archive_registers_e202():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[E.EXPERIMENT] == ('variants.csv',)
    assert E.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[E.EXPERIMENT]
    for c in ('variant', 'base', 'kind', 'arm', 'panel', 'wiring', 'wave', 'point', 'call', 'fit', 'pulse', 'z_dep',
              'z_aplpn', 'bouton_ves_p', 'bouton_tau_r', 'thr_factor', 'apl_factor', 'pn_inhadd'):
        assert c in A.PARAM_COLS, c


# ---------------------------------------------------------------------------
# lock amendment a1 (step 0 stops the fit at (z) under a1, the locked verdict beside)

A1_READ = dict(megamat_only={'dep0.01': 0.563, 'dep0.03': 0.794, 'accom': 0.483},
               holds={'dep0.01': 0.0, 'dep0.03': 0.05, 'accom': 0.0},
               cls_rest={'dep0.01': {"one stage at another's cost": 0.437},
                         'dep0.03': {"strength at another view's cost": 0.156},
                         'accom': {"one stage at another's cost": 0.506, "strength at another view's cost": 0.011}},
               cmix={'dep0.01': 0.945, 'dep0.03': 0.872, 'accom': 1.0})


def _a1_tables(megamat_only=None, cmix=None, drop=None):
    """E201's class_shares.csv and panel_costs.csv as they stand for the three settings (E201's score of 2026-12-21),
    with values changed where given."""
    mo = dict(A1_READ['megamat_only'], **(megamat_only or {}))
    cm = dict(A1_READ['cmix'], **(cmix or {}))
    cs, pc = [], []
    for k, arm in E.STEP0_SETTINGS.items():
        if k == drop:
            continue
        sh = {'megamat only': mo[k], **A1_READ['cls_rest'][k]}
        if A1_READ['holds'][k]:
            sh['holds'] = A1_READ['holds'][k]
        cs.append(dict(setting=f'{arm}@flies', pulse='flies', kind='e139@0.030', what='e139', bar='0.030',
                       cls_scored='megamat only', read_as='of record', share_scored=mo[k], stands=False,
                       near_tie=True, at_threshold=False, shares=json.dumps(sh)))
        cs.append(dict(cs[-1], kind='e139@0.063', bar='0.063', shares=json.dumps({'does not improve': 1.0})))
        for view in ('strength', 'every view'):
            for against in ('family', 'fitted'):
                pc.append(dict(setting=f'{arm}@flies', pulse='flies', own=True, against=against, other='',
                               panel='mixtures/cmix/on', view=view, beside=False,
                               share_worse=cm[k] if (view, against) == ('strength', 'family') else 0.0,
                               share_nearer=0.0))
        pc.append(dict(pc[-1], panel='validation2/validation2/on', share_worse=1.0))
    return pd.DataFrame(cs), pd.DataFrame(pc)


def _write_e201(letter='b', **k):
    d = E._results(E.E201_RESULTS)
    d.mkdir(parents=True, exist_ok=True)
    cs, pc = _a1_tables(**k)
    cs.to_csv(d / 'class_shares.csv', index=False)
    pc.to_csv(d / 'panel_costs.csv', index=False)
    (d / 'classes.json').write_text(json.dumps(dict(outcome=dict(letter=letter), lock_sha256='x')))
    return d


def test_a1_record_is_the_notes_word_for_word():
    a1 = E.AMENDMENT_A1
    assert list(a1) == ['id', 'provenance', 'applied', 'note', 'amends', 'in_view', 'written', 'sequence', 'source',
                        'values', 'verdict_as_locked', 'verdict', 'ruling', 'reason', 'no_new_rule',
                        'if_values_differ', 'e200', 'marking', 'closes']
    assert a1['id'] == 'a1' and a1['applied'] == 'by disco 2026-12-21 20:37, as returned'
    assert a1['note'] == dict(path=E.A1_NOTE, sha256=E.A1_NOTE_SHA256)
    assert a1['sequence']['the ruling'] == ('planner spawned 2026-12-21 20:23; returned 20:32; its form as an '
                                            'amendment 20:37')
    assert a1['sequence']['this lock'].endswith('c4180ae7a80671228d0ff6a58e28c5869f6b012bb4fdb86e4dd651304cc55a8d')
    assert a1['values']['tolerance'] == 0.0005 and a1['values']['kind'] == 'e139@0.030'
    assert a1['verdict'] == dict(open=False, letter='z', words=a1['verdict']['words'])
    assert a1['verdict_as_locked']['open'] is True and '<' not in E.A1_RECORD_TEXT
    note = _shared(*E.A1_NOTE.split('/'))
    if note is not None:
        import hashlib
        text = note.read_text()
        assert hashlib.sha256(note.read_bytes()).hexdigest() == E.A1_NOTE_SHA256
        blk = text.split('```json\n', 1)[1].split('\n```', 1)[0]
        for a, b in E.A1_FILLS:
            assert blk.count(a) == 1
            blk = blk.replace(a, b)
        assert blk == E.A1_RECORD_TEXT


def test_a1_values_read_again_from_e201s_tables():
    v = E.a1_values_from(*_a1_tables())
    a1 = E.AMENDMENT_A1['values']
    for name in ('megamat_only', 'holds', 'megamat_only_or_worse', 'control_mixtures_worse'):
        assert v[name] == pytest.approx(a1[name], abs=1e-12), name
    assert E.a1_compare(v, E.AMENDMENT_A1) == (True, [])
    # within the tolerance; beyond it; a row missing
    assert E.a1_compare(E.a1_values_from(*_a1_tables(cmix={'accom': 0.9996})), E.AMENDMENT_A1)[0]
    ok, diffs = E.a1_compare(E.a1_values_from(*_a1_tables(cmix={'accom': 0.999})), E.AMENDMENT_A1)
    assert not ok and diffs == [dict(value='control_mixtures_worse', setting='accom', a1=1.0, read=0.999)]
    ok, diffs = E.a1_compare(E.a1_values_from(*_a1_tables(drop='dep0.03')), E.AMENDMENT_A1)
    assert not ok and {d['setting'] for d in diffs} == {'dep0.03'} and len(diffs) == 4


def test_step0_verdict_under_a1_and_its_edge_cases():
    a1 = E.AMENDMENT_A1
    good = E.a1_values_from(*_a1_tables())
    # no a1 in the lock: the locked verdict stands
    assert E.step0_verdict(True, 'w', None, good) == (True, 'w', None)
    # a1 applied
    o, why, info = E.step0_verdict(True, 'as locked', a1, good)
    assert o is False and why == E.A1_WHY and info['applied'] and info['values_agree']
    assert why.startswith('(z) under amendment a1') and why.endswith('As locked, step 0 opens the fit.')
    assert info['verdict']['letter'] == 'z' and info['note'] == a1['note']
    # the locked rule waits (a share missing): open stays None, a1 not applied
    o, why, info = E.step0_verdict(None, 'a share is missing', a1, good)
    assert o is None and why == 'a share is missing' and info['applied'] is False
    # the locked rule closes it (E200's (b)): the lock's own why, a1 beside
    o, why, info = E.step0_verdict(False, "E200 has reported its outcome (b)", a1, good)
    assert o is False and why.startswith('E200') and info['applied'] is False and info['values_agree']
    # a value differs: step 0 waits for planning
    bad = E.a1_values_from(*_a1_tables(megamat_only={'dep0.03': 0.80}))
    o, why, info = E.step0_verdict(True, 'as locked', a1, bad)
    assert o is None and 'waits for planning' in why and not info['applied'] and not info['values_agree']


def _a1_lock():
    return dict(_lock(), amendment_a1=dict(E.AMENDMENT_A1, writing=dict(previous_lock_sha256='L0')))


def test_part_step0_under_a1(monkeypatch):
    lock = _a1_lock()
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    _write_e201()
    rec = E.part_step0()
    assert rec['rule']['open'] is True and rec['rule']['under'] == ['dep0.01', 'dep0.03', 'accom']
    assert rec['open_as_locked'] is True and rec['why_as_locked'] == rec['rule']['why']
    assert rec['amendment'] == 'a1' and rec['a1']['values_agree'] and rec['a1']['verdict']['open'] is False
    assert rec['open'] is False and rec['why'] == E.A1_WHY and rec['e201_letter_agrees'] is True
    t = pd.read_csv(E.out_dir() / 'step0_shares.csv')
    assert list(t.share_holds) == [0.0, 0.05, 0.0] and list(t.share_cmix_worse) == [0.945, 0.872, 1.0]
    assert list(t.share_megamat_only_or_worse) == pytest.approx([1.0, 0.95, 1.0])
    assert t.open_as_locked.all() and not t.open.any()
    # gate_open refuses every driver, and the letter is (z) with a1's why
    assert not E.gate_open('fit')[0] and not E.gate_open('twin')[0]
    lt = E.outcome_letters(E.step0_state(), 'missing', dict(read=False), None, None, None)
    assert lt['first'] == 'z' and lt['why'] == E.A1_WHY
    assert not E.row_ready(E.call_rows(0)[0], lock)[0]
    # E200's (b): the lock's own verdict, a1 beside
    E._write_json(E._results(E.E200_RESULTS) / 'score.json', dict(outcome=dict(letter='b')))
    rec = E.part_step0()
    assert rec['open'] is False and rec['open_as_locked'] is False and 'E200' in rec['why'] and not rec['a1']['applied']
    (E._results(E.E200_RESULTS) / 'score.json').unlink()
    # a value that differs from a1's: step 0 waits
    _write_e201(cmix={'dep0.03': 0.80})
    rec = E.part_step0()
    assert rec['open'] is None and rec['open_as_locked'] is True and not rec['a1']['values_agree']
    # a share missing: the locked rule waits, a1 not applied
    _write_e201(drop='accom')
    rec = E.part_step0()
    assert rec['rule']['open'] is None and rec['open'] is None and not rec['a1']['applied']


def test_the_amendment_keeps_the_locks_bytes_and_its_chain(monkeypatch, tmp_path):
    """a1 written over a copy of the committed lock: every earlier byte kept, both copies the same bytes, the chain
    holding the sha256 before and after, a record made under the lock before it still in force, a second a1 and a new
    --part lock refused."""
    from experiments import E190_glomerulus_apl_site_fits as M
    from experiments import E198_pulse_bar_panels as E198
    if not E.LOCK_COPY.exists():
        pytest.skip('no lock committed yet')
    src = json.loads(E.LOCK_COPY.read_text())
    base = {k: v for k, v in src.items() if not k.startswith('amendment_')}
    copy = tmp_path / 'E202_lock.json'
    old_text = json.dumps(base, indent=1) + '\n'
    copy.write_text(old_text)
    E.lock_path().write_text(old_text)
    monkeypatch.setattr(E, 'LOCK_COPY', copy)
    import hashlib
    before = hashlib.sha256(old_text.encode()).hexdigest()
    rec = E.write_amendment(E.AMENDMENT_A1)
    text = copy.read_text()
    assert text.startswith(old_text.rstrip()[:-1].rstrip()) and M.amended_from(text, old_text)
    assert E.lock_path().read_bytes() == copy.read_bytes()
    a1 = json.loads(text)['amendment_a1']
    assert {k: v for k, v in a1.items() if k != 'writing'} == E.AMENDMENT_A1
    assert a1['writing']['previous_lock_sha256'] == before and list(json.loads(text))[-1] == 'amendment_a1'
    lock = E.require_lock(check_git=False)
    after = hashlib.sha256(text.encode()).hexdigest()
    assert lock['sha256'] == lock['results_sha256'] == after != before
    assert E._lock_chain(lock) == {before, after}
    # a step I record made under the lock before a1 stays exact under it
    rec_i = dict(checks={k: dict(lock_sha256=before, code_digest='D' * 64, exact=True, windows_equal=True,
                                 hold_same_point=True, spikes_equal=True) for k in E.IDENTITY_KEYS})
    assert E198.combine_states(E198.states_of(rec_i, E._lock_chain(lock), 'D' * 64, E.IDENTITY_KEYS)) == 'exact'
    # a lane at the commit before a1 reads the amended shared copy as its lock amended
    copy.write_text(old_text)
    assert E.require_lock(check_git=False)['sha256'] == before
    copy.write_text(text)
    with pytest.raises(RuntimeError, match='already'):
        monkeypatch.setattr(E, 'require_lock', lambda check_git=True: json.loads(text))
        E.part_amend_a1()
    with pytest.raises(RuntimeError, match='amendments'):
        E.write_lock()
