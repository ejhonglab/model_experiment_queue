"""Tests of experiments/E199_spike_drive_refit.py (E199, the calyx fitted again under APL driven by the KCs' spikes):
the committed lock's definitions against the entry's and the code's, the lock's checks, step 0's stop rule on
synthetic clauses (each failing condition, an unread one), its pure readings (the changes, the reproduction check, the
odors' shares, E138's view check), 'the lead is kept', the step-2 stop rule and the twin's trigger, the steps' reads
and the budget, the stubs; and, where the shared directory is on hand, that the committed lock is the shared copy and
that E195's saved reads reproduce its validation2 change of record (-0.057, SE 0.006, 8 of 8; no simulation)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E195_apl_drive_stages as E
from experiments import E199_spike_drive_refit as Z
from kcq import harness as H


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results folders are temporary ones."""
    monkeypatch.setitem(Z.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(Z.DIRS, 'local', tmp_path / 'local')


def _shared_dir():
    try:
        d = H.shared_dir()
        return d if d.exists() else None
    except (FileNotFoundError, OSError):
        return None


def _committed_lock() -> dict:
    return json.loads(Z.LOCK_COPY.read_text())


# ---------------------------------------------------------------------------
# the lock

def test_the_lock_holds_every_definition_the_entry_lists():
    lock = _committed_lock()
    assert lock['experiment'] == Z.EXPERIMENT and lock['script'] == Z.SCRIPT
    for k in ('drive', 'fit', 'classes', 'lead_kept', 'budget', 'step0_stop_rule'):
        assert lock['definitions'][k]
    # the drive: E195's Sb (pn_claw_to_apl off, the boutons' input kept)
    d = lock['drive']
    assert d['arm'] == 'Sb' and d['base'] == 'A1' and d['pn_claw_to_apl'] is False and d['boutons_to_apl'] is True
    assert d['graded']['pn_claw_to_apl'] is True and d['graded']['boutons_to_apl'] is True
    # the fit: E136's search over A1's four factors from the fitted model's point, on real and M1, half a, 80 calls
    f = lock['fit']
    assert f['searched'] == ['aplpn', 'kckc', 'inhadd', 'inhsc'] and f['max_calls'] == 80
    assert f['wirings'] == ['real', 'M1'] and f['half'] == 'a' and f['half_e136'] == 'fit'
    assert f['restart_steps'] == 'half' and f['restart_min_left'] == 15
    assert set(f['start']['z']) == set(f['searched']) and f['start']['arm'] == 'A1'
    assert abs(f['start']['factors']['inhadd'] - 32.39) < 0.01      # the additive term at about 32 times the family's
    assert f['hold']['form'].startswith("E136's") and f['hold']['tied'] == ['wAPLKC_scale', 'wKCAPL_scale',
                                                                           'wPNAPL_scale']
    # the classes, with megamat's bar and the cost side
    assert set(lock['classes']) >= {'falls', 'holds', 'stands_in', 'firmly', 'near_tie'}
    b = lock['bars']
    assert (b['megamat'], b['stand_in'], b['validation2'], b['step2_stop'], b['odor_max_share'], b['se_times']) == \
        (0.063, 0.020, 0.038, 0.020, 0.5, 2.0)
    # the lead, the budget, step 0's rule
    assert lock['lead_kept']['bar'] == 0.038 and lock['lead_kept']['sets'] == ['i', 'j']
    assert lock['lead_kept']['wirings'] == list(Z.ALL_WIRINGS)
    assert lock['budget']['reads'] == 192 and lock['budget']['with_twin'] == 352
    s0 = lock['step0']
    assert '0.038' in s0['stop_rule'] and 'twice its standard error' in s0['stop_rule'] and 'half of the fall' in \
        s0['stop_rule']
    assert s0['arm'] == 'A1-Sb' and s0['base'] == 'A1-base' and s0['readings'] == list(Z.READINGS)
    assert len(s0['flies']['baseline']) == 6 and all(len(s0['flies']['halves'][h]) == 3 for h in ('a', 'b'))
    assert sorted(s0['flies']['halves']['a'] + s0['flies']['halves']['b']) == sorted(s0['flies']['baseline'])
    assert len(s0['flies']['sets']['i']['flies']) == 8 and len(s0['flies']['sets']['j']['flies']) == 6
    # the values of record step 0 must reproduce
    v = lock['values_of_record']['e195_validation2']
    assert round(v['change'], 3) == -0.057 and round(v['se'], 3) == 0.006 and v['n'] == 8 and v['n_lower'] == 8
    assert v['path'] == 'results/E195_apl_drive_stages/score.json'
    assert lock['entry_text']['text'].startswith('4. **E199') and 'Status:' not in lock['entry_text']['text']
    assert lock['queue_dirty'] is False


def test_the_locks_definitions_are_the_codes():
    lock = _committed_lock()
    assert lock['definitions'] == Z.DEFINITIONS and lock['classes'] == Z.CLASSES and lock['outcomes'] == Z.OUTCOMES
    assert lock['open_points'] == [dict(p) for p in Z.OPEN_POINTS] and lock['statements'] == list(Z.STATEMENTS)
    assert lock['budget']['steps'] == Z.STEPS
    assert set(lock['locks']) == {'e195', 'e193', 'e192', 'e151'}


def test_require_lock_refuses_a_missing_uncommitted_or_different_lock(monkeypatch, tmp_path):
    p = tmp_path / 'E199_lock.json'
    monkeypatch.setattr(Z, 'LOCK_COPY', p)
    with pytest.raises(PermissionError, match='no lock yet'):
        Z.require_lock(check_git=False)
    p.write_text(json.dumps(dict(experiment=Z.EXPERIMENT)) + '\n')
    with pytest.raises(PermissionError, match='not committed'):
        Z.require_lock()
    with pytest.raises(PermissionError, match='neither'):
        Z.require_lock(check_git=False)
    Z.lock_path().write_text('{"other": 1}\n')
    with pytest.raises(PermissionError, match='neither'):
        Z.require_lock(check_git=False)
    with pytest.raises(PermissionError, match='amended'):
        Z.copy_lock(check_git=False)
    Z.lock_path().unlink()
    assert Z.copy_lock(check_git=False) == Z._sha256_file(p)
    lock = Z.require_lock(check_git=False)
    assert lock['sha256'] == Z._sha256_file(p) == lock['results_sha256']
    with pytest.raises(PermissionError, match='not committed'):
        Z.copy_lock()


def test_step0_refuses_without_the_committed_lock(monkeypatch, tmp_path):
    monkeypatch.setattr(Z, 'LOCK_COPY', tmp_path / 'none.json')
    with pytest.raises(PermissionError):
        Z.part_step0(log=lambda *a: None)
    assert not (Z.out_dir() / Z.STEP0_JSON).exists()


def test_the_committed_lock_is_the_shared_copy():
    d = _shared_dir()
    if d is None:
        pytest.skip('the shared directory is not on hand')
    shared = d / 'results' / Z.EXPERIMENT / Z.LOCK_NAME
    if not shared.exists():
        pytest.skip('no shared copy of the lock yet')
    from experiments import E190_glomerulus_apl_site_fits as M
    assert M.amended_from(shared.read_text(), Z.LOCK_COPY.read_text())


# ---------------------------------------------------------------------------
# step 0's rule on synthetic clauses

def _halves(a=-0.05, b=-0.07, se=0.005):
    return {'a': dict(change=a, se=se), 'b': dict(change=b, se=se)}


def _sets(i=-0.03, j=-0.03, se=0.01):
    return {'i': dict(change=i, se=se), 'j': dict(change=j, se=se)}


def _shares(top=0.4):
    rest = 1.0 - top
    return pd.DataFrame(dict(odor=['ger', 'PEA', '-bCar'], fall_sq=[top, rest / 2, rest / 2],
                             share=[top, rest / 2, rest / 2]))


def _rule(halves=None, sets=None, shares=None):
    return Z.stop_rule(Z.halves_clause(halves or _halves()), Z.sets_clause(sets or _sets()),
                       Z.odor_clause(_shares() if shares is None else shares))


def test_the_stop_rule_passes_when_all_three_hold():
    v = _rule()
    assert v == dict(verdict='pass', failed=[], unread=[])


def test_the_stop_rule_stops_on_a_half_not_beyond_the_bar():
    v = _rule(halves=_halves(a=-0.0377))
    assert v['verdict'] == 'z' and v['failed'] == ['not lower beyond 0.038 against half a']
    hc = Z.halves_clause(_halves(a=-0.0377))
    assert hc['halves']['a']['near_tie'] and not hc['halves']['b']['near_tie'] and hc['near_ties'] == ['a']
    v = _rule(halves=_halves(b=0.01))
    assert v['verdict'] == 'z' and 'half b' in v['failed'][0]
    v = _rule(halves=_halves(a=-0.01, b=-0.02))
    assert v['failed'] == ['not lower beyond 0.038 against half a and half b']
    # exactly at the bar is not beyond it
    assert Z.halves_clause(_halves(a=-0.038))['holds'] is False


def test_the_stop_rule_stops_on_a_set_inside_twice_its_standard_error():
    v = _rule(sets=_sets(j=-0.0069, se=0.0104))
    assert v['verdict'] == 'z' and v['failed'] == ['not lower by twice its standard error on set j']
    v = _rule(sets=_sets(i=0.02))
    assert v['verdict'] == 'z' and v['failed'] == ['not lower by twice its standard error on set i']
    sc = Z.sets_clause(_sets(i=-0.0253, j=-0.0253, se=0.0115))
    assert sc['holds'] is True and sc['sets']['i']['margin'] > 0
    assert Z.sets_clause(_sets(i=-0.02, se=0.01))['holds'] is False          # exactly two standard errors


def test_the_stop_rule_stops_on_one_odor_carrying_more_than_half():
    v = _rule(shares=_shares(top=0.6))
    assert v['verdict'] == 'z' and v['failed'][0].startswith('one odor carries more than half of the fall (ger')
    assert Z.odor_clause(_shares(top=0.5))['holds'] is True                  # half is not more than half
    none = pd.DataFrame(dict(odor=['ger'], fall_sq=[-0.1], share=[np.nan]))
    oc = Z.odor_clause(none)
    assert oc['holds'] is False and _rule(shares=none)['failed'] == ['the squared error does not fall']


def test_the_stop_rule_names_every_failed_condition_and_waits_on_an_unread_one():
    v = _rule(halves=_halves(a=-0.03), sets=_sets(j=0.0), shares=_shares(top=0.9))
    assert v['verdict'] == 'z' and len(v['failed']) == 3
    sets = {'i': dict(change=-0.03, se=0.01), 'j': dict(dropped='ValueError: the model lacks sab')}
    sc = Z.sets_clause(sets)
    assert sc['holds'] is None and 'set j' in sc['why']
    v = Z.stop_rule(Z.halves_clause(_halves()), sc, Z.odor_clause(_shares()))
    assert v == dict(verdict=None, failed=[], unread=['sets'])
    v = Z.stop_rule(Z.halves_clause(_halves(a=0.0)), sc, Z.odor_clause(_shares()))
    assert v['verdict'] == 'z' and v['unread'] == ['sets']                  # a failed clause stops it anyway
    assert Z.halves_clause({'a': dict(change=-0.05, se=0.01)})['holds'] is None
    assert Z.odor_clause(None)['holds'] is None


# ---------------------------------------------------------------------------
# step 0's pure readings

def test_change_record_and_the_reproduction_check():
    ws = ('real', 'M1', 'P1')
    arm = dict(real=1.0, M1=1.1, P1=0.9)
    base = dict(real=1.05, M1=1.12, P1=0.95)
    rec = Z.change_record(arm, base, ws)
    assert rec['n'] == 3 and rec['n_lower'] == 3
    assert rec['change'] == pytest.approx(np.mean([-0.05, -0.02, -0.05]))
    assert rec['se'] == pytest.approx(np.std([-0.05, -0.02, -0.05], ddof=1) / np.sqrt(3))
    assert rec['base_level'] == pytest.approx(np.mean(list(base.values())))
    of = dict(change=rec['change'], se=rec['se'], n=3, changes=dict(rec['changes']), n_lower=3)
    assert Z.reproduction_check(rec, of)['reproduced'] is True
    of2 = dict(of, changes=dict(of['changes'], P1=of['changes']['P1'] + 1e-6))
    chk = Z.reproduction_check(rec, of2)
    assert chk['reproduced'] is False and chk['max_abs_diff'] == pytest.approx(1e-6)
    of3 = dict(of, changes={k: v for k, v in of['changes'].items() if k != 'P1'}, n=2)
    assert Z.reproduction_check(rec, of3)['reproduced'] is False


def test_odor_shares_and_the_view_check():
    ta = pd.DataFrame(dict(wiring=['real', 'real', 'M1', 'M1'], odor=['ger', 'PEA'] * 2, term=[0.3, 0.2, 0.4, 0.1],
                           view_error=[0.5 ** 0.5] * 2 + [0.5 ** 0.5] * 2))
    tb = pd.DataFrame(dict(wiring=['real', 'real', 'M1', 'M1'], odor=['ger', 'PEA'] * 2, term=[0.5, 0.1, 0.6, 0.0],
                           view_error=[0.6 ** 0.5] * 2 + [0.8 ** 0.5] * 2))
    sh = Z.odor_shares(ta, tb)
    # ger falls by 0.2 on both wirings; PEA rises by 0.1 on both: the fall of the squared error 0.1, ger's share 2
    assert list(sh['odor']) == ['ger', 'PEA']
    assert sh['fall_sq'].tolist() == pytest.approx([0.2, -0.1])
    assert sh['share'].tolist() == pytest.approx([2.0, -1.0])
    assert sh['n_wirings_fell'].tolist() == [2, 0]
    assert Z.odor_clause(sh)['holds'] is False
    assert Z.view_check(ta, dict(real=0.5 ** 0.5, M1=0.5 ** 0.5))['exact'] is True
    assert Z.view_check(ta, dict(real=0.7, M1=0.5 ** 0.5))['exact'] is False
    assert Z.view_check(ta, dict(real=0.5 ** 0.5, P1=0.1))['exact'] is False


def test_the_summary_wiring_and_odor_rows_and_the_printed_verdict():
    ws = Z.ALL_WIRINGS

    def rec(ch):
        base = {w: 1.0 for w in ws}
        r = Z.change_record({w: 1.0 + ch for w in ws}, base, ws)
        return r
    odors = pd.DataFrame(dict(odor=['ger', 'PEA'], fall_sq=[0.03, 0.01], share=[0.75, 0.25], n_wirings_fell=[8, 5],
                              n_wirings=[8, 8]))
    halves = {h: dict(rec(-0.05), odors=odors) for h in Z.HALVES}
    sets = {'i': rec(-0.03), 'j': dict(dropped='RuntimeError: no read')}
    record = dict(rec(-0.057), odors=odors)
    hc, sc, oc = Z.halves_clause(halves), Z.sets_clause(sets), Z.odor_clause(odors)
    out = dict(of_record=dict(change=-0.057, se=0.006), check=dict(reproduced=True),
               clauses=dict(halves=hc, sets=sc, odors=oc, odors_by_half_beside={h: oc for h in Z.HALVES}),
               verdict=Z.stop_rule(hc, sc, oc), _frames=dict(record=record, halves=halves, sets=sets))
    s = Z.summary_rows(out)
    assert list(s['reading']) == list(Z.READINGS)
    assert s.set_index('reading').loc['set_j', 'dropped'].startswith('RuntimeError')
    assert len(Z.wiring_rows(out)) == 4 * len(ws)
    o = Z.odor_rows(out)
    assert set(o['reading']) == {'record', 'half_a', 'half_b'} and len(o) == 6
    lines = Z.verdict_lines(out)
    assert lines[-1] == ('E199 step 0 verdict: stop at (z): one odor carries more than half of the fall '
                         '(ger: 0.75)')


def test_the_lead_is_kept():
    rec = dict(change=-0.057, se=0.006)
    assert Z.lead_kept(rec, _sets())['kept'] is True and Z.lead_kept(rec, _sets())['firm'] is True
    assert Z.lead_kept(dict(change=-0.03, se=0.006), _sets())['kept'] is False
    assert Z.lead_kept(rec, _sets(j=-0.01))['kept'] is False
    near = Z.lead_kept(dict(change=-0.040, se=0.006), _sets())
    assert near['kept'] is True and near['near_tie'] is True and near['firm'] is False
    assert Z.lead_kept(None, _sets())['kept'] is None
    assert Z.lead_kept(rec, {'i': dict(change=-0.03, se=0.01)})['kept'] is None


# ---------------------------------------------------------------------------
# the fit's half: rules, reads, budget, stubs

def test_the_step2_stop_rule_and_the_twins_trigger():
    assert Z.step2_stops(0.021) is True and Z.step2_stops(0.020) is False and Z.step2_stops(-0.1) is False
    assert Z.step2_stops(None) is None
    assert Z.twin_due(-0.064) is True and Z.twin_due(-0.063) is False and Z.twin_due(0.01) is False
    assert Z.twin_due(None) is None


def test_the_steps_reads_and_the_budget():
    s2, s3 = Z.step2_rows(), Z.step3_rows()
    assert len(s2) == 4 and {r['wiring'] for r in s2} == set(Z.T_WIRINGS) and {r['panel'] for r in s2} == {'megamat'}
    assert len(s3) == 28
    assert sum(r['panel'] == 'megamat' for r in s3) == 6 and sum(r['panel'] == 'apl16' for r in s3) == 6
    assert sum(r['panel'] == 'validation2' for r in s3) == 8 and sum(r['panel'] == 'mixtures' for r in s3) == 8
    assert {r['tag'] for r in s2} <= {r['tag'] for r in s3}                   # step 2's reads listed once
    assert Z.FIT_READS == 160 and Z.BUDGET == Z.FIT_READS + Z.STEP2_READS + Z.STEP3_READS == 192
    assert Z.BUDGET_WITH_TWIN == Z.BUDGET + Z.TWIN_READS == 352
    listed = Z.N_IDENTITY_READS + Z.FIT_READS + len({r['tag'] for r in s2 + s3})
    assert listed == 190 <= Z.BUDGET
    assert sum(v['reads'] for k, v in Z.STEPS.items() if k != 'twin') == 194


def test_names_and_tags():
    assert Z.fit_name() == 'fitSb' and Z.fit_name(Z.GRADED) == 'fitgraded'
    assert Z.call_tag('fitSb', 3, 'M1') == 'fitSb_e3_M1'
    assert Z.point_tag('fitgraded', 'validation2', 'P3') == 'fitgraded-best_validation2_P3'
    for bad in (lambda: Z.fit_name('S'), lambda: Z.call_tag('fitSb', 0, 'P3'),
                lambda: Z.point_tag('fitSb', 'kiwi', 'real')):
        with pytest.raises(ValueError):
            bad()
    assert Z.ARM_NAME == 'A1-Sb' and Z.BASE_NAME == 'A1-base' and Z.DRIVE == 'Sb'
    assert Z.SEARCHED == ('aplpn', 'kckc', 'inhadd', 'inhsc') and Z.FIT_WIRINGS == ('real', 'M1')


def test_the_fits_half_is_stubbed():
    for f in (lambda: Z.build_arm_model(), lambda: Z.fit_loss({}), lambda: Z.part_identity(),
              lambda: Z.part_fit('disco-1'), lambda: Z.part_read('disco-1'), lambda: Z.part_score(),
              lambda: Z.outcome_letters({}, None, None, None, []), lambda: Z.part_writeup()):
        with pytest.raises(NotImplementedError):
            f()


# ---------------------------------------------------------------------------
# the reproduction check on E195's saved reads (no simulation)

def test_e195s_saved_reads_reproduce_its_validation2_change_of_record():
    if _shared_dir() is None:
        pytest.skip('the shared directory is not on hand')
    try:
        of = _committed_lock()['values_of_record']['e195_validation2']
        with E.registered(Z.step0_loaders()) as F:
            rec = Z.record_reading(F)
    except FileNotFoundError as e:
        pytest.skip(f"E195's saved reads are not on hand: {e}")
    chk = Z.reproduction_check(rec, of)
    assert chk['reproduced'], chk
    assert round(rec['change'], 3) == -0.057 and round(rec['se'], 3) == 0.006
    assert rec['n_lower'] == 8 and round(rec['base_level'], 3) == 1.072
