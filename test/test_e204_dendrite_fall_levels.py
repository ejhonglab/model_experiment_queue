"""Tests of experiments/E204_dendrite_fall_levels.py (E204, the PN dendrites' fall over the pulse given to the saved
models' PN stage as levels) on planted window tables, stages and runs: step 0's line through the thirds, r and the stop
rule, the shapes and their levels; the one curve, arm T's table against E135's rank for rank and arm L's tables; the
read list and the lock's gate; arm T's and arm L's reads on planted stages and saved runs; the lanes; the classes, (d),
(e), the letter and E205's gate; the score's curve checks, placement table and counts; the lock's draft and final
form with the rulings. No shared data, no saved run and no simulation is read or made."""
import dataclasses
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E204_dendrite_fall_levels as M


# ---------------------------------------------------------------------------
# planted inputs

def _e135_lock(monkeypatch, glomeruli=('DL5', 'VM2'), odors=('2h', 'IaA')):
    """E135's lock and odors made small (no shared data read)."""
    from experiments import E135_antennal_lobe_dendrites as E135
    monkeypatch.setattr(E135, 'read_lock', lambda path=None: dict(glomeruli=list(glomeruli)))
    monkeypatch.setattr(E135, 'MEGAMAT_ODORS', tuple(odors))
    return E135


def _window_tables(drop=(), va4_read=False):
    """Window tables of two dendrite flies on DL5, VM2 and VA4 (not one of E135's glomeruli) with 2h and IaA: a is read
    on every pair of DL5 and VM2 (and of VA4 with `va4_read`), b on DL5 alone; VM2 with IaA is read by no fly (the
    record's lab window there). Late is 0.8 x early less 0.5 in noise units (and a tenth of that in dF/F), on VA4 0.3 x
    early; the lab window the two windows' mean. The entry's in-pulse samples: on a read pair early + 0.5 and late, on
    a pair not read early / 2 (on the rise) and late + 1."""
    rows = []
    for f, read in (('a', {'DL5', 'VM2'} | ({'VA4'} if va4_read else set())), ('b', {'DL5'})):
        for u in ('DL5', 'VM2', 'VA4'):
            for o in ('2h', 'IaA'):
                if (u, o) in drop:
                    continue
                ok = u in read and not (u == 'VM2' and o == 'IaA')
                e = {'DL5': 4.0, 'VM2': 6.0, 'VA4': 1.0}[u] + (0.5 if o == 'IaA' else 0.0) + (1.0 if f == 'b' else 0.0)
                late = 0.3 * e if u == 'VA4' else 0.8 * e - 0.5
                rows.append(dict(stage='pn_dendrite', fly=f, unit=u, odor=o, early=e if ok else np.nan,
                                 late=late if ok else np.nan, early_dff=e / 10 if ok else np.nan,
                                 late_dff=late / 10 if ok else np.nan, lab=(e + late) / 2, lab_dff=(e + late) / 20,
                                 entry_early=e + 0.5 if ok else e / 2, entry_late=late if ok else late + 1.0,
                                 pair_read=ok))
    rows.append(dict(stage='orn', fly='o', unit='DL5', odor='2h', early=1.0, late=1.0, early_dff=0.1, late_dff=0.1,
                     lab=1.0, lab_dff=0.1, entry_early=1.0, entry_late=1.0, pair_read=True))
    return pd.DataFrame(rows)


class _Stage:
    """A PN stage on three glomeruli (DA2 outside E135's) and two odors, as E135's `arm_table` reads it."""
    glomeruli = ['DL5', 'VM2', 'DA2']
    odors = ['2h', 'IaA']

    def run(self, reading='stage'):
        return pd.DataFrame([[10.0, 20.0], [30.0, 40.0], [5.0, 60.0]], index=self.glomeruli, columns=self.odors)

    def rate_bounds(self):
        r = self.run()
        return r * 0 - 1e3, r * 0 + 1e3


def _final_lock(stop=False, shapes=None):
    rec = dict(status='locked', reads=M.planned_rows(stop=stop),
               step0=dict(stop=dict(stop=stop), shapes=shapes or M.shape_lines(dict(a=0.8, b=0.5), 4.0)))
    rec['sha256'] = M.lock_sha(rec)
    return rec


@dataclasses.dataclass
class _Run:
    tag: str
    conditions: dict
    info: dict = None


# ---------------------------------------------------------------------------
# step 0

def test_thirds_line_returns_a_planted_line_and_its_thirds():
    e = np.arange(1.0, 11.0)
    l = 0.8 * e - 0.5
    r = M.thirds_line(e, l)
    assert r['a'] == pytest.approx(0.8) and r['b'] == pytest.approx(0.5)
    # ten pairs: np.array_split's thirds of 4, 3 and 3, the larger first
    assert (r['n'], r['n_bottom'], r['n_top']) == (10, 4, 3)
    assert r['early_bottom'] == pytest.approx(2.5) and r['early_top'] == pytest.approx(9.0)
    # sorted by the two windows' mean, not by early alone: the order of the pairs given does not matter
    p = np.random.default_rng(0).permutation(10)
    assert M.thirds_line(e[p], l[p])['a'] == pytest.approx(0.8)
    # the middle third and noise in it do not move the line
    l2 = l.copy()
    l2[5] += 0.3
    assert M.thirds_line(e, l2)['b'] == pytest.approx(0.5)
    assert r['mean_fall'] == pytest.approx(np.mean(e - l))
    with pytest.raises(ValueError):
        M.thirds_line([1.0, 2.0], [1.0, 2.0])


def test_lab_vs_mean_r_and_the_stop_rule():
    p = pd.DataFrame(dict(early=[1.0, 2.0, 3.0, 4.0], late=[0.5, 1.5, 2.5, 3.5], lab=[0.75, 1.75, 2.75, 3.75]))
    assert M.lab_vs_mean_r(p) == pytest.approx(1.0)
    lines = dict(fit=dict(b=0.5), held=dict(b=0.4))
    assert not M.stop_rule(0.98, lines)['stop']
    s = M.stop_rule(0.94, lines)
    assert s['stop'] and s['r_low'] and not s['signs_differ']
    s = M.stop_rule(0.98, dict(fit=dict(b=0.5), held=dict(b=-0.1)))
    assert s['stop'] and s['signs_differ'] and not s['r_low']
    # a b of exactly 0 is a sign of its own; a non-finite r stops
    assert M.stop_rule(0.98, dict(fit=dict(b=0.0), held=dict(b=0.1)))['stop']
    assert M.stop_rule(float('nan'), lines)['stop']


def test_shape_lines_keep_the_mean_fall():
    s = M.shape_lines(dict(a=0.8, b=0.5), 4.0)
    fall = 0.2 * 4.0 + 0.5
    assert s['neutral'] == dict(a=1.0, b=0.0, mean_fall=0.0)
    assert s['line']['mean_fall'] == pytest.approx(fall)
    assert s['scaling']['b'] == 0.0 and (1 - s['scaling']['a']) * 4.0 == pytest.approx(fall)
    assert s['subtraction'] == dict(a=1.0, b=pytest.approx(fall), mean_fall=pytest.approx(fall))
    assert s['dose']['a'] == pytest.approx(0.7) and s['dose']['b'] == pytest.approx(0.75)
    assert s['dose']['mean_fall'] == pytest.approx(1.5 * fall)
    with pytest.raises(ValueError):
        M.shape_lines(dict(a=0.8, b=0.5), 0.0)


def test_line_levels_keep_the_mean_and_the_line():
    m = np.array([-1.0, 0.0, 2.0, 10.0])
    e, l = M.line_levels(m, 0.8, 0.5)
    assert np.allclose((e + l) / 2, m) and np.allclose(l, 0.8 * e - 0.5)
    e0, l0 = M.line_levels(m, 1.0, 0.0)
    assert np.array_equal(e0, m) and np.array_equal(l0, m)


def test_record_and_window_tables_follow_e196s_rule():
    from experiments import E196_input_pulse_windows as E196
    wt = _window_tables()
    gl, od = ['DL5', 'VM2'], ['2h', 'IaA']
    rec = M.record_table(wt, gl, od)
    # the flies' mean of the lab window, read or not
    assert rec.loc['DL5', '2h'] == pytest.approx(((4.0 + 2.7) / 2 + (5.0 + 3.5) / 2) / 2)
    for w in ('early', 'late'):
        t = M.window_table(wt, w, gl, od)
        ref = E196.dendrite_table(wt, w).reindex(index=gl, columns=od)
        assert np.allclose(t.to_numpy(), ref.to_numpy())
    # VM2 with IaA, read by no fly, keeps the record's value
    assert M.window_table(wt, 'early', gl, od).loc['VM2', 'IaA'] == rec.loc['VM2', 'IaA']
    assert M.window_table(wt, 'early', gl, od, units='dff').loc['DL5', '2h'] == pytest.approx(0.45)
    with pytest.raises(RuntimeError, match='lacks 1'):
        M.record_table(_window_tables(drop={('VM2', '2h')}), gl, od)
    with pytest.raises(ValueError):
        M.window_table(wt, 'mid', gl, od)


def test_read_pairs_and_step0_on_planted_tables(tmp_path, monkeypatch):
    wt = _window_tables(va4_read=True)
    p = tmp_path / 'window_tables.csv'
    wt.to_csv(p, index=False)
    monkeypatch.setitem(M.DIRS, 'windows', p)
    w = M.window_tables()
    rp = M.read_pairs(w)
    assert len(rp) == 7 and set(rp.fly) == {'a', 'b'} and 'VA4' in set(rp.glomerulus)
    # on E135's glomeruli (ruling 7) VA4 is left out
    r28 = M.read_pairs(w, glomeruli=['DL5', 'VM2'])
    assert len(r28) == 5 and 'VA4' not in set(r28.glomerulus)
    assert len(M.read_pairs(w, ['b'])) == 2 and M.read_pairs(w, units='dff').early.max() == pytest.approx(0.6)
    # the halves need three pairs each: here every fly and fly a
    fl = dict(flies=['a', 'b'], halves=dict(fit=['a', 'b'], held=['a']))
    s = M.step0(w, fl, ['DL5', 'VM2'], ['2h', 'IaA'], preview=False)
    for u in ('noise', 'dff'):
        for h in ('fit', 'held', 'all'):
            line = s['by_unit'][u]['lines'][h]
            assert line['a'] == pytest.approx(0.8)
            assert line['b'] == pytest.approx(0.5 if u == 'noise' else 0.05)
        assert s['by_unit'][u]['r'] == pytest.approx(1.0) and s['by_unit'][u]['n_pairs'] == 5
    assert s['by_unit']['noise']['lines']['fit']['n'] == 5 and s['by_unit']['noise']['lines']['held']['n'] == 3
    # every loader glomerulus beside: VA4's pairs, weak and falling most, pull the line off the 28's
    beside = s['all_glomeruli']
    assert beside['glomeruli'] == ['DL5', 'VA4', 'VM2'] and beside['by_unit']['noise']['n_pairs'] == 7
    assert beside['by_unit']['noise']['lines']['fit']['a'] != pytest.approx(0.8, abs=1e-3)
    # the shapes and the stop rule are the 28's
    assert not s['stop']['stop'] and len(s['reads']) == 30
    e28 = s['by_unit']['noise']['lines']['fit']['mean_early']
    assert e28 == pytest.approx(r28.early.mean())
    assert s['shapes']['line']['a'] == pytest.approx(0.8) and s['units'] == M.UNIT
    assert s['shapes']['subtraction']['b'] == pytest.approx(0.2 * e28 + 0.5)
    assert s['record_table']['n'] == 4 and s['ends']['arm_L_on_the_28']['neutral']['early'] == dict(below=0, above=0,
                                                                                                     n=4)
    # the levels: the 28's read-pair means, every loader glomerulus beside
    lv = s['levels']
    assert lv['read_pairs']['n'] == 5 and lv['read_pairs']['lab'] == pytest.approx(r28.lab.mean())
    assert lv['read_pairs_all_glomeruli']['n'] == 7 and lv['read_pairs_all_glomeruli']['lab'] == pytest.approx(
        rp.lab.mean())
    # ruling 2's table: VM2 with 2h is the one entry held by both kinds of fly (a reads it, b does not)
    sm = lv['sampling']
    assert sm['n_entries'] == 1
    assert sm['read'] == dict(lab=pytest.approx(5.15), entry_early=pytest.approx(6.5), entry_late=pytest.approx(4.3),
                              larger=pytest.approx(6.5), n_rows=1)
    assert sm['not_read'] == dict(lab=pytest.approx(6.05), entry_early=pytest.approx(3.5),
                                  entry_late=pytest.approx(6.1), larger=pytest.approx(6.1), n_rows=1)
    # a record that does not follow the windows' mean stops arm L: arm T's 6 reads alone
    w2 = w.assign(lab=np.where(w.fly == 'b', -w.lab, w.lab))
    s2 = M.step0(w2, fl, ['DL5', 'VM2'], ['2h', 'IaA'], preview=False)
    assert s2['stop']['stop'] and {r['arm'] for r in s2['reads']} == {'T'} and len(s2['reads']) == 6


def test_sampling_table_needs_both_samples_and_both_kinds():
    wt = _window_tables()
    gl, od = ['DL5', 'VM2'], ['2h', 'IaA']
    # entries read by two flies of one kind are not held by both; the mean is over entries of each entry's flies
    wt2 = wt.copy()
    wt2.loc[(wt2.fly == 'b') & (wt2.unit == 'VM2') & (wt2.odor == '2h'), 'entry_early'] = np.nan
    sm = M.sampling_table(wt2, ['a', 'b'], gl, od)
    assert sm['n_entries'] == 0 and np.isnan(sm['read']['lab']) and sm['not_read']['n_rows'] == 0
    # two entries held by both: each kind's mean over the entries of its flies' means
    wt3 = wt.copy()
    m = (wt3.fly == 'b') & (wt3.unit == 'DL5') & (wt3.odor == 'IaA')
    wt3.loc[m, 'pair_read'] = False
    sm3 = M.sampling_table(wt3, ['a', 'b'], gl, od)
    assert sm3['n_entries'] == 2
    a_dl5 = wt3[(wt3.fly == 'a') & (wt3.unit == 'DL5') & (wt3.odor == 'IaA')].iloc[0]
    assert sm3['read']['lab'] == pytest.approx((a_dl5.lab + 5.15) / 2)
    # a fly outside the list is not read
    assert M.sampling_table(wt, ['a'], gl, od)['n_entries'] == 0


# ---------------------------------------------------------------------------
# the one curve and the tables

def test_curve_interpolates_is_flat_past_its_ends_and_inverts():
    c = M.Curve([3.0, 1.0, 2.0, 2.0], [30.0, 10.0, 18.0, 22.0])
    # tied values share their rates' mean
    assert list(c.x) == [1.0, 2.0, 3.0] and list(c.y) == [10.0, 20.0, 30.0]
    assert c(1.5) == pytest.approx(15.0) and c(2.0) == 20.0
    assert c(-5.0) == 10.0 and c(9.0) == 30.0 and np.isnan(c(np.nan))
    assert c.inverse(25.0) == pytest.approx(2.5) and np.isnan(c.inverse(31.0)) and np.isnan(c.inverse(9.0))
    r = np.array([10.0, 12.5, 20.0, 29.9])
    assert np.allclose(c(c.inverse(r)), r)
    # tied rates take their values' mean in the inverse
    t = M.Curve([1.0, 2.0, 3.0], [10.0, 10.0, 20.0])
    assert t.inverse(10.0) == pytest.approx(1.5)
    with pytest.raises(ValueError, match='monotone'):
        M.Curve([1.0, 2.0], [5.0, 4.0])
    # tied values with one rate keep it exactly (a mean of three copies could move it in the last digit)
    v = 0.1 + 0.2
    e = M.Curve([1.0, 1.0, 1.0, 2.0], [v, v, v, 1.0])
    assert e(1.0) == v and e.inverse(v) == 1.0
    assert c.record()['n_points'] == 3 and len(c.sha256()) == 64


def test_arm_t_record_table_is_e135s_rank_for_rank(monkeypatch):
    E135 = _e135_lock(monkeypatch)
    st = _Stage()
    rec = pd.DataFrame([[4.0, 1.0], [2.0, 3.0]], index=['DL5', 'VM2'], columns=['2h', 'IaA'])
    own = st.run(reading='preset')
    c = M.curve_from(rec, own, ['DL5', 'VM2'])
    tab, trec = M.arm_t_table(c, rec, own, ['DL5', 'VM2'], st.rate_bounds())
    ref, gl, _ = E135.arm_table(E135.Arm('megamat', 'imposed'), st, rec, ['DL5', 'VM2'])
    from experiments import E196_input_pulse_windows as E196
    assert E196.table_differ(tab, ref) == 0 and gl == trec['set_glomeruli']
    # exactly the own rates on the 28, in the record's arrangement; the others the own rates
    assert sorted(tab.loc[['DL5', 'VM2']].to_numpy().ravel()) == [10.0, 20.0, 30.0, 40.0]
    assert tab.loc['DL5', '2h'] == 40.0 and tab.loc['DA2'].tolist() == [5.0, 60.0]
    # a window: between the points interpolated, past them flat; a fall common to every pair now enters
    win = rec - 1.0
    tw, tr = M.arm_t_table(c, win, own, ['DL5', 'VM2'], st.rate_bounds())
    assert tw.loc['DL5', 'IaA'] == 10.0 and tw.loc['DL5', '2h'] == pytest.approx(30.0)
    assert tw.loc[['DL5', 'VM2']].to_numpy().mean() < tab.loc[['DL5', 'VM2']].to_numpy().mean()
    assert tr['past_ends'] == dict(below=1, above=0, n=4)
    # held inside what each PN can reach, as E135's arms (0.1 Hz inside the bounds)
    lo, hi = st.rate_bounds()
    hi.loc['DL5', '2h'] = 35.0
    tc, cr = M.arm_t_table(c, rec, own, ['DL5', 'VM2'], (lo, hi))
    assert tc.loc['DL5', '2h'] == pytest.approx(34.9) and cr['clip']['n_clipped'] == 1


def test_arm_l_tables_neutral_line_and_outside(monkeypatch):
    _e135_lock(monkeypatch)
    st = _Stage()
    rec = pd.DataFrame([[4.0, 1.0], [2.0, 3.0]], index=['DL5', 'VM2'], columns=['2h', 'IaA'])
    own = st.run(reading='preset')
    c = M.curve_from(rec, own, ['DL5', 'VM2'])
    bounds = st.rate_bounds()
    # the neutral line returns every own rate exactly; DA2's 5 and 60 Hz lie outside the 28's 10 to 40 Hz and keep it
    t0, r0 = M.arm_l_table(c, own, 1.0, 0.0, 'record', bounds)
    assert t0.equals(own.astype(float)) and r0['n_outside'] == 2 and r0['n_at_own'] == 6
    assert {(x['glomerulus'], x['odor']) for x in r0['outside']} == {('DA2', '2h'), ('DA2', 'IaA')}
    # on the 28 the own rates map back to the record's values rank for rank, in the model's own arrangement
    m = c.inverse(own.loc[['DL5', 'VM2']].to_numpy())
    assert np.allclose(m, [[1.0, 2.0], [3.0, 4.0]]) and sorted(m.ravel()) == sorted(rec.to_numpy().ravel())
    te, re = M.arm_l_table(c, own, 0.8, 0.5, 'early', bounds)
    tl, rl = M.arm_l_table(c, own, 0.8, 0.5, 'late', bounds)
    e, l = M.line_levels(m, 0.8, 0.5)
    assert np.allclose(te.loc[['DL5', 'VM2']].to_numpy(), c(e)) and np.allclose(tl.loc[['DL5', 'VM2']].to_numpy(), c(l))
    assert (tl.loc[['DL5', 'VM2']].to_numpy() <= te.loc[['DL5', 'VM2']].to_numpy()).all()
    assert tl.loc['DA2'].tolist() == [5.0, 60.0]
    # past the curve's top the early level is flat: VM2 with IaA (own 40 Hz, the record's top value 4) stays there
    assert te.loc['VM2', 'IaA'] == 40.0 and re['past_ends']['above'] == 1
    # moved entries are held inside the bounds; entries at their own rate are not moved
    lo, hi = bounds
    lo2 = lo.copy()
    lo2.loc['VM2', '2h'] = 25.0
    tl2, rl2 = M.arm_l_table(c, own, 0.8, 0.5, 'late', (lo2, hi))
    assert tl2.loc['VM2', '2h'] == pytest.approx(25.1) and rl2['clip']['n_clipped'] == 1
    lo3 = lo.copy()
    lo3.loc['VM2', 'IaA'] = 40.0
    t3, _ = M.arm_l_table(c, own, 1.0, 0.0, 'record', (lo3, hi))
    assert t3.loc['VM2', 'IaA'] == 40.0
    with pytest.raises(ValueError):
        M.arm_l_table(c, own, 0.8, 0.5, 'mid', bounds)


# ---------------------------------------------------------------------------
# the read list and the lock's gate

def test_planned_rows_and_budget():
    r = M.planned_rows()
    assert len(r) == 30 <= M.READ_CAP and len({x['tag'] for x in r}) == 30
    assert [x['part'] for x in r[:6]] == ['I'] * 6 and all(x['kind'] == 'identity' for x in r[:6])
    assert sum(x['part'] == '1' for x in r) == 12 and sum(x['part'] == '2' for x in r) == 12
    assert [x['order'] for x in r] == list(range(30))
    assert r[0]['tag'] == 'T_A1_record_megamat_real' and r[0]['route'] == 'e142'
    lr = [x for x in r if x['arm'] == 'L' and x['kind'] == 'identity']
    assert {x['base'] for x in lr} == {'A1', 'F'} and all(x['line'] == 'neutral' for x in lr)
    # the shapes are read against arm L's record read at the fitted model
    sh = [x for x in r if x['arm'] in M.SHAPES]
    assert len(sh) == 12 and {x['record_tag'] for x in sh} == {'L_A1_record_megamat_real', 'L_A1_record_megamat_M1'}
    assert all(x['record_tag'] in {y['tag'] for y in r[:6]} for x in r)
    s = M.planned_rows(stop=True)
    assert len(s) == 6 and {x['arm'] for x in s} == {'T'}


def test_require_lock_final_refuses_a_draft_and_a_changed_lock(tmp_path, monkeypatch):
    with pytest.raises(M.LockNotFinal, match='not final'):
        M.require_lock_final(dict(status='draft'))
    lk = _final_lock()
    assert M.require_lock_final(lk)['status'] == 'locked'
    with pytest.raises(M.LockNotFinal, match='sha256'):
        M.require_lock_final(dict(lk, budget=33))
    # the committed copy: refused where it is not tracked by git, or the shared copy differs
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    copy = tmp_path / 'E204_lock.json'
    copy.write_text(json.dumps(lk))
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    with pytest.raises(M.LockNotFinal, match='not committed'):
        M.require_lock_final()
    from experiments import E196_input_pulse_windows as E196
    monkeypatch.setattr(E196, '_committed', lambda path: True)
    with pytest.raises(M.LockNotFinal, match='differs'):
        M.require_lock_final()
    (M.results_dir() / M.LOCK_NAME).write_text(copy.read_text())
    assert M.require_lock_final()['sha256'] == lk['sha256']


def test_every_model_read_is_refused_under_a_draft(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    copy = tmp_path / 'E204_lock.json'
    copy.write_text(json.dumps(dict(status='draft')))
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    from experiments import E196_input_pulse_windows as E196
    monkeypatch.setattr(E196, 'e142_saved', lambda w: pytest.fail('read before the lock'))
    rows = {r['route']: r for r in M.planned_rows()}
    for route in ('e142', 'read'):
        with pytest.raises(M.LockNotFinal):
            M.run_row(rows[route])
    for fn in (lambda: M.part_read('hal-1', log=lambda m: None), M.part_plan, M.part_identity, M.part_score,
               lambda: M.part_amend_a1(log=lambda m: None)):
        with pytest.raises(M.LockNotFinal):
            fn()


# ---------------------------------------------------------------------------
# the reads on planted stages and saved runs

def _planted_e142(monkeypatch, tmp_path, wt):
    """E142's route made small: A1's point, its saved run and its stage (`_Stage`), E135's build and run recorded."""
    from experiments import E136_stage_population_fit as F
    from experiments import E142_imposed_calyx_runs as E142
    from experiments import E196_input_pulse_windows as E196
    E135 = _e135_lock(monkeypatch)
    p = tmp_path / 'window_tables.csv'
    wt.to_csv(p, index=False)
    monkeypatch.setitem(M.DIRS, 'windows', p)
    z = dict(aplpn=-1.86, kckc=1.17, inhadd=3.48, inhsc=0.0895)
    pt = dict(z=z, pn_kws=F.pn_norm_kws(z))
    monkeypatch.setattr(F, 'a1_kws', lambda wiring, panel, orn, zz: F.pn_norm_kws(zz))
    monkeypatch.setattr(E142, 'a1_point', lambda: dict(pt))
    for name in ('hold_a1', 'hold'):
        monkeypatch.setattr(E142, name, lambda *a, **k: pytest.fail('no new hold'))
    monkeypatch.setattr(F, 'hold_at', lambda *a, **k: pytest.fail('no new hold'))
    seen = {}

    class _Ctx:
        def __init__(self, lane, a1=None, identity=True, a1pt=None, **kw):
            self.glomeruli = ['DL5', 'VM2']
            seen['ctx'] = dict(identity=identity, a1pt=a1pt)

        def stage(self, panel, wiring, pn_stage):
            seen['stage'] = (panel, wiring, pn_stage)
            return _Stage(), dict(pn_inhadd=1.0, pn_inhsc=2.0, port=dict(ok=True))

    monkeypatch.setattr(E142, 'Step1', _Ctx)
    orn = pd.DataFrame([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]], index=_Stage.glomeruli, columns=['2h @ -3', 'IaA @ -3'])
    monkeypatch.setattr(E135, 'panel_orn', lambda panel: orn)
    counts = pd.DataFrame([[0.0, 2.0], [3.0, 0.0]], columns=['2h', 'IaA'])
    out = {c: dict(spike_counts=counts.copy(), responses=(counts > 1).astype(float)) for c in ('on', 'off')}

    def build(panel, wiring, params, orn_, kws):
        seen['build'] = dict(panel=panel, wiring=wiring, params=dict(params), orn=orn_, kws=dict(kws))
        return SimpleNamespace(orn=orn)

    def run(panel, wiring, built, params, params_off):
        seen['run'] = dict(params=dict(params), params_off=dict(params_off))
        return {c: {k: v.copy() for k, v in d.items()} for c, d in out.items()}

    monkeypatch.setattr(E135, '_build', build)
    monkeypatch.setattr(E135, '_run', run)
    monkeypatch.setattr(E135, 'run_pn_check', lambda *a, **k: dict(ok=True))
    monkeypatch.setattr(E135, 'e134_pn_rates', lambda cond: None)
    monkeypatch.setattr(E135, 'imposed_run_check', lambda *a, **k: dict(named=False))
    p_on = dict(fixed_thr=41.9, wAPLKC_scale=0.83)
    p_off = dict(fixed_thr=41.9, wAPLKC_scale=0.0)
    saved = SimpleNamespace(tag='megamat_a1stage_imposed_real', conditions=out,
                            info=dict(a1_point=pt, a1=dict(aplpn=0.155, kckc=3.24), params=p_on, params_off=p_off))
    monkeypatch.setattr(E196, 'e142_saved', lambda wiring: saved)
    return seen, orn, saved, pt, E135


def test_run_t_at_e142s_saved_parameters_with_the_curve(tmp_path, monkeypatch):
    wt = _window_tables()
    seen, orn, saved, pt, E135 = _planted_e142(monkeypatch, tmp_path, wt)
    rows = {r['window']: r for r in M.planned_rows() if r['arm'] == 'T' and r['wiring'] == 'real'}
    lock = _final_lock()
    rr = M.run_t(rows['record'], lock)
    assert rr['arm']['identity']['table_differ_from_rank'] == 0 and rr['differ_from_start'] == dict(on=0, off=0)
    assert seen['build']['params'] == saved.info['params'] and seen['run']['params_off'] == saved.info['params_off']
    assert seen['build']['orn'] is None and seen['stage'] == ('megamat', 'real', 'A1')
    assert seen['ctx'] == dict(identity=False, a1pt=pt)
    kws = seen['build']['kws']
    assert {k: kws[k] for k in pt['pn_kws']} == pt['pn_kws']
    pr = kws['pn_rates']
    assert list(pr.columns) == list(orn.columns) and pr.loc['DA2'].isna().all()
    rec_tab = M.record_table(wt, ['DL5', 'VM2'], ['2h', 'IaA'])
    ref, _, _ = E135.arm_table(E135.Arm('megamat', 'imposed'), _Stage(), rec_tab, ['DL5', 'VM2'])
    assert np.array_equal(pr.loc[['DL5', 'VM2']].to_numpy(), ref.loc[['DL5', 'VM2']].to_numpy())
    # a window through the same curve: its level enters (here the early window lies above the record everywhere)
    re = M.run_t(rows['early'], lock)
    assert re['arm']['curve']['sha256'] == rr['arm']['curve']['sha256'] and re['arm']['identity'] is None
    # the curve's points are saved with the record read (ruling 4's comparison), not with the windows'
    assert M.Curve.from_record(rr['arm']['curve']).sha256() == rr['arm']['curve']['sha256']
    assert 'x' not in re['arm']['curve']
    assert re['table'].loc[['DL5', 'VM2']].to_numpy().mean() > rr['table'].loc[['DL5', 'VM2']].to_numpy().mean()
    rl = M.run_t(rows['late'], lock)
    assert rl['table'].loc[['DL5', 'VM2']].to_numpy().mean() < re['table'].loc[['DL5', 'VM2']].to_numpy().mean()
    # the record's identity fails where the curve's table is not E135's rank for rank: before any build
    seen.pop('build')
    monkeypatch.setattr(E135, 'arm_table', lambda *a, **k: (ref + 1.0, ['DL5', 'VM2'], {}))
    with pytest.raises(RuntimeError, match='rank-for-rank'):
        M.run_t(rows['record'], lock)
    assert 'build' not in seen
    from experiments import E142_imposed_calyx_runs as E142
    monkeypatch.setattr(E142, 'a1_point', lambda: dict(pt, z=dict(pt['z'], kckc=1.0)))
    with pytest.raises(RuntimeError, match='no longer'):
        M.run_t(rows['early'], lock)
    with pytest.raises(ValueError):
        M.run_t(dict(rows['early'], base='F'), lock)


def test_run_l_builds_the_stage_then_the_table_on_the_read_path(tmp_path, monkeypatch):
    from experiments import E134_population_baseline as B
    from experiments import E195_apl_drive_stages as E195
    E135 = _e135_lock(monkeypatch)
    wt = _window_tables()
    p = tmp_path / 'window_tables.csv'
    wt.to_csv(p, index=False)
    monkeypatch.setitem(M.DIRS, 'windows', p)
    orn = pd.DataFrame([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]], index=_Stage.glomeruli, columns=['2h @ -3', 'IaA @ -3'])
    monkeypatch.setattr(B, 'panel_input', lambda panel: orn)
    counts = pd.DataFrame([[0.0, 2.0], [3.0, 0.0]], columns=['2h', 'IaA'])
    out = {c: dict(spike_counts=counts.copy(), responses=(counts > 1).astype(float)) for c in ('on', 'off')}
    start = SimpleNamespace(tag='A1_megamat_real', conditions=out, info=dict(params_off=dict(wAPLKC_scale=0.0)))
    monkeypatch.setattr(E195, 'start_of', lambda base, wiring, panel: (dict(wAPLKC_scale=0.8), start))
    monkeypatch.setattr(E195.M, '_e183', lambda: SimpleNamespace(base_weights=lambda b, w: ('bw', 'W')))
    builds = []

    def build_context(base, wiring, panel, params, bw, W):
        # the read path's own build: E134's build_family, here recorded with what it is given
        builds.append(B.build_family(wiring, panel, dict(params), extra_kws={'base': base}))
        return builds[-1], None, None

    monkeypatch.setattr(E195.N, 'build_context', build_context)
    monkeypatch.setattr(B, 'build_family', lambda label, panel, params=None, orn=None, extra_kws=None: SimpleNamespace(
        extra=dict(extra_kws or {}), orn=orn))
    monkeypatch.setattr(M, 'base_stage', lambda built: (_Stage(), dict(port=dict(ok=True))))
    monkeypatch.setattr(B, 'run_stages', lambda point, built, p, poff: {c: {k: v.copy() for k, v in d.items()}
                                                                        for c, d in out.items()})
    checks = []
    monkeypatch.setattr(E135, 'run_pn_check', lambda built, stage, table, gl, od, tol, strict: checks.append(
        (table.copy(), list(gl))) or dict(ok=True))
    lock = _final_lock()
    rows = {(r['line'], r['window']): r for r in M.planned_rows() if r['route'] == 'read' and r['base'] == 'A1'
            and r['wiring'] == 'real'}
    rr = M.run_l(rows[('neutral', 'record')], lock)
    # two builds: the base's own (no pn_rates) for its stage, then the table's
    assert 'pn_rates' not in builds[0].extra and builds[0].extra['base'] == 'A1'
    pr = builds[1].extra['pn_rates']
    assert list(pr.columns) == list(orn.columns) and np.isfinite(pr.to_numpy()).all()
    # the neutral line gives the base's own rates everywhere, and its run is the base's saved run
    assert np.array_equal(pr.to_numpy(), _Stage().run().to_numpy()) and rr['differ_from_start'] == dict(on=0, off=0)
    assert checks[-1][1] == _Stage.glomeruli and rr['arm']['line'] == 'neutral' and rr['arm']['n_outside'] == 2
    re = M.run_l(rows[('line', 'early')], lock)
    rl = M.run_l(rows[('line', 'late')], lock)
    assert re['arm']['curve']['sha256'] == rr['arm']['curve']['sha256'] == rl['arm']['curve']['sha256']
    assert M.Curve.from_record(rr['arm']['curve']).sha256() == rr['arm']['curve']['sha256']
    assert 'x' not in re['arm']['curve'] and 'y' not in rl['arm']['curve']
    assert (rl['table'].loc[['DL5', 'VM2']].to_numpy() <= re['table'].loc[['DL5', 'VM2']].to_numpy()).all()
    assert (re['arm']['a'], re['arm']['b']) == M.lock_line(lock, 'line')
    sc = M.run_l(rows[('scaling', 'late')], lock)
    assert (sc['arm']['a'], sc['arm']['b']) == M.lock_line(lock, 'scaling') and sc['arm']['b'] == 0.0
    with pytest.raises(ValueError, match='neutral'):
        M.run_l(dict(rows[('line', 'early')], window='record'), lock)


def test_patched_pn_reaches_megamat_only(monkeypatch):
    from experiments import E134_population_baseline as B
    seen = []
    monkeypatch.setattr(B, 'build_family', lambda label, panel, params=None, orn=None, extra_kws=None: seen.append(
        (panel, extra_kws)))
    with M._PatchedPN('table'):
        B.build_family('real', 'megamat', {}, extra_kws=dict(pn_inhadd=3.0))
        B.build_family('real', 'apl16', {}, extra_kws=None)
    B.build_family('real', 'megamat', {})
    assert seen == [('megamat', dict(pn_inhadd=3.0, pn_rates='table')), ('apl16', None), ('megamat', None)]


# ---------------------------------------------------------------------------
# the lanes

def test_part_read_runs_part_i_first_and_waits_on_its_verdict(tmp_path, monkeypatch):
    from experiments import E136_stage_population_fit as F
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = _final_lock()
    monkeypatch.setattr(M, 'require_lock_final', lambda lock_=None: lock)
    pd.DataFrame(lock['reads']).to_csv(tmp_path / 'read_list.csv', index=False)
    ran = []
    monkeypatch.setattr(M, 'run_row', lambda row, lk=None: ran.append(row['tag']) or dict(differ_from_start={}))

    def save(row, rr, lane, lock_=None):
        F._append_row(tmp_path / f'reads_test_{lane}.csv', dict(tag=row['tag']))
        return dict(seconds=1.0, rate_on=0.1, rate_off=0.2)

    monkeypatch.setattr(M, 'save_read', save)
    verdict = {'ok': True}

    def ident(log=print):
        (tmp_path / 'identity.json').write_text(json.dumps(verdict))
        return dict(verdict)

    monkeypatch.setattr(M, 'part_identity', ident)
    assert M.part_read('t-1', max_rss_gb=None, log=lambda m: None, wait_s=0, wait_max_s=1) == 30
    assert ran[:6] == [r['tag'] for r in lock['reads'][:6]] and len(set(ran)) == 30
    import shutil

    def reset():
        for f in tmp_path.glob('reads_*.csv'):
            f.unlink()
        (tmp_path / 'identity.json').unlink(missing_ok=True)
        shutil.rmtree(tmp_path / 'claims', ignore_errors=True)
        ran.clear()

    # a failed Part I stops the lane before step 1
    reset()
    verdict['ok'] = False
    assert M.part_read('t-1', max_rss_gb=None, log=lambda m: None, wait_s=0, wait_max_s=1) == 6
    assert all(t in {r['tag'] for r in lock['reads'][:6]} for t in ran)
    # Part I claimed by another lane: this lane polls, and stops when it is not done within its wait
    reset()
    for r in lock['reads'][:6]:
        (tmp_path / 'claims' / r['tag']).mkdir(parents=True)
    assert M.part_read('t-2', max_rss_gb=None, log=lambda m: None, wait_s=0.01, wait_max_s=0.03) == 0
    assert ran == []


def test_part_read_releases_a_failed_read(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = _final_lock()
    monkeypatch.setattr(M, 'require_lock_final', lambda lock_=None: lock)
    pd.DataFrame(lock['reads']).to_csv(tmp_path / 'read_list.csv', index=False)

    def fail(row, lk=None):
        raise RuntimeError("the record's table through the curve is not E135's rank-for-rank table")

    monkeypatch.setattr(M, 'run_row', fail)
    with pytest.raises(RuntimeError, match='rank-for-rank'):
        M.part_read('t-1', max_rss_gb=None, log=lambda m: None, wait_s=0, wait_max_s=1)
    assert not (tmp_path / 'claims' / lock['reads'][0]['tag']).exists()


# ---------------------------------------------------------------------------
# the classes and the letter

def _model(kept_b, kept_c, ix_b=1.3, ix_c=1.3, kept_b2=None, kept_c2=None):
    one = lambda kb, kc: dict(pn_bouton=dict(kept=kb, index=ix_b), kc_claw=dict(kept=kc, index=ix_c))
    return dict(real=one(kept_b, kept_c), M1=one(kept_b if kept_b2 is None else kept_b2,
                                                 kept_c if kept_c2 is None else kept_c2))


def test_arm_class_edges():
    assert M.arm_class(_model(0.68, 0.50))['cls'] == 'makes'
    # inside the intervals with the index at 1 or under is not 'makes'; it is still a part
    assert M.arm_class(_model(0.68, 0.50, ix_b=1.0))['cls'] == 'part'
    # a third of the way: boutons 1 - 0.322 / 3 = 0.893, claws 1 - 0.495 / 3 = 0.835
    assert M.arm_class(_model(0.89, 0.83))['cls'] == 'part'
    assert M.arm_class(_model(0.68, 0.90))['cls'] == 'boutons_alone'
    # ruling 15: the boutons' fall alone is the boutons a third of the way or more where the claws are not
    assert M.arm_class(_model(0.80, 0.95))['cls'] == 'boutons_alone'
    # the planner's likeliest case: the boutons half of the way, the claws a quarter
    half_b, quarter_c = 1 - (1 - 0.678252) / 2, 1 - (1 - 0.504899) / 4
    assert M.arm_class(_model(half_b, quarter_c))['cls'] == 'boutons_alone'
    # its edge: 1 - (1 - 0.6782519) / 3 = 0.892751
    assert M.arm_class(_model(0.8927, 0.97))['cls'] == 'boutons_alone'
    assert M.arm_class(_model(0.8928, 0.97))['cls'] == 'none'
    # a wiring that makes the fall beside one where only the boutons carry a third: the boutons' fall alone
    assert M.arm_class(_model(0.68, 0.50, kept_b2=0.85, kept_c2=0.95))['cls'] == 'boutons_alone'
    # 'a part' fails at the claws on one wiring only: still the boutons' fall alone
    assert M.arm_class(_model(0.85, 0.80, kept_c2=0.95))['cls'] == 'boutons_alone'
    assert M.arm_class(_model(0.95, 0.97))['cls'] == 'not_carry'
    assert M.arm_class(_model(0.90, 0.97))['cls'] == 'not_carry'
    # the near-tie test reads the boutons' third and 'does not carry'
    assert M.arm_class(_model(0.95, 0.97, kept_b2=0.89, kept_c2=0.80))['cls'] == 'near_tie'
    assert M.arm_class(_model(0.895, 0.97, kept_b2=0.91))['cls'] == 'near_tie'
    # the claws alone differing between wirings is no near-tie (the draft's test read them): boutons between 0.893
    # and 0.90 on both wirings have no class
    assert M.arm_class(_model(0.895, 0.50, kept_c2=0.60))['cls'] == 'none'
    assert M.arm_class(_model(0.68, 0.50, kept_b2=0.85, kept_c2=0.80))['cls'] == 'part'
    assert M.arm_class(_model(0.895, 0.97))['cls'] == 'none'
    assert M.arm_class(_model(np.nan, 0.5))['cls'] == 'none'
    assert M.LETTER_OF_CLASS['boutons_alone'] == 'b' and M.LETTER_OF_CLASS['near_tie'] is None
    # ruling 13: a wiring whose reads keep different regions is not read there, and is named
    m = _model(0.68, 0.50)
    m['M1']['kc_claw'] = dict(kept=np.nan, index=np.nan, regions_same=False)
    c = M.arm_class(m)
    assert c['cls'] == 'not_read' and c['not_read'] == ['M1'] and c['letter'] is None
    assert not any(v for k, v in c['per_wiring']['M1'].items()) and c['per_wiring']['real']['makes']


def test_shape_matters_and_nearer_late():
    over, under = _model(0.8, 0.8, 1.2, 1.2), _model(0.8, 0.8, 1.2, 0.9)
    assert M.shape_matters(dict(L_A1=over, subtraction_A1=under, scaling_A1=under))['d']
    assert M.shape_matters(dict(L_A1=under, subtraction_A1=over, scaling_A1=under))['d']
    assert not M.shape_matters(dict(L_A1=over, subtraction_A1=over, scaling_A1=over))['d']
    assert not M.shape_matters(dict(L_A1=over))['read']
    cell = lambda rec, late: {st: dict(record=rec, late=late) for st in M.STAGES}
    near = {h: {w: cell(1.0, 0.98) for w in M.WIRINGS} for h in M.HALVES}
    assert M.nearer_late(near)['nearer']
    near['held']['M1']['kc_claw'] = dict(record=1.0, late=0.99)
    assert not M.nearer_late(near)['nearer']
    assert not M.nearer_late({})['nearer']


def test_outcome_order_near_tie_lead_and_beside():
    c = lambda cls: dict(cls=cls, letter=M.LETTER_OF_CLASS[cls])
    o = M.outcome(False, False, {})
    assert o['letter'] == 'z' and o['e205_gate'] == 'not met'
    o = M.outcome(True, False, dict(T_A1=c('makes'), L_A1=c('makes'), L_F=c('part')))
    assert o['letter'] == 'a' and any('family' in n for n in o['named']) and o['e205_gate'] == 'met'
    # ruling 16: both carry a part or more and are not both 'makes'
    for t, l in (('makes', 'part'), ('part', 'makes'), ('makes', 'boutons_alone'), ('part', 'boutons_alone'),
                 ('part', 'part'), ('boutons_alone', 'boutons_alone')):
        o = M.outcome(True, False, dict(T_A1=c(t), L_A1=c(l)))
        assert o['letter'] == 'b' and o['e205_gate'] == 'met', (t, l)
    o = M.outcome(True, False, dict(T_A1=c('not_carry'), L_A1=c('not_carry')))
    assert o['letter'] == 'c' and o['e205_gate'] == 'not met' and not o['arm_L_not_carry']
    # else no letter, a near-tie named with each arm's class; it meets E205's gate
    for t, l in (('makes', 'not_carry'), ('not_carry', 'part'), ('none', 'none'), ('near_tie', 'part'),
                 ('makes', 'not_read'), ('not_scored', 'makes')):
        o = M.outcome(True, False, dict(T_A1=c(t), L_A1=c(l)))
        assert o['letter'] is None and o['named'][0] == f'a near-tie: arm T {t}, arm L {l}', (t, l)
        assert o['e205_gate'] == 'met' and o['arm_classes'] == dict(T=t, L=l)
        assert o['arm_L_not_carry'] == (l == 'not_carry')
    o = M.outcome(True, False, dict(T_A1=c('part'), L_A1=c('not_carry')))
    assert o['arm_L_not_carry'] and o['arm_L_not_carry_words'] == M.ARM_L_FLAG_WORDS
    assert o['follows'][0] == M.FOLLOWS['near_tie']
    # pending until every listed read is done
    o = M.outcome(True, False, dict(T_A1=c('makes'), L_A1=c('makes')), complete=False)
    assert o['letter'] == 'a' and o['e205_gate'] == 'pending'
    assert M.outcome(False, False, {}, complete=False)['e205_gate'] == 'pending'
    # the score's other differences are named
    o = M.outcome(True, False, dict(T_A1=c('makes'), L_A1=c('makes')), named=["arm T's and arm L's curves differ"])
    assert o['named'] == ["arm T's and arm L's curves differ"]
    o = M.outcome(True, True, dict(T_A1=c('part')))
    assert o['lead'] and o['letter'] is None and o['lead_class'] == 'part'
    o = M.outcome(True, False, dict(T_A1=c('part'), L_A1=c('part')), dict(d=True),
                  dict(T_A1=False, L_A1=True, dose_A1=True))
    assert o['beside'] == ['d', 'e'] and o['e_named'] == ['L_A1', 'dose_A1'] and o['letter'] == 'b'
    # a shape alone nearer late gives no (e)
    assert M.outcome(True, False, dict(T_A1=c('part'), L_A1=c('part')), None, dict(dose_A1=True))['beside'] == []


def test_e205_gate():
    assert M.e205_gate('a', True) == M.e205_gate('b', True) == M.e205_gate(None, True) == 'met'
    assert M.e205_gate('z', True) == M.e205_gate('c', True) == 'not met'
    assert M.e205_gate('a', False) == M.e205_gate('c', False) == 'pending'


def test_classes_quote_the_entry():
    # the outcomes and chances under the rulings, the entry's first ones beside
    assert M.OUTCOMES['z'] == 'Part I fails. It stops.'
    assert M.CHANCES == {'z': '1 in 12', 'a': '1 in 15', 'b': '3 in 5', 'c': '1 in 10', 'near_tie': '3 in 20',
                         'd': '1 in 5', 'e': '1 in 6'}
    assert M.OUTCOMES_ENTRY['z'] == 'An identity fails. It stops.'
    assert M.CHANCES_ENTRY == {'z': '1 in 10', 'a': '1 in 4', 'b': '2 in 5', 'c': '1 in 6', 'd': '1 in 3',
                               'e': '1 in 4'}
    from experiments import E196_input_pulse_windows as E196
    assert M.DOWNSTREAM == E196.DOWNSTREAM
    assert set(M.CARRIES) == {k for k, v in M.LETTER_OF_CLASS.items() if v in ('a', 'b')}


# ---------------------------------------------------------------------------
# Part I and the score on planted runs

def test_part_identity_on_planted_reads(tmp_path, monkeypatch):
    from kcq import stage_readings as R
    from experiments import E196_input_pulse_windows as E196
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')
    lock = _final_lock()
    monkeypatch.setattr(M, 'require_lock_final', lambda lock_=None: lock)
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    monkeypatch.setattr(R, 'FlyCache', lambda: None)
    resp = pd.DataFrame([[1.0, 0.0]])
    runs = {}
    monkeypatch.setattr(M, 'load_run', lambda tag: runs.setdefault(tag, _Run(tag, {c: dict(responses=resp)
                                                                                   for c in ('on', 'off')}, {})))
    monkeypatch.setattr(R, 'load_step3_run', lambda tag, dirs=None: _Run(tag, {c: dict(responses=resp)
                                                                               for c in ('on', 'off')}, {}))
    # each run read through a record read's curve: (whose curve, which run) -> the boutons' and claws' response rate
    kind = lambda tag: 'saved' if tag.startswith('A1_imposed') else 'ours'
    rates = {('saved', 'saved'): dict(pn_bouton=0.34, kc_claw=0.29),
             ('saved', 'ours'): dict(pn_bouton=0.335, kc_claw=0.285),
             ('ours', 'ours'): dict(pn_bouton=0.30, kc_claw=0.25)}
    regions = {'same': True}
    monkeypatch.setattr(E196, 'combined_run', lambda r, e, l: SimpleNamespace(curve=kind(r.tag), window=kind(e.tag)))
    monkeypatch.setattr(M, 'windows_reading', lambda run, w, flies: {
        st: dict(early=rates[(run.curve, run.window)][st],
                 regions_same=regions['same'] or (run.curve, run.window) != ('saved', 'ours')) for st in M.STAGES})
    rows = []
    for r in lock['reads'][:6]:
        rows.append(dict(tag=r['tag'], differ_on=0 if r['base'] == 'A1' else 3, differ_off=0, rate_on=0.5,
                         rate_off=0.5, table_differ_from_rank=0 if r['arm'] == 'T' else np.nan))
    pd.DataFrame(rows).to_csv(tmp_path / 'reads_test_t-1.csv', index=False)
    rec = M.part_identity(log=lambda m: None)
    # ruling 12: arm T's record read through the saved imposed read's curve (0.335 against 0.34, within 0.015); through
    # its own curve (0.30, beside) it would be 0.04 off
    b = rec['T']['real']['stages']['pn_bouton']
    assert rec['ok'] and b['ok'] and b['ours'] == 0.335 and b['theirs'] == 0.34 and b['own_curve'] == 0.30
    assert b['diff'] == pytest.approx(0.005) and b['regions_same']
    assert rec['L']['A1']['real']['returns_saved_run'] and not rec['L']['F']['M1']['returns_saved_run']
    assert 'reference' in rec['L']['F']['M1']['reference']
    # beyond the stage's spread at the claws: (z)
    rates[('saved', 'ours')]['kc_claw'] = 0.27
    rec = M.part_identity(log=lambda m: None)
    assert not rec['ok'] and rec['letter'] == 'z'
    assert json.loads((tmp_path / 'identity.json').read_text())['ok'] is False
    # within the spread but on other regions than the saved read's: (z)
    rates[('saved', 'ours')]['kc_claw'] = 0.285
    regions['same'] = False
    rec = M.part_identity(log=lambda m: None)
    assert not rec['ok'] and not rec['T']['M1']['stages']['pn_bouton']['regions_same']


def _window_of(tag):
    return tag.split('_')[2]


def _score_setup(tmp_path, monkeypatch, drop=(), sha=None, l_shift=0.0):
    """part_score's inputs planted: every listed read done (less `drop`) with its curve's sha256 ('c', or `sha`'s),
    its somata's response rate and its counts; the arms' readings with the record read's own rates; the reads' mean PN
    rates on the 28; the record reads' curves (arm L's at A1 shifted by `l_shift` Hz)."""
    from kcq import stage_readings as R
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = _final_lock()
    monkeypatch.setattr(M, 'require_lock_final', lambda lock_=None: lock)
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    monkeypatch.setattr(R, 'FlyCache', lambda: None)
    (tmp_path / 'identity.json').write_text(json.dumps(dict(ok=True)))
    soma = dict(record=0.10, early=0.12, late=0.09)
    rows = [dict(tag=r['tag'], curve_sha256=(sha or {}).get(r['tag'], 'c'), rate_on=soma[r['window']],
                 clip_n_clipped=2 if r['tag'] == 'T_A1_early_megamat_real' else 0, past_ends_below=1,
                 past_ends_above=0, n_outside=np.nan if r['arm'] == 'T' else 1)
            for r in lock['reads'] if r['tag'] not in drop]
    pd.DataFrame(rows).to_csv(tmp_path / 'reads_test_t-1.csv', index=False)
    planted = dict(T_A1=(0.70, 0.52), L_A1=(0.69, 0.51), L_F=(0.95, 0.97), scaling_A1=(0.8, 0.7),
                   subtraction_A1=(0.75, 0.6), dose_A1=(0.6, 0.45))

    def reading(key, flies):
        m = _model(*planted[key], ix_c=0.9 if key == 'scaling_A1' else 1.3)
        for by in m.values():
            for st, v in by.items():
                v.update(record=0.30, early=0.36, late=0.36 * v['kept'])
        return m

    monkeypatch.setattr(M, 'arm_reading', reading)
    monkeypatch.setattr(M, 'arm_window_errors', lambda key: (pd.DataFrame([dict(key=key)]),
                                                             dict(nearer=key == 'L_F', cells={})))
    monkeypatch.setattr(M, 'pn_mean_28', lambda tag: dict(record=27.9, early=34.9, late=27.3)[_window_of(tag)])
    curve = lambda y0: dict(x=[0.0, 1.0, 2.0], y=[y0, y0 + 10.0, y0 + 20.0])
    monkeypatch.setattr(M, 'load_run', lambda tag: _Run(tag, {}, dict(arm_record=dict(
        curve=curve(10.0 + (l_shift if tag.startswith('L_A1_record') else 0.0))))))
    return lock


def test_part_score_on_planted_readings(tmp_path, monkeypatch):
    _score_setup(tmp_path, monkeypatch)
    rec = M.part_score(log=lambda m: None)
    assert set(rec['keys']) == set(M.STEP1_KEYS) | set(M.STEP2_KEYS)
    assert rec['classes']['T_A1']['cls'] == rec['classes']['L_A1']['cls'] == 'makes'
    assert rec['outcome']['letter'] == 'a' and rec['outcome']['beside'] == ['d', 'e']
    assert rec['e205_gate'] == 'met' and rec['complete'] and not rec['arm_L_not_carry']
    assert any('family' in n for n in rec['outcome']['named'])
    sc = pd.read_csv(tmp_path / 'score.csv')
    assert len(sc) == 6 * 2 * 2 and set(sc.route) == set(M.ROUTE_WORDS.values())
    assert json.loads((tmp_path / 'classes.json').read_text())['outcome']['letter'] == 'a'
    # ruling 4: the curves are equal within each arm, and arm T's and arm L's are the same at A1
    assert all(v['equal'] for v in rec['curves']['within'].values())
    assert all(v['same'] and v['max_abs_hz'] == 0.0 for v in rec['curves']['T_vs_L_A1'].values())
    # ruling 6: the clip and past-ends counts beside each class
    cnt = rec['classes']['T_A1']['counts']
    assert cnt['real']['early'] == dict(clip_n_clipped=2, past_ends_below=1, past_ends_above=0, n_outside=None)
    assert rec['classes']['scaling_A1']['counts']['M1']['record']['n_outside'] == 1
    # ruling 14: the placement table, each window over the arm's record read, the routes named
    pl = pd.read_csv(tmp_path / 'placement.csv')
    assert len(pl) == 6 * 2 * 4 and set(pl.measure) == {'pn_rate_28', 'pn_bouton', 'kc_claw', 'kc_soma'}
    t = pl[(pl.key == 'T_A1') & (pl.wiring == 'real')].set_index('measure')
    assert t.loc['pn_rate_28', 'early_over_record'] == pytest.approx(34.9 / 27.9)
    assert t.loc['pn_rate_28', 'late_over_early'] == pytest.approx(27.3 / 34.9)
    assert t.loc['pn_bouton', 'early_over_record'] == pytest.approx(1.2)
    assert t.loc['pn_bouton', 'late_over_record'] == pytest.approx(0.36 * 0.70 / 0.30)
    assert t.loc['kc_soma', 'late_over_record'] == pytest.approx(0.9)
    assert t.loc['pn_rate_28', 'note'] == M.D3_WORDS and t.loc['pn_rate_28', 'route'] == M.ROUTE_WORDS['e142']
    s = pl[(pl.key == 'scaling_A1') & (pl.wiring == 'M1')].set_index('measure')
    assert s.loc['kc_soma', 'route'] == M.ROUTE_WORDS['read'] and pd.isna(s.loc['kc_soma', 'note'])
    assert len(rec['placement']) == len(pl)


def test_part_score_curves_completeness_and_identity(tmp_path, monkeypatch):
    # ruling 4: arm T's and arm L's curves differ by 0.5 Hz at A1: named, turning nothing
    _score_setup(tmp_path, monkeypatch, l_shift=0.5)
    rec = M.part_score(log=lambda m: None)
    assert rec['outcome']['letter'] == 'a' and not rec['curves']['T_vs_L_A1']['real']['same']
    assert rec['curves']['T_vs_L_A1']['real']['max_abs_hz'] == pytest.approx(0.5)
    assert any("curves at the fitted model differ by up to 0.5 Hz on real" in n for n in rec['outcome']['named'])
    # within the tolerance: the same
    _score_setup(tmp_path, monkeypatch, l_shift=5e-10)
    assert M.part_score(log=lambda m: None)['curves']['T_vs_L_A1']['M1']['same']
    # a shape whose late read's curve differs from its record read's on M1 is not scored, and named
    _score_setup(tmp_path, monkeypatch, sha={'scaling_A1_late_megamat_M1': 'other'})
    rec = M.part_score(log=lambda m: None)
    assert rec['classes']['scaling_A1']['cls'] == 'not_scored' and 'scaling_A1' not in rec['shape_matters'][
        'index_over_1']
    assert not rec['curves']['within']['scaling_A1']['per_wiring']['M1']['equal']
    assert rec['curves']['within']['scaling_A1']['per_wiring']['real']['equal']
    assert any(n.startswith('scaling_A1 not scored') for n in rec['outcome']['named'])
    assert not (pd.read_csv(tmp_path / 'placement.csv').key == 'scaling_A1').any()
    # arm L at A1 not scored: no letter, a near-tie named with each arm's class; the gate is met
    _score_setup(tmp_path, monkeypatch, sha={'L_A1_record_megamat_real': 'other'})
    rec = M.part_score(log=lambda m: None)
    assert rec['outcome']['letter'] is None and rec['outcome']['arm_classes'] == dict(T='makes', L='not_scored')
    # the shapes' record read is arm L's, so they are not scored either
    assert all(rec['classes'][k]['cls'] == 'not_scored' for k in M.STEP2_KEYS)
    # a read not done: E205's gate is pending, and the arm is not read
    _score_setup(tmp_path, monkeypatch, drop={'dose_A1_late_megamat_real'})
    rec = M.part_score(log=lambda m: None)
    assert 'dose_A1' not in rec['keys'] and not rec['complete'] and rec['e205_gate'] == 'pending'
    assert rec['outcome']['letter'] == 'a'
    # Part I failed: (z), complete with no step read, the gate not met
    _score_setup(tmp_path, monkeypatch)
    (tmp_path / 'identity.json').write_text(json.dumps(dict(ok=False)))
    rec = M.part_score(log=lambda m: None)
    assert rec['outcome']['letter'] == 'z' and rec['complete'] and rec['classes'] == {}
    assert rec['e205_gate'] == 'not met'


def test_windows_reading_reads_no_kept_on_other_regions(monkeypatch):
    from experiments import E179_fall_form as E179
    same = {'pn_bouton': True, 'kc_claw': False}
    monkeypatch.setattr(E179, 'model_windows', lambda run, st, wi, flies: dict(
        ratio=0.8, regions_same=same[st], rate={E179.EARLY: 0.3, E179.LATE: 0.24}))
    monkeypatch.setattr(E179, 'model_index', lambda mw: dict(index=1.2, status='read'))
    r = M.windows_reading(None, 'real', None)
    assert r['pn_bouton'] == dict(kept=0.8, index=1.2, status='read', early=0.3, late=0.24, regions_same=True)
    c = r['kc_claw']
    assert np.isnan(c['kept']) and np.isnan(c['index']) and c['status'].startswith('not read') and c['early'] == 0.3


def test_curve_points_and_difference():
    c = M.Curve([1.0, 2.0, 3.0], [10.0, 20.0, 30.0])
    assert 'x' not in c.record()
    rec = c.record(points=True)
    assert rec['x'] == [1.0, 2.0, 3.0] and rec['y'] == [10.0, 20.0, 30.0] and rec['sha256'] == c.sha256()
    back = M.Curve.from_record(json.loads(json.dumps(rec)))
    assert back.sha256() == c.sha256()
    assert M.curve_difference(c, back) == 0.0
    # other points: compared on both curves' points, each flat past its ends
    d = M.Curve([1.0, 2.5, 4.0], [10.0, 25.0, 31.0])
    assert M.curve_difference(c, d) == pytest.approx(max(abs(25.0 - 25.0), abs(20.0 - 20.0), abs(30.0 - 27.0),
                                                         abs(30.0 - 31.0)))
    with pytest.raises(KeyError):
        M.Curve.from_record(c.record())


def test_save_read_counts_and_curve_points(tmp_path, monkeypatch):
    from kcq import harness as H
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    saved = {}
    from experiments import E135_antennal_lobe_dendrites as E135
    monkeypatch.setattr(E135, 'save_point', lambda tag, out, built, info, table, dirs=None: saved.update(
        {tag: info}))
    monkeypatch.setattr(H, 'model_provenance', lambda **k: {})
    c = M.Curve([1.0, 2.0], [10.0, 20.0])
    resp = pd.DataFrame([[1.0, 0.0]])
    row = next(r for r in M.planned_rows() if r['tag'] == 'L_A1_record_megamat_real')
    arm = dict(curve=c.record(points=True), table_sha256='t', clip=dict(n_clipped=3), n_outside=1, n_at_own=440,
               past_ends=dict(below=2, above=5, n=476))
    rr = dict(built=SimpleNamespace(orn=None), arm=arm, params={}, params_off={}, out={k: dict(responses=resp)
                                                                                      for k in ('on', 'off')},
              start_run=SimpleNamespace(tag='A1_megamat_real'), differ_from_start=dict(on=0, off=0), table=None,
              seconds=1.0, peak_rss_gb=1.0)
    rec = M.save_read(row, rr, 't-1')
    assert (rec['clip_n_clipped'], rec['past_ends_below'], rec['past_ends_above'], rec['n_outside']) == (3, 2, 5, 1)
    assert rec['curve_points_saved'] and saved[row['tag']]['arm_record']['curve']['x'] == [1.0, 2.0]
    t = pd.read_csv(tmp_path / f'reads_{M._host()}_t-1.csv')
    assert int(t.past_ends_above.iloc[0]) == 5


# ---------------------------------------------------------------------------
# the lock's draft and final form

def _planted_step0():
    return dict(stop=dict(stop=False, why='neither'), shapes=M.shape_lines(dict(a=0.8, b=0.5), 4.0),
                reads=M.planned_rows(), windows_file=dict(sha256='w'), glomeruli=['DL5', 'VM2'], e142_preview=None)


def test_lock_draft_and_part_lock(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    copy = tmp_path / 'E204_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    monkeypatch.setattr(M, 'step0', lambda *a, **k: _planted_step0())
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    rec = M.part_lock(log=lambda m: None)
    assert rec['status'] == 'draft' and copy.read_bytes() == (tmp_path / 'res' / M.DRAFT_NAME).read_bytes()
    assert {p['id'] for p in rec['open_points']} == {p['id'] for p in M.OPEN_POINTS}
    assert all(p['status'] == 'proposed' and p['proposed'] for p in rec['open_points'])
    assert rec['budget'] == 32 and len(rec['reads']) == 30 and rec['sha256'] == M.lock_sha(rec)
    assert rec['outcomes'] == M.OUTCOMES and rec['classes'] == M.CLASS_WORDS
    assert rec['outcomes_entry'] == M.OUTCOMES_ENTRY and rec['chances'] == M.CHANCES
    assert [d['id'] for d in rec['disagreements']] == ['D1', 'D2', 'D3']
    assert all(d['status'] == 'proposed' for d in rec['disagreements'])
    # the readings as coded where a ruling replaced or added to the proposed one
    read = {p['id'] for p in rec['open_points'] if 'reading' in p}
    assert {'line_pairs', 'part_I', 'classes', 'letter', 'own_rates', 'measures', 'beside'} <= read
    assert rec['e205_gate'] == M.E205_GATE_WORDS and rec['routes'] == M.ROUTE_WORDS
    with pytest.raises(M.LockNotFinal):
        M.require_lock_final(rec)


def test_final_lock_needs_every_ruling(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    copy = tmp_path / 'E204_lock.json'
    rulings = tmp_path / 'E204_rulings.json'
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    monkeypatch.setattr(M, 'RULINGS_COPY', rulings)
    monkeypatch.setattr(M, 'step0', lambda *a, **k: _planted_step0())
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    known = {'abc1234'}
    monkeypatch.setattr(M, '_is_ancestor', lambda c: c in known)
    M.part_lock(log=lambda m: None)
    with pytest.raises(RuntimeError, match='missing'):
        M.part_lock(log=lambda m: None, final=True)
    head = dict(planner='a Fable subagent, x', when='2026-12-22 19:00', applied_by='hal', source='notes/x.md')
    rulings.write_text(json.dumps(dict(head, rulings=[dict(id='unit', ruling='Stands.', stands=True)])))
    with pytest.raises(RuntimeError, match='without a ruling'):
        M.part_lock(log=lambda m: None, final=True)
    # every open point and every disagreement needs its ruling
    rs = [dict(id=p['id'], ruling='Stands.', stands=True) for p in M.OPEN_POINTS]
    rulings.write_text(json.dumps(dict(head, rulings=rs)))
    with pytest.raises(RuntimeError, match=r"without a ruling: \['D1', 'D2', 'D3'\]"):
        M.part_lock(log=lambda m: None, final=True)
    rs += [dict(id=d['id'], ruling='Stands.', stands=True) for d in M.DISAGREEMENTS]
    rs[0] = dict(id='unit', ruling='dF/F instead.', stands=False)
    rulings.write_text(json.dumps(dict(head, rulings=rs)))
    with pytest.raises(RuntimeError, match='without the code'):
        M.part_lock(log=lambda m: None, final=True)
    # a code that HEAD does not contain (a hash rewritten by a rebase, say) is refused
    rs[0]['code'] = 'fff0000'
    rs[-1]['code'] = 'abc1234'
    rulings.write_text(json.dumps(dict(head, rulings=rs)))
    with pytest.raises(RuntimeError, match=r"not a commit HEAD contains: \['fff0000'\]"):
        M.part_lock(log=lambda m: None, final=True)
    rs[0]['code'] = 'abc1234'
    rulings.write_text(json.dumps(dict(head, rulings=rs)))
    rec = M.part_lock(log=lambda m: None, final=True)
    assert rec['status'] == 'locked' and rec['sha256'] == M.lock_sha(rec)
    assert copy.read_bytes() == (tmp_path / 'res' / M.LOCK_NAME).read_bytes()
    assert all(p['status'] == 'ruled' for p in rec['open_points']) and rec['open_points'][0]['code'] == 'abc1234'
    assert all(d['status'] == 'ruled' for d in rec['disagreements']) and rec['disagreements'][-1]['code'] == 'abc1234'
    assert rec['rulings'] == head and rec['draft_sha256']
    assert M.require_lock_final(rec)['status'] == 'locked'
    with pytest.raises(PermissionError, match='final'):
        M.part_lock(log=lambda m: None)


def test_is_ancestor_reads_this_repository():
    import subprocess
    head = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=M.H.HERE, capture_output=True, text=True).stdout.strip()
    assert M._is_ancestor(head) and not M._is_ancestor('0' * 40)


def test_committed_lock_is_a_draft_or_final():
    p = M.LOCK_COPY
    if not p.exists():
        pytest.skip('no committed lock yet')
    text = p.read_text()
    rec = json.loads(text)
    # amended (a1), the lock's own sha256 stays the as-locked lock's
    body = M.as_locked_body(rec)
    assert rec['status'] in ('draft', 'locked') and rec['sha256'] == M.lock_sha(body)
    assert len(rec['reads']) <= M.READ_CAP and len(M.listed_reads(rec)) <= M.READ_CAP
    if rec['status'] == 'draft':
        assert all(x['status'] == 'proposed' for x in rec['open_points'])
        with pytest.raises(M.LockNotFinal):
            M.require_lock_final(rec)
    else:
        assert all(x['status'] == 'ruled' for x in rec['open_points'])
        assert all(x['status'] == 'ruled' for x in rec['disagreements'])
        assert M.require_lock_final(rec)['status'] == 'locked'
    if M.amendments_of(rec):
        from experiments import E190_glomerulus_apl_site_fits as E190
        assert M.amendments_of(rec) == [M.A1_KEY] and rec['sha256'] == M.A1_PREVIOUS_LOCK_SHA256
        assert text == M.lock_text(rec) and E190.amended_from(text, M.lock_text(body))
        a = dict(rec[M.A1_KEY])
        w = a.pop('writing')
        assert w['previous_lock_sha256'] == rec['sha256'] and a == dict(M.AMENDMENT_A1, applied=a['applied'])
        assert a['applied'].startswith('by hal 2026-12-2') and '<TIME>' not in a['applied']
        assert len(M.listed_reads(rec)) == 32


# ---------------------------------------------------------------------------
# amendment a1 (notes/E204_partI_rulings.md in the shared directory; P1 to P9 in experiments/E204_rulings.json)

# arm T's tables of the record, early and late rows on the planted stage, by the code before a1 (f6ce6b8's run_t)
PINNED_T_TABLES = {'record': 'e9bb537565e7ff986d24c244d7ade54da7e202a84ed9a0f02e10119b1cbab2e7',
                   'early': '3bddf60cb22a3e25b2d8a66edd6e785276964d117d7bc101a2a992228212ae3c',
                   'late': '7127389ad6cba5b8d924ba7349fc980fa675e33b54a5c825098c5d383c8f989e'}
PINNED_T_CURVE = '9c1a65e91b34485aad9a9e555b8f6aeb77576fcec0d95ab762ee02423748852b'


def _a1_lock(stop=False):
    """`_final_lock` amended by a1, as `amended_lock_text` writes it."""
    lk = _final_lock(stop)
    return json.loads(M.amended_lock_text(M.lock_text(lk), M.a1_record('2026-12-22 20:40'), lk['sha256']))


def test_a1_block_is_the_notes_and_its_rows():
    assert M.A1_RECORD_TEXT.count('<TIME>') == 1 and M.A1_RECORD_TEXT.count(M.A1_SHA_FIELD) == 1
    a = M.AMENDMENT_A1
    assert a['id'] == 'a1' and a['provenance'] == M.A1_PROVENANCE
    assert a['note'] == dict(path=M.A1_NOTE, sha256=M.A1_NOTE_SHA256)
    assert a['reads'] == [r['tag'] for r in M.a1_rows()] == ['T_A1_route_megamat_real', 'T_A1_route_megamat_M1']
    assert a['sequence']['the lock final'].endswith(M.A1_PREVIOUS_LOCK_SHA256)
    assert a['budget'] == '32 listed of 32' and a['verdict_as_locked']['letter'] == M.A1_AS_LOCKED['letter'] == 'z'
    r = M.a1_record('2026-12-22 20:40')
    assert r['applied'] == 'by hal 2026-12-22 20:40, as returned'
    assert list(r) == list(a) and {k: v for k, v in r.items() if k != 'applied'} == {k: v for k, v in a.items()
                                                                                     if k != 'applied'}
    # the block as the note holds it (section 3's fenced json after "The lock's block")
    note = "# x\n\n**The lock's block** (hal and the coder fill the marked fields):\n\n```json\n" + M.A1_RECORD_TEXT + \
        '\n```\n\n## 4. Status\n'
    assert M.note_block(note) == M.A1_RECORD_TEXT


def test_listed_reads_under_a1_are_32_with_the_route_rows_in_part_i():
    lk = _final_lock()
    assert M.listed_reads(lk) == lk['reads']
    a = _a1_lock()
    rows = M.listed_reads(a)
    assert len(rows) == 32 == M.READ_CAP and rows[:30] == lk['reads']
    route = rows[30:]
    assert [r['order'] for r in route] == [30, 31] and [r['wiring'] for r in route] == list(M.WIRINGS)
    assert all(r['part'] == 'I' and r['arm'] == 'T' and r['base'] == 'A1' and r['route'] == 'e142' and
               r['window'] == 'route' and r['kind'] == 'identity' and r['record_tag'] == r['tag'] and
               r['line'] is None for r in route)
    assert all(list(r) == list(lk['reads'][0]) for r in route)
    # read_list.csv: the 30 rows as before, then the two
    old = pd.DataFrame(lk['reads']).to_csv(index=False).splitlines()
    new = pd.DataFrame(rows).to_csv(index=False).splitlines()
    assert new[:31] == old and len(new) == 33
    with pytest.raises(RuntimeError, match='budget'):
        M.listed_reads(dict(a, reads=lk['reads'] + [dict(lk['reads'][0], tag='x', order=99)]))


def _amend_setup(tmp_path, monkeypatch, ident_sha=None):
    """part_amend_a1's inputs planted: the final lock as locked in both copies and committed, identity.json made under
    it (or under `ident_sha`), the read list of 30 and a saved note holding a1's block."""
    from experiments import E196_input_pulse_windows as E196
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    copy = tmp_path / 'E204_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    monkeypatch.setattr(E196, '_committed', lambda path: True)
    lk = _final_lock()
    text = M.lock_text(lk)
    copy.write_text(text)
    (M.results_dir() / M.LOCK_NAME).write_text(text)
    monkeypatch.setattr(M, 'A1_PREVIOUS_LOCK_SHA256', lk['sha256'])
    ident = dict(lock_sha256=ident_sha or lk['sha256'], ok=False, letter='z', T={}, L={}, time='2026-12-22 19:46')
    (M.results_dir() / 'identity.json').write_text(json.dumps(ident, indent=1) + '\n')
    pd.DataFrame(lk['reads']).to_csv(M.results_dir() / 'read_list.csv', index=False)
    note = tmp_path / 'note.md'
    note.write_text("# rulings\n\n**The lock's block** (hal and the coder fill the marked fields):\n\n```json\n" +
                    M.A1_RECORD_TEXT + '\n```\n', encoding='utf-8')
    monkeypatch.setitem(M.DIRS, 'a1_note', note)
    monkeypatch.setattr(M, 'A1_NOTE_SHA256', M._sha256_file(note))
    return lk, text, copy


def test_part_amend_a1_keeps_every_entry_and_refuses_a_second(tmp_path, monkeypatch):
    from experiments import E190_glomerulus_apl_site_fits as E190
    lk, text, copy = _amend_setup(tmp_path, monkeypatch)
    res = M.results_dir()
    old_ident = (res / 'identity.json').read_bytes()
    old_list = (res / 'read_list.csv').read_text().splitlines()
    M.part_amend_a1(log=lambda m: None)
    new = copy.read_text()
    # every earlier entry byte for byte, the block appended last, both copies the same bytes
    assert new.startswith(text.rstrip()[:-1].rstrip()) and E190.amended_from(new, text)
    assert (res / M.LOCK_NAME).read_bytes() == copy.read_bytes()
    a = json.loads(new)
    assert list(a) == [*lk, M.A1_KEY] and all(json.dumps(a[k]) == json.dumps(lk[k]) for k in lk)
    blk = dict(a[M.A1_KEY])
    w = blk.pop('writing')
    assert w['previous_lock_sha256'] == lk['sha256'] and w['host'] and w['time'] and 'queue_commit' in w
    assert blk == dict(M.AMENDMENT_A1, applied=blk['applied']) and '<TIME>' not in blk['applied']
    # the lock's own sha256 stays the lock's as locked; records under a1 carry the amended file's
    assert a['sha256'] == lk['sha256'] == M.lock_sha(M.as_locked_body(a))
    assert M.lock_id(a) == M._sha256_file(copy) != lk['sha256'] and M.lock_id(lk) == lk['sha256']
    # Part I as locked kept byte for byte, identity.json removed, the read list of 32 (the 30 as before)
    assert (res / M.IDENTITY_AS_LOCKED).read_bytes() == old_ident and not (res / 'identity.json').exists()
    rl = (res / 'read_list.csv').read_text().splitlines()
    assert len(rl) == 33 and rl[:31] == old_list and rl[-1].startswith('I,T,A1,e142,,route,M1,identity')
    # require_lock_final accepts the amended lock, and still refuses a draft
    got = M.require_lock_final()
    assert got[M.A1_KEY]['id'] == 'a1' and M.lock_id(got) == M._sha256_file(copy)
    assert M.require_lock_final(got)[M.A1_KEY]['id'] == 'a1'
    with pytest.raises(M.LockNotFinal, match='not final'):
        M.require_lock_final(dict(status='draft'))
    # a second a1 is refused
    with pytest.raises(RuntimeError, match='second a1'):
        M.part_amend_a1(log=lambda m: None)
    with pytest.raises(RuntimeError, match='already'):
        M.amended_lock_text(new, M.a1_record('2026-12-22 21:00'), lk['sha256'])
    # an amendment over another lock, an earlier entry changed, or the as-locked text not kept byte for byte: refused
    bad = dict(a, **{M.A1_KEY: dict(a[M.A1_KEY], writing=dict(w, previous_lock_sha256='other'))})
    with pytest.raises(M.LockNotFinal, match='not written over'):
        M.require_lock_final(bad)
    with pytest.raises(M.LockNotFinal, match='sha256'):
        M.require_lock_final(dict(a, budget=33))
    for t in (new.replace('"status": "locked"', '"status":  "locked"'), M.lock_text(dict(lk, **{M.A1_KEY: a[M.A1_KEY]}))
              .replace('\n "status"', '\n  "status"')):
        copy.write_text(t)
        (res / M.LOCK_NAME).write_text(t)
        with pytest.raises(M.LockNotFinal, match='byte for byte'):
            M.require_lock_final()


def test_part_amend_a1_refuses_a_record_or_note_not_ruled_on(tmp_path, monkeypatch):
    lk, text, copy = _amend_setup(tmp_path, monkeypatch, ident_sha='other')
    with pytest.raises(PermissionError, match='not made under the lock before a1'):
        M.part_amend_a1(log=lambda m: None)
    assert copy.read_text() == text and (M.results_dir() / 'identity.json').exists()
    assert not (M.results_dir() / M.IDENTITY_AS_LOCKED).exists()
    lk, text, copy = _amend_setup(tmp_path, monkeypatch)
    monkeypatch.setattr(M, 'A1_NOTE_SHA256', '0' * 64)
    with pytest.raises(RuntimeError, match='not the ruled note'):
        M.part_amend_a1(log=lambda m: None)
    monkeypatch.setattr(M, 'A1_PREVIOUS_LOCK_SHA256', '1' * 64)
    with pytest.raises(RuntimeError, match='not the one a1 was ruled on'):
        M.part_amend_a1(log=lambda m: None)
    assert copy.read_text() == text


def test_run_t_tables_of_record_early_and_late_are_as_before_a1(tmp_path, monkeypatch):
    _planted_e142(monkeypatch, tmp_path, _window_tables())
    rows = {r['window']: r for r in M.planned_rows() if r['arm'] == 'T' and r['wiring'] == 'real'}
    for lock in (_final_lock(), _a1_lock()):
        for w, sha in PINNED_T_TABLES.items():
            rr = M.run_t(rows[w], lock)
            assert rr['arm']['table_sha256'] == sha and rr['arm']['curve']['sha256'] == PINNED_T_CURVE, w
            assert 'simulated' not in rr['arm'] and rr['arm']['dendrites'] != M.ROUTE_DENDRITES


def test_run_t_route_reads_e135s_record_and_checks_both_tables_first(tmp_path, monkeypatch):
    from experiments import E196_input_pulse_windows as E196
    seen, orn, saved, pt, E135 = _planted_e142(monkeypatch, tmp_path, _window_tables())
    # E135's record, in another arrangement than the window tables' record
    e135_rec = pd.DataFrame([[1.0, 4.0], [3.0, 2.0]], index=['DL5', 'VM2'], columns=['2h', 'IaA'])
    order = []
    monkeypatch.setattr(E196, 'imposed_dendrites', lambda window, lock=None, wt=None: order.append(window) or
                        e135_rec.copy())
    e142_table, _, _ = E135.arm_table(E135.Arm('megamat', 'imposed'), _Stage(), e135_rec, ['DL5', 'VM2'])
    tables = {'t': e142_table}
    monkeypatch.setattr(E196, 'e142_saved_table', lambda tag: order.append(tag) or tables['t'].copy())
    route = M.a1_rows()[0]
    with pytest.raises(M.LockNotFinal, match='a1'):
        M.run_t(route, _final_lock())
    assert order == []
    lock = _a1_lock()
    rr = M.run_t(route, lock)
    idt = rr['arm']['identity']
    assert idt['table_differ_from_rank'] == 0 and idt['table_differ_from_e142'] == 0 and rr['arm']['simulated']
    assert idt['table_tol_hz'] == 1e-9 and idt['e142_table'] == 'megamat_a1stage_imposed_real_pn_table.parquet'
    # E142's saved table read before E135's record (E196's order)
    assert order == ['megamat_a1stage_imposed_real', 'record'] and 'build' in seen
    assert rr['differ_from_start'] == dict(on=0, off=0) and rr['arm']['dendrites'] == M.ROUTE_DENDRITES
    assert 'x' in rr['arm']['curve'] and np.array_equal(rr['table'].to_numpy(), e142_table.to_numpy())
    rec_row = next(r for r in M.planned_rows() if r['tag'] == 'T_A1_record_megamat_real')
    rec_rr = M.run_t(rec_row, lock)
    assert rec_rr['arm']['table_sha256'] == PINNED_T_TABLES['record'] != rr['arm']['table_sha256']
    assert rr['arm']['curve']['sha256'] != rec_rr['arm']['curve']['sha256']
    # within 1e-9 Hz of E142's saved table: run
    t2 = e142_table.copy()
    t2.iloc[0, 0] += 5e-10
    tables['t'] = t2
    seen.pop('build')
    assert M.run_t(route, lock)['arm']['identity']['table_differ_from_e142'] == 0 and 'build' in seen
    # an entry 2e-9 Hz off: a verdict, made without a simulation
    t3 = e142_table.copy()
    t3.iloc[0, 0] += 2e-9
    tables['t'] = t3
    seen.pop('build')
    seen.pop('run')
    rr = M.run_t(route, lock)
    assert rr['out'] is None and rr['built'] is None and rr['arm']['simulated'] is False
    assert 'build' not in seen and 'run' not in seen
    assert rr['arm']['identity']['table_differ_from_e142'] == 1
    assert rr['arm']['identity']['table_max_abs_diff_from_e142'] == pytest.approx(2e-9, rel=1e-3)
    assert rr['differ_from_start'] == dict(on=None, off=None)
    # its row: the checks, no response rate and no entries differing; its table and record saved, no run
    from kcq import harness as H
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    monkeypatch.setattr(H, 'model_provenance', lambda **k: dict(inputs=sorted(k)))
    monkeypatch.setattr(E135, 'save_point', lambda *a, **k: pytest.fail('no run to save'))
    out = M.save_read(route, rr, 't-1', lock)
    assert np.isnan(out['rate_on']) and out['differ_on'] is None and out['simulated'] is False
    assert out['table_differ_from_e142'] == 1 and out['lock_sha256'] == M.lock_id(lock)
    d = tmp_path / 'local' / 'read'
    assert (d / 'T_A1_route_megamat_real_pn_table.parquet').exists()
    assert json.loads((d / 'T_A1_route_megamat_real_verdict.json').read_text())['lock_sha256'] == M.lock_id(lock)
    back = M.reads_table().set_index('tag').loc['T_A1_route_megamat_real']
    assert int(back.table_differ_from_e142) == 1 and not bool(back.simulated) and pd.isna(back.differ_on)
    # E135's rank for rank not returned: a verdict too, not an error
    tables['t'] = e142_table
    monkeypatch.setattr(E135, 'arm_table', lambda *a, **k: (e142_table + 1.0, ['DL5', 'VM2'], {}))
    rr = M.run_t(route, lock)
    assert rr['out'] is None and rr['arm']['identity']['table_differ_from_rank'] > 0


def _a1_identity_setup(tmp_path, monkeypatch):
    """Part I as locked made on planted reads (it fails at the boutons, 0.349 against 0.3235, as on 2026-12-22 19:46)
    and kept, as part_amend_a1 keeps it; the lock then amended by a1, with the two route reads' rows at 0 / 0 / 0.
    Returns (the amended lock, the planted rates, the route rows, a writer of the route rows)."""
    from kcq import stage_readings as R
    from experiments import E196_input_pulse_windows as E196
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')
    state = dict(lock=_final_lock())
    monkeypatch.setattr(M, 'require_lock_final', lambda lock_=None: state['lock'])
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    monkeypatch.setattr(R, 'FlyCache', lambda: None)
    resp = pd.DataFrame([[1.0, 0.0]], columns=['2h', 'IaA'])
    cond = lambda: {c: dict(responses=resp.copy(), spike_counts=resp.copy()) for c in ('on', 'off')}
    monkeypatch.setattr(M, 'load_run', lambda tag: _Run(tag, cond(), {}))
    monkeypatch.setattr(R, 'load_step3_run', lambda tag, dirs=None: _Run(tag, cond(), {}))
    kind = lambda tag: ('saved' if tag.startswith('A1_imposed_record') else 'e196' if tag.startswith('A1_imposed')
                        else 'ours')
    rates = {('saved', 'saved'): dict(pn_bouton=0.3235, kc_claw=0.285),
             ('saved', 'ours'): dict(pn_bouton=0.349, kc_claw=0.292),
             ('ours', 'ours'): dict(pn_bouton=0.324, kc_claw=0.2845),
             ('saved', 'e196'): dict(pn_bouton=0.342, kc_claw=0.292)}
    monkeypatch.setattr(E196, 'combined_run', lambda r, e, l: SimpleNamespace(curve=kind(r.tag), window=kind(e.tag)))
    monkeypatch.setattr(M, 'windows_reading', lambda run, w, flies: {
        st: dict(early=rates[(run.curve, run.window)][st], late=rates[(run.curve, run.window)][st] + 0.002,
                 regions_same=True) for st in M.STAGES})
    rows = [dict(tag=r['tag'], differ_on=6132 if r['arm'] == 'T' else 0, differ_off=0, rate_on=0.0947, rate_off=0.207,
                 table_differ_from_rank=0 if r['arm'] == 'T' else np.nan) for r in state['lock']['reads'][:6]]
    pd.DataFrame(rows).to_csv(tmp_path / 'reads_test_t-1.csv', index=False)
    rec = M.part_identity(log=lambda m: None)
    assert rec['ok'] is False and rec['letter'] == 'z' and 'amendment' not in rec
    a1 = _a1_lock()
    state['lock'] = a1
    route = {r['wiring']: dict(tag=r['tag'], differ_on=0, differ_off=0, rate_on=0.0915, rate_off=0.2009,
                               table_differ_from_rank=0, table_differ_from_e142=0, table_max_abs_diff_from_e142=1.4e-14,
                               simulated=True) for r in M.a1_rows()}

    def write_route(**change):
        rs = [dict(v, **change.get(w, {})) for w, v in route.items() if change.get(w) != 'drop']
        pd.DataFrame(rs).to_csv(tmp_path / 'reads_test_t-2.csv', index=False)

    write_route()
    return a1, rates, write_route


def test_part_identity_under_a1_reads_the_route_and_keeps_the_record_as_locked(tmp_path, monkeypatch):
    a1, rates, write_route = _a1_identity_setup(tmp_path, monkeypatch)
    as_locked = (tmp_path / 'identity.json').read_bytes()
    rec = M.part_identity(log=lambda m: None)
    # the record as locked kept byte for byte, Part I made again under a1
    assert (tmp_path / M.IDENTITY_AS_LOCKED).read_bytes() == as_locked
    assert rec['amendment'] == 'a1' and rec['ok'] is True and rec['ok_as_locked'] is False and rec['letter'] is None
    assert rec['lock_sha256'] == M.lock_id(a1) != a1['sha256'] == rec['lock_sha256_as_locked']
    assert M.identity_state(a1) is True and M.a1_marking(rec) == dict(amendment='a1', as_locked=M.A1_AS_LOCKED)
    t = rec['T']['real']
    assert t['ok'] and t['route_ok'] and t['record']['table_rank_identity'] and t['reference'] == M.A1_REFERENCE_WORDS
    assert t['record']['differ'] == dict(on=6132, off=0) and t['route']['differ'] == dict(on=0, off=0)
    assert t['route']['table_differ_from_e142'] == 0 and t['route']['table_tol_hz'] == 1e-9
    assert rec['L']['A1']['real']['returns_saved_run']
    # the as-locked comparison made again, equal to the kept record's
    al = rec['as_locked']
    assert al['ok'] is False and al['letter'] == 'z' and al['if_values_differ']['differ'] == []
    assert al['if_values_differ']['n_compared'] > 20 and al['kept']['file'] == M.IDENTITY_AS_LOCKED
    assert al['T']['M1']['stages']['pn_bouton']['ours'] == 0.349 and not al['T']['M1']['stages']['pn_bouton']['ok']
    # beside: E196's early and late reads through the saved read's curve, and the route run against E196's read
    b = rec['beside']['real']
    assert b['stages']['pn_bouton'] == dict(early=0.342, late=pytest.approx(0.344), regions_same=True)
    assert b['differ_from_saved'] == dict(early=dict(on=0, off=0), late=dict(on=0, off=0))
    assert b['route_differ_from_e196'] == dict(tag='T_A1_route_megamat_real', on=0, off=0)
    # one differing entry of a route run, APL on: (z) under a1
    write_route(M1=dict(differ_on=1))
    rec = M.part_identity(log=lambda m: None)
    assert rec['ok'] is False and rec['letter'] == 'z' and not rec['T']['M1']['ok'] and rec['T']['real']['ok']
    assert M.identity_state(a1) is False
    # a table entry 2e-9 Hz off E142's saved table: a verdict without a run, (z)
    write_route(real=dict(table_differ_from_e142=1, table_max_abs_diff_from_e142=2e-9, simulated=False,
                          differ_on=np.nan, differ_off=np.nan, rate_on=np.nan, rate_off=np.nan))
    rec = M.part_identity(log=lambda m: None)
    assert rec['ok'] is False and rec['T']['real']['route']['differ'] == dict(on=None, off=None)
    assert rec['T']['real']['route']['simulated'] is False
    # an as-locked value made again that differs from the kept record's: Part I waits for a planner
    write_route()
    rates[('saved', 'ours')]['pn_bouton'] = 0.3491
    rec = M.part_identity(log=lambda m: None)
    assert rec['ok'] is None and 'planner' in rec['waits'] and M.identity_state(a1) == M.WAITS
    assert [d['path'] for d in rec['as_locked']['if_values_differ']['differ']] == [
        f'T.{w}.stages.pn_bouton.{k}' for w in ('M1', 'real') for k in ('diff', 'ours')]
    rates[('saved', 'ours')]['pn_bouton'] = 0.349
    # a route read not done: no verdict
    write_route(M1='drop')
    with pytest.raises(RuntimeError, match='not done'):
        M.part_identity(log=lambda m: None)
    assert (tmp_path / M.IDENTITY_AS_LOCKED).read_bytes() == as_locked


def test_under_a1_the_route_reads_run_first_and_only_an_a1_record_opens_the_steps(tmp_path, monkeypatch):
    from experiments import E136_stage_population_fit as F
    import shutil
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = _a1_lock()
    monkeypatch.setattr(M, 'require_lock_final', lambda lock_=None: lock)
    pd.DataFrame(M.listed_reads(lock)).to_csv(tmp_path / 'read_list.csv', index=False)
    ran = []
    monkeypatch.setattr(M, 'run_row', lambda row, lk=None: ran.append(row['tag']) or dict(differ_from_start={}))

    def save(row, rr, lane, lock_=None):
        F._append_row(tmp_path / f'reads_test_{lane}.csv', dict(tag=row['tag']))
        return dict(seconds=1.0, rate_on=0.1, rate_off=0.2)

    monkeypatch.setattr(M, 'save_read', save)
    verdict = {}

    def ident(log=print):
        (tmp_path / 'identity.json').write_text(json.dumps(verdict))
        return dict(verdict)

    monkeypatch.setattr(M, 'part_identity', ident)

    def reset(v):
        for f in tmp_path.glob('reads_test_t-*.csv'):
            f.unlink()
        (tmp_path / 'identity.json').unlink(missing_ok=True)
        shutil.rmtree(tmp_path / 'claims', ignore_errors=True)
        ran.clear()
        verdict.clear()
        verdict.update(v)
        # Part I's six record reads, made as locked
        pd.DataFrame([dict(tag=r['tag']) for r in lock['reads'][:6]]).to_csv(tmp_path / 'reads_test_old.csv',
                                                                            index=False)

    route = [r['tag'] for r in M.a1_rows()]
    a1_ok = dict(ok=True, amendment='a1', lock_sha256=M.lock_id(lock))
    reset(a1_ok)
    assert M.part_read('t-1', max_rss_gb=None, log=lambda m: None, wait_s=0, wait_max_s=1) == 26
    assert ran[:2] == route and set(ran[2:]) == {r['tag'] for r in lock['reads'][6:]} and len(ran) == 26
    reset(a1_ok)
    assert M.part_read('t-1', reverse=True, max_rss_gb=None, log=lambda m: None, wait_s=0, wait_max_s=1) == 26
    assert ran[:2] == route[::-1]
    # the as-locked record, a record under the lock as locked, one that waits, and (z) under a1 open nothing
    for v in (dict(ok=True), dict(ok=True, amendment='a1', lock_sha256=lock['sha256']),
              dict(a1_ok, ok=None, waits='a planner'), dict(a1_ok, ok=False, letter='z')):
        reset(v)
        assert M.part_read('t-1', max_rss_gb=None, log=lambda m: None, wait_s=0, wait_max_s=1) == 2, v
        assert ran == route
    # identity_state: as locked unchanged; under a1 only a1's record made under the amended lock is a verdict
    assert M.identity_state(_final_lock(), dict(ok=True)) is True
    assert M.identity_state(None, dict(ok=False)) is False
    assert M.identity_state(lock, dict(ok=True)) == M.WAITS and M.identity_state(lock, a1_ok) is True


def _a1_ident(lock, ok=True):
    """Part I's record under a1 as part_score reads it: the as-locked comparison and the beside numbers of the rulings'
    table (hemibrain and M1 alike)."""
    st = {'pn_bouton': dict(ours=0.349, theirs=0.3235, own_curve=0.324, tol=0.015),
          'kc_claw': dict(ours=0.292, theirs=0.285, own_curve=0.2845, tol=0.017)}
    T = {w: dict(stages=st, somata=dict(on=dict(ours=0.0947, theirs=0.0915), off=dict(ours=0.207, theirs=0.201)))
         for w in M.WIRINGS}
    beside = {w: dict(stages={'pn_bouton': dict(early=0.342, late=0.344), 'kc_claw': dict(early=0.292, late=0.288)},
                      somata=dict(early=dict(on=0.1001, off=0.2), late=dict(on=0.0994, off=0.2)),
                      differ_from_saved=dict(early=dict(on=7184, off=1), late=dict(on=6901, off=1)))
              for w in M.WIRINGS}
    return dict(lock_sha256=M.lock_id(lock), amendment='a1', ok=ok, ok_as_locked=False, letter=None if ok else 'z',
                T={w: dict(record=dict(differ=dict(on=6132, off=13247)), ok=ok) for w in M.WIRINGS},
                as_locked=dict(ok=False, letter='z', T=T), beside=beside)


def test_part_score_under_a1_marks_the_letter_and_reads_no_route_row(tmp_path, monkeypatch):
    from experiments import E136_stage_population_fit as F
    _score_setup(tmp_path, monkeypatch)
    a1 = _a1_lock()
    monkeypatch.setattr(M, 'require_lock_final', lambda lock_=None: a1)
    # the as-locked record ({'ok': True} here, as written by _score_setup) opens nothing
    with pytest.raises(RuntimeError, match="not Part I's verdict under amendment a1"):
        M.part_score(log=lambda m: None)
    (tmp_path / 'identity.json').write_text(json.dumps(_a1_ident(a1)))
    # the route reads done, with a curve of their own (E135's record's): they enter no arm's reading
    for r in M.a1_rows():
        F._append_row(tmp_path / 'reads_test_t-2.csv', dict(tag=r['tag'], curve_sha256='route', rate_on=0.0915,
                                                            table_differ_from_e142=0, simulated=True))
    rec = M.part_score(log=lambda m: None)
    assert rec['amendment'] == 'a1' and rec['as_locked'] == M.A1_AS_LOCKED and rec['complete']
    oc = rec['outcome']
    assert oc['letter'] == 'a' and oc['letter_text'] == '(a) under amendment a1' == rec['letter_text']
    assert oc['as_locked_words'] == M.A1_AS_LOCKED_WORDS == rec['as_locked_words']
    assert rec['e205_gate'] == 'met under amendment a1' and rec['e205_gate_as_locked'] == 'not met'
    assert rec['lock_file_sha256'] == M.lock_id(a1) and rec['n_listed'] == 32 == rec['n_done']
    assert set(rec['keys']) == set(M.STEP1_KEYS) | set(M.STEP2_KEYS)
    assert all(v['equal'] for v in rec['curves']['within'].values())
    assert not any('route' in str(t) for v in rec['curves']['within'].values() for p in v['per_wiring'].values()
                   for t in p['sha256'].values())
    assert json.loads((tmp_path / 'classes.json').read_text())['e205_gate'] == 'met under amendment a1'
    # placement.csv: the arms' rows as before, and the as-locked rows of the rulings' numbers table
    pl = pd.read_csv(tmp_path / 'placement.csv')
    al = pl[pl.key == 'as_locked']
    assert len(pl) == 6 * 2 * 4 + 2 * 4 and len(al) == 8 and set(al.measure) == {'pn_bouton', 'kc_claw', 'kc_soma',
                                                                                    'differ_on'}
    b = al[(al.wiring == 'M1') & (al.measure == 'pn_bouton')].iloc[0]
    assert (b.e196_record, b.e196_early, b.e196_late, b.arm_T_record, b.arm_T_record_own_curve, b.tolerance) == (
        0.3235, 0.342, 0.344, 0.349, 0.324, 0.015)
    dn = al[(al.wiring == 'real') & (al.measure == 'differ_on')].iloc[0]
    assert (dn.e196_record, dn.e196_early, dn.e196_late, dn.arm_T_record) == (0, 7184, 6901, 6132)
    assert al.note.str.startswith(M.A1_AS_LOCKED_WORDS).all() and len(rec['placement']) == len(pl)
    # a route read not done: E205's gate is pending
    pd.DataFrame([dict(tag=M.a1_rows()[0]['tag'], curve_sha256='route')]).to_csv(tmp_path / 'reads_test_t-2.csv',
                                                                                 index=False)
    rec = M.part_score(log=lambda m: None)
    assert not rec['complete'] and rec['e205_gate'] == 'pending' and rec['e205_gate_as_locked'] == 'not met'
    # Part I failed under a1: (z) under a1, nothing scored, the gate not met
    (tmp_path / 'identity.json').write_text(json.dumps(_a1_ident(a1, ok=False)))
    rec = M.part_score(log=lambda m: None)
    assert rec['outcome']['letter'] == 'z' and rec['letter_text'] == '(z) under amendment a1'
    assert rec['classes'] == {} and rec['e205_gate'] == 'not met' and rec['complete']


def test_outcome_under_a1_carries_the_marking_and_e205s_gate():
    c = lambda cls: dict(cls=cls, letter=M.LETTER_OF_CLASS[cls])
    mk = M.a1_marking(dict(amendment='a1', ok_as_locked=False))
    assert mk == dict(amendment='a1', as_locked=M.A1_AS_LOCKED) and M.a1_marking(dict(ok=True)) is None
    cls = dict(T_A1=c('part'), L_A1=c('boutons_alone'))
    o, plain = M.outcome(True, False, cls, marking=mk), M.outcome(True, False, cls)
    assert o['letter'] == 'b' and o['letter_text'] == '(b) under amendment a1' and o['as_locked'] == M.A1_AS_LOCKED
    assert o['as_locked_words'] == "as locked, Part I failed on arm T's record read and the entry ended at (z)"
    assert o['e205_gate'] == 'met under amendment a1' and o['e205_gate_as_locked'] == 'not met'
    # the letter's rule is the lock's: the outcome without the marking is as before
    extra = ('amendment', 'as_locked', 'as_locked_words', 'letter_text', 'e205_gate', 'e205_gate_as_locked')
    assert {k: v for k, v in o.items() if k not in extra} == {k: v for k, v in plain.items() if k != 'e205_gate'}
    assert plain['e205_gate'] == 'met' and not set(extra[:4]) & set(plain)
    o = M.outcome(True, False, dict(T_A1=c('makes'), L_A1=c('not_carry')), marking=mk)
    assert o['letter'] is None and o['letter_text'] == 'no letter, a near-tie, under amendment a1'
    assert o['e205_gate'] == 'met under amendment a1'
    o = M.outcome(True, False, dict(T_A1=c('not_carry'), L_A1=c('not_carry')), marking=mk)
    assert o['letter_text'] == '(c) under amendment a1' and o['e205_gate'] == 'not met'
    o = M.outcome(False, False, {}, marking=mk)
    assert o['letter_text'] == '(z) under amendment a1' and o['e205_gate'] == 'not met'
    o = M.outcome(True, False, dict(T_A1=c('makes'), L_A1=c('makes')), complete=False, marking=mk)
    assert o['e205_gate'] == 'pending' and o['e205_gate_as_locked'] == 'not met'
    # the three strings of E205's gate under a1
    assert M.e205_gate('a', True, amended=True) == M.e205_gate(None, True, amended=True) == 'met under amendment a1'
    assert M.e205_gate('z', True, amended=True) == M.e205_gate('c', True, amended=True) == 'not met'
    assert M.e205_gate('b', False, amended=True) == 'pending' and M.e205_gate('b', True) == 'met'


def test_rulings_keep_the_22_and_hold_part_I_rulings():
    p = M.RULINGS_COPY
    text = p.read_text()
    r = json.loads(text)
    assert len(r['rulings']) == 22 and M.read_rulings()['rulings'] == r['rulings']
    if 'part_I_rulings' not in r:
        pytest.skip('part_I_rulings not yet written')
    # the 22 byte for byte: the file without part_I_rulings is a prefix of it, but for its closing brace
    head = json.dumps({k: v for k, v in r.items() if k != 'part_I_rulings'}, indent=1, ensure_ascii=False) + '\n'
    assert text.startswith(head.rstrip()[:-1].rstrip()) and list(r)[-1] == 'part_I_rulings'
    pr = r['part_I_rulings']
    assert [x['id'] for x in pr['rulings']] == [f'P{i}' for i in range(1, 10)]
    assert all(x['ruling'].startswith(f'**P{i}. ') for i, x in enumerate(pr['rulings'], 1))
    assert pr['source'].startswith(M.A1_NOTE) and pr['note_sha256'] == M.A1_NOTE_SHA256
    assert pr['provenance'] == M.A1_PROVENANCE
    coded = {x['id']: x['code'] for x in pr['rulings'] if x.get('code')}
    assert set(coded) == {'P3', 'P7', 'P8'} and all(M._is_ancestor(c) for c in coded.values())


# ---------------------------------------------------------------------------
# the write-up's tables and the archive's parameters (saved results and runs only; no simulation)

_FINDEX = dict(pn_bouton=dict(index=1.256, lo=1.168, hi=1.380), kc_claw=dict(index=1.397, lo=1.278, hi=1.517))


def _score_rows():
    """score.csv's rows for arm T and arm L at A1 on both wirings: T past a third at both stages, inside the flies'
    interval at the boutons on M1; L a third at the boutons, and at the claws on M1 only."""
    kept = dict(T_A1=dict(pn_bouton=(0.75, 0.70), kc_claw=(0.80, 0.81)),
                L_A1=dict(pn_bouton=(0.82, 0.81), kc_claw=(0.86, 0.83)))
    rows = []
    for k, by in kept.items():
        for st, ks in by.items():
            for w, v in zip(M.WIRINGS, ks):
                rows.append(dict(key=k, route=M.ROUTE_WORDS[M.ARM_ROUTE[k]], wiring=w, stage=st, kept=v,
                                 index=1.3 if k == 'T_A1' else 0.97, status='read', early=0.4, late=0.4 * v,
                                 regions_same=True, record=0.32))
    return pd.DataFrame(rows)


def test_third_edge_and_kept_table():
    assert M.third_edge('pn_bouton') == pytest.approx(0.8928, abs=1e-4)
    assert M.third_edge('kc_claw') == pytest.approx(0.8350, abs=1e-4)
    e196 = pd.DataFrame(dict(base=['A1', 'A1_imposed'], imposed=[False, True], wiring=['real', 'real'],
                             stage=['pn_bouton', 'pn_bouton'], early=[0.33, 0.34], late=[0.316, 0.344],
                             kept=[0.95, 1.007], index=[1.215, 1.055]))
    k = M.kept_table(_score_rows(), e196, findex=_FINDEX, classes=dict(T_A1=dict(cls='part'), L_A1=dict(cls='none')))
    assert len(k) == 8 + 2 and set(k.source) == {M.EXPERIMENT, M.E196_RESULTS}
    t = k[(k.key == 'T_A1') & (k.stage == 'pn_bouton')].set_index('wiring')
    gap = 1 - M.DOWNSTREAM['pn_bouton']['late_over_early']
    assert t.loc['real', 'share'] == pytest.approx(0.25 / gap) and t.loc['real', 'third']
    assert t.loc['real', 'margin'] == pytest.approx(M.third_edge('pn_bouton') - 0.75)
    assert not t.loc['real', 'inside'] and t.loc['M1', 'inside'] and t.loc['M1', 'class'] == 'part'
    assert t.loc['real', 'index_inside'] and t.loc['real', 'index_over_1']
    c = k[(k.key == 'L_A1') & (k.stage == 'kc_claw')].set_index('wiring')
    assert not c.loc['real', 'third'] and c.loc['real', 'margin'] < 0 and c.loc['M1', 'third']
    assert not c.loc['real', 'index_over_1'] and c.loc['real', 'words'] == M.KEY_WORDS['L_A1']
    e = k[k.source == M.E196_RESULTS].set_index('key')
    assert set(e.index) == {'E196_A1', 'E196_A1_imposed'} and pd.isna(e.loc['E196_A1', 'class'])
    assert e.loc['E196_A1', 'route'] == M.E196_ROUTE_WORDS['A1'] and not e.loc['E196_A1', 'third']
    assert e.loc['E196_A1_imposed', 'share'] < 0
    # without E196's rows or the flies' index the table still reads
    k2 = M.kept_table(_score_rows())
    assert len(k2) == 8 and 'flies_index' not in k2.columns and 'class' not in k2.columns


def test_errors_table_counts_cells_beyond_the_spread():
    rows = []
    for half, ch in (('fit', -0.02), ('held', 0.03), ('all', 0.005)):
        for w in M.WIRINGS:
            for st in M.STAGES:
                rows.append(dict(key='T_A1', window='late', half=half, wiring=w, stage=st, record=1.0,
                                 read=1.0 + ch, change=ch))
    e = M.errors_table(pd.DataFrame(rows)).set_index('stage')
    b, c = e.loc['pn_bouton'], e.loc['kc_claw']
    assert b.n_cells == 4 and b.n_nearer == 2 and b.n_further == 2 and b.spread == M.SPREADS['pn_bouton']
    assert c.n_nearer == 2 and c.n_further == 2
    assert b.change_min == pytest.approx(-0.02) and b.change_max == pytest.approx(0.03)
    assert b.change_all_real == pytest.approx(0.005) and b.read_all_M1 == pytest.approx(1.005)


def _planted_reads():
    rl = pd.DataFrame(M.planned_rows())
    reads = rl[['tag']].assign(rate_on=np.where(rl.window == 'record', 0.0915, 0.11), rate_off=0.2, differ_on=0,
                               differ_off=0, queue_commit='q', pyolfsysm_commit='p', host='h', lane='h-1', time='t')
    return rl, reads


def test_realism_table_reads_the_rates_and_counts():
    rl, reads = _planted_reads()
    r = M.realism_table(reads.iloc[:-1], rl, counts=lambda t: dict(on=7, off=11))
    assert len(r) == len(rl) - 1 and list(r.tag) == list(rl.sort_values('order').tag)[:len(r)]
    rec = r[r.window == 'record'].iloc[0]
    assert rec.rate_on == pytest.approx(M.FLIES_RATE) and rec.rate_on_minus_flies == pytest.approx(0.0)
    assert rec.ratio == pytest.approx(0.2 / 0.0915) and rec.max_count_on == 7 and rec.max_count_off == 11
    assert set(r.key) <= {'T_A1', 'L_A1', 'L_F', 'scaling_A1', 'subtraction_A1', 'dose_A1'}


def _saved_run(rd, row, line=None, inhadd=1017.3):
    """A saved read as save_read leaves it: <tag>_run.json with its arm's record, both conditions' spike counts and
    the ORN input."""
    tag, arm = row['tag'], row['arm']
    p = dict(fixed_thr=41.9, wAPLKC_scale=0.83, wKCAPL_scale=4.8e-4, wAPLPN_scale=0.058, wPNAPL_scale=6e-3,
             wKCKC_scale=85.6)
    stage = dict(pn_inhsc=598.85, pn_inhadd=inhadd, ln_inhsc=500.0, ln_inhadd=200.0, pn_tanhsc=5.3395)
    ar = dict(arm=arm, window=row['window'], units='noise', table_sha256=f'tab_{tag}', record_sha256='rec',
              curve=dict(sha256='curve'), clip=dict(n_clipped=2), past_ends=dict(below=1, above=0))
    if arm == 'T':
        ar.update(dendrites=f"window_table('{row['window']}')", dendrites_sha256='den', port_identity=dict(params=stage),
                  pn_inhadd=inhadd, pn_inhsc=598.85)
    else:
        ar.update(line=line, a=0.8329 if line != 'neutral' else 1.0, b=0.4956 if line != 'neutral' else 0.0,
                  stage=dict(port=dict(params=stage)))
    info = dict(model=row['base'], reading='read', experiment=M.EXPERIMENT, tag=tag, arm=arm, part=row['part'],
                line=line, wiring=row['wiring'], panel='megamat', window=row['window'], route=row['route'], params=p,
                params_off=dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0), start_run=f"{row['base']}_start",
                host='h', lane='h-1', time='t', hold='none', arm_record=ar, lock_sha256='lock')
    (rd / f'{tag}_run.json').write_text(json.dumps(info))
    for c, n in (('on', 7), ('acute_off', 11)):
        pd.DataFrame(np.arange(6).reshape(3, 2) % n * (n // 7), columns=['2h', 'IaA']).to_parquet(
            rd / f'{tag}_{c}_spike_counts.parquet')
    pd.DataFrame(np.ones((2, 2)), index=['DL5', 'VA2'], columns=['2h', 'IaA']).to_parquet(rd / f'{tag}_orn.parquet')


def test_variant_rows_one_per_saved_read(tmp_path):
    rd = tmp_path / 'read'
    rd.mkdir()
    rl, reads = _planted_reads()
    keep = ['T_A1_record_megamat_real', 'T_A1_early_megamat_real', 'L_A1_late_megamat_M1', 'L_F_record_megamat_real']
    rl = rl[rl.tag.isin(keep)]
    for _, row in rl.iterrows():
        _saved_run(rd, row, line=row['line'] if isinstance(row['line'], str) else None)
    kw = dict(A1=dict(pn_inhadd=1017.3, pn_inhsc=598.85), F={})
    v = M.variant_rows(rd, reads, rl, kw).set_index('tag')
    assert len(v) == 4 and set(v.variant) == set(v.index)
    t = v.loc['T_A1_early_megamat_real']
    assert t.arm == 'T' and t.route == 'e142' and t.window == 'early' and t.kind == 'read' and t.step == '1'
    assert t.fixed_thr == 41.9 and t.off_wAPLKC_scale == 0.0 and t.pn_inhadd == 1017.3 and t.ln_inhsc == 500.0
    assert t.record_tag == 'T_A1_record_megamat_real' and t.dendrites == "window_table('early')"
    assert "early window's dendrite table" in t.input and "E142's saved run" in t.input
    assert t.max_count_on == 5 and t.max_count_off == 5 and t.clip_n_clipped == 2 and t.curve_sha256 == 'curve'
    assert pd.isna(t.line_a) and t.route_words == M.ROUTE_WORDS['e142'] and t.queue_commit == 'q'
    ll = v.loc['L_A1_late_megamat_M1']
    assert ll.line == 'line' and ll.line_a == 0.8329 and ll.line_b == 0.4956 and 'a 0.8329, b 0.4956' in ll.input
    assert ll.record_tag == 'L_A1_record_megamat_M1' and "arm L" in ll.kind_words
    f = v.loc['L_F_record_megamat_real']
    assert f.base == 'F' and f.line == 'neutral' and 'the neutral line (a 1, b 0)' in f.input and f.kind == 'identity'
    # a stage whose normalization is not its base's is refused
    _saved_run(rd, rl.set_index('tag').loc['T_A1_record_megamat_real'].to_dict() | dict(tag='T_A1_record_megamat_real'),
               inhadd=31.4)
    with pytest.raises(ValueError, match='pn_inhadd'):
        M.variant_rows(rd, reads, rl, kw)
    # a saved run with no row in the reads or the list is refused
    _saved_run(rd, rl.set_index('tag').loc['T_A1_record_megamat_real'].to_dict() | dict(tag='T_A1_record_megamat_real'))
    _saved_run(rd, dict(tag='T_A1_late_megamat_M1', arm='T', base='A1', part='1', wiring='M1', window='late',
                        route='e142'))
    with pytest.raises(ValueError, match='no row'):
        M.variant_rows(rd, reads, rl, kw)


def test_part_writeup_and_part_variants(tmp_path, monkeypatch):
    res, loc, e196, e179 = (tmp_path / d for d in ('res', 'local', 'e196', 'e179'))
    for d in (res, loc / 'read', e196, e179):
        d.mkdir(parents=True)
    monkeypatch.setitem(M.DIRS, 'results', res)
    monkeypatch.setitem(M.DIRS, 'local', loc)
    monkeypatch.setitem(M.DIRS, M.E196_RESULTS, e196)
    monkeypatch.setitem(M.DIRS, M.E179_RESULTS, e179)
    monkeypatch.setitem(M.DIRS, 'windows', tmp_path / 'window_tables.csv')
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x', queue_dirty=False))
    rl, reads = _planted_reads()
    rl = rl[rl.arm.isin(['T', 'L'])]
    reads = reads[reads.tag.isin(rl.tag)]
    for _, row in rl.iterrows():
        _saved_run(loc / 'read', row, line=row['line'] if isinstance(row['line'], str) else None)
    rl.to_csv(res / 'read_list.csv', index=False)
    reads.to_csv(res / 'reads_h_h-1.csv', index=False)
    _score_rows().to_csv(res / 'score.csv', index=False)
    pd.DataFrame(dict(base=['A1'], imposed=[False], wiring=['real'], stage=['pn_bouton'], early=[0.33],
                      late=[0.316], kept=[0.95], index=[1.215])).to_csv(e196 / 'step2.csv', index=False)
    (e179 / 'flies_index.json').write_text(json.dumps(dict(stages={s: dict(v) for s, v in _FINDEX.items()})))
    pd.DataFrame([dict(key='T_A1', window='late', half=h, wiring=w, stage=st, record=1.0, read=0.98, change=-0.02)
                  for h in ('all', 'fit', 'held') for w in M.WIRINGS for st in M.STAGES]).to_csv(
        res / 'window_errors.csv', index=False)
    cl = dict(complete=False, classes=dict(T_A1=dict(cls='part'), L_A1=dict(cls='boutons_alone')))
    M._write_json(res / 'classes.json', cl)
    with pytest.raises(RuntimeError, match='not complete'):
        M.part_writeup(log=lambda m: None)
    cl.update(complete=True, outcome=dict(letter='b', beside=['d']), letter_text='(b) under amendment a1',
              as_locked_words=M.A1_AS_LOCKED_WORDS, e205_gate='met under amendment a1', e205_gate_as_locked='not met',
              lock_file_sha256='file')
    M._write_json(res / 'classes.json', cl)
    M._write_json(res / 'identity.json', dict(ok=True, ok_as_locked=False, amendment='a1',
                                              as_locked=dict(T=dict(real=dict(stages=dict(pn_bouton=dict(ours=0.349))))),
                                              T=dict(real=dict(route=dict(differ=dict(on=0, off=0))))))
    rec = M.part_writeup(log=lambda m: None)
    for f in ('writeup_kept.csv', 'writeup_realism.csv', 'writeup_errors.csv', 'writeup.json'):
        assert (res / f).exists()
    assert rec['letter']['letter_text'] == '(b) under amendment a1' and rec['letter']['e205_gate_as_locked'] == 'not met'
    assert rec['arms']['T_A1']['stages']['pn_bouton']['kept'] == [0.70, 0.75]
    assert rec['arms']['T_A1']['cls'] == 'part' and rec['arms']['E196_A1']['source'] == M.E196_RESULTS
    assert rec['e196_base_reads_kept'] == [0.95, 0.95] and rec['lock_sha256'] == 'file'
    assert rec['somata_rate_on']['T_A1']['record'] == [M.FLIES_RATE, M.FLIES_RATE]
    assert rec['window_errors']['T_A1']['late']['pn_bouton']['nearer'] == 4
    assert rec['part_i']['as_locked']['real']['pn_bouton']['ours'] == 0.349 and rec['commits']['queue_dirty'] is False
    # the archive's parameters: no simulation, the bases' kwargs by name (E196's base_kwargs, planted)
    E196 = M._E196()
    monkeypatch.setattr(E196, 'base_kwargs', lambda b, w=None: dict(A1=dict(pn_inhadd=1017.3, pn_inhsc=598.85),
                                                                    F={})[b])
    M._write_json(res / M.LOCK_NAME, dict(status='locked', sha256='s', draft_sha256='d', amendment_a1=dict(id='a1')))
    M._write_json(res / M.IDENTITY_AS_LOCKED, dict(ok=False, host='h', time='19:46', lock_sha256='s'))
    pd.DataFrame(dict(fly=['a'])).to_csv(tmp_path / 'window_tables.csv', index=False)
    df = M.part_variants(log=lambda m: None)
    assert len(pd.read_csv(res / 'variants.csv')) == len(df) == len(rl)
    prov = json.loads((res / 'provenance.json').read_text())
    assert prov['bases'] == dict(A1=dict(pn_inhadd=1017.3, pn_inhsc=598.85), F={})
    assert prov['lock']['sha256'] == 's' and prov['lock']['amendment_a1'] == dict(id='a1') and prov['reads']['n'] == 18
    assert prov['lock']['file_sha256'] == M._sha256_file(res / M.LOCK_NAME)
    assert prov['parts'][M.IDENTITY_AS_LOCKED]['time'] == '19:46' and 'writeup.json' in prov['parts']
    assert prov['window_tables']['sha256'] == M._sha256_file(tmp_path / 'window_tables.csv')
    assert prov['rulings'] == ['notes/E204_rulings.md', M.A1_NOTE]
