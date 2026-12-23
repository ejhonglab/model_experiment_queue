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
    for fn in (lambda: M.part_read('hal-1', log=lambda m: None), M.part_plan, M.part_identity, M.part_score):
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

    def save(row, rr, lane):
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
    rec = json.loads(p.read_text())
    assert rec['status'] in ('draft', 'locked') and rec['sha256'] == M.lock_sha(rec)
    assert len(rec['reads']) <= M.READ_CAP
    if rec['status'] == 'draft':
        assert all(x['status'] == 'proposed' for x in rec['open_points'])
        with pytest.raises(M.LockNotFinal):
            M.require_lock_final(rec)
    else:
        assert all(x['status'] == 'ruled' for x in rec['open_points'])
        assert all(x['status'] == 'ruled' for x in rec['disagreements'])
        assert M.require_lock_final(rec)['status'] == 'locked'
