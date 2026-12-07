"""Tests of experiments/E168_mixture_dilution_rise.py on planted values (no simulation; no saved run is read; no shared
data)."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from data_prep import stage_population_data as D
from experiments import E168_mixture_dilution_rise as M

W8 = list(M.WIRINGS)


def _panel_table(rng, n_units, rates, panel='kmix', amp=10.0):
    """Units x the panel's stimuli: `amp` where a unit responds (independently, at each stimulus's rate), 0 else."""
    odors = list(D.panel_odors(panel))
    r = np.array([rng.random(n_units) < rates.get(o, 0.05) for o in odors]).T.astype(float)
    return pd.DataFrame(amp * r, columns=odors)


def _exact_table(n_units, counts, panel='kmix'):
    """Units x stimuli with exactly counts[stimulus] responders (the first ones), 10 where they respond."""
    odors = list(D.panel_odors(panel))
    X = np.zeros((n_units, len(odors)))
    for j, o in enumerate(odors):
        X[:counts.get(o, 0), j] = 10.0
    return pd.DataFrame(X, columns=odors)


# ---------------------------------------------------------------------------
# the entry's planted-value tests

def test_rate_doubling_reads_two():
    """A planted population whose response rate doubles from -2 to 0 reads 2 (and -1 over -2 its own ratio)."""
    counts = {'kmix-2': 100, 'kmix-1': 150, 'kmix0': 200, 'EtOH': 50, 'IAol': 50, 'IaA': 50, 'ea': 50, 'eb': 50}
    v = _exact_table(2000, counts)
    r = (v > 5.0).astype(float)
    row = M.rise_row(v, r, 'kmix')
    assert row['rate_0_over_m2'] == pytest.approx(2.0, abs=1e-12)
    assert row['rate_m1_over_m2'] == pytest.approx(1.5, abs=1e-12)
    assert row['rate_m2'] == pytest.approx(0.05) and row['rate_0'] == pytest.approx(0.1)
    assert row['n_resp_m2'] == 100 and not row['silent'] and row['n_units'] == 2000
    # the mean response doubles too (every responder at 10)
    assert row['mean_0_over_m2'] == pytest.approx(2.0, abs=1e-12)


def test_rate_doubling_random_population():
    rng = np.random.default_rng(0)
    v = _panel_table(rng, 200000, {'cmix-2': 0.02, 'cmix-1': 0.03, 'cmix0': 0.04}, panel='cmix')
    row = M.rise_row(v, (v > 5).astype(float), 'cmix')
    assert row['rate_0_over_m2'] == pytest.approx(2.0, rel=0.05)


def test_planted_steeper_setting_steepens_and_its_copy_does_not():
    rng = np.random.default_rng(1)
    base = pd.Series(2.0 * np.exp(0.1 * rng.standard_normal(8)), index=W8)
    steeper = base * np.exp(0.3 + 0.05 * rng.standard_normal(8))
    ch = M.paired_change(steeper, base)
    assert ch['n'] == 8 and ch['n_pos'] == 8 and ch['mean'] > 2 * ch['se']
    assert M.move_name(ch) == M.STEEPENS
    copy = M.paired_change(base.copy(), base)
    assert copy['mean'] == 0.0 and M.move_name(copy) == M.NO_MOVE
    flatter = base * np.exp(-0.3 + 0.05 * rng.standard_normal(8))
    assert M.move_name(M.paired_change(flatter, base)) == M.FLATTENS


def test_steepens_needs_seven_of_eight_and_two_standard_errors():
    base = pd.Series(2.0, index=W8)
    # six up a lot and two down a little: mean positive beyond 2 se? sign on only six of eight -> does not move it
    ups = np.array([0.5] * 6 + [-0.01] * 2)
    ch = M.paired_change(base * np.exp(ups), base)
    assert ch['n_pos'] == 6 and M.move_name(ch) == M.NO_MOVE
    # seven up, one down: steepens if beyond 2 se
    ups = np.array([0.5] * 7 + [-0.01])
    ch = M.paired_change(base * np.exp(ups), base)
    assert ch['n_pos'] == 7 and M.move_name(ch) == M.STEEPENS
    # all up but noisy beyond 2 se fails
    ups = np.array([0.01, 2.0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01])
    ch = M.paired_change(base * np.exp(ups), base)
    assert ch['mean'] < 2 * ch['se'] and M.move_name(ch) == M.NO_MOVE


def test_few_responders_at_m2_read_silent():
    """A wiring with fewer than ten responders at -2 reads "silent at -2"."""
    counts = {'kmix-2': 9, 'kmix-1': 40, 'kmix0': 80}
    v = _exact_table(1500, counts)
    row = M.rise_row(v, (v > 5).astype(float), 'kmix')
    assert row['silent'] and row['n_resp_m2'] == 9
    v10 = _exact_table(1500, dict(counts, **{'kmix-2': 10}))
    assert not M.rise_row(v10, (v10 > 5).astype(float), 'kmix')['silent']
    # zero responders: no rise (NaN) and silent
    v0 = _exact_table(1500, dict(counts, **{'kmix-2': 0}))
    r0 = M.rise_row(v0, (v0 > 5).astype(float), 'kmix')
    assert r0['silent'] and np.isnan(r0['rate_0_over_m2'])


def test_silent_wirings_count_above_every_fly_and_as_steeper():
    rng = dict(lowest=1.3, highest=3.3, highest_allowance=8.0)
    rises = pd.Series([2.0] * 4 + [100.0] * 0 + [1.0, 1.0, 1.0, 1.0], index=W8)
    silent = pd.Series([False] * 4 + [True] * 4, index=W8)
    nm = M.reading_name(rises, silent, rng)
    assert nm['n_silent'] == 4 and nm['n_above_highest'] == 4 and nm['n_above_allowance'] == 4
    assert nm['n_below_lowest'] == 0 and nm['label'] == M.INSIDE
    silent = pd.Series([False] * 2 + [True] * 6, index=W8)
    nm = M.reading_name(rises, silent, rng)
    assert nm['label'] == M.STEEPER_FLIES and nm['steeper_measured'] and nm['steeper_flies']
    # in a change: a setting silent where its base is not is a positive sign, left out of the mean
    base = pd.Series(2.0, index=W8)
    s = pd.Series([2.4] * 8, index=W8)
    sil = pd.Series([True] + [False] * 7, index=W8)
    ch = M.paired_change(s, base, sil, None)
    assert ch['n'] == 7 and ch['n_pos'] == 8 and ch['n_setting_silent'] == 1
    assert ch['changes']['real'] is None and ch['mean'] == pytest.approx(np.log(1.2))
    # the base silent: a negative sign
    ch = M.paired_change(s, base, None, sil)
    assert ch['n_pos'] == 7 and ch['n_neg'] == 1 and ch['n_base_silent'] == 1


def test_reading_names():
    rng = dict(lowest=1.3, highest=3.3, highest_allowance=8.0)
    no = pd.Series(False, index=W8)
    mk = lambda vals: pd.Series(vals, index=W8, dtype=float)
    assert M.reading_name(mk([2.0] * 8), no, rng)['label'] == M.INSIDE
    assert M.reading_name(mk([1.0] * 6 + [2.0] * 2), no, rng)['label'] == M.FLATTER
    assert M.reading_name(mk([1.0] * 5 + [2.0] * 3), no, rng)['label'] == M.INSIDE
    assert M.reading_name(mk([4.0] * 6 + [2.0] * 2), no, rng)['label'] == M.STEEPER_MEASURED
    assert M.reading_name(mk([9.0] * 6 + [2.0] * 2), no, rng)['label'] == M.STEEPER_FLIES
    # strict: at the lowest fly's rise is not below it
    assert M.reading_name(mk([1.3] * 8), no, rng)['label'] == M.INSIDE
    # no allowance: never steeper than the flies
    nm = M.reading_name(mk([9.0] * 8), no, dict(rng, highest_allowance=np.nan))
    assert nm['label'] == M.STEEPER_MEASURED and not nm['steeper_flies']
    # four wirings: three of four; one wiring: no name
    four = pd.Series([4.0, 4.0, 4.0, 2.0], index=W8[:4])
    assert M.reading_name(four, pd.Series(False, index=W8[:4]), rng)['label'] == M.STEEPER_MEASURED
    one = pd.Series([9.0], index=['real'])
    assert M.reading_name(one, pd.Series(False, index=['real']), rng)['label'] == M.NO_NAME
    assert M.near_tie(M.INSIDE, M.FLATTER) and not M.near_tie(M.INSIDE, M.INSIDE)


def test_need_of():
    assert [M.need_of(n) for n in (4, 5, 6, 7, 8)] == [3, 4, 5, 6, 6]
    assert M.need_of(8, M.MOVE_SHARE) == 7 and M.need_of(4, M.MOVE_SHARE) == 4


def test_outcome_letters():
    S, N, F = M.STEEPENS, M.NO_MOVE, M.FLATTENS
    assert M.outcome({'kmix': S, 'cmix': S}, {'kmix': False, 'cmix': True})['letter'] == 'a'
    assert M.outcome({'kmix': S, 'cmix': S}, {'kmix': False, 'cmix': False})['letter'] == 'b'
    assert M.outcome({'kmix': S, 'cmix': N}, {'kmix': True, 'cmix': False})['letter'] == 'd'
    assert M.outcome({'kmix': F, 'cmix': S}, {})['letter'] == 'd'
    assert M.outcome({'kmix': N, 'cmix': F}, {'kmix': True})['letter'] == 'c'
    assert M.outcome({'kmix': S, 'cmix': S}, {'kmix': True}, identities_passed=False)['letter'] == 'z'
    assert list(M.OUTCOME_ORDER) == ['z', 'd', 'a', 'b', 'c'] and set(M.CHANCES) == set(M.OUTCOMES)


def test_one_direction():
    assert M.one_direction([0.0, 0.1, 0.2, 0.25, 0.3]) == 'rises'
    assert M.one_direction([0.0, -0.1, -0.2]) == 'falls'
    assert M.one_direction([0.0, 0.1, 0.05]) == 'not one direction'


def test_allowance_and_range():
    summ = pd.DataFrame([
        dict(fly='a', panel='kmix', units='noise', kind='component', n_blocks=2, rate_block1_over_block0=x,
             mean_block1_over_block0=x + 0.1) for x in (0.4, 0.5, 0.6, 0.7, 0.9)] + [
        dict(fly='b', panel='kmix', units='noise', kind='component', n_blocks=1, rate_block1_over_block0=np.nan,
             mean_block1_over_block0=np.nan) for _ in range(5)] + [
        dict(fly='a', panel='kmix', units='noise', kind='mixture', n_blocks=1, rate_block1_over_block0=np.nan,
             mean_block1_over_block0=np.nan)])
    fall = M.component_fall(summ)
    fa = fall.set_index('fly')
    assert fa.loc['a', 'fall_rate'] == pytest.approx(0.6) and fa.loc['a', 'n_two_blocks'] == 5
    assert np.isnan(fa.loc['b', 'fall_rate'])
    flies = pd.DataFrame([dict(panel='kmix', reading='record', units='noise', fly='a', rate_0_over_m2=1.8,
                               mean_0_over_m2=1.4),
                          dict(panel='kmix', reading='record', units='noise', fly='b', rate_0_over_m2=3.0,
                               mean_0_over_m2=2.0)])
    x = M.with_allowance(flies, fall).set_index('fly')
    assert x.loc['a', 'allowance'] == pytest.approx(3.0) and np.isnan(x.loc['b', 'allowance'])
    assert x.loc['a', 'allowance_mean'] == pytest.approx(1.4 / 0.7)
    rg = M.flies_range(x.reset_index(), 'kmix')
    assert rg['lowest'] == 1.8 and rg['highest'] == 3.0 and rg['highest_allowance'] == pytest.approx(3.0)
    assert rg['n_allowance'] == 1 and rg['allowance_flies'] == ['a']


def test_raw_reading_and_stage_sums_on_a_planted_run():
    odors = list(D.panel_odors('kmix')) + list(D.panel_odors('cmix'))
    n = 1000
    counts = np.zeros((n, len(odors)))
    for j, o in enumerate(odors):
        k = {'kmix-2': 50, 'kmix-1': 75, 'kmix0': 100}.get(o, 20)
        counts[:k, j] = 3.0
        counts[k:k + 30, j] = 1.0       # below two spikes
    sc = pd.DataFrame(counts, columns=odors)
    orn = pd.DataFrame(np.tile(np.arange(1, len(odors) + 1, dtype=float), (5, 1)), columns=odors,
                       index=[f'g{i}' for i in range(5)])
    run = SimpleNamespace(input_panel='mixtures', conditions={'on': {'spike_counts': sc, 'responses': (sc >= 2) * 1.0}},
                          orn=orn, stages=lambda: ('orn', 'kc_soma'), tag='planted')
    v, r = M.read_model(run, 'kmix', M.RAW, 0)
    assert list(v.columns) == list(D.panel_odors('kmix'))
    row = M.rise_row(v, r, 'kmix')
    assert row['rate_0_over_m2'] == pytest.approx(2.0) and row['n_resp_m2'] == 50
    assert M.overall_rate(run) == pytest.approx(float((sc >= 2).to_numpy().mean()))
    st = M.stage_sums(run, 'kmix').set_index('stage')
    i = {o: k + 1 for k, o in enumerate(odors)}
    assert st.loc['orn', 'rise_0_over_m2'] == pytest.approx(i['kmix0'] / i['kmix-2'])
    assert st.loc['kc_soma', 'rise_0_over_m2'] == pytest.approx((100 * 3 + 30) / (50 * 3 + 30))
    assert list(st.index) == ['orn', 'kc_soma']


def test_constants_match_their_sources():
    from experiments import E150_heldout_panels_calyx as E150
    from experiments import E158_calyx_released_panels as E158
    assert tuple(M.LADDER) == tuple(E150.LADDERS['additive_term'])
    assert M.WIRINGS == E150.WIRINGS
    cells = M.grid_cells_by()
    assert len(cells) == 24 and len({v for v in cells.values()}) == 24
    assert cells[(E158.PN_INHADD_DEFAULT, 1.0, 1.0)] == M.FAMILY_HELD
    assert cells[(1000.0, 1.0, 1.0)] == M.RUNG_1000
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids)) and all(p['chosen'] and p['why'] for p in M.OPEN_POINTS)
    assert [M.stim_name('cmix', d) for d in M.DILUTIONS] == ['cmix-2', 'cmix-1', 'cmix0']
    assert M.base_of('male', 'L:A1') == ('male', 'L:family') and M.base_of('beside_models', 'reference') is None
    assert M.base_of('grid', 'a314_k1p8_b1') == M.FAMILY_HELD


def test_lock_sha_ignores_time_and_host():
    rec = dict(a=1, b=[1, 2], time='x', host='y')
    s = M._lock_sha(rec)
    assert M._lock_sha(dict(rec, time='z', host='w', sha256='q')) == s
    assert M._lock_sha(dict(rec, a=2)) != s


def test_parts_refuse_before_the_rulings(tmp_path, monkeypatch):
    monkeypatch.setattr(M, 'RULINGS', None)
    with pytest.raises(PermissionError):
        M.make_rulings_record()
    with pytest.raises(PermissionError):
        M.require_rulings()


# ---------------------------------------------------------------------------
# the rulings' edits (notes/E168_rulings.md, edit 12)

def test_silent_on_seven_wirings_steepens_by_signs_alone():
    base = pd.Series(2.0, index=W8)
    s = pd.Series(2.5, index=W8)
    sil = pd.Series([True] * 7 + [False], index=W8)
    ch = M.paired_change(s, base, sil, None)
    assert ch['n'] == 1 and ch['n_signed'] == 8 and ch['n_pos'] == 8
    assert M.signs_alone(ch) and M.move_name(ch) == M.STEEPENS
    # the base silent on seven: flattens by the signs alone
    ch = M.paired_change(s, base, None, sil)
    assert M.signs_alone(ch) and M.move_name(ch) == M.FLATTENS
    # four or more finite changes: the size test as before, not signs alone
    ch = M.paired_change(base * np.exp([0.5] * 7 + [-0.01]), base)
    assert not M.signs_alone(ch) and M.move_name(ch) == M.STEEPENS


def test_change_on_three_wirings_reads_no_name():
    base = pd.Series(2.0, index=W8[:3])
    ch = M.paired_change(base * 2, base)
    assert ch['n_signed'] == 3 and M.move_name(ch) == M.NO_NAME
    one = M.paired_change(pd.Series([4.0], index=['real']), pd.Series([2.0], index=['real']))
    assert M.move_name(one) == M.NO_NAME


def test_by_silence():
    rng = dict(lowest=1.3, highest=3.3, highest_allowance=8.0)
    rises = pd.Series([4.0] * 4 + [2.0] * 2 + [1.0] * 2, index=W8)
    sil = pd.Series([False] * 6 + [True] * 2, index=W8)
    nm = M.reading_name(rises, sil, rng)
    assert nm['label'] == M.STEEPER_MEASURED and nm['by_silence']
    rises = pd.Series([4.0] * 6 + [1.0] * 2, index=W8)
    nm = M.reading_name(rises, sil, rng)
    assert nm['label'] == M.STEEPER_MEASURED and not nm['by_silence'] and nm['n_above_highest'] == 8
    rises = pd.Series([9.0] * 4 + [4.0] * 2 + [1.0] * 2, index=W8)
    nm = M.reading_name(rises, sil, rng)
    assert nm['label'] == M.STEEPER_FLIES and nm['by_silence']
    assert not M.reading_name(pd.Series([2.0] * 8, index=W8), pd.Series(False, index=W8), rng)['by_silence']


def _ladder_tables(silent_rung=None, silent_wirings=()):
    """Planted part M rises of the ladder (rises growing along the rungs) and its part N 'setting' and 'ladder_step'
    rows at the kiwi mixtures by the record; `silent_rung` silent on `silent_wirings`."""
    rows = []
    for k, (n, a) in enumerate(M.LADDER):
        for j, w in enumerate(W8):
            sil = n == silent_rung and w in silent_wirings
            rows.append(dict(group='saved', name=n, panel='kmix', reading=M.RECORD, wiring=w,
                             rate_0_over_m2=2.0 * np.exp(0.1 * k + 0.01 * j), silent=sil))
    m = pd.DataFrame(rows)
    ch_rows = []
    for n, _ in M.LADDER[1:]:
        c = M.change_of(m, ('saved', n), M.FAMILY_HELD, 'kmix', M.RECORD)
        ch_rows.append(M._change_row('setting', ('saved', n), M.FAMILY_HELD, 'kmix', M.RECORD, c, column=M.RISE))
    lad = [('saved', s) for s, _ in M.LADDER]
    for lo, hi in zip(lad[:-1], lad[1:]):
        c = M.change_of(m, hi, lo, 'kmix', M.RECORD)
        ch_rows.append(M._change_row('ladder_step', hi, lo, 'kmix', M.RECORD, c, column=M.RISE))
    return m, pd.DataFrame(ch_rows)


def test_e_ladder_with_a_silent_rung():
    m, ch = _ladder_tables()
    e = M.ladder_e(ch, m, 'kmix')
    assert e['n_common'] == 8 and e['direction'] == 'rises'
    assert e['means'] == pytest.approx([0.0, 0.1, 0.2, 0.3, 0.4])
    m, ch = _ladder_tables('E139:F_inhadd314', ('real', 'P1'))
    e = M.ladder_e(ch, m, 'kmix')
    assert e['n_common'] == 6 and e['common_wirings'] == W8[2:] and e['direction'] == 'rises'
    assert e['silent']['E139:F_inhadd314'] == 2 and e['silent']['family'] == 0
    m, ch = _ladder_tables('E139:F_inhadd314', tuple(W8[:5]))
    e = M.ladder_e(ch, m, 'kmix')
    assert e['n_common'] == 3 and e['direction'] == 'not read on the means'
    assert len(e['steps']) == 4


def test_gives_back():
    S, F, N = M.STEEPENS, M.FLATTENS, M.NO_MOVE
    assert M.gives_back(F, S) and M.gives_back(S, F)
    assert not M.gives_back(S, S) and not M.gives_back(N, S) and not M.gives_back(M.NO_NAME, F)
    assert not M.gives_back(F, N) and not M.gives_back(S, N) and not M.gives_back(F, M.NO_NAME)


def _g_rows(sums, name, a, wiring, panel='kmix'):
    """Part G rows: sums maps stage -> (sum at -2, sum at 0)."""
    return [dict(name=name, pn_inhadd=a, wiring=wiring, panel=panel, stage=st, n_units=10, sum_m2=lo, sum_m1=np.nan,
                 sum_0=hi, rise_0_over_m2=hi / lo if lo else np.nan, rise_m1_over_m2=np.nan, step_log_rise=np.nan)
            for st, (lo, hi) in sums.items()]


def test_g_three_steps_with_the_dendrites_beside():
    fam = dict(orn=(10.0, 20.0), pn_dendrite=(5.0, 8.0), pn_bouton=(4.0, 6.0), kc_claw=(2.0, 3.0), kc_soma=(1.0, 2.0))
    rung = dict(orn=(10.0, 20.0), pn_dendrite=(4.0, 8.0), pn_bouton=(3.0, 6.0), kc_claw=(2.0, 4.0), kc_soma=(1.0, 4.0))
    rows = []
    for w in W8:
        rows += _g_rows(fam, 'family', 31.4088, w) + _g_rows(rung, 'E139:F_inhadd1000', 1000.0, w)
    bad = dict(rung, kc_claw=(-1.0, 3.0))
    rows += _g_rows(fam, 'family', 31.4088, 'X') + _g_rows(bad, 'E139:F_inhadd1000', 1000.0, 'X')
    summ, per_w, dropped = M.stage_steps(pd.DataFrame(rows))
    assert dropped['kmix'] == ['X'] and 'X' not in set(per_w['wiring'])
    ch = summ[(summ['kind'] == 'chain') & (summ['name'] == 'E139:F_inhadd1000')].set_index('stage')
    assert list(ch.index) == ['pn_bouton', 'kc_claw', 'kc_soma']
    assert ch.loc['pn_bouton', 'mean_step'] == pytest.approx(np.log(2.0) - np.log(2.0))
    assert ch.loc['kc_soma', 'mean_minus_family'] == pytest.approx(np.log(4.0 / 2.0) - np.log(2.0 / 1.5))
    assert ch.loc['kc_soma', 'n_paired'] == 8
    half = summ[(summ['kind'] == 'dendrites_beside') & (summ['name'] == 'family')]
    assert sorted(zip(half['from_stage'], half['stage'])) == [('orn', 'pn_dendrite'), ('pn_dendrite', 'pn_bouton')]
    # the family's own change from itself is zero; no noise: the standard error is zero, not beyond
    f = summ[(summ['name'] == 'family') & (summ['kind'] == 'chain')]
    assert np.allclose(f['mean_minus_family'], 0.0)


def _price_share(tmp_path, perturb=0.0):
    from experiments import E158_calyx_released_panels as E158
    known = {'F_inhadd314': 0.004, 'F_inhadd1000': 0.008, 'B_inhadd314': 0.006, 'B_inhadd1000': 0.013,
             'K_inhadd1000': 0.017}
    e141 = {'D1.8_inhadd1000': 0.014, 'D5.8_inhadd1000': 0.020}
    d = tmp_path / 'results'
    for exp, vals in ((M.E139_RESULTS, known), (M.E141_RESULTS, e141)):
        (d / exp).mkdir(parents=True)
        cl = {a: {'price_on_apl_effect': {'price_value': v + (perturb if a == 'K_inhadd1000' else 0.0)}}
              for a, v in vals.items()}
        (d / exp / 'classes.json').write_text(__import__('json').dumps({'classes': cl}))
    price_of = {('saved', f'E139:{a}'): v for a, v in known.items()}
    price_of.update({('saved', f'E141:{a}'): v for a, v in e141.items()})
    rows = []
    for c in E158.CELLS:
        g, n = M.grid_setting(c)
        p = 0.0 if n == 'family' else price_of.get((g, n), 0.002 * (c.order + 1))
        for w in M.WIRINGS:
            rows.append(dict(arm=c.name, wiring=w, **{f'price_{t}_pattern': 0.05 + p for t in M.PRICE_TARGETS}))
    (d / M.E158_RESULTS).mkdir(parents=True)
    pd.DataFrame(rows).to_csv(d / M.E158_RESULTS / 'score_apl16.csv', index=False)
    return lambda *parts: tmp_path.joinpath(*parts)


def test_price_check(tmp_path, monkeypatch):
    monkeypatch.setattr(M, '_shared', _price_share(tmp_path))
    t = M.price_table()
    grid = t[t['group'] == 'grid']
    assert len(grid) == 16 and np.isfinite(grid['price']).all() and not grid['of_record'].any()
    assert (t[t['group'] == 'check']['check_abs_diff'] <= 1e-9).all()
    rec = t[t['group'] == 'saved'].set_index('name')
    assert rec.loc['E139:F_inhadd1000', 'of_record'] and rec.loc['family', 'price'] == 0.0
    assert rec.loc['E139:F_inhadd1000', 'price'] == pytest.approx(0.008)


def test_failed_price_check_gives_no_grid_price(tmp_path, monkeypatch):
    monkeypatch.setattr(M, '_shared', _price_share(tmp_path, perturb=1e-6))
    t = M.price_table()
    grid = t[t['group'] == 'grid']
    assert len(grid) == 16 and grid['price'].isna().all()
    assert grid['source'].str.startswith('none:').all()
    assert (t[t['group'] == 'check']['check_abs_diff'] > 1e-9).any()


def test_held_table():
    m = pd.DataFrame([dict(group='saved', name='a', role='model', wiring=w, overall_rate=r, panel=p)
                      for w, r in (('real', 0.0540), ('P1', 0.0545)) for p in M.PANELS])
    h = M.held_table(m, 0.054).set_index('wiring')
    assert len(h) == 2 and h.loc['real', 'held'] and not h.loc['P1', 'held']
    assert h.loc['P1', 'rel_dev'] == pytest.approx(0.0545 / 0.054 - 1)
