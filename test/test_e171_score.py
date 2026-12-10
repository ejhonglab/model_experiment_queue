"""Tests of experiments/E171_score.py (E171's score, its rulings' record and the score identity) on planted values: the
variants and their reads, the holds as E161 reads them, "reaches the flies", "overshoots", "free on the gate",
"specific", "a soft oracle", "redundant under the oracle" and "adds beyond the oracle", the letter on F-N, the price and
the ceiling, a class against a base as E136's against the family, the quoted numbers' check, the rulings' record round
trip and the score refusing without it; the score rulings' edits (notes/E171_score_rulings.md): a base's co-response
on every wiring (the start run standing in, the guard, "moves" None where the wirings differ), the class as scored and
the near-tie's cause, the scope and near-tie of "free", the least |error| over a ladder and the least response rate ρ,
and the record refusing a changed score-rulings note. No model is built or run."""
import hashlib

import numpy as np
import pandas as pd
import pytest

from experiments import E136_stage_population_fit as F
from experiments import E161_kc_specific_gains as E161
from experiments import E171_oracle_coresponders_stages as M
from experiments import E171_score as S

W = list(F.WIRINGS)
STAGES = tuple(F.LOSS_STAGES)


def _co(rows):
    """A co-response table: rows (name, reading, wiring, error, matched_error[, flies_max_error, value])."""
    out = []
    for r in rows:
        name, reading, w, e, em = r[:5]
        fm = r[5] if len(r) > 5 else 1.48
        out.append(dict(name=name, reading=reading, wiring=w, error=e, matched_error=em, flies_max_error=fm,
                        matched_flies_max_error=fm, value=r[6] if len(r) > 6 else 2.0, matched_value=2.0))
    return pd.DataFrame(out)


def _per(name, reading, errs, merrs=None, fm=1.48):
    merrs = errs if merrs is None else merrs
    return [(name, reading, w, e, m, fm) for w, e, m in zip(W, errs, merrs)]


# ---------------------------------------------------------------------------
# the variants and their reads

def test_variants_and_parse():
    vs = S.variants()
    assert len(vs) == sum(len(a.doses) for a in M.ARMS.values()) == 28
    assert vs[:5] == ['F-N_x2', 'F-N_x4', 'F-N_x8', 'F-N_x32', 'F-N_x1000']
    for v in vs:
        arm, d = S.parse_variant(v)
        assert M.variant(arm, d) == v
    for bad in ('F-N_x3', 'F-Q_x4', 'family', 'F-Nsum_x4', 'F-N_xabc', 'K0'):
        with pytest.raises(ValueError):
            S.parse_variant(bad)
    assert [S.base_name(M.variant(a, M.ARMS[a].doses[0])) for a in ('F-N', 'K-X', 'S-N', 'A1-N')] == \
        ['family', 'K0', 'F_inhadd1000', 'A1']
    assert S.panels_of('family') == S.panels_of('K0') == M.PANELS
    assert S.panels_of('F_inhadd1000') == S.panels_of('A1') == ('megamat',)
    assert S.panels_of('F-V_x4') == ('megamat', 'validation2')
    assert sum(len(S.planned_tags(v)) for v in vs) == len(M.planned_reads()) == 504


def test_load_variant_run_refuses_a_panel_not_read(monkeypatch):
    monkeypatch.setitem(S._LOCK, 'sha256', 'x' * 64)
    assert S.load_variant_run(F.ReadPoint('F-R1_x4', 'apl16', 'P3', None)) is None
    with pytest.raises(ValueError):
        S.load_variant_run(F.ReadPoint('F-N_x5', 'megamat', 'P3', None))


def _reads(arm, dose, rows):
    out = []
    for w, rate_on, bound in rows:
        out.append(dict(tag=M.read_tag(arm, dose, 'megamat', w), arm=arm, dose=dose, panel='megamat', wiring=w,
                        rate_on=rate_on, frac_on_target=0.1, rate_off=0.2, frac_off_target=0.2,
                        at_bound_thr=False, at_bound_apl=bound))
    return pd.DataFrame(out)


def test_holds_failed_is_e161s():
    r = _reads('F-N', 4.0, [('P3', 0.1, False), ('P4', 0.1004, False), ('M2', 0.1006, False), ('M3', 0.1, True)])
    got = S.holds_failed(r, F.HOLD_TOL)
    assert got == E161.holds_failed('F-N', r, F.HOLD_TOL)
    assert got == ['F-N_x4_megamat_M2', 'F-N_x4_megamat_M3']
    assert S.failed_wirings(got) == {'M2', 'M3'}


def test_reads_rows_in_the_planned_order():
    v = 'F-R1_x4'
    rows = pd.DataFrame([dict(tag=t, apl_factor=0.5 + i, set_rate_on=0.01, rest_rate_on=0.1)
                         for i, t in enumerate(reversed(S.planned_tags(v)))])
    x = S.reads_rows(rows, [v])
    assert list(x.tag) == S.planned_tags(v)
    assert list(x.columns) == ['tag', 'apl_factor', 'set_rate_on', 'rest_rate_on']


def test_hold_summary_means_megamat_rates():
    rows = pd.DataFrame([dict(panel=p, apl_factor=f, n_set=10, set_rate_on=s, rest_rate_on=0.1,
                              set_weight_share=0.5, set_weight_share_base=0.2)
                         for p, f, s in (('megamat', 0.6, 0.01), ('megamat', 0.8, 0.03), ('apl16', 0.4, 0.5))])
    h = S.hold_summary(rows)
    assert h['apl_factor_mean'] == pytest.approx(0.6) and h['apl_factor_min'] == 0.4 and h['apl_factor_max'] == 0.8
    assert h['set_rate_on'] == pytest.approx(0.02) and h['apl_factor_megamat'] == pytest.approx(0.7)


# ---------------------------------------------------------------------------
# the co-response's classes

def test_reaches_counts_each_criterion_and_failed_wirings():
    co = _co(_per('v', S.CO_READING, [1.0] * 6 + [3.0] * 2, [1.2] * 5 + [3.0] * 3))
    r = S.reaches_of(co, 'v')
    assert r['record']['reaches'] and not r['matched']['reaches'] and not r['reaches']
    co = _co(_per('v', S.CO_READING, [-1.0] * 6 + [3.0] * 2, [1.4] * 2 + [3.0] * 2 + [1.0] * 4))
    r = S.reaches_of(co, 'v')
    assert r['reaches'] and r['record']['n_inside'] == 6 and r['matched']['n_inside'] == 6
    assert not r['same_wirings']
    # a wiring with a failed hold is not inside
    assert not S.reaches_of(co, 'v', failed=['P1'])['record']['reaches']
    # every wiring must be read
    assert not S.reaches_of(_co(_per('v', S.CO_READING, [1.0] * 6)), 'v')['record']['reaches']


def test_overshoots_on_the_mean_signed_error():
    co = _co(_per('v', S.CO_READING, [-2.0] * 8, fm=1.48) + _per('v', 'apl16/on', [0.0] * 8))
    o = S.overshoots_of(co, 'v')
    assert o['overshoots'] and o['at'] == [f'{S.CO_READING}/record'] and o['overshoots_six_of_eight']
    co = _co(_per('v', S.CO_READING, [-1.0] * 8) + _per('v', 'apl16/off', [-4.0] * 4 + [0.0] * 4))
    o = S.overshoots_of(co, 'v')
    assert o['overshoots'] and o['at'] == ['apl16/off/record'] and not o['overshoots_six_of_eight']
    assert not S.overshoots_of(_co(_per('v', S.CO_READING, [1.0] * 8)), 'v')['overshoots']


def _gate(m=0.0, stage=0.0, panel=0.0, spread=0.05):
    """A class record from E136's `classify` with the change `m` on megamat, `stage` on every stage and `panel` on
    every held-out panel, against the family on the eight wirings."""
    fam = {w: dict(stage=1.0, downstream=1.0, **{s: 1.0 for s in STAGES}) for w in W}
    arm = {w: dict(stage=1.0 + m, downstream=1.0, **{s: 1.0 + stage for s in STAGES}) for w in W}
    pf = {k: {w: 1.0 for w in W} for k in F.SCORED_PANELS}
    pa = {k: {w: 1.0 + panel for w in W} for k in F.SCORED_PANELS}
    sp = dict(stage=spread, downstream=spread, **{s: spread for s in STAGES},
              **{'/'.join(k): spread for k in F.SCORED_PANELS})
    return F.classify('v', STAGES, {'v': arm, F.FAMILY: fam}, {'v': pa, F.FAMILY: pf}, sp, {}, {}, None, None,
                      wirings=W)


def test_free_on_the_gate_on_the_entrys_words():
    assert S.free_on_the_gate(_gate(m=-0.1), []) == (True, [])
    assert S.free_on_the_gate(_gate(m=0.0), [])[0]
    ok, why = S.free_on_the_gate(_gate(m=0.06), [])
    assert not ok and 'megamat' in why[0]
    ok, why = S.free_on_the_gate(_gate(stage=0.06), [])
    assert not ok and any('a stage' in x for x in why)
    ok, why = S.free_on_the_gate(_gate(panel=0.06), [])
    assert not ok and any('held-out panel' in x for x in why)
    assert not S.free_on_the_gate(_gate(m=-0.1), ['F-N_x4_megamat_P3'])[0]
    # E161's form also needs the co-response to move at megamat's and validation2's baseline somata
    assert not E161.free_on_the_gate({}, _gate(m=-0.1), [])[0]


def test_specific_against_the_two_draws():
    arm = {w: -1.0 for w in W}
    draws = {'R1': {w: -0.2 for w in W}, 'R2': {w: 0.0 for w in W}}
    s = S.specific_of(arm, draws, 0.5)
    assert s['specific'] and s['specific_toward'] and s['n_beyond'] == 8 and s['mean_diff'] == pytest.approx(-0.9)
    assert not S.specific_of(arm, draws, 1.0)['specific']
    # beyond either way
    s = S.specific_of({w: 1.0 for w in W}, draws, 0.5)
    assert s['specific'] and not s['specific_toward']
    # a wiring left out of a draw (a failed hold) leaves fewer than eight: not specific
    d2 = dict(draws, R2={w: 0.0 for w in W[:7]})
    assert not S.specific_of(arm, d2, 0.5)['specific']
    assert S.specific_of(arm, {}, 0.5)['specific'] is None


def test_soft_oracle_two_sided_and_one_sided():
    rows = []
    for name, m, v in (('family', 5.0, 2.0), ('K-X_x4', 5.3, 1.0), ('K-X_x1000', 4.0, 2.1)):
        rows += _per(name, S.CO_READING, [m] * 8) + _per(name, 'validation2/k', [v] * 8)
    co = _co(rows)
    sp = {f'{r}/{c}': 0.5 for r in S.SOFT_READINGS for c in S.CRITERIA}
    so = S.soft_oracle_of(co, ['K-X_x4', 'K-X_x1000'], 'family', sp)
    # K-X at x4: within at megamat (0.3) but 1.0 better at validation2: one-sided only
    assert not so['by_variant']['K-X_x4']['of_record'] and so['by_variant']['K-X_x4']['one_sided']
    # K-X at x1000: 1.0 better at megamat: one-sided only
    assert not so['by_variant']['K-X_x1000']['of_record'] and so['by_variant']['K-X_x1000']['one_sided']
    assert not so['soft_oracle'] and so['one_sided'] and so['near_tie']
    sp2 = {k: 1.1 for k in sp}
    assert S.soft_oracle_of(co, ['K-X_x4', 'K-X_x1000'], 'family', sp2)['soft_oracle']


def test_co_spreads_are_the_sd_of_abs_error():
    co = _co(_per('family', S.CO_READING, [5.0, -6.0, 5.0, 6.0, 5.0, 6.0, 5.0, 6.0]))
    sp = S.co_spreads(co, 'family')
    assert sp[f'{S.CO_READING}/record'] == pytest.approx(float(np.std([5, 6] * 4, ddof=1)))


def _readings(**changes):
    out = {}
    keys = ['megamat/stage', *(f'megamat/{s}' for s in STAGES), *(f"panel/{'/'.join(k)}" for k in F.SCORED_PANELS),
            *(f'co/{r}' for r in E161.CO_READINGS), *(f'apl16/{k}' for k in S.EXTRA_READINGS)]
    for k in keys:
        c = changes.get(k, 0.0)
        out[k] = dict(complete=True, change=c, bar=0.05, within=abs(c) < 0.05, lower_beyond=c < -0.05,
                      higher_beyond=c > 0.05)
    return out


def test_redundant_and_adds_beyond():
    hp = ['/'.join(k) for k in F.HOLDS_PANELS]
    r = S.redundant_of(_readings(), STAGES, hp)
    assert r['redundant'] and r['on_megamat'] and r['with_apl16'] and r['differ_on'] == []
    r = S.redundant_of(_readings(**{'panel/apl16/apl16/off': 0.1}), STAGES, hp)
    assert not r['redundant'] and r['on_megamat'] and not r['with_apl16'] and r['differ_on'] == ['panel/apl16/apl16/off']
    r = S.redundant_of(_readings(**{'panel/mixtures/cmix/on': 0.1}), STAGES, hp)
    assert not r['redundant'] and r['with_apl16']
    r = S.redundant_of(_readings(**{f'co/{S.CO_READING}': -0.1}), STAGES, hp)
    assert not r['redundant'] and not r['on_megamat']
    # the kiwi mixtures are beside: not read by "redundant"
    assert S.redundant_of(_readings(**{'panel/mixtures/kmix/on': 0.5}), STAGES, hp)['redundant']
    a = S.adds_beyond_of(_readings(**{'apl16/opk_on_tv': -0.1, 'megamat/stage': 0.1}))
    assert a['adds_beyond'] and a['readings'] == ['apl16/opk_on_tv']
    assert not S.adds_beyond_of(_readings())['adds_beyond']


def test_pair_readings_higher_is_better_for_rate_rho(monkeypatch):
    apl = pd.DataFrame([dict(name=n, wiring=w, rate_rho_on=r, opk_on_tv=0.1, opk_off_tv=0.1, raw_pattern=0.1,
                             raw_loss=0.1) for n, r in (('a', 0.6), ('b', 0.4)) for w in W])
    vals = dict(mega={n: {w: dict(stage=1.0, **{s: 1.0 for s in STAGES}) for w in W} for n in 'ab'},
                pv={n: {} for n in 'ab'}, parts={})
    sp = dict(stage=0.05, **{s: 0.05 for s in STAGES})
    pr = S.pair_readings(F, 'a', 'b', STAGES, vals, pd.DataFrame(columns=['name', 'reading', 'wiring', 'error']), apl,
                         sp, {}, {k: 0.05 for k in S.EXTRA_READINGS})
    assert pr['apl16/rate_rho_on']['lower_beyond'] and pr['apl16/rate_rho_on']['better'] == 'higher'
    assert pr['apl16/opk_on_tv']['within'] and pr['megamat/stage']['within']
    assert S.adds_beyond_of(pr)['readings'] == ['apl16/rate_rho_on']


# ---------------------------------------------------------------------------
# the letter, the price and the ceiling

def _dose(**kw):
    base = dict(held=True, holds_failed=[], apl_off_is_base=True, reaches=False, free_on_the_gate=False,
                moves_toward=False, moves_toward_matched=False, inside_bands=True, counted=True)
    base.update(kw)
    return base


def test_letter_of_the_first_that_applies():
    d = {2.0: _dose(), 4.0: _dose(moves_toward=True), 1000.0: _dose(reaches=True, moves_toward=True)}
    assert S.letter_of(d, True)['letter'] == 'b'
    d[1000.0]['free_on_the_gate'] = True
    lt = S.letter_of(d, True)
    assert lt['letter'] == 'a' and lt['carrying'] == [1000.0]
    assert S.letter_of({2.0: _dose(), 4.0: _dose(moves_toward=True)}, True)['letter'] == 'c'
    assert S.letter_of({2.0: _dose(), 4.0: _dose()}, True)['letter'] == 'd'
    # matched response rates read 'moves' at matched rates
    assert S.letter_of({4.0: _dose(moves_toward_matched=True)}, True, 'matched')['letter'] == 'c'
    # (z): part I's identity not exact, or every dose not held
    assert S.letter_of(d, False)['letter'] == 'z'
    assert S.letter_of({4.0: _dose(held=False), 8.0: _dose(held=False)}, True)['letter'] == 'z'
    # a dose with a failed hold is not counted; one outside the bands is, except in the 'inside_bands' reading
    d = {4.0: _dose(reaches=True, holds_failed=['t'], free_on_the_gate=True), 8.0: _dose(moves_toward=True)}
    assert S.letter_of(d, True)['letter'] == 'c'
    d = {4.0: _dose(reaches=True, free_on_the_gate=True, inside_bands=False), 8.0: _dose(moves_toward=True)}
    assert S.letter_of(d, True)['letter'] == 'a'
    assert S.letter_of(d, True, 'inside_bands')['letter'] == 'c'
    assert S.letter_of({4.0: _dose(apl_off_is_base=False, reaches=True)}, True)['letter'] is None


def test_price_at_the_weakest_reaching_dose_and_its_upper_bound():
    d = {4.0: _dose(megamat_change=0.01), 32.0: _dose(reaches=True, megamat_change=0.05, soma_change=0.2),
         1000.0: _dose(reaches=True, megamat_change=0.09)}
    p = S.price_of(d)
    assert p['dose'] == 32.0 and p['price'] == 0.05 and p['soma_change'] == 0.2 and not p['upper_bound']
    d[32.0]['reaches'] = False
    p = S.price_of(d)
    assert p['dose'] == 1000.0 and p['price'] == 0.09 and p['upper_bound']
    d[1000.0]['counted'] = False
    assert S.price_of(d)['dose'] is None


def test_ceiling_at_the_largest_dose_inside_the_bands():
    d = {4.0: _dose(co_abs_error=4.0), 1000.0: _dose(co_abs_error=1.0, inside_bands=False)}
    c = S.ceiling_of(d)
    assert c['largest']['dose'] == 1000.0 and c['largest_inside_bands']['dose'] == 4.0 and c['realism_read']
    c = S.ceiling_of({4.0: _dose(inside_bands=None), 1000.0: _dose(inside_bands=None)})
    assert c['largest_inside_bands'] is None and not c['realism_read']


def test_least_abs_error_over_a_ladder_that_is_not_monotonic():
    # F-N's ladder as the first score read it: the least at x32, flagged; the largest dose inside the bands x4
    errs = {2.0: (3.63, False), 4.0: (3.20, True), 8.0: (2.90, False), 32.0: (2.80, False), 1000.0: (3.89, False)}
    d = {k: _dose(co_abs_error=e, co_abs_error_matched=e + 1, inside_bands=ib) for k, (e, ib) in errs.items()}
    c = S.ceiling_of(d)
    assert c['least']['dose'] == 32.0 and c['least']['co_abs_error'] == 2.80 and c['least']['bands'] == 'flagged'
    assert c['largest']['dose'] == 1000.0 and c['largest_inside_bands']['dose'] == 4.0
    d[4.0]['co_abs_error'] = 2.61
    assert S.ceiling_of(d)['least']['dose'] == 4.0 and S.ceiling_of(d)['least']['bands'] == 'inside'
    # an arm read on megamat alone has no realism reading
    c = S.ceiling_of({4.0: _dose(co_abs_error=1.7, inside_bands=None), 1000.0: _dose(co_abs_error=3.1,
                                                                                    inside_bands=None)})
    assert c['least']['dose'] == 4.0 and c['least']['bands'] == 'not read'
    assert S.ceiling_of({4.0: _dose(cls='reads missing')})['least'] is None


def test_free_scope_and_its_near_tie():
    inputs = [k[0] for k in F.HOLDS_PANELS]
    assert S.free_scope_of(M.PANELS, inputs) == 'every panel'
    assert S.free_scope_of(('megamat',), inputs) == "megamat's readings"
    assert S.free_scope_of(('megamat', 'validation2'), inputs) == "megamat's and validation2's readings"
    rec = dict(free_on_the_gate=True, free_on_the_gate_all_flies_spreads=True, free_on_the_gate_T=False)
    assert S.free_near_tie_of(rec)
    assert not S.free_near_tie_of(dict(rec, free_on_the_gate_T=True))
    assert not S.free_near_tie_of({k: False for k in rec})


# ---------------------------------------------------------------------------
# a base's co-response on every wiring (the score rulings' edit 3)

def test_the_start_run_stands_in_where_a_read_is_missing():
    from types import SimpleNamespace
    calls = []

    def load_read(pt, claw_after=False):
        return SimpleNamespace(info={'tag': f'{pt.arm}_megamat_{pt.wiring}'}) if pt.wiring in F.T_WIRINGS else None

    def megamat_runs(arm, wirings, half='held', claw_after=False):
        calls.append((arm, tuple(wirings), half))
        return {w: SimpleNamespace(info={'tag': f'{arm}_e122_{w}'}) for w in wirings}
    fake = SimpleNamespace(PANEL=F.PANEL, ReadPoint=F.ReadPoint, load_read=load_read, megamat_runs=megamat_runs)
    s, t = F.S_WIRINGS[0], F.T_WIRINGS[0]
    run, src = S.co_run(fake, 'A1', 'megamat', s)
    assert run.info['tag'] == f'A1_e122_{s}' and src == f'megamat_runs: A1_e122_{s}' and calls == [('A1', (s,), None)]
    assert S.co_run(fake, 'A1', 'megamat', t)[1] == 'read'
    # a variant, or a base on another panel, gets no stand-in
    assert S.co_run(fake, 'A1-N_x4', 'megamat', s) == (None, '')
    assert S.co_run(fake, 'family', 'apl16', s) == (None, '')
    assert len(calls) == 1


def test_a_base_with_four_of_eight_coresponse_rows_stops_the_score():
    vals = dict(mega={b: {w: {} for w in W} for b in ('A1', 'family')})
    co = _co(_per('A1', S.CO_READING, [5.0] * 8)[4:])
    rows = S.base_co_rows(co, ['A1'])
    assert rows == {'A1': {S.CO_READING: 4}}
    with pytest.raises(RuntimeError, match='A1/megamat/kc_soma'):
        S.require_base_co(rows, vals)
    co = _co(_per('A1', S.CO_READING, [5.0] * 8))
    S.require_base_co(S.base_co_rows(co, ['A1']), vals)
    # the family is read on every panel: its other readings are counted too
    rows = S.base_co_rows(co, ['family'])
    assert set(rows['family']) == set(E161.CO_READINGS) and rows['family'][S.CO_READING] == 0
    with pytest.raises(RuntimeError):
        S.require_base_co(rows, vals)


def test_moves_is_none_where_the_bases_wirings_differ():
    co = _co(_per('v', S.CO_READING, [2.0] * 8) + _per('A1', S.CO_READING, [5.0] * 8)[4:])
    cc = E161.coresponse_classes(co, 'v', 'A1', (), wirings=W)
    assert cc[S.CO_READING]['moves_toward'] is False     # E161's class: six of eight cannot be met on four
    m = S.moves_of(co, 'v', 'A1', cc, cc)
    assert m['moves_toward'] is None and m['moves_toward_matched'] is None and 'differ' in m['moves_why']
    co = _co(_per('v', S.CO_READING, [2.0] * 8) + _per('A1', S.CO_READING, [5.0, 5.5] * 4))
    cc = E161.coresponse_classes(co, 'v', 'A1', (), wirings=W)
    m = S.moves_of(co, 'v', 'A1', cc, cc)
    assert m == dict(moves_toward=True, moves_toward_matched=True, moves_why='')


# ---------------------------------------------------------------------------
# classes against a base, the quoted numbers

def test_classify_against_puts_the_base_in_the_familys_place():
    rng = np.random.default_rng(171)
    def mega(shift):
        return {w: dict(stage=1.0 + shift + rng.normal(0, 0.01), downstream=1.0,
                        **{s: 1.0 + shift + rng.normal(0, 0.01) for s in STAGES}) for w in W}
    vals = dict(mega={'v': mega(-0.1), 'K0': mega(0.0), F.FAMILY: mega(0.5)},
                pv={n: {k: {w: 1.0 for w in W} for k in F.SCORED_PANELS} for n in ('v', 'K0', F.FAMILY)},
                flags={n: {} for n in ('v', 'K0', F.FAMILY)})
    vals['guard'], vals['g_pv'] = vals['mega'], vals['pv']
    sp = dict(stage=0.02, downstream=0.02, **{s: 0.05 for s in STAGES}, **{'/'.join(k): 0.05 for k in F.SCORED_PANELS})
    rec = S.classify_against(F, 'v', 'K0', STAGES, vals, sp, sp)
    direct = F.classify('v', STAGES, {'v': vals['mega']['v'], F.FAMILY: vals['mega']['K0']},
                        {'v': vals['pv']['v'], F.FAMILY: vals['pv']['K0']}, sp, {}, {}, None,
                        dict(mega={'v': vals['mega']['v'], F.FAMILY: vals['mega']['K0']},
                             panels={'v': vals['pv']['v'], F.FAMILY: vals['pv']['K0']}, spreads=sp), wirings=W)
    assert rec['cls'] == direct['cls'] == 'holds'
    assert rec['megamat']['change'] == pytest.approx(direct['megamat']['change'])
    assert rec['base'] == 'K0' and rec['footing'] == 'all'
    # a band left on a wiring where the base is inside: no class (E136's rule)
    vals['flags']['v'] = {'P3': 'rate_on'}
    assert S.classify_against(F, 'v', 'K0', STAGES, vals, sp, sp)['cls'] == 'no class'
    vals['flags']['K0'] = {'P3': 'rate_on'}
    assert S.classify_against(F, 'v', 'K0', STAGES, vals, sp, sp)['cls'] == 'holds'


def test_cls_as_scored_and_the_near_ties_cause_for_a_band_left_on_an_s_wiring():
    def mega(shift):
        return {w: dict(stage=1.0 + shift, downstream=1.0, **{s: 1.0 + shift for s in STAGES}) for w in W}
    names = ('v', 'base')
    vals = dict(mega={'v': mega(0.05), 'base': mega(0.0)},
                pv={n: {k: {w: 1.0 for w in W} for k in F.SCORED_PANELS} for n in names},
                flags={'v': {F.S_WIRINGS[1]: 'response rate ρ, APL on'}, 'base': {}})
    vals.update(guard=vals['mega'], mega_T=vals['mega'], guard_T=vals['mega'], g_pv=vals['pv'])
    one = dict(stage=0.02, downstream=0.02, **{s: 0.05 for s in STAGES}, **{'/'.join(k): 0.05 for k in F.SCORED_PANELS})
    sp = dict(spreads=one, spreads_all_views=one, spreads_all_flies=one, spreads_all_flies_all_views=one)
    g = S.footing_classes(F, 'v', 'base', STAGES, vals, sp)
    cls = [g[k]['cls'] for k in S.FOOTINGS]
    assert cls == ['no class', 'no class', 'does not improve']
    a = S.footing_classes(F, 'v', 'base', STAGES, vals, sp, realism=False)
    scored = [a[k]['cls'] for k in S.FOOTINGS]
    assert scored == ['does not improve'] * 3
    assert S.near_tie_cause_of(cls, scored) == "the realism rule's wirings"
    assert S.near_tie_cause_of(['does not improve', 'holds', 'holds'], ['does not improve', 'holds', 'holds']) == \
        'the gate'
    assert S.near_tie_cause_of(scored, scored) is None
    # a failed hold and APL off not the base's still give no class as scored; a variant not held is 'not held'
    a = S.footing_classes(F, 'v', 'base', STAGES, vals, sp, failed=['v_megamat_P3'], realism=False)
    assert {a[k]['cls'] for k in S.FOOTINGS} == {'no class'}
    a = S.footing_classes(F, 'v', 'base', STAGES, vals, sp, apl_off_is_base=False, realism=False)
    assert {a[k]['cls'] for k in S.FOOTINGS} == {'no class'}
    a = S.footing_classes(F, 'v', 'base', STAGES, vals, sp, held=False, n_t=3, realism=False)
    assert {a[k]['cls'] for k in S.FOOTINGS} == {'not held'}


def test_class_cells_print_the_class_as_scored():
    r = dict(cls='no class', cls_as_scored='does not improve', cls_T='does not improve',
             cls_as_scored_T='does not improve', moves_toward=None, moves_why='differ', role='arm', specific=None)
    assert S._cls(r, '') == 'no class (as scored: does not improve)' and S._cls(r, '_T') == 'does not improve'
    assert S._moves(r, '') == 'not read' and S._specific(r) == 'not read'
    assert S._specific(dict(r, role='control')) == '' and S._specific(dict(r, specific=True)) == 'yes'


def test_least_rate_rho_on_with_its_wiring():
    a = pd.DataFrame([dict(name='v', wiring=w, rate_rho_on=r) for w, r in zip(W, [0.6, 0.39, 0.7, 0.5] * 2)])
    assert S.least_rate_rho_on(a) == dict(rate_rho_on_min=0.39, rate_rho_on_min_wiring=W[1])
    assert S.least_rate_rho_on(a.iloc[:0]) == {} and S.least_rate_rho_on(a.drop(columns='rate_rho_on')) == {}


def test_quoted_checks_round_at_their_decimals():
    q = {'a': (0.918, 3), 'b': (2.85, 2)}
    got = S.quoted_checks({'a': 0.91849, 'b': 2.8551}, q)
    assert [x['agrees'] for x in got] == [True, False]
    assert not S.quoted_checks({}, q)[0]['agrees']
    assert set(S.QUOTED) >= {'family/megamat_stage_error', 'K0/megamat_stage_error', 'co_spread/megamat/kc_soma',
                             'flies_max_error/megamat/kc_soma', 'bar/stage'}


def test_applied_and_open_points_cover_the_classes():
    assert set(M.CLASSES) <= set(S.APPLIED)
    assert all(p.startswith(f'{i}. ') for i, p in enumerate(S.OPEN_POINTS, 1))
    # one ruling per open point, in their order
    assert len(S.RULED) == len(S.OPEN_POINTS)
    assert all(p.startswith(f'{i}. ') for i, p in enumerate(S.RULED, 1))
    assert S.SCORE_RULINGS_NOTE == 'notes/E171_score_rulings.md' and len(S.SCORE_RULINGS_SHA256) == 64
    assert {'base_coresponse', 'cls_as_scored', 'descriptions'} <= set(S.APPLIED)


# ---------------------------------------------------------------------------
# the rulings' record

SCORE_NOTE_TEXT = '# E171: the score\'s rulings (planted)\n\nAll twelve stand as built.\n'


@pytest.fixture
def rulings_paths(monkeypatch, tmp_path):
    text = '# E171: rulings (planted)\n\n1. RESCALE none.\n'
    note = tmp_path / 'E171_rulings.md'
    note.write_text(text)
    score_note = tmp_path / 'E171_score_rulings.md'
    score_note.write_text(SCORE_NOTE_TEXT)
    monkeypatch.setitem(S.PATHS, 'rulings_copy', tmp_path / 'E171_rulings.json')
    monkeypatch.setitem(S.PATHS, 'note', note)
    monkeypatch.setitem(S.PATHS, 'score_note', score_note)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setattr(M, 'RULINGS_NOTE_SHA256', hashlib.sha256(text.encode()).hexdigest())
    monkeypatch.setattr(S, 'SCORE_RULINGS_SHA256', hashlib.sha256(SCORE_NOTE_TEXT.encode()).hexdigest())
    return text


def test_rulings_record_round_trip(rulings_paths, monkeypatch):
    lock = dict(sha256='l' * 64)
    rec = S.write_rulings(lock_sha256=lock['sha256'])
    assert rec['rulings']['note']['text'] == rulings_paths and rec['lock_sha256'] == lock['sha256']
    assert rec['rulings']['open_points'] == list(S.OPEN_POINTS) and rec['rulings']['ruled'] == list(S.RULED)
    sr = rec['rulings']['score_rulings']
    assert sr == dict(path=S.SCORE_RULINGS_NOTE, sha256=S.SCORE_RULINGS_SHA256, text=SCORE_NOTE_TEXT, status='ruled')
    assert set(rec) >= {'experiment', 'rulings', 'lock_sha256', 'host', 'time', 'commits'}
    got = S.require_rulings(check_git=False, lock=lock)
    assert len(got['sha256']) == 64 and got['rulings']['applied'] == S.APPLIED
    assert (S.results_dir() / S.RULINGS_NAME).read_bytes() == S.rulings_copy().read_bytes()
    with pytest.raises(PermissionError, match='another lock'):
        S.require_rulings(check_git=False, lock=dict(sha256='x' * 64))
    monkeypatch.setitem(S.APPLIED, 'letter', 'changed')
    with pytest.raises(ValueError, match='APPLIED'):
        S.require_rulings(check_git=False, lock=lock)


def test_rulings_refuse_a_changed_note(rulings_paths):
    lock = dict(sha256='l' * 64)
    S.write_rulings(lock_sha256=lock['sha256'])
    S.note_path().write_text(rulings_paths + 'an added line\n')
    with pytest.raises(PermissionError, match='changed since'):
        S.require_rulings(check_git=False, lock=lock)
    with pytest.raises(ValueError, match='not the ruling of record'):
        S.rulings_contents(lock_sha256=lock['sha256'])


def test_rulings_refuse_a_changed_score_rulings_note(rulings_paths, monkeypatch):
    lock = dict(sha256='l' * 64)
    S.write_rulings(lock_sha256=lock['sha256'])
    S.score_note_path().write_text(SCORE_NOTE_TEXT + 'an added line\n')
    with pytest.raises(PermissionError, match='changed since'):
        S.require_rulings(check_git=False, lock=lock)
    with pytest.raises(ValueError, match='not the one ruled'):
        S.rulings_contents(lock_sha256=lock['sha256'])
    # the code's sha256 of the note not the record's
    S.score_note_path().write_text(SCORE_NOTE_TEXT)
    monkeypatch.setattr(S, 'SCORE_RULINGS_SHA256', 'f' * 64)
    with pytest.raises(ValueError, match='score rulings differ'):
        S.require_rulings(check_git=False, lock=lock)


def test_rulings_refuse_a_changed_ruled(rulings_paths, monkeypatch):
    lock = dict(sha256='l' * 64)
    S.write_rulings(lock_sha256=lock['sha256'])
    monkeypatch.setattr(S, 'RULED', S.RULED[:-1] + ('12. changed.',))
    with pytest.raises(ValueError, match='RULED'):
        S.require_rulings(check_git=False, lock=lock)


def test_rulings_refuse_a_different_copy(rulings_paths):
    lock = dict(sha256='l' * 64)
    S.write_rulings(lock_sha256=lock['sha256'])
    (S.results_dir() / S.RULINGS_NAME).write_text('{}\n')
    with pytest.raises(PermissionError, match='differs'):
        S.require_rulings(check_git=False, lock=lock)


def test_score_refuses_without_the_rulings(monkeypatch, tmp_path):
    monkeypatch.setattr(S, '_LOCK', {})
    monkeypatch.setitem(S.PATHS, 'rulings_copy', tmp_path / 'E171_rulings.json')
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(sha256='abc'))
    with pytest.raises(PermissionError, match='no rulings record'):
        S.require_rulings()
    with pytest.raises(PermissionError, match='no rulings record'):
        S.part_score()


def test_the_committed_rulings_record_is_the_codes():
    """The committed record holds this code's APPLIED, OPEN_POINTS, RULED and score-rulings note (skips before it is
    written)."""
    if not S.rulings_copy().exists():
        pytest.skip('no rulings record yet')
    import json
    rec = json.loads(S.rulings_copy().read_text())
    assert rec['rulings']['applied'] == json.loads(json.dumps(S.APPLIED))
    assert rec['rulings']['open_points'] == list(S.OPEN_POINTS)
    assert rec['rulings']['ruled'] == list(S.RULED)
    assert rec['rulings']['note']['sha256'] == M.RULINGS_NOTE_SHA256
    sr = rec['rulings']['score_rulings']
    assert sr['path'] == S.SCORE_RULINGS_NOTE and sr['sha256'] == S.SCORE_RULINGS_SHA256 and sr['status'] == 'ruled'
    assert hashlib.sha256(sr['text'].encode()).hexdigest() == S.SCORE_RULINGS_SHA256
