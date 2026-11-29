"""Tests of experiments/E153_megamat_pick.py (E153's steps 4 and 5) on planted values (no simulation, no shared
data)."""
import itertools
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E153_megamat_pick as S

G, B, P = S.G, S.B, S.P
T, W8 = S.T_WIRINGS, S.WIRINGS


def _jit(w, scale=0.01):
    return scale * (W8.index(w) - 3.5) / 2.45


def _panel(arm_change=None, spread=0.01, base=1.0):
    """{(name, wiring): value}: the family at `base` with a spread over its eight wirings; each of the nine at the
    family plus its change in `arm_change` (default 0) on every wiring."""
    v = {(S.FAMILY, w): base + _jit(w, spread) for w in W8}
    for n in S.NINE:
        d = (arm_change or {}).get(n, 0.0)
        v.update({(n, w): base + _jit(w, spread) + d for w in W8})
    return v


def _values(changes=None, spread=0.01):
    """Planted Values: every held-out reading as `_panel`, `changes` per reading (reading -> {name: change})."""
    panels = {r: _panel((changes or {}).get(r), spread) for r in S.HELDOUT_READINGS}
    mega = {h: {k: {} for k in ('stage', 'downstream') + tuple(S.STAGES)} for h in 'ab'}
    return B.Values(mega=mega, panels=panels, guard={r: None for r in panels}, parted=())


def test_pick_on_planted_megamat_values():
    v = pd.Series({n: 1.0 + 0.01 * i for i, n in enumerate(S.NINE)})
    v[S.NINE[4]] = 0.9
    v[S.FAMILY] = 0.5                                 # the family is not one of the nine
    p = S.pick_of(v)
    assert p['pick'] == S.NINE[4] and p['runner_up'] == S.NINE[0] and p['margin'] == pytest.approx(0.1)
    v[S.NINE[2]] = 0.9                                # a tie: the first in E150's order
    assert S.pick_of(v)['pick'] == S.NINE[2]
    v[S.NINE[2]] = np.nan                             # a missing value is not ranked
    assert S.pick_of(v)['pick'] == S.NINE[4] and S.pick_of(v)['n'] == 8
    pl = S.place_of(v, S.NINE[0])
    assert pl['place'] == 2 and pl['n_ranked'] == 8 and pl['lowest'] == S.NINE[4]


def test_found_again_against_spreads():
    pick = S.NINE[3]
    # every held-out panel within its spread (the family's SD over eight wirings is 0.01): found again
    r = S.found_again(_values({r: {pick: 0.005} for r in S.HOLDS_READINGS}), pick)
    assert r['cls'] == S.FOUND and r['found'] is True and not r['worse']
    # one panel worse by more than its spread: not found again, the panel named
    ch = {r: {pick: 0.005} for r in S.HOLDS_READINGS}
    ch['cmix'] = {pick: 0.03}
    r = S.found_again(_values(ch), pick)
    assert r['cls'] == S.NOT_FOUND and r['found'] is False and r['worse'] == ['cmix']
    c = r['comps']['cmix']
    assert c['change'] == pytest.approx(0.03) and c['worse_than_spread']
    assert c['spread'] == pytest.approx(0.01, rel=1e-3)
    # the kiwi mixtures are beside: worse there changes nothing
    r = S.found_again(_values({'kmix': {pick: 0.5}}), pick)
    assert r['cls'] == S.FOUND
    # a held-out panel without the pick's wirings: undecided
    v = _values()
    del v.panels['apl16/off'][(pick, 'M3')]
    r = S.found_again(v, pick)
    assert r['cls'] == S.UNDECIDED and r['found'] is None and r['missing'] == ['apl16/off']
    # the comparison is disco's classify's at a held-out panel (E152's part B's `_read_cmp`, E136's `compare`)
    c0 = B._read_cmp(_values(ch).panels['cmix'], pick, S.FAMILY, {}, T, False)
    assert c0['change'] == pytest.approx(c['change']) and c0['worse_than_spread'] == c['worse_than_spread']


def test_agreement_rule_on_planted_orders():
    rng = np.random.default_rng(0)
    base = np.arange(9, dtype=float)
    draws_a = base[None, :] + rng.normal(0, 0.3, (200, 9))
    same = S.agreement(base, base, draws_a, base[None, :] + rng.normal(0, 0.3, (200, 9)), ('resamples', 'resamples'))
    assert same['agreement'] == 'agree' and same['rho'] == pytest.approx(1.0) and same['n_draws'] == 200
    opp = S.agreement(base, -base, draws_a, -base[None, :] + rng.normal(0, 0.3, (200, 9)), ('resamples', 'resamples'))
    assert opp['agreement'] == 'oppose' and opp['share_below'] >= S.AGREE_SHARE
    unrel = S.agreement(base, rng.permutation(base), draws_a, rng.normal(0, 1, (200, 9)), ('resamples', 'resamples'))
    assert unrel['agreement'] == 'unrelated'
    # halves on one side: every combination of the draws while there are at most N_BOOT of them (E150's pair_index)
    h = S.agreement(base, base, draws_a[:10], base[None, :] + rng.normal(0, 0.3, (6, 9)), ('resamples', 'halves'))
    assert h['n_draws'] == 60 and h['agreement'] == 'agree'


def _planted_step4(gate_values, megamat):
    rows = []
    for g in S.GATES:
        for i, n in enumerate(S.NINE):
            rows.append(dict(gate=g, table='E139', arm=f'arm{i}', name=n, cls='holds' if i == 1 else 'megamat only'))
    return S.step4(gate_values, pd.DataFrame(rows), megamat)


def test_step4_picks_wording_and_near_ties():
    mm = {}
    for g in S.GATES:
        for h in 'ab':
            v = pd.Series({n: 1.0 for n in S.NINE})
            v[S.FAMILY] = 1.1
            v[S.NINE[1] if (g != 'strength_sharing' or h == 'a') else S.NINE[2]] = 0.9
            mm[(g, h)] = v
    ch = {r: {S.NINE[2]: 0.05} for r in S.HOLDS_READINGS}     # NINE[2] worse everywhere; NINE[1] within its spread
    gv = {g: _values(ch) for g in S.GATES}
    picks, places, rec = _planted_step4(gv, mm)
    a = picks.set_index(['gate', 'half'])
    assert a.loc[('strength', 'a'), 'pick'] == S.NINE[1] and a.loc[('strength', 'a'), 'found_wording'] == S.FOUND
    assert a.loc[('strength', 'a'), 'pick_cls'] == 'holds' and a.loc[('strength', 'a'), 'pick_wording'] == 'holds'
    # under a gate other than the adopted one every class string is disco's wording
    ss = a.loc[('strength_sharing', 'a')]
    assert ss['pick_wording'] == 'would hold under strength with sharing'
    assert ss['found_wording'] == G.wording(S.FOUND, 'strength_sharing')
    assert a.loc[('strength_sharing', 'b'), 'found_wording'] == G.wording(S.NOT_FOUND, 'strength_sharing')
    assert a.loc[('sharing', 'a'), 'pick_wording'] == 'would hold under sharing alone'
    # the picks against the two halves differ under strength with sharing: near-ties
    assert bool(ss['picks_differ']) and ss['near_ties'] == S.NEAR_TIES and not a.loc[('strength', 'a'), 'near_ties']
    assert rec['strength_sharing']['found'] == {'a': True, 'b': False}
    letters, text = S.outcome_f(rec)
    assert letters == [] and 'does not hold' in text and 'near-ties' in text
    assert S.outcome_f(rec, 'strength')[0] == ['f']
    # the places: the pick's place among the nine at each held-out reading, the kiwi mixtures beside
    pl = places.set_index(['gate', 'half', 'reading'])
    assert pl.loc[('strength_sharing', 'b', 'cmix'), 'place'] == 9
    assert pl.loc[('strength_sharing', 'b', 'kmix'), 'role'] == 'beside'
    assert all(k.isascii() for k in list(picks['key']) + list(places['key']))


def _table(n_flies=4, odors=('o1', 'o2', 'o3', 'o4'), names=('family', 'x', 'y'), halves=('all', 'sub:0-1', 'sub:2-3'),
           seed=0):
    rng = np.random.default_rng(seed)
    pairs = [f'{a}|{b}' for a, b in itertools.combinations(odors, 2)]
    cols = {'strength/rate': list(odors), 'strength/mean': list(odors), 'sharing/who': pairs,
            'sharing/how_strongly': pairs}
    flies = [f'f{i}' for i in range(n_flies)]
    fp = {q: pd.DataFrame(rng.uniform(0.2, 2.0, (n_flies, len(c))), index=flies, columns=c) for q, c in cols.items()}
    idx = pd.MultiIndex.from_tuples([(n, w, h) for n in names for w in W8 for h in halves],
                                    names=['name', 'wiring', 'half'])
    mp = {q: pd.DataFrame(rng.uniform(0.2, 2.0, (len(idx), len(c))), index=idx, columns=c) for q, c in cols.items()}
    return P.Table(fly_parts=fp, model_parts=mp, rows=idx, flies=flies, odors=tuple(odors))


@pytest.mark.parametrize('gate', ['strength', 'strength_sharing', 'sharing'])
def test_weighted_references_reproduce_part_view(gate):
    t = _table()
    mp = S._rows_of(t, 'sub:0-1', None, T)
    w = np.array([0.5, 0.5, 0.0, 0.0])
    want = G.gate_error(P.part_view(t.fly_parts, mp, t.odors, views=G.gate_views(gate), fly_weights=w,
                                    whole=True).errors, gate).to_numpy()
    got = S.draw_errors(t, mp, w[None, :], G.gate_views(gate))[0]
    assert np.allclose(got, want, rtol=0, atol=1e-12)
    # a resample's weights (fly 0 twice, fly 1 once) are its counts over its size
    d = np.array([[0, 0, 1]])
    Wb = S.boot_weights(4, d)
    assert np.allclose(Wb, [[2 / 3, 1 / 3, 0, 0]])
    want = G.gate_error(P.part_view(t.fly_parts, mp, t.odors, views=G.gate_views(gate), fly_weights=Wb[0],
                                    whole=True).errors, gate).to_numpy()
    assert np.allclose(S.draw_errors(t, mp, Wb, G.gate_views(gate), chunk=1)[0], want, rtol=0, atol=1e-12)


def test_megamat_draws_identity_and_resamples(monkeypatch):
    tabs = {st: [_table(seed=i)] for i, st in enumerate(S.STAGES)}
    monkeypatch.setattr(G, '_split', lambda st: {'a': (0, 1), 'b': (2, 3)})
    names = ['family', 'x', 'y']
    for gate in ('strength', 'strength_sharing'):
        one = S.megamat_draw_values(gate, 'b', names, identity=True, tables=tabs)
        per = []
        for st in S.STAGES:
            t = tabs[st][0]
            mp = S._rows_of(t, 'sub:2-3', None, T)
            e = G.gate_error(P.part_view(t.fly_parts, mp, t.odors, views=G.gate_views(gate),
                                         fly_weights=np.array([0, 0, 0.5, 0.5]), whole=True).errors, gate)
            per.append(e)
        E = pd.Series(np.sqrt(np.mean([x.to_numpy() ** 2 for x in per], axis=0)), index=per[0].index)
        want = [np.mean([E[(n, w)] for w in T]) for n in names]
        assert np.allclose(one[0], want, rtol=0, atol=1e-12)
        dr = S.megamat_draw_values(gate, 'b', names, n_boot=50, tables=tabs)
        assert dr.shape == (50, 3) and np.isfinite(dr).all()
        # a resample within the half draws only the half's flies: never flies 0 or 1
        rng = np.random.default_rng(0)
        assert set(np.unique(S.half_draws((2, 3), rng, 100))) <= {2, 3}


def _record(table='E139', arm='K_inhadd1000', name='E139:K_inhadd1000'):
    cmp = dict(complete=True, change=-0.1, se=0.01, spread=0.02)
    rec = dict(megamat=cmp, stages={s: cmp for s in S.STAGES}, panels={k: cmp for k in B.HOLDS_PANELS},
               panels_beside={k: cmp for k in B.BESIDE_PANELS}, cls='megamat only', reasons=[])
    return B.ClassRecord(table, arm, name, name, tuple(T), 'b', rec)


def test_step5_marks_a_missing_source_as_missing(tmp_path):
    src = S.Sources(results=tmp_path / 'results')
    (tmp_path / 'results').mkdir()
    cr = _record()
    row = S.carries_row(cr, 'strength_sharing', 'holds', src)
    assert row['wording'] == 'would hold under strength with sharing'
    for col in ('scored_source', 'price_source', 'low_source', 'scales_source', 'bouton_share_source', 'bands_source',
                'by_variant_source'):
        if col == 'scored_source':
            continue                                    # the record itself carries its strength parts as scored
        assert str(row[col]).startswith(S.MISSING), col
    assert row['price_value'] is None and row['low_on'] is None and row['megamat_fixed_thr'] is None
    assert row['bouton_share_megamat'] is None and row['band_rate_on'] is None
    assert row['scored_megamat_change'] == pytest.approx(-0.1) and row['scored_megamat_bar'] == pytest.approx(0.02)
    # a source that exists is read and named; one that lacks the setting stays missing
    d = tmp_path / 'results' / 'E139_normalization_ladder'
    d.mkdir()
    pd.DataFrame([dict(arm='K_inhadd1000', stage='calyx', panel='megamat', condition='on', half='held',
                       statistic='bouton_share_mean', value=0.7)]).to_csv(d / 'writeup_values.csv', index=False)
    pd.DataFrame([dict(variant='B_inhadd1000', source='E139:beside', low_on=0.006)]).to_csv(
        d / 'score_beside_extended.csv', index=False)
    pd.DataFrame([dict(tag=f't{w}', variant='K_inhadd1000', panel='megamat', wiring=w, fixed_thr=50.0 + i,
                       wAPLKC_scale=0.2, at_bound_thr=False, at_bound_apl=False) for i, w in enumerate(T)]).to_csv(
        d / 'reads_h_l.csv', index=False)
    row = S.carries_row(cr, 'sharing', 'holds', S.Sources(results=tmp_path / 'results'))
    assert row['bouton_share_megamat'] == pytest.approx(0.7) and row['bouton_share_source'].endswith(
        'writeup_values.csv')
    assert row['low_on'] is None and row['low_source'].startswith(S.MISSING)
    assert row['megamat_fixed_thr'] == pytest.approx(51.5) and row['megamat_n_wirings'] == 4
    assert row['megamat_at_bound'] is False and row['apl16_fixed_thr'] is None
    assert row['wording'] == 'would hold under sharing alone'


def test_step5_takes_only_holds_under_other_gates(tmp_path):
    (tmp_path / 'results').mkdir()
    cr = _record()
    rows = pd.DataFrame([dict(gate=g, table=cr.table, arm=cr.arm, cls=c) for g, c in
                         (('strength', 'holds'), ('strength_sharing', 'holds'), ('sharing', 'megamat only'))])
    df = S.step5(rows, [cr], S.Sources(results=tmp_path / 'results'))
    assert df['gate'].tolist() == ['strength_sharing'] and df['key'].iloc[0].isascii()


def test_check_lock():
    lock = dict(gates=list(S.GATES), adopted=S.ADOPTED, kiwi_beside=G.KIWI_BESIDE,
                thresholds=dict(improve_se=float(B._e136().IMPROVE_SE)),
                definitions=dict(megamat_pick="the setting that megamat's stage error under the gate puts lowest "
                                              'among the nine'))
    S.check_lock(lock)
    with pytest.raises(ValueError):
        S.check_lock(dict(lock, gates=['strength', 'sharing']))
    with pytest.raises(ValueError):
        S.check_lock(dict(lock, thresholds=dict(improve_se=3.0)))
    committed = G.LOCK_COPY
    if committed.exists():                        # the committed lock agrees with this module's constants
        S.check_lock(json.loads(committed.read_text()))


def test_jsonable_and_outputs_named():
    assert S._jsonable({'a': np.float64(np.nan), 'b': [np.int64(2), np.bool_(True)]}) == {'a': None, 'b': [2, True]}
    assert set(S.OUTPUTS) == {'picks', 'places', 'agreement', 'carries', 'classes', 'provenance'}
    assert all(v.isascii() for v in S.OUTPUTS.values())


def test_score_steps_4_5_end_to_end_on_planted_values(tmp_path, monkeypatch):
    """The score's whole path on planted values: the picks, "found again", (f), the agreement and step 5, written to a
    planted results folder."""
    (tmp_path / 'results').mkdir()
    monkeypatch.setitem(G.DIRS, 'results', tmp_path / 'out')
    recs = [_record('E139', f'a{i}', n) for i, n in enumerate(S.NINE)]
    monkeypatch.setattr(G, 'require_step0', lambda: dict(no_class_records=[], time='planted'))
    monkeypatch.setattr(G, 'class_records', lambda tables=None: recs)
    monkeypatch.setattr(G, 'values_under', lambda g, assign=None, src=None: _values())
    rows = [dict(key=f'{cr.key}__{g}', gate=g, table=cr.table, arm=cr.arm, name=cr.name,
                 cls='holds' if cr.name == S.NINE[1] else 'megamat only') for g in S.GATES for cr in recs]
    monkeypatch.setattr(S, 'gate_classes', lambda values, records, no_class=(): pd.DataFrame(rows))

    def mse(gate, half, names=None, wirings=T, odors=None):
        v = pd.Series({n: 1.0 + 0.01 * i for i, n in enumerate(S.NINE)})
        v[S.NINE[1]], v[S.FAMILY] = 0.9, 1.1
        return v
    monkeypatch.setattr(G, 'megamat_stage_error', mse)
    rng = np.random.default_rng(0)
    base = np.arange(len(S.SETS['all']), dtype=float)
    monkeypatch.setattr(S, 'megamat_draw_values', lambda g, h, names, n_boot=S.N_BOOT, identity=False, **k:
                        base[None, :] + (0 if identity else rng.normal(0, 0.5, (n_boot, len(base)))))
    monkeypatch.setattr(S, 'heldout_draw_values', lambda g, r, names, kind, n_boot=S.N_BOOT, identity=False, **k:
                        base[None, :] + (0 if identity else rng.normal(0, 0.5, (n_boot if kind == 'resamples' else 6,
                                                                                 len(base)))))
    monkeypatch.setattr(S, 'read_by_halves', lambda: ('validation2/k',))
    real = S.Sources
    monkeypatch.setattr(S, 'Sources', lambda: real(results=tmp_path / 'results'))
    lock = dict(gates=list(S.GATES), adopted=S.ADOPTED, kiwi_beside=G.KIWI_BESIDE, sha256='planted')
    res = S.score_steps_4_5(lock, n_boot=40, log=lambda *a: None)
    assert res['outcomes'] == ['f'] and res['outcome_f'].startswith('(f) holds')
    assert res['classes']['strength_sharing']['picks'] == {'a': S.NINE[1], 'b': S.NINE[1]}
    assert res['classes']['sharing']['holds_carried'] == [f'{recs[1].key}__sharing']
    out = tmp_path / 'out'
    for k, f in S.OUTPUTS.items():
        assert (out / f).exists(), f
    ag = pd.read_csv(out / S.OUTPUTS['agreement'])
    assert len(ag) == len(S.GATES) * 2 * 2 * len(S.HELDOUT_READINGS) and set(ag['agreement']) == {'agree'}
    assert set(ag.loc[ag['reading'] == 'validation2/k', 'draws_heldout']) == {'halves'}
    assert ag.loc[ag['gate'] == 'sharing', 'wording'].iloc[0] == G.wording('agree', 'sharing')
    c5 = pd.read_csv(out / S.OUTPUTS['carries'])
    assert sorted(c5['gate']) == ['sharing', 'strength_sharing']
    assert c5['price_source'].str.startswith(S.MISSING).all()
    js = json.loads((out / S.OUTPUTS['classes']).read_text())
    assert js['outcomes'] == ['f'] and js['lock_sha256'] == 'planted'
    pv = json.loads((out / S.OUTPUTS['provenance']).read_text())
    assert pv['script'] == S.SCRIPT and 'queue_commit' in pv
    for f in ('picks', 'places', 'agreement', 'carries'):
        k = pd.read_csv(out / S.OUTPUTS[f])['key']
        assert k.is_unique and all(str(x).isascii() for x in k)
