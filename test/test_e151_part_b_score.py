"""Tests of experiments/E151_part_b_score.py on planted values (no simulation); the last test reads the shared
directory's saved runs, as E150's part-B score test does."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E147_megamat_input_flies as M
from experiments import E150_heldout_panels_calyx as D
from experiments import E150_input_flies as I
from experiments import E151_part_b_score as S
from experiments import E151_validation2_other_flies as P
from kcq import harness as H
from kcq import population_fit as PF

ODORS = ['a', 'b', 'c', 'd']
HELD = dict(rate_on=0.05, frac_on_target=0.05, rate_off=0.11, frac_off_target=0.11, at_bound_thr=False,
            at_bound_apl=False)
PARTS = ('strength/rate', 'sharing/who', 'breadth/bins')


def not_implemented(*args, **kwargs):
    raise NotImplementedError


def reference(unit=0.5):
    """Flies whose mean part is 1 on every entry of three parts, one per view, with a one-fly unit of `unit`."""
    return PF.FlyReference(parts={}, mean={p: pd.Series(1.0, index=ODORS) for p in PARTS},
                           one_fly={p: unit for p in PARTS}, flies=['x', 'y'], odors=ODORS)


def planted_side(offsets, prefix='m'):
    """A Side from {(wiring, fly): offset}: each model fly's parts are 1 + offset on every entry, so that its error on
    each view is 2 |offset|."""
    items = list(offsets.items())
    tags = [f'{prefix}_{f}_{w}' for (w, f), _ in items]
    rows = np.array([np.full(len(ODORS), 1.0 + d) for _, d in items])
    return M.Side(('kc_soma', 'validation2', 'on'), reference(), tags, [w for (w, _), _ in items],
                  [f for (_, f), _ in items], {p: rows for p in PARTS})


def comparison(changes, arm=1.1, spread=0.04):
    ch = [float(c) for c in changes]
    return dict(n=len(ch), complete=True, changes=ch, change=float(np.mean(ch)), se=spread / 2, spread=spread,
                arm=arm, ref=1.0, improves=False, worse_than_spread=False)


def test_the_nine_and_their_sources():
    """The nine are disco's NINE_PART_B; the six's records and lab runs are disco's `setting_source`, F, K and A1's
    E150's; the lab runs are E150's set at pn_inhadd 1000; the contrasts are the eight against F and the two against B."""
    assert set(S.NINE) == set(P.NINE_PART_B) and len(S.NINE) == 9
    exp = {'E139': S.E139, 'E141': S.E141}
    for s in P.PART_B_SETTINGS:
        e, arm = P.setting_source(s)
        assert S.SCORED_RECORD[s] == (exp[e], arm) and S.LAB_SETTING[s] == f'{e}:{arm}'
    assert S.E150_NAME == {'F': 'F1000', 'K': 'K1000', 'A1': 'A1'}
    for name, src in S.E150_NAME.items():
        assert S.SCORED_RECORD[name] == I.SCORED_RECORD[src] and S.LAB_SETTING[name] == I.LAB_SETTING[src]
    assert set(S.LAB_SETTING.values()) == set(D.SETS['inhadd1000'])
    names = [c for c, _, _ in S.CONTRASTS]
    assert len(names) == 10 and {c for c in names if c.endswith('_minus_F')} == {f'{x}_minus_F' for x in S.NINE
                                                                                   if x != 'F'}
    assert S.DOSE in names and 'D1.8_minus_B' in names and 'K_minus_F' in names
    assert S.READING == 'kc_soma/validation2/on' and S.SPREAD_KEY == 'validation2/validation2/on'


def test_points_from_planted_rows():
    """E151's rows by disco's tags (the identity fly in step 6), E150's F1000, K1000 and A1 on validation2 by E150's,
    renamed F, K and A1; other rows dropped."""
    r151 = pd.DataFrame([dict(tag='B_validation2_f0_P3', **HELD), dict(tag='D5.8_validation2_f1_M2', **dict(HELD, rate_on=0.04)),
                         dict(tag='S_validation2_zero_P3', **HELD), dict(tag='F1000_validation2_f0_P3', **HELD),
                         dict(tag='junk', **HELD)])
    r150 = pd.DataFrame([dict(tag='F1000_validation2_f0_P3', **HELD), dict(tag='K1000_validation2_f2_P4', **HELD),
                         dict(tag='A1_validation2_f1_M3', **HELD), dict(tag='A1_mixtures_f0_P3', **HELD),
                         dict(tag='family_validation2_f0_P3', **HELD), dict(tag='family_validation2_zero_P3', **HELD)])
    p = S.points(r151, r150).set_index('tag')
    assert list(p.index) == ['B_validation2_f0_P3', 'D5.8_validation2_f1_M2', 'S_validation2_zero_P3',
                             'F1000_validation2_f0_P3', 'K1000_validation2_f2_P4', 'A1_validation2_f1_M3']
    assert list(p.setting) == ['B', 'D5.8', 'S', 'F', 'K', 'A1']
    assert list(p.source) == ['E151'] * 3 + ['E150'] * 3
    assert list(p.src_setting) == ['B', 'D5.8', 'S', 'F1000', 'K1000', 'A1']
    assert list(p.step) == [7, 7, 6, 7, 7, 6] and list(p.identity) == [False, False, True, False, False, False]
    assert list(p.held) == [True, False, True, True, True, True]
    assert p.loc['K1000_validation2_f2_P4', 'group'] == 'K/validation2'
    assert S.points(None, pd.DataFrame()).empty and list(S.points(None, None).columns) == list(S.POINT_COLUMNS)


def test_planned_tags_and_run_dirs(tmp_path, monkeypatch):
    """The six's planned reads are disco's step 7 (24 each, on T); F, K and A1's are E150's `planned_tags`; each read's
    run folders are its source's."""
    b = S.planned_tags('B')
    assert len(b) == 24 and {P.parse_tag(t)[3] for t in b} == set(S.T_WIRINGS)
    monkeypatch.setattr(I, 'planned_tags', lambda s, inp: {f'{s}:{inp}'})
    assert S.planned_tags('F') == {'F1000:validation2'} and S.planned_tags('A1') == {'A1:validation2'}
    for mod, k in ((D, '150'), (P, '151')):
        monkeypatch.setitem(mod.DIRS, 'local', tmp_path / f'l{k}')
        monkeypatch.setitem(mod.DIRS, 'archive', tmp_path / f'a{k}')
    pts = S.points(pd.DataFrame([dict(tag='G_validation2_f3_M2', **HELD)]),
                   pd.DataFrame([dict(tag='F1000_validation2_f0_P3', **HELD)]))
    rows = pts.to_dict('records')
    assert S.run_dirs(rows[0]) == [tmp_path / 'l151' / 'step7' / 'G' / 'validation2' / 'M2' / 'f3',
                                   tmp_path / 'a151' / 'step7' / 'G' / 'validation2' / 'M2' / 'f3']
    assert S.run_dirs(rows[1])[1] == tmp_path / 'a150' / 'step7' / 'F1000' / 'validation2' / 'P3' / 'f0'
    assert S.available(pts).empty
    d = S.run_dirs(rows[1])[1]
    d.mkdir(parents=True)
    (d / 'F1000_validation2_f0_P3_run.json').write_text('{}')
    assert list(S.available(pts).tag) == ['F1000_validation2_f0_P3']


def planted_pops(pop, lab, unclassed=()):
    return pd.DataFrame([dict(setting=s, strength_population=pop[i], strength_lab_common=lab[i],
                              scored_mean_T=lab[i] + 0.01, sharing_population=1.0 + 0.1 * i,
                              sharing_lab_common=1.0 + 0.1 * i, breadth_population=0.5, breadth_lab_common=0.5,
                              all_views_population=pop[i], all_views_lab_common=lab[i], no_class=s in unclassed,
                              stand_in='no class' if s in unclassed else 'a fair stand-in')
                         for i, s in enumerate(S.NINE)])


def test_order_agreement():
    """ρ over the nine between the populations and the wirings' mean views at the lab's input: 1 for the same order,
    0.85 with two swaps of ranks two apart (it stands), 0.7 with one more swap of ranks three apart (it turns), and no
    class when one of the nine has none."""
    lab = np.linspace(1.2, 1.0, 9)
    o, tab = S.order_agreement(planted_pops(lab - 0.1, lab))
    assert o['rho'] == pytest.approx(1.0) and o['cls'] == S.ORDER_CLASSES[0] and o['n'] == 9
    assert o['order_population'] == o['order_lab'] == list(S.NINE)[::-1] == o['order_as_scored']
    assert o['rho_views']['all_views'] == pytest.approx(1.0) and np.isnan(o['rho_views']['breadth'])
    assert list(tab.rank_population) == list(range(9, 0, -1)) and tab.classed.all()
    perm = lab.copy()
    perm[[0, 2]], perm[[3, 5]] = perm[[2, 0]], perm[[5, 3]]
    o = S.order_agreement(planted_pops(perm, lab))[0]
    assert o['rho'] == pytest.approx(1 - 6 * 16 / 720) and o['cls'] == S.ORDER_CLASSES[0]
    perm[[1, 4]] = perm[[4, 1]]
    o = S.order_agreement(planted_pops(perm, lab))[0]
    assert o['rho'] == pytest.approx(1 - 6 * 34 / 720) and o['cls'] == S.ORDER_CLASSES[1]
    out = S.outcomes(o, {}, [])
    assert out['h'] is True and out['h_class'] == 'the order turns' and out['i'] is None and out['j'] is False
    o = S.order_agreement(planted_pops(lab - 0.1, lab, unclassed=('G',)))[0]
    assert o['cls'] == 'no class' and o['unclassed'] == ['G'] and o['rho'] == pytest.approx(1.0)
    assert S.outcomes(o, {}, [])['h'] is None


def test_contrasts_paired_by_model_fly():
    """Each contrast's change model fly by model fly against its counterpart as scored (the difference of the two
    settings' per-wiring changes): the dose stands when D5.8 is lower than B on every model fly by more than twice the
    standard error, and not when the two are equal; no class when either population has none."""
    ws, fl = list(S.T_WIRINGS), [f'f{j}' for j in range(6)]
    rng = np.random.default_rng(1)
    level = {s: 0.05 + 0.01 * i for i, s in enumerate(S.NINE)}           # error 2 * level
    level['D5.8'] = level['B'] - 0.03
    sides = {s: planted_side({(w, f): level[s] + 0.002 * k + 0.0005 * rng.standard_normal()
                              for k, w in enumerate(ws) for f in fl}, prefix=s) for s in S.NINE}
    cmps = {s: comparison([2 * level[s] - 0.1 + 0.001 * k for k in range(4)]) for s in S.NINE}
    pops = planted_pops(np.ones(9), np.ones(9))
    paired, rows = S.contrasts(sides, cmps, pops)
    assert list(rows.contrast) == [c for c, _, _ in S.CONTRASTS]
    for c, a, b in S.CONTRASTS:
        assert paired[c]['mean_change'] == pytest.approx(2 * (level[a] - level[b]), abs=0.002)
        assert paired[c]['scored_change'] == pytest.approx(cmps[a]['change'] - cmps[b]['change'], abs=1e-12)
        assert paired[c]['n'] == 24 and paired[c]['a'] == a and paired[c]['b'] == b
    dose = paired[S.DOSE]
    assert dose['mean_change'] == pytest.approx(-0.06, abs=0.002) and dose['stands'] and dose['turns'] is False
    assert S.outcomes(dict(cls=S.ORDER_CLASSES[0]), paired, [])['i'] is False
    b = sides['B']                      # D5.8 equal to B on every model fly: no change, so it does not stand
    sides['D5.8'] = M.Side(b.key, b.ref, [t.replace('B', 'D5.8') for t in b.tags], b.wiring, b.fly, b.arrays)
    paired = S.contrasts(sides, cmps, pops)[0]
    assert not paired[S.DOSE]['stands'] and S.outcomes(dict(cls=S.ORDER_CLASSES[0]), paired, [])['i'] is True
    paired = S.contrasts(sides, cmps, planted_pops(np.ones(9), np.ones(9), unclassed=('B',)))[0]
    assert paired[S.DOSE]['stands'] is None and paired['B_minus_F']['no_class'] and paired['K_minus_F']['stands'] \
        is not None
    assert S.outcomes(dict(cls='no class'), paired, [])['i'] is None
    paired = S.contrasts({k: v for k, v in sides.items() if k != 'G'}, cmps, pops)[0]
    assert paired['G_minus_F']['n'] == 0 and paired['G_minus_F']['stands'] is None


def test_outcome_letters():
    o = S.outcomes(dict(cls=S.ORDER_CLASSES[1], rho=0.5, order_population=['S'], order_lab=['F']),
                   {S.DOSE: dict(stands=False, mean_change=-0.01)}, ['the identity run of B'])
    letters = S.outcome_letters(o)
    assert list(letters) == ['h', 'i', 'j'] and letters['h']['h_rho'] == 0.5
    assert letters['j']['j_what'] == ['the identity run of B'] and letters['i']['i_contrast'] == S.DOSE
    o = S.outcomes(dict(cls=S.ORDER_CLASSES[0], rho=0.9), {S.DOSE: dict(stands=True)}, [])
    assert S.outcome_letters(o) == {} and o['h'] is False and o['i'] is False and o['j'] is False


def planted_run(counts):
    resp = (counts > 1).astype(float)
    return SimpleNamespace(conditions={c: dict(spike_counts=counts.copy(), responses=resp.copy()) for c in ('on', 'off')})


def test_identity_runs(monkeypatch):
    """An identity read is compared with the setting's lab run on P3 entry by entry: 0 differing passes, one differing
    count fails, other odors give -1; a missing identity read or lab run leaves it unread (None)."""
    counts = pd.DataFrame(np.arange(12.0).reshape(3, 4), columns=ODORS)
    ref = planted_run(counts)
    assert S.differing(planted_run(counts), ref)['passed']
    c2 = counts.copy()
    c2.iloc[0, 0] = 99
    d = S.differing(planted_run(c2), ref)
    assert not d['passed'] and d['differing_spike_counts_on'] == 1 and d['differing_responses_off'] == 1
    assert S.differing(planted_run(counts.rename(columns={'a': 'z'})), ref)['differing_spike_counts_on'] == -1
    pts = S.points(pd.DataFrame([dict(tag='B_validation2_zero_P3', **HELD)]), None)
    lab = {'lab_B_validation2_P3': ('P3', 'lab', ref), 'lab_B_validation2_P4': ('P4', 'lab', planted_run(c2))}
    monkeypatch.setattr(S, 'load_point', lambda r: planted_run(counts))
    r = S.identity_run(pts, 'B', lab)
    assert r['passed'] and r['tag'] == 'B_validation2_zero_P3'
    assert S.identity_run(pts, 'G', lab)['passed'] is None
    assert S.identity_run(pts, 'B', {})['passed'] is None
    monkeypatch.setattr(S, 'load_point', lambda r: None)
    assert S.identity_run(pts, 'B', lab)['why'] == 'the identity run is not saved'


def test_inputs_against_the_lock(tmp_path, monkeypatch):
    """A read passes on the lock's hash of its input fly (the identity fly's zero-deviation input), or on its saved input
    within E147's INPUT_ATOL; otherwise, or with another fly's variant, it is bad. E150's committed lock holds the six
    flies' and the zero input's hashes; E151's lock, where it holds its own, must agree."""
    for mod, k in ((D, '150'), (P, '151')):
        monkeypatch.setitem(mod.DIRS, 'local', tmp_path / f'l{k}')
        monkeypatch.setitem(mod.DIRS, 'archive', tmp_path / f'a{k}')
    frame = pd.DataFrame(np.arange(6.0).reshape(3, 2), index=['g1', 'g2', 'g3'], columns=['o1', 'o2'])
    monkeypatch.setattr(I, 'input_fly', lambda fly, inp, variant=I.DEVIATION, F=None: frame + int(fly[1:]))
    monkeypatch.setattr(I, 'zero_deviation_input', lambda inp: frame - 1)
    sha = {f: I.frame_sha256(frame + int(f[1:])) for f in ('f0', 'f1', 'f2', 'f3')}
    want = {('validation2', 'f0'): sha['f0'], ('validation2', 'f2'): sha['f2'], ('validation2', 'f3'): sha['f3'],
            ('validation2', 'zero'): I.frame_sha256(frame - 1)}
    rows = [dict(tag='B_validation2_f0_P3', input_sha256=sha['f0']),
            dict(tag='B_validation2_f1_P3', input_sha256=sha['f1']),
            dict(tag='B_validation2_f2_P3', input_sha256='other'),
            dict(tag='B_validation2_f3_P3', input_sha256='other'),
            dict(tag='B_validation2_f0_P4', input_sha256=sha['f0'], input_variant='zero'),
            dict(tag='B_validation2_zero_P3', input_sha256=I.frame_sha256(frame - 1), input_variant='zero')]
    pts = S.points(pd.DataFrame(rows), pd.DataFrame([dict(tag='K1000_validation2_f3_M2', input_sha256=sha['f3'])]))
    d = S.run_dirs(pts.iloc[2].to_dict())[0]
    (frame + 2 + 1e-13).to_parquet(d / 'B_validation2_f2_P3_orn.parquet')
    bad, info = S.check_inputs(pts, want)
    assert sorted(bad) == ['B_validation2_f0_P4', 'B_validation2_f3_P3']
    assert info['n_bitwise'] == 4 and info['n_within_atol'] == 1 and 0 < info['max_abs_diff'] <= M.INPUT_ATOL
    w, inf = S.expected_inputs({})
    lock150 = json.loads(D.LOCK_COPY.read_text())['input_flies']['validation2']
    assert {f for (_, f) in w} == set(lock150['inputs_sha256']) | {'zero'} and inf['e151_lock_agrees'] is None
    assert w[('validation2', 'f0')] == lock150['inputs_sha256']['f0']
    own = dict(inputs_sha256=dict(lock150['inputs_sha256']), zero_deviation_sha256=lock150['zero_deviation_sha256'])
    assert S.expected_inputs(dict(input_flies=dict(validation2=own)))[1]['e151_lock_agrees'] is True
    assert S.expected_inputs(dict(part_b=dict(input_flies=own)))[1]['e151_lock_agrees'] is True     # E151's form
    lock151 = json.loads(P.LOCK_COPY.read_text())
    assert S.expected_inputs(lock151)[1] == dict(inf, e151_lock_hashes=7, e151_lock_agrees=True)
    own['inputs_sha256']['f1'] = 'other'
    assert S.expected_inputs(dict(part_b=dict(input_flies=dict(validation2=own))))[1]['e151_lock_agrees'] is False


def test_path_identity_rows():
    """The lab runs read here against the experiments' per-wiring scores, the class records' means over T, E150's
    part-A views and (F, K and A1) E150's wirings' mean views: all within IDENTITY_TOL passes; one wiring off by 1e-6,
    a view E150 has and here does not, or fewer than four wirings fails."""
    ws = list(S.T_WIRINGS)
    lev = {s: 0.05 + 0.01 * i for i, s in enumerate(S.NINE)}
    sides = {s: planted_side({(w, 'lab'): lev[s] + 0.002 * k for k, w in enumerate(ws)}, prefix=f'lab_{s}')
             for s in S.NINE}
    err = {s: np.array([2 * (lev[s] + 0.002 * k) for k in range(4)]) for s in S.NINE}
    cmps = {s: dict(arm=float(err[s].mean())) for s in S.NINE}
    panels = {e: pd.DataFrame([dict(arm=arm, wiring=w, view_strength=err[s][k]) for s, (ee, arm) in
                               S.SCORED_RECORD.items() if ee == e for k, w in enumerate(ws)])
              for e in (S.E136, S.E139, S.E141)}
    part_a = pd.DataFrame([dict(name=S.LAB_SETTING[s], wiring=w, strength=err[s][k], sharing=err[s][k],
                                breadth=err[s][k], all=err[s][k]) for s in S.NINE for k, w in enumerate(ws)])
    common = {s: 2 * (lev[s] + 0.003) for s in S.NINE}
    pops = pd.DataFrame([dict(population=f'{src}/validation2', reading=S.READING,
                              **{f'{v}_lab_common': common[s] for v in S.VIEWS}) for s, src in S.E150_NAME.items()])
    t = S.path_identity_rows(sides, cmps, panels, part_a, pops).set_index('setting')
    assert t.ok.all() and list(t.n_checks) == [4 if s in S.E150_NAME else 3 for s in S.NINE]
    assert t.loc['F', 'strength_common_here'] == pytest.approx(common['F'])
    panels[S.E141].loc[0, 'view_strength'] += 1e-6
    t = S.path_identity_rows(sides, cmps, panels, part_a, pops).set_index('setting')
    assert not t.loc['D1.8', 'ok'] and t.drop('D1.8').ok.all()               # the first of E141's rows
    one = dict(sides, G=planted_side({('P3', 'lab'): lev['G']}, prefix='lab_G'))
    assert not S.path_identity_rows(one, cmps, None, None, None).set_index('setting').loc['G', 'ok']
    strength_only = M.Side(sides['N'].key, sides['N'].ref, sides['N'].tags, sides['N'].wiring, sides['N'].fly,
                           {'strength/rate': sides['N'].arrays['strength/rate']})
    t = S.path_identity_rows(dict(sides, N=strength_only), cmps, None, part_a, None).set_index('setting')
    assert not t.loc['N', 'ok'] and np.isinf(t.loc['N', 'max_view_diff_part_a']) and t.loc['K', 'ok']
    assert not S.path_identity_rows({}, cmps).ok.any()


def test_e150_reads_identity(tmp_path, monkeypatch):
    """F, K and A1's populations and K minus F against E150's part-B tables: equal passes, a difference fails, no tables
    gives None."""
    monkeypatch.setitem(S.DIRS, 'e150', tmp_path)
    vals = {f'{v}_{x}': 1.0 + 0.1 * j for j, (v, x) in enumerate((v, x) for v in S.VIEWS
                                                                  for x in ('population', 'lab_common'))}
    pops = pd.DataFrame([dict(setting=s, n_model_flies=24, **vals) for s in S.NINE])
    kf = dict(n=24, mean_change=-0.118, se=0.016)
    assert S.e150_reads_identity(pops, {'K_minus_F': kf})['ok'] is None
    pd.DataFrame([dict(population=f'{src}/validation2', reading=S.READING, n_model_flies=24, **vals)
                  for src in S.E150_NAME.values()]).to_csv(tmp_path / 'score_part_b_populations.csv', index=False)
    pd.DataFrame([dict(change='K_minus_F', reading=S.READING, **kf)]).to_csv(tmp_path / 'score_part_b_paired.csv',
                                                                            index=False)
    r = S.e150_reads_identity(pops, {'K_minus_F': kf})
    assert r['ok'] is True and set(r) == {'F', 'K', 'A1', 'K_minus_F', 'ok'}
    assert S.e150_reads_identity(pops, {'K_minus_F': dict(kf, mean_change=-0.1)})['ok'] is False
    p2 = pops.copy()
    p2.loc[p2.setting == 'A1', 'breadth_population'] += 1e-6
    assert S.e150_reads_identity(p2, {})['ok'] is False


class PlantedSetRun:
    """A run whose views at each set are given (for the planted `read_run_at_set`)."""

    def __init__(self, offset):
        self.offset = offset

    def views(self, s):
        return {p: pd.Series(1.0 + self.offset[s], index=ODORS) for p in PARTS}


def test_sets_beside(monkeypatch):
    """The populations and the wirings' mean views at each set: the runs' mean views scored with the set's reference,
    the order of the nine and its ρ with the six's as scored and with set k read alike; a set whose reading fails is
    dropped and said why; disco's functions not implemented skip every set."""
    monkeypatch.setattr(P, 'set_reading', not_implemented)
    ctx = S.SetViews()
    assert ctx.readings == {} and set(ctx.why) == set(S.SETS_READ) and 'not implemented' in ctx.why['i']
    df, summ = S.sets_rows(ctx, pd.DataFrame())
    assert df.empty and summ['skipped'] == ctx.why
    refs = {'k': reference(0.5), 'i': reference(0.25), 'j': reference(0.5)}
    monkeypatch.setattr(P, 'set_reading', lambda s, odors=None, half=None: P.SetReading(s, (), tuple(ODORS), None,
                                                                                        None, refs[s]))

    def read(run, wiring, reading):
        if reading.set_name == 'j' and run.offset.get('fail'):
            raise ValueError('planted')
        v = run.views(reading.set_name)
        return v, PF.score_views(v, reading.ref)

    monkeypatch.setattr(P, 'read_run_at_set', read)
    ctx = S.SetViews()
    lev = {s: 0.05 + 0.01 * i for i, s in enumerate(S.NINE)}
    six = {}
    for s in S.NINE:
        offs = [lev[s] + 0.002 * k for k in range(4)]
        for k, w in enumerate(S.T_WIRINGS):
            for f in ('f0', 'f1'):
                ctx.read(s, 'population', f'{s}_{f}_{w}', w, f,
                         PlantedSetRun(dict(k=offs[k], i=offs[k] if s != 'S' else 0.2, j=offs[k])))
            ctx.read(s, 'lab', f'lab_{s}_{w}', w, 'lab', PlantedSetRun(dict(k=offs[k] + 0.001, i=offs[k], j=offs[k])))
        m = float(np.mean(offs))
        six[s] = {**{f'{v}_population': m / 0.5 for v in S.VIEWS}, **{f'{v}_lab_common': (m + 0.001) / 0.5
                                                                   for v in S.VIEWS}}
    six = pd.DataFrame(six).T
    df, summ = S.sets_rows(ctx, six)
    k = df[(df['set'] == 'k') & (df['kind'] == 'population')].set_index('setting')
    assert np.allclose(k.strength.reindex(list(S.NINE)), six.strength_population.reindex(list(S.NINE)), atol=1e-12)
    assert (k.n_runs == 8).all() and 'rho_population_vs_k_own_strength' not in summ['sets']['k']
    i = summ['sets']['i']
    assert i['order_population'] == ['F', 'B', 'G', 'D1.8', 'K', 'N', 'A1', 'D5.8', 'S']
    assert i['rho_population_vs_six_strength'] == pytest.approx(1.0) and i['rho_lab_vs_six_strength'] == pytest.approx(1.0)
    assert i['rho_population_vs_k_own_strength'] == pytest.approx(1.0) and i['rho_lab_vs_k_own_strength'] == \
        pytest.approx(1.0)
    pi = df[(df['set'] == 'i') & (df['kind'] == 'population')].set_index('setting')
    assert pi.loc['S', 'strength'] == pytest.approx(0.2 / 0.25) and pi.loc['S', 'rank_strength'] == 9
    assert summ['sets']['j']['rho_population_vs_lab_strength'] == pytest.approx(1.0)
    six2 = six.copy()
    six2.loc['F', 'strength_population'] = 9.0                  # F last at the six: the sets' orders no longer agree
    assert S.sets_rows(ctx, six2)[1]['sets']['i']['rho_population_vs_six_strength'] < 0.5
    ctx.read('F', 'population', 'x', 'P3', 'f5', PlantedSetRun(dict(k=0.0, i=0.0, j=0.0, fail=True)))
    assert 'j' not in ctx.readings and 'ValueError' in ctx.why['j'] and set(ctx.views) == {'k', 'i'}


def test_score_with_no_reads_writes_nothing(tmp_path, monkeypatch):
    for mod, k in ((D, '150'), (P, '151')):
        for d in ('results', 'local', 'archive'):
            monkeypatch.setitem(mod.DIRS, d, tmp_path / f'{d}{k}')
    res = S.score_part_b({}, rows=pd.DataFrame(), rows_e150=pd.DataFrame())
    assert res['n_reads'] == 0 and res['written'] is False and res['files'] == []
    res = S.score_part_b({}, rows=pd.DataFrame([dict(tag='B_validation2_f0_P3', **HELD)]), rows_e150=pd.DataFrame())
    assert res['n_reads'] == 0 and not list((tmp_path / 'results151').glob('score_part_b*'))


def _shared_runs_reachable():
    try:
        return (H.results_dir(S.E139) / 'classes.json').exists() and (H.results_dir(S.E141) / 'classes.json').exists()
    except Exception:
        return False


@pytest.mark.skipif(not _shared_runs_reachable(), reason='the shared directory is not mounted')
def test_score_on_planted_reads(tmp_path, monkeypatch):
    """The score end to end on planted reads (the shared directory's saved runs): every model fly is its setting's saved
    run at the lab's input on its wiring, so each population is the lab's (a fair stand-in, no input-fly term), the
    order's ρ is 1 and it stands, each contrast's change is the scored one to 1e-12, the identity runs and the path
    pass, and no outcome applies; then a planned read with no row takes G's class and the order's."""
    from experiments import E136_stage_population_fit as E136m
    # E143's `setting_runs` registers E139's and E141's variants with E136 and leaves them there: keep them out of the
    # tests that run after this one (hal's runner's tests register E141's arms themselves)
    monkeypatch.setattr(E136m, 'VARIANT_LOADERS', dict(E136m.VARIANT_LOADERS))
    for mod, k in ((D, '150'), (P, '151')):
        for d in ('results', 'local', 'archive'):
            monkeypatch.setitem(mod.DIRS, d, tmp_path / f'{d}{k}')
    orig, cache = S.lab_runs, {}

    def lab_runs(setting, wirings=S.T_WIRINGS):
        if setting not in cache:
            cache[setting] = orig(setting, S.T_WIRINGS)
        runs, rec = cache[setting]
        return ({t: v for t, v in runs.items() if v[0] in wirings}, {w: v for w, v in rec.items() if w in wirings})

    memo, read = {}, I.read_panel_sides

    def read_panel_sides(runs, readings):
        key = (tuple(sorted(runs)), tuple(readings))
        if key not in memo:
            memo[key] = read(runs, readings)
        return memo[key]

    monkeypatch.setattr(S, 'lab_runs', lab_runs)
    monkeypatch.setattr(I, 'read_panel_sides', read_panel_sides)
    monkeypatch.setattr(S, 'load_point', lambda r: next(v[2] for v in lab_runs(r['setting'])[0].values()
                                                       if v[0] == r['wiring']))
    monkeypatch.setattr(S, 'available', lambda pts: pts)
    monkeypatch.setattr(S, 'check_inputs', lambda pts, want: ([], {}))
    monkeypatch.setattr(S, 'e150_reads_identity', lambda pops, paired: dict(ok=None))
    monkeypatch.setattr(P, 'set_reading', not_implemented)
    flies = ('f0', 'f1')
    r151 = [dict(tag=P.point_tag(s, P.IDENTITY_FLY, P.IDENTITY_WIRING)) for s in P.PART_B_SETTINGS]
    r151 += [dict(tag=P.point_tag(s, f, w)) for s in P.PART_B_SETTINGS for w in S.T_WIRINGS for f in flies]
    r151.append(dict(tag=P.point_tag('B', 'f2', 'P3')))                 # unheld: left out and counted
    r151 = pd.DataFrame([dict(r, **HELD) for r in r151])
    r151.loc[r151.tag == 'B_validation2_f2_P3', 'rate_on'] = 0.04
    r150 = pd.DataFrame([dict(tag=D.point_tag(src, 'validation2', f, w), **HELD) for src in S.E150_NAME.values()
                         for w in S.T_WIRINGS for f in flies])
    planted = {}
    for t in pd.concat([r151.tag, r150.tag]):
        p = S.points(pd.DataFrame([dict(tag=t)]), pd.DataFrame([dict(tag=t)]))
        for r in p.to_dict('records'):
            if not r['identity']:
                planted.setdefault(r['setting'], set()).add(t)
    monkeypatch.setattr(S, 'planned_tags', lambda s: set(planted.get(s, set())))
    res = S.score_part_b({'sha256': 'planted'}, rows=r151, rows_e150=r150)
    assert res['written'] and res['n_reads'] == 6 * 9 + 1 and res['n_identity'] == 6 and res['n_reads_e150'] == 24
    assert all(v['passed'] for v in res['identity_runs'].values()) and len(res['identity_runs']) == 6
    assert res['path_identity']['ok'] and res['n_unheld']['B/validation2'] == 1
    pop = pd.read_csv(tmp_path / 'results151' / 'score_part_b_populations.csv').set_index('setting')
    assert list(pop.index) == list(S.NINE)
    for v in S.VIEWS:
        assert np.allclose(pop[f'{v}_population'], pop[f'{v}_lab_common'], atol=1e-12)
    assert (pop.stand_in == 'a fair stand-in').all() and np.allclose(pop.strength_term_input_fly, 0.0, atol=1e-12)
    assert pop.loc['B', 'n_unheld'] == 1 and pop.loc['B', 'n_model_flies'] == 8 and (pop.n_missing == 0).all()
    o = res['order']
    assert o['rho'] == pytest.approx(1.0, abs=1e-12) and o['cls'] == S.ORDER_CLASSES[0] and o['n'] == 9
    assert o['order_population'] == o['order_lab']
    tables = S.class_tables(None)
    cmps = S.scored_comparisons(S.scored_records(tables))
    for c, a, b in S.CONTRASTS:
        p = res['paired'][c]
        sc = I.scored_difference(cmps[a], cmps[b])
        assert p['n'] == 8 and p['mean_change'] == pytest.approx(sc['change'], abs=1e-12)
        assert p['scored_change'] == pytest.approx(sc['change'], abs=1e-12) and p['stands'] is not None
        # the verdicts through the input flies use the paired standard error (over wirings here, every input fly
        # being the lab's), so 'turns' may hold where the scored one floors at half the spread (E150's rule)
        assert p['through'] == I.verdicts(p['mean_change'], p['se'], sc['spread'])
        assert p['se_over_input_flies'] == pytest.approx(0.0, abs=1e-12)
    assert res['paired'][S.DOSE]['stands'] is True
    assert res['outcomes_read']['h'] is False and res['outcomes_read']['i'] is False
    assert res['outcomes_read']['j'] is False and res['outcomes'] == {}
    assert set(res['sets']['skipped']) == set(S.SETS_READ)
    re = pd.read_csv(tmp_path / 'results151' / 'score_part_b_realism.csv')
    reads = re[re.kind == 'read']
    assert len(reads) == 6 * 8 + 1 + 24 and np.allclose(reads[reads.held.astype(bool)].thr_vs_own.astype(float), 1.0)
    for f in ('populations', 'model_flies', 'order', 'paired', 'identity', 'identity_runs'):
        assert (tmp_path / 'results151' / f'score_part_b_{f}.csv').exists()
    assert (tmp_path / 'results151' / 'score_part_b_tables.md').exists() and json.dumps(res)
    # a planned read with no row: G has no class, and with it the order and G's contrast
    planted['G'].add(P.point_tag('G', 'f3', 'P4'))
    res = S.score_part_b({'sha256': 'planted'}, rows=r151, rows_e150=r150)
    pop = pd.read_csv(tmp_path / 'results151' / 'score_part_b_populations.csv').set_index('setting')
    assert pop.loc['G', 'stand_in'] == 'no class' and 'missing' in pop.loc['G', 'no_class_reasons']
    assert pop.loc['K', 'stand_in'] == 'a fair stand-in'
    assert res['order']['cls'] == 'no class' and res['outcomes_read']['h'] is None and res['unclassed'] == ['G']
    assert res['paired']['G_minus_F']['stands'] is None and res['paired'][S.DOSE]['stands'] is True
