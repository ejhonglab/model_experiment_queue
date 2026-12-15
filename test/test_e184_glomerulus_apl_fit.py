"""Tests of experiments/E184_glomerulus_apl_fit.py (E184, the confirming fit of the per-glomerulus gains to and from APL)
on planted values: the entries' weights against kcq/population_fit.py's `score_rows`; the ridge, its strength by
leaving one odor out, the structured, sparse and constrained solutions and the controls on planted maps; the null
round's stop; the launch rule; the classes and the outcome; the profile files in E183's format and the read list; the
lock's record. No model is built or run, and no saved run is read."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E184_glomerulus_apl_fit as M
from kcq import population_fit as P

ODORS = [f'o{i}' for i in range(17)]
STAGES = ('pn_bouton', 'kc_claw', 'kc_soma')
PARTS = ('strength/rate', 'strength/mean')


def planted_entries(rng, n_cols=3, nan_at=()):
    """An Entries frame of three stages x two strength parts x 17 odors, with `n_cols` value columns."""
    rows = []
    for st in STAGES:
        for p in PARTS:
            for o in ODORS:
                rows.append(dict(stage=st, part=p, entry=o, view='strength', odors=o, mean=1.0 + 0.1 * rng.normal(),
                                 unit=0.2 + 0.05 * STAGES.index(st), n_views=1, n_parts=2))
    f = pd.DataFrame(rows).set_index(['stage', 'part', 'entry'])
    for c in range(n_cols):
        v = f['mean'].to_numpy() + 0.3 * rng.normal(size=len(f))
        for i in nan_at:
            v[i] = np.nan
        f[f'w{c}'] = v
    return M.Entries(frame=f, stages=STAGES)


def test_entries_reproduce_score_rows():
    rng = np.random.default_rng(0)
    E = planted_entries(rng, 3, nan_at=(5, 40))
    cols = ['w0', 'w1', 'w2']
    v = M.s_mean(E, cols)
    mine = M.errors_of(E, M.residuals(E, v))
    errs = []
    for st in STAGES:
        sub = E.frame.loc[st]
        arrays = {p: sub.loc[p, ['w0', 'w1', 'w2']].to_numpy().T for p in PARTS}
        means = {p: sub.loc[p, 'mean'].to_numpy() for p in PARTS}
        units = {p: float(sub.loc[p, 'unit'].iloc[0]) for p in PARTS}
        # the wirings' mean views, as hal's mean_views
        mv = {p: P._nanmean_rows(arrays[p])[None, :] for p in PARTS}
        e = float(P.score_rows(mv, means, units)['error'].iloc[0])
        errs.append(e)
        assert mine[f'{st}_error'] == pytest.approx(e, abs=1e-12)
        # each wiring's own
        each = P.score_rows(arrays, means, units)['error'].to_numpy()
        for i, c in enumerate(cols):
            assert M.errors_of(E, M.residuals(E, E.frame[c].to_numpy()))[f'{st}_error'] == pytest.approx(each[i], abs=1e-12)
    assert mine['stage_error'] == pytest.approx(np.sqrt(np.mean(np.square(errs))), abs=1e-12)
    # dropping an odor takes its terms out and keeps the counts
    d = M.errors_of(E, M.residuals(E, v), drop_odors=('o3',))
    assert d['stage_error'] < mine['stage_error']


def planted_map(rng, k=36, s_true=None, noise=0.0, g=True, perms=0, glomeruli=None):
    """A LinearMap over 3 stages x 2 parts x 17 odors whose base residual is exactly cancelled by `s_true` (plus noise)."""
    n = len(STAGES) * len(PARTS) * len(ODORS)
    A = rng.normal(size=(n, k)) * 0.02
    s_true = np.zeros(k) if s_true is None else np.asarray(s_true, dtype=float)
    r0 = -A @ s_true + noise * rng.normal(size=n)
    stage = np.repeat(np.array(STAGES), len(PARTS) * len(ODORS))
    odors = [(o,) for _ in STAGES for _ in PARTS for o in ODORS]
    gl = glomeruli or [f'G{i}' for i in range(k)]
    Mp = M.LinearMap(site='aplbouton', base='family', glomeruli=list(gl), r0=r0, A=A, stage=stage, odors=odors,
                     stages=STAGES)
    if g:
        Mp.g = rng.normal(size=k) * 0.1
        Mp.co0 = 2.85
        Mp.ceiling = 2.2202
        Mp.unit = 0.168
    for i in range(perms):
        Mp.r0_perm[i] = r0[rng.permutation(n)]
    return Mp


def test_ridge_recovers_planted_scores_and_keeps_the_bounds():
    rng = np.random.default_rng(1)
    s_true = rng.uniform(-1.0, 1.0, size=36)
    Mp = planted_map(rng, s_true=s_true)
    s = M.ridge(Mp.A, Mp.r0, 0.0)
    assert np.allclose(s, s_true, atol=1e-6)
    big = planted_map(rng, s_true=np.full(36, 3.0))
    s = M.ridge(big.A, big.r0, 0.0)
    assert np.all(np.abs(s) <= M.S_MAX + 1e-12)
    # a stronger ridge shrinks
    s1 = M.ridge(Mp.A, Mp.r0, 10.0 * M.lambda_grid(Mp.A)[5])
    assert np.linalg.norm(s1) < np.linalg.norm(s_true)


def test_leave_one_odor_out_on_an_exact_map():
    rng = np.random.default_rng(2)
    s_true = rng.uniform(-0.8, 0.8, size=12)
    Mp = planted_map(rng, k=12, s_true=s_true)
    sol = M.ridge_solution(Mp)
    assert sol['loss_pred'] == pytest.approx(0.0, abs=1e-6)
    assert sol['loo_loss'] == pytest.approx(0.0, abs=1e-6)
    assert sol['fall_loo'] == pytest.approx(sol['loss0'], rel=1e-6)
    assert sol['lam'] == 0.0
    # on noise alone the fall on odors left out is small and the strength picked is not 0
    Mn = planted_map(rng, k=36, s_true=np.zeros(36), noise=0.05)
    sn = M.ridge_solution(Mn)
    assert sn['fall_loo'] < 0.5 * sn['fall_pred'] + 1e-12 or sn['fall_loo'] <= 0
    # loo_loss with no odor information (every entry of no odor) is the base's loss
    od0 = [() for _ in Mn.odors]
    assert M.loo_loss(Mn.A, Mn.r0, od0, 0.0) == pytest.approx(M.base_loss(Mn.r0))


def test_structured_solution_recovers_planted_coefficients():
    rng = np.random.default_rng(3)
    gl = [f'G{i}' for i in range(30)] + list(M.E_EIGHT[:6])
    prof = M.structured_profiles(gl, pd.Series(rng.normal(size=36), index=gl), pd.Series(rng.normal(size=36), index=gl),
                                 pd.Series(rng.uniform(0, 50, size=36), index=gl))
    assert list(prof.columns) == ['C', 'R', 'drive', 'E']
    assert prof['E'].sum() == 6 and prof['drive'].mean() == pytest.approx(0.0, abs=1e-12)
    c_true = np.array([0.2, -0.15, 0.1, 0.3])
    s_true = prof.to_numpy() @ c_true
    assert np.max(np.abs(s_true)) < M.S_MAX
    Mp = planted_map(rng, s_true=s_true, glomeruli=gl)
    sol = M.structured_solution(Mp, prof)
    assert [sol['coefs'][k] for k in prof.columns] == pytest.approx(list(c_true), abs=1e-5)
    assert sol['loss_pred'] == pytest.approx(0.0, abs=1e-5)
    assert set(sol['alone']) == set(prof.columns)
    # without R on hand the profile is left out
    p2 = M.structured_profiles(gl, None, None, None)
    assert list(p2.columns) == ['E']
    # the box holds for an over-large planted coefficient
    Mb = planted_map(rng, s_true=prof.to_numpy() @ np.array([3.0, 0, 0, 0]), glomeruli=gl)
    sb = M.structured_solution(Mb, prof)
    assert np.max(np.abs(sb['scores'])) <= M.S_MAX + 1e-6


def test_sparse_solution_finds_planted_glomeruli_and_counts_e():
    rng = np.random.default_rng(4)
    gl = list(M.E_EIGHT) + [f'G{i}' for i in range(28)]
    s_true = np.zeros(36)
    s_true[[0, 1, 20]] = [0.9, -0.7, 0.8]          # DM2, VM2 and one outside E
    Mp = planted_map(rng, s_true=s_true, glomeruli=gl, noise=1e-4)
    sol = M.sparse_solution(Mp)
    assert set(sol['glomeruli']) == {'DM2', 'VM2', 'G12'}
    assert sol['n_in_e'] == 2 and sorted(sol['in_e']) == ['DM2', 'VM2']
    assert len(sol['glomeruli']) <= M.SPARSE_MAX


def test_constrained_twin_meets_the_ceiling_or_says_not_met():
    rng = np.random.default_rng(5)
    s_true = rng.uniform(-0.5, 0.5, size=36)
    Mp = planted_map(rng, s_true=s_true, noise=0.01)
    rid = M.ridge_solution(Mp)
    Mp.g = np.full(36, 0.05)
    Mp.co0 = 2.5                       # reachable: min over the box 2.5 - ln4 x 1.8
    con = M.constrained_solution(Mp, rid['lam'])
    assert con['feasible'] and con['met']
    assert con['co_pred'] <= Mp.ceiling + 1e-7
    obj = lambda s: float(np.sum((Mp.r0 + Mp.A @ s) ** 2) + rid['lam'] * s @ s)
    assert obj(con['scores']) >= obj(rid['scores']) - 1e-10
    Mp.co0 = 9.0                       # not reachable
    con2 = M.constrained_solution(Mp, rid['lam'])
    assert not con2['feasible'] and not con2['met'] and con2['excess_pred'] > 0
    assert np.all(np.abs(con2['scores']) <= M.S_MAX + 1e-9)


def test_controls_and_folds():
    rng = np.random.default_rng(6)
    s_true = rng.uniform(-0.6, 0.6, size=20)
    Mp = planted_map(rng, k=20, s_true=s_true, perms=20)
    rid = M.ridge_solution(Mp)
    pc = M.perm_controls(Mp)
    assert [c['name'] for c in pc] == list(M.PERM_CONTROLS) and [c['perms'] for c in pc] == [list(range(10)), list(range(10, 20))]
    for c in pc:
        assert c['loss_true_pred'] >= 0
    lc = M.label_controls(Mp, rid['scores'])
    assert len(lc) == 2 and sorted(lc[0]['scores']) == pytest.approx(sorted(rid['scores']))
    lc2 = M.label_controls(Mp, rid['scores'])
    assert lc[0]['perm'] == lc2[0]['perm']
    fo = M.fold_controls(Mp, rid)
    assert sorted(o for f in fo['folds'] for o in f['odors']) == sorted(ODORS)
    assert [len(f['odors']) for f in fo['folds']] == [5, 4, 4, 4]
    assert fo['keep_share'] == pytest.approx(1.0, abs=1e-4)
    assert M.fold_odors(ODORS) == M.fold_odors(list(reversed(ODORS)))


def test_null_stop_and_solve_map():
    rng = np.random.default_rng(7)
    Mp = planted_map(rng, k=10, s_true=np.zeros(10), noise=0.05, perms=20)
    Mp.A[:] = 0.0                     # nothing moves
    res = M.solve_map(Mp, M.structured_profiles(Mp.glomeruli, None, None, None), mode='null')
    assert res['null_stop']['closed'] and not res['simulate']
    res2 = M.solve_map(Mp, None, mode='move')
    assert res2['simulate']
    rng = np.random.default_rng(8)
    Mm = planted_map(rng, k=10, s_true=rng.uniform(-0.5, 0.5, 10), perms=20)
    res3 = M.solve_map(Mm, M.structured_profiles(Mm.glomeruli, None, None, None), mode='null')
    assert not res3['null_stop']['closed'] and res3['simulate']
    for k in ('ridge', 'structured', 'sparse', 'constrained', 'perm_controls', 'label_controls', 'odor_folds'):
        assert k in res3
    json.loads(M._dumps(res3))
    sens = M.sensitivity_table(Mm)
    assert len(sens) == 10 and {'d_loss', 'd_kc_soma', 'd_co', 'loss_x2_pred'} <= set(sens.columns)
    # the loss's gradient is the derivative of the predicted loss
    j, h = 3, 1e-6
    s = np.zeros(10)
    s[j] = h
    num = (M.predicted_loss(Mm.r0, Mm.A, s) - M.predicted_loss(Mm.r0, Mm.A, -s)) / (2 * h)
    assert sens.loc[j, 'd_loss'] == pytest.approx(num, rel=1e-5)


def arms(rows):
    return pd.DataFrame(rows, columns=['site', 'profile', 'moves_strength', 'moves_co', 'specific', 'stage_error_T'])


def test_launch_rule():
    # E alone moves on megamat (not clean there): no site moves, null at the R arm's site
    a = arms([('aplbouton', 'E', True, False, True, 1.00), ('aplkc', 'R', False, False, True, 1.03),
              ('aplbouton', 'R', False, False, False, 1.04)])
    assert M.launch_rule(a) == dict(mode='null', sites=['aplkc'], why={'aplkc': 'the R arm with the lowest megamat stage error on T'})
    # E moves with C moving at the same site: the site moves
    a = arms([('aplbouton', 'E', True, False, True, 1.00), ('aplbouton', 'C', False, True, True, 1.02)])
    r = M.launch_rule(a)
    assert r['mode'] == 'move' and r['sites'] == ['aplbouton']
    # a clean set (D_megamat) counts alone; unspecific arms and controls do not; at most two sites, lowest first
    a = arms([('boutonapl', 'D_megamat', True, False, True, 1.01), ('aplkc', 'C', True, False, True, 0.99),
              ('kcapl', 'R', True, False, True, 1.00), ('aplclaw', 'C', True, False, False, 0.90),
              ('aplbouton', 'X8a', True, True, True, 0.80), ('aplkc', 'B', True, True, True, 0.70)])
    r = M.launch_rule(a)
    assert r['mode'] == 'move' and r['sites'] == ['aplkc', 'kcapl']
    # nothing read for R: APL->bouton
    assert M.launch_rule(arms([('aplkc', 'C', False, False, True, 1.0)]))['sites'] == ['aplbouton']


def test_classes_and_outcome():
    base = dict(change_T=[-0.05, -0.04, -0.06, -0.05], spread=0.02, stage_change={'kc_soma': 0.0},
                stage_bars={'kc_soma': 0.057}, panel_change={'validation2': 0.0}, panel_bars={'validation2': 0.03},
                folds_keep=0.7, control_falls={'permA': 0.01, 'label1': 0.0}, bands_kept=True,
                change_T_without_aa=[-0.04, -0.04, -0.05, -0.04], fall_S=0.06, excess_change=0.1)
    c = M.classes_of(base)
    assert c['first_clause'] and c['improves_and_holds'] and not c['aas_alone'] and not c['co_cost']
    assert M.outcome_of(False, c)['letter'] == 'a'
    v = dict(base, folds_keep=0.3)
    c = M.classes_of(v)
    assert not c['improves_and_holds'] and c['megamat_only'] and M.outcome_of(False, c)['letter'] == 'b'
    v = dict(base, change_T_without_aa=[-0.01, -0.01, -0.02, -0.01], folds_keep=0.3)
    c = M.classes_of(v)
    assert c['aas_alone'] and M.outcome_of(False, c)['beside'].get('c')
    v = dict(base, change_T=[-0.005, 0.0, -0.01, 0.0], fall_S=0.005)
    c = M.classes_of(v)
    assert not c['first_clause'] and M.outcome_of(False, c)['letter'] == 'd'
    v = dict(base, change_T=[-0.005, 0.0, -0.01, 0.0], fall_S=0.03)
    o = M.outcome_of(False, M.classes_of(v))
    assert o['letter'] == 'b' and 'first clause' in o['why']
    assert M.classes_of(dict(base, excess_change=0.9))['co_cost']
    assert M.outcome_of(True, c)['letter'] == 'z'
    assert M.outcome_of(False, None, null_closed=True)['letter'] == 'null_closed'
    assert M.outcome_of(False, c, twin=dict(excess_change=-1.0, change_T_mean=0.0))['beside']['e']
    assert M.se_of([0.0, 0.0, 0.0, 0.0], 0.04) == pytest.approx(0.02)


def test_profile_files_read_by_e183_and_the_read_list(tmp_path, monkeypatch):
    from experiments import E183_glomerulus_apl_screen as E183
    monkeypatch.setattr(M, 'DIRS', {'results': tmp_path / 'res', 'local': tmp_path / 'loc'})
    rows = M.map_rows('aplbouton', ['DM2', 'VM7d'], M.MAP_DOSE)
    assert len(rows) == 4 and {r['wiring'] for r in rows} == set(M.MAP_WIRINGS)
    name = M.map_profile_name('aplbouton', 'VM7d', 2.0)
    assert name == 'E184m-aplbouton-VM7d-x2' and E183.NAME_RE.match(name)
    assert rows[2]['tag'] == 'F-E184m-aplbouton-VM7d-x2_megamat_real'
    # E183's tag parser splits it as it splits its own
    arm, panel, wiring = rows[2]['tag'].rsplit('_', 2)
    assert (panel, wiring) == ('megamat', 'real')
    s = E183.load_profile(name, 'aplbouton', root=M.profiles_dir())
    assert s.to_dict() == {'VM7d': pytest.approx(np.log(2))}
    assert len(E183.load_profile(name, 'aplkc', root=M.profiles_dir())) == 0
    assert rows[2]['profile_sha256'] == M._sha256_file(M.profiles_dir() / f'{name}.csv')
    df = M.append_reads(rows)
    assert list(df['order']) == [0, 1, 2, 3] and df['tag'].is_unique
    assert M.append_reads(rows)['order'].tolist() == [0, 1, 2, 3]
    pr = M.point_rows('aplbouton', 'ridge', ['DM2', 'VM7d'], np.array([0.5, -0.2]), M.MULTIPLES, M.S_WIRINGS,
                      'solution')
    assert len(pr) == 16 and all(r['tag'].isascii() for r in pr)
    p = E183.load_profile(M.point_profile_name('aplbouton', 'ridge', 1.5), 'aplbouton', root=M.profiles_dir())
    assert p.to_dict() == {'DM2': pytest.approx(0.75), 'VM7d': pytest.approx(-0.3)}
    # a profile is not rewritten with other scores
    with pytest.raises(RuntimeError):
        M.write_profile(name, 'aplbouton', {'VM7d': 0.1})
    M.write_profile(name, 'aplbouton', {'VM7d': float(np.log(2))})
    monkeypatch.setattr(M, 'READ_CAP_BASE', 10)
    with pytest.raises(RuntimeError):
        M.append_reads(pr)
    assert M.mult_label(0.5) == '0p5' and M.mult_label(2.0) == '2'
    with pytest.raises(ValueError):
        M.map_profile_name('aplbouton', 'VM7d_x', 2.0)


def test_read_builds_e183_arms_from_the_list(tmp_path, monkeypatch):
    """`run_read` hands E183's functions one raw part at the read's site and refuses a changed profile file."""
    from experiments import E183_glomerulus_apl_screen as E183
    monkeypatch.setattr(M, 'DIRS', {'results': tmp_path / 'res', 'local': tmp_path / 'loc'})
    row = M.map_rows('boutonapl', ['DM2'], M.MAP_DOSE)[0]
    seen = {}

    def fake_base_weights(base, wiring):
        seen['bw'] = (base, wiring)
        return {'cell': 1}, 'W'

    def fake_arm_weights(spec, bw, W, profiles):
        seen['spec'] = spec
        seen['profiles'] = {k: v.to_dict() for k, v in profiles.items()}
        return {'cell': 2}, dict(parts=[])

    def fake_hold_and_run(base, wiring, weights, label):
        seen['hold'] = (base, wiring, weights, label)
        return {}
    monkeypatch.setattr(E183, 'base_weights', fake_base_weights)
    monkeypatch.setattr(E183, 'arm_weights', fake_arm_weights)
    monkeypatch.setattr(E183, 'hold_and_run', fake_hold_and_run)
    rr = M.run_read(row)
    assert seen['bw'] == ('F', 'real') and seen['hold'][:3] == ('F', 'real', {'cell': 2})
    sp = seen['spec']
    assert sp.base == 'F' and len(sp.parts) == 1
    assert (sp.parts[0].profile, sp.parts[0].site, sp.parts[0].dose, sp.parts[0].sign) == (row['profile'], 'boutonapl',
                                                                                          'raw', 1)
    assert seen['profiles'] == {row['profile']: {'DM2': pytest.approx(np.log(2))}}
    assert rr['spec'] is sp
    (M.profiles_dir() / f"{row['profile']}.csv").write_text('glomerulus,score,site\nDM2,1.0,boutonapl\n')
    with pytest.raises(RuntimeError):
        M.run_read(row)


def test_lock_contents_are_stable_and_name_the_choices():
    free = sorted(list(M.E_EIGHT) + [f'G{i}' for i in range(28)])
    claws = pd.Series({g: 30 for g in free})
    a = M.lock_contents(free, claws)
    b = M.lock_contents(free, claws)
    assert a['sha256'] == b['sha256'] and a['n_free'] == 36 and a['e_in_free'] == list(M.E_EIGHT)
    assert a['base'] == 'F' and a['fitted_base'] == 'A1'
    assert a['map']['reads_per_site'] == 88
    ids = {p['id'] for p in a['open_points']}
    assert {'s_wirings_from_map', 'perm_controls', 'lock_sparse_e', 'fall_without_T', 'reads_through_e183',
            'fitted_model'} <= ids
    json.loads(M._dumps(a))
    assert M.select_free(pd.Series({'A': 25, 'B': 19, 'C': 40}), ['A', 'B']) == ['A']


def test_build_map_and_points_from_planted_reads(tmp_path, monkeypatch):
    """`build_map` on planted read values that are exactly linear in the log-gain: the weighted Jacobian (forward and
    central differences), the co-response's gradient, a failed hold excluded; `points_of` picks the held lowest loss."""
    monkeypatch.setattr(M, 'DIRS', {'results': tmp_path / 'res', 'local': tmp_path / 'loc'})
    rng = np.random.default_rng(9)
    E0 = planted_entries(rng, 0)
    for w in M.S_WIRINGS:
        E0.frame[w] = E0.frame['mean'].to_numpy() + 0.3 * rng.normal(size=len(E0.frame))
    E0.perm_means = {k: E0.frame['mean'].to_numpy()[rng.permutation(len(E0.frame))] for k in range(20)}
    free = ['G0', 'G1', 'G2', 'G3']
    J = rng.normal(size=(len(E0.frame), len(free))) * 0.05
    gco = np.array([0.1, -0.2, 0.05, 0.3])
    co_base = {f'co_matched_a_{w}': 3.0 + 0.01 * i for i, w in enumerate(M.S_WIRINGS)}
    co_base['co_matched_a'] = float(np.mean([co_base[f'co_matched_a_{w}'] for w in M.S_WIRINGS]))
    rows = M.map_rows('aplbouton', free[:3], M.MAP_DOSE) + M.map_rows('aplbouton', ['G0'], M.NEG_DOSE)
    M.append_reads(rows)
    info = {r['tag']: r for r in rows}

    def fake_values(tag, wiring, half):
        r = info[tag]
        j = free.index(r['glomerulus'])
        x = np.log(M.MAP_DOSE if r['stage'] == 'map' else M.NEG_DOSE)
        v = E0.frame[wiring].to_numpy() + J[:, j] * x
        co = {f'co_matched_a_{wiring}': co_base[f'co_matched_a_{wiring}'] + gco[j] * x}
        return v, co, not (r['glomerulus'] == 'G2' and wiring == 'M1')
    monkeypatch.setattr(M, 'base_frame', lambda half: E0)
    monkeypatch.setattr(M, 'base_co', lambda ws: co_base)
    monkeypatch.setattr(M, 'read_values', fake_values)
    monkeypatch.setattr(M, 'free_glomeruli', lambda: free)
    monkeypatch.setattr(M, 'co_reading', lambda: type('C', (), dict(rec=dict(unit=0.168, ceilings=dict(
        a=dict(ceiling=2.2202))))))
    Mp, tab = M.build_map('aplbouton')
    v0 = M.s_mean(E0, list(M.S_WIRINGS))
    w0 = M.entry_weights(E0, v0)
    assert np.allclose(Mp.A[:, 0], w0 * J[:, 0]) and np.allclose(Mp.A[:, 1], w0 * J[:, 1])
    assert not Mp.A[:, 2].any() and not Mp.A[:, 3].any()
    assert Mp.excluded == {'G2': 'a failed hold on M1', 'G3': 'not read'}
    assert Mp.g[:2] == pytest.approx(gco[:2])
    assert Mp.co0 == pytest.approx(co_base['co_matched_a']) and Mp.ceiling == 2.2202
    assert np.allclose(Mp.r0, M.residuals(E0, v0)) and len(Mp.r0_perm) == 20
    assert len(tab) == 8 and M.neg_glomeruli(Mp, 1)[0] in ('G0', 'G1')
    # the points: three multiples of one solution on S, the lowest held loss
    pr = M.point_rows('aplbouton', 'ridge', free, np.array([0.3, -0.2, 0.0, 0.0]), (0.5, 1.0, 2.0), M.S_WIRINGS,
                      'solution')
    M.append_reads(pr)
    M._write_json(M.solutions_path('aplbouton'), dict(perm_controls=[]))
    pinfo = {r['tag']: r for r in pr}

    def fake_point_values(tag, wiring, half):
        m = float(pinfo[tag]['multiple'])
        s = np.array([0.3, -0.2, 0.0, 0.0]) * m
        v = E0.frame[wiring].to_numpy() + J @ s
        return v, {f'co_matched_a_{wiring}': 3.0}, m != 1.0
    monkeypatch.setattr(M, 'read_values', fake_point_values)
    pts = M.points_of('aplbouton')
    curve = {c['multiple']: c for c in pts['ridge']['curve']}
    assert set(curve) == {0.5, 1.0, 2.0} and not curve[1.0]['held']
    want = min((curve[m]['loss'], m) for m in (0.5, 2.0))
    assert pts['ridge']['multiple'] == want[1] and pts['ridge']['loss'] == pytest.approx(want[0])
    assert M.point_of_record(dict(ridge=pts['ridge'], sparse=dict(loss=None))) == 'ridge'


def test_launch_from_e183_score_arms():
    sa = pd.DataFrame([
        dict(arm='F-E-aplbouton-x2', base='F', role='test', sites='aplbouton', profiles='E', scored=True,
             moves_strength=True, moves_coresponse=False, specific=True, stage_error=1.00),
        dict(arm='F-C-aplbouton-d1', base='F', role='test', sites='aplbouton', profiles='C', scored=True,
             moves_strength=False, moves_coresponse=False, specific=None, stage_error=1.04),
        dict(arm='F-Cr-kcapl-d1', base='F', role='test', sites='kcapl', profiles='C', scored='True',
             moves_strength='True', moves_coresponse='False', specific='True', stage_error=1.01),
        dict(arm='K-E-aplkc-x2', base='K', role='replacement', sites='aplkc', profiles='E', scored=True,
             moves_strength=True, moves_coresponse=True, specific=True, stage_error=0.90),
        dict(arm='F-X8a-aplbouton-x2', base='F', role='control', sites='aplbouton', profiles='X8a', scored=True,
             moves_strength=True, moves_coresponse=True, specific=None, stage_error=0.95),
        dict(arm='F-R-aplkc-d1', base='F', role='test', sites='aplkc', profiles='R', scored=False,
             moves_strength=False, moves_coresponse=False, specific=None, stage_error=np.nan),
    ])
    arms = M.launch_arms_from_e183(sa)
    assert list(arms['arm']) == ['F-E-aplbouton-x2', 'F-C-aplbouton-d1', 'F-Cr-kcapl-d1']
    r = M.launch_rule(arms)
    # E at APL->bouton moves alone on megamat (not clean): not a site's move; the reversed C at KC->APL is
    assert r['mode'] == 'move' and r['sites'] == ['kcapl']


def test_status(tmp_path, monkeypatch):
    monkeypatch.setattr(M, 'DIRS', {'results': tmp_path / 'res', 'local': tmp_path / 'loc'})
    rows = M.map_rows('aplkc', ['DM2', 'VM2'], M.MAP_DOSE)
    M.append_reads(rows)
    (M.out_dir() / 'claims' / rows[0]['tag']).mkdir(parents=True)
    pd.DataFrame([dict(tag=rows[1]['tag'])]).to_csv(M.out_dir() / 'reads_h_h-1.csv', index=False)
    (M.out_dir() / 'claims' / rows[1]['tag']).mkdir(parents=True)
    tab = M.part_status(log=lambda *a, **k: None)
    r = tab.loc[('F', 'aplkc', 'map')]
    assert (r['listed'], r['read'], r['claimed'], r['in_hand']) == (4, 1, 2, 1)


def test_read_lane_takes_rows_added_while_it_runs(tmp_path, monkeypatch):
    monkeypatch.setattr(M, 'DIRS', {'results': tmp_path / 'res', 'local': tmp_path / 'loc'})
    monkeypatch.setattr(M, 'identity_needed', lambda bases: None)
    M.append_reads(M.map_rows('aplkc', ['DM2', 'VM2'], M.MAP_DOSE))
    made = []

    def fake_run(row):
        if len(made) == 1:        # the x1/2 map is listed while the lane runs
            M.append_reads(M.map_rows('aplkc', ['DM2'], M.NEG_DOSE))
        return {}

    def fake_save(row, rr, lane, lock):
        made.append(row['tag'])
        pd.DataFrame([dict(tag=row['tag'])]).to_csv(M.out_dir() / f'reads_h_{lane}.csv', mode='a', index=False,
                                                    header=not (M.out_dir() / f'reads_h_{lane}.csv').exists())
        return dict(seconds=0.0, peak_rss_gb=0.0, thr_factor=1.0, apl_factor=1.0, hold_n_sims=0)
    monkeypatch.setattr(M, 'run_read', fake_run)
    monkeypatch.setattr(M, 'save_read', fake_save)
    # a read claimed by another lane is skipped
    (M.out_dir() / 'claims' / M.read_tag('F', M.map_profile_name('aplkc', 'VM2', 2.0), 'megamat', 'M1')).mkdir(
        parents=True)
    n = M.part_read('h-1', max_rss_gb=None, log=lambda *a, **k: None)
    assert n == 5 and len(made) == 5 and made[-1].endswith('x0p5_megamat_M1')
    assert M.part_read('h-2', max_rss_gb=None, log=lambda *a, **k: None) == 0


def test_a_profile_rewritten_at_the_same_scores_is_kept(tmp_path, monkeypatch):
    """The record stage writes a point's profile again at the scores and multiple its S reads used: the file is kept,
    byte for byte, though pandas' default float parser reads some written scores one unit in the last place off (the
    refusal of 2026-12-14 21:20 at E184p-aplbouton-constrained-x1); other scores are still refused, and so is a file
    whose sha256 is not the one the listed reads used."""
    monkeypatch.setattr(M, 'DIRS', {'results': tmp_path / 'res', 'local': tmp_path / 'loc'})
    rng = np.random.default_rng(184)
    gl = [f'G{i:02d}' for i in range(36)]
    sc = rng.uniform(-M.S_MAX, M.S_MAX, size=36)
    rows = M.point_rows('aplbouton', 'constrained', gl, sc, [1.0], M.S_WIRINGS, 'solution')
    M.append_reads(rows)
    p = M.profiles_dir() / f'{rows[0]["profile"]}.csv'
    before = p.read_bytes()
    # the default parser does not return every written score exactly (what made the old comparison refuse)
    assert not np.array_equal(pd.read_csv(p)['score'].to_numpy(dtype=float),
                              pd.read_csv(p, float_precision='round_trip')['score'].to_numpy(dtype=float))
    rec = M.point_rows('aplbouton', 'constrained', gl, sc, [1.0], M.T_WIRINGS, 'record_T', half='held')
    assert p.read_bytes() == before
    assert {r['profile_sha256'] for r in rec} == {rows[0]['profile_sha256']}
    assert {r['tag'] for r in rec}.isdisjoint({r['tag'] for r in rows})
    # the same values written otherwise (17 significant digits): the values are the same, the bytes are not, so the
    # file is no longer the one the listed reads used
    vals = pd.read_csv(p, float_precision='round_trip')
    p.write_text('glomerulus,score,site\n' + ''.join(f'{g},{v:.17g},aplbouton\n' for g, v in zip(vals.glomerulus,
                                                                                                vals.score)))
    assert p.read_bytes() != before
    other = p.read_bytes()
    with pytest.raises(RuntimeError, match='not the one its listed reads used'):
        M.point_rows('aplbouton', 'constrained', gl, sc, [1.0], M.T_WIRINGS, 'record_T', half='held')
    assert p.read_bytes() == other
    p.write_bytes(before)
    sc2 = sc.copy()
    sc2[3] += 1e-9
    with pytest.raises(RuntimeError, match='other scores'):
        M.point_rows('aplbouton', 'constrained', gl, sc2, [1.0], M.T_WIRINGS, 'record_T', half='held')
    assert p.read_bytes() == before


def test_variants_one_row_per_archived_read(tmp_path, monkeypatch):
    """variants.csv: one row per archived run.json, its list columns from the run and its parameters from the reads;
    a run without a row in the reads is refused."""
    monkeypatch.setattr(M, 'DIRS', {'results': tmp_path / 'res', 'local': tmp_path / 'loc'})
    arch = tmp_path / 'arch'
    (arch / 'read').mkdir(parents=True)
    tag = 'F-E184p-aplbouton-sparse-x1_apl16_P3'
    run = dict(tag=tag, stage='record_panel', base='F', site='aplbouton', profile='E184p-aplbouton-sparse-x1',
               profile_sha256='ab' * 32, panel='apl16', wiring='P3', half=None, solution='sparse', multiple=1.0,
               glomerulus=None, hold_form='E139', start_run='P3', model='C2')
    (arch / 'read' / f'{tag}_run.json').write_text(json.dumps(run))
    pd.DataFrame([dict(tag=tag, fixed_thr=77.9, wAPLPN_scale=0.36, apl_factor=1.07, factor_min=0.23,
                       factor_max=3.63, host='disco', lane='disco-1')]).to_csv(M.out_dir() / 'reads_disco_disco-1.csv',
                                                                                index=False)
    df = M.write_variants(arch)
    assert len(df) == 1 and df.loc[0, 'tag'] == tag and df.loc[0, 'variant'] == tag
    assert df.loc[0, 'part'] == 'record_panel' and df.loc[0, 'solution'] == 'sparse' and df.loc[0, 'multiple'] == 1.0
    assert df.loc[0, 'fixed_thr'] == 77.9 and df.loc[0, 'factor_max'] == 3.63
    assert (M.out_dir() / 'variants.csv').exists()
    (arch / 'read' / 'other_megamat_P3_run.json').write_text(json.dumps(dict(tag='other_megamat_P3')))
    with pytest.raises(ValueError, match='no row in the reads'):
        M.write_variants(arch)
