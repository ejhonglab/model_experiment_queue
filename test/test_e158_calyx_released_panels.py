"""Tests of experiments/E158_calyx_released_panels.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E158_calyx_released_panels as M


def test_the_grid():
    assert len(M.CELLS) == 24 and len(M.NEW_CELLS) == 16 and len(M.SAVED_CELLS) == 8
    assert len({c.name for c in M.CELLS}) == 24
    assert [sum(c.part == p for c in M.NEW_CELLS) for p in (1, 2, 3)] == [6, 7, 3]
    parts = [c.part for c in M.NEW_CELLS]
    assert parts == sorted(parts)                                  # 314, then 31.4, then 1000
    for p in (1, 2, 3):
        ks = [c.kckc for c in M.NEW_CELLS if c.part == p]
        assert ks == sorted(ks, reverse=True)                      # each part from the highest dose down
    assert {c.saved for c in M.SAVED_CELLS} == set(M.SAVED.values())
    fam = M.cell('a31p4_k1_b1')
    assert fam.saved == 'family' and M.cell_z(fam) == dict(aplpn=0.0, kckc=0.0, inhadd=0.0, inhsc=0.0)
    d58 = next(c for c in M.CELLS if c.saved == 'E141:D5.8_inhadd1000')
    assert d58.kckc == pytest.approx(3.24 ** 1.5) and d58.aplpn == 0.155 and d58.pn_inhadd == 1000.0


def test_losses():
    e = {k: 1.0 for k in M.READINGS}
    e['megamat/pn_bouton'] = 2.0
    e['apl16/off'] = 3.0
    assert M.megamat_term(e) == pytest.approx(np.sqrt((1 + 4 + 1 + 1) / 4))
    assert M.megamat_term(e, without_boutons=True) == pytest.approx(1.0)
    assert M.apl16_term(e) == pytest.approx(np.sqrt(5.0))
    t = M.loss_terms(e)
    assert M.loss(e) == pytest.approx(np.sqrt((t['megamat'] ** 2 + 1 + 5) / 3))
    assert M.loss(e, 'per_reading') == pytest.approx(np.sqrt((1 + 4 + 1 + 1 + 1 + 1 + 9) / 7))


def test_consistency():
    rng = np.random.default_rng(0)
    base = rng.normal(size=24)
    a = pd.DataFrame({f's{i}': base + rng.normal(0, 0.05, 24) for i in range(10)})
    b = pd.DataFrame({f's{i}': base + rng.normal(0, 0.05, 24) for i in range(10)})
    assert M.consistency(a, b)['decides']
    c = pd.DataFrame({f's{i}': rng.normal(size=24) for i in range(10)})
    assert not M.consistency(a, c)['decides']


def test_lock_refuses_until_the_runner_commit_is_named(monkeypatch):
    monkeypatch.setattr(M, 'RUNNER_COMMIT_N14_N17', None)
    with pytest.raises(RuntimeError):
        M.lock_contents()
    assert M.prediction()['predicted_outcome'] == '(b) or (c), even'


def test_the_ruling_in_the_lock(monkeypatch):
    assert all(v is not None for k, v in M.RULINGS.items() if k not in M.POST_LOCK_KEYS)
    assert set(M.RULINGS) >= {f'N{i}' for i in range(1, 14)}
    assert M.RULING_TEXT[0].startswith("## Ruling on E158's readings before the lock")
    assert 'claude-fable-5-2' in M.RULING_PROVENANCE and 'viki 2026-11-30 12:02' in M.RULING_PROVENANCE
    assert sorted(M.N13_FILES) == sorted(M.T_WIRINGS)
    assert M.ruled('N11') == 'own' and M.ruled('N12') == 'common'
    from experiments import E151_validation2_other_flies as E151
    groups = {'tsub03': (0, 4, 5), 'other': (1, 2, 3)}
    monkeypatch.setattr(E151, 'group_indices', lambda s, g: groups[g])
    assert M.six_halves() == {'a': (0, 4, 5), 'b': (1, 2, 3)}       # N1: the group with the six's first fly


def test_consistency_minimum_decides():
    rng = np.random.default_rng(3)
    base = rng.normal(size=24)
    a = pd.DataFrame({f's{i}': base + rng.normal(0, 0.05, 24) for i in range(200)})
    b = a.copy()
    b['s7'] = rng.normal(size=24)                       # one split near zero
    c = M.consistency(a, b)
    assert not c['decides'] and c['decides_p5'] and c['least'] < 0.5 <= c['p5']


def test_neighbours_and_steps():
    c = M.cell('a314_k3p24_b1')
    n = {x.name for x in M.neighbours(c, 'kckc')}
    assert n == {'a314_k1p8_b1', 'a314_k5p832_b1'}
    assert {x.name for x in M.neighbours(c, 'aplpn')} == {'a314_k3p24_b0p155'}
    assert {x.name for x in M.neighbours(c, 'pn_inhadd')} == {'a31p4_k3p24_b1', 'a1000_k3p24_b1'}
    assert M.step_apart(M.cell('a31p4_k1_b1'), M.cell('a1000_k1_b1'), 'pn_inhadd') == 2
    assert M.at_end('a1000_k5p832_b0p155') and not M.at_end('a314_k3p24_b1')


def test_a_planted_cell_is_chosen_twice_and_determined(monkeypatch):
    """A cell planted lowest on both fit halves is chosen twice and reads "determined" in every factor."""
    monkeypatch.setitem(M.RULINGS, 'N6', 'first_in_order')
    best = M.cell('a314_k3p24_b0p155')
    names = [c.name for c in M.CELLS]

    def dist(c):
        return (abs(np.log(c.pn_inhadd / best.pn_inhadd)) + abs(np.log(c.kckc / best.kckc))
                + abs(np.log(c.aplpn / best.aplpn)))
    loss = pd.Series({c.name: 0.8 + 0.1 * dist(c) for c in M.CELLS})
    ch = {side: M.choose(loss)['cell'] for side in M.CHOICE_SIDES}
    assert ch == {'S_a': best.name, 'T_b': best.name}
    rl = {side: loss for side in M.CHOICE_SIDES}
    for f in ('pn_inhadd', 'kckc', 'aplpn'):
        assert M.determined(ch, rl, f)['determined']
    flat = pd.Series(0.9, index=names)
    flat[best.name] = 0.895
    assert not M.determined(ch, {s: flat for s in M.CHOICE_SIDES}, 'kckc')['determined']


def _planted_side(monkeypatch, vals, gvals=None, spreads=None):
    gvals = vals if gvals is None else gvals
    monkeypatch.setattr(M, 'read_side_values', lambda side, gate, perm=None: gvals if gate == 'all' else vals)
    monkeypatch.setattr(M, 'family_spreads', lambda side, view: spreads)


def test_the_family_planted_in_every_cell_does_not_improve(monkeypatch):
    rng = np.random.default_rng(1)
    keys = ['stage', *M.MEGAMAT_READINGS, *M.RELEASED_READINGS, *M.TEST_READINGS, *M.BESIDE_READINGS]
    fam = {k: {w: float(1.0 + rng.normal(0, 0.02)) for w in M.T_WIRINGS} for k in keys}
    sp = {k: 0.02 for k in keys}
    vals = {k: {n.name: dict(fam[k]) for n in M.CELLS} for k in keys}
    _planted_side(monkeypatch, vals, spreads=sp)
    for c in M.CELLS:
        assert M.classify_choice(c.name, 'S_a', 'strength', control_fall=0.0)['cls'] == 'does not improve'
    better = {k: {n: dict(v) for n, v in d.items()} for k, d in vals.items()}
    for k in ['stage', *M.MEGAMAT_READINGS]:
        better[k]['a314_k3p24_b1'] = {w: x - 0.2 for w, x in fam[k].items()}
    _planted_side(monkeypatch, better, vals, sp)
    assert M.classify_choice('a314_k3p24_b1', 'S_a', 'strength', control_fall=0.0)['cls'] == 'holds'
    assert M.classify_choice('a314_k3p24_b1', 'S_a', 'strength', control_fall=0.5)['cls'] == 'does not improve'
    worse = {k: {n: dict(v) for n, v in d.items()} for k, d in better.items()}
    worse['validation2/i']['a314_k3p24_b1'] = {w: x + 0.5 for w, x in fam['validation2/i'].items()}
    _planted_side(monkeypatch, worse, vals, sp)
    assert M.classify_choice('a314_k3p24_b1', 'S_a', 'strength', control_fall=0.0)['cls'] == "the six's alone"
    worse['cmix']['a314_k3p24_b1'] = {w: x + 0.5 for w, x in fam['cmix'].items()}
    assert M.classify_choice('a314_k3p24_b1', 'S_a', 'strength', control_fall=0.0)['cls'] == 'megamat only'
    guard = {k: {n: dict(v) for n, v in d.items()} for k, d in vals.items()}
    guard['megamat/pn_dendrite']['a314_k3p24_b1'] = {w: x + 0.5 for w, x in fam['megamat/pn_dendrite'].items()}
    _planted_side(monkeypatch, better, guard, sp)
    assert M.classify_choice('a314_k3p24_b1', 'S_a', 'strength', control_fall=0.0)['cls'] == \
        "strength at another view's cost"


def test_a_view_moved_to_the_flies_at_one_odor_returns_the_shares(monkeypatch):
    """A model view equal to the flies' mean but at one odor puts the whole squared error there."""
    from collections import namedtuple
    odors = ['o1', 'o2', 'o3', 'o4']
    flies = pd.DataFrame([[1.0, 1.2, 0.8, 1.0], [1.1, 1.0, 0.9, 1.0]], columns=odors, index=['f1', 'f2'])
    mu = flies.mean(axis=0)
    model = mu.copy()
    model['o3'] = 2.0
    T = namedtuple('T', 'fly_parts model_parts rows flies odors')
    t = T({'strength/rate': flies, 'strength/mean': flies}, {}, None, ['f1', 'f2'], tuple(odors))
    monkeypatch.setattr(M, '_p', lambda: type('P', (), {'table_of': staticmethod(lambda r: t)}))
    monkeypatch.setattr(M, '_mean_view_T', lambda r: {q: pd.DataFrame([model], index=['x']) for q in
                                                      ('strength/rate', 'strength/mean')})
    monkeypatch.setattr(M, 'step1_halves', lambda r: {'all': None})
    sh = M.odor_shares('validation2/k', ['x'])
    s = sh[(sh['part'] == 'strength/rate')].set_index('odor')['share']
    assert s['o3'] == pytest.approx(1.0) and s.drop('o3').abs().max() == pytest.approx(0.0)


def test_permute_parts():
    from kcq import population_fit as PF
    sep = PF.PAIR_SEP
    fp = {'strength/rate': pd.DataFrame([[1.0, 2.0, 3.0]], columns=['a', 'b', 'c']),
          'sharing/who': pd.DataFrame([[0.1, 0.2, 0.3]], columns=[f'a{sep}b', f'a{sep}c', f'b{sep}c'])}
    perm = {'a': 'b', 'b': 'c', 'c': 'a'}
    out = M.permute_parts(fp, perm)
    assert out['strength/rate'].iloc[0].tolist() == [3.0, 1.0, 2.0]       # a's value goes to label b
    assert out['sharing/who'].iloc[0].tolist() == [0.2, 0.3, 0.1]         # (a,b)->(b,c), (a,c)->(b,a), (b,c)->(c,a)


def test_require_step0_recorded_only(tmp_path, monkeypatch):
    import json
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    (tmp_path / 'step0.json').write_text(json.dumps(dict(identity_passed=True, recorded_only=['probe_slopes'],
                                                         identities=dict(probe=dict(passed=True),
                                                                         probe_slopes=dict(passed=False)))))
    assert M.require_step0()['identity_passed'] is True


def test_require_step0(tmp_path, monkeypatch):
    import json
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    with pytest.raises(RuntimeError):
        M.require_step0()
    (tmp_path / 'step0.json').write_text(json.dumps(dict(identity_passed=False, identities=dict(
        probe=dict(passed=True), e152_parts=dict(passed=False)))))
    with pytest.raises(RuntimeError, match='e152_parts'):
        M.require_step0()
    assert M.require_step0(passed=False)['identity_passed'] is False
    (tmp_path / 'step0.json').write_text(json.dumps(dict(identity_passed=True, identities=dict(
        probe=dict(passed=True), e152_parts=dict(passed=True)))))
    assert M.require_step0()['identity_passed'] is True


def test_archive_dir(tmp_path, monkeypatch):
    assert M.archive_dir().parts[-3:] == ('data', 'model_outputs', M.EXPERIMENT)
    monkeypatch.setitem(M.DIRS, 'archive', tmp_path)
    assert M.archive_dir() == tmp_path


def test_lock_names_the_new_cells_and_the_runner(monkeypatch):
    from experiments import E158_calyx_grid_reads as G
    monkeypatch.setattr(M, 'RUNNER_COMMIT_N14_N17', 'planted')
    monkeypatch.setattr(M, 'lock_files', lambda: {})
    monkeypatch.setattr(M.H, 'code_commits', lambda: {})
    lock = M.lock_contents()
    assert lock['new_cells'] == [c.name for c in M.NEW_CELLS] and len(lock['new_cells']) == 16
    assert set(lock['calls']['runner']) >= {'run_location', 'read_held'}
    assert [c.name for c in G.new_cells()] == lock['new_cells']
    G.check_lock_cells(lock)


def test_errors_against_the_flies_mean_are_part_views():
    """Step 4's resampled errors with the flies' own mean return E152's part_view / E154's split errors."""
    from collections import namedtuple
    from experiments import E154_sharing_level_pattern as S
    from kcq import population_fit as PF
    rng = np.random.default_rng(5)
    od = ['o1', 'o2', 'o3', 'o4']
    pairs = [f'{a}{PF.PAIR_SEP}{b}' for i, a in enumerate(od) for b in od[i + 1:]]
    def parts(n):
        out = {}
        for q, cols in (('strength/rate', od), ('strength/mean', od), ('sharing/who', pairs),
                        ('sharing/how_strongly', pairs)):
            v = rng.uniform(0.2, 1.5, (n, len(cols)))
            if q.startswith('strength/'):
                v = v / v.mean(axis=1, keepdims=True)
            out[q] = v
        return out
    fp = {q: pd.DataFrame(v, columns=pairs if q.startswith('sharing') else od) for q, v in parts(5).items()}
    idx = pd.MultiIndex.from_tuples([('x', 'P3'), ('y', 'P3')], names=['name', 'wiring'])
    mp = {q: pd.DataFrame(v, columns=pairs if q.startswith('sharing') else od, index=idx) for q, v in parts(2).items()}
    T = namedtuple('T', 'fly_parts odors')
    t = T(fp, tuple(od))
    means = {q: df.mean(axis=0).to_numpy() for q, df in fp.items()}
    ref = S.part_split(fp, mp, od, None, False)
    for gate in ('strength', 'strength_pattern'):
        mine = M._errors_against(t, mp, means, gate, 'validation2/k')
        want = S.gate_error(ref, gate)
        assert np.allclose(mine.to_numpy(), want.to_numpy(), atol=1e-12)


def test_rule2_summary_and_letters():
    df = pd.DataFrame([dict(joint=j, own=j == 200, form='joint', rho=0.9 if j != 5 else 0.6) for j in range(201)])
    s = M.rule2_summary(df)['joint']
    assert s['decides'] and s['least'] == pytest.approx(0.6) and s['n_splits'] == 200
    ch = {'S_a': dict(cell='a314_k3p24_b0p155'), 'T_b': dict(cell='a314_k5p832_b0p155')}
    k = pd.DataFrame([dict(side='S_a', cls='holds', stands=True), dict(side='T_b', cls='holds', stands=True)])
    dets = [dict(gate='strength', factor='aplpn', determined=True)]
    out = M.letters_of('strength', True, ch, k, dets)
    assert out['outcome'] == 'b' and out['i']          # one choice at x5.832: not below the end
    ch['T_b'] = dict(cell='a314_k1p8_b0p155')
    assert M.letters_of('strength', True, ch, k, dets)['outcome'] == 'a'
    assert M.letters_of('strength', False, ch, k, dets)['outcome'] == 'c'
    ch = {'S_a': dict(cell='a31p4_k1_b1'), 'T_b': dict(cell='a31p4_k3p24_b0p155')}
    assert M.letters_of('strength', True, ch, k, dets)['outcome'] == 'e'
    ch = {'S_a': dict(cell='a314_k5p832_b1'), 'T_b': dict(cell='a1000_k5p832_b0p155')}
    assert M.letters_of('strength', True, ch, k, dets)['outcome'] == 'd'
    ch = {'S_a': dict(cell='a314_k1p8_b1'), 'T_b': dict(cell='a314_k5p832_b1')}
    assert M.letters_of('strength', True, ch, k, dets)['outcome'] == 'c'
    assert not M.letters_of('strength', True, {'S_a': dict(cell='a314_k1p8_b1'), 'T_b': dict(cell='a314_k1p8_b0p155')},
                            k, dets)['i']


def test_wait_for_memory(monkeypatch):
    seq = iter([5.0, 12.0])
    monkeypatch.setattr(M, 'mem_available_gb', lambda: next(seq))
    monkeypatch.setattr(M.time, 'sleep', lambda s: None)
    assert M.wait_for_memory(10.0) == 12.0
    assert M.mem_available_gb.__name__ == '<lambda>'


def test_fallback_switches_refuse_until_ruled_and_read_as_set(monkeypatch):
    names = ['c1', 'c2', 'c3']
    check = pd.DataFrame([dict(side='S_a', half='a', cell='c1', passed=False),
                          dict(side='S_a', half='b', cell='c1', passed=True),
                          dict(side='S_a', half='a', cell='c2', passed=True),
                          dict(side='S_a', half='b', cell='c2', passed=True),
                          dict(side='S_a', half='a', cell='c3', passed=True),
                          dict(side='S_a', half='b', cell='c3', passed=True)])
    assert [M.RULINGS[k] for k in M.POST_LOCK_KEYS] == ['all', 'either', 'own_draw', 'j']
    assert 'viki 2026-12-01 01:26' in M.GUARD_RULING_PROVENANCE
    for k in M.POST_LOCK_KEYS:
        monkeypatch.setitem(M.RULINGS, k, None)
    with pytest.raises(RuntimeError):
        M.fallback_modes(check, names)
    with pytest.raises(RuntimeError):
        M.fallback_joint_splits()
    cases = {('all', 'either'): {(n, h): 'own' for n in names for h in 'ab'},
             ('all', 'per_half'): {(n, h): 'own' if h == 'a' else 'once' for n in names for h in 'ab'},
             ('missed', 'either'): {(n, h): 'own' if n == 'c1' else 'once' for n in names for h in 'ab'},
             ('missed', 'per_half'): {(n, h): 'own' if (n, h) == ('c1', 'a') else 'once' for n in names
                                      for h in 'ab'}}
    for (scope, hv), want in cases.items():
        monkeypatch.setitem(M.RULINGS, 'N11_guard_scope', scope)
        monkeypatch.setitem(M.RULINGS, 'N11_guard_halves', hv)
        assert M.fallback_modes(check, names) == want


def test_megamat_all_halves(monkeypatch):
    monkeypatch.setattr(M, 'reading_flies', lambda r: tuple(f'f{i}' for i in range(7 if 'dendrite' in r else 4)))
    assert len(M.megamat_all_halves('megamat/pn_dendrite')) == 70           # every 3- and 4-subset of 7
    assert len(M.megamat_all_halves('megamat/kc_soma')) == 6


def test_letter_i_without_rule_2():
    dets = [dict(gate='strength', factor='aplpn', determined=True)]
    ch = {'S_a': dict(cell='a1000_k5p832_b0p155'), 'T_b': dict(cell='a1000_k5p832_b0p155')}
    out = M.letters_of('strength', False, ch, pd.DataFrame(), dets)
    assert out['outcome'] == 'c' and out['i']
    dets = [dict(gate='strength', factor='aplpn', determined=False)]
    assert not M.letters_of('strength', False, ch, pd.DataFrame(), dets)['i']


def test_the_pattern_spreads_half():
    assert M.PATTERN_SPREAD_HALF == 'b' and 'viki 2026-12-01 02:00' in M.PATTERN_SPREAD_PROVENANCE
    assert M.E154_PATTERN_SPREADS['stage'] == 0.009529 and len(M.E154_PATTERN_SPREADS) == 5


def test_step5_switches_and_paired():
    assert M.STEP5_RULINGS == {'R1': 'S_side_on_T_half_b', 'R2': 'apl16_averaged', 'R3': 'e147_e150_pairs',
                               'R4': 'per_model_fly', 'R5': 'twice_larger_se_floor'}
    assert 'viki 2026-12-01 08:06' in M.STEP5_PROVENANCE
    idx = [(w, f) for w in M.T_WIRINGS for f in ('f0', 'f1', 'f2')]
    fam = pd.Series(1.0, index=pd.MultiIndex.from_tuples(idx))
    cel = pd.Series([0.9 + 0.01 * i for i in range(len(idx))], index=pd.MultiIndex.from_tuples(idx))
    p = M.paired(cel, fam)
    assert p['n'] == 12 and p['mean_change'] == pytest.approx(float((cel - fam).mean()))


def test_class_as_flies_planted(monkeypatch):
    idx = [(w, f) for w in M.T_WIRINGS for f in ('f0', 'f1', 'f2')]
    keys = ['stage', *M.MEGAMAT_READINGS, 'validation2/k', 'validation2/i', 'validation2/j', 'cmix', 'kmix']
    def vals(shift):
        return {k: pd.Series(1.0 + (shift if k in ('stage', *M.MEGAMAT_READINGS) else 0.0) +
                             np.random.default_rng(0).normal(0, 0.001, len(idx)), index=pd.MultiIndex.from_tuples(idx))
                for k in keys}
    monkeypatch.setattr(M, 'fly_values', lambda st, view, half_of: vals(-0.1 if st == 'cell' else 0.0))
    sp = {k: 0.02 for k in keys}
    avg = dict(released_worse=['apl16/on'])
    c = M.class_as_flies('cell', 'S_a', 'strength', 0.0, avg, sp, sp)
    assert c['cls'] == 'megamat only' and 'apl16/on' in c['released_worse']           # R2: APL16 as averaged
    assert M.class_as_flies('cell', 'S_a', 'strength', 0.0, avg, sp, sp, with_apl16=False)['cls'] == 'holds'
    assert M.class_as_flies('cell', 'S_a', 'strength', 0.5, avg, sp, sp)['cls'] == 'does not improve'
