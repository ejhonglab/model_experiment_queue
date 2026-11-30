"""Tests of experiments/E156_own_steps.py (E156 steps 5 and 6) on planted values (no simulation, no saved run, no
shared data)."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E155_no_step_by_term as E
from experiments import E156_own_steps as M
from experiments import E156_yardstick_like_for_like as L
from kcq import stage_readings as R

ODORS = [f'o{i}' for i in range(6)]
PAIRS = [f'{a}|{b}' for i, a in enumerate(ODORS) for b in ODORS[i + 1:]]
N_BOOT = 200


def _parts(rng, base, shift=0.0, scale=0.05):
    out = {}
    for q in E.PARTS:
        cols = PAIRS if q.startswith('sharing') else ODORS
        v = base[q] + shift + rng.normal(0, scale, len(cols))
        if q in E.STRENGTH_PARTS:
            v = v / v.mean()
        out[q] = pd.Series(v, index=cols)
    return out


@pytest.fixture
def planted(monkeypatch):
    """Four downstream flies at a planted later step 'up/x' -> 'down/x' (and at the bouton step's name)."""
    rng = np.random.default_rng(0)
    base = {q: rng.uniform(0.3, 0.9, len(PAIRS if q.startswith('sharing') else ODORS)) for q in E.PARTS}
    down = {f'd{i}': _parts(rng, base, shift=0.2) for i in range(4)}
    fp = {'down/x': {q: pd.DataFrame({f: v[q] for f, v in down.items()}).T for q in E.PARTS}}
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: fp[source])
    monkeypatch.setattr(E, 'source_flies', lambda source: list(fp[source][E.PARTS[0]].index))
    monkeypatch.setattr(E, 'step_odors', lambda name: tuple(ODORS))
    for n in ('up->x', M.BOUTON_STEP):
        monkeypatch.setitem(E.STEPS, n, E.Step(n, 'up/x', 'down/x', 'stage_before'))
    monkeypatch.setattr(E, '_C', {})
    monkeypatch.setattr(M, '_C', {})
    monkeypatch.setitem(E._C, ('draws', 'down/x', N_BOOT, False),
                        np.random.default_rng(1).integers(0, 4, size=(N_BOOT, 4)))
    dmean = {q: fp['down/x'][q].mean(axis=0) for q in E.PARTS}
    return dict(rng=rng, base=base, dmean=dmean)


def test_a_next_stage_equal_to_its_own_stage_before_reads_level(planted):
    before = _parts(planted['rng'], planted['base'])
    same = {q: s.copy() for q, s in before.items()}
    r = M.own_step_row('up->x', 'family', before, same, n_boot=N_BOOT)
    assert r['read']
    for c in M.CLASS_TERMS:
        assert r[f'{c}:below'] == 0.0 and r[f'{c}:above'] == 0.0 and r[f'{c}:ties'] == N_BOOT
        assert r[f'{c}:cls'] == 'level by its own step'
    near = M.own_step_row('up->x', 'family', before, planted['dmean'], n_boot=N_BOOT)
    assert near['pattern:cls'] == 'nearer by its own step' and 'a description' in near['pattern:wording']
    away = M.own_step_row('up->x', 'family', planted['dmean'], before, n_boot=N_BOOT)
    assert away['strength:cls'] == 'further by its own step' and away['strength:wording'] == away['strength:cls']
    s = M.own_step_row('up->x', 'E141:S_inhadd1000', before, planted['dmean'], no_class=L.NO_CLASS, n_boot=N_BOOT)
    assert s['pattern:cls'] == 'no class' and s['pattern:wording'] == 'no class'
    assert not M.own_step_row('up->x', 'family', None, same)['read']


def _t5(cls_of):
    rows = []
    for st in L.ELEVEN:
        for n in M.LATER_STEPS:
            rec = dict(step=n, setting=st, read=True)
            for c in M.CLASS_TERMS:
                rec[f'{c}:cls'] = 'no class' if st in L.NO_CLASS else cls_of(st, n, c)
            rows.append(rec)
    return pd.DataFrame(rows)


def test_letter_g():
    def want(st, n, c):
        return M.FURTHER_OWN if n == M.BOUTON_STEP else (M.NEARER_OWN if c == 'pattern' else 'level by its own step')
    g = M.letter_g(_t5(want))
    assert g['applies'] is True and not g['off'] and not g['unclassed']
    g = M.letter_g(_t5(lambda st, n, c: 'level by its own step' if (st, n) == ('family', M.BOUTON_STEP) and
                       c == 'strength' else want(st, n, c)))
    assert g['applies'] is False and g['off'] == [f'family@{M.BOUTON_STEP}|strength: level by its own step']
    t = _t5(want)
    t.loc[t['setting'] == 'E136:A1', 'pattern:cls'] = 'no class'      # a failing guard: named, the rest decide
    g = M.letter_g(t)
    assert g['applies'] is True and any(x.startswith('E136:A1@') for x in g['unclassed'])
    t['pattern:cls'] = 'no class'
    assert M.letter_g(t)['applies'] is None


def test_without_class():
    t = _t5(lambda st, n, c: M.NEARER_OWN)
    t['pattern:wording'] = 'x'
    u = M.without_class(t, ['family'])
    assert (u.loc[u['setting'] == 'family', 'pattern:cls'] == 'no class').all()
    assert (u.loc[u['setting'] == 'E136:A1', 'pattern:cls'] == M.NEARER_OWN).all()


def _run(gloms, boutons_of, odors=('2h', 'IaA', 'pa')):
    """A planted saved run: PN rates per glomerulus, `boutons_of` its boutons' glomeruli (in that order), the boutons'
    own values APL-cut (so they differ from the PN's)."""
    rng = np.random.default_rng(5)
    pw = pd.DataFrame(rng.uniform(1, 5, (len(gloms), len(odors))), index=gloms, columns=list(odors))
    pp = pd.DataFrame(rng.uniform(0, 1, (len(gloms), len(odors))), index=gloms, columns=list(odors))
    idx = pd.MultiIndex.from_tuples([(g, 100 + i, 0) for i, g in enumerate(boutons_of)],
                                    names=['glomerulus', 'pn_id', 'bouton_id'])
    bw = pd.DataFrame(pw.loc[list(boutons_of)].to_numpy() - 0.7, index=idx, columns=list(odors))
    bp = pd.DataFrame(pp.loc[list(boutons_of)].to_numpy(), index=idx, columns=list(odors))
    sc = pd.DataFrame(np.zeros((3, len(odors))), columns=list(odors))
    on = dict(pn_win=pw, pn_pre=pp, bouton_win=bw, bouton_pre=bp, spike_counts=sc, responses=sc)
    return R.SavedRun(source='test', tag='t', model='C2', wiring='P3', input_panel='megamat',
                      conditions={'on': on, 'off': dict(on)}, meta=dict(bouton_glomerulus=np.asarray(boutons_of)))


def test_one_bouton_per_glomerulus_with_no_apl_returns_the_dendrites_table():
    gloms = ['DA1', 'DL5', 'VA1d', 'DM1']
    run = _run(gloms, gloms)
    X = M.pn_rates_on_boutons(run)
    D = R.stage_changes(run, 'pn_dendrite', 'on', list(X.columns))
    assert np.array_equal(X.to_numpy(), D.to_numpy())                # the dendrites' table before the reading
    assert list(X.columns) == list(D.columns)
    Y = R.stage_changes(run, 'pn_bouton', 'on', list(X.columns))      # the run's own boutons are not it (APL's cut)
    assert not np.allclose(Y.to_numpy(), D.to_numpy())
    # several boutons per glomerulus, out of order: each carries its glomerulus's PN change
    order = ['DM1', 'DA1', 'DA1', 'VA1d', 'DM1', 'DL5']
    run2 = _run(gloms, order)
    X2 = M.pn_rates_on_boutons(run2)
    D2 = R.stage_changes(run2, 'pn_dendrite', 'on', list(X2.columns))
    assert np.array_equal(X2.to_numpy(), D2.loc[order].to_numpy())
    assert list(M.no_apl_run(run2).conditions) == ['on']
    with pytest.raises(KeyError):
        M.no_apl_run(_run(gloms[:2], ['DA1', 'VA1d']))


def test_bouton_class():
    assert M.bouton_class(0.8, 0.2, 0.05) == M.COUNTING and M.bouton_class(2 / 3, 0.2, 0.05) == M.COUNTING
    assert M.bouton_class(0.2, 0.2, 0.05) == M.APLS and M.bouton_class(1 / 3, 0.2, 0.05) == M.APLS
    assert M.bouton_class(0.5, 0.2, 0.05) == M.BOTH
    assert M.bouton_class(0.9, 0.04, 0.05).startswith('no class')
    assert M.bouton_class(0.9, 0.05, 0.05).startswith('no class')    # at the spread: within it
    assert M.bouton_class(np.nan, 0.2, 0.05) == 'no class'


def test_a_fall_keeps_no_class():
    """The ruling's item 2: a rise within the spread is rise <= spread, so a fall beyond the spread keeps no class
    (the old reading, |rise| <= spread, classed it)."""
    for share in (0.0, 1 / 3, 0.5, 0.8, 1.2):
        assert M.bouton_class(share, -0.2, 0.05).startswith('no class')
        assert M.bouton_class(share, -1e-6, 0.0).startswith('no class')
    assert M.bouton_class(0.8, 0.2, 0.0) == M.COUNTING


def _h(cls_family, cls_a1):
    rows = [dict(setting=s, term='strength', cls=c) for s, c in ((M.FAMILY, cls_family), (M.A1, cls_a1)) if c]
    rows.append(dict(setting=M.FAMILY, term='pattern', cls=M.APLS))          # the pattern does not enter (h)
    return pd.DataFrame(rows)


def test_letter_h_cases():
    """The ruling's item 5: False where either is classed APL's or both, whatever the other; True where both are the
    counting's and the reading's; 'not read' only where neither is classed otherwise and one or both keep no class."""
    nc = "no class (the rise is within the setting's spread over T)"
    assert M.letter_h(_h(M.COUNTING, M.COUNTING))['applies'] is True
    for other in (M.APLS, M.BOTH):
        assert M.letter_h(_h(other, M.COUNTING))['applies'] is False
        assert M.letter_h(_h(M.COUNTING, other))['applies'] is False
        assert M.letter_h(_h(other, nc))['applies'] is False                # a no class beside: still False
        assert M.letter_h(_h(None, other))['applies'] is False              # the family not read at all
    assert M.letter_h(_h(M.COUNTING, nc))['applies'] is None
    assert M.letter_h(_h(nc, 'no class'))['applies'] is None
    assert M.letter_h(_h(M.COUNTING, None))['applies'] is None
    assert M.letter_h(pd.DataFrame())['applies'] is None


def test_step6_rows_on_planted_parts(planted):
    rng = np.random.default_rng(7)
    ws = list(M.T_WIRINGS)

    def table(v, noise):
        return {q: pd.DataFrame([v[q].to_numpy() + rng.normal(0, noise, len(v[q])) for _ in ws], index=ws,
                                columns=v[q].index) for q in v}
    dend = _parts(planted['rng'], planted['base'], shift=0.0)          # far from the bouton flies
    bout = _parts(planted['rng'], planted['base'], shift=-0.3)         # further still: a rise
    saved = {'up/x': table(dend, 1e-3), 'down/x': table(bout, 1e-3)}
    noapl = {'own': table(dend, 1e-3), 'boutons': table(bout, 1e-3)}   # 'own' keeps the dendrites, 'boutons' the rise
    t6, w6 = M.step6_rows(None, 'own', 'rise', settings=['family'], saved_parts=lambda st, rd: saved[rd],
                          noapl_parts=lambda st, k: noapl[k])
    r = t6.set_index('term')
    for c in M.CLASS_TERMS:
        assert r.loc[c, 'rise'] > 0 and r.loc[c, 'share_before_apl_own'] == pytest.approx(0.0, abs=0.05)
        assert r.loc[c, 'share_before_apl_boutons'] == pytest.approx(1.0, abs=0.05)
        assert r.loc[c, 'cls'] == M.APLS and r.loc[c, 'cls_other_curve'] == M.COUNTING
        assert r.loc[c, 'differs_under_other_curve'] and not r.loc[c, 'kept_under_one_spread_only']
    nt = M.near_ties(t6)
    assert sorted(x['term'] for x in nt) == sorted(M.CLASS_TERMS) and all(x['differs_under_other_curve'] for x in nt)
    t6b, _ = M.step6_rows(None, 'boutons', 'rise', settings=['family'], saved_parts=lambda st, rd: saved[rd],
                          noapl_parts=lambda st, k: noapl[k])
    assert (t6b.set_index('term').loc[list(M.CLASS_TERMS), 'cls'] == M.COUNTING).all()
    assert M.letter_h(t6b.assign(setting='family').pipe(
        lambda d: pd.concat([d, d.assign(setting=M.A1)])))['applies'] is True
    # the family APL's with A1 not read: False (the ruling's item 5; under the old rule 'not read')
    assert M.letter_h(t6.assign(setting='family'))['applies'] is False
    assert 'level' in set(t6['term']) and len(w6) == 3 * 2 * len(ws)
    with pytest.raises(ValueError):
        M.step6_rows(None, 'x', 'rise', saved_parts=lambda st, rd: saved[rd])


def test_step6_refuses_until_ruled(monkeypatch):
    monkeypatch.setattr(M, 'STEP6_RULING', None)
    with pytest.raises(RuntimeError, match='not ruled'):
        M.part_step6()
    monkeypatch.setattr(M, 'STEP6_RULING', 'a planner, then')
    monkeypatch.setattr(M, 'STEP6_CURVE', 'own')
    monkeypatch.setattr(M, 'STEP6_SPREAD', None)
    with pytest.raises(RuntimeError, match='not ruled'):
        M.require_step6_ruling()
    monkeypatch.setattr(M, 'STEP6_SPREAD', 'rise')
    assert M.require_step6_ruling() == ('a planner, then', 'own', 'rise')


def test_score_steps_5_6_reads_its_own_lock(tmp_path, monkeypatch):
    monkeypatch.setitem(L.DIRS, 'results', tmp_path)
    with pytest.raises(RuntimeError, match='have not run'):
        M.score_steps_5_6(dict(sha256='a'))
    (tmp_path / 'step5.json').write_text(json.dumps(dict(lock_sha256='a', g=dict(applies=True), no_class=[])))
    out = M.score_steps_5_6(dict(sha256='a'))
    assert out['outcomes'] == ['g'] and out['h']['applies'] is None and 'step6' in out['waits']
    (tmp_path / 'step6.json').write_text(json.dumps(dict(lock_sha256='b', h=dict(applies=True))))
    assert M.score_steps_5_6(dict(sha256='a'))['outcomes'] == ['g']           # step 6 on another lock: not read
    (tmp_path / 'step6.json').write_text(json.dumps(dict(lock_sha256='a', h=dict(applies=True), ruling='r')))
    assert M.score_steps_5_6(dict(sha256='a'))['outcomes'] == ['g', 'h']


def test_named_settings():
    assert set(M.STEP6_SETTINGS) <= set(L.MEGAMAT_23) and set(M.H_SETTINGS) <= set(M.STEP6_SETTINGS)
    assert set(L.ELEVEN) <= set(L.MEGAMAT_23)
    assert [n for n, _, _ in M.G_CELLS] == [M.BOUTON_STEP, M.BOUTON_STEP, 'pn_bouton->kc_claw', 'kc_claw->kc_soma']
    assert M.LATER_STEPS == ('pn_dendrite->pn_bouton', 'pn_bouton->kc_claw', 'kc_claw->kc_soma')
    # the ruling of notes/E156_rulings.md, recorded before any step-6 statistic
    assert M.STEP6_CURVE == 'own' and M.STEP6_SPREAD == 'boutons' and 'E156_rulings.md' in M.STEP6_RULING
    assert M.require_step6_ruling()[1:] == ('own', 'boutons')
