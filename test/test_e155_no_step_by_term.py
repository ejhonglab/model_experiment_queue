"""Tests of experiments/E155_no_step_by_term.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E155_no_step_by_term as E

ODORS = [f'o{i}' for i in range(7)]
PAIRS = [f'{a}|{b}' for i, a in enumerate(ODORS) for b in ODORS[i + 1:]]


def _flies(rng, n, shift=0.0, scale=0.05, base=None):
    base = base if base is not None else {q: rng.uniform(0.3, 0.9, len(PAIRS if q.startswith('sharing') else ODORS))
                                          for q in E.PARTS}
    out = {}
    for q in E.PARTS:
        cols = PAIRS if q.startswith('sharing') else ODORS
        A = base[q][None, :] + shift + rng.normal(0, scale, (n, len(cols)))
        if q in E.STRENGTH_PARTS:
            A = A / A.mean(axis=1, keepdims=True)
        out[q] = pd.DataFrame(A, index=[f'f{i}' for i in range(n)], columns=cols)
    return out, base


@pytest.fixture
def planted(monkeypatch):
    rng = np.random.default_rng(0)
    parts = {}
    parts['up'], base = _flies(rng, 6)
    parts['same'] = {q: df.copy() for q, df in parts['up'].items()}
    parts['down'], _ = _flies(rng, 5, shift=0.25, base=base)
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: parts[source])
    monkeypatch.setattr(E, 'source_flies', lambda source: list(parts[source][E.PARTS[0]].index))
    monkeypatch.setattr(E, 'step_odors', lambda name: tuple(ODORS))
    monkeypatch.setitem(E.STEPS, 'up->same', E.Step('up->same', 'up', 'same', 'stage_before'))
    monkeypatch.setitem(E.STEPS, 'up->down', E.Step('up->down', 'up', 'down', 'stage_before'))
    monkeypatch.setattr(E, '_C', {})
    return parts


def test_same_stage_gives_zero(planted):
    y = E.yardstick('up->same')
    for c in ['strength', 'level', 'pattern', 'sharing'] + [f'{q}:{t}' for q in E.SHARING_PARTS
                                                           for t in ('level', 'spread', 'order', 'pattern')]:
        assert abs(y[c]) < 1e-6, c          # the order is a root of a difference of rounded products


def test_split_adds_up_and_classes(planted, monkeypatch):
    y = E.yardstick('up->down')
    assert y['level'] ** 2 + y['pattern'] ** 2 == pytest.approx(y['sharing'] ** 2)
    assert y['sharing/who:level'] < 0               # the upstream flies' distances sit below the downstream flies'
    ref = E.reference('up->down')
    down_mean = dict(ref.mean)
    up_mean = E.yardstick_views('up->down')
    monkeypatch.setitem(E._C, ('draws', 'down', 200, False),
                        np.random.default_rng(1).integers(0, 5, size=(200, 5)))
    monkeypatch.setitem(E._C, ('draws', 'up', 200, True), np.random.default_rng(2).integers(0, 6, size=(200, 6)))
    Wd, Wu = E.paired_weights('up->down', 200)
    assert Wd.shape == (200, 5) and Wu.shape == (200, 6) and np.allclose(Wd.sum(axis=1), 1)
    ys = [E.terms([E.yardstick_views('up->down', Wu[b])], ref, {q: m[b] for q, m in ref.means_of(Wd).items()}).iloc[0]
          for b in range(200)]
    ys = pd.DataFrame(ys)
    at_down, = E.resampled_terms([down_mean], 'up->down', Wd)
    for term in ('pattern', 'strength'):
        # a model equal to the downstream flies' mean is nearer; one equal to the yardstick on every resample is level
        assert E.classify(E.nearer_share(at_down, ys, term), E.further_share(at_down, ys, term)) == \
            'nearer than no step'
        assert E.classify(E.nearer_share(ys, ys, term), E.further_share(ys, ys, term)) == 'level with no step'
    assert E.classify(0.1, 0.85) == 'further than no step' and E.classify(0.5, 0.5) == 'level with no step'
    assert E.wording('nearer than no step', 'strength') == 'nearer than no step'
    assert 'a description' in E.wording('nearer than no step', 'pattern')


def test_own_change_equal_to_the_flies_gives_zero(planted):
    ref = E.reference('up->down')
    up_mean = E.yardstick_views('up->down')
    # a model whose own change is the flies' change, from a model upstream view of its own
    m_up = {q: up_mean[q] * 1.3 + 0.1 for q in up_mean}
    m_down = {q: m_up[q] + (ref.mean[q] - up_mean[q]) for q in up_mean}
    t = E.terms([E.own_change_views('up->down', m_up, m_down)], ref).iloc[0]
    for c in ('strength', 'level', 'pattern', 'sharing'):
        assert abs(t[c]) < 1e-6, c


def test_resample_modes(planted, monkeypatch):
    monkeypatch.setitem(E._C, ('draws', 'down', 300, False), np.random.default_rng(1).integers(0, 5, size=(300, 5)))
    monkeypatch.setitem(E._C, ('draws', 'up', 300, True), np.random.default_rng(2).integers(0, 6, size=(300, 6)))
    up_mean = E.yardstick_views('up->down')
    Wd, _ = E.paired_weights('up->down', 300)
    model, = E.resampled_terms([up_mean], 'up->down', Wd)
    for term in ('pattern', 'strength', 'sharing/who:level'):
        # under 'fixed' a model equal to the upstream flies' mean ties with the yardstick on every resample
        c = E.setting_class(model, 'up->down', 'fixed', term, 300)
        assert c['share_below'] == 0.0 and c['share_above'] == 0.0 and c['cls'] == 'level with no step'
        assert E.control_rows('up->down', 300)[term].equals(E.yardstick_rows('up->down', 'fixed', 300)[term])
    # under 'paired' the resampled yardstick carries the upstream flies' sampling: the control's share is reported
    c = E.setting_class(model, 'up->down', 'paired', 'pattern', 300)
    assert 0.0 < c['share_below'] < 1.0 and c['share_below'] + c['share_above'] == pytest.approx(1.0)
    # the vectorized split is E154's split_terms
    rng = np.random.default_rng(5)
    A, m = rng.uniform(0, 1, (4, 21)), rng.uniform(0, 1, 21)
    A[1, 3] = np.nan
    t, u = E.split_rows(A, m, 0.3), E.S4.split_terms(A, m, 0.3)
    for k in u:
        assert np.allclose(t[k], u[k], atol=1e-12, equal_nan=True), k


def test_lock_needs_the_ruling(monkeypatch, tmp_path):
    monkeypatch.setattr(E, 'RESAMPLE_DECIDES', None)
    with pytest.raises(RuntimeError, match='ruling'):
        E.lock_contents()
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'r')
    copy = tmp_path / 'E155_lock.json'
    monkeypatch.setattr(E, 'LOCK_COPY', copy)
    monkeypatch.setattr(E, 'lock_contents', lambda: dict(experiment=E.EXPERIMENT, resampling=dict(decides='fixed'),
                                                         time='t'))
    (tmp_path / 'r').mkdir()
    (tmp_path / 'r' / 'step0.json').write_text('{}')
    with pytest.raises(PermissionError):
        E.part_lock()
    (tmp_path / 'r' / 'step0.json').unlink()
    E.part_lock()
    assert copy.read_bytes() == (tmp_path / 'r' / 'lock.json').read_bytes()
    with pytest.raises(PermissionError, match='not committed'):
        E.require_lock(copy=copy, shared=tmp_path / 'r' / 'lock.json')
    pr = E.prediction()
    assert pr['predicted_outcome'] == 'a' and pr['per_class']['k']['predicted'] == 'holds'


def test_classes_at_planted(planted, monkeypatch):
    monkeypatch.setitem(E._C, ('draws', 'down', 300, False), np.random.default_rng(1).integers(0, 5, size=(300, 5)))
    monkeypatch.setitem(E._C, ('draws', 'up', 300, True), np.random.default_rng(2).integers(0, 6, size=(300, 6)))
    ref = E.reference('up->down')
    views = {'at_down': dict(ref.mean), 'at_up': E.yardstick_views('up->down'), 'E141:S_inhadd1000': dict(ref.mean)}
    monkeypatch.setattr(E, 'setting_views', lambda name, st, wirings=E.T_WIRINGS, odors=None: views.get(st))
    x = E.classes_at('up->down', list(views), ['fixed', 'paired'], n_boot=300).set_index('name')
    assert x.loc['at_down', 'fixed:pattern:cls'] == 'nearer than no step'
    assert x.loc['at_up', 'fixed:pattern:cls'] == 'level with no step' and x.loc['at_up', 'fixed:pattern:below'] == 0
    assert x.loc['E141:S_inhadd1000', 'fixed:strength:cls'] == 'no class'
    assert 0 < x.loc['at_up', 'paired:pattern:control_below'] < 1
    assert x.loc['at_up', 'paired:pattern:below'] == x.loc['at_up', 'paired:pattern:control_below']
    assert 'a description' in x.loc['at_down', 'fixed:pattern:wording']


def test_letters_and_choice_planted():
    rows = []
    eleven = [n for n in E.ELEVEN if n not in E.NO_CLASS_BAND]
    for n in E.STEPS:
        names = list(E.MEGAMAT_23) if E.STEPS[n].down in E.P.MEGAMAT_READINGS else list(E.P.SETTINGS)
        for s in names:
            pat = 'further than no step'
            if n == 'kc_claw->kc_soma' and s == 'E139:F_inhadd314':
                pat = 'nearer than no step'
            rows.append({'step': n, 'name': s, 'fixed:pattern:cls': pat, 'fixed:pattern:above': 1.0,
                         'fixed:strength:cls': 'level with no step'})
    st = pd.DataFrame(rows)
    s1 = dict(i=dict(applies=True), j=dict(applies=False, marked=[]))
    ml = E.my_letters(st, s1, dict(k=True), dict(identity_passed=True), 'fixed')
    assert ml['first'] == 'a' and ml['megamat_nearer'] == ['E139:F_inhadd314'] and ml['d'] and ml['g'] and ml['k']
    assert not ml['l'] and ml['i'] and not ml['j']
    st.loc[(st['step'] == 'orn->cmix') & (st['name'] == 'family'), 'fixed:pattern:cls'] = 'nearer than no step'
    st.loc[(st['step'] == 'orn->pn_bouton') & (st['name'] == 'family'), 'fixed:pattern:cls'] = 'level with no step'
    ml = E.my_letters(st, s1, dict(k=False), dict(identity_passed=False), 'fixed')
    assert ml['first'] == 'c' and not ml['d'] and ml['l'] and not ml['k']
    assert eleven[0] == 'family'
    vals = pd.DataFrame({'validation2/k': [1.10, 1.07, 1.12], 'apl16/on': [1.03, 1.06, 1.09],
                         'apl16/off': [1.13, 1.10, 1.07]}, index=['family', 'E141:D5.8_inhadd1000', 'E139:K_inhadd1000'])
    vals['together'] = np.sqrt((vals ** 2).mean(axis=1))
    ch = E.released_choice(vals, list(vals.index))
    assert ch['validation2/k'] == 'E141:D5.8_inhadd1000' and ch['apl16/on'] == 'family'
    assert E.choice_class({'E139:K_inhadd1000': 0.85, 'family': 0.15}, 'E139:K_inhadd1000')['k'] is False
    assert E.choice_class({'E139:K_inhadd1000': 0.6, 'family': 0.4}, 'E139:K_inhadd1000')['near_tie']
    assert E.choice_class({'E141:D5.8_inhadd1000': 0.9}, 'E141:D5.8_inhadd1000')['end_of_range']


def test_flies_alone_planted(planted):
    loo = E.loo_terms('up->down')
    assert list(loo.index) == [f'f{i}' for i in range(5)]
    ref = E.reference('up->down')
    q = 'sharing/who'
    a = ref.parts[q].iloc[0].to_numpy()
    m = ref.parts[q].iloc[1:].mean(axis=0).to_numpy()
    assert loo.loc['f0', f'{q}:error'] == pytest.approx(np.sqrt(np.mean((a - m) ** 2)) / ref.units[q])
    # the units as scored are the root mean square of one fly from the others, so the flies' errors average to 1
    assert np.sqrt(np.mean(loo[f'{q}:error'] ** 2)) == pytest.approx(1.0)
    up = E.upstream_terms('up->down')
    assert len(up) == 6 and (up['sharing/who:level'] < 0).all()


def test_seeds_are_the_draws(monkeypatch):
    monkeypatch.setattr(E, '_e143_draws', lambda: {'megamat/kc_soma': None})
    sd = E.seeds()
    assert sd['megamat/pn_dendrite']['upstream'] == [E.UP_SEED, E.SOURCES.index('megamat/pn_dendrite')]
    assert sd['megamat/kc_soma']['downstream'] == "E143's draws"
    assert sd['validation2/i']['downstream'] == [E.UP_SEED + 1, E.SOURCES.index('validation2/i')]
    monkeypatch.setattr(E, '_C', {})
    monkeypatch.setattr(E, 'source_flies', lambda source: ['a', 'b', 'c'])
    d = E.draws_of('validation2/i', 10)
    assert (d == np.random.default_rng([E.UP_SEED + 1, E.SOURCES.index('validation2/i')]).integers(0, 3, size=(10, 3))).all()
    u = E.draws_of('megamat/pn_dendrite', 10, upstream=True)
    assert (u == np.random.default_rng([E.UP_SEED, E.SOURCES.index('megamat/pn_dendrite')]).integers(0, 3, size=(10, 3))).all()


def test_letter_j_per_term():
    rows = []
    for n in E.FLIES_ORN_STEPS:
        for t in E.CLASS_TERMS:
            mi = 2.0 if (n == 'orn->kc_soma' and t == 'pattern') else 1.0
            y = 5.0 if (n == 'orn->kc_claw' and t == 'strength') else 1.0     # read once outside its own interval
            rows.append(dict(step=n, term=t, yardstick=y, p5=0.9, p95=1.1, model_input=mi,
                             model_input_outside=not (0.9 <= mi <= 1.1)))
    j = E.letter_j(pd.DataFrame(rows))
    assert j['by_term']['pattern']['applies'] and j['by_term']['pattern']['marked'] == ['orn->kc_soma']
    assert not j['by_term']['strength']['applies'] and j['by_term']['strength']['no_class'] == ['orn->kc_claw']
    assert E.outcome_text('j_pattern').endswith('On the pattern of sharing.')


def test_megamat_23_are_the_entrys():
    assert len(E.MEGAMAT_23) == 23 and not set(E.MEGAMAT_23) & set(E.E135_ARMS) and len(E.E135_ARMS) == 9
    assert {'E145_A1', 'E145_F', 'E145_W', 'E145_X'} <= set(E.MEGAMAT_23) and E.D_BESIDE == E.E135_ARMS


def test_d_reads_the_settings_that_keep_a_class():
    rows = []
    for n in E.BEFORE_CALYX_STEPS:
        for s in E.MEGAMAT_23:
            no = s in E.NO_CLASS_BAND
            rows.append({'step': n, 'name': s, 'fixed:pattern:cls': 'no class' if no else 'further than no step',
                         'fixed:pattern:above': 1.0 if no else 0.99, 'fixed:strength:cls': 'level with no step'})
    st = pd.DataFrame(rows)
    s1 = dict(i=dict(applies=False), j={})
    ml = E.my_letters(st, s1, dict(k=False), dict(identity_passed=True), 'fixed')
    assert ml['d'] and ml['d_all_23'] and not ml['d_marked'] and len(ml['d_settings']) == 22
    st.loc[(st['name'] == 'E141:S_inhadd1000') & (st['step'] == 'orn->pn_bouton'), 'fixed:pattern:above'] = 0.5
    ml = E.my_letters(st, s1, dict(k=False), dict(identity_passed=True), 'fixed')
    assert ml['d'] and ml['d_marked'] and not ml['d_all_23']
    assert ml['d_without_class_above']['E141:S_inhadd1000']['orn->pn_bouton'] == 0.5


def test_side_and_the_rereads_mark():
    assert E._side(0.9, 1.0) == 'below' and E._side(1.1, 1.0) == 'above' and E._side(1.0, 1.0) == 'tie'
    # marked only where the two fall on opposite sides of the yardstick
    assert {E._side(0.9, 1.0), E._side(1.2, 1.1)} == {'below', 'above'}
    assert {E._side(0.9, 1.0), E._side(0.8, 1.1)} != {'below', 'above'}
