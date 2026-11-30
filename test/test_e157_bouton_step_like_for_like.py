"""Tests of experiments/E157_bouton_step_like_for_like.py on planted values (no simulation, no shared data)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E157_bouton_step_like_for_like as M


def test_units_of():
    t = pd.DataFrame([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]], index=['A', 'B', 'C'], columns=['o1', 'o2'])
    X, g = M.units_of(t)
    assert len(X) == 3 and list(g) == ['A', 'B', 'C']
    X, g = M.units_of(t, pd.Series({'A': 2, 'B': 0, 'C': 3}))
    assert list(g) == ['A', 'A', 'C', 'C', 'C'] and X.iloc[2].tolist() == [5.0, 6.0]
    X, g = M.units_of(t, pd.Series({'A': 1, 'B': 1, 'C': 1}))
    assert (X.to_numpy() == t.to_numpy()).all()          # every count at one: the table counted once


def test_rise_parts_add_up():
    terms = pd.DataFrame({'pattern': [0.70, 0.71, 0.95, 0.97], 'strength': [1.05, 1.00, 1.08, 1.06]},
                         index=[1, 2, 3, 4])
    p = M.rise_parts(terms)
    for c in ('pattern', 'strength'):
        assert p[c]['counting'] + p[c]['reading'] == pytest.approx(p[c]['rise'])
        assert p[c]['count_first']['counting'] + p[c]['count_first']['reading'] == pytest.approx(p[c]['rise'])
        assert p[c]['read_first']['counting'] + p[c]['read_first']['reading'] == pytest.approx(p[c]['rise'])
    assert p['pattern']['rise'] == pytest.approx(0.27) and p['pattern']['counting'] == pytest.approx(0.015)
    assert M.rise_class(p['pattern']['counting'], p['pattern']['rise']) == "the reading's"
    assert M.rise_class(0.2, 0.25) == "the counting's" and M.rise_class(0.1, 0.2) == 'both'
    assert M.rise_class(0.1, -0.2) == 'no class'


def test_units_in_a_given_order():
    t = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=['A', 'B'], columns=['o1', 'o2'])
    X, g = M.units_of(t, np.array(['B', 'A', 'Z', 'B']))     # a run's bouton order; Z has no row, so no unit
    assert list(g) == ['B', 'A', 'B'] and X.iloc[0].tolist() == [3.0, 4.0]


ODORS = [f'o{i}' for i in range(6)]


def _flies(rng, n_flies=4, n_gl=5):
    gl = [f'G{i}' for i in range(n_gl)]
    return {f'f{k}': pd.DataFrame(rng.normal(2.0, 1.5, (n_gl, len(ODORS))), index=gl, columns=ODORS)
            for k in range(n_flies)}


@pytest.fixture
def dendrite_flies(monkeypatch):
    """Planted dendrite flies, their views as the dendrite flies are read (criterion 2.0), and a reference whose entries
    are theirs."""
    from experiments import E155_no_step_by_term as E
    from kcq import population_fit as PF
    rng = np.random.default_rng(3)
    flies = _flies(rng)
    views = {f: PF.population_views(PF.Population.from_criterion(t, 2.0, named_units=True), ODORS,
                                    parts=list(E.PARTS)) for f, t in flies.items()}
    parts = {q: pd.DataFrame({f: v[q] for f, v in views.items()}).T for q in E.PARTS}
    ref = E.Ref(parts=parts, mean={q: df.mean(axis=0) for q, df in parts.items()}, units={q: 1.0 for q in E.PARTS},
                flies=list(flies), odors=tuple(ODORS))
    monkeypatch.setattr(M, 'reference', lambda: ref)
    monkeypatch.setattr(M, '_dendrite_criterion', lambda: 2.0)
    return flies, parts


def test_rung1_of_each_flys_own_is_the_yardstick(dendrite_flies):
    """Rung 1 of each fly's own tables, the mean of the flies' views, is the dendrite flies' mean view (the yardstick)."""
    from kcq import population_fit as PF
    flies, parts = dendrite_flies
    r1 = PF.mean_views([M.dendrite_reading_views(t) for t in flies.values()])
    for q, df in parts.items():
        assert np.allclose(r1[q].reindex(df.columns).to_numpy(), df.mean(axis=0).to_numpy(), atol=1e-12,
                           equal_nan=True)


def test_counts_at_one_change_nothing(dendrite_flies):
    flies, _ = dendrite_flies
    t = flies['f0']
    a, b = M.dendrite_reading_views(t), M.dendrite_reading_views(t, pd.Series(1, index=t.index))
    for q in a:
        assert np.allclose(a[q].to_numpy(), b[q].to_numpy(), atol=1e-12, equal_nan=True)


def test_like_for_like_put_in_as_a_setting_reads_level(monkeypatch):
    """The like-for-like yardstick against itself: level, every resample a tie (E156's pairing at a planted step)."""
    from experiments import E155_no_step_by_term as E
    rng = np.random.default_rng(0)
    pairs = [f'{a}|{b}' for i, a in enumerate(ODORS) for b in ODORS[i + 1:]]

    def parts(shift=0.0):
        out = {}
        for q in E.PARTS:
            cols = pairs if q.startswith('sharing') else ODORS
            v = rng.uniform(0.3, 0.9, len(cols)) + shift
            out[q] = pd.Series(v / v.mean() if q in E.STRENGTH_PARTS else v, index=cols)
        return out
    down = {f'd{i}': parts(0.2) for i in range(4)}
    fp = {'down/x': {q: pd.DataFrame({f: v[q] for f, v in down.items()}).T for q in E.PARTS},
          'up/x': {q: pd.DataFrame({f: v[q] for f, v in down.items()}).T for q in E.PARTS}}
    monkeypatch.setattr(E, 'flies_parts', lambda source, odors: fp[source])
    monkeypatch.setattr(E, 'source_flies', lambda source: list(fp[source][E.PARTS[0]].index))
    monkeypatch.setattr(E, 'step_odors', lambda name: tuple(ODORS))
    monkeypatch.setitem(E.STEPS, 'up->x', E.Step('up->x', 'up/x', 'down/x', 'stage_before'))
    monkeypatch.setattr(E, '_C', {})
    monkeypatch.setitem(E._C, ('draws', 'down/x', 200, False), np.random.default_rng(1).integers(0, 4, size=(200, 4)))
    monkeypatch.setattr(M, 'STEP', 'up->x')
    l4l = parts(0.05)
    p = M.pair(l4l, {q: s.copy() for q, s in l4l.items()}, n_boot=200)
    for c in M.CLASS_TERMS:
        assert p[f'{c}:below'] == 0.0 and p[f'{c}:above'] == 0.0 and p[f'{c}:ties'] == 200
        assert p[f'{c}:cls'] == 'level with no step'


def test_the_ruling_in_the_lock():
    assert M.FLY_GLOMERULI == 'all' and M.DFF_LADDER == {1: 'noise', 2: 'noise', 3: 'dff', 4: 'dff'}
    assert M.E_EIGHT[0] == M.A1 and len(M.E_EIGHT) == 8 and 'E141:S_inhadd1000' not in M.E_EIGHT
    assert M.E145_A1_DUPLICATE_OF == {'E145_A1': M.A1} and M.E_BESIDE == ('E145_F', 'E145_W', 'E145_X')
    assert M.RULING_TEXT[0].startswith("## Ruling on E157's readings before the lock")
    assert any('claude-fable-5-2' in x for x in M.RULING_TEXT) and 'claude-fable-5-2' in M.RULING_PROVENANCE
    assert M.prediction()['predicted_outcome'] == '(a) or (b), even'
    assert {'e_settings', 'e_family', 'j_pattern', 'j_strength'} <= set(M.prediction()['per_class'])


def test_layout():
    t = pd.DataFrame([[1.0], [2.0], [3.0]], index=['C', 'A', 'B'], columns=['o1'])
    lay = np.array(['A', 'A', 'B', 'C', 'C', 'C'])
    X, g = M.units_of(t, None, lay)
    assert list(g) == ['A', 'B', 'C']
    X, g = M.units_of(t, pd.Series({'A': 2, 'B': 1, 'C': 3}), lay)
    assert list(g) == list(lay)                         # the counts in the layout's order: the run's own layout
    X1, g1 = M.units_of(t, pd.Series(1, index=t.index), lay)
    X3, g3 = M.units_of(t, None, lay)
    assert list(g1) == list(g3) and X1.equals(X3)       # rung 4 with every count at one has rung 3's layout


def test_letters_planted():
    r = "the yardstick is the reading's"
    c = {'pattern': dict(readings=r, rise="the reading's"), 'strength': dict(readings='no', rise="the reading's")}
    assert M.outcome_of(c) == 'b'
    c2 = {'pattern': dict(readings='no', rise='both'), 'strength': dict(readings=r, rise="the counting's",
                                                                        rise_near_tie=True, rise_28='both')}
    assert M.outcome_of(c2) == 'b'
    cls = {('each_flys_own', 'noise', True): c, ('each_flys_own', 'dff', True): c2,
           ('mean_table', 'noise', True): c, ('mean_table', 'dff', True): c}
    assert M.letter_f(cls)['applies']
    j = M.letter_j(cls)                       # the same letter with the terms exchanged: unit-dependent on both
    assert j['outcome_dff'] == j['outcome_noise'] == 'b'
    assert j['clauses'] == {'j_pattern': 'does not hold', 'j_strength': 'does not hold'}
    nt = M.near_ties(cls)
    assert {(x['kind'], x['units'], x['term']) for x in nt} == {('readings, the mean table', 'dff', 'pattern'),
                                                                ('readings, the mean table', 'dff', 'strength'),
                                                                ('rise, the 28 alone', 'dff', 'strength')}
    names = list(M.MEGAMAT_23)
    df = pd.DataFrame(dict(name=names, read=True, no_class=[n in M.NO_CLASS for n in names],
                           **{'mean_table:pattern:cls': ['further than no step'] * len(names),
                              'mean_table:strength:cls': ['nearer than no step'] * len(names),
                              'e155_cls:strength': ['level with no step'] * len(names),
                              'value:strength': [0.9] * len(names)}))
    d = M.letter_d(df)
    assert not d['applies'] and d['of'] == 22
    e = M.letter_e(df)
    assert e['clauses'] == {'e_settings': 'holds', 'e_family': 'holds'} and set(e['beside']) == set(M.E_BESIDE)
    assert e['family']['as_scored'] == 'level with no step' and list(e['no_class_beside']) == ['E141:S_inhadd1000']
    df.loc[df['name'] == 'E139:K_inhadd1000', 'mean_table:strength:cls'] = 'level with no step'
    df.loc[df['name'] == 'family', 'mean_table:pattern:cls'] = 'level with no step'
    assert M.letter_e(df)['clauses']['e_settings'] == 'does not hold' and M.letter_d(df)['settings'] == ['family']
    df.loc[df['name'] == 'E139:K_inhadd1000', 'mean_table:strength:cls'] = 'nearer than no step'
    df.loc[df['name'] == 'E141:G_inhadd1000', 'read'] = False
    assert M.letter_e(df)['clauses']['e_settings'] == 'not read'
    df.loc[df['name'] == 'family', 'mean_table:strength:cls'] = 'level with no step'
    assert M.letter_e(df)['clauses']['e_family'] == 'does not hold'


def test_lock_written_once(tmp_path, monkeypatch):
    copy = tmp_path / 'E157_lock.json'
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(experiment=M.EXPERIMENT, time='t', a=1))
    M.part_lock()
    assert copy.read_bytes() == (tmp_path / 'r' / 'lock.json').read_bytes()
    M.part_lock()                                     # the same contents: not rewritten
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(experiment=M.EXPERIMENT, time='t', a=2))
    with pytest.raises(RuntimeError):
        M.part_lock()
    copy.unlink()
    (tmp_path / 'r' / 'lock.json').unlink()
    (tmp_path / 'r' / 'step1.json').write_text('{}')
    with pytest.raises(PermissionError):
        M.part_lock()
    with pytest.raises(PermissionError):
        M.require_lock(copy, tmp_path / 'r' / 'lock.json')
