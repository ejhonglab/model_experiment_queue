"""analyses/oracle_glomeruli_by_panel.py on planted runs (no shared data)."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from analyses import E183_step0 as S0
from analyses import oracle_glomeruli_by_panel as O
from kcq import harness as H

E160 = O.E160
PLANTED = ('g03', 'g07', 'g11')


# ---------------------------------------------------------------------------
# the statistic and the set, on planted co-responses

def _wirings(n_kcs=400, n_glom=20, seed=0):
    """Eight made-up wirings: per wiring the KCs' types and their claws per glomerulus (2 to 9 claws, the glomeruli
    drawn in unequal shares)."""
    out = {}
    for j, w in enumerate(O.WIRINGS):
        rng = np.random.default_rng((seed, j))
        p = rng.uniform(0.5, 2.0, n_glom)
        C = np.array([rng.multinomial(n, p / p.sum()) for n in rng.integers(2, 10, n_kcs)], dtype=float)
        out[w] = (rng.choice(['ab', 'g', "a'b'"], n_kcs, p=[0.5, 0.3, 0.2]),
                  pd.DataFrame(C, index=pd.Index(np.arange(n_kcs), name='kc_id'),
                               columns=[f'g{i:02d}' for i in range(n_glom)]))
    return out


def _data(wirings, k_of, n_odors=12):
    """A `PanelData` whose KCs respond to `k_of(wiring index, types, claws)` stimuli."""
    ds = {}
    for j, (w, (types, C)) in enumerate(wirings.items()):
        k = np.minimum(np.asarray(k_of(j, types, C)).astype(int), n_odors)
        on = pd.DataFrame((np.arange(n_odors)[None, :] < k[:, None]).astype(float), index=C.index)
        ds[w] = O.WiringData(kc_type=types, claws=C, on=on)
    panel = O.Panel('made up', 'megamat', tuple(f'o{i}' for i in range(n_odors)))
    gl = list(next(iter(wirings.values()))[1].columns)
    return O.PanelData(panel, ds, pd.DataFrame(), gl)


def test_planted_glomeruli_are_the_set():
    """Co-responses in proportion to a KC's claws from three glomeruli return those three."""
    d = _data(_wirings(), lambda j, t, C: C[list(PLANTED)].sum(axis=1))
    tabs = O.enrichment_tables(d, weight=lambda k: np.asarray(k, dtype=float))
    members, n = O.set_of(tabs)
    assert sorted(members) == sorted(PLANTED)
    assert (n[list(PLANTED)] == 8).all()
    p = tabs[O.POOLED].set_index('glomerulus')
    assert p.enrichment[members].is_monotonic_decreasing
    # the enrichment by hand, on one wiring
    C, w = d.wirings['P1'].claws.to_numpy(), d.wirings['P1'].k()
    e = (w @ C / (w @ C.sum(axis=1))) / (C.sum(axis=0) / C.sum())
    assert np.allclose(tabs['P1'].enrichment, e)


def test_random_co_responses_give_an_empty_set(monkeypatch):
    """Co-responses dealt at random (more of them to KCs of one type and to KCs with more claws, which the null's
    classes hold) return an empty set: one table's threshold is passed by chance in about 5 of 100 seeds, and the set,
    which also needs six of the eight wirings singly, is empty in 95 or more."""
    monkeypatch.setattr(O, 'N_PERM', 400)
    W = _wirings(n_kcs=250, n_glom=12)
    empty = one_table = 0
    for seed in range(100):
        rng = np.random.default_rng((1, seed))
        d = _data(W, lambda j, t, C: rng.binomial(12, 0.03 + 0.02 * C.sum(axis=1) + 0.1 * (t == 'g')))
        tabs = O.enrichment_tables(d)
        empty += not O.set_of(tabs)[0]
        one_table += int(((tabs[O.POOLED].z > tabs[O.POOLED].t)).any())
    assert empty >= 95
    assert 1 <= one_table <= 12


def test_permutations_stay_within_classes_and_repeat():
    st = O.kc_strata(['ab', 'ab', 'g', 'g', 'g', 'ab'], [3, 3, 12, 10, 4, 5])
    assert list(st) == ['ab|03', 'ab|03', 'g|10', 'g|10', 'g|04', 'ab|05']
    a = O.permutations(st, 2, 50)
    np.random.default_rng(0).random(10)
    assert np.array_equal(a, O.permutations(st, 2, 50)) and not np.array_equal(a, O.permutations(st, 3, 50))
    assert (np.sort(a, axis=1) == np.arange(6)).all() and (st[a] == st[None, :]).all()


def test_fewest_holding_half_and_classes():
    assert O.fewest_holding_half(pd.Series(dict(a=1.0, b=5.0, c=4.0))) == ['b']
    assert O.fewest_holding_half(pd.Series(dict(a=2.0, b=4.0, c=4.0))) == ['b', 'c']
    assert O.fewest_holding_half(pd.Series(dtype=float)) == []
    assert [O.kept_class(*x) for x in ((0.5, 0.9), (0.4, 0.9), (0.4, 0.1), (np.nan, 0.9))] == [
        'alike', 'one-sided', 'apart', 'not classed']
    assert O.kept(0.6, 0.7) == pytest.approx(0.5) and np.isnan(O.kept(0.6, 0.5))
    assert O.jaccard(['a', 'b'], ['b', 'c']) == pytest.approx(1 / 3) and np.isnan(O.jaccard([], []))


def test_codrive_is_e17s():
    from experiments.E17_panel_general_apl import glomerulus_scores
    rng = np.random.default_rng(3)
    orn = pd.DataFrame(rng.normal(20, 40, (36, 16)), index=[f'g{i}' for i in range(36)], columns=H.APL16_ODORS)
    x = O.normalized_input(orn)
    assert np.allclose(O.codrive(x.to_numpy()), glomerulus_scores(orn)['codrive'].to_numpy(), atol=1e-10)
    df, rec = O.input_side(orn)
    assert list(df.sort_values('codrive_rank').glomerulus[:8]) == rec['top_eight']
    assert set(rec['set']) == set(df.glomerulus[df.codrive > rec['threshold']])


def test_cross_read_finds_the_same_drive():
    """A panel whose KCs follow the same glomeruli is read well above chance, one that follows none is not."""
    W = _wirings()
    follow = lambda j, t, C: C[list(PLANTED)].sum(axis=1)
    noise = lambda j, t, C: np.random.default_rng((9, j)).binomial(12, 0.1, len(C))
    a, b = _data(W, follow), _data(W, noise)
    assert O.cross_read(O.profile(a), a) > 0.8
    assert abs(O.cross_read(O.profile(a), b) - 0.5) < 0.1
    assert (O.profile(a).abs() <= S0.CLIP + 1e-12).all()


# ---------------------------------------------------------------------------
# a whole run on made-up saved runs

COLS = dict(megamat=O.PANELS[0].odors, apl16=O.PANELS[1].odors, validation2=O.PANELS[5].odors,
            mixtures=O.PANELS[3].odors + O.PANELS[4].odors)


def _fake_run(inp, w, orn, n_kcs=240, n_claws=5):
    """A saved run in kcq.stage_readings' layout: `n_claws` claws a KC, driven by its claws' ORN input."""
    j = O.WIRINGS.index(w)
    rng = np.random.default_rng((7, j))
    gl = list(orn.index) + ['VA1v', 'DA1']                     # two glomeruli without ORN input
    kc = np.repeat(np.arange(n_kcs), n_claws)
    g = rng.permutation(np.resize(np.asarray(gl), len(kc)))
    x = np.vstack([O.normalized_input(orn).to_numpy(), np.zeros((2, orn.shape[1]))])
    drive = x[[gl.index(a) for a in g]]
    kcx = pd.DataFrame(drive).groupby(kc).sum().to_numpy()
    types = np.resize(['ab', 'g'], n_kcs)
    ix = pd.MultiIndex.from_arrays([np.arange(n_kcs), types], names=['kc_id', 'kc_type'])
    cols = [f'{o} @ -3' for o in orn.columns]
    claw_ix = pd.Index(kc, name='kc_id')
    conds = {}
    for c, q in (('on', 0.85), ('off', 0.7)):
        sc = np.where(kcx > np.quantile(kcx, q), 3.0, 0.0)
        conds[c] = dict(spike_counts=pd.DataFrame(sc, index=ix, columns=cols),
                        claw_win=pd.DataFrame(drive, index=claw_ix, columns=cols),
                        claw_pre=pd.DataFrame(0.0, index=claw_ix, columns=cols))
    return SimpleNamespace(tag=f'{inp}_{w}', source='made up', files=[], conditions=conds, orn=orn, input_panel=inp,
                           meta=dict(kc_of_claw=kc, claw_glomerulus=g))


@pytest.fixture
def planted(tmp_path, monkeypatch):
    """The analysis on made-up runs and the committed ORN inputs, with the saved tables that the identities read planted
    in a temporary shared directory. With `state['no_mixtures']`, reading anything of the mixtures fails."""
    from experiments import E134_population_baseline as E134
    from experiments.E17_panel_general_apl import glomerulus_scores
    from pyolfsysm import mb_model
    shared = tmp_path / 'shared'
    for d in ('E160_coresponders', 'E17_panel_general_apl'):
        (shared / 'results' / d).mkdir(parents=True)
    state = dict(no_mixtures=False, missing=())
    lab = H.apl16_orn_deltas()
    glomerulus_scores(lab).to_csv(shared / 'results/E17_panel_general_apl/glomerulus_scores.csv')
    real_mixture_input = E134.mixture_input

    def mixture_input():
        assert not state['no_mixtures'], 'the mixtures were asked for'
        return real_mixture_input()

    def table(inp):
        t = dict(megamat=mb_model.megamat_orn_deltas, validation2=mb_model.validation2_orn_deltas,
                 apl16=H.apl16_orn_deltas, mixtures=mixture_input)[inp]()
        return H.abbrev_columns(t).loc[list(lab.index), list(COLS[inp])]

    def setting_runs(name, inp, wirings):
        assert name == 'family'
        orn = table(inp)
        return {w: _fake_run(inp, w, orn) for w in wirings if (inp, w) not in state['missing']}

    def values_at(run, reading, wiring):
        sc = H.abbrev_columns(run.conditions['on']['spike_counts'])
        return SimpleNamespace(responds=(sc >= 2).astype(float))

    monkeypatch.setattr(E134, 'mixture_input', mixture_input)
    monkeypatch.setattr(E160, 'setting_runs', setting_runs)
    monkeypatch.setattr(E160, 'values_at', values_at)
    monkeypatch.setattr(H, 'shared_dir', lambda: shared)
    for k, v in (('N_PERM', 100), ('N_SHUFFLES', 100), ('N_SPLITS', 3)):
        monkeypatch.setattr(O, k, v)
    # E160's saved lead form and inventory, of the made-up runs
    rows, inv = [], []
    for inp in COLS:
        for w, run in setting_runs('family', inp, O.WIRINGS).items():
            inv.append(dict(key=f'saved_family_{inp}_{w}'.lower(), tag=run.tag))
            if inp == 'megamat':
                resp = values_at(run, 'megamat/kc_soma', w).responds
                cl = E160.kc_classes(run, list(COLS[inp]), resp)
                sh = E160.class_shares(cl['lead_glomerulus'], cl['n_odors'])
                rows.append(sh.assign(model='family', wiring=w, cls='lead_glomerulus'))
    pd.DataFrame(inv).to_csv(shared / 'results/E160_coresponders/inventory.csv', index=False)
    state['shares'] = shared / 'results/E160_coresponders/part_w_shares.csv'
    pd.concat(rows).to_csv(state['shares'], index=False)
    return state


def _run(d, **k):
    return O.run(d, log=lambda s: None, **k)


def test_a_run_writes_every_panel(planted, tmp_path):
    """A run passes every identity (the committed ORN inputs' top eight by codrive among them) and writes the listed
    files over every panel."""
    d = _run(tmp_path / 'out')
    names = {p.name for p in d.iterdir()}
    assert names == {'enrichment.csv', 'sets.json', 'between_panels.csv', 'input_side.csv', 'e14_check.csv',
                     'identities.json', 'provenance.json'}
    S, I, V = (json.loads((d / f'{f}.json').read_text()) for f in ('sets', 'identities', 'provenance'))
    assert S['panels_left_out'] == I['panels_left_out'] == V['panels_left_out'] == [] and not S['stopped_panels']
    assert len(I['identities']) == 8 and all(r['state'] == 'pass' for r in I['identities'])
    assert all(r['ok'] for r in I['checks_beside'])
    assert set(V['runs']) == set(COLS) and 'queue_commit' in V['commits']
    assert S['in_every_panel']['panels'] == ['megamat', 'apl16', 'validation2-15', 'kiwi', 'control']
    assert S['in_every_panel_without_apl16']['panels'] == ['megamat', 'validation2-15', 'kiwi', 'control']
    assert {'validation2-22', 'kiwi-5', 'control-5'} <= {r['stimuli'] for r in S['readings_beside']}
    E = pd.read_csv(d / 'enrichment.csv')
    assert set(E.panel) == {p.name for p in O.PANELS}
    assert (E.note.notna() == (E.panel == 'apl16')).all()
    p = E[(E.panel == 'megamat') & (E.reading == 'A, APL on') & (E.wiring == 'pooled')].set_index('glomerulus')
    assert p.scored.sum() == 36 and list(p.index[~p.scored]) == ['DA1', 'VA1v'] == S['panels']['megamat']['not_scored']
    assert not p.over[['DA1', 'VA1v']].any() and p.z[p.scored].notna().all()
    assert set(p.index[p.in_set.astype(bool)]) == set(S['panels']['megamat']['set'])
    B = pd.read_csv(d / 'between_panels.csv')
    assert len(B) == 10 and {'class', 'class_halves_exchanged'} <= set(B)
    C = pd.read_csv(d / 'e14_check.csv')
    assert set(C.wiring) == set(O.WIRINGS) | {'pooled'} and set(C.model) == {'best family'}
    text = O.tables(d)
    assert 'Not covered' not in text and '### Table 4' in text and 'kiwi' in text


def test_without_the_mixtures_the_other_panels_are_as_they_were(planted, tmp_path):
    """--without-mixtures reads nothing of them, says so, and leaves the other panels' numbers unchanged."""
    b = _run(tmp_path / 'b')
    planted['no_mixtures'] = True
    a = _run(tmp_path / 'a', with_mixtures=False)
    Sa, Sb = (json.loads((d / 'sets.json').read_text()) for d in (a, b))
    assert Sa['panels_left_out'] == ['kiwi', 'control', 'kiwi-5', 'control-5']
    assert Sa['in_every_panel']['panels'] == ['megamat', 'apl16', 'validation2-15']
    assert 'Not covered: kiwi, control, kiwi-5, control-5 (left out' in O.tables(a)
    I = json.loads((a / 'identities.json').read_text())
    assert [r['identity'].split(': ')[-1] for r in I['identities'] if r['state'] == 'left out'] == ['kiwi', 'control']
    assert {n: Sb['panels'][n] for n in Sa['panels']} == Sa['panels']
    keys = {'enrichment.csv': ['panel', 'reading', 'wiring', 'glomerulus'], 'input_side.csv': ['panel', 'glomerulus'],
            'between_panels.csv': ['panel_a', 'panel_b']}
    for f, k in keys.items():
        x, y = (pd.read_csv(d / f).set_index(k).sort_index() for d in (a, b))
        assert len(y) > len(x)
        pd.testing.assert_frame_equal(x, y.loc[x.index], check_exact=True)


def test_a_failed_identity_stops_before_any_table(planted, tmp_path):
    s = pd.read_csv(planted['shares'])
    s.loc[0, 'share_coresponses'] += 1e-6
    s.to_csv(planted['shares'], index=False)
    with pytest.raises(RuntimeError, match='identity'):
        _run(tmp_path / 'out')
    assert [p.name for p in (tmp_path / 'out').iterdir()] == ['identities.json']
    I = json.loads((tmp_path / 'out' / 'identities.json').read_text())
    assert [r['state'] for r in I['identities']].count('fail') == 1


def test_a_missing_run_stops_its_panel_only(planted, tmp_path):
    planted['missing'] = (('validation2', 'M3'),)
    S = json.loads((_run(tmp_path / 'out') / 'sets.json').read_text())
    assert set(S['stopped_panels']) == {'validation2-15', 'validation2-22'}
    assert S['in_every_panel']['panels'] == ['megamat', 'apl16', 'kiwi', 'control']
    planted['missing'] = (('megamat', 'P2'),)
    with pytest.raises(RuntimeError, match='identity'):
        _run(tmp_path / 'out2')
