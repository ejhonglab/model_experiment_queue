"""Tests of experiments/E153_classes_resampled.py (E153's steps 2 and 3) on planted values: no simulation, no shared
data."""
import itertools
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E152_odor_sampling as P
from experiments import E153_classes_resampled as S

B, G = S.B, S.G
MEGA_ODORS = tuple(f'o{i}' for i in range(6))
PANEL_ODORS = {'validation2/k': tuple(f'v{i}' for i in range(5)), 'cmix': tuple(f'c{i}' for i in range(4)),
               'apl16/on': tuple(f'a{i}' for i in range(5)), 'apl16/off': tuple(f'a{i}' for i in range(5)),
               'kmix': tuple(f'k{i}' for i in range(4))}
N_FLIES = 4
SPECIAL = 1                 # the fly that carries the fly-borne class (in E136's held-out half b = (1, 3))
SINGLE = 'o3'               # the odor that carries the odor-borne class (at the somata)
E136 = {'a': 'sub:0-2', 'b': 'sub:1-3'}
PAIRS = ['sub:0-1', 'sub:0-2', 'sub:0-3', 'sub:1-2', 'sub:1-3', 'sub:2-3']
# planted settings: X a fall common to all flies and odors; Y a fall at the somata carried by one fly; Y2 a fall at
# the somata carried by one odor; Z a fall whose claws are worse than their spread without the claw fly SPECIAL
MODELS = ('family', 'E139:X', 'E139:Y', 'E139:Y2', 'E139:Z')


def _entries(part, odors):
    if part.startswith('sharing/'):
        return [f'{a}|{b}' for a, b in itertools.combinations(odors, 2)]
    if part.startswith('breadth/'):
        return [f'b{i}' for i in range(4)]
    return list(odors)


def _terms(part, entries, rng):
    """Per entry the flies' base, the special fly's deviation and the single odor's term."""
    shr = part.startswith('sharing/')
    base = rng.uniform(0.3, 0.7, len(entries)) if shr else rng.uniform(0.8, 1.2, len(entries))
    s = np.array([(0.12 if shr else 0.3) * (1 if i % 2 == 0 else -1) for i in range(len(entries))])
    t = np.array([(0.25 if shr else 0.8) if SINGLE in str(e).split('|') else 0.0 for e in entries])
    s = np.where(t != 0, 0.0, s)                    # the fly's and the odor's terms on separate entries
    s[t == 0] -= s[t == 0].mean()                   # and the fly's of mean zero, so that no row's mean moves with it
    return base, s, t


def _model(name, stage, base, s, t):
    fam = base - s / 2 + (t if stage == 'kc_soma' else 0.0)
    if name == 'family':
        return fam
    x = base + s / 4
    if name == 'E139:X':
        return x
    if name == 'E139:Y':
        return base + s / 2 + t if stage == 'kc_soma' else fam
    if name == 'E139:Y2':
        return base - s / 2 if stage == 'kc_soma' else fam
    if name == 'E139:Z':
        return base + s if stage == 'kc_claw' else x
    raise KeyError(name)


def _table(reading, rng):
    """A planted P.Table: the flies' parts (only SPECIAL off the base, by the deviation s) and the models' rows
    (name, wiring, half) on all eight wirings for 'all' and every saved half (megamat; the held-out halves on T only),
    each wiring's rows shifted alike."""
    mega = reading.startswith('megamat/')
    stage = reading.split('/', 1)[1] if mega else None
    od = MEGA_ODORS if mega else PANEL_ODORS[reading]
    parts = list(P.STRENGTH_PARTS + P.SHARING_PARTS) + ([] if mega else ['breadth/bins'])
    if mega:
        halves = PAIRS if stage in ('kc_claw', 'kc_soma') else list(E136.values())
    else:
        halves = ['sub:0-1', 'sub:2-3']
    rows = [(n, w, 'all') for n in MODELS for w in B.WIRINGS] + \
           [(n, w, h) for h in halves for n in MODELS for w in (B.WIRINGS if mega else B.T_WIRINGS)]
    idx = pd.MultiIndex.from_tuples(rows, names=['name', 'wiring', 'half'])
    jit = {w: 0.002 * (i - 3.5) for i, w in enumerate(B.WIRINGS)}
    fp, mp = {}, {}
    for q in parts:
        ent = _entries(q, od)
        base, s, t = _terms(q, ent, rng)
        F = np.vstack([base + (s if j == SPECIAL else 0.0) + rng.normal(0, 0.0002, len(ent)) for j in range(N_FLIES)])
        if not mega:
            F = np.vstack([base + rng.normal(0, 0.05, len(ent)) for _ in range(N_FLIES)])
        fp[q] = pd.DataFrame(F, index=[f'f{j}' for j in range(N_FLIES)], columns=ent)
        M = [(_model(n, stage, base, s, t) if mega else base) + jit[w] for n, w, _ in rows]
        mp[q] = pd.DataFrame(np.array(M), index=idx, columns=ent)
    return P.Table(fly_parts=fp, model_parts=mp, rows=idx, flies=[f'f{j}' for j in range(N_FLIES)], odors=od)


@pytest.fixture(scope='module')
def planted():
    rng = np.random.default_rng(5)
    tables = {f'megamat/{s}': _table(f'megamat/{s}', rng) for s in S.STAGES}
    tables.update({r: _table(r, rng) for r in PANEL_ODORS})
    draws = {r: rng.integers(0, N_FLIES, size=(150, N_FLIES)) for r in tables}
    fd = S.FlyData(megamat={s: [tables[f'megamat/{s}']] for s in S.STAGES},
                   panels={r: tables[r] for r in PANEL_ODORS}, draws=draws, halves={s: dict(E136) for s in S.STAGES})
    srcs = {g: _source(tables, g) for g in S.GATES}
    records = [_record(n) for n in MODELS[1:]]
    return dict(tables=tables, fd=fd, srcs=srcs, records=records)


def _source(tables, gate, n_draws=12, seed=3):
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n_draws):
        mpart = tuple(sorted(rng.choice(MEGA_ODORS, size=4, replace=False), key=MEGA_ODORS.index))
        d = {f'megamat/{s}': mpart for s in S.STAGES}
        apl = None
        for r, od in PANEL_ODORS.items():
            part = tuple(sorted(rng.choice(od, size=int(round(2 * len(od) / 3)), replace=False), key=od.index))
            if r.startswith('apl16/'):
                apl = apl or part
                part = apl
            d[r] = part
        draws.append(d)

    def errors(reading, odors, half, mode):
        t = tables[reading]
        sel = t.rows.get_level_values('half') == half
        mp = {q: df[sel].set_axis(df[sel].index.droplevel('half'), axis=0) for q, df in t.model_parts.items()}
        whole = set(odors) == set(t.odors)
        vs = [v for v in G.gate_views(gate) if v != 'breadth' or whole]
        e = P.part_view(t.fly_parts, mp, list(t.odors) if whole else list(odors), views=vs, mode=mode,
                        fly_weights=P.half_weights(t, half), whole=whole).errors
        return G.gate_error(e, gate)

    def leave_one_out(reading):
        od = MEGA_ODORS if reading.startswith('megamat/') else PANEL_ODORS[reading]
        return [(o, tuple(x for x in od if x != o)) for o in od]

    odors = {**{f'megamat/{s}': MEGA_ODORS for s in S.STAGES}, **PANEL_ODORS}
    return B.Source(errors=errors, odors=odors, halves={s: dict(E136) for s in S.STAGES}, leave_one_out=leave_one_out,
                    two_thirds=lambda: draws, reread=lambda r, od: errors(r, od, 'all', 'own'))


def _cmp():
    return dict(n=4, complete=True, change=-0.1, se=0.01, spread=0.02, improves=True, worse_than_spread=False)


def _record(name):
    table, arm = name.split(':')
    rec = dict(arm=arm, cls='holds', reasons=[], control_fall=None, guard={}, guard_worse=[], megamat=_cmp(),
               stages={s: _cmp() for s in S.STAGES}, panels={k: _cmp() for k in B.HOLDS_PANELS},
               panels_beside={k: _cmp() for k in B.BESIDE_PANELS})
    return B.ClassRecord(table, arm, name, name, tuple(B.T_WIRINGS), 'b', rec)


@pytest.fixture(scope='module')
def run(planted):
    p = planted
    once, flies, hv, od, parts = S.run_core(p['records'], p['srcs'], p['fd'])
    ident = S.identity_table(p['records'], once, hv, od)
    c_once = {(g, k): r['cls'] for g, d in once.items() for k, r in d.items()}
    leads = S.fly_leads(flies, c_once, p['fd'].draws, {r: [f'f{j}' for j in range(N_FLIES)] for r in p['fd'].draws})
    summ = S.summarize(p['records'], once, flies, hv, od, p['fd'].halves, leads, identity=ident)
    return dict(once=once, flies=flies, halves=hv, odors=od, parts=parts, ident=ident, summ=summ, leads=leads)


def _false(x) -> bool:
    """False and not None (a table's booleans come back as numpy's)."""
    return x is not None and not pd.isna(x) and not bool(x)


def _true(x) -> bool:
    return x is not None and not pd.isna(x) and bool(x)


def _row(run, name, gate):
    s = run['summ']
    return s[(s['name'] == name) & (s['gate'] == gate)].iloc[0]


def test_reader_is_part_view(planted):
    """The step-2 reader against equal weights (and against a half) gives E152's `part_view` on the whole panel."""
    t = planted['tables']['megamat/kc_soma']
    for half, w in (('all', np.full(N_FLIES, 1.0 / N_FLIES)), ('sub:1-3', P.half_weights(t, 'sub:1-3'))):
        p = S.prepare(t, half, ('strength', 'sharing'))
        e = S.weighted_errors(p, w[None, :], ('strength', 'sharing'))
        sel = t.rows.get_level_values('half') == half
        mp = {q: df[sel].set_axis(df[sel].index.droplevel('half'), axis=0) for q, df in t.model_parts.items()}
        pv = P.part_view(t.fly_parts, mp, t.odors, views=('strength', 'sharing'), fly_weights=w, whole=True).errors
        for v in ('strength', 'sharing'):
            assert np.allclose(e[v][0], pv[v].to_numpy(), atol=1e-12)


def test_gate_error_is_strength_where_sharing_is_absent(planted):
    """Without sharing parts the reader gives strength alone, the adopted gate's error is the strength part, and a
    gate with sharing cannot be read (no silent fallback)."""
    t = planted['tables']['megamat/kc_claw']
    t2 = P.Table(fly_parts={q: x for q, x in t.fly_parts.items() if q.startswith('strength/')},
                 model_parts={q: x for q, x in t.model_parts.items() if q.startswith('strength/')}, rows=t.rows,
                 flies=t.flies, odors=t.odors)
    e = S.weighted_errors(S.prepare(t2, 'all'), np.full((3, N_FLIES), 1.0 / N_FLIES))
    assert set(e) == {'strength'}
    assert np.array_equal(S.gate_array(e, 'strength'), e['strength'])
    full = S.weighted_errors(S.prepare(t, 'all'), np.full((1, N_FLIES), 1.0 / N_FLIES))
    assert np.allclose(full['strength'], e['strength'][:1])
    with pytest.raises(KeyError):
        S.gate_array(e, 'strength_sharing')


def test_read_once_and_identities(run):
    """Every planted setting holds as read once under each gate, and the step-2 reader's read-once reference, step 3's
    whole panels and the read-once classes agree (the identities)."""
    for g in S.GATES:
        for n in MODELS[1:]:
            assert _row(run, n, g)['cls_once'] == 'holds', (n, g)
    assert run['ident']['identity'].all(), run['ident'][~run['ident']['identity']]
    s = run['summ']
    assert (s['cls_once_reader'] == s['cls_once']).all() and (s['cls_whole_part'] == s['cls_once']).all()


def test_common_class_stands_and_one_fly_or_odor_does_not(run):
    """A class common to all flies and odors stands under each gate; one carried by a single fly turns with the flies
    (and that fly is the lead), one carried by a single odor turns with that odor."""
    for g in S.GATES:
        x = _row(run, 'E139:X', g)
        assert x['share_flies'] == 1.0 and x['stands_flies'] and x['stands_odors'] and x['stands'], g
        y = _row(run, 'E139:Y', g)
        assert y['share_flies'] < S.STANDS_SHARE and _false(y['stands_flies']) and _false(y['stands']), g
        assert y['stands_odors'], g
        assert y['flies_turn_with'].startswith(f'megamat/kc_soma:f{SPECIAL}'), (g, y['flies_turn_with'])
        # beside, the spreads recomputed against each resample: the same verdicts here
        assert x['share_flies_per_reference'] == 1.0 and _true(x['stands_per_reference']), g
        assert y['share_flies_per_reference'] < S.STANDS_SHARE and _false(y['stands_per_reference']), g
        y2 = _row(run, 'E139:Y2', g)
        assert y2['stands_flies'] and _false(y2['stands_odors']) and _false(y2['stands']), g
        assert y2['odors_turn_with'] == f'megamat:{SINGLE} -> does not improve', (g, y2['odors_turn_with'])
        assert y2['share_two_thirds'] < 1.0


def test_megamat_part_turns_on_the_claw_flies(run):
    """Z's claws are better than the family's against a claw half with the claw fly SPECIAL and worse than their spread
    against one without it: megamat's part of its hold turns on the claw flies; X's does not."""
    for g in S.GATES:
        z = _row(run, 'E139:Z', g)
        claws = json.loads(z['claw_classes'])
        assert _true(z['claw_part_turns']), g
        for h, c in claws.items():
            with_special = str(SPECIAL) in h.split(':')[1].split('-')
            assert (c == 'holds') == with_special, (g, h, c)
        assert _false(_row(run, 'E139:X', g)['claw_part_turns']), g
        assert "kc_claw:sub:0-2 -> one stage at another's cost" in z['megamat_halves_turn_with']


def test_heldout_halves_read_with_the_read_once_spread(run):
    """The held-out halves are saved on T only: every planted class is read there (the family's spread then the gate's
    read-once spread, through `gate_record`), and none turns (no model differs from the family there)."""
    h = run['halves']
    hh = h[h['kind'] == 'held-out halves']
    assert len(hh) and (hh['cls'] == 'holds').all()
    for g in S.GATES:
        assert json.loads(_row(run, 'E139:X', g)['heldout_halves_share']) == {r: 1.0 for r in PANEL_ODORS}


def test_gate_record_replaces_comparisons_but_not_the_guard(planted, run):
    cr = planted['records'][0]
    once = run['once']['strength_sharing'][cr.key]
    once = dict(once, comps=dict(once['comps'], **{'guard/kc_claw': dict(complete=True, spread=9.0)}))
    gr = S.gate_record(cr, once, 'strength_sharing')
    assert gr.rec['megamat']['spread'] == pytest.approx(once['comps']['megamat']['spread'])
    assert gr.rec['megamat']['source'] == 'read once under strength_sharing'
    assert gr.rec['guard'] == cr.rec['guard'] and cr.rec['megamat']['spread'] == 0.02     # the original untouched
    assert S.gate_record(cr, once, 'strength') is cr


def test_outcomes_and_the_score_contract(planted, run):
    """The outcomes on the planted settings (all in E139's table, so at fixed scales): some hold as read once and
    stand (X), so (a); X stands under sharing alone too, so (d); Z's megamat part turns on the claw flies, so (g); no
    K or N, so not (e). The dict disco's score reads has 'outcomes' among (a), (b), (d), (e) and (g), each reading, and
    the classes under disco's row keys."""
    oc = S.outcomes(run['summ'])
    assert oc['outcomes'] == ['a', 'd', 'g']
    assert oc['readings']['a']['records'] == ['E139:X'] and not oc['readings']['b']['holds']
    assert oc['readings']['g']['records'] == ['E139:Z'] and not oc['readings']['e']['holds']
    oc_e = S.outcomes(run['summ'], k_or_n=('E139:X',))
    assert 'e' in oc_e['outcomes']
    res = S.score_dict(run['summ'], oc, run['ident'], dict(resamples=150))
    assert set(res['outcomes']) <= {'a', 'b', 'd', 'e', 'g'} and set(res['readings']) >= set('abcdeg')
    assert set(res['classes']) == {S.row_key(cr.key, g) for cr in planted['records'] for g in S.GATES}
    assert json.loads(json.dumps(res, default=B._jsonable))['outcomes'] == ['a', 'd', 'g']


def test_row_key_is_discos(planted, run):
    """The row keys are disco's `classes` keys."""
    cr = planted['records'][0]
    v = B.compute_values(planted['srcs']['strength_sharing'], {}, 'own', 'reread')
    assert G.classes('strength_sharing', v, records=[cr]).loc[0, 'key'] == S.row_key(cr.key, 'strength_sharing')


def test_refuses_before_the_lock(tmp_path):
    with pytest.raises(PermissionError):
        G.require_lock(copy=tmp_path / 'no_lock.json', shared=tmp_path / 'lock.json')


def test_fixed_spreads_values():
    """With the spreads fixed, a reference standing for both halves sits under REF_HALF beside the read-once half b;
    one with its own halves keeps them; the family's S wirings leave the held-out readings unless the class is read on
    S wirings (their spreads then the gate's record's)."""
    fam = {(S.FAMILY, w): 1.0 for w in B.WIRINGS}
    one = {'stage': {'x': 1}}
    v = B.Values(mega={'a': one, 'b': one}, panels={'cmix': dict(fam)}, guard={'cmix': dict(fam)}, parted=('cmix',))
    once = B.Values(mega={'a': {'stage': {'x': 2}}, 'b': {'stage': {'x': 3}}}, panels={}, guard={}, parted=())
    f = S.with_fixed_spreads(v, once)
    assert f.mega[S.REF_HALF] == {'stage': {'x': 1}} and f.mega['b'] == {'stage': {'x': 3}}
    assert set(w for _, w in f.panels['cmix']) == set(B.T_WIRINGS) == set(w for _, w in f.guard['cmix'])
    assert f.parted == ('cmix',)
    assert set(w for _, w in S.with_fixed_spreads(v, once, keep_s=True).panels['cmix']) == set(B.WIRINGS)
    v2 = B.Values(mega={'a': {'stage': {'x': 4}}, 'b': {'stage': {'x': 5}}}, panels={}, guard={}, parted=())
    assert S.with_fixed_spreads(v2, once).mega == v2.mega
