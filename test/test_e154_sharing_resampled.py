"""Tests of experiments/E154_sharing_resampled.py (E154's step 4) on planted values: no simulation, no shared data."""
import itertools
import json

import numpy as np
import pandas as pd
import pytest

import test_e153_classes_resampled as T3
from experiments import E152_odor_sampling as P
from experiments import E154_sharing_resampled as S

B, L, S3 = S.B, S.L, S.S3
MEGA_ODORS = tuple(f'o{i}' for i in range(6))
PANEL_ODORS = {'validation2/k': tuple(f'v{i}' for i in range(5)), 'cmix': tuple(f'c{i}' for i in range(4)),
               'apl16/on': tuple(f'a{i}' for i in range(5)), 'apl16/off': tuple(f'a{i}' for i in range(5)),
               'kmix': tuple(f'k{i}' for i in range(4))}
N_FLIES = 4
E136 = {'a': 'sub:0-2', 'b': 'sub:1-3'}
PAIRS = ['sub:0-1', 'sub:0-2', 'sub:0-3', 'sub:1-2', 'sub:1-3', 'sub:2-3']
LEVEL = 0.2                 # the family's level on both sharing parts at megamat
# planted settings: LV the family with its sharing level put right (its pattern kept), PT the family with its sharing
# pattern put right (its level kept); both the family's strength and the family at the held-out panels
MODELS = ('family', 'E139:LV', 'E139:PT')


def _entries(part, odors):
    if part.startswith('sharing/'):
        return [f'{a}|{b}' for a, b in itertools.combinations(odors, 2)]
    if part.startswith('breadth/'):
        return [f'b{i}' for i in range(4)]
    return list(odors)


def _model(name, part, base, pat):
    if not part.startswith('sharing/'):
        return base + 0.3 * pat
    fam = base + LEVEL + pat
    return {'family': fam, 'E139:LV': base + pat, 'E139:PT': base + LEVEL}[name]


def _table(reading, rng):
    mega = reading.startswith('megamat/')
    stage = reading.split('/', 1)[1] if mega else None
    od = MEGA_ODORS if mega else PANEL_ODORS[reading]
    parts = list(P.STRENGTH_PARTS + P.SHARING_PARTS) + ([] if mega else ['breadth/bins'])
    halves = (PAIRS if stage in ('kc_claw', 'kc_soma') else list(E136.values())) if mega else ['sub:0-1', 'sub:2-3']
    rows = [(n, w, 'all') for n in MODELS for w in B.WIRINGS] + \
           [(n, w, h) for h in halves for n in MODELS for w in (B.WIRINGS if mega else B.T_WIRINGS)]
    idx = pd.MultiIndex.from_tuples(rows, names=['name', 'wiring', 'half'])
    jit = {w: 0.002 * (i - 3.5) for i, w in enumerate(B.WIRINGS)}
    fp, mp = {}, {}
    for q in parts:
        ent = _entries(q, od)
        base = rng.uniform(0.4, 0.6, len(ent)) if q.startswith('sharing/') else rng.uniform(0.8, 1.2, len(ent))
        pat = np.array([0.15 if i % 2 == 0 else -0.15 for i in range(len(ent))])
        pat -= pat.mean()
        fp[q] = pd.DataFrame(np.vstack([base + rng.normal(0, 0.03, len(ent)) for _ in range(N_FLIES)]),
                             index=[f'f{j}' for j in range(N_FLIES)], columns=ent)
        tilt = np.linspace(0.0, 2.0, len(ent))         # each wiring's offset moves the level and the pattern
        M = [(_model(n, q, base, pat) if mega else base) + jit[w] * tilt for n, w, _ in rows]
        mp[q] = pd.DataFrame(np.array(M), index=idx, columns=ent)
    return P.Table(fly_parts=fp, model_parts=mp, rows=idx, flies=[f'f{j}' for j in range(N_FLIES)], odors=od)


def _source(tables, gate, n_draws=6, seed=3, panel_odors=PANEL_ODORS, mega_odors=MEGA_ODORS):
    """E152's part B's Source on planted tables, every error by disco's `part_split` under the gate."""
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n_draws):
        mpart = tuple(sorted(rng.choice(mega_odors, size=4, replace=False), key=mega_odors.index))
        d = {f'megamat/{s}': mpart for s in S.STAGES}
        apl = None
        for r, od in panel_odors.items():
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
        e = L.part_split(t.fly_parts, mp, list(t.odors) if whole else list(odors), P.half_weights(t, half), whole, mode)
        return L.gate_error(e, gate)

    def leave_one_out(reading):
        od = mega_odors if reading.startswith('megamat/') else panel_odors[reading]
        return [(o, tuple(x for x in od if x != o)) for o in od]

    odors = {**{f'megamat/{s}': mega_odors for s in S.STAGES}, **panel_odors}
    return B.Source(errors=errors, odors=odors, halves={s: dict(E136) for s in S.STAGES}, leave_one_out=leave_one_out,
                    two_thirds=lambda: draws, reread=lambda r, od: errors(r, od, 'all', 'own'))


def _record(name, cls='does not improve'):
    r = T3._record(name)
    return B.ClassRecord(r.table, r.arm, r.name, r.panel_name, r.wirings, r.half, dict(r.rec, cls=cls))


@pytest.fixture(scope='module')
def planted():
    rng = np.random.default_rng(11)
    tables = {f'megamat/{s}': _table(f'megamat/{s}', rng) for s in S.STAGES}
    tables.update({r: _table(r, rng) for r in PANEL_ODORS})
    draws = {r: rng.integers(0, N_FLIES, size=(60, N_FLIES)) for r in tables}
    fd = S3.FlyData(megamat={s: [tables[f'megamat/{s}']] for s in S.STAGES},
                    panels={r: tables[r] for r in PANEL_ODORS}, draws=draws, halves={s: dict(E136) for s in S.STAGES})
    srcs = {g: _source(tables, g) for g in S.GATES}
    records = [_record(n) for n in MODELS[1:]]
    return dict(tables=tables, fd=fd, srcs=srcs, records=records)


@pytest.fixture(scope='module')
def run(planted):
    p = planted
    once, flies, hv, od, parts = S.run_core(p['records'], p['srcs'], p['fd'])
    ident = S.identity_table(p['records'], once, hv, od)
    c_once = {(g, k): r['cls'] for g, d in once.items() for k, r in d.items()}
    leads = S3.fly_leads(flies, c_once, p['fd'].draws, {r: [f'f{j}' for j in range(N_FLIES)] for r in p['fd'].draws})
    summ = S.summarize(p['records'], once, flies, hv, od, p['fd'].halves, leads, ident)
    return dict(once=once, flies=flies, halves=hv, odors=od, ident=ident, summ=summ)


def _row(run, name, gate):
    s = run['summ']
    return s[(s['name'] == name) & (s['gate'] == gate)].iloc[0]


def test_reader_split_is_discos(planted):
    """The step-2 reader with the split kept, against equal weights and against a half, gives disco's `part_split` on
    the whole panel (strength, sharing, the level and the pattern; breadth at a held-out panel), and level^2 +
    pattern^2 is sharing^2 on every resample."""
    for reading in ('megamat/kc_soma', 'cmix'):
        t = planted['tables'][reading]
        views = S.VIEWS_ALL if reading == 'cmix' else S.MEGA_VIEWS
        halves = ('all', 'sub:1-3') if reading.startswith('megamat/') else ('all', 'sub:0-1')
        for half in halves:
            w = P.half_weights(t, half)
            w = np.full(N_FLIES, 1.0 / N_FLIES) if w is None else w
            e = S.weighted_terms(S3.prepare(t, half, views), w[None, :], views)
            sel = t.rows.get_level_values('half') == half
            mp = {q: df[sel].set_axis(df[sel].index.droplevel('half'), axis=0) for q, df in t.model_parts.items()}
            ref = L.part_split(t.fly_parts, mp, t.odors, fly_weights=w, whole=reading == 'cmix')
            for c in ('strength', 'sharing', 'level', 'pattern') + (('breadth',) if reading == 'cmix' else ()):
                assert np.allclose(e[c][0], ref[c].to_numpy(), atol=1e-12), (reading, half, c)
    t = planted['tables']['megamat/kc_claw']
    from experiments import E143_megamat_fly_sampling as E143m
    W = E143m.boot_weights(N_FLIES, planted['fd'].draws['megamat/kc_claw'])
    e = S.weighted_terms(S3.prepare(t, 'all', S.MEGA_VIEWS), W, S.MEGA_VIEWS)
    assert np.allclose(e['level'] ** 2 + e['pattern'] ** 2, e['sharing'] ** 2, atol=1e-12)
    assert np.array_equal(S.gate_array(e, 'strength'), e['strength'])
    assert np.allclose(S.gate_array(e, 'strength_pattern'), np.sqrt((e['strength'] ** 2 + e['pattern'] ** 2) / 2))
    with pytest.raises(KeyError):
        S.gate_array({'strength': e['strength']}, 'strength_level')


def test_the_level_and_the_pattern_class_apart(run):
    """LV puts the family's sharing level right and PT its sharing pattern: under every gate with the level LV would
    hold and PT not, under every gate with the pattern the reverse, under sharing alone both, and under strength (the
    family's) neither; each class read once stands through the flies, each hold through the odors too, and the step-2
    reader's read-once reference and step 3's whole panels give the read-once classes."""
    expect = {'strength': (False, False), 'sharing': (True, True), 'strength_sharing': (True, True),
              'level': (True, False), 'strength_level': (True, False), 'pattern': (False, True),
              'strength_pattern': (False, True)}
    for g, (lv, pt) in expect.items():
        for name, want in (('E139:LV', lv), ('E139:PT', pt)):
            r = _row(run, name, g)
            assert (r['cls_once'] == 'holds') == want, (g, name, r['cls_once'])
            assert r['share_flies'] == 1.0 and r['stands_flies'], (g, name)
            if want:        # a part of the odors moves the pairs' mean of the planted pattern, so only holds stand there
                assert r['stands_odors'] and r['stands'], (g, name)
            assert r['cls_once_reader'] == r['cls_once'] and r['cls_whole_part'] == r['cls_once'], (g, name)
            assert r['near_tie'] is False or r['near_tie'] == False      # noqa: E712 (numpy's bool)
    assert _row(run, 'E139:PT', 'strength_pattern')['wording_once'] == \
        'would hold under strength with the pattern of sharing'
    assert _row(run, 'E139:LV', 'pattern')['sharing_at_strength_cost'] == ''


def test_e153_gates_reproduce_e153(monkeypatch):
    """On E153's own planted values, this module under E153's three gates gives E153's steps 2 and 3 class by class:
    the class read once, the shares through the flies (with either spread) and the two-thirds draws, stands through the
    flies and the odors, and the claws' part."""
    rng = np.random.default_rng(5)
    tables = {f'megamat/{s}': T3._table(f'megamat/{s}', rng) for s in S.STAGES}
    tables.update({r: T3._table(r, rng) for r in T3.PANEL_ODORS})
    draws = {r: rng.integers(0, T3.N_FLIES, size=(80, T3.N_FLIES)) for r in tables}
    fd = S3.FlyData(megamat={s: [tables[f'megamat/{s}']] for s in S.STAGES},
                    panels={r: tables[r] for r in T3.PANEL_ODORS}, draws=draws, halves={s: dict(T3.E136) for s in S.STAGES})
    records = [T3._record(n) for n in T3.MODELS[1:]]
    gates = S.E153_GATES
    old_src = {g: T3._source(tables, g) for g in gates}
    new_src = {g: _source(tables, g, n_draws=12, panel_odors=T3.PANEL_ODORS, mega_odors=T3.MEGA_ODORS) for g in gates}
    o3 = S3.run_core(records, old_src, fd)
    o4 = S.run_core(records, new_src, fd, gates=gates)
    names = {r: [f'f{j}' for j in range(T3.N_FLIES)] for r in draws}
    summ = []
    for (once, flies, hv, od, _), f_sum in ((o3, S3.summarize), (o4, S.summarize)):
        c_once = {(g, k): r['cls'] for g, d in once.items() for k, r in d.items()}
        leads = S3.fly_leads(flies, c_once, draws, names)
        summ.append(f_sum(records, once, flies, hv, od, fd.halves, leads, gates=gates))
    rep = S.e153_reproduction(summ[1], summ[0])
    assert len(rep) == len(records) * len(gates) and (rep['differ'] == '').all(), rep[rep['differ'] != '']
    assert (rep['n_compared'] == len(S.E153_COLUMNS)).all()
    a, b = (x.set_index(['record', 'gate']) for x in summ)
    assert a['flies_turn_with'].equals(b.loc[a.index, 'flies_turn_with'])
    # a difference marks the record under every gate
    bad = rep.copy()
    bad.loc[0, 'differ'] = 'share_flies'
    once = o4[0]
    ident = S.identity_table(records, once, o4[2], o4[3], e153=bad, gates=gates)
    rec0 = bad.loc[0, 'record']
    assert not ident.loc[ident['record'] == rec0, 'identity'].any()
    assert ident.loc[ident['record'] != rec0, 'identity'].all()


def _summary_rows(rows):
    base = dict(identity=True, stands_flies=True, stands_odors=True, share_flies=1.0, near_tie=False,
                stands_fixed_spreads=True, verdict='', first_lead='')
    out = []
    for r in rows:
        x = dict(base, **r)
        x['table'], x['arm'] = x['record_id'].split(':', 1)
        x.setdefault('name', x['record_id'])
        x['record'] = x['record_id'].replace(':', '_')
        out.append(x)
    return pd.DataFrame(out)


def test_outcomes_a_to_c_d_and_i():
    claw = f'{S.CLAW_READING}:{S.CLAW_FLY}'
    F, D = S.OUTCOME_RECORDS
    base = [dict(record_id=F, gate='strength_pattern', cls_once='holds', stands=True),
            dict(record_id=D, gate='strength_pattern', cls_once='holds', stands=True),
            dict(record_id='E141:N_inhadd1000', gate='strength_pattern', cls_once='holds', stands=True),
            dict(record_id='E139:A1', name='E136:A1', gate='strength_pattern', cls_once='holds', stands=True),
            dict(record_id='E141:N_inhadd1000', gate='strength_sharing', cls_once='holds', first_lead=claw),
            dict(record_id=D, gate='strength_sharing', cls_once='holds', first_lead=claw)]
    oc = S.outcomes(_summary_rows(base))
    assert oc['first_of_a_to_c'] == 'a' and oc['outcomes'] == ['a', 'd', 'i']
    assert oc['readings']['d']['records'] == ['E141:N_inhadd1000']
    assert oc['readings']['d']['fitted_beside'] == ['E139:A1']           # A1 is no setting at fixed scales
    assert set(oc['readings']['i']['turn_first_on_claw_fly_under_strength_sharing']) == {'E141:N_inhadd1000', D}
    assert oc['readings']['i']['testable'] and set(oc['readings']['i']['tested']) == {'E141:N_inhadd1000', D}
    # (i) reads every record, the settings at fixed scales beside: a pick that still turns first on the claw fly
    extra = [dict(record_id='E149:We24', gate='strength_sharing', cls_once='holds', first_lead=claw),
             dict(record_id='E149:We24', gate='strength_pattern', cls_once='holds', stands=False, first_lead=claw)]
    oc2 = S.outcomes(_summary_rows(base + extra))
    assert oc2['outcomes'] == ['a', 'd'] and oc2['readings']['i']['still_under_pattern'] == ['E149:We24']
    assert oc2['readings']['i']['at_fixed_scales']['holds']
    # a record that stops holding under the pattern does not test (i): listed untested; with none tested, not testable
    gone = [dict(record_id='E149:Fe86', gate='strength_sharing', cls_once='holds', first_lead=claw),
            dict(record_id='E149:Fe86', gate='strength_pattern', cls_once='megamat only', stands=False,
                 first_lead=claw)]
    ri = S.outcomes(_summary_rows(base + gone))['readings']['i']
    assert ri['untested'] == ['E149:Fe86'] and 'E149:Fe86' not in ri['tested'] and ri['holds']
    only = [dict(r) for r in base if r['gate'] == 'strength_pattern' and r['record_id'] in (F, D)] + gone
    ri = S.outcomes(_summary_rows(only))['readings']['i']
    assert not ri['testable'] and not ri['holds'] and ri['untested'] == ['E149:Fe86']
    # a first lead elsewhere at the claws, or the claw fly at the somata, is not the claw fly's
    other = [dict(r, first_lead=f'megamat/kc_soma:{S.CLAW_FLY}') if r['gate'] == 'strength_sharing' else r
             for r in base]
    assert not S.outcomes(_summary_rows(other))['readings']['i']['turn_first_on_claw_fly_under_strength_sharing']
    # D1.8 undecided through the odors: (b); N turns first on the claw fly under the pattern as well: no (i)
    rows = [dict(r) for r in base]
    rows[1]['stands'] = None
    rows[2]['first_lead'] = claw
    oc = S.outcomes(_summary_rows(rows))
    assert oc['first_of_a_to_c'] == 'b' and oc['outcomes'] == ['b', 'd']
    assert oc['readings']['i']['still_under_pattern'] == ['E141:N_inhadd1000']
    # neither stands, no other setting holds and stands, nothing turns first on the claw fly: (c) alone
    rows = [dict(r, stands=False) if r['gate'] == 'strength_pattern' else dict(r, first_lead='') for r in base]
    oc = S.outcomes(_summary_rows(rows))
    assert oc['outcomes'] == ['c'] and not oc['readings']['i']['holds']
    # an identity failure leaves the setting out: no letter of (a) to (c)
    rows = [dict(r) for r in base]
    rows[0]['identity'] = False
    oc = S.outcomes(_summary_rows(rows))
    assert oc['first_of_a_to_c'] is None and oc['readings']['missing'] == [F]


@pytest.fixture
def planted_units(monkeypatch, tmp_path):
    """The re-read's units on planted settings and draws: two settings (the family read on S), two draws of which the
    second repeats the first at cmix, units of at most 3 re-reads, disco's folders under tmp_path."""
    od = {r: tuple(f'{c}{i}' for i in range(4)) for r, c in (('validation2/k', 'v'), ('cmix', 'c'), ('kmix', 'k'),
                                                             ('apl16/on', 'a'), ('apl16/off', 'a'))}
    draws = [{r: o[:2] for r, o in od.items()}, {r: (o[:2] if r == 'cmix' else o[2:]) for r, o in od.items()}]
    monkeypatch.setattr(P, 'SETTINGS', ('family', 'E136:A1'))
    monkeypatch.setattr(P, 'two_thirds', lambda: draws)
    monkeypatch.setattr(P, 'leave_one_out', lambda r: [(o, tuple(x for x in od[r] if x != o)) for o in od[r]])
    monkeypatch.setattr(P, 'UNIT_SIZE', 3)
    monkeypatch.setattr(B, 'reread_b_wirings', lambda tables=None: {'family': tuple(P.WIRINGS),
                                                                     'E136:A1': tuple(P.T_WIRINGS)})
    monkeypatch.setitem(L.DIRS, 'results', tmp_path / 'res')
    S._R.clear()
    yield od, draws
    S._R.clear()


def test_reread_units_cover_the_parts(planted_units):
    od, draws = planted_units
    v = S.reread_items('validation2')
    assert [it.part for it in v] == ['loo:v0', 'loo:v1', 'loo:v2', 'loo:v3', 'two_thirds0', 'two_thirds1']
    c = S.reread_items('mixtures')
    assert [it.part for it in c if it.reading == 'cmix'] == \
        ['loo:c0', 'loo:c1', 'loo:c2', 'loo:c3', 'two_thirds0']        # draw 1's part at cmix is draw 0's
    a = S.reread_items('apl16')
    assert {it.reading for it in a} == {'apl16/on', 'apl16/off'} and all(it.half == P.HALF_ALL for it in a)
    assert all(it.idx is None for it in v + c + a)
    units = S.reread_units()
    assert [u.index for u in units] == list(range(len(units))) and all(len(u.items) <= 3 for u in units)
    assert {(u.name, u.input, u.wiring) for u in units} == \
        {(n, i, w) for n, ws in (('family', P.WIRINGS), ('E136:A1', P.T_WIRINGS)) for i in S.INPUTS for w in ws}
    assert all(u.kind == S.REREAD_KIND for u in units)
    shards, load = S.reread_shards(3, units)
    assert sorted(g for s in shards for g in s) == sorted({u.group for u in units}) and len(load) == 3
    n = S.reread_counts(3)
    assert n['units'] == len(units) and n['reads'] == sum(len(u.items) for u in units) and n['done'] == 0
    assert S.unit_path(units[0]).parent == L.results_dir() / 'reread_split'


def test_reread_worker_skips_done_and_claimed_units(planted_units, monkeypatch):
    units = S.reread_units()
    S.unit_path(units[0]).write_text('done')
    monkeypatch.setattr(S, 'claim', lambda u: u.index != 1)
    ran = []
    monkeypatch.setattr(S, 'run_unit', lambda u: (ran.append(u.index), dict(unit=u.index, rows=len(u.items),
                                                                            seconds=0.0))[1])
    done = []
    for j in range(2):
        done += S._worker((0, 1, j, 2))
    assert sorted(ran) == [u.index for u in units if u.index not in (0, 1)] and len(done) == len(units) - 2


def test_claims_are_exclusive_and_stale_ones_taken_over(planted_units, monkeypatch):
    u = S.reread_units()[0]
    assert S.claim(u) and not S.claim(u)                 # this process holds it
    p = S.claim_path(u)
    old = json.loads(p.read_text())
    p.write_text(json.dumps(dict(old, pid=-5)))          # this host's, its process gone
    assert S.claim(u)
    p.write_text(json.dumps(dict(old, host='elsewhere', epoch=0.0)))     # another host's, too old
    assert S.claim(u)
    p.write_text(json.dumps(dict(old, host='elsewhere')))
    assert not S.claim(u)


def test_run_unit_keeps_the_split_and_rows_carry_the_gates(planted_units, monkeypatch):
    units = S.reread_units()
    u = units[0]
    monkeypatch.setattr(P, '_setting_runs', lambda name, inp, ws: {w: f'run:{name}:{w}' for w in ws})
    calls = []

    def reread_split(run, wiring, reading, odors, half=None):
        calls.append((run, wiring, reading, tuple(odors), half))
        lv, pt, st = 0.3, 0.4, 0.6
        return dict(strength=st, sharing=float(np.hypot(lv, pt)), breadth=0.1, all=0.5, level=lv, pattern=pt,
                    **{'sharing/who:level': -lv})
    monkeypatch.setattr(L, 'reread_split', reread_split)
    S.run_unit(u)
    assert [c[3] for c in calls] == [it.odors for it in u.items] and {c[0] for c in calls} == {f'run:{u.name}:{u.wiring}'}
    x = S.reread_rows()
    assert len(x) == len(u.items) and set(x['part']) == {it.part for it in u.items}
    assert np.allclose(x['gate:strength_pattern'], np.sqrt((0.6 ** 2 + 0.4 ** 2) / 2))
    assert np.allclose(x['gate:level'], 0.3) and np.allclose(x['gate:sharing'], 0.5)
    lk = B.reread_lookup('gate:pattern', x)
    it = u.items[0]
    assert lk(it.reading, it.odors).loc[(u.name, u.wiring)] == pytest.approx(0.4)
    # the re-read against E152's saved re-reads of the same parts, found by their odors
    keys = S.part_keys(x)
    assert keys == ['+'.join(sorted(i.odors)) for i in u.items]
    old = pd.DataFrame([dict(name=r.name, wiring=r.wiring, reading=r.reading, okey=k, strength=0.6, sharing=0.5,
                             breadth=0.1, all=0.5) for r, k in zip(x.itertuples(), keys)][1:])
    old = old.set_index(['name', 'wiring', 'reading', 'okey'])
    rid = S.reread_identity(x, old)
    assert rid['passed'].all() and rid['n'].sum() == len(x) - 1 and rid['n_missing'].sum() == 1
    old.iloc[0, old.columns.get_loc('all')] = 0.5 + 1e-6
    rid = S.reread_identity(x, old)
    assert not rid['passed'].all() and rid['max_abs_diff'].max() == pytest.approx(1e-6)


def test_check_lock():
    lock = dict(outcome_records=S.OUTCOME_KEYS, fly02=S.CLAW_FLY, fixed_scale_tables=['E139', 'E141'],
                spreads_rule=L.SPREADS_RULE, gates=list(L.GATES))
    S.check_lock(lock)
    assert {f'{t}_{a}' for t, a in (r.split(':') for r in S.OUTCOME_RECORDS)} == set(S.OUTCOME_KEYS.values())
    with pytest.raises(ValueError):
        S.check_lock(dict(lock, fly02='2023-04-11__fly03__megamat1'))


def test_the_rule_and_the_refusals(tmp_path):
    assert S.CHOICES[0].startswith("the spreads (the lock's SPREADS_RULE, as disco names it): " + L.SPREADS_RULE)
    assert 'strength_breadth' not in S.GATES and set(S.GATES) == set(L.GATES) - {'strength_breadth'}
    with pytest.raises(PermissionError):
        L.require_lock(copy=tmp_path / 'no_lock.json', shared=tmp_path / 'lock.json')
