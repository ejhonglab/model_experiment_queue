"""Tests of experiments/E152_classes_by_odors.py (E152's part B) on planted values: no simulation, no shared data."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E152_classes_by_odors as B
from experiments import E152_odor_sampling as P

MEGA_ODORS = tuple(f'o{i}' for i in range(9))
PANEL_ODORS = {'validation2/k': tuple(f'v{i}' for i in range(6)), 'cmix': tuple(f'c{i}' for i in range(4)),
               'apl16/on': tuple(f'a{i}' for i in range(5)), 'apl16/off': tuple(f'a{i}' for i in range(5)),
               'kmix': tuple(f'k{i}' for i in range(4))}
N_FLIES = 4
HALVES = {'a': 'sub:0-1', 'b': 'sub:2-3'}
SINGLE = 'o3'                   # the odor that carries the single-odor arm's fall
MODELS = ('family', 'E136:A0', 'E136:A1', 'E136:A2', 'E141:D', 'E149_P')


def _devs(name: str, odors) -> np.ndarray:
    """Each model's deviation from the flies' profile: the family off on every odor and far off on SINGLE; A1 a third of
    it everywhere (a fall common to all odors); A2 the family's with SINGLE's put right (a fall carried by one odor);
    E141's D A1's; E149's P A1's (saved at the held-out panels only)."""
    alt = np.array([0.3 if i % 2 == 0 else -0.3 for i in range(len(odors))])
    fam = alt + np.array([2.0 if o == SINGLE else 0.0 for o in odors])
    if name in ('family', 'E136:A0'):
        return fam
    if name in ('E136:A1', 'E141:D', 'E149_P'):
        return fam / 3.0
    if name == 'E136:A2':
        return np.where(np.array(odors) == SINGLE, 0.0, fam)
    raise KeyError(name)


def _planted():
    """Per reading the flies' strength parts and the models' (rows (name, wiring)), as-scored multiples of the panel's
    mean. Megamat's models differ by `_devs`; at the held-out panels every model is the family (the same values on
    every wiring), so that no change there is beyond its spread."""
    rng = np.random.default_rng(7)
    out = {}
    readings = [f'megamat/{s}' for s in B.STAGES] + list(PANEL_ODORS)
    for r in readings:
        od = MEGA_ODORS if r.startswith('megamat/') else PANEL_ODORS[r]
        mu = rng.gamma(4.0, 0.25, len(od)) + 0.2
        fl, md = {}, {}
        rows = pd.MultiIndex.from_tuples([(n, w) for n in MODELS for w in B.WIRINGS], names=['name', 'wiring'])
        noise = {w: rng.normal(0, 0.01, len(od)) for w in B.WIRINGS}
        for q in P.STRENGTH_PARTS:
            F = mu[None, :] * (1 + 0.05 * rng.normal(size=(N_FLIES, len(od))))
            fl[q] = pd.DataFrame(F / F.mean(axis=1, keepdims=True), index=[f'f{i}' for i in range(N_FLIES)],
                                 columns=list(od))
            M = []
            for n, w in rows:
                d = _devs(n, od) if r.startswith('megamat/') else _devs('family', od)
                x = mu * (1 + d + noise[w])
                M.append(x / x.mean())
            md[q] = pd.DataFrame(M, index=rows, columns=list(od))
        out[r] = (fl, md)
    return out


def _source(parts, n_draws=12, seed=3):
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n_draws):
        d = {}
        for r in [f'megamat/{s}' for s in B.STAGES]:
            d[r] = None
        mpart = tuple(sorted(rng.choice(MEGA_ODORS, size=6, replace=False), key=MEGA_ODORS.index))
        d.update({f'megamat/{s}': mpart for s in B.STAGES})
        apl = None
        for r, od in PANEL_ODORS.items():
            k = int(round(2 * len(od) / 3))
            part = tuple(sorted(rng.choice(od, size=k, replace=False), key=od.index))
            if r.startswith('apl16/'):
                apl = apl or part
                part = apl
            d[r] = part
        draws.append(d)

    def errors(reading, odors, half, mode):
        fl, md = parts[reading]
        w = None
        if half != 'all':
            idx = [int(i) for i in half.split(':', 1)[1].split('-')]
            w = np.zeros(N_FLIES)
            w[idx] = 1.0 / len(idx)
        e = P.part_view(fl, md, list(odors), views=('strength',), mode=mode, fly_weights=w).errors['strength']
        if not reading.startswith('megamat/'):
            return e
        return e.drop(index=[i for i in e.index if i[0] == 'E149_P'])      # E149's pick: no megamat parts saved

    def leave_one_out(reading):
        od = MEGA_ODORS if reading.startswith('megamat/') else PANEL_ODORS[reading]
        out = [(o, tuple(x for x in od if x != o)) for o in od]
        if reading == 'cmix':
            out.append(('mixture', od[:2]))
        return out

    def reread(reading, odors):
        if reading == 'kmix':                       # no re-read saved there: not read on its parts
            return None
        e = errors(reading, odors, 'all', 'own')
        return e[[w in B.T_WIRINGS for _, w in e.index]]     # the re-read is on T only

    odors = {**{f'megamat/{s}': MEGA_ODORS for s in B.STAGES}, **PANEL_ODORS}
    return B.Source(errors=errors, odors=odors, halves={s: HALVES for s in B.STAGES}, leave_one_out=leave_one_out,
                    two_thirds=lambda: draws, reread=reread), draws


def _scored(src, name, half='b', wirings=B.T_WIRINGS, panel_name=None, cls='holds', against_a1=False):
    """A class record 'as scored': the comparisons on the whole panels (E136's compare, the family's spreads)."""
    v = B.compute_values(src, {}, 'own')
    pname = panel_name or name
    M, Mb = v.mega[half], v.mega['b']

    def cmp(vals, a, base, spread_vals=None):
        sp, _ = B.family_spread(vals if spread_vals is None else spread_vals, np.nan)
        return B.compare(vals, a, base, sp, wirings)

    rec = dict(arm=name, cls=cls, reasons=[], control_fall=0.0, guard={}, guard_worse=[],
               megamat=cmp(M['stage'], name, 'family', Mb['stage']) if (name, wirings[0]) in M['stage'] else {},
               stages={s: cmp(M[s], name, 'family', Mb[s]) for s in B.STAGES} if (name, wirings[0]) in M['stage']
               else {},
               panels={k: cmp(v.panels[r], pname, 'family') for k, r in B.HOLDS_PANELS.items()},
               panels_beside={k: cmp(v.panels[r], pname, 'family') for k, r in B.BESIDE_PANELS.items()})
    if not rec['megamat']:          # a classed point whose megamat parts are not saved: its scored megamat values
        rec['megamat'] = dict(n=4, complete=True, change=-0.5, se=0.01, spread=0.02, arm=1.0, ref=1.5, improves=True,
                              worse_than_spread=False)
        rec['stages'] = {s: dict(n=4, complete=True, change=-0.5, se=0.01, spread=0.02, arm=1.0, ref=1.5,
                                 improves=True, worse_than_spread=False) for s in B.STAGES}
    if against_a1:
        rec['against_a1'] = dict(megamat=cmp(M['stage'], name, B.A1, Mb['stage']),
                                 panels={k: cmp(v.panels[r], pname, B.A1, v.panels[r])
                                         for k, r in B.HOLDS_PANELS.items()})
    return rec


def _tables(src):
    a1 = _scored(src, 'E136:A1')
    a2 = _scored(src, 'E136:A2')
    a0 = _scored(src, 'E136:A0', cls='no class')
    a0['reasons'] = ['no better than the permuted control']
    a1['adds_vs_A0'] = B.compare(B.compute_values(src, {}, 'own').mega['b']['stage'], 'E136:A1', 'E136:A0',
                                 a1['megamat']['spread'], B.T_WIRINGS)
    a1['adds'] = True
    d = _scored(src, 'E141:D', against_a1=True)
    d['stands_in'] = True
    p = _scored(src, 'E149_P', cls='holds')
    return {'E136': dict(classes={'A0': a0, 'A1': a1, 'A2': a2}),
            'E141': dict(classes={'D': d}),
            'E149': dict(picks={'P': dict(variant='E149_P', read_wirings=list(B.T_WIRINGS), read_half='b', cls=p)})}


def _step0(out, passed=True):
    out.mkdir(parents=True, exist_ok=True)
    (out / 'step0.json').write_text(json.dumps(dict(identity_passed=True, reread_check=dict(passed=passed))))
    return out


@pytest.fixture(scope='module')
def planted():
    parts = _planted()
    src, draws = _source(parts)
    return parts, src, draws, _tables(src)


def test_whole_panels_reproduce_the_classes_as_scored(planted, tmp_path):
    _, src, _, tables = planted
    res = B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=_step0(tmp_path), verbose=False)
    ident = pd.read_csv(tmp_path / B.OUTPUTS['identity']).set_index('key')
    assert ident['identity'].all(), ident[~ident['identity']]
    assert ident.loc['E136_A1', 'cls_whole'] == 'holds' and ident.loc['E136_A2', 'cls_whole'] == 'holds'
    assert ident.loc['E136_A0', 'cls_whole'] == 'no class'
    assert res['identity']['passed'] == len(ident)
    for name in B.OUTPUTS.values():
        assert (tmp_path / name).exists()
    for name in ('part_b_classes.csv', 'part_b_summary.csv', 'part_b_statistics.csv', 'part_b_identity.csv'):
        k = pd.read_csv(tmp_path / name)['key']
        assert k.map(lambda s: s.isascii()).all() and k.is_unique


def test_a_common_fall_stands_and_a_single_odor_fall_turns(planted, tmp_path):
    _, src, draws, tables = planted
    res = B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=_step0(tmp_path), verbose=False)
    c = res['classes']
    assert c['E136_A1']['stands'] is True and c['E136_A1']['verdict'] == 'stands through the odors'
    assert c['E136_A1']['share_two_thirds'] == pytest.approx(1.0)
    assert c['E136_A2']['stands'] is False and c['E136_A2']['verdict'] == 'turns with an odor'
    assert c['E136_A2']['turns_with'] == f'megamat:{SINGLE} -> does not improve'
    with_single = np.mean([SINGLE in d['megamat/kc_soma'] for d in draws])
    assert 0 < with_single < 1
    assert c['E136_A2']['share_two_thirds'] == pytest.approx(with_single)
    # outcome (h): a 'holds' as scored turns with one odor left out, named with the odor
    assert res['outcomes'] == ['h'] and res['outcome_h'] == 'holds' and set(res['h']['turned']) == {'E136_A2'}
    assert 'E136_A1' in res['h']['holds_scored']
    # the kept reasons: A0 is 'no class' on every part (no better than the permuted control, read again on the part)
    assert c['E136_A0']['stands'] is True
    # E141's added class and E136's "adds" are read on the parts too
    cl = pd.read_csv(tmp_path / B.OUTPUTS['classes'])
    d = cl[(cl.table == 'E141') & (cl.kind == 'leave_one_out') & (cl['mode'] == 'own')]
    assert d['stands_in'].astype(bool).all() and (d['cls'] == 'holds').all()
    a1 = cl[(cl.arm == 'A1') & (cl.table == 'E136') & (cl.kind == 'leave_one_out')]
    assert a1['adds'].astype(bool).all()


def test_values_spreads_and_bars_are_taken_on_the_part(planted, tmp_path):
    _, src, _, tables = planted
    B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=_step0(tmp_path), verbose=False)
    comps = pd.read_parquet(tmp_path / B.OUTPUTS['comparisons'])
    part = tuple(o for o in MEGA_ODORS if o != 'o5')
    row = comps[(comps.table == 'E136') & (comps.arm == 'A1') & (comps.kind == 'leave_one_out') &
                (comps.group == 'megamat') & (comps.label == 'o5') & (comps['mode'] == 'own') &
                (comps.statistic == 'stage/kc_soma')].iloc[0]
    fam = src.errors('megamat/kc_soma', part, HALVES['b'], 'own')
    spread = np.std([fam[('family', w)] for w in B.WIRINGS], ddof=1)
    assert row.spread == pytest.approx(spread) and row.spread_source == 'part'
    arm = src.errors('megamat/kc_soma', part, HALVES['b'], 'own')
    ch = np.mean([arm[('E136:A1', w)] - fam[('family', w)] for w in B.T_WIRINGS])
    assert row.change == pytest.approx(ch) and row.bar == pytest.approx(2.0 * row.se)
    # the megamat stage error is the root mean square of the four stages on the same part
    st = comps[(comps.table == 'E136') & (comps.arm == 'A1') & (comps.kind == 'leave_one_out') &
               (comps.label == 'o5') & (comps['mode'] == 'own') & (comps.statistic == 'megamat')].iloc[0]
    per = {s: src.errors(f'megamat/{s}', part, HALVES['b'], 'own') for s in B.STAGES}
    rms = np.mean([np.sqrt(np.mean([per[s][('E136:A1', w)] ** 2 for s in B.STAGES])) for w in B.T_WIRINGS])
    assert st.arm_value == pytest.approx(rms)
    # a held-out panel left out alone: megamat whole (as scored), the panel on its part
    v2 = comps[(comps.table == 'E136') & (comps.arm == 'A1') & (comps.group == 'validation2/k') &
               (comps['mode'] == 'own')]
    assert set(v2[v2.statistic == 'megamat']['source']) == {'whole'}
    assert set(v2[v2.statistic == 'panel/validation2/validation2/on']['source']) == {'part'}
    # the APL16 conditions leave out the same odor together
    ap = comps[(comps.group == 'apl16') & (comps['mode'] == 'own')]
    assert {'panel/apl16/apl16/on', 'panel/apl16/apl16/off'} <= set(ap.statistic)
    assert set(ap[ap.statistic.str.startswith('panel/apl16')]['source']) == {'part'}


def test_the_held_out_source_follows_the_locks_rule_and_is_marked(planted, tmp_path):
    """Where step 0's re-read check missed, the held-out somata on a part come from the re-read (every row says so) and
    the saved parts' own view goes beside; a run on another source than the rule's is provisional."""
    _, src, _, tables = planted
    out = _step0(tmp_path / 'missed', passed=False)
    assert B.required_heldout(out) == 'reread' and B.required_heldout(tmp_path / 'none') is None
    res = B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=out, verbose=False)
    assert res['final'] and res['heldout_source'] == 'reread' and res['heldout_required'] == 'reread'
    cl = pd.read_csv(out / B.OUTPUTS['classes'])
    own = cl[(cl['mode'] == 'own') & (cl.kind != 'whole') & (cl.group != 'megamat')]
    assert set(own['heldout_source']) == {B.SOURCE_LABELS['reread']}
    assert set(cl[cl['mode'] == 'own_view']['heldout_source']) == {B.SOURCE_LABELS['saved']}
    assert set(cl[(cl['mode'] == 'own') & (cl.group == 'megamat')]['heldout_source']) == {'none on a part'}
    assert res['classes']['E136_A1']['stands'] is True and res['classes']['E136_A2']['stands'] is False
    comps = pd.read_parquet(out / B.OUTPUTS['comparisons'])
    v = comps[(comps['mode'] == 'own') & (comps.group == 'validation2/k') & (comps.reading == 'validation2/k')]
    assert set(v.reading_source) == {B.SOURCE_LABELS['reread']} and set(v.spread_source) == {'scored'}
    m = comps[(comps['mode'] == 'own') & (comps.group == 'validation2/k') & (comps.reading == 'megamat')]
    assert set(m.reading_source) == {'saved parts (megamat)'}
    # the saved parts' own view while the rule asks for the re-read: provisional, never the score's
    out2 = _step0(tmp_path / 'missed2', passed=False)
    r2 = B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=out2, verbose=False, heldout='saved')
    assert not r2['final'] and (out2 / 'part_b_summary_provisional_saved.json').exists()
    assert not (out2 / B.OUTPUTS['summary_json']).exists() and any('the lock asks reread' in w
                                                                   for w in r2['not_final_because'])


def test_the_reread_lookup_finds_parts_by_their_odors(monkeypatch):
    rows = pd.DataFrame([dict(name='family', wiring='P3', reading='cmix', part='loo:c1', strength=1.0, all=2.0),
                         dict(name='family', wiring='P3', reading='cmix', part='two_thirds1', strength=3.0, all=4.0)])
    monkeypatch.setattr(P, 'leave_one_out', lambda r: [('c1', ('c0', 'c2', 'c3'))])
    monkeypatch.setattr(P, 'two_thirds', lambda: [{'cmix': ('c0',)}, {'cmix': ('c3', 'c1')}])
    lk = B.reread_lookup('strength', rows)
    assert lk('cmix', ('c0', 'c2', 'c3'))[('family', 'P3')] == 1.0 and lk('cmix', ('c1', 'c3')).iloc[0] == 3.0
    assert lk('cmix', ('c0',)) is None and lk('kmix', ('c0', 'c2', 'c3')) is None
    by_odors = rows.assign(odors=['c0+c2+c3', 'c1+c3'])
    lk2 = B.reread_lookup('all', by_odors)
    assert lk2('cmix', ('c3', 'c1')).iloc[0] == 4.0


def test_reread_rows_keep_all_the_flies(monkeypatch):
    x = pd.DataFrame([dict(name='family', wiring='P3', reading='cmix', part='loo:c1', half=h, strength=1.0, all=2.0)
                      for h in (P.HALF_ALL, 'sub:0-1')])
    monkeypatch.setattr(P, 'reread_table', lambda: x)
    monkeypatch.setattr(B, 'part_b_unit_files', lambda: [])
    assert list(B.reread_rows()['half']) == [P.HALF_ALL]

    def missing():
        raise FileNotFoundError('reread.parquet')
    monkeypatch.setattr(P, 'reread_table', missing)
    assert B.reread_rows() is None and B.reread_lookup('all') is None


@pytest.fixture
def planted_units(monkeypatch):
    """Part B's re-read on planted settings and draws: three settings (E145's X read on S), two draws, one disco part
    to leave out, units of at most 3 re-reads."""
    od = {r: tuple(f'{c}{i}' for i in range(4)) for r, c in (('validation2/k', 'v'), ('cmix', 'c'), ('kmix', 'k'),
                                                             ('apl16/on', 'a'), ('apl16/off', 'a'))}
    draws = [{r: o[:2] for r, o in od.items()}, {r: o[2:] for r, o in od.items()}]
    monkeypatch.setattr(P, 'SETTINGS', ('family', 'E136:A1', 'E145_X'))
    monkeypatch.setattr(P, 'two_thirds', lambda: draws)
    monkeypatch.setattr(P, 'leave_one_out', lambda r: [(o, tuple(x for x in od[r] if x != o)) for o in od[r]])
    monkeypatch.setattr(P, 'reread_parts', lambda r: [(f'loo:{o}', tuple(x for x in od[r] if x != o)) for o in od[r]])
    # disco's 'odor' kind already holds validation2's first draw's part on T
    monkeypatch.setattr(P, 'reread_items', lambda kind, r: [P.ReadItem(r, 'size2:0', od[r][:2], P.HALF_ALL, None)]
                        if r == 'validation2/k' else [])
    monkeypatch.setattr(P, 'UNIT_SIZE', 3)
    tables = {'E145': dict(cells={'X': dict(variant='E145_X', read_wirings=list(P.S_WIRINGS), read_half='a',
                                            cls=dict(cls='no class'))})}
    B._B.clear()
    yield tables, draws
    B._B.clear()


def test_reread_b_units_cover_part_b_parts_not_disco_s(planted_units):
    tables, draws = planted_units
    ws = B.reread_b_wirings(tables)
    assert ws == {'family': tuple(P.WIRINGS), 'E136:A1': tuple(P.T_WIRINGS), 'E145_X': tuple(P.WIRINGS)}
    t = B.reread_b_items('validation2', 'P3')
    assert [it.part for it in t] == ['two_thirds1']             # the first draw's part is disco's already
    s = B.reread_b_items('validation2', 'real')
    assert [it.part for it in s] == ['loo:v0', 'loo:v1', 'loo:v2', 'loo:v3', 'two_thirds0', 'two_thirds1']
    a = B.reread_b_items('apl16', 'P3')
    assert {it.reading for it in a} == {'apl16/on', 'apl16/off'} and all(it.half == P.HALF_ALL for it in a)
    units = B.reread_b_units(tables)
    assert all(len(u.items) <= 3 and u.kind == B.REREAD_B_KIND for u in units)
    assert [u.index for u in units] == list(range(len(units)))
    groups = {(u.name, u.input, u.wiring) for u in units}
    assert len(groups) == 3 * (8 + 4 + 8)                           # names x inputs x their wirings
    shards, load = B.reread_b_shards(4, units)
    assert sorted(g for s in shards for g in s) == sorted({u.group for u in units}) and len(load) == 4


def test_reread_b_worker_skips_done_and_claimed_units(planted_units, monkeypatch, tmp_path):
    tables, _ = planted_units
    units = B.reread_b_units(tables)
    monkeypatch.setattr(P, 'unit_path', lambda u: tmp_path / f'u{u.index:05d}.parquet')
    (tmp_path / 'u00000.parquet').write_text('done')
    monkeypatch.setattr(P, 'claim', lambda u: u.index != 1)
    ran = []
    monkeypatch.setattr(P, 'run_unit', lambda u: (ran.append(u.index), dict(unit=u.index, rows=len(u.items),
                                                                            seconds=0.0))[1])
    done = []
    for j in range(2):
        done += B._reread_b_worker((0, 1, j, 2))
    assert sorted(ran) == [u.index for u in units if u.index not in (0, 1)]
    assert len(done) == len(units) - 2


def test_the_reread_reading_beside_at_the_held_out_panels(planted, tmp_path):
    _, src, _, tables = planted
    res = B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=_step0(tmp_path), verbose=False)
    cl = pd.read_csv(tmp_path / B.OUTPUTS['classes'])
    r = cl[cl['mode'] == 'reread']
    assert len(r) and 'megamat' not in set(r.group) and set(r.kind) == {'leave_one_out'}
    a1 = r[(r.table == 'E136') & (r.arm == 'A1')]
    assert (a1[a1.group != 'kmix']['cls'] == 'holds').all() and (a1[a1.group == 'kmix']['cls'] == 'holds').all()
    assert res['classes']['E136_A1']['stands_other_source'] is True
    comps = pd.read_parquet(tmp_path / B.OUTPUTS['comparisons'])
    c = comps[(comps['mode'] == 'reread') & (comps.statistic == 'panel/validation2/validation2/on') &
              (comps.group == 'validation2/k')]
    assert len(c) and set(c.spread_source) == {'scored'}       # the re-read is on T only: the spread as scored
    kept = comps[(comps['mode'] == 'reread') & (comps.group == 'kmix') & (comps.statistic == 'beside/mixtures/kmix/on')]
    assert not len(kept)                                         # the kiwi mixtures not re-read: not read on its parts


def test_a_point_without_saved_megamat_parts_is_not_read_there(planted, tmp_path):
    _, src, _, tables = planted
    res = B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=_step0(tmp_path), verbose=False)
    cl = pd.read_csv(tmp_path / B.OUTPUTS['classes'])
    p = cl[cl.table == 'E149']
    assert (p[(p.kind == 'leave_one_out') & (p.group == 'megamat')]['cls'] == B.NOT_READ).all()
    assert (p[p.kind == 'two_thirds']['cls'] == B.NOT_READ).all()
    held = p[(p.kind == 'leave_one_out') & (p.group != 'megamat') & (p['mode'] == 'own')]
    assert len(held) and (held['cls'] == 'holds').all()
    assert held['marks'].str.contains('megamat kept as scored').all()
    s = res['classes']['E149_P']
    assert s['stands'] is None and s['verdict'] == 'stands on the parts read' and s['not_read'] == 'megamat'
    assert np.isnan(s['share_two_thirds'])


def test_default_source_reads_disco_loaders_and_marks_what_is_not_saved(monkeypatch):
    """The source reads strength through disco's `rows_errors` (cached), and a reading whose saved parts are not
    written yet reads as not saved (kept as scored while whole, not read on its parts)."""
    calls = []

    def rows_errors(reading, odors, half='all', views=P.PART_VIEWS, mode='own', names=None):
        calls.append((reading, tuple(odors), half, tuple(views), mode))
        if not reading.startswith('megamat/'):
            raise FileNotFoundError(reading)
        idx = pd.MultiIndex.from_tuples([('family', 'P3'), ('E136:A1', 'P3')], names=['name', 'wiring'])
        return pd.DataFrame({'strength': [1.0, 0.5]}, index=idx)

    def no_reread():
        raise FileNotFoundError('reread.parquet')

    monkeypatch.setattr(P, 'rows_errors', rows_errors)
    monkeypatch.setattr(P, 'reading_flies', lambda r: tuple(f'f{i}' for i in range(4)))
    monkeypatch.setattr(P, 'reread_table', no_reread)
    src, info = B.default_source()
    e = src.errors('megamat/kc_soma', ('2h', 'IaA'), 'sub:2-3', 'own')
    assert e[('E136:A1', 'P3')] == 0.5 and calls[-1][3] == ('strength',) and calls[-1][2] == 'sub:2-3'
    src.errors('megamat/kc_soma', ('2h', 'IaA'), 'sub:2-3', 'own')
    assert len(calls) == 1
    assert len(src.errors('cmix', src.odors['cmix'], 'all', 'own')) == 0 and info['missing'] == ['cmix']
    assert set(src.halves['kc_soma']) == {'a', 'b'} and src.halves['kc_soma']['b'].startswith('sub:')
    assert src.guard is None


def test_e149_picks_read_beside_disco_rows(monkeypatch):
    """E149's picks' megamat rows (E148's settings layout) as a Table of disco's shape, their errors the part's view
    on it, read beside disco's rows."""
    rng = np.random.default_rng(2)
    od, flies = ['x0', 'x1', 'x2'], [f'f{i}' for i in range(4)]
    fly_parts = {q: pd.DataFrame(rng.gamma(2, .5, (4, 3)), index=flies, columns=od) for q in P.STRENGTH_PARTS}
    monkeypatch.setattr(P, 'megamat_table', lambda st: P.Table(fly_parts=fly_parts, model_parts={}, rows=None,
                                                               flies=flies, odors=tuple(od)))
    rows = pd.DataFrame([dict(name='E149_P', wiring=w, reading=rd, stage='kc_soma', part=q, entry=o,
                              value=rng.gamma(2, .5))
                         for w in ('P3', 'P4') for rd in ('all', 'sub:2-3') for q in P.STRENGTH_PARTS for o in od])
    t = B.views_table(rows, 'kc_soma')
    e = B.table_errors(t, od[:2], 'sub:2-3', 'own')
    v = rows[rows.reading == 'sub:2-3']
    M = {q: v[v.part == q].pivot_table(index=['name', 'wiring'], columns='entry', values='value')[od]
         for q in P.STRENGTH_PARTS}
    want = P.part_view(fly_parts, M, od[:2], views=('strength',), fly_weights=np.array([0, 0, .5, .5])).errors
    assert np.allclose(e.sort_index().to_numpy(), want['strength'].sort_index().to_numpy())
    whole = B.table_errors(t, od, 'all', 'own')
    assert len(whole) == 2 and np.isfinite(whole).all()

    def rows_errors(reading, odors, half='all', views=P.PART_VIEWS, mode='own', names=None):
        return pd.DataFrame({'strength': [1.0]},
                            index=pd.MultiIndex.from_tuples([('family', 'P3')], names=['name', 'wiring']))

    monkeypatch.setattr(P, 'rows_errors', rows_errors)
    s2 = B.strength_errors('megamat/kc_soma', od[:2], 'sub:2-3', 'own', extra={'kc_soma': t})
    assert set(s2.index) == {('family', 'P3'), ('E149_P', 'P3'), ('E149_P', 'P4')}
    assert len(B.strength_errors('cmix', od[:2], 'all', 'own', extra={'kc_soma': t})) == 1


def test_a_partial_run_is_marked_and_not_returned_as_the_score(planted, tmp_path, monkeypatch):
    _, src, _, tables = planted
    monkeypatch.setattr(P, 'results_dir', lambda: tmp_path)
    res = B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=_step0(tmp_path), verbose=False,
                   groups=['megamat'], two_thirds=False)
    assert res['partial'] and (tmp_path / 'part_b_summary_partial.json').exists()
    assert not (tmp_path / B.OUTPUTS['summary_json']).exists()
    cl = pd.read_csv(tmp_path / 'part_b_classes_partial.csv')
    assert set(cl.kind) == {'whole', 'leave_one_out'} and set(cl[cl.kind == 'leave_one_out'].group) == {'megamat'}
    assert res['classes']['E136_A2']['turns_with'] == f'megamat:{SINGLE} -> does not improve'


def test_score_part_b_reuses_the_summary_of_its_lock(planted, tmp_path, monkeypatch):
    _, src, _, tables = planted
    monkeypatch.setattr(P, 'results_dir', lambda: tmp_path)
    res = B.part_b(lock=dict(sha256='planted'), src=src, tables=tables, out=_step0(tmp_path), verbose=False)
    got = B.score_part_b(dict(sha256='planted'))
    assert got['outcomes'] == res['outcomes'] == ['h']
    assert json.loads((tmp_path / B.OUTPUTS['summary_json']).read_text())['lock_sha256'] == 'planted'


def test_setting_of_and_records():
    assert B.setting_of('E136', 'A2') == 'E136:A2' and B.setting_of('E139', 'A1') == 'E136:A1'
    assert B.setting_of('E141', 'K_inhadd1000') == 'E139:K_inhadd1000'
    assert B.setting_of('E141', 'N_inhadd1000') == 'E141:N_inhadd1000' and B.setting_of('E136', 'family') == 'family'
    recs = B.class_records({'E145': dict(cells={'A1': dict(variant='E145_A1', read_wirings=['P3'], read_half='b',
                                                           cls=dict(cls='holds'))})})
    assert recs[0].panel_name == B.A1 and recs[0].half == 'b' and recs[0].cls_scored == 'holds'


def test_two_thirds_share_is_the_deciding_readings_only():
    """The two-thirds share is over the deciding reading's draws (mode 'own') only; each draw's other source
    (mode 'own_view') is given beside, never pooled with it (the pooled share read 0.4625 for A1 against the deciding
    0.42; viki's planner, 2026-11-29 17:05)."""
    base = dict(table='E136', arm='A1', name='A1', cls_scored='holds', marks='', group='cmix', label='x', read=True,
                heldout_source='re-read on the part')
    rows = [dict(base, kind='leave_one_out', mode='own', cls='holds', same=True)]
    rows += [dict(base, kind='two_thirds', mode='own', cls=c, same=c == 'holds') for c in ('holds', 'megamat only')]
    rows += [dict(base, kind='two_thirds', mode='own_view', cls='holds', same=True,
                  heldout_source='saved parts, own view') for _ in range(2)]
    s = B.class_summary(pd.DataFrame(rows), pd.DataFrame([dict(table='E136', arm='A1', identity=True)]))
    r = s.iloc[0]
    assert r.n_two_thirds_read == 2 and r.share_two_thirds == pytest.approx(0.5)
    assert r.n_two_thirds_other_source_read == 2 and r.share_two_thirds_other_source == pytest.approx(1.0)
    assert json.loads(r.shares_two_thirds) == {'holds': 0.5, 'megamat only': 0.5}


def test_reread_rows_add_part_bs_own_units(monkeypatch, tmp_path):
    """Part B's own units are read beside disco's `reread_table`, which leaves them out since 01191b2."""
    x = pd.DataFrame([dict(name='family', wiring='P3', reading='cmix', part='loo:c1', half=P.HALF_ALL, strength=1.0)])
    u = pd.DataFrame([dict(name='E136:A1', wiring='P4', reading='cmix', part='tt:3', half=P.HALF_ALL, strength=2.0)])
    f = tmp_path / 'u00000.parquet'
    u.to_parquet(f)
    monkeypatch.setattr(P, 'reread_table', lambda: x)
    monkeypatch.setattr(B, 'part_b_unit_files', lambda: [f])
    r = B.reread_rows()
    assert set(r['part']) == {'loo:c1', 'tt:3'} and len(r) == 2
