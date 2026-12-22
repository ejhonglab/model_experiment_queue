"""Tests of experiments/E203_other_panels.py (E203's parts A and V: the APL16 somata on the 13 odors at matched
concentrations and validation2's sets i and j, for the four settings at 3141 against the family at the flies' pulses),
on synthetic data only: no saved run is read and no error of record or under another reading is computed (E203's lock
is not committed when these were written; the entry's hard rule). viki's E203_guard_readings functions that parts A
and V use are replaced by small stand-ins written from their documented signatures.

Covered: the constants against viki's stub and E175's, E178's, E181's and E198's names; the refusal without a committed
final lock; the settings the lock names, an arm differing from the lock's stopping the part (the rulings, D4) and the
committed lock's arms at 3141 being the saved runs'; the matched odors; the errors on the matched odors not depending on
paa, euc and -aPine; the record's table, errors and identity; the two flags of record (T and the eight wirings, and the
record's own T only; D2); the rows; parts A and V end to end on planted populations, runs and records (each part's
identity failing, a set dropped, the family's errors differing, the flags that differ listed, part A's curve note);
E199's reader reached unchanged; the rows serving (f) and (g) as ruled; the CLI's listing needing no lock."""
import contextlib
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E203_guard_readings as G
from experiments import E203_other_panels as A
from kcq import harness as H
from kcq import population_fit as PF

W8 = list(G.ALL_WIRINGS)
STRENGTH_PARTS = ['strength/rate', 'strength/mean']
LOCK = {'sha256': 'f' * 64, 'experiment': G.EXPERIMENT, 'settings_at_3141': list(G.SETTINGS_3141),
        'settings_detail': [dict(name=n, pulse=G.FLIES, arm=n.split('@')[0]) for n in G.SETTINGS_3141]}


# ---------------------------------------------------------------------------
# viki's functions as the stub's docstrings define them (references for the tests)

def _spread_of(family, wirings=G.ALL_WIRINGS):
    return float(np.std([float(family[w]) for w in wirings], ddof=1))


def _compare(arm, family, wirings):
    if any(w not in arm or w not in family for w in wirings):
        return None
    ch = {w: float(arm[w]) - float(family[w]) for w in wirings}
    return dict(changes=ch, change=float(np.mean(list(ch.values()))))


def _is_worse(arm, family, spread):
    return all(_compare(arm, family, ws)['change'] > spread for ws in (G.T_WIRINGS, G.ALL_WIRINGS))


def _settings():
    return [G.Setting(name=n, pulse=G.FLIES, source='E181', arm=n.split('@')[0], loader='e175', role='pays')
            for n in G.SETTINGS_3141]


class _Never:
    """A stand-in that fails the test if called."""

    def __init__(self, what):
        self.what = what

    def __call__(self, *a, **k):
        raise AssertionError(f'{self.what} called before the lock was checked')


@pytest.fixture
def stubs(monkeypatch, tmp_path):
    """viki's lock, settings and writer replaced by stand-ins (his pure spread_of, compare and is_worse kept, checked
    against the stand-ins below); the results folder a temporary one."""
    res = tmp_path / 'results'
    res.mkdir()

    def write_csv(df, name):
        p = res / name
        df.to_csv(p, index=False)
        return p

    monkeypatch.setattr(G, 'require_lock', lambda *a, **k: dict(LOCK))
    monkeypatch.setattr(G, 'settings_at_3141', lambda lock=None: _settings())
    monkeypatch.setattr(G, 'results_dir', lambda: res)
    monkeypatch.setattr(G, 'write_csv', write_csv)
    monkeypatch.setattr(A, '_commits', lambda: {'queue_commit': 'test'})
    return res


# ---------------------------------------------------------------------------
# synthetic populations and records

def _pop(rng, n_units, odors, name, scale=1.0, crit=1.0):
    v = pd.DataFrame(rng.gamma(1.5, scale, size=(n_units, len(odors))), columns=list(odors))
    return PF.Population(v, (v > crit).astype(float), name=name)


def _flies(seed=0, odors=tuple(H.APL16_ODORS), n=4):
    rng = np.random.default_rng(seed)
    return [_pop(rng, 60, odors, f'fly{i}') for i in range(n)]


def _model(seed, odors=tuple(H.APL16_ODORS), scale=1.0):
    rng = np.random.default_rng(seed)
    return {w: _pop(rng, 80, odors, f'm/{w}', scale=scale) for w in W8}


def _record_rows(registered, inp, panel, cond, errors, views='strength', pulse='flies'):
    return [dict(arm=registered, input=inp, stage='kc_soma', panel=panel, condition=cond, wiring=w, views=views,
                 error=float(e), pulse=pulse) for w, e in errors.items()]


def _write_records(tmp_path, rows181, rows198, monkeypatch):
    """E181's and E198's score_panels.csv in temporary results folders (E198's without a pulse column, as saved)."""
    d181, d198 = tmp_path / 'r181', tmp_path / 'r198'
    d181.mkdir()
    d198.mkdir()
    pd.DataFrame(rows181).to_csv(d181 / 'score_panels.csv', index=False)
    pd.DataFrame(rows198).drop(columns=['pulse'], errors='ignore').to_csv(d198 / 'score_panels.csv', index=False)
    monkeypatch.setitem(A.DIRS, 'results_E181_bound_and_depletion_terms', d181)
    monkeypatch.setitem(A.DIRS, 'results_E198_pulse_bar_panels', d198)


# ---------------------------------------------------------------------------
# the constants

def test_the_constants_are_the_stubs_and_the_entrys():
    assert A.COLUMNS == G.OTHER_PANEL_COLUMNS
    assert len(G.APL16_MATCHED_ODORS) == 13
    assert not set(G.APL16_MATCHED_ODORS) & set(G.APL16_UNMATCHED)
    assert set(G.APL16_MATCHED_ODORS) | set(G.APL16_UNMATCHED) == set(H.APL16_ODORS)
    assert set(G.APL16_MATCHED_ODORS) == set(H.MEGAMAT12) | {'B-myr'}
    assert set(A.SOURCES) == {A.FAMILY, *G.SETTINGS_3141}
    assert A.RECORD_TOL == G.IDENTITY_TOL
    assert len(set(A.V2_PANELS.values())) == len(A.V2_SETS) == 2
    assert set(A.V2_PANELS.values()).isdisjoint({A.APL16, A.V2})


def test_vikis_pure_functions_are_the_docstrings():
    rng = np.random.default_rng(5)
    fam = {w: float(v) for w, v in zip(W8, rng.normal(0.7, 0.02, 8))}
    for shift in (0.0, 0.01, 0.05, 0.2):
        arm = {w: v + shift + float(rng.normal(0, 0.01)) for w, v in fam.items()}
        sp = _spread_of(fam)
        assert G.spread_of(fam) == pytest.approx(sp, abs=1e-15)
        assert G.compare(arm, fam, G.T_WIRINGS)['change'] == pytest.approx(_compare(arm, fam, G.T_WIRINGS)['change'])
        assert G.is_worse(arm, fam, sp) == _is_worse(arm, fam, sp)
    assert G.compare({w: 1.0 for w in W8[:-1]}, fam, W8) is None


def test_the_sources_are_e181s_and_e198s_registrations():
    from experiments import E175_flies_pulse_stages as P
    from experiments import E178_additive_term_pulses as E178
    from experiments import E181_bound_and_depletion_terms as E181
    from experiments import E198_pulse_bar_panels as E198
    S = A.SOURCES
    assert S[A.FAMILY].registered == P.variant_name(E181.FAMILY) == E198.RECORD_NAMES['family']
    assert S[f'{G.CELL}@flies'].registered == E178.variant_name(E181.CELL_ARM) == E198.RECORD_NAMES['cell']
    for k in ('dep0.01', 'dep0.03'):
        s = S[f'{G.CELL}-{k}@flies']
        assert s.registered == E181.variant_name(s.arm) == E198.RECORD_NAMES[k]
        assert s.arm in E181.ARM_NAMES
    acc = S[f'{G.CELL}-a500t@flies']
    assert acc.arm == E198.ACCOM_ARM and acc.registered == E198.arm_variant_name()
    # the tags as E175 names its reads
    assert A.run_tag(acc.arm, A.APL16, 'P3') == 'BK-a3141-g1-a500t_apl16_P3'
    for n, s in S.items():
        assert s.arm == n.split('@')[0] if n != A.FAMILY else s.arm == 'family'


def test_the_registrations_name_every_source_and_are_undone_after():
    loaders = {'kept': object()}
    F = SimpleNamespace(VARIANT_LOADERS=loaders)
    F.register_variant = lambda name, loader: loaders.__setitem__(name, loader)
    with A.registered(F):
        for s in A.SOURCES.values():
            assert s.registered in loaders
    assert list(loaders) == ['kept']


# ---------------------------------------------------------------------------
# the lock

def test_both_parts_refuse_without_a_committed_lock(monkeypatch):
    for name in ('run_inventory', 'record_table', 'e136_registered', 'settings_read'):
        monkeypatch.setattr(A, name, _Never(name))

    def no_lock(*a, **k):
        raise PermissionError('E203_lock.json is not committed')
    monkeypatch.setattr(G, 'require_lock', no_lock)
    for part in (A.part_a, A.part_v):
        with pytest.raises(PermissionError):
            part(dict(LOCK))
        with pytest.raises(PermissionError):
            part(None)

    def stub(*a, **k):        # the stub as pushed (dbda8ad): its require_lock is not implemented
        raise NotImplementedError
    monkeypatch.setattr(G, 'require_lock', stub)
    for part in (A.part_a, A.part_v):
        with pytest.raises(NotImplementedError):
            part(dict(LOCK))


def test_both_parts_refuse_a_draft_lock(monkeypatch):
    """`require_lock(final=True)` is what the parts ask for, so a draft lock (open points not yet ruled) is refused."""
    for name in ('run_inventory', 'record_table', 'e136_registered', 'settings_read'):
        monkeypatch.setattr(A, name, _Never(name))
    calls = []

    def draft(*a, final=False, **k):
        calls.append(final)
        if final:
            raise PermissionError('E203_lock.json is a draft')
        return dict(LOCK)
    monkeypatch.setattr(G, 'require_lock', draft)
    for part in (A.part_a, A.part_v):
        with pytest.raises(PermissionError):
            part(dict(LOCK))
    assert calls and all(calls)


def test_check_lock_refuses_a_lock_that_is_not_the_committed_one(monkeypatch):
    monkeypatch.setattr(G, 'require_lock', lambda *a, **k: dict(LOCK))
    assert A.check_lock(dict(LOCK)) == LOCK
    assert A.check_lock(None) == LOCK
    with pytest.raises(PermissionError):
        A.check_lock(dict(LOCK, sha256='0' * 64))
    with pytest.raises(PermissionError):
        A.check_lock(['not', 'a', 'lock'])
    monkeypatch.setattr(G, 'require_lock', lambda *a, **k: {})
    with pytest.raises(PermissionError):
        A.check_lock(None)
    # locks without a sha256 compare whole
    monkeypatch.setattr(G, 'require_lock', lambda *a, **k: {'a': 1})
    assert A.check_lock({'a': 1}) == {'a': 1}
    with pytest.raises(PermissionError):
        A.check_lock({'a': 2})


def _lock(**changes):
    """LOCK with some of its settings at 3141's detail changed ({name: {field: value}}), or its list of names."""
    lock = json.loads(json.dumps(LOCK))
    names = changes.pop('names', None)
    if names is not None:
        lock['settings_at_3141'] = list(names)
    for r in lock['settings_detail']:
        r.update(changes.get(r['name'], {}))
    return lock


def test_the_settings_are_the_ones_the_lock_names(monkeypatch):
    logs = []
    monkeypatch.setattr(G, 'settings_at_3141', lambda lock=None: _settings())
    got = A.settings_read(_lock(names=G.SETTINGS_3141[1:]), logs.append)
    assert [s.name for s in got] == list(G.SETTINGS_3141[1:])
    assert any(G.SETTINGS_3141[0] in m and 'does not name' in m for m in logs)
    # without 'settings_at_3141', the lock's 'settings' among the four
    lock = _lock()
    del lock['settings_at_3141']
    lock['settings'] = ['family@flies', G.SETTINGS_3141[2]]
    assert [s.name for s in A.settings_read(lock, logs.append)] == [G.SETTINGS_3141[2]]
    for bad in (_lock(names=['X@flies']), _lock(names=[]), _lock(names=G.SETTINGS_3141[:1] * 2),
                _lock(**{G.SETTINGS_3141[1]: dict(pulse=G.HALF)})):
        with pytest.raises(ValueError):
            A.settings_read(bad, logs.append)
    monkeypatch.setattr(G, 'settings_at_3141', lambda lock=None: _settings()[1:])
    with pytest.raises(ValueError, match='does not give'):
        A.settings_read(_lock(), logs.append)


def test_an_arm_differing_from_the_locks_stops_the_part(monkeypatch):
    """The rulings, D4: a part reads only what the lock names; an arm in the lock (its settings_detail) or in the
    Setting that is not the saved runs' stops the part before anything is read."""
    monkeypatch.setattr(G, 'require_lock', lambda *a, **k: dict(LOCK))
    monkeypatch.setattr(G, 'settings_at_3141', lambda lock=None: _settings())
    assert [s.name for s in A.settings_read(_lock(), print)] == list(G.SETTINGS_3141)
    with pytest.raises(ValueError, match="lock's arm"):
        A.settings_read(_lock(**{G.SETTINGS_3141[3]: dict(arm='BK-a3141-g1-a500t-k2')}), print)
    odd = _settings()
    odd[0] = G.Setting(name=odd[0].name, pulse=G.FLIES, source='E178', arm='BK_a3141_g1', loader='e182', role='pays')
    monkeypatch.setattr(G, 'settings_at_3141', lambda lock=None: odd)
    with pytest.raises(ValueError, match="lock's arm"):
        A.settings_read(_lock(), print)
    # end to end: both parts stop before any run, record or reading is touched
    monkeypatch.setattr(G, 'settings_at_3141', lambda lock=None: _settings())
    bad = _lock(**{G.SETTINGS_3141[2]: dict(arm='BK-a3141-g1-dep0.05')})
    monkeypatch.setattr(G, 'require_lock', lambda *a, **k: dict(bad))
    for name in ('run_inventory', 'record_table', 'e136_registered'):
        monkeypatch.setattr(A, name, _Never(name))
    for part in (A.part_a, A.part_v):
        with pytest.raises(ValueError, match="lock's arm"):
            part(dict(bad), log=lambda *a: None)


def test_the_committed_locks_settings_at_3141_are_the_saved_runs():
    """viki's settings_at_3141 (CANDIDATES) and the committed lock (draft or final) give the saved runs' arms, so D4's
    stop does not trip on them (no run is read)."""
    for s in G.settings_at_3141(None):
        assert s.arm == A.SOURCES[s.name].arm and s.pulse == G.FLIES
    if not G.LOCK_COPY.exists():
        pytest.skip('no committed E203 lock')
    lock = json.loads(G.LOCK_COPY.read_text())
    got = A.settings_read(lock, lambda *a: None)
    assert [s.name for s in got] == list(G.SETTINGS_3141)


# ---------------------------------------------------------------------------
# part A's reading (pure)

def test_the_matched_odors_are_the_13_in_the_models_order():
    model = list(reversed(H.APL16_ODORS))
    od = A.matched_odors(model, H.APL16_ODORS)
    assert od == [o for o in model if o in G.APL16_MATCHED_ODORS] and len(od) == 13
    assert not set(od) & set(G.APL16_UNMATCHED)
    with pytest.raises(ValueError):
        A.matched_odors(model, [o for o in H.APL16_ODORS if o != 'B-myr'])
    with pytest.raises(ValueError):
        A.matched_odors([o for o in model if o != '2h'], H.APL16_ODORS)


def test_the_matched_reading_does_not_see_paa_euc_or_apine():
    flies = _flies(1)
    m1 = _model(2)
    m2 = {}
    for w, p in m1.items():           # the same model with the three unmatched odors far stronger
        v = p.values.copy()
        v[list(G.APL16_UNMATCHED)] *= 7.0
        m2[w] = PF.Population(v, (v > 1.0).astype(float), name=p.name)
    od16 = list(H.APL16_ODORS)
    od13 = A.matched_odors(od16, od16)
    e13 = [A.panel_errors(m, flies, od13, PF.APL16_BREADTH_EDGES, STRENGTH_PARTS) for m in (m1, m2)]
    e16 = [A.panel_errors(m, flies, od16, PF.APL16_BREADTH_EDGES, STRENGTH_PARTS) for m in (m1, m2)]
    assert list(e13[0]) == W8
    assert all(abs(e13[0][w] - e13[1][w]) < 1e-12 for w in W8)
    assert any(abs(e16[0][w] - e16[1][w]) > 1e-3 for w in W8)
    # E136's score_panels' arithmetic: fly_reference on the odors and wirings_as_flies, each wiring its own row
    ref = PF.fly_reference(flies, od13, PF.APL16_BREADTH_EDGES, parts=STRENGTH_PARTS)
    tab = PF.wirings_as_flies([m1[w] for w in W8], ref)
    assert [e13[0][w] for w in W8] == pytest.approx(tab['error'].iloc[:8].tolist(), abs=0)
    # a wiring's error does not depend on the wirings read beside it
    one = A.panel_errors({'P3': m1['P3'], 'M2': m1['M2']}, flies, od13, PF.APL16_BREADTH_EDGES, STRENGTH_PARTS)
    assert one['P3'] == pytest.approx(e13[0]['P3'], abs=1e-12)


# ---------------------------------------------------------------------------
# the record

def test_the_record_table_keeps_the_measure_at_the_flies_pulses(tmp_path, monkeypatch):
    fam = A.SOURCES[A.FAMILY].registered
    acc = A.SOURCES[f'{G.CELL}-a500t@flies'].registered
    e = {w: 0.5 + i / 100 for i, w in enumerate(W8)}
    rows181 = (_record_rows(fam, 'apl16', 'apl16', 'on', e)
               + _record_rows(fam, 'apl16', 'apl16', 'on', {w: 9.0 for w in W8}, views='all')
               + _record_rows('family', 'apl16', 'apl16', 'on', {w: 8.0 for w in W8}, pulse='half')
               + [dict(arm=fam, input='apl16', stage='kc_soma', panel='apl16', condition='on', wiring='mean',
                       views='strength', error=7.0, pulse='flies')])
    rows198 = _record_rows(acc, 'validation2', 'validation2', 'on', {w: 1.0 for w in W8})
    _write_records(tmp_path, rows181, rows198, monkeypatch)
    t = A.record_table()
    assert set(t['views']) == {'strength'} and set(t['wiring']) == set(W8)
    assert A.record_errors(t, fam, (A.APL16, A.APL16, 'on')) == e
    assert A.record_errors(t, acc, A.RECORD_KEYS[A.V2]) == {w: 1.0 for w in W8}
    assert A.record_errors(t, fam, (A.APL16, A.APL16, 'off')) == {}
    # two rows of record that differ on a wiring
    t2 = pd.concat([t, t[t['arm'] == acc].assign(error=2.0)], ignore_index=True)
    with pytest.raises(ValueError):
        A.record_errors(t2, acc, A.RECORD_KEYS[A.V2])


def test_worse_of_record_is_is_worse_with_the_familys_spread(stubs):
    fam = {w: 0.70 + 0.01 * (i % 3) for i, w in enumerate(W8)}
    sp = _spread_of(fam)
    assert A.worse_of_record({w: v + 2 * sp for w, v in fam.items()}, fam)
    assert not A.worse_of_record({w: v + 0.5 * sp for w, v in fam.items()}, fam)
    # worse on T only is not worse (the eight wirings too)
    t_only = {w: v + (5 * sp if w in G.T_WIRINGS else -5 * sp) for w, v in fam.items()}
    assert not A.worse_of_record(t_only, fam)
    with pytest.raises(ValueError):
        A.worse_of_record({w: 1.0 for w in W8[:-1]}, fam)


def test_the_two_flags_of_record(stubs):
    """The rulings, D2: the parts' rule (T and the eight wirings) and the record's own (T only, E136's compare) on the
    numbers of record, and where they differ."""
    fam = {w: 0.70 + 0.01 * (i % 3) for i, w in enumerate(W8)}
    sp = _spread_of(fam)
    t_only = {w: v + (3 * sp if w in G.T_WIRINGS else -3 * sp) for w, v in fam.items()}
    both = {w: v + 3 * sp for w, v in fam.items()}
    eight_not_t = {w: v + (0.5 * sp if w in G.T_WIRINGS else 4 * sp) for w, v in fam.items()}
    assert (A.worse_of_record(t_only, fam), A.worse_of_record_t(t_only, fam)) == (False, True)
    assert (A.worse_of_record(both, fam), A.worse_of_record_t(both, fam)) == (True, True)
    assert (A.worse_of_record(fam, fam), A.worse_of_record_t(fam, fam)) == (False, False)
    assert (A.worse_of_record(eight_not_t, fam), A.worse_of_record_t(eight_not_t, fam)) == (False, False)
    of_rec = {'fam': fam, 'a': t_only, 'b': both, 'c': {w: 1.0 for w in W8[:3]}}
    fl = A.record_flags(of_rec, [('A', 'a', 'fam'), ('B', 'b', 'fam'), ('C', 'c', 'fam')])
    assert [(f['of_record_worse'], f['of_record_worse_t'], f['differ']) for f in fl] == [
        (False, True, True), (True, True, False), (None, None, None)]
    with pytest.raises(ValueError):
        A.worse_of_record_t({w: 1.0 for w in W8[:-1]}, fam)


def test_the_record_check():
    r = {'x on': {w: 0.5 for w in W8}}
    assert A.record_check({'x on': {w: 0.5 + 1e-5 for w in W8}}, r)['ok']
    bad = A.record_check({'x on': {w: 0.5 + (0.01 if w == 'M3' else 0) for w in W8}}, r)
    assert not bad['ok'] and bad['per']['x on']['max_abs_diff'] == pytest.approx(0.01)
    miss = A.record_check({'x on': {w: 0.5 for w in W8[:-1]}}, r)
    assert not miss['ok'] and miss['per']['x on']['missing'] == [W8[-1]]
    assert not A.record_check({}, r)['ok']


def test_the_rows(stubs):
    s = _settings()[2]
    fam = {w: 0.6 + 0.01 * i for i, w in enumerate(W8)}
    err = {w: v + 0.1 for w, v in fam.items()}
    rows = A.panel_rows(A.PART_A, s, A.APL16, 'off', ['2h', 'IaA'], err, fam, True)
    df = pd.DataFrame(rows, columns=list(A.COLUMNS))
    assert list(df['wiring']) == W8 and set(df['part']) == {'A'} and set(df['setting']) == {s.name}
    assert set(df['pulse']) == {G.FLIES} and set(df['odors']) == {'2h|IaA'}
    assert np.allclose(df['change'], 0.1) and np.allclose(df['spread'], _spread_of(fam))
    assert df['of_record_worse'].all()
    with pytest.raises(ValueError):
        A.panel_rows(A.PART_A, s, A.APL16, 'off', ['2h'], {w: 1.0 for w in W8[:3]}, fam, False)


# ---------------------------------------------------------------------------
# part A end to end, on planted populations

def _fake_F():
    return SimpleNamespace(MEASURE='strength', MEASURES={'strength': ('strength',)},
                           measure_parts=lambda views: list(STRENGTH_PARTS))


def _part_a_setup(tmp_path, monkeypatch, perturb=0.0):
    """Planted APL16 populations per name and condition (each setting its own model), the flies, the inventory, and
    the record of the 16 odors as this path reads it (each setting's 'on' worse than the family's beyond the spread
    of record, 'off' not)."""
    from kcq import stage_readings as R
    names = list(A.SOURCES)
    seeds = {n: 10 + i for i, n in enumerate(names)}
    flies = {c: _flies(3 if c == 'on' else 4) for c in A.APL16_CONDITIONS}
    pops = {n: {c: _model(seeds[n] * 2 + (c == 'off'), scale=1.0 + 0.05 * i) for c in A.APL16_CONDITIONS}
            for i, n in enumerate(names)}
    monkeypatch.setattr(A, 'run_inventory', lambda names, panels, digests=False: pd.DataFrame(
        [dict(name=n, registered=A.SOURCES[n].registered, panel=p, wiring=w, tag='t', folder='/x',
              run_json_sha256='0') for n in names for p in panels for w in W8]))
    monkeypatch.setattr(A, 'e136_registered', contextlib.contextmanager(lambda: (yield _fake_F())))
    monkeypatch.setattr(R, 'require_lock', lambda: {'e134': 1})
    monkeypatch.setattr(R, 'FlyCache', lambda *a, **k: 'cache')
    by_reg = {A.SOURCES[n].registered: n for n in names}
    monkeypatch.setattr(A, 'apl16_populations', lambda F, reg, cache, lock134, wirings=G.ALL_WIRINGS:
                        pops[by_reg[reg]])
    monkeypatch.setattr(A, 'apl16_flies', lambda cache, c: (flies[c], list(H.APL16_ODORS)))
    monkeypatch.setattr(A, 'breadth_edges', lambda n: PF.APL16_BREADTH_EDGES)
    # the record: this path's errors on the 16 odors, with 'on' planted worse for every setting
    rec16 = {(n, c): A.panel_errors(pops[n][c], flies[c], list(H.APL16_ODORS), PF.APL16_BREADTH_EDGES,
                                    STRENGTH_PARTS) for n in names for c in A.APL16_CONDITIONS}
    rows181, rows198 = [], []
    for (n, c), e in rec16.items():
        rr = _record_rows(A.SOURCES[n].registered, 'apl16', 'apl16', c,
                          {w: v + (perturb if (n, c, w) == (names[1], 'on', 'P3') else 0) for w, v in e.items()})
        (rows198 if n == f'{G.CELL}-a500t@flies' else rows181).extend(rr)
    _write_records(tmp_path, rows181, rows198, monkeypatch)
    return names, pops, flies, rec16


def test_part_a_on_planted_populations(stubs, tmp_path, monkeypatch):
    names, pops, flies, rec16 = _part_a_setup(tmp_path, monkeypatch)
    df = A.part_a(dict(LOCK), log=lambda *a: None)
    assert list(df.columns) == list(G.OTHER_PANEL_COLUMNS)
    assert len(df) == len(G.SETTINGS_3141) * 2 * 8
    assert not df.duplicated(['setting', 'panel', 'condition', 'wiring']).any()
    assert set(df['part']) == {'A'} and set(df['panel']) == {A.APL16} and set(df['condition']) == {'on', 'off'}
    od13 = [o for o in H.APL16_ODORS if o in G.APL16_MATCHED_ODORS]
    assert set(df['odors']) == {A.ODOR_SEP.join(od13)}
    # the errors are the planted populations' on the 13 odors, the family's beside them
    for s in G.SETTINGS_3141:
        for c in A.APL16_CONDITIONS:
            x = df[(df.setting == s) & (df.condition == c)].set_index('wiring')
            e = A.panel_errors(pops[s][c], flies[c], od13, PF.APL16_BREADTH_EDGES, STRENGTH_PARTS)
            f = A.panel_errors(pops[A.FAMILY][c], flies[c], od13, PF.APL16_BREADTH_EDGES, STRENGTH_PARTS)
            assert x.loc[W8, 'error'].tolist() == pytest.approx([e[w] for w in W8], abs=1e-12)
            assert x.loc[W8, 'family_error'].tolist() == pytest.approx([f[w] for w in W8], abs=1e-12)
            assert np.allclose(x['change'], x['error'] - x['family_error'])
            assert np.allclose(x['spread'], _spread_of(f))
            want = _is_worse(rec16[(s, c)], rec16[(A.FAMILY, c)], _spread_of(rec16[(A.FAMILY, c)]))
            assert set(x['of_record_worse']) == {want}
    # written: the csv, and the json with the identity and the lock
    out = pd.read_csv(stubs / A.PART_FILES['A'])
    assert len(out) == len(df) and list(out.columns) == list(df.columns)
    prov = json.loads((stubs / A.PROVENANCE_FILES['A']).read_text())
    assert prov['record_check']['ok'] and not prov['stopped'] and prov['lock_sha256'] == LOCK['sha256']
    assert prov['odors']['on matched'] == od13 and len(prov['odors']['on record']) == 16
    assert len(prov['groups']) == len(G.SETTINGS_3141) * 2
    assert prov['concentrations'] == H.APPROX_CONC_NOTE and prov['curve_note'] == A.CURVE_NOTE
    assert A.CURVE_NOTE == ('Part A scores the APL16 somata on the 13; the curve of record is set on all 16, so paa, '
                            'euc and -aPine still enter through the curve.')
    # the two flags of record, beside each other, and those that differ listed
    fl = {f['record']: f for f in prov['record_flags']}
    assert set(fl) == {f'{s} {c}' for s in G.SETTINGS_3141 for c in A.APL16_CONDITIONS}
    for s in G.SETTINGS_3141:
        for c in A.APL16_CONDITIONS:
            f = fl[f'{s} {c}']
            assert f['of_record_worse_t'] == A.worse_of_record_t(rec16[(s, c)], rec16[(A.FAMILY, c)])
            assert f['differ'] == (f['of_record_worse'] != f['of_record_worse_t'])
    assert prov['record_flags_differ'] == [f for f in prov['record_flags'] if f['differ']]
    for g in prov['groups']:
        assert g['of_record_worse_t'] == fl[f"{g['setting']} {g['condition']}"]['of_record_worse_t']


def test_part_a_stops_when_the_record_is_not_returned(stubs, tmp_path, monkeypatch):
    _part_a_setup(tmp_path, monkeypatch, perturb=0.01)
    with pytest.raises(RuntimeError, match='16 odors of record'):
        A.part_a(dict(LOCK), log=lambda *a: None)
    assert not (stubs / A.PART_FILES['A']).exists()
    prov = json.loads((stubs / A.PROVENANCE_FILES['A']).read_text())
    assert prov['stopped'] and not prov['record_check']['ok']


# ---------------------------------------------------------------------------
# part V end to end, on planted runs

V_ODORS = {'i': ['paa', '+pul', '1-3ol'], 'j': ['paa', '-bCar', 'long']}


def _part_v_setup(tmp_path, monkeypatch, drop=None, wobble=0.0, perturb=None):
    """Planted validation2 runs, E199's reader and the reading of record per name; the record as that reading returns
    it (`perturb`: (name, wiring) moved by 0.01), with the first two settings worse of record by both flags, the third
    worse on T only (the flags differ) and the fourth not worse."""
    from kcq import stage_readings as R
    names = list(A.SOURCES)
    level = {n: 0.6 + 0.05 * i for i, n in enumerate(names)}
    calls, record_reads = [], []
    monkeypatch.setattr(A, 'run_inventory', lambda names, panels, digests=False: pd.DataFrame(
        [dict(name=n, registered=A.SOURCES[n].registered, panel=p, wiring=w, tag='t', folder='/x',
              run_json_sha256='0') for n in names for p in panels for w in W8]))
    monkeypatch.setattr(A, 'e136_registered', contextlib.contextmanager(lambda: (yield _fake_F())))
    monkeypatch.setattr(R, 'require_lock', lambda: {'e134': 1})
    monkeypatch.setattr(R, 'FlyCache', lambda *a, **k: 'cache')
    by_reg = {A.SOURCES[n].registered: n for n in names}
    monkeypatch.setattr(A, 'v2_runs', lambda F, reg, wirings=G.ALL_WIRINGS: {w: (by_reg[reg], w) for w in wirings})

    def err(run, set_name):
        n, w = run
        return level[n] + 0.01 * W8.index(w) + (0.02 if set_name == 'j' else 0.0)

    def reading(runs, family_runs, set_name, wirings=G.ALL_WIRINGS):
        n = runs[wirings[0]][0]
        calls.append((n, set_name))
        if drop == (n, set_name):
            return dict(dropped='ValueError: planted')
        k = len(calls)
        return dict(arm={w: err(runs[w], set_name) for w in wirings},
                    base={w: err(family_runs[w], set_name) + wobble * k for w in wirings})
    monkeypatch.setattr(A, 'set_reading', reading)
    monkeypatch.setattr(A, 'set_odors', lambda s: list(V_ODORS[s]))
    fam_rec = {w: 0.8 + 0.01 * (i % 4) for i, w in enumerate(W8)}
    of_rec = {A.FAMILY: fam_rec}
    for i, n in enumerate(G.SETTINGS_3141):
        up = [0.2, 0.2, None, 0.0][i]
        of_rec[n] = {w: v + (up if up is not None else (0.2 if w in G.T_WIRINGS else -0.2)) for w, v in fam_rec.items()}

    def record_reading(F, runs, cache, lock134, parts):
        n = runs[W8[0]][0]
        record_reads.append(n)
        return dict(of_rec[n])
    monkeypatch.setattr(A, 'v2_record_errors', record_reading)
    rows181, rows198 = [], []
    for n, e in of_rec.items():
        e = {w: v + (0.01 if perturb == (n, w) else 0.0) for w, v in e.items()}
        rr = _record_rows(A.SOURCES[n].registered, 'validation2', 'validation2', 'on', e)
        (rows198 if n == f'{G.CELL}-a500t@flies' else rows181).extend(rr)
    _write_records(tmp_path, rows181, rows198, monkeypatch)
    return level, calls, record_reads


def test_validation2_of_record_is_read_as_score_panels_reads_it(monkeypatch):
    """`v2_record_errors`: each run's somata by `read_somata` with the cache of record, the flies and odors E134's
    `fly_side_read` gives (validation2: the largest odor set six flies share), the model's odors among them in its
    order, and `panel_errors` on the measure's parts."""
    from experiments import E134_population_baseline as B
    odors = [f'o{i}' for i in range(22)]
    have = odors[3:18]
    flies = _flies(7, odors=tuple(odors), n=6)
    model = _model(8, odors=tuple(odors))
    seen = []

    def somata(F, run, panel, wiring, cache, lock134, conditions):
        seen.append((run, panel, wiring, cache, tuple(conditions)))
        return {'on': model[wiring]}
    monkeypatch.setattr(A, 'read_somata', somata)
    monkeypatch.setattr(A, 'breadth_edges', lambda n: PF.APL16_BREADTH_EDGES)
    monkeypatch.setattr(B, 'fly_side_read', lambda fl: (flies, list(reversed(have))))
    cache = SimpleNamespace(get=lambda key: 'v2 flies' if key == (A.SOMA, A.V2, 'on') else None)
    got = A.v2_record_errors(_fake_F(), {w: f'run {w}' for w in W8}, cache, {'e134': 1}, STRENGTH_PARTS)
    want = A.panel_errors(model, flies, have, PF.APL16_BREADTH_EDGES, STRENGTH_PARTS)
    assert list(got) == W8 and got == pytest.approx(want, abs=1e-12)
    assert seen == [(f'run {w}', A.V2, w, cache, ('on',)) for w in W8]


def test_part_v_on_planted_runs(stubs, tmp_path, monkeypatch):
    level, calls, record_reads = _part_v_setup(tmp_path, monkeypatch)
    df = A.part_v(dict(LOCK), log=lambda *a: None)
    assert list(df.columns) == list(G.OTHER_PANEL_COLUMNS)
    assert len(df) == len(G.SETTINGS_3141) * 2 * 8
    assert not df.duplicated(['setting', 'panel', 'condition', 'wiring']).any()
    assert set(df['part']) == {'V'} and set(df['panel']) == set(A.V2_PANELS.values())
    assert set(df['condition']) == {A.V2_CONDITION}
    for s, p in A.V2_PANELS.items():
        assert set(df.loc[df.panel == p, 'odors']) == {A.ODOR_SEP.join(V_ODORS[s])}
    assert sorted(calls) == sorted((n, s) for n in G.SETTINGS_3141 for s in A.V2_SETS)
    assert record_reads == [A.FAMILY] + list(G.SETTINGS_3141)
    for i, n in enumerate(G.SETTINGS_3141):
        x = df[df.setting == n]
        assert set(x['of_record_worse']) == {i < 2}
        assert np.allclose(x['change'], level[n] - level[A.FAMILY])
    prov = json.loads((stubs / A.PROVENANCE_FILES['V']).read_text())
    assert not prov['stopped'] and prov['drops'] == [] and prov['odors'] == V_ODORS
    assert prov['record_check']['ok'] and len(prov['record_check']['per']) == len(A.SOURCES)
    assert all(v == 0 for v in prov['family_max_abs_diff'].values())
    assert len(pd.read_csv(stubs / A.PART_FILES['V'])) == len(df)
    # the two flags of record: the third setting worse on T only, listed where they differ
    fl = {f['setting']: f for f in prov['record_flags']}
    assert [(fl[n]['of_record_worse'], fl[n]['of_record_worse_t']) for n in G.SETTINGS_3141] == [
        (True, True), (True, True), (False, True), (False, False)]
    assert [f['setting'] for f in prov['record_flags_differ']] == [G.SETTINGS_3141[2]]
    assert prov['record_key'] == 'validation2/validation2/on'
    for g in prov['groups']:
        assert g['of_record_worse_t'] == fl[g['setting']]['of_record_worse_t']
        assert g['flags_differ'] == (g['setting'] == G.SETTINGS_3141[2])


def test_part_v_stops_when_its_runs_do_not_return_the_record(stubs, tmp_path, monkeypatch):
    """Part A's identity added to part V (the rulings, section 2): a setting's runs read as of record on validation2
    off E181's or E198's errors by more than RECORD_TOL stop it before that setting's sets are read; part_v.json
    only."""
    _, calls, record_reads = _part_v_setup(tmp_path, monkeypatch, perturb=(G.SETTINGS_3141[1], 'M2'))
    with pytest.raises(RuntimeError, match='validation2 do not return'):
        A.part_v(dict(LOCK), log=lambda *a: None)
    assert not (stubs / A.PART_FILES['V']).exists()
    assert record_reads == [A.FAMILY] + list(G.SETTINGS_3141[:2])
    assert {n for n, _ in calls} == {G.SETTINGS_3141[0]}
    prov = json.loads((stubs / A.PROVENANCE_FILES['V']).read_text())
    assert prov['stopped'] and not prov['record_check']['ok']
    bad = prov['record_check']['per'][f'{G.SETTINGS_3141[1]} {A.V2}']
    assert not bad['ok'] and bad['max_abs_diff'] == pytest.approx(0.01)


def test_part_v_stops_at_the_family_when_its_record_is_not_returned(stubs, tmp_path, monkeypatch):
    _, calls, record_reads = _part_v_setup(tmp_path, monkeypatch, perturb=(A.FAMILY, 'real'))
    with pytest.raises(RuntimeError, match='validation2 do not return'):
        A.part_v(dict(LOCK), log=lambda *a: None)
    assert record_reads == [A.FAMILY] and calls == []
    assert not (stubs / A.PART_FILES['V']).exists()


def test_part_v_records_a_dropped_set(stubs, tmp_path, monkeypatch):
    _part_v_setup(tmp_path, monkeypatch, drop=(G.SETTINGS_3141[2], 'j'))
    df = A.part_v(dict(LOCK), log=lambda *a: None)
    assert len(df) == (len(G.SETTINGS_3141) * 2 - 1) * 8
    assert df[(df.setting == G.SETTINGS_3141[2]) & (df.panel == A.V2_PANELS['j'])].empty
    prov = json.loads((stubs / A.PROVENANCE_FILES['V']).read_text())
    assert prov['drops'] == [dict(setting=G.SETTINGS_3141[2], set='j', why='ValueError: planted')]


def test_part_v_stops_when_the_familys_errors_differ_by_setting(stubs, tmp_path, monkeypatch):
    _part_v_setup(tmp_path, monkeypatch, wobble=1e-6)
    with pytest.raises(RuntimeError, match="family's errors"):
        A.part_v(dict(LOCK), log=lambda *a: None)
    assert not (stubs / A.PART_FILES['V']).exists()


def test_the_set_reading_is_e199s_unchanged(monkeypatch):
    """E199's set_reading reached through E151's reader, its functions planted: the setting's and the family's errors
    per wiring come back as 'arm' and 'base'; a set E151 refuses is dropped with why."""
    from experiments import E151_validation2_other_flies as E151
    monkeypatch.setattr(E151, '_fly_cache', lambda names: ('cache', tuple(names)))
    monkeypatch.setattr(E151, 'set_flies', lambda s: (f'{s}1', f'{s}2'))
    monkeypatch.setattr(E151, 'set_reference', lambda s, odors=None, rule=None: ('ref', s))
    monkeypatch.setattr(E151, 'read_population', lambda run, w, cache: (run, w, cache))
    monkeypatch.setattr(E151, 'score_population', lambda pop, ref: (
        None, SimpleNamespace(views={'strength': float(pop[0]) + W8.index(pop[1]) / 100 + (ref[1] == 'j')})))
    rec = A.set_reading({w: 1.0 for w in W8}, {w: 0.5 for w in W8}, 'j')
    assert rec['arm'] == pytest.approx({w: 2.0 + W8.index(w) / 100 for w in W8})
    assert rec['base'] == pytest.approx({w: 1.5 + W8.index(w) / 100 for w in W8})
    monkeypatch.setattr(E151, 'set_reference', lambda *a, **k: (_ for _ in ()).throw(KeyError('no such set')))
    assert 'dropped' in A.set_reading({w: 1.0 for w in W8}, {w: 0.5 for w in W8}, 'i')


# ---------------------------------------------------------------------------
# the rows serve (f) and (g) as the stub describes them

def _letters(rows):
    """(f) and (g) as ruled (notes/E203_rulings.md section 1; viki's `other_panel_letters` holds the score's): (f) a
    setting worse of record on the APL16 somata (on or off) and not `is_worse` on the matched odors; (g) a setting worse
    of record on validation2, with both sets read, `is_worse` on neither set; one set returning is a near-tie, listed;
    a setting with a set dropped (no rows) gives (g) no say."""
    out, near = {}, []
    for part, letter in (('A', 'f'), ('V', 'g')):
        x = rows[rows.part == part]
        hits = []
        for s, g in x.groupby('setting'):
            groups = {k: gg for k, gg in g.groupby(['panel', 'condition'])}
            if not any(gg['of_record_worse'].iloc[0] for gg in groups.values()):
                continue
            worse = {k: G.is_worse(dict(zip(gg.wiring, gg.error)), dict(zip(gg.wiring, gg.family_error)),
                                   float(gg.spread.iloc[0])) for k, gg in groups.items()}
            if part == 'A':
                hits += [s for k, gg in groups.items() if gg['of_record_worse'].iloc[0] and not worse[k]]
                continue
            if {k[0] for k in groups} != set(A.V2_PANELS.values()):
                continue
            n = sum(worse.values())
            if n == 0:
                hits.append(s)
            elif n == 1:
                near.append(s)
        out[letter] = bool(hits)
    return dict(out, g_near_ties=near)


def test_the_rows_serve_f_and_g(stubs):
    s = _settings()[2]
    fam = {w: 0.6 + 0.01 * i for i, w in enumerate(W8)}
    up = {w: v + 1.0 for w, v in fam.items()}
    rows = pd.DataFrame(A.panel_rows('A', s, A.APL16, 'on', ['2h'], fam, fam, True)
                        + A.panel_rows('A', s, A.APL16, 'off', ['2h'], up, fam, False)
                        + A.panel_rows('V', s, A.V2_PANELS['i'], 'on', ['paa'], up, fam, True)
                        + A.panel_rows('V', s, A.V2_PANELS['j'], 'on', ['paa'], fam, fam, True))
    assert _letters(rows) == dict(f=True, g=False, g_near_ties=[s.name])
    rows2 = rows.copy()
    rows2.loc[(rows2.part == 'A') & (rows2.condition == 'on'), 'error'] += 1.0
    rows2.loc[(rows2.part == 'V') & (rows2.panel == A.V2_PANELS['i']), 'error'] -= 1.0
    assert _letters(rows2) == dict(f=False, g=True, g_near_ties=[])
    # a set dropped (no rows): (g) has no say for that setting
    rows3 = rows2[~((rows2.part == 'V') & (rows2.panel == A.V2_PANELS['j']))]
    assert _letters(rows3) == dict(f=False, g=False, g_near_ties=[])


# ---------------------------------------------------------------------------
# the CLI

def test_the_listing_needs_no_lock_and_the_parts_do(monkeypatch, capsys):
    monkeypatch.setattr(A, 'run_inventory', lambda *a, **k: pd.DataFrame(
        [dict(name='n', registered='r', panel='apl16', wiring='P3', tag='t', folder='/x'),
         dict(name='n', registered='r', panel='apl16', wiring='M3', tag='u', folder='')]))
    monkeypatch.setattr(G, 'require_lock', _Never('require_lock'))
    A.main(['--part', 'list'])
    assert '1 of 2 saved runs found' in capsys.readouterr().out

    def no_lock(*a, **k):
        raise PermissionError('not committed')
    monkeypatch.setattr(G, 'require_lock', no_lock)
    for p in ('a', 'v'):
        with pytest.raises(PermissionError):
            A.main(['--part', p])
