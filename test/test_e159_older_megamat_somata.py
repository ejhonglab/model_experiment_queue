"""Tests of E159's layout code on planted inventories (no file of the older flies is read), and the guard that no other
experiment's lock names the older flies."""
from pathlib import Path

from experiments import E159_older_megamat_somata as m

HERE = Path(__file__).resolve().parents[1]


def _rec(name, fly, odors, trials=3, cells=100, conc=-3.0, extra=()):
    stim = [dict(odor=o, log10_conc=conc, trials=trials, megamat=True) for o in odors]
    stim += [dict(odor=o, log10_conc=0.0, trials=trials, megamat=False) for o in extra]
    return dict(recording=name, fly=fly, n_cells=cells, n_responder_cells=cells // 2, n_trials=trials * len(stim),
                stimuli=stim)


def _inv(recs):
    return dict(recordings=recs)


def test_every_odor_given_reads_everything_and_one_block():
    odors = list(m.MEGAMAT_ODORS[:9])
    inv = _inv([_rec(f'r{i}', f'f{i}', odors, extra=('pfo',)) for i in range(7)])
    recs, read = m.read_recordings(inv)
    assert len(recs) == 7 and read == tuple(odors)
    lay = m.layout(inv)
    assert set(lay.columns) >= set(odors) and 'pfo' not in lay.columns
    flies, block = m.complete_block(lay)
    assert len(flies) == 7 and block == tuple(odors)


def test_fixed_point_drops_odors_and_recordings_together():
    common = list(m.MEGAMAT_ODORS[:5])
    rare = m.MEGAMAT_ODORS[10]
    recs = [_rec(f'r{i}', f'f{i}', common + ([rare] if i < 5 else [])) for i in range(6)]
    # one recording with only four odors read: dropped, and with it nothing else changes
    recs.append(_rec('short', 'f9', common[:4]))
    recs, read = m.read_recordings(_inv(recs))
    assert rare not in read            # five flies only
    assert 'short' not in recs and len(recs) == 6


def test_concentration_tolerance_and_trials():
    odors = list(m.MEGAMAT_ODORS[:8])
    recs = [_rec(f'r{i}', f'f{i}', odors, conc=-4.0) for i in range(6)]          # within 1 log10 unit: read
    assert m.read_recordings(_inv(recs))[1] == tuple(odors)
    recs = [_rec(f'r{i}', f'f{i}', odors, conc=-4.5) for i in range(6)]          # beyond: nothing read
    assert m.read_recordings(_inv(recs)) == ((), ())
    recs = [_rec(f'r{i}', f'f{i}', odors, trials=1) for i in range(6)]           # one trial: nothing read
    assert m.read_recordings(_inv(recs)) == ((), ())


def test_complete_block_prefers_most_entries_then_flies():
    a = list(m.MEGAMAT_ODORS[:8])
    b = list(m.MEGAMAT_ODORS[:10])
    recs = [_rec(f'r{i}', f'f{i}', a) for i in range(6)] + [_rec(f's{i}', f'g{i}', b) for i in range(2)]
    flies, block = m.complete_block(m.layout(_inv(recs)))
    assert len(flies) == 8 and block == tuple(a)      # 8 x 8 beats 2 x 10 (and 6 flies is the least)
    # a fly whose recordings each hold half of the block is not in it (every odor in one recording)
    recs = [_rec(f'r{i}', f'f{i}', a) for i in range(6)] + [_rec('x1', 'h', a[:4] + b[8:]), _rec('x2', 'h', a[4:] + b[8:])]
    flies, block = m.complete_block(m.layout(_inv(recs)))
    assert 'h' not in flies


def test_no_block_below_the_entry_sizes():
    odors = list(m.MEGAMAT_ODORS[:7])
    recs = [_rec(f'r{i}', f'f{i}', odors) for i in range(10)]
    assert m.complete_block(m.layout(_inv(recs))) == ((), ())


def test_splits_seeded_disjoint_halves():
    flies = [f'f{i:02d}' for i in range(14)]
    s1, s2 = m.splits(flies, 20, 0), m.splits(flies, 20, 0)
    assert s1 == s2 and len(s1) == 20
    for a, b in s1:
        assert not set(a) & set(b) and set(a) | set(b) == set(flies) and len(a) == len(b) == 7


def test_layout_json_form():
    odors = list(m.MEGAMAT_ODORS[:9])
    inv = _inv([_rec(f'r{i}', f'f{i // 2}', odors[: 8 + i % 2]) for i in range(14)])
    j = m.layout_json(inv)
    assert j['odors_read'] == odors and set(j) == {'odors_read', 'complete_block', 'flies'}
    assert all(set(r) == {'recording', 'cells', 'odors'} for rs in j['flies'].values() for r in rs)


def test_no_other_lock_names_the_older_flies():
    """The older flies' population is E159's alone: no other experiment's lock names E159's results or reads the older
    flies. Earlier locks name their folder (pyolfsysm's data/from_remy/2024-11-12) only to exclude it, as "never read"
    or "not read"; any other mention fails.

    E159's two inventory tables (which odors each older fly was given; no responses) may be named, e.g. hashed by
    E169's lock to count the flies that exist (Tom, 2026-12-10).
    """
    inventories = [f'results/{m.EXPERIMENT}/{n}' for n in ('inventory_fly_odors.csv', 'inventory_odors.csv')]
    for f in sorted((HERE / 'experiments').glob('E*_lock.json')):
        if f.name.startswith('E159_'):
            continue
        text = f.read_text()
        for inv in inventories:
            text = text.replace(inv, '')
        assert m.EXPERIMENT not in text, f.name
        i = text.find('2024-11-12')
        while i >= 0:
            around = text[max(0, i - 300):i + 120]
            assert ('never read' in around or 'not read' in around), (f.name, around)
            i = text.find('2024-11-12', i + 1)
