"""Tests of experiments/E174_pn_gain_ladder.py (E174, the PN stage without its lateral term, along its gain, with APL's
strength read under it): the cells and their coordinates (the gain on inhsc_for's scale), the variants and tags, the
read lists of parts A, B and C (168 and 80 reads), the ratio as a hold target (in E136's `hold_at` too), the read's
routing to E136's `read_at` and E139's `read_beside`, a lane's order, the identity's criterion, the named cells and the
committed lock against the code. No model is run."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E136_stage_population_fit as F
from experiments import E174_pn_gain_ladder as E


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch):
    """No test here runs the model: E83's simulator, E77's hold and E102's extended block raise unless a test plants
    its own."""
    from experiments import E77_input_screen as S
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E102_antennal_lobe_normalization as E102

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (S, 'hold_rates'), (E102, 'extended_block'),
                      (E102, 'run_extended')):
        monkeypatch.setattr(mod, name, refuse)


@pytest.fixture
def folders(tmp_path, monkeypatch):
    monkeypatch.setattr(E, 'DIRS', dict(results=tmp_path / 'res', local=tmp_path / 'loc', archive=tmp_path / 'arch'))
    return tmp_path


def test_cells_and_the_gain_on_inhsc_for():
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT
    from experiments.E77_input_screen import inhsc_for
    cs = E.cells()
    assert len(cs) == 24 and len({c.name for c in cs}) == 24 and list(E.CELLS) == [c.name for c in cs]
    assert all(c.name.isascii() and '.' not in c.name for c in cs)
    assert {(c.calyx, c.term, c.gain) for c in cs} == {(k, t, g) for k in ('F', 'BK') for t in (1000.0, 3141.0, 10000.0)
                                                        for g in (0.36, 1.0, 2.4, 6.0)}
    assert cs[0].name == 'F_a1000_g0p36' and E.CELLS['BK_a10000_g6'].gain == 6.0
    for c in cs:
        z = c.z()
        kw = F.pn_norm_kws(z)
        assert kw['pn_inhadd'] == pytest.approx(c.term) and PN_INHADD_DEFAULT * np.exp(z['inhadd']) == pytest.approx(c.term)
        assert kw['pn_inhsc'] == pytest.approx(inhsc_for(c.term) * c.gain) and z['inhsc'] == pytest.approx(np.log(c.gain))
        assert kw == pytest.approx(c.pn_kws())
        if c.calyx == 'F':
            assert z['aplpn'] == 0.0 and z['kckc'] == 0.0
        else:
            assert np.exp(z['aplpn']) == pytest.approx(0.155) and np.exp(z['kckc']) == pytest.approx(3.24)
    # the gain x1 at a term is E139's point at that rung (its `point_z`)
    from experiments import E139_normalization_ladder as L
    assert E.CELLS['F_a3141_g1'].z() == pytest.approx(L.point_z('F', 3141.0))
    assert set(E.ON_RECORD) == {'F_a1000_g1', 'F_a3141_g1', 'BK_a1000_g1'} and set(E.ON_RECORD) <= set(E.CELLS)


def test_variants_and_tags():
    assert E.variant('A1') == 'A1' and E.variant('A1', 1.6) == 'A1_r1p6'
    assert E.variant('BK_a10000_g0p36', 2.9) == 'BK_a10000_g0p36_r2p9'
    for name in ['A1', 'A1_r1p6', 'A1_r2p9'] + [E.variant(c.name, r) for c in E.cells() for r in (None,) + E.RATIOS]:
        s, r = E.parse_variant(name)
        assert E.variant(s, r) == name
    for bad in ('family', 'F_a100_g1', 'F_a1000_g1_r2', 'A1_r1p7', 'B_inhadd1000'):
        with pytest.raises(ValueError):
            E.parse_variant(bad)
    with pytest.raises(ValueError):
        E.variant('F_a1000_g1', 2.0)
    assert E.read_tag(E.Read('F_a3141_g2p4', 'megamat', 'P3')) == 'F_a3141_g2p4_megamat_P3'
    assert E.read_tag(E.Read('A1_r1p6', 'extended', 'real')) == 'A1_r1p6_extended_real'
    with pytest.raises(ValueError):
        E.read_tag(E.Read('A1', 'kiwi', 'real'))


def test_part_a_reads():
    a = E.part_a_reads()
    assert len(a) == 168 and len({E.read_tag(r) for r in a}) == 168
    assert {r.panel for r in a} == {'megamat'} and not {r.variant for r in a} & set(E.ON_RECORD)
    assert len({r.variant for r in a}) == 21
    assert {r.wiring for r in a[:84]} == set(F.S_WIRINGS) and {r.wiring for r in a[84:]} == set(F.T_WIRINGS)
    assert [r.wiring for r in a[:4]] == list(F.S_WIRINGS) and a[0].variant == E.part_a_cells()[0]


def test_part_b_reads():
    named = ['F_a3141_g2p4', 'BK_a3141_g1', 'F_a10000_g1']
    b = E.part_b_reads(named)
    assert len(b) == 80 and len({E.read_tag(r) for r in b}) == 80 and {r.panel for r in b} == {'megamat'}
    assert {E.parse_variant(r.variant) for r in b} == {(s, x) for s in named + ['F_a1000_g1', 'A1'] for x in E.RATIOS}
    assert E.part_b_settings(named) == named + ['F_a1000_g1', 'A1']
    assert [r.wiring for r in b[:8]] == list(F.S_WIRINGS + F.T_WIRINGS) and b[0].variant == 'F_a3141_g2p4_r1p6'
    # a named cell that is the family's calyx at 1000 is read once
    assert len(E.part_b_reads(['F_a1000_g1', 'BK_a3141_g1', 'F_a10000_g1'])) == 64


def test_part_c_reads_cap_and_record():
    def n(v):
        return len(E.part_c_reads([v], cap=10 ** 6))
    assert n('F_a3141_g2p4') == 32 and n('A1_r1p6') == 32 and n('F_a1000_g1_r2p9') == 32
    assert n('BK_a1000_g1') == 8                          # E158's cell: only the extended input is read
    assert n('F_a1000_g1') == 16 and n('F_a3141_g1') == 16  # E139's F: the APL16 and extended inputs
    c = E.part_c_reads(['F_a3141_g1', 'F_a3141_g2p4'], cap=10 ** 6)
    assert {r.panel for r in c if r.variant == 'F_a3141_g1'} == {'apl16', 'extended'}
    eight = ['F_a3141_g2p4', 'F_a10000_g2p4', 'BK_a3141_g2p4', 'A1_r1p6', 'A1_r2p9', 'F_a1000_g1_r1p6',
             'BK_a3141_g2p4_r2p9', 'F_a10000_g6']
    c = E.part_c_reads(eight)
    assert len(c) == 224 and [v for v in dict.fromkeys(r.variant for r in c)] == eight[:7]   # whole settings, <= 240
    assert len(E.part_c_reads(eight, cap=100)) == 96


def test_ratio_targets(monkeypatch):
    from experiments import E83_cross_wiring_fit as E83
    monkeypatch.setattr(F, 'read_targets', lambda w, panel, n, lock=None: (2205, 1000, 0.2205, 0.1))
    monkeypatch.setattr(E83, 'saved_fit', lambda w: dict(saved=dict(on=(np.zeros((1000, 10)),))))
    monkeypatch.setattr(E, '_N_ODORS', dict(megamat=10, apl16=10))
    assert E.ratio_targets('P3', 'megamat', None) == (2205, 1000, 0.2205, 0.1)
    t_off, t_on, f_off, f_on = E.ratio_targets('P3', 'megamat', 1.6)
    assert (t_off, t_on) == (1600, 1000) and f_off == pytest.approx(0.16) and f_on == 0.1
    assert E.ratio_targets('P3', 'apl16', 2.9)[:2] == (2900, 1000)
    with pytest.raises(ValueError):
        E.ratio_targets('P3', 'megamat', 2.0)


def test_ratio_targets_on_the_wirings_fits():
    """On the wirings' saved fits (no model run): the ratio arm's APL-on target is read_targets', its APL-off count the
    ratio times it, within a response of rounding."""
    t = E.ratio_targets('P3', 'apl16', None)
    for r in E.RATIOS:
        x = E.ratio_targets('P3', 'apl16', r)
        assert x[1] == t[1] and abs(x[0] - r * t[1]) <= 1 and x[2] == pytest.approx(r * t[3])


def test_e136_hold_at_takes_targets(monkeypatch):
    """E136's `hold_at` holds at the targets given (E174's ratio arms) in place of read_targets'; read_at passes them
    on, and only when given."""
    from experiments import E77_input_screen as S
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E134_population_baseline as B
    monkeypatch.setattr(F, 'start_params', lambda w, panel='megamat': (dict(wAPLPN_scale=1.0, wKCKC_scale=10.0,
                                                                            fixed_thr=50.0), {}))
    monkeypatch.setattr(F, 'a1_kws', lambda w, panel, orn, z: dict(pn_inhadd=1000.0, pn_inhsc=500.0))
    monkeypatch.setattr(F, 'read_targets', lambda w, panel, n, lock=None: (10, 5, 0.2, 0.1))
    monkeypatch.setattr(B, 'panel_input', lambda panel: pd.DataFrame(np.zeros((2, 3))))
    monkeypatch.setattr(E83, 'wiring_parts', lambda w: dict(breadth='b'))
    seen = {}

    def hold_rates(build, **k):
        seen.update(k)
        return dict(params=k['params'])
    monkeypatch.setattr(S, 'hold_rates', hold_rates)
    h = F.hold_at('A1', {}, 'P3', 'megamat', lock={}, targets=(8, 5, 0.16, 0.1))
    assert h['targets'] == (8, 5, 0.16, 0.1) and seen['target_off'] == 8 and seen['target_on'] == 5
    h = F.hold_at('A1', {}, 'P3', 'megamat', lock={})
    assert h['targets'] == (10, 5, 0.2, 0.1) and seen['target_off'] == 10

    got = []

    def hold_at(*a, **k):
        got.append(k)
        raise KeyError('stop')
    monkeypatch.setattr(F, 'hold_at', hold_at)
    from kcq import stage_readings as R
    monkeypatch.setattr(R, 'require_lock', lambda: {})
    monkeypatch.setattr(B, 'claim', lambda *a, **k: True)
    monkeypatch.setattr(B, 'release', lambda *a, **k: None)
    for t in (None, (8, 5, 0.16, 0.1)):
        with pytest.raises(KeyError):
            F.read_at('x', 'A1', {}, 'P3', 'megamat', None, 'lane', '/nonexistent', [], targets=t)
    assert 'targets' not in got[0] and got[1]['targets'] == (8, 5, 0.16, 0.1)


def test_read_routes(monkeypatch, folders):
    """A read: E136's read_at of A1 at the setting's coordinates, with the ratio arm's targets (none at the wiring's
    own ratio) and the variant's labels; the extended input through E139's read_beside with this experiment's context."""
    from experiments import E139_normalization_ladder as L
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='search', rung=None, outcome='e'))
    monkeypatch.setattr(E, 'ratio_targets', lambda w, panel, r, lock=None: ('T', w, panel, r))
    monkeypatch.setattr(F, 'fitted_z', lambda arm: dict(aplpn=np.log(0.155), kckc=np.log(3.24), inhadd=3.4,
                                                        inhsc=np.log(1.09)))
    seen = []

    def read_at(tag, arm, z, wiring, panel, half, lane, root, dirs, reclaim=False, done=None, extra=None, label='',
                script='', targets=None):
        seen.append(dict(tag=tag, arm=arm, z=z, wiring=wiring, panel=panel, root=root, dirs=dirs, extra=extra,
                         label=label, script=script, targets=targets, measure=F.MEASURE))
        return 'row'
    monkeypatch.setattr(F, 'read_at', read_at)
    assert E.read(E.Read('BK_a3141_g2p4', 'megamat', 'P3'), 'lane', part='A') == 'row'
    s = seen[-1]
    assert s['tag'] == 'BK_a3141_g2p4_megamat_P3' and s['arm'] == 'A1' and s['targets'] is None
    assert s['z'] == E.CELLS['BK_a3141_g2p4'].z() and s['measure'] == 'strength' and s['label'] == 'E174'
    assert s['root'] == E.out_dir() and s['dirs'] == E.read_dirs() and s['script'] == E.SCRIPT
    assert s['extra']['gain'] == 2.4 and s['extra']['term'] == 3141.0 and s['extra']['ratio'] is None
    assert s['extra']['part'] == 'A' and s['extra']['calyx'] == 'BK'
    E.read(E.Read('A1_r2p9', 'validation2', 'real'), 'lane')
    s = seen[-1]
    assert s['targets'] == ('T', 'real', 'validation2', 2.9) and s['z']['inhsc'] == pytest.approx(np.log(1.09))
    assert s['extra']['setting'] == 'A1' and s['extra']['gain'] == pytest.approx(1.09)
    assert E.read(E.Read('A1', 'megamat', 'P3'), 'lane', done={'A1_megamat_P3'}) is None
    got = {}

    def read_beside(name, wiring, lane, reclaim=False, done=None, arm=None, z=None, ctx=None, targets=None):
        got.update(name=name, wiring=wiring, arm=arm, z=z, ctx=ctx, targets=targets)
        return 'beside'
    monkeypatch.setattr(L, 'read_beside', read_beside)
    assert E.read(E.Read('F_a10000_g6_r1p6', 'extended', 'M2'), 'lane') == 'beside'
    assert got['targets'] == ('T', 'M2', 'apl16', 1.6) and got['arm'] == 'A1' and got['z'] == E.CELLS['F_a10000_g6'].z()
    assert got['ctx'].root == E.out_dir() and got['ctx'].label == 'E174' and got['ctx'].script == E.SCRIPT
    assert got['ctx'].label_of('F_a10000_g6_r1p6') == ('F_a10000_g6', 10000.0)
    assert got['ctx'].ext_dir('F_a10000_g6_r1p6', 10000.0, 'archive') == \
        folders / 'arch' / 'extended' / 'F_a10000_g6_r1p6' / 'B' / 'inhadd10000'
    E.read(E.Read('F_a1000_g1', 'extended', 'M2'), 'lane')
    assert got['targets'] is None
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='table', rung=1000.0, outcome='b'))
    with pytest.raises(RuntimeError, match='search'):
        E.read(E.Read('A1', 'megamat', 'P3'), 'lane')


def test_reclaim_only_own_claims(folders):
    root = E.out_dir()
    d = root / 'claims' / 't'
    d.mkdir(parents=True)
    (d / 'claim.json').write_text(json.dumps(dict(host=E._host(), lane='hal-1')))
    assert E._own_claim('t', 'hal-1', root) and not E._own_claim('t', 'hal-2', root)
    assert not E._own_claim('u', 'hal-1', root)


def test_part_read_order(monkeypatch):
    got = []
    monkeypatch.setattr(E, 'require_lock', lambda: dict(part_a=dict(tags=[E.read_tag(r) for r in E.part_a_reads()])))
    monkeypatch.setattr(E, 'require_identity', lambda: {})
    monkeypatch.setattr(E, 'done_tags', lambda root=None: set())
    monkeypatch.setattr(E, 'read', lambda rd, lane, reclaim, done, part=None: got.append((rd, lane, part)))
    E.part_read('A', 'hal-1')
    assert [g[0] for g in got] == E.part_a_reads() and got[0][1:] == ('hal-1', 'A')
    got.clear()
    E.part_read('A', 'viki', reverse=True)
    assert [g[0] for g in got] == E.part_a_reads()[::-1]
    got.clear()
    E.part_read('A', 'x', indices=['3', '10-12'])
    assert [g[0] for g in got] == [E.part_a_reads()[i] for i in (3, 10, 11, 12)]
    monkeypatch.setattr(E, 'require_lock', lambda: dict(part_a=dict(tags=[])))
    with pytest.raises(RuntimeError, match='part-A'):
        E.part_read('A', 'x')


def test_identity_criterion(monkeypatch, folders):
    """Part I passes on 0 differing counts of responses and spike counts (stage matrices recorded beside), and the lanes
    then accept it; a differing count fails it (outcome (z))."""
    from experiments import E158_calyx_grid_reads as G
    from kcq import stage_readings as R
    ran = []
    monkeypatch.setattr(E, 'require_lock', lambda: dict(sha256='L'))
    monkeypatch.setattr(E, 'read', lambda rd, lane, **k: ran.append((rd, k['tag'])))
    monkeypatch.setattr(R, 'load_step3_run', lambda tag, dirs=None: tag)
    monkeypatch.setattr(E, 'reference_run', lambda s, w: f'ref_{s}')
    zero = {f'{c}/{k}': 0 for c in ('on', 'off') for k in ('responses', 'spike_counts')}
    monkeypatch.setattr(G, 'compare_runs', lambda run, ref: dict(counts=dict(zero), frames={'on/pn_win': 0},
                                                                 exact=True))
    rec = E.part_identity()
    assert rec['passes'] and set(rec['records']) == {'F_a1000_g1', 'A1'} and len(ran) == 2
    assert ran[0][1] == 'identity_F_a1000_g1_megamat_P3' and ran[1][0] == E.Read('A1', 'megamat', 'P3')
    assert E.require_identity()['lock_sha256'] == 'L'
    monkeypatch.setattr(G, 'compare_runs', lambda run, ref: dict(counts=dict(zero, **{'off/spike_counts': 3}),
                                                                 frames={}, exact=False))
    with pytest.raises(RuntimeError, match='identity fails'):
        E.part_identity()
    with pytest.raises(RuntimeError, match='does not pass'):
        E.require_identity()


def test_rank_cells():
    vals = {c.name: {w: dict(stage=1.0 + 0.01 * i) for w in F.S_WIRINGS} for i, c in enumerate(E.cells())}
    vals['F_a10000_g6'] = {w: dict(stage=0.5) for w in F.S_WIRINGS}
    held = {v: True for v in vals}
    held['F_a10000_g6'] = False
    named, means = E.rank_cells(vals, held)
    assert named == [c.name for c in E.cells()[:3]] and means['F_a10000_g6'] == 0.5
    held['F_a10000_g6'] = True
    assert E.rank_cells(vals, held)[0][0] == 'F_a10000_g6'


def test_lock_is_the_codes():
    """The committed lock's definitions are the code's: the cells, the ratios, the cells on record, part A's list and
    the counts."""
    if not E.LOCK_COPY.exists():
        pytest.skip('no lock yet')
    lock = json.loads(E.LOCK_COPY.read_text())
    assert [c['name'] for c in lock['cells']] == list(E.CELLS)
    for c in lock['cells']:
        cell = E.CELLS[c['name']]
        assert (c['calyx'], c['term'], c['gain']) == (cell.calyx, cell.term, cell.gain)
        assert c['z'] == pytest.approx(cell.z()) and c['pn_inhsc'] == pytest.approx(cell.pn_kws()['pn_inhsc'])
    assert lock['terms'] == list(E.TERMS) and lock['gains'] == list(E.GAINS) and lock['ratios'] == list(E.RATIOS)
    assert lock['calyces'] == E.CALYCES and set(lock['on_record']) == set(E.ON_RECORD)
    assert lock['part_a']['n'] == 168 and lock['part_a']['tags'] == [E.read_tag(r) for r in E.part_a_reads()]
    assert lock['part_b']['n_max'] == 80 and lock['part_c']['cap'] == 240 and lock['named_cells']['n'] == 3
    assert lock['identity']['settings'] == list(E.IDENTITY_SETTINGS) and lock['identity']['wiring'] == E.IDENTITY_WIRING
    assert lock['fitted_model']['factors']['aplpn'] == pytest.approx(0.155, rel=1e-3)
    assert lock['fitted_model']['factors']['kckc'] == pytest.approx(3.24, rel=1e-3)


def test_write_variants(folders):
    arch = folders / 'arch'
    (arch / 'read').mkdir(parents=True)
    info = dict(tag='BK_a3141_g2p4_r1p6_megamat_P3', variant='BK_a3141_g2p4_r1p6', setting='BK_a3141_g2p4',
                calyx='BK', term=3141.0, gain=2.4, ratio=1.6, arm='A1', panel='megamat', wiring='P3', model='C2',
                part='B', z=dict(aplpn=-1.86, kckc=1.17, inhadd=4.6, inhsc=0.875), params=dict(fixed_thr=1.0),
                params_off=dict(fixed_thr=1.0, wAPLKC_scale=0.0), pn_inhadd=3141.0, pn_inhsc=3000.0, host='hal')
    (arch / 'read' / 'BK_a3141_g2p4_r1p6_megamat_P3_run.json').write_text(json.dumps(info))
    ext = arch / 'extended' / 'A1_r2p9' / 'B' / 'inhadd1017.3'
    ext.mkdir(parents=True)
    (ext / 'M2_point.json').write_text(json.dumps(dict(tag='A1_r2p9_extended_M2', variant='A1_r2p9', setting='A1',
                                                       rung=1017.3, arm='A1', wiring='M2', params={}, params_off={},
                                                       pn_kws=dict(pn_inhadd=1017.3, pn_inhsc=598.9))))
    df = E.write_variants(arch).set_index('tag')
    r = df.loc['BK_a3141_g2p4_r1p6_megamat_P3']
    assert r.ratio == 1.6 and r.gain == 2.4 and r.reading == 'read' and r.pn_inhsc == 3000.0 and 'x2.4' in r.kind
    assert r.off_wAPLKC_scale == 0.0 and r.subdir == 'read'
    x = df.loc['M2']
    assert x.reading == 'extended' and x.ratio == 2.9 and x.calyx == 'A1' and x.pn_inhadd == 1017.3
    assert (E.out_dir() / 'variants.csv').exists()
