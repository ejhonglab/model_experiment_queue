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
    kws = dict(kc_kc_inh=26.4, multibouton_claws='first', one_row_per_claw=True, prat_claws=True, pn_inhadd=3141.0)
    E._write_json(E.out_dir() / 'provenance_read_h_l.json', dict(points={
        'BK_a3141_g2p4_r1p6_megamat_P3': dict(info=dict(kws=kws, fit_folder='f', fit_tag='t'))}))
    with pytest.raises(ValueError, match='no point in any provenance'):
        E.write_variants(arch)
    # an extended run's point records no keyword arguments: it takes its APL16 twin's
    E._write_json(E.out_dir() / 'provenance_read_h_m.json', dict(points={
        'A1_r2p9_extended_M2': dict(params={}, pn_kws={}),
        'A1_r2p9_apl16_M2': dict(info=dict(kws=dict(kws, kc_kc_inh=80.4), fit_tag='u', model='C2'))}))
    df = E.write_variants(arch).set_index('tag')
    r = df.loc['BK_a3141_g2p4_r1p6_megamat_P3']
    assert r.ratio == 1.6 and r.gain == 2.4 and r.reading == 'read' and r.pn_inhsc == 3000.0 and 'x2.4' in r.kind
    assert r.off_wAPLKC_scale == 0.0 and r.subdir == 'read'
    assert r.kc_kc_inh == 26.4 and r.multibouton_claws == 'first' and r.fit_tag == 't' and pd.isna(r.kc_kc_tau)
    x = df.loc['M2']
    assert x.reading == 'extended' and x.ratio == 2.9 and x.calyx == 'A1' and x.pn_inhadd == 1017.3
    assert x.run_tag == 'A1_r2p9_extended_M2' and x.kc_kc_inh == 80.4 and x.fit_tag == 'u'
    assert x.part == 'C' and x.model == 'C2'
    assert (E.out_dir() / 'variants.csv').exists()


# ---------------------------------------------------------------------------
# the score

T, S8 = F.T_WIRINGS, F.WIRINGS
STAGES = tuple(F.LOSS_STAGES)


def _vals(stage, **st):
    """One wiring's megamat values: the stage error and each stage's (default the stage error)."""
    return dict(stage=stage, downstream=stage, **{s: st.get(s, stage) for s in STAGES})


def _mega(spec):
    """Per name, per wiring, `_vals`: `spec` maps a name to a stage error (every wiring) or to a per-wiring mapping."""
    out = {}
    for v, x in spec.items():
        out[v] = {w: (_vals(x) if not isinstance(x, dict) else _vals(**x[w]) if isinstance(x[w], dict)
                      else _vals(x[w])) for w in S8}
    return out


def test_missing_reads_names_every_one(monkeypatch, folders):
    """The score refuses while a listed read (parts A, B, C) has no row, or a run on record is not saved, and names
    each; nothing is written before."""
    named = ['BK_a1000_g1', 'BK_a1000_g0p36', 'BK_a1000_g2p4']
    root = E.out_dir()
    (root / 'named.json').write_text(json.dumps(dict(named=named)))
    (root / 'c_list.json').write_text(json.dumps(dict(settings=['BK_a1000_g0p36'])))
    rec_dir = folders / 'rec'
    rec_dir.mkdir()
    (rec_dir / 'saved_megamat_P3_run.json').write_text('{}')
    monkeypatch.setattr(E, 'on_record', lambda n, p, w: (f'saved_{p}_{w}', [rec_dir])
                        if n == 'F_a1000_g1' and p == 'megamat' and w in ('P3', 'P4') else None)
    lock = dict(part_a=dict(tags=['x_megamat_real', 'y_megamat_P3']))
    b = [E.read_tag(r) for r in E.part_b_reads(named)]
    c = [E.read_tag(r) for r in E.part_c_reads(['BK_a1000_g0p36'])]
    assert len(b) == 80 and len(c) == 32
    done = ['x_megamat_real'] + b[:-1] + c[1:]
    pd.DataFrame(dict(tag=done)).to_csv(root / 'reads_h_l.csv', index=False)
    miss = E.missing_reads(lock)
    assert miss == {'A': ['y_megamat_P3'], 'B': [b[-1]], 'C': [c[0]], 'on record': ['saved_megamat_P4']}
    with pytest.raises(E.ReadsMissing) as e:
        E.require_reads(lock)
    msg = str(e.value)
    assert '4 read(s)' in msg and all(t in msg for t in ('y_megamat_P3', b[-1], c[0], 'saved_megamat_P4'))
    pd.DataFrame(dict(tag=done + ['y_megamat_P3', b[-1], c[0]])).to_csv(root / 'reads_h_l.csv', index=False)
    (rec_dir / 'saved_megamat_P4_run.json').write_text('{}')
    assert E.missing_reads(lock) == {}
    E.require_reads(lock)
    # before c_list.json, part C's list itself is missing
    (root / 'c_list.json').unlink()
    assert E.missing_reads(lock)['C'][0].startswith('(no list yet')


def test_part_score_refuses_before_writing(monkeypatch, folders):
    monkeypatch.setattr(E, 'require_lock', lambda: dict(sha256='L', part_a=dict(tags=['t_megamat_real'])))
    E._write_json(E.identity_path(), dict(passes=True, records={s: {} for s in E.IDENTITY_SETTINGS}))
    monkeypatch.setattr(E, 'on_record', lambda n, p, w: None)
    (E.out_dir() / 'named.json').write_text(json.dumps(dict(named=['F_a3141_g2p4', 'BK_a1000_g1', 'F_a1000_g1'])))
    (E.out_dir() / 'c_list.json').write_text(json.dumps(dict(settings=[])))
    before = sorted(p.name for p in E.out_dir().iterdir())
    with pytest.raises(E.ReadsMissing, match='t_megamat_real'):
        E.part_score(log=lambda s: None)
    with pytest.raises(SystemExit, match='the score refuses'):
        E.main(['--part', 'score'])
    assert sorted(p.name for p in E.out_dir().iterdir()) == before
    # a failed identity writes outcome (z) and stops
    E._write_json(E.identity_path(), dict(passes=False, records={}))
    assert E.part_score(log=lambda s: None)['letter'] == 'z'
    assert json.loads((E.out_dir() / 'classes.json').read_text())['outcome']['letter'] == 'z'


def test_adds_to_fitted():
    mega = _mega({'A1': 0.934, 'BK_a1000_g1': 0.915, 'BK_a1000_g2p4': 0.900, 'F_a1000_g1': 0.95,
                  'BK_a3141_g1': {w: 0.88 + (0.12 if w == 'P3' else 0.0) for w in S8}})
    a = E.adds_to_fitted(mega, 0.0201, ['BK_a1000_g1', 'BK_a1000_g2p4', 'F_a1000_g1', 'BK_a3141_g1', 'A1', 'x'])
    assert set(a) == {'BK_a1000_g1', 'BK_a1000_g2p4', 'F_a1000_g1', 'BK_a3141_g1'}
    # -0.019 is not below -2 SE (2 x 0.01005); -0.034 is below it and below -0.020; +0.016 is not
    assert not a['BK_a1000_g1']['adds'] and a['BK_a1000_g1']['change'] == pytest.approx(-0.019)
    assert a['BK_a1000_g2p4']['adds'] and not a['F_a1000_g1']['adds']
    # the mean is -0.024 but the changes' spread over T makes the SE 0.03: not beyond 2 SE
    assert a['BK_a3141_g1']['change'] == pytest.approx(-0.024) and a['BK_a3141_g1']['se'] == pytest.approx(0.03)
    assert not a['BK_a3141_g1']['adds']
    assert a['BK_a1000_g2p4']['se'] == pytest.approx(0.01005)
    # a variant read on fewer than the four T wirings is incomplete and does not add
    mega['BK_a1000_g6'] = {w: _vals(0.8) for w in ('P3', 'P4', 'M2')}
    assert not E.adds_to_fitted(mega, 0.0201, ['BK_a1000_g6'])['BK_a1000_g6']['adds']


def test_gain_groups():
    g = E.gain_groups(['BK_a1000_g2p4', 'BK_a1000_g1', 'BK_a1000_g0p36', 'F_a1000_g1', 'A1', 'family',
                       'BK_a1000_g1_r1p6', 'BK_a1000_g6_r1p6', 'F_a3141_g6'])
    assert g == {'BK_a1000': ['BK_a1000_g0p36', 'BK_a1000_g1', 'BK_a1000_g2p4'],
                 'BK_a1000_r1p6': ['BK_a1000_g1_r1p6', 'BK_a1000_g6_r1p6']}


def test_does_not_see_gain():
    names = ['BK_a1000_g0p36', 'BK_a1000_g1', 'BK_a1000_g2p4']
    mega = _mega({'BK_a1000_g0p36': 0.900, 'BK_a1000_g1': 0.905, 'BK_a1000_g2p4': 0.910, 'BK_a1000_g6': 0.95,
                  'A1': 0.934, 'family': 1.05})
    spreads = dict(stage=0.02, **{'validation2/validation2/on': 0.04, E.LOW_KEY: 0.004})
    v2 = {'BK_a1000_g0p36': {w: 1.0 for w in S8}, 'BK_a1000_g1': {w: 1.02 for w in S8},
          'BK_a1000_g2p4': {w: 1.05 for w in S8}}
    readings = {'validation2/validation2/on': v2, E.LOW_KEY: {}}
    g = E.does_not_see_gain(mega, readings, spreads, names)
    r = g['BK_a1000']
    assert r['variants'] == names and r['gains'] == [0.36, 1.0, 2.4] and len(r['pairs']) == 3
    assert r['megamat_still'] and r['readings_moved'] == ['validation2/validation2/on'] and r['cls']
    # validation2 moves 0.05 from x0.36 to x2.4, beyond 0.04; the neighbouring pairs move less
    moved = {(p['lower'], p['higher']): p['moved'] for p in r['pairs']}
    assert moved[('BK_a1000_g0p36', 'BK_a1000_g2p4')] == ['validation2/validation2/on']
    assert moved[('BK_a1000_g0p36', 'BK_a1000_g1')] == []
    # beside: megamat's range over every gain with megamat values (x6 included)
    assert r['megamat_range_all_gains'] == pytest.approx(0.05) and 'BK_a1000_g6' in r['megamat_means_all_gains']
    # megamat moving 0.020 or more along the gain: no class
    mega2 = _mega({'BK_a1000_g0p36': 0.900, 'BK_a1000_g1': 0.905, 'BK_a1000_g2p4': 0.921, 'A1': 0.934})
    assert not E.does_not_see_gain(mega2, readings, spreads, names)['BK_a1000']['cls']
    # no held-out reading moving beyond its spread: no class; the low concentration counts as a reading
    flat = {'validation2/validation2/on': {v: {w: 1.0 for w in S8} for v in names},
            E.LOW_KEY: {'BK_a1000_g0p36': {w: 0.010 for w in S8}, 'BK_a1000_g2p4': {w: 0.016 for w in S8}}}
    r = E.does_not_see_gain(mega, flat, spreads, names)['BK_a1000']
    assert r['readings_moved'] == [E.LOW_KEY] and r['cls']
    flat[E.LOW_KEY] = {}
    assert not E.does_not_see_gain(mega, flat, spreads, names)['BK_a1000']['cls']
    # a group needs two gains with a held-out reading
    assert E.does_not_see_gain(mega, {'validation2/validation2/on': {'BK_a1000_g1': v2['BK_a1000_g1']}}, spreads,
                               names) == {}


def test_recovers_weak():
    """As ruled (notes/E174_rulings.md, weak_stimuli): 'within 0.020' is for a cost; the cell at x1 must itself be
    under 0.015; a failed hold or no reading at x1 gives no class, with its reason; the wirings and the near bar
    beside."""
    mega = _mega({'BK_a1000_g0p36': 0.875, 'BK_a1000_g1': 0.905, 'BK_a1000_g2p4': 0.930, 'A1': 0.934})
    low = {'BK_a1000_g0p36': 0.016, 'BK_a1000_g1': 0.006, 'BK_a1000_g2p4': 0.020, 'A1': 0.010, 'F_a1000_g6': np.nan}
    by_w = {'BK_a1000_g0p36': {w: (0.016 if i < 5 else 0.010) for i, w in enumerate(S8)}}
    w = E.recovers_weak(mega, low, 0.02, low_by_wiring=by_w)
    assert set(w) == {'BK_a1000_g0p36', 'BK_a1000_g1', 'BK_a1000_g2p4', 'A1'}
    assert w['BK_a1000_g1']['reference'] and w['BK_a1000_g1']['cls'] is None and w['A1']['reference']
    # 0.030 under its cell at x1 on megamat and at 0.016: the class, with the fall beyond the bar beside
    x = w['BK_a1000_g0p36']
    assert x['against'] == 'BK_a1000_g1' and x['reaches'] and x['within'] and x['reference_under'] and x['cls']
    assert x['megamat']['change'] == pytest.approx(-0.030) and x['megamat_lower_beyond_bar'] and x['megamat_improves']
    assert x['n_wirings'] == 8 and x['n_wirings_reach'] == 5 and not x['near_bar']
    # 0.025 over the cell at x1: not within 0.020, no class
    assert w['BK_a1000_g2p4']['reaches'] and not w['BK_a1000_g2p4']['within'] and w['BK_a1000_g2p4']['cls'] is False
    # a cell at x1 at 0.016 already returns the family's level: no class for its gains
    y = E.recovers_weak(mega, dict(low, BK_a1000_g1=0.016), 0.02)['BK_a1000_g0p36']
    assert y['reaches'] and y['within'] and not y['reference_under'] and y['cls'] is False
    # the cell at x1 with a failed hold, or with no reading: cls None with the reason
    f = E.recovers_weak(mega, low, 0.02, failed=['BK_a1000_g1'])['BK_a1000_g0p36']
    assert f['cls'] is None and f['reason'] == 'the hold of the cell at x1 fails'
    n = E.recovers_weak(mega, {'BK_a1000_g0p36': 0.016}, 0.02)['BK_a1000_g0p36']
    assert n['cls'] is None and n['reason'] == 'the cell at x1 has no low-concentration reading'
    # under 0.015: no class; 0.0147 is near the bar
    u = E.recovers_weak(mega, dict(low, BK_a1000_g0p36=0.0147), 0.02)['BK_a1000_g0p36']
    assert not u['reaches'] and u['cls'] is False and u['near_bar']


def test_recovers_weak_not_scored_at_x1():
    """The cell at x1 read at the low concentration but not on megamat: incomplete, no class."""
    w = E.recovers_weak(_mega({'BK_a1000_g0p36': 0.9}), {'BK_a1000_g0p36': 0.02, 'BK_a1000_g1': 0.005}, 0.02)
    assert w['BK_a1000_g0p36']['cls'] is False and not w['BK_a1000_g0p36']['within']


def test_reads_apl_strength():
    spreads = dict(kc_claw=0.017, kc_soma=0.057)
    up6 = {w: dict(stage=1.0, kc_soma=1.0 + (0.06 if i < 6 else 0.0)) for i, w in enumerate(S8)}
    mixed = {w: dict(stage=1.0, kc_soma=1.0 + (0.06 if i < 4 else -0.06 if i < 7 else 0.0)) for i, w in enumerate(S8)}
    claws = {w: dict(stage=1.0, kc_claw=1.0 - (0.02 if i < 7 else 0.0)) for i, w in enumerate(S8)}
    mega = _mega({'A1': 1.0, 'BK_a1000_g1': 1.0, 'F_a1000_g1': 1.0, 'A1_r1p6': up6, 'BK_a1000_g1_r2p9': mixed,
                  'F_a1000_g1_r1p6': claws})
    a = E.reads_apl_strength(mega, spreads, ['A1_r1p6', 'BK_a1000_g1_r2p9', 'F_a1000_g1_r1p6'])
    s = a['A1_r1p6']['stages']['kc_soma']
    assert a['A1_r1p6']['setting'] == 'A1' and a['A1_r1p6']['ratio'] == 1.6
    assert s['n_up'] == 6 and s['n_down'] == 0 and s['moves'] and a['A1_r1p6']['cls']
    assert not a['A1_r1p6']['stages']['kc_claw']['moves']
    # 4 up and 3 down: 7 beyond the spread, but not 6 in one direction
    m = a['BK_a1000_g1_r2p9']['stages']['kc_soma']
    assert m['n_beyond'] == 7 and not m['moves'] and not a['BK_a1000_g1_r2p9']['cls']
    assert a['F_a1000_g1_r1p6']['stages']['kc_claw']['n_down'] == 7 and a['F_a1000_g1_r1p6']['cls']
    # fewer than eight wirings: incomplete, no class
    mega['A1_r2p9'] = {w: _vals(1.2) for w in S8[:7]}
    assert not E.reads_apl_strength(mega, spreads, ['A1_r2p9'])['A1_r2p9']['cls']


def test_reads_apl_strength_on_t():
    """The ruling's counts on T's four wirings beside (3 of 4 with one sign), and megamat against the setting on T."""
    spreads = dict(kc_claw=0.017, kc_soma=0.057, stage=0.0201)
    up = ('P1', 'P2', 'M1', 'P3', 'P4', 'M2')      # 6 of 8, 3 of T's four
    up2 = ('real', 'P1', 'P2', 'M1', 'P3', 'P4')   # 6 of 8, 2 of T's four
    mega = _mega({'A1': 1.0, 'BK_a1000_g1': 1.0,
                  'A1_r1p6': {w: dict(stage=1.0 + (0.01 if w in T else 0.0), kc_soma=1.0 + (0.06 if w in up else 0.0))
                              for w in S8},
                  'BK_a1000_g1_r2p9': {w: dict(stage=1.0, kc_soma=1.0 + (0.06 if w in up2 else 0.0)) for w in S8}})
    a = E.reads_apl_strength(mega, spreads, ['A1_r1p6', 'BK_a1000_g1_r2p9'])
    x = a['A1_r1p6']
    assert x['cls'] and x['cls_T'] and x['stages']['kc_soma']['n_up_T'] == 3 and x['stages']['kc_soma']['moves_T']
    assert x['megamat_T']['change'] == pytest.approx(0.01) and x['setting_s_wirings'] == "the fit's best evaluation"
    y = a['BK_a1000_g1_r2p9']
    assert y['cls'] and not y['cls_T'] and y['stages']['kc_soma']['n_up_T'] == 2 and y['setting_s_wirings'] == 'reads'


def test_megamat_along_gain():
    """Megamat along the gain, a description, for every calyx-and-term group and the ratio arms' groups."""
    spec = {c.name: 1.0 for c in E.cells()}
    spec.update({'BK_a1000_g2p4': 1.021, 'A1': 0.9, 'family': 1.05, 'BK_a1000_g1_r1p6': 1.0,
                 'BK_a1000_g0p36_r1p6': 1.005, 'BK_a1000_g2p4_r1p6': 1.01, 'A1_r1p6': 0.95})
    g = E.megamat_along_gain(_mega(spec), 0.0201)
    assert set(g) == {'F_a1000', 'F_a3141', 'F_a10000', 'BK_a1000', 'BK_a3141', 'BK_a10000', 'BK_a1000_r1p6'}
    assert all(not any(v in ('A1', 'family', 'A1_r1p6') for v in x['variants']) for x in g.values())
    assert g['F_a1000']['still'] and g['F_a1000']['complete'] and len(g['F_a1000']['pairs']) == 6
    b = g['BK_a1000']
    assert not b['still'] and b['largest_change'] == pytest.approx(0.021)
    assert b['largest_pair'] in (['BK_a1000_g0p36', 'BK_a1000_g2p4'], ['BK_a1000_g1', 'BK_a1000_g2p4'],
                                 ['BK_a1000_g2p4', 'BK_a1000_g6'])
    r = g['BK_a1000_r1p6']
    assert r['variants'] == ['BK_a1000_g0p36_r1p6', 'BK_a1000_g1_r1p6', 'BK_a1000_g2p4_r1p6'] and r['still']
    assert r['means']['BK_a1000_g2p4_r1p6'] == pytest.approx(1.01)


def test_record_check():
    plus = {k: v + 0.0009 for k, v in E.QUOTED.items()}
    c = E.record_check(plus, 'holds')
    assert c['passes'] and c['fitted_class_agrees'] and set(c['values']) == set(E.QUOTED)
    over = dict(plus, family_T=E.QUOTED['family_T'] + 0.0011)
    c = E.record_check(over, 'holds')
    assert not c['passes'] and not c['values']['family_T']['agrees'] and c['values']['fitted_T']['agrees']
    assert not E.record_check(plus, 'megamat only')['passes']
    assert not E.record_check({k: v for k, v in plus.items() if k != 'flies'}, 'holds')['passes']


PARAMS = dict(fixed_thr=87.9591814386304, wAPLKC_scale=0.6141115099444866, wKCAPL_scale=0.0003545678463880957)
PARAMS_OFF = dict(fixed_thr=87.9591814386304, wAPLKC_scale=0.0, wKCAPL_scale=0.00018563519210138416)


class _Run:
    """A saved APL16 run as `load_apl16_run` gives it: its tag, its record (`info`) and its response matrices."""

    def __init__(self, n_on=10, n_off=20, params=PARAMS, params_off=PARAMS_OFF, tag='t'):
        self.tag = tag
        self.info = {k: v for k, v in (('params', params), ('params_off', params_off)) if v is not None}

        def resp(n):
            x = np.zeros(160)
            x[:n] = 1.0
            return pd.DataFrame(x.reshape(10, 16))
        self.conditions = dict(on=dict(responses=resp(n_on)), off=dict(responses=resp(n_off)))


def _point(n_on=10, n_off=20, params=PARAMS, params_off=PARAMS_OFF, complete=True, same=True):
    """An extended read's point record; `same` its own record of the comparison (True, False or None: not made)."""
    rec = dict(params=dict(params), params_off=dict(params_off), n_on=n_on, n_off=n_off, complete=complete,
               point_file='archive:inhadd1000/x_point.json')
    if same is not None:
        rec['same_as_apl16_read'] = dict(tag='t', params_equal=bool(same), counts_equal=True)
    return rec


def _twin_rows(names, drift=(), commits=None):
    """The reads tables' rows of the twins: equal unless (name, wiring) is in `drift` (the extended row's apl_factor
    as hal-1's table holds it against the twin's); `commits` (name, wiring) -> the extended row's commit."""
    rows = []
    for v in names:
        for w in S8:
            base = dict(thr_factor=3.1474150031613046, rate_on=0.0696810046189376, rate_off=0.1536157621247113, host='h')
            ap = 1.910024938560408 if (v, w) in drift else 1.9100249385604073
            rows.append(dict(base, tag=E.read_tag(E.Read(v, 'apl16', w)), apl_factor=1.9100249385604073,
                             pyolfsysm_commit='b1e89d7aaaaaaa'))
            rows.append(dict(base, tag=E.read_tag(E.Read(v, E.EXTENDED, w)), apl_factor=ap,
                             pyolfsysm_commit=(commits or {}).get((v, w), 'b1e89d7aaaaaaa')))
    return pd.DataFrame(rows)


def test_hold_twins_from_the_saved_runs(monkeypatch):
    """The second ruling: the extended read's record against its APL16 twin's saved run, equal exactly (parameters of
    both conditions and both response counts); the tables' rows and the reads' own records beside, deciding nothing."""
    monkeypatch.setattr(E, 'on_record', lambda n, p, w: None)
    g1, g0, g2 = 'BK_a1000_g1', 'BK_a1000_g0p36', 'BK_a1000_g2p4'
    points = {(v, w): _point() for v in (g1, g0, g2) for w in S8}
    runs = {(v, w): _Run() for v in (g1, g0, g2) for w in S8}
    points[(g1, 'P4')] = _point(params=dict(PARAMS, wAPLKC_scale=0.6141115099444867))     # its last place
    points[(g1, 'M2')] = _point(params=dict(PARAMS, extra=1.0))                           # a key in one only
    points[(g1, 'M3')] = _point(n_off=21)                                                 # a count off by one
    points[(g0, 'real')] = None                                                           # no record
    points[(g0, 'P1')] = _point(complete=False)
    runs[(g0, 'P2')] = None                                                               # no run
    runs[(g0, 'M1')] = _Run(params_off=None)
    points[(g2, 'P1')] = _point(same=None)
    points[(g2, 'P2')] = _point(same=False)
    reads = _twin_rows((g1, g0, g2), drift={(g1, 'P3')}, commits={(g2, 'P3'): 'cde8ac3bbbbbbb'})
    df, sm = E.hold_twins([g1, g0, g2], reads, point_of=lambda v, w: points[(v, w)],
                          run_of=lambda v, w: runs[(v, w)])
    assert sm['source'].startswith('the saved runs') and sm['n'] == 24 and sm['n_compared'] == 20
    # hal-1's drift in the table: the twin is equal in the saved runs, the rows differ beside
    assert f'{g1}_P3' in sm['tables_differing'] and f'{g1}_P3' not in sm['differing']
    assert sm['tables_differing'] == [f'{g1}_P3']
    assert sm['differing'] == [f'{g1}_P4', f'{g1}_M2', f'{g1}_M3']
    t = df.set_index(['variant', 'wiring'])
    assert t.loc[(g1, 'P4'), 'params_max_rel_diff'] > 0 and t.loc[(g1, 'P4'), 'n_params_differing'] == 1
    assert t.loc[(g1, 'M2'), 'n_params_differing'] == 1 and not t.loc[(g1, 'M2'), 'params_equal']
    assert not t.loc[(g1, 'M3'), 'counts_equal'] and t.loc[(g1, 'M3'), 'n_off_point'] == 21
    assert t.loc[(g1, 'M3'), 'n_off_run'] == 20
    assert sorted(sm['not_compared']) == sorted([f'{g0}_real', f'{g0}_P1', f'{g0}_P2', f'{g0}_M1'])
    # the reads' own records: True, not made, False (the last in recorded_differing)
    rec = {(r['variant'], r['wiring']): r for r in df.to_dict('records')}
    assert rec[(g2, 'real')]['recorded_same'] is True and rec[(g2, 'P1')]['recorded_same'] is None
    assert rec[(g2, 'P2')]['recorded_same'] is False and rec[(g2, 'P2')]['equal']
    assert sm['recorded_differing'] == [f'{g2}_P2'] and sm['n_not_recorded'] == 1
    assert sm['n_recorded_same'] == 20 - 1 - 1
    # cross_build from the rows' commits, as before
    assert t.loc[(g2, 'P3'), 'cross_build'] and sm['n_cross_build'] == 1 and sm['n_cross_build_equal'] == 1


def test_extended_point(folders):
    for where, w in (('arch', 'P3'), ('loc', 'P3'), ('loc', 'P4')):
        d = folders / where / E.EXTENDED / 'BK_a1000_g1' / 'B' / 'inhadd1000'
        d.mkdir(parents=True, exist_ok=True)
        (d / f'{w}_point.json').write_text(json.dumps(dict(where=where, complete=True)))
    a = E.extended_point('BK_a1000_g1', 'P3')
    assert a['where'] == 'arch' and a['point_file'] == 'archive:inhadd1000/P3_point.json'
    b = E.extended_point('BK_a1000_g1', 'P4')
    assert b['where'] == 'loc' and b['point_file'] == 'local:inhadd1000/P4_point.json'
    assert E.extended_point('BK_a1000_g1', 'M2') is None and E.extended_point('BK_a1000_g0p36', 'P3') is None


def _first_record(folders, monkeypatch):
    copy = folders / 'repo' / 'E174_rulings.json'
    copy.parent.mkdir(exist_ok=True)
    copy.write_text(json.dumps(_record()) + '\n')
    monkeypatch.setattr(E, 'RULINGS_COPY', copy)
    return copy


def _record_2(first, lock_sha='L', **k):
    return dict(dict(planner='a planner', lock_sha256=lock_sha, first_record_sha256=E._sha256_file(first),
                     points={'builds': 'r'}), **k)


def test_check_rulings_2(monkeypatch, folders):
    first = _first_record(folders, monkeypatch)
    lock = dict(sha256='L')
    E.check_rulings_2(_record_2(first), lock)
    with pytest.raises(PermissionError, match='another lock'):
        E.check_rulings_2(_record_2(first, 'M'), lock)
    with pytest.raises(PermissionError, match='another first record'):
        E.check_rulings_2(_record_2(first, first_record_sha256='x' * 64), lock)
    with pytest.raises(PermissionError, match='alone'):
        E.check_rulings_2(_record_2(first, points={'builds': 'r', 'holds': 'r'}), lock)
    with pytest.raises(PermissionError, match='planner'):
        E.check_rulings_2(_record_2(first, planner=''), lock)


def test_make_and_require_rulings_2(monkeypatch, folders):
    from kcq import stage_readings as R
    first = _first_record(folders, monkeypatch)
    copy = folders / 'repo' / 'E174_rulings_2.json'
    shared = folders / 'shared'
    (shared / 'notes').mkdir(parents=True)
    monkeypatch.setattr(E, 'RULINGS_2_COPY', copy)
    monkeypatch.setattr(E.H, 'shared_dir', lambda: shared)
    monkeypatch.setattr(E, 'require_lock', lambda: dict(sha256='L'))
    src = folders / 'src2.json'
    src.write_text(json.dumps(_record_2(first)))
    with pytest.raises(FileNotFoundError, match='E174_rulings_2.md'):
        E.make_rulings_2_record(src, log=lambda s: None)
    assert not copy.exists()
    (shared / E.RULINGS_2_NOTE).write_text('# E174: rulings (2)\n')
    E.make_rulings_2_record(src, log=lambda s: None)
    txt = copy.read_bytes()
    assert (E.out_dir() / E.RULINGS_2_NAME).read_bytes() == txt
    E.make_rulings_2_record(src, log=lambda s: None)
    assert copy.read_bytes() == txt
    src.write_text(json.dumps(_record_2(first, planner='another')))
    with pytest.raises(RuntimeError, match='exists and differs'):
        E.make_rulings_2_record(src, log=lambda s: None)
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError, match='not committed'):
        E.require_rulings_2(dict(sha256='L'))
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert E.require_rulings_2(dict(sha256='L'))['sha256'] == E._sha256_file(copy)
    (E.out_dir() / E.RULINGS_2_NAME).write_text('{}')
    with pytest.raises(PermissionError, match='differs'):
        E.require_rulings_2(dict(sha256='L'))
    copy.unlink()
    with pytest.raises(PermissionError, match='no second ruling'):
        E.require_rulings_2(dict(sha256='L'))


def test_part_score_refuses_without_rulings_2(monkeypatch, folders):
    """The first record's refusal comes first; with it in, the score refuses without the second record."""
    monkeypatch.setattr(E, 'require_lock', lambda: dict(sha256='L', part_a=dict(tags=[])))
    monkeypatch.setattr(E, 'RULINGS_COPY', folders / 'none' / 'E174_rulings.json')
    monkeypatch.setattr(E, 'RULINGS_2_COPY', folders / 'none' / 'E174_rulings_2.json')
    E._write_json(E.identity_path(), dict(passes=True, records={s: {} for s in E.IDENTITY_SETTINGS}))
    monkeypatch.setattr(E, 'missing_reads', lambda lock, root=None: {})
    with pytest.raises(PermissionError, match='no rulings'):
        E.part_score(log=lambda s: None)
    monkeypatch.setattr(E, 'require_rulings', lambda lock: dict(sha256='R', points={}))
    with pytest.raises(PermissionError, match='no second ruling'):
        E.part_score(log=lambda s: None)


def test_require_first_score_kept(folders):
    E.require_first_score_kept()                                    # no classes.json
    E._write_json(E.out_dir() / 'classes.json', dict(hold_twins=dict(n=24, differing=['x'])))
    with pytest.raises(PermissionError, match=E.FIRST_SCORE_DIR):
        E.require_first_score_kept()
    (E.out_dir() / E.FIRST_SCORE_DIR).mkdir()
    (E.out_dir() / E.FIRST_SCORE_DIR / 'classes.json').write_text('{}')
    E.require_first_score_kept()                                    # kept
    import shutil
    shutil.rmtree(E.out_dir() / E.FIRST_SCORE_DIR)
    E._write_json(E.out_dir() / 'classes.json', dict(hold_twins=dict(source='the saved runs', n=24)))
    E.require_first_score_kept()                                    # over a second score


def test_against_fitted():
    keys = list(F.HOLDS_PANELS)
    pv = {'A1': {k: {w: 1.0 for w in S8} for k in keys},
          'BK_a1000_g0p36': {keys[0]: {w: 1.06 for w in S8}, keys[1]: {w: 1.0 for w in S8}}}
    spreads = dict(stage=0.0201, **{s: 0.05 for s in STAGES}, **{'/'.join(k): 0.05 for k in keys})
    mega = _mega({'A1': 0.934, 'BK_a1000_g0p36': {w: dict(stage=0.90, kc_soma=1.0) for w in S8}})
    a = E.against_fitted(mega, pv, spreads, ['BK_a1000_g0p36', 'A1', 'BK_a1000_g6'], STAGES)
    assert set(a) == {'BK_a1000_g0p36'}
    x = a['BK_a1000_g0p36']
    assert x['megamat']['change'] == pytest.approx(-0.034)
    assert x['panel_worse'] == ['/'.join(keys[0])] and x['panels_missing'] == ['/'.join(k) for k in keys[2:]]
    # the somata 0.066 over the fitted model's (spread 0.05): worse; the claws under it
    assert x['stage_worse'] == ['kc_soma']


def test_near_ties():
    adds = {'BK_a1000_g1': dict(complete=True, change=-0.021, adds=False),
            'BK_a1000_g0p36': dict(complete=True, change=-0.03, adds=True),
            'BK_a1000_g1_r1p6': dict(complete=True, change=-0.03, adds=False),
            'F_a1000_g1': dict(complete=True, change=-0.019, adds=False)}
    gain = {'BK_a1000': dict(megamat_still=True, megamat_range_all_gains=0.031),
            'F_a1000': dict(megamat_still=True, megamat_range_all_gains=0.012),
            'F_a3141': dict(megamat_still=False, megamat_range_all_gains=0.05)}
    weak = {'BK_a1000_g0p36': dict(reference=False, cls=True, n_wirings=8, n_wirings_reach=5, near_bar=False),
            'BK_a1000_g2p4': dict(reference=False, cls=False, n_wirings=8, n_wirings_reach=8, near_bar=True),
            'BK_a1000_g1': dict(reference=True, cls=None, n_wirings=8, n_wirings_reach=0, near_bar=True),
            'F_a1000_g2p4': dict(reference=False, cls=None, near_bar=True)}

    def st(up, down=0):
        return dict(n_up=up, n_down=down, complete=True)
    apl = {'A1_r1p6': dict(setting='A1', complete=True, cls=True, cls_T=False,
                           stages=dict(kc_claw=st(6), kc_soma=st(1, 2))),
           'BK_a1000_g1_r2p9': dict(setting='BK_a1000_g1', complete=True, cls=False, cls_T=True,
                                    stages=dict(kc_claw=st(2, 5), kc_soma=st(7)))}
    t = E.near_ties(adds, gain, weak, apl)
    got = sorted((x['kind'], x['name'], x['reading']) for x in t)
    assert [g[:2] for g in got] == [('adds', 'BK_a1000_g1'), ('apl', 'A1_r1p6'), ('apl', 'A1_r1p6'),
                                    ('apl', 'BK_a1000_g1_r2p9'), ('gain', 'BK_a1000'), ('weak', 'BK_a1000_g0p36'),
                                    ('weak', 'BK_a1000_g2p4')]
    readings = {(k, n): r for k, n, r in got}
    assert readings[('weak', 'BK_a1000_g0p36')] == '0.015 or more on 5 of 8 wirings'
    assert readings[('apl', 'BK_a1000_g1_r2p9')] == 'kc_claw: 5 of 8 wirings with one sign'
    assert {r for k, n, r in got if n == 'A1_r1p6'} == {'kc_claw: 6 of 8 wirings with one sign',
                                                        "the class differs between the eight wirings and T's four"}


def test_family_low_needs_eight_wirings(monkeypatch):
    from experiments import E139_normalization_ladder as L
    t = pd.DataFrame([dict(step='identity', wiring=w, low_rate_on=0.015) for w in S8[:7]])
    monkeypatch.setattr(L, '_e102_low_conc_by_wiring', lambda: t)
    with pytest.raises(RuntimeError, match="M3"):
        E.family_low()
    monkeypatch.setattr(L, '_e102_low_conc_by_wiring', lambda: pd.concat(
        [t, pd.DataFrame([dict(step='identity', wiring='M3', low_rate_on=0.012)])]))
    assert len(E.family_low()) == 8


def _record(lock_sha='L', **k):
    return dict(dict(planner='a planner', lock_sha256=lock_sha, points={i: 'r' for i in E.JUDGMENT_IDS}), **k)


def test_check_rulings():
    lock = dict(sha256='L')
    E.check_rulings(_record(), lock)
    with pytest.raises(PermissionError, match='another lock'):
        E.check_rulings(_record('M'), lock)
    with pytest.raises(PermissionError, match="missing \\['builds'\\]"):
        E.check_rulings(_record(points={i: 'r' for i in E.JUDGMENT_IDS[:-1]}), lock)
    with pytest.raises(PermissionError, match="others \\['tenth'\\]"):
        E.check_rulings(_record(points=dict({i: 'r' for i in E.JUDGMENT_IDS}, tenth='r')), lock)
    with pytest.raises(PermissionError, match='planner'):
        E.check_rulings(_record(planner=''), lock)
    assert len(E.JUDGMENT_IDS) == 9 == len(E.SCORE_JUDGMENTS)


def test_make_and_require_rulings(monkeypatch, folders):
    from kcq import stage_readings as R
    copy = folders / 'repo' / 'E174_rulings.json'
    copy.parent.mkdir()
    shared = folders / 'shared'
    (shared / 'notes').mkdir(parents=True)
    monkeypatch.setattr(E, 'RULINGS_COPY', copy)
    monkeypatch.setattr(E.H, 'shared_dir', lambda: shared)
    monkeypatch.setattr(E, 'require_lock', lambda: dict(sha256='L'))
    src = folders / 'src.json'
    src.write_text(json.dumps(_record()))
    with pytest.raises(FileNotFoundError, match='E174_rulings.md'):
        E.make_rulings_record(src, log=lambda s: None)
    assert not copy.exists()
    (shared / E.RULINGS_NOTE).write_text('# E174: rulings\n')
    E.make_rulings_record(src, log=lambda s: None)
    txt = copy.read_bytes()
    assert (E.out_dir() / E.RULINGS_NAME).read_bytes() == txt and json.loads(txt)['points']['builds'] == 'r'
    E.make_rulings_record(src, log=lambda s: None)          # the same bytes again: no change
    assert copy.read_bytes() == txt
    src.write_text(json.dumps(_record(planner='another')))
    with pytest.raises(RuntimeError, match='exists and differs'):
        E.make_rulings_record(src, log=lambda s: None)
    assert copy.read_bytes() == txt
    # require_rulings: committed, the same bytes in results/, under the lock
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError, match='not committed'):
        E.require_rulings(dict(sha256='L'))
    monkeypatch.setattr(R, '_committed', lambda p: True)
    rec = E.require_rulings(dict(sha256='L'))
    assert rec['sha256'] == E._sha256_file(copy) and rec['planner'] == 'a planner'
    with pytest.raises(PermissionError, match='another lock'):
        E.require_rulings(dict(sha256='M'))
    (E.out_dir() / E.RULINGS_NAME).write_text('{}')
    with pytest.raises(PermissionError, match='differs'):
        E.require_rulings(dict(sha256='L'))
    copy.unlink()
    with pytest.raises(PermissionError, match='no rulings'):
        E.require_rulings(dict(sha256='L'))


def test_part_score_refuses_without_rulings(monkeypatch, folders):
    """The refusal for missing reads comes first; with every read in, the score refuses without the rulings record."""
    monkeypatch.setattr(E, 'require_lock', lambda: dict(sha256='L', part_a=dict(tags=['t_megamat_real'])))
    monkeypatch.setattr(E, 'RULINGS_COPY', folders / 'none' / 'E174_rulings.json')
    E._write_json(E.identity_path(), dict(passes=True, records={s: {} for s in E.IDENTITY_SETTINGS}))
    monkeypatch.setattr(E, 'on_record', lambda n, p, w: None)
    (E.out_dir() / 'named.json').write_text(json.dumps(dict(named=['BK_a1000_g1'])))
    (E.out_dir() / 'c_list.json').write_text(json.dumps(dict(settings=[])))
    with pytest.raises(E.ReadsMissing):
        E.part_score(log=lambda s: None)
    monkeypatch.setattr(E, 'missing_reads', lambda lock, root=None: {})
    with pytest.raises(PermissionError, match='no rulings'):
        E.part_score(log=lambda s: None)
    assert not (E.out_dir() / 'classes.json').exists()


def test_outcome_letters():
    cls = {'BK_a1000_g1': dict(cls='holds'), 'BK_a1000_g0p36': dict(cls='megamat only'),
           'F_a3141_g1': dict(cls='does not improve'), 'BK_a1000_g1_r1p6': dict(cls='holds')}
    none = dict()

    def adds(*vs):
        return {v: dict(adds=v in vs) for v in cls}
    o = E.outcome_letters(True, cls, adds(), none, none, none, none)
    assert o['letter'] == 'c' and o['beside'] == [] and o['text'] == E.OUTCOMES['c']
    assert E.outcome_letters(True, cls, adds('BK_a1000_g0p36'), none, none, none, none)['letter'] == 'b'
    assert E.outcome_letters(True, cls, adds('BK_a1000_g0p36', 'BK_a1000_g1'), none, none, none, none)['letter'] == 'a'
    assert E.outcome_letters(False, cls, adds('BK_a1000_g1'), none, none, none, none)['letter'] == 'z'
    # a ratio arm that adds is beside, not a cell: (c) still
    o = E.outcome_letters(True, cls, adds('BK_a1000_g1_r1p6'), none, none, none, none)
    assert o['letter'] == 'c' and o['ratio_arms_adding'] == ['BK_a1000_g1_r1p6']
    # a cell that adds with another class: no letter of (a) to (c), for a planner
    o = E.outcome_letters(True, cls, adds('F_a3141_g1'), none, none, none, none)
    assert o['letter'] is None and o['adds_other_class'] == ['F_a3141_g1'] and o['note']
    holds = {'F_a10000_g1': dict(failed=['F_a10000_g1_megamat_P3']), 'BK_a3141_g2p4': dict(failed=['t']),
             'F_a1000_g6_r2p9': dict(failed=['u']), 'BK_a1000_g1': dict(failed=[])}
    o = E.outcome_letters(True, cls, adds(), {'BK_a1000': dict(cls=True)}, {'BK_a1000_g0p36': dict(cls=True)},
                          {'A1_r1p6': dict(cls=True), 'A1_r2p9': dict(cls=False)}, holds)
    assert o['letter'] == 'c' and o['beside'] == ['d', 'e', 'f', 'g']
    assert o['beside_names'] == dict(d=['BK_a1000'], e=['BK_a1000_g0p36'], f=['A1_r1p6'],
                                     g=['F_a10000_g1', 'F_a1000_g6_r2p9'])
    assert o['holds_failed_elsewhere'] == ['BK_a3141_g2p4'] and set(o['beside_texts']) == {'d', 'e', 'f', 'g'}
    # the ruling's additions: a failed check or twin makes the letter wait; (z) still wins
    o = E.outcome_letters(True, cls, adds('BK_a1000_g1'), none, none, none, none, waits=['record_check'])
    assert o['letter'] is None and o['letter_waits'] == ['record_check'] and 'record_check' in o['note']
    o = E.outcome_letters(False, cls, adds('BK_a1000_g1'), none, none, none, none, waits=['hold_twins'])
    assert o['letter'] == 'z' and o['letter_waits'] == ['hold_twins']
    assert E.outcome_letters(True, cls, adds(), none, none, none, none)['letter_waits'] == []
    # an (a) with a held-out panel worse than the fitted model's: (a), at a cost
    against = {'BK_a1000_g1': dict(stage_worse=[], panel_worse=['validation2/validation2/on'])}
    o = E.outcome_letters(True, cls, adds('BK_a1000_g1', 'F_a3141_g1'), none, none, none, none, against=against)
    assert o['letter'] == 'a' and o['a_at_a_cost'] == ['BK_a1000_g1']
    assert o['adds_other_class_reasons'] == {'F_a3141_g1': 'does not improve'}


def test_holds_of(monkeypatch):
    ok = dict(rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2, at_bound_thr=False,
              at_bound_apl='False')
    reads = pd.DataFrame([dict(ok, tag='BK_a1000_g2p4_megamat_P3', variant='BK_a1000_g2p4'),
                          dict(ok, tag='BK_a1000_g2p4_extended_P3', variant='BK_a1000_g2p4', at_bound_apl='True'),
                          dict(ok, tag='BK_a1000_g2p4_apl16_P3', variant='BK_a1000_g2p4', rate_off=0.21),
                          dict(ok, tag='F_a10000_g6_megamat_P3', variant='F_a10000_g6')])
    monkeypatch.setattr(E, 'on_record', lambda n, p, w: (f'rec_{p}_{w}', []) if n == 'BK_a1000_g1' and w == 'P3'
                        and p in ('megamat', 'apl16') else None)
    monkeypatch.setattr(E, 'on_record_row', lambda n, p, w: dict(ok, tag=f'rec_{p}_{w}') if p == 'megamat' else None)
    h = E.holds_of('BK_a1000_g2p4', reads)
    assert h['failed'] == ['BK_a1000_g2p4_extended_P3', 'BK_a1000_g2p4_apl16_P3'] and h['n_rows'] == 3
    assert E.holds_of('F_a10000_g6', reads) == dict(failed=[], n_rows=1, no_row=[])
    assert E.holds_of('BK_a1000_g1', reads) == dict(failed=[], n_rows=1, no_row=['rec_apl16_P3'])


def test_score_labels(monkeypatch):
    monkeypatch.setattr(E, '_LABELS', {})
    monkeypatch.setattr(F, 'fitted_z', lambda arm: dict(aplpn=np.log(0.155), kckc=np.log(3.24), inhadd=3.48,
                                                        inhsc=np.log(1.09)))
    assert E.score_labels('BK_a3141_g2p4_r1p6') == dict(setting='BK_a3141_g2p4', calyx='BK', term=3141.0, gain=2.4,
                                                        ratio=1.6)
    f = E.score_labels('family')
    assert f['calyx'] == 'family' and f['term'] == pytest.approx(31.4088) and np.isnan(f['gain'])
    a = E.score_labels('A1_r2p9')
    assert a['setting'] == 'A1' and a['gain'] == pytest.approx(1.09) and a['ratio'] == 2.9
    assert E.score_names(['BK_a1000_g1', 'F_a1000_g1', 'BK_a1000_g2p4'])[24:] == [
        'BK_a1000_g1_r1p6', 'BK_a1000_g1_r2p9', 'F_a1000_g1_r1p6', 'F_a1000_g1_r2p9', 'BK_a1000_g2p4_r1p6',
        'BK_a1000_g2p4_r2p9', 'A1_r1p6', 'A1_r2p9']


def test_realism_rows():
    apl = pd.DataFrame([dict(variant='v', wiring='P3', rate_on=0.068, rate_off=0.15, rate_ratio=0.15 / 0.068,
                             rate_rho_on=0.5, rate_rho_off=0.4, opk_on_tv=0.1, opk_off_tv=0.1, realism_flag='',
                             max_count_on=60.0, max_count_off=90.0),
                        dict(variant='v', wiring='P4', rate_on=0.09, rate_off=0.30, rate_ratio=0.30 / 0.09,
                             rate_rho_on=0.3, rate_rho_off=0.4, opk_on_tv=0.2, opk_off_tv=0.3,
                             realism_flag='APL-on response rate 0.090', max_count_on=60.0, max_count_off=90.0)])
    r = E.realism_rows(apl).set_index('wiring')
    assert r.loc['P3', ['in_rate_on', 'in_ratio', 'in_rate_rho_on', 'in_opk_on', 'in_opk_off']].all()
    assert not r.loc['P3', 'flagged'] and r.loc['P4', 'flagged']
    assert not r.loc['P4', ['in_rate_on', 'in_ratio', 'in_rate_rho_on', 'in_opk_on', 'in_opk_off']].any()
    assert E.realism_rows(pd.DataFrame()).empty


def _synthetic_sets(allv, named):
    """E139's `score_sets` output for `allv`, made up: megamat values per wiring and half, the held-out panels and APL16
    rows for the named cells, the fitted model and the family, the spreads, the guard and aa's entry beside."""
    level = {'family': 1.049, 'A1': 0.934, 'F_a1000_g1': 0.956, 'F_a3141_g1': 0.978}
    for i, v in enumerate(allv):
        level.setdefault(v, 0.95 + 0.002 * i)
    level.update({'BK_a1000_g1': 0.905, 'BK_a1000_g0p36': 0.900, 'BK_a1000_g2p4': 0.902})
    mega = {v: {w: _vals(level[v]) for w in S8} for v in allv}
    mega_fit = {v: {w: _vals(level[v] - 0.01) for w in S8} for v in allv}
    mrows = []
    for v in allv:
        for half, m in (('held', mega), ('fit', mega_fit), ('all', mega)):
            for w in S8 + ('mean_S', 'mean_T', 'common'):
                mrows.append(dict(variant=v, half=half, wiring=w, **_vals(level[v])))
    heldout = ['family', 'A1'] + list(named)
    keys = list(F.SCORED_PANELS)
    prow = [dict(arm=v, input=inp, stage='kc_soma', panel=pan, condition=cond, wiring=w, error=1.0 + 0.01 * j)
            for v in heldout for j, (inp, pan, cond) in enumerate(keys) for w in S8 + ('mean', 'common')]
    # as E139's score_sets gives them: the APL16 input's megamat odors against the megamat flies (panel 'megamat'),
    # unlike the megamat input's somata
    prow += [dict(arm=v, input='apl16', stage='kc_soma', panel='megamat', condition='on', wiring=w, error=0.45)
             for v in heldout for w in S8 + ('mean', 'common')]
    panels = pd.DataFrame(prow)
    pv = {v: F.panel_values(panels, v) for v in allv}
    spreads = dict(stage=0.0201, downstream=0.0235, pn_dendrite=0.045, pn_bouton=0.015, kc_claw=0.017,
                   kc_soma=0.057, **{'/'.join(k): 0.05 for k in keys})
    apl = pd.DataFrame([dict(arm=v, variant=v, wiring=w, rate_on=0.068, rate_off=0.15, rate_ratio=2.2,
                             rate_rho_on=0.5, rate_rho_off=0.45, opk_on_tv=0.1, opk_off_tv=0.1,
                             realism_flag='APL-on response rate 0.090' if (v, w) == ('BK_a1000_g2p4', 'P3') else '',
                             max_count_on=50.0, max_count_off=80.0, raw_loss=0.08, cal_pattern=0.06,
                             price_z8_pattern=0.06)
                        for v in heldout for w in S8])
    realism = {v: {w: f for w, f in zip(g.wiring, g.realism_flag)} for v, g in apl.groupby('variant')}
    guard = dict(mega=mega, panels=pv, spreads=spreads)
    wo = {v: dict(with_mean=1.0, without_mean=0.8, share_mean=0.4) for v in allv}
    return dict(mrows=mrows, mega=mega, mega_fit=mega_fit, panels=panels, pv=pv, spreads=spreads, guard=guard,
                g_panels=panels.assign(views='all'), apl=apl, parts={}, apl16_runs={}, realism=realism,
                beside={'kc_soma_without_aa': wo}, e137=pd.DataFrame(), wo=pd.DataFrame([dict(arm='family', row='P3')]))


def _score_planted(monkeypatch, folders, fail_extended=None, twins='equal'):
    """part_score on made-up values (E139's score_sets, the readings beside, the holds and the rulings planted; the
    references agree with QUOTED); `fail_extended` a named cell whose extended read on P3 fails its hold (a factor at
    a bound, its twin equal); `twins` the saved runs' twins: 'equal', 'not_compared' (one record missing),
    'recorded_differing' (one read's own record says it differed) or 'drift' (one table row drifted, the saved runs
    equal). Returns the outcome, classes.json, the folder and what score_sets saw."""
    from experiments import E139_normalization_ladder as L
    from kcq import stage_readings as R
    named = ['BK_a1000_g1', 'BK_a1000_g0p36', 'BK_a1000_g2p4']
    root = E.out_dir()
    (root / 'named.json').write_text(json.dumps(dict(named=named)))
    (root / 'c_list.json').write_text(json.dumps(dict(settings=named)))
    E._write_json(E.identity_path(), dict(passes=True, records={s: {} for s in E.IDENTITY_SETTINGS}, time='t'))
    monkeypatch.setattr(E, 'on_record', lambda n, p, w: None)
    ok = dict(rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2, at_bound_thr=False,
              at_bound_apl=False, thr_factor=2.0, apl_factor=1.5, host='h')

    def commit(r):
        return 'cde8ac3bbbbbbb' if r.panel == E.EXTENDED and r.wiring in T else 'b1e89d7aaaaaaa'
    rows = [dict(ok, tag=E.read_tag(r), variant=r.variant, panel=r.panel, wiring=r.wiring, max_count_on=40.0,
                 max_count_off=70.0, pyolfsysm_commit=commit(r)) for part in ('B', 'C') for r in E.planned_reads(part)]
    if fail_extended:
        for r in rows:
            if r['tag'] == E.read_tag(E.Read(fail_extended, E.EXTENDED, 'P3')):
                r.update(at_bound_apl=True)
    rows += [dict(ok, tag=E.read_tag(r), variant=r.variant, panel=r.panel, wiring=r.wiring, max_count_on=40.0,
                  max_count_off=70.0, pyolfsysm_commit=commit(r)) for r in E.part_a_reads()]
    rows[-1].update(at_bound_apl=True)        # the last of part A: F/BK at 10,000 or x6 on a T wiring
    pd.DataFrame(rows).to_csv(root / 'reads_h_l.csv', index=False)
    monkeypatch.setattr(E, 'require_lock', lambda: dict(sha256='L', part_a=dict(tags=[E.read_tag(r)
                                                                                      for r in E.part_a_reads()]),
                                                        judgments=['j']))
    monkeypatch.setattr(E, 'require_rulings', lambda lock: dict(_record(lock['sha256']), sha256='R'))
    monkeypatch.setattr(E, 'require_rulings_2', lambda lock: dict(planner='p', points={'builds': 'r'}, sha256='R2'))
    odd = ('BK_a1000_g0p36', 'P3')
    monkeypatch.setattr(E, 'extended_point', lambda v, w: None if (twins == 'not_compared' and (v, w) == odd)
                        else _point(same=False if (twins == 'recorded_differing' and (v, w) == odd) else True))
    monkeypatch.setattr(E, 'load_apl16_run', lambda v, w: _Run())
    if twins == 'drift':
        for r in rows:
            if r['tag'] == E.read_tag(E.Read(*odd[:1], E.EXTENDED, odd[1])):
                r.update(apl_factor=1.5000000000000002)
        pd.DataFrame(rows).to_csv(root / 'reads_h_l.csv', index=False)
    monkeypatch.setattr(F, 'require_gate', lambda: dict(gate=dict(measure=dict(views=['strength']))))
    monkeypatch.setattr(F, 'out_dir', lambda: folders / 'e136')
    monkeypatch.setattr(F, '_commits', lambda: dict(queue_commit='q'))
    monkeypatch.setattr(F, 'yardsticks', lambda stages: {s: dict(half_to_half=x) for s, x in
                                                         zip(stages, (0.798, 0.817, 0.830, 0.970))})
    monkeypatch.setattr(F, 'fitted_z', lambda arm: dict(aplpn=np.log(0.155), kckc=np.log(3.24), inhadd=3.48,
                                                        inhsc=np.log(1.09)))
    monkeypatch.setattr(E, '_LABELS', {})
    monkeypatch.setattr(E, 'stages_read', lambda F_: STAGES)
    monkeypatch.setattr(R, 'require_lock', lambda: dict(sha256='e134'))
    seen = {}

    def score_sets(F_, allv, stages, label_of=None):
        seen['allv'] = list(allv)
        seen['labels'] = {v: label_of(v) for v in allv}
        return _synthetic_sets(allv, named)
    monkeypatch.setattr(L, 'score_sets', score_sets)
    monkeypatch.setattr(E, 'megamat_view_rows', lambda F_, v, stages, half: [
        dict(variant=v, half=half, stage=s, wiring=w, error=1.0, view_strength=1.0, view_breadth=0.3)
        for s in stages for w in S8 + ('mean', 'common')])
    low_sum = pd.DataFrame([dict(variant=v, source='E174:C', n_wirings=8, low_on=x, low_off=0.04,
                                 low_flies_on=0.05, low_flies_off=0.11)
                            for v, x in zip(named, (0.006, 0.016, 0.004))]
                           + [dict(variant='family', source='E102:B', n_wirings=8, low_on=0.0153, low_off=0.055)])
    low_w = pd.DataFrame([dict(table='low', stimulus='ma [kiwi-control/diag] @ -7', variant=v, wiring=w,
                               rate_on=x) for v, x in zip(named, (0.006, 0.016, 0.004)) for w in S8])

    def low_concentration(names):
        seen['low'] = list(names)
        return low_sum, low_w
    monkeypatch.setattr(E, 'low_concentration', low_concentration)
    monkeypatch.setattr(E, 'family_low', lambda: dict(zip(S8, FAMILY_LOW)))
    monkeypatch.setattr(E, 'coresponse_rows', lambda F_, names: pd.DataFrame(
        [dict(variant=v, reading='megamat/kc_soma', wiring=w, value=2.0, error=3.0, flies_max_error=1.5,
              flies_mean=1.9, one_fly_unit=0.17, rate=0.09, above_flies=True) for v in names for w in S8]))
    monkeypatch.setattr(E, 'mixture_rises', lambda F_, names: dict(
        rises=pd.DataFrame([dict(name='A1', wiring='P3', panel='kmix', reading='record', rate_0_over_m2=2.0)]),
        names=pd.DataFrame([dict(name='A1', panel='kmix', reading='record', median=2.1, label='inside')]),
        changes=pd.DataFrame([dict(name='A1', base='family', panel='kmix', reading='record', ratio=1.1)]),
        on_record=pd.DataFrame([dict(name='A1', difference=0.0)])))
    monkeypatch.setattr(E, 'max_count_rows', lambda F_, names, reads: pd.DataFrame(
        [dict(variant='A1', panel='megamat', wiring='P3', condition='on', max_count=60.0, source='run')]))
    out = E.part_score(log=lambda s: None)
    return out, json.loads((root / 'classes.json').read_text()), root, seen


FAMILY_LOW = (0.012, 0.013, 0.014, 0.0145, 0.0155, 0.016, 0.017, 0.018)   # median 0.015, the entry's


def test_part_score_end_to_end(monkeypatch, folders):
    """The score's flow on made-up values: classes.json with the classes, the outcome, the judgments and the rulings'
    records, the tables and writeup_values.csv, one row per key."""
    out, rec, root, seen = _score_planted(monkeypatch, folders)
    named = ['BK_a1000_g1', 'BK_a1000_g0p36', 'BK_a1000_g2p4']
    assert seen['allv'][0] == 'family' and seen['allv'][-1] == 'A1' and len(seen['allv']) == 24 + 10 + 2
    assert seen['labels']['BK_a1000_g2p4_r1p6']['ratio'] == 1.6 and seen['low'] == named
    assert rec['outcome'] == out and rec['score_judgments'] == list(E.SCORE_JUDGMENTS)
    assert rec['references']['fitted_T'] == pytest.approx(0.934) and rec['references']['family_T'] == pytest.approx(1.049)
    assert rec['references']['flies_half_to_half'] == pytest.approx(0.856, abs=5e-4)
    # the record's check passes on the planted references, the fitted model 'holds'
    assert rec['classes']['A1']['cls'] == 'holds' and rec['record_check']['passes'], rec['record_check']
    assert rec['rulings_sha256'] == 'R' and set(rec['rulings']) == set(E.JUDGMENT_IDS)
    # BK_a1000_g0p36 is 0.034 under the fitted model on T: it adds and is 'holds' -> (a); no stage or panel is worse
    # than the fitted model's
    assert rec['adds_to_fitted']['BK_a1000_g0p36']['adds'] and rec['classes']['BK_a1000_g0p36']['cls'] == 'holds'
    assert out['letter'] == 'a' and 'BK_a1000_g0p36' in out['adds_holds'] and out['letter_waits'] == []
    assert out['a_at_a_cost'] == [] and set(rec['against_fitted']) >= set(named)
    # BK_a1000_g2p4 leaves a realism band on P3 where the family does not: no class (E136's classify)
    assert rec['classes']['BK_a1000_g2p4']['cls'] == 'no class'
    assert out['adds_other_class_reasons'] == {'BK_a1000_g2p4': 'no class'}
    assert rec['realism']['flagged'] == [dict(variant='BK_a1000_g2p4', wiring='P3', flag='APL-on response rate 0.090')]
    # the low concentration: x0.36 reaches 0.016 within 0.020 of the cell at x1, which is under 0.015 (e); the gain
    # moves it (d)
    assert rec['recovers_weak']['BK_a1000_g0p36']['cls'] and 'e' in out['beside'] and 'd' in out['beside']
    assert rec['recovers_weak']['BK_a1000_g0p36']['n_wirings_reach'] == 8
    assert rec['does_not_see_gain']['BK_a1000']['readings_moved'] == [E.LOW_KEY]
    assert rec['spread_low_concentration'] == pytest.approx(np.std(FAMILY_LOW, ddof=1))
    assert rec['weak_not_read'] == [] and rec['on_record_without_row'] == {}
    # the twins: 24 compared, equal, 12 across the two builds
    tw = rec['hold_twins']
    assert (tw['n_compared'], tw['n_equal'], tw['n_cross_build'], tw['differing']) == (24, 24, 12, [])
    assert tw['source'].startswith('the saved runs') and tw['tables_differing'] == [] and tw['n_recorded_same'] == 24
    assert rec['rulings_2_sha256'] == 'R2' and rec['rulings_2'] == {'builds': 'r'}
    assert 'BK_a1000' in rec['megamat_along_gain'] and isinstance(rec['near_ties'], list)
    # the failed hold at the end of part A gives (g) and no class
    last = E.part_a_reads()[-1].variant
    assert out['beside_names']['g'] == [last] and rec['classes'][last]['cls'] == 'no class'
    assert rec['left_out_for_holds']['failed'] == {last: [E.read_tag(E.part_a_reads()[-1])]}
    for f in ('score_megamat.csv', 'score_megamat_views.csv', 'score_panels.csv', 'score_apl16.csv',
              'score_realism.csv', 'score_max_counts.csv', 'score_low_conc.csv', 'score_low_conc_wirings.csv',
              'score_coresponse.csv', 'score_mixture_rise_names.csv', 'score_without_aa.csv', 'score_hold_twins.csv',
              'provenance_score.json'):
        assert (root / f).exists(), f
    wv = pd.read_csv(root / 'writeup_values.csv')
    keys = ['arm', 'stage', 'panel', 'condition', 'half', 'statistic']
    assert list(wv.columns) == keys + ['value'] and not wv.duplicated(keys).any()

    def val(**k):
        x = wv
        for c, v in k.items():
            x = x[x[c] == v]
        assert len(x) == 1, k
        return float(x.value.iloc[0])
    assert val(arm='A1', stage='stage', half='held', statistic='error_mean_T') == pytest.approx(0.934)
    assert val(arm='flies', stage='stage', statistic='half_to_half') == pytest.approx(0.856, abs=5e-4)
    assert val(arm='BK_a1000_g0p36', stage='stage', statistic='change_vs_fitted_T') == pytest.approx(-0.034)
    assert val(arm='BK_a1000_g0p36', panel='extended', condition='on', statistic='low_rate_median') == 0.016
    assert val(arm='family', stage='kc_soma', panel='megamat', statistic='spread') == 0.057
    assert val(arm='BK_a1000_g1', stage='kc_soma', half='held', statistic='all_views_view_breadth_mean_T') == 0.3
    assert val(arm='A1', panel='kmix', statistic='rise_median_record') == 2.1
    # the APL16 input's megamat odors keep their own key, beside the megamat input's somata against all flies
    assert val(arm='family', stage='kc_soma', panel='apl16/megamat', statistic='error_P3') == 0.45
    assert val(arm='family', stage='kc_soma', panel='apl16/megamat', statistic='error_mean_T') == 0.45
    assert val(arm='family', stage='kc_soma', panel='megamat', half='all', statistic='error_P3') == \
        pytest.approx(1.049)
    assert val(arm='family', stage='kc_soma', panel='cmix', statistic='error_P3') == pytest.approx(1.01)
    assert val(arm='record', statistic='family_T_score') == pytest.approx(1.049)
    assert val(arm='record', statistic='record_check_passes') == 1.0
    assert val(arm='hold_twins', statistic='n_cross_build_equal') == 12
    assert val(arm='BK_a1000_g0p36', stage='stage', statistic='weak_change_T_vs_x1') == pytest.approx(-0.005)
    assert val(arm='BK_a1000_g0p36', stage='stage', statistic='against_fitted_change_T') == pytest.approx(-0.034)
    assert val(arm='BK_a1000_g2p4', stage='stage', statistic='along_gain_change_T_vs_BK_a1000_g1') == \
        pytest.approx(-0.003)
    assert val(arm='hold_twins', statistic='n_recorded_same') == 24
    assert val(arm='hold_twins', statistic='n_tables_differing') == 0
    prov = json.loads((root / 'provenance_score.json').read_text())
    assert prov['lock_sha256'] == 'L' and prov['e134_lock'] == 'e134' and prov['olfsysm_builds'] == {}
    assert prov['rulings_2_sha256'] == 'R2' and prov['first_score'] is None


@pytest.mark.parametrize('twins, waits', [('not_compared', ['hold_twins']), ('recorded_differing', ['hold_twins']),
                                          ('drift', [])])
def test_part_score_twin_waits(monkeypatch, folders, twins, waits):
    """The second ruling's waits: a twin not compared from the saved runs, or recorded as differing at its read,
    makes the letter wait; a drift in the tables' rows alone does not."""
    out, rec, root, seen = _score_planted(monkeypatch, folders, twins=twins)
    assert out['letter_waits'] == waits and (out['letter'] is None) == bool(waits)
    tw = rec['hold_twins']
    if twins == 'not_compared':
        assert 'BK_a1000_g0p36_P3' in tw['not_compared'] and tw['differing'] == []
    elif twins == 'recorded_differing':
        assert tw['recorded_differing'] == ['BK_a1000_g0p36_P3'] and tw['differing'] == []
    else:
        assert tw['tables_differing'] == ['BK_a1000_g0p36_P3'] and tw['differing'] == [] and out['letter'] == 'a'


def test_part_score_holds_leave_out(monkeypatch, folders):
    """A named cell whose extended read fails its hold enters none of the three other classes (nor as an arm's
    setting) and is no reference; its megamat still enters "adds to the fitted model"."""
    out, rec, root, seen = _score_planted(monkeypatch, folders, fail_extended='BK_a1000_g2p4')
    v = 'BK_a1000_g2p4'
    assert v in rec['left_out_for_holds']['failed']
    assert set(rec['left_out_for_holds']['arms_left_out']) == {f'{v}_r1p6', f'{v}_r2p9'}
    assert v not in rec['does_not_see_gain']['BK_a1000']['variants']
    assert v not in rec['recovers_weak'] and not any(a.startswith(v) for a in rec['reads_apl_strength'])
    assert v in rec['adds_to_fitted'] and rec['classes'][v]['cls'] == 'no class'
    assert rec['hold_twins']['differing'] == []
    # with x1's hold failing, x0.36 has no class and the reason
    out, rec, root, seen = _score_planted(monkeypatch, folders, fail_extended='BK_a1000_g1')
    w = rec['recovers_weak']['BK_a1000_g0p36']
    assert w['cls'] is None and w['reason'] == 'the hold of the cell at x1 fails'
