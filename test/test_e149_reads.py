"""Tests of experiments/E149_reads.py (E149's runner: the identity runs and the reads of the megamat fits' picks under
strength and sharing): the read list's order and counts (112; 60), a read's row against E136's `read_at` row on the same
planted model (every field of it, disco's READ_COLUMNS first, `is_held`), the held flags, a lane's resume and two lanes
sharing a step, claims (another lane's never taken), an unheld read kept, a failed read releasing its claim, the reads
dropping their simulators, the extended read through E139's `read_beside` in this experiment's folders, the identity on
planted values (history row, parameters, saved stages: exact, differing, pending), the reads waiting for the identity,
and the rows read by disco's readers. No model is built or run."""
import contextlib
import gc
import json
import types

import numpy as np
import pandas as pd
import pytest

from experiments import E136_stage_population_fit as F
from experiments import E139_normalization_ladder as E139
from experiments import E145_stage_fit_replication as E145
from experiments import E147_reads as E147R
from experiments import E149_reads as E
from experiments import E149_two_view_picks as M
from kcq import harness as H
from kcq import stage_readings as R

from test_e136_stage_population_fit import _fake_read_pipeline, _out_and_built

COMMITS = dict(queue_commit='q', queue_dirty=False, pyolfsysm_commit='p', pyolfsysm_dirty=False)
# the planted picks: the four L1 picks and F's L0 pick, at planted coordinates, in disco's names
PLANTED_PICKS = (('A1', 46, 'L1', (1, 2)), ('X', 21, 'L1', (1, 2)), ('F', 86, 'L1', (1, 2)), ('W', 24, 'L1', (1, 2)),
                 ('F', 116, 'L0', (2,)))


def _z(i):
    return dict(aplpn=float(np.log(0.2 + 0.1 * i)), kckc=float(np.log(2.0 + 0.3 * i)),
                inhadd=float(np.log((1300.0 + 200 * i) / 31.4088)), inhsc=0.1 * i)


def planted_picks():
    out = {}
    for i, (cell, ev, loss, steps) in enumerate(PLANTED_PICKS):
        c = E145.get_cell(cell)
        z = _z(i)
        p = M.Pick(name=M.pick_name(cell, ev), cell=cell, eval=ev, loss=loss, z=z, pn_kws=F.pn_norm_kws(z),
                   searched=tuple(c.searched_wirings()), read=tuple(c.read_wirings()), fit_half=c.fit_half,
                   read_half=c.read_half, steps=steps)
        out[p.name] = p
    return out


def planted_row(p, extra=None):
    """A fit history row of a planted pick: z, and on its searched wirings the held log factors, the parameters, the
    holds."""
    r = {f'z_{k}': v for k, v in p.z.items()}
    for j, w in enumerate(p.searched):
        r.update({f'x_thr_{w}': 0.1 * j, f'x_apl_{w}': -0.2 * j, f'fixed_thr_{w}': 40.0 + j,
                  f'wAPLKC_scale_{w}': 0.2 + 0.01 * j, f'hold_ok_{w}': True})
    r.update(extra or {})
    return pd.Series(r)


@pytest.fixture
def planted(monkeypatch, tmp_path):
    """disco's folders under tmp_path, the host 'hal', the picks and the lock planted, the commits and the provenance
    planted, E136's read pipeline planted (no simulation; `_fake_read_pipeline`), each build counted."""
    from experiments import E134_population_baseline as B
    for k in ('results', 'local', 'archive'):
        monkeypatch.setitem(M.DIRS, k, tmp_path / k)
    for mod in (E, E147R, B, F, E139):
        monkeypatch.setattr(mod, '_host', lambda: 'hal')
    ps = planted_picks()
    monkeypatch.setattr(M, 'picks', lambda lock=None: dict(ps))
    monkeypatch.setattr(M, 'require_lock', lambda *a, **k: {'planted': True})
    monkeypatch.setattr(M, 'eval_row', lambda p: planted_row(p))
    E._FIT_ROWS.clear()
    monkeypatch.setattr(E, 'commits', lambda: dict(COMMITS))
    got = _fake_read_pipeline(monkeypatch)
    builds = []
    bf = B.build_family

    def counted(w, panel, params, orn=None, extra_kws=None):
        builds.append((w, panel))
        return bf(w, panel, params, orn=orn, extra_kws=extra_kws)
    monkeypatch.setattr(B, 'build_family', counted)
    yield types.SimpleNamespace(tmp=tmp_path, res=tmp_path / 'results', picks=ps, got=got, builds=builds)
    E._FIT_ROWS.clear()


def _pt(step, pick, panel, wiring):
    return M.Point(step, pick, panel, wiring)


def _set_targets(monkeypatch, held=True):
    """E136's read targets planted at the planted run's own counts (held) or 1 % off them (not held)."""
    out, _ = _out_and_built()
    size = out['on']['responses'].size
    n_on, n_off = E.n_responses(out['on']['responses']), E.n_responses(out['off']['responses'])
    f = 1.0 if held else 1.05
    t_on, t_off = int(round(n_on * f)), int(round(n_off * f))
    monkeypatch.setattr(F, 'read_targets', lambda w, panel, n, lock: (t_off, t_on, t_off / size, t_on / size))
    return n_on, n_off


def test_read_list_order_and_counts(planted):
    lock = {}
    s1, s2 = E.planned(1, lock), E.planned(2, lock)
    l1 = [p for p in planted.picks.values() if p.loss == 'L1']
    assert len(s1) == 112 and len(s2) == 60
    assert [(pt.pick, pt.panel, pt.wiring) for pt in s1[:16]] == [(p.name, 'megamat', w) for p in l1 for w in p.read]
    assert [pt.panel for pt in s1[16::32]] == ['apl16', 'validation2', 'mixtures']
    assert {pt.panel for pt in s1[16:48]} == {'apl16'} and len({pt.wiring for pt in s1[16:24]}) == 8
    assert [pt.panel for pt in s2[:32]] == ['extended'] * 32 and {pt.pick for pt in s2[:32]} == {p.name for p in l1}
    f0 = planted.picks['Fe116']
    assert {pt.pick for pt in s2[32:]} == {'Fe116'} and [pt.wiring for pt in s2[32:36]] == list(f0.read)
    assert [pt.panel for pt in s2[32:36]] == ['megamat'] * 4 and len(s2[36:]) == 24
    assert len({pt.tag for pt in s1 + s2}) == 172
    assert E.planned(1, lock, reverse=True) == s1[::-1]
    assert E.default_identity_names(planted.picks) == list(planted.picks)


def test_read_row_is_read_at_row(planted, monkeypatch):
    """A read's row holds every field E136's `read_at` records for the same point on the same planted model, with the
    same values, disco's READ_COLUMNS first in their order, then this runner's fields; 'held' is disco's `is_held`; the
    run is where disco's `load_read` finds it, with the pick in its info; the provenance is written."""
    _set_targets(monkeypatch)
    p = planted.picks['Xe21']
    pt = _pt(1, p.name, 'megamat', p.read[0])
    row = E.read_one(pt, 'hal', {})
    ref = F.read_at(pt.tag, 'A1', dict(p.z), pt.wiring, pt.panel, pt.half, 'hal', planted.tmp / 'ref',
                    [planted.tmp / 'refrun'], extra=M.read_extra(pt, {}), label='E145')
    skip = {'seconds', 'time', *COMMITS}
    for k, v in ref.items():
        if k in skip:
            continue
        assert k in row, k
        if isinstance(v, float) and np.isnan(v):
            assert np.isnan(row[k]), k
        else:
            assert row[k] == v, (k, row[k], v)
    assert list(row)[:len(M.READ_COLUMNS)] == list(M.READ_COLUMNS)
    assert row['held'] == M.is_held(row) is True and row['held_exact'] and row['held_counts']
    assert row['half'] == 'held' and row['read_half'] == p.read_half and row['step'] == 1 and row['pick'] == 'Xe21'
    assert row['start_fixed_thr'] == pytest.approx(40.0 * np.exp(0.0)) and np.isnan(row['fit_fixed_thr'])
    assert row['fit_thr_factor'] == pytest.approx(np.exp(np.mean([0.0, 0.1, 0.2, 0.3])))
    tab = pd.read_csv(planted.res / 'reads_hal_hal.csv')
    assert list(tab.columns)[:len(M.READ_COLUMNS)] == list(M.READ_COLUMNS) and list(tab.tag) == [pt.tag]
    run = M.load_read(pt)
    assert run is not None and run.info['pick'] == 'Xe21' and run.info['eval'] == 21 and run.info['step'] == 1
    assert (M.archive_dir() / 'step1' / 'Xe21' / 'megamat' / p.read[0] / f'{pt.tag}_run.json').exists()
    prov = json.loads((planted.res / 'provenance_read_hal_hal.json').read_text())
    assert set(prov['points']) == {pt.tag}
    # a read on a searched wiring carries the fit's own threshold and APL scale on it
    pt2 = _pt(1, p.name, 'apl16', p.searched[1])
    row2 = E.read_one(pt2, 'hal', {})
    assert row2['fit_fixed_thr'] == 41.0 and row2['thr_vs_fit'] == pytest.approx(row2['fixed_thr'] / 41.0)
    assert row2['half'] is None and row2['read_half'] is None


def test_unheld_read_is_kept(planted, monkeypatch):
    _set_targets(monkeypatch, held=False)
    p = planted.picks['A1e46']
    pt = _pt(1, p.name, 'validation2', 'P4')
    row = E.read_one(pt, 'hal', {})
    assert not row['held'] and not row['held_exact'] and not M.is_held(row)
    assert list(M.reads_table().tag) == [pt.tag] and M.load_read(pt) is not None


def test_failed_read_releases_its_claim(planted, monkeypatch):
    _fake_read_pipeline(monkeypatch, fail=True)
    pt = _pt(1, 'We24', 'mixtures', 'P3')
    with pytest.raises(RuntimeError, match='planted failure'):
        E.read_one(pt, 'hal', {})
    assert not (planted.res / 'claims' / pt.tag).exists() and M.reads_table().empty


def test_lanes_share_a_step_and_resume(planted, monkeypatch):
    """Two lanes from either end, a read claimed by a third lane left to it, a resumed lane skipping what is done; no
    read built twice; each read's simulators collected before the next."""
    _set_targets(monkeypatch)
    monkeypatch.setattr(E, 'require_identity', lambda names: {})
    calls = {'gc': 0}
    real_collect = gc.collect

    def collect(*a):
        calls['gc'] += 1
        return real_collect(*a)
    monkeypatch.setattr(gc, 'collect', collect)
    s = E.part_reads(1, 'hal', max_reads=3)
    assert s['made_here'] == 3 and s['done_of_step'] == 3 and s['planned'] == 112
    s = E.part_reads(1, 'hal-2', reverse=True, max_reads=2)
    assert s['made_here'] == 2
    pts = E.planned(1, {})
    tags = [pt.tag for pt in pts]
    assert set(M.reads_table().tag) == set(tags[:3]) | set(tags[-2:])
    assert E.claim(tags[10], 'hal-3', planted.res)
    s = E.part_reads(1, 'hal')
    assert s['made_here'] == 112 - 5 - 1 and s['unheld_here'] == [] and s['done_of_step'] == 111
    assert tags[10] not in set(M.reads_table().tag)
    assert len(planted.builds) == 111 and len(M.reads_table()) == len(set(M.reads_table().tag)) == 111
    assert calls['gc'] >= 111
    # a resumed lane makes nothing new
    s = E.part_reads(1, 'hal')
    assert s['made_here'] == 0 and len(planted.builds) == 111


def test_claims(planted):
    assert E.claim('t', 'hal', planted.res)
    assert not E.claim('t', 'hal-2', planted.res, reclaim=True)           # another lane's claim stays its own
    assert E.claim('t', 'hal', planted.res, reclaim=True)
    assert E.own_claim('t', 'hal', planted.res) is True and E.own_claim('t', 'hal-2', planted.res) is False
    assert E.own_claim('u', 'hal', planted.res) is None
    assert E.lane_name() == 'hal' and E.lane_name('hal-2') == 'hal-2'
    with pytest.raises(ValueError):
        E.lane_name('viki')


def _beside_fakes(monkeypatch, planted):
    """E139's `read_beside` on planted model calls (E136's `hold_at` on the APL16 input, E102's extended block)."""
    from experiments import E98_apl_response_strength as E98
    from experiments import E102_antennal_lobe_normalization as E102
    got = {}
    r = pd.DataFrame(np.r_[np.ones(3), np.zeros(17)].reshape(10, 2), columns=['2h @ -3', 'paa @ -4'])
    s = r * 3.0
    p = dict(fixed_thr=30.0, wAPLKC_scale=1.0, wKCAPL_scale=6e-4, wAPLPN_scale=0.06, wPNAPL_scale=3e-3,
             wKCKC_scale=40.0)

    own = F.hold_at

    def hold_at(arm, z, wiring, panel, label='', lock=None):
        if '_extended_' not in label:                                  # the other reads' (planted) hold
            return own(arm, z, wiring, panel, label=label, lock=lock)
        got.setdefault('hold_at', []).append(dict(arm=arm, z=dict(z), wiring=wiring, panel=panel))
        hold = dict(params=dict(p), params_off=dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0), on=(r, s), off=(r, s),
                    thr_factor=1.1, apl_factor=0.9, n_on=3, n_off=3, at_bound_thr=False, at_bound_apl=False, n_sims=9)
        return dict(hold=hold, kws=F.pn_norm_kws(z), orn=None, breadth='B', claw_thr=None, targets=(3, 3, 0.15, 0.15),
                    p0=dict(p))
    monkeypatch.setattr(F, 'hold_at', hold_at)
    monkeypatch.setattr(E98, 'b1_input', lambda: (pd.DataFrame({'x': [1.0]}), pd.DataFrame()))

    def extended_block(rec, d, wiring, step, held, breadth, commits, prefix=None, **ext):
        got.setdefault('ext', []).append(dict(step=step, d=d))
        (d / 'b1_stimuli.csv').write_text('label\n')
        for c in ('on', 'acute_off'):
            (d / f'{wiring}_{c}_apl.csv').write_text('stimulus,win\n')
            pd.DataFrame({'a': [1.0, 7.0]}).to_parquet(d / f'{wiring}_{c}_spike_counts.parquet')
        pd.DataFrame([dict(wiring=wiring, cond=c, pn_inhadd=step, pn_inhsc=1.0) for c in ('on', 'acute_off')]).to_csv(
            d / f'{wiring}_runs.csv', index=False)
        rec.update(extended_matches_held=True, a0_identity_passes=True)
        return True
    monkeypatch.setattr(E102, 'extended_block', extended_block)
    return got


def test_extended_read(planted, monkeypatch):
    """A step-2 read on E98's extended input: E139's `read_beside` of A1 at the pick's z (held on the APL16 input), its
    runs in disco's `extended_dir` (local and the archive), E139's claim, row and provenance under results/.../extended/,
    this runner's row in the lane's table with disco's READ_COLUMNS first, the hold's counts and the held flags; done and
    another lane's claim skipped, also with --reclaim; this lane's own stale claim retaken with it."""
    from experiments import E102_antennal_lobe_normalization as E102
    got = _beside_fakes(monkeypatch, planted)
    p = planted.picks['A1e46']
    pt = _pt(2, p.name, 'extended', 'P3')
    row = E.read_extended(pt, 'hal', {})
    assert got['hold_at'][0] == dict(arm='A1', z=dict(p.z), wiring='P3', panel='apl16')
    d = M.extended_dir(p.name, 'local', {})
    assert got['ext'][0]['d'] == d and d.name == E102.step_tag(p.pn_kws['pn_inhadd'])
    assert (M.extended_dir(p.name, 'archive', {}) / 'P3_point.json').exists()
    assert list(row)[:len(M.READ_COLUMNS)] == list(M.READ_COLUMNS)
    assert row['step'] == 2 and row['e139_step'] == 'beside' and row['pick'] == p.name and row['panel'] == 'extended'
    assert row['n_on'] == 3 and row['held'] and row['held_exact'] and row['max_count_on'] == 3.0
    assert row['max_count_on_extended'] == 7.0 and row['same_as_apl16_read'] is None
    assert (planted.res / 'extended' / 'claims' / pt.tag / 'claim.json').exists()
    assert list(pd.read_csv(planted.res / 'extended' / 'reads_hal_hal.csv').tag) == [pt.tag]
    assert list(M.reads_table().tag) == [pt.tag]
    assert E.read_extended(pt, 'hal', {}, done={pt.tag}) is None
    pt2 = _pt(2, p.name, 'extended', 'P4')
    assert E.claim(pt2.tag, 'hal-2', planted.res / 'extended')
    assert E.read_extended(pt2, 'hal', {}, reclaim=True) is None and len(got['ext']) == 1
    pt3 = _pt(2, p.name, 'extended', 'M2')
    assert E.claim(pt3.tag, 'hal', planted.res / 'extended')
    assert E.read_extended(pt3, 'hal', {}) is None
    assert E.read_extended(pt3, 'hal', {}, reclaim=True)['wiring'] == 'M2'


def test_extended_hold_against_the_apl16_read(planted, monkeypatch):
    """The extended read's hold is checked against the pick's saved step-1 APL16 read on the same wiring."""
    _set_targets(monkeypatch)
    p = planted.picks['We24']
    E.read_one(_pt(1, p.name, 'apl16', 'P3'), 'hal', {})
    _beside_fakes(monkeypatch, planted)
    run = M.load_read(_pt(1, p.name, 'apl16', 'P3'))
    same = E.same_as_apl16_read(p.name, 'P3', dict(params=run.info['params'],
                                                   on=(None, run.conditions['on']['spike_counts']),
                                                   off=(None, run.conditions['off']['spike_counts'])))
    assert same == dict(tag=run.tag, params_equal=True, counts_equal=True)
    row = E.read_extended(_pt(2, p.name, 'extended', 'P3'), 'hal', {})
    assert row['same_as_apl16_read'] is False                          # the planted hold is not the planted read


# ---------------------------------------------------------------------------
# the identity

@pytest.fixture
def identity(planted, monkeypatch):
    """The identity's model planted: E136 as the fit context, the fit history's rows built from E136's own
    `params_for` on the planted start, the scores planted as the row's (`identity_scores`), the saved stages of each
    evaluation a planted run in a folder of its own."""
    from experiments import E134_population_baseline as B
    monkeypatch.setattr(E, 'fit_context', lambda cell: contextlib.nullcontext(F))
    stages = ('pn_dendrite', 'kc_soma')
    rows = {}
    out, built = _out_and_built()
    n_on, n_off = E.n_responses(out['on']['responses']), E.n_responses(out['off']['responses'])
    evals = planted.tmp / 'evals'
    for i, p in enumerate(planted.picks.values()):
        w = M.identity_wiring(p)
        base, base_off = F.start_params(w)
        ns = types.SimpleNamespace(searched=tuple(F.arm_searched('A1')), base={w: base}, base_off={w: base_off})
        r = planted_row(p)
        pp, poff, _ = F.ArmModel.params_for(ns, w, dict(p.z), r[f'x_thr_{w}'], r[f'x_apl_{w}'])
        extra = {f'{k}_{w}': v for k, v in pp.items()}
        extra.update({f'{k}_{w}': v for k, v in F.pn_norm_kws(p.z).items()})
        extra.update({f'{s}_error_{w}': 0.9 + 0.01 * i for s in stages})
        extra.update({f'stage_error_{w}': 0.95, f'stage_error_downstream_{w}': 0.93, f'rate_on_{w}': n_on / 1e3,
                      f'rate_off_{w}': n_off / 1e3})
        rows[p.name] = planted_row(p, extra)
        R.save_step3_run(M.eval_tag(p, w), out, built.meta, built.orn, dict(model='C2', wiring=w, panel='megamat',
                                                                           reading='fit', params=pp, params_off=poff),
                         [evals / p.cell])
    monkeypatch.setattr(M, 'eval_row', lambda p: rows[p.name])
    monkeypatch.setattr(M, 'eval_dirs', lambda cell: [evals / cell])
    shift = {}

    def scores(Fm, run, wiring):
        p = next(q for q in planted.picks.values() if q.name == run.info['pick'])
        r = rows[p.name]
        res = {c: float(r[c]) + shift.get(c, 0.0) for c in E.history_columns(stages, wiring)}
        return dict(res, _stages=list(stages))
    monkeypatch.setattr(E, 'identity_scores', scores)
    return types.SimpleNamespace(rows=rows, shift=shift, evals=evals, stages=stages, out=out, built=built)


def test_identity_exact(planted, identity, monkeypatch):
    """Every pick reproduces its planted fit history row and its saved stages exactly; recorded once, not run again;
    the reads then start."""
    monkeypatch.setattr(E, 'identity_picks', lambda: (dict(planted.picks), 'planted'))
    out = E.part_identity('hal')
    assert set(out) == {E.identity_tag(n, M.identity_wiring(p)) for n, p in planted.picks.items()}
    assert all(v['exact'] and v['stage'] == 'exact' for v in out.values())
    rec = E.identity_records()[E.identity_tag('Xe21', 'P3')]
    assert rec['checks']['params_exact'] and rec['checks']['pn_exact'] and rec['checks']['z_as_pick']
    assert rec['history']['max_abs_diff'] == 0.0 and rec['stage']['n_frames'] > 0
    assert set(rec['stage']['counts'].values()) == {0} and set(rec['stage']['frames'].values()) == {0}
    n = len(planted.builds)
    assert n == 5
    E.part_identity('hal')
    assert len(planted.builds) == n                                      # recorded exact: not run again
    E.require_identity(list(planted.picks))
    assert (M.identity_dir() / 'identity_hal_hal.json').exists()


def test_identity_history_differs(planted, identity, monkeypatch):
    monkeypatch.setattr(E, 'identity_picks', lambda: (dict(planted.picks), 'planted'))
    identity.shift['kc_soma_error_P3'] = 1e-6
    with pytest.raises(RuntimeError, match='identity fails'):
        E.part_identity('hal', ['Xe21'])
    rec = E.identity_records()[E.identity_tag('Xe21', 'P3')]
    assert not rec['exact'] and not rec['history']['exact']
    assert rec['history']['columns']['kc_soma_error_P3'][2] == pytest.approx(1e-6)
    with pytest.raises(RuntimeError, match='identity fails'):
        E.require_identity(['A1e46'])


def test_identity_stages_differ(planted, identity, monkeypatch):
    monkeypatch.setattr(E, 'identity_picks', lambda: (dict(planted.picks), 'planted'))
    p = planted.picks['We24']
    bad = {c: dict(v) for c, v in identity.out.items()}
    s = bad['on']['spike_counts'].copy()
    s.iloc[0, 0] += 1
    bad['on']['spike_counts'] = s
    R.save_step3_run(M.eval_tag(p, 'P3'), bad, identity.built.meta, identity.built.orn,
                     dict(model='C2', wiring='P3', panel='megamat', reading='fit'), [identity.evals / 'W'])
    with pytest.raises(RuntimeError, match='identity fails'):
        E.part_identity('hal', ['We24'])
    rec = E.identity_records()[E.identity_tag('We24', 'P3')]
    assert rec['stage']['status'] == 'differs' and rec['stage']['counts']['on/spike_counts'] == 1


def test_identity_pending_then_compared(planted, identity, monkeypatch):
    """No saved stages reachable: the history check is recorded and the stage check left pending, the reads of that
    pick wait; once the stages are reachable, the identity compares them from the run saved here, with no simulation."""
    import shutil
    monkeypatch.setattr(E, 'identity_picks', lambda: (dict(planted.picks), 'planted'))
    moved = planted.tmp / 'elsewhere'
    shutil.move(str(identity.evals / 'F'), str(moved))
    out = E.part_identity('hal', ['Fe86'])
    t = E.identity_tag('Fe86', 'real')
    assert out[t]['stage'] == 'pending' and out[t]['history_exact'] and not out[t]['exact']
    with pytest.raises(RuntimeError, match='no exact identity'):
        E.require_identity(['Fe86'])
    n = len(planted.builds)
    shutil.move(str(moved), str(identity.evals / 'F'))
    out = E.part_identity('hal', ['Fe86'])
    assert out[t]['stage'] == 'exact' and out[t]['exact'] and len(planted.builds) == n
    E.require_identity(['Fe86'])


def test_reads_wait_for_the_identity(planted, monkeypatch):
    with pytest.raises(RuntimeError, match='no exact identity'):
        E.part_reads(1, 'hal', max_reads=1)
    assert planted.builds == [] and M.reads_table().empty


def test_reads_wait_for_the_lock(planted, monkeypatch):
    def no_lock(*a, **k):
        raise PermissionError('no lock')
    monkeypatch.setattr(M, 'require_lock', no_lock)
    with pytest.raises(PermissionError):
        E.part_reads(1, 'hal')
    assert E.lock_or_none() is None


def test_rows_are_what_disco_reads(planted, monkeypatch):
    """disco's readers on the rows and runs this runner writes: every READ_COLUMNS column in every row (the halves None
    off megamat only), the tags parsed back to the points, each run found by `load_read`, `is_held` as recorded."""
    _set_targets(monkeypatch)
    monkeypatch.setattr(E, 'require_identity', lambda names: {})
    _beside_fakes(monkeypatch, planted)
    E.part_reads(1, 'hal', max_reads=5)
    E.part_reads(1, 'hal-2', reverse=True, max_reads=3)
    E.part_reads(2, 'hal', max_reads=2)
    E.part_reads(2, 'hal-2', reverse=True, max_reads=2)
    rows = M.reads_table()
    assert len(rows) == 12 and set(M.READ_COLUMNS) <= set(rows.columns)
    some = rows[list(M.READ_COLUMNS)].drop(columns=['half', 'read_half'])
    assert not some.isna().any().any()
    assert rows[rows.panel == 'megamat'].read_half.notna().all() and rows[rows.panel != 'megamat'].half.isna().all()
    for r in rows.to_dict('records'):
        pick, panel, wiring = M.parse_tag(r['tag'])
        assert (pick, panel, wiring) == (r['pick'], r['panel'], r['wiring'])
        assert M.is_held(r) == bool(r['held'])
        if panel != 'extended':
            assert M.load_read(_pt(int(r['step']), pick, panel, wiring)) is not None
    assert set(rows.step.astype(int)) == {1, 2} and (rows[rows.panel == 'extended'].step == 2).all()


def test_cli(monkeypatch):
    got = []
    monkeypatch.setattr(E, 'part_reads', lambda *a, **k: got.append(('reads',) + a))
    monkeypatch.setattr(E, 'part_identity', lambda *a, **k: got.append(('identity',) + a) or {})
    monkeypatch.setenv('OMP_NUM_THREADS', '1')
    monkeypatch.setenv('OMP_THREAD_LIMIT', '1')
    E.main(['--part', 'reads', '--step', '2', '--lane', 'hal-2', '--reverse', '--max-reads', '3'])
    E.main(['--part', 'identity', '--lane', 'hal', '--picks', 'Xe21', 'We24'])
    assert got[0] == ('reads', '2', 'hal-2', True, False, 3, True)
    assert got[1] == ('identity', 'hal', ['Xe21', 'We24'], None, False, False)
    with pytest.raises(SystemExit):
        E.main(['--part', 'reads'])
