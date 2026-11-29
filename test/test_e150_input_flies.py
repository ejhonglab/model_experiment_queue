"""Tests of E150's input flies of validation2 and the mixtures on planted ORN tables (no simulation)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E150_input_flies as I
from kcq import harness as H



@pytest.fixture(autouse=True)
def _private_e136_variants(monkeypatch):
    """E143's `setting_runs` registers E139's and E141's variants with E136 and leaves them there: keep them out of the
    tests that run after these in the same process (hal's E151 runner's tests register E141's arms themselves)."""
    from experiments import E136_stage_population_fit as E136m
    monkeypatch.setattr(E136m, 'VARIANT_LOADERS', dict(E136m.VARIANT_LOADERS))


def olfdb_stimulus(col):
    """The olfdb (panel, odor1) of a lab input column: the mixtures' 'kmix0' as 'kmix @ 0', 'kmix-1' as 'kmix @ -1'."""
    panel, odor = col if isinstance(col, tuple) else ('validation2', col)
    name, conc = odor.split(' @ ')
    olf = {'kiwi': 'kmix', 'control': 'cmix'}.get(panel, panel)
    if name[:4] in ('kmix', 'cmix'):
        return olf, f'{name[:4]} @ {float(name[4:]):g}'
    if panel == 'validation2' and name == '1-3ol':
        return olf, f'1-prop @ {conc}'
    return olf, odor


def planted_long(panel, n_flies=4, gains=None, noise=0.0, seed=0, extra=True):
    """A long table of `n_flies` flies, each the lab's input divided by a gain of its own (so that to-avg-max makes them
    one fly), with trial noise of relative size `noise`; a diagnostics row, and (mixtures) a
    binary mixture and pfo, which the flies' input leaves out (all three small, so that the lab input's stimuli set each
    fly's largest response)."""
    rng = np.random.default_rng(seed)
    lab = I.lab_input(panel)
    gains = gains if gains is not None else [1.0 + 0.5 * f for f in range(n_flies)]
    rows = []
    for f in range(n_flies):
        for col in lab.columns:
            olf, odor1 = olfdb_stimulus(col)
            for g in lab.index:
                for r in range(3):
                    v = float(lab.loc[g, col]) / 100.0 / gains[f] * (1.0 + noise * rng.standard_normal())
                    rows.append(dict(date=f'2024-01-0{f + 1}', fly_num=1, roi=str(g), panel=olf, odor1=odor1,
                                     odor2='solvent', repeat=r, value=v))
        if extra:
            rows.append(dict(date=f'2024-01-0{f + 1}', fly_num=1, roi=str(lab.index[0]), panel='diagnostics',
                             odor1='2h @ -6', odor2='solvent', repeat=0, value=0.01))
            if panel == 'mixtures':
                g0 = str(lab.index[0])
                rows += [dict(date=f'2024-01-0{f + 1}', fly_num=1, roi=g0, panel='kmix', odor1='ea @ -4.2',
                              odor2='eb @ -3.5', repeat=0, value=0.001),
                         dict(date=f'2024-01-0{f + 1}', fly_num=1, roi=g0, panel='kmix', odor1='pfo @ 0',
                              odor2='solvent', repeat=0, value=0.001)]
    return pd.DataFrame(rows)


@pytest.mark.parametrize('panel', I.PANELS)
def test_flies_with_one_gain_each_are_one_fly(panel):
    """Flies that differ by a gain alone are one fly after to-avg-max: the slope maps their mean onto the lab's input
    with R² 1, and every deviation is 0; the binary mixture and pfo are not read."""
    F = I.orn_flies(panel, planted_long(panel))
    assert F['odors'] == [H.odor_abbrev(c) for c in I.lab_input(panel).columns]
    assert F['slope_r2'] == pytest.approx(1.0, abs=1e-12)
    m = np.nanmean(F['x'], axis=3)
    np.testing.assert_allclose(np.nanmean(m, axis=0), I.lab_input(panel).T.to_numpy(dtype=float), atol=1e-9)
    np.testing.assert_allclose(I.deviations(panel, F=F), 0.0, atol=1e-9)


@pytest.mark.parametrize('panel', I.PANELS)
def test_deviations_sum_to_zero_and_the_zero_input_is_the_lab(panel):
    """With trial noise the deviations sum to 0 over the flies on every entry, their inputs' mean is the lab's input,
    a fly's input is the lab's input plus its deviation (r_g times trial mean minus mean), and 'zero' gives the lab's
    input exactly."""
    F = I.orn_flies(panel, planted_long(panel, noise=0.2, seed=1))
    lab = I.lab_input(panel)
    dev = I.deviations(panel, F=F)
    assert np.abs(dev.sum(axis=0)).max() < 1e-8
    ins = [I.input_fly(f, panel, F=F) for f in F['labels']]
    assert all(x.index.equals(lab.index) and x.columns.equals(lab.columns) for x in ins)
    np.testing.assert_allclose(np.mean([x.to_numpy(dtype=float) for x in ins], axis=0), lab.to_numpy(dtype=float),
                               atol=1e-9)
    m = np.nanmean(F['x'], axis=3)
    r = I.reliabilities(panel, F)
    np.testing.assert_allclose(ins[1].to_numpy(dtype=float) - lab.to_numpy(dtype=float),
                               (r[None, :] * (m[1] - np.nanmean(m, axis=0))).T, atol=1e-9)
    assert (I.input_fly('f0', panel, 'zero', F=F).to_numpy() == lab.to_numpy(dtype=float)).all()
    meas = I.deviations(panel, 'measured', F=F)
    np.testing.assert_allclose(meas[1], m[1] - np.nanmean(m, axis=0), atol=1e-9)


def test_an_unmeasured_glomerulus_keeps_the_lab_input():
    """A glomerulus one fly did not record is the lab's value in that fly's input."""
    panel = 'validation2'
    df = planted_long(panel, noise=0.2, seed=2)
    lab = I.lab_input(panel)
    g = str(lab.index[3])
    df = df[~((df.date == '2024-01-02') & (df.roi == g))]
    F = I.orn_flies(panel, df)
    x = I.input_fly('f1', panel, F=F)
    assert (x.loc[lab.index[3]].to_numpy(dtype=float) == lab.loc[lab.index[3]].to_numpy(dtype=float)).all()
    assert np.abs(I.deviations(panel, F=F).sum(axis=0)).max() < 1e-8


def test_a_missing_stimulus_is_refused():
    """A panel whose flies lack one of the lab input's stimuli is refused."""
    df = planted_long('mixtures')
    df = df[df.odor1 != 'kmix @ -2']
    with pytest.raises(RuntimeError, match='missing'):
        I.orn_flies('mixtures', df)


def test_megamat_and_apl16_pass_to_e147():
    """'megamat' and 'apl16' are E147's own: the lab input, the flies and the zero input pass through to it."""
    from experiments import E147_megamat_input_flies as M
    assert I.input_flies('megamat') == M.input_flies('megamat')
    assert I.lab_input('apl16').equals(M.lab_input('apl16'))
    with pytest.raises(ValueError):
        I.orn_flies('megamat')


# ---------------------------------------------------------------------------
# part B's score

from experiments import E147_megamat_input_flies as M
from experiments import E150_heldout_panels_calyx as D

ODORS = ['a', 'b', 'c', 'd']


def planted_side(offsets, key=('kc_soma', 'validation2', 'on'), prefix='m'):
    """A Side from {(wiring, fly): offset}: each model fly's strength part is 1 + offset on every odor against flies whose
    mean part is 1 with a one-fly unit of 0.5, so that its strength error is 2 |offset|."""
    from kcq import population_fit as P
    ref = P.FlyReference(parts={}, mean={'strength/rate': pd.Series(1.0, index=ODORS)},
                         one_fly={'strength/rate': 0.5}, flies=['x', 'y'], odors=ODORS)
    items = list(offsets.items())
    tags = [f'{prefix}_{f}_{w}' for (w, f), _ in items]
    rows = np.array([np.full(len(ODORS), 1.0 + d) for _, d in items])
    return M.Side(key, ref, tags, [w for (w, _), _ in items], [f for (_, f), _ in items], {'strength/rate': rows})


def test_part_b_readings_are_disco_panels():
    assert I.READINGS_B == {k: v for k, v in D.PANELS.items() if v[0] in D.PART_B_INPUTS}
    assert I.spread_key('kc_soma/validation2/on') == 'validation2/validation2/on'
    assert I.spread_key('kc_soma/cmix/on') == 'mixtures/cmix/on' and I.spread_key('kc_soma/kmix/on') == 'mixtures/kmix/on'
    assert I.readings_of('mixtures') == ['kc_soma/cmix/on', 'kc_soma/kmix/on']
    assert set(I.LAB_SETTING) == set(D.PART_B_SETTINGS)


def test_part_b_points_from_planted_rows():
    held = dict(rate_on=0.05, frac_on_target=0.05, rate_off=0.11, frac_off_target=0.11, at_bound_thr=False,
                at_bound_apl=False)
    rows = pd.DataFrame([dict(tag='family_validation2_f0_P3', **held),
                         dict(tag='A1_mixtures_f8_M1', **dict(held, rate_on=0.04)),
                         dict(tag='family_mixtures_zero_P3', **held),
                         dict(tag='K1000_validation2_f2_P4', **held),
                         dict(tag='family_megamat_f0_P3', **held)])
    p = I.part_b_points(rows).set_index('tag')
    assert list(p.index) == ['family_validation2_f0_P3', 'A1_mixtures_f8_M1', 'family_mixtures_zero_P3',
                             'K1000_validation2_f2_P4']
    assert list(p.step) == [6, 6, 5, 7] and list(p.held) == [True, False, True, True]
    assert list(p.identity) == [False, False, True, False]
    assert p.loc['A1_mixtures_f8_M1', 'group'] == 'A1/mixtures' and p.loc['A1_mixtures_f8_M1', 'fly'] == 'f8'
    assert I.part_b_points(pd.DataFrame()).empty


def test_population_record_on_planted_sides():
    """The model flies' mean view against the wirings' mean view at the lab's input, the terms and the classes, with the
    unheld rule and an identity's reason."""
    ws, fl = list(M.T_WIRINGS), ['f0', 'f1', 'f2']
    sd = planted_side({(w, f): 0.1 + 0.02 * i + 0.01 * j for i, w in enumerate(ws) for j, f in enumerate(fl)})
    lab = planted_side({(w, 'lab'): 0.1 + 0.02 * i + 0.01 for i, w in enumerate(ws)}, prefix='lab')
    rec, per = I.population_record('family/validation2', 'kc_soma/validation2/on', sd, lab, 0.05, 0.07, 0)
    assert rec['strength_population'] == pytest.approx(0.28) and rec['strength_lab_common'] == pytest.approx(0.28)
    assert rec['stand_in'] == 'a fair stand-in' and rec['role'] == 'held out'
    assert rec['strength_term_input_fly'] == pytest.approx(0.02)
    assert rec['strength_term_wiring'] == pytest.approx(0.04 * np.std(np.arange(4), ddof=1))
    assert rec['input_fly_term'] == 'small' and rec['strength_terms_complete']
    assert rec['strength_spread_wirings_lab'] == pytest.approx(0.04 * np.std(np.arange(4), ddof=1))
    assert rec['strength_spread_model_flies'] == pytest.approx(np.std(per.strength, ddof=1))
    assert rec['strength_against_others_mean'] == pytest.approx(M.against_others(sd)['view_strength'].mean())
    assert rec['model_flies'] == M.flies_class(rec['strength_against_others_mean'])
    assert len(per) == 12 and np.allclose(per.strength, 2 * (0.1 + 0.02 * np.repeat(np.arange(4), 3)
                                                              + 0.01 * np.tile(np.arange(3), 4)))
    far = planted_side({(w, 'lab'): 0.2 + 0.02 * i + 0.01 for i, w in enumerate(ws)}, prefix='lab')
    assert I.population_record('x', 'kc_soma/validation2/on', sd, far, 0.05, 0.07, 0)[0]['stand_in'] == 'moves it nearer'
    assert I.population_record('x', 'kc_soma/validation2/on', sd, lab, 0.05, 0.07, 1)[0]['stand_in'] == 'a fair stand-in'
    r2 = I.population_record('x', 'kc_soma/validation2/on', sd, lab, 0.05, 0.07, 2)[0]       # 2 of 14 unheld
    assert r2['no_class'] and r2['stand_in'] == r2['model_flies'] == r2['input_fly_term'] == 'no class'
    r3 = I.population_record('x', 'kc_soma/kmix/on', sd, lab, 0.05, 0.07, 0, reasons=['the identity run fails'])[0]
    assert r3['stand_in'] == 'no class' and r3['role'] == 'beside'
    assert I.population_record('x', 'kc_soma/cmix/on', sd, None, 0.05, 0.07, 0)[0]['stand_in'] == 'no class'


def test_paired_change_stands_and_turns():
    """A change paired by model fly: its mean and standard error (E147's), 'stands through the input flies' (the sign as
    scored, beyond twice the standard error) and the verdicts as scored and through the input flies."""
    ws, fl = list(M.T_WIRINGS), [f'f{j}' for j in range(6)]
    rng = np.random.default_rng(0)
    base = {(w, f): 0.2 + 0.01 * rng.standard_normal() for w in ws + ['real'] for f in fl}
    b = planted_side(base, prefix='b')
    scored = dict(complete=True, changes=[0.0, -0.01, -0.02, -0.01], change=-0.01, se=0.03, spread=0.038,
                  improves=False, worse_than_spread=False)
    # A1 lower by 0.02 everywhere (error change -0.04), a little noise: it stands and its 'improves' verdict turns
    a = planted_side({k: v - 0.02 + 0.0005 * rng.standard_normal() for k, v in base.items()}, prefix='a')
    r = I.paired_change(a, b, scored, M.T_WIRINGS)
    assert r['n'] == 24 and r['n_wirings'] == 4 and r['n_flies'] == 6                  # 'real' is not on T
    assert r['mean_change'] == pytest.approx(-0.04, abs=0.002)
    assert r['se'] == pytest.approx(max(r['se_over_input_flies'], r['se_over_wirings']))
    assert r['stands'] and r['through'] == dict(improves=True, worse_than_spread=False) and r['turns']
    # higher by 0.03 (error change +0.06): beyond the spread, against the sign as scored
    a2 = planted_side({k: v + 0.03 for k, v in base.items()}, prefix='a')
    r2 = I.paired_change(a2, b, scored, M.T_WIRINGS)
    assert not r2['stands'] and r2['through']['worse_than_spread'] and r2['turns']
    assert r2['n_model_flies_worse'] == 24
    # a change of -0.01 with wirings that differ by +-0.03: within twice its standard error, nothing turns
    a3 = planted_side({(w, f): v - 0.005 + (0.015 if w in ('P3', 'M2') else -0.015) for (w, f), v in base.items()},
                      prefix='a')
    r3 = I.paired_change(a3, b, scored, M.T_WIRINGS)
    assert r3['mean_change'] == pytest.approx(-0.01, abs=1e-12) and r3['se'] == pytest.approx(r3['se_over_wirings'])
    assert not r3['stands'] and r3['turns'] is False
    assert I.paired_change(a, b, scored, M.T_WIRINGS, no_class=True)['stands'] is None
    assert I.paired_change(a, b, None, M.T_WIRINGS)['turns'] is None


def test_scored_difference_and_verdicts():
    k = dict(complete=True, changes=[0.01, 0.02, 0.03, 0.04], change=0.025, spread=0.02)
    f = dict(complete=True, changes=[0.0, 0.0, 0.0, 0.0], change=0.0, spread=0.02)
    d = I.scored_difference(k, f)
    assert d['change'] == pytest.approx(0.025) and d['se'] == pytest.approx(max(0.01, np.std([1, 2, 3, 4], ddof=1) / 200))
    assert d['worse_than_spread'] and not d['improves']
    assert I.scored_difference(k, None) is None
    assert I.verdicts(-0.05, 0.02, 0.04) == dict(improves=True, worse_than_spread=False)
    assert I.verdicts(np.nan, 0.02, 0.04) == dict(improves=False, worse_than_spread=False)
    rec = dict(panels={'validation2/validation2/on': dict(complete=True, change=0.1)},
               panels_beside={'mixtures/kmix/on': dict(complete=True, change=0.2)})
    assert I.scored_comparison(rec, 'mixtures/kmix/on')['change'] == 0.2
    assert I.scored_comparison(rec, 'mixtures/cmix/on') is None and I.scored_comparison(None, 'x') is None


def planted_class_record(cls='megamat only'):
    """E147's planted class record: megamat improves, the stages within their spreads, worse at validation2's somata."""
    c = dict(n=4, complete=True, changes=[-0.05, -0.06, -0.04, -0.05], change=-0.05, se=0.01, spread=0.02,
             improves=True, worse_than_spread=False)
    ok = dict(n=4, complete=True, changes=[0.0, 0.01, -0.01, 0.0], change=0.0, se=0.01, spread=0.02, improves=False,
              worse_than_spread=False)
    bad = dict(ok, changes=[0.06, 0.07, 0.05, 0.06], change=0.06, worse_than_spread=True)
    return dict(arm='X', megamat=c, stages={s: ok for s in M.LOSS_STAGES}, panels={'validation2/validation2/on': bad},
                panels_beside={}, guard={}, control_fall=0.04, reasons=[], cls=cls, panel_missing=[])


def test_heldout_class_tables_and_the_classes_recomputed(tmp_path):
    """The class tables are read from the lock's files (E145's cells and E149's picks by their classify records); a
    record with no comparison at these readings and a table not saved are skipped and listed; a larger spread at
    validation2's somata turns 'megamat only' into 'holds'."""
    import json
    rec = planted_class_record()
    files = {}
    for name, obj in (('e136_classes', dict(classes={'X': rec, 'Y': dict(cls='no class', reasons=['stopped'])})),
                      ('e145_classes', dict(cells={'C': dict(cell='C', cls=rec)})),
                      ('e149_classes', dict(picks={'p': dict(cls=rec, cls_final='megamat only')}))):
        path = tmp_path / f'{name}.json'
        path.write_text(json.dumps(obj))
        files[name] = dict(path=str(path))
    files['e139_classes'] = dict(path=str(tmp_path / 'missing.json'))
    files['e141_classes'] = dict(path=str(tmp_path / 'missing.json'))
    tables, skipped = I.heldout_class_tables(dict(files=files))
    assert set(tables[I.E136]['classes']) == {'X'} and set(tables[I.E145]['classes']) == {'C'}
    assert set(tables[I.E149]['classes']) == {'p'}
    assert {(s['table'], s['arm']) for s in skipped} == {(I.E136, 'Y'), (I.E139, '*'), (I.E141, '*')}
    t = I.recomputed_classes({'validation2/validation2/on': 0.08}, {}, tables)
    assert (t.cls_as_scored == 'megamat only').all() and (t.cls_new == 'holds').all() and t.changed_by_spreads.all()
    same = I.recomputed_classes({'mixtures/cmix/on': 0.08}, {}, tables)
    assert not same.changed_by_spreads.any()


def test_outcomes_on_planted_classes():
    pops = pd.DataFrame([
        dict(population='family/validation2', reading='kc_soma/validation2/on', stand_in='moves it further',
             no_class=False, n_unheld=0),
        dict(population='family/mixtures', reading='kc_soma/cmix/on', stand_in='a fair stand-in', no_class=False,
             n_unheld=0),
        dict(population='family/mixtures', reading='kc_soma/kmix/on', stand_in='moves it nearer', no_class=False,
             n_unheld=0),
        dict(population='A1/mixtures', reading='kc_soma/cmix/on', stand_in='no class', no_class=True, n_unheld=5)])
    paired = {'A1': {'kc_soma/validation2/on': dict(turns=False), 'kc_soma/cmix/on': dict(turns=True),
                     'kc_soma/kmix/on': dict(turns=True)}}
    o = I.outcomes_b(pops, paired)
    assert o['g'] and o['g_readings'] == {'kc_soma/validation2/on': 'moves it further'}
    assert o['g_beside']['family/mixtures @ kc_soma/kmix/on'] == 'moves it nearer'
    assert o['h'] and o['h_readings'] == ['kc_soma/cmix/on'] and o['h_beside'] == {'kc_soma/kmix/on': True}
    assert o['no_class_for_holds'] == ['A1/mixtures']
    o2 = I.outcomes_b(pops.iloc[1:2], {'A1': {'kc_soma/validation2/on': dict(turns=None)}})
    assert o2['g'] is False and o2['h'] is None
    letters = I.outcome_letters(dict(o, i=False, i_what=[]))
    assert list(letters) == ['g', 'h'] and letters['h']['h_readings'] == ['kc_soma/cmix/on']
    assert I.outcome_letters(dict(o2, i=True, i_what=['step 5 on mixtures'])) == {'i': {'i_what': ['step 5 on mixtures']}}


def test_check_inputs_on_planted_rows(tmp_path, monkeypatch):
    """A read passes on the lock's hash of its input fly or the hash of `input_fly` where the lock has none, or by its
    saved input within E147's INPUT_ATOL; otherwise, or with another fly's variant, it is bad."""
    monkeypatch.setitem(D.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setitem(D.DIRS, 'archive', tmp_path / 'archive')
    frame = pd.DataFrame(np.arange(6.0).reshape(3, 2), index=['g1', 'g2', 'g3'], columns=['o1', 'o2'])
    monkeypatch.setattr(I, 'input_fly', lambda fly, inp, variant=I.DEVIATION, F=None: frame + int(fly[1:]))
    sha = {f: I.frame_sha256(frame + int(f[1:])) for f in ('f0', 'f1', 'f2', 'f3')}
    lock = dict(input_flies=dict(validation2=dict(inputs_sha256={'f0': sha['f0'], 'f2': sha['f2'], 'f3': sha['f3']})))
    rows = [dict(tag='family_validation2_f0_P3', input_sha256=sha['f0']),
            dict(tag='family_validation2_f1_P3', input_sha256=sha['f1']),
            dict(tag='family_validation2_f2_P3', input_sha256='other'),
            dict(tag='family_validation2_f3_P3', input_sha256='other'),
            dict(tag='family_validation2_f0_P4', input_sha256=sha['f0'], input_variant='zero')]
    pts = I.part_b_points(pd.DataFrame(rows))
    d = I.run_dirs_b(pts.iloc[2].to_dict())[0]
    (frame + 2 + 1e-13).to_parquet(d / 'family_validation2_f2_P3_orn.parquet')
    bad, info = I.check_inputs_b(pts, lock)
    assert sorted(bad) == ['family_validation2_f0_P4', 'family_validation2_f3_P3']
    assert info['n_bitwise'] == 2 and info['n_within_atol'] == 1 and 0 < info['max_abs_diff'] <= M.INPUT_ATOL


def test_score_with_no_reads_writes_nothing(tmp_path, monkeypatch):
    monkeypatch.setitem(D.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(D.DIRS, 'local', tmp_path / 'l')
    monkeypatch.setitem(D.DIRS, 'archive', tmp_path / 'a')
    res = I.score_part_b({}, rows=pd.DataFrame())
    assert res['n_reads'] == 0 and res['written'] is False and res['files'] == []
    res = I.score_part_b({}, rows=pd.DataFrame([dict(tag='family_validation2_f0_P3')]))       # no run saved
    assert res['n_reads'] == 0 and not list((tmp_path / 'r').glob('score_part_b*'))


def test_score_on_planted_reads(tmp_path, monkeypatch):
    """The score end to end on planted reads (the shared directory's saved runs, as E147's score test reads them):
    every model fly's read is its setting's saved run at the lab's input on its wiring, so each population is the lab's
    (a fair stand-in, no input-fly term), A1's paired change is E136's scored change with nothing turning, the identity
    runs pass, and the lab's input read here gives E136's numbers."""
    import json
    monkeypatch.setitem(D.DIRS, 'results', tmp_path / 'r')
    monkeypatch.setitem(D.DIRS, 'local', tmp_path / 'l')
    monkeypatch.setitem(D.DIRS, 'archive', tmp_path / 'a')
    cache = {}

    def load(r):
        key = (r['setting'], r['input'])
        if key not in cache:
            cache[key] = {w: v[2] for w, v in ((x[0], x) for x in I.lab_runs(r['setting'], r['input'], M.WIRINGS if
                                                                             r['setting'] == 'family' else M.T_WIRINGS)
                                                [0].values())}
        return cache[key][r['wiring']]

    monkeypatch.setattr(I, 'load_b', load)
    monkeypatch.setattr(I, 'available_b', lambda pts: pts)
    monkeypatch.setattr(I, 'check_inputs_b', lambda pts, lock: ([], {}))
    held = dict(rate_on=0.05, frac_on_target=0.05, rate_off=0.11, frac_off_target=0.11, at_bound_thr=False,
                at_bound_apl=False)
    rows = [dict(tag=D.point_tag('family', inp, D.IDENTITY_FLY, D.IDENTITY_WIRING)) for inp in D.PART_B_INPUTS]
    for inp in D.PART_B_INPUTS:
        for f in ('f0', 'f1'):
            rows += [dict(tag=D.point_tag('family', inp, f, w)) for w in M.WIRINGS]
            rows += [dict(tag=D.point_tag('A1', inp, f, w)) for w in M.T_WIRINGS]
    rows += [dict(tag=D.point_tag(s_, 'validation2', f, w)) for s_ in D.STEP7_SETTINGS for f in ('f0', 'f1')
             for w in M.T_WIRINGS]
    rows.append(dict(tag=D.point_tag('family', 'validation2', 'f2', 'P3')))            # unheld: left out and counted
    rows = pd.DataFrame([dict(r, **held) for r in rows])
    rows.loc[rows.tag == 'family_validation2_f2_P3', 'rate_on'] = 0.04
    planted = {}
    for t in rows.tag:
        st, inp, fly, _ = D.parse_tag(t)
        if fly != D.IDENTITY_FLY:
            planted.setdefault((st, inp), set()).add(t)
    monkeypatch.setattr(I, 'planned_tags', lambda st, inp: set(planted.get((st, inp), set())))
    res = I.score_part_b({'sha256': 'planted'}, rows=rows)
    assert res['written'] and res['n_reads'] == 2 + 2 * 2 * 12 + 16 + 1 and res['n_identity'] == 2
    assert res['n_unheld']['family/validation2'] == 1
    assert all(v['passed'] for v in res['identity_step5'].values())
    assert res['reading_identity']['ok']
    pop = pd.read_csv(tmp_path / 'r' / 'score_part_b_populations.csv').set_index(['population', 'reading'])
    fam = pop.loc['family/validation2']
    assert np.allclose(pop.strength_population, pop.strength_lab_common, atol=1e-12)
    assert (fam.stand_in == 'a fair stand-in').all() and np.allclose(fam.strength_term_input_fly, 0.0, atol=1e-12)
    e136 = json.loads((M.H.results_dir(I.E136) / 'measure_strength' / 'classes.json').read_text())
    for reading in I.READINGS_B:
        k = I.spread_key(reading)
        fp = pop.loc[('family/' + I.READINGS_B[reading][0], reading)]
        assert fp.spread_as_scored == pytest.approx(e136['spreads'][k])
        assert fp.strength_spread_wirings_lab == pytest.approx(e136['spreads'][k])
        a1 = res['paired']['A1'][reading]
        sc = I.scored_comparison(e136['classes']['A1'], k)
        assert a1['mean_change'] == pytest.approx(sc['change'], abs=1e-12)
        assert a1['se_over_input_flies'] == pytest.approx(0.0, abs=1e-12) and a1['turns'] is False
    e139 = json.loads((M.H.results_dir(I.E139) / 'classes.json').read_text())['classes']
    kf = res['paired']['K_minus_F']['kc_soma/validation2/on']
    sc = I.scored_difference(I.scored_comparison(e139['K_inhadd1000'], 'validation2/validation2/on'),
                             I.scored_comparison(e139['F_inhadd1000'], 'validation2/validation2/on'))
    assert kf['n'] == 8 and kf['mean_change'] == pytest.approx(sc['change'], abs=1e-12)
    assert kf['scored_change'] == pytest.approx(sc['change']) and kf['turns'] is False
    assert list(res['paired']['K_minus_F']) == ['kc_soma/validation2/on']
    v2 = pop.loc[('family/validation2', 'kc_soma/validation2/on')]
    assert v2.n_unheld == 1 and v2.n_model_flies == 16 and v2.stand_in == 'a fair stand-in'
    assert pop.loc[('family/validation2 (T)', 'kc_soma/validation2/on'), 'n_unheld'] == 1
    o = res['outcomes_read']
    assert o['g'] is False and o['h'] is False and o['i'] is False and res['outcomes'] == {}
    assert set(res['spreads_model_flies']['strength']) == {I.spread_key(k) for k in I.READINGS_B}
    rc = pd.read_csv(tmp_path / 'r' / 'score_part_b_classes_recomputed.csv')
    assert (rc.cls_as_scored == rc.cls_scored).all() and set(rc.table) >= {I.E136, I.E139, I.E145, I.E149}
    re = pd.read_csv(tmp_path / 'r' / 'score_part_b_realism.csv')
    reads = re[re.kind == 'read']
    assert len(reads) == 65 and np.allclose(reads[reads.held.astype(bool)].thr_vs_own.astype(float), 1.0)
    assert np.allclose(reads[reads.held.astype(bool)].max_count_on.astype(float) > 0, True)
    assert (tmp_path / 'r' / 'score_part_b_tables.md').exists() and json.dumps(res)
    assert (pop.n_missing == 0).all()
    # a planned read with no row: that population (and its T subset if the read is on T) gets no class
    planted[('family', 'validation2')].add(D.point_tag('family', 'validation2', 'f3', 'P4'))
    I.score_part_b({'sha256': 'planted'}, rows=rows)
    pop = pd.read_csv(tmp_path / 'r' / 'score_part_b_populations.csv').set_index(['population', 'reading'])
    v2 = pop.loc[('family/validation2', 'kc_soma/validation2/on')]
    assert v2.n_missing == 1 and v2.stand_in == 'no class' and 'missing' in v2.no_class_reasons
    assert pop.loc[('family/validation2 (T)', 'kc_soma/validation2/on'), 'stand_in'] == 'no class'
    assert pop.loc[('family/mixtures', 'kc_soma/cmix/on'), 'stand_in'] == 'a fair stand-in'


def test_saved_inputs_are_read_and_checked(tmp_path, monkeypatch):
    """`save_inputs` writes each input fly, the lab's input and the zero input as parquet with a manifest; `input_fly`
    then returns the saved frame (the same bytes as the computed one); a frame whose sha256 differs from the manifest's
    is refused; and 'measured' is still built from the data."""
    panel = 'validation2'
    F = I.orn_flies(panel, planted_long(panel, noise=0.2, seed=4))
    monkeypatch.setattr(I, 'orn_flies', lambda p, df=None: F)
    monkeypatch.setitem(I.DIRS, 'inputs', tmp_path / 'input_flies')
    monkeypatch.setattr(I, 'LOCK_COPY', tmp_path / 'no_lock.json')
    I._MANIFESTS.clear()
    res = I.save_inputs([panel], check_lock=False)
    d = tmp_path / 'input_flies' / panel
    assert res[panel]['n_flies'] == len(F['labels']) and (d / 'manifest.json').exists()
    assert sorted(p.name for p in d.glob('*.parquet')) == sorted([f'{f}.parquet' for f in F['labels']] +
                                                                  ['lab.parquet', 'zero.parquet'])
    for f in F['labels']:
        a, b = I.input_fly(f, panel), I.computed_input_fly(f, panel)
        assert I.frame_sha256(a) == I.frame_sha256(b)
    assert I.save_inputs([panel], check_lock=False)[panel]['files'] == len(F['labels']) + 2
    x = I.computed_input_fly('f2', panel)
    x.iloc[0, 0] += 1e-12
    x.to_parquet(d / 'f2.parquet')
    I._MANIFESTS.clear()
    with pytest.raises(RuntimeError, match='sha256'):
        I.input_fly('f2', panel)
    m = I.input_fly('f2', panel, 'measured')
    assert I.frame_sha256(m) == I.frame_sha256(I.computed_input_fly('f2', panel, 'measured'))
    with pytest.raises(FileExistsError):
        I.save_inputs([panel], check_lock=False)
