"""Tests of experiments/E183_glomerulus_apl_screen.py (E183, the per-glomerulus gains to and from APL screened at fixed
profiles), on planted wirings, weights and profiles: the profile files, the five sites' factors (1 exactly at every score
0), the doses (the 90th over 10th percentile at 4 and 16; a set's members at the dose), the sign, a combination of two
parts, the waves' arms and order, the lock's rewrite and the classes. No model is run."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E183_glomerulus_apl_screen as M


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch, tmp_path):
    """No test here runs the model (the simulator builders raise); the results folder is a temporary one."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as PM

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (E83, 'wiring_parts'), (B, 'build_family'),
                      (PM, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')


# ---------------------------------------------------------------------------
# a planted wiring: 6 KCs, 12 claws, glomeruli A to D with 2, 2, 1, 1 boutons

GLOMS = ['A', 'A', 'B', 'B', 'C', 'D']
CLAW_BOUTON = [0, 2, 4, 1, 3, 5, 0, 2, 2, 3, 4, 5]
CLAW_KC = [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6]


def _wiring():
    cols = pd.MultiIndex.from_arrays([GLOMS, list(range(10, 16)), list(range(6))],
                                     names=['glomerulus', 'pn_id', 'bouton_id'])
    idx = pd.MultiIndex.from_arrays([CLAW_KC, list(range(12)), ['g'] * 12], names=['kc_id', 'claw_id', 'kc_type'])
    a = np.zeros((12, 6))
    a[np.arange(12), CLAW_BOUTON] = 1.0
    W = pd.DataFrame(a, index=idx, columns=cols)
    rng = np.random.default_rng(0)
    bw = {'wAPLKC_unscaled': pd.Series(rng.uniform(0.5, 2, 12), index=idx),
          'wKCAPL_unscaled': pd.Series(rng.uniform(0.5, 2, 12), index=idx),
          'wAPLPN_unscaled': pd.Series(rng.uniform(0.5, 2, 6), index=cols),
          'wPNAPL_unscaled': pd.Series(rng.uniform(0.5, 2, 6), index=cols)}
    return W, bw


def _claw_gloms():
    return np.array([GLOMS[b] for b in CLAW_BOUTON])


# ---------------------------------------------------------------------------
# profiles

def test_profile_file_and_site_column(tmp_path):
    p = tmp_path / 'C.csv'
    pd.DataFrame({'glomerulus': ['A', 'B', 'A'], 'score': [1.0, -0.5, 2.0],
                  'site': ['aplkc', 'any', 'aplbouton']}).to_csv(p, index=False)
    s = M.load_profile('C', 'aplkc', root=tmp_path)
    assert s.to_dict() == {'A': 1.0, 'B': -0.5}
    assert M.load_profile('C', 'aplbouton', root=tmp_path).to_dict() == {'B': -0.5, 'A': 2.0}
    with pytest.raises(ValueError):
        M.load_profile('C', None, root=tmp_path)            # A twice over every site
    pd.DataFrame({'glomerulus': ['A'], 'score': [1.0], 'site': ['nowhere']}).to_csv(p, index=False)
    with pytest.raises(ValueError):
        M.load_profile('C', 'aplkc', root=tmp_path)
    pd.DataFrame({'glomerulus': ['A', 'B'], 'score': [1.0, 0.0]}).to_csv(tmp_path / 'G.csv', index=False)
    assert M.load_profile('G', 'kcapl', root=tmp_path).to_dict() == {'A': 1.0, 'B': 0.0}


def test_write_profile_refuses_other_scores(tmp_path):
    M.write_profile('E', {'B': 1.0, 'A': 1.0}, root=tmp_path, note='a note')
    assert M.load_profile('E', root=tmp_path).to_dict() == {'A': 1.0, 'B': 1.0}
    assert (tmp_path / 'E.md').read_text().strip() == 'a note'
    M.write_profile('E', {'A': 1.0, 'B': 1.0}, root=tmp_path)          # the same: kept
    with pytest.raises(RuntimeError):
        M.write_profile('E', {'A': 1.0, 'C': 1.0}, root=tmp_path)


# ---------------------------------------------------------------------------
# the factors

@pytest.mark.parametrize('site', list(M.SITES))
def test_zero_scores_give_exactly_one(site):
    W, bw = _wiring()
    cell = M.SITES[site][0]
    f = M.site_factor(site, {}, W, bw[cell])
    assert (f.to_numpy() == 1.0).all() and f.index.equals(bw[cell].index)
    zw = M.zero_weights(bw, W)
    assert all(np.array_equal(zw[c].to_numpy(), bw[c].to_numpy()) for c in M.CELLS)


def test_set_doses_at_claws_boutons_and_kcs():
    W, bw = _wiring()
    E = {'A': 1.0, 'C': 1.0}
    sc, rec = M.part_scores(M.Part('E', 'aplclaw', 'x2'), E, W, bw['wAPLKC_unscaled'])
    assert sc['A'] == pytest.approx(np.log(2)) and rec['applied_multiplier'] == pytest.approx(np.log(2))
    f = M.site_factor('aplclaw', sc, W, bw['wAPLKC_unscaled']).to_numpy()
    member = np.isin(_claw_gloms(), ['A', 'C'])
    assert f.mean() == pytest.approx(1.0)
    assert np.allclose(f[member] / f[~member].mean(), 2.0) and np.allclose(f[~member], f[~member][0])
    # APL->bouton and bouton->APL: each bouton of the set at x4
    sc4, _ = M.part_scores(M.Part('E', 'aplbouton', 'x4'), E, W, bw['wAPLPN_unscaled'])
    for site in ('aplbouton', 'boutonapl'):
        fb = M.site_factor(site, sc4, W, bw[M.SITES[site][0]]).to_numpy()
        mb = np.isin(GLOMS, ['A', 'C'])
        assert np.allclose(fb[mb] / fb[~mb][0], 4.0) and fb.mean() == pytest.approx(1.0)
    # the KC forms: the dose to the power of the KC's claws from the set
    for site in ('aplkc', 'kcapl'):
        fk = M.site_factor(site, sc, W, bw[M.SITES[site][0]])
        per_kc = fk.groupby(level='kc_id').first()
        n_set = pd.Series(member.astype(int), index=CLAW_KC).groupby(level=0).sum()
        ratio = per_kc / per_kc[n_set == 0].iloc[0]
        assert np.allclose(ratio.to_numpy(), 2.0 ** n_set.reindex(ratio.index).to_numpy())
    with pytest.raises(ValueError):
        M.part_scores(M.Part('E', 'aplclaw', 'x2'), {'A': 0.5}, W, bw['wAPLKC_unscaled'])


@pytest.mark.parametrize('site', list(M.SITES))
@pytest.mark.parametrize('dose,ratio', [('d1', 4.0), ('d2', 16.0)])
def test_ratio_doses(site, dose, ratio):
    W, bw = _wiring()
    prof = {'A': 0.7, 'B': -0.3, 'C': 0.2, 'D': -1.1}
    w = bw[M.SITES[site][0]]
    sc, rec = M.part_scores(M.Part('C', site, dose), prof, W, w)
    f = M.site_factor(site, sc, W, w)
    unit = M.SITES[site][2]
    x = f.groupby(level='kc_id', sort=False).first().to_numpy() if unit == 'kc' else f.to_numpy()
    q10, q90 = np.quantile(x, M.QUANTILES, method=M.QUANTILE_METHOD)
    assert q90 / q10 == pytest.approx(ratio, rel=1e-9)
    assert f.mean() == pytest.approx(1.0)
    # reversed: the same multiplier with the sign, the log factor negated up to a constant
    scr, recr = M.part_scores(M.Part('C', site, dose, -1), prof, W, w)
    assert recr['applied_multiplier'] == pytest.approx(-rec['applied_multiplier'])
    fr = M.site_factor(site, scr, W, w)
    s = np.log(f.to_numpy()) + np.log(fr.to_numpy())
    assert np.allclose(s, s[0])


def test_a_flat_profile_cannot_be_dosed():
    W, bw = _wiring()
    with pytest.raises(M.DoseError):
        M.dose_scale('aplbouton', {'Z': 1.0}, W, bw['wAPLPN_unscaled'], 4.0)


def test_arm_weights_touch_only_their_cell_and_combine():
    W, bw = _wiring()
    profs = {'C': pd.Series({'A': 0.7, 'B': -0.3, 'C': 0.2, 'D': -1.1}),
             'B': pd.Series({'A': 0.4, 'D': -0.2}), 'E': pd.Series({'A': 1.0, 'C': 1.0})}
    w, rec = M.arm_weights(M.ARMS['F-C-aplbouton-d1'], bw, W, profs)
    assert rec['cells'] == ['wAPLPN_unscaled']
    for c in M.CELLS:
        same = np.array_equal(w[c].to_numpy(), bw[c].to_numpy())
        assert same == (c != 'wAPLPN_unscaled')
    w, _ = M.arm_weights(M.ARMS['F-E-kcapl-x2'], bw, W, profs)
    assert not np.array_equal(w['wKCAPL_unscaled'].to_numpy(), bw['wKCAPL_unscaled'].to_numpy())
    assert np.array_equal(w['wAPLKC_unscaled'].to_numpy(), bw['wAPLKC_unscaled'].to_numpy())
    # K0 with B and C: the two factors multiplied, the product divided by its mean
    w, rec = M.arm_weights(M.ARMS['K-BC-aplkc'], bw, W, profs)
    fb = M.site_factor('aplkc', profs['B'], W, bw['wAPLKC_unscaled']).to_numpy()
    sc, _ = M.part_scores(M.Part('C', 'aplkc', 'd1'), profs['C'], W, bw['wAPLKC_unscaled'])
    fc = M.site_factor('aplkc', sc, W, bw['wAPLKC_unscaled']).to_numpy()
    prod = fb * fc
    assert np.allclose(w['wAPLKC_unscaled'].to_numpy(), bw['wAPLKC_unscaled'].to_numpy() * prod / prod.mean())
    assert [r['dose'] for r in rec['parts']] == ['raw', 'd1']
    # B raw: its scores as written
    w, rec = M.arm_weights(M.ARMS['K-B-aplkc-raw'], bw, W, profs)
    assert rec['parts'][0]['applied_multiplier'] == 1.0
    assert np.allclose(w['wAPLKC_unscaled'].to_numpy(), bw['wAPLKC_unscaled'].to_numpy() * fb)


# ---------------------------------------------------------------------------
# the arms and the waves

def test_waves_follow_the_second_addendum():
    assert M.WAVES['1'] == (
        'K-B-aplkc-raw', 'K-E-aplkc-x2', 'F-E-aplbouton-x2', 'F-C-aplbouton-d1', 'F-E-aplclaw-x2', 'F-C-aplkc-d1',
        'F-E-boutonapl-x2', 'F-C-boutonapl-d1', 'F-Cv-aplbouton-d1', 'F-P-aplbouton-d1', 'F-X8a-aplbouton-x2',
        'F-E-aplkc-x2', 'F-E-kcapl-x2', 'F-C-kcapl-d1')
    assert len(M.planned_reads('1')) == 56 and len(M.planned_reads('1b')) == 100
    assert M.WAVES['a1'] == ('F-P-aplkc-d2', 'F-X8a-aplkc-x4') and len(M.planned_reads('a1')) == 8
    assert M.WAVES['1b'][:3] == ('F-R-aplbouton-d1', 'F-R-boutonapl-d1', 'F-R-aplkc-d1')
    e4 = {a for a in M.WAVES['1b'] if '-E-' in a and a.endswith('x4')}
    assert len(e4) == 6 and 'K-E-aplkc-x4' in e4
    # arm-major order: the first arm's four wirings first
    from experiments import E136_stage_population_fit as F
    assert M.planned_reads('1')[:4] == [('K-B-aplkc-raw', w) for w in F.T_WIRINGS]
    assert M.planned_reads('1', arms=['F-C-kcapl-d1', 'K-B-aplkc-raw'])[0][0] == 'K-B-aplkc-raw'
    for g in M.GATED_WAVES:
        with pytest.raises(NotImplementedError):
            M.planned_reads(g)


def test_arm_names_tags_and_controls():
    for a, spec in M.ARMS.items():
        assert M.NAME_RE.match(a) and '_' not in a
        tag = M.read_tag(a, 'M2')
        assert M.parse_tag(tag) == (a, 'megamat', 'M2')
        for c in M.controls_of(a):
            cs = M.ARMS[c]
            assert cs.role == 'control'
            assert [(q.site, q.dose) for q in cs.parts] == [(q.site, q.dose) for q in spec.parts]
        for q in spec.parts:
            assert q.site in M.SITES and q.dose in M.DOSES and q.profile in M.STEP0_PROFILES
    with pytest.raises(ValueError):
        M.read_tag('F-C-aplbouton-d9', 'P3')


def test_reads_refuse_without_a_lock(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E183_lock.json')
    with pytest.raises(PermissionError):
        M.part_read('test-1', '1')


def test_lock_rewrite_keeps_entries(monkeypatch, tmp_path):
    lock = tmp_path / 'E183_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', lock)
    first = dict(arms={'a': 1}, profiles={'R': dict(sha256=None)}, time='t0')
    monkeypatch.setattr(M, 'lock_contents', lambda allow=(): dict(first))
    M.write_lock()
    assert lock.read_bytes() == M.lock_path().read_bytes()
    M.out_dir().joinpath('reads_h_1.csv').write_text('tag\nx\n')
    monkeypatch.setattr(M, 'lock_contents', lambda allow=(): dict(first, profiles={'R': dict(sha256='ab')}, time='t1'))
    rec = M.write_lock()
    assert rec['previous_lock_sha256']
    monkeypatch.setattr(M, 'lock_contents', lambda allow=(): dict(first, arms={'a': 2}))
    with pytest.raises(RuntimeError):
        M.write_lock()


# ---------------------------------------------------------------------------
# the classes

def _vals(stage):
    return {w: dict(stage=s) for w, s in zip(('P3', 'P4', 'M2', 'M3'), stage)}


def test_strength_classes():
    base = _vals([1.0, 1.1, 0.9, 1.05])
    arm = _vals([0.95, 1.06, 0.86, 1.0])
    bc = dict(stage=1.0, pn_dendrite=1.0, pn_bouton=1.0, kc_claw=1.0, kc_soma=1.0)
    ac = dict(stage=0.96, pn_dendrite=1.0, pn_bouton=1.0, kc_claw=1.0, kc_soma=1.0)
    r = M.strength_classes(arm, base, ac, bc)
    assert r['moves_strength'] and not r['costs'] and r['d_stage'] == pytest.approx(-0.04)
    # a stage beyond its bar costs, though the stage error falls
    r = M.strength_classes(arm, base, dict(ac, pn_bouton=1.02), bc)
    assert r['costs'] and r['stages_worse'] == ['pn_bouton']
    # a noisy fall is not a move: twice its standard error
    noisy = _vals([0.80, 1.15, 0.95, 1.0])
    assert not M.strength_classes(noisy, base, ac, bc)['moves_strength']


def test_co_specific_and_stands_in():
    ws = ('P3', 'P4', 'M2', 'M3')
    base = {w: dict(error=3.0, matched_error=3.0) for w in ws}
    arm = {w: dict(error=2.0, matched_error=2.0) for w in ws}
    arm['M3'] = dict(error=2.9, matched_error=2.0)
    r = M.co_classes(arm, base)
    assert r['moves_coresponse'] and r['n_record'] == 3 and r['n_matched'] == 4
    arm2 = dict(arm, M2=dict(error=2.9, matched_error=2.9))
    assert not M.co_classes(arm2, base)['moves_coresponse']
    s = M.specific_of(dict(d_stage=-0.05), [dict(d_stage=-0.04), dict(d_stage=0.0)], arm, [base, base])
    assert s['specific_strength'] is False and s['specific_coresponse'] is True and s['specific'] is True
    assert M.specific_of(dict(d_stage=-0.05), [], arm, [])['specific'] is None
    fam = {w: dict(error=2.5) for w in ws}
    si = M.stands_in_of(dict(stage=1.06), dict(stage=1.049), arm, fam)
    assert si['stands_in'] and si['n_co_within'] == 4
    assert not M.stands_in_of(dict(stage=1.08), dict(stage=1.049), arm, fam)['stands_in']


def test_site_verdicts():
    rows = pd.DataFrame([
        dict(arm='F-C-aplbouton-d1', base='F', role='test', sites='aplbouton', scored=True, moves_strength=True,
             moves_coresponse=False, costs=False, d_stage=-0.05, specific=True),
        dict(arm='F-E-aplbouton-x2', base='F', role='test', sites='aplbouton', scored=True, moves_strength=False,
             moves_coresponse=False, costs=False, d_stage=0.0, specific=None),
        dict(arm='F-C-aplkc-d1', base='F', role='test', sites='aplkc', scored=True, moves_strength=False,
             moves_coresponse=False, costs=False, d_stage=0.01, specific=None),
        dict(arm='F-C-kcapl-d1', base='F', role='test', sites='kcapl', scored=True, moves_strength=False,
             moves_coresponse=True, costs=True, d_stage=0.03, specific=True),
        dict(arm='F-C-boutonapl-d1', base='F', role='test', sites='boutonapl', scored=False, moves_strength=False,
             moves_coresponse=False, costs=False, d_stage=np.nan, specific=None),
        dict(arm='F-P-aplbouton-d1', base='F', role='control', sites='aplbouton', scored=True, moves_strength=True,
             moves_coresponse=False, costs=False, d_stage=-0.1, specific=None),
    ])
    v = M.site_verdicts(rows).set_index('site').verdict
    assert v['aplbouton'].startswith('open: ')
    assert v['aplkc'].startswith('closes: no arm')
    assert v['kcapl'].startswith('open for the constrained fit alone')
    assert v['boutonapl'] == 'waits'
    assert M.site_verdicts(rows).set_index('site').best['aplbouton'] == 'F-C-aplbouton-d1'
    # a site with a scored and an unscored arm: 'so far'
    more = pd.concat([rows, pd.DataFrame([dict(arm='F-R-aplkc-d1', base='F', role='test', sites='aplkc', scored=False,
                                              moves_strength=False, moves_coresponse=False, costs=False,
                                              d_stage=np.nan, specific=None)])], ignore_index=True)
    w = M.site_verdicts(more).set_index('site')
    assert w.verdict['aplkc'].startswith('so far, closes') and w.unscored['aplkc'] == 'F-R-aplkc-d1'


def test_lock_json_of_arms_round_trips():
    js = M._arms_json()
    assert json.loads(json.dumps(js)) == js and set(js) == set(M.ARMS)


def test_identity_records_merge_by_base(tmp_path):
    rec = dict(wiring='P3', runs={'F': dict(exact=True)}, errors={}, F_weights_are_base=True, host='h')
    M._merge_identity('P3', rec, 'F')
    assert M.identity_state('F') == 'exact' and M.identity_state('K') == 'missing'
    rec2 = dict(wiring='P3', runs={'K': dict(exact=False)}, errors={}, K_weights_are_base=True, host='h2')
    M._merge_identity('P3', rec2, 'K')
    assert M.identity_state('F') == 'exact' and M.identity_state('K') == 'failed'
    d = json.loads(M.identity_path().read_text())
    assert set(d['runs']) == {'F', 'K'} and d['records']['K']['host'] == 'h2'


def test_lane_skips_arms_whose_base_waits(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: dict(
        profiles={n: dict(sha256='x') for n in M.STEP0_PROFILES}, sha256='l'))
    monkeypatch.setattr(M, '_same_arms', lambda lock: None)
    M._merge_identity('P3', dict(runs={'F': dict(exact=True)}, errors={}, F_weights_are_base=True), 'F')
    seen = []
    monkeypatch.setattr(M, 'read', lambda a, w, lane, lock, reclaim=False, done=None: seen.append(a))
    M.part_read('test-1', '1', max_rss_gb=None, log=lambda *a: None)
    assert seen and not any(a.startswith('K-') for a in seen) and seen[0] == 'F-E-aplbouton-x2'


def test_controls_of_adds_the_amendments():
    assert M.controls_of('F-C-aplkc-d2') == ('F-P-aplkc-d2',)
    assert M.controls_of('F-E-aplkc-x4') == ('F-X8a-aplkc-x4',)
    assert M.controls_of('F-C-aplkc-d1') == ('F-P-aplkc-d1',)
    assert M.ARMS['F-C-aplkc-d2'].control == ()          # the spec stays as read
    assert [a['id'] for a in M.AMENDMENTS] == ['a1_controls_at_aplkc', 'a2_eight_at_validation2']


def _aplkc_rows(spec_d2):
    base = dict(base='F', role='test', sites='aplkc', scored=True, moves_strength=False)
    return pd.DataFrame([
        dict(base, arm='F-C-aplkc-d1', doses='d1', moves_coresponse=True, costs=False, d_stage=0.004, specific=False),
        dict(base, arm='F-C-aplkc-d2', doses='d2', moves_coresponse=True, costs=False, d_stage=0.010,
             specific=spec_d2),
        dict(base, arm='F-E-aplkc-x4', doses='x4', moves_coresponse=False, costs=True, d_stage=0.018, specific=None),
    ])


def test_site_verdicts_read_every_dose():
    v = M.site_verdicts(_aplkc_rows(None)).set_index('site')
    assert v.verdict['aplkc'] == 'waits on a control: F-C-aplkc-d2 moves at no cost with no control read'
    assert v.best['aplkc'] == 'F-C-aplkc-d1;F-C-aplkc-d2' and v.no_control['aplkc'] == 'F-C-aplkc-d2'
    v = M.site_verdicts(_aplkc_rows(True)).set_index('site')
    assert v.verdict['aplkc'].startswith('open: F-C-aplkc-d2')
    v = M.site_verdicts(_aplkc_rows(False)).set_index('site')
    assert v.verdict['aplkc'].startswith("closes: no dose's best moving arm is specific")
    # NaN (as read back from a csv) counts as no control
    v = M.site_verdicts(_aplkc_rows(float('nan'))).set_index('site')
    assert v.verdict['aplkc'].startswith('waits on a control')


def test_lock_amendment_once_reads_exist(monkeypatch, tmp_path):
    lock = tmp_path / 'E183_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', lock)
    first = dict(arms={'a': 1}, waves={'1': ['a']}, n_reads={'1': 4}, profiles={'R': dict(sha256='ab')},
                 classes={'x': 1}, time='t0', host='h0')
    monkeypatch.setattr(M, 'lock_contents', lambda allow=(): dict(first))
    M.write_lock()
    M.out_dir().joinpath('reads_h_1.csv').write_text('tag\nx\n')
    amended = dict(first, arms={'a': 1, 'b': 2}, waves={'1': ['a'], 'a1': ['b']}, n_reads={'1': 4, 'a1': 4},
                   amendments=[dict(id='a1')], amendment_controls={'a': ['b']}, time='t1', host='h1')
    monkeypatch.setattr(M, 'lock_contents', lambda allow=(): dict(amended))
    rec = M.write_lock()
    assert rec['time'] == 't0' and rec['host'] == 'h0' and rec['amended'] and set(rec['arms']) == {'a', 'b'}
    # an amendment may not change an arm already locked, nor another entry
    for bad in (dict(amended, arms={'a': 9, 'b': 2}, amendments=[dict(id='a1'), dict(id='a2')]),
                dict(amended, classes={'x': 2}, amendments=[dict(id='a1'), dict(id='a2')])):
        monkeypatch.setattr(M, 'lock_contents', lambda allow=(), bad=bad: dict(bad))
        with pytest.raises(RuntimeError):
            M.write_lock()
