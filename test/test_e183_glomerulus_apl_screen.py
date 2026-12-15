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


# ---------------------------------------------------------------------------
# amendment a2: the eight at validation2 and on the APL16 input

T4 = ('P3', 'P4', 'M2', 'M3')


def test_a2_reads_order_and_listing():
    r = M.a2_reads(wirings=T4)
    assert len(r) == 16 and [x[1] for x in r[:8]] == ['apl16'] * 8 and [x[1] for x in r[8:]] == ['validation2'] * 8
    assert [x[0] for x in r[:8:4]] == list(M.A2_ARMS) and [x[2] for x in r[:4]] == list(T4)
    listed = M.a2_reads({'F-E-aplbouton-x2': dict(listed=True), 'F-E-aplkc-x2': dict(listed=False)}, T4)
    assert listed[:16] == r and listed[16:] == [('F-X8a-aplbouton-x2', 'validation2', w) for w in T4]
    for a, p, w in listed:
        assert M.parse_tag(M.read_tag(a, w, p)) == (a, p, w)
        assert M.ARMS[a].parts[0].site == M.ARMS[M.A2_X8A.get(a, a)].parts[0].site
    # no new arm, no change to the waves; the X8a controls are at the same site and dose
    assert all(a in M.ARMS and M.ARMS[a].wave in ('1', '1b') for a in M.A2_PANEL_ARMS)
    for a, x in M.A2_X8A.items():
        assert [(q.site, q.dose) for q in M.ARMS[a].parts] == [(q.site, q.dose) for q in M.ARMS[x].parts]
        assert x in M.controls_of(a)


def test_a2_tags_only_for_its_arms_and_panels():
    assert M.read_tag('F-E-aplkc-x2', 'P3', 'apl16') == 'F-E-aplkc-x2_apl16_P3'
    for arm, panel in (('F-C-aplbouton-d1', 'validation2'), ('F-E-aplkc-x2', 'mixtures'), ('F-E-aplkc-x4', 'apl16')):
        with pytest.raises(ValueError):
            M.read_tag(arm, 'P3', panel)
    assert M.read_tag('F-C-aplbouton-d1', 'P3') == 'F-C-aplbouton-d1_megamat_P3'


def _v2(errs):
    return dict(zip(T4, errs))


def test_a2_classes():
    fam = _v2([1.00, 1.10, 0.90, 1.05])
    c = M.a2_classes(_v2([0.95, 1.05, 0.85, 1.00]), fam)       # falls 0.05 on every wiring, no X8a read
    assert c['moves_validation2'] and c['listed'] and c['change'] == pytest.approx(-0.05)
    assert c['specific'] is None and 'not read' in c['specific_why']
    assert M.a2_verdict(c, True) == 'waits on X8a'
    # specific: under X8a's by more than the bar
    c = M.a2_classes(_v2([0.95, 1.05, 0.85, 1.00]), fam, _v2([1.0, 1.1, 0.9, 1.04]))
    assert c['specific'] is True and c['d_vs_x8a'] == pytest.approx(-0.0475)
    assert M.a2_verdict(c, True).startswith('goes to Tom')
    c = M.a2_classes(_v2([0.95, 1.05, 0.85, 1.00]), fam, _v2([0.97, 1.07, 0.87, 1.01]))
    assert c['specific'] is False and M.a2_verdict(c, True).startswith('closed') and 'not specific' in M.a2_verdict(c, True)
    # a noisy fall beyond the bar is not a move (twice its standard error), but X8a is listed
    c = M.a2_classes(_v2([0.80, 1.15, 0.85, 1.02]), fam)
    assert c['change'] < -M.A2_BAR and not c['moves_validation2'] and c['listed']
    # a fall of half the bar or less: X8a not listed, closed
    c = M.a2_classes(_v2([0.99, 1.09, 0.89, 1.03]), fam, _v2([1.5] * 4))
    assert not c['listed'] and c['specific'] is None and c['x8a_error'] is None
    assert M.a2_verdict(c, True) == 'closed on their clean panel too (does not move validation2)'
    assert M.a2_verdict(c, False) == 'waits on reads'


def test_a2_identity_files_by_panel():
    assert M.identity_path().name == 'identity_P3.json'
    assert M.identity_path(panel='validation2').name == 'identity_validation2_P3.json'
    M._merge_identity('P3', dict(runs={'F': dict(exact=True)}, errors={}, F_weights_are_base=True), 'F', 'apl16')
    assert M.identity_state('F', 'apl16') == 'exact'
    assert M.identity_state('F') == 'missing' and M.identity_state('F', 'validation2') == 'missing'


def _a2_lock(monkeypatch, with_a2=True):
    pr = M.panel_reads_contents(with_starts=False)
    lock = dict(profiles={n: dict(sha256='x') for n in M.STEP0_PROFILES}, sha256='l',
                panel_reads=pr if with_a2 else {})
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(M, '_same_arms', lambda lock: None)
    return lock


def test_a2_lane_needs_the_lock_and_the_identities(monkeypatch):
    _a2_lock(monkeypatch, with_a2=False)
    with pytest.raises(RuntimeError, match='panel_reads'):
        M.part_read_a2('test-a2', max_rss_gb=None, log=lambda *a: None)
    _a2_lock(monkeypatch)
    seen = []
    monkeypatch.setattr(M, 'read', lambda a, w, lane, lock, reclaim=False, done=None, panel='megamat':
                        seen.append((a, panel, w)))
    monkeypatch.setattr(M, 'a2_listing', lambda write=True, log=print: {})
    # no identity on either panel: nothing is read
    assert M.part_read_a2('test-a2', max_rss_gb=None, wait_minutes=0, log=lambda *a: None) == 0 and not seen
    M._merge_identity('P3', dict(runs={'F': dict(exact=True)}, errors={}, F_weights_are_base=True), 'F', 'apl16')
    M.part_read_a2('test-a2', max_rss_gb=None, wait_minutes=0, log=lambda *a: None)
    assert seen == [x for x in M.a2_reads(wirings=T4) if x[1] == 'apl16']
    M._merge_identity('P3', dict(runs={'F': dict(exact=False)}, errors={}, F_weights_are_base=True), 'F',
                      'validation2')
    with pytest.raises(RuntimeError, match='failed'):
        M.part_read_a2('test-a2', max_rss_gb=None, wait_minutes=0, log=lambda *a: None)


def test_a2_lane_takes_x8a_once_listed(monkeypatch):
    _a2_lock(monkeypatch)
    for p in M.A2_PANELS:
        M._merge_identity('P3', dict(runs={'F': dict(exact=True)}, errors={}, F_weights_are_base=True), 'F', p)
    done = set()
    seen = []

    def fake_read(a, w, lane, lock, reclaim=False, done_=None, panel='megamat'):
        seen.append((a, panel, w))
        done.add(M.read_tag(a, w, panel))
        return dict(tag=M.read_tag(a, w, panel))
    monkeypatch.setattr(M, 'read', fake_read)
    monkeypatch.setattr(M, 'reads_table', lambda: pd.DataFrame(dict(tag=sorted(done))))
    # the listing lists X8a for the bouton arm once its validation2 reads are in
    listing = lambda write=True, log=print: (
        {a: dict(listed=a == 'F-E-aplbouton-x2') for a in M.A2_ARMS
         if all(M.read_tag(a, w, 'validation2') in done for w in T4)})
    monkeypatch.setattr(M, 'a2_listing', listing)
    n = M.part_read_a2('test-a2', reverse=True, max_rss_gb=None, wait_minutes=0, log=lambda *a: None)
    assert n == 20 and seen[:16] == M.a2_reads(wirings=T4)[::-1]
    assert seen[16:] == [('F-X8a-aplbouton-x2', 'validation2', w) for w in T4[::-1]]


def test_a2_listing_written_once(monkeypatch):
    from experiments import E136_stage_population_fit as F0
    tags = [M.read_tag(a, w, 'validation2') for a in M.A2_ARMS for w in T4]
    monkeypatch.setattr(M, 'reads_table', lambda: pd.DataFrame(dict(tag=tags[:4])))
    calls = []

    def scores(names, wirings=None):
        calls.append(list(names))
        rows = []
        for n, errs in ((F0.FAMILY, [1.0, 1.1, 0.9, 1.05]), ('F-E-aplkc-x2', [0.97, 1.08, 0.88, 1.03]),
                        ('F-E-aplbouton-x2', [0.9, 1.0, 0.8, 1.0])):
            rows += [dict(arm=n, input='validation2', stage='kc_soma', panel='validation2', condition='on', wiring=w,
                          error=e) for w, e in zip(T4, errs)]
        return pd.DataFrame(rows)
    monkeypatch.setattr(M, 'a2_panel_scores', scores)
    out = M.a2_listing(log=lambda *a: None)
    assert set(out) == {'F-E-aplkc-x2'} and out['F-E-aplkc-x2']['listed'] is True
    assert out['F-E-aplkc-x2']['change'] == pytest.approx(-0.0225)
    assert calls == [[F0.FAMILY, 'F-E-aplkc-x2']]
    # the second arm's reads come in: only it is scored; the first arm's entry stays as written
    monkeypatch.setattr(M, 'reads_table', lambda: pd.DataFrame(dict(tag=tags)))
    first = json.loads(M.a2_listing_path().read_text())['arms']['F-E-aplkc-x2']
    out = M.a2_listing(log=lambda *a: None)
    assert calls[-1] == [F0.FAMILY, 'F-E-aplbouton-x2'] and out['F-E-aplbouton-x2']['listed'] is True
    assert json.loads(M.a2_listing_path().read_text())['arms']['F-E-aplkc-x2'] == first
    assert M.a2_listing(log=lambda *a: None) == out and len(calls) == 2


def test_a2_panel_reads_in_the_lock():
    pr = M.panel_reads_contents(with_starts=False)['a2']
    assert pr['n_reads'] == dict(listed=16, x8a_at_most=8) and pr['bar'] == 0.038 and pr['list_bar'] == 0.019
    assert pr['reads'][0] == 'F-E-aplkc-x2_apl16_P3' and pr['reads'][-1] == 'F-E-aplbouton-x2_validation2_M3'
    assert pr['co_reading'] == 'validation2/k' and pr['x8a_reads'][0] == 'F-X8a-aplkc-x2_validation2_P3'
    M._same_panel_reads(dict(panel_reads={'a2': dict(pr, starts={'F_apl16_P3': {}})}))
    with pytest.raises(RuntimeError):
        M._same_panel_reads(dict(panel_reads={'a2': dict(pr, bar=0.05)}))
    a2 = [a for a in M.AMENDMENTS if a['id'] == 'a2_eight_at_validation2'][0]
    assert any(t.startswith("**The eight's classes:**") for t in a2['spec'])


def test_lock_amendment_a2_keeps_every_entry(monkeypatch, tmp_path):
    lock = tmp_path / 'E183_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', lock)
    a1 = dict(arms={'a': 1, 'b': 2}, waves={'1': ['a'], 'a1': ['b']}, n_reads={'1': 4, 'a1': 4},
              profiles={'R': dict(sha256='ab')}, classes={'x': 1}, amendments=[dict(id='a1')],
              amendment_controls={'a': ['b']}, time='t0', host='h0', queue_commit='c1', queue_dirty=False,
              amended='t1', amended_host='h1', amended_queue_commit='c1', previous_lock_sha256='p0')
    lock.write_text(json.dumps(a1, indent=1) + '\n')
    M.lock_path().write_text(lock.read_text())
    M.out_dir().joinpath('reads_h_1.csv').write_text('tag\nx\n')
    prev = M._sha256_file(lock)
    new = dict(a1, amendments=[dict(id='a1'), dict(id='a2')], panel_reads={'a2': dict(reads=['t'])},
               time='t2', host='h2', queue_commit='c2', amended=None, previous_lock_sha256=None)
    for k in ('amended', 'amended_host', 'amended_queue_commit', 'previous_lock_sha256'):
        new.pop(k)
    monkeypatch.setattr(M, 'lock_contents', lambda allow=(): dict(new))
    rec = M.write_lock()
    text = lock.read_text()
    assert text == M.lock_path().read_text()
    for k, v in a1.items():
        if k != 'amendments':
            assert f'"{k}": ' + json.dumps(v, indent=1).replace('\n', '\n ') in text, k
    assert rec['amendments'] == [dict(id='a1'), dict(id='a2')] and rec['panel_reads'] == {'a2': dict(reads=['t'])}
    w = rec['amendment_writings']
    assert len(w) == 1 and w[0]['amendments'] == ['a2'] and w[0]['previous_lock_sha256'] == prev
    assert w[0]['queue_commit'] == 'c2' and rec['queue_commit'] == 'c1' and rec['amended'] == 't1'
    # once locked, amendment a2's panel reads may not change
    monkeypatch.setattr(M, 'lock_contents', lambda allow=(): dict(new, panel_reads={'a2': dict(reads=['u'])},
                                                                 amendments=new['amendments'] + [dict(id='a3')]))
    with pytest.raises(RuntimeError):
        M.write_lock()
