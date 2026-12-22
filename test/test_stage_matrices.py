"""reports/stage_matrices.py on planted templates: no saved run is read."""
import pytest

from reports import stage_matrices as S

M = 'results/apl_effect/matrices/'


def test_parse_stage():
    assert S.parse_stage('stage__E163__C1_fam') == ('E163', 'C1_fam', None)
    assert S.parse_stage('stage__E136__family') == ('E136', 'family', None)
    assert S.parse_stage('stage__E141__D1.8_inhadd1000') == ('E141', 'D1.8_inhadd1000', None)
    assert S.parse_stage('stage__E144__L_family__real') == ('E144', 'L_family', 'real')
    assert S.parse_stage('stage__E167__R-KD-D5.8') == ('E167', 'R-KD-D5.8', None)
    assert S.parse_stage('stage__E171__F-N_x1000') == ('E171', 'F-N_x1000', None)
    assert S.parse_stage('stage__E170__twin') == ('E170', 'twin', None)
    for bad in ('E12_breadth_apl__spikes_k2', 'stage__E999__x', 'stage__E161', 'stage__E144__L_A1__real__x',
                'stage__E144____real'):
        with pytest.raises(ValueError):
            S.parse_stage(bad)


def test_wirings():
    assert S.wirings('E136', 'family') == ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
    assert S.wirings('E161', 'K0') == S.wirings()
    assert S.wirings('E144', 'H_A1') == ('real',)
    assert S.wirings('E144', 'L_family') == ('real', 'P1', 'P2', 'P3')
    assert S.wirings('E167', 'DA0-D5.8') == ('P3', 'P4', 'M2', 'M3')
    assert S.wirings('E167', 'R-KD-D5.8') == ('real', 'P1', 'P2', 'P3')
    assert S.wirings('E171', 'K-N_x4') == S.wirings()
    assert S.wirings('E170', 'start') == S.wirings()


def test_e167_loader_reads_only_its_committed_lock(monkeypatch):
    """E167's loader returns an arm's saved APL16 read only where it was read under the committed lock, None where
    absent, and refuses a wiring its arm's calyx was not read on."""
    from types import SimpleNamespace
    from experiments import E167_calyx_neighbourhood_kckc as E
    from kcq import stage_readings as R
    runs = {'DA0-D5.8_apl16_P3': SimpleNamespace(info=dict(lock_sha256='a')),
            'DA0-D5.8_apl16_P4': SimpleNamespace(info=dict(lock_sha256='b'))}

    def load(tag, dirs):
        if tag not in runs:
            raise FileNotFoundError(tag)
        return runs[tag]
    monkeypatch.setattr(R, 'load_step3_run', load)
    monkeypatch.setattr(E, 'read_dirs', lambda: [])
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(sha256='a'))
    load_e167 = S.SOURCES['E167']
    assert load_e167('DA0-D5.8', 'P3') is runs['DA0-D5.8_apl16_P3']
    assert load_e167('DA0-D5.8', 'P4') is None
    assert load_e167('DA0-D5.8', 'M2') is None
    with pytest.raises(ValueError):
        load_e167('DA0-D5.8', 'real')


def test_e171_loader_passes_the_variant(monkeypatch):
    """E171's source reads a variant through E171_score's `load_variant_run`, the variant as the arm, on the APL16 panel."""
    from experiments import E171_score as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    assert S.SOURCES['E171']('F-N_x4', 'P2') == 'run'
    assert seen == [('F-N_x4', 'apl16', 'P2')]


def test_e174_loader_passes_the_variant(monkeypatch):
    """E174's source reads a cell through its `load_variant_run`, the variant as the arm, on the APL16 panel, on E136's
    eight wirings."""
    from experiments import E174_pn_gain_ladder as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    assert S.SOURCES['E174']('BK_a1000_g0p36', 'M3') == 'run'
    assert seen == [('BK_a1000_g0p36', 'apl16', 'M3')]
    assert S.parse_stage('stage__E174__BK_a1000_g2p4') == ('E174', 'BK_a1000_g2p4', None)
    assert S.wirings('E174', 'BK_a1000_g1') == S.wirings()


def test_e175_loader_passes_the_variant(monkeypatch):
    """E175's source reads an arm through its `load_variant_run`, the arm as its registered variant name in the view of
    record ('E175:<arm>@record'), on the APL16 panel, on E136's eight wirings, and refuses names that are not its arms."""
    import re
    from experiments import E175_flies_pulse_stages as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    assert S.SOURCES['E175']('family-ceil3', 'P2') == 'run'
    assert S.SOURCES['E175']('fitted', 'M3') == 'run'
    assert seen == [('E175:family-ceil3@record', 'apl16', 'P2'), ('E175:fitted@record', 'apl16', 'M3')]
    for bad in ('A1', 'E175:family@record', 'family_ceil3'):
        with pytest.raises(ValueError):
            S.SOURCES['E175'](bad, 'P2')
    assert len(E.ARMS) == 9
    for arm in E.ARM_BY_NAME:
        name = f'stage__E175__{arm}'
        assert S.parse_stage(name) == ('E175', arm, None)
        assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
        assert S.wirings('E175', arm) == S.wirings()



def test_e176_loader_passes_the_variant(monkeypatch):
    """E176's source reads an arm through its `load_variant_run`, the arm as its registered variant name in the view of
    record ('E176:<arm>@record'), on the APL16 panel: step 1's twelve arms from its committed lock and step 2's two at
    the flies' pulses (not their megamat twins at 0.5 s), on E136's eight wirings; it refuses other names."""
    import re
    from experiments import E176_threshold_accommodation as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    monkeypatch.setattr(E, 'step2_point', lambda lock: (5.424690937011326, 0.5, 't'))
    S._e176_arms.cache_clear()
    try:
        arms = S._e176_arms()
        assert len(arms) == 13
        assert arms[-1] == 'calyx1000-kk0-a500t'
        assert {'family-a50h', 'calyx1000-a150t', 'family-a500t', 'calyx1000-a500t'} <= set(arms)
        assert S.SOURCES['E176']('calyx1000-a500t', 'P3') == 'run'
        assert S.SOURCES['E176']('calyx1000-kk0-a500t', 'real') == 'run'
        assert seen == [('E176:calyx1000-a500t@record', 'apl16', 'P3'),
                        ('E176:calyx1000-kk0-a500t@record', 'apl16', 'real')]
        for bad in ('calyx1000-a500t-p05', 'calyx1000-kk0-a500t-p05', 'family', 'E176:family-a50h@record',
                    'calyx1000_a500t', 'fitted'):
            with pytest.raises(ValueError):
                S.SOURCES['E176'](bad, 'P3')
        for arm in arms:
            name = f'stage__E176__{arm}'
            assert S.parse_stage(name) == ('E176', arm, None)
            assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
            assert S.wirings('E176', arm) == S.wirings()
    finally:
        S._e176_arms.cache_clear()


def test_e177_loader_passes_the_variant(monkeypatch):
    """E177's source reads an arm through its `load_variant_run`, the arm as its registered variant name in the view of
    record ('E177:<arm>@record'), on the APL16 panel: the seven arms of parts A, B and C with APL16 reads of their own
    (not the calyx at 1000 with a depletion at the flies' pulses, E175's, nor the fitted model's arms at 0.5 s, read on
    megamat alone), on E136's eight wirings; it refuses other names."""
    import re
    from experiments import E177_bouton_depletion_pulses as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    S._e177_arms.cache_clear()
    try:
        arms = S._e177_arms()
        assert arms == ('fitted-dep0.01', 'fitted-dep0.03', 'calyx1000-dep0.01-p05', 'calyx1000-dep0.03-p05',
                        'calyx1000-p05', 'calyx1000-dep0.01-r3', 'calyx1000-dep0.03-r3')
        assert S.SOURCES['E177']('fitted-dep0.01', 'P3') == 'run'
        assert S.SOURCES['E177']('calyx1000-dep0.03-p05', 'real') == 'run'
        assert seen == [('E177:fitted-dep0.01@record', 'apl16', 'P3'),
                        ('E177:calyx1000-dep0.03-p05@record', 'apl16', 'real')]
        for bad in ('calyx1000-dep0.01', 'calyx1000-dep0.03', 'fitted-dep0.01-p05', 'fitted-dep0.03-p05', 'fitted',
                    'calyx1000', 'family', 'E177:fitted-dep0.01@record', 'fitted_dep0.01'):
            with pytest.raises(ValueError):
                S.SOURCES['E177'](bad, 'P3')
        for arm in arms:
            name = f'stage__E177__{arm}'
            assert S.parse_stage(name) == ('E177', arm, None)
            assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
            assert S.wirings('E177', arm) == S.wirings()
    finally:
        S._e177_arms.cache_clear()


def test_e178_loader_passes_the_variant(monkeypatch):
    """E178's source reads a cell through its `load_variant_run`, the cell's arm as its registered variant name in the
    view of record ('E178:<arm>@record'), on the APL16 panel: part P's cells as its score names them (planted here),
    on E136's eight wirings; it refuses the cells read on megamat alone, and every name before the score."""
    import re
    from experiments import E178_additive_term_pulses as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    monkeypatch.setattr(E, 'part_p_cells', lambda: ['BK_a3141_g1', 'BK_a3141_g0p36'])
    S._e178_arms.cache_clear()
    try:
        arms = S._e178_arms()
        assert arms == ('BK-a3141-g1', 'BK-a3141-g0p36')
        assert S.SOURCES['E178']('BK-a3141-g1', 'P3') == 'run'
        assert S.SOURCES['E178']('BK-a3141-g0p36', 'real') == 'run'
        assert seen == [('E178:BK-a3141-g1@record', 'apl16', 'P3'), ('E178:BK-a3141-g0p36@record', 'apl16', 'real')]
        for bad in ('F-a3141-g1', 'F-a10000-g1', 'BK-a10000-g1', 'BK_a3141_g1', 'fitted', 'family',
                    'E178:BK-a3141-g1@record'):
            with pytest.raises(ValueError):
                S.SOURCES['E178'](bad, 'P3')
        for arm in arms:
            name = f'stage__E178__{arm}'
            assert S.parse_stage(name) == ('E178', arm, None)
            assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
            assert S.wirings('E178', arm) == S.wirings()
        monkeypatch.setattr(E, 'part_p_cells', lambda: [])
        S._e178_arms.cache_clear()
        with pytest.raises(ValueError):
            S.SOURCES['E178']('BK-a3141-g1', 'P3')
    finally:
        S._e178_arms.cache_clear()


def test_e180_loader_passes_the_variant(monkeypatch):
    """E180's source reads a slowed arm through its `load_variant_run`, the arm as its registered variant name in the
    view of record ('E180:<arm>@record'), on the APL16 panel: the four arms of step 1 (each base at each time constant),
    on E136's eight wirings (S's four return None from the archive); it refuses the bases, which are E175's, and other
    names."""
    import re
    from experiments import E180_building_inhibition as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    S._e180_arms.cache_clear()
    try:
        arms = S._e180_arms()
        assert arms == ('family-taum1', 'family-taum3', 'fitted-taum1', 'fitted-taum3')
        assert S.SOURCES['E180']('family-taum1', 'P3') == 'run'
        assert S.SOURCES['E180']('fitted-taum3', 'M3') == 'run'
        assert seen == [('E180:family-taum1@record', 'apl16', 'P3'), ('E180:fitted-taum3@record', 'apl16', 'M3')]
        for bad in ('family', 'fitted', 'family-taum0.05', 'family-taum1-p05', 'calyx1000-taum1', 'family_taum1',
                    'E180:family-taum1@record'):
            with pytest.raises(ValueError):
                S.SOURCES['E180'](bad, 'P3')
        for arm in arms:
            name = f'stage__E180__{arm}'
            assert S.parse_stage(name) == ('E180', arm, None)
            assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
            assert S.wirings('E180', arm) == S.wirings()
    finally:
        S._e180_arms.cache_clear()


def test_e181_loader_passes_the_variant(monkeypatch):
    """E181's source reads an arm through its `load_variant_run`, the arm as its registered variant name in the view of
    record ('E181:<arm>@record'), on the APL16 panel: step 1's ten arms, and the 0.5 s twin of each arm its score names
    for step 3p (planted here), on E136's eight wirings (S's four return None for the arms step 2 did not name); it
    refuses the references, part I's identity arms, the arms of step 3 (megamat alone at 0.5 s) and other names, and
    every arm at 0.5 s before the score."""
    import re
    from experiments import E181_bound_and_depletion_terms as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    monkeypatch.setattr(E, 'gate_of', lambda part, lock: ['fitted-dep0.01-ceil3'] if part == 'step3p' else [])
    S._e181_arms.cache_clear()
    try:
        arms = S._e181_arms()
        assert arms == ('fitted-dep0.01-r0.2', 'fitted-dep0.02', 'fitted-ceil3', 'fitted-a500t', 'fitted-dep0.01-ceil3',
                        'fitted-dep0.01-a500t', 'BK-a3141-g1-dep0.01', 'BK-a3141-g1-dep0.03', 'BK-a3141-g1-ceil3',
                        'BK-a3141-g1-a500t', 'fitted-dep0.01-ceil3-p05')
        assert S.SOURCES['E181']('fitted-dep0.01-ceil3', 'real') == 'run'
        assert S.SOURCES['E181']('fitted-dep0.01-ceil3-p05', 'M3') == 'run'
        assert S.SOURCES['E181']('BK-a3141-g1-a500t', 'P3') == 'run'
        assert seen == [('E181:fitted-dep0.01-ceil3@record', 'apl16', 'real'),
                        ('E181:fitted-dep0.01-ceil3-p05@record', 'apl16', 'M3'),
                        ('E181:BK-a3141-g1-a500t@record', 'apl16', 'P3')]
        for bad in ('fitted', 'family', 'BK-a3141-g1', 'fitted-dep0.01', 'calyx1000-a500t', 'calyx1000-ceil3',
                    'fitted-dep0.02-p05', 'BK-a3141-g1-dep0.03-p05', 'fitted-dep0.03', 'fitted_dep0.01_ceil3',
                    'E181:fitted-ceil3@record', 'fitted-dep0.01-ceil3_apl16_P3'):
            with pytest.raises(ValueError):
                S.SOURCES['E181'](bad, 'P3')
        for arm in arms:
            name = f'stage__E181__{arm}'
            assert S.parse_stage(name) == ('E181', arm, None)
            assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
            assert S.wirings('E181', arm) == S.wirings()
        monkeypatch.setattr(E, 'gate_of', lambda part, lock: [])
        S._e181_arms.cache_clear()
        assert len(S._e181_arms()) == 10
        with pytest.raises(ValueError):
            S.SOURCES['E181']('fitted-dep0.01-ceil3-p05', 'P3')
    finally:
        S._e181_arms.cache_clear()


def test_e183_loader_passes_the_variant(monkeypatch):
    """E183's source reads an arm of amendment a2 (its committed lock's `panel_reads.a2.arms`) through its
    `load_variant_run`, the arm as named, on the APL16 panel, on E136's eight wirings (S's four return None from the
    archive); it refuses the screen's arms read on megamat alone, a2's permuted eights and other names."""
    import re
    from experiments import E183_glomerulus_apl_screen as E
    seen = []
    monkeypatch.setattr(E, 'load_variant_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    S._e183_arms.cache_clear()
    try:
        arms = S._e183_arms()
        assert arms == ('F-E-aplkc-x2', 'F-E-aplbouton-x2')
        assert S.SOURCES['E183']('F-E-aplkc-x2', 'P3') == 'run'
        assert S.SOURCES['E183']('F-E-aplbouton-x2', 'M3') == 'run'
        assert seen == [('F-E-aplkc-x2', 'apl16', 'P3'), ('F-E-aplbouton-x2', 'apl16', 'M3')]
        for bad in ('F-X8a-aplkc-x2', 'F-X8a-aplbouton-x2', 'F-C-aplbouton-d1', 'F-E-aplkc-x2_apl16_P3', 'family',
                    'sparse'):
            with pytest.raises(ValueError):
                S.SOURCES['E183'](bad, 'P3')
        for arm in arms:
            name = f'stage__E183__{arm}'
            assert S.parse_stage(name) == ('E183', arm, None)
            assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
            assert S.wirings('E183', arm) == S.wirings()
    finally:
        S._e183_arms.cache_clear()


def test_e184_loader_passes_the_point_of_record(tmp_path, monkeypatch):
    """E184's source reads its point of record (score_F_aplbouton.json's `point_of_record`, planted here) through its
    `load_run`, by the tag of read_list.csv's record-stage read on the APL16 panel for that solution and wiring (not the
    same point's reads on megamat or on another panel, nor another solution's); None for a wiring with no such read;
    it refuses every other name."""
    import json
    import re
    import pandas as pd
    from experiments import E184_glomerulus_apl_fit as E
    monkeypatch.setitem(E.DIRS, 'results', tmp_path)
    (tmp_path / 'score_F_aplbouton.json').write_text(json.dumps(dict(point_of_record='sparse')))
    rows = [('F-E184p-aplbouton-sparse-x1_apl16_P3', 'record_panel', 'apl16', 'P3', 'sparse'),
            ('F-E184p-aplbouton-sparse-x1_apl16_real', 'record_panel', 'apl16', 'real', 'sparse'),
            ('F-E184p-aplbouton-sparse-x1_validation2_P4', 'record_panel', 'validation2', 'P4', 'sparse'),
            ('F-E184p-aplbouton-sparse-x1_megamat_P4', 'record_T', 'megamat', 'P4', 'sparse'),
            ('F-E184p-aplbouton-ridge-x2_apl16_M3', 'record_panel', 'apl16', 'M3', 'ridge')]
    pd.DataFrame([dict(tag=t, stage=s, base='F', site='aplbouton', panel=p, wiring=w, solution=sol)
                  for t, s, p, w, sol in rows]).to_csv(tmp_path / E.READ_LIST, index=False)
    seen = []
    monkeypatch.setattr(E, 'load_run', lambda tag: seen.append(tag) or 'run')
    S._e184_record.cache_clear()
    try:
        assert S.SOURCES['E184']('sparse', 'P3') == 'run'
        assert S.SOURCES['E184']('sparse', 'real') == 'run'
        for w in ('P4', 'M3'):
            assert S.SOURCES['E184']('sparse', w) is None
        assert seen == ['F-E184p-aplbouton-sparse-x1_apl16_P3', 'F-E184p-aplbouton-sparse-x1_apl16_real']
        for bad in ('ridge', 'structured', 'constrained', 'permA', 'label1', 'family', 'E184p-aplbouton-sparse-x1'):
            with pytest.raises(ValueError):
                S.SOURCES['E184'](bad, 'P3')
        name = 'stage__E184__sparse'
        assert S.parse_stage(name) == ('E184', 'sparse', None)
        assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
        assert S.wirings('E184', 'sparse') == S.wirings()
    finally:
        S._e184_record.cache_clear()


def test_e186_loader_reads_arms_by_name_under_its_committed_lock(monkeypatch):
    """E186's source reads an arm's APL16 read through its `load_variant_run`, by the arm's own name (the second starts
    'Vf-A' and 'Vf-B' too), only where it was read under the committed lock; None for a wiring with no saved read (an
    arm read on T alone, on S's wirings), so such an arm draws on its four; it refuses names that are not its arms."""
    import re
    from types import SimpleNamespace
    from experiments import E186_apl_plasticity_rule as E
    from kcq import stage_readings as R
    T = ('P3', 'P4', 'M2', 'M3')
    eight = ('G-B', 'V-B', 'Vf-B', 'X1')
    four = ('V-A', 'Vf-A', 'N1-A', 'N2-A', 'N1-B', 'N2-B', 'C100', 'C10')
    runs = {f'{a}_apl16_{w}': SimpleNamespace(info=dict(lock_sha256='a'))
            for a in eight for w in S.wirings()}
    runs.update({f'{a}_apl16_{w}': SimpleNamespace(info=dict(lock_sha256='a')) for a in four for w in T})
    runs['V-B_apl16_P1'] = SimpleNamespace(info=dict(lock_sha256='b'))
    seen = []

    def load(tag, dirs):
        seen.append(tag)
        if tag not in runs:
            raise FileNotFoundError(tag)
        return runs[tag]
    monkeypatch.setattr(R, 'load_step3_run', load)
    monkeypatch.setattr(E, 'read_dirs', lambda: [])
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(sha256='a'))
    load_e186 = S.SOURCES['E186']
    assert load_e186('Vf-A', 'P3') is runs['Vf-A_apl16_P3']
    assert load_e186('Vf-B', 'real') is runs['Vf-B_apl16_real']
    assert load_e186('G-B', 'M1') is runs['G-B_apl16_M1']
    assert seen == ['Vf-A_apl16_P3', 'Vf-B_apl16_real', 'G-B_apl16_M1']
    assert load_e186('V-B', 'P1') is None
    for arm in four:
        assert [w for w in S.wirings('E186', arm) if load_e186(arm, w) is not None] == list(T)
    for arm in eight:
        assert all(load_e186(arm, w) is not None for w in S.wirings('E186', arm) if (arm, w) != ('V-B', 'P1'))
    for bad in ('G-A_apl16_P3', 'family', 'K0', 'Gz-B', 'stage__E186__G-B'):
        with pytest.raises(ValueError):
            load_e186(bad, 'P3')
    for arm in (*eight, *four):
        name = f'stage__E186__{arm}'
        assert S.parse_stage(name) == ('E186', arm, None)
        assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
        assert S.wirings('E186', arm) == S.wirings()


def test_e188_loader_passes_the_one_arm_with_an_apl16_read(monkeypatch):
    """E188's source reads the one arm that its step 2 read on the APL16 input ('F-C-aplkc-d2') through its
    `load_variant_run`, on E136's eight wirings, only under its committed lock and spec; a draw or an arm of record,
    which has no APL16 read, gives None."""
    import re
    from types import SimpleNamespace
    from experiments import E188_permuted_control_redrawn as E
    from kcq import stage_readings as R
    arm = 'F-C-aplkc-d2'
    spec = E._arms_json()
    runs = {E.read_tag(arm, w, 'apl16'): SimpleNamespace(info=dict(lock_sha256='a', spec=spec[arm]))
            for w in S.wirings()}
    runs[E.read_tag(arm, 'M2', 'apl16')].info['lock_sha256'] = 'b'
    seen = []

    def load(tag, dirs):
        seen.append(tag)
        if tag not in runs:
            raise FileNotFoundError(tag)
        return runs[tag]
    monkeypatch.setattr(R, 'load_step3_run', load)
    monkeypatch.setattr(E, 'read_dirs', lambda: [])
    monkeypatch.setattr(E, 'fresh', lambda *d: None)
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(sha256='a', arms=spec))
    load_e188 = S.SOURCES['E188']
    assert load_e188(arm, 'P3') is runs[E.read_tag(arm, 'P3', 'apl16')]
    assert seen == [E.read_tag(arm, 'P3', 'apl16')] == ['F-C-aplkc-d2_apl16_P3']
    assert load_e188(arm, 'M2') is None                       # read under another lock
    assert [w for w in S.wirings('E188', arm) if load_e188(arm, w) is not None] == [w for w in S.wirings() if w != 'M2']
    assert load_e188('F-P1-aplkc-d2', 'P3') is None           # a draw: megamat on T only
    name = f'stage__E188__{arm}'
    assert S.parse_stage(name) == ('E188', arm, None)
    assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
    assert S.wirings('E188', arm) == S.wirings()


def test_e191_loader_passes_the_arm_and_the_tag(monkeypatch):
    """E191's source reads an arm of wave A (its `A_ARMS`, read on the APL16 input under one APL) through its
    `load_run`, by the read tag of the context 'F' on the APL16 panel; None where no read is saved (S's four wirings), so
    each arm draws on T's four; it refuses its megamat arms, read tags and other names."""
    import re
    from experiments import E191_apl_output_maps as E
    T = ('P3', 'P4', 'M2', 'M3')
    seen = []
    monkeypatch.setattr(E, 'load_run',
                        lambda tag: seen.append(tag) or ('run' if tag.rsplit('_', 1)[1] in T else None))
    load_e191 = S.SOURCES['E191']
    assert load_e191('P4-cb', 'P3') == 'run'
    assert load_e191('S-b', 'M3') == 'run'
    assert seen == ['F-P4-cb_apl16_P3', 'F-S-b_apl16_M3']
    assert load_e191('H-c', 'real') is None
    assert E.A_ARMS == ('P2-cb', 'P4-c', 'P4-cb', 'H-c', 'S-b', 'S-cb')
    for arm in E.A_ARMS:
        assert [w for w in S.wirings('E191', arm) if load_e191(arm, w) is not None] == list(T)
    for bad in ('D-c', 'P4-b', 'H-cb', 'base', 'F-P4-cb', 'P4-cb_apl16_P3', 'family'):
        with pytest.raises(ValueError):
            load_e191(bad, 'P3')
    for arm in E.A_ARMS:
        name = f'stage__E191__{arm}'
        assert S.parse_stage(name) == ('E191', arm, None)
        assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
        assert S.wirings('E191', arm) == S.wirings()


def test_e192_loader_passes_the_pairs_and_draws_by_their_tags(monkeypatch):
    """E192's source reads a pair of a point and a base ('F-J', 'F-B', 'A1-J', 'A1-B') or a label draw at the family
    ('F-Jd1', ...) through its `load_run`, by its read tag on the APL16 panel ('<base>-<E190 label>_apl16_<wiring>');
    None where no read is saved (S's four wirings, for the draws); it refuses a draw at the fitted model, a bare key, a
    part D name, the family and a read tag."""
    import re
    from experiments import E192_fitted_gains_panels as E
    seen = []
    monkeypatch.setattr(E, 'load_run', lambda tag: seen.append(tag) or (None if tag.endswith('_real') else 'run'))
    load_e192 = S.SOURCES['E192']
    assert load_e192('F-J', 'P3') == 'run'
    assert load_e192('A1-B', 'real') is None
    assert load_e192('F-Jd1', 'M3') == 'run'
    assert seen == ['F-E190f-joint-s3-free-x0p5_apl16_P3', 'A1-E190f-aplbouton-s2-free-x0p5_apl16_real',
                    'F-E190l-joint-s3-free-x0p5-d1_apl16_M3']
    pairs, draws = ('F-J', 'F-B', 'A1-J', 'A1-B'), ('F-Jd1', 'F-Jd2', 'F-Bd1', 'F-Bd2')
    for arm in pairs + draws:
        assert load_e192(arm, 'M2') == 'run'
        name = f'stage__E192__{arm}'
        assert S.parse_stage(name) == ('E192', arm, None)
        assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
        assert S.wirings('E192', arm) == S.wirings()
    for bad in ('A1-Jd1', 'J', 'Fk1-D-c', 'family', 'F-E190f-joint-s3-free-x0p5_apl16_P3'):
        with pytest.raises(ValueError):
            load_e192(bad, 'P3')


def test_e193_loader_passes_the_writeup_names_by_their_tags(monkeypatch):
    """E193's source reads a write-up name of its score ('<context>-<label>': the fits' points at the family and the
    points read at the fitted model) through its `load_run`, by its read tag on the APL16 panel; None where no read is
    saved; it refuses part G's arms, the family, a bare label, a permuted fit's label and a read tag. The score is
    planted, so that no test reads the shared directory."""
    import re
    from experiments import E193_pooled_glomerulus_gains as E
    labels = ('E193f-Pb-s1-free-x2', 'E193f-Pb-s1-ridge-x2', 'E193f-Pk-s2-free-x1', 'E193f-Pk-s1-ridge-x1',
              'E193f-Pbk-s2-free-x0p5', 'E193f-Pbk-s1-ridge-x2')
    score = {'points': [{'name': f'F-{lab}', 'label': lab, 't_read': True} for lab in labels]
             + [{'name': 'F-E193f-Pbk-pA-s1-free-x2', 'label': 'E193f-Pbk-pA-s1-free-x2', 't_read': False}],
             'fitted_model': [{'name': 'A1-E193f-Pbk-s2-free-x0p5', 'label': 'E193f-Pbk-s2-free-x0p5'},
                              {'name': 'A1-E193f-Pb-s1-free-x2', 'label': 'E193f-Pb-s1-free-x2'}]}
    monkeypatch.setattr(S, '_e193_score', lambda: score)
    seen = []
    monkeypatch.setattr(E, 'load_run', lambda tag: seen.append(tag) or (None if tag.endswith('_M1') else 'run'))
    load_e193 = S.SOURCES['E193']
    assert load_e193('F-E193f-Pb-s1-free-x2', 'P3') == 'run'
    assert load_e193('A1-E193f-Pbk-s2-free-x0p5', 'real') == 'run'
    assert load_e193('F-E193f-Pk-s2-free-x1', 'M1') is None
    assert seen == ['F-E193f-Pb-s1-free-x2_apl16_P3', 'A1-E193f-Pbk-s2-free-x0p5_apl16_real',
                    'F-E193f-Pk-s2-free-x1_apl16_M1']
    arms = [f'F-{lab}' for lab in labels] + ['A1-E193f-Pbk-s2-free-x0p5', 'A1-E193f-Pb-s1-free-x2']
    assert sorted(S._e193_names()) == sorted(arms)
    for arm in arms:
        assert load_e193(arm, 'M2') == 'run'
        name = f'stage__E193__{arm}'
        assert S.parse_stage(name) == ('E193', arm, None)
        assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
        assert S.wirings('E193', arm) == S.wirings()
    for bad in ('Fk0p5-D-c', 'family', 'E193f-Pb-s1-free-x2', 'F-E193f-Pbk-pA-s1-free-x2',
                'F-E193f-Pb-s1-free-x2_apl16_P3'):
        with pytest.raises(ValueError):
            load_e193(bad, 'P3')


def test_e195_loader_passes_the_read_sets_by_their_tags(monkeypatch):
    """E195's source reads a read set's name ('<base>-<arm>': its `name_of`, the three drives at the fitted model and at
    the family) through its `load_run`, by its read tag on the APL16 panel; None where no read is saved (here
    'A1-S' on 'P3': the screen read the hemibrain's wiring and M1 alone); it refuses part I's identity reads
    ('A1-base', 'F-base'), 'family', a bare arm and a read tag. `load_run` is planted, so that no test reads the
    shared directory."""
    import re
    from experiments import E195_apl_drive_stages as E
    seen = []
    monkeypatch.setattr(E, 'load_run', lambda tag: seen.append(tag) or (None if tag == 'A1-S_apl16_P3' else 'run'))
    load_e195 = S.SOURCES['E195']
    assert load_e195('A1-Sb', 'P3') == 'run'
    assert load_e195('F-S', 'real') == 'run'
    assert load_e195('A1-S', 'P3') is None
    assert seen == ['A1-Sb_apl16_P3', 'F-S_apl16_real', 'A1-S_apl16_P3']
    arms = ('A1-S', 'A1-Sb', 'A1-C', 'F-S', 'F-Sb', 'F-C')
    for arm in arms:
        assert load_e195(arm, 'M1') == 'run'
        name = f'stage__E195__{arm}'
        assert S.parse_stage(name) == ('E195', arm, None)
        assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
        assert S.wirings('E195', arm) == S.wirings()
    for bad in ('A1-base', 'F-base', 'family', 'Sb', 'A1-Sb_apl16_P1'):
        with pytest.raises(ValueError):
            load_e195(bad, 'P3')


def test_e198_loader_passes_the_accommodation_arm(monkeypatch):
    """E198's source reads its one arm with APL16 reads, E181's accommodation at 3141 ('BK-a3141-g1-a500t'), through its
    `load_arm_run` with the arm as its registered name ('E198:<arm>@record'), on the APL16 panel, on E136's eight
    wirings; None where no read is saved; it refuses part B's model flies ('family-f0'), the bases, E181's other arms,
    the registered name itself and a read tag. `load_arm_run` is planted, so that no test reads the shared directory."""
    import re
    from experiments import E198_pulse_bar_panels as E
    seen = []
    monkeypatch.setattr(E, 'load_arm_run',
                        lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or (None if pt.wiring == 'M9' else 'run'))
    load_e198 = S.SOURCES['E198']
    assert load_e198('BK-a3141-g1-a500t', 'P3') == 'run'
    assert load_e198('BK-a3141-g1-a500t', 'real') == 'run'
    assert load_e198('BK-a3141-g1-a500t', 'M9') is None
    assert seen == [('E198:BK-a3141-g1-a500t@record', 'apl16', 'P3'),
                    ('E198:BK-a3141-g1-a500t@record', 'apl16', 'real'),
                    ('E198:BK-a3141-g1-a500t@record', 'apl16', 'M9')]
    name = 'stage__E198__BK-a3141-g1-a500t'
    assert S.parse_stage(name) == ('E198', 'BK-a3141-g1-a500t', None)
    assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)
    assert S.wirings('E198', 'BK-a3141-g1-a500t') == S.wirings()
    for bad in ('family-f0', 'family', 'fitted', 'BK-a3141-g1', 'BK-a3141-g1-dep0.03',
                'E198:BK-a3141-g1-a500t@record', 'BK-a3141-g1-a500t_apl16_P3'):
        with pytest.raises(ValueError):
            load_e198(bad, 'P3')


def test_e170_loader_passes_the_point(monkeypatch):
    """E170's source reads the start and the twin's point through its `load_point_run`, the arm as the experiment names
    it ('E170:<arm>'), on the APL16 panel, and refuses the arms that have no APL16 read on the pages."""
    from experiments import E170_calyx_gains_fit as E
    seen = []
    monkeypatch.setattr(E, 'load_point_run', lambda pt: seen.append((pt.arm, pt.panel, pt.wiring)) or 'run')
    assert S.SOURCES['E170']('twin', 'P2') == 'run'
    assert S.SOURCES['E170']('start', 'M3') == 'run'
    assert seen == [('E170:twin', 'apl16', 'P2'), ('E170:start', 'apl16', 'M3')]
    for bad in ('con', 'perm', 'E170:twin'):
        with pytest.raises(ValueError):
            S.SOURCES['E170'](bad, 'P2')


def test_names_are_ascii_file_names():
    """Every source's arms as the templates name them make file names of letters, digits, '_', '-' and '.' only."""
    import re
    for name in ('stage__E141__D1.8_inhadd1000', 'stage__E144__L_D5.8__real', 'stage__E149__A1e46',
                 'stage__E158__a1000_k5p832_b1', 'stage__E102__gain_fixed', 'stage__E162__U0.3',
                 'stage__E167__DA0-D5.8', 'stage__E167__R-KS-D5.8', 'stage__E171__F-N_x4',
                 'stage__E171__K-N_x1000', 'stage__E170__start', 'stage__E170__twin',
                 'stage__E181__fitted-dep0.01-r0.2', 'stage__E181__BK-a3141-g1-dep0.03',
                 'stage__E181__fitted-dep0.01-ceil3-p05',
                 'stage__E183__F-E-aplkc-x2', 'stage__E183__F-E-aplbouton-x2', 'stage__E184__sparse',
                 'stage__E186__Vf-B', 'stage__E186__C100', 'stage__E186__N2-A',
                 'stage__E188__F-C-aplkc-d2', 'stage__E191__P4-cb', 'stage__E191__S-b', 'stage__E192__A1-J',
                 'stage__E192__F-Jd1', 'stage__E193__F-E193f-Pb-s1-free-x2',
                 'stage__E193__A1-E193f-Pbk-s2-free-x0p5', 'stage__E195__A1-Sb', 'stage__E195__F-S'):
        S.parse_stage(name)
        assert re.fullmatch(r'[A-Za-z0-9_.-]+', name)


def test_button_labels():
    t = '\n'.join([
        '| change | value | APL16 distance matrices |',
        '|---|---|---|',
        f'| the drive at 0.5 | 1 | !button[matrices]({M}stage__E161__D1.png) |',
        f'| two exponents | 2 | !button[exponent 1]({M}stage__E161__T1.png) !button[exponent 2]({M}stage__E161__T2.png) |',
        '',
        '| reading | the flies | the best family |',
        '|---|---|---|',
        f'| APL16 distance matrices | !button[KC data]({M}data.png) | !button[matrices]({M}stage__E136__family.png) |',
    ])
    lab = S.button_labels(t)
    assert lab['stage__E161__D1'] == 'the drive at 0.5'
    assert lab['stage__E161__T1'] == 'two exponents: exponent 1'
    assert lab['stage__E136__family'] == 'the best family'
    assert lab['data'] == 'the flies: KC data'


def test_button_labels_repeated_and_merged_rows():
    """Where a table's first cells repeat, the second cell goes beside the first; an empty first cell carries the one
    above (a first column merged down); placeholders are filled, or dropped where they do not resolve."""
    t = '\n'.join([
        '| calyx | additive term | value | APL16 distance matrices |',
        '|---|---|---|---|',
        f"| the family's | 100 | 1 | !button[matrices]({M}stage__E139__F_inhadd100.png) |",
        f"| the family's | 314 | 2 | !button[matrices]({M}stage__E139__F_inhadd314.png) |",
        f"| the fit's bouton scale | {{{{data:no_such_key ~ .0f}}}} | 3 | !button[matrices]({M}stage__E139__B_inhadd314.png) |",
        '',
        '| fit | loss | APL16 distance matrices |',
        '|---|---|---|',
        f"| the first fit | the fits' own loss | !button[matrices]({M}stage__E136__A1.png) |",
        f"|  | strength and sharing together | !button[matrices]({M}stage__E149__A1e46.png) |",
        f"| both exchanged | the fits' own loss | !button[matrices]({M}stage__E145__X.png) |",
    ])
    lab = S.button_labels(t, fill=True)
    assert lab['stage__E139__F_inhadd100'] == "the family's, additive term 100"
    assert lab['stage__E139__F_inhadd314'] == "the family's, additive term 314"
    assert lab['stage__E139__B_inhadd314'] == "the fit's bouton scale"
    assert lab['stage__E136__A1'] == 'the first fit'
    assert lab['stage__E149__A1e46'] == 'the first fit, strength and sharing together'
    assert lab['stage__E145__X'] == 'both exchanged'


def test_make_figures_keeps_drawn_stage_figures(tmp_path, monkeypatch):
    """A stage-target figure drawn once is not drawn again (no saved run is read), whatever its label; `redraw` draws it;
    the KC data's figure is drawn every time."""
    from kcq import apl_effect as A
    monkeypatch.setattr(A, 'OUT', tmp_path)
    monkeypatch.setattr(S, 'STAGE_INDEX', tmp_path / 'matrices' / 'stage_figures.json')
    drawn = []

    def fake_draw(name, label, data_on, data_off, by_variant):
        drawn.append(name)
        out = tmp_path / 'matrices' / f'{name}.png'
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(b'png')
        if name.startswith(S.STAGE_PREFIX):
            S._index_put(name, label, ['real'])
        return out

    monkeypatch.setattr(S, 'draw_button', fake_draw)
    monkeypatch.setattr(S.H, 'yang_mean_rdm', lambda which: None)
    t = tmp_path / 't.md'
    t.write_text('\n'.join(['| model | APL16 distance matrices |', '|---|---|',
                            f'| the family | !button[matrices]({M}stage__E136__family.png) |',
                            f'| the flies | !button[KC data]({M}data.png) |']))
    assert S.make_figures([t]) == ['stage__E136__family', 'data']
    assert S.make_figures([t]) == ['data']
    t.write_text(t.read_text().replace('| the family |', '| the best family |'))
    assert S.make_figures([t]) == ['data']
    assert S.make_figures([t], redraw=True) == ['stage__E136__family', 'data']


@pytest.mark.parametrize('template', ['summary_template.md', 'short_template.md', 'calyx_organization_template.md'])
def test_templates_buttons_name_figures(template):
    """Every matrices button of the pages that carry them names a figure make_figures can draw: the KC data, an earlier
    experiment's `<folder>__<tag>`, or a stage-target model of a known source; a button row or column has a label."""
    from pathlib import Path
    from kcq import apl_effect as A
    text = (Path(S.__file__).parent / template).read_text()
    names = [n for _, n in A.BUTTON.findall(text)]
    assert names
    for n in names:
        if n.startswith(S.STAGE_PREFIX):
            S.parse_stage(n)
        else:
            assert n == 'data' or '__' in n, n
    assert set(S.button_labels(text)) == set(names)


def test_button_labels_columns_and_first_use():
    """A button under a column takes its headers, a spanning one first; a name keeps the label of its first button;
    a value beside a row's name is not added where the row's name is its own."""
    t = '\n'.join([
        '| | the flies {span=2} | the best family<br>model {span=2} |',
        '| stage | floor | one fly | as fitted | held |',
        '|---|---|---|---|---|',
        '| KC somata | 0.2 | 1 | 0.9 | 0.8 |',
        f'| APL16 distance matrices | !button[KC data]({M}data.png) | | !button[matrices]({M}stage__E136__family.png) | — |',
        '',
        '| arm | change | APL16 distance matrices |',
        '|---|---|---|',
        f'| the family | 0 | !button[matrices]({M}stage__E136__family.png) |',
        '| its spread | 0.02 | |',
        f'| the lower threshold | +0.068 | !button[matrices]({M}stage__E163__C1_fam.png) |',
        '| its spread | 0.03 | |',
    ])
    lab = S.button_labels(t)
    assert lab['data'] == 'the flies, floor: KC data'
    assert lab['stage__E136__family'] == 'the best family model, as fitted'
    assert lab['stage__E163__C1_fam'] == 'the lower threshold'
