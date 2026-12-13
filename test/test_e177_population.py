"""Tests of experiments/E177_population.py (E177's outcome (a) read as a population of model flies) on planted values:
a reading's rows (each wiring, their mean, the wirings' mean views), an arm against a reference, the names read for the
letter's arms at each pulse; and that the archive tool knows E177. No model is built or run, and no run is read."""
import pandas as pd
import pytest

from experiments import E177_bouton_depletion_pulses as M
from experiments import E177_population as Q

T4 = ('P3', 'P4', 'M2', 'M3')
STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')


def _sc(base: float, common: float, wirings=T4) -> dict:
    """A planted StageLoss dict: wiring i's stage error base + 0.01 i, each stage's that plus its index / 100; the
    wirings' mean views `common` at the stage error and common + index / 100 at each stage."""
    sc = {'stage_error': common, **{f'{st}_error': common + j / 100 for j, st in enumerate(STAGES)}}
    for i, w in enumerate(wirings):
        sc[f'stage_error_{w}'] = base + 0.01 * i
        sc.update({f'{st}_error_{w}': base + 0.01 * i + j / 100 for j, st in enumerate(STAGES)})
    return sc


def test_population_rows():
    rows = Q.population_rows(_sc(1.0, 0.95), STAGES, T4, pulse='flies', name='x', reading='T, held-out half')
    df = pd.DataFrame(rows).set_index('row')
    assert list(df.index) == [*T4, 'mean', 'common']
    assert df.loc['P4', 'stage'] == pytest.approx(1.01) and df.loc['M3', 'kc_soma'] == pytest.approx(1.03 + 0.03)
    assert df.loc['mean', 'stage'] == pytest.approx(1.015) and df.loc['mean', 'pn_bouton'] == pytest.approx(1.025)
    assert df.loc['common', 'stage'] == pytest.approx(0.95) and df.loc['common', 'kc_claw'] == pytest.approx(0.97)
    assert set(df.pulse) == {'flies'} and set(df.name) == {'x'} and set(df.reading) == {'T, held-out half'}


def test_compare():
    lab = 'T, held-out half'
    rows = (Q.population_rows(_sc(1.0, 0.95), STAGES, T4, pulse='flies', name='arm', reading=lab)
            + Q.population_rows(_sc(1.005, 0.97), STAGES, T4, pulse='flies', name='ref', reading=lab))
    df = pd.DataFrame(rows)
    # the arm under the reference on every wiring (each 0.005 lower), and 0.02 lower in the wirings' mean views
    c = Q.compare(df, 'arm', 'ref', lab, 'flies')
    assert c['status'] == 'read' and c['n_under'] == 4 and c['n_wirings'] == 4 and c['under'] == list(T4)
    assert c['mean_change'] == pytest.approx(-0.005) and c['common_change'] == pytest.approx(-0.02)
    assert c['common_arm'] == pytest.approx(0.95) and c['mean_ref'] == pytest.approx(1.02)
    # one wiring above: counted out of the four
    df.loc[(df.name == 'arm') & (df.row == 'M2'), 'stage'] = 2.0
    assert Q.compare(df, 'arm', 'ref', lab, 'flies')['n_under'] == 3
    # a reading or a pulse not read
    assert Q.compare(df, 'arm', 'ref', 'all eight, all flies', 'flies')['status'] == 'not read'
    assert Q.compare(df, 'arm', 'ref', lab, 'half')['status'] == 'not read'


def test_targets():
    tg = Q.targets(dict(outcome=dict(letter='a', arms=['fitted-dep0.01'])))
    assert set(tg) == {'flies', 'half'}
    assert tg['flies'] == {'fitted-dep0.01': dict(name='E177:fitted-dep0.01@record', base='E177:fitted@record',
                                                  family='E177:family@record')}
    assert tg['half'] == {'fitted-dep0.01-p05': dict(name='E177:fitted-dep0.01-p05@record', base='A1',
                                                     family='family')}
    c = Q.targets(dict(outcome=dict(arms=['calyx1000-dep0.03'])))
    assert c['half']['calyx1000-dep0.03-p05']['base'] == 'F_inhadd1000'
    assert Q.targets(dict(outcome=dict(letter='c', arms=[]))) == {'flies': {}, 'half': {}}


def test_readings_and_code_state():
    assert [r[1] for r in Q.READINGS] == ['held', None] and [r[2] for r in Q.READINGS] == ['T', 'all']
    # kept out of E177's read path
    assert Q.SCRIPT not in M.CODE_FILES


def test_archive_registers_e177():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[M.EXPERIMENT] == ('variants.csv',)
    assert M.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[M.EXPERIMENT]
    # the depletion's two parameters are among params.csv's columns
    assert {'bouton_ves_p', 'bouton_tau_r', 'pulse'} <= set(A.PARAM_COLS)
