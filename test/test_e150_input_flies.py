"""Tests of E150's input flies of validation2 and the mixtures on planted ORN tables (no simulation)."""
import numpy as np
import pandas as pd
import pytest

from experiments import E150_input_flies as I
from kcq import harness as H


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
