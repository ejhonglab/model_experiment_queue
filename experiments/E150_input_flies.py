#!/usr/bin/env python3
"""E150's input flies of validation2 and the mixtures, their lock section and identities, and part B's score (atlas's
part of what each panel's flies can decide about the calyx and about the additive term of the antennal lobe's
normalization; experiment_priorities.md, E150; planned by a Fable subagent, claude-fable-5-2, spawned from viki
2026-11-28 11:55; moved in by viki under the idle-host rule 2026-11-28 12:13). The lock, part A and the score are
disco's (experiments/E150_heldout_panels_calyx.py), the reads hal's (experiments/E150_reads.py).

An input fly (the entry's definition, E147's by E85's rule): the lab's input of the panel plus the fly's reproducible
deviation where the fly measured the entry, the lab's value elsewhere. Here, per panel:
- 'validation2': olfdb dataset 4's six ORN flies (E134's copy, data/stage_populations/sources/olfdb/ds4_long.csv), its
  validation2 panel's 22 odors, against the lab's validation2 input (E134's `panel_input('validation2')`, E107's);
- 'mixtures': olfdb dataset 5's nine ORN flies (ds5_long.csv), each recorded on both mixture panels (kmix and cmix,
  odor2 'solvent' only, names by `stage_population_data._olfdb_mix_name`), against the lab's mixture input (E134's
  `panel_input('mixtures')`, pyolfsysm's `natmix_orn_deltas()` on the panels' 16 stimuli, the two panels in one run).
E85's rule, recomputed for each set of flies:
- each fly's dF/F divided by its largest |trial mean| over all its panels and ROIs (the diagnostics included) and
  multiplied by pyolfsysm's average largest (E85's `avg_flymax`, 'to-avg-max');
- one slope to spike deltas for the set: the least-squares slope through the origin of the lab's input of the panel
  on the flies' mean over the panel's odors and the lab input's 36 glomeruli (its R² reported; E85: R² checked against
  0.999, the regression's slope used either way);
- the reliability r_g of each glomerulus (E85's `trial_stats`: one minus the variance of a trial mean over the variance
  across flies of the trial means, pooled over the panel's odors, clipped to [0, 1]), times E85's common factor, 1
  (E85's check of it is on six megamat pairs, which these panels do not have; E85 found it at 1);
- the deviation of a fly on an entry ('repro', DEVIATION): r_g times its trial mean minus the mean over the flies that
  have the entry; 0 where it did not measure the entry; so the mean over the flies of their inputs is the lab's input
  wherever the mean of the flies is the lab's (checked, `identities`). 'measured' (no reliability factor), 'permuted'
  (E85's) and 'zero' as in E147.

The interface for hal's runner (the same calls as E147's, with these panels; 'megamat' and 'apl16' are E147's own and
pass through to it): `input_flies(panel)`, `lab_input(panel)`, `input_fly(fly, panel, variant)`,
`input_flies_inputs(panel, variant)`, `zero_deviation_input(panel)` and `deviations(panel, variant)`, with `fly_key`
/ `fly_label` per panel. The flies are labelled f0, f1, ... per panel in the order of (date, fly number); the label is
only unique within a panel.

The lock section (`lock_section()`, for disco's lock): per panel the flies (labels and keys), the source file's sha256,
the odors and glomeruli, the slope with its R², every r_g, the common factor, and every input fly's input as E77's
`frame_sha256`. `identities()` checks what step 5 presumes and what the lock fixes before any read.

Usage (from the repository root): `./venv/bin/python -u experiments/E150_input_flies.py --part section` prints the lock
section; `--part identities` the identities.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E150_heldout_panels_calyx'
PANELS: Tuple[str, ...] = ('validation2', 'mixtures')
E147_PANELS: Tuple[str, ...] = ('megamat', 'apl16')
# per panel: the olfdb dataset, the olfdb panels the flies' trials are taken from, and the number of flies
DATASETS: Dict[str, int] = {'validation2': 4, 'mixtures': 5}
OLFDB_PANELS: Dict[str, Tuple[str, ...]] = {'validation2': ('validation2',), 'mixtures': ('kmix', 'cmix')}
N_FLIES: Dict[str, int] = {'validation2': 6, 'mixtures': 9}
# E85's common factor on the reliabilities (its part A check, on six megamat pairs, found 1; not checkable here)
COMMON_FACTOR = 1.0
DEVIATION = 'repro'
VARIANT_MEASURED = 'measured'
VARIANT_PERMUTED = 'permuted'
DEVIATION_VARIANTS: Tuple[str, ...] = (DEVIATION, VARIANT_MEASURED, VARIANT_PERMUTED, 'zero')
# E85's R² check on the slope's regression
R2_CHECK = 0.999
# the mean over the flies of their inputs against the lab's input: the largest difference, as a share of the lab
# input's largest |entry|, that `identities` calls the lab's input (the lab's input is the flies' mean through one slope
# only if R² is 1)
MEAN_TOL = 1e-9


def olfdb_path(panel: str) -> Path:
    """E134's copy of the panel's olfdb dataset (ds<k>_long.csv in data/stage_populations/sources/olfdb/)."""
    return H.shared_dir() / 'data' / 'stage_populations' / 'sources' / 'olfdb' / f'ds{DATASETS[panel]}_long.csv'


def _check_panel(panel: str) -> None:
    if panel not in PANELS:
        raise ValueError(f'{panel=} not in {PANELS}')


def lab_input(panel: str) -> pd.DataFrame:
    """The lab's input of a panel, glomeruli x stimuli, exactly as E134's and E136's held runs had it (E134's
    `panel_input`); 'megamat' and 'apl16' as E147's `lab_input`."""
    if panel in E147_PANELS:
        from experiments import E147_megamat_input_flies as M
        return M.lab_input(panel)
    _check_panel(panel)
    from experiments import E134_population_baseline as B
    return B.panel_input(panel)


def stimulus_name(olfdb_panel: str, odor1: str) -> str:
    """An olfdb stimulus as the lab input's abbreviation (`H.odor_abbrev` of its columns): the mixture panels through
    `stage_population_data._olfdb_mix_name` ('kmix @ 0' -> 'kmix0'), validation2 through its abbreviation and E107's
    `V2_NAMES`."""
    from data_prep import stage_population_data as D
    if olfdb_panel in ('kmix', 'cmix'):
        return D._olfdb_mix_name(odor1)
    name = odor1.split(' @ ')[0]
    return D.V2_NAMES.get(name, name)


_FLIES: Dict[str, dict] = {}


def orn_flies(panel: str, df: Optional[pd.DataFrame] = None) -> dict:
    """The panel's ORN flies on the lab input's glomeruli and the panel's stimuli by E85's rule (the module docstring),
    from E134's copy of its olfdb dataset (cached per panel; `df` a long table in its place, for tests, not cached).
    Returns 'keys' ('date/fly', sorted), 'labels' (f0, ...), 'odors' (the lab input's stimuli, abbreviated, in its column
    order), 'gloms', 'x' (spike-delta trials, flies x odors x glomeruli x trials, NaN where not measured), 'slope',
    'slope_r2', 'slope_r2_origin', 'fly_max', 'avg_flymax', 'repeats'."""
    if panel in E147_PANELS:
        raise ValueError(f"{panel}: E147's flies (E147's `orn_flies`)")
    _check_panel(panel)
    planted = df is not None
    if not planted and panel in _FLIES:
        return _FLIES[panel]
    from experiments import E85_orn_fly_population as E85m
    if not planted:
        df = pd.read_csv(olfdb_path(panel))
    lab = lab_input(panel)
    gloms = [str(g) for g in lab.index]
    odors = [H.odor_abbrev(c) for c in lab.columns]
    if len(set(odors)) != len(odors):
        raise RuntimeError(f"{panel}: the lab input's stimuli are not unique by abbreviation")
    keys = sorted({(str(d), int(f)) for d, f in zip(df.date, df.fly_num)})
    kstr = [f'{d}/{f}' for d, f in keys]
    df = df.assign(fly=[keys.index((str(d), int(f))) for d, f in zip(df.date, df.fly_num)])
    # to-avg-max over all the fly's panels and ROIs (E85's and E147's)
    tm = df.groupby(['fly', 'panel', 'odor1', 'roi']).value.mean()
    fly_max = tm.abs().groupby(level='fly').max().reindex(range(len(keys))).to_numpy(dtype=float)
    d = df[df.panel.isin(OLFDB_PANELS[panel])]
    if 'odor2' in d.columns:
        d = d[d.odor2.astype(str) == 'solvent']
    d = d.assign(odor=[stimulus_name(p, o) for p, o in zip(d.panel, d.odor1)])
    d = d[d.odor.isin(odors) & d.roi.astype(str).isin(gloms)]
    if set(d.odor) != set(odors):
        raise RuntimeError(f'olfdb dataset {DATASETS[panel]}: missing {sorted(set(odors) - set(d.odor))}')
    dup = d.duplicated(['fly', 'odor', 'roi', 'repeat'])
    if dup.any():
        raise RuntimeError(f'{panel}: a fly has a stimulus twice: {d[dup][["fly", "panel", "odor1"]].drop_duplicates()}')
    reps = sorted(d['repeat'].unique())
    x = np.full((len(keys), len(odors), len(gloms), len(reps)), np.nan)
    x[d.fly.to_numpy(), np.array([odors.index(o) for o in d.odor]), np.array([gloms.index(str(g)) for g in d.roi]),
      np.array([reps.index(r) for r in d['repeat']])] = d.value.to_numpy(dtype=float)
    A = E85m.avg_flymax()
    x = x / fly_max[:, None, None, None] * A
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        Mx = np.nanmean(np.nanmean(x, axis=3), axis=0)          # odors x glomeruli
    labT = lab.T.to_numpy(dtype=float)
    ok = ~np.isnan(Mx)
    a, b = Mx[ok], labT[ok]
    slope = float((a @ b) / (a @ a))
    res = b - slope * a
    r2 = float(1.0 - (res @ res) / ((b - b.mean()) @ (b - b.mean())))
    r2o = float(1.0 - (res @ res) / (b @ b))
    out = dict(panel=panel, keys=kstr, labels=[f'f{i}' for i in range(len(keys))], odors=odors, gloms=gloms,
               x=x * slope, slope=slope, slope_r2=r2, slope_r2_origin=r2o, fly_max=fly_max, avg_flymax=A,
               repeats=[int(r) for r in reps])
    if not planted and len(keys) != N_FLIES[panel]:
        raise RuntimeError(f'olfdb dataset {DATASETS[panel]} has {len(keys)} flies, not {N_FLIES[panel]}')
    if planted:
        return out
    _FLIES[panel] = out
    return out


def input_flies(panel: str) -> List[str]:
    """The panel's input flies' labels (f0, ...; E147's for 'megamat' and 'apl16')."""
    if panel in E147_PANELS:
        from experiments import E147_megamat_input_flies as M
        return M.input_flies(panel)
    return list(orn_flies(panel)['labels'])


def fly_key(fly: str, panel: str) -> str:
    """An input fly's olfdb key ('2023-11-19/1', ...) from its label or the key itself."""
    F = orn_flies(panel)
    if fly in F['labels']:
        return F['keys'][F['labels'].index(fly)]
    if fly in F['keys']:
        return fly
    raise ValueError(f'{fly!r} is not an input fly of {panel}')


def fly_label(fly: str, panel: str) -> str:
    """An input fly's label (f0, ...) from its label or its olfdb key."""
    F = orn_flies(panel)
    return F['labels'][F['keys'].index(fly_key(fly, panel))]


def reliabilities(panel: str, F: Optional[dict] = None) -> np.ndarray:
    """r_g of each glomerulus (E85's `trial_stats`, pooled over the panel's stimuli), times COMMON_FACTOR, clipped to
    [0, 1]."""
    from experiments import E85_orn_fly_population as E85m
    F = orn_flies(panel) if F is None else F
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        r_g = E85m.trial_stats(F['x'])['r_g']
    return np.clip(COMMON_FACTOR * r_g, 0.0, 1.0)


def deviations(panel: str, variant: str = DEVIATION, F: Optional[dict] = None) -> np.ndarray:
    """flies x stimuli x glomeruli deviations to add to `lab_input(panel)` (its column and row order; 0 where a fly did
    not measure an entry; the sum over the flies 0 on every entry): 'repro' r_g times the trial mean minus the mean over
    the flies that have the entry; 'measured' without r_g; 'permuted' E85's (each fly's 'repro' deviations permuted
    over its measured glomeruli within each stimulus, seeded by the fly's index, and re-centred); 'zero' all 0. For
    'megamat' and 'apl16', E147's `deviations`."""
    if panel in E147_PANELS:
        from experiments import E147_megamat_input_flies as M
        return M.deviations(panel, variant)
    from experiments import E85_orn_fly_population as E85m
    F = orn_flies(panel) if F is None else F
    if variant == 'zero':
        return np.zeros(F['x'].shape[:3])
    if variant not in (DEVIATION, VARIANT_MEASURED, VARIANT_PERMUTED):
        raise ValueError(f'{variant=}')
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        st = E85m.trial_stats(F['x'])
    if variant == VARIANT_MEASURED:
        return st['D']
    d = reliabilities(panel, F)[None, None, :] * st['D']
    if variant == VARIANT_PERMUTED:
        return E85m.recenter(E85m.permute_deviations(d, st['measured']), st['measured'])
    return d


def input_fly(fly: str, panel: str, variant: str = DEVIATION, F: Optional[dict] = None) -> pd.DataFrame:
    """Input fly `fly`'s model input on `panel`: `lab_input(panel)` (same index, columns and dtypes) plus the fly's
    deviation of `variant` where measured, the lab's value elsewhere. `fly` is a label (f0, ...) or an olfdb key. Pass
    it to E134's `build_family(..., orn=...)` and E77's `hold_rates` in place of the panel's input. 'megamat' and
    'apl16' are E147's `input_fly`."""
    if panel in E147_PANELS:
        from experiments import E147_megamat_input_flies as M
        return M.input_fly(fly, panel, variant)
    f = (orn_flies(panel)['labels'].index(fly_label(fly, panel)) if F is None else F['labels'].index(fly))
    lab = lab_input(panel)
    dev = deviations(panel, variant, F)[f]
    out = lab.astype(float).copy()
    out.iloc[:, :] = lab.to_numpy(dtype=float) + dev.T
    return out


def input_flies_inputs(panel: str, variant: str = DEVIATION) -> Dict[str, pd.DataFrame]:
    """{label: `input_fly(label, panel, variant)`} for the panel's input flies."""
    return {f: input_fly(f, panel, variant) for f in input_flies(panel)}


def zero_deviation_input(panel: str) -> pd.DataFrame:
    """`input_fly`'s construction with every deviation 0: equal to `lab_input(panel)` (checked), for the runner's
    identity (an input fly with no deviation reproduces the saved held run with 0 differing counts)."""
    if panel in E147_PANELS:
        from experiments import E147_megamat_input_flies as M
        return M.zero_deviation_input(panel)
    out = input_fly(input_flies(panel)[0], panel, 'zero')
    lab = lab_input(panel)
    if not (out.to_numpy(dtype=float) == lab.to_numpy(dtype=float)).all() or not out.index.equals(lab.index) \
            or not out.columns.equals(lab.columns):
        raise RuntimeError(f'{panel}: the zero-deviation input differs from the lab input')
    return out


def frame_sha256(df: pd.DataFrame) -> str:
    """E77's `frame_sha256` (the reads' input_sha256)."""
    from experiments.E77_input_screen import frame_sha256 as f
    return f(df)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def n_measured(F: dict) -> np.ndarray:
    """The number of (stimulus, glomerulus) entries each fly measured."""
    return (~np.isnan(F['x'])).any(axis=3).sum(axis=(1, 2))


def lock_section(panels: Sequence[str] = PANELS) -> dict:
    """The input flies' part of E150's lock, per panel: the rule, the olfdb dataset with its copy's path and sha256, the
    olfdb panels, the flies (labels and keys), the stimuli and glomeruli, the slope with its R² (and E85's 0.999 check),
    the avg_flymax, every glomerulus's r_g and the common factor, the number of entries each fly measured, and every
    input fly's 'repro' input as E77's `frame_sha256` (with the zero-deviation input's beside)."""
    out = {}
    for panel in panels:
        F = orn_flies(panel)
        r = reliabilities(panel)
        path = olfdb_path(panel)
        out[panel] = dict(
            rule=("E85's 'repro' by E147's construction: the lab's input plus r_g times the fly's trial mean minus the "
                  "mean over the flies that have the entry, the fly's dF/F scaled to-avg-max and by one slope through "
                  "the origin for the set; common factor 1"),
            dataset=DATASETS[panel], source=str(path.relative_to(H.shared_dir())), source_sha256=sha256_file(path),
            olfdb_panels=list(OLFDB_PANELS[panel]), flies=dict(zip(F['labels'], F['keys'])), odors=F['odors'],
            gloms=F['gloms'], slope=F['slope'], slope_r2=F['slope_r2'], slope_r2_origin=F['slope_r2_origin'],
            r2_check=R2_CHECK, r2_passes=bool(F['slope_r2'] >= R2_CHECK), avg_flymax=float(F['avg_flymax']),
            fly_max_dff=dict(zip(F['labels'], [float(v) for v in F['fly_max']])),
            r_g=dict(zip(F['gloms'], [float(v) for v in r])), common_factor=COMMON_FACTOR,
            n_entries_measured=dict(zip(F['labels'], [int(n) for n in n_measured(F)])),
            lab_input_sha256=frame_sha256(lab_input(panel)),
            inputs_sha256={f: frame_sha256(input_fly(f, panel)) for f in F['labels']},
            zero_deviation_sha256=frame_sha256(zero_deviation_input(panel)))
    return out


def identities(panels: Sequence[str] = PANELS) -> dict:
    """What step 5 presumes and the lock fixes, per panel: the zero-deviation input is the lab's input bitwise; the
    deviations sum to 0 over the flies on every entry; the mean over the flies of their 'repro' inputs is the lab's
    input (largest difference against the lab input's largest |entry|, within MEAN_TOL); every fly measured at least
    one entry; the slope's R² beside E85's 0.999. 'passed' is all but the R² (reported, as E85 did)."""
    out = {}
    for panel in panels:
        F = orn_flies(panel)
        lab = lab_input(panel).to_numpy(dtype=float)
        zero = zero_deviation_input(panel).to_numpy(dtype=float)
        dev = deviations(panel)
        mean = np.mean([input_fly(f, panel).to_numpy(dtype=float) for f in F['labels']], axis=0)
        scale = float(np.abs(lab).max())
        mean_diff = float(np.abs(mean - lab).max()) / scale
        n_meas = n_measured(F)
        rec = dict(zero_is_lab=bool((zero == lab).all()), deviation_sum_max=float(np.abs(dev.sum(axis=0)).max()),
                   mean_is_lab_rel=mean_diff, mean_is_lab=bool(mean_diff <= MEAN_TOL),
                   every_fly_measured=bool((n_meas > 0).all()), n_flies=len(F['labels']), slope=F['slope'],
                   slope_r2=F['slope_r2'], r2_passes=bool(F['slope_r2'] >= R2_CHECK))
        rec['passed'] = bool(rec['zero_is_lab'] and rec['deviation_sum_max'] < 1e-8 and rec['mean_is_lab']
                             and rec['every_fly_measured'])
        out[panel] = rec
    return out


# ---------------------------------------------------------------------------
# part B's score (atlas's; filled once disco's stub names part B's points, folders and rows)

def score_part_b(reads: Optional[pd.DataFrame] = None) -> dict:
    """Part B's score per panel (validation2, the mixtures' control and kiwi panels): the population's error beside the
    wirings' at the lab's input, a model fly against the others, the spread over model flies beside the spread as
    scored, A1's change model fly by model fly, and K minus F by model fly (step 7, if run); the classes of "a fair
    stand-in" and "stands through the input flies" (E147's). Not written yet: it waits for disco's stub."""
    raise NotImplementedError("part B's score waits for disco's stub (points, folders, rows)")


def _json_default(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x))


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('section', 'identities'))
    a = ap.parse_args(argv)
    res = lock_section() if a.part == 'section' else identities()
    print(json.dumps(res, indent=1, default=_json_default), flush=True)


if __name__ == '__main__':
    main()
