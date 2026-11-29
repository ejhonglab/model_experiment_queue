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

Part B's score (`score_part_b(lock)`, which disco's `--part score` calls; no simulation): hal's reads (disco's
`reads_table()` rows, the runs in E134's step-3 layout in disco's `run_dirs`) read at validation2's, the control
mixtures' and (beside) the kiwi mixtures' somata as E136's `score_panels` reads a held-out panel, each population of
model flies beside the wirings' mean view at the lab's input (the settings' saved runs, E143's `setting_runs`), with
E147's classes and statistics ("a fair stand-in", a model fly against the others, the terms, the paired changes and
"stands through the input flies"), the classes of E136, E139, E141, E145 and E149 recomputed with the spreads over model
flies (beside), realism per read, and the lab's input read here against E136's numbers (`reading_identity`). Its
tables are results/E150_heldout_panels_calyx/score_part_b_*.csv and score_part_b_tables.md; SCORE_B_CHOICES lists the
readings where the entry is silent.

Usage (from the repository root): `./venv/bin/python -u experiments/E150_input_flies.py --part section` prints the lock
section; `--part identities` the identities; `--part save_inputs` writes the input flies once, on atlas, to
results/E150_heldout_panels_calyx/input_flies/<panel>/ (`save_inputs`; every host's `input_fly` then reads them);
`--part reading_identity` the lab's input read as the score reads it
against E136's numbers (no part-B read needed); `--part score_b` part B's score alone (disco's `--part score` runs it
beside part A's).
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
# folders in place of the defaults (tests): 'inputs' (the saved input flies' values)
DIRS: Dict[str, Path] = {}
LOCK_COPY = H.HERE / 'experiments' / 'E150_lock.json'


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
    'apl16' are E147's `input_fly`.

    The 'repro' inputs are read from the frames atlas saved (`save_inputs`) where they exist and no `F` is given, so
    that every host runs the bytes the lock hashed (E85's least-squares slope differs in its last bit between hosts,
    and with it every input's sha256); otherwise, and for the other variants, they are built from the data
    (`computed_input_fly`)."""
    if panel in E147_PANELS:
        from experiments import E147_megamat_input_flies as M
        return M.input_fly(fly, panel, variant)
    if variant == DEVIATION and F is None and (saved_inputs_path(panel) / 'manifest.json').exists():
        return saved_input_fly(fly, panel)
    return computed_input_fly(fly, panel, variant, F)


def computed_input_fly(fly: str, panel: str, variant: str = DEVIATION, F: Optional[dict] = None) -> pd.DataFrame:
    """`input_fly` built from the data (the flies' trials by E85's rule), never from the saved values."""
    f = (orn_flies(panel)['labels'].index(fly_label(fly, panel)) if F is None else F['labels'].index(fly))
    lab = lab_input(panel)
    dev = deviations(panel, variant, F)[f]
    out = lab.astype(float).copy()
    out.iloc[:, :] = lab.to_numpy(dtype=float) + dev.T
    return out


def inputs_dir() -> Path:
    """<shared>/results/E150_heldout_panels_calyx/input_flies/ (not created): the saved input flies' values."""
    return Path(DIRS['inputs']) if 'inputs' in DIRS else H.results_dir(EXPERIMENT) / 'input_flies'


def saved_inputs_path(panel: str) -> Path:
    """The saved input flies of a panel: <inputs_dir>/<panel>/, one <fly>.parquet per 'repro' input fly (f0, ...),
    lab.parquet (the lab's input) and zero.parquet (the zero-deviation input), with manifest.json (the labels, keys,
    every frame's sha256 and every file's)."""
    return inputs_dir() / panel


def _lock_inputs_sha256(panel: str) -> Optional[Dict[str, str]]:
    """The committed lock's 'input_flies' hashes of a panel's 'repro' inputs (None without that section)."""
    if not LOCK_COPY.exists():
        return None
    sec = json.loads(LOCK_COPY.read_text()).get('input_flies') or {}
    return (sec.get(panel) or {}).get('inputs_sha256')


_MANIFESTS: Dict[str, dict] = {}


def saved_input_fly(fly: str, panel: str) -> pd.DataFrame:
    """Input fly `fly`'s saved 'repro' input (<panel>/<fly>.parquet), checked against the sha256 recorded when it was
    saved, against the committed lock's where the lock has the 'input_flies' section, and for the lab input's index and
    columns (RuntimeError on a mismatch)."""
    d = saved_inputs_path(panel)
    key = str(d)
    if key not in _MANIFESTS:
        _MANIFESTS[key] = json.loads((d / 'manifest.json').read_text())
    meta = _MANIFESTS[key]
    label = fly if fly in meta['labels'] else meta['labels'][meta['keys'].index(fly)]
    out = pd.read_parquet(d / f'{label}.parquet')
    lab = lab_input(panel)
    sha = frame_sha256(out)
    lock = _lock_inputs_sha256(panel)
    if not out.index.equals(lab.index) or not out.columns.equals(lab.columns):
        raise RuntimeError(f"{panel} {label}: the saved input's glomeruli or stimuli are not the lab input's")
    if sha != meta['sha256'][label] or (lock is not None and sha != lock.get(label)):
        raise RuntimeError(f"{panel} {label}: the saved input's sha256 differs from the one saved or the lock's")
    return out


def save_inputs(panels: Sequence[str] = PANELS, check_lock: bool = True) -> dict:
    """Writes every panel's 'repro' input flies (`computed_input_fly`), the lab's input and the zero-deviation input to
    `saved_inputs_path(panel)` as parquet, with manifest.json, once, on the host that wrote the lock (atlas). With
    `check_lock`, refuses unless every frame's sha256 is the committed lock's (and the lab's and zero input's too). An
    existing file is kept if it holds the same frame (FileExistsError if it differs). Every file is read back and its
    frame's sha256 checked."""
    out = {}
    for panel in panels:
        labels = input_flies(panel)
        frames = {f: computed_input_fly(f, panel) for f in labels}
        frames['lab'] = lab_input(panel)
        frames['zero'] = zero_deviation_input(panel)
        shas = {f: frame_sha256(x) for f, x in frames.items()}
        if check_lock:
            if not LOCK_COPY.exists():
                raise RuntimeError(f'{LOCK_COPY} is missing')
            sec = (json.loads(LOCK_COPY.read_text()).get('input_flies') or {}).get(panel) or {}
            want = dict(sec.get('inputs_sha256') or {}, lab=sec.get('lab_input_sha256'),
                        zero=sec.get('zero_deviation_sha256'))
            bad = [f for f in frames if want.get(f) != shas[f]]
            if bad:
                raise RuntimeError(f"{panel}: this host's frames {bad} are not the lock's; save them on the host that "
                                   "wrote the lock")
        d = saved_inputs_path(panel)
        d.mkdir(parents=True, exist_ok=True)
        files = {}
        for f, x in frames.items():
            path = d / f'{f}.parquet'
            if path.exists():
                if frame_sha256(pd.read_parquet(path)) != shas[f]:
                    raise FileExistsError(f'{path} holds another frame')
            else:
                x.to_parquet(path)
            if frame_sha256(pd.read_parquet(path)) != shas[f]:
                raise RuntimeError(f'{path}: the frame read back differs from the one written')
            files[f] = sha256_file(path)
        meta = dict(panel=panel, variant=DEVIATION, labels=labels, keys=[fly_key(f, panel) for f in labels],
                    sha256={f: shas[f] for f in labels}, lab_sha256=shas['lab'], zero_sha256=shas['zero'],
                    file_sha256=files, host=_host(), time=_now(), **H.code_commits())
        (d / 'manifest.json').write_text(json.dumps(meta, indent=1, default=_json_default) + '\n')
        _MANIFESTS.pop(str(d), None)
        out[panel] = dict(path=str(d), n_flies=len(labels), files=len(files))
    return out


def _host() -> str:
    import socket
    return socket.gethostname().split('.')[0]


def _now() -> str:
    import time
    return time.strftime('%Y-%m-%d %H:%M')


def input_flies_inputs(panel: str, variant: str = DEVIATION) -> Dict[str, pd.DataFrame]:
    """{label: `input_fly(label, panel, variant)`} for the panel's input flies."""
    return {f: input_fly(f, panel, variant) for f in input_flies(panel)}


def zero_deviation_input(panel: str) -> pd.DataFrame:
    """`input_fly`'s construction with every deviation 0: equal to `lab_input(panel)` (checked), for the runner's
    identity (an input fly with no deviation reproduces the saved held run with 0 differing counts)."""
    if panel in E147_PANELS:
        from experiments import E147_megamat_input_flies as M
        return M.zero_deviation_input(panel)
    out = computed_input_fly(input_flies(panel)[0], panel, 'zero')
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
            inputs_sha256={f: frame_sha256(computed_input_fly(f, panel)) for f in F['labels']},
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
        mean = np.mean([computed_input_fly(f, panel).to_numpy(dtype=float) for f in F['labels']], axis=0)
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
# part B's score (atlas's; disco's `--part score` calls `score_part_b(lock)`)

E136, E139, E141 = 'E136_stage_population_fit', 'E139_normalization_ladder', 'E141_kckc_rise_forms'
E145, E147, E149 = 'E145_stage_fit_replication', 'E147_megamat_input_flies', 'E149_two_view_picks'
# part B's readings of the somata (disco's PANELS on part B's inputs): 'stage/panel/condition' -> (input, role)
READINGS_B: Dict[str, Tuple[str, str]] = {'kc_soma/validation2/on': ('validation2', 'held out'),
                                          'kc_soma/cmix/on': ('mixtures', 'held out'),
                                          'kc_soma/kmix/on': ('mixtures', 'beside')}
# each part-B setting's runs at the lab's input (E143's saved setting) and its record in a class table (experiment, arm)
LAB_SETTING: Dict[str, str] = {'family': 'family', 'A1': 'E136:A1', 'F1000': 'E139:F_inhadd1000',
                               'K1000': 'E139:K_inhadd1000'}
SCORED_RECORD: Dict[str, Tuple[str, str]] = {'A1': (E136, 'A1'), 'F1000': (E139, 'F_inhadd1000'),
                                             'K1000': (E139, 'K_inhadd1000')}
# the class tables recomputed with the spreads over model flies (design item 10): (experiment, path under results/,
# the lock's file name, where the records are, the record's key inside each entry or None)
CLASS_TABLES_B: Tuple[Tuple[str, Tuple[str, ...], str, str, Optional[str]], ...] = (
    (E136, ('measure_strength', 'classes.json'), 'e136_classes', 'classes', None),
    (E139, ('classes.json',), 'e139_classes', 'classes', None),
    (E141, ('classes.json',), 'e141_classes', 'classes', None),
    (E145, ('classes.json',), 'e145_classes', 'cells', 'cls'),
    (E149, ('classes.json',), 'e149_classes', 'picks', 'cls'))
STAND_SE = 2.0                   # "stands through the input flies": beyond this many standard errors (E147's IMPROVE_SE)
# the views read per model fly: (name, the Score column)
VIEW_COLUMNS: Tuple[Tuple[str, str], ...] = (('strength', 'view_strength'), ('sharing', 'view_sharing'),
                                             ('breadth', 'view_breadth'), ('all_views', 'error'))
SCORE_B_CHOICES: Tuple[str, ...] = (
    "the model flies of a population are its held reads (disco's `is_held`); unheld reads are left out and counted, and "
    "a population with more than a ninth of its model flies unheld has no class (E147's `unheld_rule`); the identity "
    "fly's reads (step 5) are in no population",
    "every run is read at its KC somata as E136's `score_panels` reads a held-out panel (E134's default readings, seed "
    "index the wiring's, the same for every input fly on that wiring, against all the panel's flies by E134's "
    "`fly_reference_for`); a mixtures run is read once at both mixture panels",
    "the lab's input: each setting's saved runs on the same wirings (E143's `setting_runs`: E136's family and A1 reads "
    "on validation2 and the mixtures, E134's held mixture runs for the family, E139's reads of F and K at pn_inhadd "
    "1000); the family's populations are read on all eight wirings and, beside, on T",
    "'a fair stand-in' (E147's `stand_in_class`) on strength by odor with the spread as scored: E136's classes.json "
    "spread of the reading ('<input>/<panel>/on', the SD of the family's eight wirings at the lab's input); the views' "
    "errors beside, classing nothing",
    "a model fly against the others, the terms and the spread over model flies as E147's (`against_others`, "
    "`flies_class`, `terms`, `term_class`, the SD with ddof 1 over the population's model flies)",
    "a change paired by model fly (A1 minus the family, K minus F) on the T wirings present in both: E147's `a1_fall` "
    "numbers (the standard error the larger of that over input flies and that over wirings); it 'stands through the "
    "input flies' when its sign is the sign as scored and |mean| > 2 standard errors; no class when either population "
    "has more than a ninth unheld",
    "the verdicts as scored are the class table's comparison at the reading (E136's `compare`: 'improves', below minus "
    "twice its standard error, and 'worse_than_spread', above the spread); through the input flies the same two with "
    "the paired mean, the paired standard error and the spread as scored; a verdict 'turns' when either differs; K "
    "minus F as scored is E136's `compare` on E139's per-wiring changes of K and F (K's minus F's, the spread as scored)",
    "outcome (g): the family's eight-wiring population is not a fair stand-in at validation2's or the control "
    "mixtures' somata (the kiwi mixtures and every other population beside); outcome (h): a verdict of A1 turns at "
    "validation2's or the control mixtures' somata (the kiwi mixtures beside)",
    "the classes recomputed (a description): E147's `classes_with_spreads` on E136's, E139's, E141's, E145's (cells) and "
    "E149's (picks) records with the family's spreads over model flies at the three readings (strength, and every "
    "view for the guard), every other spread as scored ('a_heldout'); beside, E147's megamat and APL16 spreads over "
    "model flies added ('b_with_e147'); a record without any of the three readings is skipped and listed",
    "realism per read: the response rates beside the read's operating point (its frac_on_target / frac_off_target), "
    "the threshold and the APL->KC scale against the setting's own read at the lab's input on the same wiring "
    "(thr_vs_own / apl_vs_own: the row's where hal's runner writes them, else the read's fixed_thr and wAPLKC_scale over "
    "the lab run's), the largest spike counts",
)


def spread_key(reading: str) -> str:
    """E136's spread key ('<input>/<panel>/<condition>') of a part-B reading ('stage/panel/condition')."""
    _, panel, cond = reading.split('/')
    return f'{READINGS_B[reading][0]}/{panel}/{cond}'


def reading_key(reading: str) -> Tuple[str, str, str]:
    """A reading as a population key ((stage, panel, condition))."""
    s, p, c = reading.split('/')
    return s, p, c


def readings_of(inp: str) -> List[str]:
    """The part-B readings of one input."""
    return [k for k, (i, _) in READINGS_B.items() if i == inp]


def parse_b(tag: str) -> Tuple[str, str, str, str]:
    """disco's `parse_tag`: (setting, input, fly, wiring)."""
    from experiments import E150_heldout_panels_calyx as D
    return D.parse_tag(tag)


def planned_tags(setting: str, inp: str) -> set:
    """The tags disco's `planned_points` plans for a setting on an input (step 6, and step 7 where it is open; empty
    where the step is not open or the setting is not planned there), so that a population missing a planned read gets
    no class."""
    from experiments import E150_heldout_panels_calyx as D
    out = set()
    for step in (6, 7):
        try:
            pts = D.planned_points(step)
        except (RuntimeError, ValueError):
            continue
        out |= {D.point_tag(p.setting, p.input, p.fly, p.wiring) for p in pts if p.setting == setting and p.input == inp}
    return out


def part_b_points(rows: Optional[pd.DataFrame]) -> pd.DataFrame:
    """The part-B reads' rows (the last per tag) with setting, input, fly and wiring parsed from their tags (rows whose
    tag does not parse are dropped), 'step' (5 for the identity fly, 7 for step 7's settings, else 6), 'identity',
    'held' (disco's `is_held`) and 'group' '<setting>/<input>'."""
    from experiments import E150_heldout_panels_calyx as D
    cols = ['tag', 'setting', 'input', 'fly', 'wiring', 'step', 'identity', 'held', 'group']
    if rows is None or rows.empty:
        return pd.DataFrame(columns=cols)
    out = []
    for r in rows.drop_duplicates('tag', keep='last').to_dict('records'):
        try:
            setting, inp, fly, w = D.parse_tag(str(r['tag']))
        except ValueError:
            continue
        ident = fly == D.IDENTITY_FLY
        out.append(dict(r, setting=setting, input=inp, fly=fly, wiring=w,
                        step=5 if ident else 7 if setting in D.STEP7_SETTINGS else 6, identity=ident,
                        held=bool(D.is_held(r)), group=f'{setting}/{inp}'))
    return pd.DataFrame(out) if out else pd.DataFrame(columns=cols)


def run_dirs_b(r: Mapping) -> List[Path]:
    """disco's `run_dirs` of a point's row."""
    from experiments import E150_heldout_panels_calyx as D
    return D.run_dirs(int(r['step']), r['setting'], r['input'], r['wiring'], r['fly'])


def available_b(pts: pd.DataFrame) -> pd.DataFrame:
    """The points whose run is saved (its <tag>_run.json locally or in the archive)."""
    if not len(pts):
        return pts
    keep = [any((Path(d) / f"{r['tag']}_run.json").exists() for d in run_dirs_b(r)) for r in pts.to_dict('records')]
    return pts[np.asarray(keep, dtype=bool)]


def load_b(r: Mapping):
    """A part-B read's saved run (`kcq.stage_readings.SavedRun`, E134's step-3 layout in disco's `run_dirs`), or None."""
    from kcq import stage_readings as R
    try:
        return R.load_step3_run(str(r['tag']), dirs=run_dirs_b(r))
    except FileNotFoundError:
        return None


def _run_record(run) -> dict:
    rec = {}
    for c in ('on', 'off'):
        st = run.conditions[c]
        rec[f'rate_{c}'] = float((st['responses'].to_numpy(dtype=float) > 0.5).mean())
        rec[f'max_count_{c}'] = float(st['spike_counts'].to_numpy(dtype=float).max())
    rec['params'] = dict(run.info.get('params') or {})
    return rec


def _loader_b(r: Mapping, info: dict):
    """A function loading a part-B read (`load_b`) that records its rates, largest counts and parameters in `info`."""
    def load():
        run = load_b(r)
        if run is None:
            raise FileNotFoundError(r['tag'])
        info[r['tag']] = _run_record(run)
        return run
    return load


def lab_runs(setting: str, inp: str, wirings: Sequence[str]) -> Tuple[Dict[str, tuple], Dict[str, dict]]:
    """A part-B setting's saved runs at the lab's input of `inp` on `wirings` (E143's `setting_runs` of LAB_SETTING;
    missing wirings left out) as model flies of the input fly 'lab' ({'lab_<setting>_<input>_<wiring>': (wiring,
    'lab', run)}), and per wiring the run's own record (rates, largest counts, held parameters)."""
    from experiments import E143_megamat_fly_sampling as E143
    got = E143.setting_runs(E143.SETTING_BY_NAME[LAB_SETTING[setting]], inp, list(wirings))
    runs = {f'lab_{setting}_{inp}_{w}': (w, 'lab', got[w]) for w in wirings if w in got}
    return runs, {w: _run_record(got[w]) for w in wirings if w in got}


def read_panel_sides(runs: Mapping[str, Tuple[str, str, object]], readings: Sequence[str]) -> Dict[str, object]:
    """E147's `read_sides` at several panels of one input at once: each run ({tag: (wiring, input fly, SavedRun or a
    function returning it)}, a function called and its run dropped after reading) read once at its KC somata (E134's
    default readings, seed index the wiring's, all the panel's flies), one E147 `Side` per reading with flies, its
    reference E134's `fly_reference_for` (E136's `score_panels` reading of a held-out panel)."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as E136m
    from experiments import E147_megamat_input_flies as M
    from kcq import population_fit as P
    from kcq import stage_readings as R
    lock = R.require_lock()
    fc = M._fly_cache(None, ['kc_soma'])
    want = {reading_key(k): k for k in readings}
    pops: Dict[str, list] = {}
    for tag, (w, f, run) in runs.items():
        run = run() if callable(run) else run
        rd = R.read_run(run, stages=['kc_soma'], lock=lock, flies=fc, seed_index=E136m.seed_index(w))
        for k, pop in rd.populations.items():
            if k in want:
                pops.setdefault(want[k], []).append((tag, w, f, pop))
        del rd, run
    out = {}
    for name, items in pops.items():
        fl = fc.get(reading_key(name))
        if fl is None:
            continue
        _, ref, _ = B.fly_reference_for(fl, list(items[0][3].values.columns))
        arrays = P.stack_views([P.reference_views(it[3], ref) for it in items], ref)
        out[name] = M.Side(reading_key(name), ref, [it[0] for it in items], [it[1] for it in items],
                           [it[2] for it in items], arrays)
    return out


def subset_wirings(sd, wirings: Sequence[str]):
    """A `Side` restricted to `wirings`."""
    return sd.subset([w in set(wirings) for w in sd.wiring])


def _col(df: pd.DataFrame, col: str) -> pd.Series:
    return df[col] if col in df.columns else pd.Series(np.nan, index=df.index)


def population_record(name: str, reading: str, sd, lab, spread: float, guard_spread: float, n_unheld: int,
                      classed: bool = True, reasons: Sequence[str] = ()) -> Tuple[dict, pd.DataFrame]:
    """One population of model flies at one reading: per view (strength by odor, sharing, breadth, all views) the
    population's error (the model flies' mean view) beside the error of the wirings' mean view at the lab's input on
    the same wirings (`lab`, a `Side` of the lab runs, or None), each model fly's error (mean, min, max), the spread
    over model flies beside the lab wirings' spread, the terms and a model fly against the others; the classes on
    strength ('a fair stand-in' with the spread as scored, the input-fly term, the model flies), none where `classed`
    is False, `reasons` are given, the lab is missing, or more than a ninth of the model flies are unheld. Returns
    (the row, the per-model-fly rows)."""
    from experiments import E147_megamat_input_flies as M
    each, oth = M.side_scores(sd), M.against_others(sd)
    pop = M.population_score(sd)
    has_lab = lab is not None and len(lab) > 0
    lab_each = M.side_scores(lab) if has_lab else pd.DataFrame()
    labpop = M.population_score(lab) if has_lab else pd.Series(dtype=float)
    ws = [w for w in M.WIRINGS if w in set(sd.wiring)]
    no_class = bool(M.unheld_rule(n_unheld, len(sd) + n_unheld) or not classed or list(reasons))
    rec = dict(population=name, reading=reading, role=READINGS_B[reading][1], n_model_flies=len(sd),
               n_unheld=int(n_unheld), n_input_flies=len(set(sd.fly)), wirings=' '.join(ws),
               lab_wirings=' '.join(w for w in M.WIRINGS if has_lab and w in set(lab.wiring)), no_class=no_class,
               no_class_reasons='; '.join(reasons))
    for vname, col in VIEW_COLUMNS:
        e, o = _col(each, col), _col(oth, col)
        tm = M.terms(M.table_of(e, sd))
        le = _col(lab_each, col) if has_lab else pd.Series(dtype=float)
        pv = float(pop.get(col, np.nan))
        lv = float(labpop.get(col, np.nan)) if has_lab else np.nan
        rec.update({
            f'{vname}_population': pv, f'{vname}_lab_common': lv, f'{vname}_population_minus_lab': pv - lv,
            f'{vname}_mean_model_fly': float(e.mean()), f'{vname}_min_model_fly': float(e.min()),
            f'{vname}_max_model_fly': float(e.max()), f'{vname}_lab_mean_wiring': float(le.mean()) if len(le) else np.nan,
            f'{vname}_spread_model_flies': float(e.std(ddof=1)) if e.notna().sum() > 1 else np.nan,
            f'{vname}_spread_wirings_lab': float(le.std(ddof=1)) if le.notna().sum() > 1 else np.nan,
            f'{vname}_term_input_fly': tm['input_fly'], f'{vname}_term_wiring': tm['wiring'],
            f'{vname}_term_remainder': tm['remainder'], f'{vname}_term_ratio': tm['ratio'],
            f'{vname}_terms_complete': tm['complete'], f'{vname}_against_others_mean': float(o.mean()),
            f'{vname}_against_others_min': float(o.min()), f'{vname}_against_others_max': float(o.max())})
    rec.update(spread_as_scored=float(spread), spread_as_scored_all_views=float(guard_spread))
    rec.update(stand_in='no class' if no_class or not has_lab else
               M.stand_in_class(rec['strength_population'], rec['strength_lab_common'], spread),
               input_fly_term='no class' if no_class or not rec['strength_terms_complete'] else
               M.term_class(rec['strength_term_ratio']),
               model_flies='no class' if no_class else M.flies_class(rec['strength_against_others_mean']))
    per = pd.DataFrame(dict(population=name, reading=reading, tag=sd.tags, wiring=sd.wiring, fly=sd.fly,
                            **{v: _col(each, c).to_numpy(dtype=float) for v, c in VIEW_COLUMNS},
                            against_others_strength=_col(oth, 'view_strength').to_numpy(dtype=float),
                            against_others_all_views=_col(oth, 'error').to_numpy(dtype=float)))
    return rec, per


def verdicts(change: float, se: float, spread: float) -> dict:
    """E136's `compare` verdicts of a mean change: 'improves' (below -IMPROVE_SE standard errors), 'worse_than_spread'
    (above the spread)."""
    from experiments import E147_megamat_input_flies as M
    ok = np.isfinite(change)
    return dict(improves=bool(ok and np.isfinite(se) and change < -M.IMPROVE_SE * se),
                worse_than_spread=bool(ok and np.isfinite(spread) and change > spread))


def scored_comparison(rec: Optional[Mapping], key: str) -> Optional[dict]:
    """A class record's comparison at an E136 spread key (its 'panels', else 'panels_beside'); None if absent or
    incomplete."""
    if not rec:
        return None
    c = (rec.get('panels') or {}).get(key) or (rec.get('panels_beside') or {}).get(key)
    return dict(c) if c and c.get('complete') else None


def scored_difference(a: Optional[Mapping], b: Optional[Mapping]) -> Optional[dict]:
    """Two settings' scored comparisons against the family at one reading (`scored_comparison`) as one comparison of
    the first against the second: E136's `compare` on the per-wiring changes' differences (both on the same wirings,
    in the same order), with the spread as scored."""
    if a is None or b is None or len(a.get('changes', ())) != len(b.get('changes', ())):
        return None
    ch = np.asarray(a['changes'], dtype=float) - np.asarray(b['changes'], dtype=float)
    spread = float(a.get('spread', np.nan))
    sd = float(np.std(ch, ddof=1)) if len(ch) > 1 else np.nan
    se = float(max(spread / 2.0 if np.isfinite(spread) else 0.0, sd / np.sqrt(len(ch)) if np.isfinite(sd) else 0.0))
    mean = float(ch.mean())
    return dict(n=len(ch), complete=True, changes=[float(x) for x in ch], change=mean, se=se, spread=spread,
                **verdicts(mean, se, spread))


def paired_change(a, b, scored: Optional[Mapping], wirings: Sequence[str], no_class: bool = False) -> dict:
    """One setting's change model fly by model fly against another (a minus b on strength by odor, on the same wiring
    and input fly, over the wirings of `wirings` both have; `a` and `b` E147 `Side`s): E147's `a1_fall` numbers (the
    mean change, the standard error the larger of that over input flies and that over wirings, per input fly and per
    wiring), its class 'stands through the input flies' (the sign as scored and beyond STAND_SE standard errors; None
    without a scored change, with no pair or with `no_class`), the verdicts as scored (`scored`'s 'improves' and
    'worse_than_spread') and through the input flies (`verdicts` of the paired mean and standard error, the spread as
    scored), and 'turns' (either verdict differs; None where either is missing)."""
    from experiments import E147_megamat_input_flies as M
    sa, sb = (M.per_fly_series(M.side_scores(s)['view_strength'], s) for s in (a, b))
    ch = M.paired(sa, sb)
    ch = ch[ch.index.get_level_values('wiring').isin(list(wirings))]
    f = M.a1_fall(ch)
    for k in ('fall', 'control_fall', 'stands', 'se_multiples', 'n_model_flies_falling'):
        f.pop(k, None)
    out = dict(f, no_class=bool(no_class))
    if not f.get('n') or scored is None or no_class:
        out.update(stands=None, scored=scored, through=None, turns=None)
        return out
    mean, se, spread = float(f['mean_change']), float(f['se']), float(scored.get('spread', np.nan))
    sign = float(np.sign(float(scored['change'])))
    through = verdicts(mean, se, spread)
    as_scored = dict(improves=bool(scored.get('improves')), worse_than_spread=bool(scored.get('worse_than_spread')))
    out.update(scored_change=float(scored['change']), scored_se=float(scored.get('se', np.nan)), spread=spread,
               sign_as_scored=sign, se_multiples=abs(mean) / se if se > 0 else np.nan,
               stands=bool(sign != 0 and np.sign(mean) == sign and np.isfinite(se) and abs(mean) > STAND_SE * se),
               scored=as_scored, through=through, turns=bool(through != as_scored),
               n_model_flies_worse=int((ch['change'] > 0).sum()))
    return out


def _lock_file(lock: Optional[Mapping], name: str, experiment: str, path: Sequence[str]) -> Path:
    """A results file named in the lock ('files' -> name, `resolve`d), else results/<experiment>/<path>."""
    from experiments import E150_heldout_panels_calyx as D
    e = ((lock or {}).get('files') or {}).get(name)
    return D.resolve(e['path']) if e else H.results_dir(experiment).joinpath(*path)


def heldout_class_tables(lock: Optional[Mapping] = None) -> Tuple[Dict[str, dict], List[dict]]:
    """The class tables of CLASS_TABLES_B as E147's `classes_with_spreads` reads them ({experiment: {'classes': {arm:
    record}}}, E145's cells and E149's picks by their classify records), with only the records that compare at least
    one part-B reading; and the skipped ones (table, arm, why): a table that is not saved, or a record with no
    comparison at these readings."""
    keys = [spread_key(k) for k in READINGS_B]
    tables, skipped = {}, []
    for exp, path, fname, where, sub in CLASS_TABLES_B:
        p = _lock_file(lock, fname, exp, path)
        if not p.exists():
            skipped.append(dict(table=exp, arm='*', why=f'{p} is not saved'))
            continue
        tab = json.loads(p.read_text())
        recs = {}
        for arm, v in (tab.get(where) or {}).items():
            rec = v.get(sub) if sub else v
            if not isinstance(rec, dict):
                skipped.append(dict(table=exp, arm=arm, why='no class record'))
                continue
            if not any(scored_comparison(rec, k) for k in keys):
                skipped.append(dict(table=exp, arm=arm, why='no comparison at validation2 or the mixtures'))
                continue
            recs[arm] = rec
        tables[exp] = {'classes': recs}
    return tables, skipped


def recomputed_classes(spreads: Mapping[str, float], guard: Mapping[str, float], tables: Mapping[str, dict]
                       ) -> pd.DataFrame:
    """E147's `classes_with_spreads` of `tables` with `spreads` and `guard` (the spreads keyed as E136's), with
    'changed_by_spreads' (the new class against the class with the spreads as scored)."""
    from experiments import E147_megamat_input_flies as M
    t = M.classes_with_spreads(spreads, guard, tables)
    if len(t):
        t['changed_by_spreads'] = t['cls_new'] != t['cls_as_scored']
    return t


def e147_spreads(lock: Optional[Mapping] = None) -> Tuple[Dict[str, float], Dict[str, float]]:
    """E147's spreads over model flies (its classes.json megamat spreads, strength and guard, and its step-2 family
    APL16 spreads, score_apl16_groups.csv), keyed as E136's; ({}, {}) where E147's files are not saved."""
    p = _lock_file(lock, 'e147_classes', E147, ('classes.json',))
    if not p.exists():
        return {}, {}
    sm = json.loads(p.read_text()).get('spreads_model_flies_megamat') or {}
    st, gd = dict(sm.get('strength') or {}), dict(sm.get('guard') or {})
    g = p.with_name('score_apl16_groups.csv')
    if g.exists():
        gg = pd.read_csv(g)
        gg = gg[gg.group == 'family/apl16'].set_index('condition')
        for c in gg.index:
            st[f'apl16/apl16/{c}'] = float(gg.loc[c, 'strength_spread_model_flies'])
            gd[f'apl16/apl16/{c}'] = float(gg.loc[c, 'all_views_spread_model_flies'])
    return st, gd


def expected_inputs(lock: Optional[Mapping]) -> Dict[Tuple[str, str], Optional[str]]:
    """The input's sha256 each part-B fly should have, per (input, fly): the lock's 'input_flies' section (each input
    fly's 'repro' input, the identity fly's zero-deviation input); {} without it."""
    from experiments import E150_heldout_panels_calyx as D
    out = {}
    for inp, sec in ((lock or {}).get('input_flies') or {}).items():
        for f, sha in (sec.get('inputs_sha256') or {}).items():
            out[(inp, f)] = sha
        if sec.get('zero_deviation_sha256'):
            out[(inp, D.IDENTITY_FLY)] = sec['zero_deviation_sha256']
    return out


def check_inputs_b(pts: pd.DataFrame, lock: Optional[Mapping]) -> Tuple[List[str], dict]:
    """E147's input check on part B's reads: a read passes when its row's input_sha256 is the lock's for its input fly
    (`expected_inputs`; `frame_sha256` of `input_fly` where the lock has none), or when its saved input
    (<tag>_orn.parquet) is within E147's INPUT_ATOL of `input_fly` entry by entry; a row whose 'input_variant' is not
    its fly's ('zero' for the identity fly, 'repro' otherwise) is bad. Returns (bad tags, {'n_bitwise',
    'n_within_atol', 'max_abs_diff'})."""
    from experiments import E147_megamat_input_flies as M
    from experiments import E150_heldout_panels_calyx as D
    want = expected_inputs(lock)
    frames: Dict[Tuple[str, str], pd.DataFrame] = {}
    bad, n_bit, n_tol, worst = [], 0, 0, 0.0
    for r in pts.to_dict('records'):
        inp, fly = r['input'], r['fly']
        variant = 'zero' if fly == D.IDENTITY_FLY else D.INPUT_VARIANT
        if isinstance(r.get('input_variant'), str) and r['input_variant'] != variant:
            bad.append(r['tag'])
            continue
        key = (inp, fly)

        def frame():
            if key not in frames:
                frames[key] = zero_deviation_input(inp) if fly == D.IDENTITY_FLY else input_fly(fly, inp)
            return frames[key]

        if want.get(key) is None:
            want[key] = frame_sha256(frame())
        if r.get('input_sha256') == want[key]:
            n_bit += 1
            continue
        x, w = None, frame()
        for d in run_dirs_b(r):
            f = Path(d) / f"{r['tag']}_orn.parquet"
            if f.exists():
                x = pd.read_parquet(f)
                break
        if x is None or x.shape != w.shape or [str(i) for i in x.index] != [str(i) for i in w.index]:
            bad.append(r['tag'])
            continue
        diff = float(np.max(np.abs(x.to_numpy(dtype=float) - w.to_numpy(dtype=float))))
        if not np.isfinite(diff) or diff > M.INPUT_ATOL:
            bad.append(r['tag'])
        else:
            n_tol += 1
            worst = max(worst, diff)
    return bad, dict(n_bitwise=n_bit, n_within_atol=n_tol, max_abs_diff=worst)


def identity_step5(pts: pd.DataFrame) -> Dict[str, dict]:
    """Step 5 as the score reads it: per input whose identity read is saved, the entries whose spike counts and
    responses differ between it and the family's saved run at the lab's input on that wiring, APL on and off, and
    'passed' (0 differing)."""
    out = {}
    for r in pts[pts.identity.astype(bool)].to_dict('records') if len(pts) else []:
        run = load_b(r)
        lab, _ = lab_runs('family', r['input'], [r['wiring']])
        if run is None or not lab:
            out[r['input']] = dict(tag=r['tag'], passed=None, why='a run is missing')
            continue
        ref = next(iter(lab.values()))[2]
        rec = dict(tag=r['tag'], wiring=r['wiring'])
        for c in ('on', 'off'):
            for k in ('spike_counts', 'responses'):
                a = H.abbrev_columns(run.conditions[c][k].astype(float))
                b = H.abbrev_columns(ref.conditions[c][k].astype(float))
                same = a.shape == b.shape and list(a.columns) == list(b.columns)
                rec[f'differing_{k}_{c}'] = int((a.to_numpy() != b[list(a.columns)].to_numpy()).sum()) if same else -1
        rec['passed'] = bool(all(v == 0 for k, v in rec.items() if k.startswith('differing_')))
        out[r['input']] = rec
    return out


def e136_panel_rows() -> pd.DataFrame:
    """E136's score_panels.csv (measure_strength): the family's and the arms' errors at the held-out panels."""
    return pd.read_csv(H.results_dir(E136) / 'measure_strength' / 'score_panels.csv')


def reading_identity(lab_sides: Mapping[Tuple[str, str], Mapping[str, object]], spreads: Mapping[str, float],
                     panels: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The lab runs read by this score against E136's numbers: per (setting, reading) whose saved runs E136 scored
    (the family on all eight wirings, A1 on T) the largest difference between each wiring's strength error here and
    E136's score_panels.csv 'error' (measure_strength), the error of the wirings' mean view against E136's 'common' row
    (the family on all eight wirings only), and the SD of the family's eight wirings against E136's spread; 'ok' within
    E147's IDENTITY_TOL."""
    from experiments import E147_megamat_input_flies as M
    sp = e136_panel_rows() if panels is None else panels
    rows = []
    for (setting, inp), sides in lab_sides.items():
        arm = {'family': 'family', 'A1': 'A1'}.get(setting)
        if arm is None:
            continue
        for reading, sd in sides.items():
            _, pan, cond = reading.split('/')
            ref = sp[(sp.arm == arm) & (sp.input == inp) & (sp.panel == pan) & (sp.condition == cond)].set_index('wiring')
            if not len(ref):
                continue
            sc = M.side_scores(sd)['view_strength']
            w = list(sd.wiring)
            each = float(np.max(np.abs(sc.to_numpy(dtype=float) - ref.loc[w, 'error'].to_numpy(dtype=float))))
            rec = dict(setting=setting, input=inp, reading=reading, n_wirings=len(w), wirings=' '.join(w),
                       max_wiring_diff=each, mean_here=float(sc.mean()), mean_e136=float(ref.loc[w, 'error'].mean()))
            if set(w) == set(M.WIRINGS) and 'common' in ref.index:
                common = float(M.population_score(sd)['view_strength'])
                rec.update(common_here=common, common_e136=float(ref.loc['common', 'error']),
                           common_diff=abs(common - float(ref.loc['common', 'error'])),
                           spread_here=float(sc.std(ddof=1)), spread_e136=float(spreads.get(spread_key(reading), np.nan)))
                rec['spread_diff'] = abs(rec['spread_here'] - rec['spread_e136'])
            rec['ok'] = bool(all(v <= M.IDENTITY_TOL for k, v in rec.items() if k in ('max_wiring_diff', 'common_diff',
                                                                                         'spread_diff')))
            rows.append(rec)
    return pd.DataFrame(rows)


def realism_rows(pts: pd.DataFrame, info: Mapping[str, dict], own: Mapping[Tuple[str, str, str], dict]) -> pd.DataFrame:
    """Per part-B read (the entry's Realism): the response rates with APL on and off beside the read's operating point
    (frac_on_target / frac_off_target), the threshold and the APL->KC scale after the re-hold beside the setting's own
    read at the lab's input on the same wiring (`own`, per (setting, input, wiring) the lab run's record; thr_vs_own /
    apl_vs_own the row's where the runner wrote them), the factors from the hold's start and the largest spike counts;
    then per group the population's summary (mean rates, the range of thr_vs_own and apl_vs_own, the largest counts)."""
    rows = []
    for r in pts.to_dict('records'):
        got = info.get(r['tag'], {})
        o = (own.get((r['setting'], r['input'], r['wiring'])) or {}).get('params') or {}
        num = lambda k: _num(r.get(k))
        thr, apl = num('fixed_thr'), num('wAPLKC_scale')
        if not np.isfinite(thr) and got.get('params'):
            thr = float(got['params'].get('fixed_thr', np.nan))
        if not np.isfinite(apl) and got.get('params'):
            apl = float(got['params'].get('wAPLKC_scale', np.nan))
        own_thr, own_apl = float(o.get('fixed_thr', np.nan)), float(o.get('wAPLKC_scale', np.nan))
        tv, av = num('thr_vs_own'), num('apl_vs_own')
        rec = dict(group=r['group'], kind='read', tag=r['tag'], setting=r['setting'], input=r['input'], fly=r['fly'],
                   wiring=r['wiring'], held=bool(r['held']))
        for c in ('on', 'off'):
            rate = num(f'rate_{c}')
            rate = rate if np.isfinite(rate) else got.get(f'rate_{c}', np.nan)
            target = num(f'frac_{c}_target')
            mc = num(f'max_count_{c}')
            rec.update({f'rate_{c}': float(rate), f'operating_point_{c}': float(target),
                        f'rate_{c}_vs_operating_point': float(rate / target) if np.isfinite(target) and target > 0
                        else np.nan, f'max_count_{c}': float(mc if np.isfinite(mc) else got.get(f'max_count_{c}', np.nan))})
        rec.update(fixed_thr=float(thr), own_fixed_thr=own_thr, wAPLKC_scale=float(apl), own_wAPLKC_scale=own_apl,
                   thr_vs_own=float(tv) if np.isfinite(tv) else (thr / own_thr if own_thr else np.nan),
                   apl_vs_own=float(av) if np.isfinite(av) else (apl / own_apl if own_apl else np.nan),
                   thr_vs_own_source='row' if np.isfinite(tv) else 'lab run', thr_factor=float(num('thr_factor')),
                   apl_factor=float(num('apl_factor')))
        rows.append(rec)
    df = pd.DataFrame(rows)
    if not len(df):
        return df
    summ = []
    for g, x in df.groupby('group', sort=False):
        summ.append(dict(group=g, kind='population', n_reads=len(x), n_unheld=int((~x.held.astype(bool)).sum()),
                         rate_on=float(x.rate_on.mean()), rate_off=float(x.rate_off.mean()),
                         operating_point_on=float(x.operating_point_on.mean()),
                         operating_point_off=float(x.operating_point_off.mean()),
                         thr_vs_own_min=float(x.thr_vs_own.min()), thr_vs_own_max=float(x.thr_vs_own.max()),
                         apl_vs_own_min=float(x.apl_vs_own.min()), apl_vs_own_max=float(x.apl_vs_own.max()),
                         max_count_on=float(x.max_count_on.max()), max_count_off=float(x.max_count_off.max())))
    return pd.concat([df, pd.DataFrame(summ)], ignore_index=True, sort=False)


def outcomes_b(pops: pd.DataFrame, paired: Mapping[str, Mapping[str, dict]]) -> dict:
    """The entry's outcomes (g) and (h) read off part B's classes (a description; nothing follows by itself): (g) the
    family's eight-wiring population is not a fair stand-in at a held-out reading (validation2, the control
    mixtures); (h) a verdict of A1 turns through the input flies at a held-out reading; each with the readings, and the
    kiwi mixtures' beside; and the populations without a class for their holds."""
    held = [k for k, (_, role) in READINGS_B.items() if role == 'held out']
    beside = [k for k in READINGS_B if k not in held]
    out: Dict[str, object] = {}
    fam = pops[pops.population.isin([f'family/{i}' for i in ('validation2', 'mixtures')])] if len(pops) else pops
    moves = {r.reading: r.stand_in for r in fam.itertuples() if str(r.stand_in).startswith('moves')} if len(fam) else {}
    out['g'] = bool(any(k in moves for k in held)) if len(fam) else None
    out['g_readings'] = {k: v for k, v in moves.items() if k in held}
    out['g_beside'] = {f'{r.population} @ {r.reading}': r.stand_in for r in pops.itertuples()
                       if r.reading in beside or not r.population.startswith('family/') or r.population.endswith('(T)')} \
        if len(pops) else {}
    a1 = paired.get('A1') or {}
    turns = {k: v.get('turns') for k, v in a1.items()}
    out['h'] = bool(any(turns.get(k) for k in held)) if any(turns.get(k) is not None for k in held) else None
    out['h_readings'] = sorted(k for k in held if turns.get(k))
    out['h_beside'] = {k: turns.get(k) for k in beside if k in turns}
    out['no_class_for_holds'] = sorted({r.population for r in pops.itertuples() if r.no_class and r.n_unheld > 0}) \
        if len(pops) else []
    return out


def outcome_letters(o: Mapping) -> Dict[str, dict]:
    """The letters of (g), (h) and (i) that apply (True in `o`), each with its readings ('<letter>_...' of `o`): disco's
    `part_score` reads the letters from the keys."""
    return {k: {kk: v for kk, v in o.items() if kk.startswith(f'{k}_')} for k in ('g', 'h', 'i') if o.get(k) is True}


def _md(df: pd.DataFrame) -> str:
    from experiments import E147_megamat_input_flies as M
    return M._md(df)


def _write_b(df: pd.DataFrame, name: str) -> Path:
    from experiments import E150_heldout_panels_calyx as D
    path = D.results_dir() / name
    tmp = path.with_name(f'.{path.name}.tmp')
    df.to_csv(tmp, index=False)
    tmp.replace(path)
    return path


def write_tables_part_b(res: Mapping, pops: pd.DataFrame, paired_rows: pd.DataFrame, recomputed: pd.DataFrame,
                        realism: pd.DataFrame, ident: pd.DataFrame) -> Path:
    """score_part_b_tables.md: part B's tables (the populations on strength, the views beside, the paired changes, the
    recomputed classes that changed, the realism summary, the identities, the outcomes)."""
    from experiments import E150_heldout_panels_calyx as D
    lines = ["## Part B: validation2 and the mixtures with their own ORN flies", '',
             f"Generated by experiments/E150_input_flies.py at {H.code_commits()['queue_commit'][:7]} ({res['time']}) "
             f"from {res['n_reads']} reads ({res['n_identity']} identity). Strength by odor in one-fly units, lower is "
             "better; the kiwi mixtures are beside and gate nothing.", '']
    if len(pops):
        cols = ['population', 'reading', 'n_model_flies', 'n_unheld', 'strength_population', 'strength_lab_common',
                'spread_as_scored', 'stand_in', 'strength_mean_model_fly', 'strength_spread_model_flies',
                'strength_term_input_fly', 'strength_term_wiring', 'input_fly_term', 'strength_against_others_mean',
                'model_flies']
        lines += ['### The populations of model flies (strength by odor)', '', _md(pops[cols]), '']
        cols = ['population', 'reading', *(f'{v}_{x}' for v in ('sharing', 'breadth', 'all_views')
                                         for x in ('population', 'lab_common')), 'spread_as_scored_all_views']
        lines += ['### The other views, beside', '', _md(pops[cols]), '']
    if len(paired_rows):
        cols = ['change', 'reading', 'n', 'mean_change', 'se', 'se_over_input_flies', 'se_over_wirings', 'scored_change',
                'spread', 'stands', 'scored_improves', 'scored_worse', 'through_improves', 'through_worse', 'turns']
        lines += ['### Paired changes, model fly by model fly (on T)', '',
                  _md(paired_rows[[c for c in cols if c in paired_rows.columns]]), '']
    if len(recomputed):
        ch = recomputed[recomputed.changed_by_spreads.astype(bool)]
        lines += ['### The classes recomputed with the spreads over model flies (changed only; a description)', '']
        lines += [f"- {r.variant}: {r.table} {r.arm}: {r.cls_as_scored} -> {r.cls_new}" for r in ch.itertuples()] \
            or ['- no class changes']
        lines += [f"- skipped: {x['table']} {x['arm']} ({x['why']})" for x in res.get('recomputed_skipped', [])] + ['']
    if len(realism):
        s = realism[realism.kind == 'population'].astype({'n_reads': int, 'n_unheld': int})
        cols = ['group', 'n_reads', 'n_unheld', 'rate_on', 'operating_point_on', 'rate_off', 'operating_point_off',
                'thr_vs_own_min', 'thr_vs_own_max', 'apl_vs_own_min', 'apl_vs_own_max', 'max_count_on', 'max_count_off']
        lines += ['### Realism per population (every read in score_part_b_realism.csv)', '', _md(s[cols]), '']
    if len(ident):
        lines += ["### The lab's input read here against E136's numbers", '', _md(ident), '']
    lines += ['### Step 5 and the inputs', '', '```', json.dumps(dict(identity_step5=res.get('identity_step5'),
                                                                      bad_inputs=res.get('bad_inputs'),
                                                                      input_check=res.get('input_check')),
                                                                 indent=1, default=_json_default), '```', '',
              '### Outcomes (g), (h) and (i) (a description)', '', '```',
              json.dumps(res.get('outcomes_read'), indent=1, default=_json_default), '```', '',
              '### Readings where the entry is silent', '', *(f'- {c}' for c in SCORE_B_CHOICES), '']
    path = D.results_dir() / 'score_part_b_tables.md'
    path.write_text('\n'.join(lines))
    return path


def score_part_b(lock: Optional[dict] = None, rows: Optional[pd.DataFrame] = None) -> dict:
    """Part B's score (design item 9 and the beside of item 10; no simulation), on whatever part-B reads are saved, per
    reading of the somata (validation2's on the validation2 input, the control and the kiwi mixtures' on the mixtures
    input; the kiwi mixtures beside, gating nothing), strength by odor in one-fly units with the other views beside:
    1. each population of model flies (the family on all eight wirings and, beside, on T; A1 on T; step 7's F and K on
       T): its error beside the error of the wirings' mean view at the lab's input, and "a fair stand-in";
    2. a model fly against the others and the model flies' class;
    3. the spread over model flies beside the spread as scored, the input-fly term beside the wiring term;
    4. A1 minus the family model fly by model fly on T, "stands through the input flies" and the verdicts as scored and
       through the input flies;
    5. K minus F likewise (step 7, where its reads exist);
    6. outcomes (g) and (h); unheld reads left out and counted, a population with more than a ninth unheld unclassed;
    7. beside, classing nothing: the classes of E136, E139, E141, E145 and E149 recomputed with the family's spreads
       over model flies at these readings;
    8. realism per read;
    and the lab's input read here against E136's numbers, step 5's identity runs, and the inputs checked against the
    lock. SCORE_B_CHOICES lists the readings where the entry is silent. Writes score_part_b_populations.csv,
    score_part_b_model_flies.csv, score_part_b_paired.csv, score_part_b_classes_recomputed.csv,
    score_part_b_realism.csv, score_part_b_identity.csv and score_part_b_tables.md in disco's `results_dir()`; with no
    part-B read saved it writes nothing.

    Args:
        lock: E150's lock (disco's `require_lock('B')` when None).
        rows: the reads' rows in place of disco's `reads_table()` (tests).

    Returns:
        A JSON-able dict: the classes per population and reading, the paired changes, 'outcomes' (only the letters that
        apply, (g), (h) and (i) for a failed identity of part B, each with its readings: disco's `part_score` reads the
        letters from its keys) and 'outcomes_read' (every letter's reading, True / False / None), the spreads over model
        flies, the recomputed classes that changed and the records skipped, the identities, the input check and 'files'
        (the tables written).
    """
    import time
    from experiments import E150_heldout_panels_calyx as D
    t0 = time.time()
    lock = D.require_lock('B') if lock is None else lock
    pts = available_b(part_b_points(D.reads_table() if rows is None else rows))
    if not len(pts):
        return dict(n_reads=0, written=False, files=[], note='no part-B reads saved yet: nothing scored or written')
    bad, input_check = check_inputs_b(pts, lock)
    e136 = json.loads(_lock_file(lock, 'e136_classes', E136, ('measure_strength', 'classes.json')).read_text())
    spreads, guard = e136['spreads'], (e136.get('beside') or {}).get('spreads_all_views') or {}
    e139 = _lock_file(lock, 'e139_classes', E139, ('classes.json',))
    scored_tabs = {E136: e136['classes'], E139: json.loads(e139.read_text())['classes'] if e139.exists() else {}}
    ident5 = identity_step5(pts)
    failed = {inp for inp, v in ident5.items() if v.get('passed') is False}
    reads = pts[~pts.identity.astype(bool)]
    info: Dict[str, dict] = {}
    res: Dict[str, object] = dict(time=time.strftime('%Y-%m-%d %H:%M'), n_reads=int(len(pts)),
                                  n_identity=int(pts.identity.astype(bool).sum()), lock_sha256=lock.get('sha256'),
                                  groups={g: int(n) for g, n in reads.group.value_counts().items()},
                                  n_unheld={g: int((~x.held.astype(bool)).sum()) for g, x in reads.groupby('group')},
                                  bad_inputs=bad, input_check=input_check, identity_step5=ident5)
    sides: Dict[str, Dict[str, object]] = {}
    lab_sides: Dict[Tuple[str, str], Dict[str, object]] = {}
    own: Dict[Tuple[str, str, str], dict] = {}
    poprows, flyrows = [], []
    from experiments import E147_megamat_input_flies as M
    for group, g in reads.groupby('group', sort=False):
        setting, inp = group.split('/')
        use = g[g.held.astype(bool)]
        n_unheld = int(len(g) - len(use))
        rds = readings_of(inp)
        runs = {r['tag']: (r['wiring'], r['fly'], _loader_b(r, info)) for r in use.to_dict('records')}
        sides[group] = read_panel_sides(runs, rds) if runs else {}
        if (setting, inp) not in lab_sides:
            lr, lp = lab_runs(setting, inp, M.WIRINGS if setting == 'family' else M.T_WIRINGS)
            lab_sides[(setting, inp)] = read_panel_sides(lr, rds) if lr else {}
            own.update({(setting, inp, w): v for w, v in lp.items()})
        reasons = ['the identity run fails'] if inp in failed else []
        planned = planned_tags(setting, inp)
        for reading in rds:
            sd = sides[group].get(reading)
            if sd is None:
                continue
            lab = lab_sides[(setting, inp)].get(reading)
            ws = set(sd.wiring)
            lab_ws = subset_wirings(lab, [w for w in M.WIRINGS if w in ws]) if lab is not None else None
            k = spread_key(reading)
            subsets = [(group, sd, lab_ws)]
            if setting == 'family' and ws > set(M.T_WIRINGS):
                subsets.append((f'{group} (T)', subset_wirings(sd, M.T_WIRINGS),
                                subset_wirings(lab, M.T_WIRINGS) if lab is not None else None))
            for name, s_, l_ in subsets:
                nu = n_unheld if name == group else int((~g[g.wiring.isin(M.T_WIRINGS)].held.astype(bool)).sum())
                want = planned if name == group else {t for t in planned if parse_b(t)[3] in M.T_WIRINGS}
                missing = sorted(want - set(g.tag)) if want else []
                rec, per = population_record(name, reading, s_, l_, float(spreads.get(k, np.nan)),
                                             float(guard.get(k, np.nan)), nu,
                                             reasons=reasons + ([f'{len(missing)} planned reads missing'] if missing
                                                                else []))
                rec['n_missing'] = len(missing)
                poprows.append(rec)
                flyrows.append(per)
        print(f'score_part_b: {group} read ({len(use)} held, {n_unheld} unheld; {time.time() - t0:.0f} s)', flush=True)
    pops = pd.DataFrame(poprows)
    files = []
    if len(pops):
        files.append(_write_b(pops, 'score_part_b_populations.csv'))
        files.append(_write_b(pd.concat(flyrows, ignore_index=True), 'score_part_b_model_flies.csv'))
    unclassed = set(pops[pops.no_class.astype(bool)].population) if len(pops) else set()

    def no_cls(group, reading):
        # the population on T where the family has one beside its eight wirings (the paired changes are on T)
        names = set(pops.population) if len(pops) else set()
        name = f'{group} (T)' if f'{group} (T)' in names else group
        return bool(len(pops) and pops[(pops.population == name) & (pops.reading == reading)].no_class.any())

    # A1 minus the family, and K minus F (step 7), model fly by model fly on T
    paired: Dict[str, Dict[str, dict]] = {}
    prow = []
    for name, a_set, b_set in (('A1', 'A1', 'family'), ('K_minus_F', 'K1000', 'F1000')):
        for inp in D.PART_B_INPUTS:
            ga, gb = f'{a_set}/{inp}', f'{b_set}/{inp}'
            if ga not in sides or gb not in sides:
                continue
            for reading in readings_of(inp):
                a, b = sides[ga].get(reading), sides[gb].get(reading)
                if a is None or b is None:
                    continue
                k = spread_key(reading)
                ra = scored_comparison(scored_tabs.get(SCORED_RECORD[a_set][0], {}).get(SCORED_RECORD[a_set][1]), k)
                if name == 'A1':
                    sc = ra
                else:
                    rb = scored_comparison(scored_tabs.get(SCORED_RECORD[b_set][0], {}).get(SCORED_RECORD[b_set][1]), k)
                    sc = scored_difference(ra, rb)
                v = paired_change(a, b, sc, M.T_WIRINGS, no_class=no_cls(ga, reading) or no_cls(gb, reading))
                paired.setdefault(name, {})[reading] = v
                prow.append(dict(change=name, reading=reading, role=READINGS_B[reading][1],
                                 **{x: v.get(x) for x in ('n', 'n_wirings', 'n_flies', 'mean_change', 'se',
                                                          'se_over_input_flies', 'se_over_wirings', 'scored_change',
                                                          'scored_se', 'spread', 'se_multiples', 'stands', 'turns',
                                                          'no_class')},
                                 scored_improves=(v.get('scored') or {}).get('improves'),
                                 scored_worse=(v.get('scored') or {}).get('worse_than_spread'),
                                 through_improves=(v.get('through') or {}).get('improves'),
                                 through_worse=(v.get('through') or {}).get('worse_than_spread')))
    paired_rows = pd.DataFrame(prow)
    if len(paired_rows):
        files.append(_write_b(paired_rows, 'score_part_b_paired.csv'))
    # the spreads over model flies (the family's eight wirings) and the classes recomputed with them
    fam_spreads, fam_guard = {}, {}
    for r in pops.itertuples() if len(pops) else []:
        if r.population in ('family/validation2', 'family/mixtures') and r.n_model_flies > 1:
            fam_spreads[spread_key(r.reading)] = float(r.strength_spread_model_flies)
            fam_guard[spread_key(r.reading)] = float(r.all_views_spread_model_flies)
    res['spreads_model_flies'] = dict(strength=fam_spreads, all_views=fam_guard,
                                      as_scored={k: spreads.get(k) for k in fam_spreads},
                                      as_scored_all_views={k: guard.get(k) for k in fam_guard})
    recomputed = pd.DataFrame()
    if fam_spreads:
        tables, skipped = heldout_class_tables(lock)
        res['recomputed_skipped'] = skipped
        est, egd = e147_spreads(lock)
        variants = {'a_heldout': (fam_spreads, fam_guard)}
        if est:
            variants['b_with_e147'] = (dict(est, **fam_spreads), dict(egd, **fam_guard))
        parts = [recomputed_classes(s_, g_, tables).assign(variant=v) for v, (s_, g_) in variants.items()]
        recomputed = pd.concat([p for p in parts if len(p)], ignore_index=True) if any(len(p) for p in parts) \
            else pd.DataFrame()
        if len(recomputed):
            files.append(_write_b(recomputed, 'score_part_b_classes_recomputed.csv'))
            ch = recomputed[recomputed.changed_by_spreads.astype(bool)]
            res['recomputed_changed'] = {v: ch[ch.variant == v][['table', 'arm', 'cls_as_scored', 'cls_new']]
                                         .to_dict('records') for v in variants}
            res['recomputed_as_scored_ok'] = bool((recomputed.cls_as_scored == recomputed.cls_scored).all())
    # realism per read and the lab's input read here against E136's
    realism = realism_rows(reads, info, own)
    if len(realism):
        files.append(_write_b(realism, 'score_part_b_realism.csv'))
    ident = reading_identity(lab_sides, spreads)
    if len(ident):
        files.append(_write_b(ident, 'score_part_b_identity.csv'))
        res['reading_identity'] = dict(ok=bool(ident.ok.all()), max_wiring_diff=float(ident.max_wiring_diff.max()))
        print(f"score_part_b: the lab's input against E136's numbers: {'ok' if ident.ok.all() else 'DIFFERS'} "
              f"(largest wiring difference {ident.max_wiring_diff.max():.2e})", flush=True)
    res['classes'] = {p: {r.reading: dict(stand_in=r.stand_in, input_fly_term=r.input_fly_term,
                                          model_flies=r.model_flies, n_model_flies=int(r.n_model_flies),
                                          n_unheld=int(r.n_unheld))
                          for r in g.itertuples()} for p, g in pops.groupby('population', sort=False)} \
        if len(pops) else {}
    res['unclassed'] = sorted(unclassed)
    res['paired'] = paired
    o = outcomes_b(pops, paired)
    fails = [f'step 5 on {inp}' for inp, v in ident5.items() if v.get('passed') is False]
    if len(ident) and not ident.ok.all():
        fails.append("the lab's input read here against E136's numbers")
    o.update(i=bool(fails), i_what=fails)
    res['outcomes_read'] = o
    res['outcomes'] = outcome_letters(o)
    files.append(write_tables_part_b(res, pops, paired_rows, recomputed, realism, ident))
    res['files'] = [str(f) for f in files]
    res['written'] = True
    res['seconds'] = round(time.time() - t0, 1)
    print(f'score_part_b done in {time.time() - t0:.0f} s', flush=True)
    return _clean(json.loads(json.dumps(res, default=_json_default)))


def lab_reading_identity() -> pd.DataFrame:
    """The real-data check of the score's reading (no part-B read needed): the family's lab runs on all eight wirings
    and A1's on T, at validation2 and both mixtures, read as `score_part_b` reads them, against E136's numbers
    (`reading_identity`)."""
    from experiments import E147_megamat_input_flies as M
    e136 = json.loads((H.results_dir(E136) / 'measure_strength' / 'classes.json').read_text())
    lab_sides = {}
    for setting in ('family', 'A1'):
        for inp in ('validation2', 'mixtures'):
            lr, _ = lab_runs(setting, inp, M.WIRINGS if setting == 'family' else M.T_WIRINGS)
            lab_sides[(setting, inp)] = read_panel_sides(lr, readings_of(inp))
    return reading_identity(lab_sides, e136['spreads'])


def _num(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def _clean(x):
    """A JSON-loaded object with every non-finite float as None (strict JSON)."""
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_clean(v) for v in x]
    if isinstance(x, float) and not np.isfinite(x):
        return None
    return x


def _json_default(x):
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, Path):
        return str(x)
    raise TypeError(type(x))


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('section', 'identities', 'save_inputs', 'reading_identity', 'score_b'))
    a = ap.parse_args(argv)
    if a.part == 'save_inputs':
        print(json.dumps(save_inputs(), indent=1, default=_json_default), flush=True)
        return
    if a.part == 'reading_identity':
        print(lab_reading_identity().to_string(), flush=True)
        return
    res = lock_section() if a.part == 'section' else identities() if a.part == 'identities' else score_part_b()
    print(json.dumps(res, indent=1, default=_json_default), flush=True)


if __name__ == '__main__':
    main()
