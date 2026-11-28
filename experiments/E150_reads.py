#!/usr/bin/env python3
"""E150's runner: part B's identity runs and reads of what each panel's flies can decide about the calyx and about the
additive term of the antennal lobe's normalization (experiment_priorities.md, E150; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-28 11:55; hal's part, beside disco's
experiments/E150_heldout_panels_calyx.py, which gives the settings, the points and tags, the folders, the rows' columns,
`is_held` and the lock, and atlas's experiments/E150_input_flies.py, which gives the input flies of validation2 and the
mixtures; both are used here as they are, and E147's runner, experiments/E147_reads.py, for the hold, the claims and the
lanes).

A read is one model fly: a part-B setting (disco's PART_B_SETTINGS: 'family', 'A1', 'F1000', 'K1000'; disco's
`setting_arm` gives its E136 arm and coordinates) on one wiring with one input fly's input on validation2 or the
mixtures (atlas's `input_fly(fly, input)`; the mixtures one input with both mixture panels' 16 stimuli, as E136's reads
have it), both response rates re-held at the panel's operating point as E136's `hold_at` holds a read (E147's
`hold_with_input`: E77's `hold_rates` on E83's `build_simulator` with the input, the threshold with APL off, then the
APL->KC scale with its tied scales, to E136's `read_targets`, the breadth the lab input's), then built again at the held
parameters and run with every stage saved (E134's `build_family` and `run_stages`), which must give the hold's outputs
exactly. The hold starts where the setting's reading at the lab's input started (STARTS), so that an input fly with no
deviation reproduces that reading exactly:
- the family on the mixtures from the wiring's fit (E83's `saved_fit`), as E134's held mixture run (mixtures_held_<w>,
  which E136's `load_read` returns for the family) was held;
- the family on validation2 from the wiring's held megamat point (E136's `start_params`), as E136's own read
  (family_validation2_<w>, measure_strength/) was held;
- A1 at its classed point and F1000 / K1000 at E139's `point_z` from the wiring's held megamat point with their factors,
  as E136's A1 reads and E139's F_inhadd1000 / K_inhadd1000 reads were held.
The row's thr_factor and apl_factor are the hold's, against that start (its 'start' column); thr_vs_own and apl_vs_own
are against the setting's reading at the lab's input (`lab_reading`).

"Held" in the rows is disco's `is_held` (the score's rule: both rates within E136's HOLD_TOL, 0.5 %, of their target
fractions and neither factor at a bound). Beside it 'held_counts' (the same on the response counts, E147's rule) and
'held_exact' (both counts at their targets). Unheld reads are saved, kept and counted, never dropped.

Parts (CLI `--part`):
- inputs (no simulation): the input checks of both inputs (`input_checks`: the zero-deviation input fly is the lab's input
  exactly; every input fly has the lab input's glomeruli and stimuli and no NaN; the mean over the flies is the lab's
  input; atlas's `identities` pass; with the lock's 'input_flies' section, every input's sha256 is the lock's).
- identity (disco's step 5, 2 runs): before any read, the input checks, then the zero-deviation input fly read as a read
  on IDENTITY_WIRING for the family on validation2 and on the mixtures: its responses and spike counts in both conditions
  and every stage matrix the reference saved must equal the reference's (the family's saved reading at the lab's input,
  `lab_reading`) with 0 differing entries. Their rows are in the reads' table (step 5, fly 'zero', input_variant 'zero',
  as atlas's part-B score reads them; it leaves them out of the populations), their claims in the reads' claims/; the
  records in results/E150_heldout_panels_calyx/identity/identity_<lane>.json. RuntimeError on any difference. Every step's points must be the lock's (its part_b points, `check_lock_points`). The reads refuse to start until every identity is exact and none has failed
  (`require_identity`).
- reads (`--step 6|7`): one lane of a step's reads (disco's `planned_points(step)`; step 6 the 180 reads, validation2
  first; step 7 the 48 that wait on disco's `step7_open`, which disco's `planned_points(7)` enforces).

Lanes and claims (E147's runner): a lane is '<host>' or '<host>-<n>' (E147's `lane_name`), so that two lanes never write
one table; each read is claimed by mkdir of results/.../claims/<tag>/ before it starts and skipped when claimed elsewhere
or done (its row in any lane's reads_*.csv, disco's `reads_table`); `--reverse` takes the list from its other end, so that
two lanes meet in the middle; `--reclaim` retakes this lane's own stale claims only (a lane stopped by a crash), never
another lane's (E147's `claim`). A failed read releases its claim. One process runs a lane's reads one after another;
each read's simulators are dropped and collected before the next is built (pyolfsysm's fixed-parameter simulator is a
reference cycle; E136's `_rebuild`, queue c51ee3e).

Outputs:
- outputs/E150_heldout_panels_calyx/step<k>/<setting>/<input>/<wiring>/<fly>/ (disco's `run_dirs`; local, large): each
  read in E134's step-3 layout (every stage, the units' metadata, the input), with its twin in the model-output archive
  (data/model_outputs/E150_heldout_panels_calyx/...; `--no-archive` keeps it local); the identity runs in step5/.
- <shared>/results/E150_heldout_panels_calyx/ (compact): reads_<host>_<lane>.csv (disco's READ_COLUMNS first, then this
  runner's columns; the identity runs' rows too), provenance_read_<host>_<lane>.json, claims/; identity/
  (identity_<lane>.json: the identity records and the input checks).

Holds (CLAUDE.md, the entry): no olfsysm change (pn_inhadd and pn_inhsc are options at olfsysm b1e89d7; the wirings keep
'first' claws, pinned, as the family's fits have them); nothing fitted, searched or weighted (the inputs are atlas's, the
recorded flies' own deviations); nothing fitted to or chosen by a held-out panel; no run on the APL16 input; Pratyush's
hemibrain only.

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported; a
validation2 read takes about 265 s at 16 threads on viki, a mixture read 150 s, several times that on hal):
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E150_reads --part identity --lane <host>
    ... --part reads --step 6 --lane <host>[-<n>] [--reverse] [--reclaim] [--max-reads N]
    ... --part reads --step 7 --lane <host>[-<n>] [--reverse]
    ./venv/bin/python -u -m experiments.E150_reads --part inputs          # the input checks alone, no simulation
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import socket
import sys
import time
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E150_heldout_panels_calyx'
SCRIPT = 'experiments/E150_reads.py'
LABEL = 'E150'
IDENTITY_STEP = 5
READ_STEPS: Tuple[int, ...] = (6, 7)
IDENTITY_DIR = 'identity'
# where each setting's hold starts on each input (the start of its reading at the lab's input; the module docstring):
# 'fit' the wiring's fit (E83's `saved_fit`), 'held_megamat_point' E136's `start_params` with the setting's factors
STARTS: Dict[Tuple[str, str], str] = {
    ('family', 'validation2'): 'held_megamat_point', ('family', 'mixtures'): 'fit',
    ('A1', 'validation2'): 'held_megamat_point', ('A1', 'mixtures'): 'held_megamat_point',
    ('F1000', 'validation2'): 'held_megamat_point', ('K1000', 'validation2'): 'held_megamat_point',
}
# the mean over the input flies against the lab's input, relative to the lab input's largest |entry| (atlas's MEAN_TOL)
INPUT_MEAN_TOL = 1e-9


# ---------------------------------------------------------------------------
# disco's and atlas's modules, E136 on its measure, the lane

def disco():
    """disco's experiments/E150_heldout_panels_calyx.py: the settings (PART_B_SETTINGS, `setting_arm`,
    E139_VARIANT_OF), the points and tags (`planned_points`, `Point`, `point_tag`, `read_extra`, IDENTITY_FLY), the
    folders (`results_dir`, `run_dirs`), the rows (`reads_table`, READ_COLUMNS, PARAM_KEYS, `is_held`, HOLD_TOL) and the
    lock (`require_lock`)."""
    from experiments import E150_heldout_panels_calyx as M
    return M


def atlas():
    """atlas's experiments/E150_input_flies.py: the input flies (`input_flies`, `input_fly`, `lab_input`,
    `zero_deviation_input`, `identities`, `fly_key`)."""
    from experiments import E150_input_flies as I
    return I


def e136():
    """E136's module on its adopted measure for a block (E147's runner's `e136`: measure_strength/)."""
    from experiments import E147_reads as E147R
    return E147R.e136()


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text()) if path.exists() else {}


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n')
    os.replace(tmp, path)


_COMMITS: Dict[str, object] = {}


def commits() -> Dict[str, object]:
    """The checkouts' commits and dirty flags (`H.code_commits()`, scalars only), once per process: the code a lane
    runs is the code it loaded."""
    if not _COMMITS:
        _COMMITS.update({k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))})
    return dict(_COMMITS)


def lane_name(lane: Optional[str] = None) -> str:
    """The lane: '<host>' (the default) or '<host>-<n>' of this host (E147's `lane_name`)."""
    from experiments import E147_reads as E147R
    return E147R.lane_name(lane)


def claim(tag: str, lane: str, root: Path, reclaim: bool = False) -> bool:
    """A read claimed by mkdir of <root>/claims/<tag>/ (E147's `claim`: `reclaim` retakes this lane's own claims only)."""
    from experiments import E147_reads as E147R
    return E147R.claim(tag, lane, root, reclaim)


def tag_of(pt) -> str:
    """A point's tag (disco's `point_tag`)."""
    return disco().point_tag(pt.setting, pt.input, pt.fly, pt.wiring)


def dirs_of(pt) -> List[Path]:
    """A point's run folders (disco's `run_dirs`: the local one, then the archive's twin)."""
    return disco().run_dirs(pt.step, pt.setting, pt.input, pt.wiring, pt.fly)


def _ratio(a, b) -> float:
    try:
        return float(a) / float(b) if float(b) != 0.0 else float('nan')
    except (TypeError, ValueError):
        return float('nan')


# ---------------------------------------------------------------------------
# the inputs

def input_of(fly: str, inp: str) -> pd.DataFrame:
    """Input fly `fly`'s model input on part-B input `inp` (atlas's `input_fly`, the reproducible deviation); the
    zero-deviation input (atlas's `zero_deviation_input`, the lab's input) for disco's IDENTITY_FLY."""
    if fly == disco().IDENTITY_FLY:
        return atlas().zero_deviation_input(inp)
    return atlas().input_fly(fly, inp)


def input_checks(inp: str, lock: Optional[Mapping] = None) -> dict:
    """The input flies of a part-B input before any read (atlas's functions): the zero-deviation input fly is the lab's
    input exactly (values, index, columns); every input fly (atlas's `input_flies`, disco's `input_fly_labels`) has the
    lab input's glomeruli and stimuli and no NaN; the mean over the flies is the lab's input within INPUT_MEAN_TOL of
    the lab input's largest |entry|; atlas's `identities` pass; with the lock's 'input_flies' section (atlas's
    `lock_section`, appended by disco), the lab's, the zero-deviation and every input fly's sha256 are the lock's.
    RuntimeError otherwise. Returns the checks' record."""
    from experiments.E77_input_screen import frame_sha256
    I, M = atlas(), disco()
    lab = I.lab_input(inp)
    zero = I.zero_deviation_input(inp)
    if not (zero.index.equals(lab.index) and zero.columns.equals(lab.columns)
            and np.array_equal(zero.to_numpy(dtype=float), lab.to_numpy(dtype=float))):
        raise RuntimeError(f'{inp}: the zero-deviation input fly is not the lab input')
    flies = list(I.input_flies(inp))
    if tuple(flies) != tuple(M.input_fly_labels(inp)):
        raise RuntimeError(f"{inp}: atlas's input flies {flies} are not disco's {M.input_fly_labels(inp)}")
    ins = {f: I.input_fly(f, inp) for f in flies}
    for f, x in ins.items():
        if not (x.index.equals(lab.index) and x.columns.equals(lab.columns)):
            raise RuntimeError(f"{inp} {f}: the input's glomeruli or stimuli are not the lab input's")
        if not np.isfinite(x.to_numpy(dtype=float)).all():
            raise RuntimeError(f'{inp} {f}: NaN or inf in the input')
    L = lab.to_numpy(dtype=float)
    mean_rel = float(np.abs(np.mean([x.to_numpy(dtype=float) for x in ins.values()], axis=0) - L).max()
                     / np.abs(L).max())
    if mean_rel > INPUT_MEAN_TOL:
        raise RuntimeError(f"{inp}: the mean over the input flies differs from the lab's input by {mean_rel:.3g} of its "
                           'largest entry')
    ids = I.identities([inp])[inp]
    if not ids.get('passed'):
        raise RuntimeError(f"{inp}: atlas's identities fail: {ids}")
    rec = dict(input=inp, lab_sha256=frame_sha256(lab), zero_sha256=frame_sha256(zero), max_mean_rel_diff=mean_rel,
               mean_tol=INPUT_MEAN_TOL, identities=ids,
               flies={f: dict(sha256=frame_sha256(x), n_entries_changed=int((x.to_numpy(dtype=float) != L).sum()))
                      for f, x in ins.items()})
    sec = None if lock is None else (lock.get('input_flies') or {}).get(inp)
    if lock is not None:
        if sec is None:
            raise RuntimeError(f"the lock has no 'input_flies' section for {inp} (disco's --part lock_input_flies)")
        want = dict(sec.get('inputs_sha256') or {})
        got = {f: v['sha256'] for f, v in rec['flies'].items()}
        if want != got or sec.get('lab_input_sha256') != rec['lab_sha256'] \
                or sec.get('zero_deviation_sha256') != rec['zero_sha256']:
            raise RuntimeError(f"{inp}: the input flies' sha256 differ from the lock's 'input_flies' section")
        rec['as_lock'] = True
    return rec


# ---------------------------------------------------------------------------
# the settings

def setting_model(setting: str, inp: str, wiring: str) -> dict:
    """A part-B setting on an input and a wiring: dict(arm: E136's arm name, z: its coordinates (disco's
    `setting_arm`), p0: the parameters its hold starts from (None: E136's `start_params`, the held megamat point),
    start: where that is, STARTS). RuntimeError for an A1-arm setting unless E135 leaves A1 in its 'search' mode (in
    'table' mode E136's `a1_stage` caches its PN table per wiring and panel, not per input)."""
    from experiments import E83_cross_wiring_fit as E83
    start = STARTS.get((setting, inp))
    if start is None:
        raise ValueError(f'{setting=} {inp=}: no read of part B')
    arm, z = disco().setting_arm(setting)
    z = {k: float(v) for k, v in (z or {}).items()}
    if arm == 'A1':
        with e136() as F:
            mode = F.require_e135()['mode']
        if mode != 'search':
            raise RuntimeError(f"A1's PN stage is E135's table (mode {mode!r}), which E136 does not build per input")
    p0 = {k: float(v) for k, v in E83.saved_fit(wiring)['p'].items()} if start == 'fit' else None
    return dict(arm=arm, z=z, p0=p0, start=start)


def lab_reading(setting: str, inp: str, wiring: str) -> dict:
    """The setting's reading at the lab's input on an input and wiring, which an input fly with no deviation reproduces:
    the family's and A1's E136's `load_read` (measure_strength: the family's mixtures run E134's mixtures_held_<w>, its
    validation2 run E136's family_validation2_<w>, A1's E136's A1_<input>_<w>), F1000's and K1000's E139's read of
    F_inhadd1000 / K_inhadd1000 (E139's `load_variant_run`). Returns dict(params, params_off, outputs: {'on', 'off'}:
    (responses, spike counts), run: the SavedRun with its stage matrices, source). FileNotFoundError where it is not
    saved."""
    if setting in ('family', 'A1'):
        with e136() as F:
            pt = F.ReadPoint(F.FAMILY if setting == 'family' else 'A1', inp, wiring, None)
            run = F.load_read(pt)
            src = (f"E134 mixtures_held_{wiring}" if (setting, inp) == ('family', 'mixtures')
                   else f'E136 {F.read_tag(pt)} (measure_strength)')
    elif setting in disco().E139_VARIANT_OF:
        from experiments import E139_normalization_ladder as E139
        with e136() as F:
            pt = F.ReadPoint(disco().E139_VARIANT_OF[setting], inp, wiring, None)
        run = E139.load_variant_run(pt)
        src = f"E139 {E139.point_tag(E139.Point(*E139.parse_variant(pt.arm), inp, wiring))}"
    else:
        raise ValueError(f'{setting=}')
    if run is None:
        raise FileNotFoundError(f'{setting} {inp} {wiring}: the reading at the lab\'s input ({src}) is not saved')
    return dict(params={k: float(v) for k, v in run.info['params'].items()},
                params_off={k: float(v) for k, v in run.info['params_off'].items()},
                outputs={c: (run.conditions[c]['responses'], run.conditions[c]['spike_counts']) for c in ('on', 'off')},
                run=run, source=src)


_OWN: Dict[Tuple[str, str, str], Optional[dict]] = {}


def own_params(setting: str, inp: str, wiring: str) -> Optional[dict]:
    """`lab_reading`'s params, params_off and source (cached; the run itself is not kept); None where it is not
    saved."""
    key = (setting, inp, wiring)
    if key not in _OWN:
        try:
            r = lab_reading(setting, inp, wiring)
            _OWN[key] = dict(params=r['params'], params_off=r['params_off'], source=r['source'])
            del r
        except FileNotFoundError:
            _OWN[key] = None
    return _OWN[key]


# ---------------------------------------------------------------------------
# one read

def n_responses(responses: pd.DataFrame) -> int:
    """The number of responses (two or more spikes) of a responses table."""
    return int((responses.to_numpy(dtype=float) > 0.5).sum())


def pn_terms(kws: Mapping) -> Dict[str, float]:
    """The PN normalization's two terms of a read: the model kwargs' pn_inhadd and pn_inhsc, olfsysm's defaults (E3's
    PN_INHADD_DEFAULT and PN_INHSC_DEFAULT) where the kwargs leave them."""
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT, PN_INHSC_DEFAULT
    return dict(pn_inhadd=float(kws.get('pn_inhadd', PN_INHADD_DEFAULT)),
                pn_inhsc=float(kws.get('pn_inhsc', PN_INHSC_DEFAULT)))


def simulate(setting: str, inp: str, wiring: str, orn: pd.DataFrame, lock134: Mapping, label: str = LABEL) -> dict:
    """One model fly's runs: the setting's model on the wiring with input `orn`, both rates re-held from its start
    (`setting_model`; E147's `hold_with_input`), built at the held parameters and both conditions run with every stage
    saved. Returns dict(out: E134's `run_stages` output, built, params, params_off, hold, kws: the model kwargs beside
    the family's, targets: (target_off, target_on, fraction_off, fraction_on), arm, z, start, p_start: the parameters
    the hold started from, pn: `pn_terms`, e135: E135's mode for an A1-arm setting). RuntimeError where the run differs
    from the hold's outputs."""
    from experiments import E134_population_baseline as B
    from experiments import E147_reads as E147R
    from kcq import stage_readings as R
    m = setting_model(setting, inp, wiring)
    h = E147R.hold_with_input(m['arm'], m['z'], wiring, inp, orn, m['p0'], lock134, label=label)
    hold, kws = h['hold'], dict(h['kws'])
    p, poff = dict(hold['params']), dict(hold['params_off'])
    with e136() as F:
        built = B.build_family(wiring, inp, p, orn=orn, extra_kws=kws or None)
        out = B.run_stages(B.Point(F.PANEL, 'held', wiring), built, p, poff, claw_reader=F.claw_reader_of(m['arm']))
        e135 = None
        if F.base_arm(m['arm']) == 'A1':
            e = F.require_e135()
            e135 = dict(pn_mode=e['mode'], pn_rung=e['rung'], e135_outcome=e['outcome'])
            if F.a1_pn_check(built, wiring, inp) is not None:
                raise RuntimeError(f"{label}: A1's PN stage is E135's table, not the searched normalization")
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    return dict(out=out, built=built, params=p, params_off=poff, hold=hold, kws=kws, targets=tuple(h['targets']),
                arm=m['arm'], z=dict(m['z']), start=m['start'], p_start=dict(h['p0']), pn=pn_terms(kws), e135=e135)


def read_row(pt, sim: Mapping, lane: str, seconds: float) -> dict:
    """A read's row: disco's READ_COLUMNS first, in its order, then this runner's: held_counts and held_exact (and the
    tolerance), E136's arm and the setting's coordinates (z_<name>), E135's mode for an A1-arm setting, where the hold
    started (start, start_fixed_thr, start_wAPLKC_scale), the setting's reading at the lab's input (own_source,
    own_fixed_thr, own_wAPLKC_scale, thr_vs_own, apl_vs_own), the APL-off / APL-on rate ratio, the thread limit and the
    other parameters. 'held' is disco's `is_held` of the row."""
    from experiments import E147_reads as E147R
    from experiments.E77_input_screen import frame_sha256
    M = disco()
    out, p, poff, hold = sim['out'], sim['params'], sim['params_off'], sim['hold']
    n_on, n_off = n_responses(out['on']['responses']), n_responses(out['off']['responses'])
    t_off, t_on, f_off, f_on = sim['targets']
    b_thr, b_apl = bool(hold['at_bound_thr']), bool(hold['at_bound_apl'])
    held_exact, held_counts = E147R.held_flags(n_on, n_off, int(t_on), int(t_off), b_thr or b_apl, M.HOLD_TOL)
    rate = {c: float((out[c]['responses'].to_numpy(dtype=float) > 0.5).mean()) for c in ('on', 'off')}
    vals = dict(tag=tag_of(pt), **M.read_extra(pt), wiring=pt.wiring,
                **{k: float(p[k]) for k in M.PARAM_KEYS}, **{f'off_{k}': float(poff[k]) for k in M.PARAM_KEYS},
                thr_factor=float(hold['thr_factor']), apl_factor=float(hold['apl_factor']), n_on=n_on, n_off=n_off,
                target_on=int(t_on), target_off=int(t_off), frac_on_target=float(f_on), frac_off_target=float(f_off),
                at_bound_thr=b_thr, at_bound_apl=b_apl, held=None, rate_on=rate['on'], rate_off=rate['off'],
                max_count_on=float(out['on']['spike_counts'].to_numpy(dtype=float).max()),
                max_count_off=float(out['off']['spike_counts'].to_numpy(dtype=float).max()),
                input_sha256=frame_sha256(sim['built'].orn), **sim['pn'], hold_n_sims=int(hold['n_sims']),
                seconds=round(float(seconds), 1), host=_host(), lane=lane, time=_now(),
                threads=os.environ.get('OMP_NUM_THREADS'), **commits())
    missing = [c for c in M.READ_COLUMNS if c not in vals]
    if missing:
        raise RuntimeError(f"the row lacks disco's READ_COLUMNS {missing}")
    own = own_params(pt.setting, pt.input, pt.wiring)
    extra = dict(held_counts=held_counts, held_exact=held_exact, hold_tol=M.HOLD_TOL, arm=sim['arm'],
                 **{f'z_{k}': float(v) for k, v in sim['z'].items()}, **(sim.get('e135') or {}),
                 start=sim['start'], start_fixed_thr=float(sim['p_start']['fixed_thr']),
                 start_wAPLKC_scale=float(sim['p_start']['wAPLKC_scale']),
                 own_source=None if own is None else own['source'],
                 own_fixed_thr=np.nan if own is None else float(own['params']['fixed_thr']),
                 own_wAPLKC_scale=np.nan if own is None else float(own['params']['wAPLKC_scale']),
                 thr_vs_own=np.nan if own is None else _ratio(p['fixed_thr'], own['params']['fixed_thr']),
                 apl_vs_own=np.nan if own is None else _ratio(p['wAPLKC_scale'], own['params']['wAPLKC_scale']),
                 rate_ratio=_ratio(rate['off'], rate['on']), thread_limit=os.environ.get('OMP_THREAD_LIMIT'))
    extra.update({k: float(v) for k, v in p.items() if k not in M.PARAM_KEYS and np.isscalar(v)})
    extra.update({f'off_{k}': float(v) for k, v in poff.items() if k not in M.PARAM_KEYS and np.isscalar(v)})
    row = {c: vals[c] for c in M.READ_COLUMNS}
    row.update({k: v for k, v in vals.items() if k not in row})
    row.update({k: v for k, v in extra.items() if k not in row})
    row['held'] = bool(M.is_held(row))
    return row


def read_one(pt, lane: str, root: Path, dirs: Sequence[Path], reclaim: bool = False, done: Optional[set] = None,
             label: str = LABEL) -> Optional[dict]:
    """One read, claimed under `root` (`claim`; None if done, i.e. in `done`, or claimed elsewhere): `simulate` on the
    point's input (`input_of`, built once the claim is held), the run saved in each of `dirs` (E134's step-3 layout,
    with the read's step, setting, input, fly, start and hold in its info), its row (`read_row`) appended to
    <root>/reads_<host>_<lane>.csv and its provenance to <root>/provenance_read_<host>_<lane>.json. The claim is
    released on failure; the read's simulators are dropped and collected before it returns."""
    from experiments import E134_population_baseline as B
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    root = Path(root)
    tag = tag_of(pt)
    if done is not None and tag in done:
        return None
    if not claim(tag, lane, root, reclaim):
        print(f'{label} {tag}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    sim = orn = None
    try:
        lock134 = R.require_lock()
        orn = input_of(pt.fly, pt.input)
        sim = simulate(pt.setting, pt.input, pt.wiring, orn, lock134, label=f'{label} {tag}')
        hold = sim['hold']
        hold_rec = {k: hold.get(k) for k in ('thr_factor', 'apl_factor', 'n_on', 'n_off', 'target_on', 'target_off',
                                             'at_bound_thr', 'at_bound_apl', 'n_sims', 'history')}
        info = dict(model=B.FAMILY, wiring=pt.wiring, panel=pt.input, reading='read', experiment=EXPERIMENT,
                    **disco().read_extra(pt), arm=sim['arm'], z=sim['z'], params=sim['params'],
                    params_off=sim['params_off'], start=sim['start'], p_start=sim['p_start'],
                    targets=list(sim['targets']), hold=hold_rec, **sim['pn'], **(sim.get('e135') or {}), tag=tag,
                    host=_host(), lane=lane, time=_now(), input_sha256=frame_sha256(orn))
        R.save_step3_run(tag, sim['out'], sim['built'].meta, sim['built'].orn, info, dirs)
        row = read_row(pt, sim, lane, time.time() - t0)
        with e136() as F:
            F._append_row(root / f'reads_{_host()}_{lane}.csv', row)
        prov_path = root / f'provenance_read_{_host()}_{lane}.json'
        prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
        prov['points'][tag] = dict(info={k: v for k, v in sim['built'].info.items() if not str(k).startswith('_')},
                                   params=sim['params'], params_off=sim['params_off'], hold=hold_rec,
                                   model=H.model_provenance(orn_deltas=sim['built'].orn))
        _write_json(prov_path, prov)
        print(f"{label} {tag}: {row['seconds']:.0f} s, n on {row['n_on']} / {row['target_on']}, off {row['n_off']} / "
              f"{row['target_off']}, held {row['held']} (exact {row['held_exact']})", flush=True)
        return row
    except BaseException:
        B.release(tag, root=root)
        raise
    finally:
        sim = orn = None
        gc.collect()


# ---------------------------------------------------------------------------
# the identity

def identity_root() -> Path:
    """results/E150_heldout_panels_calyx/identity/ (created): the identity records (the identity runs' rows, claims and
    provenance are the reads', in disco's `results_dir`, where atlas's part-B score reads step 5)."""
    d = disco().results_dir() / IDENTITY_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d


def frame_diff(a: pd.DataFrame, b: pd.DataFrame) -> int:
    """How many entries of two frames differ, their odor columns abbreviated (-1 where their shapes, indices or columns
    differ; E147's `frame_diff`)."""
    from experiments import E147_reads as E147R
    return E147R.frame_diff(a, b)


def identity_compare(pt, dirs: Sequence[Path]) -> dict:
    """An identity read's saved run against the setting's reading at the lab's input (`lab_reading`): the differing
    entries of each condition's responses and spike counts and of every stage matrix the reference saved (one the
    identity run lacks is listed in 'frames_missing' and fails), and whether the parameters are the same; exact when
    every count is 0 and nothing is missing."""
    from kcq import stage_readings as R
    tag = tag_of(pt)
    run = R.load_step3_run(tag, dirs=dirs)
    ref = lab_reading(pt.setting, pt.input, pt.wiring)
    counts, frames, missing = {}, {}, []
    for c in R.CONDITIONS:
        for i, k in enumerate(('responses', 'spike_counts')):
            counts[f'{c}/{k}'] = frame_diff(run.conditions[c][k], ref['outputs'][c][i])
        for k in sorted(set(ref['run'].conditions[c]) - {'responses', 'spike_counts'}):
            if k not in run.conditions[c]:
                missing.append(f'{c}/{k}')
                continue
            frames[f'{c}/{k}'] = frame_diff(run.conditions[c][k], ref['run'].conditions[c][k])
    pa, pb = ref['params'], {k: float(v) for k, v in run.info['params'].items()}
    pao, pbo = ref['params_off'], {k: float(v) for k, v in run.info['params_off'].items()}
    rel = {k: abs(pb[k] / v - 1.0) if v != 0.0 else abs(pb[k]) for k, v in pa.items() if k in pb}
    rec = dict(tag=tag, setting=pt.setting, input=pt.input, wiring=pt.wiring, fly=pt.fly, reference=ref['source'],
               counts=counts, frames=frames, n_frames=len(frames), frames_missing=missing,
               params_equal=pa == pb, params_off_equal=pao == pbo,
               params_max_rel_diff=max(rel.values()) if rel else None, input_sha256=run.info.get('input_sha256'))
    rec['exact'] = bool(all(v == 0 for v in counts.values()) and all(v == 0 for v in frames.values()) and not missing)
    return rec


def identity_records() -> Dict[str, dict]:
    """Every lane's identity records (identity/identity_*.json), by tag; a tag recorded as not exact by any lane stays
    not exact."""
    out: Dict[str, dict] = {}
    for f in sorted(identity_root().glob('identity_*.json')):
        for tag, rec in _read_json(f).get('records', {}).items():
            if tag not in out or not rec.get('exact'):
                out[tag] = rec
    return out


def check_lock_points(step: int, pts: Sequence, lock: Mapping) -> None:
    """The points of a step are the lock's (its part_b points['5'] and ['6'], and step7), in the lock's order;
    RuntimeError otherwise."""
    b = lock.get('part_b') or {}
    want = list(b.get('step7') or []) if int(step) == 7 else list((b.get('points') or {}).get(str(int(step))) or [])
    got = [tag_of(pt) for pt in pts]
    if got != want:
        raise RuntimeError(f"step {step}'s points ({len(got)}) are not the lock's part_b points ({len(want)})")


def identity_points() -> list:
    """disco's step-5 points (the identity runs: the family with IDENTITY_FLY on IDENTITY_WIRING, validation2 then the
    mixtures)."""
    return list(disco().planned_points(IDENTITY_STEP))


def require_identity() -> Dict[str, dict]:
    """The identity records; RuntimeError if an identity has failed or a step-5 point has no exact record."""
    recs = identity_records()
    bad = [t for t, r in recs.items() if not r.get('exact')]
    if bad:
        raise RuntimeError(f'the identity fails on {bad} (results/.../identity/): no read before it is resolved')
    want = [tag_of(pt) for pt in identity_points()]
    missing = [t for t in want if t not in recs]
    if missing:
        raise RuntimeError(f'no exact identity yet for {missing}: run --part identity first')
    return recs


def part_inputs(lock: Optional[Mapping] = None) -> dict:
    """The input checks of both part-B inputs (`input_checks`), against the lock's section where `lock` is given."""
    return {inp: input_checks(inp, lock) for inp in disco().PART_B_INPUTS}


def part_identity(lane: Optional[str] = None, reclaim: bool = False, archive: bool = True) -> dict:
    """After the lock (disco's `require_lock('B')`, with atlas's section), the input checks of both inputs, then each
    step-5 point read as a read (`read_one` in disco's `results_dir`, its row in the reads' table, the run in disco's
    `run_dirs`) and compared with the setting's reading at the lab's input (`identity_compare`), recorded in
    identity/identity_<lane>.json (with the input checks). A point already recorded exact is skipped, one claimed by another lane is left to it, and one already read
    but not recorded is compared from its saved run. RuntimeError on any difference."""
    M = disco()
    lane = lane_name(lane)
    lock = M.require_lock('B')
    root = M.results_dir()
    path = identity_root() / f'identity_{lane}.json'
    rec = _read_json(path) or dict(lane=lane, host=_host(), script=SCRIPT, records={}, input_checks={})
    check_lock_points(IDENTITY_STEP, identity_points(), lock)
    rec['input_checks'] = {k: dict(v, time=_now()) for k, v in part_inputs(lock).items()}
    _write_json(path, rec)
    done = identity_records()
    out: Dict[str, dict] = {}
    for pt in identity_points():
        tag = tag_of(pt)
        if done.get(tag, {}).get('exact'):
            out[tag] = done[tag]
            continue
        dirs = dirs_of(pt) if archive else dirs_of(pt)[:1]
        if tag not in set(M.reads_table().tag.astype(str)):
            row = read_one(pt, lane, root, dirs, reclaim=reclaim, label=f'{LABEL} identity')
            gc.collect()
            if row is None:
                continue
        r = dict(identity_compare(pt, dirs), host=_host(), lane=lane, time=_now(), **commits())
        rec['records'][tag] = r
        _write_json(path, rec)
        out[tag] = r
        print(f"{LABEL} identity {tag}: exact {r['exact']}, counts {r['counts']}, {r['n_frames']} stage frames "
              f"(differing {sum(v != 0 for v in r['frames'].values())}, missing {r['frames_missing']}), params equal "
              f"{r['params_equal']} / {r['params_off_equal']}", flush=True)
        if not r['exact']:
            raise RuntimeError(f'{LABEL} identity fails: {r}')
    return out


# ---------------------------------------------------------------------------
# the reads

def planned(step, reverse: bool = False) -> list:
    """disco's `planned_points(step)` (6 or 7) in a lane's order (`reverse`: from the other end)."""
    step = int(step)
    if step not in READ_STEPS:
        raise ValueError(f'{step=}: the reads are steps {READ_STEPS} (step {IDENTITY_STEP} is --part identity)')
    pts = list(disco().planned_points(step))
    return pts[::-1] if reverse else pts


def part_reads(step, lane: Optional[str] = None, reverse: bool = False, reclaim: bool = False,
               max_reads: Optional[int] = None, archive: bool = True) -> dict:
    """One lane of a step's reads (`planned`), each claimed, skipped when done or claimed elsewhere, its input atlas's
    `input_fly`, saved in disco's `run_dirs` (local only without `archive`), its row in reads_<host>_<lane>.csv; after
    the lock (disco's `require_lock('B')`), the identity (`require_identity`) and the input checks of the step's inputs
    against the lock. `max_reads` stops the lane after that many reads of its own. Returns a summary (reads made here,
    the unheld ones by disco's rule, those whose counts are not exactly at their targets, the step's done and
    planned)."""
    M = disco()
    lane = lane_name(lane)
    lock = M.require_lock('B')
    require_identity()
    pts = planned(step, reverse)
    check_lock_points(int(step), pts[::-1] if reverse else pts, lock)
    for inp in sorted({pt.input for pt in pts}):
        input_checks(inp, lock)
    root = M.results_dir()
    made, unheld, inexact = [], [], []
    for pt in pts:
        dirs = dirs_of(pt)
        row = read_one(pt, lane, root, dirs if archive else dirs[:1], reclaim=reclaim,
                       done=set(M.reads_table().tag.astype(str)))
        gc.collect()
        if row is None:
            continue
        made.append(row['tag'])
        if not row['held']:
            unheld.append(row['tag'])
        if not row['held_exact']:
            inexact.append(row['tag'])
        if max_reads is not None and len(made) >= max_reads:
            break
    tab = M.reads_table()
    want = {tag_of(pt) for pt in pts}
    summary = dict(step=int(step), lane=lane, made_here=len(made), unheld_here=unheld, not_exact_here=inexact,
                   done_of_step=int(tab.tag.astype(str).isin(want).sum()), planned=len(pts))
    print(json.dumps(summary, indent=1), flush=True)
    return summary


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('inputs', 'identity', 'reads'))
    ap.add_argument('--step', choices=('6', '7'), help='--part reads: the step')
    ap.add_argument('--lane', help="'<host>' (default) or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true', help="retake this lane's own stale claims")
    ap.add_argument('--max-reads', type=int)
    ap.add_argument('--no-archive', action='store_true', help='save the runs locally only')
    a = ap.parse_args(argv)
    if a.part in ('identity', 'reads'):
        for k in ('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT'):
            if k not in os.environ:
                print(f'{LABEL}: {k} is not set (CLAUDE.md, "Gotchas": rastermap resets OpenMP to every core without '
                      'OMP_THREAD_LIMIT)', file=sys.stderr, flush=True)
    if a.part == 'inputs':
        try:
            lock = disco().require_lock('B')
        except (NotImplementedError, PermissionError, FileNotFoundError, RuntimeError, KeyError) as e:
            print(f"{LABEL}: no part-B lock yet ({e}); the inputs checked without the lock's sha256", file=sys.stderr)
            lock = None
        print(json.dumps(part_inputs(lock), indent=1, default=str))
    elif a.part == 'identity':
        print(json.dumps(part_identity(a.lane, a.reclaim, not a.no_archive), indent=1, default=str))
    else:
        if a.step is None:
            raise SystemExit('--part reads needs --step 6 or 7')
        part_reads(a.step, a.lane, a.reverse, a.reclaim, a.max_reads, not a.no_archive)


if __name__ == '__main__':
    main()
