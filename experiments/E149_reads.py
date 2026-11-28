#!/usr/bin/env python3
"""E149's runner: the identity runs and the reads of steps 1 to 3 of the megamat fits' picks under strength and sharing
read where they were not fitted (experiment_priorities.md, E149; planned by a Fable subagent, claude-fable-5-2, spawned
from viki 2026-11-28 04:46; hal's part, beside disco's experiments/E149_two_view_picks.py, which gives the picks, the
points and tags, the folders, the rows' columns, `is_held`, the lock and the score, and is used here as it is).

A pick is a saved evaluation of one megamat fit (disco's `Pick`: its cell, evaluation and E136's four coordinates z of
A1, the ln factors of APL->bouton, KC-KC, the normalization's additive term and the gain on pn_inhsc, from the cell's fit
history). Nothing is fitted, searched or weighted here.

The identity (`--part identity`, before any read): each pick on one of its searched wirings (disco's `identity_wiring`)
at the saved evaluation's own parameters, nothing re-held: the threshold and APL scales of the fit history's row (its
held log factors x_thr, x_apl on the wiring's held megamat point, through E136's own `ArmModel.params_for`, which must give
the row's absolute parameters exactly), A1's normalization at z (E136's `a1_kws`), built as a read builds a model (E134's
`build_family` at those parameters on the megamat input) and run with every stage saved (E134's `run_stages`). It must
give back:
- the evaluation's row of the fit history: every stage's error on that wiring, the error over the stages and after the
  PN dendrites, and both response rates (E136's `StageLoss` inside the cell, on the cell's fit half and the adopted
  measure, as the fit read it), to E136's IDENTITY_TOL;
- the evaluation's saved stages (disco's `eval_tag`, `eval_dirs`: this checkout's outputs, then the archive): 0 differing
  entries in each condition's responses, spike counts and every stage matrix both runs hold, and the same parameters.
  Where no saved stages are reachable the stage check is 'pending' (for the host that holds them; `--part identity
  --picks <pick>` compares again, from the identity run saved here, without simulating).
Records in results/E149_two_view_picks/identity/identity_<host>_<lane>.json. The reads of a step refuse to start until
every pick the step reads has an exact identity (history, parameters and stages) and no identity has failed
(`require_identity`).

A read (`--part reads --step 1|2|3`): disco's `planned_points(step)` in a lane's order.
- On the megamat, validation2, mixture and APL16 inputs: E145's read of a point, at the pick's z: E136's `hold_at` of A1's
  model on the point's wiring and panel (the threshold with APL off, then the APL->KC scale with its tied scales, to the
  panel's operating point, E136's `read_targets`), built again at the held parameters and run with every stage saved,
  which must give the hold's outputs exactly; saved in disco's `run_dirs` (local and the archive). These are the steps of
  E136's `read_at`, made here so that the row can carry disco's READ_COLUMNS first and the held flags beside; a test
  checks that every field `read_at` records is in the row with the same value. Megamat is read on the cell's four read
  wirings (its half 'held', the cell's read half inside E145's `e136_cell`; the score reads the fit half and all the flies
  from the same runs).
- On E98's extended input (step 2): E139's `read_beside` of A1's model at the pick's z, through a `BesideContext` of this
  experiment (its claims, E139's own row and provenance in results/.../extended/, the runs in disco's `extended_dir`,
  E102's part-B layout, local and the archive): held on the lab's APL16 input as the pick's APL16 read holds it (checked
  against that read where it is saved), then run on the 52 stimuli and the blank by E102's `extended_block`, and read by
  E102's rules for the KCs at low concentration and the flies' APL along concentration (E139's `beside_readings`, the
  score's).

A read's row (results/E149_two_view_picks/reads_<host>_<lane>.csv): disco's READ_COLUMNS first, in its order, then every
other field of E136's `read_at` row (the PN terms and E135's mode, the held parameters of both conditions, the targets,
the hold's simulations, threads, the input's sha256, the commits), then this runner's: n_on and n_off, 'held_exact'
(both counts at their targets, no factor at a bound), 'held_counts' (both counts within HOLD_TOL of their targets, no
factor at a bound), and last 'held', disco's `is_held` of the row (the score's rule, on the rates against the target
fractions), the hold's start (the wiring's held
megamat point with the pick's factors: start_fixed_thr, start_wAPLKC_scale), the fit's own threshold and APL scale
(fit_fixed_thr, fit_wAPLKC_scale on a searched wiring; fit_thr_factor and fit_apl_factor, the evaluation's held factors
over its four searched wirings, exp of their mean ln), thr_vs_fit and apl_vs_fit, the APL-off / APL-on rate ratio, the
thread limit. Unheld reads are saved, kept and counted, never dropped.

Lanes and claims (E136's reads, E147's runner): a lane is '<host>' or '<host>-<n>' (E147's `lane_name`), so that two lanes
never write one table; each read is claimed by mkdir of results/.../claims/<tag>/ (the extended reads' of
results/.../extended/claims/<tag>/, E139's `read_beside` claims them) before it starts and skipped when claimed elsewhere
or done (its row in any lane's reads_*.csv, disco's `reads_table`); `--reverse` takes the list from its other end, so that
two lanes meet in the middle; `--reclaim` retakes this lane's own stale claims only (a lane stopped by a crash), never
another lane's (E147's `claim`). A failed read releases its claim. One process runs a lane's reads one after another; each
read's simulators are dropped and collected before the next is built (pyolfsysm's fixed-parameter simulator is a reference
cycle; E136's `_rebuild`, queue c51ee3e).

Outputs:
- outputs/E149_two_view_picks/step<k>/<pick>/<panel>/<wiring>/ (disco's `run_dirs`; E134's step-3 layout) and
  .../step2/<pick>/extended/B/<step>/ (disco's `extended_dir`), each with its archive twin in
  data/model_outputs/E149_two_view_picks/; the identity runs in outputs/.../identity/<pick>/ and the archive's twin.
- <shared>/results/E149_two_view_picks/: reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/;
  extended/ (E139's rows, provenance and claims of the extended reads); identity/ (identity_<host>_<lane>.json, claims/).

Holds (CLAUDE.md, the entry): no olfsysm change (pn_inhadd and pn_inhsc are options at olfsysm b1e89d7; the wirings keep
'first' claws, pinned, as the family's fits have them); nothing fitted, searched or weighted; nothing fitted to a
held-out panel, validation2 read as a held-out panel only; Pratyush's hemibrain only.

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported; a megamat
read takes about 340 s at 16 threads on viki, the APL16 input 220 s, validation2 265 s, the mixtures 150 s and the
extended input 265 s, longer on hal):
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E149_reads --part identity --lane <host> [--picks Xe21 ...]
    ... --part reads --step 1 --lane <host>[-<n>] [--reverse] [--reclaim] [--max-reads N]
    ... --part reads --step 2 --lane <host>[-<n>] [--reverse]
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import json
import os
import socket
import sys
import time
import types
from pathlib import Path
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E149_two_view_picks'
SCRIPT = 'experiments/E149_reads.py'
LABEL = 'E149'
# the steps the identity's default picks are read in (step 3's stopped picks are read only for a cell whose L1 pick
# holds; their identity is asked for with --picks)
IDENTITY_STEPS: Tuple[int, ...] = (1, 2)
# the extended reads' sub-root (E139's `read_beside` writes its claims, rows and provenance under its context's root)
EXTENDED_ROOT = 'extended'
IDENTITY_RUNS = 'identity'


# ---------------------------------------------------------------------------
# disco's module, E136 on its measure, the lane

def disco():
    """disco's experiments/E149_two_view_picks.py: the picks (`picks`, `pick_table`, `Pick`), the points and tags
    (`planned_points`, `Point`, `point_tag`, `read_extra`), the folders (`results_dir`, `local_dir`, `archive_dir`,
    `run_dirs`, `extended_dir`, `identity_dir`), the identity's inputs (`identity_wiring`, `eval_row`, `eval_params`,
    `eval_tag`, `eval_dirs`), the rows (`reads_table`, READ_COLUMNS, `is_held`, HOLD_TOL) and the lock
    (`require_lock`)."""
    from experiments import E149_two_view_picks as M
    return M


def e136():
    """E136's module on the adopted measure for a block (E145's `e136`: strength by odor; restored after)."""
    from experiments import E145_stage_fit_replication as E145
    return E145.e136()


@contextlib.contextmanager
def fit_context(cell: str) -> Iterator[object]:
    """E136 on the adopted measure in the cell a pick's fit was made in, with that fit's records: E136's own cell and
    measure_strength/ folders for A1, E145's `e136_cell` for X, F and W (its searched wirings, its fit half as 'fit')."""
    from experiments import E145_stage_fit_replication as E145
    if cell == 'A1':
        with E145.e136() as F:
            yield F
    else:
        with E145.e136_cell(cell) as F:
            yield F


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


def own_claim(tag: str, lane: str, root: Path) -> Optional[bool]:
    """Whether <root>/claims/<tag>/ is held: None if not, True if by this lane on this host (or an orphan without its
    claim.json older than E147's ORPHAN_CLAIM_S), False otherwise."""
    from experiments import E147_reads as E147R
    d = Path(root) / 'claims' / tag
    if not d.exists():
        return None
    held = _read_json(d / 'claim.json')
    if not held:
        try:
            return time.time() - d.stat().st_mtime >= E147R.ORPHAN_CLAIM_S
        except FileNotFoundError:
            return None
    return held.get('lane') == lane and held.get('host') == _host()


def n_responses(responses: pd.DataFrame) -> int:
    """The number of responses (two or more spikes) of a responses table."""
    return int((responses.to_numpy(dtype=float) > 0.5).sum())


def frame_diff(a: pd.DataFrame, b: pd.DataFrame) -> int:
    """How many entries of two frames differ, their odor columns abbreviated (-1 where their shapes, indices or columns
    differ; E147's `frame_diff`)."""
    from experiments import E147_reads as E147R
    return E147R.frame_diff(a, b)


def _ratio(a, b) -> float:
    try:
        return float(a) / float(b) if float(b) != 0.0 else float('nan')
    except (TypeError, ValueError):
        return float('nan')


# ---------------------------------------------------------------------------
# the picks

def lock_or_none() -> Optional[dict]:
    """disco's committed lock, or None while it is not written (its `require_lock` raises)."""
    try:
        return disco().require_lock()
    except (NotImplementedError, PermissionError, FileNotFoundError, RuntimeError):
        return None


def identity_picks() -> Tuple[Dict[str, object], str]:
    """The picks the identity reads, and where they come from: the lock's (disco's `picks`), or before the lock disco's
    `pick_table` (computed from the same saved tables the lock fixes; the reads wait for the lock)."""
    M = disco()
    lock = lock_or_none()
    if lock is not None:
        return M.picks(lock), 'lock'
    return M.pick_table(), 'pick_table (no lock yet)'


def default_identity_names(ps: Mapping[str, object]) -> List[str]:
    """The picks of steps 1 and 2 (the four L1 picks and F's L0 pick), in the picks' order."""
    return [n for n, p in ps.items() if set(p.steps) & set(IDENTITY_STEPS)]


_FIT_ROWS: Dict[Tuple[str, int], pd.Series] = {}


def fit_row(p) -> pd.Series:
    """The pick's row of its cell's fit history (disco's `eval_row`), cached per process."""
    key = (p.cell, int(p.eval))
    if key not in _FIT_ROWS:
        _FIT_ROWS[key] = disco().eval_row(p)
    return _FIT_ROWS[key]


def fit_own(p, wiring: str) -> dict:
    """The evaluation's own threshold and APL scale beside a read: on a searched wiring the fit history's absolute
    values there (fit_fixed_thr, fit_wAPLKC_scale; NaN on a read wiring), and over its four searched wirings the held
    factors on each wiring's start (fit_thr_factor, fit_apl_factor: exp of the mean of the row's x_thr, x_apl), with
    whether every wiring's hold was within its tolerance (fit_hold_ok)."""
    r = fit_row(p)
    on = wiring in tuple(p.searched)
    return dict(fit_fixed_thr=float(r[f'fixed_thr_{wiring}']) if on else np.nan,
                fit_wAPLKC_scale=float(r[f'wAPLKC_scale_{wiring}']) if on else np.nan,
                fit_thr_factor=float(np.exp(np.mean([float(r[f'x_thr_{w}']) for w in p.searched]))),
                fit_apl_factor=float(np.exp(np.mean([float(r[f'x_apl_{w}']) for w in p.searched]))),
                fit_hold_ok=bool(all(str(r[f'hold_ok_{w}']).lower() in ('true', '1', '1.0') for w in p.searched)))


# ---------------------------------------------------------------------------
# the identity

def identity_tag(pick: str, wiring: str) -> str:
    """'identity_<pick>_<wiring>'."""
    return f'identity_{pick}_{wiring}'


def identity_run_dirs(pick: str) -> List[Path]:
    """Where a pick's identity run is saved: outputs/E149_two_view_picks/identity/<pick>/ and the archive's twin."""
    M = disco()
    rel = Path(IDENTITY_RUNS) / pick
    return [M.local_dir(str(rel)), M.archive_dir() / rel]


def history_columns(stages: Sequence[str], wiring: str) -> List[str]:
    """The fit history's columns an identity run reproduces on its wiring: each stage's error, the error over the stages
    and after the PN dendrites, and both response rates."""
    return ([f'{s}_error_{wiring}' for s in stages] + [f'stage_error_{wiring}', f'stage_error_downstream_{wiring}',
                                                       f'rate_on_{wiring}', f'rate_off_{wiring}'])


def eval_model(F, p, wiring: str) -> dict:
    """The saved evaluation's model on one of its searched wirings, nothing re-held: the fit history's held log factors
    (x_thr, x_apl) on the wiring's held megamat point at the pick's z, through E136's own `ArmModel.params_for` (on the
    start E136's `ArmModel` takes, `start_params`), and A1's model kwargs at z on the megamat input (E136's `arm_kws`,
    `a1_kws`), as a read builds them. Returns dict(z, x_thr, x_apl, params, params_off, kws, orn, checks): the checks
    compare z with the history's, the parameters with disco's `eval_params` (the row's absolute values) and the PN terms
    with the row's, each exactly."""
    from experiments import E134_population_baseline as B
    M = disco()
    r = fit_row(p)
    searched = tuple(F.arm_searched(p.arm))
    z = {k: float(r[f'z_{k}']) for k in searched}
    xt, xa = float(r[f'x_thr_{wiring}']), float(r[f'x_apl_{wiring}'])
    base, base_off = F.start_params(wiring)
    model = types.SimpleNamespace(searched=searched, base={wiring: base}, base_off={wiring: base_off})
    params, params_off, _ = F.ArmModel.params_for(model, wiring, z, xt, xa)
    want = M.eval_params(p, wiring)
    orn = B.panel_input(F.PANEL)
    kws = dict(F.arm_kws(p.arm), **F.a1_kws(wiring, F.PANEL, orn, z))
    pn_row = {k: float(r[f'{k}_{wiring}']) for k in ('pn_inhadd', 'pn_inhsc') if f'{k}_{wiring}' in r.index}
    checks = dict(
        z_as_pick=bool(set(z) == set(p.z) and all(z[k] == float(p.z[k]) for k in z)),
        params={k: [float(want[k]), float(params.get(k, np.nan))] for k in want},
        params_exact=bool(all(float(params.get(k, np.nan)) == float(v) for k, v in want.items())),
        pn={k: [v, float(kws.get(k, np.nan))] for k, v in pn_row.items()},
        pn_exact=bool(pn_row and all(float(kws.get(k, np.nan)) == v for k, v in pn_row.items())),
        pn_as_pick=bool(all(float(kws.get(k, np.nan)) == float(v) for k, v in p.pn_kws.items())))
    return dict(z=z, x_thr=xt, x_apl=xa, params=params, params_off=params_off, kws=kws, orn=orn, checks=checks)


def identity_scores(F, run, wiring: str) -> Dict[str, float]:
    """An identity run scored as the fit scored the evaluation: E136's `StageLoss` on the readable stages (E134's
    verdict), against the cell's fit half (`Flies('fit')`, the measure in force), on this wiring alone (each wiring's
    errors are its own: hal's `wirings_as_flies` scores each wiring's views against the flies), with its rates."""
    from kcq import stage_readings as R
    stages = F.readable_stages(F.require_gate()['classes'])
    res = F.StageLoss(stages, F.Flies('fit', stages), R.require_lock())({wiring: run})
    return dict(res, _stages=list(stages))


def history_check(row: pd.Series, res: Mapping[str, float], stages: Sequence[str], wiring: str,
                  tol: float) -> dict:
    """The identity run's scores against the fit history's row: per column (`history_columns`) [the row's, the run's,
    |difference|], the largest difference and whether every one is within `tol` (a column missing on either side
    fails)."""
    cols, worst, ok = {}, 0.0, True
    for c in history_columns(stages, wiring):
        a = float(row[c]) if c in row.index else np.nan
        b = float(res[c]) if c in res else np.nan
        d = abs(a - b)
        cols[c] = [a, b, d]
        if not np.isfinite(d):
            ok = False
            continue
        worst = max(worst, d)
        ok &= d <= tol
    return dict(columns=cols, max_abs_diff=worst, exact=bool(ok), tol=tol)


def stage_check(p, wiring: str, tag: str) -> dict:
    """The identity run saved here against the evaluation's saved stages (disco's `eval_tag` in `eval_dirs`: this
    checkout's outputs, then the archive): the differing entries of each condition's responses and spike counts and of
    every stage matrix both runs hold, and whether the parameters are the same; status 'exact' (all 0), 'differs', or
    'pending' (no saved stages reachable here: for the host that holds them)."""
    from kcq import stage_readings as R
    M = disco()
    mine = R.load_step3_run(tag, dirs=identity_run_dirs(p.name))
    etag = M.eval_tag(p, wiring)
    dirs = [Path(d) for d in M.eval_dirs(p.cell)]
    src = next((d for d in dirs if (d / f'{etag}_run.json').exists()), None)
    if src is None:
        return dict(status='pending', eval_tag=etag, looked_in=[str(d) for d in dirs],
                    note='no saved stages of the evaluation reachable here: for the host that holds them')
    ref = R.load_step3_run(etag, dirs=[src])
    counts, frames = {}, {}
    for c in R.CONDITIONS:
        for k in ('responses', 'spike_counts'):
            counts[f'{c}/{k}'] = frame_diff(mine.conditions[c][k], ref.conditions[c][k])
        for k in sorted((set(mine.conditions[c]) & set(ref.conditions[c])) - {'responses', 'spike_counts'}):
            frames[f'{c}/{k}'] = frame_diff(mine.conditions[c][k], ref.conditions[c][k])
    pa = {k: float(v) for k, v in (ref.info.get('params') or {}).items()}
    pb = {k: float(v) for k, v in (mine.info.get('params') or {}).items()}
    pao = {k: float(v) for k, v in (ref.info.get('params_off') or {}).items()}
    pbo = {k: float(v) for k, v in (mine.info.get('params_off') or {}).items()}
    exact = bool(counts and all(v == 0 for v in counts.values()) and all(v == 0 for v in frames.values())
                 and pa == pb and pao == pbo)
    return dict(status='exact' if exact else 'differs', eval_tag=etag, source=str(src), counts=counts, frames=frames,
                n_frames=len(frames), params_equal=pa == pb, params_off_equal=pao == pbo)


def identity_records() -> Dict[str, dict]:
    """Every lane's identity records (identity/identity_*.json), by tag; a tag recorded as not exact by any lane stays
    not exact."""
    out: Dict[str, dict] = {}
    for f in sorted(disco().identity_dir().glob('identity_*.json')):
        for tag, rec in _read_json(f).get('records', {}).items():
            if tag not in out or not rec.get('exact'):
                out[tag] = rec
    return out


def _exact(rec: Mapping) -> bool:
    st = (rec.get('stage') or {}).get('status')
    return bool(rec.get('history', {}).get('exact') and rec.get('checks', {}).get('params_exact')
                and rec.get('checks', {}).get('pn_exact') and rec.get('checks', {}).get('z_as_pick') and st == 'exact')


def identity_one(p, wiring: str, lane: str, rec_path: Path, force: bool = False, reclaim: bool = False) -> dict:
    """One pick's identity (the module docstring), claimed under identity/claims/; recorded in `rec_path`. A pick
    already recorded exact is skipped (unless `force`); one whose identity run is saved here and whose history check is
    recorded is compared with the saved stages again without a simulation (a pending stage check); one claimed by
    another lane and not recorded is left to it (None). RuntimeError on any difference; the claim is released on a
    failure of the run itself."""
    from experiments import E134_population_baseline as B
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    M = disco()
    tag = identity_tag(p.name, wiring)
    root = M.identity_dir()
    book = _read_json(rec_path) or dict(lane=lane, host=_host(), script=SCRIPT, records={})
    old = identity_records().get(tag)
    if old and _exact(old) and not force:
        return old
    saved_here = (identity_run_dirs(p.name)[0] / f'{tag}_run.json').exists()
    if old and old.get('history', {}).get('exact') and saved_here and not force:
        rec = dict(old, stage=stage_check(p, wiring, tag), stage_time=_now(), stage_host=_host(), stage_lane=lane)
    else:
        if not claim(tag, lane, root, reclaim or force):
            print(f'{LABEL} identity {tag}: claimed by another lane (identity/claims/{tag}), skipped', flush=True)
            return None
        t0 = time.time()
        built = out = run = None
        try:
            with fit_context(p.cell) as F:
                m = eval_model(F, p, wiring)
                built = B.build_family(wiring, F.PANEL, m['params'], orn=m['orn'], extra_kws=m['kws'] or None)
                out = B.run_stages(B.Point(F.PANEL, 'held', wiring), built, m['params'], m['params_off'],
                                   claw_reader=F.claw_reader_of(p.arm))
                info = dict(model=B.FAMILY, wiring=wiring, panel=F.PANEL, reading='identity', arm=p.arm, z=m['z'],
                            params=m['params'], params_off=m['params_off'], claw_thr=None, tag=tag, host=_host(),
                            lane=lane, time=_now(), experiment=EXPERIMENT, pick=p.name, cell=p.cell, eval=int(p.eval),
                            loss=p.loss, x_thr=m['x_thr'], x_apl=m['x_apl'],
                            **{k: float(v) for k, v in m['kws'].items() if k in ('pn_inhadd', 'pn_inhsc')})
                R.save_step3_run(tag, out, built.meta, built.orn, info, identity_run_dirs(p.name))
                run = F.in_memory_run(tag, out, built, info)
                res = identity_scores(F, run, wiring)
                hc = history_check(fit_row(p), res, res['_stages'], wiring, F.IDENTITY_TOL)
                n_on, n_off = n_responses(out['on']['responses']), n_responses(out['off']['responses'])
                prov = H.model_provenance(orn_deltas=built.orn)
                sha = frame_sha256(built.orn)
        except BaseException:
            B.release(tag, root=root)
            raise
        finally:
            built = out = run = None
            gc.collect()
        rec = dict(tag=tag, pick=p.name, cell=p.cell, eval=int(p.eval), loss=p.loss, wiring=wiring, z=m['z'],
                   x_thr=m['x_thr'], x_apl=m['x_apl'], params=m['params'], params_off=m['params_off'],
                   pn_kws={k: float(v) for k, v in m['kws'].items() if k in ('pn_inhadd', 'pn_inhsc')},
                   checks=m['checks'], history=hc, stages=res['_stages'], n_on=n_on, n_off=n_off,
                   input_sha256=sha, seconds=round(time.time() - t0, 1), host=_host(), lane=lane, time=_now(),
                   threads=os.environ.get('OMP_NUM_THREADS'), thread_limit=os.environ.get('OMP_THREAD_LIMIT'),
                   **commits())
        rec['stage'] = stage_check(p, wiring, tag)
        prov_path = root / f'provenance_identity_{_host()}_{lane}.json'
        pv = _read_json(prov_path) or dict(part='identity', lane=lane, script=SCRIPT, points={})
        pv['points'][tag] = dict(params=m['params'], params_off=m['params_off'], model=prov)
        _write_json(prov_path, pv)
    rec['exact'] = _exact(rec)
    book['records'][tag] = rec
    _write_json(rec_path, book)
    print(f"{LABEL} identity {tag}: history max |diff| {rec['history']['max_abs_diff']:.3g} "
          f"(exact {rec['history']['exact']}), params exact {rec['checks']['params_exact']}, stages "
          f"{rec['stage']['status']}{'' if rec['stage']['status'] == 'pending' else ' ' + str(rec['stage'].get('counts'))}",
          flush=True)
    failed = (not rec['history']['exact'] or not rec['checks']['params_exact'] or not rec['checks']['pn_exact']
              or not rec['checks']['z_as_pick'] or rec['stage']['status'] == 'differs')
    if failed:
        raise RuntimeError(f'{LABEL} identity fails: {tag} ({rec_path})')
    return rec


def part_identity(lane: Optional[str] = None, names: Optional[Sequence[str]] = None,
                  wiring: Optional[str] = None, force: bool = False, reclaim: bool = False) -> dict:
    """The identity runs of `names` (default the picks of steps 1 and 2), one after another, each on disco's
    `identity_wiring` (or `wiring`), recorded in identity/identity_<host>_<lane>.json. Returns the records."""
    M = disco()
    lane = lane_name(lane)
    ps, source = identity_picks()
    names = list(names) if names else default_identity_names(ps)
    bad = [n for n in names if n not in ps]
    if bad:
        raise ValueError(f'{bad} are not picks ({sorted(ps)})')
    path = M.identity_dir() / f'identity_{_host()}_{lane}.json'
    out = {}
    for n in names:
        p = ps[n]
        w = wiring or M.identity_wiring(p)
        if w not in tuple(p.searched):
            raise ValueError(f'{n}: {w} is not one of its searched wirings {p.searched}')
        rec = identity_one(p, w, lane, path, force=force, reclaim=reclaim)
        gc.collect()
        if rec is None:
            continue
        out[rec['tag']] = dict(exact=rec['exact'], history_exact=rec['history']['exact'],
                               history_max_abs_diff=rec['history']['max_abs_diff'], stage=rec['stage']['status'],
                               seconds=rec.get('seconds'), picks_source=source)
    return out


def require_identity(pick_names: Sequence[str]) -> Dict[str, dict]:
    """The identity records; RuntimeError if any identity has failed or a pick of `pick_names` has no exact identity
    (its history row, parameters and saved stages)."""
    recs = identity_records()
    bad = [t for t, r in recs.items() if not r.get('exact') and (not r.get('history', {}).get('exact')
                                                                  or (r.get('stage') or {}).get('status') == 'differs'
                                                                  or not r.get('checks', {}).get('params_exact'))]
    if bad:
        raise RuntimeError(f'the identity fails on {bad} (results/.../identity/): no read before it is resolved')
    have = {r.get('pick') for r in recs.values() if r.get('exact')}
    missing = [n for n in pick_names if n not in have]
    if missing:
        raise RuntimeError(f'no exact identity yet for {missing}: run --part identity --picks {" ".join(missing)} '
                           '(a pending stage check is made on the host that holds the saved stages)')
    return recs


# ---------------------------------------------------------------------------
# one read

def read_row(pt, p, extra: Mapping, h: Mapping, out: Mapping, built, pn_rec: Mapping, seconds: float, lane: str,
             fit: Mapping) -> dict:
    """A read's row: disco's READ_COLUMNS first, in its order, then every other field of E136's `read_at` row in its
    order, then this runner's (n_on, n_off, held_exact, held_counts, hold_tol, the hold's start, the fit's own
    threshold and APL scale, thr_vs_fit, apl_vs_fit, rate_ratio, thread_limit, and 'held': `ordered_row`)."""
    from experiments import E147_reads as E147R
    from experiments.E77_input_screen import frame_sha256
    M = disco()
    hold = h['hold']
    p_on, p_off = dict(hold['params']), dict(hold['params_off'])
    t_off, t_on, f_off, f_on = h['targets']
    rr = {}
    for c in ('on', 'off'):
        rr.update({f'rate_{c}': float((out[c]['responses'].to_numpy(dtype=float) > 0.5).mean()),
                   f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    # the fields of E136's `read_at` row, in its order
    base = dict(tag=pt.tag, arm=p.arm, panel=pt.panel, wiring=pt.wiring, half=pt.half, **extra,
                **{f'z_{k}': float(v) for k, v in p.z.items()}, claw_thr=h.get('claw_thr'), **pn_rec,
                **{k: float(v) for k, v in p_on.items()}, **{f'off_{k}': float(v) for k, v in p_off.items()}, **rr,
                target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
                thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
                at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'], seconds=round(float(seconds), 1),
                host=_host(), lane=lane, time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
                input_sha256=frame_sha256(built.orn), **commits())
    n_on, n_off = n_responses(out['on']['responses']), n_responses(out['off']['responses'])
    held_exact, held_counts = E147R.held_flags(n_on, n_off, int(t_on), int(t_off),
                                               bool(hold['at_bound_thr']) or bool(hold['at_bound_apl']), M.HOLD_TOL)
    p0 = h.get('p0') or {}
    mine = dict(n_on=n_on, n_off=n_off, held_exact=held_exact, held_counts=held_counts, hold_tol=M.HOLD_TOL,
                start_fixed_thr=float(p0.get('fixed_thr', np.nan)),
                start_wAPLKC_scale=float(p0.get('wAPLKC_scale', np.nan)), **fit,
                thr_vs_fit=_ratio(p_on['fixed_thr'], fit.get('fit_fixed_thr')),
                apl_vs_fit=_ratio(p_on['wAPLKC_scale'], fit.get('fit_wAPLKC_scale')),
                rate_ratio=_ratio(rr['rate_off'], rr['rate_on']), thread_limit=os.environ.get('OMP_THREAD_LIMIT'))
    return ordered_row(base, mine)


def ordered_row(base: Mapping, mine: Mapping) -> dict:
    """READ_COLUMNS first (from `base`), then `base`'s other fields, then `mine`'s, with 'held' disco's `is_held` of
    the row (both rates within HOLD_TOL of their target fractions, no factor at a bound: the score's rule) after
    `mine`'s count-based flags; RuntimeError if a READ_COLUMNS field is missing."""
    M = disco()
    vals = dict(base)
    vals.update({k: v for k, v in mine.items() if k not in vals})
    missing = [c for c in M.READ_COLUMNS if c not in vals]
    if missing:
        raise RuntimeError(f"the row lacks disco's READ_COLUMNS {missing}")
    row = {c: vals[c] for c in M.READ_COLUMNS}
    row.update({k: v for k, v in vals.items() if k not in row})
    row['held'] = bool(M.is_held(row))
    return row


def read_one(pt, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None,
             archive: bool = True) -> Optional[dict]:
    """One read on the megamat, validation2, mixture or APL16 input (the module docstring), claimed under
    results/.../claims/ (`claim`; None if done, i.e. in `done`, or claimed elsewhere): E136's `hold_at` of the pick's
    arm at its z on the point's wiring and panel, E134's `build_family` at the held parameters and `run_stages` (which
    must give the hold's outputs exactly), the run saved in disco's `run_dirs` (the local one only without `archive`),
    its row (`read_row`) appended to results/.../reads_<host>_<lane>.csv and its provenance to
    provenance_read_<host>_<lane>.json. The claim is released on failure; the read's simulators are dropped and
    collected before it returns."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    M = disco()
    tag = pt.tag
    if done is not None and tag in done:
        return None
    root = M.results_dir()
    if not claim(tag, lane, root, reclaim):
        print(f'{LABEL} {tag}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    h = built = out = None
    try:
        p = M.picks(lock)[pt.pick]
        extra = M.read_extra(pt, lock)
        dirs = M.run_dirs(pt)
        with e136() as F:
            lock134 = R.require_lock()
            h = F.hold_at(p.arm, dict(p.z), pt.wiring, pt.panel, label=f'{LABEL} {tag}', lock=lock134)
            hold, kws, orn = h['hold'], h['kws'], h['orn']
            built = B.build_family(pt.wiring, pt.panel, hold['params'], orn=orn, extra_kws=kws or None)
            p_on, p_off = dict(hold['params']), dict(hold['params_off'])
            out = B.run_stages(B.Point(F.PANEL, 'held', pt.wiring), built, p_on, p_off,
                               claw_reader=F.claw_reader_of(F.base_arm(p.arm)))
            for c in R.CONDITIONS:
                if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
                    raise RuntimeError(f"{tag} {c}: the saved run differs from the hold's outputs")
            info = dict(model=B.FAMILY, wiring=pt.wiring, panel=pt.panel, reading='read', arm=p.arm, z=dict(p.z),
                        params=p_on, params_off=p_off, claw_thr=h.get('claw_thr'), tag=tag, host=_host(), lane=lane,
                        time=_now(), **extra)
            pn_rec = {}
            if F.base_arm(p.arm) == 'A1':
                e135 = F.require_e135()
                pn_rec = dict(pn_mode=e135['mode'], pn_rung=e135['rung'], e135_outcome=e135['outcome'],
                              **{k: float(v) for k, v in kws.items() if k in ('pn_inhadd', 'pn_inhsc')})
                chk = F.a1_pn_check(built, pt.wiring, pt.panel)
                info.update(pn_rec, pn_check=chk)
                if chk is not None:
                    pn_rec['pn_check_max_abs_diff'] = max(chk['max_abs_diff_set'], chk['max_abs_diff_unset'])
        info.update(experiment=EXPERIMENT, targets=list(h['targets']), p_start=dict(h.get('p0') or {}),
                    hold={k: hold.get(k) for k in ('thr_factor', 'apl_factor', 'n_on', 'n_off', 'target_on',
                                                   'target_off', 'at_bound_thr', 'at_bound_apl', 'n_sims')})
        R.save_step3_run(tag, out, built.meta, built.orn, info, dirs if archive else dirs[:1])
        row = read_row(pt, p, extra, h, out, built, pn_rec, time.time() - t0, lane, fit_own(p, pt.wiring))
        with e136() as F:
            F._append_row(root / f'reads_{_host()}_{lane}.csv', row)
        prov_path = root / f'provenance_read_{_host()}_{lane}.json'
        prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
        prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                                   params=p_on, params_off=p_off, model=H.model_provenance(orn_deltas=built.orn))
        _write_json(prov_path, prov)
        print(f"{LABEL} {tag}: {row['seconds']:.0f} s, n on {row['n_on']} / {row['target_on']}, off {row['n_off']} / "
              f"{row['target_off']}, held {row['held']} (exact {row['held_exact']})", flush=True)
        return row
    except BaseException:
        B.release(tag, root=root)
        raise
    finally:
        h = built = out = None
        gc.collect()


# ---------------------------------------------------------------------------
# one read on E98's extended input (step 2)

def extended_root() -> Path:
    """results/E149_two_view_picks/extended/ (created): E139's claims, rows and provenance of the extended reads."""
    d = disco().results_dir() / EXTENDED_ROOT
    d.mkdir(parents=True, exist_ok=True)
    return d


def same_as_apl16_read(pick: str, wiring: str, hold: Mapping) -> Optional[dict]:
    """A beside hold against the pick's saved APL16 read of step 1 (the same hold on the same input), if saved: whether
    the held parameters and the 16-odor counts are the same (as E139's `_same_as_read`); None if no read is saved."""
    M = disco()
    run = M.load_read(M.Point(1, pick, 'apl16', wiring))
    if run is None:
        return None
    pa = {k: float(v) for k, v in (run.info.get('params') or {}).items()}
    pb = {k: float(v) for k, v in hold['params'].items()}
    same = all(np.array_equal(H.abbrev_columns(run.conditions[c]['spike_counts']).to_numpy(dtype=float),
                              H.abbrev_columns(hold[c][1]).to_numpy(dtype=float)) for c in ('on', 'off'))
    return dict(tag=run.tag, params_equal=pa == pb, counts_equal=bool(same))


def _max_count(d: Path, wiring: str, cond: str) -> float:
    """The largest spike count of an extended run's condition ('on' / 'acute_off'), or NaN where it is not saved."""
    f = Path(d) / f'{wiring}_{cond}_spike_counts.parquet'
    try:
        return float(pd.read_parquet(f).to_numpy(dtype=float).max())
    except Exception:
        return float('nan')


def read_extended(pt, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None) -> Optional[dict]:
    """One read on E98's extended input (step 2): E139's `read_beside` of the pick's arm at its z in this experiment's
    folders (a `BesideContext`: results/.../extended/ for its claims, E139's row and provenance; disco's `extended_dir`
    for the runs; the hold checked against the pick's step-1 APL16 read where saved), then this runner's row
    (`ordered_row`: READ_COLUMNS first, E139's fields, the hold's counts and held flags, the largest spike counts of the
    16 held columns and of the extended run, the fit's own threshold and APL scale) appended to
    results/.../reads_<host>_<lane>.csv. A claim of another lane is left to it, also with `reclaim`. None if done or
    claimed elsewhere."""
    from experiments import E102_antennal_lobe_normalization as E102
    from experiments import E139_normalization_ladder as E139
    from experiments import E147_reads as E147R
    M = disco()
    tag = pt.tag
    if done is not None and tag in done:
        return None
    p = M.picks(lock)[pt.pick]
    if E139.beside_tag(p.name, pt.wiring) != tag:
        raise RuntimeError(f"{tag}: E139's tag of the read is {E139.beside_tag(p.name, pt.wiring)!r}")
    root = extended_root()
    held = own_claim(tag, lane, root)
    if held is not None and not (reclaim and held):
        print(f'{LABEL} {tag}: claimed by another process, skipped', flush=True)
        return None
    pn_inhadd = float(p.pn_kws['pn_inhadd'])
    seen: Dict[str, object] = {}

    def same_as_read(name, wiring, hold):
        seen.update(n_on=int(hold['n_on']), n_off=int(hold['n_off']),
                    max_count_on=float(H.abbrev_columns(hold['on'][1]).to_numpy(dtype=float).max()),
                    max_count_off=float(H.abbrev_columns(hold['off'][1]).to_numpy(dtype=float).max()))
        return same_as_apl16_read(name, wiring, hold)

    def ext_dir(name, a, where):
        if E102.step_tag(float(a)) != E102.step_tag(pn_inhadd):
            raise RuntimeError(f'{tag}: the hold\'s pn_inhadd {a} is not the pick\'s {pn_inhadd}')
        return M.extended_dir(name, where, lock)

    ctx = E139.BesideContext(root=root, ext_dir=ext_dir, label_of=lambda n: (n, pn_inhadd),
                             same_as_read=same_as_read, script=SCRIPT, label=LABEL)
    t0 = time.time()
    try:
        r0 = E139.read_beside(p.name, pt.wiring, lane, bool(held), None, arm=p.arm, z=dict(p.z), ctx=ctx)
    finally:
        gc.collect()
    if r0 is None:
        return None
    d = M.extended_dir(p.name, 'local', lock)
    extra = M.read_extra(pt, lock)
    base = {k: v for k, v in r0.items() if k not in ('setting', 'rung', 'step')}
    base.update(extra)
    base.update(max_count_on=seen.get('max_count_on', np.nan), max_count_off=seen.get('max_count_off', np.nan),
                seconds=round(time.time() - t0, 1))
    n_on, n_off = int(seen.get('n_on', -1)), int(seen.get('n_off', -1))
    held_exact, held_counts = E147R.held_flags(n_on, n_off, int(r0['target_on']), int(r0['target_off']),
                                               bool(r0['at_bound_thr']) or bool(r0['at_bound_apl']), M.HOLD_TOL)
    fit = fit_own(p, pt.wiring)
    mine = dict(n_on=n_on, n_off=n_off, held_exact=held_exact, held_counts=held_counts, hold_tol=M.HOLD_TOL,
                e139_step=r0.get('step'), max_count_on_extended=_max_count(d, pt.wiring, 'on'),
                max_count_off_extended=_max_count(d, pt.wiring, 'acute_off'),
                start_fixed_thr=_ratio(r0['fixed_thr'], r0['thr_factor']),
                start_wAPLKC_scale=_ratio(r0['wAPLKC_scale'], r0['apl_factor']), **fit,
                thr_vs_fit=_ratio(r0['fixed_thr'], fit.get('fit_fixed_thr')),
                apl_vs_fit=_ratio(r0['wAPLKC_scale'], fit.get('fit_wAPLKC_scale')),
                rate_ratio=_ratio(r0['rate_off'], r0['rate_on']), thread_limit=os.environ.get('OMP_THREAD_LIMIT'),
                **commits())
    row = ordered_row(base, mine)
    with e136() as F:
        F._append_row(M.results_dir() / f'reads_{_host()}_{lane}.csv', row)
    print(f"{LABEL} {tag}: {row['seconds']:.0f} s (extended), n on {n_on} / {row['target_on']}, off {n_off} / "
          f"{row['target_off']}, held {row['held']}", flush=True)
    return row


# ---------------------------------------------------------------------------
# a lane

def planned(step, lock: Mapping, reverse: bool = False) -> list:
    """disco's `planned_points(step)` in a lane's order (`reverse`: from the other end)."""
    pts = list(disco().planned_points(int(step), lock=lock))
    return pts[::-1] if reverse else pts


def part_reads(step, lane: Optional[str] = None, reverse: bool = False, reclaim: bool = False,
               max_reads: Optional[int] = None, archive: bool = True) -> dict:
    """One lane of a step's reads (`planned`), each claimed, skipped when done or claimed elsewhere, after the lock and
    the identity of every pick the step reads (`require_identity`); the extended input's reads by `read_extended`, the
    others by `read_one`. `max_reads` stops the lane after that many reads of its own. Returns a summary (reads made
    here, the unheld ones, those whose counts are not exactly at their targets, the step's done and planned)."""
    M = disco()
    lane = lane_name(lane)
    lock = M.require_lock()
    pts = planned(step, lock, reverse)
    require_identity(sorted({pt.pick for pt in pts}))
    made, unheld, inexact = [], [], []
    for pt in pts:
        done = set(M.reads_table().tag.astype(str))
        if pt.panel == M.EXTENDED:
            row = read_extended(pt, lane, lock, reclaim=reclaim, done=done)
        else:
            row = read_one(pt, lane, lock, reclaim=reclaim, done=done, archive=archive)
        gc.collect()
        if row is None:
            continue
        made.append(pt.tag)
        if not row['held']:
            unheld.append(pt.tag)
        if not row['held_exact']:
            inexact.append(pt.tag)
        if max_reads is not None and len(made) >= max_reads:
            break
    tab = M.reads_table()
    want = {pt.tag for pt in pts}
    summary = dict(step=int(step), lane=lane, made_here=len(made), unheld_here=unheld, not_exact_here=inexact,
                   done_of_step=int(tab.tag.astype(str).isin(want).sum()), planned=len(pts))
    print(json.dumps(summary, indent=1), flush=True)
    return summary


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('identity', 'reads'))
    ap.add_argument('--step', choices=('1', '2', '3'), help='--part reads: the step')
    ap.add_argument('--lane', help="'<host>' (default) or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true', help="retake this lane's own stale claims")
    ap.add_argument('--max-reads', type=int)
    ap.add_argument('--no-archive', action='store_true', help='save the runs locally only (not the extended reads)')
    ap.add_argument('--picks', nargs='+', help='--part identity: the picks (default those of steps 1 and 2)')
    ap.add_argument('--wiring', help="--part identity: a searched wiring in place of disco's identity_wiring")
    ap.add_argument('--force', action='store_true', help='--part identity: run again what is recorded exact')
    a = ap.parse_args(argv)
    for k in ('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT'):
        if k not in os.environ:
            print(f'{LABEL}: {k} is not set (CLAUDE.md, "Gotchas": rastermap resets OpenMP to every core without '
                  'OMP_THREAD_LIMIT)', file=sys.stderr, flush=True)
    if a.part == 'identity':
        print(json.dumps(part_identity(a.lane, a.picks, a.wiring, a.force, a.reclaim), indent=1, default=str))
    else:
        if a.step is None:
            raise SystemExit('--part reads needs --step 1, 2 or 3')
        part_reads(a.step, a.lane, a.reverse, a.reclaim, a.max_reads, not a.no_archive)


if __name__ == '__main__':
    main()
