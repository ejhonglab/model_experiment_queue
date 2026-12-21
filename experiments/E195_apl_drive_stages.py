#!/usr/bin/env python3
"""E195, APL driven by the KCs' spikes under the stage target, with and without the boutons' input to APL
(experiment_priorities.md E195; planned by a Fable subagent, claude-fable-5-2, spawned from disco 2026-12-20 23:45;
moved in by disco 2026-12-21 00:04 under the idle-host rule; the planner's full text in the shared directory's
notes/E195_idle_host_planner.md). Reads at fixed values named beforehand: no fit, no search, no input factor, no olfsysm
change. Only Pratyush's hemibrain ('first' claws pinned).

STUB (interface first): signatures, docstrings, the arms and the planned read list; the bodies that raise
NotImplementedError are written next.

The bases: F, the unrefitted family, and A1, the fitted model (E136's), each driving APL by the claws' input
(`pn_claw_to_apl` on) and by the boutons. The arms at each base, every weight and every other option as the base has
them: Sb (`pn_claw_to_apl` off: a KC drives APL only when it spikes, through its KC->APL weights; the boutons' input
kept), S (Sb with the bouton->APL scale at 0, E37's form) and C (the base's drive with the bouton->APL scale at 0).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part lock      # from a clean worktree; commit it
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part copy-lock # once committed
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part step0     # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part identity
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part plan      # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part read --lane <host>-<n> [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part score     # no simulation
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part gates     # no simulation
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from experiments import E190_glomerulus_apl_site_fits as M
from kcq import harness as H

EXPERIMENT = 'E195_apl_drive_stages'
SCRIPT = 'experiments/E195_apl_drive_stages.py'
LOCK_COPY = H.HERE / 'experiments' / 'E195_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from disco 2026-12-20 23:45'
CANONICAL_NAME = "APL driven by the KCs' spikes under the stage target, with and without the boutons' input to APL"
SPEC_NOTE = 'notes/E195_idle_host_planner.md'
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
APL16 = 'apl16'
V2 = 'validation2'
MIXTURES = 'mixtures'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0

# the bases (E171's starts): the fitted model first, as the waves read them
FAMILY, FITTED = 'F', 'A1'
BASES: Tuple[str, ...] = (FITTED, FAMILY)
# the wirings (Tom, 2026-12-20 10:11): the screen on the hemibrain's wiring and M1 (E184's and E190's map wirings)
S_WIRINGS, T_WIRINGS, ALL_WIRINGS = M.S_WIRINGS, M.T_WIRINGS, M.ALL_WIRINGS
SCREEN_WIRINGS: Tuple[str, ...] = ('real', 'M1')
OTHER_WIRINGS: Tuple[str, ...] = tuple(w for w in ALL_WIRINGS if w not in SCREEN_WIRINGS)
IDENTITY_WIRING = 'real'

# ---------------------------------------------------------------------------
# the arms

BASE_ARM = 'base'          # the base's own drive (part I only)
ARMS: Tuple[str, ...] = ('S', 'Sb', 'C')
# an arm's drive: pn_claw_to_apl (olfsysm's mp.kc switch) and whether the bouton->APL scale keeps the base's value
ARM_DRIVES: Dict[str, dict] = {
    BASE_ARM: dict(pn_claw_to_apl=True, boutons_to_apl=True),
    'Sb': dict(pn_claw_to_apl=False, boutons_to_apl=True),
    'S': dict(pn_claw_to_apl=False, boutons_to_apl=False),
    'C': dict(pn_claw_to_apl=True, boutons_to_apl=False),
}
ARM_WORDS: Dict[str, str] = {
    BASE_ARM: "the base's drive: the claws' input (pn_claw_to_apl on) and the boutons'",
    'Sb': "the KCs' spikes with the boutons' input: pn_claw_to_apl off, so a KC drives APL only when it spikes, "
          "through its KC->APL weights; the bouton->APL scale the base's",
    'S': "the KCs' spikes alone: Sb with the bouton->APL scale at 0 (E37's form)",
    'C': "the claws' input alone: the base's drive with the bouton->APL scale at 0",
}
SPIKE_ARMS: Tuple[str, ...] = ('S', 'Sb')
BOUTON_SCALE = 'wPNAPL_scale'      # the bouton->APL scale (olfsysm's rv.pn.wPNAPL_scale)


def arm_params(arm: str, params: Mapping[str, float]) -> Dict[str, float]:
    """An arm's start parameters from its base's (pure): the bouton->APL scale at 0 where the arm drops the boutons'
    input, every other parameter the base's."""
    if arm not in ARM_DRIVES:
        raise ValueError(f'{arm=}')
    p = {k: float(v) for k, v in params.items()}
    if not ARM_DRIVES[arm]['boutons_to_apl']:
        p[BOUTON_SCALE] = 0.0
    return p


def set_drive(mp, arm: str) -> dict:
    """Sets an arm's drive on a built model's olfsysm parameters before any of its simulations (`mp.kc.pn_claw_to_apl`;
    the bouton->APL scale is a parameter, `arm_params`). Returns the record."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# names and the planned reads

WAVES: Dict[str, dict] = {
    'M': dict(words='megamat: three arms, two bases, two wirings', budget=12),
    'A': dict(words='the APL16 input: the same', budget=12),
    'gated': dict(words='at most two final candidates, 28 reads each', budget=56),
}
N_IDENTITY_READS = 4
BUDGET = 84
READ_CAP = BUDGET - N_IDENTITY_READS
GATED = 'gated'
WAVE_PANEL: Dict[str, str] = {'M': PANEL, 'A': APL16}
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'base', 'arm', 'panel', 'wiring', 'listed', 'listed_host',
                                 'listed_commit', 'gate')


def read_tag(base: str, arm: str, panel: str, wiring: str) -> str:
    """'<base>-<arm>_<panel>_<wiring>', e.g. 'A1-S_megamat_real', 'F-base_apl16_real'."""
    if base not in BASES or arm not in ARM_DRIVES:
        raise ValueError(f'{base=} {arm=}')
    if panel not in (PANEL, APL16, V2, MIXTURES) or wiring not in ALL_WIRINGS:
        raise ValueError(f'{panel=} {wiring=}')
    return f'{base}-{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(base, arm, panel, wiring) of a read tag."""
    head, panel, wiring = str(tag).rsplit('_', 2)
    base, arm = head.split('-', 1)
    if read_tag(base, arm, panel, wiring) != tag:
        raise ValueError(f'{tag=}')
    return base, arm, panel, wiring


def _row(wave: str, base: str, arm: str, panel: str, wiring: str, gate: str = '') -> dict:
    return dict(tag=read_tag(base, arm, panel, wiring), wave=wave, base=base, arm=arm, panel=panel, wiring=wiring,
                gate=gate)


def wave_rows(wave: str) -> List[dict]:
    """A screen wave's 12 reads in the entry's order: S at the fitted model, S at the family, then Sb and C (each at
    the fitted model, then the family), each on the hemibrain's wiring, then M1."""
    panel = WAVE_PANEL[wave]
    return [_row(wave, b, a, panel, w) for a in ARMS for b in BASES for w in SCREEN_WIRINGS]


def planned_rows() -> List[dict]:
    """The screen's 24 reads: wave M, then wave A."""
    return wave_rows('M') + wave_rows('A')


IDENTITIES: Tuple[str, ...] = ('Fmegamat', 'A1megamat', 'Fapl16', 'A1apl16')


def identity_rows() -> Dict[str, dict]:
    """Part I's four reads on the hemibrain's wiring: each base's own drive on megamat and on the APL16 input."""
    return {f'{b}{p}': _row('I', b, BASE_ARM, p, IDENTITY_WIRING) for b in (FAMILY, FITTED) for p in (PANEL, APL16)}


def gated_rows(base: str, arm: str) -> List[dict]:
    """A final candidate's 28 reads: megamat and the APL16 input on the six other wirings, then validation2 and the
    mixtures on all eight."""
    rows = [_row(GATED, base, arm, p, w, gate=f'{base}-{arm}') for p in (PANEL, APL16) for w in OTHER_WIRINGS]
    rows += [_row(GATED, base, arm, p, w, gate=f'{base}-{arm}') for p in (V2, MIXTURES) for w in ALL_WIRINGS]
    return rows


# ---------------------------------------------------------------------------
# folders, the lock, the read list, the lanes (bodies next)

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E195_apl_drive_stages/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


fresh = M.fresh


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E195_lock.json), the shared copy the same or it amended."""
    raise NotImplementedError


def read_list() -> pd.DataFrame:
    """Every listed row (read_list.csv, then read_list_gated.csv)."""
    raise NotImplementedError


def reads_table() -> pd.DataFrame:
    """The done reads (every lane's reads_<host>_<lane>.csv, the last row per tag), with a `tag` column."""
    raise NotImplementedError


def identity_state(lock: Optional[Mapping] = None, which: Sequence[str] = IDENTITIES) -> str:
    """'exact' once part I's four reads all return 0 differing counts under the lock; 'failed'; 'missing'."""
    raise NotImplementedError


def row_ready(row: Mapping, lock: Mapping) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not."""
    raise NotImplementedError


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open)."""
    raise NotImplementedError
