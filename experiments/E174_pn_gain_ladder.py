#!/usr/bin/env python3
"""E174, the PN stage without its lateral term, along its gain, with APL's strength read under it: the additive term at
1000, 3141 and 10,000, the PN gain that megamat's fits left open, the hold's ratio at the ends of its band, and the weak
stimuli (experiment_priorities.md, E174; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-10
11:22; notes/new_directions_2026-12-10.md, section 2, item 2). Reads at fixed values named beforehand: no fit, no
search, no olfsysm change (pn_inhadd and pn_inhsc are options).

Definitions (in the committed lock, experiments/E174_lock.json, before any cell is read):
- a cell: an additive term of the PN normalization (TERMS: 1000, 3141, 10,000) by a PN gain on the scale that the rule
  of the input-side screen gives (GAINS: x0.36, x1, x2.4, x6 on E77's `inhsc_for`: pn_inhsc = inhsc_for(pn_inhadd) x
  the gain) by a calyx (CALYCES: 'F', the family's; 'BK', the fitted model's two factors, APL->bouton x0.155 and KC-KC
  x3.24, E139's B and K together); 24 cells ('<calyx>_a<term>_g<gain>', e.g. 'F_a3141_g2p4'). A cell is read as E139
  reads a setting at a rung: E136's `read_at` of A1's model (E135's verdict leaves it in its 'search' mode) at the
  cell's coordinates (`Cell.z`: E136's log factors aplpn and kckc, inhadd = ln(term / olfsysm's default), inhsc =
  ln(gain)), so that E136's `pn_norm_kws` gives pn_inhadd = the term and pn_inhsc = inhsc_for(term) x the gain;
- the fitted model (FITTED, 'A1'): E136's A1 at its classed point on the adopted measure (`fitted_z`: pn_inhadd 1017,
  its gain x1.09 on pn_inhsc, APL->bouton x0.155, KC-KC x3.24, the exact values in the lock);
- the ratio: the hold's APL-off target over its APL-on target. By default the wiring's own (E136's `read_targets`, from
  the wiring's APL16 fit, 2.09 to 2.46); a ratio arm ('<setting>_r1p6', '<setting>_r2p9') holds APL off at RATIOS'
  1.6 or 2.9 times the APL-on fraction (`ratio_targets`), the APL-on target unchanged, in every hold of the arm;
- S, T, the halves, the hold, the readings, the spreads and the classes: E139's (E136's on the measure 'strength');
- the three cells on record (ON_RECORD) are read from their saved runs: the family's calyx at 1000 and at 3141 (E139's
  F_inhadd1000 and F_inhadd3141) and the fitted model's calyx at 1000 (E158's grid cell a1000_k3p24_b0p155), each at
  the gain x1, all read through the same path (E136's `read_at` of A1 at the cell's coordinates);
- the named cells (`name_cells`): of the 24, the N_NAMED with the lowest megamat stage error on S against the fit half
  (the mean over the four S wirings of each wiring's stage error, E139's `name_rungs` rule) among those whose holds are
  met on all four S wirings (E150's `is_held`: both rates within E136's HOLD_TOL of their targets, no factor at a bound).

Parts (CLI `--part`):
- lock (no simulation): experiments/E174_lock.json and results/.../lock.json, byte-identical; commit it before any read;
- identity (part I, two model runs): the family's calyx at 1000 (gain x1, the wiring's own ratio) and the fitted model's
  point read through this path on IDENTITY_WIRING, each against its saved megamat run (E139's F_inhadd1000 read, E136's
  A1 read), 0 differing counts required (identity.json; the lanes refuse otherwise: outcome (z));
- A (part A, `--part A --lane <lane>`): megamat on the eight wirings for the 21 cells not on record: 168 reads, every
  cell's S wirings first, then every cell's T wirings (`part_a_reads`), so that the cells can be named early;
- name (no simulation, after A's S reads): the named cells (named.json);
- B (part B, after `name`): the named cells, the family's calyx at 1000 and the fitted model, each at the ratios 1.6
  and 2.9, megamat on the eight wirings: 80 reads (fewer where a named cell is the family's calyx at 1000);
- c_list (no simulation, after B's S reads): part C's settings (c_list.json, `c_settings`);
- C (part C, after `c_list`): the held-out readings of the named cells and of each ratio arm that improves on its cell on
  S: validation2's baseline input, the mixtures, the APL16 input (APL on and off), and E98's extended input for the
  low-concentration reading at the hold the flies' APL asks for (E102's `step_readings` on E139's `read_beside`), the
  eight wirings each, up to C_CAP reads;
- score: not written yet (NotImplementedError);
- variants: variants.csv for the model-output archive's params.csv.

The lanes (A, B, C) take reads from one list per part in a fixed order (`planned_reads(part)`), each read claimed by
mkdir of results/E174_pn_gain_ladder/claims/<tag>/ (E134's `claim`, as E136's and E139's reads are) and skipped where
done (its row in any lane's reads_<host>_<lane>.csv) or claimed elsewhere; `--reverse` takes the list from its far end
(a second host's lane), `--index` a part of it. Every read saves its runs locally and in the model-output archive
(E134's step-3 layout, `read_dirs`) and its provenance (H.model_provenance) in provenance_read_<host>_<lane>.json.

Outputs: results/E174_pn_gain_ladder/ (lock.json, identity/, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json,
claims/, named.json, c_list.json, variants.csv); runs in outputs/E174_pn_gain_ladder/read/ and
data/model_outputs/E174_pn_gain_ladder/read/, part C's extended runs in .../extended/<variant>/B/<E102's step tag>/.

Holds (CLAUDE.md): Pratyush's hemibrain only (the family's wirings); no olfsysm change; no input factor searched; nothing
published. Concentrations: megamat at 10^-3; every APL16 number involves paa, euc and -aPine, whose model input is the
ORN data within 1 log10 unit of the flies' concentrations; the low-concentration reading rests on estimated inputs.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E174_pn_gain_ladder --part lock
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E174_pn_gain_ladder --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E174_pn_gain_ladder --part A --lane <host>-<n> [--reverse] [--index <i>-<j> ...]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import socket
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, NamedTuple, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E174_pn_gain_ladder'
SCRIPT = 'experiments/E174_pn_gain_ladder.py'
LOCK_COPY = H.HERE / 'experiments' / 'E174_lock.json'
LOCK_NAME = 'lock.json'
LABEL = 'E174'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-10 11:22'
ENTRY = ("experiment_priorities.md item E174 (notes/new_directions_2026-12-10.md, section 2, item 2; planned by "
         + PLANNER + "; moved by hal 2026-12-10 11:57 on Tom's words of 2026-12-10 11:20 in hal's terminal; claimed by "
         "hal 2026-12-10 11:57)")
MEASURE = 'strength'
PANEL = 'megamat'

# the cells: the additive terms, the PN gains (on pn_inhsc, over E77's inhsc_for) and the calyces (log-factor
# multiples of each wiring's own scales, E136's aplpn and kckc; 'BK' is E139's B and K together)
TERMS: Tuple[float, ...] = (1000.0, 3141.0, 10000.0)
GAINS: Tuple[float, ...] = (0.36, 1.0, 2.4, 6.0)
CALYCES: Dict[str, Dict[str, float]] = {'F': {}, 'BK': {'aplpn': 0.155, 'kckc': 3.24}}
CALYX_WORDS: Dict[str, str] = {'F': "the family's calyx factors",
                               'BK': "the fitted model's two factors, APL->bouton x0.155 and KC-KC x3.24"}
# the fitted model (E136's A1 at its classed point)
FITTED = 'A1'
# the ratio arms' APL-off / APL-on targets
RATIOS: Tuple[float, ...] = (1.6, 2.9)
# how many cells are named, and part C's cap
N_NAMED = 3
C_CAP = 240
C_PANELS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')
EXTENDED = 'extended'
READ_PANELS: Tuple[str, ...] = ('megamat',) + C_PANELS + (EXTENDED,)
# part I: the identities' settings and wiring (a T wiring, where E136's A1 megamat runs are reads)
IDENTITY_SETTINGS: Tuple[str, ...] = ('F_a1000_g1', FITTED)
IDENTITY_WIRING = 'P3'
PARTS: Tuple[str, ...] = ('A', 'B', 'C')


@dataclass(frozen=True)
class Cell:
    """One cell: a calyx (CALYCES) at an additive term (TERMS) and a PN gain (GAINS)."""
    calyx: str
    term: float
    gain: float

    @property
    def name(self) -> str:
        """'<calyx>_a<term>_g<gain>' (ASCII, '.' as 'p'), e.g. 'BK_a10000_g0p36'."""
        return f'{self.calyx}_a{_num(self.term)}_g{_num(self.gain)}'

    def z(self) -> Dict[str, float]:
        """The cell's coordinates in E136's A1: aplpn and kckc (ln factors), inhadd = ln(term / olfsysm's default),
        inhsc = ln(gain)."""
        from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT
        f = CALYCES[self.calyx]
        return dict(aplpn=float(np.log(f.get('aplpn', 1.0))), kckc=float(np.log(f.get('kckc', 1.0))),
                    inhadd=float(np.log(self.term / PN_INHADD_DEFAULT)), inhsc=float(np.log(self.gain)))

    def pn_kws(self) -> Dict[str, float]:
        """pn_inhadd (the term) and pn_inhsc (E77's `inhsc_for` of the term times the gain)."""
        from experiments.E77_input_screen import inhsc_for
        return dict(pn_inhadd=float(self.term), pn_inhsc=float(inhsc_for(self.term) * self.gain))


class Read(NamedTuple):
    """One read: a variant (a setting, with a ratio arm's suffix or not) on one panel's input and one wiring."""
    variant: str
    panel: str
    wiring: str


def _num(x: float) -> str:
    return f'{float(x):g}'.replace('.', 'p')


def cells() -> List[Cell]:
    """The 24 cells in the lock's order: by term, then calyx (F, BK), then gain (ascending)."""
    return [Cell(c, t, g) for t in TERMS for c in CALYCES for g in GAINS]


CELLS: Dict[str, Cell] = {c.name: c for c in cells()}
# the cells on record: (experiment, the saved setting's name there)
ON_RECORD: Dict[str, Tuple[str, str]] = {
    'F_a1000_g1': ('E139', 'F_inhadd1000'),
    'F_a3141_g1': ('E139', 'F_inhadd3141'),
    'BK_a1000_g1': ('E158', 'a1000_k3p24_b0p155'),
}


def variant(setting: str, ratio: Optional[float] = None) -> str:
    """A setting (a cell's name or FITTED) with a ratio arm's suffix ('_r1p6') or none (the wiring's own ratio)."""
    if setting not in CELLS and setting != FITTED:
        raise ValueError(f'{setting=}')
    if ratio is None:
        return setting
    if float(ratio) not in RATIOS:
        raise ValueError(f'{ratio=}')
    return f'{setting}_r{_num(ratio)}'


def parse_variant(name: str) -> Tuple[str, Optional[float]]:
    """(setting, ratio or None) of a variant name (`variant`)."""
    s, sep, r = str(name).rpartition('_r')
    if sep and s and (s in CELLS or s == FITTED):
        try:
            ratio = float(r.replace('p', '.'))
        except ValueError:
            ratio = None
        if ratio in RATIOS:
            return s, ratio
    if name in CELLS or name == FITTED:
        return str(name), None
    raise ValueError(f'{name!r} is not a variant of E174')


def read_tag(rd: Read) -> str:
    """'<variant>_<panel>_<wiring>', e.g. 'F_a3141_g2p4_megamat_P3', 'A1_r1p6_megamat_real', 'BK_a1000_g6_extended_M2'."""
    from experiments import E136_stage_population_fit as F
    parse_variant(rd.variant)
    if rd.panel not in READ_PANELS or rd.wiring not in F.WIRINGS:
        raise ValueError(f'{rd}')
    return f'{rd.variant}_{rd.panel}_{rd.wiring}'


# ---------------------------------------------------------------------------
# folders

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'archive' in tests


def out_dir() -> Path:
    """<shared>/results/E174_pn_gain_ladder/ (created)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E174_pn_gain_ladder/."""
    return DIRS.get('archive') or H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E174_pn_gain_ladder/[<part>/] (created)."""
    base = DIRS.get('local') or H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/.../read/, then the archive's read/."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _json_default(x):
    return x.item() if hasattr(x, 'item') else str(x)


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=_json_default) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# the settings' coordinates and the ratio

def setting_z(setting: str) -> Dict[str, float]:
    """A setting's coordinates in E136's A1: a cell's (`Cell.z`) or the fitted model's (E136's `fitted_z` of A1 on
    the measure 'strength')."""
    raise NotImplementedError


def ratio_targets(wiring: str, panel: str, ratio: Optional[float], lock: Optional[Mapping] = None
                  ) -> Tuple[int, int, float, float]:
    """(target_off, target_on, fraction_off, fraction_on) of a read: E136's `read_targets` with the wiring's own ratio
    (`ratio` None), else the APL-on target unchanged and the APL-off fraction `ratio` times the APL-on fraction, its
    count rounded on the read's KCs x odors."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the read lists

def part_a_reads() -> List[Read]:
    """Part A: megamat for the 21 cells not on record, every cell's four S wirings first, then every cell's four T
    wirings (168)."""
    raise NotImplementedError


def part_b_settings(named: Sequence[str]) -> List[str]:
    """Part B's settings: the named cells, then the family's calyx at 1000 and the fitted model, without repeats."""
    raise NotImplementedError


def part_b_reads(named: Optional[Sequence[str]] = None) -> List[Read]:
    """Part B: each of `part_b_settings` at each ratio of RATIOS, megamat, the S wirings then the T wirings (80 where
    no named cell is the family's calyx at 1000); `named` default named.json's."""
    raise NotImplementedError


def part_c_reads(settings: Optional[Sequence[str]] = None) -> List[Read]:
    """Part C: per setting (default c_list.json's), validation2, the mixtures, the APL16 input and the extended input
    on the eight wirings, less the readings on record (`on_record_tag`), at most C_CAP."""
    raise NotImplementedError


def planned_reads(part: str) -> List[Read]:
    """A part's read list in a forward lane's order."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the read

def read(rd: Read, lane: str, reclaim: bool = False, done: Optional[set] = None, root: Optional[Path] = None,
         dirs: Optional[Sequence[Path]] = None, tag: Optional[str] = None) -> Optional[dict]:
    """One read, claimed under `root`/claims/ (default out_dir()): E136's `read_at` of A1's model at the setting's
    coordinates (`setting_z`), both rates held at `ratio_targets`, or for the extended input E139's `read_beside`.
    None if done or claimed elsewhere."""
    raise NotImplementedError


def part_identity(lane: str = 'identity', wiring: str = IDENTITY_WIRING) -> dict:
    """Part I: the family's calyx at 1000 and the fitted model's point through `read` against their saved megamat
    runs; identity.json."""
    raise NotImplementedError


def part_read(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              indices: Optional[Sequence[str]] = None) -> None:
    """A lane of a part's reads, after the committed lock and an exact identity."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# naming, part C's list, the score

def name_cells() -> dict:
    """The named cells on S against the fit half (named.json)."""
    raise NotImplementedError


def c_settings() -> dict:
    """Part C's settings (c_list.json)."""
    raise NotImplementedError


def part_score() -> dict:
    """The score (not written yet)."""
    raise NotImplementedError("E174's score is not written yet: it waits on the reads")


# ---------------------------------------------------------------------------
# the lock

def lock_contents() -> dict:
    """The definitions the lock fixes."""
    raise NotImplementedError


def write_lock() -> dict:
    """experiments/E174_lock.json and results/.../lock.json, the same bytes."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock; PermissionError otherwise."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'identity', 'A', 'name', 'B', 'c_list', 'C', 'score', 'variants', 'list'))
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--index', nargs='+', help="--part A|B|C: reads of the part's list ('<i>' or '<i>-<j>')")
    a = ap.parse_args(argv)
    raise NotImplementedError(a.part)


if __name__ == '__main__':
    main()
