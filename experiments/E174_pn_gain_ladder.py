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
- score (no simulation, once every read of parts A, B and C is in; it refuses and names the missing reads before):
  every variant through E139's score (the megamat stages on every stage and view against both halves and all flies,
  the held-out panels, the APL16 rows with the realism bands and the APL-effect statistics) and the classes: E139's
  against the unrefitted family, "adds to the fitted model", "megamat does not see the gain", "recovers the weak
  stimuli", "megamat reads APL's strength" and the outcome letters (`part_score`); beside, gating nothing, the low
  concentration, the largest spike counts, the co-response, the mixtures' rise and aa's somata entry; classes.json
  (with SCORE_JUDGMENTS), score_*.csv, writeup_values.csv; after the planner's rulings on SCORE_JUDGMENTS
  (notes/E174_rulings.md; `require_rulings`), with their additions;
- rulings: the planner's rulings record on SCORE_JUDGMENTS (`--source`, its JSON) to experiments/E174_rulings.json and
  results/.../rulings.json, the same bytes (`make_rulings_record`); commit the copy before the score;
- rulings2: the second ruling's record (notes/E174_rulings_2.md: the hold twins from the saved runs) to
  experiments/E174_rulings_2.json and results/.../rulings_2.json (`make_rulings_2_record`); commit it, and keep the
  first score's tables in results/.../first_score_6804080/, before the score runs again;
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
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E174_pn_gain_ladder --part score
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

def e136():
    """E136's module with its measure set to MEASURE for the block (E139's `e136`)."""
    from experiments import E139_normalization_ladder as L
    return L.e136()


def setting_z(setting: str) -> Dict[str, float]:
    """A setting's coordinates in E136's A1: a cell's (`Cell.z`) or the fitted model's (E136's `fitted_z` of A1 on
    the measure MEASURE)."""
    if setting == FITTED:
        with e136() as F:
            return F.fitted_z(FITTED)
    return CELLS[setting].z()


def setting_labels(name: str) -> Dict[str, object]:
    """A variant's label fields for its rows and run records: the variant, the setting, the calyx, the term, the gain
    (the fitted model's own, from its coordinates), the ratio (None: the wiring's own) and the PN terms."""
    setting, ratio = parse_variant(name)
    if setting == FITTED:
        with e136() as F:
            z = F.fitted_z(FITTED)
            pn = F.pn_norm_kws(z)
        calyx, term, gain = FITTED, float(pn['pn_inhadd']), float(np.exp(z['inhsc']))
    else:
        c = CELLS[setting]
        calyx, term, gain, pn = c.calyx, c.term, c.gain, c.pn_kws()
    return dict(variant=name, setting=setting, calyx=calyx, term=term, gain=gain, ratio=ratio,
                pn_inhadd_cell=float(pn['pn_inhadd']), pn_inhsc_cell=float(pn['pn_inhsc']))


_N_ODORS: Dict[str, int] = {}


def panel_n_odors(panel: str) -> int:
    """The number of odors (stimuli) of a panel's input (E134's `panel_input`), cached."""
    if panel not in _N_ODORS:
        from experiments import E134_population_baseline as B
        _N_ODORS[panel] = int(B.panel_input(panel).shape[1])
    return _N_ODORS[panel]


def ratio_targets(wiring: str, panel: str, ratio: Optional[float], lock: Optional[Mapping] = None
                  ) -> Tuple[int, int, float, float]:
    """(target_off, target_on, fraction_off, fraction_on) of a read: E136's `read_targets` with the wiring's own ratio
    (`ratio` None), else the APL-on target unchanged and the APL-off fraction `ratio` times the APL-on fraction, its
    count rounded on the read's KCs x odors (E134's `held_targets` rule with the ratio in place of the wiring's own)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E83_cross_wiring_fit as E83
    n = panel_n_odors(panel)
    t = tuple(F.read_targets(wiring, panel, n, lock))
    if ratio is None:
        return t
    if float(ratio) not in RATIOS:
        raise ValueError(f'{ratio=}')
    size = int(E83.saved_fit(wiring)['saved']['on'][0].shape[0]) * n
    f_on = float(t[3])
    f_off = f_on * float(ratio)
    return int(round(f_off * size)), int(t[1]), float(f_off), f_on


# ---------------------------------------------------------------------------
# the runs on record

# the panels whose runs on record are this path's (E136's `read_at` of A1 at the cell's coordinates): E139's F rows on
# the APL16 input are E102's saved runs, with the breadth recomputed at the rung, so they are read again here
ON_RECORD_PANELS: Dict[str, Tuple[str, ...]] = {'E139': ('megamat', 'validation2', 'mixtures'),
                                                'E158': ('megamat', 'validation2', 'mixtures', 'apl16')}


def on_record(name: str, panel: str, wiring: str) -> Optional[Tuple[str, List[Path]]]:
    """Where a reading on record is ((tag, folders) for kcq.stage_readings' `load_step3_run`), for a cell of ON_RECORD
    at the wiring's own ratio on a panel of ON_RECORD_PANELS; None otherwise (it is read here)."""
    if name not in ON_RECORD:
        return None
    exp, saved = ON_RECORD[name]
    if panel not in ON_RECORD_PANELS[exp]:
        return None
    if exp == 'E139':
        from experiments import E139_normalization_ladder as L
        return f'{saved}_{panel}_{wiring}', list(L.read_dirs())
    from experiments import E158_calyx_grid_reads as G
    return f'{saved}_{panel}_{wiring}', list(G.run_dirs(G.GRID))


def on_record_row(name: str, panel: str, wiring: str) -> Optional[dict]:
    """The row of a reading on record in its experiment's reads tables (for the hold's check), or None."""
    src = on_record(name, panel, wiring)
    if src is None:
        return None
    exp = ON_RECORD[name][0]
    if exp == 'E139':
        from experiments import E139_normalization_ladder as L
        tab = L.reads_table()
    else:
        from experiments import E158_calyx_grid_reads as G
        tab = G.reads_table(G.GRID)
    r = tab[tab.tag.astype(str) == src[0]] if len(tab) else tab
    return r.iloc[-1].to_dict() if len(r) else None


def is_held(row: Optional[Mapping]) -> bool:
    """E150's `is_held` (E158's runner): both response rates within E136's HOLD_TOL of their target fractions and
    neither factor at a bound; False for no row."""
    from experiments import E158_calyx_grid_reads as G
    return bool(row is not None and G.is_held(row))


# ---------------------------------------------------------------------------
# the read lists

def _ordered_wirings() -> Tuple[Tuple[str, ...], Tuple[str, ...]]:
    from experiments import E136_stage_population_fit as F
    return tuple(F.S_WIRINGS), tuple(F.T_WIRINGS)


def part_a_cells() -> List[str]:
    """Part A's cells: the 24 less those on record, in the lock's order."""
    return [c.name for c in cells() if c.name not in ON_RECORD]


def part_a_reads() -> List[Read]:
    """Part A: megamat for the 21 cells not on record, every cell's four S wirings first, then every cell's four T
    wirings (168), so that the cells can be named on S before T is done."""
    s, t = _ordered_wirings()
    return [Read(c, PANEL, w) for ws in (s, t) for c in part_a_cells() for w in ws]


def part_b_settings(named: Sequence[str]) -> List[str]:
    """Part B's settings: the named cells (in their rank), then the family's calyx at 1000 and the fitted model, each
    once."""
    return list(dict.fromkeys([*named, 'F_a1000_g1', FITTED]))


def part_b_reads(named: Optional[Sequence[str]] = None) -> List[Read]:
    """Part B: each of `part_b_settings` at each ratio of RATIOS, megamat, the S wirings then the T wirings, setting by
    setting (80 where no named cell is the family's calyx at 1000, else 64); `named` default named.json's."""
    if named is None:
        named = require_named()['named']
    s, t = _ordered_wirings()
    return [Read(variant(st, r), PANEL, w) for st in part_b_settings(named) for r in RATIOS for w in s + t]


def part_c_reads(settings: Optional[Sequence[str]] = None, cap: int = C_CAP) -> List[Read]:
    """Part C: per setting (default c_list.json's, in its order), validation2, the mixtures, the APL16 input and the
    extended input, each on the eight wirings, less the readings on record (`on_record`); whole settings only, while
    the list stays within `cap`."""
    if settings is None:
        settings = require_c_list()['settings']
    s, t = _ordered_wirings()
    out: List[Read] = []
    for v in settings:
        rs = [Read(v, p, w) for p in C_PANELS + (EXTENDED,) for w in s + t if on_record(v, p, w) is None]
        if len(out) + len(rs) > cap:
            break
        out += rs
    return out


def planned_reads(part: str) -> List[Read]:
    """A part's read list in a forward lane's order (A: `part_a_reads`; B: `part_b_reads` once named.json is written;
    C: `part_c_reads` once c_list.json is written)."""
    if part == 'A':
        return part_a_reads()
    if part == 'B':
        return part_b_reads()
    if part == 'C':
        return part_c_reads()
    raise ValueError(f'{part=}')


def parse_indices(specs: Sequence[str], n: int) -> List[int]:
    """Read indices from '<i>' and '<i>-<j>' (inclusive) specs, each in [0, n), in the order given without repeats
    (E171's)."""
    out: List[int] = []
    for sp in specs:
        a, sep, b = str(sp).partition('-')
        lo, hi = int(a), int(b) if sep else int(a)
        if not (0 <= lo <= hi < n):
            raise ValueError(f'read index {sp!r} outside 0 to {n - 1}')
        out += list(range(lo, hi + 1))
    return list(dict.fromkeys(out))


# ---------------------------------------------------------------------------
# the read

def reads_table(root: Optional[Path] = None) -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv (in `root`, default out_dir()), the last row per tag."""
    root = out_dir() if root is None else Path(root)
    fs = [pd.read_csv(f) for f in sorted(root.glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def done_tags(root: Optional[Path] = None) -> set:
    """The tags with a row in any lane's table (a row is written after the run is saved: done)."""
    return set(reads_table(root).tag.astype(str))


def _own_claim(tag: str, lane: str, root: Path) -> bool:
    """Whether the claim of `tag` under `root` is this host's and lane's (so that `--reclaim` retakes only a lane's own
    stale claims, never another lane's)."""
    c = _read_json(Path(root) / 'claims' / tag / 'claim.json')
    return bool(c) and c.get('host') == _host() and str(c.get('lane')) == str(lane)


def extended_dir(name: str, pn_inhadd: float, where: str = 'local') -> Path:
    """A variant's folder of extended runs in E102's part-B layout: outputs/E174_pn_gain_ladder/extended/<variant>/B/
    <E102's step tag of its pn_inhadd>/ ('local') or the archive's ('archive')."""
    from experiments import E102_antennal_lobe_normalization as E
    if where not in ('local', 'archive'):
        raise ValueError(f'{where=}')
    base = local_dir(EXTENDED) if where == 'local' else archive_dir() / EXTENDED
    return base / name / 'B' / E.step_tag(float(pn_inhadd))


def load_apl16_run(name: str, wiring: str):
    """A variant's APL16 run (this experiment's read, or on record), or None."""
    from kcq import stage_readings as R
    src = on_record(name, 'apl16', wiring) or (read_tag(Read(name, 'apl16', wiring)), read_dirs())
    try:
        return R.load_step3_run(src[0], dirs=src[1])
    except FileNotFoundError:
        return None


def _same_as_read(name: str, wiring: str, hold: Mapping) -> Optional[dict]:
    """An extended read's hold against the variant's saved APL16 read (`load_apl16_run`), as E139's `_same_as_read`:
    whether the held parameters and the 16-odor counts are the same; None if no read is saved."""
    run = load_apl16_run(name, wiring)
    if run is None:
        return None
    pa = {k: float(v) for k, v in (run.info.get('params') or {}).items()}
    pb = {k: float(v) for k, v in hold['params'].items()}
    same = all(np.array_equal(H.abbrev_columns(run.conditions[c]['spike_counts']).to_numpy(dtype=float),
                              H.abbrev_columns(hold[c][1]).to_numpy(dtype=float)) for c in ('on', 'off'))
    return dict(tag=run.tag, params_equal=pa == pb, counts_equal=bool(same))


def beside_context():
    """E139's `BesideContext` with this experiment's folders, labels and saved APL16 reads."""
    from experiments import E139_normalization_ladder as L
    return L.BesideContext(root=out_dir(), ext_dir=lambda n, a, where: extended_dir(n, a, where),
                           label_of=lambda n: (parse_variant(n)[0], setting_labels(n)['term']),
                           same_as_read=lambda n, w, h: _same_as_read(n, w, h), script=SCRIPT, label=LABEL)


def read(rd: Read, lane: str, reclaim: bool = False, done: Optional[set] = None, root: Optional[Path] = None,
         dirs: Optional[Sequence[Path]] = None, tag: Optional[str] = None, part: Optional[str] = None
         ) -> Optional[dict]:
    """One read, claimed under `root`/claims/<tag>/ (default out_dir(); E134's `claim`), None if done (`done`) or
    claimed elsewhere (`reclaim` retakes only this host's and lane's own claim):
    - on megamat, validation2, the mixtures or the APL16 input, E136's `read_at` of A1's model at the setting's
      coordinates (`setting_z`) on the wiring's held megamat point, both rates held exactly at `ratio_targets` (the
      wiring's own ratio, or the arm's), built again and run with every stage saved, in `dirs` (default `read_dirs`),
      its row with the variant's labels (`setting_labels`) in <root>/reads_<host>_<lane>.csv and its provenance
      (H.model_provenance) in <root>/provenance_read_<host>_<lane>.json;
    - on the extended input, E139's `read_beside` (this experiment's `beside_context`): held on the APL16 input as the
      APL16 read is (at `ratio_targets` of the APL16 input), then run on E98's extended input, in E102's part-B layout
      (`extended_dir`), for E102's low-concentration reading.
    RuntimeError unless E135's verdict leaves A1 in its 'search' mode."""
    from experiments import E139_normalization_ladder as L
    setting, ratio = parse_variant(rd.variant)
    tag = read_tag(rd) if tag is None else tag
    root = out_dir() if root is None else Path(root)
    dirs = read_dirs() if dirs is None else list(dirs)
    if done is not None and tag in done:
        return None
    with e136() as F:
        mode = F.require_e135()['mode']
        if mode != 'search':
            raise RuntimeError(f"E135's verdict puts A1 in mode {mode!r}: its normalization is not the searched one")
        targets = None if ratio is None else ratio_targets(rd.wiring, 'apl16' if rd.panel == EXTENDED else rd.panel,
                                                           ratio)
        z = setting_z(setting)
        rc = bool(reclaim and _own_claim(tag, lane, root))
        if rd.panel == EXTENDED:
            if tag != read_tag(rd) or root != out_dir():
                raise ValueError('an extended read is recorded under its own tag in out_dir()')
            return L.read_beside(rd.variant, rd.wiring, lane, rc, done, arm=FITTED, z=z, ctx=beside_context(),
                                 targets=targets)
        extra = dict(setting_labels(rd.variant), part=part)
        return F.read_at(tag, FITTED, z, rd.wiring, rd.panel, None, lane, root, dirs, reclaim=rc, done=done,
                         extra=extra, label=LABEL, script=SCRIPT, targets=targets)


# ---------------------------------------------------------------------------
# part I: the identities

def identity_root() -> Path:
    """results/E174_pn_gain_ladder/identity/ (created): the identity reads' rows, provenance and claims."""
    d = out_dir() / 'identity'
    d.mkdir(parents=True, exist_ok=True)
    return d


def identity_tag(setting: str, wiring: str) -> str:
    """'identity_<setting>_megamat_<wiring>'."""
    return f'identity_{read_tag(Read(setting, PANEL, wiring))}'


def reference_run(setting: str, wiring: str):
    """The saved megamat run an identity returns: the family's calyx at 1000, E139's F_inhadd1000 read; the fitted
    model, E136's A1 read (a T wiring: on S its megamat runs are its fit's evaluations, not reads)."""
    from kcq import stage_readings as R
    if setting == FITTED:
        with e136() as F:
            if wiring not in F.T_WIRINGS:
                raise ValueError(f"the fitted model's megamat reads are on T, not {wiring}")
            run = F.load_read(F.ReadPoint(FITTED, PANEL, wiring, 'held'))
        if run is None:
            raise FileNotFoundError(f"E136's {FITTED}_{PANEL}_{wiring} read")
        return run
    src = on_record(setting, PANEL, wiring)
    if src is None:
        raise ValueError(f'{setting} has no saved megamat run')
    return R.load_step3_run(src[0], dirs=src[1])


def identity_path() -> Path:
    return out_dir() / 'identity.json'


def part_identity(lane: str = 'identity', wiring: str = IDENTITY_WIRING, settings: Sequence[str] = IDENTITY_SETTINGS
                  ) -> dict:
    """Part I: each of `settings` (the family's calyx at 1000, the fitted model's point) read through `read` on megamat
    on `wiring` (tag `identity_tag`, its row, claim and provenance under identity/, its run locally only, under
    outputs/.../identity/read/), compared with its saved megamat run (`reference_run`) by E158's `compare_runs` (the
    differing entries of each condition's responses and spike counts and of every stage matrix the saved run holds, the
    parameters' largest relative difference). It passes where every count of responses and spike counts is 0 (the
    entry's "0 differing counts"); the stage matrices and parameters are recorded beside ('exact'). A run already saved
    is compared again without running. identity.json in out_dir(), with the lock's sha256 and the commits; RuntimeError
    if it does not pass (outcome (z): it stops)."""
    from experiments import E158_calyx_grid_reads as G
    from kcq import stage_readings as R
    lock = require_lock()
    root, dirs = identity_root(), [local_dir('identity/read')]
    recs = {}
    for s in settings:
        tag = identity_tag(s, wiring)
        t0 = time.time()
        if not any((d / f'{tag}_run.json').exists() for d in dirs):
            read(Read(s, PANEL, wiring), lane, reclaim=True, root=root, dirs=dirs, tag=tag, part='identity')
        run = R.load_step3_run(tag, dirs=dirs)
        ref = reference_run(s, wiring)
        rec = dict(tag=tag, setting=s, wiring=wiring, seconds=round(time.time() - t0, 1), **G.compare_runs(run, ref))
        rec['differing_counts'] = int(sum(abs(v) for v in rec['counts'].values()))
        rec['passes'] = bool(all(v == 0 for v in rec['counts'].values()))
        recs[s] = rec
        print(f"{LABEL} identity {tag}: differing counts {rec['counts']}, passes {rec['passes']}, exact {rec['exact']}",
              flush=True)
    with e136() as F:
        commits = F._commits()
    out = dict(part='identity', passes=bool(all(r['passes'] for r in recs.values())),
               exact=bool(all(r['exact'] for r in recs.values())), records=recs, lock_sha256=lock['sha256'],
               criterion="0 differing counts of responses and spike counts, APL on and APL off (the entry's)",
               host=_host(), lane=lane, time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), script=SCRIPT,
               **commits)
    _write_json(identity_path(), out)
    if not out['passes']:
        raise RuntimeError(f"{LABEL}: an identity fails ({[s for s, r in recs.items() if not r['passes']]}): outcome "
                           "(z), no part is read")
    return out


def require_identity() -> dict:
    """identity.json once it passes for every identity setting under the committed lock; RuntimeError otherwise."""
    rec = _read_json(identity_path())
    if not rec:
        raise RuntimeError(f'{LABEL}: no identity recorded yet: run --part identity first')
    if not rec.get('passes') or set(rec.get('records', {})) != set(IDENTITY_SETTINGS):
        raise RuntimeError(f'{LABEL}: the identity does not pass (identity.json): outcome (z), no part is read')
    return rec


# ---------------------------------------------------------------------------
# the lanes

def part_read(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              indices: Optional[Sequence[str]] = None) -> None:
    """A lane of a part's reads (`planned_reads`), or of those at `indices` ('<i>' or '<i>-<j>'), reversed with
    `reverse` (a lane from the list's far end), skipping what is done or claimed elsewhere, the simulators collected
    after each read; refuses before the committed lock (whose part-A list must be the code's) and a passing identity."""
    import gc
    lock = require_lock()
    if lock.get('part_a', {}).get('tags') != [read_tag(r) for r in part_a_reads()]:
        raise RuntimeError("the lock's part-A list is not the code's")
    require_identity()
    jobs = planned_reads(part)
    if indices:
        jobs = [jobs[i] for i in parse_indices(indices, len(jobs))]
    for rd in (jobs[::-1] if reverse else jobs):
        read(rd, lane, reclaim, done_tags(), part=part)
        gc.collect()


# ---------------------------------------------------------------------------
# the cells' megamat values on S, the named cells and part C's list

def load_variant_run(pt, claw_after: bool = False):
    """The run of a variant's point for E136's score functions (E136's `ReadPoint` with the variant as its arm): a
    reading on record from its experiment (`on_record`), every other this experiment's read; None if absent."""
    from kcq import stage_readings as R
    src = on_record(pt.arm, pt.panel, pt.wiring) or (read_tag(Read(pt.arm, pt.panel, pt.wiring)), read_dirs())
    try:
        return R.load_step3_run(src[0], dirs=src[1])
    except FileNotFoundError:
        return None


def register_variants(F, names: Sequence[str]) -> None:
    """Registers each variant with E136's score functions (`register_variant`, loader `load_variant_run`); the fitted
    model at its own ratio is E136's A1 itself."""
    for v in names:
        if v != FITTED:
            parse_variant(v)
            F.register_variant(v, load_variant_run)


def stages_read(F) -> Tuple[str, ...]:
    """The megamat stages read (E139's `stages_read`, recorded in this experiment's stage_classes.json)."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    _write_json(out_dir() / 'stage_classes.json', dict(measure=F.MEASURE, classes=cl, time=_now(), host=_host(),
                                                       **F._commits()))
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


def row_of(name: str, panel: str, wiring: str, reads: Optional[pd.DataFrame] = None) -> Optional[dict]:
    """A reading's row: on record from its experiment's tables, else this experiment's (`reads`, default
    `reads_table`)."""
    if on_record(name, panel, wiring) is not None:
        return on_record_row(name, panel, wiring)
    reads = reads_table() if reads is None else reads
    r = reads[reads.tag.astype(str) == read_tag(Read(name, panel, wiring))] if len(reads) else reads
    return r.iloc[-1].to_dict() if len(r) else None


def s_values(F, names: Sequence[str], stages: Sequence[str]) -> Dict[str, Optional[Dict[str, Dict[str, float]]]]:
    """Per name, its megamat values on the S wirings against the fit half (E136's `score_megamat` and
    `megamat_values`: per wiring the stage error and each stage's error), None while a run is missing."""
    out = {}
    for v in names:
        sc = F.score_megamat(v, stages, 'fit', F.S_WIRINGS)
        out[v] = None if sc is None else F.megamat_values(sc, stages, F.S_WIRINGS)
    return out


def named_path() -> Path:
    return out_dir() / 'named.json'


def rank_cells(values: Mapping[str, Mapping[str, Mapping[str, float]]], held: Mapping[str, bool],
               n: int = N_NAMED) -> Tuple[List[str], Dict[str, float]]:
    """The named cells: of the cells whose holds are met on all four S wirings (`held`), the `n` with the lowest mean
    over the S wirings of each wiring's megamat stage error (ties by the lock's cell order); with every cell's mean."""
    order = [c.name for c in cells()]
    means = {v: float(np.mean([x['stage'] for x in values[v].values()])) for v in order if values.get(v)}
    ok = [v for v in order if v in means and held.get(v)]
    return sorted(ok, key=lambda v: (means[v], order.index(v)))[:n], means


def name_cells() -> dict:
    """The named cells (no simulation, once every cell's S reads are done): every cell's megamat values on S against the
    fit half (`s_values`; the cells on record from their saved runs) and whether its holds are met on all four S
    wirings (`is_held` of each S read's row), the N_NAMED with the lowest mean stage error among the held
    (`rank_cells`). named.json, with the lock's sha256 and the commits. RuntimeError while a cell's S read is missing."""
    lock = require_lock()
    names = [c.name for c in cells()]
    reads = reads_table()
    with e136() as F:
        stages = stages_read(F)
        register_variants(F, names)
        vals = s_values(F, names, stages)
        missing = [v for v, x in vals.items() if x is None]
        if missing:
            raise RuntimeError(f'{LABEL}: S reads missing for {missing}')
        held = {v: all(is_held(row_of(v, PANEL, w, reads)) for w in F.S_WIRINGS) for v in names}
        named, means = rank_cells(vals, held)
        commits = F._commits()
    out = dict(named=named, n_named=N_NAMED, rule=lock['named_cells']['rule'], stages=list(stages), measure=MEASURE,
               half='fit', wirings='S', means=means, held=held, values=vals, lock_sha256=lock['sha256'],
               host=_host(), time=_now(), **commits)
    _write_json(named_path(), out)
    return out


def require_named() -> dict:
    """named.json (`name_cells`); RuntimeError before it."""
    rec = _read_json(named_path())
    if not rec.get('named'):
        raise RuntimeError(f'{LABEL}: the cells are not named yet: run --part name once part A\'s S reads are done')
    return rec


def c_list_path() -> Path:
    return out_dir() / 'c_list.json'


def improves_on_s(F, arm_v: Mapping[str, float], base_v: Mapping[str, float], spread: float) -> dict:
    """E136's `compare` on the S wirings: a ratio arm's per-wiring megamat stage error against its cell's at the
    wiring's own ratio (against the fit half), with the spread of the classes (E139's: the family's eight wirings
    against the held-out half)."""
    return F.compare(arm_v, base_v, spread, F.S_WIRINGS)


def c_settings() -> dict:
    """Part C's settings (no simulation, once part B's S reads are done): the named cells in their rank, then each ratio
    arm of part B that improves on its cell on S (`improves_on_s`; its cell the setting at the wiring's own ratio, the
    fitted model's its fit's own runs, E136's A1), the largest fall first; the read list then takes whole settings
    while it stays within C_CAP (`part_c_reads`). c_list.json, with every comparison."""
    lock = require_lock()
    nm = require_named()
    named = list(nm['named'])
    arms = [variant(s, r) for s in part_b_settings(named) for r in RATIOS]
    with e136() as F:
        stages = stages_read(F)
        register_variants(F, [c.name for c in cells()] + arms)
        sc = F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS)
        if sc is None:
            raise RuntimeError("the family's megamat runs are missing")
        fam = F.megamat_values(sc, stages, F.WIRINGS)
        spread = F._sd(x['stage'] for x in fam.values())
        vals = s_values(F, arms + part_b_settings(named), stages)
        missing = [v for v, x in vals.items() if x is None]
        if missing:
            raise RuntimeError(f'{LABEL}: S reads missing for {missing}')
        comps = {}
        for a in arms:
            base = parse_variant(a)[0]
            comps[a] = improves_on_s(F, {w: x['stage'] for w, x in vals[a].items()},
                                     {w: x['stage'] for w, x in vals[base].items()}, spread)
        commits = F._commits()
    better = sorted([a for a, c in comps.items() if c.get('improves')], key=lambda a: comps[a]['change'])
    settings = named + better
    reads = part_c_reads(settings)
    kept = list(dict.fromkeys(r.variant for r in reads))
    out = dict(settings=kept, candidates=settings, dropped_by_cap=[s for s in settings if s not in kept],
               n_reads=len(reads), cap=C_CAP, named=named, improving_ratio_arms=better, comparisons=comps,
               spread=spread, rule=lock['part_c']['rule'], lock_sha256=lock['sha256'], host=_host(), time=_now(),
               **commits)
    _write_json(c_list_path(), out)
    return out


def require_c_list() -> dict:
    """c_list.json (`c_settings`); RuntimeError before it."""
    rec = _read_json(c_list_path())
    if 'settings' not in rec:
        raise RuntimeError(f"{LABEL}: part C's list is not written yet: run --part c_list once part B's S reads are done")
    return rec


# ---------------------------------------------------------------------------
# the score (design item 5)

# the classes' bars (the entry's numbers)
ADDS_BAR = 0.020        # "adds to the fitted model": under its megamat stage error by more than this (and 2 SE)
GAIN_BAR = 0.020        # "megamat does not see the gain": megamat moves by less than this along the gain
WEAK_LOW = 0.015        # "recovers the weak stimuli": the KCs' APL-on response rate at the low concentration ...
WEAK_BAR = 0.020        # ... with megamat's stage error within this of the cell at the rule's gain (x1)
APL_STAGES: Tuple[str, ...] = ('kc_claw', 'kc_soma')   # "megamat reads APL's strength": these stages move ...
APL_NEED = 6            # ... beyond their spreads, in one direction, on this many of the eight wirings
# the rulings' additions (notes/E174_rulings.md)
WEAK_NEED_WIRINGS = 6   # beside 'recovers the weak stimuli': this many of the eight wirings at WEAK_LOW or more
WEAK_NEAR = 0.0005      # a low-concentration median this near WEAK_LOW is a near-tie (the entry's 0.015 is rounded)
APL_NEED_T = 3          # beside 'megamat reads APL's strength': this many of T's four wirings, one sign
RECORD_TOL = 0.001      # the record's check: one unit of the last digit the entry quotes
FITTED_CLASS_OF_RECORD = 'holds'
TWIN_KEYS: Tuple[str, ...] = ('thr_factor', 'apl_factor', 'rate_on', 'rate_off')   # the tables' rows, beside
# the hold twins from the saved runs (the second ruling)
TWIN_PARAMS: Tuple[str, ...] = ('params', 'params_off')       # the hold's absolute parameters, APL on and APL off
TWIN_COUNTS: Dict[str, str] = dict(on='n_on', off='n_off')    # condition -> the point record's response count
# the numbers the entry quotes for the references, checked against the score's own (`record_check`); with the two
# cells on record that the entry's table quotes (megamat stage error on T, held-out half)
QUOTED: Dict[str, float] = dict(fitted_T=0.934, family_T=1.049, flies=0.856, spread_kc_claw=0.017,
                                spread_kc_soma=0.057, family_low_on=0.015, F_a1000_g1_T=0.956, F_a3141_g1_T=0.978)
# the co-response (a description): E160's exploring readings
CORESPONSE_READINGS: Tuple[str, ...] = ('megamat/kc_soma', 'apl16/on', 'apl16/off', 'validation2/k')
# the mixtures' rise (beside, no test): E168's model readings read here
RISE_READINGS: Tuple[str, ...] = ('record', 'raw')
# E168's names of the settings it read that are read here (its rises on record, beside)
RISE_ON_RECORD: Dict[str, Tuple[str, str]] = {
    'family': ('saved', 'family'), 'F_a1000_g1': ('saved', 'E139:F_inhadd1000'),
    'F_a3141_g1': ('saved', 'E139:F_inhadd3141'), 'BK_a1000_g1': ('grid', 'a1000_k3p24_b0p155'),
    FITTED: ('saved', 'E136:A1')}
# the low concentration's key among the held-out readings of "megamat does not see the gain"
LOW_KEY = 'extended/low/on'
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
BESIDE_LETTERS: Tuple[str, ...] = ('d', 'e', 'f', 'g')
# the score's readings where the entry, the lock and its judgments were not explicit (the reading nearest E139's)
SCORE_JUDGMENTS: Tuple[str, ...] = (
    "'adds to the fitted model': E136's compare of a variant's megamat stage error with the fitted model's, wiring by "
    "wiring on T against the held-out half, the standard error the classes' (the larger of half the family's spread "
    "and the SD of the changes over sqrt(4)); it adds where the mean change is below -2 standard errors and below "
    "-0.020",
    "'a cell' in (a) to (c) is one of the 24 cells; the ratio arms (the fitted model's included) are compared the same "
    "way beside; a cell that adds whose class against the family is neither 'holds' nor 'megamat only' gives none of "
    "(a) to (c) (the letter is then None and the cells are listed for a planner); (c) only where no cell adds",
    "'along the gain': the cells at one calyx, term and ratio that have a held-out reading, every pair of their gains "
    "compared by E136's compare on T (the mean of the per-wiring changes); megamat's stage error (against the "
    "held-out half) moves by less than 0.020 (absolute) for every pair, and a held-out reading moves beyond its spread "
    "(absolute) for some pair; the held-out readings are E136's HOLDS_PANELS (validation2, the control mixtures, the "
    "APL16 input with APL on and off: the KC population errors on the measure) and the low concentration's APL-on "
    "response rate per wiring (E102's carrying stimulus); the spreads are E139's (the SD over the family's eight "
    "wirings), the low concentration's from E102's identity point per wiring; the APL-effect statistics and the kiwi "
    "mixtures gate nothing and are not among them; megamat's range over all four gains is given beside",
    "'recovers the weak stimuli': the KCs' APL-on response rate at E102's carrying stimulus (ma 10^-7), the median "
    "over the wirings read (E139's beside reading; the entry's 0.015 is the family's on this reading), at 0.015 or "
    "more; 'within 0.020' is the absolute mean change on T against the held-out half; read on a cell at a gain other "
    "than x1 whose cell at x1 (same calyx, term and ratio) is scored, the cell at x1 being the reference",
    "'megamat reads APL's strength': a ratio arm's per-wiring KC-claw and KC-soma population errors (against the "
    "held-out half) minus its setting's at the wiring's own ratio, on all eight wirings; a stage moves where the "
    "change is beyond its spread (E139's: the family's eight wirings, 0.017 and 0.057 quoted) in one direction on 6 of "
    "the 8; the fitted model's S runs are its fit's best evaluation (as the lock's judgment for part C reads it); the "
    "two-sided counts beside",
    "holds: E150's is_held on every row of a variant (this experiment's reads, the extended ones included, and the "
    "rows on record of E139's and E158's reads); a failed hold makes any variant 'no class' (E139's rule); (g) applies "
    "where the variant's setting is a cell at 10,000 or x6, the others are listed beside; the fitted model's own reads "
    "(E136's) are not checked again",
    "the fitted model is classed against the family as E139 classes it (E136's fit_A1.json and its control fall); a "
    "realism band left on a T wiring where the family is inside makes 'no class' (E136's classify, as in E139)",
    "the APL-effect statistics (E67's full_row and E139's apl_effect_parts per APL16 read; E139's price against the "
    "family and against the fitted model), the co-response (E160's run_coresponse at its four exploring readings by "
    "the reading of record), the mixtures' rise (E168's model_rises, record and raw counts, named against its flies on "
    "record, the change from the family) and aa's somata entry (E139's) are descriptions beside: none gates or classes",
    "the reads made on viki at olfsysm cde8ac3 (its new option off) and on hal at b1e89d7 are one model (the lanes' "
    "identities); provenance_score.json lists the olfsysm builds per lane and nothing compares them",
)
# the rulings on SCORE_JUDGMENTS (notes/E174_rulings.md in the shared directory; planned by a Fable subagent,
# claude-fable-5-2, spawned from viki 2026-12-11 07:21), whose ten edits this code carries
RULINGS_COPY = H.HERE / 'experiments' / 'E174_rulings.json'
RULINGS_NAME = 'rulings.json'
RULINGS_NOTE = 'notes/E174_rulings.md'
# the nine judgments' ids, in SCORE_JUDGMENTS' order
JUDGMENT_IDS: Tuple[str, ...] = ('adds_to_fitted', 'cells_and_letters', 'along_the_gain', 'weak_stimuli',
                                 'apl_strength', 'holds', 'fitted_class', 'descriptions', 'builds')
assert len(JUDGMENT_IDS) == len(SCORE_JUDGMENTS)


def check_rulings(rec: Mapping, lock: Mapping, name: str = RULINGS_COPY.name) -> None:
    """A rulings record names the lock's sha256 ('lock_sha256') and its planner ('planner') and rules on every id of
    JUDGMENT_IDS and on no other ('points'); PermissionError otherwise."""
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f"{name} names another lock ({str(rec.get('lock_sha256'))[:12]})")
    got = set(rec.get('points') or {})
    missing, other = [k for k in JUDGMENT_IDS if k not in got], sorted(got - set(JUDGMENT_IDS))
    if missing or other or not rec.get('planner'):
        raise PermissionError(f'{name} does not rule on the nine judgments: missing {missing}, others {other}, '
                              f"planner {rec.get('planner')!r}")


def make_rulings_record(source: Path, log=print) -> dict:
    """Writes the planner's record from `source` (its JSON, checked by `check_rulings` under the committed lock) to
    experiments/E174_rulings.json and results/.../rulings.json, the same bytes; refuses where notes/E174_rulings.md is
    not in the shared directory; a record of other contents is not rewritten. Then commit the copy."""
    lock = require_lock()
    if not (H.shared_dir() / RULINGS_NOTE).exists():
        raise FileNotFoundError(f'{RULINGS_NOTE} is not in the shared directory')
    rec = json.loads(Path(source).read_text())
    check_rulings(rec, lock, Path(source).name)
    txt = json.dumps(rec, indent=1) + '\n'
    shared = out_dir() / RULINGS_NAME
    for q in (RULINGS_COPY, shared):
        if q.exists() and q.read_text() != txt:
            raise RuntimeError(f'{q} exists and differs: the rulings record is not rewritten')
    RULINGS_COPY.write_text(txt)
    tmp = shared.with_name(f'.{RULINGS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, shared)
    log(f'wrote {RULINGS_COPY} and {shared} (sha256 {_sha256_file(RULINGS_COPY)}); commit {RULINGS_COPY.name}')
    return rec


def require_rulings(lock: Mapping) -> dict:
    """The committed rulings record, the same bytes in results/, under the lock's sha256, ruling on the nine ids;
    PermissionError otherwise. `part_score` calls it after `require_reads`."""
    from kcq import stage_readings as R
    if not RULINGS_COPY.exists():
        raise PermissionError(f"{RULINGS_COPY.name}: no rulings on the score's judgments yet")
    if not R._committed(RULINGS_COPY):
        raise PermissionError(f'{RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {RULINGS_COPY.name}')
    rec = json.loads(RULINGS_COPY.read_text())
    check_rulings(rec, lock)
    return dict(rec, sha256=_sha256_file(RULINGS_COPY))


# the second ruling (notes/E174_rulings_2.md in the shared directory; planned by a Fable subagent, claude-fable-5-2,
# spawned from viki 2026-12-11 10:59): after the score of 2026-12-11 10:53 (queue 6804080), whose letter waited on one
# hold twin; the hold twins are read from the saved runs
RULINGS_2_COPY = H.HERE / 'experiments' / 'E174_rulings_2.json'
RULINGS_2_NAME = 'rulings_2.json'
RULINGS_2_NOTE = 'notes/E174_rulings_2.md'
RULINGS_2_IDS: Tuple[str, ...] = ('builds',)     # the one id of JUDGMENT_IDS that the second ruling reads again
FIRST_SCORE_DIR = 'first_score_6804080'          # the first score's tables, kept before the score runs again


def check_rulings_2(rec: Mapping, lock: Mapping, name: str = RULINGS_2_COPY.name) -> None:
    """The second record names the lock's sha256 ('lock_sha256'), the first record's ('first_record_sha256': the
    committed experiments/E174_rulings.json's) and its planner ('planner'), and rules on RULINGS_2_IDS and on no
    other ('points'); PermissionError otherwise."""
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f"{name} names another lock ({str(rec.get('lock_sha256'))[:12]})")
    if rec.get('first_record_sha256') != _sha256_file(RULINGS_COPY):
        raise PermissionError(f"{name} names another first record ({str(rec.get('first_record_sha256'))[:12]})")
    if set(rec.get('points') or {}) != set(RULINGS_2_IDS) or not rec.get('planner'):
        raise PermissionError(f"{name} does not rule on {list(RULINGS_2_IDS)} alone, or names no planner")


def make_rulings_2_record(source: Path, log=print) -> dict:
    """As `make_rulings_record`, for the second record: `source` (checked by `check_rulings_2`) to
    experiments/E174_rulings_2.json and results/.../rulings_2.json, the same bytes; refuses where
    notes/E174_rulings_2.md is not in the shared directory; a record of other contents is not rewritten."""
    lock = require_lock()
    if not (H.shared_dir() / RULINGS_2_NOTE).exists():
        raise FileNotFoundError(f'{RULINGS_2_NOTE} is not in the shared directory')
    rec = json.loads(Path(source).read_text())
    check_rulings_2(rec, lock, Path(source).name)
    txt = json.dumps(rec, indent=1) + '\n'
    shared = out_dir() / RULINGS_2_NAME
    for q in (RULINGS_2_COPY, shared):
        if q.exists() and q.read_text() != txt:
            raise RuntimeError(f'{q} exists and differs: the rulings record is not rewritten')
    RULINGS_2_COPY.write_text(txt)
    tmp = shared.with_name(f'.{RULINGS_2_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, shared)
    log(f'wrote {RULINGS_2_COPY} and {shared} (sha256 {_sha256_file(RULINGS_2_COPY)}); commit {RULINGS_2_COPY.name}')
    return rec


def require_rulings_2(lock: Mapping) -> dict:
    """As `require_rulings`, for the second record: committed, the same bytes in results/, under the lock's sha256
    and the first record's; PermissionError otherwise. `part_score` calls it after `require_rulings`."""
    from kcq import stage_readings as R
    if not RULINGS_2_COPY.exists():
        raise PermissionError(f'{RULINGS_2_COPY.name}: no second ruling (the hold twins from the saved runs) yet')
    if not R._committed(RULINGS_2_COPY):
        raise PermissionError(f'{RULINGS_2_COPY.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / RULINGS_2_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_2_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {RULINGS_2_COPY.name}')
    rec = json.loads(RULINGS_2_COPY.read_text())
    check_rulings_2(rec, lock)
    return dict(rec, sha256=_sha256_file(RULINGS_2_COPY))


def require_first_score_kept() -> None:
    """Before the score runs again over a score written by the first ruling's twin check (a classes.json whose
    'hold_twins' names no 'source'): its tables must be in FIRST_SCORE_DIR; PermissionError otherwise."""
    old = _read_json(out_dir() / 'classes.json')
    if old.get('hold_twins') and 'source' not in old['hold_twins'] \
            and not (out_dir() / FIRST_SCORE_DIR / 'classes.json').exists():
        raise PermissionError(f"keep the first score's tables in {FIRST_SCORE_DIR}/ before the score runs again")


class ReadsMissing(RuntimeError):
    """The score's refusal: a read it needs has no row yet (the message names every one)."""


def listed_reads(lock: Mapping) -> Dict[str, List[str]]:
    """The reads the score needs, per part: A, the lock's list; B and C, `planned_reads` (from named.json and
    c_list.json); a part whose list is not written yet gives its error as its one entry."""
    out = {'A': list(lock['part_a']['tags'])}
    for part in ('B', 'C'):
        try:
            out[part] = [read_tag(r) for r in planned_reads(part)]
        except RuntimeError as e:
            out[part] = [f'(no list yet: {e})']
    return out


def missing_reads(lock: Mapping, root: Optional[Path] = None) -> Dict[str, List[str]]:
    """Per part, the listed reads (`listed_reads`) with no row in any lane's reads_<host>_<lane>.csv (in `root`,
    default out_dir()), and under 'on record' the runs on record (`on_record`) whose <tag>_run.json is in none of their
    folders; empty when every read is in."""
    from experiments import E136_stage_population_fit as F
    done = done_tags(root)
    out: Dict[str, List[str]] = {}
    for part, tags in listed_reads(lock).items():
        m = [t for t in tags if t not in done]
        if m:
            out[part] = m
    rec = []
    for name in ON_RECORD:
        for p in READ_PANELS:
            for w in F.WIRINGS:
                src = on_record(name, p, w)
                if src is not None and not any((Path(d) / f'{src[0]}_run.json').exists() for d in src[1]):
                    rec.append(src[0])
    if rec:
        out['on record'] = rec
    return out


def missing_message(miss: Mapping[str, Sequence[str]]) -> str:
    """The refusal's message: how many reads are missing, then every one, by part."""
    n = sum(len(v) for v in miss.values())
    return '\n'.join([f'{LABEL}: the score refuses: {n} read(s) it needs are not in yet:']
                     + [f'  part {p} ({len(t)}): ' + ', '.join(t) for p, t in miss.items()])


def require_reads(lock: Mapping, root: Optional[Path] = None) -> None:
    """ReadsMissing (`missing_message`) while any read the score needs is missing (`missing_reads`)."""
    miss = missing_reads(lock, root)
    if miss:
        raise ReadsMissing(missing_message(miss))


def ratio_arms(named: Sequence[str]) -> List[str]:
    """Part B's ratio arms: each of `part_b_settings` at each ratio."""
    return [variant(s, r) for s in part_b_settings(named) for r in RATIOS]


def score_names(named: Sequence[str]) -> List[str]:
    """The variants scored beside the family and the fitted model: the 24 cells, then part B's ratio arms."""
    return [c.name for c in cells()] + ratio_arms(named)


_LABELS: Dict[str, Dict[str, object]] = {}


def score_labels(name: str) -> Dict[str, object]:
    """A scored name's label columns: setting, calyx, term, gain and ratio (`setting_labels`); the family's term is
    olfsysm's default, its gain not on inhsc_for's scale (NaN). Cached."""
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT
    if name not in _LABELS:
        if name == 'family':
            _LABELS[name] = dict(setting=name, calyx=name, term=float(PN_INHADD_DEFAULT), gain=np.nan, ratio=None)
        else:
            lab = setting_labels(name)
            _LABELS[name] = {k: lab[k] for k in ('setting', 'calyx', 'term', 'gain', 'ratio')}
    return dict(_LABELS[name])


def variant_rows(name: str, reads: pd.DataFrame) -> Tuple[List[dict], List[str]]:
    """Every row of a variant's reads: this experiment's (its rows in `reads`) and its readings on record (their rows in
    their experiment's tables, `on_record_row`); with the tags on record that have no row."""
    from experiments import E136_stage_population_fit as F
    rows = reads[reads.variant.astype(str) == name].to_dict('records') if len(reads) and 'variant' in reads else []
    no_row = []
    for p in READ_PANELS:
        for w in F.WIRINGS:
            src = on_record(name, p, w)
            if src is None:
                continue
            r = on_record_row(name, p, w)
            if r is None:
                no_row.append(src[0])
            else:
                rows.append(r)
    return rows, no_row


def holds_of(name: str, reads: pd.DataFrame) -> dict:
    """A variant's holds (E150's `is_held` on every row of `variant_rows`): the failed reads' tags, the rows read and
    the tags on record without a row."""
    rows, no_row = variant_rows(name, reads)
    return dict(failed=[str(r['tag']) for r in rows if not is_held(r)], n_rows=len(rows), no_row=no_row)


def _stage_of(mega: Mapping, v: str, key: str = 'stage') -> Dict[str, float]:
    return {w: float(x[key]) for w, x in mega.get(v, {}).items()}


def adds_to_fitted(mega: Mapping[str, Mapping[str, Mapping[str, float]]], spread: float, names: Sequence[str],
                   wirings: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """"Adds to the fitted model", per name (the fitted model and names without megamat values left out): E136's
    `compare` of its megamat stage error with the fitted model's, wiring by wiring on `wirings` (default T; `mega` the
    values against the held-out half), with the classes' spread; 'adds' where the mean change is below -IMPROVE_SE
    standard errors and below -ADDS_BAR."""
    from experiments import E136_stage_population_fit as F
    wirings = F.T_WIRINGS if wirings is None else tuple(wirings)
    base = _stage_of(mega, FITTED)
    out = {}
    for v in names:
        if v == FITTED or v not in mega:
            continue
        c = F.compare(_stage_of(mega, v), base, spread, wirings)
        c['adds'] = bool(c.get('complete') and c['improves'] and c['change'] < -ADDS_BAR)
        out[v] = c
    return out


def gain_groups(names: Sequence[str]) -> Dict[str, List[str]]:
    """The names along the gain: the cells and their ratio arms grouped by calyx, term and ratio ('<calyx>_a<term>'
    with the ratio arm's suffix), each group in the gains' order; groups of two or more."""
    groups: Dict[str, List[str]] = {}
    for v in names:
        try:
            s, r = parse_variant(v)
        except ValueError:
            continue
        if s not in CELLS:
            continue
        c = CELLS[s]
        groups.setdefault(f'{c.calyx}_a{_num(c.term)}' + ('' if r is None else f'_r{_num(r)}'), []).append(v)
    return {k: sorted(vs, key=lambda v: CELLS[parse_variant(v)[0]].gain) for k, vs in groups.items() if len(vs) > 1}


def does_not_see_gain(mega: Mapping[str, Mapping[str, Mapping[str, float]]],
                      readings: Mapping[str, Mapping[str, Mapping[str, float]]], spreads: Mapping[str, float],
                      names: Sequence[str], wirings: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """"Megamat does not see the gain", per group of `gain_groups` among the names with a held-out reading
    (`readings`: per key, per name, per wiring; `spreads`: 'stage' and each key): every pair of gains in the group
    compared by E136's `compare` on `wirings` (default T), the higher gain against the lower: megamat's stage error
    (`mega`, against the held-out half) and each held-out reading both names have. A pair keeps megamat still where its
    absolute mean change is under GAIN_BAR; a reading moves where its absolute mean change is beyond its spread. The
    class ('cls') where megamat is still for every pair and some reading moves for some pair; with, beside, megamat's
    range over every gain of the group that has megamat values (the group's cells at the gains not read on the
    held-out inputs included)."""
    from experiments import E136_stage_population_fit as F
    wirings = F.T_WIRINGS if wirings is None else tuple(wirings)
    have = [v for v in names if any(readings[k].get(v) for k in readings)]
    every = gain_groups([v for v in mega if v != FITTED])
    out = {}
    for key, vs in gain_groups(have).items():
        pairs = []
        for i, a in enumerate(vs):
            for b in vs[i + 1:]:
                m = F.compare(_stage_of(mega, b), _stage_of(mega, a), spreads['stage'], wirings)
                rd = {}
                for k, by in readings.items():
                    if by.get(a) and by.get(b):
                        sp = float(spreads.get(k, np.nan))
                        c = F.compare(by[b], by[a], sp, wirings)
                        c['moves'] = bool(c.get('complete') and np.isfinite(sp) and abs(c['change']) > sp)
                        rd[k] = c
                pairs.append(dict(lower=a, higher=b, megamat=m,
                                  megamat_still=bool(m.get('complete') and abs(m['change']) < GAIN_BAR), readings=rd,
                                  moved=[k for k, c in rd.items() if c['moves']]))
        complete = bool(pairs) and all(p['megamat'].get('complete') for p in pairs)
        still = complete and all(p['megamat_still'] for p in pairs)
        moved = sorted({k for p in pairs for k in p['moved']})
        means = {v: float(np.mean([mega[v][w]['stage'] for w in wirings])) for v in every.get(key, vs)
                 if v in mega and all(w in mega[v] for w in wirings)}
        out[key] = dict(variants=vs, gains=[CELLS[parse_variant(v)[0]].gain for v in vs], pairs=pairs,
                        complete=complete, megamat_still=bool(still), readings_moved=moved, cls=bool(still and moved),
                        megamat_means_all_gains=means,
                        megamat_range_all_gains=float(max(means.values()) - min(means.values())) if means else np.nan)
    return out


def recovers_weak(mega: Mapping[str, Mapping[str, Mapping[str, float]]], low: Mapping[str, float], spread: float,
                  wirings: Optional[Sequence[str]] = None,
                  low_by_wiring: Optional[Mapping[str, Mapping[str, float]]] = None,
                  failed: Sequence[str] = ()) -> Dict[str, dict]:
    """"Recovers the weak stimuli", per name with a low-concentration reading (`low`: the KCs' APL-on response rate at
    E102's carrying stimulus, the median over the eight wirings): whether it reaches WEAK_LOW; for a cell at a gain
    other than x1, megamat's stage error against the cell at x1 at the same calyx, term and ratio (E136's `compare` on
    `wirings`, default T, `mega` against the held-out half). A cell at x1 (or the fitted model) is a reference: its
    reading only.

    With the ruling's reading (notes/E174_rulings.md, weak_stimuli): 'within' is for a cost (the mean change on
    `wirings` at most WEAK_BAR; a fall beyond the bar is within, 'megamat_lower_beyond_bar' and E136's
    'megamat_improves' beside); the class needs the cell at x1 itself under WEAK_LOW ('reference_under'); `cls` None
    with a 'reason' where the cell at x1 has a failed hold (`failed`) or no reading; beside, from `low_by_wiring` (per
    name, per wiring), the wirings at WEAK_LOW or more ('n_wirings_reach'), and 'near_bar'."""
    from experiments import E136_stage_population_fit as F
    wirings = F.T_WIRINGS if wirings is None else tuple(wirings)
    by_w = low_by_wiring or {}
    out = {}
    for v, x in low.items():
        if x is None or not np.isfinite(x):
            continue
        s, r = parse_variant(v)
        per = by_w.get(v, {})
        rec = dict(low_on=float(x), reaches=bool(x >= WEAK_LOW), near_bar=bool(abs(x - WEAK_LOW) < WEAK_NEAR),
                   n_wirings=len(per), n_wirings_reach=int(sum(y >= WEAK_LOW for y in per.values())))
        if s not in CELLS or CELLS[s].gain == 1.0:
            out[v] = dict(rec, reference=True, cls=None)
            continue
        c = CELLS[s]
        ref = variant(Cell(c.calyx, c.term, 1.0).name, r)
        ref_low = low.get(ref)
        if ref in failed or ref_low is None or not np.isfinite(ref_low):
            out[v] = dict(rec, reference=False, against=ref, against_low_on=ref_low, cls=None,
                          reason=('the hold of the cell at x1 fails' if ref in failed
                                  else 'the cell at x1 has no low-concentration reading'))
            continue
        m = F.compare(_stage_of(mega, v), _stage_of(mega, ref), spread, wirings) if v in mega and ref in mega \
            else dict(complete=False)
        within = bool(m.get('complete') and m['change'] <= WEAK_BAR)
        under = bool(ref_low < WEAK_LOW)
        out[v] = dict(rec, reference=False, against=ref, against_low_on=float(ref_low), reference_under=under,
                      megamat=m, within=within, megamat_improves=bool(m.get('improves')),
                      megamat_lower_beyond_bar=bool(m.get('complete') and m['change'] < -WEAK_BAR),
                      cls=bool(rec['reaches'] and within and under))
    return out


def reads_apl_strength(mega: Mapping[str, Mapping[str, Mapping[str, float]]], spreads: Mapping[str, float],
                       arms: Sequence[str], wirings: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """"Megamat reads APL's strength", per ratio arm: per stage of APL_STAGES, its megamat population error (`mega`,
    against the held-out half) minus its setting's at the wiring's own ratio, wiring by wiring on `wirings` (default all
    eight); the stage moves where the change is beyond the stage's spread in one direction on APL_NEED of them (the
    counts each way beside); the class where the claws or the somata move.

    Beside, the ruling's (notes/E174_rulings.md, apl_strength): per stage the same counts on T's four wirings
    ('n_up_T', 'n_down_T'; 'moves_T' on APL_NEED_T with one sign), and per arm 'cls_T', megamat's stage error against
    its setting on T by E136's `compare` ('megamat_T', a description) and what the setting's S wirings are
    ('setting_s_wirings': the fitted model's are its fit's best evaluation)."""
    from experiments import E136_stage_population_fit as F
    wirings = F.WIRINGS if wirings is None else tuple(wirings)
    out = {}
    for a in arms:
        s, r = parse_variant(a)
        st = {}
        for stage in APL_STAGES:
            sp = float(spreads[stage])
            ch = {w: float(mega[a][w][stage] - mega[s][w][stage]) for w in wirings
                  if w in mega.get(a, {}) and w in mega.get(s, {})}
            up, down = sum(c > sp for c in ch.values()), sum(c < -sp for c in ch.values())
            complete = len(ch) == len(wirings)
            st[stage] = dict(changes=ch, mean_change=float(np.mean(list(ch.values()))) if ch else np.nan, spread=sp,
                             n_up=int(up), n_down=int(down), n_beyond=int(up + down), complete=complete,
                             moves=bool(complete and max(up, down) >= APL_NEED))
            t = [ch[w] for w in F.T_WIRINGS if w in ch]
            up_t, down_t = sum(c > sp for c in t), sum(c < -sp for c in t)
            st[stage].update(n_up_T=int(up_t), n_down_T=int(down_t),
                             moves_T=bool(len(t) == len(F.T_WIRINGS) and max(up_t, down_t) >= APL_NEED_T))
        megamat_T = F.compare(_stage_of(mega, a), _stage_of(mega, s), float(spreads.get('stage', np.nan)),
                              F.T_WIRINGS) if a in mega and s in mega else dict(complete=False)
        out[a] = dict(setting=s, ratio=r, stages=st, complete=all(x['complete'] for x in st.values()),
                      cls=any(x['moves'] for x in st.values()), cls_T=any(x['moves_T'] for x in st.values()),
                      megamat_T=megamat_T,
                      setting_s_wirings="the fit's best evaluation" if s == FITTED else 'reads')
    return out


def megamat_along_gain(mega: Mapping[str, Mapping[str, Mapping[str, float]]], spread: float,
                       wirings: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """Megamat's stage error along the gain, a description (no class; the ruling's, along_the_gain): per group of
    `gain_groups` over every name of `mega` but the fitted model (the cells and the ratio arms at one calyx, term and
    ratio), every pair of gains by E136's `compare` on `wirings` (default T; the higher gain against the lower), 'still'
    where every pair's absolute mean change is under GAIN_BAR, the largest change with its pair, and each gain's
    mean."""
    from experiments import E136_stage_population_fit as F
    wirings = F.T_WIRINGS if wirings is None else tuple(wirings)
    out = {}
    for key, vs in gain_groups([v for v in mega if v != FITTED]).items():
        pairs = [dict(lower=a, higher=b, megamat=F.compare(_stage_of(mega, b), _stage_of(mega, a), spread, wirings))
                 for i, a in enumerate(vs) for b in vs[i + 1:]]
        done = [p for p in pairs if p['megamat'].get('complete')]
        complete = bool(pairs) and len(done) == len(pairs)
        big = max(done, key=lambda p: abs(p['megamat']['change']), default=None)
        out[key] = dict(variants=vs, gains=[CELLS[parse_variant(v)[0]].gain for v in vs], pairs=pairs,
                        complete=complete,
                        still=bool(complete and all(abs(p['megamat']['change']) < GAIN_BAR for p in done)),
                        largest_change=None if big is None else float(big['megamat']['change']),
                        largest_pair=None if big is None else [big['lower'], big['higher']],
                        means={v: float(np.mean([mega[v][w]['stage'] for w in wirings])) for v in vs
                               if all(w in mega[v] for w in wirings)})
    return out


def record_check(values: Mapping[str, float], fitted_class: Optional[str], quoted: Mapping[str, float] = QUOTED,
                 tol: float = RECORD_TOL) -> dict:
    """The score's own values of the numbers the entry quotes (`values`, QUOTED's keys) within `tol`, and the fitted
    model's class against its class of record (the ruling's, fitted_class); 'passes' where all agree."""
    rows = {}
    for k, q in quoted.items():
        x = float(values.get(k, np.nan))
        rows[k] = dict(quoted=float(q), score=x, agrees=bool(np.isfinite(x) and abs(x - q) <= tol + 1e-12))
    ok = fitted_class == FITTED_CLASS_OF_RECORD
    return dict(values=rows, fitted_class=fitted_class, fitted_class_of_record=FITTED_CLASS_OF_RECORD,
                fitted_class_agrees=bool(ok), tol=tol, passes=bool(ok and all(r['agrees'] for r in rows.values())))


def extended_point(name: str, wiring: str) -> Optional[dict]:
    """An extended read's own record of its hold, <wiring>_point.json in the variant's folder of extended runs (E139's
    `read_beside` writes it; JSON keeps a float exactly): the archive's, the local folder's where the archive has none
    (as `low_concentration` reads the runs), with 'point_file'; None where neither has it."""
    for where, base in (('archive', archive_dir() / EXTENDED), ('local', local_dir(EXTENDED))):
        for p in sorted((base / name / 'B').glob(f'*/{wiring}_point.json')):
            rec = _read_json(p)
            if rec:
                return dict(rec, point_file=f'{where}:{p.parent.name}/{p.name}')
    return None


def _params_differing(a: Mapping, b: Mapping) -> Tuple[int, float]:
    """Two parameter mappings compared as floats: (the number of keys in one only or whose values differ, the largest
    relative difference among the shared keys; 0.0 where none differs)."""
    n, worst = len(set(a) ^ set(b)), 0.0
    for k in set(a) & set(b):
        x, y = float(a[k]), float(b[k])
        if x != y:
            n += 1
            d = abs(x - y) / max(abs(x), abs(y))
            worst = max(worst, d) if np.isfinite(d) else float('inf')
    return n, worst


def _rows_equal(e: Optional[Mapping], a: Optional[Mapping]) -> Optional[bool]:
    """The first ruling's reading, kept as a description: TWIN_KEYS of the two reads' rows in the tables, equal as
    read; None where a row or a value is missing."""
    try:
        x = [(float(e[k]), float(a[k])) for k in TWIN_KEYS]
    except (KeyError, TypeError, ValueError):
        return None
    if not all(np.isfinite(p) and np.isfinite(q) for p, q in x):
        return None
    return bool(all(p == q for p, q in x))


def hold_twins(names: Sequence[str], reads: pd.DataFrame, point_of=None, run_of=None) -> Tuple[pd.DataFrame, dict]:
    """The extended reads' holds against their twins, from the saved runs (the second ruling, notes/E174_rulings_2.md):
    per name and wiring, the extended read's own record of its hold (`extended_point`) against the same variant's
    saved APL16 run (`load_apl16_run`: this experiment's read, or the run on record). The two are the same hold by
    construction (E139's `_same_as_read`), so the absolute parameters of both conditions (TWIN_PARAMS: the same keys,
    every value equal as a float) and the response counts (the record's n_on and n_off against the numbers of
    responses in the run's saved matrices) must be equal exactly. A twin whose record or run is missing or incomplete
    is 'not compared'. Beside, deciding nothing: the tables' rows compared as the first ruling's check did
    ('table_equal'; the tables drift when a lane rewrites them, unresolved_issues.md), the read's own record of the
    comparison ('recorded_same'), each row's host and pyolfsysm_commit, and 'cross_build' where the commits differ.
    Returns the rows and a summary."""
    from experiments import E136_stage_population_fit as F
    point_of = extended_point if point_of is None else point_of
    run_of = load_apl16_run if run_of is None else run_of
    rows = []
    for v in names:
        for w in F.WIRINGS:
            rec = dict(variant=v, wiring=w, compared=False, equal=False, cross_build=False)
            e, a = row_of(v, EXTENDED, w, reads), row_of(v, 'apl16', w, reads)
            if e is not None and a is not None:
                ce, ca = str(e.get('pyolfsysm_commit'))[:12], str(a.get('pyolfsysm_commit'))[:12]
                rec.update(cross_build=bool(ce != ca), extended_commit=ce, apl16_commit=ca,
                           extended_host=e.get('host'), apl16_host=a.get('host'), table_equal=_rows_equal(e, a))
            pt, run = point_of(v, w), run_of(v, w)
            info = dict(getattr(run, 'info', None) or {})
            if (pt and pt.get('complete') and run is not None
                    and all(isinstance(pt.get(k), Mapping) and isinstance(info.get(k), Mapping) for k in TWIN_PARAMS)
                    and all(pt.get(k) is not None for k in TWIN_COUNTS.values())):
                diff = [_params_differing(pt[k], info[k]) for k in TWIN_PARAMS]
                counts = {c: (int(pt[k]), int((run.conditions[c]['responses'].to_numpy(dtype=float) > 0.5).sum()))
                          for c, k in TWIN_COUNTS.items()}
                same = pt.get('same_as_apl16_read')
                rec.update(compared=True, params_equal=not any(n for n, _ in diff),
                           n_params_differing=sum(n for n, _ in diff), params_max_rel_diff=max(d for _, d in diff),
                           counts_equal=all(p == q for p, q in counts.values()),
                           **{f'n_{c}_{s}': x for c, pq in counts.items() for s, x in zip(('point', 'run'), pq)},
                           recorded_same=None if not same else bool(same.get('params_equal')
                                                                    and same.get('counts_equal')),
                           recorded_twin=None if not same else same.get('tag'), point_file=pt.get('point_file'),
                           run_tag=getattr(run, 'tag', None))
                rec['equal'] = bool(rec['params_equal'] and rec['counts_equal'])
            rows.append(rec)
    df = pd.DataFrame(rows)
    c = [r for r in rows if r['compared']]

    def name(r):
        return f"{r['variant']}_{r['wiring']}"
    summary = dict(source='the saved runs (notes/E174_rulings_2.md)', n=len(rows), n_compared=len(c),
                   n_equal=sum(r['equal'] for r in c), n_cross_build=sum(r['cross_build'] for r in c),
                   n_cross_build_equal=sum(r['cross_build'] and r['equal'] for r in c),
                   differing=[name(r) for r in c if not r['equal']],
                   not_compared=[name(r) for r in rows if not r['compared']],
                   tables_differing=[name(r) for r in rows if r.get('table_equal') is False],
                   n_recorded_same=sum(r.get('recorded_same') is True for r in c),
                   recorded_differing=[name(r) for r in c if r.get('recorded_same') is False],
                   n_not_recorded=sum(r.get('recorded_same') is None for r in c))
    return df, summary


def against_fitted(mega: Mapping[str, Mapping[str, Mapping[str, float]]],
                   pv: Mapping[str, Mapping[Tuple[str, ...], Mapping[str, float]]], spreads: Mapping[str, float],
                   names: Sequence[str], stages: Sequence[str],
                   wirings: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """A description for the named cells and any variant that adds (the ruling's, cells_and_letters): megamat's stage
    error, each stage and each held-out panel of E136's HOLDS_PANELS against the fitted model's (E136's `compare` on
    `wirings`, default T, the family's spreads); 'stage_worse' and 'panel_worse' where worse than the fitted model's by
    more than the spread."""
    from experiments import E136_stage_population_fit as F
    wirings = F.T_WIRINGS if wirings is None else tuple(wirings)
    out = {}
    for v in names:
        if v == FITTED or v not in mega or FITTED not in mega:
            continue
        st = {s: F.compare(_stage_of(mega, v, s), _stage_of(mega, FITTED, s), float(spreads.get(s, np.nan)), wirings)
              for s in stages}
        pn = {'/'.join(k): F.compare(pv.get(v, {}).get(k, {}), pv.get(FITTED, {}).get(k, {}),
                                     float(spreads.get('/'.join(k), np.nan)), wirings) for k in F.HOLDS_PANELS}
        out[v] = dict(megamat=F.compare(_stage_of(mega, v), _stage_of(mega, FITTED), spreads['stage'], wirings),
                      stages=st, panels=pn,
                      stage_worse=[s for s, c in st.items() if c.get('worse_than_spread')],
                      panel_worse=[k for k, c in pn.items() if c.get('complete') and c.get('worse_than_spread')],
                      panels_missing=[k for k, c in pn.items() if not c.get('complete')])
    return out


def near_ties(adds: Mapping[str, Mapping], gain: Mapping[str, Mapping], weak: Mapping[str, Mapping],
              apl: Mapping[str, Mapping]) -> List[dict]:
    """The near-ties as the ruling defines them (notes/E174_rulings.md, 'The letter and the near-ties'; rule 5); each
    is written as one and changes no letter."""
    out = []
    for v, c in adds.items():
        if v in CELLS and c.get('complete') and c['change'] < -ADDS_BAR and not c.get('adds'):
            out.append(dict(kind='adds', name=v, reading='under the fitted model by more than 0.020 on the mean over '
                                                         'T, not by 2 standard errors'))
    for k, g in gain.items():
        rng = g.get('megamat_range_all_gains')
        if g.get('megamat_still') and rng is not None and np.isfinite(rng) and rng >= GAIN_BAR:
            out.append(dict(kind='gain', name=k, reading='megamat is still among the gains read on the held-out '
                                                         'inputs and moves by 0.020 or more over every gain read'))
    for v, x in weak.items():
        if x.get('reference') or x.get('cls') is None:
            continue
        if x['cls'] and x.get('n_wirings') and x['n_wirings_reach'] < WEAK_NEED_WIRINGS:
            out.append(dict(kind='weak', name=v, reading=f"0.015 or more on {x['n_wirings_reach']} of "
                                                         f"{x['n_wirings']} wirings"))
        if x.get('near_bar'):
            out.append(dict(kind='weak', name=v, reading='the median is within 0.0005 of 0.015'))
    for a, x in apl.items():
        for s, st in x['stages'].items():
            n = max(st['n_up'], st['n_down'])
            if st.get('complete') and n in (APL_NEED - 1, APL_NEED):
                out.append(dict(kind='apl', name=a, reading=f'{s}: {n} of 8 wirings with one sign'))
        if x.get('setting') == FITTED and x.get('complete') and bool(x.get('cls')) != bool(x.get('cls_T')):
            out.append(dict(kind='apl', name=a, reading="the class differs between the eight wirings and T's four"))
    return out


def outcome_letters(identity_passes: bool, classes: Mapping[str, Mapping], adds: Mapping[str, Mapping],
                    gain: Mapping[str, Mapping], weak: Mapping[str, Mapping], apl: Mapping[str, Mapping],
                    holds: Mapping[str, Mapping], waits: Sequence[str] = (),
                    against: Optional[Mapping[str, Mapping]] = None) -> dict:
    """The outcome (the entry's order rule): the first of (z), (a), (b), (c) that applies, and (d) to (g) beside where
    they apply. (z) an identity fails; (a) a cell (of the 24) that adds to the fitted model (`adds`) is 'holds' against
    the family (`classes`); (b) one that adds is 'megamat only'; (c) no cell adds. A cell that adds with another class
    gives none of (a) to (c): 'letter' None, the cells in 'adds_other_class'. (d) a group of `does_not_see_gain` in its
    class; (e) a name of `recovers_weak` in its class; (f) a ratio arm of `reads_apl_strength` in its class; (g) a
    variant whose hold fails (`holds`: per name, `holds_of`) whose setting is a cell at 10,000 or x6 (the variants whose
    holds fail elsewhere beside).

    With the ruling's additions (notes/E174_rulings.md): after (z), the letter waits (None) while any of `waits` (the
    record's check, the hold twins) fails, named in 'letter_waits'; 'adds_other_class_reasons' gives each cell of
    'adds_other_class' with its class; 'a_at_a_cost' the cells of (a) with a stage or a held-out panel worse than the
    fitted model's by more than its spread (`against`: `against_fitted`)."""
    adding = [v for v, c in adds.items() if v in CELLS and c.get('adds')]
    a = [v for v in adding if classes.get(v, {}).get('cls') == 'holds']
    b = [v for v in adding if classes.get(v, {}).get('cls') == 'megamat only']
    other = [v for v in adding if v not in a + b]
    if not identity_passes:
        letter = 'z'
    elif waits:
        letter = None
    elif a:
        letter = 'a'
    elif b:
        letter = 'b'
    elif not adding:
        letter = 'c'
    else:
        letter = None
    failed = {v: h['failed'] for v, h in holds.items() if h.get('failed')}

    def at_end(v):
        s = parse_variant(v)[0] if v != 'family' else v
        return s in CELLS and (CELLS[s].term == 10000.0 or CELLS[s].gain == 6.0)
    beside = dict(d=sorted(k for k, x in gain.items() if x.get('cls')),
                  e=sorted(k for k, x in weak.items() if x.get('cls')),
                  f=sorted(k for k, x in apl.items() if x.get('cls')),
                  g=sorted(v for v in failed if at_end(v)))
    ag = against or {}
    if letter is None and identity_passes and waits:
        note = 'the letter waits for a planner\'s word: ' + ', '.join(waits) + ' failed'
    elif letter is None and identity_passes:
        note = ("a cell adds to the fitted model with a class other than 'holds' or 'megamat only': none of (a) to (c) "
                "applies (for a planner)")
    else:
        note = None
    return dict(letter=letter, text=OUTCOMES.get(letter) if letter else None, order=list(OUTCOME_ORDER),
                letter_waits=list(waits),
                cells_adding=adding, adds_holds=a, adds_megamat_only=b, adds_other_class=other,
                adds_other_class_reasons={v: classes.get(v, {}).get('cls') for v in other},
                a_at_a_cost=[v for v in a if ag.get(v, {}).get('stage_worse') or ag.get(v, {}).get('panel_worse')],
                ratio_arms_adding=sorted(v for v, c in adds.items() if v not in CELLS and c.get('adds')),
                beside=[k for k in BESIDE_LETTERS if beside[k]], beside_names=beside,
                beside_texts={k: OUTCOMES[k] for k in BESIDE_LETTERS if beside[k]},
                holds_failed_elsewhere=sorted(v for v in failed if not at_end(v)), note=note)


def low_concentration(names: Sequence[str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """The extended reads read by E102's rules (E139's `beside_readings` on this experiment's folders, with E102's own
    rows of its identity point, the family, and of F at 1000 beside): one row per name, and the per-wiring tables
    (E98's comparisons, the KCs at low concentration)."""
    from experiments import E139_normalization_ladder as L

    def root_of(n, where):
        return (local_dir(EXTENDED) if where == 'local' else archive_dir() / EXTENDED) / n
    return L.beside_readings(names, root_of=root_of, source=f'{LABEL}:C', e102_rows=True)


def low_by_wiring(per: pd.DataFrame) -> Dict[str, Dict[str, float]]:
    """Per name, per wiring, the KCs' APL-on response rate at E102's carrying low-concentration stimulus (from
    `low_concentration`'s per-wiring table)."""
    from experiments import E102_antennal_lobe_normalization as E
    if not len(per) or 'table' not in per:
        return {}
    x = per[(per['table'] == 'low') & (per['stimulus'] == E.LOW_CARRYING)]
    return {str(v): {str(r.wiring): float(r.rate_on) for r in g.itertuples()} for v, g in x.groupby('variant')}


def family_low() -> Dict[str, float]:
    """The family's (E102's identity point's) per-wiring KCs' APL-on response rate at the carrying stimulus (E139's
    `_e102_low_conc_by_wiring`); RuntimeError unless it gives the eight wirings (the low concentration's spread, the
    ruling's along_the_gain)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E139_normalization_ladder as L
    x = L._e102_low_conc_by_wiring()
    x = x[x['step'] == 'identity']
    out = {str(r.wiring): float(r.low_rate_on) for r in x.itertuples()}
    miss = [w for w in F.WIRINGS if w not in out or not np.isfinite(out[w])]
    if miss:
        raise RuntimeError(f"{LABEL}: E102's identity point gives no low-concentration reading on {miss}: the low "
                           "concentration's spread needs the eight wirings")
    return out


def coresponse_rows(F, names: Sequence[str]) -> pd.DataFrame:
    """The co-response, a description (E160's `run_coresponse`: the reading of record): per name, reading of
    CORESPONSE_READINGS and wiring with a run, the value, its error in one-fly units (signed), the most atypical fly's
    error ('above_flies' where the run's is beyond it), the flies' mean and the run's response rate. Megamat's runs are
    those the stage error reads (E136's `megamat_runs`: the fitted model's S wirings its fit's best evaluation)."""
    from experiments import E160_coresponders as E160
    rows = []
    for v in names:
        for reading in CORESPONSE_READINGS:
            inp = E160.INPUT_OF[reading]
            if inp == F.PANEL:
                runs = F.megamat_runs(v, F.WIRINGS, 'held') or {}
            else:
                runs = {w: F.load_read(F.ReadPoint(v, inp, w, None)) for w in F.WIRINGS}
            for w, run in runs.items():
                if run is None:
                    continue
                x = E160.run_coresponse(run, reading, w)
                rows.append(dict(variant=v, reading=reading, wiring=w, value=x['value'], error=x['error'],
                                 flies_max_error=x['flies_max_error'], flies_mean=x.get('flies_mean'),
                                 one_fly_unit=x.get('one_fly_unit'), rate=x.get('rate'),
                                 above_flies=bool(x['error'] > x['flies_max_error'])))
    return pd.DataFrame(rows)


def coresponse_summary(co: pd.DataFrame) -> Dict[str, Dict[str, dict]]:
    """Per name and reading: the mean value and error over the wirings read (and over T), the wirings above the flies'
    and the flies' mean."""
    from experiments import E136_stage_population_fit as F
    out: Dict[str, Dict[str, dict]] = {}
    if not len(co):
        return out
    for (v, rd), g in co.groupby(['variant', 'reading'], sort=False):
        t = g[g.wiring.isin(F.T_WIRINGS)]
        out.setdefault(str(v), {})[str(rd)] = dict(
            n_wirings=int(len(g)), value_mean=float(g.value.mean()), error_mean=float(g.error.mean()),
            error_mean_T=float(t.error.mean()) if len(t) else np.nan, n_above_flies=int(g.above_flies.sum()),
            flies_mean=float(g.flies_mean.iloc[0]), flies_max_error=float(g.flies_max_error.iloc[0]))
    return out


def mixture_rises(F, names: Sequence[str]) -> Dict[str, pd.DataFrame]:
    """The mixtures' rise over their dilutions, beside and no test (E168's readings): per name with mixture runs on the
    eight wirings, E168's `model_rises` (RISE_READINGS); E168's names against its flies on record (part_f_flies.csv,
    `names_table`); each name's change from the family (E168's `change_of`, its move); and, for the settings E168 read
    (RISE_ON_RECORD), its rises on record beside this path's ('on_record', with the difference). Empty frames where no
    name has mixture runs."""
    from experiments import E168_mixture_dilution_rise as M
    parts = []
    for v in names:
        runs = {w: F.load_read(F.ReadPoint(v, 'mixtures', w, None)) for w in F.WIRINGS}
        runs = {w: r for w, r in runs.items() if r is not None}
        if len(runs) == len(F.WIRINGS):
            parts.append(M.model_rises(LABEL, v, runs, readings=RISE_READINGS))
    empty = dict(rises=pd.DataFrame(), names=pd.DataFrame(), changes=pd.DataFrame(), on_record=pd.DataFrame())
    if not parts:
        return empty
    m = pd.concat(parts, ignore_index=True)
    flies = pd.read_csv(M.results_dir() / 'part_f_flies.csv')
    names_t = M.names_table(m, flies)
    changes = []
    if 'family' in set(m['name']):
        for v in dict.fromkeys(m['name']):
            if v == 'family':
                continue
            for p in M.PANELS:
                for rd in RISE_READINGS:
                    ch = M.change_of(m, (LABEL, v), (LABEL, 'family'), p, rd)
                    changes.append(dict(name=v, base='family', panel=p, reading=rd,
                                        **{k: (json.dumps(x) if isinstance(x, dict) else x) for k, x in ch.items()}))
    rec_rows = []
    rp = M.results_dir() / 'part_m_rises.csv'
    if rp.exists():
        rec = pd.read_csv(rp)
        for v, (g, n) in RISE_ON_RECORD.items():
            mine = m[m['name'] == v]
            theirs = rec[(rec['group'] == g) & (rec['name'] == n)]
            if not len(mine) or not len(theirs):
                continue
            j = mine.merge(theirs[['wiring', 'panel', 'reading', M.RISE]], on=['wiring', 'panel', 'reading'],
                           suffixes=('', '_on_record'))
            for r in j.itertuples():
                a, b = float(getattr(r, M.RISE)), float(getattr(r, f'{M.RISE}_on_record'))
                rec_rows.append(dict(name=v, e168_group=g, e168_name=n, wiring=r.wiring, panel=r.panel,
                                     reading=r.reading, rise=a, rise_on_record=b, difference=a - b))
    return dict(rises=m, names=names_t, changes=pd.DataFrame(changes), on_record=pd.DataFrame(rec_rows))


def max_count_rows(F, names: Sequence[str], reads: pd.DataFrame) -> pd.DataFrame:
    """The largest spike count per KC and odor, APL on and off, of every read: this experiment's and the readings on
    record from their rows (`variant_rows`; the extended reads keep theirs in E102's layout and are not read here); the
    fitted model's and the family's from their runs (E136's `megamat_runs` on megamat, `load_read` on the other
    inputs)."""
    rows = []
    for v in names:
        for r in variant_rows(v, reads)[0]:
            if str(r.get('panel')) == EXTENDED:
                continue
            for c in ('on', 'off'):
                x = r.get(f'max_count_{c}')
                if x is not None and np.isfinite(float(x)):
                    rows.append(dict(variant=v, panel=r.get('panel'), wiring=r.get('wiring'), condition=c,
                                     max_count=float(x), source='row'))
    from kcq import stage_readings as R
    for v in ('family', FITTED):
        for p in READ_PANELS:
            if p == EXTENDED:
                continue
            runs = (F.megamat_runs(v, F.WIRINGS, 'held') or {}) if p == F.PANEL else \
                {w: F.load_read(F.ReadPoint(v, p, w, None)) for w in F.WIRINGS}
            for w, run in runs.items():
                if run is None:
                    continue
                for c in R.CONDITIONS:
                    sc = run.conditions.get(c, {}).get('spike_counts')
                    if sc is not None:
                        rows.append(dict(variant=v, panel=p, wiring=w, condition=c,
                                         max_count=float(sc.to_numpy(dtype=float).max()), source='run'))
    return pd.DataFrame(rows)


def megamat_view_rows(F, name: str, stages: Sequence[str], half: Optional[str]) -> List[dict]:
    """A name's megamat stages under every view (the runs of E136's `megamat_runs`, read as `StageLoss` reads them
    against `half`'s flies, hal's `wirings_as_flies` against the half's references on every view): one row per stage
    and wiring ('mean' and 'common' beside) with every column of the table (the error over the views, the PN dendrites'
    with the matrix, each view and part). Empty while a run is missing."""
    from kcq import population_fit as P
    runs = F.megamat_runs(name, F.WIRINGS, half)
    if runs is None:
        return []
    flies = F.Flies(half, stages, views=None)
    reads = F.StageLoss(stages, flies).read(runs)
    rows = []
    for st in stages:
        pops = [reads[w].populations[(st, F.PANEL, 'on')] for w in runs]
        tab = P.wirings_as_flies(pops, flies.reference(st, list(pops[0].values.columns)))
        for idx, r in tab.iterrows():
            rows.append(dict(variant=name, half=half or 'all', stage=st,
                             wiring=str(idx).partition('/')[2] or str(idx),
                             **{k: float(x) for k, x in r.items()}))
    return rows


def realism_rows(apl: pd.DataFrame) -> pd.DataFrame:
    """The four realism bands per APL16 read, with the flag (E136's `apl16_realism`, kcq.apl_effect's bands in the
    flies' baseline-noise units): the response rates and their ratio, response rate ρ with APL on and off, the
    odors-per-KC distances, whether each band holds, and the largest spike counts."""
    from kcq import apl_effect as A
    if not len(apl):
        return pd.DataFrame()
    x = apl[['variant', 'wiring', 'rate_on', 'rate_off', 'rate_ratio', 'rate_rho_on', 'rate_rho_off', 'opk_on_tv',
             'opk_off_tv', 'realism_flag', 'max_count_on', 'max_count_off']].copy()
    x['realism_flag'] = x['realism_flag'].fillna('').astype(str)
    x['in_rate_on'] = x.rate_on.between(*A.RATE_ON_BAND)
    x['in_ratio'] = x.rate_ratio.between(*A.RATE_RATIO_BAND)
    x['in_rate_rho_on'] = x.rate_rho_on >= A.RATE_RHO_MIN
    x['in_opk_on'] = x.opk_on_tv <= A.opk_band('on', 'noise')
    x['in_opk_off'] = x.opk_off_tv <= A.opk_band('off', 'noise')
    x['flagged'] = x['realism_flag'] != ''
    return x


def writeup_values(S: Mapping, stages: Sequence[str], spreads: Mapping[str, float], classes: Mapping[str, Mapping],
                   adds: Mapping[str, Mapping], low_sum: pd.DataFrame, co: pd.DataFrame,
                   rises: Mapping[str, pd.DataFrame], maxima: pd.DataFrame, realism: pd.DataFrame,
                   yard: Mapping[str, Mapping[str, float]],
                   views: pd.DataFrame, ruled: Optional[Mapping] = None) -> pd.DataFrame:
    """writeup_values.csv: the score's numbers, long (arm, stage, panel, condition, half, statistic, value; 'arm' the
    variant, E139's and E136's form for the pages' placeholders, analyses/E136_writeup_tables.py's `Values`, one row per
    key). Megamat ('error_<wiring>', 'error_mean_S', 'error_mean_T', 'error_common' per stage, 'stage' the stage error,
    every half); the views (half 'held' and 'fit', 'view_<view>_<wiring set>'); the changes against the family and the
    fitted model on T; the spreads (arm 'family'); the flies' yardsticks (arm 'flies', half 'held': the fit half as the
    prediction, 'stage' their root mean square); the held-out panels; the APL16 rows (realism and the APL-effect
    statistics, condition 'on_off'); the low concentration; the co-response; the mixtures' rise; the largest spike
    counts; aa's somata entry; and the rulings' records (`ruled`: `_ruled_values`)."""
    from analyses.E136_writeup_tables import Values
    from experiments import E136_stage_population_fit as F
    V = Values()
    ws = ('mean_S', 'mean_T', 'common')
    for r in S['mrows']:
        if r['wiring'] not in ws + tuple(F.WIRINGS):
            continue
        stat = f"error_{r['wiring']}"
        for col in ('stage', 'downstream', *stages):
            V.add(r['variant'], col, stat, r.get(col), half=r['half'])
    if len(views):
        vcols = [c for c in views.columns if c.startswith('view_') or c in ('error', 'error_with_matrix')]
        for r in views[views.wiring.isin(('mean', 'common'))].to_dict('records'):
            for c in vcols:
                V.add(r['variant'], r['stage'], f"all_views_{c}_{r['wiring']}", r.get(c), half=r['half'])
        t = views[views.wiring.isin(F.T_WIRINGS)].groupby(['variant', 'half', 'stage'])[vcols].mean().reset_index()
        for r in t.to_dict('records'):
            for c in vcols:
                V.add(r['variant'], r['stage'], f'all_views_{c}_mean_T', r.get(c), half=r['half'])
    for v, rec in classes.items():
        m = rec.get('megamat') or {}
        V.add(v, 'stage', 'change_vs_family_T', m.get('change'))
        V.add(v, 'stage', 'se_vs_family_T', m.get('se'))
        for st, c in (rec.get('stages') or {}).items():
            V.add(v, st, 'change_vs_family_T', c.get('change'))
        V.add(v, 'stage', 'improves', float(bool(rec.get('improves'))))
    for v, c in adds.items():
        V.add(v, 'stage', 'change_vs_fitted_T', c.get('change'))
        V.add(v, 'stage', 'se_vs_fitted_T', c.get('se'))
        V.add(v, 'stage', 'adds_to_fitted', float(bool(c.get('adds'))))
    for k, x in spreads.items():
        if '/' in k:
            inp, pan, cond = k.split('/')
            V.add('family', 'kc_soma', 'spread', x, panel=_panel_key(inp, pan), condition=cond, half='all')
        else:
            V.add('family', k, 'spread', x)
    for st, rec in yard.items():
        V.add('flies', st, 'half_to_half', rec.get('half_to_half'))
    hh = [float(yard[s]['half_to_half']) for s in stages if s in yard]
    if hh:
        V.add('flies', 'stage', 'half_to_half', float(np.sqrt(np.mean(np.square(hh)))))
    pan = S['panels']
    if len(pan):
        for r in pan.to_dict('records'):
            V.add(r['arm'], r['stage'], f"error_{r['wiring']}", r.get('error'),
                  panel=_panel_key(r.get('input', r['panel']), r['panel']), condition=r['condition'], half='all')
        by = ['arm', 'stage', 'panel', 'condition']
        by = by[:2] + ['input'] + by[2:] if 'input' in pan else by
        t = pan[pan.wiring.isin(F.T_WIRINGS)].groupby(by).error.mean()
        for k, x in t.items():
            r = dict(zip(by, k))
            V.add(r['arm'], r['stage'], 'error_mean_T', x, panel=_panel_key(r.get('input', r['panel']), r['panel']),
                  condition=r['condition'], half='all')
    apl = S['apl']
    if len(apl):
        cols = [c for c in apl.columns if c not in ('arm', 'wiring', 'variant', 'setting', 'calyx', 'term', 'gain',
                                                     'ratio', 'realism_flag') and pd.api.types.is_numeric_dtype(apl[c])]
        for r in apl.to_dict('records'):
            for c in cols:
                V.add(r['variant'], 'kc_soma', f"{c}_{r['wiring']}", r.get(c), panel='apl16', condition='on_off',
                      half='all')
        for lab, sub in (('8', apl), ('T', apl[apl.wiring.isin(F.T_WIRINGS)])):
            for v, g in sub.groupby('variant'):
                for c in cols:
                    V.add(v, 'kc_soma', f'{c}_mean_{lab}', g[c].mean(), panel='apl16', condition='on_off', half='all')
    if len(realism):
        for v, g in realism.groupby('variant'):
            V.add(v, 'kc_soma', 'n_flagged', float(g.flagged.sum()), panel='apl16', condition='on_off', half='all')
    if len(low_sum):
        for r in low_sum.to_dict('records'):
            for c in ('on', 'off'):
                V.add(r['variant'], 'kc_soma', 'low_rate_median', r.get(f'low_{c}'), panel='extended', condition=c,
                      half='all')
                V.add(r['variant'], 'kc_soma', 'low_rate_flies', r.get(f'low_flies_{c}'), panel='extended',
                      condition=c, half='all')
    for v, by in coresponse_summary(co).items():
        for rd, x in by.items():
            for k in ('value_mean', 'error_mean', 'error_mean_T', 'n_above_flies', 'flies_mean', 'flies_max_error'):
                V.add(v, 'kc_soma', f'coresponse_{k}', x.get(k), panel=rd, condition='on', half='all')
    nt = rises.get('names', pd.DataFrame())
    if len(nt):
        for r in nt.to_dict('records'):
            V.add(r['name'], 'kc_soma', f"rise_median_{r['reading']}", r.get('median'), panel=r['panel'], half='all')
    ch = rises.get('changes', pd.DataFrame())
    if len(ch):
        for r in ch.to_dict('records'):
            V.add(r['name'], 'kc_soma', f"rise_ratio_vs_family_{r['reading']}", r.get('ratio'), panel=r['panel'],
                  half='all')
    if len(maxima):
        for (v, p, c), x in maxima.groupby(['variant', 'panel', 'condition']).max_count.max().items():
            V.add(v, 'kc_soma', 'max_count', x, panel=p, condition=c, half='all')
    wo = (S.get('beside') or {}).get(f'kc_soma_without_{_without_odor()}') or {}
    for v, x in wo.items():
        for k in ('with_mean', 'without_mean', 'share_mean', 'change_with', 'change_without'):
            V.add(v, 'kc_soma', f'{k}_T_{_without_odor()}', x.get(k))
    if ruled:
        _ruled_values(V, ruled)
    return V.frame()


def _panel_key(inp: str, pan: str) -> str:
    """A held-out panel's name in writeup_values: the panel's, except where another input is scored against the
    megamat flies (E139's panels give the APL16 input's megamat odors as panel 'megamat'), which is '<input>/megamat'
    so that it does not take the megamat input's own key."""
    from experiments import E136_stage_population_fit as F
    return f'{inp}/{pan}' if pan == F.PANEL and inp != F.PANEL else pan


def _ruled_values(V, ruled: Mapping) -> None:
    """The rulings' records into writeup_values (`Values` V), one row per key: the record's check (arm 'record'), the
    classes' numbers ("megamat does not see the gain", "recovers the weak stimuli", "megamat reads APL's strength"),
    megamat along the gain, the cells against the fitted model, the hold twins' counts (arm 'hold_twins') and the
    near-ties' counts (arm 'near_ties')."""
    chk = ruled.get('record_check') or {}
    for k, r in (chk.get('values') or {}).items():
        V.add('record', 'stage', f'{k}_score', r.get('score'))
        V.add('record', 'stage', f'{k}_quoted', r.get('quoted'))
    if chk:
        V.add('record', 'stage', 'record_check_passes', float(bool(chk.get('passes'))))
    for k, g in (ruled.get('gain') or {}).items():
        V.add(k, 'stage', 'gain_megamat_range_all_gains', g.get('megamat_range_all_gains'))
        V.add(k, 'stage', 'gain_class', float(bool(g.get('cls'))))
    for v, x in (ruled.get('weak') or {}).items():
        V.add(v, 'kc_soma', 'weak_n_wirings_reach', x.get('n_wirings_reach'), panel='extended', half='all')
        V.add(v, 'stage', 'weak_change_T_vs_x1', (x.get('megamat') or {}).get('change'))
        if x.get('cls') is not None:
            V.add(v, 'stage', 'weak_class', float(bool(x['cls'])))
    for a, x in (ruled.get('apl_strength') or {}).items():
        for st, c in x['stages'].items():
            for k in ('n_up', 'n_down', 'n_up_T', 'n_down_T', 'mean_change'):
                V.add(a, st, f'apl_{k}', c.get(k))
        V.add(a, 'stage', 'apl_change_T_vs_setting', (x.get('megamat_T') or {}).get('change'))
        V.add(a, 'stage', 'apl_class', float(bool(x.get('cls'))))
        V.add(a, 'stage', 'apl_class_T', float(bool(x.get('cls_T'))))
    for k, g in (ruled.get('along') or {}).items():
        V.add(k, 'stage', 'along_gain_largest_change_T', g.get('largest_change'))
        V.add(k, 'stage', 'along_gain_still', float(bool(g.get('still'))))
        for pr in g['pairs']:
            V.add(pr['higher'], 'stage', f"along_gain_change_T_vs_{pr['lower']}", pr['megamat'].get('change'))
    for v, x in (ruled.get('against') or {}).items():
        V.add(v, 'stage', 'against_fitted_change_T', (x.get('megamat') or {}).get('change'))
        for st, c in x['stages'].items():
            V.add(v, st, 'against_fitted_change_T', c.get('change'))
        for key, c in x['panels'].items():
            inp, pan, cond = key.split('/')
            V.add(v, 'kc_soma', 'against_fitted_change_T', c.get('change'), panel=_panel_key(inp, pan), condition=cond,
                  half='all')
        V.add(v, 'stage', 'against_fitted_n_stage_worse', len(x['stage_worse']))
        V.add(v, 'stage', 'against_fitted_n_panel_worse', len(x['panel_worse']))
    tw = ruled.get('hold_twins') or {}
    for k in ('n', 'n_compared', 'n_equal', 'n_cross_build', 'n_cross_build_equal'):
        V.add('hold_twins', 'kc_soma', k, tw.get(k), panel='extended', half='all')
    for k in ('n_recorded_same', 'n_not_recorded'):
        V.add('hold_twins', 'kc_soma', k, tw.get(k), panel='extended', half='all')
    if tw:
        for k in ('differing', 'not_compared', 'tables_differing', 'recorded_differing'):
            V.add('hold_twins', 'kc_soma', f'n_{k}', len(tw.get(k) or []), panel='extended', half='all')
    ties = ruled.get('near_ties')
    if ties is not None:
        V.add('near_ties', 'stage', 'n', len(ties))
        for kind in ('adds', 'gain', 'weak', 'apl'):
            V.add('near_ties', 'stage', f'n_{kind}', sum(t['kind'] == kind for t in ties))


def _without_odor() -> str:
    from experiments import E139_normalization_ladder as L
    return L.WITHOUT_ODOR


def _olfsysm_builds(root: Path) -> Dict[str, Dict[str, int]]:
    """Per lane's provenance_read_<host>_<lane>.json, how many reads each olfsysm build (its git hash) made."""
    out = {}
    for p in sorted(Path(root).glob('provenance_read_*.json')):
        n: Dict[str, int] = {}
        for rec in (_read_json(p).get('points') or {}).values():
            o = ((rec.get('model') or {}).get('olfsysm') or {})
            h = str((o.get('build') or {}).get('git_hash', '?'))[:12] if isinstance(o, dict) else '?'
            n[h] = n.get(h, 0) + 1
        out[p.name] = n
    return out


def _count(x) -> int:
    """A count from a table's cell (None and NaN as 0)."""
    try:
        x = float(x)
    except (TypeError, ValueError):
        return 0
    return int(x) if np.isfinite(x) else 0


def part_score(log=print) -> dict:
    """The score (design item 5), once every listed read is in (`require_reads`; ReadsMissing names the missing ones),
    under the committed lock and a passing identity (a failed identity writes outcome (z) and stops):
    - every variant (the 24 cells, part B's ratio arms, the fitted model and the unrefitted family) through E139's
      `score_sets` (the megamat stages on all eight wirings against the held-out half, all flies and the fit half; the
      held-out panels on the measure and on every view; the APL16 rows with the price's statistics and the realism
      bands; E137's readings, the two-view error and aa's somata entry beside), and every view of the megamat stages
      against the held-out and the fit half (`megamat_view_rows`);
    - the classes against the unrefitted family (E136's `classify`, E139's reading: T, the held-out half, the family's
      eight wirings' spreads, rule 3's guard; 'no class' where a hold fails, `holds_of`), "adds to the fitted model"
      (`adds_to_fitted`), "megamat does not see the gain" (`does_not_see_gain`), "recovers the weak stimuli"
      (`recovers_weak`), "megamat reads APL's strength" (`reads_apl_strength`) and the outcome (`outcome_letters`);
    - beside, gating nothing: the low concentration (`low_concentration`), the four realism bands per APL16 read
      (`realism_rows`), the largest spike counts (`max_count_rows`), the APL-effect statistics with E139's price against
      the family and the fitted model, the co-response (`coresponse_rows`), the mixtures' rise (`mixture_rises`) and
      aa's somata entry with and without.
    With the rulings (notes/E174_rulings.md; `require_rulings` after `require_reads`): a variant with a failed hold
    enters none of the three other classes; megamat along the gain (`megamat_along_gain`), the named cells against the
    fitted model (`against_fitted`), the extended reads' holds against their twins (`hold_twins`), the record's check
    (`record_check`) and the near-ties (`near_ties`) beside; the letter waits while the record's check or a twin
    fails. With the second ruling (notes/E174_rulings_2.md; `require_rulings_2`, `require_first_score_kept`): the hold
    twins are read from the saved runs (`hold_twins`), and the letter also waits on a twin not compared or recorded
    as differing at its read.
    Writes classes.json (with SCORE_JUDGMENTS and the rulings), score_megamat.csv, score_megamat_views.csv,
    score_panels.csv, score_hold_twins.csv,
    score_panels_all_views.csv, score_panels_e137.csv, score_apl16.csv, score_realism.csv, score_max_counts.csv,
    score_low_conc.csv, score_low_conc_wirings.csv, score_coresponse.csv, score_mixture_rise*.csv,
    score_without_aa.csv, writeup_values.csv and provenance_score.json in out_dir(). Returns classes.json's
    'outcome'."""
    from experiments import E139_normalization_ladder as L
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock()
    ident = _read_json(identity_path())
    if ident and not ident.get('passes'):
        out = dict(lock_sha256=lock['sha256'], outcome=dict(letter='z', text=OUTCOMES['z']), identity=ident,
                   host=_host(), time=_now())
        _write_json(out_dir() / 'classes.json', out)
        log(f'{LABEL} score: an identity fails: outcome (z), nothing scored')
        return out['outcome']
    require_identity()
    require_reads(lock)
    rul = require_rulings(lock)
    rul2 = require_rulings_2(lock)
    require_first_score_kept()
    named = list(require_named()['named'])
    c_settings_ = list(require_c_list()['settings'])
    names, arms = score_names(named), ratio_arms(named)
    reads = reads_table()
    with e136() as F:
        gate = F.require_gate()
        stages = stages_read(F)
        register_variants(F, names)
        allv = [F.FAMILY, *names, FITTED]
        log(f'{LABEL} score: {len(allv)} variants through E139\'s score_sets')
        S = L.score_sets(F, allv, stages, label_of=score_labels)
        mega, pv, spreads, guard, realism, parts = (S[k] for k in ('mega', 'pv', 'spreads', 'guard', 'realism',
                                                                   'parts'))
        log(f'{LABEL} score: score_sets done ({time.time() - t0:.0f} s); every view of megamat')
        vrows = []
        for v in allv:
            for half in ('held', 'fit'):
                vrows += megamat_view_rows(F, v, stages, half)
        views = pd.DataFrame(vrows)
        # the classes against the unrefitted family (E139's reading)
        e136_classes = _read_json(F.out_dir() / 'classes.json')
        classes, holds = {}, {}
        for v in allv[1:]:
            if v not in mega or F.FAMILY not in mega:
                classes[v] = dict(cls='reads missing', reasons=['reads missing'])
                continue
            if v == FITTED:
                fit, control_fall = _read_json(F.out_dir() / f'fit_{FITTED}.json'), e136_classes.get('control_fall')
            else:
                fit, control_fall = {}, None
            rec = F.classify(v, stages, mega, pv, spreads, realism, fit, control_fall, guard)
            h = holds_of(v, reads) if v != FITTED else dict(failed=[], n_rows=0, no_row=[])
            holds[v] = h
            if h['failed']:
                rec['reasons'].append('a hold fails: ' + ', '.join(h['failed']))
                rec['cls'] = 'no class'
            rec['holds'] = h
            rec['flagged_wirings'] = {w: f for w, f in realism.get(v, {}).items() if f}
            rec['price_on_apl_effect'] = dict(family=L.price_of(parts, v, F.FAMILY),
                                              fitted=L.price_of(parts, v, FITTED) if v != FITTED else None)
            rec['labels'] = score_labels(v)
            classes[v] = rec
        adds = adds_to_fitted(mega, spreads['stage'], names)
        # a variant with a failed hold enters none of the three other classes (the ruling's, holds)
        failed = {v: list(h['failed']) for v, h in holds.items() if h.get('failed')}
        ok = [v for v in names if v not in failed]
        # the held-out readings along the gain, and the low concentration
        log(f'{LABEL} score: the low concentration, the co-response, the mixtures\' rise, the maxima')
        ext_names = [v for v in c_settings_ if v in names or v == FITTED]
        low_sum, low_w = low_concentration(ext_names)
        lw = low_by_wiring(low_w)
        fam_low = family_low()
        spreads_g = dict(spreads, **{LOW_KEY: F._sd(fam_low.values())})
        readings = {'/'.join(k): {v: pv[v].get(k, {}) for v in names if pv.get(v, {}).get(k)}
                    for k in F.HOLDS_PANELS}
        readings[LOW_KEY] = {v: x for v, x in lw.items() if v in names}
        gain = does_not_see_gain(mega, readings, spreads_g, ok)
        along = megamat_along_gain(mega, spreads['stage'])
        # a low-concentration reading enters only with all eight wirings (the ruling's, weak_stimuli)
        full = {str(r['variant']) for r in low_sum.to_dict('records')
                if r.get('source') == f'{LABEL}:C' and _count(r.get('n_wirings')) == len(F.WIRINGS)}
        low_med = {str(r['variant']): float(r['low_on']) for r in low_sum.to_dict('records')
                   if str(r['variant']) in full and np.isfinite(r.get('low_on', np.nan))
                   and str(r['variant']) not in failed}
        weak = recovers_weak(mega, low_med, spreads['stage'], low_by_wiring=lw, failed=list(failed))
        arms_ok = [a for a in arms if a not in failed and parse_variant(a)[0] not in failed]
        apl_strength = reads_apl_strength(mega, spreads, arms_ok)
        against = against_fitted(mega, pv, spreads, list(dict.fromkeys(
            [*named, *(v for v, c in adds.items() if c.get('adds'))])), stages)
        twins, twin_sum = hold_twins(ext_names, reads)
        yard = F.yardsticks(stages)
        fam_T = float(np.mean([mega[F.FAMILY][w]['stage'] for w in F.T_WIRINGS]))
        fit_T = float(np.mean([mega[FITTED][w]['stage'] for w in F.T_WIRINGS]))
        flies = float(np.sqrt(np.mean([yard[s]['half_to_half'] ** 2 for s in stages])))

        def mean_T(v):
            return float(np.mean([mega[v][w]['stage'] for w in F.T_WIRINGS])) if v in mega else np.nan
        check = record_check(dict(fitted_T=fit_T, family_T=fam_T, flies=flies, spread_kc_claw=spreads['kc_claw'],
                                  spread_kc_soma=spreads['kc_soma'],
                                  family_low_on=float(np.median(list(fam_low.values()))),
                                  F_a1000_g1_T=mean_T('F_a1000_g1'), F_a3141_g1_T=mean_T('F_a3141_g1')),
                             classes.get(FITTED, {}).get('cls'))
        # the second ruling: the letter waits on a twin that differs in the saved runs, cannot be compared from them,
        # or was recorded as differing at its read
        waits = [k for k, bad in (('record_check', not check['passes']),
                                  ('hold_twins', bool(twin_sum['differing'] or twin_sum['not_compared']
                                                      or twin_sum['recorded_differing']))) if bad]
        letters = outcome_letters(bool(ident.get('passes')), classes, adds, gain, weak, apl_strength, holds,
                                  waits=waits, against=against)
        ties = near_ties(adds, gain, weak, apl_strength)
        # beside: the co-response, the mixtures' rise, the largest counts, the realism bands
        co = coresponse_rows(F, allv)
        rises = mixture_rises(F, allv)
        maxima = max_count_rows(F, names, reads)
        real = realism_rows(S['apl'])
        commits = F._commits()
    flagged = [dict(variant=r.variant, wiring=r.wiring, flag=r.realism_flag) for r in real.itertuples() if r.flagged] \
        if len(real) else []
    apl_sum = {}
    if len(S['apl']):
        for v, g in S['apl'].groupby('variant'):
            t = g[g.wiring.isin(F.T_WIRINGS)]
            apl_sum[str(v)] = {f'{c}_{lab}': float(x[c].mean()) for c in ('raw_loss', 'raw_mean', 'raw_pattern',
                                                                         'cal_loss', 'cal_mean', 'cal_pattern',
                                                                         'cal_rho', 'price_z8_pattern',
                                                                         'price_z8_amplitude', 'price_z8_shape',
                                                                         'price_z8_sd_ratio')
                               for lab, x in (('mean_8', g), ('mean_T', t)) if c in g}
    out = dict(
        lock_sha256=lock['sha256'], measure=MEASURE, stages=list(stages), reference=F.FAMILY, fitted=FITTED,
        named=named, c_list=c_settings_, variants=names, ratio_arms=arms, spreads=spreads,
        spread_low_concentration=spreads_g[LOW_KEY],
        references=dict(family_T=fam_T, fitted_T=fit_T, flies_half_to_half=flies,
                        flies_by_stage={s: yard[s]['half_to_half'] for s in stages}, quoted=QUOTED,
                        family_low_on=float(np.median(list(fam_low.values()))) if fam_low else np.nan),
        outcome=letters, classes=classes, adds_to_fitted=adds, does_not_see_gain=gain, recovers_weak=weak,
        reads_apl_strength=apl_strength, holds=holds,
        rulings_sha256=rul['sha256'], rulings=rul.get('points'),
        rulings_2_sha256=rul2['sha256'], rulings_2=rul2.get('points'),
        megamat_along_gain=along, against_fitted=against,
        hold_twins=twin_sum, record_check=check, near_ties=ties,
        left_out_for_holds=dict(failed=failed, arms_left_out=[a for a in arms if a not in arms_ok]),
        weak_not_read=[v for v in ext_names if v not in full],
        on_record_without_row={v: list(h['no_row']) for v, h in holds.items() if h.get('no_row')},
        realism=dict(flagged=flagged, n_reads=int(len(real)), note="each flagged read gets a 'Realism flag:' post"),
        apl_effect=dict(note='a held-out test, gating nothing', by_variant=apl_sum,
                        price={v: c.get('price_on_apl_effect') for v, c in classes.items()}),
        low_concentration=json.loads(low_sum.to_json(orient='records')) if len(low_sum) else [],
        coresponse=dict(note='a description, no class', by_variant=coresponse_summary(co)),
        mixture_rise=dict(note="beside and no test (E168's readings)",
                          names=json.loads(rises['names'].to_json(orient='records')) if len(rises['names']) else [],
                          on_record_max_abs_difference=float(rises['on_record'].difference.abs().max())
                          if len(rises['on_record']) else None),
        beside=S['beside'], score_judgments=list(SCORE_JUDGMENTS),
        judgments_of_the_lock=list(lock.get('judgments', [])),
        host=_host(), time=_now(), **commits)
    d = out_dir()
    _write_json(d / 'classes.json', out)
    pd.DataFrame(S['mrows']).to_csv(d / 'score_megamat.csv', index=False)
    views.to_csv(d / 'score_megamat_views.csv', index=False)
    S['panels'].to_csv(d / 'score_panels.csv', index=False)
    S['g_panels'].to_csv(d / 'score_panels_all_views.csv', index=False)
    S['e137'].to_csv(d / 'score_panels_e137.csv', index=False)
    S['apl'].to_csv(d / 'score_apl16.csv', index=False)
    S['wo'].to_csv(d / f'score_without_{_without_odor()}.csv', index=False)
    real.to_csv(d / 'score_realism.csv', index=False)
    maxima.to_csv(d / 'score_max_counts.csv', index=False)
    low_sum.to_csv(d / 'score_low_conc.csv', index=False)
    low_w.to_csv(d / 'score_low_conc_wirings.csv', index=False)
    co.to_csv(d / 'score_coresponse.csv', index=False)
    twins.to_csv(d / 'score_hold_twins.csv', index=False)
    for k, x in rises.items():
        x.to_csv(d / f'score_mixture_rise_{k}.csv', index=False)
    wv = writeup_values(S, stages, spreads, classes, adds, low_sum, co, rises, maxima, real, yard, views,
                        ruled=dict(record_check=check, along=along, against=against, hold_twins=twin_sum,
                                   near_ties=ties, weak=weak, apl_strength=apl_strength, gain=gain))
    wv.to_csv(d / 'writeup_values.csv', index=False)
    _write_json(d / 'provenance_score.json', dict(
        part='score', script=SCRIPT, lock_sha256=lock['sha256'], e134_lock=R.require_lock().get('sha256'),
        gate_measure=(gate.get('gate') or {}).get('measure'), identity_time=ident.get('time'),
        olfsysm_builds=_olfsysm_builds(d), n_reads=int(len(reads)), seconds=round(time.time() - t0, 1),
        rulings_2_sha256=rul2['sha256'],
        first_score=FIRST_SCORE_DIR if (d / FIRST_SCORE_DIR).exists() else None, host=_host(),
        time=_now(), **commits))
    log(f'{LABEL} score: written ({time.time() - t0:.0f} s): outcome {letters["letter"]}, beside {letters["beside"]}, '
        f'waits {letters["letter_waits"]}, {len(ties)} near-tie(s), twins from {twin_sum["source"]}: '
        f'{twin_sum["n_equal"]} of {twin_sum["n_compared"]} equal ({twin_sum["n_cross_build"]} across builds), '
        f'{len(twin_sum["tables_differing"])} tables\' rows differing')
    return letters


# ---------------------------------------------------------------------------
# the lock

CLASSES: Dict[str, str] = {
    'improves / holds / megamat only / strength at another view\'s cost': (
        "E139's (E136's on the measure 'strength', with rule 3's guard on every view), on T against the held-out half, "
        "against the unrefitted family"),
    'adds to the fitted model': (
        "megamat's stage error under the fitted model's 0.934 by more than twice the standard error over T and by more "
        "than 0.020"),
    'megamat does not see the gain': (
        "along the gain megamat's stage error moves by less than 0.020 while a held-out reading moves by more than its "
        "spread"),
    'recovers the weak stimuli': (
        "0.015 or more at the low concentration, with megamat's stage error within 0.020 of the cell at the rule's gain "
        "(x1)"),
    'megamat reads APL\'s strength': (
        "a ratio moves megamat's claws or somata beyond their spreads (0.017, 0.057) on 6 of 8 wirings"),
}
OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). It stops.',
    'a': ('A cell adds to the fitted model and holds (1 in 10). It goes to Tom and Yang as a candidate, is read as a '
          'population of model flies, and is read through the flies\' sampling for a near-tie.'),
    'b': ('A cell adds to it and is megamat only (1 in 4). Megamat falls further without the lateral term and the '
          'held-out somata pay.'),
    'c': ('No cell adds to it (1 in 2). The fall before the calyx ends near 1000 for every gain, ratio and calyx read.'),
    'd': ('Megamat does not see the gain, and another reading does (1 in 3). The factor that megamat leaves open is '
          'set by other recordings, and the note says by which.'),
    'e': 'A gain recovers the weak stimuli (1 in 5).',
    'f': 'Megamat reads APL\'s strength (1 in 4).',
    'g': 'A hold fails at 10,000 or at x6. That cell has no class.',
}
# the entry's readings this code had to make concrete (the narrowest reading of each)
JUDGMENTS: Tuple[str, ...] = (
    "the cells on record are the family's calyx at 1000 and at 3141 (E139's F_inhadd1000 and F_inhadd3141) and the "
    "fitted model's calyx at 1000 (E158's grid cell a1000_k3p24_b0p155), each at the gain x1, read through the same path "
    "(E136's read_at of A1 at the cell's coordinates); part I checks the path on the first and on the fitted model's "
    "point",
    "the fitted model's two factors are E139's and E158's x0.155 and x3.24 (E136's A1 rounded: x0.15504, x3.2378); the "
    "fitted model itself (parts I and B) is E136's A1 at its classed point, exactly",
    "the ratio applies to every hold of a ratio arm, part C's included: the APL-on target as read_targets gives it, the "
    "APL-off fraction the ratio times the APL-on fraction (E134's held_targets rule with the ratio in place of the "
    "wiring's own)",
    "a named cell that is the family's calyx at 1000 is read once in part B (64 reads then, not 80)",
    "a ratio arm 'improves on its cell on S' by E136's compare on the S wirings against the fit half (the change below "
    "-2 standard errors, the standard error the larger of half the spread and the SD of the changes over sqrt(4)), the "
    "spread E139's (the family's eight wirings against the held-out half); the fitted model's cell is its own runs "
    "(on S its fit's best evaluation, as E136 and E139 read it)",
    "part C reads per setting validation2, the mixtures, the APL16 input (APL on and off in one read) and the extended "
    "input on the eight wirings (32 reads), less the readings on record (E139's F rows on validation2 and the mixtures, "
    "E158's cell on its three held-out inputs); settings in c_list.json's order (the named cells by rank, then the "
    "improving ratio arms, the largest fall first), whole settings only while the list stays within 240",
    "the low-concentration reading is E139's beside read (E102's extended_block and step_readings on E98's extended "
    "input), held on the APL16 input as the setting's APL16 read is, with the breadth the lab input's (E136's)",
    "part A's S reads come first in its list, so that the cells are named before T is done",
)


def _record_files(name: str) -> Dict[str, dict]:
    """A cell on record's saved runs (per '<panel>_<wiring>': the tag, its folder and its <tag>_run.json's sha256)."""
    from experiments import E136_stage_population_fit as F
    out = {}
    for p in READ_PANELS:
        for w in F.WIRINGS:
            src = on_record(name, p, w)
            if src is None:
                continue
            d = next((Path(x) for x in src[1] if (Path(x) / f'{src[0]}_run.json').exists()), None)
            if d is None:
                raise FileNotFoundError(f'{name}: {src[0]} is not saved')
            out[f'{p}_{w}'] = dict(tag=src[0], folder=str(d), run_json_sha256=_sha256_file(d / f'{src[0]}_run.json'))
    return out


def lock_contents() -> dict:
    """The definitions the lock fixes before any cell is read: the cells (calyx, term, gain, coordinates, PN terms; the
    three on record with their saved runs' tags and sha256), the fitted model's point (E136's fit_A1.json, its sha256),
    the ratios and their rule, S, T, the halves, the hold, the readings, the spreads and the classes (E139's, with the
    entry's), the named cells' rule, the parts with part A's read list (tags, in a lane's order) and parts B's and C's
    rules, the identity, the outcomes and JUDGMENTS, with E134's lock's and E135's verdict's sha256."""
    from experiments import E136_stage_population_fit as F
    from experiments import E77_input_screen as S
    from kcq import stage_readings as R
    with e136() as FF:
        z_fit = FF.fitted_z(FITTED)
        fit_json = FF.out_dir() / f'fit_{FITTED}.json'
        e135 = FF.require_e135()
        idrefs = {}
        for s in IDENTITY_SETTINGS:
            ref = reference_run(s, IDENTITY_WIRING)
            idrefs[s] = dict(tag=ref.tag, source=ref.source,
                             files=[f if isinstance(f, Mapping) else str(f) for f in ref.files][:1])
    cells_rec = [dict(name=c.name, calyx=c.calyx, term=c.term, gain=c.gain, z=c.z(), **c.pn_kws(),
                      on_record=ON_RECORD.get(c.name)) for c in cells()]
    a = part_a_reads()
    return dict(
        experiment=EXPERIMENT, planner=PLANNER, entry=ENTRY, script=SCRIPT, measure=MEASURE, panel=PANEL,
        wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)),
        halves=dict(seed=F.HALF_SEED, rule="E136's split_names: hal's split_halves at seed 0, the first part the fit half"),
        cell_definition=("an additive term by a PN gain on inhsc_for's scale by a calyx, read as E139 reads a setting at "
                         "a rung: E136's read_at of A1's model at z (aplpn, kckc ln factors of each wiring's own scales; "
                         "inhadd = ln(term / 31.4088); inhsc = ln(gain)), pn_inhsc = inhsc_for(term) x gain"),
        terms=list(TERMS), gains=list(GAINS), calyces=CALYCES, calyx_words=CALYX_WORDS, cells=cells_rec,
        on_record={n: dict(experiment=e, saved=s, panels=list(ON_RECORD_PANELS[e]), runs=_record_files(n))
                   for n, (e, s) in ON_RECORD.items()},
        fitted_model=dict(name=FITTED, z=z_fit, factors={k: float(np.exp(v)) for k, v in z_fit.items()},
                          pn_kws=F.pn_norm_kws(z_fit), source=str(fit_json), source_sha256=_sha256_file(fit_json)),
        ratios=list(RATIOS),
        ratio_rule=("the hold's APL-off target over its APL-on target: by default the wiring's own (E136's read_targets); "
                    "a ratio arm keeps read_targets' APL-on target and holds APL off at the ratio times the APL-on "
                    "fraction, its count rounded on the read's KCs x odors, in every hold of the arm"),
        hold=dict(rule=("E136's hold_at: E77's hold_rates on E83's simulator with the lab input's breadth, the "
                        "threshold with APL off, then APL->KC with KC->APL and bouton->APL tied, from the wiring's held "
                        "megamat point"), apl_bracket=list(F.HOLD_RANGE), thr_bracket=list(S.THR_BRACKET),
                  tol=F.HOLD_TOL,
                  held="E150's is_held: both rates within HOLD_TOL of their targets (relative), no factor at a bound"),
        readings=("E139's: E136's StageLoss on the megamat stages that E134 found readable, on strength by odor (E139's "
                  "MEASURE), every view beside; the held-out panels by E136's score_panels; the APL16 rows by E136's "
                  "apl16_rows; the low concentration by E102's step_readings"),
        spreads="E139's: the SD over the unrefitted family's eight wirings, against the held-out half",
        improve_se=F.IMPROVE_SE, classes=CLASSES,
        named_cells=dict(n=N_NAMED, rule=("of the 24 cells, the three with the lowest megamat stage error on S against "
                                          "the fit half (the mean over the four S wirings of each wiring's stage "
                                          "error) whose holds are met on all four S wirings (is_held); ties by the "
                                          "cells' order here")),
        part_a=dict(n=len(a), tags=[read_tag(r) for r in a],
                    order="every cell's S wirings (real, P1, P2, M1), then every cell's T wirings (P3, P4, M2, M3)"),
        part_b=dict(n_max=len(RATIOS) * 8 * (N_NAMED + 2),
                    rule=("the named cells, the family's calyx at 1000 and the fitted model (each once), at each ratio, "
                          "megamat, the S wirings then the T wirings, setting by setting")),
        part_c=dict(cap=C_CAP, panels=list(C_PANELS) + [EXTENDED],
                    rule=("the named cells by rank, then each ratio arm of part B that improves on its cell on S (E136's "
                          "compare on S against the fit half, E139's spread), the largest fall first; per setting "
                          "validation2, the mixtures, the APL16 input and the extended input on the eight wirings, less "
                          "the readings on record; whole settings while the list stays within the cap")),
        identity=dict(settings=list(IDENTITY_SETTINGS), wiring=IDENTITY_WIRING, references=idrefs,
                      criterion="0 differing counts of responses and spike counts, APL on and APL off"),
        outcomes=OUTCOMES, judgments=list(JUDGMENTS),
        locks=dict(e134=_sha256_file(R.LOCK_COPY)), e135=dict(mode=e135.get('mode'), outcome=e135.get('outcome'),
                                                            verdict_sha256=e135.get('verdict_sha256')),
        time=_now(), host=_host())


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E174_lock.json and results/.../lock.json with the
    same bytes; commit the first before any read."""
    rec = lock_contents()
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock: experiments/E174_lock.json committed with no uncommitted change (unless not `check_git`)
    and the same bytes as results/.../lock.json; PermissionError otherwise. Its sha256 (of the file) in 'sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    if not lock_path().exists() or lock_path().read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{lock_path()} differs from {LOCK_COPY.name}')
    lock = json.loads(LOCK_COPY.read_text())
    lock['sha256'] = _sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# the model-output archive's params.csv

def variant_kind(name: str, panel: str, wiring: str) -> str:
    """A run's description for the archive's params.csv (ASCII)."""
    setting, ratio = parse_variant(name)
    if setting == FITTED:
        what = "the fitted model (E136's A1 at its classed point)"
    else:
        c = CELLS[setting]
        what = f"{CALYX_WORDS[c.calyx]}, pn_inhadd {c.term:g}, PN gain x{c.gain:g} on inhsc_for"
    what += ", APL-off / APL-on target the wiring's own" if ratio is None else f", APL-off / APL-on target {ratio:g}"
    if panel == EXTENDED:
        return f"{what}, on E98's extended input, wiring {wiring}, held on the APL16 input"
    return f'{what}, read on the {panel} input, wiring {wiring}, both response rates held'


# the model's keyword arguments a row of variants.csv takes from its lane's provenance (as E171's)
VARIANT_KWS: Tuple[str, ...] = ('kc_kc_inh', 'kc_kc_tau', 'multibouton_claws', 'n_spikes_for_response',
                                'one_row_per_claw', 'pn_claw_to_apl', 'prat_boutons', 'prat_claws',
                                'use_connectome_APL_weights')


def _provenance_points(root: Optional[Path] = None) -> Dict[str, dict]:
    """Per read tag (an extended run's as its point record names it), from every lane's provenance_read_<host>_<lane>
    .json in `root` (default out_dir()): the model's keyword arguments, the wiring's fit and the model's name."""
    root = Path(root) if root is not None else out_dir()
    out = {}
    for p in sorted(root.glob('provenance_read_*.json')):
        for tag, pt in (_read_json(p).get('points') or {}).items():
            info = (pt or {}).get('info') or {}
            out[str(tag)] = dict(kws=dict(info.get('kws') or {}), fit_folder=info.get('fit_folder'),
                                 fit_tag=info.get('fit_tag'), model=info.get('model', (pt or {}).get('model')))
    return out


def _twin_point(name: str, wiring: str, prov: Mapping[str, dict]) -> Optional[dict]:
    """The provenance point (as `_provenance_points` gives it) of a variant's APL16 read on a wiring: this experiment's
    (`prov`), or, for a cell on record, the lanes' provenance of the experiment that read it (E158's grid, E139's
    reads); None where none is found."""
    tag = read_tag(Read(name, 'apl16', wiring))
    if tag in prov:
        return prov[tag]
    src = on_record(name, 'apl16', wiring)
    if src is None:
        return None
    if ON_RECORD[name][0] == 'E139':
        from experiments import E139_normalization_ladder as L
        root = L.out_dir()
    else:
        from experiments import E158_calyx_grid_reads as G
        root = G.part_root(G.GRID)
    return _provenance_points(root).get(src[0])


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (as E139's `write_variants`): one row per
    run the archive folder holds (`arch`, default archive_dir()): every read in read/ (its <tag>_run.json) and every
    extended run in extended/<variant>/B/<step>/ (its <wiring>_point.json), with the variant's labels, the
    coordinates, both conditions' absolute parameters ('off_' with APL off), the PN terms, the hold's targets, the
    model's keyword arguments (VARIANT_KWS) and the wiring's fit from the lanes' provenance (`_provenance_points`,
    by the run's tag, 'run_tag'), and where and when it ran. (subdir, tag) is unique; ValueError where a run has no
    point in any lane's provenance."""
    from experiments import E136_stage_population_fit as F
    arch = Path(arch) if arch is not None else archive_dir()
    prov = _provenance_points()
    unrecorded = []
    runs = [(p, 'read') for p in sorted((arch / 'read').glob('*_run.json'))]
    runs += [(p, EXTENDED) for p in sorted(arch.glob(f'{EXTENDED}/*/B/*/*_point.json'))]
    rows = []
    for p, reading in runs:
        d = json.loads(p.read_text())
        name = d.get('variant')
        panel = EXTENDED if reading == EXTENDED else d.get('panel')
        tag = p.name[:-len('_point.json')] if reading == EXTENDED else d['tag']
        sub = p.parent.relative_to(arch).as_posix()
        r = dict(tag=tag, variant=name, setting=d.get('setting'), calyx=d.get('calyx'), term=d.get('term'),
                 gain=d.get('gain'), ratio=d.get('ratio'), arm=d.get('arm'), panel=panel, wiring=d.get('wiring'),
                 reading=reading, model=d.get('model'), subdir=sub, part=d.get('part'),
                 kind=variant_kind(name, panel, d.get('wiring')) if name else None,
                 target_on=d.get('target_on'), target_off=d.get('target_off'))
        if name and r['calyx'] is None:
            r.update({k: v for k, v in setting_labels(name).items() if k in ('setting', 'calyx', 'term', 'gain',
                                                                             'ratio')})
        r.update({f'z_{k}': v for k, v in (d.get('z') or {}).items()})
        r.update({k: (d.get('params') or {}).get(k) for k in F.VARIANT_PARAMS})
        r.update({f'off_{k}': (d.get('params_off') or {}).get(k) for k in F.VARIANT_PARAMS})
        pn = d.get('pn_kws') if isinstance(d.get('pn_kws'), dict) else {}
        r.update({k: d.get(k, pn.get(k)) for k in ('pn_inhadd', 'pn_inhsc')})
        run_tag = d.get('tag', tag)
        pv = prov.get(str(run_tag))
        if pv is None:
            unrecorded.append(run_tag)
            pv = dict(kws={})
        if reading == EXTENDED and not pv.get('kws') and name:
            # an extended run records no keyword arguments: it is held as its APL16 twin is, so it takes the twin's
            pv = _twin_point(name, d.get('wiring'), prov) or pv
        r.update({k: pv['kws'].get(k) for k in VARIANT_KWS})
        r.update(run_tag=run_tag, fit_folder=pv.get('fit_folder'), fit_tag=pv.get('fit_tag'), host=d.get('host'),
                 lane=d.get('lane'), time=d.get('time'))
        if reading == EXTENDED:
            r.update(part=r['part'] or 'C', model=r['model'] or pv.get('model'))
        rows.append(r)
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no <tag>_run.json or <wiring>_point.json under {arch}')
    if unrecorded:
        raise ValueError(f'{len(unrecorded)} archived runs have no point in any provenance_read_*.json: '
                         f'{sorted(unrecorded)[:5]}')
    if df.duplicated(['subdir', 'tag']).any():
        raise ValueError(f"runs named twice: {sorted(df.loc[df.duplicated(['subdir', 'tag']), 'tag'])}")
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'identity', 'A', 'name', 'B', 'c_list', 'C', 'rulings', 'rulings2', 'score',
                             'variants', 'list'))
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--index', nargs='+', help="--part A|B|C: reads of the part's list ('<i>' or '<i>-<j>')")
    ap.add_argument('--list-part', default='A', choices=PARTS, help='--part list: the part whose read list is printed')
    ap.add_argument('--source', help="--part rulings, rulings2: the planner's rulings record (JSON) to write")
    a = ap.parse_args(argv)
    if a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
    elif a.part == 'identity':
        rec = part_identity(a.lane or 'identity')
        print(json.dumps({s: dict(counts=r['counts'], passes=r['passes'], exact=r['exact'], seconds=r['seconds'])
                          for s, r in rec['records'].items()}, indent=1), flush=True)
    elif a.part in PARTS:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.part, a.lane, a.reverse, a.reclaim, a.index)
    elif a.part == 'name':
        rec = name_cells()
        print(json.dumps(dict(named=rec['named'], means=rec['means']), indent=1), flush=True)
    elif a.part == 'c_list':
        rec = c_settings()
        print(json.dumps({k: rec[k] for k in ('settings', 'dropped_by_cap', 'n_reads')}, indent=1), flush=True)
    elif a.part == 'list':
        for i, rd in enumerate(planned_reads(a.list_part)):
            print(i, read_tag(rd))
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)
    elif a.part == 'rulings':
        if not a.source:
            ap.error('--part rulings needs --source')
        make_rulings_record(Path(a.source))
    elif a.part == 'rulings2':
        if not a.source:
            ap.error('--part rulings2 needs --source')
        make_rulings_2_record(Path(a.source))
    else:
        try:
            rec = part_score(log=lambda s: print(s, flush=True))
        except ReadsMissing as e:
            raise SystemExit(str(e))
        cl = _read_json(out_dir() / 'classes.json')
        out = {k: rec.get(k) for k in ('letter', 'letter_waits', 'beside', 'cells_adding', 'adds_other_class')}
        out.update(near_ties=cl.get('near_ties'),
                   hold_twins={k: (cl.get('hold_twins') or {}).get(k)
                               for k in ('source', 'n_compared', 'n_equal', 'n_cross_build', 'n_cross_build_equal',
                                         'differing', 'not_compared', 'tables_differing', 'recorded_differing')})
        print(json.dumps(out, indent=1, default=_json_default), flush=True)


if __name__ == '__main__':
    main()
