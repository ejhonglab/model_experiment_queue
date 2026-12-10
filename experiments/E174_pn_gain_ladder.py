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


def part_score() -> dict:
    """The score (design item 5): megamat's stage error with every stage and view, the panels, the bands, the weak
    stimuli and the APL effect, the classes of the lock. Not written yet: it waits on the reads."""
    raise NotImplementedError("E174's score is not written yet: it waits on the reads")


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


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (as E139's `write_variants`): one row per
    run the archive folder holds (`arch`, default archive_dir()): every read in read/ (its <tag>_run.json) and every
    extended run in extended/<variant>/B/<step>/ (its <wiring>_point.json), with the variant's labels, the
    coordinates, both conditions' absolute parameters ('off_' with APL off), the PN terms, the hold's targets and where
    and when it ran. (subdir, tag) is unique."""
    from experiments import E136_stage_population_fit as F
    arch = Path(arch) if arch is not None else archive_dir()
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
        r.update(host=d.get('host'), lane=d.get('lane'), time=d.get('time'))
        rows.append(r)
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no <tag>_run.json or <wiring>_point.json under {arch}')
    if df.duplicated(['subdir', 'tag']).any():
        raise ValueError(f"runs named twice: {sorted(df.loc[df.duplicated(['subdir', 'tag']), 'tag'])}")
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'identity', 'A', 'name', 'B', 'c_list', 'C', 'score', 'variants', 'list'))
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--index', nargs='+', help="--part A|B|C: reads of the part's list ('<i>' or '<i>-<j>')")
    ap.add_argument('--list-part', default='A', choices=PARTS, help='--part list: the part whose read list is printed')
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
    else:
        part_score()


if __name__ == '__main__':
    main()
