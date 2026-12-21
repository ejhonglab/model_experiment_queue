#!/usr/bin/env python3
"""E198, megamat's bar at the flies' pulses, and the held-out panels of the one fall there that was never read at them
(experiment_priorities.md E198; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36; moved
in by hal 2026-12-21 10:54 on Tom's word of about 10:33; claimed by viki 2026-12-21 10:55; the planner's full text in the
shared directory's notes/E196_to_E199_entries_planner.md). Reads at fixed values named beforehand on the flies' pulse
runner: no fit, no search, no input factor, no olfsysm change. Only Pratyush's hemibrain (the family's eight wirings,
'first' claws pinned).

STUB (interface first): the parts, names and the planned read list are fixed here; bodies raising NotImplementedError
are being written.

Parts of the design (the entry's):
- step I, the identities (`IDENTITIES`): one of E147's model flies at the half-second pulse through part B's path
  against E147's saved run, and E181's accommodation arm at the additive term 3141 on one T wiring at 3 s through part
  P's path against E181's saved run; beside them the same arm on the APL16 input at 2 s and E181's step-2 panel path on
  validation2 at 3 s. Each with 0 differing spike counts and responses, APL on and off. A failed identity stops
  everything (outcome (z)).
- part B, the bar (36 reads): the unrefitted family with each of megamat's nine ORN flies' own input (E147's tables and
  hold: E147's `input_fly`, the hold from the wiring's fit to E134's held targets) at megamat's 3 s pulse (E175's
  runner: the pulse's timing passed through, every window and the spike times saved) on T's four wirings, P3 and P4
  first. The bar at 3 s is the SD (ddof 1) over these model flies of megamat's stage error against E136's held-out half
  (strength by odor), as E147's 0.063 was read. Stop rule: a hold that fails on more than 6 of part B's first 18 reads
  stops part B there, and the bar is "not readable at 3 s".
- part P, the panels (24 reads): E181's arm BK-a3141-g1-a500t (accommodation, k 5.42 over 0.5 s, at the cell
  BK_a3141_g1), unchanged, by E181's step 2 (`E181.planned_reads('step2', [arm])`): megamat at 3 s and the APL16 input
  at 2 s on the four S wirings, validation2 and the mixtures at 3 s on all eight.
- the budget: 68 reads at most (step I's included).

Parts (CLI `--part`): step0 (the lock: no simulation); copy-lock; identity; plan (lists the lock's reads; no
simulation); list; read --lane <host>-<n> [--reverse] [--max-rss-gb G] [--waves ...] [--panels ...]; score; variants.

Outputs: results/E198_pulse_bar_panels/ (lock.json, read_list.csv, identity_<digest[:12]>.json, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score.json, score_*.csv, variants.csv); runs in
outputs/E198_pulse_bar_panels/read/ and the archive's data/model_outputs/E198_pulse_bar_panels/read/ (E175's layout).

Concentrations: megamat at 10^-3 on both sides. Every APL16 read involves paa, euc and -aPine, whose model input is the
ORN data within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE); megamat's do not.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E175_flies_pulse_stages as P
from experiments import E181_bound_and_depletion_terms as E181
from experiments import E190_glomerulus_apl_site_fits as M
from kcq import harness as H

EXPERIMENT = 'E198_pulse_bar_panels'
SCRIPT = 'experiments/E198_pulse_bar_panels.py'
LOCK_COPY = H.HERE / 'experiments' / 'E198_lock.json'
LOCK_NAME = 'lock.json'
LABEL = 'E198'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36'
CANONICAL_NAME = "megamat's bar at the flies' pulses, with the held-out panels of the fall there that had none"
SPEC_NOTE = 'notes/E196_to_E199_entries_planner.md'
PRIORITIES = 'experiment_priorities.md'
ENTRY = ("experiment_priorities.md item E198 (planned by " + PLANNER + "; moved in by hal 2026-12-21 10:54 as third, "
         "on Tom's word of 2026-12-21 about 10:33 in hal's terminal; claimed by viki 2026-12-21 10:55; the planner's "
         "text in " + SPEC_NOTE + ")")
EXIT_RESTART = P.EXIT_RESTART
DEFAULT_MAX_RSS_GB = 16.0

PANEL = 'megamat'
APL16 = 'apl16'
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')       # E136's and E147's T, in their order
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
ALL_WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS

# ---------------------------------------------------------------------------
# part B: the family's model flies with each ORN fly's own input at megamat's 3 s pulse

B_SETTING = 'family'                      # E147's setting: the unrefitted family, its hold from the wiring's fit
FLIES: Tuple[str, ...] = tuple(f'f{i}' for i in range(9))   # E147's FLY_LABELS
B_WIRINGS: Tuple[str, ...] = T_WIRINGS    # "on T's four wirings ... P3 and P4 first"
B_PULSE = 3.0                             # E175's PULSES['megamat']
B_FIRST = 18                              # the stop rule: part B's first 18 reads (P3's and P4's nine model flies)
B_MAX_FAILED = 6                          # ... a hold failing on more than 6 of them stops part B


def fly_arm_name(fly: str) -> str:
    """Part B's arm name of an input fly: 'family-<fly>' (no '_': tags are '<arm>_<panel>_<wiring>')."""
    if fly not in FLIES:
        raise ValueError(f'{fly=}')
    return f'{B_SETTING}-{fly}'


def parse_fly_arm(arm: str) -> str:
    """The input fly of a part-B arm name (ValueError otherwise)."""
    m = re.fullmatch(rf'{B_SETTING}-(f\d)', str(arm))
    if not m or m.group(1) not in FLIES:
        raise ValueError(f'{arm!r} is not a part-B arm')
    return m.group(1)


# ---------------------------------------------------------------------------
# part P: E181's accommodation arm at the additive term 3141, by E181's step 2

ACCOM_SPEC = E181.make_spec(E181.CELL_ARM, bound=E181.ACCOM)
ACCOM_ARM = ACCOM_SPEC.name               # 'BK-a3141-g1-a500t'

# ---------------------------------------------------------------------------
# step I: the identities (key -> what it reads, and the saved run it must return)

IDENTITY_WIRING = 'P3'
E147_IDENTITY_FLY = 'f0'
IDENTITY_PULSE = P.IDENTITY_PULSE         # 0.5 s
IDENTITIES: Dict[str, dict] = {
    'e147': dict(kind='fly', fly=E147_IDENTITY_FLY, panel=PANEL, wiring=IDENTITY_WIRING, pulse=IDENTITY_PULSE,
                 against='E147_megamat_input_flies', against_tag=f'family_megamat_{E147_IDENTITY_FLY}_'
                                                                 f'{IDENTITY_WIRING}',
                 words="one of E147's model flies (the family with input fly f0 on P3) at the half-second pulse "
                       "through part B's path, against E147's saved run (step 1)"),
    'e181': dict(kind='arm', arm=ACCOM_ARM, panel=PANEL, wiring=IDENTITY_WIRING, pulse=P.PULSES[PANEL],
                 against='E181_bound_and_depletion_terms', against_tag=f'{ACCOM_ARM}_{PANEL}_{IDENTITY_WIRING}',
                 words="E181's accommodation arm at 3141 on P3 at megamat's 3 s pulse through part P's path, against "
                       "E181's saved run (step 1)"),
    'e181apl16': dict(kind='arm', arm=ACCOM_ARM, panel=APL16, wiring=IDENTITY_WIRING, pulse=P.PULSES[APL16],
                      against='E181_bound_and_depletion_terms', against_tag=f'{ACCOM_ARM}_{APL16}_{IDENTITY_WIRING}',
                      words="beside: the same arm on the APL16 input at 2 s on P3, against E181's saved run (step 1)"),
    'e181v2': dict(kind='arm', arm='BK-a3141-g1-dep0.01', panel='validation2', wiring=IDENTITY_WIRING,
                   pulse=P.PULSES['validation2'], against='E181_bound_and_depletion_terms',
                   against_tag=f'BK-a3141-g1-dep0.01_validation2_{IDENTITY_WIRING}',
                   words="beside: E181's step-2 panel path on validation2 at 3 s on P3 (the cell with depletion at "
                         "0.01, an arm of E181's step 2), against E181's saved run"),
}
IDENTITY_KEYS: Tuple[str, ...] = tuple(IDENTITIES)

# ---------------------------------------------------------------------------
# the read list

WAVES: Dict[str, dict] = {
    'I': dict(words="step I: the identities", budget=len(IDENTITIES)),
    'B': dict(words="part B: the 36 model flies at 3 s, P3 and P4 first", budget=len(FLIES) * len(B_WIRINGS)),
    'P': dict(words="part P: accommodation at 3141 at its panels, by E181's step 2", budget=E181.COUNTS['step2']),
}
BUDGET = 68
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'arm', 'panel', 'wiring', 'fly', 'pulse', 'check', 'listed',
                                 'listed_host', 'listed_commit')
LIST_KEYS: Tuple[str, ...] = ('tag', 'wave', 'arm', 'panel', 'wiring', 'fly', 'pulse', 'check')


def identity_tag(key: str) -> str:
    """Step I's row tag: 'identity-<key>'."""
    if key not in IDENTITIES:
        raise ValueError(f'{key=}')
    return f'identity-{key}'


def b_tag(fly: str, wiring: str) -> str:
    """'family-<fly>_megamat_<wiring>' (E175's read_tag of the part-B arm)."""
    return P.read_tag(P.ReadPt(fly_arm_name(fly), PANEL, wiring))


def identity_rows() -> List[dict]:
    """Step I's rows, in IDENTITIES' order."""
    out = []
    for k, d in IDENTITIES.items():
        out.append(dict(tag=identity_tag(k), wave='I', arm=fly_arm_name(d['fly']) if d['kind'] == 'fly' else d['arm'],
                        panel=d['panel'], wiring=d['wiring'], fly=d.get('fly', ''), pulse=float(d['pulse']), check=k))
    return out


def b_rows() -> List[dict]:
    """Part B's 36 rows: per wiring of B_WIRINGS (P3, P4, M2, M3), the nine input flies f0 ... f8."""
    return [dict(tag=b_tag(f, w), wave='B', arm=fly_arm_name(f), panel=PANEL, wiring=w, fly=f, pulse=B_PULSE,
                 check='') for w in B_WIRINGS for f in FLIES]


def p_rows() -> List[dict]:
    """Part P's 24 rows: E181's step 2 of the accommodation arm at 3141 in its order (megamat and the APL16 input on S,
    then validation2 and the mixtures on the eight wirings, T before S)."""
    out = []
    for spec, pt in E181.planned_reads('step2', [ACCOM_ARM]):
        out.append(dict(tag=P.read_tag(pt), wave='P', arm=pt.arm, panel=pt.panel, wiring=pt.wiring, fly='',
                        pulse=float(P.PULSES[pt.panel]), check=''))
    return out


def planned_rows() -> List[dict]:
    """Every planned row in the list's order: step I, part B, part P (64)."""
    return identity_rows() + b_rows() + p_rows()


def b_first_tags() -> List[str]:
    """The tags of part B's first B_FIRST reads (P3's and P4's)."""
    return [r['tag'] for r in b_rows()[:B_FIRST]]


# ---------------------------------------------------------------------------
# the bars, the record and the outcomes (the entry's)

BAR_OF_RECORD_3S = E181.BARS['flies']     # 0.030: E181's classes keep it
BAR_HALF_SECOND = 0.063                   # Tom, 2026-12-20 10:40: E147's spread over T's 36 model flies at 0.5 s
THRESHOLDS: Tuple[float, float] = (0.070, 0.094)   # (a) / (b) / (c): the bar against the falls on record

# ---------------------------------------------------------------------------
# folders

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'archive' in tests


def out_dir() -> Path:
    """<shared>/results/E198_pulse_bar_panels/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """<repository>/outputs/E198_pulse_bar_panels/[part] (created; H.outputs_dir, the checkout the lane runs from)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are written and found: outputs/.../read/, then the archive's read/."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


fresh = M.fresh


# ---------------------------------------------------------------------------
# the interface (being written)

def read_list() -> pd.DataFrame:
    """Every listed row (read_list.csv), every column as text but 'order' and 'pulse'."""
    raise NotImplementedError


def reads_table() -> pd.DataFrame:
    """The done reads: every lane's reads_<host>_<lane>.csv, the last row per tag, with a 'tag' column."""
    raise NotImplementedError


def identity_state(lock: Optional[Mapping] = None, digest: Optional[str] = None,
                   which: Sequence[str] = IDENTITY_KEYS) -> str:
    """'exact', 'failed' or 'missing': step I under the lock for the code state `digest` (the running code's by
    default)."""
    raise NotImplementedError


def b_stop(holds: Mapping[str, bool], first: Sequence[str], max_failed: int = B_MAX_FAILED) -> dict:
    """The stop rule on part B's first reads (pure)."""
    raise NotImplementedError


def row_ready(row: Mapping, lock: Mapping) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (PermissionError otherwise)."""
    raise NotImplementedError


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError('E198 is being written: stub only')


if __name__ == '__main__':
    main()
