#!/usr/bin/env python3
"""E183, the per-glomerulus gains to and from APL screened at fixed profiles in the best family (experiment_priorities.md
E183; the shared directory's notes/new_directions_2026-12-14.md: its entry, its Addendum and its Second addendum, planned
by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 11:28; approved by Tom 2026-12-14 about 11:20 and
11:50, E14's eight glomeruli added on his word). Profiles over glomeruli applied at fixed values at five sites of APL's
weights, each read holding both response rates at its base's own counts; no fit, no search, no olfsysm change.

Bases (BASES, E171's): F, the unrefitted best family on its eight wirings (S = real, P1, P2, M1; T = P3, P4, M2, M3),
each read starting from the family's saved megamat run (E161's `start_point`); K, E161's K0 (the family with the breadth
exponent of APL->KC at 0: wnorm['wAPLKC'] in the wAPLKC cell), from E161's saved K0 reads. Every read holds its start
run's own two response counts (E139's hold as E161 rules it: the threshold with APL off, then one factor on APL->KC,
KC->APL and bouton->APL tied, bracket 0.1 to 10 from the start); with APL off (APL->KC and APL->bouton at 0) no profile
acts, so the APL-off run is the base's.

Sites (SITES): the four unscaled APL weight arrays of the built simulator (`make_fixed_param_kc_simulator`'s closure
cells) are set in place, as E75, E83, E161 and E171 set them:
- 'aplkc', APL->KC by the claws' glomeruli: every claw of a KC times exp(sum over g of s_g x its claws from g) (E75's
  cell form, on wAPLKC_unscaled);
- 'aplclaw', APL->claw: each claw times exp(s_g) of its own glomerulus (E75's claw form);
- 'aplbouton', APL->bouton: each bouton of g times exp(s_g) (E75's bouton form, on wAPLPN_unscaled);
- 'boutonapl', bouton->APL: the same on wPNAPL_unscaled;
- 'kcapl', KC->APL by the claws' glomeruli: the cell form on wKCAPL_unscaled.
Each factor is divided by its mean over the cell's entries (claws or boutons; E75's `profile_factors`); a combination
of parts on one cell is the product of the parts' factors, divided by its mean.

Profiles (`load_profile`): results/E183_glomerulus_apl_screen/profiles/<NAME>.csv, one row per glomerulus, columns
'glomerulus' and 'score' (a glomerulus not listed scores 0), with an optional 'site' column (a SITES key, or 'any' or
empty) restricting a row to one site. Step 0 (analyses/E183_step0.py) writes them all, with profiles.json (each
one's rule, its clean panels and records): B, C, Cv, P and R, and the sets E, D_megamat, X8_1 and X8_2 at 1 on their
eight glomeruli. The lock records every profile's sha256 and profiles.json's, and a read refuses a profile whose file
is not the lock's.

Doses (DOSES): 'd1' and 'd2', the scores times the one multiplier that makes the factor's 90th over 10th percentile 4 or
16 over the site's units (KCs for the KC forms, claws, boutons; `dose_scale`), per wiring; 'x2' and 'x4', a set's
members at ln 2 or ln 4 (each claw or bouton of the set times the dose, a KC by the dose to the power of its claws from
the set); 'raw', the scores as written (B). A part's sign -1 reverses the profile ('Cr').

Arms (ARMS): waves 1 (14 arms, 56 reads) and 1b (25 arms, 100 reads) as the Second addendum orders them; a read is an
arm on one of T's wirings with megamat's input, '<arm>_megamat_<wiring>'. Waves 1c, 2 and 3 are gated on wave 1's
score, and their arms go into the lock (rewritten before any of their reads) when the score names them. Amendment a1
(AMENDMENTS, 2026-12-14 15:47) adds wave 'a1': F-P-aplkc-d2 and F-X8a-aplkc-x4, the controls of F-C-aplkc-d2 and
F-E-aplkc-x4 (AMENDMENT_CONTROLS), 8 reads. Amendment a2 (2026-12-14 23:04; the gate reading of 22:58, step 3's one
ungated item) adds no arm: it reads F-E-aplkc-x2 and F-E-aplbouton-x2 on the APL16 input and then on validation2 on T
(16 reads, '<arm>_apl16_<wiring>', '<arm>_validation2_<wiring>'), and X8a at the same site and dose at validation2 for
an arm whose validation2 error falls by more than half the bar (a2_listing.json; at most 8 more), through E184's
panel path (`hold_and_run_on`) from the family's saved runs on those panels (PANEL_READS, the lock's 'panel_reads').

Parts (CLI `--part`):
- lock: experiments/E183_lock.json and results/.../lock.json, byte-identical (`lock_contents`); commit it before any
  read; `--allow-missing NAME ...` locks with step 0's profiles not yet written (their arms refuse until the lock is
  written again with them, which keeps every other entry);
- identity (part I): the family (and K0 beside) through the new path with every score 0 on P3: 0 differing counts and
  responses against its saved megamat run, both holds at factor 1; `--panel validation2|apl16` the family through
  amendment a2's panel path against its saved run on that panel (identity_<panel>_P3.json), which a2's reads wait on;
- read: `--lane <host>-<n> --wave 1|1b|a1 [--arms ...] [--reverse] [--max-rss-gb G]` (exit 75 once the memory passes G
  after a read, for a supervisor to restart the lane); `--wave 1c|2|3` refuses until their arms are locked; `--wave
  a2 [--reverse]` amendment a2's reads (`part_read_a2`);
- score: the classes of the entry on T against the held-out half (`part_score`); score_arms.csv, score_sites.csv,
  score.json; `--wave a2` amendment a2's classes beside them (`part_score_a2`): score_a2.json, score_a2_arms.csv,
  score_a2_validation2.csv, score_a2_apl16.csv;
- list: every planned read with its state.

Outputs: results/E183_glomerulus_apl_screen/ (profiles/, lock.json, identity_P3.json, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, score.json); runs in outputs/E183_glomerulus_apl_screen/read/
(E134's step-3 layout) with <tag>_factors.parquet (per KC) and <tag>_boutons.parquet (per bouton).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E183_glomerulus_apl_screen --part lock
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E183_glomerulus_apl_screen --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E183_glomerulus_apl_screen --part read --wave 1 --lane <host>-<n> [--reverse] [--max-rss-gb 20]
    ./venv/bin/python -u -m experiments.E183_glomerulus_apl_screen --part score
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E183_glomerulus_apl_screen --part identity --panel validation2    # and --panel apl16
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E183_glomerulus_apl_screen --part read --wave a2 --lane <host>-a2 [--reverse] [--max-rss-gb 14]
    ./venv/bin/python -u -m experiments.E183_glomerulus_apl_screen --part score --wave a2
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import re
import socket
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E183_glomerulus_apl_screen'
SCRIPT = 'experiments/E183_glomerulus_apl_screen.py'
LOCK_COPY = H.HERE / 'experiments' / 'E183_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 11:28'
SPEC_NOTE = 'notes/new_directions_2026-12-14.md'
ENTRY = ("experiment_priorities.md item E183 (" + SPEC_NOTE + ": the entry, its Addendum and its Second addendum; "
         "planned by " + PLANNER + "; approved by Tom 2026-12-14 about 11:20 and 11:50)")
CANONICAL_NAME = 'the per-glomerulus gains to and from APL screened at fixed profiles'
PANEL = 'megamat'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 20.0
IDENTITY_WIRING = 'P3'
IDENTITY_BASES: Tuple[str, ...] = ('F', 'K')

# site -> (the simulator's closure cell, E75's form, the unit whose factor's percentiles set a dose)
SITES: Dict[str, Tuple[str, str, str]] = {
    'aplkc': ('wAPLKC_unscaled', 'cell', 'kc'),
    'aplclaw': ('wAPLKC_unscaled', 'claw', 'claw'),
    'aplbouton': ('wAPLPN_unscaled', 'bouton', 'bouton'),
    'boutonapl': ('wPNAPL_unscaled', 'bouton', 'bouton'),
    'kcapl': ('wKCAPL_unscaled', 'cell', 'kc'),
}
SITE_WORDS: Dict[str, str] = {
    'aplkc': "APL->KC by the claws' glomeruli (E75's cell form)",
    'aplclaw': 'APL->claw, each claw by its own glomerulus',
    'aplbouton': 'APL->bouton by glomerulus',
    'boutonapl': 'bouton->APL by glomerulus',
    'kcapl': "KC->APL by the claws' glomeruli (the cell form on KC->APL)",
}
CELLS: Tuple[str, ...] = ('wAPLKC_unscaled', 'wKCAPL_unscaled', 'wAPLPN_unscaled', 'wPNAPL_unscaled')
# a cell -> its key in E83's wnorm
WNORM_KEY: Dict[str, str] = {'wAPLKC_unscaled': 'wAPLKC', 'wKCAPL_unscaled': 'wKCAPL', 'wAPLPN_unscaled': 'wAPLPN',
                             'wPNAPL_unscaled': 'wPNAPL'}
PROFILE_COLUMNS: Tuple[str, ...] = ('glomerulus', 'score')
NAME_RE = re.compile(r'^[A-Za-z0-9-]+$')

# the doses: 'd1'/'d2' the 90th over 10th percentile of the factor; 'x2'/'x4' a set's members at ln(dose); 'raw' as
# written
DOSES: Dict[str, dict] = {
    'd1': dict(kind='ratio', value=4.0), 'd2': dict(kind='ratio', value=16.0),
    'x2': dict(kind='set', value=2.0), 'x4': dict(kind='set', value=4.0),
    'raw': dict(kind='raw', value=1.0),
}
QUANTILES: Tuple[float, float] = (0.1, 0.9)
# each percentile a unit's own value, so that it commutes with the factor's exp
QUANTILE_METHOD = 'inverted_cdf'

# the profiles step 0 writes (analyses/E183_step0.py): the graded ones and the sets (E is E75.E15_EIGHT)
E_SET: Tuple[str, ...] = ('DM2', 'VM2', 'DM1', 'DM6', 'VM7d', 'DM4', 'VM3', 'VA2')
SET_PROFILES: Tuple[str, ...] = ('E', 'D_megamat', 'X8_1', 'X8_2')
STEP0_PROFILES: Tuple[str, ...] = ('B', 'C', 'Cv', 'P', 'R') + SET_PROFILES
PROFILES_RECORD = 'profiles.json'


@dataclass(frozen=True)
class Part:
    """One profile at one site.

    Attributes:
        profile: the profile file's name (profiles/<profile>.csv).
        site: a SITES key.
        dose: a DOSES key.
        sign: +1, or -1 for the profile reversed.
    """
    profile: str
    site: str
    dose: str
    sign: int = 1


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: '<base>-<profile>-<site>-<dose>' (ASCII, no '_').
        base: 'F' or 'K' (BASES).
        parts: its profiles at their sites.
        wave: '1', '1b', or 'a1' (amendment a1's controls).
        role: 'test', 'control' (P, X8) or 'replacement' (an arm on K0 read against the family).
        control: the arms its 'specific' class is read against (empty: none read at this site and dose).
        description: in plain words.
    """
    name: str
    base: str
    parts: Tuple[Part, ...]
    wave: str
    role: str = 'test'
    control: Tuple[str, ...] = ()
    description: str = ''


def _arm(base: str, profile: str, site: str, dose: str, wave: str, role: str = 'test', control: Sequence[str] = (),
         sign: int = 1, name: Optional[str] = None, description: str = '') -> ArmSpec:
    pname = profile + ('r' if sign < 0 else '')
    return ArmSpec(name or f'{base}-{pname}-{site}-{dose}', base, (Part(profile, site, dose, sign),), wave, role,
                   tuple(control), description)


# the controls: P for C, Cv and R at its site and dose; X8 for E and D at its site and dose
_ARMS: List[ArmSpec] = [
    # wave 1, megamat on T, 56 reads, in the Second addendum's order
    _arm('K', 'B', 'aplkc', 'raw', '1', 'replacement', description='K0 with B, the breadth rebuilt from the claws'),
    _arm('K', 'E', 'aplkc', 'x2', '1', 'replacement', description='K0 with the eight at APL->KC x2'),
    _arm('F', 'E', 'aplbouton', 'x2', '1', control=('F-X8a-aplbouton-x2', 'F-X8b-aplbouton-x2')),
    _arm('F', 'C', 'aplbouton', 'd1', '1', control=('F-P-aplbouton-d1',)),
    _arm('F', 'E', 'aplclaw', 'x2', '1'),
    _arm('F', 'C', 'aplkc', 'd1', '1', control=('F-P-aplkc-d1',)),
    _arm('F', 'E', 'boutonapl', 'x2', '1'),
    _arm('F', 'C', 'boutonapl', 'd1', '1'),
    _arm('F', 'Cv', 'aplbouton', 'd1', '1', control=('F-P-aplbouton-d1',)),
    _arm('F', 'P', 'aplbouton', 'd1', '1', 'control'),
    _arm('F', 'X8_1', 'aplbouton', 'x2', '1', 'control', name='F-X8a-aplbouton-x2'),
    _arm('F', 'E', 'aplkc', 'x2', '1', control=('F-X8a-aplkc-x2',)),
    _arm('F', 'E', 'kcapl', 'x2', '1'),
    _arm('F', 'C', 'kcapl', 'd1', '1'),
    # wave 1b, megamat on T, 100 reads
    _arm('F', 'R', 'aplbouton', 'd1', '1b', control=('F-P-aplbouton-d1',)),
    _arm('F', 'R', 'boutonapl', 'd1', '1b'),
    _arm('F', 'R', 'aplkc', 'd1', '1b', control=('F-P-aplkc-d1',)),
    _arm('F', 'E', 'aplbouton', 'x4', '1b'),
    _arm('F', 'E', 'aplclaw', 'x4', '1b'),
    _arm('F', 'E', 'aplkc', 'x4', '1b'),
    _arm('F', 'E', 'boutonapl', 'x4', '1b'),
    _arm('F', 'E', 'kcapl', 'x4', '1b'),
    _arm('K', 'E', 'aplkc', 'x4', '1b', 'replacement'),
    _arm('F', 'Cv', 'aplkc', 'd1', '1b', control=('F-P-aplkc-d1',)),
    _arm('F', 'Cv', 'boutonapl', 'd1', '1b'),
    _arm('F', 'Cv', 'kcapl', 'd1', '1b'),
    _arm('F', 'D_megamat', 'aplbouton', 'x2', '1b', name='F-D-aplbouton-x2',
         control=('F-X8a-aplbouton-x2', 'F-X8b-aplbouton-x2')),
    _arm('F', 'D_megamat', 'aplkc', 'x2', '1b', name='F-D-aplkc-x2', control=('F-X8a-aplkc-x2',)),
    _arm('F', 'X8_2', 'aplbouton', 'x2', '1b', 'control', name='F-X8b-aplbouton-x2'),
    _arm('F', 'X8_1', 'aplkc', 'x2', '1b', 'control', name='F-X8a-aplkc-x2'),
    _arm('F', 'C', 'aplbouton', 'd2', '1b'),
    _arm('F', 'C', 'aplkc', 'd2', '1b'),
    _arm('F', 'C', 'boutonapl', 'd2', '1b'),
    _arm('F', 'C', 'kcapl', 'd2', '1b'),
    _arm('F', 'C', 'boutonapl', 'd1', '1b', sign=-1),
    _arm('F', 'C', 'kcapl', 'd1', '1b', sign=-1),
    _arm('F', 'C', 'aplclaw', 'd1', '1b'),
    ArmSpec('K-BC-aplkc', 'K', (Part('B', 'aplkc', 'raw'), Part('C', 'aplkc', 'd1')), '1b', 'replacement',
            description='K0 with B and with C at APL->KC at dose 1, the two factors multiplied'),
    _arm('F', 'P', 'aplkc', 'd1', '1b', 'control'),
    # amendment a1 (2026-12-14 15:47, AMENDMENTS): the controls of the free co-response mover and of E's dose at APL->KC
    _arm('F', 'P', 'aplkc', 'd2', 'a1', 'control'),
    _arm('F', 'X8_1', 'aplkc', 'x4', 'a1', 'control', name='F-X8a-aplkc-x4'),
]
ARMS: Dict[str, ArmSpec] = {a.name: a for a in _ARMS}
WAVES: Dict[str, Tuple[str, ...]] = {w: tuple(a.name for a in _ARMS if a.wave == w) for w in ('1', '1b', 'a1')}
# controls added by an amendment to arms already read (their ArmSpec stays as read, so that their runs stay the lock's)
AMENDMENT_CONTROLS: Dict[str, Tuple[str, ...]] = {
    'F-C-aplkc-d2': ('F-P-aplkc-d2',),
    'F-E-aplkc-x4': ('F-X8a-aplkc-x4',),
}
# amendments to the lock after its first reads (each a dict: id, when, by whom, what, why, what it gates), in order
AMENDMENTS: Tuple[dict, ...] = (
    dict(id='a1_controls_at_aplkc', when='2026-12-14 15:47',
         by="atlas's Opus code subagent (claude-opus-5-5), at the brief of atlas's queue session (15:46)",
         what=("Two control arms, wave 'a1' (8 reads on T): F-P-aplkc-d2, P (C permuted) at APL->KC at dose 2, the "
               "same rule as F-C-aplkc-d2 on P's file; and F-X8a-aplkc-x4, X8_1 at APL->KC at x4, the control of "
               "F-E-aplkc-x4. They are those arms' controls in the score (AMENDMENT_CONTROLS; the arms' own specs stay "
               "as read). The score's site verdict reads every dose's best moving arm, not only the best over all "
               "doses, and says 'waits on a control' where a free mover has no control read."),
         why=("Tom's request for quick iteration: F-C-aplkc-d2 is the screen's only free move of the co-response (its "
              "error 5.30 to 4.14 on T's four wirings by both readings, megamat stage error +0.010, no stage worse), "
              "and the lock had P at APL->KC at dose 1 only (statement 7 of the runner's report), so its 'specific' "
              "was empty and the site's verdict passed over dose 2."),
         gates=("'specific' of F-C-aplkc-d2 and F-E-aplkc-x4, and the site verdict at APL->KC; no other class, arm or "
                "read changes")),
    dict(id='a2_eight_at_validation2', when='2026-12-14 23:04',
         by="atlas's Opus code subagent (claude-opus-5-5), at the brief of atlas's queue session (23:00)",
         what=("Step 3's one ungated item, the eight (E) at validation2, their clean panel (the Second addendum, design "
               "item 8), as the gate reading of 22:58 rules it: no new arm; reads of two arms already read on megamat, "
               "F-E-aplkc-x2 and F-E-aplbouton-x2, on other panels (PANEL_READS['a2']): the APL16 input on T first (8 "
               "reads: the four bands and the APL-effect statistics), then validation2 on T (8 reads); X8a at the same "
               "site and dose (F-X8a-aplkc-x2, F-X8a-aplbouton-x2) at validation2 on T (4 reads an arm) listed only for "
               "an arm whose validation2 error falls by more than half its bar (A2_LIST_BAR). The family's base runs "
               "are its saved ones (E161's start_point: validation2 E136's family reads, APL16 E90's part B), each "
               "read through E184's panel path (`hold_and_run_panel`) and its identity on P3 (every score 0) of record "
               "before the reads. Scored by `part_score_a2` into score_a2*.{json,csv}, beside the screen's score."),
         why=("The gate reading of waves 1c, 2 and 3 (experiment_priorities.md, E183's Status, atlas 2026-12-14 22:58, "
              "planned by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 22:40): no arm survives "
              "for step 2 or step 3, and step 3's one ungated item runs, the eight at validation2."),
         gates=("the classes 'the eight move validation2' and 'specific' (against X8a) of F-E-aplkc-x2 and "
                "F-E-aplbouton-x2 at validation2; step 1's classes and verdicts, and every read made, do not change"),
         source=("experiment_priorities.md, E183's Status, the bullet 'atlas 2026-12-14 22:58: the gates of waves 1c, 2 "
                 "and 3' (planned by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 22:40); its "
                 "items on step 3, as written"),
         spec=(
               ('**Step 3, the panels, does not run for a surviving arm.** Its one ungated item runs: the eight at '
                'validation2 (the Second addendum, design item 8).'),
               ("**The eight's arms:** E at APL\u2192KC \xd72 (megamat +0.006) and E at APL\u2192bouton \xd72 "
                '(megamat +0.046; the co-response\'s error 5.30 to 4.82). "Best" is read as the two with a control '
                "on record at their site and dose. The gate's quantity does not order the eight's arms: the three "
                'lowest are within 0.003.'),
               ("**The eight's reads:** the APL16 input on T first (8 reads: the four bands and the APL-effect "
                'statistics; a flag is posted as "Realism flag:" and the arm is still read), then validation2 on T '
                '(8 reads). X8a at the same site and dose at validation2 on T (4 reads an arm) is read only for an '
                'arm whose validation2 error falls by more than half its bar.'),
               ('**The eight\'s classes:** "the eight move validation2" when validation2\'s KC-soma error (strength '
                "by odor, E136's panel score) on T is under the family's on the same wirings by more than its bar, "
                '0.038, and twice its standard error. "Specific" when it is under X8a\'s by more than the bar. The '
                "co-response at validation2's baseline somata is read beside."),
               ("**What it opens:** nothing by itself. Megamat's stage error chooses, and no arm of the eight "
                "lowers it. A move that is specific goes to Tom with megamat's null beside it. Otherwise the eight "
                'are closed on their clean panel too. The screen completes when these reads are scored.'),
               ('Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data within 1 log10 '
                "unit of the flies' concentrations."),
         )),
)
GATED_WAVES: Tuple[str, ...] = ('1c', '2', '3')

# amendment a2: the eight at validation2 and on the APL16 input, reads of arms already locked on panels other than
# megamat (no new arm); the order is the gate's: the APL16 input first, then validation2, then X8a where listed
A2 = 'a2'
A2_ARMS: Tuple[str, ...] = ('F-E-aplkc-x2', 'F-E-aplbouton-x2')
A2_PANELS: Tuple[str, ...] = ('apl16', 'validation2')
A2_X8A: Dict[str, str] = {'F-E-aplkc-x2': 'F-X8a-aplkc-x2', 'F-E-aplbouton-x2': 'F-X8a-aplbouton-x2'}
A2_SCORED_PANEL = 'validation2'
# validation2's KC-soma error (strength by odor, E136's panel score): its bar is E136's spread of the family over its
# eight wirings (0.0383, results/E136_stage_population_fit/measure_strength/classes.json), as the gate quotes it
A2_BAR = 0.038
A2_LIST_BAR = 0.019
A2_CO_READING = 'validation2/k'
# the panels a read may be on: megamat (every wave), and amendment a2's, for its arms and their X8a
PANELS: Tuple[str, ...] = (PANEL,) + A2_PANELS
A2_PANEL_ARMS: Tuple[str, ...] = A2_ARMS + tuple(A2_X8A.values())

# the panels that hold an odor a profile was chosen on (the Second addendum's table A), where step 0's profiles.json
# gives none (the lock takes profiles.json's 'clean' where it gives one)
CLEAN: Dict[str, Dict[str, str]] = {
    'E': dict(megamat='not clean (holds all six ester odors)', validation2='clean', apl16='where chosen'),
    'C': dict(megamat='where chosen', validation2='clean', apl16='not clean (12 shared odors)'),
    'Cv': dict(megamat='clean', validation2='where chosen', apl16='not clean (shares 4 odors)'),
    'D_megamat': dict(megamat='clean', validation2="not clean (chosen on validation2's other odors)",
                      apl16='not clean (chosen on its four validation2 odors)'),
    'X8_1': dict(megamat='control', validation2='control', apl16='control'),
    'X8_2': dict(megamat='control', validation2='control', apl16='control'),
    'P': dict(megamat='control', validation2='control', apl16='control'),
    'R': dict(megamat="where chosen (megamat's fit half of the flies)", validation2='clean', apl16='not clean'),
    'B': dict(megamat='not clean (b holds 12 megamat odors)', validation2='not clean (b holds 4 validation2 odors)',
              apl16='where chosen'),
}

# the bars (E139's and the entry's)
BAR_STAGE = 0.020
STAGE_BARS: Dict[str, float] = {'pn_dendrite': 0.045, 'pn_bouton': 0.015, 'kc_claw': 0.017, 'kc_soma': 0.057}
CO_SPREAD = 0.64
CO_SPREAD_MATCHED = 0.74
CO_ON = 3          # of T's four wirings
SE_TIMES = 2.0
FITTED_MODEL = 0.934
CO_READING = 'megamat/kc_soma'

# amendment a2's reads and classes, as the lock fixes them (its entry 'panel_reads')
A2_CLASSES: Dict[str, str] = {
    'moves_validation2': ("the eight move validation2: validation2's KC-soma error (strength by odor, E136's panel "
                          "score) on T, the mean over T's wirings, under the family's on the same wirings by more than "
                          "its bar, 0.038, and twice its standard error (the SD of the per-wiring changes over "
                          "sqrt(4), as 'moves_strength')"),
    'specific': "the arm's validation2 error on T under X8a's at the same site and dose by more than the bar, 0.038",
    'listed': ("X8a at the same site and dose is read at validation2 on T only for an arm whose validation2 error "
               "falls (the mean change from the family's on the same wirings) by more than half the bar, 0.019"),
    'coresponse_beside': ("the co-response at validation2's baseline somata (E160's reading 'validation2/k', E161's "
                          "coresponse: of record and at matched response rates) is read beside and gates nothing"),
    'apl16': ("the APL16 input's reads: the four realism bands (E136's apl16_realism; a flag is posted as 'Realism "
              "flag:' and the arm is still read) and the APL-effect statistics (E67's full_row), beside the "
              "family's; and E136's population error at the APL16 panel, gating nothing"),
    'opens': ("nothing by itself: megamat's stage error chooses, and no arm of the eight lowers it. A move that is "
              "specific goes to Tom with megamat's null beside it; otherwise the eight are closed on their clean "
              "panel too. The screen completes when these reads are scored."),
}
PANEL_READS: Dict[str, dict] = {
    A2: dict(arms=list(A2_ARMS), panels=list(A2_PANELS), wirings='T', x8a=dict(A2_X8A), x8a_panel=A2_SCORED_PANEL,
             bar=A2_BAR, list_bar=A2_LIST_BAR, se_times=SE_TIMES, co_reading=A2_CO_READING,
             path="E184's hold_and_run_panel (E183's base_weights and arm_weights; the hold at the start run's counts)",
             family="E161's start_point: validation2 E136's family reads, the APL16 input E90's part B",
             identity="every score 0 on P3 through the panel path, 0 differing counts and responses against the "
                      "family's saved run, both holds at factor 1 (identity_<panel>_P3.json); the panel's reads wait "
                      "on it",
             classes=A2_CLASSES),
}

CLASSES: Dict[str, str] = {
    'moves_strength': ("megamat's stage error on T against the held-out half under the base's by more than 0.020 and "
                       "twice its standard error (the SD of the per-wiring changes over sqrt(4))"),
    'moves_coresponse': ("the co-response's error at megamat's somata (E160's one-fly units) falls by more than 0.64 "
                         "(0.74 at matched response rates) on three of T's four wirings, by both readings"),
    'costs': ("megamat's stage error worse than the base's beyond 0.020, or any megamat stage beyond its bar "
              "(pn_dendrite 0.045, pn_bouton 0.015, kc_claw 0.017, kc_soma 0.057)"),
    'specific': ("beyond the control's change at the same site and dose by more than the bar (strength: 0.020 on the "
                 "stage error, below every control read) or the spread (the co-response: its error below the "
                 "control's by more than 0.64 on three of four wirings, record reading); the control is P for C, Cv "
                 "and R, X8 for E and D"),
    'stands_in': ("K0 with B (and K0 with the eight at APL->KC) within 0.020 of the family on megamat's stage error "
                  "and within 0.64 of it on the co-response's error on three of four wirings"),
    'adds_to_the_fitted_model': "under 0.934 by more than 0.020 and twice the standard error (step 2; not read here)",
}
SCREEN_RULE = ("A site closes when no arm of it moves strength or the co-response, or when its best arm is not "
               "specific. A site that moves one only at a cost stays open for the constrained fit alone. A context "
               "closes for a site when the arm's change there does not differ from its change at the family beyond "
               "the bar. A set's move counts as a site's move only where the set is specific and the panel is clean "
               "for it, or where C or R moves as well.")
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c), (d); the others beside',
    'z': 'The identity fails (1 in 20). It stops.',
    'a': 'A site moves strength at no cost and is specific (1 in 4). E184 fits it.',
    'b': "A site moves the co-response at no cost (1 in 4). E184's constrained twin runs at it.",
    'c': 'Sites move something only at a cost (1 in 5). The note names what pays.',
    'd': ("Every site closes at fixed values (3 in 10). The confirming fit (E184) runs its null-confirming round at one "
          "site. Static gains are closed only if that round agrees."),
    'e': 'The eight move megamat and are specific (1 in 5). Read as a half-test until validation2 agrees.',
    'f': 'Cv moves megamat, or C validation2 (1 in 6).',
    'g': 'The eight stand in for the breadth weighting on megamat (1 in 5).',
    'r': 'The rebuilt weighting stands in (2 in 5).',
    's': "Megamat's weighting does not find validation2's co-responders (AUC under 0.6; 3 in 5; step 0).",
}
# where the entry is silent and this code chose (statements, not open points: no ruling round before wave 1)
STATEMENTS: Tuple[str, ...] = (
    "Doses 'd1'/'d2': one multiplier on the scores per arm and wiring, chosen so that the factor's 90th over 10th "
    "percentile (numpy's 'inverted_cdf' method: each percentile one unit's own value) is 4 or 16 over the site's units: KCs for the KC forms (each KC once), "
    "claws for APL->claw, boutons for the bouton sites. The rule is fixed here and the profiles by their sha256; each "
    "read records its multipliers (its row's 'multipliers', its run's factor_record). A profile whose 10th and 90th "
    "percentiles coincide at a site cannot be dosed: that read is refused and logged, and the lane goes on.",
    "Sets at 'x2'/'x4' (E, D, X8): each member glomerulus scores ln(dose), the factor exp of that per claw or bouton, "
    "or dose to the power of a KC's claws from the set at the KC forms; then divided by its mean, as every factor.",
    "B is applied as written ('raw': a KC's factor exp(sum of B's scores over its claws), divided by the mean over "
    "claws) on K0's wnorm in the wAPLKC cell.",
    "K0 with B and C (K-BC-aplkc): both at APL->KC, B as written and C at dose 1, the two factors multiplied and the "
    "product divided by its mean.",
    "C reversed ('Cr'): the scores times -1 at dose 1 (the same multiplier as C's, since the percentile spread is "
    "symmetric).",
    "Every profile, the sets included (E, D_megamat, X8_1 and X8_2: X8 within 5 % of E's summed claws on the "
    "hemibrain), is step 0's file (analyses/E183_step0.py), its rule in profiles.json, whose sha256 the lock records. "
    "The arms name X8_1 'X8a' and X8_2 'X8b'.",
    "'Specific' for X8's two draws at APL->bouton: beyond both draws. The arms at x4 and the R/Cv arms at sites "
    "with no control read carry 'no control read'. Before every control is read, 'specific' is read against the "
    "controls read so far, named in the score's controls_read; a site's verdict is 'so far' while any of its arms "
    "is unscored.",
    "Wave 1b's 'Cv at the three other sites' are APL->KC, bouton->APL and KC->APL; 'one X8 draw at APL->KC' is X8a; "
    "the controls at APL->KC are P and X8a, read in wave 1b, so wave 1's C and E at APL->KC wait on 1b for 'specific'.",
    "The identity (part I) is read on P3 for the family (the entry) and for K0 beside; a K arm's reads wait on K0's.",
    "Megamat's stage error and each stage's, as the classes read them: the mean over T's four wirings of the "
    "per-wiring values against the held-out half (E136's 'mean' row; the family's 1.049, the entry's number); the "
    "error of the wirings' mean views (E136's 'common', the family's 1.033) is reported beside.",
    "The co-response is recorded at read time on the run in memory (E161's coresponse, record and matched) and read "
    "again by the score from the saved runs.",
)
OPEN_POINTS: Tuple[str, ...] = ()


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E183_glomerulus_apl_screen/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def profiles_dir() -> Path:
    """results/E183_glomerulus_apl_screen/profiles/ (created)."""
    d = out_dir() / 'profiles'
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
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
    return json.loads(path.read_text()) if path.exists() else {}


def _put_parquet(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp)
    os.replace(tmp, path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


def _sha(x) -> str:
    a = np.ascontiguousarray(np.asarray(x, dtype=float), dtype='<f8')
    return hashlib.sha256(a.tobytes()).hexdigest()


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def rss_gb() -> float:
    """This process's resident memory now (GB, /proc/self/status's VmRSS)."""
    try:
        for line in Path('/proc/self/status').read_text().splitlines():
            if line.startswith('VmRSS:'):
                return float(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float('nan')


def _peak_rss_gb() -> float:
    import resource
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2)


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def _e171():
    from experiments import E171_oracle_coresponders_stages as E171
    return E171


def _family_module():
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


# ---------------------------------------------------------------------------
# names

def read_tag(arm: str, wiring: str, panel: str = PANEL) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'F-C-aplbouton-d1_megamat_P3'; a panel other than megamat only for amendment
    a2's arms (A2_PANEL_ARMS), e.g. 'F-E-aplkc-x2_validation2_P3'."""
    if arm not in ARMS or panel not in PANELS or (panel != PANEL and arm not in A2_PANEL_ARMS):
        raise ValueError(f'{arm=} {panel=}')
    return f'{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str]:
    """(arm, panel, wiring) of a read tag."""
    arm, panel, wiring = str(tag).rsplit('_', 2)
    read_tag(arm, wiring, panel)
    return arm, panel, wiring


def wave_arms(wave: str) -> Tuple[str, ...]:
    """A wave's arms in its order; NotImplementedError for a gated wave (1c, 2, 3) until its arms are locked."""
    if wave in GATED_WAVES:
        raise NotImplementedError(f"wave {wave} is gated on wave 1's score: its arms go into the lock (rewritten "
                                  f"before any of its reads) once the score names them")
    if wave not in WAVES:
        raise ValueError(f'{wave=}')
    return WAVES[wave]


def planned_reads(wave: str, arms: Optional[Sequence[str]] = None,
                  wirings: Optional[Sequence[str]] = None) -> List[Tuple[str, str]]:
    """(arm, wiring) of a wave's reads in a forward lane's order: per arm in the wave's order, per wiring of T (E136's
    T_WIRINGS), so that the first arms finish first; `arms` a subset (in the wave's order)."""
    order = wave_arms(wave)
    if arms is not None:
        bad = [a for a in arms if a not in order]
        if bad:
            raise ValueError(f'arms not in wave {wave}: {bad}')
        order = tuple(a for a in order if a in set(arms))
    if wirings is None:
        from experiments import E136_stage_population_fit as F
        wirings = F.T_WIRINGS
    return [(a, w) for a in order for w in wirings]


# ---------------------------------------------------------------------------
# profiles

def load_profile(name: str, site: Optional[str] = None, root: Optional[Path] = None) -> pd.Series:
    """A profile's scores by glomerulus (profiles/<name>.csv; with a 'site' column, the rows of `site` and of every
    site ('any' or empty)). FileNotFoundError if not written."""
    p = (Path(root) if root is not None else profiles_dir()) / f'{name}.csv'
    df = pd.read_csv(p)
    missing = [c for c in PROFILE_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f'{p.name}: no column {missing}')
    if 'site' in df.columns:
        s = df['site'].fillna('any').astype(str).str.strip()
        bad = sorted(set(s) - set(SITES) - {'any', ''})
        if bad:
            raise ValueError(f'{p.name}: unknown sites {bad}')
        if site is not None:
            df = df[s.isin([site, 'any', ''])]
    g = df['glomerulus'].astype(str).str.strip()
    if g.duplicated().any():
        raise ValueError(f'{p.name}: a glomerulus twice for site {site}: {sorted(g[g.duplicated()])}')
    sc = df['score'].to_numpy(dtype=float)
    if not np.isfinite(sc).all():
        raise ValueError(f'{p.name}: a score is not finite')
    return pd.Series(sc, index=pd.Index(g.to_numpy(), name='glomerulus'), name=name)


def write_profile(name: str, scores: Mapping[str, float], root: Optional[Path] = None, note: str = '') -> Path:
    """profiles/<name>.csv (glomerulus, score), sorted by glomerulus; refuses to change an existing file's scores."""
    if not NAME_RE.match(name.replace('_', '-')):
        raise ValueError(f'{name=}')
    root = Path(root) if root is not None else profiles_dir()
    df = pd.DataFrame({'glomerulus': list(scores), 'score': [float(v) for v in scores.values()]})
    df = df.sort_values('glomerulus').reset_index(drop=True)
    p = root / f'{name}.csv'
    if p.exists():
        old = load_profile(name, root=root)
        if not old.sort_index().equals(pd.Series(df.score.to_numpy(), index=pd.Index(df.glomerulus, name='glomerulus'),
                                                 name=name).sort_index()):
            raise RuntimeError(f'{p}: written before with other scores; remove it by hand if that is meant')
        return p
    root.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    if note:
        (root / f'{name}.md').write_text(note.rstrip() + '\n')
    return p


# ---------------------------------------------------------------------------
# the factors (pure; the tests plant wirings and weights)

def _scores_dict(scores) -> Dict[str, float]:
    if isinstance(scores, pd.Series):
        scores = scores.to_dict()
    return {str(k): float(v) for k, v in scores.items()}


def log_units(site: str, scores, W: pd.DataFrame, w: pd.Series) -> np.ndarray:
    """The log factor per unit of a site (SITES' unit: per KC for the KC forms, per claw, per bouton) before the mean
    normalization, in the order of `w`'s units (KCs in their first appearance)."""
    from experiments import E75_glomerulus_apl_profile as E75
    s = _scores_dict(scores)
    form = SITES[site][1]
    if form == 'bouton':
        g = w.index.get_level_values('glomerulus')
        return np.array([s.get(str(x), 0.0) for x in g], dtype=float)
    cg = E75.claw_glomeruli(W).reindex(w.index)
    if cg.isna().any():
        raise ValueError('claws of the weights missing from W')
    per_claw = np.array([s.get(str(x), 0.0) for x in cg.to_numpy()], dtype=float)
    if form == 'claw':
        return per_claw
    kc = w.index.get_level_values(H.KC_ID_LEVEL)
    return pd.Series(per_claw, index=kc).groupby(level=0, sort=False).sum().to_numpy(dtype=float)


class DoseError(ValueError):
    """A profile that cannot be dosed at a site (its 10th and 90th percentiles coincide)."""


def dose_scale(site: str, scores, W: pd.DataFrame, w: pd.Series, ratio: float) -> Tuple[float, dict]:
    """The multiplier on `scores` that makes the site's factor's 90th over 10th percentile `ratio` over its units;
    (multiplier, record). ValueError where the two percentiles coincide."""
    x = log_units(site, scores, W, w)
    q10, q90 = np.quantile(x, QUANTILES, method=QUANTILE_METHOD)
    spread = float(q90 - q10)
    if not spread > 0:
        raise DoseError(f'{site}: the profile\'s 10th and 90th percentiles coincide ({q10}); it cannot be dosed')
    a = float(np.log(ratio) / spread)
    return a, dict(q10=float(q10), q90=float(q90), units=int(len(x)), ratio=float(ratio), multiplier=a)


def part_scores(part: Part, scores, W: pd.DataFrame, w: pd.Series) -> Tuple[Dict[str, float], dict]:
    """A part's scores as applied (the dose and the sign), with a record."""
    s = _scores_dict(scores)
    d = DOSES[part.dose]
    if d['kind'] == 'ratio':
        a, rec = dose_scale(part.site, s, W, w, d['value'])
    elif d['kind'] == 'set':
        vals = set(np.round(list(s.values()), 12)) - {0.0}
        if vals - {1.0}:
            raise ValueError(f"{part.profile}: a set's scores are 0 or 1 (got {sorted(vals)[:5]})")
        a, rec = float(np.log(d['value'])), dict(multiplier=float(np.log(d['value'])), dose=d['value'])
    else:
        a, rec = 1.0, dict(multiplier=1.0)
    a *= int(part.sign)
    rec.update(sign=int(part.sign), applied_multiplier=a)
    return {g: a * v for g, v in s.items()}, rec


def site_factor(site: str, scores, W: pd.DataFrame, w: pd.Series) -> pd.Series:
    """The factor a profile puts on one site's unscaled weights `w` (indexed as the cell: claws with a kc_id level for
    the KC and claw forms, boutons with a glomerulus level for the bouton forms), divided by its mean (E75's
    `profile_factors`); exactly 1 where every score is 0."""
    from experiments import E75_glomerulus_apl_profile as E75
    s = _scores_dict(scores)
    form = SITES[site][1]
    if form == 'bouton':
        return E75.profile_factors('bouton', s, W, None, w)
    return E75.profile_factors(form, s, W, w, None)


def arm_weights(spec: ArmSpec, base_w: Mapping[str, pd.Series], W: pd.DataFrame,
                profiles: Mapping[str, pd.Series]) -> Tuple[Dict[str, pd.Series], dict]:
    """The four unscaled weights of an arm: the base's (`base_w`, by cell name) times each part's factor on its site's
    cell (several parts on one cell multiplied, the product divided by its mean); (weights by cell, a record per
    part)."""
    out = {c: base_w[c] for c in CELLS}
    facs: Dict[str, List[pd.Series]] = {}
    rec = []
    for part in spec.parts:
        cell = SITES[part.site][0]
        sc, r = part_scores(part, profiles[part.profile], W, base_w[cell])
        f = site_factor(part.site, sc, W, base_w[cell])
        facs.setdefault(cell, []).append(f)
        x = f.to_numpy(dtype=float)
        rec.append(dict(asdict(part), **r, factor_min=float(x.min()), factor_max=float(x.max()),
                        factor_q10=float(np.quantile(x, QUANTILES[0], method=QUANTILE_METHOD)),
                        factor_q90=float(np.quantile(x, QUANTILES[1], method=QUANTILE_METHOD))))
    for cell, fs in facs.items():
        f = fs[0]
        if len(fs) > 1:
            prod = np.prod([g.to_numpy(dtype=float) for g in fs], axis=0)
            f = pd.Series(prod / prod.mean(), index=fs[0].index)
        out[cell] = base_w[cell] * f.to_numpy(dtype=float)
    return out, dict(parts=rec, cells=sorted(facs))


def zero_weights(base_w: Mapping[str, pd.Series], W: pd.DataFrame) -> Dict[str, pd.Series]:
    """Part I's weights: every site's factor at every score 0 (exactly 1), applied to the base's weights."""
    out = {c: base_w[c] for c in CELLS}
    for site, (cell, _, _) in SITES.items():
        out[cell] = out[cell] * site_factor(site, {}, W, base_w[cell]).to_numpy(dtype=float)
    return out


# ---------------------------------------------------------------------------
# the model of a read (E171's path, with the four cells)

def base_weights(base: str, wiring: str) -> Tuple[Dict[str, pd.Series], pd.DataFrame]:
    """A base's four unscaled weights on a wiring (E83's wnorm; APL->KC with E161's `weighted` at the base's breadth
    exponent, K0's at 0 the wnorm values) and the wiring's claw x bouton matrix."""
    from experiments import E83_cross_wiring_fit as E83
    E161 = _e161()
    Pp = E83.wiring_parts(wiring)
    wn = Pp['wnorm']
    w = {c: wn[WNORM_KEY[c]] for c in CELLS}
    w['wAPLKC_unscaled'] = E161.weighted(wn['wAPLKC'], Pp['breadth'], _e171().BASES[base].apl_exp)
    return w, Pp['W']


def build_with(base: str, wiring: str, params: Mapping[str, float], weights: Mapping[str, pd.Series]):
    """A base's model on a wiring with megamat's input at `params` (E134's `build_family`), its four unscaled APL weight
    arrays then set in place. The Built's info records each array's sha256 and whether the build's own was the base's
    (before it was set)."""
    from experiments import E134_population_baseline as B
    E171 = _e171()
    built = B.build_family(wiring, PANEL, dict(params), extra_kws=E171.base_kws(base, wiring, PANEL))
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    shas, before = {}, {}
    for name in CELLS:
        w = weights[name]
        c = cells[name].cell_contents
        if c.size != len(w):
            raise RuntimeError(f'{name}: {c.size} weights in the simulator, {len(w)} given')
        before[name] = _sha(c.ravel())
        c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
        shas[name] = _sha(w.to_numpy())
    built.info.update(base=base, e183_weights_sha256=shas, e183_built_weights_sha256=before)
    return built


def hold_and_run(base: str, wiring: str, weights: Mapping[str, pd.Series], label: str) -> dict:
    """A base's model with `weights` from its start (E171's `start_of`), both rates held at the start run's own response
    counts (E161's `family_counts` and `hold_arm`), both conditions run with every stage saved (E134's `run_stages`,
    which must give the hold's outputs exactly). Returns dict(out, hold, params, params_off, targets, read_targets,
    built, start_run, start_params, thresholds, seconds, peak_rss_gb)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E171 = _e161(), _e171()
    t0 = time.time()
    with _family_module() as F:
        lock = R.require_lock()
        p0, start = E171.start_of(base, wiring, PANEL)
        orn = B.panel_input(PANEL)
        read_targets = F.read_targets(wiring, PANEL, orn.shape[1], lock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built = build_with(base, wiring, p0, weights)
    hold = E161.hold_arm(built, p0, targets[:2], size, label=label)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(PANEL, 'held', wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    _, rv, _ = built.vars()
    thr = np.asarray(rv.kc.thr, dtype=float).ravel()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=thr, seconds=round(time.time() - t0, 1),
                peak_rss_gb=_peak_rss_gb())


def load_profiles(names: Sequence[str], lock: Optional[Mapping] = None) -> Dict[str, pd.Series]:
    """The profiles by name; with `lock`, each file's sha256 must be the lock's (RuntimeError otherwise)."""
    out = {}
    for n in names:
        p = profiles_dir() / f'{n}.csv'
        if lock is not None:
            rec = (lock.get('profiles') or {}).get(n) or {}
            if not rec.get('sha256'):
                raise RuntimeError(f'profile {n} is not in the lock (missing when it was written): write the lock again '
                                   f'once profiles/{n}.csv exists')
            if not p.exists() or _sha256_file(p) != rec['sha256']:
                raise RuntimeError(f'profiles/{n}.csv is not the lock\'s (sha256 {rec["sha256"][:8]}...)')
        out[n] = load_profile(n)
    return out


def run_read(arm: str, wiring: str, lock: Optional[Mapping] = None, label: str = 'E183', panel: str = PANEL) -> dict:
    """One read without claiming or saving: the arm's weights (`arm_weights` on `base_weights`, the profiles checked
    against `lock` when given) through `hold_and_run` (on another panel, amendment a2's, `hold_and_run_on`); adds
    'weights', 'base_weights', 'W' and 'factor_record'."""
    spec = ARMS[arm]
    tag = read_tag(arm, wiring, panel)
    bw, W = base_weights(spec.base, wiring)
    profs = load_profiles(sorted({p.profile for p in spec.parts}), lock)
    w, rec = arm_weights(spec, bw, W, profs)
    if panel == PANEL:
        rr = hold_and_run(spec.base, wiring, w, label=f'{label} {tag}')
    else:
        rr = hold_and_run_on(spec.base, wiring, panel, w, label=f'{label} {tag}')
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec)
    return rr


# ---------------------------------------------------------------------------
# part I, the identity

def identity_path(wiring: str = IDENTITY_WIRING, panel: str = PANEL) -> Path:
    """identity_<wiring>.json (part I, megamat), or identity_<panel>_<wiring>.json (amendment a2's panels)."""
    return out_dir() / (f'identity_{wiring}.json' if panel == PANEL else f'identity_{panel}_{wiring}.json')


def hold_and_run_on(base: str, wiring: str, panel: str, weights: Mapping[str, pd.Series], label: str) -> dict:
    """`hold_and_run` on megamat; on another panel E184's `hold_and_run_panel` (the same model and hold on the panel's
    input, from the base's saved run on it, E171's `start_of`)."""
    if panel == PANEL:
        return hold_and_run(base, wiring, weights, label)
    if panel not in PANELS:
        raise ValueError(f'{panel=}')
    from experiments import E184_glomerulus_apl_fit as E184
    return E184.hold_and_run_panel(base, wiring, panel, weights, label)


def identity_on(wiring: str = IDENTITY_WIRING, bases: Sequence[str] = IDENTITY_BASES, write: bool = True,
                panel: str = PANEL) -> dict:
    """Part I: each base through the new path with every score 0 at every site (`zero_weights`: the factors exactly 1)
    against its saved run on `panel` (megamat, or one of amendment a2's panels through `hold_and_run_on`) on `wiring`: 0
    differing spike counts and responses with APL on and off, both holds at factor 1; beside, the weights are the
    base's exactly. Written to `identity_path(wiring, panel)` with `write`, after each base, merged with the bases
    recorded there before (each base's record its own run's)."""
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    rec = dict(wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               hold_form=E161.HOLD_FORM, runs={}, errors={}, **_commits())
    if panel != PANEL:
        rec['panel'] = panel
    for b in bases:
        bw, W = base_weights(b, wiring)
        zw = zero_weights(bw, W)
        rec[f'{b}_weights_are_base'] = bool(all(np.array_equal(zw[c].to_numpy(), bw[c].to_numpy()) for c in CELLS))
        try:
            rr = hold_and_run_on(b, wiring, panel, zw, label=f'E183 identity {b}_{wiring}' if panel == PANEL
                                 else f'E183 identity {b}_{panel}_{wiring}')
        except (RuntimeError, ValueError, FileNotFoundError) as e:
            rec['errors'][b] = str(e)
            continue
        start, hold = rr['start_run'], rr['hold']
        info = rr['built'].info
        r = dict(start_run=start.tag, start_source=start.source, targets=[int(x) for x in rr['targets'][:2]],
                 thr_factor=float(hold['thr_factor']), apl_factor=float(hold['apl_factor']),
                 hold_n_sims=int(hold['n_sims']),
                 differ={f'{c}_{k}': E161._differ(rr['out'][c][k], start.conditions[c][k])
                         for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
                 params_equal_start=rr['params'] == rr['start_params'],
                 built_weights_were_base={c: info['e183_built_weights_sha256'][c] == info['e183_weights_sha256'][c]
                                          for c in CELLS} if 'e183_built_weights_sha256' in info else None,
                 seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
        r['exact'] = bool(r['thr_factor'] == 1.0 and r['apl_factor'] == 1.0
                          and all(v == 0 for v in r['differ'].values()))
        rec['runs'][b] = r
        if write:
            _merge_identity(wiring, rec, b, panel)
        print(f"E183 identity {panel} {wiring} {b}: exact {r['exact']}, differ {r['differ']}, hold "
              f"x{r['thr_factor']:.6g} / x{r['apl_factor']:.6g} in {r['hold_n_sims']} simulations, "
              f"{r['seconds']:.0f} s", flush=True)
        del rr
        gc.collect()
    rec['seconds'] = round(time.time() - t0, 1)
    rec['exact'] = {b: _base_exact(rec, b) for b in bases}
    if write:
        for b in bases:
            _merge_identity(wiring, rec, b, panel)
    return rec


def _base_exact(rec: Mapping, b: str) -> bool:
    return bool(b not in rec['errors'] and rec.get(f'{b}_weights_are_base') and b in rec['runs']
                and rec['runs'][b]['exact'])


def _merge_identity(wiring: str, rec: Mapping, b: str, panel: str = PANEL) -> None:
    """Base `b`'s part of `rec` into `identity_path(wiring, panel)` (the other bases' records kept)."""
    old = _read_json(identity_path(wiring, panel))
    out = dict(old or {}, wiring=wiring)
    for k in ('runs', 'errors', 'exact', 'records'):
        out[k] = dict(out.get(k) or {})
    out['runs'].pop(b, None)
    out['errors'].pop(b, None)
    if b in rec['runs']:
        out['runs'][b] = rec['runs'][b]
    if b in rec['errors']:
        out['errors'][b] = rec['errors'][b]
    out[f'{b}_weights_are_base'] = rec.get(f'{b}_weights_are_base')
    out['exact'][b] = _base_exact(rec, b)
    out['records'][b] = {k: v for k, v in rec.items() if k not in ('runs', 'errors', 'exact', 'records')
                         and not str(k).endswith('_weights_are_base')}
    _write_json(identity_path(wiring, panel), out)


def identity_state(base: str, panel: str = PANEL) -> str:
    """'exact', 'failed' or 'missing': part I for `base` (identity_P3.json; on another panel
    identity_<panel>_P3.json)."""
    rec = _read_json(identity_path(panel=panel))
    if not rec or base not in (rec.get('exact') or {}):
        return 'missing'
    return 'exact' if rec['exact'][base] is True else 'failed'


# ---------------------------------------------------------------------------
# the reads

def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def factors_tables(wiring: str, rr: Mapping) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """(per KC: kc_type, n_claws, the summed weights from and to APL, the arm's and the base's, the breadth and the
    threshold after the hold; per bouton: glomerulus, APL->bouton and bouton->APL, the arm's and the base's)."""
    from experiments import E83_cross_wiring_fit as E83
    E161 = _e161()
    meta = E161.kc_meta(wiring)
    w, bw = rr['weights'], rr['base_weights']
    kc_of = np.asarray(w['wAPLKC_unscaled'].index.get_level_values(H.KC_ID_LEVEL))
    g = pd.DataFrame({'wAPLKC_kc': w['wAPLKC_unscaled'].to_numpy(dtype=float),
                      'wAPLKC_kc_base': bw['wAPLKC_unscaled'].to_numpy(dtype=float)}).groupby(kc_of).sum()
    kc_of_k = np.asarray(w['wKCAPL_unscaled'].index.get_level_values(H.KC_ID_LEVEL))
    k = pd.DataFrame({'wKCAPL_kc': w['wKCAPL_unscaled'].to_numpy(dtype=float),
                      'wKCAPL_kc_base': bw['wKCAPL_unscaled'].to_numpy(dtype=float)}).groupby(kc_of_k).sum()
    tab = meta.join(g.reindex(meta.index)).join(k.reindex(meta.index))
    tab['breadth'] = E83.wiring_parts(wiring)['breadth'].reindex(meta.index).to_numpy()
    tab['threshold'] = rr['thresholds'] if len(rr['thresholds']) == len(tab) else np.nan
    bi = w['wAPLPN_unscaled'].index
    bt = pd.DataFrame({'glomerulus': np.asarray(bi.get_level_values('glomerulus')).astype(str),
                       'wAPLPN': w['wAPLPN_unscaled'].to_numpy(dtype=float),
                       'wAPLPN_base': bw['wAPLPN_unscaled'].to_numpy(dtype=float),
                       'wPNAPL': w['wPNAPL_unscaled'].to_numpy(dtype=float),
                       'wPNAPL_base': bw['wPNAPL_unscaled'].to_numpy(dtype=float)})
    return tab, bt


def read_coresponse(rr: Mapping, tag: str, wiring: str, panel: str = PANEL, reading: str = CO_READING) -> dict:
    """The co-response at megamat's somata (or `reading` on `panel`) of a read's run in memory (E136's `in_memory_run`,
    E161's `coresponse`: of record and at matched response rates); {'co_failed': why} if it cannot be read."""
    E161 = _e161()
    try:
        with _family_module() as F:
            run = F.in_memory_run(tag, rr['out'], rr['built'], dict(model='C2', wiring=wiring, panel=panel))
        c = E161.coresponse(run, reading, wiring)
        return {f'co_{k}': float(v) for k, v in c.items() if isinstance(v, (int, float, np.floating))}
    except Exception as e:   # recorded; the score reads it again from the saved run
        return dict(co_failed=f'{type(e).__name__}: {e}'[:300])


def save_read(arm: str, wiring: str, rr: Mapping, lane: str, lock: Mapping, panel: str = PANEL) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet and <tag>_boutons.parquet
    beside, its row in reads_<host>_<lane>.csv and its provenance in provenance_read_<host>_<lane>.json; a read on
    another panel (amendment a2's) records the amendment, and its co-response at validation2's baseline somata
    (A2_CO_READING) where the panel is validation2."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161 = _e161()
    tag = read_tag(arm, wiring, panel)
    spec = ARMS[arm]
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = factors_tables(wiring, rr)
    prof_sha = {n: lock['profiles'][n]['sha256'] for n in sorted({q.profile for q in spec.parts})}
    amend = {} if panel == PANEL else dict(amendment=A2)
    info = dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, base=spec.base, wave=spec.wave,
                **amend,
                spec=asdict(spec), params=p, params_off=poff, start_params=rr['start_params'],
                start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM, factor_record=rr['factor_record'],
                profiles_sha256=prof_sha,
                hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, time=_now(),
                **{k: v for k, v in built.info.items() if str(k).startswith('e183_')})
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        _put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
    row = dict(tag=tag, arm=arm, base=spec.base, wave=spec.wave, **amend, role=spec.role,
               sites='+'.join(q.site for q in spec.parts), profiles='+'.join(q.profile for q in spec.parts),
               doses='+'.join(q.dose for q in spec.parts), panel=panel, wiring=wiring, hold_form=E161.HOLD_FORM,
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        row.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    fr = rr['factor_record']['parts']
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               multipliers=json.dumps([r['applied_multiplier'] for r in fr]),
               factor_min=min(r['factor_min'] for r in fr), factor_max=max(r['factor_max'] for r in fr),
               wAPLKC_sum_ratio=float(tab.wAPLKC_kc.sum() / tab.wAPLKC_kc_base.sum()),
               wKCAPL_sum_ratio=float(tab.wKCAPL_kc.sum() / tab.wKCAPL_kc_base.sum()),
               **{f'{c}_sha256': rr['built'].info['e183_weights_sha256'][c] for c in CELLS},
               **(read_coresponse(rr, tag, wiring) if panel == PANEL else
                  read_coresponse(rr, tag, wiring, panel, A2_CO_READING) if panel == A2_SCORED_PANEL else {}),
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], profiles_sha256=json.dumps(prof_sha), **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', row)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return row


def read(arm: str, wiring: str, lane: str, lock: Mapping, reclaim: bool = False,
         done: Optional[set] = None, panel: str = PANEL) -> Optional[dict]:
    """One read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed elsewhere;
    released on failure): `run_read`, then `save_read`; on another panel than megamat under that panel's identity."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, wiring, panel)
    if done is not None and tag in done:
        return None
    st = identity_state(ARMS[arm].base, panel)
    if st != 'exact':
        raise RuntimeError(f'{tag}: the identity of base {ARMS[arm].base} on {IDENTITY_WIRING}'
                           f'{"" if panel == PANEL else f" ({panel})"} is {st}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E183 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        try:
            rr = run_read(arm, wiring, lock, panel=panel)
        except DoseError as e:
            B.release(tag, root=out_dir())
            print(f'E183 {tag}: refused, {e}', flush=True)
            return None
        row = save_read(arm, wiring, rr, lane, lock, panel)
        print(f"E183 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g} in "
              f"{row['hold_n_sims']} simulations, co-response error {row.get('co_error', float('nan')):.3f}",
              flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def part_read(lane: str, wave: str, arms: Optional[Sequence[str]] = None, wirings: Optional[Sequence[str]] = None,
              reverse: bool = False, reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB,
              log=print) -> int:
    """A lane of a wave's reads (`planned_reads`), reversed with `reverse`, skipping what is done or claimed elsewhere
    and the arms whose profiles the lock does not hold yet; under the committed lock (with the code's arms) and an exact
    part I. After a read, once the memory passes `max_rss_gb`, the process exits with EXIT_RESTART. Returns the number
    of reads made."""
    lock = require_lock()
    _same_arms(lock)
    jobs = planned_reads(wave, arms, wirings)
    held = {n for n, r in (lock.get('profiles') or {}).items() if r.get('sha256')}
    skip = sorted({a for a, _ in jobs if not {q.profile for q in ARMS[a].parts} <= held})
    if skip:
        log(f'E183 lane {lane}: the lock holds no profile yet for {skip}; their reads wait')
    states = {b: identity_state(b) for b in sorted({ARMS[a].base for a, _ in jobs})}
    if any(v == 'failed' for v in states.values()):
        raise RuntimeError(f'part I failed: {states} (outcome (z)); no read runs')
    waiting = sorted({a for a, _ in jobs if states[ARMS[a].base] != 'exact'})
    if waiting:
        log(f'E183 lane {lane}: part I of base(s) {sorted(b for b, v in states.items() if v != "exact")} is not '
            f'recorded yet; their arms wait: {waiting}')
    skip = sorted(set(skip) | set(waiting))
    n = 0
    for a, w in (jobs[::-1] if reverse else jobs):
        if a in skip:
            continue
        row = read(a, w, lane, lock, reclaim, set(reads_table().tag))
        if row is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E183 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E183 lane {lane} wave {wave}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every planned read of the waves and of amendment a2 (its X8a reads as a2_listing.json lists them) with its state
    (done, claimed, open)."""
    done = set(reads_table().tag)
    cdir = out_dir() / 'claims'
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rows = []
    for wave in WAVES:
        for i, (a, w) in enumerate(planned_reads(wave)):
            t = read_tag(a, w)
            rows.append(dict(wave=wave, index=i, tag=t,
                             state='done' if t in done else 'claimed' if t in claims else 'open'))
    for i, (a, p, w) in enumerate(a2_reads(_read_json(a2_listing_path()).get('arms') or {})):
        t = read_tag(a, w, p)
        rows.append(dict(wave=A2, index=i, tag=t, state='done' if t in done else 'claimed' if t in claims else 'open'))
    df = pd.DataFrame(rows)
    log(df.to_string(index=False))
    return df


# ---------------------------------------------------------------------------
# the lock

def _arms_json() -> dict:
    return json.loads(json.dumps({a: asdict(s) for a, s in ARMS.items()}, default=_json_default))


def _same_arms(lock: Mapping) -> None:
    """RuntimeError unless the lock's arms and waves are the code's."""
    if lock.get('arms') != _arms_json() or lock.get('waves') != {w: list(v) for w, v in WAVES.items()}:
        raise RuntimeError("the lock's arms or waves are not the code's")


def lock_contents(allow_missing: Sequence[str] = ()) -> dict:
    """The definitions the lock fixes: the bases, sites, doses and arms with their waves, the profiles with their files'
    sha256 (each of STEP0_PROFILES must be written, unless named in `allow_missing`) and step 0's profiles.json (its
    sha256, its rules and its clean panels, which must name the same files), the start runs, the hold, part I, the
    classes, the screen's rule, the outcomes, STATEMENTS and OPEN_POINTS, with E160's, E161's and E171's locks'
    sha256."""
    from experiments import E136_stage_population_fit as F
    from experiments import E160_coresponders as E160
    E161, E171 = _e161(), _e171()
    profiles, prec = {}, {}
    for n in STEP0_PROFILES:
        p = profiles_dir() / f'{n}.csv'
        if not p.exists():
            if n in allow_missing:
                prec[n] = dict(sha256=None, file=str(p.name), missing=True)
                continue
            raise FileNotFoundError(f'profiles/{n}.csv is not written (pass --allow-missing {n} to lock without it)')
        profiles[n] = load_profile(n)
        md = p.with_suffix('.md')
        prec[n] = dict(sha256=_sha256_file(p), file=p.name, n_glomeruli=int((profiles[n] != 0).sum()),
                       scores={str(k): float(v) for k, v in profiles[n].items()},
                       note=md.read_text().strip() if md.exists() else None)
    step0 = _read_json(profiles_dir() / PROFILES_RECORD)
    clean = {n: dict(CLEAN.get(n, {})) for n in STEP0_PROFILES}
    for n, r in (step0.get('profiles') or {}).items():
        c = r.get('clean')
        if isinstance(c, dict) and n in clean:
            clean[n].update({k: str(v) for k, v in c.items()})
        if n in prec and prec[n].get('sha256') and r.get('sha256') and r['sha256'] != prec[n]['sha256']:
            raise RuntimeError(f"profiles/{n}.csv is not the file profiles.json records")
        if n in prec:
            prec[n]['rule'] = r.get('text')
    starts = {}
    for b in sorted({s.base for s in ARMS.values()}):
        for w in F.T_WIRINGS:
            _, run = E171.start_of(b, w, PANEL)
            off, on = E161.family_counts(run)
            starts[f'{b}_{PANEL}_{w}'] = dict(tag=run.tag, source=run.source, counts_off=off, counts_on=on,
                                              files=run.files)
    return dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(H.shared_dir() / SPEC_NOTE)),
        wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)), panel=PANEL,
        bases={b: asdict(E171.BASES[b]) for b in ('F', 'K')}, sites={k: dict(cell=v[0], form=v[1], unit=v[2],
                                                                             words=SITE_WORDS[k])
                                                                     for k, v in SITES.items()},
        doses=DOSES, quantiles=list(QUANTILES), quantile_method=QUANTILE_METHOD, arms=_arms_json(), waves={w: list(v) for w, v in WAVES.items()},
        n_reads={w: len(planned_reads(w)) for w in WAVES}, gated_waves=list(GATED_WAVES),
        profiles=prec,
        profiles_record=dict(file=PROFILES_RECORD, sha256=_sha256_file(profiles_dir() / PROFILES_RECORD)
                             if (profiles_dir() / PROFILES_RECORD).exists() else None,
                             **{k: v for k, v in step0.items() if k not in ('profiles', 'claws_hemibrain')}),
        clean=clean, starts=starts,
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  targets="the start run's own two response counts (E161's family_counts)"),
        identity=dict(wiring=IDENTITY_WIRING, bases=list(IDENTITY_BASES), scores='every score 0 at every site'),
        bars=dict(stage=BAR_STAGE, stages=STAGE_BARS, co_spread=CO_SPREAD, co_spread_matched=CO_SPREAD_MATCHED,
                  co_on=CO_ON, se_times=SE_TIMES, fitted_model=FITTED_MODEL),
        classes=CLASSES, screen_rule=SCREEN_RULE, outcomes=OUTCOMES, statements=list(STATEMENTS),
        open_points=list(OPEN_POINTS), amendments=list(AMENDMENTS),
        amendment_controls={a: list(c) for a, c in AMENDMENT_CONTROLS.items()},
        panel_reads=panel_reads_contents(),
        locks=dict(e160=_sha256_file(E160.LOCK_COPY), e161=_sha256_file(E161.LOCK_PATH),
                   e171=_sha256_file(E171.LOCK_COPY)),
        time=_now(), host=_host(), **_commits())


def write_lock(allow_missing: Sequence[str] = ()) -> dict:
    """The definitions (`lock_contents`), written to experiments/E183_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Written again once reads exist (to add a profile that was missing),
    every entry of the lock before it but the profiles, the time and the commits must be the same, and no profile it
    held may change; an amendment's writing (`amended_only`) keeps every entry of the lock before it as it was
    (`amended_lock`)."""
    rec = lock_contents(allow_missing)
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        prev = _sha256_file(LOCK_COPY)
        keep = ('profiles', 'profiles_record', 'clean', 'time', 'host', 'spec_note', 'previous_lock_sha256')
        changed = sorted(k for k in set(old) | set(rec) if k not in keep and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), default=_json_default, sort_keys=True)
                         != json.dumps(rec.get(k), default=_json_default, sort_keys=True))
        lost = [n for n, r in (old.get('profiles') or {}).items()
                if r.get('sha256') and r['sha256'] != (rec['profiles'].get(n) or {}).get('sha256')]
        reads = reads_table()
        if len(reads) and changed and not lost and amended_only(old, rec):
            rec = amended_lock(old, rec, prev)
            changed = []
        elif len(reads) and (changed or lost):
            raise RuntimeError(f'reads exist and the new lock changes {changed} or the profiles {lost}')
        else:
            rec['previous_lock_sha256'] = prev
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


AMENDABLE: Tuple[str, ...] = ('arms', 'waves', 'n_reads', 'amendments', 'amendment_controls', 'panel_reads')
# an amendment's writing: when, where, the commits and the lock it was written over (amended_lock)
AMENDMENT_WRITINGS = 'amendment_writings'


def amended_lock(old: Mapping, new: Mapping, previous_sha256: str) -> dict:
    """An amendment's lock: every entry of the lock before it (`old`) as it was, in its order (the same JSON, so the
    same bytes), the amendable entries' additions from `new` after their old entries (AMENDABLE: new keys of a dict,
    new items of a list), and the writing appended to 'amendment_writings' (its time, host, the amendments it adds,
    the commits and the previous lock's sha256). The first amendment's writing also set 'amended', 'amended_host' and
    'amended_queue_commit' (amendment a1), and they are set where absent."""
    def js(x):
        return json.loads(json.dumps(x, default=_json_default))
    out = js(old)
    for k in AMENDABLE:
        o, n = out.get(k), js(new.get(k))
        if isinstance(n, dict):
            merged = dict(o or {})
            merged.update({x: v for x, v in n.items() if x not in merged})
            out[k] = merged
        elif isinstance(n, list):
            out[k] = list(o or []) + n[len(o or []):]
    ids = [a.get('id') for a in (out.get('amendments') or [])[len(old.get('amendments') or []):]]
    if 'amended' not in out:
        out.update(amended=_now(), amended_host=_host(), amended_queue_commit=new.get('queue_commit'))
    if 'previous_lock_sha256' not in out:
        out['previous_lock_sha256'] = previous_sha256
    w = dict(amendments=ids, time=_now(), host=_host(), previous_lock_sha256=previous_sha256,
             **{k: v for k, v in new.items() if str(k).endswith(('_commit', '_dirty'))})
    out[AMENDMENT_WRITINGS] = list(out.get(AMENDMENT_WRITINGS) or []) + [w]
    return out


def amended_only(old: Mapping, new: Mapping) -> bool:
    """Whether `new` differs from `old` only by amendments: arms, waves and read counts added (none changed or
    removed), amendments appended and amendment controls added, every other entry but the volatile ones the same."""
    def js(x):
        return json.loads(json.dumps(x, default=_json_default))
    volatile = ('profiles', 'profiles_record', 'clean', 'time', 'host', 'spec_note', 'previous_lock_sha256', 'amended',
                'amended_host', 'amended_queue_commit', AMENDMENT_WRITINGS)
    for k in set(old) | set(new):
        if k in volatile or k in AMENDABLE or k.endswith(('_commit', '_dirty')):
            continue
        if js(old.get(k)) != js(new.get(k)):
            return False
    for k in ('arms', 'waves', 'n_reads', 'amendment_controls', 'panel_reads'):
        o, n = js(old.get(k) or {}), js(new.get(k) or {})
        if any(key not in n or n[key] != v for key, v in o.items()):
            return False
    a, b = js(list(old.get('amendments') or [])), js(list(new.get('amendments') or []))
    return len(b) > len(a) and b[:len(a)] == a


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E183_lock.json committed with no uncommitted change, unless not `check_git`, and
    the same bytes as results/.../lock.json); PermissionError otherwise. Its sha256 in 'sha256'."""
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
# the score

def _sd(x) -> float:
    x = [float(v) for v in x if v is not None and np.isfinite(v)]
    return float(np.std(x, ddof=1)) if len(x) > 1 else float('nan')


def strength_classes(arm_vals: Mapping[str, Mapping[str, float]], base_vals: Mapping[str, Mapping[str, float]],
                     arm_common: Mapping[str, float], base_common: Mapping[str, float]) -> dict:
    """'moves_strength' and 'costs' of an arm against its base (pure): `*_vals` per wiring {'stage': ...}, `*_common`
    the stage error and each stage's that the classes read ({'stage', <stage>...}: in the score the mean over T's
    wirings of the per-wiring values, E136's 'mean' row, the family's 1.049 on T against the held-out half)."""
    ws = [w for w in arm_vals if w in base_vals]
    d = [float(arm_vals[w]['stage']) - float(base_vals[w]['stage']) for w in ws]
    se = _sd(d) / np.sqrt(len(d)) if len(d) > 1 else float('nan')
    dc = float(arm_common['stage']) - float(base_common['stage'])
    stage_d = {s: float(arm_common[s]) - float(base_common[s]) for s in STAGE_BARS if s in arm_common}
    worse = sorted(s for s, x in stage_d.items() if x > STAGE_BARS[s])
    moves = bool(dc < -BAR_STAGE and -dc > SE_TIMES * se)
    costs = bool(dc > BAR_STAGE or worse)
    return dict(d_stage=dc, se=float(se), d_wirings=dict(zip(ws, d)), d_stages=stage_d, stages_worse=worse,
                moves_strength=moves, costs=costs)


def co_classes(arm_co: Mapping[str, Mapping[str, float]], base_co: Mapping[str, Mapping[str, float]],
               on: int = CO_ON) -> dict:
    """'moves_coresponse' (pure): per wiring {'error', 'matched_error'}; the falls (base minus arm) per wiring."""
    ws = [w for w in arm_co if w in base_co]
    fr = {w: float(base_co[w]['error']) - float(arm_co[w]['error']) for w in ws}
    fm = {w: float(base_co[w]['matched_error']) - float(arm_co[w]['matched_error']) for w in ws}
    n_r = sum(x > CO_SPREAD for x in fr.values())
    n_m = sum(x > CO_SPREAD_MATCHED for x in fm.values())
    return dict(co_fall_record=fr, co_fall_matched=fm, n_record=int(n_r), n_matched=int(n_m),
                co_error=float(np.mean([arm_co[w]['error'] for w in ws])) if ws else float('nan'),
                co_error_base=float(np.mean([base_co[w]['error'] for w in ws])) if ws else float('nan'),
                moves_coresponse=bool(n_r >= on and n_m >= on))


def specific_of(arm: Mapping, controls: Sequence[Mapping], arm_co: Mapping[str, Mapping[str, float]],
                controls_co: Sequence[Mapping[str, Mapping[str, float]]], on: int = CO_ON) -> dict:
    """'specific' (pure) against every control read: strength, the arm's change in the stage error below each
    control's by more than the bar; the co-response, the arm's error below each control's by more than the spread on
    `on` wirings (record reading). None where no control is read."""
    if not controls:
        return dict(specific_strength=None, specific_coresponse=None, specific=None)
    s = all(float(arm['d_stage']) < float(c['d_stage']) - BAR_STAGE for c in controls)
    cs = []
    for cc in controls_co:
        ws = [w for w in arm_co if w in cc]
        cs.append(sum(float(cc[w]['error']) - float(arm_co[w]['error']) > CO_SPREAD for w in ws) >= on)
    c = bool(cs) and all(cs)
    return dict(specific_strength=bool(s), specific_coresponse=bool(c), specific=bool(s or c))


def stands_in_of(arm_common: Mapping[str, float], family_common: Mapping[str, float],
                 arm_co: Mapping[str, Mapping[str, float]], family_co: Mapping[str, Mapping[str, float]],
                 on: int = CO_ON) -> dict:
    """'stands in for the breadth weighting' (pure): within the bar of the family on the stage error and within the
    spread on the co-response's error on `on` wirings."""
    d = abs(float(arm_common['stage']) - float(family_common['stage']))
    ws = [w for w in arm_co if w in family_co]
    n = sum(abs(float(arm_co[w]['error']) - float(family_co[w]['error'])) <= CO_SPREAD for w in ws)
    return dict(d_stage_vs_family=float(arm_common['stage']) - float(family_common['stage']), n_co_within=int(n),
                stands_in=bool(d <= BAR_STAGE and n >= on))


def controls_of(arm: str) -> Tuple[str, ...]:
    """An arm's controls: its spec's, then those an amendment added (AMENDMENT_CONTROLS)."""
    return tuple(ARMS[arm].control) + tuple(c for c in AMENDMENT_CONTROLS.get(arm, ()) if c not in ARMS[arm].control)


def _tri(x) -> Optional[bool]:
    """True, False, or None for an empty value (None or NaN)."""
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return None
    return bool(x)


def site_verdicts(rows: pd.DataFrame) -> pd.DataFrame:
    """The screen's rule per site (pure), on the scored arms of the family (role 'test'), reading each dose's best
    moving arm (the lowest stage error change among the arms at that dose that move strength or the co-response;
    amendment a1): 'waits' while no arm of it is scored; 'closes' where no arm moves, or no dose's best mover is
    specific and each has a control read; 'open' where a dose's best mover is specific and free; 'waits on a control'
    where none is, but a dose's best mover that is free has no control read; 'open for the constrained fit alone' where
    the specific ones all cost; 'waits on a control' where only movers that cost lack one. 'best' names each dose's
    best mover, 'no_control' those with no control read. While arms of the site are not scored yet, the verdict is 'so
    far' and they are named ('unscored')."""
    out = []
    t = rows[(rows.role == 'test') & (rows.base == 'F')]
    for site in SITES:
        r_all = t[t.sites == site]
        if not len(r_all):
            continue
        r = r_all[r_all.scored.eq(True)]
        pending = ';'.join(r_all.arm[~r_all.scored.eq(True)])
        if not len(r):
            out.append(dict(site=site, verdict='waits', arms=';'.join(r_all.arm), movers='', best='', no_control='',
                            unscored=pending))
            continue
        mv = r[r.moves_strength.astype(bool) | r.moves_coresponse.astype(bool)]
        bests = []
        if len(mv):
            groups = mv.groupby('doses', sort=False) if 'doses' in mv.columns else [('', mv)]
            bests = [g.sort_values('d_stage').iloc[0] for _, g in groups]
        names = lambda bs: ', '.join(b.arm for b in bs)
        spec_free = [b for b in bests if _tri(b.specific) is True and not bool(b.costs)]
        spec_cost = [b for b in bests if _tri(b.specific) is True and bool(b.costs)]
        none_free = [b for b in bests if _tri(b.specific) is None and not bool(b.costs)]
        none_cost = [b for b in bests if _tri(b.specific) is None and bool(b.costs)]
        if not len(mv):
            v = 'closes: no arm moves strength or the co-response'
        elif spec_free:
            v = f'open: {names(spec_free)} moves at no cost and is specific'
        elif none_free:
            v = f'waits on a control: {names(none_free)} moves at no cost with no control read'
        elif spec_cost:
            v = f'open for the constrained fit alone: {names(spec_cost)} is specific, every move costs'
        elif none_cost:
            v = f'waits on a control: {names(none_cost)} moves at a cost with no control read'
        else:
            v = f'closes: no dose\'s best moving arm is specific ({names(bests)})'
        if pending:
            v = f'so far, {v}'
        out.append(dict(site=site, verdict=v, arms=';'.join(r_all.arm), movers=';'.join(mv.arm),
                        best=';'.join(b.arm for b in bests), no_control=';'.join(b.arm for b in none_free + none_cost),
                        unscored=pending))
    return pd.DataFrame(out)


def load_variant_run(pt, claw_after: bool = False):
    """A read's run for E136's score functions, None if absent or made with a profile or arm other than the lock's."""
    from kcq import stage_readings as R
    try:
        run = R.load_step3_run(read_tag(pt.arm, pt.wiring, pt.panel), dirs=read_dirs())
    except (FileNotFoundError, ValueError):
        return None
    lock = require_lock(check_git=False)
    info = run.info or {}
    want = {n: lock['profiles'][n]['sha256'] for n in sorted({q.profile for q in ARMS[pt.arm].parts})}
    if info.get('profiles_sha256') != want or info.get('spec') != lock['arms'][pt.arm]:
        return None
    return run


def part_score(log=print) -> dict:
    """The classes of the entry on T against the held-out half, for every arm with its four reads: each against its
    base (the family, or K0 registered through E161), 'specific' against its controls, 'stands in' for the K0 arms
    against the family; the screen's rule per site. Writes score_arms.csv, score_sites.csv and score.json."""
    from experiments import E136_stage_population_fit as F0
    E161 = _e161()
    lock = require_lock(check_git=False)
    stages = F0.LOSS_STAGES
    names = {'F': F0.FAMILY, 'K': 'K0'}
    vals, common, level, co = {}, {}, {}, {}
    with _family_module() as F, F.paths(out=out_dir()):
        E161.register_arms(F, ['K0'])
        for a in ARMS:
            F.register_variant(a, load_variant_run)
        try:
            for name in [F.FAMILY, 'K0', *ARMS]:
                sc = F.score_megamat(name, stages, 'held', F.T_WIRINGS)
                if sc is None:
                    continue
                vals[name] = F.megamat_values(sc, stages, F.T_WIRINGS)
                common[name] = dict(stage=float(sc['stage_error']), **{s: float(sc[f'{s}_error']) for s in stages})
                level[name] = {k: float(np.mean([vals[name][w][k] for w in F.T_WIRINGS])) for k in ('stage', *stages)}
                co[name] = {}
                for w in F.T_WIRINGS:
                    run = F.load_read(F.ReadPoint(name, PANEL, w, 'held'))
                    c = E161.coresponse(run, CO_READING, w)
                    co[name][w] = dict(error=float(c['error']), matched_error=float(c['matched_error']),
                                       value=float(c['value']))
                log(f"E183 score {name}: megamat stage error {level[name]['stage']:.4f} (mean over T's wirings; "
                    f"of the wirings' mean views {common[name]['stage']:.4f})")
        finally:
            for a in ARMS:
                F.VARIANT_LOADERS.pop(a, None)
    rows = []
    for a, spec in ARMS.items():
        r = dict(arm=a, base=spec.base, wave=spec.wave, role=spec.role, sites='+'.join(q.site for q in spec.parts),
                 profiles='+'.join(q.profile for q in spec.parts), doses='+'.join(q.dose for q in spec.parts),
                 scored=a in common, clean_megamat='; '.join((lock.get('clean') or CLEAN).get(q.profile, {})
                                                             .get(PANEL, '?') for q in spec.parts))
        b = names[spec.base]
        if a in common and b in common:
            r.update(stage_error=level[a]['stage'], stage_error_base=level[b]['stage'],
                     stage_error_common=common[a]['stage'], stage_error_common_base=common[b]['stage'],
                     **{f'{st}_error': level[a][st] for st in stages},
                     **strength_classes(vals[a], vals[b], level[a], level[b]), **co_classes(co[a], co[b]))
            if spec.base == 'K':
                r.update(stands_in_of(level[a], level[names['F']], co[a], co[names['F']]))
        rows.append(r)
    df = pd.DataFrame(rows)
    by = {r['arm']: r for r in rows}
    spec_rows = []
    for a, spec in ARMS.items():
        ctl = [c for c in controls_of(a) if by.get(c, {}).get('scored')]
        if not by[a].get('scored') or not ctl:
            spec_rows.append(dict(specific=None, specific_strength=None, specific_coresponse=None,
                                  controls_read=''))
            continue
        spec_rows.append(dict(specific_of(by[a], [by[c] for c in ctl], co[a], [co[c] for c in ctl]),
                              controls_read=';'.join(ctl)))
    df = pd.concat([df, pd.DataFrame(spec_rows)], axis=1)
    for c in ('moves_strength', 'moves_coresponse', 'costs', 'd_stage'):
        if c not in df.columns:
            df[c] = np.nan
    df['moves_strength'] = df['moves_strength'].fillna(False).astype(bool)
    df['moves_coresponse'] = df['moves_coresponse'].fillna(False).astype(bool)
    df['costs'] = df['costs'].fillna(False).astype(bool)
    sites = site_verdicts(df)
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(x, default=_json_default) if isinstance(x, (dict, list)) else x)
    _write_csv(flat, 'score_arms.csv')
    _write_csv(sites, 'score_sites.csv')
    res = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), classes=CLASSES, screen_rule=SCREEN_RULE,
               level=level, common=common, coresponse=co, sites=sites.to_dict(orient='records'), **_commits())
    _write_json(out_dir() / 'score.json', res)
    show = [c for c in ('arm', 'wave', 'scored', 'stage_error', 'd_stage', 'se', 'stages_worse', 'co_error', 'co_error_base',
                        'n_record', 'n_matched', 'moves_strength', 'moves_coresponse', 'costs', 'specific',
                        'stands_in', 'clean_megamat') if c in df.columns]
    log(df[df.scored][show].to_string(index=False))
    log(sites.to_string(index=False))
    return res


# ---------------------------------------------------------------------------
# amendment a2: the eight at validation2 and on the APL16 input (reads of locked arms on other panels)

def _t_wirings() -> Tuple[str, ...]:
    from experiments import E136_stage_population_fit as F
    return tuple(F.T_WIRINGS)


def a2_reads(listing: Optional[Mapping[str, Mapping]] = None,
             wirings: Optional[Sequence[str]] = None) -> List[Tuple[str, str, str]]:
    """(arm, panel, wiring) of amendment a2's reads in a forward lane's order: each arm of A2_ARMS on the APL16 input on
    T, then each on validation2 on T, then X8a at validation2 for each arm `listing` lists (`a2_listing`)."""
    ws = _t_wirings() if wirings is None else tuple(wirings)
    out = [(a, p, w) for p in A2_PANELS for a in A2_ARMS for w in ws]
    for a in A2_ARMS:
        if ((listing or {}).get(a) or {}).get('listed'):
            out += [(A2_X8A[a], A2_SCORED_PANEL, w) for w in ws]
    return out


def panel_reads_contents(with_starts: bool = True) -> dict:
    """The lock's 'panel_reads': PANEL_READS with each amendment's reads by tag (amendment a2: the 16 listed, and the
    8 of X8a that its listing may add) and, with `with_starts`, the family's saved runs its reads start from on each
    panel and wiring of T (E171's `start_of`: tag, source, the two counts, the files with their sha256)."""
    def js(x):
        return json.loads(json.dumps(x, default=_json_default))
    ws = _t_wirings()
    listed = [read_tag(a, w, p) for a, p, w in a2_reads(wirings=ws)]
    x8a = [read_tag(A2_X8A[a], w, A2_SCORED_PANEL) for a in A2_ARMS for w in ws]
    rec = dict(PANEL_READS[A2], wirings=list(ws), reads=listed, x8a_reads=x8a,
               n_reads=dict(listed=len(listed), x8a_at_most=len(x8a)))
    if with_starts:
        E161, E171 = _e161(), _e171()
        starts = {}
        for p in A2_PANELS:
            for w in ws:
                _, run = E171.start_of('F', w, p)
                off, on = E161.family_counts(run)
                starts[f'F_{p}_{w}'] = dict(tag=run.tag, source=run.source, counts_off=off, counts_on=on,
                                            files=run.files)
        rec['starts'] = starts
    return js({A2: rec})


def _same_panel_reads(lock: Mapping) -> None:
    """RuntimeError unless the lock holds amendment a2's panel reads as the code defines them (its saved starts
    aside)."""
    have = dict(((lock.get('panel_reads') or {}).get(A2)) or {})
    have.pop('starts', None)
    if not have:
        raise RuntimeError("the lock holds no amendment a2 (panel_reads): write the lock again (--part lock) and "
                           "commit it before any of its reads")
    if have != panel_reads_contents(with_starts=False)[A2]:
        raise RuntimeError("the lock's panel_reads for amendment a2 are not the code's")


def a2_panel_scores(names: Sequence[str], wirings: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """E136's `score_panels` rows (the measure in force, strength by odor) of each name on `wirings` (T): the family
    (E136's FAMILY, its saved runs) and E183's arms (their reads, through `load_variant_run`); empty where a name has
    no panel read on every wiring."""
    ws = _t_wirings() if wirings is None else tuple(wirings)
    rows = []
    with _family_module() as F, F.paths(out=out_dir()):
        mine = [n for n in names if n in ARMS]
        for n in mine:
            F.register_variant(n, load_variant_run)
        try:
            for n in names:
                rows.append(F.score_panels(n, wirings=ws))
        finally:
            for n in mine:
                F.VARIANT_LOADERS.pop(n, None)
    rows = [r for r in rows if len(r)]
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
        columns=['arm', 'input', 'stage', 'panel', 'condition', 'wiring', 'error'])


def panel_errors(rows: pd.DataFrame, name: str, key: Tuple[str, str, str] = (A2_SCORED_PANEL,) * 2 + ('on',),
                 wirings: Optional[Sequence[str]] = None) -> Dict[str, float]:
    """A name's KC-soma population error per wiring at (input, panel, condition) `key` from `a2_panel_scores`' rows
    (validation2's by default)."""
    ws = _t_wirings() if wirings is None else tuple(wirings)
    if not len(rows):
        return {}
    inp, pan, cond = key
    x = rows[(rows['arm'] == name) & (rows['input'] == inp) & (rows['panel'] == pan) & (rows['condition'] == cond)
             & rows['wiring'].astype(str).isin(ws)]
    return {str(r.wiring): float(r.error) for r in x.itertuples()}


def a2_listing_path() -> Path:
    return out_dir() / 'a2_listing.json'


def a2_listing(write: bool = True, log=print) -> Dict[str, dict]:
    """Per arm of A2_ARMS whose four validation2 reads are in: its validation2 KC-soma error on T against the
    family's on the same wirings (E136's `score_panels`), and whether X8a at its site and dose is listed (a fall of
    more than A2_LIST_BAR). Kept in a2_listing.json: an arm's entry, once written, is not written again."""
    from experiments import E136_stage_population_fit as F0
    ws = _t_wirings()
    arms = dict(_read_json(a2_listing_path()).get('arms') or {})
    done = set(reads_table()['tag'].astype(str))
    todo = [a for a in A2_ARMS if a not in arms and all(read_tag(a, w, A2_SCORED_PANEL) in done for w in ws)]
    if not todo:
        return arms
    rows = a2_panel_scores([F0.FAMILY, *todo], ws)
    fam = panel_errors(rows, F0.FAMILY, wirings=ws)
    try:
        lock_sha = require_lock(check_git=False)['sha256']
    except PermissionError:
        lock_sha = None
    new = {}
    for a in todo:
        v = panel_errors(rows, a, wirings=ws)
        if len(v) < len(ws) or len(fam) < len(ws):
            log(f'E183 a2: the validation2 errors of {a} ({sorted(v)}) or the family ({sorted(fam)}) are not complete '
                f'on T; its X8a listing waits')
            continue
        c = a2_classes(v, fam)
        new[a] = dict(arm=a, x8a=A2_X8A[a], listed=c['listed'], change=c['change'], changes=c['changes'],
                      error=c['error'], error_family=c['error_family'], list_bar=A2_LIST_BAR, time=_now(),
                      host=_host(), lock_sha256=lock_sha, **_commits())
        log(f"E183 a2 listing: {a} validation2 error {c['error']:.4f} against the family's {c['error_family']:.4f} "
            f"(change {c['change']:+.4f}); X8a ({A2_X8A[a]}) {'listed' if c['listed'] else 'not listed'} "
            f"(half the bar {A2_LIST_BAR})")
    if new and write:
        cur = _read_json(a2_listing_path())
        merged = dict(cur.get('arms') or {})
        for k, v in new.items():
            merged.setdefault(k, v)
        _write_json(a2_listing_path(), dict(cur, rule=A2_CLASSES['listed'], arms=merged))
        return merged
    arms.update(new)
    return arms


A2_WAIT_MINUTES = 90.0


def part_read_a2(lane: str, reverse: bool = False, reclaim: bool = False,
                 max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, wait_minutes: float = A2_WAIT_MINUTES,
                 log=print) -> int:
    """A lane of amendment a2's reads (`a2_reads`), under the committed lock holding PANEL_READS['a2'] and the panel
    identities of record (a panel whose identity is not recorded waits; a failed one stops the lane); X8a's reads are
    taken once `a2_listing` lists them. Where nothing is left to the lane but an arm's listing waits on validation2
    reads other lanes hold, it waits for them (polling every minute, at most `wait_minutes`). Exits EXIT_RESTART above
    `max_rss_gb` after a read. Returns the number of reads made."""
    lock = require_lock()
    _same_arms(lock)
    _same_panel_reads(lock)
    states = {p: identity_state('F', p) for p in A2_PANELS}
    if any(v == 'failed' for v in states.values()):
        raise RuntimeError(f'the identity of the family on a panel failed: {states}; no read of amendment a2 runs')
    waiting = {p for p, v in states.items() if v != 'exact'}
    if waiting:
        log(f'E183 lane {lane} a2: the identity on {sorted(waiting)} is not recorded yet; those reads wait')
    ws = _t_wirings()
    n, tried, waited = 0, set(), 0.0
    while True:
        listing = a2_listing(log=log) if A2_SCORED_PANEL not in waiting else {}
        done = set(reads_table()['tag'].astype(str))
        jobs = [j for j in a2_reads(listing, ws) if j[1] not in waiting]
        todo = [j for j in (jobs[::-1] if reverse else jobs)
                if read_tag(j[0], j[2], j[1]) not in done and read_tag(j[0], j[2], j[1]) not in tried]
        if not todo:
            pending = [a for a in A2_ARMS if a not in listing and A2_SCORED_PANEL not in waiting
                       and not all(read_tag(a, w, A2_SCORED_PANEL) in done for w in ws)]
            if pending and wait_minutes and waited < float(wait_minutes) * 60:
                if not waited:
                    log(f'E183 lane {lane} a2: the X8a listing of {pending} waits on validation2 reads held by other '
                        f'lanes; waiting (at most {wait_minutes:g} min)')
                time.sleep(60)
                waited += 60
                continue
            break
        for a, p, w in todo:
            tried.add(read_tag(a, w, p))
            row = read(a, w, lane, lock, reclaim, set(reads_table()['tag'].astype(str)), panel=p)
            if row is None:
                continue
            n += 1
            if max_rss_gb and rss_gb() > float(max_rss_gb):
                log(f'E183 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                    f'{EXIT_RESTART} to be restarted')
                sys.exit(EXIT_RESTART)
    log(f'E183 lane {lane} a2: {n} reads made, {_now()}')
    return n


def a2_classes(arm_v: Mapping[str, float], family_v: Mapping[str, float],
               x8a_v: Optional[Mapping[str, float]] = None) -> dict:
    """Amendment a2's classes of one arm (pure), from validation2's KC-soma error per wiring of T: the arm's change from
    the family's, its standard error, 'moves_validation2', whether X8a is listed, and 'specific' against X8a (None
    while X8a is not listed or not read)."""
    ws = [w for w in arm_v if w in family_v]
    ch = [float(arm_v[w]) - float(family_v[w]) for w in ws]
    change = float(np.mean(ch)) if ch else float('nan')
    se = _sd(ch) / np.sqrt(len(ch)) if len(ch) > 1 else float('nan')
    out = dict(wirings=ws, changes=dict(zip(ws, ch)), change=change, se=float(se),
               error=float(np.mean([arm_v[w] for w in ws])) if ws else float('nan'),
               error_family=float(np.mean([family_v[w] for w in ws])) if ws else float('nan'),
               moves_validation2=bool(ch and change < -A2_BAR and -change > SE_TIMES * se),
               listed=bool(ch and change < -A2_LIST_BAR),
               x8a_error=None, d_vs_x8a=None, specific=None)
    if not out['listed']:
        out['specific_why'] = f'X8a not listed: the fall is not more than half the bar ({A2_LIST_BAR})'
    elif x8a_v is None or any(w not in x8a_v for w in ws):
        out['specific_why'] = 'X8a listed and not read on every wiring yet'
    else:
        out['x8a_error'] = float(np.mean([x8a_v[w] for w in ws]))
        out['d_vs_x8a'] = float(np.mean([float(arm_v[w]) - float(x8a_v[w]) for w in ws]))
        out['specific'] = bool(out['d_vs_x8a'] < -A2_BAR)
        out['specific_why'] = f"under X8a's by {-out['d_vs_x8a']:.4f} against the bar {A2_BAR}"
    return out


def a2_verdict(c: Mapping, complete: bool) -> str:
    """An arm's reading under 'What it opens' (pure): 'waits on reads' while its validation2 reads are not all scored;
    a move that is specific goes to Tom with megamat's null beside it; a move whose X8a is not read waits on it; every
    other case closes the eight at that site and dose on their clean panel too."""
    if not complete:
        return 'waits on reads'
    if c['moves_validation2'] and c['specific'] is True:
        return "goes to Tom: the eight move validation2 and are specific; megamat's null beside"
    if c['moves_validation2'] and c['specific'] is None:
        return 'waits on X8a'
    why = 'does not move validation2' if not c['moves_validation2'] else 'not specific against X8a'
    return f'closed on their clean panel too ({why})'


A2_APL16_STATS: Tuple[str, ...] = (
    'rate_on', 'rate_off', 'rate_ratio', 'rate_rho_on', 'rate_rho_off', 'opk_on_tv', 'opk_off_tv', 'raw_loss',
    'raw_mean', 'raw_pattern', 'raw_rho', 'cal_loss', 'cal_mean', 'cal_pattern', 'cal_rho', 'ro_apl_effect_amplitude',
    'ro_apl_effect_shape', 'ro_apl_effect_sd_ratio', 'ro_apl_effect_pearson')


def a2_apl16_rows(F, name: str, wirings: Sequence[str]) -> pd.DataFrame:
    """A name's APL16 reads on `wirings`: E136's `apl16_rows` (E67's full_row, the realism bands and their flag) with
    the pattern part's amplitude and shape parts on raw counts beside ('ro_', kcq.harness's
    `apl_effect_stats_readout`)."""
    from kcq import stage_readings as R
    rows = F.apl16_rows(name)
    if not len(rows):
        return rows
    rows = rows[rows['wiring'].astype(str).isin(wirings)].copy()
    extra = []
    for w in rows['wiring'].astype(str):
        run = F.load_read(F.ReadPoint(name, 'apl16', w, None))
        try:
            s = {c: run.conditions[c]['spike_counts'] for c in R.CONDITIONS}
            st = H.apl_effect_stats_readout(s['on'], s['off'], 'raw')
            extra.append({f'ro_{k}': float(v) for k, v in st.items() if isinstance(v, (int, float, np.floating))})
        except Exception as e:   # recorded; the bands and full_row stand without it
            extra.append(dict(ro_failed=f'{type(e).__name__}: {e}'[:300]))
    return pd.concat([rows.reset_index(drop=True), pd.DataFrame(extra)], axis=1)


def part_score_a2(log=print) -> dict:
    """Amendment a2's score beside the screen's (score.json, score_arms.csv and score_sites.csv are not written):
    validation2's KC-soma error on T of each arm, the family and X8a where listed (E136's `score_panels`), the classes
    (`a2_classes`) and each arm's reading (`a2_verdict`); beside, the co-response at validation2's baseline somata
    (A2_CO_READING), the APL16 reads' bands, flags and APL-effect statistics against the family's (`a2_apl16_rows`),
    E136's population error at the APL16 panel, and megamat's change from step 1's score (score_arms.csv). Writes
    score_a2.json, score_a2_arms.csv (one row per arm), score_a2_validation2.csv and score_a2_apl16.csv (per name and
    wiring)."""
    from experiments import E136_stage_population_fit as F0
    E161 = _e161()
    lock = require_lock(check_git=False)
    _same_panel_reads(lock)
    ws = _t_wirings()
    fam = F0.FAMILY
    listing = a2_listing(log=log)
    x8as = [A2_X8A[a] for a in A2_ARMS if (listing.get(a) or {}).get('listed')]
    names = [fam, *A2_ARMS, *x8as]
    rows = a2_panel_scores(names, ws)
    v2 = {n: panel_errors(rows, n, wirings=ws) for n in names}
    p16 = {n: {c: panel_errors(rows, n, ('apl16', 'apl16', c), ws) for c in ('on', 'off')} for n in [fam, *A2_ARMS]}
    co: Dict[str, Dict[str, dict]] = {}
    a16: Dict[str, pd.DataFrame] = {}
    with _family_module() as F:
        mine = [n for n in names if n in ARMS]
        for n in mine:
            F.register_variant(n, load_variant_run)
        try:
            for n in names:
                co[n] = {}
                for w in ws:
                    run = F.load_read(F.ReadPoint(n, A2_SCORED_PANEL, w, None))
                    if run is None:
                        continue
                    try:
                        c = E161.coresponse(run, A2_CO_READING, w)
                        co[n][w] = {k: float(c[k]) for k in ('value', 'error', 'matched_value', 'matched_error')}
                    except Exception as e:   # beside, gating nothing
                        co[n][w] = dict(co_failed=f'{type(e).__name__}: {e}'[:300])
            for n in [fam, *A2_ARMS]:
                a16[n] = a2_apl16_rows(F, n, ws)
        finally:
            for n in mine:
                F.VARIANT_LOADERS.pop(n, None)
    step1 = pd.read_csv(out_dir() / 'score_arms.csv') if (out_dir() / 'score_arms.csv').exists() else pd.DataFrame()
    done = set(reads_table()['tag'].astype(str))
    arm_rows, per = [], {}
    for a in A2_ARMS:
        x = A2_X8A[a]
        c = a2_classes(v2[a], v2[fam], v2.get(x) if x in x8as else None)
        complete = len(v2[a]) == len(ws) and len(v2[fam]) == len(ws)
        co_mean = lambda n, k: (float(np.mean([co[n][w][k] for w in ws if k in co[n].get(w, {})]))
                                if any(k in co[n].get(w, {}) for w in ws) else float('nan'))
        s1 = step1[step1['arm'] == a].iloc[0].to_dict() if len(step1) and (step1['arm'] == a).any() else {}
        flags = {}
        if len(a16[a]):
            for r in a16[a].itertuples():
                fl = str(getattr(r, 'realism_flag', ''))
                if fl not in ('', 'nan', 'None', 'False'):
                    flags[str(r.wiring)] = fl
        st16 = {k: float(pd.to_numeric(a16[a][k], errors='coerce').mean()) for k in A2_APL16_STATS
                if len(a16[a]) and k in a16[a].columns}
        st16f = {k: float(pd.to_numeric(a16[fam][k], errors='coerce').mean()) for k in A2_APL16_STATS
                 if len(a16[fam]) and k in a16[fam].columns}
        ch16 = {c_: (float(np.mean([p16[a][c_][w] - p16[fam][c_][w] for w in ws]))
                     if all(w in p16[a][c_] and w in p16[fam][c_] for w in ws) else float('nan'))
                for c_ in ('on', 'off')}
        verdict = a2_verdict(c, complete)
        per[a] = dict(c, site=ARMS[a].parts[0].site, dose=ARMS[a].parts[0].dose, x8a=x, x8a_listed=x in x8as,
                      complete=complete, verdict=verdict,
                      coresponse=dict(arm=co[a], family=co[fam], x8a=co.get(x, {})),
                      coresponse_error=co_mean(a, 'error'), coresponse_error_family=co_mean(fam, 'error'),
                      coresponse_matched_error=co_mean(a, 'matched_error'),
                      coresponse_matched_error_family=co_mean(fam, 'matched_error'),
                      apl16=dict(n_read=int(len(a16[a])), flags=flags, mean=st16, family_mean=st16f,
                                 population_error_change=ch16),
                      megamat=dict(d_stage=s1.get('d_stage'), stage_error=s1.get('stage_error'),
                                   stage_error_base=s1.get('stage_error_base'), co_error=s1.get('co_error'),
                                   co_error_base=s1.get('co_error_base')))
        arm_rows.append(dict(arm=a, site=per[a]['site'], dose=per[a]['dose'], complete=complete,
                             v2_error=c['error'], v2_error_family=c['error_family'], v2_change=c['change'],
                             v2_se=c['se'], moves_validation2=c['moves_validation2'], x8a=x, x8a_listed=c['listed'],
                             x8a_error=c['x8a_error'], d_vs_x8a=c['d_vs_x8a'], specific=c['specific'],
                             co_v2_error=per[a]['coresponse_error'],
                             co_v2_error_family=per[a]['coresponse_error_family'],
                             co_v2_matched_error=per[a]['coresponse_matched_error'],
                             co_v2_matched_error_family=per[a]['coresponse_matched_error_family'],
                             apl16_read=int(len(a16[a])), apl16_flags=json.dumps(flags),
                             apl16_pop_change_on=ch16['on'], apl16_pop_change_off=ch16['off'],
                             **{f'apl16_{k}': v for k, v in st16.items()},
                             **{f'apl16_{k}_family': v for k, v in st16f.items()},
                             megamat_d_stage=s1.get('d_stage'), verdict=verdict))
    v2_rows = []
    for n in names:
        for w in ws:
            if w in v2[n] or w in co[n]:
                v2_rows.append(dict(name=n, wiring=w, error=v2[n].get(w), error_family=v2[fam].get(w),
                                    change=(v2[n][w] - v2[fam][w]) if w in v2[n] and w in v2[fam] else None,
                                    **{f'co_{k}': v for k, v in co[n].get(w, {}).items()}))
    t16 = [d.assign(name=n, pop_error_on=d['wiring'].astype(str).map(p16[n]['on']),
                    pop_error_off=d['wiring'].astype(str).map(p16[n]['off'])) for n, d in a16.items() if len(d)]
    listed = [read_tag(a, w, p) for a, p, w in a2_reads(listing, ws)]
    missing = [t for t in listed if t not in done]
    res = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), amendment=A2, classes=A2_CLASSES, bar=A2_BAR,
               list_bar=A2_LIST_BAR, se_times=SE_TIMES, co_reading=A2_CO_READING, listing=listing,
               reads_listed=listed, reads_missing=missing, x8a_undecided=[a for a in A2_ARMS if a not in listing],
               screen_complete=bool(not missing and all(a in listing for a in A2_ARMS)
                                    and all(per[a]['complete'] for a in A2_ARMS)),
               arms=per, family=dict(validation2=v2[fam], apl16_population=p16[fam], coresponse=co[fam]),
               concentrations=("Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data "
                               "within 1 log10 unit of the flies' concentrations."),
               **_commits())
    _write_csv(pd.DataFrame(arm_rows), 'score_a2_arms.csv')
    _write_csv(pd.DataFrame(v2_rows), 'score_a2_validation2.csv')
    if t16:
        _write_csv(pd.concat(t16, ignore_index=True, sort=False), 'score_a2_apl16.csv')
    _write_json(out_dir() / 'score_a2.json', res)
    show = ['arm', 'complete', 'v2_error', 'v2_error_family', 'v2_change', 'v2_se', 'moves_validation2', 'x8a_listed',
            'x8a_error', 'specific', 'co_v2_error', 'co_v2_error_family', 'apl16_read', 'apl16_flags',
            'megamat_d_stage', 'verdict']
    log(pd.DataFrame(arm_rows)[show].to_string(index=False))
    for a in A2_ARMS:
        for w, fl in per[a]['apl16']['flags'].items():
            log(f'Realism flag: {a} on the APL16 input, {w}: {fl}')
    if missing:
        log(f'E183 a2: {len(missing)} listed reads not in yet: {missing}')
    return res


# ---------------------------------------------------------------------------
# gated steps (written when wave 1's score names their arms)

def local_apl_kws(wiring: str) -> dict:
    """Step 2's local APL (E162's units at coupling 1 on the hemibrain wiring, `build_units`, read with
    kcq.apl_units.UnitsClawReader): gated on wave 1's score."""
    raise NotImplementedError("step 2's local APL context is written when wave 1's score leaves a site open")


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'read', 'score', 'list'))
    ap.add_argument('--wave', default='1', help="--part read: 1, 1b, a1 (amendment a1's controls), a2 (amendment a2's "
                                                "panel reads; 1c, 2, 3 gated); --part score: 1 (the screen), a2")
    ap.add_argument('--panel', default=PANEL, choices=PANELS, help='--part identity: the panel (default megamat)')
    ap.add_argument('--arms', nargs='*', default=None, help="--part read: a subset of the wave's arms")
    ap.add_argument('--wirings', default=None, help="--part read: a comma-separated subset of T (default T's four)")
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    ap.add_argument('--allow-missing', nargs='*', default=(), help="--part lock: step 0's profiles not written yet")
    ap.add_argument('--bases', nargs='*', default=None, help=f'--part identity: default {IDENTITY_BASES}')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock(tuple(a.allow_missing or ()))
        miss = [n for n, r in rec['profiles'].items() if not r.get('sha256')]
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)}; profiles missing {miss} (commit it before any '
              f'read)')
    elif a.part == 'identity':
        bases = tuple(a.bases) if a.bases else (IDENTITY_BASES if a.panel == PANEL else ('F',))
        rec = identity_on(bases=bases, panel=a.panel)
        if not all(rec['exact'].values()):
            raise SystemExit(f"part I on {IDENTITY_WIRING} ({a.panel}) is not exact: {rec['exact']} {rec['errors']}")
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        if a.wave == A2:
            part_read_a2(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None)
            return
        ws = tuple(a.wirings.split(',')) if a.wirings else None
        part_read(a.lane, a.wave, a.arms or None, ws, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'list':
        part_list()
    elif a.wave == A2:
        part_score_a2()
    else:
        part_score()


if __name__ == '__main__':
    main()
