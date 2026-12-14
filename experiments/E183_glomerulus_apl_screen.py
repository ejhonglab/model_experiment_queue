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
empty) restricting a row to one site. Step 0 (a separate subagent) writes B, C, Cv, P and R; this runner writes the
rule-made sets E, D_megamat, X8a and X8b (`write_rule_profiles`), each at 1 on its eight glomeruli. The lock records
every profile's sha256, and a read refuses a profile whose file is not the lock's.

Doses (DOSES): 'd1' and 'd2', the scores times the one multiplier that makes the factor's 90th over 10th percentile 4 or
16 over the site's units (KCs for the KC forms, claws, boutons; `dose_scale`), per wiring; 'x2' and 'x4', a set's
members at ln 2 or ln 4 (each claw or bouton of the set times the dose, a KC by the dose to the power of its claws from
the set); 'raw', the scores as written (B). A part's sign -1 reverses the profile ('Cr').

Arms (ARMS): waves 1 (14 arms, 56 reads) and 1b (25 arms, 100 reads) as the Second addendum orders them; a read is an
arm on one of T's wirings with megamat's input, '<arm>_megamat_<wiring>'. Waves 1c, 2 and 3 are gated on wave 1's
score, and their arms go into the lock (rewritten before any of their reads) when the score names them.

Parts (CLI `--part`):
- profiles: writes the rule-made profiles (E, D_megamat, X8a, X8b) under profiles/ (no simulation);
- lock: experiments/E183_lock.json and results/.../lock.json, byte-identical (`lock_contents`); commit it before any
  read; `--allow-missing NAME ...` locks with step 0's profiles not yet written (their arms refuse until the lock is
  written again with them, which keeps every other entry);
- identity (part I): the family (and K0 beside) through the new path with every score 0 on P3: 0 differing counts and
  responses against its saved megamat run, both holds at factor 1;
- read: `--lane <host>-<n> --wave 1|1b [--arms ...] [--reverse] [--max-rss-gb G]` (exit 75 once the memory passes G
  after a read, for a supervisor to restart the lane); `--wave 1c|2|3` refuses until their arms are locked;
- score: the classes of the entry on T against the held-out half (`part_score`); score_arms.csv, score_sites.csv,
  score.json;
- list: every planned read with its state.

Outputs: results/E183_glomerulus_apl_screen/ (profiles/, lock.json, identity_P3.json, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, score.json); runs in outputs/E183_glomerulus_apl_screen/read/
(E134's step-3 layout) with <tag>_factors.parquet (per KC) and <tag>_boutons.parquet (per bouton).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E183_glomerulus_apl_screen --part profiles
    ./venv/bin/python -u -m experiments.E183_glomerulus_apl_screen --part lock
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E183_glomerulus_apl_screen --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E183_glomerulus_apl_screen --part read --wave 1 --lane <host>-<n> [--reverse] [--max-rss-gb 20]
    ./venv/bin/python -u -m experiments.E183_glomerulus_apl_screen --part score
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

# the rule-made sets
E_SET: Tuple[str, ...] = ('DM2', 'VM2', 'DM1', 'DM6', 'VM7d', 'DM4', 'VM3', 'VA2')   # E75.E15_EIGHT
D_SIZE = 8
X8_SEED = 183
X8_DRAWS: Dict[str, int] = {'X8a': 1, 'X8b': 2}
X8_TOL = 0.10            # the draw's summed claws within 10 % of E's
X8_MAX_TRIES = 200000
DRIVEN_MIN_CLAWS = 20    # the driven glomeruli: ORN data in the lab's input and 20 or more claws on the hemibrain
RULE_PROFILES: Tuple[str, ...] = ('E', 'D_megamat', 'X8a', 'X8b')
STEP0_PROFILES: Tuple[str, ...] = ('B', 'C', 'Cv', 'P', 'R')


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
        wave: '1' or '1b'.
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
    _arm('F', 'X8a', 'aplbouton', 'x2', '1', 'control'),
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
    _arm('F', 'X8b', 'aplbouton', 'x2', '1b', 'control'),
    _arm('F', 'X8a', 'aplkc', 'x2', '1b', 'control'),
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
]
ARMS: Dict[str, ArmSpec] = {a.name: a for a in _ARMS}
WAVES: Dict[str, Tuple[str, ...]] = {w: tuple(a.name for a in _ARMS if a.wave == w) for w in ('1', '1b')}
GATED_WAVES: Tuple[str, ...] = ('1c', '2', '3')

# the panels that hold an odor a profile was chosen on (the Second addendum's table A; B, R and P beside it)
CLEAN: Dict[str, Dict[str, str]] = {
    'E': dict(megamat='not clean: holds all six odors, other flies', validation2='clean', apl16='where chosen'),
    'C': dict(megamat='where chosen', validation2='clean', apl16='not clean: 12 shared odors'),
    'Cv': dict(megamat='clean', validation2='where chosen', apl16='shares 4 odors'),
    'D_megamat': dict(megamat='clean', validation2='clean', apl16='clean'),
    'X8a': dict(megamat='control', validation2='control', apl16='control'),
    'X8b': dict(megamat='control', validation2='control', apl16='control'),
    'P': dict(megamat='control', validation2='control', apl16='control'),
    'R': dict(megamat="where chosen: megamat's fit half of the flies", validation2='clean', apl16='not clean'),
    'B': dict(megamat='no fly value and no odor choice (the breadth over the APL16 input)',
              validation2='as megamat', apl16='the breadth is taken over this input'),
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
    "The driven glomeruli: those with ORN data in the lab's input (E134's panel_input rows) and 20 or more claws on "
    "the hemibrain wiring (E184's definition).",
    "X8 (two draws, X8a and X8b): eight driven glomeruli outside E, drawn uniformly with numpy's default_rng([183, "
    "draw]) until their summed claws on the hemibrain are within 10 % of E's (rejection sampling, at most 200000 "
    "tries).",
    "D_megamat: the eight driven glomeruli with the largest mean ORN response over the stimuli on hand (E161's "
    "on_hand) that megamat leaves out, mixtures excluded (ties by name).",
    "'Specific' for X8's two draws at APL->bouton: beyond both draws. The arms at x4 and the R/Cv arms at sites "
    "with no control read carry 'no control read'.",
    "Wave 1b's 'Cv at the three other sites' are APL->KC, bouton->APL and KC->APL; 'one X8 draw at APL->KC' is X8a; "
    "the controls at APL->KC are P and X8a, read in wave 1b, so wave 1's C and E at APL->KC wait on 1b for 'specific'.",
    "The identity (part I) is read on P3 for the family (the entry) and for K0 beside; a K arm's reads wait on K0's.",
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
    """'<arm>_<panel>_<wiring>', e.g. 'F-C-aplbouton-d1_megamat_P3'."""
    if arm not in ARMS or panel != PANEL:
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


def claws_per_glomerulus(W: pd.DataFrame) -> pd.Series:
    """Claws per glomerulus of a claw x bouton wiring (E75's `claw_glomeruli`)."""
    from experiments import E75_glomerulus_apl_profile as E75
    return E75.claw_glomeruli(W).value_counts().sort_index()


def driven_glomeruli(lab_glomeruli: Sequence[str], claws: pd.Series, min_claws: int = DRIVEN_MIN_CLAWS) -> List[str]:
    """The glomeruli with ORN data (`lab_glomeruli`) and `min_claws` or more claws, sorted."""
    c = claws.reindex(list(lab_glomeruli)).fillna(0)
    return sorted(str(g) for g in c.index[c >= min_claws])


def draw_x8(driven: Sequence[str], claws: pd.Series, draw: int, members: Sequence[str] = E_SET, tol: float = X8_TOL,
            seed: int = X8_SEED, max_tries: int = X8_MAX_TRIES) -> Tuple[List[str], dict]:
    """Eight of `driven` outside `members`, drawn uniformly with default_rng([seed, draw]) until their summed claws
    (`claws`) are within `tol` of the members'; where no draw of `max_tries` is, the closest of them (the record's
    'within_tol' False). Returns (the glomeruli sorted, a record)."""
    pool = sorted(g for g in driven if g not in set(members))
    target = float(claws.reindex(list(members)).fillna(0).sum())
    c = claws.reindex(pool).fillna(0).to_numpy(dtype=float)
    rng = np.random.default_rng([int(seed), int(draw)])
    best, best_d = None, np.inf
    for i in range(int(max_tries)):
        pick = rng.choice(len(pool), size=len(members), replace=False)
        s = float(c[pick].sum())
        if abs(s - target) <= tol * target:
            gs = sorted(pool[j] for j in pick)
            return gs, dict(seed=[int(seed), int(draw)], tries=i + 1, claws=s, target=target, tol=tol,
                            pool=len(pool), within_tol=True)
        if abs(s - target) < best_d:
            best, best_d = (pick, s), abs(s - target)
    gs = sorted(pool[j] for j in best[0])
    return gs, dict(seed=[int(seed), int(draw)], tries=int(max_tries), claws=best[1], target=target, tol=tol,
                    pool=len(pool), within_tol=False)


def most_driven(orn: pd.DataFrame, driven: Sequence[str], n: int = D_SIZE) -> Tuple[List[str], pd.Series]:
    """The `n` glomeruli of `driven` with the largest mean over `orn`'s columns (glomeruli x stimuli; ties by name);
    (the glomeruli sorted, the means)."""
    g = orn.index.get_level_values('glomerulus') if 'glomerulus' in (orn.index.names or []) else orn.index
    m = pd.Series(orn.to_numpy(dtype=float).mean(axis=1), index=pd.Index(np.asarray(g).astype(str)))
    m = m.groupby(level=0).mean().reindex(list(driven)).dropna()
    top = m.reset_index().set_axis(['g', 'm'], axis=1).sort_values(['m', 'g'], ascending=[False, True]).head(n)
    return sorted(top.g.tolist()), m


def left_out_input(panel: str = PANEL) -> Tuple[pd.DataFrame, List[str]]:
    """The stimuli on hand (E161's `on_hand`) that `panel` leaves out, mixtures excluded: (glomeruli x stimuli, their
    keys)."""
    E161 = _e161()
    X, st = E161.on_hand()
    own = set(E161.panel_abbrevs(panel))
    keep = [i for i, r in st.iterrows() if r.abbrev not in own and not E161.is_mixture(str(r.abbrev))]
    return X.iloc[:, keep], [str(st.loc[i, 'key']) for i in keep]


def write_rule_profiles(log=print) -> dict:
    """E, D_megamat, X8a and X8b under profiles/ (at 1 on their glomeruli) from the hemibrain's claws and the lab's
    input, with a record (rule_profiles.json)."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    claws = claws_per_glomerulus(E83.wiring_parts('real')['W'])
    lab = [str(g) for g in B.panel_input(PANEL).index.get_level_values(0)]
    driven = driven_glomeruli(lab, claws)
    missing = [g for g in E_SET if g not in driven]
    if missing:
        raise RuntimeError(f'E glomeruli not driven: {missing}')
    rec = dict(driven=driven, n_driven=len(driven), claws=claws.reindex(driven).astype(int).to_dict(),
               e_claws=int(claws.reindex(list(E_SET)).sum()), time=_now(), host=_host(), **_commits())
    write_profile('E', {g: 1.0 for g in E_SET}, note="E75.E15_EIGHT, E14's eight shared-drive glomeruli, at 1.")
    orn, keys = left_out_input(PANEL)
    d, means = most_driven(orn, driven)
    rec['D_megamat'] = dict(glomeruli=d, stimuli=keys, n_stimuli=len(keys), means=means.round(6).to_dict())
    write_profile('D_megamat', {g: 1.0 for g in d},
                  note=f"The eight driven glomeruli most driven over the {len(keys)} stimuli on hand that megamat "
                       "leaves out, mixtures excluded, at 1.")
    for name, draw in X8_DRAWS.items():
        gs, r = draw_x8(driven, claws, draw)
        rec[name] = dict(glomeruli=gs, **r)
        write_profile(name, {g: 1.0 for g in gs},
                      note=f"Eight driven glomeruli outside E, matched to E's summed claws within 10 %, draw {draw}.")
    _write_json(profiles_dir() / 'rule_profiles.json', rec)
    log(f"E183 profiles: {len(driven)} driven glomeruli; D {d}; X8a {rec['X8a']['glomeruli']}; "
        f"X8b {rec['X8b']['glomeruli']}")
    return rec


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


def run_read(arm: str, wiring: str, lock: Optional[Mapping] = None, label: str = 'E183') -> dict:
    """One read without claiming or saving: the arm's weights (`arm_weights` on `base_weights`, the profiles checked
    against `lock` when given) through `hold_and_run`; adds 'weights', 'base_weights', 'W' and 'factor_record'."""
    spec = ARMS[arm]
    tag = read_tag(arm, wiring)
    bw, W = base_weights(spec.base, wiring)
    profs = load_profiles(sorted({p.profile for p in spec.parts}), lock)
    w, rec = arm_weights(spec, bw, W, profs)
    rr = hold_and_run(spec.base, wiring, w, label=f'{label} {tag}')
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec)
    return rr


# ---------------------------------------------------------------------------
# part I, the identity

def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def identity_on(wiring: str = IDENTITY_WIRING, bases: Sequence[str] = IDENTITY_BASES, write: bool = True) -> dict:
    """Part I: each base through the new path with every score 0 at every site (`zero_weights`: the factors exactly 1)
    against its saved megamat run on `wiring`: 0 differing spike counts and responses with APL on and off, both holds
    at factor 1; beside, the weights are the base's exactly. Written to identity_<wiring>.json with `write`."""
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    rec = dict(wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               hold_form=E161.HOLD_FORM, runs={}, errors={}, **_commits())
    for b in bases:
        bw, W = base_weights(b, wiring)
        zw = zero_weights(bw, W)
        rec[f'{b}_weights_are_base'] = bool(all(np.array_equal(zw[c].to_numpy(), bw[c].to_numpy()) for c in CELLS))
        try:
            rr = hold_and_run(b, wiring, zw, label=f'E183 identity {b}_{wiring}')
        except (RuntimeError, ValueError, FileNotFoundError) as e:
            rec['errors'][b] = str(e)
            continue
        start, hold = rr['start_run'], rr['hold']
        r = dict(start_run=start.tag, start_source=start.source, targets=[int(x) for x in rr['targets'][:2]],
                 thr_factor=float(hold['thr_factor']), apl_factor=float(hold['apl_factor']),
                 hold_n_sims=int(hold['n_sims']),
                 differ={f'{c}_{k}': E161._differ(rr['out'][c][k], start.conditions[c][k])
                         for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
                 params_equal_start=rr['params'] == rr['start_params'],
                 built_weights_were_base={c: rr['built'].info['e183_built_weights_sha256'][c]
                                          == rr['built'].info['e183_weights_sha256'][c] for c in CELLS},
                 seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
        r['exact'] = bool(r['thr_factor'] == 1.0 and r['apl_factor'] == 1.0
                          and all(v == 0 for v in r['differ'].values()))
        rec['runs'][b] = r
        print(f"E183 identity {wiring} {b}: exact {r['exact']}, differ {r['differ']}, hold x{r['thr_factor']:.6g} / "
              f"x{r['apl_factor']:.6g} in {r['hold_n_sims']} simulations, {r['seconds']:.0f} s", flush=True)
        del rr
        gc.collect()
    rec['seconds'] = round(time.time() - t0, 1)
    rec['exact'] = {b: bool(b not in rec['errors'] and rec[f'{b}_weights_are_base'] and b in rec['runs']
                            and rec['runs'][b]['exact']) for b in bases}
    if write:
        _write_json(identity_path(wiring), rec)
    return rec


def identity_state(base: str) -> str:
    """'exact', 'failed' or 'missing': part I for `base` (identity_P3.json)."""
    rec = _read_json(identity_path())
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


def read_coresponse(rr: Mapping, tag: str, wiring: str) -> dict:
    """The co-response at megamat's somata of a read's run in memory (E136's `in_memory_run`, E161's `coresponse`: of
    record and at matched response rates); {'co_failed': why} if it cannot be read."""
    E161 = _e161()
    try:
        with _family_module() as F:
            run = F.in_memory_run(tag, rr['out'], rr['built'], dict(model='C2', wiring=wiring, panel=PANEL))
        c = E161.coresponse(run, CO_READING, wiring)
        return {f'co_{k}': float(v) for k, v in c.items() if isinstance(v, (int, float, np.floating))}
    except Exception as e:   # recorded; the score reads it again from the saved run
        return dict(co_failed=f'{type(e).__name__}: {e}'[:300])


def save_read(arm: str, wiring: str, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet and <tag>_boutons.parquet
    beside, its row in reads_<host>_<lane>.csv and its provenance in provenance_read_<host>_<lane>.json."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161 = _e161()
    tag = read_tag(arm, wiring)
    spec = ARMS[arm]
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = factors_tables(wiring, rr)
    prof_sha = {n: lock['profiles'][n]['sha256'] for n in sorted({q.profile for q in spec.parts})}
    info = dict(model='C2', wiring=wiring, panel=PANEL, reading='read', arm=arm, base=spec.base, wave=spec.wave,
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
    row = dict(tag=tag, arm=arm, base=spec.base, wave=spec.wave, role=spec.role,
               sites='+'.join(q.site for q in spec.parts), profiles='+'.join(q.profile for q in spec.parts),
               doses='+'.join(q.dose for q in spec.parts), panel=PANEL, wiring=wiring, hold_form=E161.HOLD_FORM,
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
               **read_coresponse(rr, tag, wiring),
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
         done: Optional[set] = None) -> Optional[dict]:
    """One read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed elsewhere;
    released on failure): `run_read`, then `save_read`."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, wiring)
    if done is not None and tag in done:
        return None
    st = identity_state(ARMS[arm].base)
    if st != 'exact':
        raise RuntimeError(f'{tag}: the identity of base {ARMS[arm].base} on {IDENTITY_WIRING} is {st}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E183 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        try:
            rr = run_read(arm, wiring, lock)
        except DoseError as e:
            B.release(tag, root=out_dir())
            print(f'E183 {tag}: refused, {e}', flush=True)
            return None
        row = save_read(arm, wiring, rr, lane, lock)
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
    """Every planned read of waves 1 and 1b with its state (done, claimed, waiting)."""
    done = set(reads_table().tag)
    cdir = out_dir() / 'claims'
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rows = []
    for wave in WAVES:
        for i, (a, w) in enumerate(planned_reads(wave)):
            t = read_tag(a, w)
            rows.append(dict(wave=wave, index=i, tag=t,
                             state='done' if t in done else 'claimed' if t in claims else 'open'))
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
    sha256 (each of STEP0_PROFILES and RULE_PROFILES must be written, unless named in `allow_missing`), the rule-made profiles' record, the start runs, the hold, part I, the classes, the screen's
    rule, the outcomes, the clean panels, STATEMENTS and OPEN_POINTS, with E160's, E161's and E171's locks' sha256."""
    from experiments import E136_stage_population_fit as F
    from experiments import E160_coresponders as E160
    E161, E171 = _e161(), _e171()
    profiles, prec = {}, {}
    for n in RULE_PROFILES + STEP0_PROFILES:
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
        rule_profiles=_read_json(profiles_dir() / 'rule_profiles.json'),
        rule_profiles_rules=dict(e=list(E_SET), d_size=D_SIZE, x8_seed=X8_SEED, x8_draws=X8_DRAWS, x8_tol=X8_TOL,
                                 x8_max_tries=X8_MAX_TRIES, driven_min_claws=DRIVEN_MIN_CLAWS),
        clean=CLEAN, starts=starts,
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  targets="the start run's own two response counts (E161's family_counts)"),
        identity=dict(wiring=IDENTITY_WIRING, bases=list(IDENTITY_BASES), scores='every score 0 at every site'),
        bars=dict(stage=BAR_STAGE, stages=STAGE_BARS, co_spread=CO_SPREAD, co_spread_matched=CO_SPREAD_MATCHED,
                  co_on=CO_ON, se_times=SE_TIMES, fitted_model=FITTED_MODEL),
        classes=CLASSES, screen_rule=SCREEN_RULE, outcomes=OUTCOMES, statements=list(STATEMENTS),
        open_points=list(OPEN_POINTS),
        locks=dict(e160=_sha256_file(E160.LOCK_COPY), e161=_sha256_file(E161.LOCK_PATH),
                   e171=_sha256_file(E171.LOCK_COPY)),
        time=_now(), host=_host(), **_commits())


def write_lock(allow_missing: Sequence[str] = ()) -> dict:
    """The definitions (`lock_contents`), written to experiments/E183_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Written again once reads exist (to add a profile that was missing),
    every entry of the lock before it but the profiles, the time and the commits must be the same, and no profile it
    held may change."""
    rec = lock_contents(allow_missing)
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        keep = ('profiles', 'time', 'host', 'spec_note', 'previous_lock_sha256')
        changed = sorted(k for k in set(old) | set(rec) if k not in keep and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), default=_json_default, sort_keys=True)
                         != json.dumps(rec.get(k), default=_json_default, sort_keys=True))
        lost = [n for n, r in (old.get('profiles') or {}).items()
                if r.get('sha256') and r['sha256'] != (rec['profiles'].get(n) or {}).get('sha256')]
        reads = reads_table()
        if len(reads) and (changed or lost):
            raise RuntimeError(f'reads exist and the new lock changes {changed} or the profiles {lost}')
        rec['previous_lock_sha256'] = _sha256_file(LOCK_COPY)
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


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
    the stage error and each stage's over the wirings ({'stage', <stage>...})."""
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


def site_verdicts(rows: pd.DataFrame) -> pd.DataFrame:
    """The screen's rule per site (pure), on the scored arms of the family (role 'test'): 'waits' while an arm of it is
    not scored; 'closes' where none moves strength or the co-response, or its best arm (lowest stage error change among
    the movers) is not specific (None, no control read, counts as not shown); 'open' where a mover is free; 'open for
    the constrained fit alone' where every mover costs."""
    out = []
    t = rows[(rows.role == 'test') & (rows.base == 'F')]
    for site in SITES:
        r = t[t.sites == site]
        if not len(r):
            continue
        if r.scored.eq(False).any():
            out.append(dict(site=site, verdict='waits', arms=';'.join(r.arm), movers=''))
            continue
        mv = r[r.moves_strength | r.moves_coresponse]
        if not len(mv):
            v = 'closes: no arm moves strength or the co-response'
        else:
            best = mv.sort_values('d_stage').iloc[0]
            if best.specific is not True:
                v = (f"closes: its best arm {best.arm} is not specific" if best.specific is False else
                     f"waits on a control: its best arm {best.arm} has no control read")
            elif (~mv.costs).any():
                v = 'open: an arm moves at no cost'
            else:
                v = 'open for the constrained fit alone: every move costs'
        out.append(dict(site=site, verdict=v, arms=';'.join(r.arm), movers=';'.join(mv.arm)))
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
    vals, common, co = {}, {}, {}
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
                co[name] = {}
                for w in F.T_WIRINGS:
                    run = F.load_read(F.ReadPoint(name, PANEL, w, 'held'))
                    c = E161.coresponse(run, CO_READING, w)
                    co[name][w] = dict(error=float(c['error']), matched_error=float(c['matched_error']),
                                       value=float(c['value']))
                log(f"E183 score {name}: stage error {common[name]['stage']:.4f}")
        finally:
            for a in ARMS:
                F.VARIANT_LOADERS.pop(a, None)
    rows = []
    for a, spec in ARMS.items():
        r = dict(arm=a, base=spec.base, wave=spec.wave, role=spec.role, sites='+'.join(q.site for q in spec.parts),
                 profiles='+'.join(q.profile for q in spec.parts), doses='+'.join(q.dose for q in spec.parts),
                 scored=a in common, clean_megamat='; '.join(CLEAN.get(q.profile, {}).get(PANEL, '?')
                                                             for q in spec.parts))
        b = names[spec.base]
        if a in common and b in common:
            r.update(stage_error=common[a]['stage'], stage_error_base=common[b]['stage'],
                     **strength_classes(vals[a], vals[b], common[a], common[b]), **co_classes(co[a], co[b]))
            if spec.base == 'K':
                r.update(stands_in_of(common[a], common[names['F']], co[a], co[names['F']]))
        rows.append(r)
    df = pd.DataFrame(rows)
    by = {r['arm']: r for r in rows}
    spec_rows = []
    for a, spec in ARMS.items():
        ctl = [c for c in spec.control if by.get(c, {}).get('scored')]
        if not by[a].get('scored') or (spec.control and len(ctl) < len(spec.control)):
            spec_rows.append(dict(specific=None, specific_strength=None, specific_coresponse=None))
            continue
        spec_rows.append(specific_of(by[a], [by[c] for c in ctl], co[a], [co[c] for c in ctl]))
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
               common=common, coresponse=co, sites=sites.to_dict(orient='records'), **_commits())
    _write_json(out_dir() / 'score.json', res)
    show = [c for c in ('arm', 'wave', 'scored', 'd_stage', 'se', 'stages_worse', 'co_error', 'co_error_base',
                        'n_record', 'n_matched', 'moves_strength', 'moves_coresponse', 'costs', 'specific',
                        'stands_in', 'clean_megamat') if c in df.columns]
    log(df[df.scored][show].to_string(index=False))
    log(sites.to_string(index=False))
    return res


# ---------------------------------------------------------------------------
# gated steps (written when wave 1's score names their arms)

def local_apl_kws(wiring: str) -> dict:
    """Step 2's local APL (E162's units at coupling 1 on the hemibrain wiring, `build_units`, read with
    kcq.apl_units.UnitsClawReader): gated on wave 1's score."""
    raise NotImplementedError("step 2's local APL context is written when wave 1's score leaves a site open")


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('profiles', 'lock', 'identity', 'read', 'score', 'list'))
    ap.add_argument('--wave', default='1', help="--part read: 1, 1b (1c, 2, 3 gated)")
    ap.add_argument('--arms', nargs='*', default=None, help="--part read: a subset of the wave's arms")
    ap.add_argument('--wirings', default=None, help="--part read: a comma-separated subset of T (default T's four)")
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    ap.add_argument('--allow-missing', nargs='*', default=(), help="--part lock: step 0's profiles not written yet")
    a = ap.parse_args(argv)
    if a.part == 'profiles':
        write_rule_profiles()
    elif a.part == 'lock':
        rec = write_lock(tuple(a.allow_missing or ()))
        miss = [n for n, r in rec['profiles'].items() if not r.get('sha256')]
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)}; profiles missing {miss} (commit it before any '
              f'read)')
    elif a.part == 'identity':
        rec = identity_on()
        if not all(rec['exact'].values()):
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact: {rec['exact']} {rec['errors']}")
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        ws = tuple(a.wirings.split(',')) if a.wirings else None
        part_read(a.lane, a.wave, a.arms or None, ws, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'list':
        part_list()
    else:
        part_score()


if __name__ == '__main__':
    main()
