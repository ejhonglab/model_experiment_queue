#!/usr/bin/env python3
"""E206, the PN dendrites' fall over the pulse by glomerulus, and a term with sizes per glomerulus at the PN stage
(experiment_priorities.md E206; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 21:29; moved
in and claimed by hal 2026-12-22 22:03 under the idle-host rule; the planner's full text in the shared directory's
notes/idle_host_planner_after_E204_E205.md). Code by hal's Opus code subagent (stub c9145f7).

No mushroom-body run, no lane, no olfsysm change. Imported unchanged from E205 (experiments/E205_pn_stage_fall.py, its
final lock 9ac73bc): the window tables' reading (`flies_windows`, `read_exact`), the port (`pn_layer_term`, `low_pass`,
`sub_drive`, `term_traces`, `cell_params`, `al_cells`, `e180_windows`), the dendrite reading (`DendriteRead`,
`model_samples`), the odor halves and their plan (`odor_halves`, `odor_way_plan`), the four tests (`part_held`,
`part_odors`, `part_boutons`, `part_dendrites`, `passes`), the targets from E205's lock (`targets_from_lock`) and the
kernel rule (`require_kernels`); E196's reader through E205's `flies_block`.

Steps (the entry's Design):
0. the recordings only (`part_step0`; no term cell, no profile and no deal is read on the model): E196's read pairs on
   the 28 glomeruli the model has (`read_pairs`), at the PN dendrites (of record) and at the ORN terminals (beside, for
   (e)); the common rule late = a x early - b (`fit_rule`); the profile, each glomerulus's mean residual shrunk by
   n / (n + 5) (`profile`); "the glomerulus part returns" four ways (`returns_way`: the flies' fit half to the held-out
   half and back, E205's odor half A to B and back), each against 2,000 seeded deals of the profile to other glomeruli
   (`deals`), and the four flies-and-odors-both-left-out ways beside; the glomeruli's share of the residual and its
   null with labels permuted within fly (`glomerulus_share`, `share_null`); the split-half rho (`split_rho`); the
   stages' agreement over 1,000 resamples of the flies (`stage_agreement`); the three controls (sample-time terms and
   a curved rule in place of the line, `RULES`; a planted profile of the size found, `planted_control`); the
   identities (`identity_reader`: E196's reader returns E205's numbers on the 28 exactly; `identity_cell`: a vector of
   equal sizes through `sized_traces`, this script's wrapper of E205's `pn_layer_term`, returns E205's saved one-size
   cell fitted_rise_tau1 exactly, under E205's kernel rule). Stop rules (`step0_letter`): an identity fails, (z); the
   part does not return at the dendrites in all four ways, (d).
1. (`part_step1`, refused until the lock is final) the eight cells (`cell_keys`: E205's subtractions 'rise' and
   'build' at 1 s and 3 s, at the fitted antennal lobe and the cell at 3141), each first checked against E205's saved
   one-size cell (`cell_identity`); per glomerulus g the size s + beta x profile_g, not under 0 (`sizes_vector`), s
   E205's saved size, beta solved on the training pairs by R1's rule (`solve_part_beta`: the model's glomerulus part
   nearest the target, `model_part`, `part_distance`; within `beta_bounds`); the dendrites' profile (of record), the
   terminals' (beside, solved against the dendrites' profile) and 20 deals (each solved against its dealt profile);
   the profiles are the final lock's (R23, `check_lock_profiles`); "a cell passes" by E205's four tests
   (`classify_sized_cell`); "the profile adds" (`profile_adds`); the letter by antennal lobe (`step1_letter`, R20): the
   first of (z), (d), (c), (b), (a), with (e) beside.

The rulings (a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 22:36; the shared directory's
notes/E206_rulings.md, R1 to R25 verbatim in experiments/E206_rulings.json, `read_rulings`) are coded here. Where a
ruling left a choice, the reading that keeps step 0's numbers unchanged was taken (`RULING_CHOICES`): no function
step 0 calls is changed, and every new reading of the recordings (R1's table, R11's two r, R23's profiles) is made by
new functions at the lock (`recordings_for_lock`). R25 is defined and coded only as a stub (`deals_on_four_tests`),
asked only if a cell passes.

Parts (CLI `--part`): step0 (results/E206_fall_by_glomerulus/step0.json, step0_glomeruli.csv); lock (the draft lock
with step 0's record and every open point: experiments/E206_lock.json and results/E206_fall_by_glomerulus/
lock_draft.json, the same bytes; with `--final` the final lock from the committed draft and experiments/
E206_rulings.json, to experiments/E206_lock.json and results/E206_fall_by_glomerulus/lock.json, the same bytes, at a
clean checkout); step1 (refused on a draft; `--cell` one cell a process, R24); step1_letter (once every cell is
written); writeup (the write-up's tables from the saved records alone: writeup_step0.csv, writeup_glomeruli.csv,
writeup_cells.csv and writeup.json; no port run); variants (the model-output archive's parameters, variants.csv, and
provenance.json, from the records alone). Every part but writeup runs under E205's kernel rule (numpy's X86_V3
kernels; `require_kernels`).

Holds (CLAUDE.md, the entry): no mushroom-body run and no olfsysm change; no input factor and no search (two numbers
per cell, s from E205 and beta solved on the recorded dendrites and a measured profile); the window tables as E196
saved them (no trace read anew); only Pratyush's hemibrain (E205's bouton reading); only Remy's processed data,
without the bouton fly 2022-10-21 fly02; megamat at 10^-3: no number involves paa, euc or -aPine.

Usage (from the repository root, with -m):
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus --part step0
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus --part lock
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus \\
        --part lock --final      # at a clean, pushed commit; then commit experiments/E206_lock.json
    # step 1, one process a cell, one thread each (R24), each started 3 min or more after the one before:
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 \\
        MKL_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus --part step1 \\
        --cell fitted_rise_tau1
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus \\
        --part step1_letter
    ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus --part writeup
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus \\
        --part variants
"""
from __future__ import annotations

import argparse
import itertools
import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E205_pn_stage_fall as E205
from kcq import harness as H

EXPERIMENT = 'E206_fall_by_glomerulus'
SCRIPT = 'experiments/E206_fall_by_glomerulus.py'
LOCK_COPY = H.HERE / 'experiments' / 'E206_lock.json'
LOCK_NAME = 'lock.json'
LOCK_DRAFT_NAME = 'lock_draft.json'
STEP0_NAME = 'step0.json'
STEP0_GLOMERULI_NAME = 'step0_glomeruli.csv'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 21:29'
CANONICAL_NAME = "the PN dendrites' fall over the pulse by glomerulus, and a term with sizes per glomerulus at the PN stage"
ENTRY = ("experiment_priorities.md item E206 (planned by " + PLANNER + "; moved in and claimed by hal 2026-12-22 "
         "22:03 under the idle-host rule; notes/idle_host_planner_after_E204_E205.md, section 2)")
SPEC_NOTE = 'notes/idle_host_planner_after_E204_E205.md'
RULINGS_NOTE = 'notes/E206_rulings.md'
RULINGS_NOTE_SHA256 = '7f75c76c61e4caf781195bb04f7716823e6f30f000444777d61a865e60d789d6'   # saved 22:54
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 22:36'
RULINGS_COPY = H.HERE / 'experiments' / 'E206_rulings.json'
PANEL = 'megamat'
IMPLEMENTED = True
E205_NAME = E205.EXPERIMENT
E205_LOCK_SHA256 = 'c54b06e25b2f6747aecc5cfac1d2ce69ea58d931420953ec87621bd87cf0eca0'   # E205's final lock, 9ac73bc

# test hooks: {'results': ...} replaces the results folder, {'windows': ...} the window tables, {'e205': ...} E205's
# results folder
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# the entry's definitions

WINDOWS_DATA = 'megamat_orn_pn_windows'
WINDOW_TABLES_SHA256 = '5f530435c480701067be13ed657c78723da6aa493ddafcaaf848f331e522f6b3'   # the README's
STAGE = 'pn_dendrite'                # of record
STAGE_BESIDE = 'orn'                 # the ORN terminals, (e)
STAGES: Tuple[str, ...] = (STAGE, STAGE_BESIDE)
CRITERION = 2.0                      # E196's (strictly above), noise units: an early responder
SHRINK_K = 5.0                       # the profile's n / (n + 5)
RULES: Tuple[str, ...] = ('line', 'cubic', 'time')   # of record, and the two controls' rules
RULE_OF_RECORD = 'line'
CUBIC_DEGREE = 3                     # the curved rule (OPEN_POINTS 'curved_rule')
N_DEALS = 2000                       # "returns": 2,000 deals of the profile to other glomeruli
DEAL_PERCENTILE = 5.0                # under the deals' 5th percentile (numpy's linear interpolation)
WAYS: Tuple[str, ...] = ('fit_to_held', 'held_to_fit', 'A_to_B', 'B_to_A')
WAYS_BESIDE: Tuple[str, ...] = ('fit_A_to_held_B', 'fit_B_to_held_A', 'held_A_to_fit_B', 'held_B_to_fit_A')
N_SHARE_NULL = 2000                  # the share's null, labels permuted within fly (the probe drew 500)
N_RESAMPLES = 1000                   # the stages' agreement over 1,000 resamples of the flies
AGREEMENT_CI = (2.5, 97.5)
N_PLANTS = 200                       # the planted control (OPEN_POINTS 'planted')
# seeds: numpy's default_rng([seed, ...]); the deals of a way at a stage [DEAL_SEED, stage index, way index] (WAYS
# then WAYS_BESIDE), the same under every rule
DEAL_SEED = 20600
SHARE_NULL_SEED = 20601
RESAMPLE_SEED = 20602
PLANT_SEED = 20603
CELL_DEAL_SEED = 20604
FEW_PAIRS = 10                       # reported: glomeruli with fewer read pairs on the fit half
FEW_RESPONDERS = 5                   # reported: glomeruli with fewer early responders on the fit half

AL_OF_RECORD: Tuple[str, ...] = ('fitted', 'a3141')
KINDS: Tuple[str, ...] = ('rise', 'build')
TAUS_S: Tuple[float, ...] = (1.0, 3.0)
IDENTITY_CELL = 'fitted_rise_tau1'   # step 0's one saved cell (E205's nearest term)
N_CELL_DEALS = 20                    # step 1: 20 permutations of the dendrites' profile, each with its own beta
MIN_DEALS_BEATEN = 19                # "the profile adds": under 19 or more of the 20 deals'
PROFILES: Tuple[str, ...] = ('dendrites', 'terminals')   # of record, beside
# the beta rule (R1, replacing the draft's; R2 the bounds as drafted): the beta within [-B, B], B = BETA_BOUND x s /
# max |profile|, at which the model's glomerulus part on the training pairs comes nearest the target; a grid of
# BETA_GRID_N values, then golden section to BETA_RTOL of 2B. The draft's rule (least change error on the training
# pairs) is read beside at the all-odor sizing (BETA_RULE_BESIDE)
BETA_RULE = 'glomerulus_part'
BETA_RULE_BESIDE = 'change_error'
BETA_BOUND = 2.0
BETA_GRID_N = 21
BETA_RTOL = 1e-3
BETA_MAX_ITER = 60
CHANGE_READ = 'noise_free'           # OPEN_POINTS 'change_read' (draft): E205's noise-free samples through the curve
IDENTITY_TOL = 0.0                   # OPEN_POINTS 'exact' (draft): bit for bit

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails.',
    'd': 'The glomerulus part does not return in the flies.',
    'c': "No cell with the dendrites' profile passes.",
    'b': ('A cell passes and its profile does not add beyond its deals (R20, by antennal lobe: at the antennal lobe '
          'that gives the letter one or more cells pass and the profile does not add at one of them).'),
    'a': ('A cell passes and its profile adds (R20, by antennal lobe: at the antennal lobe that gives the letter one '
          'or more cells pass and the profile adds at every passing cell).'),
    'e': ("Beside: how much of the dendrites' glomerulus part the ORN terminals show, and whether their profile does "
          "as well as the dendrites' own."),
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'd', 'c', 'b', 'a')
OUTCOMES_BESIDE: Tuple[str, ...] = ('e',)
CHANCES: Dict[str, str] = {'z': '1 in 20', 'd': '1 in 10', 'c': '7 in 10', 'b': '1 in 20', 'a': '1 in 10',
                           'a_fitted': '1 in 15'}
CHANCES_MORE: Dict[str, str] = {
    'returns': '9 in 10 that the glomerulus part returns in the flies',
    'pass': '1 in 10 that a cell passes with its profile, 1 in 15 at the fitted antennal lobe',
    'megamat': "1 in 60 that megamat's stage error at the flies' pulses would then fall beyond 0.063 in a later read; "
               'none at the half-second pulse',
}
# the rulings planner's chances with step 0 in (notes/E206_rulings.md, the full report's section 3; estimates)
CHANCES_RULED: Dict[str, str] = {
    'z': '1 in 50', 'd': 'settled: it returns', 'c': 'about 14 in 15', 'b': 'about 1 in 70', 'a': 'about 1 in 33',
    'a_fitted': 'about 1 in 60', 'pass': 'about 1 in 25',
    'adds_half_or_more': "the dendrites' profile adds on the held-out change error at half or more of the eight cells, "
                         'about 3 in 5',
    'e_as_well': "the terminals' profile does as well as the dendrites' own at half or more of the cells, about 1 in "
                 "8; under the one-size cell's, about 1 in 3",
    'megamat': "megamat's stage error beyond 0.063 at the flies' pulses in a later read, about 1 in 350; none at the "
               'half-second pulse',
}
CLOSES: Dict[str, str] = {
    'd_or_c': ("No term on the model's PN stage makes the dendrites' fall, with one size or with sizes per glomerulus. "
               'The fall stays given as levels only, and nothing follows here.'),
    'b': 'Unequal sizes help whichever glomeruli take them. Stated, and nothing follows.',
    'a_fitted': ("One question goes to Tom and Yang, whether the olfsysm option of E205's gated step may be coded with "
                 "a size per glomerulus. Megamat at the flies' pulses is then a new proposal in the form of E205's "
                 'steps 2 and 3.'),
    'a_3141': 'Stated as it stands.',
    'either': 'Nothing is chosen for the half-second reading.',
}
DESIGN: Tuple[dict, ...] = (
    dict(step=0, what='the lock and identities; the glomerulus part at the dendrites and at the ORN terminals, their '
                      'agreement, the controls', mb_reads=0),
    dict(step=1, what="the eight cells, each with one size, the dendrites' profile, the terminals' profile and 20 "
                      'deals', mb_reads=0),
)
# compute, as measured on hal (2026-12-22): building E205's stage takes about 135 s and peaks at about 21.6 GB of
# resident memory per process; a port run takes 0.43 s; step 0's identity cell about 113 s in all; step 1 about 880
# port runs a cell. Step 1's processes as R24 rules them (replacing the draft's cap of 4)
COMPUTE: Dict[str, object] = dict(
    stage_build_s=135, stage_peak_rss_gb=21.6, port_run_s=0.43, identity_cell_s=113, step1_port_runs_per_cell=880,
    step1_start_gap_min=3, step1_start_min_available_gb=55, keep_available_gb=30,
    step1_processes=("R24: one process a cell (--cell), one thread each, as E205's step 1 ran on viki, under nice, "
                     "python -u and the X86_V3 kernels. A cell starts 3 min or more after the one before (a stage "
                     'build takes about 135 s), and only with 55 GB or more available on hal: the 30 GB kept, plus '
                     "one build's peak of about 21.6 GB. hal reads the first cell's resident memory once its build has "
                     'ended; the count at once is the largest whose steady memory together, plus one build\'s peak, '
                     "leaves 30 GB available (at viki's 2.6 GB all eight; at 21.6 GB steady the draft's 4). If "
                     'available memory falls under 30 GB, the youngest processes are stopped first and started again '
                     'later; a cell writes its record only at its end, so a stopped cell leaves nothing read.'),
    entry_compute_line=("R24: \"under an hour, no lane\" holds: about 880 port runs a cell, 10 to 20 min a process, "
                        "about 40 min in all. \"About 2.6 GB a process\" holds as the steady value on viki only; a "
                        'build peaks at about 21.6 GB on hal.'))
HOLDS: Tuple[str, ...] = (
    'no mushroom-body run and no olfsysm change: the PN stage alone in E205\'s numpy port',
    'no input factor and no search: two numbers per cell (s, E205\'s size; beta, solved on the training pairs) and a '
    'measured profile',
    'the window tables and per-repeat windows as E196 saved them under amendment a1; no trace read anew',
    "only Pratyush's hemibrain (E205's bouton reading); no bouton given an identity from position or tuning",
    "only Remy's processed data, without the bouton fly 2022-10-21 fly02; megamat at 10^-3 (no paa, euc or -aPine)",
    'named as hard to defend: 28 sizes with no named cell or synapse behind any; time constants that are named, not '
    'measured; single samples about 1.7 s apart; a profile that the input\'s own change makes in part',
)
# the planner's probes (notes/idle_host_planner_after_E204_E205.md, section 1), to their printed decimals; step 0
# makes them again (`quoted_checks`), reported, nothing changed to match
PLANNER_QUOTED: Dict[str, object] = dict(
    pairs=dict(pn_dendrite=1075, orn=1645), flies=dict(pn_dendrite=7, orn=8),
    share=dict(pn_dendrite=0.134, orn=0.195), share_null_median=dict(pn_dendrite=0.048, orn=0.048),
    share_null_p95=dict(pn_dendrite=0.070, orn=0.071),
    split_rho=dict(pn_dendrite=(0.73, 0.60, 0.86), orn=(0.80, 0.58, 0.90)),
    share_time=dict(pn_dendrite=0.133, orn=0.208),
    rms=dict(fit_to_held=(2.678, 2.604), held_to_fit=(2.083, 2.046), A_to_B=(2.315, 2.234), B_to_A=(2.654, 2.556)),
    deals_as_low=dict(fit_to_held=0, held_to_fit=3, A_to_B=0, B_to_A=0),
    beside_lower_pct=dict(fit_A_to_held_B=3.4, fit_B_to_held_A=-0.3, held_A_to_fit_B=-5.0, held_B_to_fit_A=5.0),
    agreement_r=0.63, agreement_ci=(0.31, 0.78), agreement_r2=0.40, t_early_between_stages_r=-0.77,
    few_pairs=6, few_responders=9,
    fall_more=('DM4', 'DM3', 'VA2', 'DM1', 'VC2', 'DL1'), fall_less=('VM7d', 'VA6', 'DM2', 'D', 'VM2'),
)


# ---------------------------------------------------------------------------
# small helpers

def _P():
    from experiments import E175_flies_pulse_stages as P
    return P


def _E196():
    from experiments import E196_input_pulse_windows as E
    return E


def out_dir() -> Path:
    """<shared>/results/E206_fall_by_glomerulus/ (created)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def windows_path() -> Path:
    return DIRS.get('windows') or H.shared_dir() / 'data' / WINDOWS_DATA / 'window_tables.csv'


def e205_dir() -> Path:
    return DIRS.get('e205') or H.shared_dir() / 'results' / E205_NAME


def shared28() -> List[str]:
    """E135's 28 shared glomeruli (the model's, the ORN recordings' and the PN dendrites')."""
    from experiments import E135_antennal_lobe_dendrites as AL
    return list(AL.shared_glomeruli(check=False))


def rms(x) -> float:
    x = np.asarray(x, dtype=float)
    return float(np.sqrt(np.mean(x ** 2))) if x.size else np.nan


def _seed(*parts: int) -> np.random.Generator:
    return np.random.default_rng([int(p) for p in parts])


def _way_index(way: str) -> int:
    return (WAYS + WAYS_BESIDE).index(way)


# ---------------------------------------------------------------------------
# step 0: the pairs

def check_tables(path: Optional[Path] = None, expected: Optional[str] = None) -> str:
    """The window tables' sha256, refused (ValueError) unless it is `expected` (default the README's,
    WINDOW_TABLES_SHA256)."""
    p = windows_path() if path is None else Path(path)
    sha = _P()._sha256_file(p)
    expected = WINDOW_TABLES_SHA256 if expected is None else expected
    if sha != expected:
        raise ValueError(f'{p}: sha256 {sha}, not the window tables of record ({expected})')
    return sha


def read_tables(path: Optional[Path] = None, expected: Optional[str] = None) -> Tuple[pd.DataFrame, str]:
    """The window tables as written (E205's `read_exact`), with their sha256 checked (`check_tables`)."""
    p = windows_path() if path is None else Path(path)
    sha = check_tables(p, expected)
    return E205.read_exact(p), sha


def pairs_of(fw: Mapping[str, Mapping]) -> pd.DataFrame:
    """E205's `flies_windows` as long rows, one per read pair (n_read > 0): fly, unit, odor, early, late (trial means,
    noise units), t_early, t_late, n_read; sorted by fly, unit, odor."""
    rows = []
    for f in sorted(fw):
        x = fw[f]
        ui, oi = np.nonzero(np.asarray(x['n_read']) > 0)
        rows.append(pd.DataFrame(dict(
            fly=f, unit=[x['units'][i] for i in ui], odor=[x['odors'][j] for j in oi],
            early=np.asarray(x['early'], dtype=float)[ui, oi], late=np.asarray(x['late'], dtype=float)[ui, oi],
            t_early=np.asarray(x['t_early'], dtype=float)[ui, oi], t_late=np.asarray(x['t_late'], dtype=float)[ui, oi],
            n_read=np.asarray(x['n_read'], dtype=int)[ui, oi])))
    cols = ['fly', 'unit', 'odor', 'early', 'late', 't_early', 't_late', 'n_read']
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)
    out = out.astype(dict(fly=str, unit=str, odor=str))
    return out.sort_values(['fly', 'unit', 'odor'], kind='stable').reset_index(drop=True)


def read_pairs(stage: str, glomeruli: Optional[Sequence[str]] = None, table: Optional[pd.DataFrame] = None
               ) -> pd.DataFrame:
    """E196's read pairs of a stage on `glomeruli` (default E135's 28 shared), by E205's `flies_windows` on the window
    tables (`table`, default the tables of record, sha256 checked): one row per fly, unit, odor (`pairs_of`). E205's
    reader takes the stage 'pn_dendrite' only, so the ORN terminals' rows are given it under that name."""
    w = read_tables()[0] if table is None else table
    gl = shared28() if glomeruli is None else list(glomeruli)
    sub = w[w['stage'].astype(str) == stage]
    if stage != 'pn_dendrite':
        sub = sub.assign(stage='pn_dendrite')
    return pairs_of(E205.flies_windows(glomeruli=gl, table=sub))


# ---------------------------------------------------------------------------
# the common rule and the profile

@dataclass(frozen=True)
class Rule:
    """A common rule fitted by least squares: 'line' late = a x early - b (coef: a, -b); 'cubic' a polynomial of
    CUBIC_DEGREE in early (coef highest first); 'time' the line with sample-time terms t, t^2, t^3, t x early,
    t^2 x early, t = t_early less its mean over the training pairs (`t_center`)."""
    kind: str
    coef: Tuple[float, ...]
    t_center: Optional[float] = None

    @property
    def a(self) -> float:
        return float(self.coef[0]) if self.kind in ('line', 'time') else np.nan

    @property
    def b(self) -> float:
        return -float(self.coef[1]) if self.kind in ('line', 'time') else np.nan

    def __call__(self, p: pd.DataFrame) -> np.ndarray:
        return design(p, self.kind, self.t_center) @ np.asarray(self.coef, dtype=float)


def design(p: pd.DataFrame, rule: str, t_center: Optional[float] = None) -> np.ndarray:
    """The rule's design matrix on pairs (OPEN_POINTS 'curved_rule', 'time_rule')."""
    e = p['early'].to_numpy(dtype=float)
    one = np.ones_like(e)
    if rule == 'line':
        return np.column_stack([e, one])
    if rule == 'cubic':
        return np.column_stack([e ** k for k in range(CUBIC_DEGREE, 0, -1)] + [one])
    if rule == 'time':
        t = p['t_early'].to_numpy(dtype=float) - float(t_center)
        return np.column_stack([e, one, t, t ** 2, t ** 3, t * e, t ** 2 * e])
    raise ValueError(f'{rule=}')


def fit_rule(train: pd.DataFrame, rule: str = RULE_OF_RECORD) -> Rule:
    """The common rule fitted on the training pairs by least squares (`Rule`; np.linalg.lstsq)."""
    tc = float(train['t_early'].mean()) if rule == 'time' else None
    X = design(train, rule, tc)
    coef = np.linalg.lstsq(X, train['late'].to_numpy(dtype=float), rcond=None)[0]
    return Rule(rule, tuple(float(c) for c in coef), tc)


def residuals(p: pd.DataFrame, rule: Rule) -> np.ndarray:
    return p['late'].to_numpy(dtype=float) - rule(p)


def profile(train: pd.DataFrame, glomeruli: Sequence[str], rule: str = RULE_OF_RECORD, k: float = SHRINK_K
            ) -> pd.Series:
    """Each glomerulus's mean residual from the rule fitted on the training pairs, shrunk by n / (n + k), n its
    training pairs; 0 where none (the entry's profile). Indexed by `glomeruli`, in their order; attrs 'n' (the counts)
    and 'rule'."""
    R = fit_rule(train, rule)
    r = pd.Series(residuals(train, R), index=train.index)
    g = train['unit'].astype(str)
    m, n = r.groupby(g).mean(), r.groupby(g).size()
    shrunk = (m * n / (n + float(k))).reindex(list(glomeruli)).fillna(0.0)
    out = pd.Series(shrunk.to_numpy(dtype=float), index=list(glomeruli))
    out.attrs['n'] = n.reindex(list(glomeruli)).fillna(0).astype(int).to_dict()
    out.attrs['rule'] = R
    return out


def deals(n_glomeruli: int, n: int, rng: np.random.Generator) -> np.ndarray:
    """n deals of a profile to other glomeruli (OPEN_POINTS 'deal_form'): permutations of 0..n_glomeruli - 1, n x
    n_glomeruli, from `rng` (numpy's `permuted` on each row)."""
    return rng.permuted(np.tile(np.arange(int(n_glomeruli)), (int(n), 1)), axis=1)


def _unit_index(p: pd.DataFrame, glomeruli: Sequence[str]) -> np.ndarray:
    gi = {g: i for i, g in enumerate(glomeruli)}
    u = p['unit'].astype(str).map(gi)
    if u.isna().any():
        raise ValueError(f'units outside the glomeruli: {sorted(set(p.unit[u.isna()]))}')
    return u.to_numpy(dtype=int)


def returns_way(train: pd.DataFrame, test: pd.DataFrame, glomeruli: Sequence[str], rng: np.random.Generator,
                rule: str = RULE_OF_RECORD, n_deals: Optional[int] = None, prof: Optional[pd.Series] = None) -> dict:
    """One way of "the glomerulus part returns": the rule and the profile on the training pairs; on the pairs left out
    the RMS error of late with the profile added (rms_profile) under the rule's alone (rms_rule) and under the 5th
    percentile of `n_deals` deals of the profile to other glomeruli (`deals`, from `rng`). `prof` a profile given in
    place of the training pairs' own (the planted control's check)."""
    n_deals = N_DEALS if n_deals is None else int(n_deals)
    R = fit_rule(train, rule)
    p = profile(train, glomeruli, rule) if prof is None else prof
    gi = _unit_index(test, glomeruli)
    res0 = residuals(test, R)
    pv = p.reindex(list(glomeruli)).to_numpy(dtype=float)
    e0, e1 = rms(res0), rms(res0 - pv[gi])
    D = deals(len(glomeruli), n_deals, rng)
    ed = np.sqrt(np.mean((res0[None, :] - pv[D][:, gi]) ** 2, axis=1))
    p5 = float(np.percentile(ed, DEAL_PERCENTILE))
    te_means = pd.Series(res0).groupby(test['unit'].astype(str).to_numpy()).mean()
    j = pd.concat([p.rename('profile'), te_means.rename('test')], axis=1).dropna()
    return dict(rule=rule, n_train=int(len(train)), n_test=int(len(test)), a=R.a, b=R.b, rms_rule=e0, rms_profile=e1,
                lower_pct=100.0 * (e0 - e1) / e0 if e0 > 0 else np.nan, deals_median=float(np.median(ed)),
                deals_p5=p5, n_deals=int(n_deals), n_deals_as_low=int((ed <= e1).sum()),
                returns=bool(e1 < e0 and e1 < p5),
                profile_test_r=float(j.corr().iloc[0, 1]) if len(j) > 2 else np.nan,
                profile_test_rho=float(j.corr(method='spearman').iloc[0, 1]) if len(j) > 2 else np.nan)


def way_masks(pairs: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]], odor_halves: Mapping[str, Sequence[str]]
              ) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """The four ways (WAYS: the flies' fit half to the held-out half and back on every odor, E205's odor half A to B
    and back on every fly) and the four flies-and-odors-both-left-out ways beside (WAYS_BESIDE): way -> (train mask,
    test mask)."""
    fit = pairs['fly'].astype(str).isin(list(fly_halves['fit'])).to_numpy()
    held = pairs['fly'].astype(str).isin(list(fly_halves['held'])).to_numpy()
    A = pairs['odor'].astype(str).isin(list(odor_halves['A'])).to_numpy()
    B = pairs['odor'].astype(str).isin(list(odor_halves['B'])).to_numpy()
    return {'fit_to_held': (fit, held), 'held_to_fit': (held, fit), 'A_to_B': (A, B), 'B_to_A': (B, A),
            'fit_A_to_held_B': (fit & A, held & B), 'fit_B_to_held_A': (fit & B, held & A),
            'held_A_to_fit_B': (held & A, fit & B), 'held_B_to_fit_A': (held & B, fit & A)}


def ways_read(pairs: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]], odor_halves: Mapping[str, Sequence[str]],
              glomeruli: Sequence[str], stage_index: int, rule: str = RULE_OF_RECORD, n_deals: Optional[int] = None,
              seed: int = DEAL_SEED) -> dict:
    """`returns_way` on every way of `way_masks`, the deals of each from default_rng([seed, stage_index, way index]);
    'returns' whether all four of WAYS return."""
    masks = way_masks(pairs, fly_halves, odor_halves)
    out = {w: returns_way(pairs[tr], pairs[te], glomeruli, _seed(seed, stage_index, _way_index(w)), rule, n_deals)
           for w, (tr, te) in masks.items()}
    return dict(ways={w: out[w] for w in WAYS}, beside={w: out[w] for w in WAYS_BESIDE},
                returns=bool(all(out[w]['returns'] for w in WAYS)),
                n_returned=int(sum(out[w]['returns'] for w in WAYS)))


# ---------------------------------------------------------------------------
# the share, its null, the split-half rho, the stages' agreement

def glomerulus_share(pairs: pd.DataFrame, rule: str = RULE_OF_RECORD, labels: Optional[np.ndarray] = None) -> float:
    """The glomeruli's share of the residual of late on early, in sample (the rule on every pair): the sum over pairs
    of their glomerulus's mean residual squared, over the sum of the residuals squared. `labels` in place of the
    units (the null)."""
    r = residuals(pairs, fit_rule(pairs, rule))
    g = pairs['unit'].astype(str).to_numpy() if labels is None else np.asarray(labels)
    m = pd.Series(r).groupby(g).transform('mean').to_numpy()
    return float((m ** 2).sum() / (r ** 2).sum())


def share_null(pairs: pd.DataFrame, n: int, rng: np.random.Generator, rule: str = RULE_OF_RECORD) -> np.ndarray:
    """The share with the glomeruli's labels permuted within each fly (each fly's own units dealt among themselves),
    n times from `rng`; the residuals stay the rule's on every pair."""
    r = residuals(pairs, fit_rule(pairs, rule))
    units = sorted(set(pairs['unit'].astype(str)))
    ui = {u: i for i, u in enumerate(units)}
    per = []                                      # per fly: its units' codes, residual sums and counts
    for f, g in pairs.groupby(pairs['fly'].astype(str), sort=True):
        codes = g['unit'].astype(str).map(ui).to_numpy(dtype=int)
        u, inv = np.unique(codes, return_inverse=True)
        s = np.bincount(inv, weights=r[g.index.to_numpy()], minlength=len(u))
        c = np.bincount(inv, minlength=len(u)).astype(float)
        per.append((u, s, c))
    tot = float((r ** 2).sum())
    out = np.empty(int(n))
    for k in range(int(n)):
        S, C = np.zeros(len(units)), np.zeros(len(units))
        for u, s, c in per:
            to = rng.permutation(u)
            np.add.at(S, to, s)
            np.add.at(C, to, c)
        ok = C > 0
        out[k] = float((S[ok] ** 2 / C[ok]).sum() / tot)
    return out


def mean_residuals(pairs: pd.DataFrame, rule: str = RULE_OF_RECORD) -> pd.Series:
    """Each glomerulus's mean residual from the rule fitted on these pairs (unshrunk; the probes')."""
    r = residuals(pairs, fit_rule(pairs, rule))
    return pd.Series(r).groupby(pairs['unit'].astype(str).to_numpy()).mean()


def split_rho(pairs: pd.DataFrame, rule: str = RULE_OF_RECORD) -> dict:
    """Spearman's rho between halves of the flies on the glomeruli's mean residuals (each half its own rule), over
    every choice of n // 2 of the n flies (the probe's: 35 of 7 flies, 70 of 8, each split of 8 counted twice)."""
    flies = sorted(set(pairs['fly'].astype(str)))
    out = []
    for a in itertools.combinations(flies, len(flies) // 2):
        m = pairs['fly'].astype(str).isin(a).to_numpy()
        j = pd.concat([mean_residuals(pairs[m], rule).rename('x'), mean_residuals(pairs[~m], rule).rename('y')],
                      axis=1).dropna()
        out.append(float(j.corr(method='spearman').iloc[0, 1]))
    v = np.asarray(out)
    return dict(median=float(np.median(v)), min=float(v.min()), max=float(v.max()), n_splits=int(len(v)), rule=rule)


def _fly_index(pairs: pd.DataFrame) -> Dict[str, np.ndarray]:
    f = pairs['fly'].astype(str).to_numpy()
    return {k: np.nonzero(f == k)[0] for k in sorted(set(f))}


def stage_agreement(dend: pd.DataFrame, orn: pd.DataFrame, glomeruli: Sequence[str], n: Optional[int] = None,
                    rng: Optional[np.random.Generator] = None, rule: str = RULE_OF_RECORD) -> dict:
    """The two stages' glomerulus parts against each other (OPEN_POINTS 'agreement'): Pearson r and Spearman rho over
    the glomeruli of each stage's mean residuals (each stage's rule on all its pairs; the probe's), r on the shrunk
    profiles beside; r's median and AGREEMENT_CI over `n` resamples of the flies with replacement at both stages (each
    resample its own rules; the dendrites drawn first); the share of the variance of the dendrites' glomerulus means
    the terminals' account for (a line over the glomeruli)."""
    rng = _seed(RESAMPLE_SEED) if rng is None else rng
    n = N_RESAMPLES if n is None else int(n)
    md, mo = mean_residuals(dend, rule).reindex(list(glomeruli)), mean_residuals(orn, rule).reindex(list(glomeruli))
    j = pd.concat([md.rename('pn'), mo.rename('orn')], axis=1).dropna()
    b1, b0 = np.polyfit(j['orn'], j['pn'], 1)
    rest = j['pn'] - (b1 * j['orn'] + b0)
    pd_, po = profile(dend, glomeruli, rule), profile(orn, glomeruli, rule)
    rs = []
    idx = {'pn': _fly_index(dend), 'orn': _fly_index(orn)}
    data = {'pn': dend.reset_index(drop=True), 'orn': orn.reset_index(drop=True)}
    for _ in range(int(n)):
        means = {}
        for s in ('pn', 'orn'):
            fl = sorted(idx[s])
            pick = rng.integers(0, len(fl), size=len(fl))
            rows = np.concatenate([idx[s][fl[i]] for i in pick])
            means[s] = mean_residuals(data[s].iloc[rows].reset_index(drop=True), rule)
        jj = pd.concat([means['pn'].rename('pn'), means['orn'].rename('orn')], axis=1).dropna()
        rs.append(float(jj.corr().iloc[0, 1]))
    rs = np.asarray(rs)
    return dict(rule=rule, n_glomeruli=int(len(j)), r=float(j.corr().iloc[0, 1]),
                rho=float(j.corr(method='spearman').iloc[0, 1]),
                r_profiles=float(np.corrcoef(pd_.to_numpy(), po.to_numpy())[0, 1]),
                resamples=dict(n=int(n), median=float(np.median(rs)), lo=float(np.percentile(rs, AGREEMENT_CI[0])),
                               hi=float(np.percentile(rs, AGREEMENT_CI[1])), ci=list(AGREEMENT_CI)),
                slope=float(b1), variance_share=float(1.0 - rest.var() / j['pn'].var()))


# ---------------------------------------------------------------------------
# the controls

def sample_times(dend: pd.DataFrame, orn: pd.DataFrame, glomeruli: Sequence[str]) -> dict:
    """The sample-time control's description beside its rule: per stage r between the glomeruli's mean residual (the
    line) and their mean early sample time; between the stages r of the glomeruli's mean early sample times."""
    out = {}
    tm = {}
    for s, p in ((STAGE, dend), (STAGE_BESIDE, orn)):
        m = mean_residuals(p).reindex(list(glomeruli))
        t = p.groupby(p['unit'].astype(str))['t_early'].mean().reindex(list(glomeruli))
        tm[s] = t
        j = pd.concat([m.rename('m'), t.rename('t')], axis=1).dropna()
        out[s] = dict(r_residual_t_early=float(j.corr().iloc[0, 1]), t_early_median=float(p['t_early'].median()),
                      t_early_p5=float(p['t_early'].quantile(0.05)), t_early_p95=float(p['t_early'].quantile(0.95)))
    j = pd.concat([tm[STAGE].rename('pn'), tm[STAGE_BESIDE].rename('orn')], axis=1).dropna()
    out['t_early_between_stages_r'] = float(j.corr().iloc[0, 1])
    return out


def within_fly_permutation(pairs: pd.DataFrame, rng: np.random.Generator) -> np.ndarray:
    """Positions 0..n - 1 of the pairs, each fly's dealt among that fly's own pairs (from `rng`, flies in sorted
    order)."""
    out = np.arange(len(pairs))
    for _, ix in _fly_index(pairs.reset_index(drop=True)).items():
        out[ix] = rng.permutation(ix)
    return out


def planted_scales(share: float, null_median: float) -> Dict[str, float]:
    """The planted control's sizes: 'found', the glomerulus means as found (scale 1); 'beyond_null', the same scaled
    so that their share is the found share less the null's median, sqrt((share - null) / share) (the part of the
    found share that the noise does not give)."""
    c = float(np.sqrt(max(share - null_median, 0.0) / share)) if share > 0 else 0.0
    return dict(found=1.0, beyond_null=c)


def planted_control(pairs: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]],
                    odor_halves: Mapping[str, Sequence[str]], glomeruli: Sequence[str],
                    scales: Mapping[str, float], n_plants: Optional[int] = None, seed: int = PLANT_SEED,
                    n_deals: Optional[int] = None) -> dict:
    """The planted control (OPEN_POINTS 'planted'): pairs made with the glomerulus part out of them, the line's
    value at each pair's early value plus a residual dealt within its fly (`within_fly_permutation`), and with a
    profile of the size found put back, the found glomerulus means (the line on every pair, unshrunk) times each
    scale of `scales` (`planted_scales`) dealt to other glomeruli; k = 0 to n_plants - 1, the residuals' and the
    glomeruli's deals from default_rng([seed, k]); on each the four ways (their deals from default_rng([seed, k, way
    index, 0]) with nothing planted, [seed, k, way index, 1 + the scale's place] with a plant). Returns, with nothing
    planted and at each scale, how often each way and all four return."""
    n_plants = N_PLANTS if n_plants is None else int(n_plants)
    R = fit_rule(pairs)
    r = residuals(pairs, R)
    fitted = R(pairs)
    m = mean_residuals(pairs).reindex(list(glomeruli)).fillna(0.0).to_numpy(dtype=float)
    gi = _unit_index(pairs, glomeruli)
    base = pairs.reset_index(drop=True)
    masks = way_masks(base, fly_halves, odor_halves)
    names = ['nothing'] + list(scales)
    rows = []
    for k in range(int(n_plants)):
        rng = _seed(seed, k)
        sigma = within_fly_permutation(base, rng)
        perm = rng.permutation(len(glomeruli))
        for j, name in enumerate(names):
            late = fitted + r[sigma] + (0.0 if name == 'nothing' else float(scales[name]) * m[perm][gi])
            p = base.assign(late=late)
            rk = {w: returns_way(p[masks[w][0]], p[masks[w][1]], glomeruli, _seed(seed, k, _way_index(w), j),
                                 n_deals=n_deals) for w in WAYS}
            rows.append(dict(k=k, plant=name, share=glomerulus_share(p),
                             **{f'{w}_returns': rk[w]['returns'] for w in WAYS},
                             **{f'{w}_lower_pct': rk[w]['lower_pct'] for w in WAYS},
                             all_four=bool(all(rk[w]['returns'] for w in WAYS))))
    t = pd.DataFrame(rows)
    out = dict(n_plants=int(n_plants), scales=dict(scales), size_sd=float(np.std(m)), size_rms_by_pair=rms(m[gi]),
               share_found=glomerulus_share(pairs), by_plant={})
    for name in names:
        g = t[t['plant'] == name]
        out['by_plant'][name] = dict(
            scale=0.0 if name == 'nothing' else float(scales[name]), share_median=float(g['share'].median()),
            returned_share={w: float(g[f'{w}_returns'].mean()) for w in WAYS},
            lower_pct_median={w: float(g[f'{w}_lower_pct'].median()) for w in WAYS},
            all_four_share=float(g['all_four'].mean()))
    out['all_four_share'] = out['by_plant']['found']['all_four_share'] if 'found' in scales else np.nan
    out['false_all_four_share'] = out['by_plant']['nothing']['all_four_share']
    return out


# ---------------------------------------------------------------------------
# step 0 at each stage

def fly_halves_of(pairs: pd.DataFrame) -> Dict[str, List[str]]:
    """E196's halves of a stage's flies (E136's, `stage_halves`)."""
    return _E196().stage_halves(sorted(set(pairs['fly'].astype(str))))


def glomerulus_table(pairs: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]], glomeruli: Sequence[str]
                     ) -> pd.DataFrame:
    """Per glomerulus: the mean residual over every pair (unshrunk), the profile on each half of the flies and on
    every pair, the read pairs and early responders on each half."""
    fit = pairs['fly'].astype(str).isin(list(fly_halves['fit'])).to_numpy()
    u = pairs['unit'].astype(str)
    t = pd.DataFrame(index=list(glomeruli))
    t['mean_residual_all'] = mean_residuals(pairs).reindex(list(glomeruli))
    t['profile_all'] = profile(pairs, glomeruli)
    t['profile_fit'] = profile(pairs[fit], glomeruli)
    t['profile_held'] = profile(pairs[~fit], glomeruli)
    t['n_fit'] = u[fit].value_counts().reindex(list(glomeruli)).fillna(0).astype(int)
    t['n_held'] = u[~fit].value_counts().reindex(list(glomeruli)).fillna(0).astype(int)
    early = pairs['early'].to_numpy(dtype=float) > CRITERION
    t['responders_fit'] = u[fit & early].value_counts().reindex(list(glomeruli)).fillna(0).astype(int)
    t['responders_held'] = u[~fit & early].value_counts().reindex(list(glomeruli)).fillna(0).astype(int)
    t.index.name = 'glomerulus'
    return t


def stage_part(stage: str, pairs: pd.DataFrame, glomeruli: Sequence[str], odor_halves: Mapping[str, Sequence[str]],
               log=print) -> dict:
    """Step 0 at one stage: the pairs' counts, the share and its null, the four ways and the four beside under the
    line (of record), the cubic and the sample-time rules (the controls), the split-half rho under the line and the
    cubic, the per-glomerulus table."""
    si = STAGES.index(stage)
    fh = fly_halves_of(pairs)
    null = share_null(pairs, N_SHARE_NULL, _seed(SHARE_NULL_SEED, si))
    out = dict(stage=stage, n_pairs=int(len(pairs)), n_flies=int(pairs['fly'].nunique()),
               n_glomeruli=int(pairs['unit'].nunique()), fly_halves=fh,
               late_over_early_means=float(pairs['late'].mean() / pairs['early'].mean()),
               share=glomerulus_share(pairs),
               share_null=dict(n=N_SHARE_NULL, median=float(np.median(null)), p95=float(np.percentile(null, 95)),
                               n_at_or_over=int((null >= glomerulus_share(pairs)).sum())),
               rules={})
    for rule in RULES:
        R = fit_rule(pairs, rule)
        out['rules'][rule] = dict(share=glomerulus_share(pairs, rule), residual_sd=float(np.std(residuals(pairs, R),
                                                                                                 ddof=1)),
                                  coef=list(R.coef), **ways_read(pairs, fh, odor_halves, glomeruli, si, rule))
        if rule != 'time':
            out['rules'][rule]['split_rho'] = split_rho(pairs, rule)
        log(f"  {stage} {rule}: share {out['rules'][rule]['share']:.4f}; returns in "
            f"{out['rules'][rule]['n_returned']} of 4 ways")
    line = out['rules'][RULE_OF_RECORD]
    out.update(returns=line['returns'], n_returned=line['n_returned'], ways=line['ways'], beside=line['beside'],
               split_rho=line['split_rho'])
    t = glomerulus_table(pairs, fh, glomeruli)
    out['few_pairs_fit'] = int((t['n_fit'] < FEW_PAIRS).sum())
    out['few_responders_fit'] = int((t['responders_fit'] < FEW_RESPONDERS).sum())
    order = t['mean_residual_all'].sort_values()
    out['fall_more'] = [str(g) for g in order.index[:6]]
    out['fall_less'] = [str(g) for g in order.index[::-1][:5]]
    out['glomeruli'] = t.reset_index().to_dict(orient='records')
    return out


def step0_letter(identities_ok: Optional[bool], returns_ok: bool) -> dict:
    """Step 0's stop rules: (z) if an identity fails; (d) if the dendrites' glomerulus part does not return in all
    four ways (no term is read); otherwise none (step 1 runs under a final lock). An identity not yet run (None) gives
    no letter while the part returns."""
    if identities_ok is False:
        return dict(letter='z', text=OUTCOMES['z'], step1=False)
    if not returns_ok:
        return dict(letter='d', text=OUTCOMES['d'], step1=False)
    return dict(letter=None, step1=bool(identities_ok), text=('the glomerulus part returns in all four ways; step 1 '
                                                              'runs under a final lock' if identities_ok else
                                                              'the glomerulus part returns; the identities are not '
                                                              'run yet'))


def quoted_checks(rec: Mapping) -> List[dict]:
    """Step 0's numbers against the planner's probes (PLANNER_QUOTED) at the decimals printed there; reported, nothing
    changed to match. The deals' counts and the resamples' interval are drawn from other seeds than the probes', so
    they are compared as found, not to match."""
    Q = PLANNER_QUOTED
    st = rec['stages']
    rows = []

    def add(what, quoted, found, dec, exact=True):
        q, f = np.atleast_1d(np.asarray(quoted, dtype=float)), np.atleast_1d(np.asarray(found, dtype=float))
        ok = bool(len(q) == len(f) and np.all(np.abs(np.round(f, dec) - q) < 0.5 * 10.0 ** -dec + 1e-12))
        rows.append(dict(what=what, quoted=q.tolist(), found=f.tolist(), decimals=dec,
                         match=ok if exact else None, compared='to the decimals printed' if exact else
                         'other seeds: as found'))

    for s in STAGES:
        add(f'{s}: read pairs and flies on the 28', [Q['pairs'][s], Q['flies'][s]],
            [st[s]['n_pairs'], st[s]['n_flies']], 0)
        add(f'{s}: the glomerulus share of the residual (line)', Q['share'][s], st[s]['share'], 3)
        add(f'{s}: the share with labels permuted within fly, median / 95th percentile',
            [Q['share_null_median'][s], Q['share_null_p95'][s]],
            [st[s]['share_null']['median'], st[s]['share_null']['p95']], 3, exact=False)
        sr = st[s]['split_rho']
        add(f'{s}: split-half rho, median (min to max)', Q['split_rho'][s], [sr['median'], sr['min'], sr['max']], 2)
        add(f'{s}: the share with sample-time terms', Q['share_time'][s], st[s]['rules']['time']['share'], 3)
    d = st[STAGE]
    for w in WAYS:
        add(f'dendrites, {w}: RMS error, line alone / with the profile', Q['rms'][w],
            [d['ways'][w]['rms_rule'], d['ways'][w]['rms_profile']], 3)
        add(f'dendrites, {w}: deals of 2,000 as low', Q['deals_as_low'][w], d['ways'][w]['n_deals_as_low'], 0,
            exact=False)
    for w in WAYS_BESIDE:
        add(f'dendrites, {w} (beside): % lower with the profile', Q['beside_lower_pct'][w],
            d['beside'][w]['lower_pct'], 1)
    ag = rec['agreement']
    add('between the stages: r on the glomeruli\'s mean residuals', Q['agreement_r'], ag['r'], 2)
    add('between the stages: r over 1,000 resamples, 2.5th to 97.5th percentile', Q['agreement_ci'],
        [ag['resamples']['lo'], ag['resamples']['hi']], 2, exact=False)
    add("the terminals' share of the variance of the dendrites' glomerulus means", Q['agreement_r2'],
        ag['variance_share'], 2)
    add('the glomeruli\'s mean early sample times between the stages: r', Q['t_early_between_stages_r'],
        rec['controls']['sample_times']['t_early_between_stages_r'], 2)
    add('fit half: glomeruli with fewer than 10 read pairs / fewer than 5 early responders',
        [Q['few_pairs'], Q['few_responders']], [d['few_pairs_fit'], d['few_responders_fit']], 0)
    rows.append(dict(what='fall more than the rule / less (the six and five most extreme mean residuals)',
                     quoted=[list(Q['fall_more']), list(Q['fall_less'])], found=[d['fall_more'], d['fall_less']],
                     match=bool(set(d['fall_more']) == set(Q['fall_more']) and
                                set(d['fall_less']) == set(Q['fall_less'])), compared='as sets'))
    return rows


# ---------------------------------------------------------------------------
# the port with sizes per glomerulus (E205's `pn_layer_term`, wrapped)

@dataclass(frozen=True)
class SizedTerm:
    """E205's subtraction with a size per model glomerulus (hashable, so E205's `DendriteRead` caches it).

    Attributes:
        kind: 'rise' or 'build' (E205's TERM_KINDS).
        tau: the time constant (s).
        sizes: the size per model glomerulus, in the port's order (E205's units: Hz for 'rise', Hz per Hz for
            'build').
        label: what the sizes follow (e.g. 'one_size', 'dendrites', 'terminals', 'deal_<k>'), for the records.
    """
    kind: str
    tau: float
    sizes: Tuple[float, ...]
    label: str = ''


class SizedDrive:
    """E205's subtraction drive x (odors, or 1 for 'rise', x steps; `low_pass` of `sub_drive`) with a size per
    glomerulus, given to `pn_layer_term` as its `sub_x`: `c * self` scales the sizes by c (the function multiplies
    its drive by the term's size, here 1), and `self[:, t - 1:t]` is x at step t - 1 times each glomerulus's size
    (odors or 1 x glomeruli), which the PN equation subtracts. With every size s it is E205's s x[:, t - 1:t],
    broadcast over the glomeruli, bit for bit (the same products)."""

    def __init__(self, x: np.ndarray, sizes: Sequence[float]):
        self.x = np.asarray(x, dtype=float)
        self.sizes = np.asarray(sizes, dtype=float)

    def __rmul__(self, c) -> 'SizedDrive':
        return SizedDrive(self.x, float(c) * self.sizes)

    __mul__ = __rmul__

    def __getitem__(self, key):
        rows, cols = key
        return self.x[rows, cols] * self.sizes[None, :]


def sized_traces(stage, al: Mapping, term) -> Tuple[np.ndarray, np.ndarray]:
    """The PN rates over time (odors x glomeruli x steps) and the steps' times with a subtraction sized per
    glomerulus: E205's `pn_layer_term`, unchanged, run with E205's Term(kind, tau, sub=1) and the sized drive
    (`SizedDrive`) through its `sub_x`, the drive E205's own (`low_pass` of `sub_drive` from the onset step); as E205's
    `term_traces` otherwise. An E205 Term is passed to E205's `term_traces`."""
    if isinstance(term, E205.Term):
        return E205.term_traces(stage, al, term)
    from experiments import E135_antennal_lobe_dendrites as AL
    if term.kind not in KINDS:
        raise ValueError(f'{term.kind}: not a subtraction of E206')
    sizes = np.asarray(term.sizes, dtype=float)
    if sizes.shape != (len(stage.glomeruli),):
        raise ValueError(f'{len(sizes)} sizes for {len(stage.glomeruli)} model glomeruli')
    if (sizes < 0).any() or not np.isfinite(sizes).all():
        raise ValueError('sizes must be finite and not under 0')
    sp = E205.cell_params(stage, al)
    t = AL.step_times(sp)
    inhA, inhB = stage.ln(sp)
    orn = stage.orn()
    k_on = int((sp.stim_start - sp.pre_start) / sp.dt)
    x = E205.low_pass(E205.sub_drive(sp, stage.spont, orn, term.kind), sp.dt, term.tau, k_on)
    full = E205.pn_layer_term(sp, stage.spont, orn, inhA, inhB, E205.Term(term.kind, float(term.tau), sub=1.0),
                              k_on=k_on, sub_x=SizedDrive(x, sizes))
    if len(t) != full.shape[-1]:
        raise RuntimeError(f'{len(t)} step times for {full.shape[-1]} steps')
    return full, t


def sizes_vector(s: float, beta: float, prof: Mapping[str, float], model_glomeruli: Sequence[str]
                 ) -> Tuple[float, ...]:
    """Glomerulus g's size s + beta x profile_g, not under 0 (the entry's sizes); model glomeruli outside the profile
    take s. With beta 0 every size is s (the one-size cell)."""
    p = dict(prof)
    return tuple(float(max(float(s) + float(beta) * float(p[g]), 0.0)) if g in p else float(s)
                 for g in map(str, model_glomeruli))


def one_size(kind: str, tau: float, s: float, model_glomeruli: Sequence[str]) -> SizedTerm:
    return SizedTerm(kind, float(tau), tuple(float(s) for _ in model_glomeruli), 'one_size')


def read_cell_sized(stage, al: Mapping, term, flies, Fm, lock134, bflies) -> dict:
    """E205's `read_cell` with `sized_traces` in place of its `term_traces`: the cell's PN dendrite error over 0 to
    3 s (E180's rows, the held-out half, the mean over the eight wirings; part 4) and its PN stage read as boutons per
    wiring (no kernel; part 3)."""
    from experiments import E136_stage_population_fit as F
    S0 = E205._S0()
    full, t = sized_traces(stage, al, term)
    wins = E205.e180_windows(stage, al, full, t)
    del full
    name = E205.cell_key(al['name'], term.kind, term.tau)
    c = dict(name=name, form=term.kind, kind=term.kind, value=None, term=al['term'], gain=None, pn_kws=al['pn_kws'])
    drows = S0.pn_dendrite_rows(stage, c, wins, flies, Fm, lock134)
    err = S0.pn_errors_of(pd.DataFrame(drows), F.WIRINGS, half='held', window='to3')
    boutons = {}
    for w in F.WIRINGS:
        r = S0.bouton_readings(wins, w, False, bflies)
        boutons[w] = dict(ratio=r.get('ratio'), index=r.get('index'), status=r.get('status'))
    return dict(dendrite_error=err.get(name, np.nan), boutons=boutons)


# ---------------------------------------------------------------------------
# E205's saved cells, and the identities

def e205_lock() -> dict:
    """E205's committed final lock (E205's `require_lock_final`), its sha256 the one this script names."""
    lock = E205.require_lock_final()
    if lock.get('sha256') != E205_LOCK_SHA256:
        raise ValueError(f"E205's lock sha256 {lock.get('sha256')}, not {E205_LOCK_SHA256}")
    return lock


def e205_cell(key: str) -> dict:
    """E205's saved step-1 record of a cell (results/E205_pn_stage_fall/step1_cells/<key>.json), run under its final
    lock."""
    p = e205_dir() / 'step1_cells' / f'{key}.json'
    r = json.loads(p.read_text())
    if r.get('lock_sha256') != E205_LOCK_SHA256:
        raise ValueError(f'{p.name}: run under lock {r.get("lock_sha256")}, not E205\'s final lock')
    return r


def cell_sizes(rec: Mapping) -> dict:
    """E205's sizes of a one-size cell: s (all odors, solved on the fit half) and each odor way's."""
    r = rec['result']
    return dict(s=float(r['sized']['sub']), ways={w: float(v['sizes']['sub']) for w, v in r['odors'].items()})


def _json_round(x):
    return json.loads(json.dumps(_P()._jsonable(x)))


def identity_reader(lock205: Mapping, log=print) -> dict:
    """Identity: E196's reader, through E205's `flies_block` on the window tables (sha256 checked) and hal's per-repeat
    windows on the 28, returns E205's lock's flies block on the 28 (definitions.flies.shared28) exactly, every value
    (E205's `compare_values` at IDENTITY_TOL); and the dendrites' read pairs on the 28 (`read_pairs`) are E205's 1,075."""
    E205.require_kernels()
    gl = shared28()
    tables, sha = read_tables()
    reps = E205.repeats_windows(E205.read_repeats(), glomeruli=gl)
    fw28 = E205.flies_windows(glomeruli=gl, table=tables)
    block = E205.flies_block(E205.as_trial_means(fw28), reps, E205.flies_draws(tables), gl)
    saved = lock205['definitions']['flies']['shared28']
    rows = E205.compare_values(_json_round(block), saved, IDENTITY_TOL)
    bad = [r for r in rows if not r['equal']]
    n_pairs = int(len(read_pairs(STAGE, gl, tables)))
    f28 = json.loads((e205_dir() / E205.FLIES28_NAME).read_text())
    holds = bool(not bad and n_pairs == int(f28['block']['pairs_read']))
    log(f"identity, E196's reader on the 28: {len(rows) - len(bad)} of {len(rows)} values equal; pairs {n_pairs} "
        f"(E205's {f28['block']['pairs_read']}); {'holds' if holds else 'FAILS'}")
    return dict(holds=holds, n_values=len(rows), n_unequal=len(bad), unequal=bad[:20],
                max_abs_diff=float(max([r['abs_diff'] for r in rows], default=0.0)), tol=IDENTITY_TOL,
                pairs=n_pairs, pairs_e205=int(f28['block']['pairs_read']), window_tables_sha256=sha,
                kept_fit=block['all']['kept_fit'], index_fit=block['all']['index_fit'])


def _compare_read(mine: Mapping, saved: Mapping, keys: Sequence[str]) -> List[dict]:
    return E205.compare_values({k: mine.get(k) for k in keys}, {k: saved.get(k) for k in keys}, IDENTITY_TOL)


READ_KEYS: Tuple[str, ...] = ('kept', 'kept_draws', 'index', 'index_draws', 'n_draws', 'n_index_read')


def cell_identity(ctx, key: str, dr=None, log=print, traces_beside: bool = True) -> dict:
    """A vector of equal sizes through `sized_traces` against E205's saved one-size cell `key`: the held-out half's
    reading (its eight draws), each odor way's at its own size, the PN dendrites' error and the boutons per wiring,
    every value exactly (IDENTITY_TOL); beside, the traces against E205's `term_traces` at the same size, bit for bit.
    `ctx` E205's `Step1Context`; `dr` a `DendriteRead` of the cell's antennal lobe through `sized_traces`."""
    a, kind, tau = E205.parse_cell(key)
    rec = e205_cell(key)
    r = rec['result']
    sz = cell_sizes(rec)
    gl = list(ctx.stage.glomeruli)
    dr = dr if dr is not None else E205.DendriteRead(ctx.stage, ctx.als[a], ctx.fw, ctx.keep, ctx.sd,
                                                     traces=sized_traces)
    rows = {}
    held = dr(one_size(kind, tau, sz['s'], gl), ctx.halves['held'], None, True)
    rows['held'] = _compare_read(held, r['held'], READ_KEYS)
    plan = r['plan']
    for w, p in plan.items():
        rd = dr(one_size(kind, tau, sz['ways'][w], gl), ctx.halves['held'], ctx.oh[p['read_on']],
                bool(p['index_asked']))
        rows[w] = _compare_read(rd, r['odors'][w]['read'], READ_KEYS)
    c = read_cell_sized(ctx.stage, ctx.als[a], one_size(kind, tau, sz['s'], gl), ctx.flies, ctx.Fm, ctx.lock134,
                        ctx.bflies)
    rows['cell'] = E205.compare_values(_json_round(c), dict(dendrite_error=r['dendrite_error'], boutons=r['boutons']),
                                       IDENTITY_TOL)
    beside = None
    if traces_beside:
        mine, tm = sized_traces(ctx.stage, ctx.als[a], one_size(kind, tau, sz['s'], gl))
        theirs, tt = E205.term_traces(ctx.stage, ctx.als[a], E205.Term(kind, float(tau), sub=sz['s']))
        beside = dict(traces_equal=bool(np.array_equal(mine, theirs) and np.array_equal(tm, tt)),
                      max_abs_diff=float(np.max(np.abs(mine - theirs))))
        del mine, theirs
    flat = [x for v in rows.values() for x in v]
    bad = [x for x in flat if not x['equal']]
    holds = bool(not bad and (beside is None or beside['traces_equal']))
    log(f"identity, the one-size cell {key} at s {sz['s']!r}: {len(flat) - len(bad)} of {len(flat)} values equal; "
        f"traces {'equal' if beside and beside['traces_equal'] else beside}; {'holds' if holds else 'FAILS'}")
    return dict(cell=key, holds=holds, s=sz['s'], s_ways=sz['ways'], n_values=len(flat), n_unequal=len(bad),
                unequal=bad[:20], max_abs_diff=float(max([x['abs_diff'] for x in flat], default=0.0)),
                by_part={k: dict(n=len(v), n_unequal=sum(not x['equal'] for x in v)) for k, v in rows.items()},
                traces=beside, tol=IDENTITY_TOL, e205_record=dict(host=rec.get('host'), time=rec.get('time'),
                                                                  queue_commit=rec.get('queue_commit')))


def identity_cell(cell: str = IDENTITY_CELL, log=print) -> dict:
    """Step 0's cell identity on E205's saved cell `cell` (`cell_identity` in E205's `Step1Context` under its final
    lock), under E205's kernel rule. Runs E205's PN-stage port on that one saved cell; no term of E206 is read."""
    E205.require_kernels()
    ctx = E205.Step1Context(e205_lock(), log)
    try:
        return cell_identity(ctx, cell, log=log)
    finally:
        ctx.close()


# ---------------------------------------------------------------------------
# step 1 (written and tested on planted readers; refused until the lock is final)

def cell_keys() -> List[str]:
    """Step 1's eight cells: E205's keys, per antennal lobe of record, subtraction and time constant."""
    return [E205.cell_key(a, k, t) for a in AL_OF_RECORD for k in KINDS for t in TAUS_S]


def change_error(samples: Mapping[str, Mapping], fw: Mapping[str, Mapping], flies: Sequence[str],
                 odors: Optional[Sequence[str]] = None) -> float:
    """The RMS error of the model's change from early to late, read as the dendrites were (CHANGE_READ: E205's
    noise-free `model_samples` through the cell's curve, noise units), against the flies' (late less early of the
    trial means) over the read pairs of `flies` on the model's glomeruli (the odors `odors`, default every odor),
    pooled."""
    keep = None if odors is None else set(map(str, odors))
    errs = []
    for f in flies:
        s, x = samples[f], fw[f]
        ui = list(s['ui'])
        m = np.asarray(s['late'], dtype=float) - np.asarray(s['early'], dtype=float)
        y = np.asarray(x['late'], dtype=float)[ui] - np.asarray(x['early'], dtype=float)[ui]
        ok = np.isfinite(m) & np.isfinite(y) & (np.asarray(s['n']) > 0)
        if keep is not None:
            ok &= np.array([o in keep for o in x['odors']])[None, :]
        errs.append((m - y)[ok])
    return rms(np.concatenate(errs)) if errs else np.nan


def beta_bounds(s: float, prof: Mapping[str, float], factor: float = BETA_BOUND) -> Tuple[float, float]:
    """beta's bounds (OPEN_POINTS 'beta_bounds', draft): [-B, B], B = factor x s / max |profile| (no size moves by
    more than factor x s); (0, 0) for a profile of zeros or s of 0."""
    m = max((abs(float(v)) for v in dict(prof).values()), default=0.0)
    if m == 0 or float(s) == 0:
        return 0.0, 0.0
    B = float(factor) * float(s) / m
    return -B, B


def solve_beta(err: Callable[[float], float], bounds: Tuple[float, float], n_grid: int = BETA_GRID_N,
               rtol: float = BETA_RTOL, n_max: int = BETA_MAX_ITER) -> dict:
    """beta, one number, by the draft rule (OPEN_POINTS 'beta_rule'): the value in `bounds` of least `err` (the change
    error on the training pairs): `n_grid` values evenly over the bounds, then golden section between the best grid
    value's neighbours until the bracket is within `rtol` of the bounds' width; the best value read (ties: the smallest
    |beta|). Returns beta, err, err_at_0, at_bound, n_evals, grid."""
    lo, hi = float(bounds[0]), float(bounds[1])
    seen: Dict[float, float] = {}

    def f(b: float) -> float:
        b = float(b)
        if b not in seen:
            v = float(err(b))
            seen[b] = v if np.isfinite(v) else np.inf
        return seen[b]

    e0 = f(0.0)
    if hi <= lo:
        return dict(beta=0.0, err=e0, err_at_0=e0, at_bound=False, n_evals=len(seen), grid=[], bounds=[lo, hi])
    grid = np.linspace(lo, hi, int(n_grid))
    vals = [f(b) for b in grid]
    k = int(np.argmin(vals))
    a, c = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    g = (np.sqrt(5.0) - 1.0) / 2.0
    x1, x2 = c - g * (c - a), a + g * (c - a)
    for _ in range(int(n_max)):
        if c - a <= float(rtol) * (hi - lo):
            break
        if f(x1) <= f(x2):
            c, x2 = x2, x1
            x1 = c - g * (c - a)
        else:
            a, x1 = x1, x2
            x2 = a + g * (c - a)
    best = min(seen.items(), key=lambda kv: (kv[1], abs(kv[0])))
    return dict(beta=float(best[0]), err=float(best[1]), err_at_0=e0,
                at_bound=bool(np.isclose(best[0], lo) or np.isclose(best[0], hi)), n_evals=len(seen),
                grid=[[float(b), float(v)] for b, v in zip(grid, vals)], bounds=[lo, hi])


MODEL_ROW_COLUMNS: Tuple[str, ...] = ('fly', 'unit', 'odor', 'early', 'late')


def model_rows(samples: Mapping[str, Mapping], fw: Mapping[str, Mapping], flies: Sequence[str],
               odors: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """The model's noise-free samples (R4: E205's `model_samples` through the cell's own curve, noise units) on the
    read pairs of `flies` (n_read > 0; the odors `odors`, default every odor) as long rows, one per pair: fly, unit,
    odor, early, late. A pair whose samples are not finite is left out (as `change_error` leaves it out)."""
    keep = None if odors is None else set(map(str, odors))
    rows = []
    for f in flies:
        s, x = samples[f], fw[f]
        e, l_ = np.asarray(s['early'], dtype=float), np.asarray(s['late'], dtype=float)
        ok = (np.asarray(s['n']) > 0) & np.isfinite(e) & np.isfinite(l_)
        if keep is not None:
            ok &= np.array([str(o) in keep for o in x['odors']])[None, :]
        ui, oi = np.nonzero(ok)
        if len(ui):
            rows.append(pd.DataFrame(dict(fly=str(f), unit=[str(s['units'][i]) for i in ui],
                                          odor=[str(x['odors'][j]) for j in oi], early=e[ui, oi], late=l_[ui, oi])))
    if not rows:
        return pd.DataFrame({c: pd.Series(dtype=float if c in ('early', 'late') else str) for c in MODEL_ROW_COLUMNS})
    return pd.concat(rows, ignore_index=True)


def model_part(rows: pd.DataFrame) -> pd.Series:
    """R1's model's glomerulus part on its training pairs (`model_rows`): late on early by the model's own line (least
    squares on those rows, `fit_rule`), each glomerulus's mean residual, not shrunk (`mean_residuals`)."""
    return mean_residuals(rows)


def part_distance(rows: pd.DataFrame, target: Mapping[str, float]) -> dict:
    """R1's distance of the model's glomerulus part (`model_part` of `rows`) to `target` (glomerulus -> value): the
    RMS, over the rows (the training pairs), of the model's glomerulus mean less the target at each pair's glomerulus.
    Beside it r, Pearson's over the glomeruli the rows hold, of the model's means against the target there
    (RULING_CHOICES 'r1_r'; NaN with fewer than 3 glomeruli or no spread). NaN distance with fewer than 3 rows."""
    n = int(len(rows))
    if n < 3:
        return dict(distance=np.nan, r=np.nan, n_pairs=n, n_glomeruli=0)
    m = model_part(rows)
    t = pd.Series({str(k): float(v) for k, v in dict(target).items()}, dtype=float)
    u = rows['unit'].astype(str).to_numpy()
    missing = sorted(set(u) - set(t.index))
    if missing:
        raise ValueError(f'units without a target: {missing[:5]}')
    d = m.reindex(u).to_numpy(dtype=float) - t.reindex(u).to_numpy(dtype=float)
    mv, tv = m.to_numpy(dtype=float), t.reindex(m.index).to_numpy(dtype=float)
    r = float(np.corrcoef(mv, tv)[0, 1]) if len(mv) > 2 and np.std(mv) > 0 and np.std(tv) > 0 else np.nan
    return dict(distance=rms(d), r=r, n_pairs=n, n_glomeruli=int(len(m)))


def solve_part_beta(samples_at: Callable[[float], Mapping[str, Mapping]], fw: Mapping[str, Mapping],
                    flies: Sequence[str], odors: Optional[Sequence[str]], target: Mapping[str, float],
                    bounds: Tuple[float, float]) -> dict:
    """R1's beta: the value in `bounds` at which the model's glomerulus part on the training pairs (`model_rows` of
    `flies` on `odors`) comes nearest `target` (`part_distance`), by `solve_beta` unchanged (its grid, golden section
    and ties); saved with it the distance and r at beta 0 and at the solved beta. `samples_at(beta)` the model's
    noise-free samples with the sizes at beta."""
    def part(b: float) -> dict:
        return part_distance(model_rows(samples_at(b), fw, flies, odors), target)

    out = solve_beta(lambda b: part(b)['distance'], bounds)
    p0, p1 = part(0.0), part(out['beta'])
    out.update(rule=BETA_RULE, distance_at_0=p0['distance'], distance=p1['distance'], r_at_0=p0['r'], r=p1['r'],
               n_pairs=p1['n_pairs'], n_glomeruli=p1['n_glomeruli'])
    return out


def solve_change_beta(samples_at: Callable[[float], Mapping[str, Mapping]], fw: Mapping[str, Mapping],
                      flies: Sequence[str], odors: Optional[Sequence[str]], bounds: Tuple[float, float]) -> dict:
    """The draft's rule, beside in no class (R1): the beta in `bounds` of least change error on the training pairs
    (`change_error` of `flies` on `odors`), by `solve_beta`."""
    out = solve_beta(lambda b: change_error(samples_at(b), fw, flies, odors), bounds)
    out['rule'] = BETA_RULE_BESIDE
    return out


def profile_adds(err_profile: float, err_one_size: float, err_deals: Sequence[float],
                 min_beaten: int = MIN_DEALS_BEATEN) -> dict:
    """"The profile adds": on the held-out half its change error under the one-size cell's and under `min_beaten` or
    more of the deals' (strictly; a deal not read counts as not beaten). Beside (R20), its place among the deals: 1 +
    the deals read at or under its error (1 to n + 1; RULING_CHOICES 'place')."""
    d = np.asarray([float(x) if x is not None else np.nan for x in err_deals], dtype=float)
    beaten = int(np.sum(np.isfinite(d) & (float(err_profile) < d)))
    under_one = bool(np.isfinite(err_profile) and np.isfinite(err_one_size) and err_profile < err_one_size)
    place = 1 + int(np.sum(np.isfinite(d) & (d <= float(err_profile)))) if np.isfinite(err_profile) else None
    return dict(adds=bool(under_one and beaten >= int(min_beaten)), under_one_size=under_one, deals_beaten=beaten,
                n_deals=int(len(d)), min_beaten=int(min_beaten), err_profile=float(err_profile),
                err_one_size=float(err_one_size), place=place)


def cell_profiles(dend: pd.DataFrame, orn: pd.DataFrame, fit_flies: Sequence[str],
                  odor_halves: Mapping[str, Sequence[str]], glomeruli: Sequence[str]) -> Dict[str, Dict[str, dict]]:
    """The profiles a cell reads (OPEN_POINTS 'profile_ways', 'terminal_pairs'; draft): per sizing ('all', and each
    odor way's sizing half 'A', 'B') the dendrites' on the fit half's flies (of record) and the terminals' on their
    eight flies, on that sizing's odors. dict sizing -> profile -> {glomerulus: value}."""
    fit = dend['fly'].astype(str).isin(list(fit_flies)).to_numpy()
    out = {}
    for name, odors in (('all', None), ('A', odor_halves['A']), ('B', odor_halves['B'])):
        md = fit if odors is None else fit & dend['odor'].astype(str).isin(list(odors)).to_numpy()
        mo = np.ones(len(orn), dtype=bool) if odors is None else orn['odor'].astype(str).isin(list(odors)).to_numpy()
        out[name] = dict(dendrites=profile(dend[md], glomeruli).to_dict(), terminals=profile(orn[mo], glomeruli).to_dict())
    return out


def dealt(prof: Mapping[str, float], glomeruli: Sequence[str], perm: Sequence[int]) -> Dict[str, float]:
    """A profile dealt to other glomeruli: glomerulus i takes the value of glomerulus perm[i]."""
    v = [float(prof[g]) for g in glomeruli]
    return {g: v[int(perm[i])] for i, g in enumerate(glomeruli)}


def cell_deals(glomeruli: Sequence[str], n: int = N_CELL_DEALS, seed: int = CELL_DEAL_SEED) -> np.ndarray:
    """Step 1's 20 deals of the dendrites' profile over the 28 (the same for every cell): `deals` from
    default_rng([seed])."""
    return deals(len(glomeruli), n, _seed(seed))


def classify_sized_cell(read, samples: Callable, cell_reader: Callable, kind: str, tau: float, s: float,
                        s_ways: Mapping[str, float], profs: Mapping[str, Mapping[str, Mapping[str, float]]],
                        perms: np.ndarray, glomeruli: Sequence[str], model_glomeruli: Sequence[str], targets,
                        own_cell: Mapping, fw: Mapping[str, Mapping], halves: Mapping[str, Sequence[str]],
                        oh: Mapping[str, Sequence[str]], log=print) -> dict:
    """One cell of step 1, pure given its readers: for each profile (PROFILES) beta solved on the training pairs (the
    fit half's flies, every odor) by R1 (`solve_part_beta`: the model's glomerulus part nearest the target; the
    target the dendrites' profile of that sizing for both profiles, R21), the held-out half read at its sizes (part
    1), the fit half read there too (R3: responders kept and index, `kept_fit_outside` where kept leaves the flies'
    interval, E205's `targets.kept_interval`, inclusive as E205's `part_held`), each odor way sized on its own half (s
    E205's size of that way, the profile and beta on the fit half's flies on the sizing half's odors, against the
    dendrites' profile of that half) and read on the other (part 2, E205's `odor_way_plan`), with its change error on
    the held-out half's flies on the other half's odors (R22, in no class; the one-size cell's at that way's size in
    `one_size_ways`), the PN dendrites' error and the boutons at the sizes (`cell_reader`, parts 3 and 4, against
    `own_cell`), E205's `passes`; beside in no class, the draft's rule (`solve_change_beta`) at the all-odor sizing,
    with its beta and held-out change error (R1); the change error on the held-out half of the one-size cell, of each
    profile and of each of the deals (`perms`, each its own beta by R1 against its dealt profile); "the profile adds"
    (`profile_adds`) for the dendrites' profile, and for (e) the terminals' against the dendrites' (R21: 'as well',
    under the one-size cell's, how many of the dendrites' deals it is under).

    Args:
        read: E205's `DendriteRead` of the cell's antennal lobe through `sized_traces` (read(term, flies, odors,
            index)).
        samples: term -> the noise-free samples (the same reader's `samples`).
        cell_reader: term -> `read_cell_sized`'s record.
        kind, tau: the subtraction and its time constant.
        s, s_ways: E205's sizes, all odors and per odor way ('A_to_B', 'B_to_A').
        profs: `cell_profiles`.
        perms: the deals (`cell_deals`).
        glomeruli: the 28; model_glomeruli: the port's.
        targets: E205's `targets_from_lock`.
        own_cell: E205's saved record of the antennal lobe without a term (its 'boutons' and 'dendrite_error').
        fw: the flies' windows (E205's `flies_windows`); halves: the dendrite flies' halves; oh: the odor halves.
    """
    def term(sz: float, prof: Optional[Mapping[str, float]], beta: float, label: str) -> SizedTerm:
        sizes = sizes_vector(sz, beta, prof or {}, model_glomeruli)
        return SizedTerm(kind, float(tau), sizes, label)

    def samples_at(sz: float, prof: Optional[Mapping[str, float]], label: str) -> Callable[[float], Mapping]:
        return lambda b: samples(term(sz, prof, b, label))

    def solve(sz: float, prof: Mapping[str, float], label: str, target: Mapping[str, float], odors=None) -> dict:
        b = solve_part_beta(samples_at(sz, prof, label), fw, halves['fit'], odors, target, beta_bounds(sz, prof))
        b['target'] = 'dealt' if label.startswith('deal_') else 'dendrites'
        return b

    def held_err(tm: SizedTerm) -> float:
        return change_error(samples(tm), fw, halves['held'])

    plan = E205.odor_way_plan(targets)
    one = term(s, None, 0.0, 'one_size')
    out = dict(kind=kind, tau=float(tau), s=float(s), s_ways=dict(s_ways), beta_rule=BETA_RULE,
               err_held_one_size=held_err(one), one_size_ways={}, profiles={})
    for wk, p in plan.items():
        out['one_size_ways'][wk] = dict(s=float(s_ways[wk]), err_other_half=change_error(
            samples(term(s_ways[wk], None, 0.0, 'one_size')), fw, halves['held'], oh[p['read_on']]))
    lo_k, hi_k = (float(v) for v in targets.kept_interval)
    for name in PROFILES:
        prof = profs['all'][name]
        b = solve(s, prof, name, profs['all']['dendrites'])
        tm = term(s, prof, b['beta'], name)
        held = read(tm, halves['held'], None, True)
        fit = read(tm, halves['fit'], None, True)
        kf = float(fit.get('kept', np.nan)) if fit.get('kept') is not None else np.nan
        ways = {}
        for wk, p in plan.items():
            x, y = p['size_on'], p['read_on']
            px = profs[x][name]
            bx = solve(s_ways[wk], px, f'{name}_{x}', profs[x]['dendrites'], oh[x])
            tx = term(s_ways[wk], px, bx['beta'], f'{name}_{x}')
            r = read(tx, halves['held'], oh[y], p['index_asked'])
            ways[wk] = dict(beta=bx, read=r, kept=r.get('kept', np.nan), index=r.get('index', np.nan),
                            err_other_half=change_error(samples(tx), fw, halves['held'], oh[y]))
        bc = solve_change_beta(samples_at(s, prof, name), fw, halves['fit'], None, beta_bounds(s, prof))
        beside = dict(rule=BETA_RULE_BESIDE, beta=bc, err_held=held_err(term(s, prof, bc['beta'], name)))
        pc = cell_reader(tm)
        pr = E205.passes(E205.part_held(held.get('kept', np.nan), held.get('index', np.nan), targets.kept_interval,
                                        targets.index_interval),
                         E205.part_odors({k: dict(kept=v['kept'], index=v['index']) for k, v in ways.items()}, plan),
                         E205.part_boutons(own_cell['boutons'], pc.get('boutons') or {}),
                         E205.part_dendrites(pc.get('dendrite_error'), own_cell['dendrite_error']))
        out['profiles'][name] = dict(beta=b, sizes=list(tm.sizes), held=held, fit=fit, kept_fit=kf,
                                     index_fit=fit.get('index', np.nan),
                                     kept_fit_outside=bool(not (np.isfinite(kf) and lo_k <= kf <= hi_k)),
                                     kept_interval=[lo_k, hi_k], odors=ways, passes=pr,
                                     dendrite_error=pc.get('dendrite_error'), boutons=pc.get('boutons'),
                                     err_held=held_err(tm), beside_change_error=beside)
        log(f"  {name}: beta {b['beta']:.4g} (bounds {b['bounds']}{', at the bound' if b['at_bound'] else ''}; "
            f"distance {b['distance_at_0']:.4f} at 0, {b['distance']:.4f}); passes {pr['passes']} ({pr['failed']}); "
            f"held change error {out['profiles'][name]['err_held']:.4f}; fit half kept {kf:.4f}"
            f"{' (outside the interval)' if out['profiles'][name]['kept_fit_outside'] else ''}")
    deals_out = []
    prof_d = profs['all']['dendrites']
    for k, perm in enumerate(perms):
        pk = dealt(prof_d, glomeruli, perm)
        b = solve(s, pk, f'deal_{k}', pk)
        deals_out.append(dict(k=k, perm=[int(i) for i in perm], beta=b['beta'], at_bound=b['at_bound'],
                              distance_at_0=b['distance_at_0'], distance=b['distance'], r_at_0=b['r_at_0'], r=b['r'],
                              err_held=held_err(term(s, pk, b['beta'], f'deal_{k}'))))
    out['deals'] = deals_out
    d = out['profiles']['dendrites']
    out['passes'] = bool(d['passes']['passes'])
    out['adds'] = profile_adds(d['err_held'], out['err_held_one_size'], [x['err_held'] for x in deals_out])
    t = out['profiles']['terminals']
    ta = profile_adds(t['err_held'], out['err_held_one_size'], [x['err_held'] for x in deals_out])
    out['terminals'] = dict(passes=bool(t['passes']['passes']), err_held=t['err_held'], err_held_dendrites=d['err_held'],
                            as_well=bool(np.isfinite(t['err_held']) and t['err_held'] <= d['err_held']),
                            under_one_size=ta['under_one_size'], deals_under=ta['deals_beaten'],
                            n_deals=ta['n_deals'], beta=t['beta']['beta'])
    return out


def deals_on_four_tests(*args, **kwargs) -> dict:
    """R25 (defined; coded only if a cell passes): where a cell passes, its 20 deals are read on E205's four tests.
    Each deal takes the same permutation of each sizing's profile (the all-odor sizing's and each odor way's sizing
    half's), its own beta by R1 (against its dealt profile of that sizing), and the cell's s. The count of deals that
    pass goes beside the letter, in no class, and changes no letter. Not coded before step 1 (R25: "It is defined here
    and coded only if a cell passes"); `step1_letter` records whether it is owed."""
    raise NotImplementedError('R25 is coded only once a cell passes (notes/E206_rulings.md, R25)')


LOBE_WHERE: Dict[str, Dict[str, str]] = {
    'fitted': dict(a='at the fitted antennal lobe', b='at the fitted antennal lobe'),
    'a3141': dict(a='at 3141 only', b='at the cell at 3141'),
}


def lobe_reading(cells: Mapping[str, Mapping], lobe: str) -> dict:
    """R20's reading at one antennal lobe, on its cells of `cells` (E205's `parse_cell`): 'a' where one or more cells
    pass with the dendrites' profile and the profile adds at every passing cell; 'b' where one or more pass and the
    profile does not add at one of them; None (no reading) where none passes."""
    keys = sorted(k for k in cells if E205.parse_cell(k)[0] == lobe)
    passing = [k for k in keys if cells[k].get('passes')]
    not_adding = [k for k in passing if not (cells[k].get('adds') or {}).get('adds')]
    reading = None if not passing else ('b' if not_adding else 'a')
    return dict(lobe=lobe, cells=keys, passing=passing, not_adding=not_adding, reading=reading)


def step1_letter(identity_ok: bool, returns_ok: bool, cells: Mapping[str, Mapping],
                 e_extra: Optional[Mapping] = None) -> dict:
    """The letter (R20, by antennal lobe): the first of (z) an identity fails (step 0's or a cell's one-size check;
    the cells already read are then reported in no class, R17), (d) the glomerulus part does not return in the
    flies, (c) no cell passes at either antennal lobe; else the fitted antennal lobe's reading (`lobe_reading`) where
    a cell passes there, (a) "at the fitted antennal lobe" or (b); else the reading at 3141, (a) "at 3141 only" or
    (b). Beside, always: the other antennal lobe's reading; every passing cell with its place among its 20 deals
    (`profile_adds`' deals_beaten and place); at every cell, passing or not, whether the profile adds; (e) the cells
    whose terminals' profile passes, does as well as the dendrites' own, is under the one-size cell's, and how many of
    the dendrites' deals it is under (R21), with `e_extra` (step 0's share, r and variance share, R11's two r); R25's
    deals on the four tests, owed where a cell passes (`deals_on_four_tests`)."""
    lobes = {a: lobe_reading(cells, a) for a in AL_OF_RECORD}
    every = {k: dict(lobe=E205.parse_cell(k)[0], passes=bool(c.get('passes')),
                     adds=bool((c.get('adds') or {}).get('adds')),
                     under_one_size=(c.get('adds') or {}).get('under_one_size'),
                     deals_beaten=(c.get('adds') or {}).get('deals_beaten'), place=(c.get('adds') or {}).get('place'))
             for k, c in sorted(cells.items())}
    passing = [dict(cell=k, **v) for k, v in every.items() if v['passes']]
    tm = {k: (c.get('terminals') or {}) for k, c in cells.items()}
    e = dict(terminals_pass=sorted(k for k, t in tm.items() if t.get('passes')),
             terminals_as_well=sorted(k for k, t in tm.items() if t.get('as_well')),
             terminals_under_one_size=sorted(k for k, t in tm.items() if t.get('under_one_size')),
             terminals_deals_under={k: t.get('deals_under') for k, t in sorted(tm.items())}, **dict(e_extra or {}))
    r25 = dict(owed=bool(passing), cells=[p['cell'] for p in passing],
               status=('owed: a cell passes; its 20 deals are read on the four tests by R25 (deals_on_four_tests), '
                       'coded now' if passing else 'not asked: no cell passes'))
    beside = dict(lobes=lobes, cells=every, passing=passing, e=e, r25=r25)
    if not identity_ok:
        return dict(letter='z', text=OUTCOMES['z'], in_no_class=sorted(cells), **beside)
    if not returns_ok:
        return dict(letter='d', text=OUTCOMES['d'], closes=CLOSES['d_or_c'], **beside)
    if not any(v['reading'] for v in lobes.values()):
        return dict(letter='c', text=OUTCOMES['c'], closes=CLOSES['d_or_c'], **beside)
    lobe = AL_OF_RECORD[0] if lobes[AL_OF_RECORD[0]]['reading'] else AL_OF_RECORD[1]
    other = AL_OF_RECORD[1] if lobe == AL_OF_RECORD[0] else AL_OF_RECORD[0]
    letter = lobes[lobe]['reading']
    closes = CLOSES['b'] if letter == 'b' else (CLOSES['a_fitted'] if lobe == 'fitted' else CLOSES['a_3141'])
    return dict(letter=letter, text=OUTCOMES[letter], lobe=lobe, where=LOBE_WHERE[lobe][letter],
                at_fitted=bool(lobe == 'fitted'), other_lobe=dict(lobe=other, reading=lobes[other]['reading']),
                closes=closes, **beside)


# ---------------------------------------------------------------------------
# the lock's readings of the recordings (R1's table, R11's two r, R23's profiles and bounds); new functions, so step
# 0's own functions and numbers stay as they are

R1_TABLE_WAYS: Tuple[str, ...] = ('fit_to_held', 'fit_A_to_held_B', 'fit_B_to_held_A')


def in_sample_coefficient(train: pd.DataFrame, test: pd.DataFrame, glomeruli: Sequence[str]) -> dict:
    """One row of R1's table, on the recordings: the line and the profile on the training pairs; the profile's
    coefficient solved in sample, c, by least squares of the training pairs' residuals on the profile at each pair's
    glomerulus, no intercept, the line held (the draft rule's analogue on the flies; RULING_CHOICES 'r1_table'); on
    the pairs left out the RMS error of the late values with the profile added at coefficient 1 (step 0's reading,
    `returns_way`'s rms_profile) and at c, each as % under the line's alone (higher is better)."""
    R = fit_rule(train)
    pv = profile(train, glomeruli).reindex(list(glomeruli)).to_numpy(dtype=float)
    gtr, gte = _unit_index(train, glomeruli), _unit_index(test, glomeruli)
    rtr, rte = residuals(train, R), residuals(test, R)
    den = float((pv[gtr] ** 2).sum())
    c = float((rtr * pv[gtr]).sum() / den) if den > 0 else np.nan
    e0, e1, ec = rms(rte), rms(rte - pv[gte]), rms(rte - c * pv[gte])
    pct = (lambda e: 100.0 * (e0 - e) / e0 if e0 > 0 else np.nan)
    return dict(n_train=int(len(train)), n_test=int(len(test)), coefficient=c, rms_rule=e0, rms_at_1=e1, rms_at_c=ec,
                lower_pct_at_1=pct(e1), lower_pct_at_c=pct(ec))


def r1_table(dend: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]], odor_halves: Mapping[str, Sequence[str]],
             glomeruli: Sequence[str]) -> Dict[str, dict]:
    """R1's table from the recordings alone (R23): `in_sample_coefficient` on the dendrites' fit half to the held-out
    half (every odor) and on the fit half's odor half A to the held-out half's B and B to A (`way_masks`)."""
    m = way_masks(dend, fly_halves, odor_halves)
    return {w: in_sample_coefficient(dend[m[w][0]], dend[m[w][1]], glomeruli) for w in R1_TABLE_WAYS}


def _r(x, y) -> float:
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    return float(np.corrcoef(x, y)[0, 1]) if len(x) > 2 and np.std(x) > 0 and np.std(y) > 0 else np.nan


def terminals_against_halves(dend: pd.DataFrame, orn: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]],
                             glomeruli: Sequence[str]) -> dict:
    """R11's two r beside, from the recordings alone (R23): Pearson r over the glomeruli of the terminals' profile
    (their eight flies, every odor) against the dendrites' fit half's profile and against their held-out half's
    (shrunk profiles, `profile`, 0 where a glomerulus has no pair, as step 0's r on the profiles; RULING_CHOICES
    'r11'); with all seven flies' (step 0's r_profiles) beside."""
    gl = list(glomeruli)
    po = profile(orn, gl).to_numpy(dtype=float)
    f = dend['fly'].astype(str)
    fit, held = f.isin(list(fly_halves['fit'])).to_numpy(), f.isin(list(fly_halves['held'])).to_numpy()
    return dict(r_fit=_r(po, profile(dend[fit], gl).to_numpy()), r_held=_r(po, profile(dend[held], gl).to_numpy()),
                r_all=_r(po, profile(dend, gl).to_numpy()), n_glomeruli=len(gl), what='shrunk profiles over the 28')


def cell_bounds(sizes: Mapping, profs: Mapping[str, Mapping[str, Mapping[str, float]]]) -> Dict[str, Dict[str, list]]:
    """A cell's beta bounds (R2, `beta_bounds`) per sizing and profile: 'all' at its s, each odor way's sizing half
    ('A', 'B', E205's ODOR_WAYS) at that way's s. The deals share the dendrites' 'all' bounds (a permutation keeps max
    |profile|). `sizes`: `cell_sizes`."""
    out = {'all': {n: [float(v) for v in beta_bounds(sizes['s'], profs['all'][n])] for n in PROFILES}}
    for x, y in E205.ODOR_WAYS:
        s = sizes['ways'][f'{x}_to_{y}']
        out[x] = {n: [float(v) for v in beta_bounds(s, profs[x][n])] for n in PROFILES}
    return out


def lock_profiles(dend: pd.DataFrame, orn: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]],
                  odor_halves: Mapping[str, Sequence[str]], glomeruli: Sequence[str],
                  sizes: Mapping[str, Mapping]) -> dict:
    """R23's block: the six profiles step 1 reads (`cell_profiles`: the dendrites' fit half's and the terminals', on
    every odor and on each odor half), their largest entries (max |profile|), each cell's bounds (`cell_bounds`), and
    the flies' and odors' halves they were made on; JSON-rounded, as step 1 compares them (`check_lock_profiles`)."""
    profs = _json_round(cell_profiles(dend, orn, fly_halves['fit'], odor_halves, glomeruli))
    return dict(cell_profiles=profs,
                max_abs={k: {n: float(max(abs(float(x)) for x in p.values())) for n, p in v.items()}
                         for k, v in profs.items()},
                bounds={c: cell_bounds(sz, profs) for c, sz in sizes.items()},
                fly_halves={k: list(v) for k, v in fly_halves.items()},
                odor_halves={k: list(v) for k, v in odor_halves.items()})


def recordings_for_lock(step0: Mapping, sizes: Mapping[str, Mapping], table: Optional[pd.DataFrame] = None) -> dict:
    """What the lock holds from the recordings alone (R23): the profiles and bounds (`lock_profiles`), R1's table
    (`r1_table`) and R11's two r (`terminals_against_halves`), on step 0's glomeruli, the dendrites' fly halves and the
    odor halves step 0 recorded, from the window tables of record (sha256 checked)."""
    gl = list(step0['glomeruli'])
    t = read_tables()[0] if table is None else table
    dend, orn = read_pairs(STAGE, gl, t), read_pairs(STAGE_BESIDE, gl, t)
    fh = step0['stages'][STAGE]['fly_halves']
    oh = step0['odor_halves']
    return dict(profiles=lock_profiles(dend, orn, fh, oh, gl, sizes), r1_table=r1_table(dend, fh, oh, gl),
                r11=terminals_against_halves(dend, orn, fh, gl))


def check_lock_profiles(lock: Mapping, profs: Mapping, fly_halves: Mapping[str, Sequence[str]],
                        odor_halves: Mapping[str, Sequence[str]]) -> dict:
    """R23: step 1's profiles (`cell_profiles` made again on step 1's flies) must be the lock's, exactly after a JSON
    round trip, and made on the lock's flies' and odors' halves; RuntimeError otherwise (step 1 stops before any
    read). Returns the lock's profiles."""
    blk = lock.get('profiles') or {}
    if not blk.get('cell_profiles'):
        raise RuntimeError('R23: the lock holds no profiles')
    fh = {k: list(v) for k, v in fly_halves.items() if k in ('fit', 'held')}
    if fh != {k: list(v) for k, v in blk['fly_halves'].items() if k in ('fit', 'held')}:
        raise RuntimeError(f"R23: step 1's flies' halves {fh} are not the lock's {blk['fly_halves']}")
    if {k: list(v) for k, v in odor_halves.items()} != blk['odor_halves']:
        raise RuntimeError(f"R23: step 1's odor halves are not the lock's")
    mine = _json_round(profs)
    if mine != blk['cell_profiles']:
        bad = [f'{k}.{n}' for k in blk['cell_profiles'] for n in blk['cell_profiles'][k]
               if (mine.get(k) or {}).get(n) != blk['cell_profiles'][k][n]]
        raise RuntimeError(f'R23: the profiles made again are not the lock\'s ({bad or "keys differ"}): step 1 stops')
    return blk['cell_profiles']


def check_lock_bounds(lock: Mapping, cell: str, sizes: Mapping, profs: Mapping) -> None:
    """R23: a cell's sizes (E205's, as its identity check read them) and bounds must be the lock's; RuntimeError
    otherwise."""
    want = (lock.get('e205_sizes') or {}).get(cell)
    if _json_round(dict(s=sizes['s'], ways=dict(sizes['ways']))) != want:
        raise RuntimeError(f"R23: {cell}'s sizes {sizes} are not the lock's {want}")
    b = _json_round(cell_bounds(sizes, profs))
    if b != lock['profiles']['bounds'][cell]:
        raise RuntimeError(f"R23: {cell}'s bounds {b} are not the lock's {lock['profiles']['bounds'][cell]}")


# ---------------------------------------------------------------------------
# the open points (the entry leaves these; each with its options, the draft, a recommendation and step 0's numbers)

def _opt(option: str, means: str) -> dict:
    return dict(option=option, means=means)


OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='beta_rule', point="'beta is one number, solved on the training pairs by a rule in the lock'",
         draft='a', constants='BETA_RULE, solve_beta, BETA_GRID_N, BETA_RTOL',
         options=[_opt("a: the beta in its bounds of least RMS error of the model's change from early to late on the "
                       "training pairs (the fit half's flies, every odor; each odor way: the fit half's flies on the "
                       "sizing half's odors), read as the dendrites were (CHANGE_READ); a grid of 21 values over the "
                       'bounds, then golden section to 1e-3 of their width; ties to the smallest |beta|',
                       "the measure 'the profile adds' reads, on the training pairs only; about 31 port runs a "
                       'solve, about 800 a cell (0.43 s each on hal)'),
                  _opt("b: the same on the model's late values instead of its change",
                       "the late values carry the curve's level as well as the fall"),
                  _opt("c: beta by least squares of the model's glomerulus mean residuals (its late on its early, the "
                       "common rule) on the flies' profile, linearised at beta 0 (one finite difference)",
                       'two port runs a solve; assumes the model responds linearly in beta'),
                  _opt("d: beta to the fit half's responders kept by glomerulus", 'a count, a step function of beta')],
         recommendation='a'),
    dict(id='beta_bounds', point="beta's bounds (the entry names none; 'not under 0' clips each size)",
         draft='a', constants='BETA_BOUND, beta_bounds',
         options=[_opt('a: [-B, B], B = 2 s / max |profile| over the 28 (no size moves by more than 2 s); a beta at a '
                       "bound is recorded 'at the bound' and stands", 'both signs; the expected sign is negative '
                       '(larger sizes where the dendrites fall more than the rule)'),
                  _opt('b: [-B, 0] only, the sign fixed in advance', 'excludes a profile read the wrong way round'),
                  _opt('c: B = 1 s / max |profile|', 'narrower: no glomerulus above 2 s or clipped beyond 0')],
         recommendation='a'),
    dict(id='s_fixed', point="'s is E205's size, solved to the fit half's responders kept'",
         draft='a', constants='cell_sizes',
         options=[_opt("a: s fixed at E205's saved size of the cell (all odors; each odor way its own saved size), "
                       "beta alone solved; the fit half's responders kept at the solved beta recorded beside",
                       "the entry's words; the kept may move off E205's target with beta"),
                  _opt("b: s re-solved to the fit half's responders kept at each beta (E205's solve_single)",
                       'two numbers solved jointly; about ten times the port runs')],
         recommendation='a'),
    dict(id='change_read', point="'the model's change from early to late, read as the dendrites were'",
         draft='a', constants='CHANGE_READ, change_error',
         options=[_opt("a: E205's noise-free samples (model_samples: each read pair's early and late read times, the "
                       "curve set on the cell's own lab window), late less early, against the flies' trial means, "
                       'RMS over the pairs pooled', "the flies' values already carry their noise; adding the model's "
                       'would add a near-constant to every error'),
                  _opt("b: the median over E205's eight noise draws of the same RMS", 'the reading the kept and index '
                       'take; noisier in beta')],
         recommendation='a'),
    dict(id='min_pairs', point='the minimum read pairs or early responders for a glomerulus to enter the profile',
         draft='a', constants='SHRINK_K',
         options=[_opt("a: none: every glomerulus with a training pair enters, shrunk by n / (n + 5); none takes 0 (the "
                       "entry's)", 'thin glomeruli are shrunk, not dropped'),
                  _opt('b: at least 5 training pairs, else 0', 'drops the thinnest glomeruli'),
                  _opt('c: at least 5 early responders (above 2) among the training pairs, else 0',
                       'drops glomeruli that rarely respond on the fit half')],
         recommendation='a', step0_keys=['few_pairs_fit', 'few_responders_fit']),
    dict(id='odor_halves', point="whether the odor halves are E205's",
         draft='a', constants="E205's odor_halves",
         options=[_opt("a: E205's halves (kcq.population_fit.split_halves(17, 1, 0); A: 2h, pa, 2-but, eb, ep, t2h, "
                       "1-6ol, ms), for step 0's ways and step 1's odor ways", "the same halves as E205's targets and "
                       'its odor test'),
                  _opt('b: new halves drawn for E206', 'breaks the tie to E205\'s targets on each half')],
         recommendation='a'),
    dict(id='fly_halves', point="the flies' halves of each stage",
         draft='a', constants="E196's stage_halves",
         options=[_opt("a: E196's (E136's split_halves(n, 1, 0)) at each stage: the dendrites' fit half 2023-06-24/1, "
                       "2023-07-19/1, 2023-07-19/2 (E205's), the ORN terminals' their own", 'one rule for both stages'),
                  _opt("b: the terminals' four ways on every pair of all eight flies, the flies' ways skipped",
                       'the terminals have no fit half of record')],
         recommendation='a'),
    dict(id='deal_form', point="'2,000 deals of the profile to other glomeruli'",
         draft='a', constants='deals, DEAL_SEED',
         options=[_opt('a: permutations of the 28 (a glomerulus may keep its own value), seeded per stage and way',
                       'the usual permutation null; a deal that fixes every glomerulus has chance 1 / 28!'),
                  _opt('b: derangements (no glomerulus keeps its own value)', "'to other glomeruli' read strictly")],
         recommendation='a'),
    dict(id='returns_strict', point="'under the rule's alone and under the 5th percentile of 2,000 deals'",
         draft='a', constants='DEAL_PERCENTILE, returns_way',
         options=[_opt("a: strictly under both; the 5th percentile by numpy's linear interpolation", 'as written'),
                  _opt('b: the share of deals at or under it below 0.05', 'a p-value form; nearly the same')],
         recommendation='a'),
    dict(id='share_null', point="the share's null (the probe's 'glomeruli permuted')",
         draft='a', constants='share_null, N_SHARE_NULL, SHARE_NULL_SEED',
         options=[_opt("a: each fly's glomerulus labels dealt among its own glomeruli, the residuals the line's on every "
                       'pair, 2,000 seeded (the probe drew 500)', "keeps each fly's pairs per glomerulus"),
                  _opt('b: labels permuted over all pairs', 'mixes flies; a looser null')],
         recommendation='a'),
    dict(id='agreement', point="'the between-stage agreement over 1,000 resamples of the flies'",
         draft='a', constants='stage_agreement, RESAMPLE_SEED',
         options=[_opt("a: Pearson r over the 28 of each stage's glomerulus mean residuals (unshrunk, each stage's line "
                       'on all its pairs; the probe\'s 0.63); its median and 2.5th to 97.5th percentile over 1,000 '
                       'resamples of the flies with replacement at both stages, each its own line; the terminals\' '
                       "share of the variance of the dendrites' means by a line over the glomeruli",
                       'the shrunk profiles\' r beside'),
                  _opt('b: the same on the shrunk profiles', 'the profiles step 1 reads')],
         recommendation='a'),
    dict(id='controls', point='what the three controls decide',
         draft='a', constants='stage_part, planted_control',
         options=[_opt("a: reported only: (d) rests on the four ways under the line alone; the controls say whether "
                       'the part is the sampling times, the line\'s shape, or within reach of the reading',
                       'the stop rules as the entry gives them'),
                  _opt('b: step 1 runs only if the part also returns in all four ways under the cubic rule and with '
                       'sample-time terms', 'a stricter stop rule')],
         recommendation='a', step0_keys=['controls']),
    dict(id='time_rule', point="'sample-time terms'",
         draft='a', constants="RULES 'time', design",
         options=[_opt("a: the line with t, t^2, t^3, t x early and t^2 x early, t the pair's early sample time less its "
                       "mean over the training pairs (the probe's)", 'the early sample on the rise'),
                  _opt("b: also the late sample time's terms", 'more terms, little data for them')],
         recommendation='a'),
    dict(id='curved_rule', point="'a curved rule in place of the line'",
         draft='a', constants='CUBIC_DEGREE',
         options=[_opt('a: a cubic in early by least squares (the probe\'s)', ''),
                  _opt('b: a quadratic', ''), _opt('c: an isotonic rule', 'no extrapolation to the pairs left out')],
         recommendation='a'),
    dict(id='planted', point="'a planted profile of the size found'",
         draft='a', constants='planted_control, N_PLANTS, PLANT_SEED',
         options=[_opt("a: 200 seeded sets of pairs with the glomerulus part out of them (the line's value at each "
                       "pair's early value plus a residual dealt within its fly), read with nothing planted and with "
                       'the found glomerulus means (the line on every pair, unshrunk) dealt to other glomeruli and '
                       "added, at the size found (scale 1, of record) and at the size beyond the null (scaled to the "
                       "found share less the null's median, beside); the share that return in each way and in all "
                       'four', "the reading's false return and its power at the size found"),
                  _opt('b: one plant', 'one bool, no rate'),
                  _opt("c: the found means taken out of the data in sample and dealt back", 'taking the means out in '
                       'sample makes the halves anti-correlated (with nothing planted every deal beat the profile in '
                       "a dry run), so it has no honest null"),
                  _opt("d: a normal profile with the found means' SD", 'the size without the found shape')],
         recommendation='a', step0_keys=['controls.planted']),
    dict(id='exact', point="what 'returns exactly' means where floats differ",
         draft='a', constants='IDENTITY_TOL',
         options=[_opt("a: bit for bit (0), under numpy's X86_V3 kernels (E205's rule): the reader identity on every "
                       "value of E205's lock's flies block on the 28 and its 1,075 pairs; the cell identity on the "
                       'held-out half\'s eight draws, each odor way\'s draws, the PN dendrites\' error and every '
                       "wiring's bouton reading, and the traces beside", "E205's identity (i) and step 1 ran on viki "
                       'under the same kernels'),
                  _opt("b: within 1e-12 (E205's READER_TOL)", 'admits last-bit differences between hosts')],
         recommendation='a', step0_keys=['identities']),
    dict(id='cell_identities', point="'each one-size cell returns E205's saved cell exactly'",
         draft='a', constants='cell_identity, IDENTITY_CELL',
         options=[_opt("a: step 0 checks one saved cell (fitted_rise_tau1, E205's nearest term); step 1 checks each of "
                       "its eight cells' one-size readings against E205's saved before any new read, and a failure "
                       "is (z)", 'every cell read on a port shown to be E205\'s'),
                  _opt('b: all eight in step 0', 'eight port checks before the lock; no new read either way')],
         recommendation='a'),
    dict(id='profile_ways', point="the profile and beta on the odor ways of 'a cell passes'",
         draft='a', constants='cell_profiles',
         options=[_opt("a: each way's profile and beta on the fit half's flies on the sizing half's odors, s that way's "
                       "E205 size; read on the held-out half's flies on the other half's odors", "as E205 sized each "
                       'way'),
                  _opt("b: the all-odor profile and beta on both ways, only s changes", 'the profile then saw the odors '
                       'it is read on')],
         recommendation='a'),
    dict(id='terminal_pairs', point="'the ORN terminals' [profile] from their eight flies'",
         draft='a', constants='cell_profiles',
         options=[_opt("a: on every pair of the eight ORN flies (every odor for the held-out half; the sizing half's "
                       'odors on each odor way)', 'other flies than the dendrites\', so no pair is shared'),
                  _opt("b: on the ORN terminals' own fit half", 'fewer pairs')],
         recommendation='a'),
    dict(id='letter_b_a', point="(b) and (a) when several cells pass",
         draft='a', constants='step1_letter',
         options=[_opt("a: (a) where any passing cell's profile adds; (b) where cells pass and none adds; (a) at the "
                       'fitted antennal lobe where such a cell is there, else at 3141 only',
                       "'the first that applies' read cell by cell"),
                  _opt('b: (b) as soon as one passing cell does not add', 'the order read literally')],
         recommendation='a'),
    dict(id='e_reading', point="(e): 'whether their profile does as well as the dendrites' own'",
         draft='a', constants='classify_sized_cell',
         options=[_opt("a: per cell, the terminals' profile's change error on the held-out half at or under the "
                       "dendrites' profile's, and whether its cell passes; with step 0's share, r and variance share",
                       ''),
                  _opt("b: the terminals' profile also against the 20 deals", 'twenty more solves a cell')],
         recommendation='a'),
    dict(id='both_left_out', point="'the flies-and-odors-both-left-out ways go beside'",
         draft='a', constants='WAYS_BESIDE',
         options=[_opt('a: read in step 0 on the recordings beside (four ways), not in step 1', 'no extra port runs'),
                  _opt("b: also step 1's change error on the held-out flies' other odor half, beside", '')],
         recommendation='a'),
)


def open_points_record(step0: Optional[Mapping]) -> List[dict]:
    """The open points with step 0's numbers where it bears on them."""
    out = []
    for p in OPEN_POINTS:
        q = dict(p)
        if step0:
            d = step0['stages'][STAGE]
            if p['id'] == 'min_pairs':
                q['step0'] = dict(few_pairs_fit=d['few_pairs_fit'], few_responders_fit=d['few_responders_fit'])
            elif p['id'] == 'controls':
                q['step0'] = dict(
                    cubic=dict(n_returned=d['rules']['cubic']['n_returned'], share=d['rules']['cubic']['share']),
                    time=dict(n_returned=d['rules']['time']['n_returned'], share=d['rules']['time']['share']),
                    planted_all_four=step0['controls']['planted']['all_four_share'])
            elif p['id'] == 'planted':
                pl = step0['controls']['planted']
                q['step0'] = dict(scales=pl['scales'], all_four_share=pl['all_four_share'],
                                  false_all_four_share=pl['false_all_four_share'],
                                  by_plant={k: dict(all_four_share=v['all_four_share'],
                                                    returned_share=v['returned_share'])
                                            for k, v in pl['by_plant'].items()})
            elif p['id'] == 'exact':
                q['step0'] = {k: dict(holds=v.get('holds'), max_abs_diff=v.get('max_abs_diff'))
                              for k, v in (step0.get('identities') or {}).items() if isinstance(v, dict)}
            elif p['id'] == 'agreement':
                a = step0['agreement']
                q['step0'] = dict(r=a['r'], r_profiles=a['r_profiles'], resamples=a['resamples'],
                                  variance_share=a['variance_share'])
            elif p['id'] == 'beta_bounds':
                pf = [r['profile_fit'] for r in d['glomeruli']]
                q['step0'] = dict(max_abs_profile_fit=float(np.max(np.abs(pf))))
        out.append(q)
    return out


# ---------------------------------------------------------------------------
# the rulings (R1 to R25, verbatim in experiments/E206_rulings.json from the shared directory's notes/E206_rulings.md)

# R1 to R22 rule the open points in their order; R23 to R25 are new
NEW_RULINGS: Tuple[str, ...] = ('profiles_in_lock', 'compute', 'deals_on_tests')
RULING_IDS: Tuple[str, ...] = tuple(p['id'] for p in OPEN_POINTS) + NEW_RULINGS
K_STANDS = 'stands as drafted'
K_ADDITION = 'stands with an addition'
K_REPLACED = 'replaced'
K_NEW = 'new'
RULING_KIND_COUNTS: Dict[str, int] = {K_STANDS: 15, K_ADDITION: 5, K_REPLACED: 2, K_NEW: 3}   # the note's count
RULINGS_PROVENANCE = f'(ruled by {RULINGS_PLANNER})'

# where a ruling left a choice, the reading taken: each keeps step 0's numbers unchanged (no function step 0 calls is
# changed; the lock's new readings of the recordings are new functions)
RULING_CHOICES: Dict[str, str] = {
    'r1_rows': ("R1: the model's training pairs are the flies' read pairs (n_read > 0) of the fit half's flies on the "
                "sizing's odors whose noise-free samples are finite, the pairs `change_error` reads (`model_rows`)"),
    'r1_r': ("R1: 'r between the model's part and the target' is Pearson's r over the glomeruli the training pairs "
             "hold, one value per glomerulus (the model's unshrunk mean against the target's value), not weighted by "
             'pairs (`part_distance`)'),
    'r1_beside': ("R1: the draft's rule beside solves on the same grid and term labels as R1's solve (so the grid's "
                  'port runs are shared), at the all-odor sizing of both profiles (`solve_change_beta`)'),
    'r1_table': ("R1's table: the coefficient solved in sample is the least-squares coefficient of the training pairs' "
                 'residuals (the line fitted on the training pairs, held) on the profile at each pair\'s glomerulus, '
                 "no intercept, as the planner's probe computed it (`in_sample_coefficient`)"),
    'r3_interval': ("R3: 'leaves 0.739 to 0.854' is read against E205's lock's interval of responders kept on the 28 "
                    "(targets.kept_interval, 0.7391 to 0.8542), inclusive as E205's part_held reads it, at the "
                    'all-odor sizing of each profile'),
    'r11': ("R11: the two r are on the shrunk profiles over all 28 glomeruli, 0 where a glomerulus has no pair, as "
            "step 0's r on the profiles (0.618) is (`terminals_against_halves`)"),
    'place': ("R20: a passing cell's place among its 20 deals is 1 + the deals whose held-out change error is at or "
              "under the profile's (1, best, to 21), beside deals_beaten (strictly under, as 'the profile adds')"),
    'r20_where': ("R20: (b) is named by the antennal lobe that gives the letter ('at the fitted antennal lobe' or 'at "
                  "the cell at 3141'), as (a) is ('at the fitted antennal lobe', 'at 3141 only')"),
    'r21': ("R21: the terminals' 'under the one-size cell's' and 'how many of the dendrites' 20 deals it is under' are "
            "strict, as 'the profile adds' is; 'as well' stays at or under, as drafted"),
    'r22': ("R22: the one-size cell of each odor way is at that way's E205 size, read on the held-out half's flies on "
            "the other half's odors, as the sized cells of that way are"),
    'r23_check': ("R23: step 1 makes the six profiles again and stops before any read unless they equal the lock's "
                  "exactly after a JSON round trip, on the lock's flies' and odors' halves; each cell's sizes and "
                  'bounds are checked against the lock\'s before its read (`check_lock_profiles`, '
                  '`check_lock_bounds`)'),
    'r24_rss': ("R24: each step-1 process logs its resident memory (VmRSS) and peak (VmHWM) once the stage's build "
                'has ended, after its identity check and at its end, and records them in its cell record'),
    'r25': ("R25: `deals_on_four_tests` is a stub that raises; step 1's letter records whether it is owed (a cell "
            'passes), and nothing calls it before then'),
    'final_lock': ("the final lock is made from the committed draft (ed59c75) without a second draft: its step 0 "
                   "record must equal the draft's, and the draft's sha256 is recorded in it"),
}


def _ruling_kind(text: str) -> str:
    head = text.split('**')[1] if text.count('**') >= 2 else ''
    if head.startswith('New:'):
        return K_NEW
    if 'replaced' in head:
        return K_REPLACED
    if 'stands, with' in head:
        return K_ADDITION
    return K_STANDS


def rulings_from_note(text: str) -> List[dict]:
    """The rulings as the note gives them (its '## The rulings' section, up to the first '---'): one per 'R<n>. '
    block, its text verbatim (the block's lines, trailing blank lines dropped), its number, the id it rules (R1 to R22
    the open points in order, R23 to R25 NEW_RULINGS) and its kind (`_ruling_kind`). ValueError if the section, a
    number or an id does not match."""
    import re
    lines = text.splitlines()
    try:
        i0 = next(i for i, l_ in enumerate(lines) if l_.strip() == '## The rulings')
    except StopIteration:
        raise ValueError("no '## The rulings' section")
    i1 = next((i for i in range(i0 + 1, len(lines)) if lines[i].strip() == '---'), len(lines))
    blocks: List[List[str]] = []
    for l_ in lines[i0 + 1:i1]:
        if re.match(r'^R\d+\. ', l_):
            blocks.append([l_])
        elif blocks:
            blocks[-1].append(l_)
    out = []
    for b in blocks:
        while b and not b[-1].strip():
            b.pop()
        t = '\n'.join(b)
        n = int(re.match(r'^R(\d+)\. ', t).group(1))
        if not 1 <= n <= len(RULING_IDS):
            raise ValueError(f'R{n}: not a ruling of E206')
        rid = RULING_IDS[n - 1]
        if n <= len(OPEN_POINTS) and not t.startswith(f'R{n}. **{rid}:'):
            raise ValueError(f'R{n} does not rule {rid}')
        out.append(dict(id=rid, number=n, kind=_ruling_kind(t), ruling=t))
    if [r['number'] for r in out] != list(range(1, len(RULING_IDS) + 1)):
        raise ValueError(f"the note's rulings are {[r['number'] for r in out]}, not R1 to R{len(RULING_IDS)}")
    return out


def _is_ancestor(commit: str) -> bool:
    """Whether `commit` names a commit of this repository that HEAD contains (git merge-base --is-ancestor)."""
    import subprocess
    r = subprocess.run(['git', 'merge-base', '--is-ancestor', str(commit), 'HEAD'], cwd=H.HERE, capture_output=True,
                       text=True)
    return r.returncode == 0


def rulings_note_path() -> Optional[Path]:
    """The shared directory's notes/E206_rulings.md, None where the shared directory is not on hand."""
    try:
        return H.shared_dir() / RULINGS_NOTE
    except FileNotFoundError:
        return None


def read_rulings(path: Optional[Path] = None, note: Optional[Path] = None, check_note: bool = True) -> dict:
    """The rulings (experiments/E206_rulings.json): R1 to R25 by number with their ids (RULING_IDS), kinds counted as
    the note counts them (RULING_KIND_COUNTS), every ruling but those that stand as drafted naming the commit of the
    code that implements it (a commit HEAD contains), the note's sha256 the one saved (RULINGS_NOTE_SHA256), the
    planner and the provenance line; with `check_note`, where the note is on hand, its sha256 and every ruling's text
    equal to the note's (`rulings_from_note`). RuntimeError otherwise."""
    path = RULINGS_COPY if path is None else Path(path)
    if not path.exists():
        raise RuntimeError(f'{path.name} is missing: the open points await their rulings')
    r = json.loads(path.read_text())
    rs = sorted(r.get('rulings') or [], key=lambda x: int(x.get('number', 0)))
    if [x.get('number') for x in rs] != list(range(1, len(RULING_IDS) + 1)) or \
            [x.get('id') for x in rs] != list(RULING_IDS):
        raise RuntimeError(f'{path.name}: the rulings are not R1 to R{len(RULING_IDS)} on {list(RULING_IDS)}')
    kinds = {k: sum(x.get('kind') == k for x in rs) for k in RULING_KIND_COUNTS}
    if kinds != RULING_KIND_COUNTS or any(x.get('kind') not in RULING_KIND_COUNTS for x in rs):
        raise RuntimeError(f'{path.name}: kinds {kinds}, not the note\'s {RULING_KIND_COUNTS}')
    bad = [x['id'] for x in rs if x['kind'] != K_STANDS and not x.get('code')]
    if bad:
        raise RuntimeError(f'{path.name}: rulings that change the code without naming its commit: {bad}')
    unknown = sorted({str(x['code']) for x in rs if x.get('code') and not _is_ancestor(str(x['code']))})
    if unknown:
        raise RuntimeError(f'{path.name}: code commits HEAD does not contain: {unknown}')
    if (r.get('note') or {}).get('sha256') != RULINGS_NOTE_SHA256:
        raise RuntimeError(f"{path.name}: the note's sha256 is not {RULINGS_NOTE_SHA256}")
    if r.get('planner') != RULINGS_PLANNER or r.get('provenance') != RULINGS_PROVENANCE:
        raise RuntimeError(f'{path.name}: the planner or the provenance line is not the rulings\'')
    if check_note:
        note = rulings_note_path() if note is None else Path(note)
        if note is not None and note.exists():
            if _P()._sha256_file(note) != RULINGS_NOTE_SHA256:
                raise RuntimeError(f'{note}: sha256 is not the saved note\'s {RULINGS_NOTE_SHA256}')
            want = {x['id']: x for x in rulings_from_note(note.read_text())}
            diff = [x['id'] for x in rs if x['ruling'] != want[x['id']]['ruling'] or x['kind'] != want[x['id']]['kind']]
            if diff:
                raise RuntimeError(f'{path.name}: rulings not verbatim from the note: {diff}')
    return r


def rulings_record(r: Mapping) -> Dict[str, dict]:
    """The lock's `rulings`: every ruling by id (`read_rulings`' record), its text verbatim, with the note and the
    planner."""
    return {x['id']: dict(x, note=RULINGS_NOTE, planner=RULINGS_PLANNER) for x in r['rulings']}


# ---------------------------------------------------------------------------
# step 0's part

def step0_record(log=print, identities: bool = True) -> dict:
    """Step 0 (no term cell, no profile and no deal on the model): both stages (`stage_part`), their agreement
    (`stage_agreement`), the controls (the cubic and sample-time rules in `stage_part`; `sample_times`;
    `planted_control` on the dendrites), the identities (`identity_reader`, `identity_cell`; skipped with
    `identities` False), the letter (`step0_letter`) and the checks against the planner's probes."""
    E205.require_kernels()
    gl = shared28()
    tables, sha = read_tables()
    oh = E205.odor_halves()
    pairs = {s: read_pairs(s, gl, tables) for s in STAGES}
    stages = {}
    for s in STAGES:
        t0 = time.time()
        stages[s] = stage_part(s, pairs[s], gl, oh, log)
        log(f"{s}: {stages[s]['n_pairs']} pairs, {stages[s]['n_flies']} flies; share {stages[s]['share']:.4f} (null "
            f"median {stages[s]['share_null']['median']:.4f}); returns {stages[s]['n_returned']} of 4 "
            f"({time.time() - t0:.0f} s)")
    ag = stage_agreement(pairs[STAGE], pairs[STAGE_BESIDE], gl, rng=_seed(RESAMPLE_SEED))
    md, mo = mean_residuals(pairs[STAGE], 'time'), mean_residuals(pairs[STAGE_BESIDE], 'time')
    jt = pd.concat([md.rename('pn'), mo.rename('orn')], axis=1).reindex(gl).dropna()
    log(f"agreement: r {ag['r']:.3f} (resamples {ag['resamples']['lo']:.3f} to {ag['resamples']['hi']:.3f}); "
        f"variance share {ag['variance_share']:.3f}")
    t0 = time.time()
    sc = planted_scales(stages[STAGE]['share'], stages[STAGE]['share_null']['median'])
    planted = planted_control(pairs[STAGE], stages[STAGE]['fly_halves'], oh, gl, sc)
    log(f"planted: all four ways return on {planted['all_four_share']:.3f} of {planted['n_plants']} plants of the size "
        f"found ({planted['by_plant']['beyond_null']['all_four_share']:.3f} at the size beyond the null, scale "
        f"{sc['beyond_null']:.3f}); with nothing planted on {planted['false_all_four_share']:.3f} "
        f"({time.time() - t0:.0f} s)")
    controls = dict(
        sample_times=dict(sample_times(pairs[STAGE], pairs[STAGE_BESIDE], gl),
                          share=dict({s: stages[s]['rules']['time']['share'] for s in STAGES}),
                          n_returned={s: stages[s]['rules']['time']['n_returned'] for s in STAGES},
                          agreement_r=float(jt.corr().iloc[0, 1]) if len(jt) > 2 else np.nan),
        curved=dict(share={s: stages[s]['rules']['cubic']['share'] for s in STAGES},
                    n_returned={s: stages[s]['rules']['cubic']['n_returned'] for s in STAGES},
                    split_rho={s: stages[s]['rules']['cubic']['split_rho'] for s in STAGES}),
        planted=planted)
    ids = None
    if identities:
        ids = dict(reader=identity_reader(e205_lock(), log))
        ids['cell'] = identity_cell(IDENTITY_CELL, log)
        ids['holds'] = bool(ids['reader']['holds'] and ids['cell']['holds'])
    letter = step0_letter(ids['holds'] if ids else None, stages[STAGE]['returns'])
    e = dict(share_dendrites=stages[STAGE]['share'], share_terminals=stages[STAGE_BESIDE]['share'],
             terminals_return=stages[STAGE_BESIDE]['returns'], terminals_n_returned=stages[STAGE_BESIDE]['n_returned'],
             agreement_r=ag['r'], variance_share=ag['variance_share'])
    rec = dict(part='step0', experiment=EXPERIMENT, script=SCRIPT, glomeruli=gl, odor_halves=oh,
               window_tables_sha256=sha, stages=stages, agreement=ag, controls=controls, identities=ids,
               letter=letter, e_beside=e, numpy_kernels=E205.numpy_kernels())
    rec['quoted_checks'] = quoted_checks(rec)
    return rec


def part_step0(log=print, identities: bool = True) -> dict:
    """Step 0 under E205's kernel rule: step0.json and step0_glomeruli.csv (the dendrites' and the terminals'
    per-glomerulus tables) in results/E206_fall_by_glomerulus/, with the code's commits. Refused once a step-1 output
    exists."""
    E205.require_kernels()
    P = _P()
    found = step1_written()
    if found:
        raise PermissionError(f'step-1 outputs exist ({found[:3]}): step 0 comes first')
    t0 = time.time()
    rec = step0_record(log, identities)
    rec.update(host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
    P._write_json(out_dir() / STEP0_NAME, rec)
    rows = []
    for s in STAGES:
        for r in rec['stages'][s]['glomeruli']:
            rows.append(dict(stage=s, **r))
    pd.DataFrame(rows).to_csv(out_dir() / STEP0_GLOMERULI_NAME, index=False)
    log(f"step 0: letter {rec['letter']['letter']}; {rec['letter']['text']}; wrote {out_dir() / STEP0_NAME}")
    return rec


# ---------------------------------------------------------------------------
# the lock

def step1_written() -> List[str]:
    """Any step-1 output already in results/ (the final lock comes before them)."""
    return sorted(str(p) for p in out_dir().glob('step1*'))


def definitions() -> dict:
    """The entry's definitions as the lock states them."""
    return dict(
        pairs=dict(what="E196's read pairs (a1's rule: two or more repeats holding both samples) on the 28 shared "
                        'glomeruli (E135\'s), in noise units, from the shared directory\'s window tables (trial means '
                        "over the read repeats), by E205's flies_windows", window_tables_sha256=WINDOW_TABLES_SHA256,
                   stages=list(STAGES), stage_of_record=STAGE, criterion=CRITERION),
        rule=dict(what='late = a x early - b, by least squares on the training pairs', kind=RULE_OF_RECORD),
        profile=dict(what="each glomerulus's mean residual from the common rule on the training pairs, shrunk by "
                          'n / (n + 5), n its training pairs; a glomerulus with none takes 0', k=SHRINK_K),
        returns=dict(what='on the pairs left out, the RMS error of the late values with the profile added is under the '
                          "rule's alone and under the 5th percentile of 2,000 deals of the profile to other glomeruli",
                     ways=list(WAYS), ways_beside=list(WAYS_BESIDE), n_deals=N_DEALS, percentile=DEAL_PERCENTILE,
                     seeds=f'default_rng([{DEAL_SEED}, stage index in {list(STAGES)}, way index in '
                           f'{list(WAYS + WAYS_BESIDE)}])'),
        share=dict(what="the glomeruli's share of the residual of late on early in sample, against the labels "
                        'permuted within fly', n_null=N_SHARE_NULL, seed=f'default_rng([{SHARE_NULL_SEED}, stage '
                                                                          'index])'),
        agreement=dict(n_resamples=N_RESAMPLES, ci=list(AGREEMENT_CI), seed=f'default_rng([{RESAMPLE_SEED}])'),
        controls=dict(sample_time=dict(rule='time', terms='t, t^2, t^3, t x early, t^2 x early'),
                      curved=dict(rule='cubic', degree=CUBIC_DEGREE),
                      planted=dict(n_plants=N_PLANTS,
                                   scales=("found (scale 1) and beyond_null (scaled to the found share less the "
                                           "null's median); neither alone is of record (R15)"),
                                   words=("R15: the note gives both scales and says that the reading returns a "
                                          'planted part of the size found in 96 to 99.5 % of 200 sets'),
                                   what="pairs with the glomerulus part out (the line's value plus a residual dealt "
                                        'within its fly), read with nothing planted and with the found means dealt to '
                                        'other glomeruli at each scale',
                                   seed=f'default_rng([{PLANT_SEED}, k]); deals default_rng([{PLANT_SEED}, k, way '
                                        'index, 0 for nothing planted or 1 + the scale\'s place])')),
        cells=dict(keys=cell_keys(), what="E205's subtraction equal for every odor ('rise') and its subtraction that "
                                          "follows the summed input ('build'), at 1 s and 3 s, at the fitted antennal "
                                          'lobe and the cell at 3141'),
        sizes=dict(what="glomerulus g takes s + beta x its profile, not under 0; s E205's size, solved to the fit "
                        "half's responders kept; beta one number solved on the training pairs; model glomeruli "
                        'outside the 28 take s', beta_rule=BETA_RULE, beta_bound=BETA_BOUND, beta_grid=BETA_GRID_N,
                   beta_rtol=BETA_RTOL, change_read=CHANGE_READ,
                   beta_rule_what=("R1: beta is the value in its bounds at which the model's glomerulus part on the "
                                   "training pairs comes nearest the profile its sizes are meant to make. The model's "
                                   "glomerulus part: the model's noise-free samples on the training pairs, late on "
                                   "early by the model's own line (least squares on those pairs), each glomerulus's "
                                   'mean residual, not shrunk. The distance: the RMS, over the training pairs, of the '
                                   "model's glomerulus mean less the target at each pair's glomerulus. The target: the "
                                   "dendrites' profile of that sizing for the dendrites' and for the terminals' "
                                   'profile; for a deal, the dealt profile. The search: 21 values over the bounds, '
                                   'golden section to 1e-3 of their width, ties to the smallest |beta|. Saved with '
                                   "each solve: the distance and r at beta 0 and at the solved beta"),
                   beta_rule_beside=("R1: the draft's rule (least change error on the training pairs) for the "
                                     "dendrites' and the terminals' profile at the all-odor sizing, with its beta and "
                                     'its held-out change error, in no class'),
                   bounds=("R2: [-B, B], B = 2 s / max |profile|, both signs; a beta at a bound is recorded 'at the "
                           "bound' and stands"),
                   s_fixed=("R3: s is E205's saved size, each odor way its own; the fit half's responders kept and "
                            'index at the solved beta are read and saved for both profiles, and a cell whose kept '
                            'there leaves 0.739 to 0.854 is named')),
        profiles=dict(of_record='dendrites', beside='terminals',
                      what="the dendrites' own from the training flies (of record), and the ORN terminals' from their "
                           'eight flies (beside)',
                      in_lock=("R23: the six profiles step 1 reads, their largest entries and each cell's bounds are "
                               "the lock's 'profiles'; step 1 stops if the profiles it makes again differ")),
        cell_deals=dict(n=N_CELL_DEALS, seed=f'default_rng([{CELL_DEAL_SEED}])', what="permutations of the "
                        "dendrites' profile over the 28, each with its own beta, solved by R1 against its dealt "
                        'profile'),
        passes=dict(what="E205's four tests as its lock defines them: the held-out half, the odor halves both ways, "
                         "the boutons' bound with an index over 1, and the dendrites' error over the lab's window",
                    e205_lock_sha256=E205_LOCK_SHA256),
        adds=dict(what="on the held-out half the RMS error of the model's change from early to late, read as the "
                       "dendrites were, is under the one-size cell's and under 19 or more of the 20 deals'",
                  min_beaten=MIN_DEALS_BEATEN),
        letter=dict(what=("R20: the letter is read by antennal lobe. At an antennal lobe (the fitted; the cell at "
                          '3141), on its four cells: (a) where one or more cells pass with the dendrites\' profile and '
                          'the profile adds at every passing cell; (b) where one or more pass and the profile does '
                          'not add at one of them; no reading where none passes. The letter: (c) where no cell passes '
                          "at either; else the fitted antennal lobe's reading where a cell passes there, (a) 'at the "
                          "fitted antennal lobe', or (b); else the reading at 3141, (a) 'at 3141 only', or (b). "
                          "Beside, always: the other antennal lobe's reading; every passing cell with its place among "
                          'its 20 deals; at every cell whether the profile adds'),
                    order=list(OUTCOME_ORDER)),
        e_reading=("R21: the terminals' sizes follow the terminals' profile, its beta solved by R1 against the "
                   "dendrites' profile of the same sizing. Per cell: whether the terminals' held-out change error is "
                   "at or under the dendrites' profile's ('as well'); whether it is under the one-size cell's; how "
                   "many of the dendrites' 20 deals it is under; whether its cell passes. With step 0's share, r and "
                   "variance share, and R11's two r"),
        both_left_out=("R22: step 0's four ways stay beside; in step 1, on each odor way, the change error on the "
                       "held-out half's flies on the other half's odors for each profile's sized cell and for the "
                       "one-size cell at that way's size, in no class, with no deals"),
        deals_on_tests=("R25: where a cell passes, its 20 deals are read on E205's four tests, each with the same "
                        "permutation of each sizing's profile, its own beta by R1 and the cell's s; the count that "
                        'passes goes beside the letter, in no class; coded only if a cell passes'),
        identities=dict(reader="E196's reader returns E205's numbers on the 28 exactly",
                        cell=f"a vector of equal sizes returns E205's saved one-size cell exactly ({IDENTITY_CELL} in "
                             'step 0; each cell before its step-1 read)', tol=IDENTITY_TOL,
                        kernels="E205's rule: numpy's X86_V3 kernels"),
    )


def rests_on() -> Dict[str, Path]:
    return {'window_tables': windows_path(),
            'window_repeats': H.shared_dir() / 'data' / WINDOWS_DATA / 'window_repeats.csv',
            'window_repeats_check': H.shared_dir() / 'data' / WINDOWS_DATA / 'window_repeats.json',
            'e196_windows': H.shared_dir() / 'results' / 'E196_input_pulse_windows' / 'windows.json',
            'e205_lock': E205.LOCK_COPY,
            'e205_flies_shared28': e205_dir() / E205.FLIES28_NAME,
            'e205_step1': e205_dir() / 'step1.json',
            **{f'e205_cell_{k}': e205_dir() / 'step1_cells' / f'{k}.json' for k in cell_keys() + list(AL_OF_RECORD)}}


CODE_FILES: Tuple[str, ...] = (SCRIPT, 'experiments/E205_pn_stage_fall.py', 'experiments/E196_input_pulse_windows.py',
                               'experiments/E179_fall_form.py', 'experiments/E180_step0.py',
                               'experiments/E135_antennal_lobe_dendrites.py')


def step0_summary(step0: Mapping) -> dict:
    """What the lock records of step 0: the letter, each stage's share, null, ways, split rho, the agreement, the
    controls, the identities, the quoted checks."""
    st = {}
    for s in STAGES:
        d = step0['stages'][s]
        st[s] = dict(n_pairs=d['n_pairs'], n_flies=d['n_flies'], fly_halves=d['fly_halves'], share=d['share'],
                     share_null=d['share_null'], returns=d['returns'], n_returned=d['n_returned'],
                     ways={w: {k: v[k] for k in ('n_train', 'n_test', 'a', 'b', 'rms_rule', 'rms_profile', 'lower_pct',
                                                 'deals_p5', 'n_deals_as_low', 'returns')} for w, v in d['ways'].items()},
                     beside={w: {k: v[k] for k in ('rms_rule', 'rms_profile', 'lower_pct', 'n_deals_as_low',
                                                   'returns')} for w, v in d['beside'].items()},
                     split_rho=d['split_rho'], few_pairs_fit=d['few_pairs_fit'],
                     few_responders_fit=d['few_responders_fit'], fall_more=d['fall_more'], fall_less=d['fall_less'],
                     rules={r: dict(share=v['share'], n_returned=v['n_returned']) for r, v in d['rules'].items()})
    ids = step0.get('identities') or {}
    return dict(letter=step0['letter'], stages=st, agreement=step0['agreement'],
                controls=dict(sample_times=step0['controls']['sample_times'], curved=step0['controls']['curved'],
                              planted={k: v for k, v in step0['controls']['planted'].items()}),
                identities={k: ({kk: vv for kk, vv in v.items() if kk not in ('unequal',)} if isinstance(v, dict) else v)
                            for k, v in ids.items()},
                quoted_checks=step0['quoted_checks'], e_beside=step0['e_beside'],
                commits={k: step0.get(k) for k in ('queue_commit', 'queue_dirty')}, time=step0.get('time'),
                host=step0.get('host'))


def lock_record(log=print, status: str = 'draft', rulings: Optional[Mapping] = None,
                draft: Optional[Mapping] = None) -> dict:
    """The lock: the entry's definitions as ruled, the seeds, the outcomes and their order, the planner's chances (the
    entry's, and the rulings planner's with step 0 in), E205's sizes of the eight cells, the 20 deals, step 0's record
    (step0.json, which must exist), from the recordings alone R23's profiles and bounds, R1's table and R11's two r
    (`recordings_for_lock`), every open point with its options, draft, recommendation and step 0's numbers, the
    rulings by id where given (`read_rulings`' record; the final lock), the choices the rulings left
    (RULING_CHOICES), the holds, the files it rests on (sha256) and the code's commits; `draft` (the final lock) the
    committed draft it replaces. No term is read under a draft."""
    P = _P()
    s0p = out_dir() / STEP0_NAME
    if not s0p.exists():
        raise FileNotFoundError(f'{s0p}: run --part step0 first')
    step0 = json.loads(s0p.read_text())
    inputs = rests_on()
    missing = [k for k, p in inputs.items() if not Path(p).exists()]
    if missing:
        raise FileNotFoundError(f'the lock rests on files not on hand: {missing}')
    sizes = {k: cell_sizes(e205_cell(k)) for k in cell_keys()}
    gl = step0['glomeruli']
    recs = recordings_for_lock(step0, sizes)
    rec = dict(experiment=EXPERIMENT, part='lock', status=status, script=SCRIPT, entry=ENTRY, planner=PLANNER,
               spec_note=SPEC_NOTE, canonical_name=CANONICAL_NAME, panel=PANEL, definitions=definitions(),
               design=list(DESIGN), cells=cell_keys(), e205_sizes=sizes,
               cell_deals=[[int(i) for i in row] for row in cell_deals(gl)], glomeruli=gl,
               compute=dict(COMPUTE), outcomes=dict(OUTCOMES), outcome_order=list(OUTCOME_ORDER),
               outcomes_beside=list(OUTCOMES_BESIDE), chances=dict(CHANCES), chances_more=dict(CHANCES_MORE),
               chances_ruled=dict(CHANCES_RULED), closes=dict(CLOSES),
               seeds=dict(deals=DEAL_SEED, share_null=SHARE_NULL_SEED, resamples=RESAMPLE_SEED, plants=PLANT_SEED,
                          cell_deals=CELL_DEAL_SEED),
               step0=step0_summary(step0), step0_file=P._file_entry(s0p), **recs,
               open_points=open_points_record(step0), rulings=rulings_record(rulings) if rulings else {},
               rulings_note=dict(path=RULINGS_NOTE, sha256=RULINGS_NOTE_SHA256, planner=RULINGS_PLANNER,
                                 provenance=RULINGS_PROVENANCE),
               rulings_file=P._file_entry(RULINGS_COPY) if rulings else None,
               ruling_choices=dict(RULING_CHOICES), holds=list(HOLDS),
               rests_on={k: P._file_entry(p) for k, p in inputs.items()},
               code_files={f: P._file_entry(H.HERE / f) for f in CODE_FILES},
               commits=P._commits(), host=P._host(), time=P._now())
    if draft is not None:
        rec['draft'] = dict(draft)
    rec = json.loads(json.dumps(P._jsonable(rec)))
    if status == 'final':
        why = final_not_ready(rec)
        if why:
            raise PermissionError(f'the lock cannot be final: {why}')
    rec['sha256'] = P._lock_sha(rec)
    log(f"E206 {status} lock: {len(rec['cells'])} cells, {len(OPEN_POINTS)} open points, "
        f"{len(rec['rulings'])} rulings, step 0's letter {step0['letter']['letter']}, sha256 {rec['sha256']}")
    return rec


def final_not_ready(rec: Mapping) -> List[str]:
    """Why a lock record cannot be final (empty: it can): step 0 ran with both identities holding and gives no stop
    letter, every open point is ruled and so are R23 to R25, the profiles are in it (R23), the files are on hand, and
    the code's checkout was clean (queue_dirty false)."""
    why = []
    s0 = rec.get('step0') or {}
    ids = s0.get('identities') or {}
    if not ids.get('holds'):
        why.append('the identities have not held (or were not run)')
    if (s0.get('letter') or {}).get('letter'):
        why.append(f"step 0 gives ({s0['letter']['letter']}): no term is read")
    if set(p['id'] for p in OPEN_POINTS) - set(rec.get('rulings') or {}):
        why.append('open points not ruled')
    if set(NEW_RULINGS) - set(rec.get('rulings') or {}):
        why.append('R23 to R25 not given')
    if not ((rec.get('profiles') or {}).get('cell_profiles')):
        why.append('the profiles are not in the lock (R23)')
    if [k for k, v in (rec.get('rests_on') or {}).items() if not v.get('sha256')]:
        why.append('files not on hand')
    if (rec.get('commits') or {}).get('queue_dirty') is not False:
        why.append('the queue checkout is not clean (queue_dirty is not false)')
    return why


def _last_commit_of(path: Path) -> Optional[str]:
    import subprocess
    r = subprocess.run(['git', 'log', '-1', '--format=%H', '--', str(path)], cwd=H.HERE, capture_output=True,
                       text=True)
    return r.stdout.strip() or None


def lock_final(log=print) -> dict:
    """The final lock: from the committed draft (experiments/E206_lock.json, status 'draft', committed with no change)
    and the rulings (`read_rulings`), `lock_record` made again with status 'final', every ruling by id and the
    draft's sha256, file sha256 and commit; RuntimeError where the draft's step 0 record or step0.json changed since
    the draft was committed."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise RuntimeError(f'{LOCK_COPY.name}: no draft to make final')
    raw = LOCK_COPY.read_bytes()
    old = json.loads(raw)
    if old.get('status') != 'draft':
        raise RuntimeError(f"{LOCK_COPY.name} is not a draft ({old.get('status')!r})")
    if not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name}: the draft is not committed (or has uncommitted changes)')
    rul = read_rulings()
    import hashlib
    draft = dict(sha256=old.get('sha256'), file_sha256=hashlib.sha256(raw).hexdigest(),
                 commit=_last_commit_of(LOCK_COPY), queue_commit=(old.get('commits') or {}).get('queue_commit'))
    rec = lock_record(log, 'final', rul, draft)
    for k in ('step0', 'step0_file', 'cell_deals', 'e205_sizes', 'glomeruli', 'cells'):
        if json.dumps(rec[k], sort_keys=True) != json.dumps(old.get(k), sort_keys=True):
            raise RuntimeError(f"the lock's {k} changed since the draft was committed")
    return rec


def part_lock(log=print, final: bool = False) -> dict:
    """Writes the draft lock to experiments/E206_lock.json and results/E206_fall_by_glomerulus/lock_draft.json, or
    with `final` the final lock (`lock_final`) to experiments/E206_lock.json and results/E206_fall_by_glomerulus/
    lock.json, the same bytes; refused once a step-1 output exists, once the committed lock is final, and under
    numpy's AVX-512 kernels. Then commit the copy."""
    E205.require_kernels()
    P = _P()
    if LOCK_COPY.exists() and json.loads(LOCK_COPY.read_text()).get('status') == 'final':
        raise RuntimeError(f'{LOCK_COPY.name} is final: the lock is not rewritten')
    found = step1_written()
    if found:
        raise PermissionError(f'step-1 outputs exist ({found[:3]}): the lock comes first')
    rec = lock_final(log) if final else lock_record(log, 'draft')
    txt = json.dumps(P._jsonable(rec), indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    name = LOCK_NAME if final else LOCK_DRAFT_NAME
    P._put(out_dir() / name, lambda q: q.write_text(txt))
    log(f'wrote {LOCK_COPY} and {out_dir() / name}; commit {LOCK_COPY.name}')
    return rec


def require_lock_final() -> dict:
    """The committed final lock (status 'final', committed with no change, its sha256 its contents', the same bytes
    as results/.../lock.json, every open point ruled and R23 to R25, the profiles in it, step 0 without a stop letter,
    made at a clean checkout): PermissionError before (a draft is refused)."""
    P = _P()
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet')
    lock = json.loads(LOCK_COPY.read_text())
    if lock.get('status') != 'final':
        raise PermissionError(f"{LOCK_COPY.name} is a draft: step 1 waits on the planner's rulings and the final lock")
    if not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / LOCK_NAME
    if not shared.exists() or shared.read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {LOCK_COPY.name}')
    if lock.get('sha256') != P._lock_sha(lock):
        raise ValueError(f'{LOCK_COPY.name}: its sha256 does not match its contents')
    why = final_not_ready(lock)
    if why:
        raise PermissionError(f'{LOCK_COPY.name}: {why}')
    return lock


# ---------------------------------------------------------------------------
# step 1's part (refused until the lock is final)

def cells_dir() -> Path:
    d = out_dir() / 'step1_cells'
    d.mkdir(parents=True, exist_ok=True)
    return d


def _memory(P) -> dict:
    return dict(rss_gb=round(P.rss_gb(), 3), peak_rss_gb=round(P.peak_rss_gb(), 3))


def part_step1(log=print, cell: Optional[str] = None) -> dict:
    """Step 1 under the final lock (refused on a draft, and under numpy's AVX-512 kernels): with `cell` that one cell
    (one process a cell, R24), else every cell of `cell_keys` in turn. The profiles are made again from the
    recordings and must be the lock's (R23, `check_lock_profiles`; else RuntimeError before any read); each cell is
    first checked against E205's saved one-size cell (`cell_identity`; a failure is recorded and the cell not read
    further), its sizes and bounds against the lock's (`check_lock_bounds`), then `classify_sized_cell` on the lock's
    profiles; step1_cells/<cell>.json, written only at the cell's end. The process logs its resident memory once the
    stage's build has ended ('memory after the build'), after the identity check and at the end (R24), and records
    them. Without `cell`, the letter (`part_step1_letter`)."""
    E205.require_kernels()
    lock = require_lock_final()
    P = _P()
    keys = [cell] if cell else cell_keys()
    bad = [k for k in keys if k not in cell_keys()]
    if bad:
        raise ValueError(f'{bad}: not cells of step 1')
    gl = list(lock['glomeruli'])
    tables, _ = read_tables()
    dend, orn = read_pairs(STAGE, gl, tables), read_pairs(STAGE_BESIDE, gl, tables)
    t_build = time.time()
    ctx = E205.Step1Context(e205_lock(), log)
    mem = dict(after_build=_memory(P), build_s=round(time.time() - t_build, 1))
    log(f"memory after the build ({mem['build_s']:.0f} s): resident {mem['after_build']['rss_gb']:.2f} GB, peak "
        f"{mem['after_build']['peak_rss_gb']:.2f} GB")
    out = {}
    try:
        profs = check_lock_profiles(lock, cell_profiles(dend, orn, ctx.halves['fit'], ctx.oh, gl), ctx.halves,
                                    ctx.oh)
        perms = np.asarray(lock['cell_deals'], dtype=int)
        for k in keys:
            t0 = time.time()
            a, kind, tau = E205.parse_cell(k)
            dr = E205.DendriteRead(ctx.stage, ctx.als[a], ctx.fw, ctx.keep, ctx.sd, traces=sized_traces)
            ident = cell_identity(ctx, k, dr, log, traces_beside=False)
            mem_k = dict(mem, after_identity=_memory(P))
            log(f"{k}: memory after the identity check: resident {mem_k['after_identity']['rss_gb']:.2f} GB")
            res = None
            if ident['holds']:
                check_lock_bounds(lock, k, dict(s=ident['s'], ways=ident['s_ways']), profs)
                own = e205_cell(a)['result']['own']
                res = classify_sized_cell(dr, dr.samples, lambda tm: read_cell_sized(
                    ctx.stage, ctx.als[a], tm, ctx.flies, ctx.Fm, ctx.lock134, ctx.bflies), kind, tau, ident['s'],
                    ident['s_ways'], profs, perms, gl, list(ctx.stage.glomeruli), ctx.targets, own, ctx.fw,
                    ctx.halves, ctx.oh, log)
            mem_k['end'] = _memory(P)
            rec = dict(part='step1_cell', cell=k, lock_sha256=lock['sha256'], identity=ident, result=res,
                       n_reader_port_runs=int(dr.n_evals), memory=mem_k, numpy_kernels=E205.numpy_kernels(),
                       host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
            P._write_json(cells_dir() / f'{k}.json', rec)
            out[k] = rec
            log(f"step1 {k}: identity {'holds' if ident['holds'] else 'FAILS'}; " +
                (f"passes {res['passes']}, adds {res['adds']['adds']}; " if res else '') +
                f"{dr.n_evals} port runs by the reader, {rec['seconds']:.0f} s; resident "
                f"{mem_k['end']['rss_gb']:.2f} GB, peak {mem_k['end']['peak_rss_gb']:.2f} GB")
    finally:
        ctx.close()
    if not cell:
        out['letter'] = part_step1_letter(log)
    return out


def step1_rows(recs: Mapping[str, Mapping]) -> List[dict]:
    """step1_cells.csv's rows, one per cell: its antennal lobe, identity, the dendrites' profile's beta (R1; at the
    bound), distance and r at 0 and at beta, the fit half's kept and whether it leaves the interval (R3), passes and
    the parts failed, adds with its deals beaten and place (R20), the held-out change errors, the draft rule's beta
    and error beside (R1), and the terminals' (R21)."""
    rows = []
    for k, r in recs.items():
        x = r.get('result') or {}
        d = (x.get('profiles') or {}).get('dendrites') or {}
        t = (x.get('profiles') or {}).get('terminals') or {}
        b, ad, te = d.get('beta') or {}, x.get('adds') or {}, x.get('terminals') or {}
        bs = (d.get('beside_change_error') or {})
        rows.append(dict(
            cell=k, lobe=E205.parse_cell(k)[0], identity=r['identity']['holds'], beta=b.get('beta'),
            beta_at_bound=b.get('at_bound'), distance_at_0=b.get('distance_at_0'), distance=b.get('distance'),
            r_at_0=b.get('r_at_0'), r=b.get('r'), kept_fit=d.get('kept_fit'),
            kept_fit_outside=d.get('kept_fit_outside'),
            passes=x.get('passes'), failed=';'.join((d.get('passes') or {}).get('failed') or []),
            adds=ad.get('adds'), under_one_size=ad.get('under_one_size'), deals_beaten=ad.get('deals_beaten'),
            place=ad.get('place'), err_held=d.get('err_held'), err_held_one_size=x.get('err_held_one_size'),
            beside_beta=(bs.get('beta') or {}).get('beta'), beside_err_held=bs.get('err_held'),
            terminals_beta=te.get('beta'), terminals_kept_fit_outside=t.get('kept_fit_outside'),
            terminals_pass=te.get('passes'), terminals_as_well=te.get('as_well'),
            terminals_under_one_size=te.get('under_one_size'), terminals_deals_under=te.get('deals_under'),
            terminals_err_held=te.get('err_held')))
    return rows


def part_step1_letter(log=print) -> dict:
    """Step 1's letter from the cells' records (refused before the final lock and until every cell is written):
    `step1_letter` by antennal lobe (R20), (e) with step 0's share, r and variance share and R11's two r (R21);
    step1.json and step1_cells.csv (`step1_rows`)."""
    E205.require_kernels()
    lock = require_lock_final()
    P = _P()
    recs = {}
    for k in cell_keys():
        p = cells_dir() / f'{k}.json'
        if not p.exists():
            raise FileNotFoundError(f'{p}: every cell first')
        recs[k] = json.loads(p.read_text())
        if recs[k].get('lock_sha256') != lock['sha256']:
            raise ValueError(f'{p.name}: read under lock {recs[k].get("lock_sha256")}, not the final lock')
    identity_ok = bool(lock['step0']['identities'].get('holds')) and all(r['identity']['holds'] for r in recs.values())
    cells = {k: (r['result'] or {}) for k, r in recs.items()}
    e_extra = dict(step0=lock['step0'].get('e_beside'), r11=lock.get('r11'))
    letter = step1_letter(identity_ok, bool(lock['step0']['stages'][STAGE]['returns']), cells, e_extra)
    rows = step1_rows(recs)
    pd.DataFrame(rows).to_csv(out_dir() / 'step1_cells.csv', index=False)
    rec = dict(part='step1', script=SCRIPT, lock_sha256=lock['sha256'], letter=letter, cells=rows,
               numpy_kernels=E205.numpy_kernels(), host=P._host(), time=P._now(), **P._commits())
    P._write_json(out_dir() / 'step1.json', rec)
    log(f"step 1: ({letter['letter']}) {letter['text']}" + (f" {letter['where']}" if letter.get('where') else ''))
    return rec


# ---------------------------------------------------------------------------
# the write-up's tables and the model-output archive's parameters, from the saved records alone (no port run, no
# trace read)

WRITEUP_STEP0_NAME = 'writeup_step0.csv'
WRITEUP_GLOMERULI_NAME = 'writeup_glomeruli.csv'
WRITEUP_CELLS_NAME = 'writeup_cells.csv'
WRITEUP_NAME = 'writeup.json'
VARIANTS_NAME = 'variants.csv'
READINGS: Tuple[str, ...] = ('one_size',) + PROFILES     # writeup_cells.csv's readings of a cell
ODOR_WAYS: Tuple[str, ...] = ('A_to_B', 'B_to_A')


def _median(xs) -> float:
    v = np.asarray([np.nan if x is None else float(x) for x in xs], dtype=float)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if v.size else np.nan


def read_cell_records(lock: Mapping) -> Dict[str, dict]:
    """Step 1's records (step1_cells/<cell>.json), one per cell of `cell_keys`, each run under `lock`: ValueError
    for a record of another lock, FileNotFoundError for a missing one."""
    recs = {}
    for k in cell_keys():
        p = cells_dir() / f'{k}.json'
        if not p.exists():
            raise FileNotFoundError(f'{p}: every cell first')
        recs[k] = json.loads(p.read_text())
        if recs[k].get('lock_sha256') != lock['sha256']:
            raise ValueError(f'{p.name}: read under lock {recs[k].get("lock_sha256")}, not the final lock')
    return recs


def tests_flat(pr: Mapping) -> dict:
    """E205's four tests of one reading (`E205.passes`' record: passes, failed, parts) as flat columns: the held-out
    half's responders kept and index and whether part 1 holds; each odor way's kept, index (read on the other half)
    and whether it holds; the PN stage read as boutons, medians over the eight seed indices of the ratio without a
    term (boutons_own), with it (boutons), of the half-way bound and of the index, the seed indices with the index over
    1 and those with both (part 3 asks 6), and whether part 3 holds; the PN dendrites' error, its change from the
    cell's own, the change allowed and whether part 4 holds; whether the reading passes, and the parts failed."""
    parts = pr.get('parts') or {}
    h, o = parts.get('held') or {}, (parts.get('odors') or {}).get('ways') or {}
    b, d = parts.get('boutons') or {}, parts.get('dendrites') or {}
    seeds = list((b.get('per_seed') or {}).values())
    out = dict(held_kept=h.get('kept'), held_index=h.get('index'), held_ok=h.get('ok'))
    for w in ODOR_WAYS:
        x = o.get(w) or {}
        out.update({f'{w}_kept': x.get('kept'), f'{w}_index': x.get('index'), f'{w}_ok': x.get('ok')})
    out.update(boutons_own=_median(s.get('own_ratio') for s in seeds),
               boutons=_median(s.get('ratio') for s in seeds), boutons_bound=_median(s.get('bound') for s in seeds),
               boutons_index=_median(s.get('index') for s in seeds),
               boutons_index_over_1=int(sum(bool(s.get('index_over_1')) for s in seeds)),
               boutons_seeds_both=b.get('n'), boutons_seeds_asked=b.get('min_n'), boutons_ok=b.get('ok'),
               dendrites_error=d.get('error'), dendrites_error_own=d.get('error_own'),
               dendrites_change=d.get('change'), dendrites_allowed=d.get('spread'), dendrites_ok=d.get('ok'),
               passes=pr.get('passes'), failed=';'.join(pr.get('failed') or []))
    return out


def _beta_cols(b: Mapping, prefix: str = '') -> dict:
    b = b or {}
    bounds = b.get('bounds') or [np.nan, np.nan]
    return {f'{prefix}beta': b.get('beta'), f'{prefix}beta_bound': float(bounds[1]),
            f'{prefix}beta_at_bound': b.get('at_bound'), f'{prefix}distance_at_0': b.get('distance_at_0'),
            f'{prefix}distance': b.get('distance'), f'{prefix}r_at_0': b.get('r_at_0'), f'{prefix}r': b.get('r')}


def writeup_cell_rows(recs: Mapping[str, Mapping], e205_recs: Mapping[str, Mapping]) -> List[dict]:
    """writeup_cells.csv's rows: per cell (`cell_keys`) three readings (READINGS), E205's one-size cell (its saved
    record's four tests, at E205's s; beta 0) and the cell with the dendrites' profile (of record) and with the
    terminals' (beside, (e)) at their solved beta: the cell, its antennal lobe, term and time constant, s and each odor
    way's s; beta with its bound, whether it is at the bound, the distance and r of R1's solve at 0 and at beta, and
    each odor way's beta; the fit half's responders kept and index at beta and whether kept leaves the flies' interval
    (R3); E205's four tests (`tests_flat`); the held-out half's change error (err_held), the one-size cell's
    (err_held_one_size) and whether it is under it; the deals it beats on that error (deals_beaten; for the terminals
    the dendrites' deals it is under), its place among them and whether the profile adds (dendrites only); the deals'
    held-out change errors (median, least, greatest) and how many sit at their bound; each odor way's change error on
    the held-out half's flies on the other half's odors (R22, in no class); the draft's rule beside (R1, in no class:
    its beta, at the bound, and its held-out change error)."""
    rows = []
    for k in cell_keys():
        x = recs[k]['result']
        a, kind, tau = E205.parse_cell(k)
        deals = x.get('deals') or []
        derr = [d.get('err_held') for d in deals]
        base = dict(cell=k, lobe=a, kind=kind, tau=float(tau), s=x['s'],
                    **{f's_{w}': (x.get('s_ways') or {}).get(w) for w in ODOR_WAYS},
                    err_held_one_size=x['err_held_one_size'])
        one = e205_recs[k]['result']
        rows.append(dict(base, reading='one_size', beta=0.0, beta_bound=np.nan, beta_at_bound=False,
                         **tests_flat(one['passes']), err_held=x['err_held_one_size'], under_one_size=None,
                         **{f'err_other_{w}': (x.get('one_size_ways') or {}).get(w, {}).get('err_other_half')
                            for w in ODOR_WAYS}))
        for name in PROFILES:
            p = x['profiles'][name]
            bs = p.get('beside_change_error') or {}
            row = dict(base, reading=name, **_beta_cols(p['beta']),
                       **{f'beta_{w}': ((p['odors'].get(w) or {}).get('beta') or {}).get('beta') for w in ODOR_WAYS},
                       **{f'beta_{w}_at_bound': ((p['odors'].get(w) or {}).get('beta') or {}).get('at_bound')
                          for w in ODOR_WAYS},
                       kept_fit=p.get('kept_fit'), index_fit=p.get('index_fit'),
                       kept_fit_outside=p.get('kept_fit_outside'), **tests_flat(p['passes']),
                       err_held=p['err_held'],
                       **{f'err_other_{w}': (p['odors'].get(w) or {}).get('err_other_half') for w in ODOR_WAYS},
                       beside_beta=(bs.get('beta') or {}).get('beta'),
                       beside_at_bound=(bs.get('beta') or {}).get('at_bound'), beside_err_held=bs.get('err_held'))
            if name == 'dendrites':
                ad = x.get('adds') or {}
                row.update(under_one_size=ad.get('under_one_size'), deals_beaten=ad.get('deals_beaten'),
                           place=ad.get('place'), adds=ad.get('adds'), n_deals=len(deals),
                           deals_err_median=_median(derr), deals_err_min=float(np.nanmin(derr)) if derr else np.nan,
                           deals_err_max=float(np.nanmax(derr)) if derr else np.nan,
                           deals_at_bound=int(sum(bool(d.get('at_bound')) for d in deals)))
            else:
                t = x.get('terminals') or {}
                row.update(under_one_size=t.get('under_one_size'), deals_beaten=t.get('deals_under'),
                           as_well=t.get('as_well'), n_deals=len(deals))
            rows.append(row)
    return rows


def writeup_step0_rows(step0: Mapping) -> List[dict]:
    """writeup_step0.csv's rows: per stage (STAGES), rule (RULES: the line of record, the cubic and the sample-time
    rule of the controls) and way (WAYS of record, WAYS_BESIDE, the flies and odors both left out), "the glomerulus
    part returns"'s reading from step0.json: the pairs trained on and left out, the RMS error of the late values on
    the pairs left out with the rule alone and with the profile added, % lower, the deals' median and 5th percentile,
    the deals as low of 2,000 and whether it returns, with r and rho of the profile against the test pairs' mean
    residuals."""
    keys = ('n_train', 'n_test', 'rms_rule', 'rms_profile', 'lower_pct', 'deals_median', 'deals_p5', 'n_deals',
            'n_deals_as_low', 'returns', 'profile_test_r', 'profile_test_rho')
    rows = []
    for stage in STAGES:
        for rule in RULES:
            r = step0['stages'][stage]['rules'][rule]
            for group, ways in (('ways', WAYS), ('beside', WAYS_BESIDE)):
                for w in ways:
                    v = r[group][w]
                    rows.append(dict(stage=stage, rule=rule, way=w, of_record=bool(group == 'ways'),
                                     **{c: v.get(c) for c in keys}))
    return rows


def writeup_glomeruli_rows(step0: Mapping) -> List[dict]:
    """writeup_glomeruli.csv's rows: per glomerulus of the 28, the dendrites' mean residual from the line over all
    flies, their shrunk profile on all flies, on the fit half and on the held-out half, the read pairs and early
    responders on each half, the terminals' mean residual and profile over their eight flies, and whether it is among
    the dendrites' or the terminals' six that fall more than the rule or five that fall less (step0.json's
    fall_more, fall_less); sorted by the dendrites' mean residual (most negative first: falls most)."""
    sd, so = step0['stages'][STAGE], step0['stages'][STAGE_BESIDE]
    orn = {g['glomerulus']: g for g in so['glomeruli']}
    rows = []
    for g in sd['glomeruli']:
        n, t = g['glomerulus'], orn.get(g['glomerulus']) or {}
        rows.append(dict(glomerulus=n, dendrites_mean_residual=g['mean_residual_all'],
                         dendrites_profile_all=g['profile_all'], dendrites_profile_fit=g['profile_fit'],
                         dendrites_profile_held=g['profile_held'], n_fit=g['n_fit'], n_held=g['n_held'],
                         responders_fit=g['responders_fit'], responders_held=g['responders_held'],
                         terminals_mean_residual=t.get('mean_residual_all'), terminals_profile_all=t.get('profile_all'),
                         dendrites_falls=('more' if n in sd['fall_more'] else 'less' if n in sd['fall_less'] else ''),
                         terminals_falls=('more' if n in so['fall_more'] else 'less' if n in so['fall_less'] else '')))
    return sorted(rows, key=lambda r: r['dendrites_mean_residual'])


def writeup_record(step0: Mapping, step1: Mapping, lock: Mapping, recs: Mapping[str, Mapping],
                   cells: pd.DataFrame) -> dict:
    """writeup.json: the letter and its readings by antennal lobe (step1.json); per stage step 0's pairs, flies, share
    and its null, split-half rho, glomeruli thin on the fit half and those that fall more or less; the stages'
    agreement and R11's two r (the lock); the controls (sample-time terms, the cubic, the planted profile); R1's table
    (the lock); the identities; counts read off writeup_cells.csv (cells whose beta sits at its bound, per profile and
    antennal lobe; the deals beaten; the cells under the one-size cell's change error, per antennal lobe; the cells the
    terminals' profile does as well at and passes at); each cell's memory and time (R24) beside the lock's compute
    note."""
    def by_lobe(df: pd.DataFrame, col: str) -> Dict[str, List[str]]:
        return {a: sorted(df[(df.lobe == a) & df[col].astype(bool)]['cell']) for a in AL_OF_RECORD}

    d = cells[cells.reading == 'dendrites']
    t = cells[cells.reading == 'terminals']
    stages = {}
    for s in STAGES:
        x = step0['stages'][s]
        stages[s] = {k: x.get(k) for k in ('n_pairs', 'n_flies', 'fly_halves', 'late_over_early_means', 'share',
                                           'share_null', 'returns', 'n_returned', 'split_rho', 'few_pairs_fit',
                                           'few_responders_fit', 'fall_more', 'fall_less')}
    mem = {k: dict((r.get('memory') or {}), seconds=r.get('seconds'), time=r.get('time'),
                   n_reader_port_runs=r.get('n_reader_port_runs')) for k, r in recs.items()}
    peaks = [m['end']['peak_rss_gb'] for m in mem.values() if (m.get('end') or {}).get('peak_rss_gb') is not None]
    after = [m['after_build']['rss_gb'] for m in mem.values() if (m.get('after_build') or {}).get('rss_gb') is not None]
    letter = step1.get('letter') or {}
    return dict(
        letter=dict(letter=letter.get('letter'), text=letter.get('text'), closes=letter.get('closes'),
                    lobes={a: dict(passing=v.get('passing'), reading=v.get('reading'))
                           for a, v in (letter.get('lobes') or {}).items()},
                    e=letter.get('e'), r25=letter.get('r25')),
        step0=dict(stages=stages, agreement=step0.get('agreement'), r11=lock.get('r11'),
                   controls=step0.get('controls'), identities=step0.get('identities'), letter=step0.get('letter')),
        r1_table=lock.get('r1_table'),
        counts=dict(
            beta_at_bound=dict(dendrites=by_lobe(d, 'beta_at_bound'), terminals=by_lobe(t, 'beta_at_bound')),
            deals_beaten={r.cell: int(r.deals_beaten) for r in d.itertuples()},
            min_deals_beaten=MIN_DEALS_BEATEN,
            under_one_size=dict(dendrites=by_lobe(d, 'under_one_size'), terminals=by_lobe(t, 'under_one_size')),
            passes=dict(dendrites=sorted(d[d.passes.astype(bool)]['cell']),
                        terminals=sorted(t[t.passes.astype(bool)]['cell'])),
            terminals_as_well=sorted(t[t.as_well.astype(bool)]['cell']),
            failed={r.cell: r.failed for r in d.itertuples()}),
        memory=dict(cells=mem, after_build_rss_gb=[min(after), max(after)] if after else None,
                    peak_rss_gb=[min(peaks), max(peaks)] if peaks else None, lock_compute=lock.get('compute')),
        sources=dict(step0=STEP0_NAME, step1='step1.json', cells='step1_cells/', lock=LOCK_NAME,
                     lock_sha256=lock.get('sha256'), step1_queue_commit=step1.get('queue_commit'),
                     step0_queue_commit=step0.get('queue_commit')))


def part_writeup(log=print) -> dict:
    """The write-up's tables from the saved records alone (no port run, no trace read): writeup_step0.csv
    (`writeup_step0_rows`), writeup_glomeruli.csv (`writeup_glomeruli_rows`), writeup_cells.csv (`writeup_cell_rows`,
    with E205's saved one-size cells) and writeup.json (`writeup_record`, with the host, time and commits), in
    results/<EXPERIMENT>/. Refused before the final lock and step 1's letter."""
    lock = require_lock_final()
    P = _P()
    step0 = json.loads((out_dir() / STEP0_NAME).read_text())
    p1 = out_dir() / 'step1.json'
    if not p1.exists():
        raise FileNotFoundError(f'{p1}: step 1\'s letter first')
    step1 = json.loads(p1.read_text())
    if step1.get('lock_sha256') != lock['sha256']:
        raise ValueError(f'step1.json: read under lock {step1.get("lock_sha256")}, not the final lock')
    recs = read_cell_records(lock)
    e205_recs = {k: e205_cell(k) for k in cell_keys()}
    s0 = pd.DataFrame(writeup_step0_rows(step0))
    gl = pd.DataFrame(writeup_glomeruli_rows(step0))
    cells = pd.DataFrame(writeup_cell_rows(recs, e205_recs))
    s0.to_csv(out_dir() / WRITEUP_STEP0_NAME, index=False)
    gl.to_csv(out_dir() / WRITEUP_GLOMERULI_NAME, index=False)
    cells.to_csv(out_dir() / WRITEUP_CELLS_NAME, index=False)
    rec = dict(part='writeup', script=SCRIPT, experiment=EXPERIMENT, lock_sha256=lock['sha256'],
               **writeup_record(step0, step1, lock, recs, cells), host=P._host(), time=P._now(), **P._commits())
    P._write_json(out_dir() / WRITEUP_NAME, rec)
    log(f"writeup: {len(s0)} step-0 rows, {len(gl)} glomeruli, {len(cells)} cell readings; letter "
        f"({rec['letter']['letter']})")
    return rec


def term_sizes(s: float, beta: float, prof: Mapping[str, float], glomeruli: Sequence[str]) -> Dict[str, float]:
    """The sizes on the 28 (`sizes_vector` over `glomeruli`): glomerulus g's s + beta x profile_g, not under 0. Every
    model glomerulus outside them takes s."""
    return dict(zip(map(str, glomeruli), sizes_vector(s, beta, prof, glomeruli)))


def _check_saved_sizes(saved: Sequence[float], mine: Mapping[str, float], s: float, cell: str, name: str) -> None:
    """The saved vector over the port's glomeruli holds the 28 sizes made again and s for every other glomerulus
    (as multisets, exactly): ValueError otherwise."""
    saved = sorted(float(v) for v in saved)
    want = sorted(list(map(float, mine.values())) + [float(s)] * (len(saved) - len(mine)))
    if len(saved) < len(mine) or saved != want:
        raise ValueError(f'{cell} {name}: the saved sizes are not s + beta x profile on the 28 and s elsewhere')


def _variant(base: Mapping, tag: str, reading: str, beta: Optional[float], at_bound: Optional[bool],
             sizes: Optional[Mapping[str, float]], **kw) -> dict:
    return dict(base, tag=tag, variant=tag, term_reading=reading, beta=beta, beta_at_bound=at_bound,
                term_sizes=json.dumps(sizes, sort_keys=True) if sizes is not None else None, **kw)


def variants_rows(lock: Mapping, recs: Mapping[str, Mapping], lock205: Mapping) -> List[dict]:
    """The model-output archive's parameter rows, one per sized term read on the PN stage, per cell (tag
    '<cell>.<reading>'; term_reading the reading): its E205 one-size cell (one_size, beta 0), the dendrites' profile and
    the terminals' at their solved beta (of record and beside), the draft's rule beside for each
    ('<profile>_change_error', in no class) and the 20 deals ('deal<k>', each its own beta against its dealt profile,
    the lock's permutation). Each row:
    the antennal lobe and its PN normalization (pn_inhadd, pn_inhsc, absolute; E205's lock), the subtraction (kind:
    'rise' Hz, 'build' Hz per Hz of the summed ORN input), its time constant (term_tau, s), s (term_sub, all odors on
    the fit half) and each odor way's s, beta (the profile's coefficient: Hz or Hz per Hz per noise unit) with whether
    it sits at its bound, and for the two profiles each odor way's beta; the sizes on the 28 at the all-odor sizing
    (term_sizes, JSON; every other model glomerulus takes term_sub), made again from the lock's profiles and checked
    against the record's saved sizes for the two profiles (`_check_saved_sizes`); whether the reading passes E205's
    four tests and its failed parts (the one-size cell's from E205's saved record); the held-out half's change error;
    the lock and the queue commit it ran at. No PN-rate table was saved: every reading is
    in the records, made again from the lock, these sizes and the code at the commit."""
    gl = list(lock['glomeruli'])
    profs = lock['profiles']['cell_profiles']
    perms = np.asarray(lock['cell_deals'], dtype=int)
    rows = []
    for k in cell_keys():
        rec = recs[k]
        x = rec['result']
        a, kind, tau = E205.parse_cell(k)
        s = float(x['s'])
        sw = {w: float(v) for w, v in (x.get('s_ways') or {}).items()}
        base = dict(step='step1', **E205._al_columns(lock205, a), kind=kind, term_tau=float(tau), term_sub=s,
                    **{f'term_sub_{w}': sw.get(w) for w in ODOR_WAYS}, lock_sha256=lock['sha256'],
                    queue_commit=rec.get('queue_commit'))
        one = e205_cell(k)['result']['passes']
        rows.append(_variant(base, f'{k}.one_size', 'one_size', 0.0, False, term_sizes(s, 0.0, {}, gl),
                             pn_stage_passes=one.get('passes'), pn_stage_failed=';'.join(one.get('failed') or []),
                             err_held=x['err_held_one_size']))
        for name in PROFILES:
            p = x['profiles'][name]
            b = p['beta']
            sizes = term_sizes(s, b['beta'], profs['all'][name], gl)
            _check_saved_sizes(p['sizes'], sizes, s, k, name)
            rows.append(_variant(base, f'{k}.{name}', name, b['beta'], b.get('at_bound'), sizes,
                                 **{f'beta_{w}': ((p['odors'].get(w) or {}).get('beta') or {}).get('beta')
                                    for w in ODOR_WAYS},
                                 pn_stage_passes=p['passes'].get('passes'),
                                 pn_stage_failed=';'.join(p['passes'].get('failed') or []), err_held=p['err_held']))
            bc = (p.get('beside_change_error') or {})
            bb = bc.get('beta') or {}
            rows.append(_variant(base, f'{k}.{name}_change_error', f'{name}_change_error', bb.get('beta'),
                                 bb.get('at_bound'), term_sizes(s, bb.get('beta'), profs['all'][name], gl),
                                 err_held=bc.get('err_held')))
        for dl in x.get('deals') or []:
            j = int(dl['k'])
            if [int(i) for i in dl['perm']] != [int(i) for i in perms[j]]:
                raise ValueError(f"{k} deal {j}: its permutation is not the lock's")
            pk = dealt(profs['all']['dendrites'], gl, perms[j])
            rows.append(_variant(base, f'{k}.deal{j:02d}', 'deal', dl['beta'], dl.get('at_bound'),
                                 term_sizes(s, dl['beta'], pk, gl), deal=j, err_held=dl.get('err_held')))
    return rows


def part_variants(log=print) -> dict:
    """The model-output archive's parameters and provenance, from the records alone (no PN stage is run):
    results/<EXPERIMENT>/variants.csv (`variants_rows`) and provenance.json (the lock, the commits each part ran at,
    numpy's kernels and `H.model_provenance()` at this part). Refused before the final lock and step 1's records."""
    E205.require_kernels()
    lock = require_lock_final()
    P = _P()
    recs = read_cell_records(lock)
    rows = variants_rows(lock, recs, e205_lock())
    pd.DataFrame(rows).to_csv(out_dir() / VARIANTS_NAME, index=False)
    s0 = json.loads((out_dir() / STEP0_NAME).read_text())
    p1 = out_dir() / 'step1.json'
    s1 = json.loads(p1.read_text()) if p1.exists() else {}
    runs = dict(step0=s0.get('queue_commit'), lock_final=(lock.get('commits') or {}).get('queue_commit'),
                step1=sorted({r['queue_commit'] for r in rows if r['queue_commit']}),
                step1_letter=s1.get('queue_commit'), letter=(s1.get('letter') or {}).get('letter'))
    rec = dict(part='variants', script=SCRIPT, experiment=EXPERIMENT, lock_sha256=lock['sha256'], runs=runs,
               n_rows=len(rows), mushroom_body_runs=0, olfsysm_change=False, numpy_kernels=E205.numpy_kernels(),
               model=H.model_provenance(), host=P._host(), time=P._now(), **P._commits())
    P._write_json(out_dir() / 'provenance.json', rec)
    log(f"variants: {len(rows)} rows ({len(cell_keys())} cells); provenance.json")
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('step0', 'lock', 'step1', 'step1_letter', 'writeup',
                                                      'variants'))
    ap.add_argument('--cell', default=None, help='with --part step1, one cell (one process a cell)')
    ap.add_argument('--final', action='store_true', help='with --part lock: the final lock (refused until ready)')
    a = ap.parse_args(argv)
    if a.cell is not None and a.part != 'step1':
        ap.error('--cell is for --part step1')
    if a.final and a.part != 'lock':
        ap.error('--final is for --part lock')
    if a.part == 'step0':
        part_step0()
    elif a.part == 'lock':
        part_lock(final=a.final)
    elif a.part == 'step1':
        part_step1(cell=a.cell)
    else:
        {'step1_letter': part_step1_letter, 'writeup': part_writeup, 'variants': part_variants}[a.part]()


if __name__ == '__main__':
    main()
