#!/usr/bin/env python3
"""E199, the calyx fitted again under APL driven by the KCs' spikes with the boutons' input (experiment_priorities.md
E199; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36; moved in by hal 2026-12-21
10:54 as fourth, on Tom's word of 2026-12-21; the planner's text in the shared directory's
notes/E196_to_E199_entries_planner.md, section "### E199"). Megamat's fit of A1's four factors (the PN normalization's
two terms, APL->bouton, KC-KC) made again from the fitted model's point under E195's drive Sb, on the hemibrain's wiring
and M1; its point then on T, and, gated, on the other wirings and the held-out panels. No panel in the loss, no input
factor, no olfsysm change. Only Pratyush's hemibrain ('first' claws pinned).

The drive (E195's Sb): `pn_claw_to_apl` off, so a KC drives APL only when it spikes, through its KC->APL weights; the
bouton->APL weights as the base has them. Set on each built model's olfsysm parameters before any of its simulations by
E195's `set_drive`, and checked after its runs by E195's `check_drive`.

Step 0 (`--part step0`, no simulation; implemented): from E195's saved gated reads, validation2's KC somata with APL on
under Sb at the fitted model against the fitted model's own runs on the eight wirings. First the check: E195's record
(E192's `panel_changes` on E136's `score_panels`, under E195's `registered` names) gives -0.057 (0.006), lower on 8 of 8
wirings, to 1e-9 per wiring. Then the three readings of the stop rule:
- against each half of validation2's baseline flies (set k's six; E158's halves read by E193's `panel_entries`);
- against sets i and j (E151's reading, as E193's `sets_ij` reads them, here against the fitted model);
- by odor: each odor's share of the fall of the squared strength error on the reading of record (E138's `odor_entries`
  on E136's populations and reference; each half's by E193's `odor_parts` beside).
The rule: the fit is made only if validation2 is lower beyond 0.038 against both halves, lower by twice its standard
error on sets i and j, and no one odor carries more than half of the fall; otherwise the entry ends at (z).

Steps I, 1, 2, 3 and the twin are stubs here (NotImplementedError): the fit's half of the code.

Parts (CLI `--part`): lock; copy-lock; step0; identity; fit [--drive Sb|graded] --lane <host>-<n>; point; gated;
score; writeup; variants.

Outputs: results/E199_spike_drive_refit/ (lock.json; step0.json, step0_summary.csv, step0_wirings.csv,
step0_odors.csv; later the fit's history and record, the reads, the score); runs in outputs/E199_spike_drive_refit/ and
the archive's data/model_outputs/E199_spike_drive_refit/.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E199_spike_drive_refit --part lock       # from a clean worktree; commit it
    ./venv/bin/python -u -m experiments.E199_spike_drive_refit --part copy-lock  # once committed
    ./venv/bin/python -u -m experiments.E199_spike_drive_refit --part step0      # no simulation (needs the lock)
"""
from __future__ import annotations

import argparse
import json
import os
import re
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E192_fitted_gains_panels as Q
from experiments import E195_apl_drive_stages as E
from kcq import harness as H

EXPERIMENT = 'E199_spike_drive_refit'
SCRIPT = 'experiments/E199_spike_drive_refit.py'
LOCK_COPY = H.HERE / 'experiments' / 'E199_lock.json'
LOCK_NAME = 'lock.json'
ENTRY_ID = 'E199'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36'
CANONICAL_NAME = "the calyx fitted again under APL driven by the KCs' spikes"
ENTRY = ("experiment_priorities.md item E199 (planned by " + PLANNER + "; proposed and moved in by hal 2026-12-21 10:54 "
         "as fourth, on Tom's word of 2026-12-21 about 10:33 in hal's terminal; allowed as a fit since 2026-12-07 "
         "11:03; verbatim in notes/E196_to_E199_entries_planner.md, section '### E199')")
SPEC_NOTE = 'notes/E196_to_E199_entries_planner.md'
SPEC_SECTION = '### E199'
PRIORITIES = 'experiment_priorities.md'

PANEL, APL16, V2, MIXTURES = E.PANEL, E.APL16, E.V2, E.MIXTURES
PANELS: Tuple[str, ...] = E.PANELS
FITTED = E.FITTED                    # 'A1', the fitted model (E136's)
DRIVE = 'Sb'                         # E195's arm: the KCs' spikes with the boutons' input
GRADED = E.BASE_ARM                  # 'base': the family's graded drive (the claws' input and the boutons'), the twin's
DRIVES: Tuple[str, ...] = (DRIVE, GRADED)
DRIVE_NAMES: Dict[str, str] = {DRIVE: 'Sb', GRADED: 'graded'}
ARM_NAME = E.name_of(FITTED, DRIVE)  # 'A1-Sb': E195's reads under Sb at the fitted model
BASE_NAME = Q.FITTED_NAME            # 'A1-base': the fitted model's own runs (E192's fitted_loader)

# the wirings (Tom, 2026-12-20 10:11): the fit on the hemibrain's wiring and one re-draw (E195's screen wirings)
FIT_WIRINGS: Tuple[str, ...] = E.SCREEN_WIRINGS          # ('real', 'M1')
T_WIRINGS: Tuple[str, ...] = E.T_WIRINGS                 # ('P3', 'P4', 'M2', 'M3')
OTHER_WIRINGS: Tuple[str, ...] = E.OTHER_WIRINGS         # the six beside the fit's two
ALL_WIRINGS: Tuple[str, ...] = E.ALL_WIRINGS
HALVES: Tuple[str, ...] = E.HALVES                       # ('a', 'b'): E136's fit and held-out halves
HALF_E136: Dict[str, str] = E.HALF_E136

# ---------------------------------------------------------------------------
# the fit (E136's search over A1's four factors, from the fitted model's point)

SEARCHED: Tuple[str, ...] = ('aplpn', 'kckc', 'inhadd', 'inhsc')   # E136's A1 with PN_COORDS (its mode 'search')
FACTOR_WORDS: Dict[str, str] = {
    'aplpn': 'APL->bouton (wAPLPN_scale)',
    'kckc': 'KC-KC (wKCKC_scale)',
    'inhadd': "the PN normalization's additive term (pn_inhadd over olfsysm's default)",
    'inhsc': "a gain on the PN normalization's scale (pn_inhsc)",
}
MAX_CALLS = 80                       # the entry's "80 calls at most"
FIT_HALF = 'a'                       # the loss's flies: half a (E136's fit half)
START_ARM = 'A1'                     # the start: E136's fit_A1.json best_z (the fitted model's point)
START_RECORD = 'fit_A1.json'

# ---------------------------------------------------------------------------
# the budget (the entry's Design)

N_IDENTITY_READS = 2                 # step I: E195's two saved reads (Sb at A1 on megamat, real and M1) returned
FIT_READS = MAX_CALLS * len(FIT_WIRINGS)          # 160
STEP2_READS = len(T_WIRINGS)                      # 4: the point on T, megamat
STEP3_READS = 28                                  # megamat and APL16 on the six other wirings, V2 and mixtures on 8
TWIN_READS = FIT_READS                            # 160: the same fit under the graded drive
BUDGET = 192
BUDGET_WITH_TWIN = 352
STEPS: Dict[str, dict] = {
    '0': dict(what="saved runs only: validation2's lead on its other flies and by odor", reads=0),
    'I': dict(what="identities under the spike drive (E195's two saved reads returned)", reads=N_IDENTITY_READS),
    '1': dict(what='the fit', reads=FIT_READS),
    '2': dict(what='its point on T, megamat', reads=STEP2_READS),
    '3': dict(what='gated: the other wirings and the panels', reads=STEP3_READS),
    'twin': dict(what='only on a fall: the same fit under the graded drive', reads=TWIN_READS),
}

# ---------------------------------------------------------------------------
# the bars

MEGAMAT_BAR = E.MEGAMAT_BAR          # 0.063 (Tom, 2026-12-20 10:40)
STAND_IN_BAR = E.STAND_IN_BAR        # 0.020 on the cost side
SE_TIMES = E.SE_TIMES                # 2.0
STAGE_BARS: Dict[str, float] = dict(E.STAGE_BARS)
PANEL_BARS: Dict[str, float] = dict(E.PANEL_BARS)
V2_BAR = PANEL_BARS['validation2']   # 0.038, validation2's spread over the eight wirings
STEP2_STOP_BAR = 0.020               # step 2: higher than the fitted model's by more than this on T against half b
ODOR_MAX_SHARE = 0.5                 # step 0: "no one odor carries more than half of the fall"
V2_KEY: Tuple[str, str, str] = ('validation2', 'validation2', 'on')
V2_KEY_NAME = 'validation2/validation2/on'        # E192's key_name of V2_KEY
SETS_IJ: Tuple[str, ...] = ('i', 'j')
READINGS: Tuple[str, ...] = ('record', 'half_a', 'half_b', 'set_i', 'set_j')
RECORD_TOL = 1e-9                    # the reproduction check, per wiring
VIEW_TOL = 1e-9                      # E138's view errors against the record's per-wiring errors

# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}           # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E199_spike_drive_refit/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """<repository>/outputs/E199_spike_drive_refit/[part] (created)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    if 'local' in DIRS:
        return [local_dir('read')]
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


fresh = M.fresh
_host, _now, _js, _write_json, _read_json = M._host, M._now, M._js, M._write_json, M._read_json
_sha256_file, _sha_text, _commits = M._sha256_file, M._sha_text, M._commits


def _rel(p: Path) -> str:
    """A path in the shared directory relative to it (the same text on every host); any other as it is."""
    try:
        return str(Path(p).relative_to(H.shared_dir()))
    except (ValueError, FileNotFoundError):
        return str(p)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    """`name` in out_dir(), written through a temporary file."""
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


# ---------------------------------------------------------------------------
# the definitions (the entry's, fixed in the lock before any read)

DEFINITIONS: Dict[str, str] = {
    'drive': ("E195's Sb: pn_claw_to_apl off, so a KC drives APL only when it spikes, through its KC->APL weights; the "
              "bouton->APL weights (wPNAPL_scale) as the base has them; set on every built model's olfsysm parameters "
              "before any of its simulations (E195's set_drive) and checked after its runs (E195's check_drive)"),
    'fit': ("E136's search: Nelder-Mead on log factors with one restart at half the steps, over A1's four factors (the "
            "PN normalization's two terms, inhadd and inhsc; APL->bouton, aplpn; KC-KC, kckc), from the fitted model's "
            "point (E136's fit_A1.json best_z), with E136's hold and bounds; the loss megamat's stage error against "
            "half a (E136's fit half), the mean over the hemibrain's wiring and M1 (E136's StageLoss on the two "
            "wirings' mean views, with E136's hold penalty); 80 calls at most (160 reads)"),
    'classes': ("E195's 'falls', 'holds', 'stands in' and near-tie, with megamat's bar at 0.063 and 0.020 on the cost "
                "side, each change from the fitted model (E192's A1-base) on the same wirings and flies; 'firmly' is "
                "outside every near-tie"),
    'lead_kept': ("validation2 with APL on is lower than the fitted model's beyond 0.038 on the eight wirings against "
                  "its baseline flies (E136's reading of record: all six of set k, E192's panel_changes), and lower by "
                  "twice its standard error on sets i and j (E151's reading, the eight wirings)"),
    'budget': ("192 reads (the fit's 160, step 2's 4 and step 3's 28; step I's 2 beside, OPEN_POINTS 'budget'); 352 "
               "with the twin's 160"),
    'step0_stop_rule': ("the fit is made only if validation2 (APL on, Sb at the fitted model against the fitted model, "
                        "E195's gated reads on the eight wirings) is lower beyond 0.038 against both halves of its "
                        "baseline flies, lower by twice its standard error on sets i and j, and no one odor carries "
                        "more than half of the fall; otherwise the entry ends at (z) with a one-page note"),
    'step2_stop_rule': ("if megamat's stage error at the fit's point is higher than the fitted model's by more than "
                        "0.020 on T against half b, the entry ends at (d)"),
    'twin': ("only if the point falls beyond 0.063 on T against half b: the same fit under the graded drive (the "
             "family's: pn_claw_to_apl on) from the same start; a fall is named only beyond the twin's by the bar"),
    'step3': ("gated (steps 2's stop rule passed): megamat and the APL16 input on the six other wirings, validation2 "
              "and the mixtures on all eight, by E195's gated path's form at the fit's point"),
    'wirings': ("Tom, 2026-12-20 10:11: the fit on the hemibrain's wiring (real) and M1; its point on T (P3, P4, M2, "
                "M3), then, gated, on the other wirings"),
    'gate': 'strength by odor alone; nothing is chosen and no base is named by this entry',
    'limits': ("no panel in the loss; no input factor; no olfsysm change; only Pratyush's hemibrain ('first' claws "
               "pinned); the half-second pulse of record"),
}
CLASSES: Dict[str, str] = {
    'falls': ("megamat's stage error at the fit's point lower than the fitted model's by more than 0.063 on T against "
              "half b (and against half a beside)"),
    'holds': ("a point that falls (rule 3; E195's eight_class 'falls'): on T against half b lower by more than 0.063 "
              "and twice its standard error; on the eight wirings no megamat stage (E191's guard_record, E139's "
              "stages' clause) and no held-out panel (E192's panel_classes) worse beyond its own spread, and every "
              "band kept"),
    'stands_in': ("E195's eight_class 'may stand in': on the eight wirings no megamat stage and no held-out panel worse "
                  "beyond its own spread, megamat's stage error (the eight wirings against all the flies) not higher "
                  "beyond the wirings' 0.020, and every band kept; no fall is claimed"),
    'firmly': 'a class outside every near-tie',
    'near_tie': ("a class whose margin is inside twice its standard error, or on which the wirings or the halves "
                 "disagree; named, it turns no letter"),
    'change': 'from the fitted model (E192\'s A1-base, its own drive) on the same wirings and the same flies',
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c), (d) that applies; (e) beside',
    'z': "Step 0 stops it: the lead is those flies' or one odor's (1 in 3).",
    'a': 'The refit falls and holds (1 in 30). It goes to Tom and Yang with its panels and its twin.',
    'b': 'It stands in firmly and the lead is kept (1 in 5).',
    'c': 'It stands in firmly and the lead is lost (1 in 6).',
    'd': 'It stands in only inside near-ties, or a stage or a panel pays (1 in 4).',
    'e': ("A realism flag on an APL16 read (1 in 4): under the spikes response rate rho with APL on fell to 0.44 on "
          "record, against the band's edge of 0.37."),
}
CLOSES: Dict[str, str] = {
    'z_c_d': ("With (z), (c) or (d): the spike drive is closed at megamat's stages at these factors, and the family's "
              "graded drive stays. No read of it follows."),
    'b': ("With (b): it goes to Tom and Yang as a calyx that megamat's stages do not tell from the fitted model's, "
          "with a held-out gain and the drive that anatomy favors. Whether it is named a base is theirs."),
}
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read, with any flag posted as 'Realism flag:'. Those reads involve paa, euc and "
    "-aPine at stand-in ORN concentrations; megamat's, validation2's and the mixtures' do not.",
    "Megamat's response rate is held at the fitted model's 0.0915 (the flies' 0.0915).",
    "Named in advance as hard to defend: each point's factor on APL (the hold raised APL's weights 1.47 to 2.74 times "
    "under the spikes alone), the boutons' share of APL's inhibition (0.41 at the fitted model against the "
    "connectome's 0.105), and an additive term of the PN normalization at about 32 times the family's.",
)
STATEMENTS: Tuple[str, ...] = (
    "Step 0 reads saved runs only: E195's gated reads of validation2 under Sb at the fitted model (tags "
    "A1-Sb_validation2_<wiring>, E195's read folders and the archive's data/model_outputs/E195_apl_drive_stages/read/) "
    "and the fitted model's own validation2 runs (E136's A1 reads, E192's fitted_loader), on the eight wirings.",
    "Step 0's check comes first: E192's panel_changes of E136's panel_values (E195's registered names, E139's measure, "
    "strength by odor) gives validation2's change of record, -0.057 (0.006), lower on 8 of 8 wirings, per wiring to "
    "1e-9 of the lock's values of record and of E195's score.json; if not, step 0 stops with no verdict.",
    "No file of E136, E151, E192, E193 or E195 is changed; their functions are imported.",
    "Steps I, 1, 2, 3 and the twin are written by the fit's half of the code, under this lock or an amendment of it "
    "(E190's amended_from) made before any of their reads.",
)
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='halves_reading', point="'validation2 under the spike drive against each half of its baseline flies'",
         chosen=("the baseline flies are set k, E134's six that every score uses; the halves E158's of "
                 "'validation2/k', read by E193's panel_entries (each half's flies set the curve and the noise, set "
                 "k's reference; strength by odor), on the eight wirings; the change the mean over the wirings of the "
                 "per-wiring change, its standard error the SD over sqrt(8) (E192's _mean_se); 'lower beyond 0.038' "
                 "read as worded, the mean change below -0.038, with a near-tie (the margin inside twice the standard "
                 "error) named beside, turning nothing"),
         why="E193 read validation2's six by these halves; the entry's bar is validation2's spread, 0.038"),
    dict(id='sets_wirings', point="'against sets i and j' (E193's reading)",
         chosen=("E193's sets_ij form (E151's read_population with the set's flies, set_reference of the set, the "
                 "strength view's error) for Sb at the fitted model less the fitted model's on the same wiring, on the "
                 "eight wirings, where E195's gated reads hold validation2; T's four beside; 'lower by twice its "
                 "standard error' read as the mean change below 0 by more than twice the SD over sqrt(n); a set "
                 "E151's reader refuses leaves the clause unread (no verdict), named"),
         why="E193 read the sets on T, where its points were read; here validation2 is read on all eight"),
    dict(id='by_odor_reading', point="'by odor' and 'no one odor carries more than half of the fall'",
         chosen=("on the reading of record (all six baseline flies, E136's score_panels: E134's lock, its FlyCache "
                 "and fly_side_read, E134's breadth edges, the measure's parts): E138's odor_entries terms of the "
                 "strength view's squared error per wiring and odor, checked against the record's per-wiring errors "
                 "to 1e-9; an odor's fall the fitted model's term less Sb's, its mean over the eight wirings; its "
                 "share that over the sum over odors (the fall of the squared error); the clause holds when no "
                 "odor's share is above 0.5; each half's shares (E193's odor_parts on E193's half entries, the mean "
                 "over the eight wirings) beside, named where one is above 0.5"),
         why="the lead is the reading of record's fall; E193's odor_parts is the queue's form of an odor's share"),
    dict(id='reproduction', point="step 0's check of E195's -0.057 (0.006)",
         chosen=("E192's panel_changes on E136's panel_values for A1-Sb against A1-base on the eight wirings, under "
                 "E195's registered block (as E195's final_records read it), against the lock's values of record and "
                 "E195's score.json to 1e-9 per wiring; 8 of 8 lower"),
         why="the stop rule's readings must stand on the number of record"),
    dict(id='fit_loss', point="'the loss is megamat's stage error against half a, the mean over the hemibrain's "
                              "wiring and M1'",
         chosen=("E136's StageLoss on the two wirings (the population errors of their mean views, the root mean "
                 "square over the four stages) against half a, plus E136's hold penalty, as E136's fit reads its S "
                 "wirings; each wiring's own stage error beside in the history"),
         why="'E136's search' takes its loss's form; the wirings are Tom's of 2026-12-20 10:11"),
    dict(id='fit_start', point="'from the fitted model's point'",
         chosen=("x0 E136's fit_A1.json best_z (four coordinates, in the lock); the first simplex at E136's FIRST_STEP "
                 "from there; the restart from the best evaluation at half the steps when at least E136's "
                 "RESTART_MIN_LEFT calls are left; the coordinates clipped to E136's BOUNDS with its penalty"),
         why="E136's fit starts at 0 (the family); here the fitted model's point is the start"),
    dict(id='drive_in_fit', point="the drive in E136's ArmModel",
         chosen=("A1's search rebuilds a wiring whenever the normalization's two terms change; the drive is set by "
                 "E195's set_drive on every build before any of its simulations and checked after each call's runs "
                 "(E195's check_drive)"),
         why="a rebuilt model takes olfsysm's default drive"),
    dict(id='hold', point="'with E136's hold and bounds'",
         chosen=("E136's ArmModel.hold as A1 has it: secant_hold of the APL-off count by the threshold (range 0.1 to "
                 "10), then of the APL-on count by the APL->KC scale with KC->APL and bouton->APL tied (range 0.1 to "
                 "10, A1's APL being subtractive), HOLD_TOL, HOLD_MAX_SIMS, HOLD_FIRST_MAX_SIMS, the hold penalty; a "
                 "hold at an end named"),
         why="the entry names E136's hold for the fit; E195's reads held by E191's (E139's form)"),
    dict(id='identity', point="step I: 'identities under the spike drive (E195's two saved reads returned)'",
         chosen=("the fit's path at its start (the fitted point, Sb) on real and M1 against E195's saved reads "
                 "A1-Sb_megamat_real and A1-Sb_megamat_M1: 0 differing spike counts and responses with APL on and "
                 "off (E195's part I criterion); E195 held those reads by E191's hold and the fit holds by E136's, "
                 "so whether the two holds reach the same parameters is the first thing step I finds out; if not, "
                 "the fit's half amends this lock before any fit read, naming the difference"),
         why="the entry names the two saved reads; the hold forms differ"),
    dict(id='budget', point="'192 reads; 352 with the twin' beside the Design's 2 + 160 + 4 + 28",
         chosen=("192 = the fit's 160 + step 2's 4 + step 3's 28; step I's 2 are beside it (the Design lists them, "
                 "the budget line's sum leaves them out); step 3's megamat reads on T are step 2's, so at most 190 "
                 "reads are listed before the twin; the twin's 160 make 352"),
         why="the entry's two counts differ by step I's 2"),
    dict(id='step3_path', point="step 3's reads of the fit's point off megamat and on the six other wirings",
         chosen=("the fit's half writes the path (E136's read_at form: the point's coordinates on the panel's input, "
                 "both counts held at E136's read_targets, the drive set) under an amendment before any step-3 read"),
         why="E195's gated path starts from a base's saved run, which the fit's point has not"),
    dict(id='twin_trigger', point="'only if the point falls beyond 0.063 on T against half b'",
         chosen="the mean change on T against half b below -0.063 (the bar alone, as worded; E195's t_fall beside)",
         why="as worded"),
)


def entry_text(path: Optional[Path] = None) -> str:
    """E199's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph (E195's `entry_text`, for this entry)."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(rf'^\d+\. \*\*{ENTRY_ID}\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry {ENTRY_ID}')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def spec_section(path: Optional[Path] = None) -> str:
    """The planner's section of this entry in SPEC_NOTE, from its heading to the next heading of its level."""
    p = Path(path) if path is not None else H.shared_dir() / SPEC_NOTE
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if s.strip() == SPEC_SECTION), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no section {SPEC_SECTION!r}')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^#{1,3} ', lines[i])), len(lines))
    return '\n'.join(lines[start:end]).rstrip() + '\n'


def fitted_start() -> dict:
    """The fit's start, the fitted model's point: E136's fit_A1.json (under E136's measure, strength by odor) best_z,
    its factors, its best evaluation and the file's sha256. RuntimeError unless its searched coordinates are SEARCHED."""
    with M._family_module() as F:
        p = F.out_dir() / START_RECORD
    fresh(p.parent)
    rec = _read_json(p)
    if not rec:
        raise FileNotFoundError(f'{p}: no fit record of A1')
    if tuple(rec.get('searched') or ()) != SEARCHED:
        raise RuntimeError(f"{p.name}: searched {rec.get('searched')}, not {list(SEARCHED)}")
    return dict(path=_rel(p), sha256=_sha256_file(p), arm=rec.get('arm'), best_eval=int(rec['best_eval']),
                z={k: float(rec['best_z'][k]) for k in SEARCHED},
                factors={k: float(rec['factors'][k]) for k in SEARCHED}, pn_kws=rec.get('pn_kws'),
                measure=rec.get('measure'), queue_commit=rec.get('queue_commit'))


def search_record() -> dict:
    """E136's search as the fit takes it: its bounds and first steps for SEARCHED, its tolerances, the restart, the
    bound penalty and the hold's constants (A1's APL subtractive: the APL factor's range E136's HOLD_RANGE)."""
    F0 = M._e136()
    return dict(
        method='Nelder-Mead on log factors (scipy, initial simplex x0 + first steps)', searched=list(SEARCHED),
        words=FACTOR_WORDS, bounds={k: list(F0.BOUNDS[k]) for k in SEARCHED},
        first_step={k: float(F0.FIRST_STEP[k]) for k in SEARCHED}, xatol=F0.XATOL, fatol=F0.FATOL,
        bound_penalty_per=F0.BOUND_PENALTY_PER, restart_min_left=F0.RESTART_MIN_LEFT, restart_steps='half',
        at_bound=dict(rel=F0.AT_BOUND_REL, hz=F0.AT_BOUND_HZ), max_calls=MAX_CALLS, wirings=list(FIT_WIRINGS),
        half=FIT_HALF, half_e136=HALF_E136[FIT_HALF], stages=list(F0.LOSS_STAGES),
        loss="E136's StageLoss (the wirings' mean views, RMS over the stages) + E136's hold penalty",
        hold=dict(form="E136's ArmModel.hold (secant_hold)", thr_range=list(F0.HOLD_RANGE),
                  apl_range=list(F0.HOLD_RANGE), tol=F0.HOLD_TOL, max_sims=F0.HOLD_MAX_SIMS,
                  first_max_sims=F0.HOLD_FIRST_MAX_SIMS, miss_penalty_per=F0.HOLD_MISS_PER,
                  slope0=dict(F0.HOLD_SLOPE0), tied=list(F0.FACTORS['apl']), off_zero=list(F0.OFF_ZERO)))


def e195_of_record() -> dict:
    """Validation2's change of record under Sb at the fitted model (E195's score.json, finals A1-Sb, E192's
    panel_changes on the eight wirings), with the score's sha256 and commit."""
    p = E.out_dir() / E.SCORE_FILE
    fresh(p.parent)
    sc = _read_json(p)
    v2 = (((sc.get('finals') or {}).get(ARM_NAME) or {}).get('panel_changes') or {}).get(V2_KEY_NAME)
    if not v2:
        raise FileNotFoundError(f"{p}: no {ARM_NAME} validation2 change in its finals")
    return dict(source=f"E195's {E.SCORE_FILE}: finals {ARM_NAME} panel_changes {V2_KEY_NAME}", path=_rel(p),
                sha256=_sha256_file(p), score_time=sc.get('time'), score_queue_commit=sc.get('queue_commit'),
                change=float(v2['change']), se=float(v2['se']), n=int(v2['n']),
                changes={w: float(v) for w, v in v2['changes'].items()}, bar=float(v2['bar']),
                n_lower=int(sum(float(v) < 0 for v in v2['changes'].values())),
                fitted_model_level=1.072, words="-0.057 (0.006) against 0.038, lower on 8 of 8 wirings")


def step0_flies() -> dict:
    """The flies step 0 reads: set k's six and its halves (E193's half_flies of 'validation2/k', E158's halves), sets
    i and j (E151's SETS_OF_FLIES, with their odors)."""
    from experiments import E151_validation2_other_flies as E151
    G = _e193()
    return dict(baseline=list(E151.SETS_OF_FLIES['k']['flies']),
                halves={h: list(G.half_flies(G.V2_READING, h)) for h in HALVES},
                sets={s: dict(flies=list(E151.SETS_OF_FLIES[s]['flies']), odors=list(E151.SETS_OF_FLIES[s]['odors']))
                      for s in SETS_IJ})


def lock_contents() -> dict:
    """The definitions the lock fixes before any read: the entry's text and the planner's section, the drive, the
    fit's search (E136's, from the fitted model's point) and loss, the wirings, the bars, the classes, "the lead is
    kept", the budget and the steps, step 0's readings and stop rule, the outcomes, realism, STATEMENTS and
    OPEN_POINTS, the values of record step 0 must reproduce, and the reused experiments' locks' sha256."""
    from experiments import E151_validation2_other_flies as E151
    et = entry_text()
    sec = spec_section()
    note = H.shared_dir() / SPEC_NOTE
    G = _e193()
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, section=SPEC_SECTION, section_sha256=_sha_text(sec), sha256=_sha256_file(note)),
        definitions=DEFINITIONS,
        drive=dict(arm=DRIVE, base=FITTED, words=E.ARM_WORDS[DRIVE], **E.ARM_DRIVES[DRIVE],
                   graded=dict(arm=GRADED, words=E.ARM_WORDS[GRADED], **E.ARM_DRIVES[GRADED]),
                   bouton_scale=E.BOUTON_SCALE, set_by="E195's set_drive", checked_by="E195's check_drive"),
        fit=dict(search_record(), start=fitted_start()),
        wirings=dict(fit=list(FIT_WIRINGS), T=list(T_WIRINGS), other=list(OTHER_WIRINGS), all=list(ALL_WIRINGS)),
        halves=dict(HALF_E136), panels=list(PANELS),
        bars=dict(megamat=MEGAMAT_BAR, stand_in=STAND_IN_BAR, se_times=SE_TIMES, stages=STAGE_BARS,
                  panels=PANEL_BARS, validation2=V2_BAR, step2_stop=STEP2_STOP_BAR, odor_max_share=ODOR_MAX_SHARE,
                  megamat_ruling="Tom, 2026-12-20 10:40: megamat's bar is 0.063, the model flies' spread"),
        classes=CLASSES, lead_kept=dict(words=DEFINITIONS['lead_kept'], bar=V2_BAR, se_times=SE_TIMES,
                                         wirings=list(ALL_WIRINGS), sets=list(SETS_IJ)),
        budget=dict(reads=BUDGET, with_twin=BUDGET_WITH_TWIN, identity=N_IDENTITY_READS, fit=FIT_READS,
                    step2=STEP2_READS, step3=STEP3_READS, twin=TWIN_READS, steps=STEPS),
        step0=dict(stop_rule=DEFINITIONS['step0_stop_rule'], readings=list(READINGS), arm=ARM_NAME, base=BASE_NAME,
                   key=V2_KEY_NAME, wirings=list(ALL_WIRINGS), flies=step0_flies(), half_reading=G.V2_READING,
                   record_tol=RECORD_TOL, view_tol=VIEW_TOL,
                   verdicts=dict(passes="'pass': the fit is made", stops="'z': the entry ends with a one-page note")),
        outcomes=OUTCOMES, closes=CLOSES, realism=list(REALISM), statements=list(STATEMENTS),
        open_points=list(OPEN_POINTS),
        values_of_record=dict(e195_validation2=e195_of_record(), megamat_rate=0.0915, flies_T_b=0.856,
                              fitted_model_T_b=M.FITTED_MODEL, fitted_model_all8=0.815,
                              e195_sb_at_a1_all8=dict(megamat=0.001, pn_bouton=0.020, cmix_on=0.028,
                                                      validation2_on=-0.057),
                              bouton_share_fitted=0.41, bouton_share_synapses=0.105),
        locks=dict(e195=_sha256_file(E.LOCK_COPY), e193=_sha256_file(G.LOCK_COPY), e192=_sha256_file(Q.LOCK_COPY),
                   e151=_sha256_file(E151.LOCK_COPY)),
        time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'spec_note', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`) written to experiments/E199_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Once step 0 has run, a new lock may change only VOLATILE entries and the
    commits (amend it otherwise)."""
    rec = lock_contents()
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        changed = sorted(k for k in set(old) | set(rec) if k not in VOLATILE and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), sort_keys=True) != json.dumps(rec.get(k), sort_keys=True))
        if (out_dir() / STEP0_JSON).exists() and changed:
            raise RuntimeError(f'step 0 has run and the new lock changes {changed}; amend it instead')
        rec['previous_lock_sha256'] = _sha256_file(LOCK_COPY)
    text = json.dumps(_js(rec), indent=1) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E199_lock.json committed with no uncommitted change, unless not `check_git`);
    results/.../lock.json must hold the same bytes, or the same lock with amendments appended (E190's
    `amended_from`). PermissionError otherwise. Its sha256 in 'sha256', the shared copy's in 'results_sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    fresh(out_dir())
    mine = LOCK_COPY.read_text()
    if not lock_path().exists() or not M.amended_from(lock_path().read_text(), mine):
        raise PermissionError(f'{lock_path()} is neither {LOCK_COPY.name} nor it amended')
    lock = json.loads(mine)
    lock['sha256'] = _sha256_file(LOCK_COPY)
    lock['results_sha256'] = _sha256_file(lock_path())
    return lock


def copy_lock(check_git: bool = True) -> str:
    """The committed lock copied to results/.../lock.json, refused unless committed and the shared copy is the same or
    the lock before it (E195's `copy_lock`)."""
    from kcq import stage_readings as R
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    mine = LOCK_COPY.read_text()
    fresh(out_dir())
    if lock_path().exists():
        cur = lock_path().read_text()
        if cur == mine:
            return _sha256_file(lock_path())
        if not M.amended_from(mine, cur):
            raise PermissionError(f'{LOCK_COPY.name} is not {lock_path()} amended: not copied')
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(mine)
    os.replace(tmp, lock_path())
    return _sha256_file(lock_path())


def _e193():
    from experiments import E193_pooled_glomerulus_gains as G
    return G


# ---------------------------------------------------------------------------
# step 0 (no simulation): the readings

STEP0_JSON = 'step0.json'
STEP0_SUMMARY = 'step0_summary.csv'
STEP0_WIRINGS = 'step0_wirings.csv'
STEP0_ODORS = 'step0_odors.csv'


def step0_loaders() -> Dict[str, object]:
    """The two names step 0 reads under E195's `registered`: E195's reads under Sb at the fitted model (its
    `name_loader`) and the fitted model's own runs (E192's `fitted_loader`)."""
    return {ARM_NAME: E.name_loader(FITTED, DRIVE), BASE_NAME: Q.fitted_loader()}


def step0_runs(F, wirings: Sequence[str] = ALL_WIRINGS) -> Tuple[Dict[str, object], Dict[str, object]]:
    """Inside E195's `registered` block: (Sb's runs, the fitted model's runs) on validation2 per wiring (E136's
    `load_read` of the registered names). FileNotFoundError naming every missing run."""
    arm = {w: F.load_read(F.ReadPoint(ARM_NAME, V2, w, None)) for w in wirings}
    base = {w: F.load_read(F.ReadPoint(BASE_NAME, V2, w, None)) for w in wirings}
    miss = [f'{n} {w}' for n, d in ((ARM_NAME, arm), (BASE_NAME, base)) for w, r in d.items() if r is None]
    if miss:
        raise FileNotFoundError(f'step 0: validation2 runs not saved: {miss}')
    return arm, base


def change_record(arm_v: Mapping[str, float], base_v: Mapping[str, float], wirings: Sequence[str]) -> dict:
    """Per-wiring values of Sb and of the fitted model, the change (Sb less the fitted model), its mean and standard
    error (E192's `_mean_se`: SD over sqrt(n)), the levels and the number of wirings lower (pure)."""
    d = {w: float(arm_v[w]) - float(base_v[w]) for w in wirings}
    m, se = Q._mean_se(list(d.values()))
    return dict(change=m, se=se, n=len(d), changes=d, arm={w: float(arm_v[w]) for w in wirings},
                base={w: float(base_v[w]) for w in wirings},
                arm_level=float(np.mean([arm_v[w] for w in wirings])),
                base_level=float(np.mean([base_v[w] for w in wirings])),
                n_lower=int(sum(v < 0 for v in d.values())))


def record_reading(F, wirings: Sequence[str] = ALL_WIRINGS) -> dict:
    """Validation2's reading of record inside E195's `registered` block: E136's score_panels and panel_values of both
    names on `wirings` (E195's `panel_values_of`) and E192's panel_changes, as E195's final_records read it."""
    pv = E.panel_values_of(F, [ARM_NAME, BASE_NAME], list(wirings))
    ch = Q.panel_changes(pv[ARM_NAME], pv[BASE_NAME], list(wirings))
    if ch.get(V2_KEY_NAME) is None:
        raise FileNotFoundError(f'step 0: validation2 is not read on {list(wirings)} for both names')
    rec = change_record(pv[ARM_NAME][V2_KEY], pv[BASE_NAME][V2_KEY], wirings)
    rec['panel_changes'] = ch[V2_KEY_NAME]
    return rec


def reproduction_check(rec: Mapping, of_record: Mapping, tol: float = RECORD_TOL) -> dict:
    """Whether a reading of record reproduces E195's (pure): the mean change, its standard error, n and every wiring's
    change within `tol`, and the number of wirings lower the same."""
    diffs = {'change': abs(float(rec['change']) - float(of_record['change'])),
             'se': abs(float(rec['se']) - float(of_record['se']))}
    ws = set(rec['changes']) | set(of_record['changes'])
    for w in sorted(ws):
        a, b = rec['changes'].get(w), of_record['changes'].get(w)
        diffs[w] = float('inf') if a is None or b is None else abs(float(a) - float(b))
    ok = bool(int(rec['n']) == int(of_record['n']) and all(v <= tol for v in diffs.values())
              and int(rec['n_lower']) == int(of_record.get('n_lower', rec['n_lower'])))
    return dict(reproduced=ok, max_abs_diff=float(max(diffs.values())), diffs=diffs, tol=tol,
                change=float(rec['change']), se=float(rec['se']), n=int(rec['n']), n_lower=int(rec['n_lower']),
                of_record=dict(change=float(of_record['change']), se=float(of_record['se']), n=int(of_record['n'])))


def record_populations(F, runs: Mapping[str, object], wirings: Sequence[str] = ALL_WIRINGS):
    """Validation2's KC-soma populations of `runs` per wiring and the reference, as E136's score_panels reads them
    (E134's lock, kcq.stage_readings' default FlyCache, each wiring's seed index; the reference
    kcq.population_fit's fly_reference of E134's fly_side_read of the flies on the odors they share with the model,
    E134's breadth edges, the measure's parts). Inside E195's `registered` block (E136's measure in force)."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as P
    from kcq import stage_readings as R
    flies = R.FlyCache()
    lock = R.require_lock()
    key = ('kc_soma',) + V2_KEY[1:]
    pops = []
    for w in wirings:
        rd = R.read_run(runs[w], stages=['kc_soma'], lock=lock, flies=flies, seed_index=F.seed_index(w))
        if key not in rd.populations:
            raise RuntimeError(f'{getattr(runs[w], "tag", w)}: no {key} read ({rd.skipped})')
        pops.append(rd.populations[key])
    fp, have = B.fly_side_read(flies.get(key))
    od = [o for o in pops[0].values.columns if o in set(have)]
    ref = P.fly_reference(fp, od, B.breadth_edges(len(od)), parts=F.measure_parts(F.MEASURES[F.MEASURE]))
    return pops, ref


def odor_terms(pops: Sequence, ref, wirings: Sequence[str]) -> pd.DataFrame:
    """Each wiring's and odor's term of the strength view's squared error (E138's `odor_entries`, no common row):
    columns wiring, odor (abbreviation), term, view_error."""
    from experiments import E138_strength_by_odor_entries as E138
    ent = E138.odor_entries(list(pops), ref, names=list(wirings), common=False)
    return pd.DataFrame(dict(wiring=ent['row'].astype(str), odor=[H.odor_abbrev(str(o)) for o in ent['odor']],
                             term=ent['view_term'].astype(float), view_error=ent['view_error'].astype(float)))


def odor_shares(terms_arm: pd.DataFrame, terms_base: pd.DataFrame) -> pd.DataFrame:
    """Each odor's part of the fall of the squared error (pure on `odor_terms`' frames): per wiring the fitted model's
    term less Sb's, the mean over the wirings ('fall_sq'), its share of the sum over odors ('share'; NaN when the sum
    is not positive), and the number of wirings on which the odor's term fell. Sorted by share, largest first."""
    a = terms_arm.set_index(['wiring', 'odor'])['term']
    b = terms_base.set_index(['wiring', 'odor'])['term']
    d = (b - a.reindex(b.index)).rename('fall').reset_index()
    g = d.groupby('odor', sort=False)['fall']
    out = pd.DataFrame(dict(fall_sq=g.mean(), n_wirings_fell=g.apply(lambda x: int((x > 0).sum())),
                            n_wirings=g.size())).reset_index()
    tot = float(out['fall_sq'].sum())
    out['share'] = out['fall_sq'] / tot if tot > 0 else np.nan
    return out.sort_values('share', ascending=False, na_position='last').reset_index(drop=True)


def view_check(terms: pd.DataFrame, values: Mapping[str, float], tol: float = VIEW_TOL) -> dict:
    """Whether E138's per-wiring view errors equal the record's per-wiring errors (pure): the largest difference."""
    ve = terms.groupby('wiring')['view_error'].first()
    diffs = {w: abs(float(ve[w]) - float(v)) if w in ve.index else float('inf') for w, v in values.items()}
    return dict(exact=bool(all(x <= tol for x in diffs.values())), max_abs_diff=float(max(diffs.values())), tol=tol)


def half_reading(runs_arm: Mapping[str, object], runs_base: Mapping[str, object], half: str,
                 wirings: Sequence[str] = ALL_WIRINGS) -> dict:
    """Validation2 against a half of its baseline flies (E193's reading: E158's halves of set k, `panel_entries`, the
    six's strength error by `term_error` on `panel_frame`), Sb less the fitted model per wiring (`change_record`), and
    each odor's share of the fall (E193's `odor_parts` per wiring, the mean over the wirings, its share of the sum)."""
    G = _e193()
    E184 = M._e184()
    E0 = G.panel_frame(V2, half)
    Ea, Eb = G.panel_entries(dict(runs_arm), V2, half), G.panel_entries(dict(runs_base), V2, half)
    va = {w: Ea.frame[w].to_numpy(dtype=float) for w in wirings}
    vb = {w: Eb.frame[w].to_numpy(dtype=float) for w in wirings}
    rec = change_record({w: G.term_error(E0, va[w]) for w in wirings}, {w: G.term_error(E0, vb[w]) for w in wirings},
                        wirings)
    per = [G.odor_parts(E0, E184.residuals(E0, va[w]), E184.residuals(E0, vb[w])).set_index(['stage', 'odor'])['fall_sq']
           for w in wirings]
    pt = pd.concat(per, axis=1)
    sh = pd.DataFrame(dict(fall_sq=pt.mean(axis=1), n_wirings_fell=(pt > 0).sum(axis=1).astype(int),
                           n_wirings=pt.notna().sum(axis=1).astype(int))).reset_index().drop(columns='stage')
    tot = float(sh['fall_sq'].sum())
    sh['share'] = sh['fall_sq'] / tot if tot > 0 else np.nan
    rec['odors'] = sh.sort_values('share', ascending=False, na_position='last').reset_index(drop=True)
    rec['flies'] = list(G.half_flies(G.V2_READING, half))
    return rec


def set_reading(runs_arm: Mapping[str, object], runs_base: Mapping[str, object], set_name: str,
                wirings: Sequence[str] = ALL_WIRINGS) -> dict:
    """Validation2 against set i or j (E193's `sets_ij` form: E151's read_population with the set's flies and
    set_reference of the set, the strength view's error), Sb less the fitted model per wiring (`change_record`); a set
    E151's reader refuses gives {'dropped': why} (the clause is then unread)."""
    from experiments import E151_validation2_other_flies as E151
    try:
        cache, ref = E151._fly_cache(E151.set_flies(set_name)), E151.set_reference(set_name)

        def err(run, w):
            return float(E151.score_population(E151.read_population(run, w, cache), ref)[1].views['strength'])
        rec = change_record({w: err(runs_arm[w], w) for w in wirings}, {w: err(runs_base[w], w) for w in wirings},
                            wirings)
        rec['flies'] = list(E151.set_flies(set_name))
        return rec
    except Exception as e:      # E193's fallback: the set is dropped and the record says why
        return dict(dropped=f'{type(e).__name__}: {e}'[:300])


# ---------------------------------------------------------------------------
# step 0's rule (pure)

def halves_clause(halves: Mapping[str, Optional[Mapping]], bar: float = V2_BAR, se_times: float = SE_TIMES) -> dict:
    """'lower beyond 0.038 against both halves' (pure): each half's mean change below -bar; each half's margin (how
    far below -bar, positive when beyond) and its near-tie (the margin inside `se_times` standard errors) beside,
    turning nothing. 'holds' None while a half is unread."""
    per, failed = {}, []
    for h in HALVES:
        c = halves.get(h)
        if not c or c.get('change') is None:
            return dict(holds=None, halves=per, failed=[], bar=bar, why=f'half {h} unread')
        ch, se = float(c['change']), float(c['se'])
        ok = bool(ch < -bar)
        per[h] = dict(change=ch, se=se, lower_beyond_bar=ok, margin=float(-bar - ch),
                      near_tie=bool(abs(ch + bar) <= se_times * se))
        if not ok:
            failed.append(h)
    return dict(holds=not failed, halves=per, failed=failed, bar=bar,
                near_ties=[h for h in HALVES if per[h]['near_tie']])


def sets_clause(sets: Mapping[str, Optional[Mapping]], se_times: float = SE_TIMES) -> dict:
    """'lower by twice its standard error on sets i and j' (pure): each set's mean change below 0 by more than
    `se_times` standard errors. 'holds' None while a set is unread or dropped."""
    per, failed = {}, []
    for s in SETS_IJ:
        c = sets.get(s)
        if not c or c.get('change') is None:
            why = (c or {}).get('dropped') or 'unread'
            return dict(holds=None, sets=per, failed=[], why=f'set {s}: {why}')
        ch, se = float(c['change']), float(c['se'])
        ok = bool(ch < 0 and -ch > se_times * se)
        per[s] = dict(change=ch, se=se, lower_by_se=ok, margin=float(-ch - se_times * se), z=float(-ch / se)
                      if se > 0 else float('inf') if ch < 0 else float('-inf'))
        if not ok:
            failed.append(s)
    return dict(holds=not failed, sets=per, failed=failed, se_times=se_times)


def odor_clause(shares: Optional[pd.DataFrame], max_share: float = ODOR_MAX_SHARE) -> dict:
    """'no one odor carries more than half of the fall' (pure on `odor_shares`' frame): the largest share at or under
    `max_share`; False where the fall is not positive (no fall to share); None while unread."""
    if shares is None or not len(shares):
        return dict(holds=None, why='unread')
    if not np.isfinite(shares['share']).any():
        return dict(holds=False, why='the squared error does not fall', top_odor=None, top_share=None)
    top = shares.loc[shares['share'].idxmax()]
    ok = bool(float(top['share']) <= max_share)
    return dict(holds=ok, top_odor=str(top['odor']), top_share=float(top['share']), max_share=max_share,
                over=[str(o) for o, s in zip(shares['odor'], shares['share']) if np.isfinite(s) and s > max_share])


def stop_rule(halves: Mapping, sets: Mapping, odors: Mapping) -> dict:
    """Step 0's verdict (pure on the three clauses): 'pass' (the fit is made) when all three hold; 'z' (the entry
    ends with a one-page note) when any is false, naming each failed condition; None while one is unread (no
    verdict)."""
    parts = dict(halves=halves, sets=sets, odors=odors)
    failed = []
    if halves.get('holds') is False:
        failed.append('not lower beyond 0.038 against half ' + ' and half '.join(halves['failed']))
    if sets.get('holds') is False:
        failed.append('not lower by twice its standard error on set ' + ' and set '.join(sets['failed']))
    if odors.get('holds') is False:
        failed.append(f"one odor carries more than half of the fall ({odors.get('top_odor')}: "
                      f"{odors.get('top_share')})" if odors.get('top_odor') else str(odors.get('why')))
    unread = [k for k, v in parts.items() if v.get('holds') is None]
    if failed:
        return dict(verdict='z', failed=failed, unread=unread)
    if unread:
        return dict(verdict=None, failed=[], unread=unread)
    return dict(verdict='pass', failed=[], unread=[])


def lead_kept(record: Optional[Mapping], sets: Mapping[str, Optional[Mapping]], bar: float = V2_BAR,
              se_times: float = SE_TIMES) -> dict:
    """'The lead is kept' (pure): validation2 with APL on lower than the fitted model's beyond `bar` on the eight
    wirings against its baseline flies (the reading of record's mean change), and lower by `se_times` standard errors
    on sets i and j (`sets_clause`); a near-tie (the record's margin inside `se_times` standard errors) beside. None
    while a part is unread."""
    if not record or record.get('change') is None:
        return dict(kept=None, why='the reading of record is unread')
    ch, se = float(record['change']), float(record['se'])
    sc = sets_clause(sets, se_times)
    rec_ok = bool(ch < -bar)
    near = bool(abs(ch + bar) <= se_times * se)
    if sc['holds'] is None:
        return dict(kept=None, record_lower_beyond_bar=rec_ok, near_tie=near, sets=sc, why=sc.get('why'))
    return dict(kept=bool(rec_ok and sc['holds']), record_lower_beyond_bar=rec_ok, near_tie=near, sets=sc,
                firm=bool(rec_ok and sc['holds'] and not near))


# ---------------------------------------------------------------------------
# step 0: the part

def step0_record(log=print) -> dict:
    """Step 0 from saved runs (no simulation): the reproduction check, the reading of record and its odors, each half,
    sets i and j, the clauses and the verdict. RuntimeError if the check fails (no verdict) or E138's view errors are
    not the record's."""
    t0 = time.time()
    lock = require_lock()
    of_record = (lock.get('values_of_record') or {}).get('e195_validation2') or e195_of_record()
    live = e195_of_record()
    with E.registered(step0_loaders()) as F:
        arm, base = step0_runs(F)
        rec = record_reading(F)
        check = reproduction_check(rec, of_record)
        check['against_live_score'] = reproduction_check(rec, live)['reproduced']
        log(f"E199 step 0 check: validation2 under Sb at the fitted model {rec['change']:+.4f} ({rec['se']:.4f}), lower "
            f"on {rec['n_lower']} of {rec['n']} wirings, from {rec['base_level']:.3f}; E195's of record "
            f"{of_record['change']:+.4f} ({of_record['se']:.4f}): reproduced {check['reproduced']} (largest difference "
            f"{check['max_abs_diff']:.2e})")
        if not check['reproduced'] or not check['against_live_score']:
            raise RuntimeError(f"step 0's check fails: E195's validation2 change is not reproduced ({check})")
        pa, ref = record_populations(F, arm)
        pb, _ = record_populations(F, base)
        ta, tb = odor_terms(pa, ref, ALL_WIRINGS), odor_terms(pb, ref, ALL_WIRINGS)
        vc = dict(arm=view_check(ta, rec['arm']), base=view_check(tb, rec['base']))
        if not (vc['arm']['exact'] and vc['base']['exact']):
            raise RuntimeError(f"E138's view errors are not the record's: {vc}")
        rec['odors'] = odor_shares(ta, tb)
    halves = {h: half_reading(arm, base, h) for h in HALVES}
    sets = {s: set_reading(arm, base, s) for s in SETS_IJ}
    sets_t = {s: (None if 'dropped' in sets[s] else
                  change_record(sets[s]['arm'], sets[s]['base'], T_WIRINGS)) for s in SETS_IJ}
    hc = halves_clause(halves)
    sc = sets_clause(sets)
    oc = odor_clause(rec['odors'])
    beside = {h: odor_clause(halves[h]['odors']) for h in HALVES}
    verdict = stop_rule(hc, sc, oc)
    out = dict(
        experiment=EXPERIMENT, part='step0', lock_sha256=lock['sha256'], check=check, view_check=vc,
        of_record=of_record, record={k: v for k, v in rec.items() if k not in ('odors', 'panel_changes')},
        record_panel_changes=rec['panel_changes'],
        halves={h: {k: v for k, v in r.items() if k != 'odors'} for h, r in halves.items()},
        sets=sets, sets_on_T_beside=sets_t,
        clauses=dict(halves=hc, sets=sc, odors=oc, odors_by_half_beside=beside),
        lead_kept_beside=lead_kept(rec, sets), verdict=verdict,
        odors_top=dict(record=rec['odors'].head(5).to_dict('records'),
                       **{f'half_{h}': halves[h]['odors'].head(5).to_dict('records') for h in HALVES}),
        inputs=dict(arm_tags=[E.read_tag(FITTED, DRIVE, V2, w) for w in ALL_WIRINGS],
                    base=f"{BASE_NAME}: E136's saved A1 reads on validation2 (E192's fitted_loader)",
                    e195_score_sha256=live['sha256'], e195_lock_sha256=_sha256_file(E.LOCK_COPY)),
        seconds=round(time.time() - t0, 1))
    return dict(out, _frames=dict(record=rec, halves=halves, sets=sets))


def summary_rows(out: Mapping) -> pd.DataFrame:
    """step0_summary.csv (pure on step0_record's output): one row per reading, the fitted model's level, Sb's level,
    the change, its standard error, the wirings lower, the condition and whether it holds."""
    rows = []
    fr = out['_frames']
    cond = {'record': f'check: E195 of record {out["of_record"]["change"]:+.4f} ({out["of_record"]["se"]:.4f})',
            'half_a': 'lower beyond 0.038', 'half_b': 'lower beyond 0.038',
            'set_i': 'lower by twice its SE', 'set_j': 'lower by twice its SE'}
    holds = {'record': out['check']['reproduced'],
             **{f'half_{h}': out['clauses']['halves']['halves'].get(h, {}).get('lower_beyond_bar') for h in HALVES},
             **{f'set_{s}': out['clauses']['sets']['sets'].get(s, {}).get('lower_by_se') for s in SETS_IJ}}
    src = {'record': fr['record'], **{f'half_{h}': fr['halves'][h] for h in HALVES},
           **{f'set_{s}': fr['sets'][s] for s in SETS_IJ}}
    for k in READINGS:
        r = src[k]
        if 'dropped' in r:
            rows.append(dict(reading=k, dropped=r['dropped'], condition=cond[k], holds=None))
            continue
        rows.append(dict(reading=k, fitted_model=r['base_level'], spike_drive=r['arm_level'], change=r['change'],
                         se=r['se'], n_wirings=r['n'], n_lower=r['n_lower'], condition=cond[k], holds=holds[k]))
    return pd.DataFrame(rows)


def wiring_rows(out: Mapping) -> pd.DataFrame:
    """step0_wirings.csv (pure): per reading and wiring, the fitted model's error, Sb's and the change."""
    fr = out['_frames']
    src = {'record': fr['record'], **{f'half_{h}': fr['halves'][h] for h in HALVES},
           **{f'set_{s}': fr['sets'][s] for s in SETS_IJ}}
    rows = []
    for k in READINGS:
        r = src[k]
        if 'dropped' in r:
            continue
        for w in ALL_WIRINGS:
            rows.append(dict(reading=k, wiring=w, fitted_model=r['base'][w], spike_drive=r['arm'][w],
                             change=r['changes'][w]))
    return pd.DataFrame(rows)


def odor_rows(out: Mapping) -> pd.DataFrame:
    """step0_odors.csv (pure): per reading (the record, each half) and odor, the fall of the squared error (mean over
    the eight wirings), its share and the wirings on which it fell."""
    fr = out['_frames']
    parts = [fr['record']['odors'].assign(reading='record')]
    parts += [fr['halves'][h]['odors'].assign(reading=f'half_{h}') for h in HALVES]
    df = pd.concat(parts, ignore_index=True)
    return df[['reading', 'odor', 'fall_sq', 'share', 'n_wirings_fell', 'n_wirings']]


def verdict_lines(out: Mapping) -> List[str]:
    """The printed table and verdict (pure)."""
    s = summary_rows(out)
    lines = ["E199 step 0: validation2's KC somata, APL on; Sb at the fitted model against the fitted model (E136's A1, "
             "its own drive), eight wirings, strength by odor, one-fly units, lower is better",
             f"{'reading':<8} {'fitted':>7} {'Sb':>7} {'change':>8} {'SE':>7} {'lower':>6}  condition"]
    for r in s.to_dict('records'):
        if r.get('dropped'):
            lines.append(f"{r['reading']:<8} dropped: {r['dropped']}")
            continue
        lines.append(f"{r['reading']:<8} {r['fitted_model']:7.3f} {r['spike_drive']:7.3f} {r['change']:+8.4f} "
                     f"{r['se']:7.4f} {r['n_lower']:>3}/{r['n_wirings']:<2}  {r['condition']}: {r['holds']}")
    oc = out['clauses']['odors']
    lines.append(f"by odor (record): largest share {oc.get('top_odor')} {oc.get('top_share')}; at most "
                 f"{ODOR_MAX_SHARE}: {oc.get('holds')}")
    for h, c in out['clauses']['odors_by_half_beside'].items():
        lines.append(f"  beside, half {h}: largest share {c.get('top_odor')} {c.get('top_share')}")
    v = out['verdict']
    if v['verdict'] == 'pass':
        lines.append('E199 step 0 verdict: pass (the fit is made)')
    elif v['verdict'] == 'z':
        lines.append('E199 step 0 verdict: stop at (z): ' + '; '.join(v['failed']))
    else:
        lines.append(f"E199 step 0 verdict: none (unread: {v['unread']})")
    return lines


def part_step0(log=print) -> dict:
    """Step 0 (no simulation; refused without the committed lock): `step0_record` written to step0.json with its
    provenance (H.code_commits()), step0_summary.csv, step0_wirings.csv and step0_odors.csv; the table and the verdict
    printed."""
    out = step0_record(log)
    rec = _js({k: v for k, v in out.items() if k != '_frames'})
    rec.update(time=_now(), host=_host(), **_commits())
    _write_json(out_dir() / STEP0_JSON, rec)
    _write_csv(summary_rows(out), STEP0_SUMMARY)
    _write_csv(wiring_rows(out), STEP0_WIRINGS)
    _write_csv(odor_rows(out), STEP0_ODORS)
    for line in verdict_lines(out):
        log(line)
    return rec


# ---------------------------------------------------------------------------
# steps I, 1, 2, 3 and the twin (the fit's half of the code: stubs)

FIT_NAMES: Dict[str, str] = {DRIVE: 'fitSb', GRADED: 'fitgraded'}


def fit_name(drive: str = DRIVE) -> str:
    """A fit's name by its drive: 'fitSb' (step 1), 'fitgraded' (the twin)."""
    if drive not in FIT_NAMES:
        raise ValueError(f'{drive=}')
    return FIT_NAMES[drive]


def call_tag(name: str, i: int, wiring: str) -> str:
    """A fit call's read: '<fit name>_e<i>_<wiring>' (E136's '<arm>_e<i>_<wiring>'), e.g. 'fitSb_e0_real'."""
    if name not in FIT_NAMES.values() or wiring not in FIT_WIRINGS:
        raise ValueError(f'{name=} {wiring=}')
    return f'{name}_e{int(i)}_{wiring}'


def point_tag(name: str, panel: str, wiring: str) -> str:
    """A read of a fit's best point: '<fit name>-best_<panel>_<wiring>'."""
    if name not in FIT_NAMES.values() or panel not in PANELS or wiring not in ALL_WIRINGS:
        raise ValueError(f'{name=} {panel=} {wiring=}')
    return f'{name}-best_{panel}_{wiring}'


def step2_rows(name: str = 'fitSb') -> List[dict]:
    """Step 2's reads: the fit's best point on megamat on T's four wirings."""
    return [dict(tag=point_tag(name, PANEL, w), step='2', name=name, panel=PANEL, wiring=w) for w in T_WIRINGS]


def step3_rows(name: str = 'fitSb') -> List[dict]:
    """Step 3's 28 gated reads (E195's gated_rows' form): megamat and the APL16 input on the six other wirings, then
    validation2 and the mixtures on all eight. Megamat's four on T are step 2's reads (listed once)."""
    rows = [dict(tag=point_tag(name, p, w), step='3', name=name, panel=p, wiring=w) for p in (PANEL, APL16)
            for w in OTHER_WIRINGS]
    rows += [dict(tag=point_tag(name, p, w), step='3', name=name, panel=p, wiring=w) for p in (V2, MIXTURES)
             for w in ALL_WIRINGS]
    return rows


def step2_stops(change_T_b: Optional[float], bar: float = STEP2_STOP_BAR) -> Optional[bool]:
    """Step 2's stop rule (pure): megamat's stage error at the fit's point higher than the fitted model's by more than
    `bar` on T against half b ends the entry at (d). None while unread."""
    return None if change_T_b is None else bool(float(change_T_b) > bar)


def twin_due(change_T_b: Optional[float], bar: float = MEGAMAT_BAR) -> Optional[bool]:
    """The twin's trigger (pure): the point falls beyond `bar` on T against half b (the mean change below -bar, as
    worded; OPEN_POINTS 'twin_trigger'). None while unread."""
    return None if change_T_b is None else bool(float(change_T_b) < -bar)


def build_arm_model(drive: str = DRIVE, wirings: Sequence[str] = FIT_WIRINGS, lock: Optional[Mapping] = None):
    """E136's ArmModel of A1 (its four coordinates, the normalization searched: its mode 'search') on `wirings`, with
    `drive` set by E195's `set_drive` on every build of a wiring before any of its simulations (A1's search rebuilds a
    wiring whenever inhadd or inhsc change: E136's `_rebuild`), and its runs' drive checked by E195's `check_drive`.
    The graded drive (the twin) leaves olfsysm's drive as the family has it."""
    raise NotImplementedError('the fit half of E199')


def fit_loss(runs: Mapping[str, object]) -> Dict[str, float]:
    """E136's StageLoss of a call's runs on FIT_WIRINGS against half a (E136's Flies('fit') under E139's measure,
    LOSS_STAGES; check_pn off, as for A1): 'loss_stages' (megamat's stage error of the two wirings' mean views),
    each stage's error and each wiring's; with E136's hold_penalty, 'loss_sim'."""
    raise NotImplementedError('the fit half of E199')


def part_identity(which: Sequence[str] = FIT_WIRINGS, write: bool = True) -> dict:
    """Step I (2 reads): the fit's path (`build_arm_model` with Sb, E136's hold) at the fitted point (the lock's
    fit.start.z) on `which` against E195's saved reads A1-Sb_megamat_<wiring> (E195's `load_run`): 0 differing spike
    counts and responses with APL on and off (E195's part I criterion; OPEN_POINTS 'identity'), the held parameters'
    relative differences beside; written to identity.json under the lock's sha256."""
    raise NotImplementedError('the fit half of E199')


def identity_state(lock: Optional[Mapping] = None) -> str:
    """'exact', 'failed' or 'missing': step I's record under the lock."""
    raise NotImplementedError('the fit half of E199')


def evaluate_call(model, z: Mapping[str, float], name: str, i: int, lane: str) -> dict:
    """One call of the fit: `model.run(z)` on FIT_WIRINGS (both rates held per wiring by E136's hold), the drive
    checked, `fit_loss`, the call's row (coordinates, loss and parts, each wiring's holds, parameters and rates) and
    each wiring's run saved under `call_tag` (E136's save_eval layout). By claims, a call's two wirings may run on two
    lanes where two are free (the entry's step 1)."""
    raise NotImplementedError('the fit half of E199')


def part_fit(lane: str, drive: str = DRIVE, budget: int = MAX_CALLS, resume: bool = True, log=print) -> dict:
    """Step 1 (and the twin with `drive` GRADED): E136's search (Nelder-Mead on SEARCHED from the lock's start, the
    first simplex at E136's FIRST_STEP, XATOL / FATOL, coordinates clipped to E136's BOUNDS with its penalty, one
    restart from the best at half the steps when at least RESTART_MIN_LEFT calls are left), `budget` calls at most,
    resumable from fit_history_<name>.csv (E136's memo and the holds' warm starts restored); refused without the
    committed lock, before step 0 passes ('pass' in step0.json under this lock) and, for the twin, unless `twin_due`.
    Writes fit_<name>.json (the best call, its coordinates and factors, at_bound, the messages)."""
    raise NotImplementedError('the fit half of E199')


def fit_record(drive: str = DRIVE) -> dict:
    """fit_<name>.json of a fit, {} before it ends."""
    raise NotImplementedError('the fit half of E199')


def read_point(row: Mapping, lock: Mapping) -> dict:
    """One read of a fit's best point (steps 2 and 3): the point's coordinates on the row's panel and wiring with the
    fit's drive, both counts held (megamat by E136's hold at its targets; off megamat by E136's read_at form at E136's
    read_targets, OPEN_POINTS 'step3_path'), every stage saved under `point_tag`."""
    raise NotImplementedError('the fit half of E199')


def part_read(lane: str, steps: Sequence[str] = ('2', '3'), reclaim: bool = False, log=print) -> int:
    """A lane of steps 2 and 3 by claims (E134's claim), step 3 only once step 2 is read and its stop rule passes
    (`step2_stops` False); the reads within BUDGET."""
    raise NotImplementedError('the fit half of E199')


def part_score(log=print) -> dict:
    """The score (no simulation): step 2 (megamat on T against both halves, against the fitted model; `step2_stops`,
    `twin_due`); step 3's classes (E195's `t_fall` and `eight_class` against the fitted model, E192's panel_changes
    and panel_classes, the bands and the APL-effect statistics of the APL16 reads), `lead_kept` at the point; the twin
    against the point; the outcome letter, the first of (z), (a), (b), (c), (d), (e) beside."""
    raise NotImplementedError('the fit half of E199')


def outcome_letters(step0: Mapping, step2: Optional[Mapping], finals: Optional[Mapping], twin: Optional[Mapping],
                    apl_flags: Sequence[str]) -> dict:
    """The entry's outcomes (pure): (z) step 0 stops it; (a) the point falls and holds (beyond the twin's fall by the
    bar); (b) stands in firmly and the lead is kept; (c) stands in firmly and the lead is lost; (d) stands in only
    inside near-ties, or a stage or a panel pays (or step 2's stop rule); (e) a realism flag on an APL16 read,
    beside."""
    raise NotImplementedError('the fit half of E199')


def part_writeup(log=print) -> dict:
    """The write-up's tables (no simulation): step 0, the fit's path, the point on T and on the eight wirings, the
    panels, the holds and the realism bands."""
    raise NotImplementedError('the fit half of E199')


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv for the model-output archive's params.csv: one row per archived read (the fit's calls and the
    point's reads) with its drive, coordinates, holds and parameters."""
    raise NotImplementedError('the fit half of E199')


# ---------------------------------------------------------------------------
# the CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'copy-lock', 'step0', 'identity', 'fit', 'read', 'score', 'writeup', 'variants'))
    ap.add_argument('--drive', default=DRIVE, choices=list(DRIVES), help='--part fit: Sb (step 1) or base (the twin)')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reclaim', action='store_true')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before step 0)', flush=True)
    elif a.part == 'copy-lock':
        print(f'{lock_path()}: sha256 {copy_lock()}', flush=True)
    elif a.part == 'step0':
        part_step0()
    elif a.part == 'identity':
        part_identity()
    elif a.part == 'fit':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_fit(a.lane, a.drive)
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, reclaim=a.reclaim)
    elif a.part == 'score':
        part_score()
    elif a.part == 'writeup':
        part_writeup()
    else:
        print(f'E199 variants.csv: {len(write_variants())} runs', flush=True)


if __name__ == '__main__':
    main()
