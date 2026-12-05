#!/usr/bin/env python3
"""E166, the megamat fits made again read on model flies: the fits against the other flies and on the other wirings
with each ORN fly's own input (experiment_priorities.md, E166; proposed by viki 2026-12-04 22:58, planned by a Fable
subagent, claude-fable-5-2, spawned from viki 2026-12-04 22:34; claimed by hal 2026-12-04 22:59). No fit, no search:
E145's two classed points F and W at fixed factors, both response rates held again, each read wiring with each of
megamat's nine input flies (E147's), against the family's saved model flies (E147's step 1). X is never read.

Definitions (the entry's; fixed in experiments/E166_lock.json before any read):
- a fit's point: E145's classed point, as its reads used it (fit_A1.json 'classed_z': the log factors on the APL->bouton
  scale ('aplpn'), the KC-KC scale ('kckc'), the antennal lobe's additive term ('inhadd', on olfsysm's default) and its
  gain ('inhsc', on E77's `inhsc_for` of the additive term)), applied to each read wiring's held megamat point
  (E136's `start_params`), exactly as E145's reads applied them (`fit_point`);
- a model fly: one read wiring with one input fly (f0 ... f8, E147's `input_fly`, the reproducible deviation), at the
  fit's point, both response rates held again at megamat's operating point as E147's reads were (E147's runner's
  `hold_with_input`: E136's `hold_at` with the input; E134's held targets, the lab input's breadth, the wiring's seed);
  the family's model flies are E147's saved step-1 reads on the same wirings and input flies, not run again;
- a paired change: the fit's model fly minus the family's on the same wiring and input fly, at each megamat stage
  (strength by odor) and for the megamat stage error, against the fit's read half (F: half a, which E136's `Flies`
  calls 'fit' outside a cell; W: half b, E136's 'held'); all the flies beside;
- a fall and its standard error: minus the mean paired change over the model flies; the standard error the larger of
  the one over input flies and the one over wirings (E147's `a1_fall` rule; `paired_fall`);
- the two controls: CONTROL_FALL (0.040, the control fit's fall as the classes use it) and CONTROL_FALL_4 (0.050, the
  four-factor control's), beside every fall;
- the population's fall (beside): the family's population error minus the fit's, each the error of the mean view over
  its model flies (E147's `population_score`), at every stage and for the megamat stage error.

The names of the readings (descriptions; no class of record is made or changed by them; `readings`):
- "the fall stands": against the fit's read half the fall exceeds IMPROVE_SE standard errors and CONTROL_FALL;
- "a near-tie": the fall stands and does not exceed CONTROL_FALL_4, or it stands against the read half and not against
  all the flies;
- "the cost stands" (beside): F's rise at the KC claws (strength) or W's rise of the KC somata's error over all views
  exceeds IMPROVE_SE of its standard errors and the spread as E145 scored it.

Outcomes (`outcomes`): the first of (z), (c), (b), (a) that applies; (d) to (g) beside.

Parts (CLI `--part`):
- lock (part L): experiments/E166_lock.json and results/.../lock.json, byte-identical: the definitions, F's and W's
  points as E145 stored them (with any difference from the entry's values), each read wiring's E145 read, the names of
  the readings, the outcomes, the prediction per fit, the sha256 of every E134, E136, E145 and E147 file read, the
  family's 72 run hashes (from the archive) and OPEN_POINTS; commit it before any identity or read;
- identity (part L): (1) the paths, no simulation: E147's fall of A1 from its saved reads through this experiment's
  score path, and E145's falls of F and W at the averaged input from E145's saved reads and E134's held runs
  (`identity_paths`); (2) the family's 72 saved model flies against the archive's hashes (`identity_family`);
  (3) a zero-deviation input fly at each fit's point on each read wiring against E145's saved megamat read, 0 differing
  counts (`identity_zero`; a simulation, claimed per fit and wiring; `--fits`, `--wirings`); records in
  results/.../identity/;
- read (part R): `--fits F W --wirings T|S|all|<names> --lane <host>[-<n>] [--reverse]`: one read = one fit x one read
  wiring x one input fly, claimed per read (results/.../claims/<tag>/), every stage saved, both response rates held
  again; X is never read. Refused before the committed lock, the committed rulings, and the path and family identities;
  a (fit, wiring) whose zero-deviation identity is missing is run first by the lane (claimed), and its reads wait while
  it is not exact;
- rulings: experiments/E166_rulings.json and results/.../rulings.json (the planner's rulings on OPEN_POINTS, RULINGS in
  this module), byte-identical; refused while RULINGS is None; commit it before any read and before the score;
- score (part S, no simulation): per fit the paired changes at every megamat stage and for the megamat stage error,
  the fall, its standard error and the number of model flies that fall, by input fly and by wiring, the population's
  fall, the costs, the readings and the outcomes, the realism rows; refused without the committed rulings record;
- variants (no simulation): variants.csv for the model-output archive's params.csv (`write_variants`; then
  archive_tools/archive_model_outputs.py and archive_tools/migrate_model_output_params.py).

Outputs: <shared>/results/E166_fits_model_flies/ (lock.json, rulings.json, identity/, reads_<lane>.csv,
provenance_reads_<lane>.json, claims/, score_*.csv, classes.json, tables.md, provenance_score.json, variants.csv);
outputs/E166_fits_model_flies/read/<fit>/<wiring>/<fly>/ and data/model_outputs/E166_fits_model_flies/read/... (each
read in E134's step-3 layout); outputs/E166_fits_model_flies/identity/<fit>/<wiring>/ (the identity's runs, local).

Holds (CLAUDE.md, the entry): no fit, no search, no factor moves; no olfsysm change (the wirings keep 'first' claws,
pinned); no dose of the inhibition among KCs beyond the largest read (X at x7.3 is not read); Pratyush's hemibrain only;
megamat alone read (no APL16, validation2 or mixture input); Remy's processed data without the bouton fly 2022-10-21
fly02 and without her older megamat soma flies (E134's lock); E145's and E147's files are read, never rewritten.

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported):
    ./venv/bin/python -u -m experiments.E166_fits_model_flies --part lock      # then commit experiments/E166_lock.json
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E166_fits_model_flies --part identity --lane <host>[-<n>] [--fits F W] [--wirings ...]
    ... --part read --lane <host>[-<n>] --fits F W [--wirings T|S|all] [--reverse]
    ./venv/bin/python -u -m experiments.E166_fits_model_flies --part score
    ./venv/bin/python -u -m experiments.E166_fits_model_flies --part variants  # then archive_tools/archive_model_outputs.py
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
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E166_fits_model_flies'
SCRIPT = 'experiments/E166_fits_model_flies.py'
LOCK_COPY = H.HERE / 'experiments' / 'E166_lock.json'
LOCK_NAME = 'lock.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E166_rulings.json'
RULINGS_NAME = 'rulings.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 22:34'
ENTRY = ("experiment_priorities.md item E166 (proposed by viki 2026-12-04 22:58, moved by viki under the idle-host rule "
         "2026-12-04 22:58, planned by " + PLANNER + "; claimed by hal 2026-12-04 22:59)")
E134 = 'E134_population_baseline'
E136 = 'E136_stage_population_fit'
E145 = 'E145_stage_fit_replication'
E147 = 'E147_megamat_input_flies'
E136_MEASURE_DIR = 'measure_strength'

S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
WIRING_SETS: Dict[str, Tuple[str, ...]] = {'S': S_WIRINGS, 'T': T_WIRINGS, 'all': WIRINGS}
LOSS_STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
N_INPUT_FLIES = 9
FLY_LABELS: Tuple[str, ...] = tuple(f'f{i}' for i in range(N_INPUT_FLIES))
PANEL = 'megamat'
ARM = 'A1'                  # E145's fits are of A1's form; the hold builds them as E136's A1
NOT_READ: Tuple[str, ...] = ('X',)
PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                               'wKCKC_scale')

# the readings' thresholds (the entry's)
IMPROVE_SE = 2.0                 # a fall stands beyond this many standard errors ...
CONTROL_FALL = 0.040             # ... and beyond the control fit's fall as the classes use it (E147's CONTROL_FALL)
CONTROL_FALL_4 = 0.050           # the four-factor control's fall (beside; the near-tie's bound)
HOLD_TOL = 0.005                 # held: both counts within this share of their targets, no factor at a bound (E147's)
UNHELD_STOP_SHARE = 0.5          # (z): more than this share of a fit's model flies unheld stops that fit
E147_UNHELD_MAX_SHARE = 1.0 / 9.0  # E147's "no class" share, reported beside
IDENTITY_TOL = 1e-9
FLIES_RATE = 0.0915              # megamat's operating point (Remy's four megamat flies; E134's lock)


@dataclass(frozen=True)
class Fit:
    """One of E145's fits read here.

    Attributes:
        name: 'F' or 'W' (E145's cell).
        label: in words.
        read_set: 'T' or 'S', the wirings it was not fitted on.
        read_half: 'a' or 'b', the half of each stage's flies it was not fitted to.
        e136_half: the same half as E136's `Flies` names it outside a cell ('fit' for half a, 'held' for half b).
        cost: (stage, views) of the cost that carried its class in E145: F the KC claws on strength ('strength'),
            W the KC somata on every view (None).
        cost_name: in words.
    """
    name: str
    label: str
    read_set: str
    read_half: str
    e136_half: str
    cost: Tuple[str, Optional[str]]
    cost_name: str

    @property
    def read_wirings(self) -> Tuple[str, ...]:
        return WIRING_SETS[self.read_set]


FITS: Dict[str, Fit] = {f.name: f for f in (
    Fit('F', "the fit against the other flies (E145's cell F: S against half b, read on T against half a)", 'T', 'a',
        'fit', ('kc_claw', 'strength'), "F's rise at the KC claws (strength by odor)"),
    Fit('W', "the fit on the other wirings (E145's cell W: T against half a, read on S against half b)", 'S', 'b',
        'held', ('kc_soma', None), "W's rise of the KC somata's error over all views"),
)}
READ_FITS: Tuple[str, ...] = tuple(FITS)

# the entry's values of the two points (the factors on the family's scales; the additive term absolute) with the
# significant digits the entry gives, to compare with what E145 stored; None where the entry gives none (F's bouton
# scale: the family's, not determined in the fit)
ENTRY_POINTS: Dict[str, Dict[str, Optional[Tuple[float, int]]]] = {
    'F': dict(aplpn=None, kckc=(2.53, 3), inhadd=(1633.0, 4), inhsc=(0.71, 2)),
    'W': dict(aplpn=(0.082, 2), kckc=(2.65, 3), inhadd=(1090.0, 4), inhsc=(2.39, 3)),
}
# the entry's table (to compare with E145's classes.json; the falls at the averaged input)
ENTRY_TABLE: Dict[str, Dict[str, float]] = {
    'A1': dict(family=1.049, point=0.934, fall=0.115),
    'F': dict(family=0.991, point=0.944, fall=0.047),
    'W': dict(family=1.059, point=0.953, fall=0.106),
    'X': dict(family=0.988, point=0.895, fall=0.093),
}
ENTRY_A1_MODEL_FLIES = dict(fall=0.082, se=0.018, falling=33, of=36)
ENTRY_COST_SPREADS: Dict[str, float] = {'F': 0.017, 'W': 0.052}
ENTRY_CHANCES: Dict[str, str] = {'z': 'about 1 in 20', 'c': 'about 1 in 10', 'b': 'about 3 in 5', 'a': 'about 1 in 4'}

OUTCOMES: Dict[str, str] = {
    'z': "an identity fails, or more than half of a fit's model flies are unheld (about 1 in 20): that fit stops there",
    'c': "W's fall does not stand (about 1 in 10): model fly by model fly the fall before the calyx then stands in the "
         "first fit, with or without F; to Tom and Yang at once, with the question of which reading is a stage's",
    'b': "W's stands and F's does not (about 3 in 5): F's fall is then the averaged input's, the second reading under "
         "which the fit against the other flies does not count toward 'the fall repeats', beside the four-factor "
         "control's; to Tom and Yang with the open question on the control; no class as scored changes",
    'a': "both stand (about 1 in 4): in the three fits that can be read, the fall before the calyx does not depend on "
         "which reading of the model is taken; nothing follows by itself",
    'd': "beside: whether F's cost at the claws and W's cost on the somata's other views stand",
    'e': "beside: the population's fall for each fit",
    'f': "beside: the input flies on which a fall is lost, as leads (rule 4); A1's was near zero on f2 and f3",
    'g': "beside: the near-ties",
}

# the places where the entry is silent or this code chose (numbered; for viki's planner before any read)
OPEN_POINTS: Tuple[str, ...] = (
    "1. The points: E145's classed_z (fit_A1.json), not its best_z. For F they differ in the APL->bouton factor only: "
    "the best point's x0.43 was returned to the family's x1 by E145's single-factor returns (not determined), as the "
    "entry says. The stored values agree with the entry's x2.53, 1633, x0.71 (F) and x0.082, x2.65, 1090, x2.39 (W) to "
    "the digits the entry gives (the lock's points.<fit>.entry_check); no difference is carried.",
    "2. The hold's form: E147's runner's `hold_with_input` (E136's `hold_at` line for line, with the input fly's input in "
    "place of the lab's), arm 'A1' at the fit's classed_z, starting from the wiring's held megamat point with the "
    "fit's factors applied (E136's `start_params`; E147's start for A1, and E145's for its reads), held at E134's "
    "held targets (2694 responses with APL on; the wiring's own APL-off count), E136's bracket and tolerance, the lab "
    "input's breadth and the wiring's seed. So a zero-deviation input fly gives E145's read exactly. The family's "
    "model flies (E147 step 1) were held from each wiring's own fit instead (E147's start for the family); the pair "
    "therefore differs in where its two holds started, as A1's pairs in E147 did.",
    "3. The read half: F's half a is E136's Flies('fit') and W's half b E136's Flies('held'), each outside any cell "
    "(E136's FIT_PART 0): the half's curve and noise, all the flies' one-fly units, seed index the wiring's. Checked by "
    "identity 1b (E145's averaged-input falls 0.047 and 0.106 come back through this path from E145's saved reads), an "
    "addition to the entry's three identities.",
    "4. The control falls: the entry's 0.040 and 0.050 as constants (E147's CONTROL_FALL is 0.040), not the stored "
    "0.0403 (E136's and E145's classes.json control_fall) and 0.0500 (E145's control.json fall, 0.05002); the stored "
    "values are in the lock beside. A fall between 0.0400 and 0.0403 would read 'stands' here and not on the stored "
    "value.",
    "5. The cost's spreads: as E145 scored them, the stored values (F: stages.kc_claw spread 0.01669 on strength; W: "
    "guard.kc_soma spread 0.05237 on every view), not the entry's rounded 0.017 and 0.052. The cost's standard error is "
    "the fall's rule (the larger of the one over input flies and the one over wirings) on the paired changes of that "
    "quantity; 'rise' is the mean paired change. The cost is read against the fit's read half; all the flies beside.",
    "6. Unheld model flies: a read is held by E147's `is_held` (both counts within 0.5 % of their targets, no factor at "
    "a bound). An unheld model fly is saved and counted and left out of every value; a pair counts only where both the "
    "fit's and the family's model fly are held (all 72 of the family's are). The standard error then takes per-fly "
    "means over the wirings present and per-wiring means over the flies present. (z) stops a fit with more than half of "
    "its 36 unheld (the entry's); E147's own rule (no class beyond a ninth unheld) is reported beside and stops "
    "nothing.",
    "7. Outcome order: the first of (z), (c), (b), (a). Where (z) stops one fit only, the other fit's reading is given "
    "beside (z) and no letter of (c), (b), (a) is read, since each names both fits or W.",
    "8. 'Against all the flies' (the near-tie's second clause) is the same rule (two standard errors and 0.040) on the "
    "paired changes read against all of each stage's flies (E134's reading).",
    "9. The family's 72 saved model flies 'match the archive's hashes': the lock records, for each of E147's step-1 "
    "family reads, a hash of its archived run (the sha256 of the sorted list of '<file name> <file sha256>' of its "
    "files in the archive folder). Identity 2 checks that the copy the score loads (E147's `load_point`: local first, "
    "else the archive) has the same file hashes as the archive, file by file, and that its run.json input_sha256 is "
    "the archive's params.csv's and E147's reads row's; the score checks the lock's hashes again.",
    "10. Identity 1a reads E147's A1 and family model flies on T against half b ('held') and all the flies through this "
    "module's score path (`model_fly_values`, `paired_fall`) and must return E147's score_a1.json fall, standard error, "
    "model flies falling and per-fly and per-wiring means, at every stage and for the megamat stage error, within "
    "1e-9.",
    "11. Identity 3 (a zero-deviation input fly at each fit's point reproduces E145's saved read with 0 differing "
    "counts) is run on all four read wirings of each fit (8 simulations), each the gate of that (fit, wiring)'s nine "
    "reads; 'exact' is 0 differing entries of the responses and spike counts (both conditions) and of every stage "
    "matrix both runs saved. E145's reads ran on disco (F) and viki (W); the identities on hal test the reproduction "
    "across hosts.",
    "12. The reads wait on the committed rulings record as well as the lock (the entry: the planner rules before any "
    "read); the score waits on it too.",
    "13. Per model fly beside (the entry's design item 3): F's change at the KC claws (strength) and W's change of the "
    "KC somata's error over all views, with the fall's table (per fly, per wiring); every stage's paired change on "
    "strength and on every view for both fits; no class from any of them.",
    "14. The population's fall (beside): against the read half and all the flies, the family's population on the same "
    "read wirings and input flies (36 model flies), each stage's population error on strength and the megamat stage "
    "error the root mean square of the four; no standard error.",
    "15. The prediction per fit (the lock's 'prediction'): each fit's fall at the averaged input times A1's ratio of "
    "its two readings (E147's 0.0821 over E145's A1 0.1150, from the stored values), with A1's model-fly standard error "
    "(0.0182) as the expected one, read by the names above. It gives F 'does not stand' and W 'stands' (outcome (b)), "
    "the planner's most likely outcome; the entry's chances beside.",
    "16. Realism on megamat: per model fly the response rates with APL on and off beside the flies' 0.0915, the held "
    "threshold and APL->KC scale against the fit's own at the averaged input on the same wiring (E145's read: "
    "thr_vs_own, apl_vs_own), the hold's factors against its start, the largest spike counts and any factor at a "
    "bound. No APL16 run, so no band is read again.",
    "17. Lanes and order: a forward lane takes F on T, then W on S, wiring by wiring in E136's order, the nine input "
    "flies in order within a wiring; `--reverse` the other end. A lane runs a (fit, wiring)'s missing zero-deviation "
    "identity itself before its reads (claimed), as E164's lanes do; a wiring whose identity is claimed elsewhere or "
    "not exact is skipped by that lane.",
    "18. Which saved reads are reused, and how: E147's 72 step-1 family reads (all eight wirings, all held) are the "
    "family's model flies, F's paired with the 36 on T and W's with the 36 on S; E145's eight megamat reads of F and W "
    "are identity 3's references and each read's 'own' parameters (thr_vs_own, apl_vs_own); E147's A1 reads enter "
    "identity 1a only and E134's held megamat runs identity 1b only; no free reading, step-6a or APL16 read of E147 is "
    "used. Each read is saved with every stage locally and in the model-output archive "
    "(data/model_outputs/E166_fits_model_flies/read/<fit>/<wiring>/<fly>/, E147's layout), identity 3's runs locally "
    "only; the reads' rows carry the lock's sha256, and the score reads only rows made under the committed lock.",
)

PREDICTION_RULE = (
    "each fit's fall model fly by model fly = its fall at the averaged input (E145's classes.json megamat change, "
    "negated) times A1's ratio of its two readings (E147's score_a1.json held fall over E145's A1 fall at the averaged "
    "input), its standard error A1's model-fly one; read by 'the fall stands' (above IMPROVE_SE standard errors and "
    "CONTROL_FALL) and 'a near-tie' (not above CONTROL_FALL_4); the outcome the first of (z), (c), (b), (a)")


# ---------------------------------------------------------------------------
# folders, small helpers

# folders in place of the defaults (tests): 'results', 'local', 'archive'
DIRS: Dict[str, Path] = {}


def results_dir() -> Path:
    """<shared>/results/E166_fits_model_flies/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E166_fits_model_flies/[<part>/] (created)."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E166_fits_model_flies/ (not created)."""
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def lock_path() -> Path:
    """The lock's shared copy, results/E166_fits_model_flies/lock.json; the committed copy is LOCK_COPY."""
    return results_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _json_default(x):
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, Path):
        return str(x)
    return str(x)


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=_json_default) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def sha256_file(path: Path) -> str:
    """The sha256 of a file's bytes."""
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def resolve(path: str) -> Path:
    """A path the lock records: '<shared>/...' under the shared directory, '<repo>/...' under this repository."""
    if path.startswith('<shared>/'):
        return H.shared_dir() / path[len('<shared>/'):]
    if path.startswith('<repo>/'):
        return H.HERE / path[len('<repo>/'):]
    return Path(path)


def file_record(path: Path) -> dict:
    """{'path' ('<shared>/...' or '<repo>/...' where it is under either), 'bytes', 'sha256'} of a file."""
    p = Path(path).resolve()
    rel = str(p)
    for root, tag in ((H.shared_dir().resolve(), '<shared>'), (H.HERE.resolve(), '<repo>')):
        try:
            rel = f'{tag}/{p.relative_to(root)}'
            break
        except ValueError:
            continue
    return dict(path=rel, bytes=p.stat().st_size, sha256=sha256_file(p))


def check_files(lock: Mapping) -> None:
    """Every file of the lock's 'files' has its recorded sha256; ValueError otherwise."""
    for name, e in lock['files'].items():
        got = sha256_file(resolve(e['path']))
        if got != e['sha256']:
            raise ValueError(f"{name} ({e['path']}): sha256 {got[:12]} differs from the lock's {e['sha256'][:12]}")


def commits() -> Dict[str, object]:
    """The checkouts' commits and dirty flags (`H.code_commits()`, scalars only)."""
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def e147():
    """E147's module (the input flies, the reading engine, the folders and rows of its reads)."""
    from experiments import E147_megamat_input_flies as M
    return M


def e147_runner():
    """E147's runner (`hold_with_input`, `claim`, `lane_name`, `frame_diff`, E136 on its measure)."""
    from experiments import E147_reads as E
    return E


def get_fit(name: str) -> Fit:
    if name in NOT_READ:
        raise ValueError(f'{name} is not read (its point is beyond the largest dose that may be read)')
    if name not in FITS:
        raise ValueError(f'fit {name!r} not in {READ_FITS}')
    return FITS[name]


# ---------------------------------------------------------------------------
# points, tags, folders

def point_tag(fit: str, fly: str, wiring: str) -> str:
    """'<fit>_megamat_<fly>_<wiring>', e.g. 'F_megamat_f3_P4' (ValueError for a part outside the read: X, an unknown
    fly, a wiring the fit was fitted on)."""
    f = get_fit(fit)
    if fly not in FLY_LABELS or wiring not in f.read_wirings:
        raise ValueError(f'{fit=} {fly=} {wiring=}')
    return f'{fit}_{PANEL}_{fly}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str]:
    """(fit, fly, wiring) of a tag (`point_tag`'s inverse)."""
    m = re.fullmatch(r'([A-Z])_megamat_(f\d)_([A-Za-z0-9]+)', str(tag))
    if not m:
        raise ValueError(tag)
    point_tag(*m.groups())
    return m.group(1), m.group(2), m.group(3)


def wiring_list(wirings: Optional[Sequence[str]]) -> Optional[Tuple[str, ...]]:
    """`--wirings` as wiring names: 'S', 'T' or 'all' expanded, names kept; None for None."""
    if wirings is None:
        return None
    out: List[str] = []
    for w in wirings:
        for x in (WIRING_SETS[w] if w in WIRING_SETS else (w,)):
            if x not in WIRINGS:
                raise ValueError(f'{x!r} is not a wiring')
            if x not in out:
                out.append(x)
    return tuple(out)


def planned_points(fits: Sequence[str] = READ_FITS, wirings: Optional[Sequence[str]] = None,
                   reverse: bool = False) -> List[Tuple[str, str, str]]:
    """The reads (fit, fly, wiring) in a forward lane's order: F on T, then W on S, wiring by wiring (E136's order),
    fly by fly; `wirings` (names, or 'S', 'T', 'all') keeps those wirings only; `reverse` from the other end."""
    ws = wiring_list(wirings)
    pts = [(f, fl, w) for f in READ_FITS if f in fits for w in get_fit(f).read_wirings
           if ws is None or w in ws for fl in FLY_LABELS]
    return pts[::-1] if reverse else pts


def run_dirs(fit: str, wiring: str, fly: str, create: bool = True) -> List[Path]:
    """Where a read's run is saved: outputs/.../read/<fit>/<wiring>/<fly>/ (created unless not `create`) and the
    archive's read/<fit>/<wiring>/<fly>/."""
    sub = f'read/{fit}/{wiring}/{fly}'
    root = Path(DIRS['local']) if 'local' in DIRS else H.HERE / 'outputs' / EXPERIMENT
    return [local_dir(sub) if create else root / sub, archive_dir() / 'read' / fit / wiring / fly]


def identity_root() -> Path:
    """results/E166_fits_model_flies/identity/ (created): the identity's claims, rows, provenance and records."""
    d = results_dir() / 'identity'
    d.mkdir(parents=True, exist_ok=True)
    return d


def identity_tag(fit: str, wiring: str) -> str:
    """'identity_<fit>_megamat_<wiring>'."""
    get_fit(fit)
    return f'identity_{fit}_{PANEL}_{wiring}'


def identity_dirs(fit: str, wiring: str) -> List[Path]:
    """Where an identity read's run is saved (locally only): outputs/.../identity/<fit>/<wiring>/."""
    return [local_dir(f'identity/{fit}/{wiring}')]


def _table(root: Path) -> pd.DataFrame:
    fs = [pd.read_csv(f) for f in sorted(Path(root).glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def reads_table() -> pd.DataFrame:
    """Every lane's results/.../reads_<lane>.csv, the last row per tag."""
    return _table(results_dir())


# ---------------------------------------------------------------------------
# E145's points and reads, E147's model flies

def e145_dir(cell: Optional[str] = None) -> Path:
    """<shared>/results/E145_stage_fit_replication/[<cell>/]."""
    d = H.results_dir(E145)
    return d / cell if cell else d


def e145_read_dirs(cell: str) -> List[Path]:
    """E145's read folders of a cell: outputs/E145_stage_fit_replication/<cell>/read/, then the archive's."""
    return [H.HERE / 'outputs' / E145 / cell / 'read',
            H.shared_dir() / 'data' / 'model_outputs' / E145 / cell / 'read']


def e145_tag(fit: str, wiring: str) -> str:
    """E145's tag of a fit's megamat read on a wiring ('<cell>_A1_megamat_<wiring>')."""
    return f'{fit}_A1_{PANEL}_{wiring}'


def e145_read(fit: str, wiring: str):
    """E145's saved megamat read of a fit on a wiring (`kcq.stage_readings.SavedRun`; FileNotFoundError if absent)."""
    from kcq import stage_readings as R
    return R.load_step3_run(e145_tag(fit, wiring), dirs=e145_read_dirs(fit))


def e145_reads_rows(fit: str) -> pd.DataFrame:
    """E145's megamat read rows of a cell (its reads_*.csv, the last row per tag), indexed by wiring."""
    t = _table(e145_dir(fit))
    t = t[t.tag.astype(str).isin([e145_tag(fit, w) for w in WIRINGS])]
    return t.set_index('wiring')


def e145_fit_record(fit: str) -> dict:
    """E145's fit record of a cell (fit_A1.json)."""
    return json.loads((e145_dir(fit) / 'fit_A1.json').read_text())


def fit_z(fit: str) -> Dict[str, float]:
    """A fit's classed point as E145 stored it (fit_A1.json 'classed_z', which its reads used)."""
    rec = e145_fit_record(get_fit(fit).name)
    if 'classed_z' not in rec:
        raise RuntimeError(f"E145's cell {fit} has no classed point")
    return {k: float(v) for k, v in rec['classed_z'].items()}


def _sig_round(x: float, digits: int) -> float:
    if x == 0 or not np.isfinite(x):
        return x
    return float(round(x, -int(np.floor(np.log10(abs(x)))) + digits - 1))


def fit_point(fit: str) -> dict:
    """A fit's point as E145 stored it: its classed_z; the factors (exp of each coordinate; 'inhadd' as the absolute
    pn_inhadd and 'inhsc' as the factor on E77's `inhsc_for` of it); E136's `pn_norm_kws` of it (pn_inhadd and
    pn_inhsc, which E145's reads carry); the entry's values and whether each agrees with the stored one to the digits
    the entry gives ('entry_check'); per read wiring E145's read row (the held absolute parameters and the hold's
    factors)."""
    from experiments import E136_stage_population_fit as F136
    z = fit_z(fit)
    pn = F136.pn_norm_kws(z)
    fac = dict(aplpn=float(np.exp(z['aplpn'])), kckc=float(np.exp(z['kckc'])), inhadd=float(pn['pn_inhadd']),
               inhsc=float(np.exp(z['inhsc'])))
    check, diffs = {}, []
    for k, v in ENTRY_POINTS[fit].items():
        if v is None:
            check[k] = dict(entry=None, stored=fac[k], agrees=bool(z[k] == 0.0),
                            note="the entry gives the family's scale (x1, not determined in the fit)")
        else:
            v, d = v
            ok = _sig_round(fac[k], d) == _sig_round(v, d)
            check[k] = dict(entry=v, stored=fac[k], digits=d, agrees=bool(ok))
        if not check[k]['agrees']:
            diffs.append(k)
    rec = e145_fit_record(fit)
    rows = e145_reads_rows(fit)
    reads = {}
    for w in get_fit(fit).read_wirings:
        if w not in rows.index:
            reads[w] = None
            continue
        r = rows.loc[w]
        reads[w] = dict(tag=str(r['tag']), host=str(r.get('host')), half=str(r.get('half')),
                        **{k: float(r[k]) for k in PARAM_KEYS if k in r},
                        **{f'off_{k}': float(r[f'off_{k}']) for k in PARAM_KEYS if f'off_{k}' in r},
                        **{k: float(r[k]) for k in ('pn_inhadd', 'pn_inhsc', 'thr_factor', 'apl_factor', 'rate_on',
                                                    'rate_off', 'max_count_on', 'max_count_off') if k in r},
                        target_on=int(r['target_on']), target_off=int(r['target_off']),
                        at_bound_thr=bool(r['at_bound_thr']), at_bound_apl=bool(r['at_bound_apl']),
                        input_sha256=str(r.get('input_sha256')))
    return dict(cell=fit, classed_z=z, best_z={k: float(v) for k, v in rec['best_z'].items()}, factors=fac,
                pn_kws={k: float(v) for k, v in pn.items()},
                pn_kws_stored={k: float(v) for k, v in (rec.get('pn_kws') or {}).items()},
                classed_loss=rec.get('classed_loss'), at_bound_classed=rec.get('at_bound_classed'),
                entry_check=check, differs_from_entry=diffs, e145_reads=reads)


# ---------------------------------------------------------------------------
# the lock

def e147_family_tags(wirings: Sequence[str] = WIRINGS) -> List[str]:
    """E147's step-1 family model flies' tags on `wirings` ('family_megamat_<fly>_<wiring>')."""
    return [f'family_{PANEL}_{f}_{w}' for w in wirings for f in FLY_LABELS]


def e147_dirs(tag: str) -> List[Path]:
    """The folders of one of E147's megamat reads (step 1 for the family, step 2 for A1), as E147's `run_dirs` gives
    them (local first, then the archive) but without creating the local one."""
    M = e147()
    setting, panel, fly, wiring = M.parse_tag(tag)
    sub = Path(M.step_folder(M.step_of(setting, panel))) / setting / wiring / fly
    return [H.HERE / 'outputs' / E147 / sub, H.shared_dir() / 'data' / 'model_outputs' / E147 / sub]


def e147_archive_run_dir(tag: str) -> Path:
    """The archive folder of one of E147's megamat reads."""
    return e147_dirs(tag)[1]


def load_e147(tag: str):
    """One of E147's saved megamat reads (locally, else the archive, as E147's `load_point`)."""
    from kcq import stage_readings as R
    return R.load_step3_run(tag, dirs=e147_dirs(tag))


def run_files(d: Path, tag: str) -> Dict[str, str]:
    """{file name: sha256} of a run's files in a folder (every file named '<tag>_*'; a tag that is the prefix of
    another's is told apart by the run's own file set, E134's layout)."""
    d = Path(d)
    if not d.exists():
        return {}
    names = sorted(p.name for p in d.iterdir() if p.is_file() and p.name.startswith(f'{tag}_')
                   and not p.name.startswith('.'))
    return {n: sha256_file(d / n) for n in names}


def run_hash(files: Mapping[str, str]) -> str:
    """The hash of a run's files: the sha256 of the sorted lines '<file name> <file sha256>'."""
    txt = ''.join(f'{n} {files[n]}\n' for n in sorted(files))
    return hashlib.sha256(txt.encode()).hexdigest()


def lock_files() -> Dict[str, Path]:
    """The files the lock records by sha256 (name -> path)."""
    r = H.shared_dir() / 'results'
    files = {
        'e134_lock': H.HERE / 'experiments' / 'E134_lock.json',
        'e145_lock': H.HERE / 'experiments' / 'E145_lock.json',
        'e147_lock': H.HERE / 'experiments' / 'E147_lock.json',
        'e136_classes': r / E136 / E136_MEASURE_DIR / 'classes.json',
        'e145_classes': r / E145 / 'classes.json',
        'e145_control': r / E145 / 'control.json',
        'e147_score_a1': r / E147 / 'score_a1.json',
        'e147_classes': r / E147 / 'classes.json',
        'e147_archive_params': H.shared_dir() / 'data' / 'model_outputs' / E147 / 'params.csv',
        'olfdb_dataset_1': e147().olfdb_copy(),
    }
    for f in READ_FITS:
        files[f'e145_{f}_fit'] = r / E145 / f / 'fit_A1.json'
        for p in sorted((r / E145 / f).glob('reads_*.csv')):
            files[f'e145_{f}_{p.stem}'] = p
    for p in sorted((r / E147).glob('reads_*.csv')):
        files[f'e147_{p.stem}'] = p
    return files


def stored_numbers() -> dict:
    """The stored values the readings and the prediction use (E145's classes.json and control.json, E147's
    score_a1.json), beside the entry's."""
    c145 = json.loads((e145_dir() / 'classes.json').read_text())
    ctrl = json.loads((e145_dir() / 'control.json').read_text())
    a1 = json.loads((H.results_dir(E147) / 'score_a1.json').read_text())['held']['stage']
    cells = {}
    for c in ('A1', 'F', 'W', 'X'):
        m = c145['cells'][c]['cls']['megamat']
        cells[c] = dict(family=float(m['ref']), point=float(m['arm']), change=float(m['change']),
                        fall=-float(m['change']), se=m['se'], spread=m['spread'],
                        changes=m['changes'], cls=c145['cells'][c]['cls'].get('cls'),
                        read_wirings=c145['cells'][c]['read_wirings'], read_half=c145['cells'][c]['read_half'],
                        entry=ENTRY_TABLE[c])
    costs = {'F': c145['cells']['F']['cls']['stages']['kc_claw'], 'W': c145['cells']['W']['cls']['guard']['kc_soma']}
    return dict(
        cells=cells, control_fall_stored=float(c145['control_fall']), control_fall_4_stored=float(ctrl['fall']),
        control_fall=CONTROL_FALL, control_fall_4=CONTROL_FALL_4,
        cost=dict(F=dict(stage='kc_claw', views='strength', spread=float(costs['F']['spread']),
                         change_averaged_input=float(costs['F']['change']), entry_spread=ENTRY_COST_SPREADS['F']),
                  W=dict(stage='kc_soma', views='all', spread=float(costs['W']['spread']),
                         change_averaged_input=float(costs['W']['change']), entry_spread=ENTRY_COST_SPREADS['W'])),
        a1_model_flies=dict(fall=float(a1['fall']), se=float(a1['se']), falling=int(a1['n_model_flies_falling']),
                            n=int(a1['n']), entry=ENTRY_A1_MODEL_FLIES))


def prediction(nums: Mapping) -> dict:
    """The prediction per fit (PREDICTION_RULE), from the stored values only."""
    a1 = nums['a1_model_flies']
    ratio = a1['fall'] / nums['cells']['A1']['fall']
    out = dict(rule=PREDICTION_RULE, a1_ratio=ratio, se=a1['se'], fits={})
    for f in READ_FITS:
        fall = nums['cells'][f]['fall'] * ratio
        r = readings(dict(fall=fall, se=a1['se'], n=36), dict(fall=fall, se=a1['se'], n=36))
        out['fits'][f] = dict(fall_averaged_input=nums['cells'][f]['fall'], fall=fall, se=a1['se'], **r)
    out['outcome'] = outcomes({f: dict(stopped=False, **out['fits'][f]) for f in READ_FITS})['letter']
    out['chances'] = ENTRY_CHANCES
    return out


def lock_contents() -> dict:
    """The lock's contents (`write_lock`)."""
    M = e147()
    nums = stored_numbers()
    fam = {}
    for t in e147_family_tags():
        files = run_files(e147_archive_run_dir(t), t)
        if not files:
            raise RuntimeError(f"E147's {t} is not in the archive")
        fam[t] = run_hash(files)
    e147_lock = json.loads((H.HERE / 'experiments' / 'E147_lock.json').read_text())
    return dict(
        experiment=EXPERIMENT, planner=PLANNER, entry=ENTRY, script=SCRIPT, host=_host(), time=_now(),
        commits=commits(), files={k: file_record(v) for k, v in lock_files().items()},
        fits={f: dict(asdict(FITS[f]), read_wirings=list(FITS[f].read_wirings)) for f in READ_FITS},
        not_read=dict(fits=list(NOT_READ), why="X's point stands at x7.3 of the family's scale of the inhibition among "
                      "KCs, beyond the largest dose that may be read (x5.83)"),
        points={f: fit_point(f) for f in READ_FITS},
        wirings=dict(S=list(S_WIRINGS), T=list(T_WIRINGS), seed_index="E136's seed_index (the wiring's position in "
                     "WIRINGS), the same for every input fly on a wiring", claws="'first', pinned"),
        input_flies=dict(labels=list(FLY_LABELS), keys=M.orn_flies()['keys'], deviation=M.DEVIATION,
                         source="E147's `input_fly(fly, 'megamat')` (E147's lock, sha256 in files.e147_lock)",
                         e147_r_g=e147_lock['input_flies']['r_g']),
        definitions=dict(
            point="E145's classed_z (fit_A1.json), applied as E136's log factors to each read wiring's held megamat "
                  "point (E136's start_params); the antennal lobe's normalization by E136's pn_norm_kws",
            model_fly="one read wiring with one input fly at the fit's point, both response rates held again at "
                      "megamat's operating point by E147's runner's hold_with_input (arm 'A1', p0 None), built and run "
                      "with every stage saved; the family's model flies E147's step-1 reads",
            paired_change="the fit's model fly minus the family's on the same wiring and input fly, per megamat stage "
                          "(strength by odor) and for the megamat stage error (root mean square of the four), against "
                          "the fit's read half (E136 Flies(e136_half) outside a cell), all the flies beside",
            fall="minus the mean paired change over the held pairs; standard error the larger of the SD (ddof 1) of "
                 "the per-input-fly means over sqrt(their number) and the SD of the per-wiring means over sqrt(theirs)",
            population_fall="the family's population error minus the fit's, each the error of the mean view over its "
                            "model flies (E147's population_score), per stage and for the megamat stage error",
            controls=dict(control_fall=CONTROL_FALL, control_fall_4=CONTROL_FALL_4),
            held="E147's is_held: both counts within HOLD_TOL (0.5 %) of their targets, no factor at a bound",
            unheld_stop_share=UNHELD_STOP_SHARE, e147_unheld_max_share=E147_UNHELD_MAX_SHARE),
        readings=dict(
            stands=f"against the fit's read half the fall exceeds {IMPROVE_SE:g} standard errors and {CONTROL_FALL}",
            near_tie=f"the fall stands and does not exceed {CONTROL_FALL_4}, or it stands against the read half and "
                     "not against all the flies",
            cost_stands=f"the cost's mean rise exceeds {IMPROVE_SE:g} of its standard errors and the spread as E145 "
                        "scored it (stored)",
            improve_se=IMPROVE_SE),
        outcomes=OUTCOMES, chances=ENTRY_CHANCES, stored=nums, prediction=prediction(nums),
        identities=dict(
            paths="1a: E147's A1 fall (score_a1.json, held and all) from its saved reads through model_fly_values and "
                  "paired_fall within IDENTITY_TOL; 1b: E145's falls of F and W at the averaged input (classes.json "
                  "megamat change, arm, ref, per-wiring changes) from E145's saved reads and E134's held runs, against "
                  "the read half, within IDENTITY_TOL",
            family="the copy of each of the 72 family model flies the score loads has the archive's file hashes, its "
                   "run hash is the lock's, its input_sha256 the archive's params.csv's and E147's row's",
            zero="a zero-deviation input fly at each fit's point on each read wiring: 0 differing entries against "
                 "E145's saved megamat read (responses, spike counts and every stage both saved, both conditions)",
            tol=IDENTITY_TOL),
        family_run_hashes=fam,
        open_points=list(OPEN_POINTS),
        realism=("reported, not optimized: per model fly the response rates with APL on and off beside the flies' "
                 f"{FLIES_RATE}, the held threshold and APL->KC scale against the fit's own at the averaged input "
                 "(E145's read), the largest spike counts and any factor at a bound; named hard to defend: W's bouton "
                 "scale at x0.082, both fits' KC-KC scale at x2.5 to x2.7, APL's share at the PN boutons"),
        must_not=("no fit, no search, no factor moves; X is not read; no measure, gate, yardstick, reading, spread, "
                  "control or class of record changes; no point is chosen or made a base; E145's and E147's locks, "
                  "tables and scripts are not rewritten; no olfsysm change"),
    )


def write_lock() -> dict:
    """The lock (`lock_contents`), written to experiments/E166_lock.json and results/.../lock.json with the same
    bytes; commit the first before any identity or read. PermissionError if any read, claim or identity exists."""
    started = [p for p in (results_dir() / 'claims', identity_root() / 'claims') if p.exists() and any(p.iterdir())]
    if started or len(reads_table()):
        raise PermissionError(f'reads or identities have begun ({started}): the lock comes before any')
    rec = lock_contents()
    txt = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(txt)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, lock_path())
    print(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {sha256_file(LOCK_COPY)}); commit '
          f'{LOCK_COPY.relative_to(H.HERE)} before any identity or read', flush=True)
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock: experiments/E166_lock.json committed with no uncommitted change (unless not `check_git`)
    and the same bytes as results/.../lock.json; PermissionError otherwise. Its sha256 (of the file) in 'sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    if not lock_path().exists() or lock_path().read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{lock_path()} differs from {LOCK_COPY.name}')
    lock = json.loads(LOCK_COPY.read_text())
    lock['sha256'] = sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# the rulings' record

# the planner's rulings on OPEN_POINTS, verbatim (notes/E166_rulings_edits.md, edit 1: the ruling of a Fable subagent,
# claude-fable-5-2, spawned from viki 2026-12-05 00:18); never changed afterwards (`require_rulings` compares it)
RULINGS: Optional[Dict[str, object]] = {
    'source': ("notes/E166_rulings.md, 'Before any read: the lock's open points' (planned by a Fable subagent, "
               'claude-fable-5-2, spawned from viki 2026-12-05 00:18; before any read), and its edits 1 to 10, '
               "applied by hal's Opus code subagent"),
    'lock': ('the lock stands byte for byte (sha256 6091328a5974...), the committed prediction and identities 1a, 1b '
             'and 2 with it; where a ruling adds to a line of the lock, the ruling is of record'),
    'points': {
        '1': ("accepted: E145's classed_z, the entry's own words ('E145's classed point, as its reads used it'), as "
              "E145's reads and classes and E147's A1; F's best point (APL->bouton x0.43) is not read"),
        '2': ("accepted: the entry's comparison as written and E147's for A1; both sides end at the same two "
              "response counts on the same input and differ in where the hold started; beside every pair both sides' "
              "counts against their targets, whether each is exact and each hold's factors against its start; the "
              "family is not run again from the fit's start"),
        '3': ("accepted, identity 1b with it; F's fall is against half a, A1's and W's against half b: said wherever "
              'the three stand side by side'),
        '4': ("accepted: the entry's 0.040 and 0.050 (E147's rule for A1, unchanged); the readings under the stored "
              '0.04029 and 0.05002 beside, one that differs named with the near-ties'),
        '5': ("accepted: the stored spreads ('as E145 scored it'); a rise between a stored spread and the entry's "
              'rounded value named'),
        '6': ("accepted: (z) at more than 18 of 36 (the entry's), a lane stopping a fit's reads at 19 unheld; E147's "
              "ninth is its rule for a population's class: beyond 4 of 36 unheld the population's fall is tabled "
              'without a reading, the letter is provisional and a planner is asked; with any unheld, the fall over '
              "the input flies held on all four read wirings beside and the family's population over the fit's held "
              'pairs'),
        '7': ("accepted: the letter is (z), the other fit's reading beside, no letter of (c), (b), (a); added: where "
              "(z) stops F alone and W's fall does not stand, what (c) asks is done all the same ((c) reads 'with or "
              "without F'); a fit stopped by its holds goes to a planner"),
        '8': ('accepted as locked; all the flies hold the half the fit was fitted to (F: half b; W: half a), said '
              'beside'),
        '9': 'accepted as locked',
        '10': 'accepted as locked',
        '11': ("accepted: all eight on hal, which made neither reference (F's four tie hal to disco, W's four to "
               "viki); lanes on hal, viki and disco only, viki's and disco's once all eight are exact; one not exact "
               'on hal is posted with its counts and largest differences and that fit is not read, then it is run on '
               "the host that made E145's read (F: disco; W: viki): exact there, the difference is the hosts' and "
               'not (z), and that fit is read only on hosts whose own identity is exact on the wiring; not exact '
               "there, (z) for that fit; the other fit's lanes go on"),
        '12': "accepted as locked; the rulings' sha256 also in each lane's reads provenance",
        '13': 'accepted as locked',
        '14': 'accepted as locked: no name and no standard error',
        '15': ("accepted as committed: scored on each fit's 'stands' and on the letter, the falls beside; its "
               "all-flies fields repeat the read half's and predict nothing"),
        '16': 'accepted as locked',
        '17': ("accepted: hal's lanes forward; viki's, and disco's if free, with --reverse, after all eight "
               "identities are exact and the rulings' record is committed"),
        '18': ("accepted; added: each read's saved input against its family twin's saved input, by hash and "
               "otherwise value by value within 1e-9 Hz (E147's input check); a pair that fails is not scored, is "
               'posted and is read again'),
    },
    'beside': {
        'f_rule': ('(f) lists the input flies whose mean fall over the four read wirings, against the read half, is '
                   "not above 0.040, those at or below zero marked; A1's list by the same rule beside (f2 and f3); "
                   'leads (rule 4)'),
        'letter_once': ('no letter while a fit that is not stopped lacks any of its 36 reads; a score on fewer '
                        'checks the path and is not posted; a code error found after the letter is named in chat.md '
                        'before any re-score, and the first tables are kept under a dated name'),
        'failed_read': 'a read that fails is posted; if it fails again on a second host a planner is asked',
        'not_presumed': ("which reading is a stage's and which control a class is held to stay Tom's and Yang's; no "
                         'measure, gate, class of record, control or yardstick changes'),
    },
    'edits': [
        'edit 1', 'edit 2', 'edit 3', 'edit 4', 'edit 5', 'edit 6', 'edit 7', 'edit 8', 'edit 9',
        'edit 10 (only if an identity 3 is not exact on hal)',
    ],
}


def rulings_contents() -> dict:
    """The rulings' record: RULINGS and the lock's sha256."""
    if RULINGS is None:
        raise PermissionError("no rulings yet (RULINGS is None): the planner rules on the lock's open points first")
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, rulings=RULINGS, lock_sha256=sha256_file(LOCK_COPY), host=_host(), time=_now(),
        commits=commits()), default=_json_default))


def write_rulings() -> dict:
    """The rulings' record (`rulings_contents`), written to experiments/E166_rulings.json and results/.../rulings.json
    with the same bytes (never the lock); commit the first before any read and before the score."""
    rec = rulings_contents()
    txt = json.dumps(rec, indent=1, default=_json_default) + '\n'
    RULINGS_COPY.write_text(txt)
    tmp = (results_dir() / RULINGS_NAME).with_name(f'.{RULINGS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, results_dir() / RULINGS_NAME)
    return rec


def require_rulings(check_git: bool = True) -> dict:
    """The committed rulings' record: experiments/E166_rulings.json committed with no uncommitted change (unless not
    `check_git`), the same bytes as results/.../rulings.json, its rulings the code's RULINGS and its lock the committed
    one; PermissionError otherwise (ValueError for other rulings). Its sha256 in 'sha256'. The reads and the score
    refuse without it."""
    from kcq import stage_readings as R
    if not RULINGS_COPY.exists():
        raise PermissionError(f'{RULINGS_COPY.name}: no rulings record yet (the planner rules on the open points, '
                              'then --part rulings and commit it)')
    if check_git and not R._committed(RULINGS_COPY):
        raise PermissionError(f'{RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from {RULINGS_COPY.name}')
    rec = json.loads(RULINGS_COPY.read_text())
    if RULINGS is None or rec.get('rulings') != json.loads(json.dumps(RULINGS, default=_json_default)):
        raise ValueError("the code's RULINGS differ from the committed record")
    if rec.get('lock_sha256') != require_lock(check_git)['sha256']:
        raise PermissionError('the rulings are of another lock')
    rec['sha256'] = sha256_file(RULINGS_COPY)
    return rec


# ---------------------------------------------------------------------------
# the falls and the readings (no simulation)

def paired_fall(changes: pd.DataFrame, control: float = CONTROL_FALL) -> dict:
    """A fall model fly by model fly from paired changes (index (wiring, fly), column 'change'; E147's `paired`):
    E147's `a1_fall` with the control's fall `control`: the mean change, the standard error (the larger of the SD
    (ddof 1) of the per-input-fly means over the square root of their number and the SD of the per-wiring means over
    the square root of theirs), the fall (minus the mean), its multiples of the standard error, the number of model
    flies that fall, the means per fly and per wiring, and whether it stands (beyond IMPROVE_SE standard errors and
    beyond `control`)."""
    if changes is None or len(changes) == 0:
        return dict(n=0, stands=None)
    ch = changes['change'].astype(float)
    by_f = ch.groupby(level=1).mean()
    by_w = ch.groupby(level=0).mean()
    se_f = float(by_f.std(ddof=1) / np.sqrt(len(by_f))) if len(by_f) > 1 else np.nan
    se_w = float(by_w.std(ddof=1) / np.sqrt(len(by_w))) if len(by_w) > 1 else np.nan
    se = float(np.nanmax([se_f, se_w])) if np.isfinite([se_f, se_w]).any() else np.nan
    mean = float(ch.mean())
    fall = -mean
    return dict(n=int(len(ch)), n_wirings=int(len(by_w)), n_flies=int(len(by_f)), mean_change=mean, fall=fall, se=se,
                se_over_input_flies=se_f, se_over_wirings=se_w, se_multiples=fall / se if se > 0 else np.nan,
                control_fall=float(control), n_model_flies_falling=int((ch < 0).sum()),
                per_fly={str(k): float(v) for k, v in by_f.items()},
                per_wiring={str(k): float(v) for k, v in by_w.items()},
                stands=bool(np.isfinite(se) and fall > IMPROVE_SE * se and fall > control))


def stands(fall: Optional[float], se: Optional[float], control: float = CONTROL_FALL) -> Optional[bool]:
    """'The fall stands': above IMPROVE_SE standard errors and above `control`; None where either is missing."""
    if fall is None or se is None or not (np.isfinite(fall) and np.isfinite(se)):
        return None
    return bool(fall > IMPROVE_SE * se and fall > control)


def readings(read_half: Mapping, all_flies: Optional[Mapping] = None) -> dict:
    """The names of the readings of one fit's fall (dicts with 'fall' and 'se' against the read half and all the
    flies): 'stands' (the read half), 'stands_all_flies', 'near_tie' (stands and not above CONTROL_FALL_4, or stands
    against the read half and not against all the flies; None where it does not stand), and the reasons."""
    s = stands(read_half.get('fall'), read_half.get('se'))
    sa = stands(all_flies.get('fall'), all_flies.get('se')) if all_flies else None
    near, why = None, []
    if s:
        if read_half['fall'] <= CONTROL_FALL_4:
            why.append(f'not above the four-factor control ({CONTROL_FALL_4})')
        if sa is False:
            why.append('stands against the read half and not against all the flies')
        near = bool(why)
    return dict(stands=s, stands_all_flies=sa, near_tie=near, near_tie_why=why,
                above_control_4=None if read_half.get('fall') is None else bool(read_half['fall'] > CONTROL_FALL_4))


def cost_reading(changes: pd.DataFrame, spread: float) -> dict:
    """'The cost stands' (beside): the mean paired change of the cost's quantity (a rise is positive), its standard
    error by the fall's rule, and whether the rise exceeds IMPROVE_SE standard errors and `spread`."""
    f = paired_fall(changes, control=0.0)
    if not f.get('n'):
        return dict(n=0, stands=None, spread=float(spread))
    rise, se = f['mean_change'], f['se']
    ok = bool(np.isfinite(se) and rise > IMPROVE_SE * se and rise > spread)
    return dict(n=f['n'], rise=rise, se=se, spread=float(spread),
                n_model_flies_rising=int((changes['change'] > 0).sum()), per_fly=f['per_fly'],
                per_wiring=f['per_wiring'], stands=ok)


def outcomes(fits: Mapping[str, Mapping]) -> dict:
    """The outcome: the first of (z), (c), (b), (a) that applies, from per-fit records with 'stands' and 'stopped'
    (and optionally 'stopped_why'); (z) names the fits it stops, and the other fit's reading goes beside it (the lock's
    open point 7); where (z) stops F alone and W's fall does not stand, 'c_word' (what (c) asks is done all the
    same)."""
    z = sorted(f for f, r in fits.items() if r.get('stopped'))
    if z:
        oc = dict(letter='z', stopped=z, why={f: fits[f].get('stopped_why') for f in z},
                  beside={f: fits[f].get('stands') for f in fits if f not in z})
        if z == ['F'] and fits.get('W', {}).get('stands') is False:
            oc['c_word'] = True     # the rulings' point 7: (c) reads 'with or without F', so what it asks is done
        return oc
    w, f = fits.get('W', {}).get('stands'), fits.get('F', {}).get('stands')
    if w is None or f is None:
        return dict(letter=None, why='not every fit is read')
    if not w:
        return dict(letter='c', F_stands=f, W_stands=w)
    if not f:
        return dict(letter='b', F_stands=f, W_stands=w)
    return dict(letter='a', F_stands=f, W_stands=w)


# ---------------------------------------------------------------------------
# reading model flies (no simulation): the score's path, also identity 1's

def model_fly_values(runs: Mapping[str, Tuple[str, str, object]], halves: Sequence[Optional[str]]
                     ) -> Dict[Optional[str], dict]:
    """Model flies ({tag: (wiring, input fly, SavedRun or a function returning it)}) read at megamat's four stages
    against each reading of `halves` (None all the flies; E136's 'fit' or 'held' half) by E147's `read_sides_multi`
    (E134's readings, seed index the wiring's): per half {'sides': {stage: Side}, 'values': E147's `megamat_values`
    (per model fly, index (wiring, fly): 'stage', 'downstream', each stage on strength, 'guard/<stage>' on every
    view), 'population': {stage: the population's error on strength and every view, and 'stage'}}."""
    M = e147()
    sides = M.read_sides_multi(runs, LOSS_STAGES, PANEL, tuple(halves), ('on',))
    out = {}
    for h in halves:
        sd = {k[0]: v for k, v in sides[h].items()}
        pops = {st: M.population_score(s) for st, s in sd.items()}
        pop = {st: dict(strength=float(p['view_strength']), all=float(p[M.stage_column(st, None)]))
               for st, p in pops.items()}
        pop['stage'] = dict(strength=float(np.sqrt(np.mean([pop[st]['strength'] ** 2 for st in LOSS_STAGES
                                                            if st in pop]))))
        out[h] = dict(sides=sd, values=M.megamat_values(sd), population=pop)
    return out


QUANTITIES: Tuple[str, ...] = ('stage', *LOSS_STAGES, *(f'guard/{s}' for s in LOSS_STAGES))


def falls(fit_vals: Mapping[str, pd.Series], fam_vals: Mapping[str, pd.Series],
          control: float = CONTROL_FALL) -> Dict[str, dict]:
    """`paired_fall` of every quantity (QUANTITIES) both value sets hold: the fit's minus the family's on the same
    wiring and input fly."""
    M = e147()
    return {q: paired_fall(M.paired(fit_vals[q], fam_vals[q]), control) for q in QUANTITIES
            if q in fit_vals and q in fam_vals}


def e147_runs(setting: str, wirings: Sequence[str]) -> Dict[str, Tuple[str, str, object]]:
    """E147's saved megamat model flies of a setting ('family' step 1, 'A1' step 2) on `wirings`, held ones only, as
    `model_fly_values` takes them (each loaded when read)."""
    M = e147()
    pts = M.points_from_rows(M.reads_table())
    pts = pts[(pts.group == f'{setting}/{PANEL}') & pts.wiring.isin(list(wirings)) & pts.held.astype(bool)]
    return {r.tag: (r.wiring, r.fly, (lambda t=r.tag: load_e147(t))) for r in pts.itertuples()}



def _compare_fall(got: Mapping, want: Mapping) -> dict:
    """The largest difference between two `paired_fall` records over their numbers and per-fly / per-wiring means,
    and whether every one is within IDENTITY_TOL (counts equal)."""
    diffs = {}
    for k in ('fall', 'se', 'se_over_input_flies', 'se_over_wirings', 'mean_change'):
        diffs[k] = abs(float(got[k]) - float(want[k]))
    for grp in ('per_fly', 'per_wiring'):
        keys = set(got[grp]) | set(want[grp])
        diffs[grp] = max(abs(float(got[grp].get(k, np.nan)) - float(want[grp].get(k, np.nan))) for k in keys)
    counts = all(int(got[k]) == int(want[k]) for k in ('n', 'n_model_flies_falling'))
    same_stands = got.get('stands') == want.get('stands')
    ok = counts and same_stands and all(np.isfinite(v) and v <= IDENTITY_TOL for v in diffs.values())
    return dict(max_diffs=diffs, counts_equal=counts, stands_equal=same_stands, exact=bool(ok))


def identity_a1() -> dict:
    """Identity 1a: E147's A1 fall model fly by model fly (score_a1.json, against half b ('held') and all the flies)
    from E147's saved A1 and family reads on T through `model_fly_values` and `falls`, within IDENTITY_TOL at every
    stage and for the megamat stage error."""
    want = json.loads((H.results_dir(E147) / 'score_a1.json').read_text())
    a1 = model_fly_values(e147_runs('A1', T_WIRINGS), (None, 'held'))
    fam = model_fly_values(e147_runs('family', T_WIRINGS), (None, 'held'))
    rec = {}
    for h, name in ((None, 'all'), ('held', 'held')):
        got = falls(a1[h]['values'], fam[h]['values'])
        rec[name] = {q: dict(_compare_fall(got[q], want[name][q]), fall=got[q]['fall'], se=got[q]['se'],
                             want_fall=want[name][q]['fall'], want_se=want[name][q]['se'])
                     for q in ('stage', *LOSS_STAGES) if q in want[name]}
    exact = all(v['exact'] for r in rec.values() for v in r.values())
    return dict(identity='1a', what="E147's A1 fall through this path", readings=rec, exact=bool(exact))


def e134_held_runs(wirings: Sequence[str]) -> Dict[str, Tuple[str, str, object]]:
    """E134's held megamat runs (the family at the lab's input) as model flies of the input fly 'lab'."""
    return e147().e134_held_runs(wirings)


def e145_runs(fit: str) -> Dict[str, Tuple[str, str, object]]:
    """E145's saved megamat reads of a fit on its read wirings, as model flies of the input fly 'lab'."""
    return {e145_tag(fit, w): (w, 'lab', (lambda f=fit, x=w: e145_read(f, x))) for w in get_fit(fit).read_wirings}


def identity_averaged_input(fit: str) -> dict:
    """Identity 1b: E145's fall of a fit at the averaged input (classes.json: the per-wiring changes of the megamat
    stage error, the arm's and the family's means) from E145's saved reads and E134's held megamat runs on the fit's
    read wirings, against its read half (E136's half outside a cell), within IDENTITY_TOL; each stage beside."""
    f = get_fit(fit)
    c145 = json.loads((e145_dir() / 'classes.json').read_text())['cells'][fit]['cls']
    pt = model_fly_values(e145_runs(fit), (f.e136_half,))[f.e136_half]['values']
    fam = model_fly_values(e134_held_runs(f.read_wirings), (f.e136_half,))[f.e136_half]['values']
    M = e147()
    rec, ok = {}, True
    for q, want in (('stage', c145['megamat']), *((s, c145['stages'][s]) for s in LOSS_STAGES),
                    *((f'guard/{s}', c145['guard'][s]) for s in LOSS_STAGES)):
        ch = M.paired(pt[q].droplevel('fly'), fam[q].droplevel('fly'))
        ch = ch.reindex(list(f.read_wirings))
        got = ch['change'].to_numpy(dtype=float)
        d = dict(changes=float(np.max(np.abs(got - np.asarray(want['changes'], dtype=float)))),
                 arm=abs(float(ch['a'].mean()) - float(want['arm'])),
                 ref=abs(float(ch['b'].mean()) - float(want['ref'])),
                 change=abs(float(got.mean()) - float(want['change'])))
        good = all(np.isfinite(v) and v <= IDENTITY_TOL for v in d.values())
        rec[q] = dict(max_diffs=d, change=float(got.mean()), want_change=float(want['change']), exact=bool(good))
        ok = ok and good
    return dict(identity='1b', fit=fit, half=f.read_half, e136_half=f.e136_half, readings=rec, exact=bool(ok),
                fall=-rec['stage']['change'])


def identity_family(lock: Mapping) -> dict:
    """Identity 2: each of E147's 72 family model flies: the copy the score loads (E147's `run_dirs`, local first,
    else the archive) has the archive's file hashes, file by file; its run hash is the lock's; its run.json
    input_sha256 is the archive's params.csv's and E147's reads row's."""
    M = e147()
    params = pd.read_csv(H.shared_dir() / 'data' / 'model_outputs' / E147 / 'params.csv')
    p_sha = dict(zip(params.tag.astype(str), params.input_sha256.astype(str))) if 'input_sha256' in params else {}
    rows = M.reads_table()
    r_sha = dict(zip(rows.tag.astype(str), rows.input_sha256.astype(str)))
    bad, rec = [], {}
    for t in e147_family_tags():
        dirs = e147_dirs(t)
        arch = run_files(dirs[1], t)
        used = next((d for d in dirs if (Path(d) / f'{t}_run.json').exists()), None)
        loaded = run_files(used, t) if used is not None else {}
        info = _read_json(Path(used) / f'{t}_run.json') if used is not None else {}
        r = dict(copy='local' if used is not None and Path(used) == Path(dirs[0]) else 'archive',
                 files_equal=bool(arch and loaded == arch), run_hash=run_hash(arch) if arch else None,
                 lock_hash=lock['family_run_hashes'].get(t), input_sha256=info.get('input_sha256'),
                 params_sha256=p_sha.get(t), row_sha256=r_sha.get(t))
        r['exact'] = bool(r['files_equal'] and r['run_hash'] == r['lock_hash']
                          and r['input_sha256'] == r['params_sha256'] == r['row_sha256'])
        rec[t] = r
        if not r['exact']:
            bad.append(t)
    return dict(identity='2', n=len(rec), n_local=sum(r['copy'] == 'local' for r in rec.values()), bad=bad,
                exact=not bad, runs=rec)


# ---------------------------------------------------------------------------
# one read (part R) and the zero-deviation identity (simulations)

def input_of(fly: str, variant: Optional[str] = None) -> pd.DataFrame:
    """Input fly `fly`'s megamat input (E147's `input_fly`; `variant` 'zero' for the zero-deviation input fly, which
    is the lab's input exactly)."""
    M = e147()
    if fly == 'zero' or variant == 'zero':
        return M.zero_deviation_input(PANEL)
    return M.input_fly(fly, PANEL)


def require_search_mode() -> None:
    """A1's PN stage is E136's searched normalization (E135 hands on no table), as E145's fits and reads had it;
    RuntimeError otherwise (E136's `a1_stage` caches a table per wiring and panel, not per input)."""
    with e147_runner().e136() as F:
        mode = F.require_e135()['mode']
    if mode != 'search':
        raise RuntimeError(f"A1's PN stage is E135's table (mode {mode!r}), not the searched normalization")


def simulate(fit: str, wiring: str, orn: pd.DataFrame, lock134: Mapping, z: Optional[Mapping[str, float]] = None,
             label: str = 'E166') -> dict:
    """One model fly's runs: the fit's point (`z`, default `fit_z(fit)`) on the wiring with input `orn`, both rates
    re-held from the wiring's held megamat point (E147's runner's `hold_with_input`, arm 'A1', p0 None), built at the
    held parameters and both conditions run with every stage saved (E134's `build_family` and `run_stages`, A1's claw
    reader). Returns dict(out, built, params, params_off, hold, kws, targets, z, p_start). RuntimeError where the run
    differs from the hold's outputs."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E = e147_runner()
    require_search_mode()
    z = dict(fit_z(fit) if z is None else z)
    h = E.hold_with_input(ARM, z, wiring, PANEL, orn, None, lock134, label=label)
    hold, kws = h['hold'], dict(h['kws'])
    p, poff = dict(hold['params']), dict(hold['params_off'])
    with E.e136() as F:
        built = B.build_family(wiring, PANEL, p, orn=orn, extra_kws=kws or None)
        out = B.run_stages(B.Point(F.PANEL, 'held', wiring), built, p, poff, claw_reader=F.claw_reader_of(ARM))
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    return dict(out=out, built=built, params=p, params_off=poff, hold=hold, kws=kws, targets=tuple(h['targets']),
                z=z, p_start=dict(h['p0']))


def n_responses(responses: pd.DataFrame) -> int:
    """The number of responses (two or more spikes) of a responses table."""
    return int((responses.to_numpy(dtype=float) > 0.5).sum())


def _ratio(a, b) -> float:
    try:
        return float(a) / float(b) if float(b) != 0.0 else float('nan')
    except (TypeError, ValueError):
        return float('nan')


def read_row(tag: str, fit: str, fly: str, wiring: str, sim: Mapping, lane: str, seconds: float,
             lock_sha256: Optional[str], own: Optional[Mapping] = None) -> dict:
    """A read's row: the point, the held parameters (PARAM_KEYS, absolute, and off_<key>), the hold's factors against
    its start, the counts and targets, held (E147's `is_held`) and held_exact, the response rates and largest counts,
    the fit's coordinates (z_<name>) and normalization, the fit's own reading at the averaged input on the wiring
    (E145's read: own_fixed_thr, own_wAPLKC_scale, thr_vs_own, apl_vs_own), the input's sha256, the lock's sha256, the
    host, lane, threads and commits."""
    from experiments.E77_input_screen import frame_sha256
    M = e147()
    f = get_fit(fit)
    out, p, poff, hold = sim['out'], sim['params'], sim['params_off'], sim['hold']
    n_on, n_off = n_responses(out['on']['responses']), n_responses(out['off']['responses'])
    t_off, t_on, f_off, f_on = sim['targets']
    b_thr, b_apl = bool(hold['at_bound_thr']), bool(hold['at_bound_apl'])
    held_exact = n_on == int(t_on) and n_off == int(t_off) and not (b_thr or b_apl)
    rate = {c: float((out[c]['responses'].to_numpy(dtype=float) > 0.5).mean()) for c in ('on', 'off')}
    row = dict(tag=tag, fit=fit, panel=PANEL, fly=fly, wiring=wiring, read_set=f.read_set, read_half=f.read_half,
               **{k: float(p[k]) for k in PARAM_KEYS}, **{f'off_{k}': float(poff[k]) for k in PARAM_KEYS},
               thr_factor=float(hold['thr_factor']), apl_factor=float(hold['apl_factor']), n_on=n_on, n_off=n_off,
               target_on=int(t_on), target_off=int(t_off), frac_on_target=float(f_on), frac_off_target=float(f_off),
               at_bound_thr=b_thr, at_bound_apl=b_apl)
    row['held'] = bool(M.is_held(row))
    row.update(held_exact=bool(held_exact), hold_tol=HOLD_TOL, rate_on=rate['on'], rate_off=rate['off'],
               rate_ratio=_ratio(rate['off'], rate['on']),
               max_count_on=float(out['on']['spike_counts'].to_numpy(dtype=float).max()),
               max_count_off=float(out['off']['spike_counts'].to_numpy(dtype=float).max()),
               **{f'z_{k}': float(v) for k, v in sim['z'].items()},
               **{k: float(v) for k, v in sim['kws'].items() if k in ('pn_inhadd', 'pn_inhsc')},
               start='held_megamat_point', start_fixed_thr=float(sim['p_start']['fixed_thr']),
               start_wAPLKC_scale=float(sim['p_start']['wAPLKC_scale']),
               own_source=None if own is None else own.get('tag'),
               own_fixed_thr=np.nan if own is None else float(own['fixed_thr']),
               own_wAPLKC_scale=np.nan if own is None else float(own['wAPLKC_scale']),
               thr_vs_own=np.nan if own is None else _ratio(p['fixed_thr'], own['fixed_thr']),
               apl_vs_own=np.nan if own is None else _ratio(p['wAPLKC_scale'], own['wAPLKC_scale']),
               input_sha256=frame_sha256(sim['built'].orn), hold_n_sims=int(hold['n_sims']),
               seconds=round(float(seconds), 1), host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), thread_limit=os.environ.get('OMP_THREAD_LIMIT'),
               lock_sha256=lock_sha256, **commits())
    return row


def own_reading(fit: str, wiring: str, lock: Optional[Mapping]) -> Optional[dict]:
    """The fit's own reading at the averaged input on a wiring (E145's read row, as the lock recorded it)."""
    if lock and 'points' in lock:
        return (lock['points'].get(fit) or {}).get('e145_reads', {}).get(wiring)
    return None


def read_one(tag: str, fit: str, fly: str, wiring: str, orn_of: Callable[[], pd.DataFrame], lane: str, root: Path,
             dirs: Sequence[Path], lock: Mapping, reclaim: bool = False, done: Optional[set] = None,
             label: str = 'E166', rulings_sha256: Optional[str] = None) -> Optional[dict]:
    """One read, claimed under `root` (E147's runner's `claim`; None if done, i.e. in `done`, or claimed elsewhere):
    `simulate` on the input `orn_of()` (called once the claim is held), the run saved in each of `dirs` (E134's step-3
    layout, with the read's fit, fly, point and hold in its info), its row (`read_row`) appended to
    <root>/reads_<lane>.csv and its provenance (`H.model_provenance`) to <root>/provenance_reads_<lane>.json, with
    `rulings_sha256` (the committed rulings' record's, part R's reads) at its top level where given. The claim is
    released on failure; the read's simulators are dropped and collected before it returns."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F136
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E = e147_runner()
    root = Path(root)
    if done is not None and tag in done:
        return None
    if not E.claim(tag, lane, root, reclaim):
        print(f'{label} {tag}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    sim = None
    try:
        lock134 = R.require_lock()
        orn = orn_of()
        sim = simulate(fit, wiring, orn, lock134, label=f'{label} {tag}')
        hold = sim['hold']
        hold_rec = {k: hold.get(k) for k in ('thr_factor', 'apl_factor', 'n_on', 'n_off', 'target_on', 'target_off',
                                             'at_bound_thr', 'at_bound_apl', 'n_sims', 'history')}
        info = dict(model=B.FAMILY, wiring=wiring, panel=PANEL, reading='read', experiment=EXPERIMENT, fit=fit,
                    cell=fit, fly=fly, arm=ARM, z=sim['z'], params=sim['params'], params_off=sim['params_off'],
                    start='held_megamat_point', p_start=sim['p_start'], targets=list(sim['targets']), hold=hold_rec,
                    tag=tag, host=_host(), lane=lane, time=_now(), input_sha256=frame_sha256(orn),
                    lock_sha256=lock.get('sha256'),
                    **{k: float(v) for k, v in sim['kws'].items() if k in ('pn_inhadd', 'pn_inhsc')})
        R.save_step3_run(tag, sim['out'], sim['built'].meta, sim['built'].orn, info, dirs)
        row = read_row(tag, fit, fly, wiring, sim, lane, time.time() - t0, lock.get('sha256'),
                       own_reading(fit, wiring, lock))
        F136._append_row(root / f'reads_{lane}.csv', row)
        prov_path = root / f'provenance_reads_{lane}.json'
        prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
        if rulings_sha256 is not None:
            prov['rulings_sha256'] = rulings_sha256
        prov['points'][tag] = dict(info={k: v for k, v in sim['built'].info.items() if not str(k).startswith('_')},
                                   params=sim['params'], params_off=sim['params_off'], hold=hold_rec,
                                   model=H.model_provenance(orn_deltas=sim['built'].orn))
        _write_json(prov_path, prov)
        print(f"{label} {tag}: {row['seconds']:.0f} s, n on {row['n_on']} / {row['target_on']}, off {row['n_off']} / "
              f"{row['target_off']}, held {row['held']} (exact {row['held_exact']})", flush=True)
        return row
    except BaseException:
        B.release(tag, root=root)
        raise
    finally:
        sim = None
        gc.collect()


def identity_compare(fit: str, wiring: str, tag: str, dirs: Sequence[Path]) -> dict:
    """An identity read's saved run against E145's saved megamat read of the fit on the wiring: the differing entries
    of each condition's responses and spike counts and of every stage matrix both runs hold, and the largest relative
    difference of the held parameters; exact when every count is 0."""
    from kcq import stage_readings as R
    E = e147_runner()
    run = R.load_step3_run(tag, dirs=dirs)
    ref = e145_read(fit, wiring)
    counts, frames = {}, {}
    for c in R.CONDITIONS:
        for k in ('responses', 'spike_counts'):
            counts[f'{c}/{k}'] = E.frame_diff(run.conditions[c][k], ref.conditions[c][k])
        for k in sorted((set(run.conditions[c]) & set(ref.conditions[c])) - {'responses', 'spike_counts'}):
            frames[f'{c}/{k}'] = E.frame_diff(run.conditions[c][k], ref.conditions[c][k])
    rp = {k: float(v) for k, v in ref.info['params'].items()}
    rel = {k: abs(float(run.info['params'][k]) / v - 1.0) if v != 0.0 else abs(float(run.info['params'][k]))
           for k, v in rp.items() if k in run.info['params']}
    rec = dict(tag=tag, fit=fit, wiring=wiring, reference=f"E145 {e145_tag(fit, wiring)}", counts=counts,
               frames=frames, n_frames=len(frames), params_max_rel_diff=max(rel.values()) if rel else None,
               input_sha256=run.info.get('input_sha256'), reference_host=ref.info.get('host'))
    rec['exact'] = bool(frames and all(v == 0 for v in counts.values()) and all(v == 0 for v in frames.values()))
    return rec


def identity_records() -> Dict[str, dict]:
    """Every lane's identity records (identity/identity_*.json) by key; a key recorded as not exact by any lane stays
    not exact."""
    out: Dict[str, dict] = {}
    for f in sorted(identity_root().glob('identity_*.json')):
        for k, rec in _read_json(f).get('records', {}).items():
            if k not in out or not rec.get('exact'):
                out[k] = rec
    return out


def _record(lane: str, key: str, rec: Mapping) -> None:
    path = identity_root() / f'identity_{lane}.json'
    cur = _read_json(path) or dict(lane=lane, host=_host(), script=SCRIPT, records={})
    cur['records'][key] = dict(rec, host=_host(), lane=lane, time=_now(), **commits())
    _write_json(path, cur)


def identity_zero(fit: str, wiring: str, lane: str, lock: Mapping, reclaim: bool = False) -> Optional[dict]:
    """Identity 3 on one fit and read wiring: the zero-deviation input fly (the lab's input exactly) read as a read
    (`read_one` under identity/, saved locally) and compared with E145's saved read (`identity_compare`); recorded in
    identity/identity_<lane>.json under '3/<fit>/<wiring>'. None if claimed elsewhere; an already-read run is
    compared from its saved run."""
    tag = identity_tag(fit, wiring)
    key = f'3/{fit}/{wiring}'
    root = identity_root()
    dirs = identity_dirs(fit, wiring)
    if tag not in set(_table(root).tag.astype(str)):
        row = read_one(tag, fit, 'zero', wiring, lambda: input_of('zero'), lane, root, dirs, lock, reclaim=reclaim,
                       label='E166 identity')
        gc.collect()
        if row is None:
            return None
    r = dict(identity_compare(fit, wiring, tag, dirs), identity='3', lock_sha256=lock.get('sha256'))
    _record(lane, key, r)
    print(f"E166 identity {tag}: exact {r['exact']}, counts {r['counts']}", flush=True)
    return r


def require_identity(fit: Optional[str] = None, wiring: Optional[str] = None) -> Dict[str, dict]:
    """The identity records; RuntimeError unless identities 1a, 1b (each read fit) and 2 are exact and none has
    failed; with `fit` and `wiring`, also unless that zero-deviation identity is exact."""
    recs = identity_records()
    bad = [k for k, r in recs.items() if not r.get('exact')]
    if bad:
        raise RuntimeError(f'the identity fails on {bad} (results/.../identity/): no read before it is resolved')
    need = ['1a', *(f'1b/{f}' for f in READ_FITS), '2']
    if fit is not None:
        need.append(f'3/{fit}/{wiring}')
    missing = [k for k in need if k not in recs]
    if missing:
        raise RuntimeError(f'identities not yet recorded: {missing} (--part identity)')
    return recs


def part_identity(lane: Optional[str] = None, fits: Sequence[str] = READ_FITS,
                  wirings: Optional[Sequence[str]] = None, reclaim: bool = False, paths: bool = True,
                  zero: bool = True) -> dict:
    """Part L's identities: 1a and 1b (no simulation, `paths`), 2 (the family's hashes) and 3 (`zero`: the
    zero-deviation input fly at each fit's point on each read wiring in `wirings`, claimed per fit and wiring), each
    recorded in identity/identity_<lane>.json. A record already exact is not redone. Returns the records made or
    found. RuntimeError on any that is not exact (after recording it)."""
    E = e147_runner()
    lane = E.lane_name(lane)
    lock = require_lock()
    check_files(lock)
    done = identity_records()
    out: Dict[str, dict] = {}
    if paths:
        for key, fn in (('1a', identity_a1), *((f'1b/{f}', (lambda f=f: identity_averaged_input(f))) for f in fits),
                        ('2', lambda: identity_family(lock))):
            if done.get(key, {}).get('exact'):
                out[key] = done[key]
                continue
            t0 = time.time()
            r = dict(fn(), lock_sha256=lock['sha256'], seconds=round(time.time() - t0, 1))
            _record(lane, key, r)
            out[key] = r
            print(f"E166 identity {key}: exact {r['exact']} ({r['seconds']:.0f} s)", flush=True)
            if not r['exact']:
                raise RuntimeError(f'E166 identity {key} fails (results/.../identity/identity_{lane}.json)')
    if zero:
        ws = wiring_list(wirings)
        for f in fits:
            for w in get_fit(f).read_wirings:
                if ws is not None and w not in ws:
                    continue
                key = f'3/{f}/{w}'
                if done.get(key, {}).get('exact'):
                    out[key] = done[key]
                    continue
                r = identity_zero(f, w, lane, lock, reclaim)
                if r is None:
                    continue
                out[key] = r
                if not r['exact']:
                    raise RuntimeError(f'E166 identity {key} fails: {r}')
    return out


def part_read(lane: Optional[str] = None, fits: Sequence[str] = READ_FITS, wirings: Optional[Sequence[str]] = None,
              reverse: bool = False, reclaim: bool = False, max_reads: Optional[int] = None,
              archive: bool = True) -> dict:
    """One lane of part R's reads (`planned_points`), each claimed, skipped when done or claimed elsewhere, its input
    E147's `input_fly`, saved in `run_dirs` (local only without `archive`), its row in reads_<lane>.csv; after the
    committed lock and rulings and the path and family identities. A (fit, wiring) whose zero-deviation identity is
    missing is run first by this lane; its reads are skipped while it is claimed elsewhere or not exact. `max_reads`
    stops the lane after that many reads of its own. The rulings' record's sha256 goes to the top level of the lane's
    provenance_reads_<lane>.json (the rulings' edit 2). Returns a summary."""
    E = e147_runner()
    lane = E.lane_name(lane)
    lock = require_lock()
    rulings = require_rulings()
    check_files(lock)
    require_identity()
    for f in fits:
        get_fit(f)
    E.input_checks(PANEL)
    root = results_dir()
    made, unheld, skipped = [], [], []
    pts = planned_points(fits, wirings, reverse)
    for fit, fly, wiring in pts:
        key = f'3/{fit}/{wiring}'
        recs = identity_records()
        if not recs.get(key, {}).get('exact'):
            if key in recs:
                raise RuntimeError(f'E166 identity {key} is not exact: no read of {fit} on {wiring}')
            r = identity_zero(fit, wiring, lane, lock, reclaim)
            if r is None or not r['exact']:
                if r is not None:
                    raise RuntimeError(f'E166 identity {key} fails: {r}')
                skipped.append(point_tag(fit, fly, wiring))
                continue
        tag = point_tag(fit, fly, wiring)
        dirs = run_dirs(fit, wiring, fly)
        row = read_one(tag, fit, fly, wiring, lambda x=fly: input_of(x), lane, root, dirs if archive else dirs[:1],
                       lock, reclaim=reclaim, done=set(reads_table().tag.astype(str)),
                       rulings_sha256=rulings['sha256'])
        gc.collect()
        if row is None:
            continue
        made.append(tag)
        if not row['held']:
            unheld.append(tag)
        if max_reads is not None and len(made) >= max_reads:
            break
    tab = reads_table()
    want = {point_tag(*p) for p in pts}
    summary = dict(lane=lane, fits=list(fits), made_here=len(made), unheld_here=unheld,
                   skipped_waiting_identity=skipped, done_of_list=int(tab.tag.astype(str).isin(want).sum()),
                   planned=len(pts))
    print(json.dumps(summary, indent=1), flush=True)
    return summary


# ---------------------------------------------------------------------------
# the score (part S, no simulation)

def lock_reads(lock: Mapping) -> pd.DataFrame:
    """The reads' rows made under the committed lock (`reads_table`, lock_sha256 the lock's), with held re-read by
    E147's `is_held`."""
    rt = reads_table()
    if not len(rt) or 'lock_sha256' not in rt.columns:
        return rt.iloc[:0]
    rt = rt[rt.lock_sha256.astype(str) == str(lock['sha256'])].reset_index(drop=True)
    if len(rt):
        rt['held'] = [bool(e147().is_held(r)) for r in rt.to_dict('records')]
    return rt


def saved(tag: str) -> bool:
    """Whether a read's run is saved (locally or in the archive)."""
    fit, fly, wiring = parse_tag(tag)
    return any((Path(d) / f'{tag}_run.json').exists() for d in run_dirs(fit, wiring, fly, create=False))


def load_read(tag: str):
    """A saved read (`kcq.stage_readings.SavedRun`; locally, else the archive)."""
    from kcq import stage_readings as R
    fit, fly, wiring = parse_tag(tag)
    return R.load_step3_run(tag, dirs=run_dirs(fit, wiring, fly, create=False))


INPUT_ATOL = 1e-9     # Hz: a read's saved input within this of its family twin's is the same input (E147's INPUT_ATOL)
POPULATION_UNHELD_MAX = 4  # beyond this many unheld of a fit's 36 its population's fall is tabled without a reading


def family_tag(fly: str, wiring: str) -> str:
    """The family twin of a read: E147's step-1 family model fly on the same wiring and input fly."""
    return f'family_{PANEL}_{fly}_{wiring}'


def saved_orn(tag: str, dirs: Sequence[Path]) -> Optional[pd.DataFrame]:
    """A run's saved input (`<tag>_orn.parquet`, the first of `dirs` that has it), or None."""
    for d in dirs:
        f = Path(d) / f'{tag}_orn.parquet'
        if f.exists():
            return pd.read_parquet(f)
    return None


def pair_inputs(rows: pd.DataFrame) -> Tuple[List[dict], dict]:
    """Each read's saved input against its family twin's (the rulings' edit 3; E147's input check): the same
    `frame_sha256`, or the same shape and index with every entry within INPUT_ATOL. Returns (the failing pairs, each
    with its reason and largest difference; {'n_bitwise', 'n_within_atol', 'max_abs_diff', 'n_bad'})."""
    from experiments.E77_input_screen import frame_sha256
    bad, n_bit, n_tol, worst = [], 0, 0, 0.0
    for r in rows.to_dict('records'):
        twin = family_tag(r['fly'], r['wiring'])
        rec = dict(tag=r['tag'], twin=twin)
        x = saved_orn(r['tag'], run_dirs(r['fit'], r['wiring'], r['fly'], create=False))
        y = saved_orn(twin, e147_dirs(twin))
        if x is None or y is None:
            bad.append(dict(rec, why='input not saved', read_saved=x is not None, twin_saved=y is not None))
            continue
        if frame_sha256(x) == frame_sha256(y):
            n_bit += 1
            continue
        if x.shape != y.shape or [str(i) for i in x.index] != [str(i) for i in y.index]:
            bad.append(dict(rec, why='shape or index differ'))
            continue
        d = float(np.max(np.abs(x.to_numpy(dtype=float) - y.to_numpy(dtype=float))))
        if not np.isfinite(d) or d > INPUT_ATOL:
            bad.append(dict(rec, why='beyond INPUT_ATOL', max_abs_diff=d))
        else:
            n_tol += 1
            worst = max(worst, d)
    return bad, dict(n_bitwise=n_bit, n_within_atol=n_tol, max_abs_diff=worst, n_bad=len(bad))


def family_rows(wirings: Sequence[str]) -> pd.DataFrame:
    """E147's rows of the family's model flies on `wirings` (its reads table, indexed by (wiring, fly))."""
    t = e147().reads_table()
    t = t[t.tag.astype(str).isin(e147_family_tags(wirings))].copy()
    return t.set_index(['wiring', 'fly'])


def lost_flies(per_fly: Mapping[str, float]) -> dict:
    """(f): the input flies whose mean change against the read half is at or above minus CONTROL_FALL (their fall is
    not above it), and among them those at or above zero (no fall at all). Leads (rule 4)."""
    lost = sorted(f for f, v in per_fly.items() if v >= -CONTROL_FALL)
    return dict(not_above_control=lost, at_or_above_zero=sorted(f for f in lost if per_fly[f] >= 0))


def a1_lost_flies() -> dict:
    """A1's (f) by the same rule, from E147's score_a1.json (its per-fly mean changes against half b)."""
    a1 = json.loads((H.results_dir(E147) / 'score_a1.json').read_text())
    return lost_flies(a1['held']['stage']['per_fly'])


def score_fit(fit: str, rows: pd.DataFrame, lock: Mapping) -> dict:
    """One fit's score: its reads (rows of `lock_reads`), held and unheld; the held reads whose input is their family
    twin's (`pair_inputs`) read with the family's model flies on the same (wiring, fly) pairs against the fit's read
    half and all the flies (`model_fly_values`); the falls of every quantity (`falls`), the readings, beside them the
    readings under the stored controls (`stands_stored`, `above_control_4_stored`), the cost (with `stands_rounded`
    under the entry's spread), the population's fall (the family's population over the same pairs; tabled without a
    reading beyond POPULATION_UNHELD_MAX unheld), with any unheld the fall over the input flies held on all four
    wirings (`balanced`), (f)'s input flies, the holds that are exact on each side, the per-model-fly table and whether
    (z) stops the fit."""
    M = e147()
    f = get_fit(fit)
    rows = rows[rows.fit.astype(str) == fit]
    rows = rows[[saved(t) for t in rows.tag]] if len(rows) else rows
    n_planned = len(f.read_wirings) * N_INPUT_FLIES
    n_unheld = int((~rows.held.astype(bool)).sum()) if len(rows) else 0
    held = rows[rows.held.astype(bool)] if len(rows) else rows
    bad, check = pair_inputs(held) if len(held) else ([], dict(n_bitwise=0, n_within_atol=0, max_abs_diff=0.0,
                                                                 n_bad=0))
    bad_tags = {b['tag'] for b in bad}
    use = held[~held.tag.isin(bad_tags)] if len(held) else held
    fam = family_rows(f.read_wirings)
    rec = dict(fit=fit, label=f.label, read_set=f.read_set, read_half=f.read_half, n_planned=n_planned,
               n_read=int(len(rows)), n_unheld=n_unheld, n_bad_inputs=len(bad), n_used=int(len(use)),
               unheld_share=n_unheld / n_planned, e147_no_class=bool(n_unheld > E147_UNHELD_MAX_SHARE * n_planned),
               population_no_reading=bool(n_unheld > POPULATION_UNHELD_MAX), bad_inputs=bad, input_check=check,
               all_flies_half=('b' if f.read_half == 'a' else 'a'),
               holds_exact=dict(fit=int(rows.held_exact.astype(bool).sum()) if len(rows) else 0,
                                fit_of=int(len(rows)),
                                family=int(fam.held_exact.astype(bool).sum()) if len(fam) else 0,
                                family_of=int(len(fam))))
    rec['complete'] = bool(len(rows) == n_planned)
    rec['stopped'] = bool(n_unheld > UNHELD_STOP_SHARE * n_planned)
    if rec['stopped']:
        rec['stopped_why'] = f'{n_unheld} of {n_planned} model flies unheld'
    if use.empty:
        return dict(rec, stands=None)
    pairs = set(zip(use.wiring, use.fly))
    runs = {r.tag: (r.wiring, r.fly, (lambda t=r.tag: load_read(t))) for r in use.itertuples()}
    fam_runs = {t: v for t, v in e147_runs('family', f.read_wirings).items() if (v[0], v[1]) in pairs}
    halves = (f.e136_half, None)
    fv = model_fly_values(runs, halves)
    fmv = model_fly_values(fam_runs, halves)
    stored = lock['stored']
    out = {}
    for h, name in ((f.e136_half, 'read_half'), (None, 'all')):
        fl = falls(fv[h]['values'], fmv[h]['values'])
        pop = {st: dict(family=fmv[h]['population'][st], fit=fv[h]['population'][st]) for st in fv[h]['population']}
        popfall = {st: dict(strength=pop[st]['family']['strength'] - pop[st]['fit']['strength'],
                            **({'all': pop[st]['family']['all'] - pop[st]['fit']['all']} if 'all' in pop[st]['fit']
                               else {}))
                   for st in pop}
        st, views = f.cost
        q = st if views == 'strength' else f'guard/{st}'
        cost = cost_reading(M.paired(fv[h]['values'][q], fmv[h]['values'][q]), stored['cost'][fit]['spread'])
        if cost.get('n'):
            cost['stands_rounded'] = bool(np.isfinite(cost['se']) and cost['rise'] > IMPROVE_SE * cost['se']
                                          and cost['rise'] > stored['cost'][fit]['entry_spread'])
        out[name] = dict(falls=fl, population=pop, population_fall=popfall, cost=dict(cost, quantity=q),
                         family_population_pairs=len(fam_runs), population_no_reading=rec['population_no_reading'])
    rh, al = out['read_half']['falls']['stage'], out['all']['falls']['stage']
    r = readings(rh, al)
    r.update(stands_stored=stands(rh['fall'], rh['se'], stored['control_fall_stored']),
             stands_all_flies_stored=stands(al['fall'], al['se'], stored['control_fall_stored']),
             above_control_4_stored=bool(rh['fall'] > stored['control_fall_4_stored']))
    if n_unheld:
        whole = sorted(fl_ for fl_ in FLY_LABELS if all((w, fl_) in pairs for w in f.read_wirings))
        bal = {}
        for h, name in ((f.e136_half, 'read_half'), (None, 'all')):
            ch = M.paired(fv[h]['values']['stage'], fmv[h]['values']['stage'])
            ch = ch[ch.index.get_level_values(1).isin(whole)]
            bal[name] = paired_fall(ch)
        br = readings(bal['read_half'], bal['all']) if bal['read_half'].get('n') else dict(stands=None)
        rec['balanced'] = dict(flies=whole, read_half=bal['read_half'], all=bal['all'], **br,
                               stands_differs=bool(br.get('stands') != r['stands']))
    tab = []
    for h, name in ((f.e136_half, 'read_half'), (None, 'all')):
        for qq in QUANTITIES:
            if qq not in fv[h]['values'] or qq not in fmv[h]['values']:
                continue
            j = M.paired(fv[h]['values'][qq], fmv[h]['values'][qq])
            for (w, fl_), x in j.iterrows():
                tab.append(dict(fit=fit, reading=name, quantity=qq, wiring=w, fly=fl_, fit_value=float(x['a']),
                                family_value=float(x['b']), change=float(x['change'])))
    return dict(rec, **r, fall=rh['fall'], se=rh['se'], lost_flies=lost_flies(rh.get('per_fly', {})),
                readings_detail=out, model_flies=pd.DataFrame(tab), prediction=lock['prediction']['fits'][fit])


def differs_under_stored(fit: str, s: Mapping) -> List[str]:
    """(g): the readings of a fit that differ under the stored controls (0.0403, 0.05002) or the entry's rounded cost
    spread, in words."""
    out = []
    for k, k0, what in (('stands_stored', 'stands', 'the fall stands'),
                        ('stands_all_flies_stored', 'stands_all_flies', 'the fall stands against all the flies'),
                        ('above_control_4_stored', 'above_control_4', 'the fall is above the four-factor control')):
        if s.get(k) is not None and s.get(k0) is not None and bool(s[k]) != bool(s[k0]):
            out.append(f"{fit}: '{what}' is {s[k0]} under the entry's control and {s[k]} under the stored one")
    c = ((s.get('readings_detail_summary') or {}).get('read_half') or {}).get('cost') or {}
    if c.get('stands_rounded') is not None and c.get('stands') is not None and c['stands_rounded'] != c['stands']:
        out.append(f"{fit}: the cost stands is {c['stands']} under the stored spread and {c['stands_rounded']} under "
                   "the entry's rounded one")
    return out


def score_outcome(fits: Mapping[str, Mapping], identities_bad: Sequence[str] = ()) -> dict:
    """The score's outcome (the rulings' edits 4, 6 and 8 on `outcomes`): no letter while a fit that is not stopped
    lacks any of its reads ('reads incomplete') or any pair's inputs differ ('inputs differ'); (z) for every fit where
    an identity outside the fits' own is not exact; provisional where a fit has more than POPULATION_UNHELD_MAX
    unheld."""
    oc = outcomes({f: dict(stands=s.get('stands'), stopped=s.get('stopped'), stopped_why=s.get('stopped_why'))
                   for f, s in fits.items()})
    if identities_bad and oc.get('letter') != 'z':
        oc = dict(letter='z', stopped=list(READ_FITS), why={'identities': list(identities_bad)})
    incomplete = sorted(f for f, s in fits.items() if not s.get('stopped') and not s.get('complete'))
    bad = sorted(f for f, s in fits.items() if s.get('n_bad_inputs'))
    if incomplete:
        oc = dict(letter=None, why='reads incomplete', incomplete=incomplete, as_read=oc)
    elif bad:
        oc = dict(letter=None, why='inputs differ', fits=bad, as_read=oc)
    if any(s.get('population_no_reading') for s in fits.values()):
        oc['provisional'] = True
    return oc


def realism_rows(rows: pd.DataFrame, fam: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """Per model fly (the reads' rows): the host, the counts against their targets and whether exact, the response
    rates with APL on and off beside the flies' FLIES_RATE, the held threshold and APL->KC scale against the fit's own
    at the averaged input (thr_vs_own, apl_vs_own) and against the hold's start (thr_factor, apl_factor), the held
    parameters, the largest spike counts and any factor at a bound; beside them the family twin's host, counts,
    exactness and hold factors from E147's rows (`fam`, indexed by (wiring, fly); the rulings' edit 9)."""
    cols = ['tag', 'fit', 'wiring', 'fly', 'host', 'held', 'n_on', 'n_off', 'target_on', 'target_off', 'held_exact',
            'rate_on', 'rate_off', 'rate_ratio', 'thr_vs_own', 'apl_vs_own', 'thr_factor', 'apl_factor', *PARAM_KEYS,
            'max_count_on', 'max_count_off', 'at_bound_thr', 'at_bound_apl']
    fcols = ('host', 'n_on', 'n_off', 'held_exact', 'thr_factor', 'apl_factor')
    if rows.empty:
        return pd.DataFrame(columns=cols + ['flies_rate'] + [f'family_{c}' for c in fcols])
    out = rows[[c for c in cols if c in rows.columns]].copy()
    out['flies_rate'] = FLIES_RATE
    for c in fcols:
        out[f'family_{c}'] = [fam[c].get((w, fl), np.nan) if fam is not None and c in fam.columns else np.nan
                              for w, fl in zip(out.wiring, out.fly)]
    return out


def _md(df: pd.DataFrame, floatfmt: str = '.3f') -> str:
    if df.empty:
        return '(none)\n'
    cols = list(df.columns)
    lines = ['| ' + ' | '.join(map(str, cols)) + ' |', '|' + '---|' * len(cols)]
    for r in df.itertuples(index=False):
        lines.append('| ' + ' | '.join(format(v, floatfmt) if isinstance(v, float) else str(v) for v in r) + ' |')
    return '\n'.join(lines) + '\n'


def part_score() -> dict:
    """Part S (no simulation; refused without the committed rulings): per fit `score_fit`, then the outcome
    (`score_outcome`); writes score_falls.csv, score_model_flies.csv, score_by_fly.csv, score_population.csv,
    score_costs.csv, score_realism.csv, classes.json, tables.md and provenance_score.json. Tables are written whether
    or not a letter is read."""
    t0 = time.time()
    lock = require_lock()
    rulings = require_rulings()
    check_files(lock)
    fam_id = identity_family(lock)
    if not fam_id['exact']:
        raise RuntimeError(f"the family's model flies differ from the lock's hashes: {fam_id['bad'][:5]}")
    recs = identity_records()
    bad = [k for k, r in recs.items() if not r.get('exact')]
    rows = lock_reads(lock)
    fits, frows, mrows, brows, prows, crows = {}, [], [], [], [], []
    for fit in READ_FITS:
        zs = [k for k in recs if k.startswith(f'3/{fit}/')]
        zbad = [k for k in bad if k.startswith(('1a', '1b', '2', f'3/{fit}/'))]
        s = score_fit(fit, rows, lock)
        if zbad:
            s.update(stopped=True, stopped_why=f'identity not exact: {zbad}')
        s['identities_zero'] = sorted(zs)
        mf = s.pop('model_flies', None)
        if mf is not None and len(mf):
            mrows.append(mf)
        det = s.pop('readings_detail', None) or {}
        for name, d in det.items():
            for q, v in d['falls'].items():
                frows.append(dict(fit=fit, reading=name, quantity=q, **{k: v.get(k) for k in (
                    'n', 'n_wirings', 'n_flies', 'mean_change', 'fall', 'se', 'se_over_input_flies', 'se_over_wirings',
                    'se_multiples', 'n_model_flies_falling', 'stands')}))
                for k, x in v.get('per_fly', {}).items():
                    brows.append(dict(fit=fit, reading=name, quantity=q, by='fly', key=k, mean_change=x))
                for k, x in v.get('per_wiring', {}).items():
                    brows.append(dict(fit=fit, reading=name, quantity=q, by='wiring', key=k, mean_change=x))
            for st, v in d['population'].items():
                prows.append(dict(fit=fit, reading=name, stage=st, family_strength=v['family']['strength'],
                                  fit_strength=v['fit']['strength'],
                                  fall_strength=d['population_fall'][st]['strength'],
                                  family_all=v['family'].get('all'), fit_all=v['fit'].get('all'),
                                  fall_all=d['population_fall'][st].get('all'),
                                  family_pairs=d['family_population_pairs'], no_reading=d['population_no_reading']))
            c = d['cost']
            crows.append(dict(fit=fit, reading=name, quantity=c['quantity'], n=c.get('n'), rise=c.get('rise'),
                              se=c.get('se'), spread=c.get('spread'), stands=c.get('stands'),
                              entry_spread=lock['stored']['cost'][fit]['entry_spread'],
                              stands_rounded=c.get('stands_rounded')))
        s['readings_detail_summary'] = {n: dict(stage=d['falls'].get('stage'), cost=d['cost'],
                                                population_fall=d['population_fall'].get('stage'),
                                                population_no_reading=d['population_no_reading'])
                                        for n, d in det.items()}
        fits[fit] = s
    oc = score_outcome(fits, bad)
    rd = {f: fits[f].get('readings_detail_summary', {}).get('read_half', {}) for f in fits}
    beside = dict(
        d={f: dict(stands=rd[f].get('cost', {}).get('stands'),
                   stands_rounded=rd[f].get('cost', {}).get('stands_rounded')) for f in fits},
        e={f: dict(population_fall=rd[f].get('population_fall'), no_reading=rd[f].get('population_no_reading'))
           for f in fits},
        f=dict(**{f: fits[f].get('lost_flies') for f in fits}, A1=a1_lost_flies()),
        g=dict(near_ties={f: dict(near_tie=fits[f].get('near_tie'), why=fits[f].get('near_tie_why')) for f in fits},
               differs_under_stored=[x for f in fits for x in differs_under_stored(f, fits[f])]),
        halves=dict(read={f: FITS[f].read_half for f in fits}, all_flies_hold=dict(F='b', W='a'), A1='b',
                    note="F's fall is against half a, A1's and W's against half b; all the flies hold the half each "
                         "fit was fitted to (F: half b; W: half a)"))
    bad_inputs = dict(tags=[b['tag'] for f in fits for b in fits[f].get('bad_inputs', [])],
                      details=[b for f in fits for b in fits[f].get('bad_inputs', [])],
                      n_bitwise=sum(fits[f].get('input_check', {}).get('n_bitwise', 0) for f in fits),
                      n_within_atol=sum(fits[f].get('input_check', {}).get('n_within_atol', 0) for f in fits),
                      max_abs_diff=max([fits[f].get('input_check', {}).get('max_abs_diff', 0.0) for f in fits]
                                       or [0.0]))
    if frows:
        _write_csv(pd.DataFrame(frows), 'score_falls.csv')
    if mrows:
        _write_csv(pd.concat(mrows, ignore_index=True), 'score_model_flies.csv')
    if brows:
        _write_csv(pd.DataFrame(brows), 'score_by_fly.csv')
    if prows:
        _write_csv(pd.DataFrame(prows), 'score_population.csv')
    if crows:
        _write_csv(pd.DataFrame(crows), 'score_costs.csv')
    _write_csv(realism_rows(rows, family_rows(WIRINGS)), 'score_realism.csv')
    classes = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], rulings_sha256=rulings['sha256'],
                   n_reads=int(len(rows)), fits=fits, outcome=oc, beside=beside, bad_inputs=bad_inputs,
                   identities_not_exact=bad, prediction=lock['prediction'])
    _write_json(results_dir() / 'classes.json', classes)
    letter = oc.get('letter')
    lines = [f'# E166 score ({_now()}, {_host()})', '',
             f"outcome: ({letter}) {OUTCOMES.get(letter, '')}" if letter else f"outcome: no letter ({oc.get('why')})",
             '']
    if oc.get('provisional'):
        lines += ['the letter is provisional: a fit has more than '
                  f'{POPULATION_UNHELD_MAX} of its model flies unheld (a planner is asked)', '']
    if oc.get('c_word'):
        lines += ["(z) stops F alone and W's fall does not stand: what (c) asks is done", '']
    lines += [beside['halves']['note'], '']
    hold_rows = [dict(fit=f, read=fits[f]['n_read'], planned=fits[f]['n_planned'], unheld=fits[f]['n_unheld'],
                      bad_inputs=fits[f]['n_bad_inputs'], used=fits[f]['n_used'],
                      fit_holds_exact=f"{fits[f]['holds_exact']['fit']} of {fits[f]['holds_exact']['fit_of']}",
                      family_holds_exact=f"{fits[f]['holds_exact']['family']} of "
                                         f"{fits[f]['holds_exact']['family_of']}")
                 for f in fits]
    lines += ['## Reads and holds', '', _md(pd.DataFrame(hold_rows))]
    if bad_inputs['tags']:
        lines += ["## Pairs whose inputs differ (not scored; posted and read again)", '',
                  _md(pd.DataFrame(bad_inputs['details']))]
    if frows:
        fr = pd.DataFrame(frows)
        lines += ['## Falls (megamat stage error and stages, strength; guard/ every view)', '',
                  _md(fr[['fit', 'reading', 'quantity', 'n', 'fall', 'se', 'n_model_flies_falling', 'stands']])]
    stored_rows = [dict(fit=f, stands=fits[f].get('stands'), stands_stored=fits[f].get('stands_stored'),
                        stands_all_flies=fits[f].get('stands_all_flies'),
                        stands_all_flies_stored=fits[f].get('stands_all_flies_stored'),
                        above_control_4=fits[f].get('above_control_4'),
                        above_control_4_stored=fits[f].get('above_control_4_stored'),
                        near_tie=fits[f].get('near_tie')) for f in fits]
    lines += ["## The readings under the entry's and the stored controls (g)", '', _md(pd.DataFrame(stored_rows))]
    lines += [f'- {x}' for x in beside['g']['differs_under_stored']] or ['- none differs']
    lines += ['']
    bal = [dict(fit=f, flies=' '.join(fits[f]['balanced']['flies']), fall=fits[f]['balanced']['read_half'].get('fall'),
                se=fits[f]['balanced']['read_half'].get('se'), stands=fits[f]['balanced'].get('stands'),
                stands_differs=fits[f]['balanced']['stands_differs']) for f in fits if 'balanced' in fits[f]]
    if bal:
        lines += ['## With unheld: the fall over the input flies held on all four wirings', '', _md(pd.DataFrame(bal))]
    lines += ["## (f): input flies whose fall is not above the control (leads)", '']
    for f, v in beside['f'].items():
        if v:
            lines.append(f"- {f}: {', '.join(v['not_above_control']) or 'none'} (at or above zero: "
                         f"{', '.join(v['at_or_above_zero']) or 'none'})")
    lines += ['']
    if prows:
        lines += ["## The population's fall (no reading where no_reading)", '', _md(pd.DataFrame(prows))]
    if crows:
        lines += ['## Costs (beside)', '', _md(pd.DataFrame(crows))]
    (results_dir() / 'tables.md').write_text('\n'.join(lines) + '\n')
    _write_json(results_dir() / 'provenance_score.json',
                dict(part='score', script=SCRIPT, **commits(), host=_host(), time=_now(), lock_sha256=lock['sha256'],
                     rulings_sha256=rulings['sha256'], seconds=round(time.time() - t0, 1),
                     reads=sorted(rows.tag.astype(str)) if len(rows) else []))
    print(f"score: outcome ({letter}) in {time.time() - t0:.0f} s", flush=True)
    return classes


# ---------------------------------------------------------------------------
# variants: the model-output archive's table (no simulation)

# the reads' columns a variants.csv row takes (the run's own record where the row lacks one): both conditions' absolute
# parameters, the hold against its start and against the fit's own reading at the averaged input, the counts and
# targets, the fit's coordinates and the antennal lobe's normalization, the response rates and largest counts, and the
# input's and the lock's hashes
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    *PARAM_KEYS, *(f'off_{k}' for k in PARAM_KEYS), 'thr_factor', 'apl_factor', 'start', 'start_fixed_thr',
    'start_wAPLKC_scale', 'thr_vs_own', 'apl_vs_own', 'n_on', 'n_off', 'target_on', 'target_off', 'held',
    'held_exact', 'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'pn_inhadd', 'pn_inhsc', 'z_aplpn', 'z_kckc',
    'z_inhadd', 'z_inhsc', 'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'input_sha256', 'lock_sha256')
# the model's keyword arguments a row takes from its lane's provenance
VARIANT_KWS: Tuple[str, ...] = ('kc_kc_tau', 'multibouton_claws', 'n_spikes_for_response', 'one_row_per_claw',
                                'pn_claw_to_apl', 'prat_boutons', 'prat_claws', 'use_connectome_APL_weights')


def _provenance_points() -> Dict[str, dict]:
    """Per read tag, from every lane's provenance_reads_<lane>.json: the model's keyword arguments, the wiring's fit
    and the lane's rulings' sha256."""
    out = {}
    for p in sorted(results_dir().glob('provenance_reads_*.json')):
        prov = _read_json(p)
        for tag, pt in (prov.get('points') or {}).items():
            info = (pt or {}).get('info') or {}
            out[str(tag)] = dict(kws=info.get('kws') or {}, fit_folder=info.get('fit_folder'),
                                 fit_tag=info.get('fit_tag'), rulings_sha256=prov.get('rulings_sha256'))
    return out


def variant_kind(fit: str, fly: str, wiring: str) -> str:
    """A description of an archived read (`write_variants`)."""
    f = get_fit(fit)
    return (f"{f.label} at E145's classed point, on the {PANEL} input of ORN fly {fly} (its reproducible deviation, "
            f"E147's input fly), wiring {wiring}, both response rates held again at the panel's operating point "
            f"(E147's hold with the input); scored against half {f.read_half} of each stage's flies")


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in results_dir() (or `out`), for the model-output archive's params.csv: one row per read the
    archive holds (`arch`, default archive_dir(); read/<fit>/<wiring>/<fly>/<tag>_run.json, written there by every
    lane). A row has the tag, the cell (F or W), the arm, panel, input fly and wiring, the read set and half, the folder
    (subdir, relative to `arch`), a description (`variant_kind`), the model, VARIANT_READ_COLUMNS from the tag's row of
    `reads_table` (the run's own record where the row lacks one), the model's keyword arguments (VARIANT_KWS), the
    wiring's fit and the rulings' sha256 from the lane's provenance, and where and when it ran. A run with no row in the
    reads, or a tag twice, is refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    prov = _provenance_points()
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*/*/*/*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        fit, fly, wiring = parse_tag(tag)
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        row = reads.loc[tag]
        hold, z = d.get('hold') or {}, d.get('z') or {}

        def get(c):
            v = row.get(c) if c in row.index else None
            if v is None or (isinstance(v, float) and np.isnan(v)):
                if c in PARAM_KEYS:
                    v = (d.get('params') or {}).get(c)
                elif c.startswith('off_'):
                    v = (d.get('params_off') or {}).get(c[len('off_'):])
                elif c.startswith('z_'):
                    v = z.get(c[len('z_'):])
                elif c in ('thr_factor', 'apl_factor', 'at_bound_thr', 'at_bound_apl', 'n_on', 'n_off', 'target_on',
                           'target_off'):
                    v = hold.get(c)
                    if v is None and c in ('target_on', 'target_off') and len(d.get('targets') or ()) == 4:
                        v = d['targets'][1 if c == 'target_on' else 0]     # (off, on, off share, on share)
                elif c == 'hold_n_sims':
                    v = hold.get('n_sims')
                elif c in ('start_fixed_thr', 'start_wAPLKC_scale'):
                    v = (d.get('p_start') or {}).get(c[len('start_'):])
                else:
                    v = d.get(c)
            return v
        f = get_fit(fit)
        r = dict(tag=tag, variant=tag, cell=fit, arm=d.get('arm', ARM), panel=PANEL, fly=fly, wiring=wiring,
                 read_set=f.read_set, read_half=f.read_half, input_deviation='repro', part='read',
                 reading=d.get('reading', 'read'), model=d.get('model'),
                 subdir=q.parent.relative_to(arch).as_posix(), kind=variant_kind(fit, fly, wiring))
        r.update({c: get(c) for c in VARIANT_READ_COLUMNS})
        pv = prov.get(tag) or {}
        r.update({c: (pv.get('kws') or {}).get(c) for c in VARIANT_KWS})
        r.update(fit_folder=pv.get('fit_folder'), fit_tag=pv.get('fit_tag'), rulings_sha256=pv.get('rulings_sha256'),
                 host=get('host'), lane=get('lane'), time=get('time'), queue_commit=get('queue_commit'),
                 pyolfsysm_commit=get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<fit>/<wiring>/<fly>/<tag>_run.json under {arch}')
    if df.tag.duplicated().any():
        raise ValueError(f'runs named twice: {sorted(df.loc[df.tag.duplicated(), "tag"])[:5]}')
    df.to_csv(Path(out) if out is not None else results_dir() / 'variants.csv', index=False)
    return df


# ---------------------------------------------------------------------------
# the command line

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'read', 'rulings', 'score', 'variants'))
    ap.add_argument('--lane', help="'<host>' (default) or '<host>-<n>'")
    ap.add_argument('--fits', nargs='+', default=list(READ_FITS), choices=list(READ_FITS))
    ap.add_argument('--wirings', nargs='+', help="wiring names, or S, T, all")
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true', help="retake this lane's own stale claims")
    ap.add_argument('--max-reads', type=int)
    ap.add_argument('--no-archive', action='store_true', help='--part read: save the runs locally only')
    ap.add_argument('--no-paths', action='store_true', help='--part identity: skip identities 1a, 1b and 2')
    ap.add_argument('--no-zero', action='store_true', help='--part identity: skip identity 3 (the simulations)')
    a = ap.parse_args(argv)
    if a.part in ('identity', 'read'):
        for k in ('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT'):
            if k not in os.environ:
                print(f'E166: {k} is not set (CLAUDE.md, "Gotchas": rastermap resets OpenMP to every core without '
                      'OMP_THREAD_LIMIT)', file=sys.stderr, flush=True)
    if a.part == 'lock':
        write_lock()
    elif a.part == 'identity':
        r = part_identity(a.lane, a.fits, a.wirings, a.reclaim, paths=not a.no_paths, zero=not a.no_zero)
        print(json.dumps({k: v.get('exact') for k, v in r.items()}, indent=1), flush=True)
    elif a.part == 'read':
        part_read(a.lane, a.fits, a.wirings, a.reverse, a.reclaim, a.max_reads, not a.no_archive)
    elif a.part == 'rulings':
        rec = write_rulings()
        print(f"wrote {RULINGS_COPY} (lock {rec['lock_sha256'][:12]}); commit it before any read", flush=True)
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)
    else:
        part_score()


if __name__ == '__main__':
    main()
