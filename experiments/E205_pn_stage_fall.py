#!/usr/bin/env python3
"""E205, a fall made at the PN stage over the pulse, held to the flies' own dendrites (experiment_priorities.md E205;
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43; moved in and claimed by viki
2026-12-22 18:08 under the idle-host rule; the planner's full text in the shared directory's
notes/idle_host_planner_after_E196.md, section 4). Code by viki's Opus code subagent (stub ffc6085).

Phase 1 of the code: steps 0 and 1, the PN stage alone (the numpy port of olfsysm's ORN, LN and PN layers at
megamat's 3 s pulse, E180's step 0), with no mushroom-body run, no lane and no olfsysm change. Steps 2 and 3 (an
olfsysm option, off by default, and the mushroom-body reads) are gated and not written here. The readings the entry
leaves open are the draft lock's OPEN_POINTS; the code implements each point's draft option, and a ruling for another
option changes the constant named in the point.

Steps (the entry's Design):
0. the lock and the identities (`part_identity`; no term read, no size solved):
   (i) the port (`pn_layer_term` with no term, on E178's `step0_stage`) returns E180's step-0 saved values exactly:
       its three cells without a form (the additive terms 31.4, 1000 and 3141 at the gain 1), their PN dendrite errors
       (step0.csv) and their PN stage read as boutons (step0_boutons.csv, with and without the kernel), bit for bit;
       beside, the port's traces against E180's `port_traces` and each term at size 0 against no term, bit for bit,
       and the fitted model's antennal lobe against E178's step0.csv rows of 'base-fitted';
   (ii) the model read as the dendrites were (`dendrite_reader`), read on the flies (`flies_windows`, the shared
       directory's data/megamat_orn_pn_windows/window_tables.csv), returns E196's 0.774 (halves 0.791 / 0.761, its
       interval) and 1.526 (halves 1.621 / 1.465) where what E196 saved allows it (OPEN_POINTS 'flies_index');
   (iii) the time constant from the boutons' frames: its rule is an open point ('tau_frames'); not read in phase 1.
1. the terms at the PN stage alone (`part_step1`, refused until the lock is final): five terms (TERMS) at two time
   constants (TAUS_S) and two antennal lobes (AL_OF_RECORD), 20 cells, and the antennal lobes without a term; per cell
   the sizes solved on the fit half of the dendrite flies (`solve_single`, `solve_pair`); the four-part test
   (`passes`); the stop rule (d) and the letter (`step1_letter`); step 2's gate (`step2_gate`) on E204's letter.

Parts (CLI `--part`): lock (the draft lock: experiments/E205_lock.json and results/E205_pn_stage_fall/lock_draft.json,
the same bytes; refuses once a step-1 output exists); identity; step1.

Outputs (results/E205_pn_stage_fall/): lock_draft.json; identity_port.csv, identity_port.json (i);
identity_reader.json (ii); provenance_identity.json. Step 1 (phase 2): step1_cells.csv, step1.json.

Holds (CLAUDE.md, the entry): no mushroom-body run and no olfsysm change in steps 0 and 1; no input factor and no
search (one or two sizes per term, solved on the recorded dendrites); the window tables as E196 saved them (no trace
read anew); only Pratyush's hemibrain (the bouton counts); only Remy's processed data, without the bouton fly
2022-10-21 fly02; APL and its time constant untouched. Megamat at 10^-3: no number involves paa, euc or -aPine.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E205_pn_stage_fall --part lock
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E205_pn_stage_fall \
        --part identity
"""
from __future__ import annotations

import argparse
import json
import time
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E205_pn_stage_fall'
SCRIPT = 'experiments/E205_pn_stage_fall.py'
LOCK_COPY = H.HERE / 'experiments' / 'E205_lock.json'
LOCK_NAME = 'lock.json'
LOCK_DRAFT_NAME = 'lock_draft.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43'
CANONICAL_NAME = "a fall made at the PN stage over the pulse, held to the flies' dendrites"
ENTRY = ("experiment_priorities.md item E205 (planned by " + PLANNER + "; moved in and claimed by viki 2026-12-22 "
         "18:08 under the idle-host rule; notes/idle_host_planner_after_E196.md, section 4)")
SPEC_NOTE = 'notes/idle_host_planner_after_E196.md'
PANEL = 'megamat'
IMPLEMENTED = True

# test hooks: {'results': ...} replaces the results folder, {'windows': ...} the window tables' file
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# the entry's definitions

PULSE_S = 3.0                                   # megamat's 3 s pulse (E180's step 0)
TERM_KINDS: Dict[str, str] = {
    'build': "a subtraction from each PN's rate that follows the antennal lobe's summed input (an inhibition that "
             "builds)",
    'rise': 'the same subtraction, equal for every odor (a threshold that rises)',
    'adapt': "a gain on each glomerulus's drive that falls with that PN's own rate (an adaptation)",
    'adapt_build': 'the gain with the subtraction that builds',
    'adapt_rise': 'the gain with the threshold that rises',
}
TERMS: Tuple[str, ...] = tuple(TERM_KINDS)
SUBTRACTIONS: Tuple[str, ...] = ('build', 'rise', 'adapt_build', 'adapt_rise')
GAINS: Tuple[str, ...] = ('adapt', 'adapt_build', 'adapt_rise')
PAIRS: Tuple[str, ...] = ('adapt_build', 'adapt_rise')   # two sizes: to the fit half's kept and to its index
TAUS_S: Tuple[float, ...] = (1.0, 3.0)                    # named; the boutons' frames' tau beside ('tau_frames')
# the antennal lobes: the fitted model's (additive term 1017, PN gain x1.09) and the cell at 3141; the family's 31.4
# beside (OPEN_POINTS 'al_cells')
AL_OF_RECORD: Tuple[str, ...] = ('fitted', 'a3141')
AL_BESIDE: Tuple[str, ...] = ('family',)
ALS: Tuple[str, ...] = AL_OF_RECORD + AL_BESIDE
# the dendrite flies under amendment a1 (E196's windows.json, stage pn_dendrite; unrounded, the entry's to 3 decimals)
FLIES_KEPT = 0.7738030245984389
FLIES_INDEX = 1.526417239757145
HALVES_KEPT: Dict[str, float] = {'fit': 0.7914560387057038, 'held': 0.7610247527617408}
HALVES_INDEX: Dict[str, float] = {'fit': 1.6208555919408951, 'held': 1.4650595529065755}
FIT_HALF_KEPT = HALVES_KEPT['fit']
FIT_HALF_INDEX = HALVES_INDEX['fit']
KEPT_INTERVAL: Tuple[float, float] = (0.7252142836150002, 0.8272111403212674)
INDEX_INTERVAL: Tuple[float, float] = (1.3434040712654842, 1.7413393769670045)
QUOTED: Dict[str, float] = dict(kept=0.774, index=1.526, kept_fit=0.791, kept_held=0.761, index_fit=1.621,
                                index_held=1.465, kept_lo=0.725, kept_hi=0.827, index_lo=1.343, index_hi=1.741)
QUOTED_TOL = 0.0005
# "passes": the PN stage read as boutons half of the way or more from the cell's own value to the flies' 0.68 (E173's
# boutons' responders kept, unrounded), its index over 1, on 6 of 8 seed indices; the PN dendrites' error over the
# lab's window not above the cell's own by more than 0.098 (E175's spread at the pulse, unrounded)
BOUTON_TARGET = 0.6782519427728274
BOUTON_SHARE = 0.5
MIN_SEED_INDICES = 6
N_SEED_INDICES = 8
PN_DENDRITE_SPREAD = 0.09757497
PN_DENDRITE_SPREAD_QUOTED = 0.098
# step 2's gate and the budget
E204_BLOCKING: Tuple[str, ...] = ('z', 'c')
STEP2_MAX_CELLS = 2
BUDGET_MB_READS = 64
MEGAMAT_BAR = 0.063
MEGAMAT_BAR_BESIDE = 0.074

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails. It stops.',
    'd': 'No term passes at the PN stage.',
    'e': "A term passes, and step 2 is not run: by E204's letter, or stopped by Yang or Tom.",
    'c': "Megamat's stage error does not fall beyond the bar at the flies' pulses.",
    'b': 'It falls and is megamat only.',
    'a': 'It falls and holds.',
    'f': 'The term moves megamat at the half-second pulse beyond the bar, either way.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'd', 'e', 'c', 'b', 'a')
OUTCOMES_BESIDE: Tuple[str, ...] = ('f',)
CHANCES: Dict[str, str] = {'z': '1 in 10', 'd': '1 in 2', 'e': '1 in 15', 'c': '1 in 5', 'b': '1 in 10',
                           'a': '1 in 25', 'f': '1 in 20'}
DESIGN: Tuple[dict, ...] = (
    dict(step=0, what="the lock and the identities: the port, the dendrite reader on the flies, the time constant from "
                      "the boutons' frames", mb_reads=0),
    dict(step=1, what='the terms at the PN stage alone: 20 cells and the cells without a term', mb_reads=0),
    dict(step=2, what="gated: the term as an olfsysm option; megamat at 3 s and the APL16 input at 2 s on the "
                      "hemibrain's wiring and M1", mb_reads=12),
    dict(step=3, what='gated: the one candidate on the other wirings, validation2 and the mixtures, and at the '
                      'half-second pulse', mb_reads=52),
)
HOLDS: Tuple[str, ...] = (
    'no mushroom-body run and no olfsysm change in steps 0 and 1: the PN stage alone in the numpy port',
    'no input factor and no search: one or two sizes per term, solved on the recorded dendrites; the time constants '
    'named beforehand',
    'the window tables as E196 saved them under amendment a1 (data/megamat_orn_pn_windows/); no trace read anew',
    "only Pratyush's hemibrain (the bouton counts of E175's family reads); no bouton given an identity from position "
    'or tuning',
    "only Remy's processed data, without the bouton fly 2022-10-21 fly02; megamat at 10^-3",
    "APL and its time constant untouched (not the slowed APL Tom declined on 2026-12-13)",
    'named as hard to defend: time constants named, not measured; one size for every glomerulus; single samples about '
    '1.7 s apart; a term with no named cell or synapse',
)

# ---------------------------------------------------------------------------
# the implementation's draft choices (each an OPEN_POINTS option; a ruling for another option changes the constant)

SUB_SITE = 'target'              # 'term_site': the subtraction from the PN equation's target ('target'), or 'drive'
BUILD_DRIVE = 'orn_delta_mean'   # 'build_drive': the mean over the model's glomeruli of the ORN rates less spont
RISE_DRIVE = 'stimulus'          # 'rise_drive': the stimulus row (1 while the odor is on)
ADAPT_DRIVE = 'above_onset'      # 'adapt_form': the PN's rate above its rate at the onset step, rectified
ADAPT_GAIN = 'divisive'          # 'adapt_form': g = 1 / (1 + a A)
SAMPLE_TIME = 'pair_mean'        # 'sample_time': each pair's mean read time (the window tables'), the nearest step
GLOMERULI = 'shared28'           # 'glomeruli': the model read on E135's 28 shared glomeruli
CURVE_ON = 'own'                 # 'dendrite_reading': the curve set on each cell's own lab window
NOISE = 'residual'               # 'dendrite_reading': the flies' residual SD per window on each read repeat
DENDRITE_SEED = 20500            # 'noise_seed': default_rng([DENDRITE_SEED, the fly's index])
N_REPEATS = 3
LAB_WINDOW: Tuple[float, float] = (0.0, 3.0)   # E175's PN dendrites' lab window at the 3 s pulse
CRITERION = 2.0                  # E196's (strictly above), in its noise units
N_BISECT = 40
N_DOUBLINGS = 40
START_SIZE: Dict[str, float] = {'sub_build': 1.0, 'sub_rise': 10.0, 'gain': 0.01}
ODOR_HALF_SEED = 0               # 'odor_halves': kcq.population_fit.split_halves(17, 1, 0)

E180 = 'E180_building_inhibition'
E178 = 'E178_additive_term_pulses'
E175 = 'E175_flies_pulse_stages'
E196 = 'E196_input_pulse_windows'
E173 = 'E173_stage_windows'
E179 = 'E179_fall_form'
E204 = 'E204_dendrite_fall_levels'
WINDOWS_DATA = 'megamat_orn_pn_windows'
IDENTITY_TOL = 0.0               # E180's step-0 values, bit for bit (as E180's identity took E178's)
READER_TOL = 1e-12               # identity (ii): E196's saved values, as written (round-trip floats)
E180_CELLS: Tuple[str, ...] = ('a31p4088', 'a1000', 'a3141')
E180_DENDRITE_COLUMNS: Tuple[str, ...] = ('pn_dendrite', 'pn_inhadd', 'pn_inhsc', 'pn_spont_mean')


@dataclass(frozen=True)
class Term:
    """One term at one time constant, with its sizes.

    Attributes:
        kind: one of TERMS, or '' (no term).
        tau: the time constant (s).
        sub: the subtraction's size ('build': Hz of PN rate per Hz of its drive; 'rise': Hz), 0 for none.
        gain: the adaptation's size (per Hz of the PN's own rate), 0 for none.
    """
    kind: str
    tau: float = 1.0
    sub: float = 0.0
    gain: float = 0.0

    @property
    def has_sub(self) -> bool:
        return self.kind in SUBTRACTIONS

    @property
    def has_gain(self) -> bool:
        return self.kind in GAINS

    @property
    def sub_kind(self) -> Optional[str]:
        return 'build' if self.kind in ('build', 'adapt_build') else 'rise' if self.kind in ('rise', 'adapt_rise') \
            else None


NO_TERM = Term('')


# ---------------------------------------------------------------------------
# small helpers

def _P():
    from experiments import E175_flies_pulse_stages as P
    return P


def _S0():
    from experiments import E180_step0 as S0
    return S0


def _M178():
    from experiments import E178_additive_term_pulses as M
    return M


def _E196():
    from experiments import E196_input_pulse_windows as E
    return E


def _E179():
    from experiments import E179_fall_form as E
    return E


def _R():
    from kcq import stage_readings as R
    return R


def _AL():
    from experiments import E135_antennal_lobe_dendrites as AL
    return AL


def out_dir() -> Path:
    """<shared>/results/E205_pn_stage_fall/ (created)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def _shared(*parts: str) -> Path:
    return H.shared_dir().joinpath(*parts)


def windows_path() -> Path:
    return DIRS.get('windows') or _shared('data', WINDOWS_DATA, 'window_tables.csv')


def megamat_odors() -> List[str]:
    from data_prep import stage_population_data as D
    return list(D.MEGAMAT_ODORS)


def numpy_kernels() -> dict:
    """numpy's SIMD kernels in use (OPEN_POINTS 'numpy_kernels'): its version, baseline, the dispatched features and
    those on (NPY_DISABLE_CPU_FEATURES turns some off)."""
    import os
    try:
        from numpy._core._multiarray_umath import __cpu_baseline__, __cpu_dispatch__, __cpu_features__
    except ImportError:              # numpy < 2
        from numpy.core._multiarray_umath import __cpu_baseline__, __cpu_dispatch__, __cpu_features__
    return dict(numpy=np.__version__, baseline=list(__cpu_baseline__), dispatch=list(__cpu_dispatch__),
                on=[k for k in __cpu_dispatch__ if __cpu_features__.get(k)],
                disabled=os.environ.get('NPY_DISABLE_CPU_FEATURES', ''))


def _tagged(stem: str, tag: str = '') -> str:
    return f'{stem}_{tag}' if tag else stem


def read_exact(path: Path) -> pd.DataFrame:
    """A table of record with every float as written (pandas' round-trip parser), the wirings as strings."""
    return pd.read_csv(path, dtype={'wiring': str}, float_precision='round_trip')


# ---------------------------------------------------------------------------
# the antennal lobes

def al_cells(lock175: Optional[Mapping] = None) -> Dict[str, dict]:
    """The antennal lobes (OPEN_POINTS 'al_cells'): 'fitted', E175's lock's fitted base (pn_inhadd 1017.3, pn_inhsc
    598.85, E136's pn_norm_kws(fitted_z('A1')); E178's step-0 point 'base-fitted'); 'a3141', E180's step-0 cell a3141
    (pn_inhadd 3141, pn_inhsc E77's inhsc_for(3141), the gain 1); 'family', E180's a31p4088 (olfsysm's defaults).
    Per cell its name, pn_kws, source and the identity it is checked by."""
    from experiments import E136_stage_population_fit as F
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT
    if lock175 is None:
        lock175 = json.loads((H.HERE / 'experiments' / 'E175_lock.json').read_text())
    fb = lock175['bases']['fitted']
    out = {'fitted': dict(name='fitted', pn_kws={k: float(v) for k, v in fb['pn_kws'].items()},
                          z={k: float(v) for k, v in fb['z'].items()}, term=float(fb['pn_kws']['pn_inhadd']),
                          source="E175's lock, bases.fitted.pn_kws (E136's A1 at its classed point on strength)",
                          e180_cell=None, e178_point='base-fitted')}
    for name, t, cell in (('a3141', 3141.0, 'a3141'), ('family', 31.4088, 'a31p4088')):
        z = dict(inhadd=float(np.log(t / PN_INHADD_DEFAULT)), inhsc=0.0)
        out[name] = dict(name=name, pn_kws=F.pn_norm_kws(z), z=z, term=t,
                         source=f"E180's step-0 cell {cell} (E136's pn_norm_kws at inhadd ln({t:g} / 31.4088), the "
                                'gain 1)',
                         e180_cell=cell, e178_point=f"a{_S0()._num(t)}_g1")
    return out


def cell_params(stage, al: Mapping):
    """The layers' parameters of an antennal lobe: the stage's at its pn_kws."""
    kws = dict(al.get('pn_kws') or {})
    return stage.sp.with_global(kws if kws else None)


# ---------------------------------------------------------------------------
# the port with a term

def low_pass(drive: np.ndarray, dt: float, tau: float, k_on: int) -> np.ndarray:
    """A drive (... x steps) through one time constant, zero up to the onset step (OPEN_POINTS 'term_state'): x_k = 0
    for k <= k_on; x_k = x_(k-1) + dt / tau (D_(k-1) - x_(k-1)) after (forward Euler on the port's steps, as olfsysm's
    layers step); it keeps following its drive after the odor's end."""
    D = np.asarray(drive, dtype=float)
    x = np.zeros_like(D)
    c = float(dt) / float(tau)
    for k in range(int(k_on) + 1, D.shape[-1]):
        x[..., k] = x[..., k - 1] + c * (D[..., k - 1] - x[..., k - 1])
    return x


def sub_drive(sp, spont: np.ndarray, orn: np.ndarray, kind: str) -> np.ndarray:
    """The subtraction's drive over the steps: 'build' (OPEN_POINTS 'build_drive', BUILD_DRIVE) the mean over the
    model's glomeruli of the ORN rates less their spontaneous rates, odors x steps (Hz); 'rise' ('rise_drive',
    RISE_DRIVE) the stimulus row, 1 x steps (1 while the odor is on), equal for every odor."""
    if kind == 'build':
        if BUILD_DRIVE != 'orn_delta_mean':
            raise ValueError(f'{BUILD_DRIVE=}')
        return (orn - spont[None, :, None]).mean(axis=1)
    if kind == 'rise':
        if RISE_DRIVE != 'stimulus':
            raise ValueError(f'{RISE_DRIVE=}')
        return _AL().stim_row(sp)[None, :]
    raise ValueError(f'{kind=}')


def pn_layer_term(sp, spont: np.ndarray, orn: np.ndarray, inhA: np.ndarray, inhB: np.ndarray,
                  term: Term = NO_TERM, k_on: Optional[int] = None, sub_x: Optional[np.ndarray] = None
                  ) -> np.ndarray:
    """E135's `pn_layer` (olfsysm's sim_PN_layer for every odor at once, M the identity, `full`) with a term on the
    PN's side of the lateral term (OPEN_POINTS 'term_site', 'adapt_form'): the rates over time, odors x glomeruli x
    steps. Without a term (or at sizes 0) it is E135's, bit for bit.

    At step t the PN's equation reads the step before, as olfsysm's:
        drive = (orn - spont) g,  g = 1 / (1 + gain A)                    (the adaptation, GAINS)
        dPN = -PN + spont_pn + 200 tanh((drive + offset) tanhsc / 200 inh) - sub x   (the subtraction, SUBTRACTIONS)
    with inh olfsysm's lateral term from the LN layer (untouched), x the subtraction's drive (`sub_drive`) through the
    term's time constant (`low_pass`, from zero at the onset; `sub_x` if given), A the PN's own rate above its rate
    at the onset step (rectified) through the same time constant, zero up to the step after the onset.
    """
    if sp.noise_sd != 0 or sp.noise_mean != 0:
        raise ValueError('the port has no PN noise (olfsysm adds it per step); the model runs with none')
    if SUB_SITE != 'target' or ADAPT_DRIVE != 'above_onset' or ADAPT_GAIN != 'divisive':
        raise ValueError(f'{SUB_SITE=} {ADAPT_DRIVE=} {ADAPT_GAIN=}: not the draft options')
    O, G, T = orn.shape
    k_on = int((sp.stim_start - sp.pre_start) / sp.dt) if k_on is None else int(k_on)
    spont_pn = spont * sp.pn_inhsc / (spont.sum() + sp.pn_inhadd)
    inh_pn_t = sp.pn_inhsc / (sp.pn_inhadd + 0.25 * inhA + 0.75 * inhB)     # odors x steps
    pn = np.broadcast_to(spont[None, :], (O, G)).copy()
    out = np.empty((O, G, T))
    out[:, :, 0] = pn
    inh = np.zeros((O, 1))
    S = None
    if term.has_sub:
        x = low_pass(sub_drive(sp, spont, orn, term.sub_kind), sp.dt, term.tau, k_on) if sub_x is None else sub_x
        S = float(term.sub) * x                                             # odors (or 1) x steps
    A = np.zeros((O, G)) if term.has_gain else None
    a = float(term.gain)
    c = float(sp.dt) / float(term.tau)
    for t in range(1, T):
        od = orn[:, :, t - 1] - spont[None, :]
        drive = od * (1.0 / (1.0 + a * A)) if A is not None else od
        d = -pn + spont_pn[None, :] + 200.0 * np.tanh((drive + sp.pn_offset) * sp.pn_tanhsc / 200.0 * inh)
        if S is not None:
            d = d - S[:, t - 1:t]
        inh = inh_pn_t[:, t:t + 1]
        pn = pn + d * sp.dt / sp.pn_taum
        pn = np.where(0.0 < pn, pn, 0.0)
        out[:, :, t] = pn
        if A is not None and t > k_on:
            A = A + c * (np.maximum(out[:, :, t - 1] - out[:, :, k_on], 0.0) - A)
    return out


def term_traces(stage, al: Mapping, term: Term = NO_TERM) -> Tuple[np.ndarray, np.ndarray]:
    """The PN rates over time (odors x glomeruli x steps) and the steps' times of an antennal lobe with a term, on the
    stage's ORN and LN layers (as E180's `port_traces` of a cell without a form, bit for bit without a term)."""
    AL = _AL()
    sp = cell_params(stage, al)
    t = AL.step_times(sp)
    inhA, inhB = stage.ln(sp)
    full = pn_layer_term(sp, stage.spont, stage.orn(), inhA, inhB, term)
    if len(t) != full.shape[-1]:
        raise RuntimeError(f'{len(t)} step times for {full.shape[-1]} steps')
    return full, t


def e180_windows(stage, al: Mapping, full: np.ndarray, t: np.ndarray) -> Dict[str, pd.DataFrame]:
    """E180's step-0 windows of given traces (its `read_cell`'s `port_windows_form` call, on these traces): the PN
    dendrites' windows (STEP0_WINDOWS), the boutons' (BOUTON_READ_WINDOWS) and the settled pre-odor mean, and the same
    through E180's exponential kernel under 'kernel_'."""
    S0 = _S0()
    out = S0.trace_windows(full, t, dict(S0.STEP0_WINDOWS, **S0.BOUTON_READ_WINDOWS), stage.glomeruli, stage.odors)
    dt = float(cell_params(stage, al).dt)
    out.update(S0.trace_windows(S0.exp_kernel(full, dt), t, S0.BOUTON_READ_WINDOWS, stage.glomeruli, stage.odors,
                                prefix=S0.KERNEL_PREFIX))
    return out


# ---------------------------------------------------------------------------
# the flies' windows and E196's reader

def flies_windows(path: Optional[Path] = None, glomeruli: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """The dendrite flies' window tables (E196's under amendment a1, stage 'pn_dendrite'), per fly (sorted) units x
    megamat odors arrays: 'early', 'late' (trial means over the read repeats, E196's noise units; NaN where the pair is
    not read), 't_early', 't_late' (the pair's mean read times, s after the valve's rise), 'n_read' (its read repeats,
    0 where not read), 'lab' (the lab-window trial mean, noise units, every pair), and 'units', 'odors'. With
    `glomeruli` only those units are kept (OPEN_POINTS 'glomeruli')."""
    w = read_exact(windows_path() if path is None else Path(path))
    d = w[w['stage'] == 'pn_dendrite']
    odors = megamat_odors()
    out = {}
    for f, g in d.groupby('fly', sort=True):
        g = g[g['odor'].isin(odors)]
        units = sorted(set(g['unit'].astype(str)))
        if glomeruli is not None:
            units = [u for u in units if u in set(map(str, glomeruli))]
            g = g[g['unit'].astype(str).isin(units)]
        ui, oi = {u: i for i, u in enumerate(units)}, {o: i for i, o in enumerate(odors)}
        shape = (len(units), len(odors))
        arr = {k: np.full(shape, np.nan) for k in ('early', 'late', 't_early', 't_late', 'lab')}
        n = np.zeros(shape, dtype=int)
        u = g['unit'].astype(str).map(ui).to_numpy(dtype=int)
        o = g['odor'].map(oi).to_numpy(dtype=int)
        read = g['pair_read'].astype(str).str.lower().isin(('true', '1')).to_numpy()
        for k in arr:
            v = g[k].to_numpy(dtype=float)
            if k != 'lab':
                v = np.where(read, v, np.nan)
            arr[k][u, o] = v
        n[u, o] = np.where(read, g['repeats_read'].to_numpy(dtype=int), 0)
        out[str(f)] = dict(arr, n_read=n, units=units, odors=odors)
    return out


def as_trial_means(fw: Mapping[str, Mapping]) -> Dict[str, dict]:
    """The flies' windows as E196's reader takes them, one 'repeat' each (its trial means): `kept` reads the same
    value from them, the index (E179's folds) cannot (OPEN_POINTS 'flies_index')."""
    return {f: dict(early=np.asarray(x['early'])[None], late=np.asarray(x['late'])[None]) for f, x in fw.items()}


def mask_odors(wins: Mapping[str, Mapping[str, np.ndarray]], odors_all: Sequence[str], keep: Sequence[str]
               ) -> Dict[str, dict]:
    """Windows (repeats x units x odors) with every odor outside `keep` set to NaN (an odor half)."""
    m = np.array([o in set(keep) for o in odors_all])
    out = {}
    for f, w in wins.items():
        out[f] = {k: np.where(m[None, None, :], np.asarray(v, dtype=float), np.nan) if k in ('early', 'late') else v
                  for k, v in w.items()}
    return out


def dendrite_reader(wins: Mapping[str, Mapping[str, np.ndarray]], flies: Optional[Sequence[str]] = None,
                    draws: Optional[np.ndarray] = None, index: bool = True) -> dict:
    """E196's reader, unchanged (its `kept` and `form_reading`, E179's), on per-fly windows (repeats x units x odors,
    noise units): responders kept late over early (with its interval and the flies' range over `draws`) and its
    halves (E136's halves of the flies read, E196's `stage_halves`); with `index` the form index, its interval and
    halves (E179's folds need two repeats or more). NaN where a reading cannot be made."""
    E = _E196()
    flies = sorted(wins) if flies is None else list(flies)
    halves = E.stage_halves(flies)
    k = E.kept(wins, flies, draws)
    out = dict(flies=flies, halves=halves, kept=k['late_over_early'], kept_record=k,
               kept_halves={h: E.kept(wins, halves[h])['late_over_early'] for h in halves})
    if index:
        fr = E.form_reading(wins, flies, draws, halves)
        out.update(index=fr['index'], index_halves=dict(fr['halves']), index_lo=fr['lo'], index_hi=fr['hi'],
                   form=fr)
    return out


def boot_draws_dendrites(n_orn: int, n_dendrite: int) -> np.ndarray:
    """E196's resamples of the dendrite flies (its `boot_draws`, the ORN flies drawn first from the same generator)."""
    return _E196().boot_draws({'orn': int(n_orn), 'pn_dendrite': int(n_dendrite)})['pn_dendrite']


# ---------------------------------------------------------------------------
# the model read as the dendrites were

def model_view(full: np.ndarray, t: np.ndarray, glomeruli: Sequence[str], odors: Sequence[str],
               keep: Sequence[str]) -> dict:
    """The model's PN rates on the glomeruli `keep` (OPEN_POINTS 'glomeruli') as the dendrite reading takes them: the
    settled pre-odor mean (kcq.stage_readings SETTLED_PRE_WINDOW, closed on the left), the lab window's mean less it
    (LAB_WINDOW, closed; E175's lab window at 3 s), and the traces less it on those glomeruli (units x odors x steps)."""
    R = _R()
    gi = [list(map(str, glomeruli)).index(str(g)) for g in keep]
    x = np.transpose(np.asarray(full)[:, gi, :], (1, 0, 2))             # units x odors x steps
    pre_m = (t >= R.SETTLED_PRE_WINDOW[0] - 1e-9) & (t < R.SETTLED_PRE_WINDOW[1] - 1e-9)
    lab_m = (t >= LAB_WINDOW[0] - 1e-9) & (t <= LAB_WINDOW[1] + 1e-9)
    pre = x[:, :, pre_m].mean(axis=2)
    return dict(units=list(map(str, keep)), odors=list(map(str, odors)), t=np.asarray(t, dtype=float), pre=pre,
                lab=x[:, :, lab_m].mean(axis=2) - pre, evoked=x - pre[:, :, None])


def sample_at(view: Mapping, units: Sequence[str], times: np.ndarray) -> np.ndarray:
    """The evoked rate (less the settled pre-odor mean) of each unit x odor at `times` (units x odors, s; NaN stays
    NaN), at the nearest step (OPEN_POINTS 'sample_time')."""
    t = view['t']
    dt = float(t[1] - t[0])
    T = np.asarray(times, dtype=float)
    ui = [view['units'].index(str(u)) for u in units]
    E = view['evoked'][ui]                                              # units x odors x steps
    out = np.full(T.shape, np.nan)
    ok = np.isfinite(T)
    k = np.rint((T[ok] - t[0]) / dt).astype(int)
    if (k < 0).any() or (k >= len(t)).any():
        raise ValueError('a sample time outside the run')
    uu, oo = np.nonzero(ok)
    out[uu, oo] = E[uu, oo, k]
    return out


def flies_lab_values(fw: Mapping[str, Mapping], keep: Sequence[str]) -> Tuple[np.ndarray, np.ndarray]:
    """The flies' pooled lab-window trial means (noise units) on the glomeruli `keep`, every pair, each fly weighted
    to 1 / n_flies (kcq.stage_readings' 'fly' weighting): (values, weights)."""
    vals, wts = [], []
    for f, x in fw.items():
        ui = [i for i, u in enumerate(x['units']) if u in set(map(str, keep))]
        v = np.asarray(x['lab'], dtype=float)[ui].ravel()
        v = v[np.isfinite(v)]
        if len(v):
            vals.append(v)
            wts.append(np.full(len(v), 1.0 / len(v)))
    w = np.concatenate(wts)
    return np.concatenate(vals), w / w.sum()


def dendrite_curve(view: Mapping, fly_values: np.ndarray, fly_weights: np.ndarray):
    """The dendrite reading's curve (OPEN_POINTS 'dendrite_reading'): kcq's quantile curve (fit_stage_curve, its
    knots, no noise-aware fit) from the model's lab-window values (units x odors) to the flies' pooled lab-window trial
    means."""
    v = np.asarray(view['lab'], dtype=float).ravel()
    return _R().fit_stage_curve(v[np.isfinite(v)], fly_values, fly_weights, kind='quantile')


def residual_sds(path: Optional[Path] = None) -> Dict[str, float]:
    """The dendrite flies' single-sample residual SD per window (E196's planted_summary.json, stage pn_dendrite,
    E179's residual_sd of a1's windows)."""
    p = _shared('results', E196, 'planted_summary.json') if path is None else Path(path)
    sd = json.loads(p.read_text())['stages']['pn_dendrite']['sd']
    return {'early': float(sd['early']), 'late': float(sd['late'])}


def noise_draws(flies: Sequence[str], fw: Mapping[str, Mapping], seed: int = DENDRITE_SEED) -> Dict[str, np.ndarray]:
    """Standard normal draws per fly, 2 windows x N_REPEATS x units x odors, from default_rng([seed, the fly's index
    in `flies`]) (OPEN_POINTS 'noise_seed'): the same draws for every cell, term and size."""
    out = {}
    for i, f in enumerate(flies):
        shape = (2, N_REPEATS) + np.asarray(fw[f]['early']).shape
        out[f] = np.random.default_rng([int(seed), i]).standard_normal(shape)
    return out


def model_as_dendrites(view: Mapping, fw: Mapping[str, Mapping], curve, sd: Optional[Mapping[str, float]],
                       draws: Optional[Mapping[str, np.ndarray]]) -> Dict[str, dict]:
    """The model read as the dendrites were (the entry's definition; OPEN_POINTS 'sample_time', 'dendrite_reading'):
    per fly, on its read pairs of the model's glomeruli, the model's evoked rate at the pair's early and late read
    times through the curve, then (with `sd`) one trial per read repeat with the flies' residual noise of the window
    (`draws`), the other repeats NaN; repeats x units x odors in E196's noise units, for `dendrite_reader`. Without
    `sd` one noise-free trial (the index then cannot be read by E179's folds)."""
    out = {}
    for f, x in fw.items():
        units = [u for u in x['units'] if u in view['units']]
        ui = [x['units'].index(u) for u in units]
        n = np.asarray(x['n_read'])[ui]
        e = curve(sample_at(view, units, np.asarray(x['t_early'])[ui]))
        l_ = curve(sample_at(view, units, np.asarray(x['t_late'])[ui]))
        read = n > 0
        e, l_ = np.where(read, e, np.nan), np.where(read, l_, np.nan)
        if sd is None:
            out[f] = dict(early=e[None], late=l_[None], units=units)
            continue
        z = np.asarray(draws[f])[:, :, ui, :]
        rep = np.arange(N_REPEATS)[:, None, None] < n[None]
        E = np.where(rep, e[None] + float(sd['early']) * z[0], np.nan)
        L = np.where(rep, l_[None] + float(sd['late']) * z[1], np.nan)
        out[f] = dict(early=E, late=L, units=units)
    return out


class DendriteRead:
    """The model read as the dendrites were, for one antennal lobe on the stage: `__call__(term, flies, odors)` runs
    the port with the term and reads it on the flies' pairs and times (E196's reader on `flies`, the odors outside
    `odors` left out), the curve set on the cell's own lab window (CURVE_ON 'own'), with the flies' noise.

    Args:
        stage: E178's step-0 stage (E135's PNStage at the 3 s pulse).
        al: an antennal lobe of `al_cells`.
        fw: the flies' windows (`flies_windows`).
        keep: the model's glomeruli read (E135's 28 shared, OPEN_POINTS 'glomeruli').
        sd: the flies' residual SD per window (`residual_sds`), None for noise-free.
        traces: a callable (stage, al, term) -> (full, t), default `term_traces` (test hook).
    """

    def __init__(self, stage, al: Mapping, fw: Mapping[str, Mapping], keep: Sequence[str],
                 sd: Optional[Mapping[str, float]] = None, traces: Optional[Callable] = None):
        self.stage, self.al, self.fw, self.keep, self.sd = stage, al, fw, list(map(str, keep)), sd
        self.traces = term_traces if traces is None else traces
        self.flies = sorted(fw)
        self.draws = noise_draws(self.flies, fw) if sd is not None else None
        self.fly_values, self.fly_weights = flies_lab_values(fw, self.keep)
        self.n_evals = 0

    def windows(self, term: Term = NO_TERM) -> Tuple[Dict[str, dict], object]:
        full, t = self.traces(self.stage, self.al, term)
        view = model_view(full, t, self.stage.glomeruli, self.stage.odors, self.keep)
        del full
        curve = dendrite_curve(view, self.fly_values, self.fly_weights)
        self.n_evals += 1
        return model_as_dendrites(view, self.fw, curve, self.sd, self.draws), curve

    def __call__(self, term: Term = NO_TERM, flies: Optional[Sequence[str]] = None,
                 odors: Optional[Sequence[str]] = None) -> dict:
        wins, _ = self.windows(term)
        if odors is not None:
            wins = mask_odors(wins, megamat_odors(), odors)
        return dendrite_reader(wins, sorted(self.fw) if flies is None else flies, index=self.sd is not None)


# ---------------------------------------------------------------------------
# step 1: the sizes (OPEN_POINTS 'size_solve_single', 'size_solve_pair')

def bisect_down(f: Callable[[float], float], target: float, lo: float, hi: float, n: int = N_BISECT) -> float:
    """The smallest size s in [lo, hi] (to the bisection's last interval) at which a falling reading f(s) is at or
    under `target`, given f(lo) > target >= f(hi); the returned s has f(s) <= target."""
    for _ in range(int(n)):
        mid = 0.5 * (lo + hi)
        v = f(mid)
        if np.isfinite(v) and v <= target:
            hi = mid
        else:
            lo = mid
    return float(hi)


def bracket_up(f: Callable[[float], float], target: float, start: float, n: int = N_DOUBLINGS
               ) -> Tuple[float, float, float]:
    """A bracket for a falling reading: from `start`, doubled until f is at or under `target`. Returns (lo, hi,
    f(hi)); hi NaN where it is not reached in `n` doublings."""
    lo, hi = 0.0, float(start)
    for _ in range(int(n)):
        v = f(hi)
        if np.isfinite(v) and v <= target:
            return lo, hi, float(v)
        lo, hi = hi, 2.0 * hi
    return lo, np.nan, np.nan


def _with(term: Term, which: str, size: float) -> Term:
    return replace(term, sub=float(size)) if which == 'sub' else replace(term, gain=float(size))


def solve_single(read: Callable[[Term], dict], term: Term, target: float = FIT_HALF_KEPT,
                 which: Optional[str] = None) -> dict:
    """One size of a term solved to the fit half's responders kept (OPEN_POINTS 'size_solve_single'): the subtraction's
    ('sub') or the gain's ('gain', `which`; default the term's own), the other size as `term` holds it; `read(term)`
    returns the fit half's reading (dict with 'kept'). The smallest size whose kept is at or under `target`
    (`bracket_up` from START_SIZE, then `bisect_down`); 0 where kept is already at or under it without the size; NaN
    where it is not reached. Returns dict(size, kept, status, n_evals)."""
    which = which or ('gain' if term.kind == 'adapt' else 'sub')
    n = [0]

    def f(s):
        n[0] += 1
        return float(read(_with(term, which, s))['kept'])

    k0 = f(0.0)
    if np.isfinite(k0) and k0 <= target:
        return dict(size=0.0, kept=k0, status='at or under the target without the term', n_evals=n[0])
    start = START_SIZE['gain'] if which == 'gain' else START_SIZE[f'sub_{term.sub_kind}']
    lo, hi, _ = bracket_up(f, target, start)
    if not np.isfinite(hi):
        return dict(size=np.nan, kept=np.nan, status='not reached', n_evals=n[0])
    s = bisect_down(f, target, lo, hi)
    return dict(size=s, kept=f(s), status='solved', n_evals=n[0])


def solve_pair(read: Callable[[Term], dict], term: Term, kept_target: float = FIT_HALF_KEPT,
               index_target: float = FIT_HALF_INDEX, n: int = N_BISECT) -> dict:
    """A pair's two sizes (OPEN_POINTS 'size_solve_pair'): along the curve where the fit half's kept is `kept_target`
    (the subtraction's size solved for each gain size, `solve_single`), the gain size bisected so that the fit half's
    index is `index_target`, between the subtraction alone (gain 0) and the gain alone (subtraction 0, its gain
    solved to the kept). 'not reached' where the target index lies outside the two ends' (the pair is not sized).
    Returns dict(gain, sub, kept, index, ends, status, n_evals)."""
    evals = [0]

    def rd(tm):
        evals[0] += 1
        return read(tm)

    g_alone = solve_single(rd, replace(term, sub=0.0, gain=0.0), kept_target, which='gain')
    if not np.isfinite(g_alone['size']):
        return dict(gain=np.nan, sub=np.nan, kept=np.nan, index=np.nan, ends={}, status='the gain alone not sized',
                    n_evals=evals[0])

    def on_curve(a: float) -> Tuple[float, dict]:
        s = solve_single(rd, replace(term, gain=float(a), sub=0.0), kept_target, which='sub')
        if not np.isfinite(s['size']):
            return np.nan, s
        r = rd(replace(term, gain=float(a), sub=float(s['size'])))
        return float(r.get('index', np.nan)), dict(s, read=r)

    a_hi = float(g_alone['size'])
    i_lo, s_lo = on_curve(0.0)
    i_hi, s_hi = on_curve(a_hi)
    ends = dict(sub_alone=dict(gain=0.0, sub=s_lo.get('size'), index=i_lo),
                gain_alone=dict(gain=a_hi, sub=s_hi.get('size'), index=i_hi))
    if not (np.isfinite(i_lo) and np.isfinite(i_hi)) or not (min(i_lo, i_hi) <= index_target <= max(i_lo, i_hi)):
        return dict(gain=np.nan, sub=np.nan, kept=np.nan, index=np.nan, ends=ends, status='not reached',
                    n_evals=evals[0])
    rising = i_hi > i_lo
    lo, hi = 0.0, a_hi
    for _ in range(int(n)):
        mid = 0.5 * (lo + hi)
        v, _ = on_curve(mid)
        below = np.isfinite(v) and v < index_target
        if below == rising:
            lo = mid
        else:
            hi = mid
    a = 0.5 * (lo + hi)
    v, s = on_curve(a)
    return dict(gain=a, sub=s.get('size'), kept=(s.get('read') or {}).get('kept', np.nan), index=v, ends=ends,
                status='solved', n_evals=evals[0])


def solve_sizes(read: Callable[[Term], dict], term: Term) -> dict:
    """A term's one or two sizes solved on the fit half (`solve_single` to its kept, `solve_pair` also to its index):
    dict(sub, gain, status, ...)."""
    if term.kind in PAIRS:
        r = solve_pair(read, term)
        return dict(r, sub=r['sub'], gain=r['gain'])
    r = solve_single(read, term)
    return dict(r, sub=r['size'] if term.has_sub else 0.0, gain=r['size'] if term.has_gain else 0.0)


def sized(term: Term, sizes: Mapping) -> Term:
    return replace(term, sub=float(sizes.get('sub') or 0.0), gain=float(sizes.get('gain') or 0.0))


def odor_halves(odors: Optional[Sequence[str]] = None, seed: int = ODOR_HALF_SEED) -> Dict[str, List[str]]:
    """Megamat's odors in two halves (OPEN_POINTS 'odor_halves'): kcq.population_fit.split_halves(17, 1, seed) on the
    panel's order, 'A' its first part (8 odors), 'B' the rest."""
    from kcq import population_fit as PF
    odors = megamat_odors() if odors is None else list(odors)
    a, b = PF.split_halves(len(odors), 1, seed)[0]
    return dict(A=[odors[i] for i in a], B=[odors[i] for i in b])


# ---------------------------------------------------------------------------
# step 1: "passes", the letter, step 2's gate (pure)

def _inside(x, lo: float, hi: float) -> bool:
    x = float(x) if x is not None else np.nan
    return bool(np.isfinite(x) and lo <= x <= hi)


def part_held(kept: float, index: float, kept_interval: Sequence[float] = KEPT_INTERVAL,
              index_interval: Sequence[float] = INDEX_INTERVAL) -> dict:
    """Part 1 (OPEN_POINTS 'pass_held'): on the held-out half's pairs and times, responders kept and the index inside
    the flies' intervals (inclusive)."""
    k, i = _inside(kept, *kept_interval), _inside(index, *index_interval)
    return dict(ok=bool(k and i), kept=kept, index=index, kept_inside=k, index_inside=i)


def part_odors(reads: Mapping[str, Mapping[str, float]], kept_interval: Sequence[float] = KEPT_INTERVAL,
               index_interval: Sequence[float] = INDEX_INTERVAL) -> dict:
    """Part 2 (OPEN_POINTS 'odor_halves'): sized on one half of the odors, the same on the other half, both ways
    (`reads`: 'A_to_B', 'B_to_A' -> dict(kept, index) on the other half): each inside the flies' intervals."""
    per = {k: part_held(v.get('kept', np.nan), v.get('index', np.nan), kept_interval, index_interval)
           for k, v in reads.items()}
    return dict(ok=bool(per) and all(v['ok'] for v in per.values()), ways=per)


def part_boutons(own: Mapping[str, Mapping[str, float]], term: Mapping[str, Mapping[str, float]],
                 target: float = BOUTON_TARGET, share: float = BOUTON_SHARE, min_n: int = MIN_SEED_INDICES) -> dict:
    """Part 3 (OPEN_POINTS 'seed_indices'): per seed index (wiring) the PN stage read as boutons with the term half of
    the way or more from the cell's own value (the same antennal lobe without the term, the same seed index) to the
    flies' `target` (ratio <= own - share (own - target); beyond the target counts), and its index over 1; on
    `min_n` of them. `own`, `term`: wiring -> dict(ratio, index, status)."""
    rows = {}
    for w in sorted(set(own) | set(term), key=lambda x: str(x)):
        o, t = own.get(w) or {}, term.get(w) or {}
        ro, rt, it = (float(x) if x is not None else np.nan for x in (o.get('ratio'), t.get('ratio'), t.get('index')))
        read = str(t.get('status', 'read')) == 'read' and str(o.get('status', 'read')) == 'read'
        bound = ro - share * (ro - target)
        half = bool(read and np.isfinite(ro) and np.isfinite(rt) and rt <= bound)
        over = bool(read and np.isfinite(it) and it > 1.0)
        rows[str(w)] = dict(own_ratio=ro, ratio=rt, bound=bound, index=it, half_way=half, index_over_1=over,
                            both=bool(half and over), read=bool(read))
    n = sum(r['both'] for r in rows.values())
    return dict(ok=bool(n >= int(min_n)), n=int(n), min_n=int(min_n), per_seed=rows)


def part_dendrites(err_term: float, err_own: float, spread: float = PN_DENDRITE_SPREAD) -> dict:
    """Part 4 (OPEN_POINTS 'pass_dendrites'): the PN dendrites' error over the lab's window not above the cell's own
    (the same antennal lobe without the term) by more than the spread."""
    ch = float(err_term) - float(err_own) if err_term is not None and err_own is not None else np.nan
    return dict(ok=bool(np.isfinite(ch) and ch <= float(spread)), change=ch, error=err_term, error_own=err_own,
                spread=float(spread))


def passes(held: Mapping, odors: Mapping, boutons: Mapping, dendrites: Mapping) -> dict:
    """"A term passes at the PN stage": all four parts (`part_held`, `part_odors`, `part_boutons`,
    `part_dendrites`)."""
    parts = dict(held=dict(held), odors=dict(odors), boutons=dict(boutons), dendrites=dict(dendrites))
    return dict(passes=all(bool(p.get('ok')) for p in parts.values()),
                failed=[k for k, p in parts.items() if not p.get('ok')], parts=parts)


def cell_key(al: str, kind: str, tau: float) -> str:
    """A cell's name: '<al>_<term>_tau<tau>' ('.' as 'p'), or '<al>' without a term."""
    return f"{al}_{kind}_tau{_S0()._num(tau)}" if kind else str(al)


def cells_of_record() -> List[Tuple[str, str, float]]:
    """Step 1's 20 cells (al, term, tau): each antennal lobe of record, each term, each time constant."""
    return [(a, k, float(t)) for a in AL_OF_RECORD for k in TERMS for t in TAUS_S]


def step1_letter(identity_ok: bool, passing: Mapping[str, bool]) -> dict:
    """Step 1's letter: (z) if an identity fails; (d) if no cell of record passes (OPEN_POINTS 'pass_unit'); otherwise
    none yet (step 2's gate reads it), with the passing cells and whether any is at the fitted antennal lobe
    (OPEN_POINTS 'letter_3141_only')."""
    if not identity_ok:
        return dict(letter='z', text=OUTCOMES['z'], passing=[])
    ok = sorted(k for k, v in passing.items() if v)
    if not ok:
        return dict(letter='d', text=OUTCOMES['d'], passing=[])
    fitted = [k for k in ok if k.startswith('fitted_')]
    return dict(letter=None, passing=ok, passing_fitted=fitted,
                text=('a term passes at the fitted antennal lobe' if fitted else
                      'a term passes at the cell at 3141 only (no letter names it: OPEN_POINTS letter_3141_only)'))


def step2_gate(passing: Sequence[str], e204_letter: Optional[str], dendrite_errors: Mapping[str, float],
               stopped: bool = False) -> dict:
    """The gate of step 2: a term passes at the fitted model's antennal lobe (cells 'fitted_*' among `passing`) and
    E204 gives neither (z) nor (c); at most STEP2_MAX_CELLS cells go on, those with the lowest PN dendrites' error
    (`dendrite_errors`, part 4's reading). (e) where a term passes and step 2 is not run by E204's letter or because
    Yang or Tom stopped it (`stopped`); 'waiting' while E204 has no letter."""
    fitted = [c for c in passing if str(c).startswith('fitted_')]
    if not fitted:
        return dict(run=False, letter=None, cells=[], why='no term passes at the fitted antennal lobe')
    if stopped:
        return dict(run=False, letter='e', cells=[], why='stopped by Yang or Tom', text=OUTCOMES['e'])
    if e204_letter is None:
        return dict(run=False, letter=None, cells=[], why="waiting on E204's letter")
    if str(e204_letter) in E204_BLOCKING:
        return dict(run=False, letter='e', cells=[], why=f"E204 gives ({e204_letter})", text=OUTCOMES['e'])
    order = sorted(fitted, key=lambda c: (float(dendrite_errors.get(c, np.inf)), str(c)))
    return dict(run=True, letter=None, cells=order[:STEP2_MAX_CELLS], why=f"E204 gives ({e204_letter})")


def e204_letter(path: Optional[Path] = None) -> Optional[str]:
    """E204's letter where its results record one (results/E204_dendrite_fall_levels/*.json 'letter' or
    'outcome.letter'), else None. Read only."""
    d = _shared('results', E204) if path is None else Path(path)
    if not d.exists():
        return None
    for name in ('step2.json', 'step1.json', 'classes.json', 'letter.json'):
        p = d / name
        if p.exists():
            r = json.loads(p.read_text())
            v = r.get('letter') or (r.get('outcome') or {}).get('letter')
            if v:
                return str(v)
    return None


# ---------------------------------------------------------------------------
# the lock: definitions and open points

def definitions() -> dict:
    """The entry's definitions as constants (no data read)."""
    return dict(
        pulse_s=PULSE_S,
        port="the numpy port of olfsysm's ORN, LN and PN layers at megamat's 3 s pulse (E180's step 0; E178's "
             "step0_stage, E135's layers); it must return E180's step-0 saved values exactly",
        dendrite_reading=("the PN rates of the 28 shared glomeruli at each fly's own sample times, pair by pair (the "
                          "window tables' early and late times), through the dendrite stage's reading of record, by "
                          "E196's reader; read on the flies it must return E196's 0.774 and 1.526"),
        terms={k: dict(words=v, subtraction=k in SUBTRACTIONS, gain=k in GAINS) for k, v in TERM_KINDS.items()},
        term_rule="each zero at the onset, following its drive through one time constant, and acting on the PN's side "
                  "of the lateral term",
        taus_s=list(TAUS_S), tau_beside="the one read from the boutons' frames (Remy's, 0.2 s apart; E173's files), "
                                        'by a rule in the lock',
        antennal_lobes=dict(of_record=list(AL_OF_RECORD), beside=list(AL_BESIDE),
                            words="the fitted model's (additive term 1017, PN gain x1.09) and the cell at 3141; the "
                                  "family's 31.4 beside"),
        n_cells=len(cells_of_record()),
        sizes=dict(words='solved per cell on the fit half of the dendrite flies: a single term to that half\'s '
                         'responders kept (0.791), a pair also to its index (1.621); nothing is searched',
                   kept_target=FIT_HALF_KEPT, index_target=FIT_HALF_INDEX, pairs=list(PAIRS)),
        passes=dict(
            held=dict(words="on the held-out half's pairs and times, responders kept and the index inside the flies' "
                            'intervals (0.725 to 0.827 and 1.343 to 1.741)',
                      kept_interval=list(KEPT_INTERVAL), index_interval=list(INDEX_INTERVAL)),
            odors='sized on half of the odors, the same on the other half',
            boutons=dict(words="the PN stage read as boutons half of the way or more from the cell's own value to the "
                               "flies' 0.68, its index over 1, on 6 of 8 seed indices", target=BOUTON_TARGET,
                         share=BOUTON_SHARE, min_seed_indices=MIN_SEED_INDICES, n_seed_indices=N_SEED_INDICES),
            dendrites=dict(words="the PN dendrites' error over the lab's window not above the cell's own by more than "
                                 '0.098', spread=PN_DENDRITE_SPREAD, quoted=PN_DENDRITE_SPREAD_QUOTED)),
        flies=dict(kept=FLIES_KEPT, index=FLIES_INDEX, halves_kept=HALVES_KEPT, halves_index=HALVES_INDEX,
                   source="E196's windows.json, stages.pn_dendrite (under amendment a1)"),
        step2_gate=dict(words="a term passes at the fitted model's antennal lobe, and E204 gives neither (z) nor (c). At "
                              "most two cells go on, those with the lowest PN dendrites' error",
                        e204_blocking=list(E204_BLOCKING), max_cells=STEP2_MAX_CELLS),
        budget_mb_reads=BUDGET_MB_READS, megamat_bar=MEGAMAT_BAR, megamat_bar_beside=MEGAMAT_BAR_BESIDE,
        design=[dict(d) for d in DESIGN],
        stop_rules={'0': 'if an identity fails, the entry ends with (z)',
                    '1': 'if no term passes, the entry ends with (d)'},
        outcomes=dict(OUTCOMES), outcome_order=list(OUTCOME_ORDER), outcomes_beside=list(OUTCOMES_BESIDE),
        chances=dict(CHANCES))


def implementation() -> dict:
    """The code's draft choices (each an option of OPEN_POINTS) and constants."""
    return dict(sub_site=SUB_SITE, build_drive=BUILD_DRIVE, rise_drive=RISE_DRIVE, adapt_drive=ADAPT_DRIVE,
                adapt_gain=ADAPT_GAIN, sample_time=SAMPLE_TIME, glomeruli=GLOMERULI, curve_on=CURVE_ON, noise=NOISE,
                dendrite_seed=DENDRITE_SEED, n_repeats=N_REPEATS, lab_window=list(LAB_WINDOW), criterion=CRITERION,
                n_bisect=N_BISECT, n_doublings=N_DOUBLINGS, start_size=dict(START_SIZE),
                odor_half_seed=ODOR_HALF_SEED, identity_tol=IDENTITY_TOL, reader_tol=READER_TOL,
                numpy_kernels=numpy_kernels(),
                e180_cells=list(E180_CELLS), e180_dendrite_columns=list(E180_DENDRITE_COLUMNS))


def _opt(option: str, means: str) -> dict:
    return dict(option=option, means=means)


OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='term_site', point="'acting on the PN's side of the lateral term': how each term enters the port's "
                               'equations',
         draft='a', constants='SUB_SITE',
         options=[_opt("a: in olfsysm's PN equation (sim_PN_layer), the LN layer and its lateral term untouched: the "
                       "subtraction from the equation's target after the lateral term's division (dPN = -PN + "
                       "spont_pn + 200 tanh((drive + offset) tanhsc / 200 inh) - S), the gain on the glomerulus's ORN "
                       'delta inside the tanh, before the lateral factor',
                       "a subtraction from the rate (within the PN's 10 ms time constant), weakest responses lose "
                       'most; step 2 would be one line in sim_PN_layer'),
                  _opt('b: the subtraction on the drive inside the tanh, (drive - S + offset) tanhsc / 200 inh',
                       'the subtraction is divided by the lateral term and saturates with the tanh: the strong, '
                       'saturated responses lose less (pushes the index up), the size in ORN Hz'),
                  _opt('c: the subtraction on the read rate only, max(PN - S, 0), the equation untouched',
                       'the same as (a) for a single term; in a pair the adaptation then sees the rate before the '
                       'subtraction'),
                  _opt("d: in the lateral term's denominator (pn_inhadd + 0.25 inhA + 0.75 inhB + S)",
                       "a divisive term on the LN's side, which the entry's words seem to exclude; the strongest fall "
                       'most (as E180 found for the slowed lateral term)')]),
    dict(id='build_drive', point="'a subtraction from each PN's rate that follows the antennal lobe's summed input'",
         draft='a', constants='BUILD_DRIVE',
         options=[_opt("a: per odor the mean over the model's glomeruli of the ORN rates less their spontaneous rates "
                       '(Hz), not rectified', 'the input the LN layer reads, odor part only; the size in PN Hz per Hz'),
                  _opt('b: the sum over glomeruli', 'the same as (a) up to the size\'s unit (x the number of '
                                                    'glomeruli)'),
                  _opt("c: the LN layer's response or its slow conductance inhB", "the lateral term's own state: the "
                       "drive then carries the LN's dynamics, and the term's time constant is added to tauGB's"),
                  _opt('d: the mean over the 28 shared glomeruli only', 'a narrower "summed input"; the odors with '
                       "input outside the 28 then build less")]),
    dict(id='rise_drive', point="'the same subtraction, equal for every odor (a threshold that rises)'",
         draft='a', constants='RISE_DRIVE',
         options=[_opt('a: the stimulus row (1 while the odor is on), so the threshold is size x (1 - exp(-t / tau)) '
                       'Hz from the onset, the same for every odor and PN', 'a rising threshold in Hz, odor-blind'),
                  _opt("b: the build drive averaged over the panel's odors", 'equal for every odor but shaped by the '
                       "mean input's own course (nearly (a) at time constants of seconds)"),
                  _opt('c: as (a), applied as a threshold on the read rate (term_site c)', 'see term_site')]),
    dict(id='adapt_form', point="'a gain on each glomerulus's drive that falls with that PN's own rate'",
         draft='a', constants='ADAPT_DRIVE, ADAPT_GAIN',
         options=[_opt("a: g = 1 / (1 + a A) on the ORN delta, A the PN's own rate above its rate at the onset step "
                       '(rectified) through tau', 'divisive, never negative; zero for a PN that does not respond'),
                  _opt("b: A following the PN's total rate (spontaneous included)", 'every PN adapts its drive by '
                       'its spontaneous rate too (a static gain change at seconds)'),
                  _opt('c: g = exp(-a A) or max(0, 1 - a A)', 'other shapes; (c2) can silence a drive entirely'),
                  _opt('d: the gain on (drive + offset)', "the PN's offset adapts too")]),
    dict(id='term_state', point="'each zero at the onset, following its drive through one time constant'",
         draft='a', constants='low_pass',
         options=[_opt('a: forward Euler on the 0.5 ms steps, the state 0 up to the onset step, following its drive '
                       "after the odor's end too", 'as olfsysm steps its layers'),
                  _opt('b: the exact exponential update', 'differs by about dt / tau (5e-4) of the state'),
                  _opt("c: the state reset or frozen at the odor's end", 'no effect inside the windows read (all '
                       'within 0 to 3 s)')]),
    dict(id='size_solve_single', point="'a single term to that half's responders kept (0.791)'",
         draft='a', constants='solve_single, N_BISECT, START_SIZE',
         options=[_opt("a: bisection on the model read as the dendrites on the fit half's 3 flies, with the reading's "
                       "noise at a fixed seed: the smallest size whose kept is at or under 0.79146 (kept is a step "
                       "function of the size under fixed noise); the bracket by doubling from a start; 0 where the "
                       'antennal lobe alone is at or under it; not reached after 40 doublings',
                       'one number per cell, fixed by the recordings; reaches the target to the step of one pair'),
                  _opt('b: the same on the noise-free read', 'the solve then does not see the noise that the '
                       'criterion reads through'),
                  _opt('c: the size at the rounded 0.791', 'differs by under a pair')]),
    dict(id='size_solve_pair', point="'a pair also to its index (1.621)'",
         draft='a', constants='solve_pair',
         options=[_opt('a: along the curve where the fit half keeps 0.79146 (the subtraction solved for each gain '
                       'size), the gain size bisected to the index 1.62086 between the subtraction alone and the gain '
                       "alone; 'not reached' (the pair not sized, it cannot pass) where 1.621 lies outside the two "
                       "ends' indices",
                       'one root, between the single terms; assumes the index moves one way along the curve'),
                  _opt('b: a 2-D root (Newton) from the single terms\' sizes', 'may find a root outside the two ends '
                       'or none; less reproducible under the step-function kept'),
                  _opt('c: least squares on both targets', 'always gives sizes, even where the pair cannot reach '
                       'both')]),
    dict(id='flies_index', point="'read on the flies, it must return E196's 0.774 and 1.526': the index",
         draft='not run', constants='part_identity',
         options=[_opt("a: hal (E196's host) saves the per-repeat early and late window values (a new E196 output in "
                       'data/megamat_orn_pn_windows/, read from the traces under Tom\'s word of 2026-12-22), then '
                       'identity (ii) reads the index on them',
                       "the identity as the entry wrote it; E196's folds (E179's) need the repeats, which "
                       'window_tables.csv (trial means over read repeats) does not hold'),
                  _opt("b: E205 calls E196's stage_windows itself (reads Tom's traces anew)", "allowed by Tom's word, "
                       'but not in this phase\'s brief'),
                  _opt("c: the index replaced on both sides by a fold-free index on trial means (E179's "
                       'noise_free_index on the window tables)', "new targets and intervals, not E196's 1.526, 1.621 "
                       'and 1.343 to 1.741 (a substitute)'),
                  _opt("d: identity (ii) for the kept alone; the index read on the model only, against E196's saved "
                       'values', 'the reader is checked on the flies for the kept, not for the index')]),
    dict(id='glomeruli', point="'the PN rates of the 28 shared glomeruli' against E196's values, which are of every "
                               "glomerulus the flies' loader holds (VA4 too)",
         draft='a', constants='GLOMERULI',
         options=[_opt("a: the model on the 28; the flies' targets and intervals E196's, of all their glomeruli",
                       "the identity returns 0.774; the targets hold VA4's pairs (69 of 1,144 read), which the model "
                       'cannot read'),
                  _opt('b: the flies restricted to the 28 for the targets and intervals', 'the targets re-read on the '
                       "same pairs as the model's (identity_reader.json gives the kept there); the index needs "
                       'flies_index'),
                  _opt("c: the model's VA4 PN (no ORN input) read as a non-responder", 'a fixed non-responder in the '
                       "model's read pairs")]),
    dict(id='sample_time', point="'at each fly's own sample times, pair by pair (the window tables' early and late "
                                 "times)'",
         draft='a', constants='SAMPLE_TIME',
         options=[_opt("a: each pair's mean read time (the window tables' t_early, t_late), the PN rate at the nearest "
                       '0.5 ms step, less the settled pre-odor mean', 'the entry\'s words; one time per pair and '
                       'window'),
                  _opt("b: each read repeat's own time (E196's inventory_samples.csv, times only), one noise trial "
                       'each', 'the times as the flies were sampled, trial by trial'),
                  _opt("c: the rate through an indicator kernel before sampling (E180's 0.53 s, the boutons' decay, "
                       "or E196's dendrite decay 0.712 s)", 'the dendrites\' dF/F lags the rate; a fall within the '
                       'pulse is smoothed and delayed'),
                  _opt("d: the mean over the sample's frame", 'a few ms; negligible at seconds'),
                  _opt("e: the times shifted by the odor's arrival lag", "none could be measured (E196's PID line "
                       'carries no odor signal); times are from the valve\'s rise, the model\'s onset at 0')]),
    dict(id='dendrite_reading', point="'through the dendrite stage's reading of record'",
         draft='a', constants='CURVE_ON, NOISE, dendrite_curve, residual_sds',
         options=[_opt("a: in E196's noise units: kcq's quantile curve (fit_stage_curve, fly-weighted, no noise-aware "
                       "fit) from the model's lab window (0 to 3 s less the settled pre-odor mean, 28 x 17) to the "
                       "flies' lab-window trial means (window_tables 'lab', every pair of the 28), set on each cell's "
                       "own values; the flies' residual SD of each window (E196's planted_summary: early 2.481, late "
                       "1.968) on each read repeat; E196's criterion 2.0",
                       "the reading of record's kinds (quantile curve, residual noise, the flies' criterion) in the "
                       "units E196's reader reads"),
                  _opt('b: the curve of the antennal lobe without the term held for its terms', 'a term\'s change '
                       "of the lab window's distribution is then not absorbed by the curve (a subtraction lowers "
                       'every window, not only the late one)'),
                  _opt("c: the reading of record literally (the loader's population and units, kcq's set_curve and "
                       "noise) with E196's criterion", "mixes the loader's units with E196's"),
                  _opt('d: noise-free (one trial)', "the index then by E179's noise_free_index")]),
    dict(id='noise_seed', point="the dendrite read's noise draws",
         draft='a', constants='DENDRITE_SEED, noise_draws',
         options=[_opt("a: one generator per fly, default_rng([20500, the fly's index]), the same draws for every "
                       'cell, term and size', 'common draws: the solve and the cells differ by the term alone'),
                  _opt("b: eight seeds (E136's seed indices), the median or 6 of 8", 'as part 3 reads the boutons')]),
    dict(id='odor_halves', point="'sized on half of the odors, the same on the other half'",
         draft='a', constants='ODOR_HALF_SEED, odor_halves, part_odors',
         options=[_opt("a: the 17 odors split by kcq.population_fit.split_halves(17, 1, 0) (8 and 9); the sizes "
                       "solved on the fit half's flies on one odor half (to the fit half's 0.791 / 1.621), the "
                       "held-out half's flies read on the other odor half, kept and index inside the flies' "
                       'intervals of record, both ways', 'held out in flies and odors at once'),
                  _opt('b: all flies read on the other odor half', 'held out in odors only'),
                  _opt('c: the intervals of the odor half itself', 'the kept re-read from the window tables; the '
                       'index needs flies_index'),
                  _opt('d: the two odor halves\' sizes compared (within a stated ratio)', 'a size test, not a '
                       'reading test')]),
    dict(id='seed_indices', point="'the PN stage read as boutons half of the way or more from the cell's own value "
                                  "to the flies' 0.68, its index over 1, on 6 of 8 seed indices'",
         draft='a', constants='part_boutons',
         options=[_opt("a: E180's step-0 reading (bouton_readings: the hemibrain's bouton counts of E175's family "
                       "reads, the bouton stage's reading of record at each of the eight wirings' E136 seed indices, "
                       'no APL, no kernel): responders late over early (0.5 to 1 against 2 to 3 s) at most own - 0.5 '
                       "(own - 0.67825), own the same antennal lobe without the term at the same seed index "
                       "(beyond 0.68 counts), and E179's index of record over 1",
                       "E180's step 0 read the same stage; 'seed indices' as its 'wirings' bouton counts'"),
                  _opt("b: inside E173's interval (0.625 to 0.732) instead of half of the way", 'a stricter test'),
                  _opt("c: through E180's kernel (0.53 s)", "the boutons' indicator decay"),
                  _opt('d: eight noise seeds on the hemibrain wiring alone', 'the same counts, other seeds')]),
    dict(id='pass_dendrites', point="'the PN dendrites' error over the lab's window not above the cell's own by more "
                                    "than 0.098'",
         draft='a', constants='part_dendrites',
         options=[_opt("a: E180's pn_dendrite_rows over 0 to 3 s (E175's lab window at the 3 s pulse), the held-out "
                       "half, the mean over the eight wirings (E136's StageLoss, strength by odor), the cell less the "
                       "same antennal lobe without the term, at most E175's 0.09757 (unrounded)",
                       "E180's step-0 class's reading"),
                  _opt('b: the mean over T', 'the four held-out wirings'),
                  _opt('c: against all flies', '')]),
    dict(id='pass_held', point="'on the held-out half's pairs and times, responders kept and the index inside the "
                               "flies' intervals'",
         draft='a', constants='part_held',
         options=[_opt("a: the held-out half's 4 flies read with the fit half's sizes; inside E196's 90 % intervals "
                       'over resampled flies, unrounded (0.72521 to 0.82721; 1.34340 to 1.74134), inclusive',
                       "the entry's numbers"),
                  _opt("b: the held-out half's own interval", 'not in E196\'s record (needs a resample of its 4 flies '
                       'and, for the index, flies_index)')]),
    dict(id='al_cells', point="'the fitted model's (additive term 1017, PN gain x1.09) and the cell at 3141'",
         draft='a', constants='al_cells',
         options=[_opt("a: fitted: E175's lock's pn_kws (pn_inhadd 1017.303, pn_inhsc 598.854 = inhsc_for(1017.3) x "
                       "1.0936; E178's base-fitted); 3141: E180's a3141 (inhsc_for(3141), gain 1; the stage table's "
                       "BK-a3141-g1 row is the fitted model's calyx at it); the family's 31.4 beside (E180's "
                       'a31p4088)', 'identity (i) checks the cells at 31.4 and 3141 against E180 and the fitted one '
                       "against E178"),
                  _opt("b: 3141 at E178's gain 0.36", "E178's other cell (its stage table row 0.830430)"),
                  _opt('c: 3141 at the fitted gain x1.09', 'not read before')]),
    dict(id='tau_frames', point="'the one read from the boutons' frames (Remy's, 0.2 s apart; E173's files), by a "
                                "rule in the lock'",
         draft='not read', constants='-',
         options=[_opt("a: per bouton fly (E173's per-frame files, data/remy_per_roi/source/, the excluded fly out), "
                       "the responders' (2 SDs on the window of record) mean course over 0.5 to 3.0 s fitted by "
                       'r_inf + (r0 - r_inf) exp(-(t - 0.5) / tau), least squares; the median over flies',
                       'the fall\'s own time constant at the boutons'),
                  _opt('b: the time at which the pooled responders\' fall over 0.5 to 3 s reaches 1 - 1/e of its '
                       'extent', 'model-free; coarse at 0.2 s frames'),
                  _opt('c: as (a) on the share of pairs above the criterion frame by frame', 'the fall of responders '
                       'kept, the entry\'s measure, rather than of the level'),
                  _opt("d: E179's decay after the odor's end (0.53 s)", "the indicator's decay, not the fall's; named "
                       'to exclude it')],
         beside='read beside: its cells (each term at the frames\' tau at both antennal lobes) in no class, or classed'),
    dict(id='pass_unit', point="'a term passes' and 'if no term passes'",
         draft='a', constants='step1_letter',
         options=[_opt('a: each of the 20 cells (term x tau x antennal lobe of record) is classed; a term passes where '
                       'any of its cells passes; (d) where no cell passes', "the entry's 20 cells"),
                  _opt('b: a term passes only where it passes at both time constants', 'stricter')]),
    dict(id='letter_3141_only', point='a term passes at the cell at 3141 only',
         draft='none', constants='step1_letter',
         options=[_opt('a: no letter; stated as "passes at 3141 only"; step 2 not run (its gate asks the fitted '
                       "model's antennal lobe)", 'no outcome of the entry names it'),
                  _opt('b: (d)', '"no term passes" read at the fitted antennal lobe'),
                  _opt('c: (e)', '"a term passes, and step 2 is not run"')]),
    dict(id='family_beside', point="'the family's 31.4 goes beside'",
         draft='a', constants='AL_BESIDE',
         options=[_opt('a: each term at both time constants sized on its own fit half and read as the others, in no '
                       'class', '10 cells more, about a third more compute'),
                  _opt('b: not read in step 1', '')]),
    dict(id='numpy_kernels', point="'it must return that step's saved values exactly' on viki, whose CPU runs numpy's "
                                   'AVX-512 kernels (X86_V4, AVX512_ICL); E180\'s step 0 ran on atlas, E178\'s on hal',
         draft='both recorded', constants='numpy_kernels, --tag',
         options=[_opt("a: every E205 run on viki under NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' (numpy's X86_V3 "
                       "kernels): identity (i) then holds bit for bit on all 2,736 values and E178's 288 "
                       '(identity_port_x86v3.json)', "exactly as written; viki's numbers comparable bit for bit with "
                       "hal's and atlas's"),
                  _opt("b: viki's default kernels with a tolerance (e.g. 1e-12; E196's imposed arm took 1e-9 Hz for "
                       "a table made on viki against hal's)", '25 of the 2,736 values differ by at most 8.9e-16 '
                       '(identity_port.json); the traces equal E180\'s code bit for bit on viki'),
                  _opt("c: tolerance 0 on viki's default kernels", 'identity (i) fails: (z) by a floating-point '
                       'effect of the host, not of the code (E180\'s 18 code files are byte-identical to its step-0 '
                       'code state)')]),
    dict(id='stage_table', point="what the entry's stage table and its Why rest on (checked against the CSVs)",
         draft='as checked', constants='QUOTED_CHECKS',
         options=[_opt("a: E174's 0.010 is the fitted model's calyx at the additive term 1000 (BK_a1000_g1, low_on); "
                       "the family's calyx at 1000 reads 0.005 (F_inhadd1000)", "the entry's \"the family's calyx\" "
                       'is the wrong label; the number stands'),
                  _opt("b: E197's 100 % and 80 % are its 'reference' draw (writeup_part_a.csv); its locked 'within' "
                       "draw gives 0.614 and 0.591, E143's 0.872 and 0.959", 'the shares depend on the draw'),
                  _opt('c: every other quoted number matches its CSV', '')]),
)

# what the entry's numbers were checked against (a read-only check, 2026-12-22, by a subagent of this code's)
QUOTED_CHECKS: Tuple[dict, ...] = (
    dict(what='the flies (the fit half as the prediction)', quoted=[0.798, 0.817, 0.830, 0.970, 0.856],
         source="E136_stage_population_fit/measure_strength/writeup_values.csv, arm yardstick_half_to_half, held",
         found=[0.7980010, 0.8168529, 0.8302822, 0.9696486, 0.8563938], match=True),
    dict(what='the fitted model, half-second pulse', quoted=[0.858, 1.005, 0.905, 0.961, 0.934],
         source="E175_flies_pulse_stages/score_megamat.csv, arm 'fitted@0.5s', T mean",
         found=[0.858277, 1.004884, 0.905382, 0.961440, 0.934465], match=True),
    dict(what="the fitted model, the flies' pulses", quoted=[0.941, 1.140, 0.962, 0.980, 1.009],
         source="E175_flies_pulse_stages/score_megamat.csv, arm 'fitted', window record, pn_window lab, T mean",
         found=[0.941208, 1.139552, 0.961772, 0.980465, 1.009070], match=True),
    dict(what='its calyx at the additive term 3141', quoted=[0.830, 0.985, 0.935, 1.125, 0.975],
         source="E178_additive_term_pulses/score_megamat.csv, BK-a3141-g1, record, flies' pulse, T mean",
         found=[0.830253, 0.984584, 0.934542, 1.125401, 0.974725], match=True),
    dict(what='the same with a depletion at 0.03', quoted=[0.830, 0.959, 0.878, 0.984, 0.915],
         source="E181_bound_and_depletion_terms/score_megamat.csv, E181:BK-a3141-g1-dep0.03@record, T mean",
         found=[0.830253, 0.959175, 0.877635, 0.984446, 0.915426], match=True),
    dict(what="E197: passes megamat's bar on 100 % and 80 % of resamples", quoted=[1.0, 0.80],
         source="E197_gate_room/writeup_part_a.csv, fitted, flies' pulse, pn_dendrite+pn_bouton (the 'reference' "
                "draw; the locked 'within' draw 0.614 / 0.591)", found=[1.0, 0.795], match=True),
    dict(what="E180's step 0: the PN stage read as boutons keeps 0.92 to 0.94, index under 1; lat4 at 1000 lowers "
              "the dendrites' error by 0.120", quoted=[0.92, 0.94, 0.120],
         source="E180_building_inhibition/step0_boutons.csv and step0.csv (held, to3, mean over 8)",
         found=[0.917848, 0.942186, 0.120455], match=True),
    dict(what="E174: response rate 0.010 at the family's calyx at 1000, the flies' 0.050", quoted=[0.010, 0.050],
         source="E174_pn_gain_ladder/score_low_conc.csv, low_on: 0.010104 is BK_a1000_g1 (the fitted model's calyx); "
                "the family's F_inhadd1000 reads 0.005196; low_flies_on 0.049873", found=[0.010104, 0.049873],
         match=False, note="the number matches the fitted model's calyx at 1000, not the family's"),
    dict(what="E175: the fitted model's APL16 somata with APL on worse than the family's beyond their spread",
         source="E175_flies_pulse_stages/classes.json, fitted.fall.panels.apl16.apl16.on: +0.1068, spread 0.0547",
         match=True),
    dict(what="every arm at the fitted model reads 0.941 at the dendrites at the flies' pulses; 0.830 at 3141",
         source='E175 to E181 score_megamat.csv, T mean', found=[0.941208, 0.830253], match=True),
)


def rests_on() -> Dict[str, Path]:
    """The files the lock and the identities rest on."""
    return {'window_tables': windows_path(),
            'e196_windows': _shared('results', E196, 'windows.json'),
            'e196_planted_summary': _shared('results', E196, 'planted_summary.json'),
            'e196_lock': H.HERE / 'experiments' / 'E196_lock.json',
            'e180_step0': _shared('results', E180, 'step0.csv'),
            'e180_step0_boutons': _shared('results', E180, 'step0_boutons.csv'),
            'e180_step0_json': _shared('results', E180, 'step0.json'),
            'e180_step0_lock': H.HERE / 'experiments' / 'E180_step0_lock.json',
            'e178_step0': _shared('results', E178, 'step0.csv'),
            'e175_lock': H.HERE / 'experiments' / 'E175_lock.json',
            'e175_classes': _shared('results', E175, 'classes.json'),
            'e173_change_summary': _shared('results', E173, 'part_change_summary.csv'),
            'e173_lock': H.HERE / 'experiments' / 'E173_lock.json',
            'e179_classes': _shared('results', E179, 'classes.json'),
            'remy_frames_files': _shared('data', 'remy_per_roi', 'source', 'files.csv')}


CODE_FILES: Tuple[str, ...] = (SCRIPT, 'experiments/E180_step0.py', 'experiments/E178_additive_term_pulses.py',
                               'experiments/E175_flies_pulse_stages.py', 'experiments/E196_input_pulse_windows.py',
                               'experiments/E179_fall_form.py', 'experiments/E135_antennal_lobe_dendrites.py',
                               'experiments/E136_stage_population_fit.py', 'kcq/stage_readings.py',
                               'kcq/population_fit.py')


def step1_written() -> List[str]:
    """Any step-1 output already in results/ (the final lock comes before them)."""
    return sorted(str(p) for pat in ('step1*',) for p in out_dir().glob(pat))


def lock_draft(log=print) -> dict:
    """The draft lock: the entry's definitions, the code's draft choices, OPEN_POINTS (each with its options and what
    each means), the quoted numbers' checks, the identities, the holds, the files it rests on (sha256) and the code's
    commits. 'status' is 'draft': no term is read under it."""
    P = _P()
    inputs = rests_on()
    missing = [k for k, p in inputs.items() if not Path(p).exists()]
    if missing:
        raise FileNotFoundError(f'the lock rests on files not on hand: {missing}')
    rec = dict(experiment=EXPERIMENT, part='lock', status='draft', script=SCRIPT, entry=ENTRY, planner=PLANNER,
               spec_note=SPEC_NOTE, canonical_name=CANONICAL_NAME, panel=PANEL,
               definitions=definitions(), implementation=implementation(),
               al_cells={k: {kk: vv for kk, vv in v.items()} for k, v in al_cells().items()},
               cells=[cell_key(*c) for c in cells_of_record()],
               identities=dict(
                   i=("the port with no term returns E180's step-0 saved values exactly: its cells " +
                      ', '.join(E180_CELLS) + " (step0.csv's PN dendrite errors and pn_inhadd, pn_inhsc, "
                      "pn_spont_mean per window, half and wiring; step0_boutons.csv's rows with and without the "
                      "kernel per wiring), bit for bit; beside, the traces against E180's port_traces and each term "
                      "at size 0 against no term bit for bit, and the fitted antennal lobe against E178's "
                      "step0.csv 'base-fitted' rows"),
                   ii=("E196's reader on the flies' window tables returns E196's windows.json: responders kept "
                       "0.7738 with its halves, interval and the flies' rates (within 1e-12); the index where the "
                       "saved windows allow it (OPEN_POINTS flies_index)"),
                   iii="the time constant from the boutons' frames: not read before its rule is ruled (tau_frames)"),
               open_points=[dict(p) for p in OPEN_POINTS], quoted_checks=[dict(q) for q in QUOTED_CHECKS],
               holds=list(HOLDS), concentrations=dict(megamat='10^-3'),
               rests_on={k: P._file_entry(p) for k, p in inputs.items()},
               code_files={f: P._file_entry(H.HERE / f) for f in CODE_FILES},
               commits=P._commits(), host=P._host(), time=P._now())
    rec['sha256'] = P._lock_sha(rec)
    log(f"E205 draft lock: {len(rec['cells'])} cells, {len(OPEN_POINTS)} open points, sha256 {rec['sha256']}")
    return rec


def part_lock(log=print) -> dict:
    """Writes the draft lock to experiments/E205_lock.json and results/E205_pn_stage_fall/lock_draft.json, the same
    bytes; refuses once a step-1 output exists or once the committed lock is final. Then commit the copy."""
    P = _P()
    if LOCK_COPY.exists() and json.loads(LOCK_COPY.read_text()).get('status') == 'final':
        raise RuntimeError(f'{LOCK_COPY.name} is final: the draft is not rewritten')
    found = step1_written()
    if found:
        raise PermissionError(f'step-1 outputs exist ({found[:3]}): the lock comes first')
    rec = lock_draft(log)
    txt = json.dumps(P._jsonable(rec), indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    P._put(out_dir() / LOCK_DRAFT_NAME, lambda q: q.write_text(txt))
    log(f'wrote {LOCK_COPY} and {out_dir() / LOCK_DRAFT_NAME}; commit {LOCK_COPY.name}')
    return rec


def require_lock_final() -> dict:
    """The committed final lock (status 'final', committed with no change, its sha256 its contents', the same bytes
    as results/.../lock.json, with the planner's rulings on every open point): PermissionError before."""
    P, R = _P(), _R()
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
    ruled = set((lock.get('rulings') or {}))
    want = {p['id'] for p in OPEN_POINTS}
    if want - ruled:
        raise PermissionError(f'open points not ruled: {sorted(want - ruled)}')
    return lock


# ---------------------------------------------------------------------------
# step 0: the identities

def e180_rows_of(stage, al: Mapping, wins: Mapping[str, pd.DataFrame], flies, Fm, lock134, bflies
                 ) -> Tuple[List[dict], List[dict]]:
    """E180's step-0 rows of a cell without a form from given windows (its `read_cell` on them): the PN dendrite rows
    (`pn_dendrite_rows`) and the bouton rows with and without the kernel on the eight wirings (`bouton_readings`)."""
    S0 = _S0()
    from experiments import E136_stage_population_fit as F
    c = S0.cells()[al['e180_cell']] if al.get('e180_cell') else dict(
        name=al['name'], form='', kind='', value=None, term=al['term'], gain=1.0, pn_kws=al['pn_kws'])
    rows = S0.pn_dendrite_rows(stage, c, wins, flies, Fm, lock134)
    brows = []
    for kernel in (False, True):
        pm = S0.pre_settled_mean(wins, kernel)
        for w in F.WIRINGS:
            r = S0.bouton_readings(wins, w, kernel, bflies)
            r.pop('_entries', None)
            brows.append(dict(cell=c['name'], start='', form=c['form'], kind=c['kind'], value=c['value'],
                              term=c['term'], gain=c['gain'], pre_settled_mean=pm, **r))
    return rows, brows


def compare_rows(mine: pd.DataFrame, theirs: pd.DataFrame, keys: Sequence[str], what: str,
                 tol: float = IDENTITY_TOL) -> pd.DataFrame:
    """Every value column the two tables share, row by row on `keys`: numbers within `tol` (0: bit for bit), others as
    strings; a row missing on either side is 'missing'."""
    def norm(x):
        x = x.copy()
        for k in keys:
            x[k] = x[k].astype(str).replace({'nan': '', 'None': ''})
        return x.set_index(list(keys))
    a, b = norm(mine), norm(theirs)
    cols = [c for c in b.columns if c in a.columns]
    out = []
    for k in sorted(set(a.index) | set(b.index), key=str):
        if k not in a.index or k not in b.index:
            out.append(dict(identity=what, key=str(k), column='*', mine=None, theirs=None, abs_diff=np.nan,
                            equal=False, status='missing'))
            continue
        ra, rb = a.loc[k], b.loc[k]
        if isinstance(ra, pd.DataFrame) or isinstance(rb, pd.DataFrame):
            raise ValueError(f'{what}: duplicate rows at {k}')
        for c in cols:
            x, y = ra[c], rb[c]
            try:
                fx, fy = float(x), float(y)
                num = not isinstance(x, (bool, np.bool_)) and not isinstance(y, (bool, np.bool_))
            except (TypeError, ValueError):
                num = False
            if num:
                both_nan = np.isnan(fx) and np.isnan(fy)
                d = 0.0 if both_nan else abs(fx - fy)
                eq = bool(both_nan or (d <= tol if tol > 0 else fx == fy))
                out.append(dict(identity=what, key=str(k), column=c, mine=fx, theirs=fy, abs_diff=d, equal=eq,
                                status='compared'))
            else:
                # empty, None and NaN alike (a cell without a form writes '' or None, the CSV reads NaN)
                sx, sy = (('' if str(v).lower() in ('', 'nan', 'none') else str(v).lower()) for v in (x, y))
                out.append(dict(identity=what, key=str(k), column=c, mine=sx, theirs=sy,
                                abs_diff=0.0 if sx == sy else np.inf, equal=sx == sy, status='compared'))
    return pd.DataFrame(out)


def summarize_identity(tab: pd.DataFrame) -> dict:
    out = {}
    for ident, g in tab.groupby('identity', sort=True):
        num = pd.to_numeric(g['abs_diff'], errors='coerce')
        out[ident] = dict(n=int(len(g)), n_missing=int((g['status'] != 'compared').sum()),
                          n_unequal=int((~g['equal'].astype(bool)).sum()),
                          max_abs_diff=float(num.max()) if num.notna().any() else None,
                          holds=bool(len(g) and (g['status'] == 'compared').all() and g['equal'].astype(bool).all()))
    return out


def identity_port(log=print, tag: str = '') -> dict:
    """Identity (i), with no term read: the port (`term_traces` with no term) on E178's step-0 stage against E180's
    step-0 saved values (`E180_CELLS`: step0.csv and step0_boutons.csv, bit for bit) and, beside, against E180's own
    `port_traces` (bit for bit), each term at size 0 against no term (bit for bit), and the fitted antennal lobe
    against E178's step0.csv rows of 'base-fitted' (bit for bit). Writes identity_port.csv and identity_port.json
    (with `tag`, identity_port_<tag>.*), with numpy's kernels in use (`numpy_kernels`)."""
    P, S0, R, M = _P(), _S0(), _R(), _M178()
    from experiments import E136_stage_population_fit as F
    t0 = time.time()
    lock134 = R.require_lock()
    als = al_cells()
    by_cell = {v['e180_cell']: v for v in als.values() if v.get('e180_cell')}
    s0 = S0.cells()
    rows: List[pd.DataFrame] = []
    tr: List[dict] = []
    mine_d, mine_b = [], []
    with P.e136() as Fm:
        stage, srec = M.step0_stage(log)
        flies = {half: Fm.Flies(half, ('pn_dendrite',)) for half in S0.STEP0_HALVES}
        bflies = R.FlyCache()
        for name in E180_CELLS:
            al = by_cell.get(name) or dict(name=name, e180_cell=name, pn_kws=s0[name]['pn_kws'],
                                           term=s0[name]['term'])
            full, t = term_traces(stage, al, NO_TERM)
            theirs, _ = S0.port_traces(stage, s0[name])
            tr.append(dict(identity='i_traces_e180', key=name, column='pn_traces', mine=None, theirs=None,
                           abs_diff=float(np.abs(full - theirs).max()) if full.shape == theirs.shape else np.inf,
                           equal=bool(full.shape == theirs.shape and np.array_equal(full, theirs)),
                           status='compared'))
            del theirs
            for kind in TERMS:
                a, _ = term_traces(stage, al, Term(kind, tau=TAUS_S[0], sub=0.0, gain=0.0))
                tr.append(dict(identity='i_size0', key=f'{name}:{kind}', column='pn_traces', mine=None, theirs=None,
                               abs_diff=float(np.abs(a - full).max()), equal=bool(np.array_equal(a, full)),
                               status='compared'))
                del a
            wins = e180_windows(stage, al, full, t)
            del full
            d, b = e180_rows_of(stage, al, wins, flies, Fm, lock134, bflies)
            mine_d += d
            mine_b += b
            log(f'identity (i): {name} read ({time.time() - t0:.0f} s)')
        fal = als['fitted']
        full, t = term_traces(stage, fal, NO_TERM)
        fw = e180_windows(stage, fal, full, t)
        del full
        fd = S0.pn_dendrite_rows(stage, dict(name='base-fitted', form='', kind='', value=None, term=fal['term'],
                                             gain=None, pn_kws=fal['pn_kws']), fw, flies, Fm, lock134)
        log(f'identity (i): the fitted antennal lobe read ({time.time() - t0:.0f} s)')
    s0d = read_exact(_shared('results', E180, 'step0.csv'))
    s0b = read_exact(_shared('results', E180, 'step0_boutons.csv'))
    s0d = s0d[s0d['cell'].isin(E180_CELLS)]
    s0b = s0b[s0b['cell'].isin(E180_CELLS)]
    md = pd.DataFrame(mine_d)
    rows.append(compare_rows(md[['cell', 'window', 'half', 'wiring'] + list(E180_DENDRITE_COLUMNS)],
                             s0d[['cell', 'window', 'half', 'wiring'] + list(E180_DENDRITE_COLUMNS)],
                             ['cell', 'window', 'half', 'wiring'], 'i_e180_dendrites'))
    mb = pd.DataFrame(mine_b)
    bcols = [c for c in s0b.columns if c not in ('start',)]
    rows.append(compare_rows(mb[[c for c in bcols if c in mb.columns]], s0b[bcols], ['cell', 'kernel', 'wiring'],
                             'i_e180_boutons'))
    e178 = read_exact(_shared('results', E178, 'step0.csv'))
    e178 = e178[e178['point'] == 'base-fitted'].rename(columns={'point': 'cell'})
    fdd = pd.DataFrame(fd)[['cell', 'window', 'half', 'wiring', 'pn_dendrite', 'pn_inhadd', 'pn_inhsc',
                            'pn_spont_mean']]
    rows.append(compare_rows(fdd, e178[list(fdd.columns)], ['cell', 'window', 'half', 'wiring'], 'i_e178_fitted'))
    rows.append(pd.DataFrame(tr))
    tab = pd.concat(rows, ignore_index=True)
    summ = summarize_identity(tab)
    of_record = ('i_e180_dendrites', 'i_e180_boutons')
    rec = dict(part='identity_port', script=SCRIPT, exact=bool(all(summ.get(k, {}).get('holds') for k in of_record)),
               beside_exact=bool(all(v['holds'] for k, v in summ.items() if k not in of_record)), summary=summ,
               cells=list(E180_CELLS), stage_identity=srec.get('identity'), numpy_kernels=numpy_kernels(), tag=tag,
               e180_step0=P._file_entry(_shared('results', E180, 'step0.csv')),
               e180_step0_boutons=P._file_entry(_shared('results', E180, 'step0_boutons.csv')),
               e178_step0=P._file_entry(_shared('results', E178, 'step0.csv')),
               host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
    tab.to_csv(out_dir() / f"{_tagged('identity_port', tag)}.csv", index=False)
    P._write_json(out_dir() / f"{_tagged('identity_port', tag)}.json", rec)
    log(f"identity (i): exact {rec['exact']}, beside {rec['beside_exact']}: {json.dumps(P._jsonable(summ))}")
    return rec


def identity_reader(log=print, tag: str = '') -> dict:
    """Identity (ii): E196's reader on the flies' window tables (`flies_windows`, trial means) against E196's
    windows.json (stage pn_dendrite): responders kept, its halves, its interval over E196's resamples and the flies'
    rates, within READER_TOL; the index where E179's folds can read the saved windows (they cannot: trial means only,
    OPEN_POINTS 'flies_index'), with its saved values and the quoted numbers recorded; beside (OPEN_POINTS 'glomeruli',
    option b), the kept on E135's 28 shared glomeruli. Writes identity_reader.json (identity_reader_<tag>.json)."""
    P = _P()
    t0 = time.time()
    saved = json.loads(_shared('results', E196, 'windows.json').read_text())['stages']['pn_dendrite']
    fw = flies_windows()
    flies = sorted(fw)
    wt = read_exact(windows_path())
    n_orn = int(wt[wt['stage'] == 'orn']['fly'].nunique())
    draws = boot_draws_dendrites(n_orn, len(flies))
    rd = dendrite_reader(as_trial_means(fw), flies, draws, index=False)
    sk = saved['kept']
    checks = dict(
        flies=dict(mine=flies, saved=list(saved['flies']), equal=flies == list(saved['flies'])),
        halves=dict(mine=rd['halves'], saved=saved['halves'], equal=rd['halves'] == saved['halves']))
    pairs = [('kept', rd['kept'], sk['late_over_early']), ('kept_lo', rd['kept_record'].get('lo'), sk['lo']),
             ('kept_hi', rd['kept_record'].get('hi'), sk['hi']),
             ('kept_fit', rd['kept_halves']['fit'], saved['kept_halves']['fit']),
             ('kept_held', rd['kept_halves']['held'], saved['kept_halves']['held'])]
    for i, (a, b) in enumerate(zip(rd['kept_record'].get('rates_early', []), sk['rates_early'])):
        pairs.append((f'rate_early_{flies[i]}', a, b))
    for i, (a, b) in enumerate(zip(rd['kept_record'].get('rates_late', []), sk['rates_late'])):
        pairs.append((f'rate_late_{flies[i]}', a, b))
    vals = {}
    for k, a, b in pairs:
        d = abs(float(a) - float(b))
        vals[k] = dict(mine=float(a), saved=float(b), abs_diff=d, within=bool(d <= READER_TOL))
    quoted = {k: dict(quoted=v, saved=s, within=bool(abs(v - s) <= QUOTED_TOL)) for k, v, s in (
        ('kept', QUOTED['kept'], sk['late_over_early']), ('kept_fit', QUOTED['kept_fit'], saved['kept_halves']['fit']),
        ('kept_held', QUOTED['kept_held'], saved['kept_halves']['held']), ('kept_lo', QUOTED['kept_lo'], sk['lo']),
        ('kept_hi', QUOTED['kept_hi'], sk['hi']), ('index', QUOTED['index'], saved['form']['index']),
        ('index_fit', QUOTED['index_fit'], saved['form']['halves']['fit']),
        ('index_held', QUOTED['index_held'], saved['form']['halves']['held']),
        ('index_lo', QUOTED['index_lo'], saved['form']['lo']), ('index_hi', QUOTED['index_hi'], saved['form']['hi']))}
    consts = dict(FLIES_KEPT=(FLIES_KEPT, sk['late_over_early']), FLIES_INDEX=(FLIES_INDEX, saved['form']['index']),
                  KEPT_INTERVAL=(list(KEPT_INTERVAL), [sk['lo'], sk['hi']]),
                  INDEX_INTERVAL=(list(INDEX_INTERVAL), [saved['form']['lo'], saved['form']['hi']]),
                  HALVES_KEPT=(HALVES_KEPT, saved['kept_halves']), HALVES_INDEX=(HALVES_INDEX, saved['form']['halves']))
    consts_ok = {k: bool(json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)) for k, (a, b) in
                 consts.items()}
    n_rep = max(int(np.nanmax(x['n_read'])) for x in fw.values())
    index = dict(status='not read', why=("E179's form index (E196's form_reading) reads folds of the repeats: each "
                                         "repeat's early response as the strength, the others' means as the reads. "
                                         "window_tables.csv holds each pair's trial means over its read repeats "
                                         f"({n_rep} at most), not the repeats; E196 read them from Tom's traces "
                                         "(its stage_windows, Tom/2p_data/analysis_intermediates/<fly>/<recording>/"
                                         "best_plane_traces.parquet) and saved no per-repeat window values"),
                 saved=dict(index=saved['form']['index'], halves=saved['form']['halves'], lo=saved['form']['lo'],
                            hi=saved['form']['hi']))
    from experiments import E135_antennal_lobe_dendrites as AL
    gl28 = AL.shared_glomeruli(check=False)
    fw28 = flies_windows(glomeruli=gl28)
    r28 = dendrite_reader(as_trial_means(fw28), sorted(fw28), draws, index=False)
    beside28 = dict(kept=r28['kept'], kept_halves=r28['kept_halves'], kept_lo=r28['kept_record'].get('lo'),
                    kept_hi=r28['kept_record'].get('hi'), glomeruli=list(gl28),
                    pairs_read=int(sum(int((x['n_read'] > 0).sum()) for x in fw28.values())),
                    pairs_read_all=int(sum(int((x['n_read'] > 0).sum()) for x in fw.values())),
                    note="OPEN_POINTS 'glomeruli' option b: the flies on the model's 28 shared glomeruli (VA4 out); "
                         'not an identity of record')
    kept_ok = bool(checks['flies']['equal'] and checks['halves']['equal'] and all(v['within'] for v in vals.values()))
    rec = dict(part='identity_reader', script=SCRIPT, kept_exact=kept_ok, index=index, values=vals, checks=checks,
               quoted=quoted, constants=consts_ok, beside_shared28=beside28,
               verdict=('the kept returns E196\'s exactly; the index cannot be read from the saved windows '
                        '(OPEN_POINTS flies_index)' if kept_ok else "the kept does not return E196's"),
               numpy_kernels=numpy_kernels(), tag=tag, windows=P._file_entry(windows_path()),
               e196_windows=P._file_entry(_shared('results', E196, 'windows.json')),
               host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
    P._write_json(out_dir() / f"{_tagged('identity_reader', tag)}.json", rec)
    log(f"identity (ii): kept {rd['kept']:.10f} (E196 {sk['late_over_early']:.10f}), halves {rd['kept_halves']}, "
        f"exact {kept_ok}; index {index['status']}; on the 28 shared: kept {beside28['kept']:.4f}")
    return rec


def part_identity(log=print, tag: str = '') -> dict:
    """Step 0's identities (i) and (ii) (no term read, no size solved); provenance_identity.json (with `tag`, the
    outputs' names carry it: e.g. 'x86v3' for a run under NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL')."""
    P = _P()
    ii = identity_reader(log, tag)
    i = identity_port(log, tag)
    from experiments import E134_population_baseline as B
    P._write_json(out_dir() / f"{_tagged('provenance_identity', tag)}.json", dict(
        part='identity', script=SCRIPT, model=H.model_provenance(orn_deltas=B.panel_input('megamat')),
        numpy_kernels=numpy_kernels(), tag=tag, host=P._host(), time=P._now(), **P._commits()))
    return dict(port=i, reader=ii)


# ---------------------------------------------------------------------------
# step 1 (refused until the lock is final)

def read_cell(stage, al: Mapping, term: Term, flies, Fm, lock134, bflies) -> dict:
    """One cell's PN stage readings beside the dendrite read: E180's PN dendrite rows (the error over 0 to 3 s, the
    held-out half, the mean over the eight wirings; part 4) and its bouton rows (no kernel; part 3), per wiring."""
    from experiments import E136_stage_population_fit as F
    S0 = _S0()
    full, t = term_traces(stage, al, term)
    wins = e180_windows(stage, al, full, t)
    del full
    c = dict(name=cell_key(al['name'], term.kind, term.tau), form=term.kind, kind=term.kind, value=None,
             term=al['term'], gain=None, pn_kws=al['pn_kws'])
    drows = S0.pn_dendrite_rows(stage, c, wins, flies, Fm, lock134)
    err = S0.pn_errors_of(pd.DataFrame(drows), F.WIRINGS, half='held', window='to3')
    boutons = {}
    for w in F.WIRINGS:
        r = S0.bouton_readings(wins, w, False, bflies)
        boutons[w] = dict(ratio=r.get('ratio'), index=r.get('index'), status=r.get('status'))
    return dict(dendrite_error=err.get(c['name'], np.nan), boutons=boutons, dendrite_rows=drows)


def part_step1(log=print) -> dict:
    """Step 1 under the final lock (refused before it): per antennal lobe its cell without a term and its 20 + beside
    cells; per cell the sizes solved on the fit half (`solve_sizes`), the held-out half's reading, the odor halves
    both ways, the PN stage read as boutons and the dendrites' error (`read_cell`); `passes`; `step1_letter`;
    `step2_gate` on E204's letter. step1_cells.csv, step1.json."""
    lock = require_lock_final()
    P, S0, R, M = _P(), _S0(), _R(), _M178()
    from experiments import E135_antennal_lobe_dendrites as AL
    t0 = time.time()
    lock134 = R.require_lock()
    als = al_cells()
    fw = flies_windows()
    keep = AL.shared_glomeruli(check=False)
    sd = residual_sds()
    halves = _E196().stage_halves(sorted(fw))
    oh = odor_halves()
    results, passing, errs = {}, {}, {}
    with P.e136() as Fm:
        stage, _ = M.step0_stage(log)
        flies = {half: Fm.Flies(half, ('pn_dendrite',)) for half in S0.STEP0_HALVES}
        bflies = R.FlyCache()
        for al_name in ALS:
            al = als[al_name]
            dr = DendriteRead(stage, al, fw, keep, sd)
            own = read_cell(stage, al, NO_TERM, flies, Fm, lock134, bflies)
            results[al_name] = dict(own=dict(dendrite_error=own['dendrite_error'], boutons=own['boutons'],
                                             dendrites=dr(NO_TERM, halves['held'])))
            for kind in TERMS:
                for tau in TAUS_S:
                    key = cell_key(al_name, kind, tau)
                    term = Term(kind, tau)
                    fit = lambda tm, odors=None: dr(tm, halves['fit'], odors)
                    sz = solve_sizes(fit, term)
                    tm = sized(term, sz)
                    held = dr(tm, halves['held']) if np.isfinite(tm.sub) and np.isfinite(tm.gain) else {}
                    ways = {}
                    for a, b in (('A', 'B'), ('B', 'A')):
                        sa = solve_sizes(lambda x, o=oh[a]: dr(x, halves['fit'], o), term)
                        ta = sized(term, sa)
                        ways[f'{a}_to_{b}'] = dr(ta, halves['held'], oh[b]) if np.isfinite(ta.sub) and \
                            np.isfinite(ta.gain) else dict(kept=np.nan, index=np.nan)
                    pc = read_cell(stage, al, tm, flies, Fm, lock134, bflies)
                    pr = passes(part_held(held.get('kept', np.nan), held.get('index', np.nan)),
                                part_odors({k: dict(kept=v.get('kept'), index=v.get('index')) for k, v in
                                            ways.items()}),
                                part_boutons(own['boutons'], pc['boutons']),
                                part_dendrites(pc['dendrite_error'], own['dendrite_error']))
                    results[al_name][key] = dict(sizes=sz, held=held, odors=ways, passes=pr,
                                                 dendrite_error=pc['dendrite_error'])
                    if al_name in AL_OF_RECORD:
                        passing[key] = pr['passes']
                        errs[key] = pc['dendrite_error']
                    log(f"step1 {key}: sizes {sz.get('sub')}, {sz.get('gain')}; passes {pr['passes']} "
                        f"({pr['failed']}) ({time.time() - t0:.0f} s)")
    letter = step1_letter(True, passing)
    gate = step2_gate(letter.get('passing', []), e204_letter(), errs) if letter['letter'] is None else None
    rec = dict(part='step1', script=SCRIPT, lock_sha256=lock['sha256'], letter=letter, gate=gate, passing=passing,
               results=results, host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
    P._write_json(out_dir() / 'step1.json', rec)
    rows = [dict(al=a, cell=k, passes=v['passes']['passes'], failed=','.join(v['passes']['failed']),
                 sub=v['sizes'].get('sub'), gain=v['sizes'].get('gain'), dendrite_error=v['dendrite_error'])
            for a, r in results.items() for k, v in r.items() if k != 'own']
    pd.DataFrame(rows).to_csv(out_dir() / 'step1_cells.csv', index=False)
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'step1'))
    ap.add_argument('--tag', default='', help="the identity outputs' tag (e.g. x86v3, numpy's kernels named)")
    a = ap.parse_args(argv)
    if a.part == 'identity':
        part_identity(tag=a.tag)
    else:
        {'lock': part_lock, 'step1': part_step1}[a.part]()


if __name__ == '__main__':
    main()
