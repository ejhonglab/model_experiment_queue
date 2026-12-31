#!/usr/bin/env python3
"""E208, the feedforward gains by glomerulus fitted from the fitted model with the antennal lobe's connections with LNs and
the search of APL's gains, forms and output curve. The entry (planned by a Fable subagent, claude-fable-5-2, spawned from
viki 2026-12-31 11:43, on Tom's words of about 11:29 and 12:05 that day) is item 2 of the shared directory's
experiment_priorities.md; the lock (experiments/E208_lock.json) holds its text, the design as numbers, the constants, the
profiles and every choice that the code makes where the entry leaves one.

- The base is the fitted model (E136's A1), both response counts of its own saved run held in every read (E139's hold); its
  breadth weighting is taken again from its own run without APL where step 0's rule keeps that.
- What is free is a registry (`Site`): a name, its parameters, their range and how they enter a read: the claw x bouton
  matrix ('wiring'), the table of PN rates ('pn': experiments/E208_antennal_lobe_terms.py, through olfsysm's `pn_rates`),
  olfsysm's own parameters ('model'), the start's scales ('start'), E190's weights to and from APL ('apl'), the breadth's
  exponent ('breadth'), the curve of APL's output ('map'), or a power of a measured profile on a site's 36 gains ('power').
- A form of APL (`Form`) is its units with any map, on the base in force.
- The loss is megamat's stage error on strength (E139's measure) on the hemibrain's wiring and one re-draw (real, M1)
  against the fit half of the flies; the fits are E190's repeated steps, by import, on maps read on the hemibrain's wiring.

The steps (the lock's budgets; `reads_per_step`): 0 identities, the base with its breadth taken again, the cells' starts,
the folds' bases; 1 ten few-number fits; 2 free gains under one APL, linear and from a nonlinear start; 3 the same in a local
form, two more behind a gate; 4 the tests of at most four points; 5 at most two candidates. `Flow` goes through them.

Parts (CLI `--part`): lock [--final]; amend; copy-lock; identity [--which ...]; advance (no simulation: lists what the
reads that are in allow; run it whenever a lane runs dry); read --lane <host>-<n> [--reverse] [--what ...]
[--max-rss-gb G] (claims, resumable, exit 75 to be restarted); list; score; variants.

Outputs: results/E208_feedforward_glomerulus_gains/ (lock.json, identity.json, profiles/, read_list.csv,
reads_<host>_<lane>.csv, provenance_*.json, claims/, entries/, map_predictions.json, fits.json, gates.json, score.json,
score_*.csv, variants.csv); runs in outputs/E208.../read/ and the archive's data/model_outputs/E208.../read/ (E134's
step-3 layout, with <tag>_params.csv and <tag>_factors, _boutons, _pn_table and _unit_potentials.parquet beside).

Usage (from the repository root):
    PY="nice -n 10 ./venv/bin/python -u -m experiments.E208_feedforward_glomerulus_gains"
    export OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 MALLOC_ARENA_MAX=4
    $PY --part copy-lock
    $PY --part identity
    $PY --part advance
    $PY --part read --lane <host>-<n> [--reverse]
    $PY --part score
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as N
from experiments import E192_fitted_gains_panels as Q
from experiments import E208_antennal_lobe_terms as L8
from kcq import apl_units as AU
from kcq import harness as H

EXPERIMENT = 'E208_feedforward_glomerulus_gains'
SCRIPT = 'experiments/E208_feedforward_glomerulus_gains.py'
LOCK_COPY = H.HERE / 'experiments' / 'E208_lock.json'
LOCK_NAME = 'lock.json'
PANEL = 'megamat'
V2, APL16, MIXTURES = 'validation2', 'apl16', 'mixtures'
PANELS: Tuple[str, ...] = (V2, APL16, MIXTURES)
FITTED = 'A1'                                           # the fitted model, this experiment's base (E136's A1)
BASE_NAME = Q.FITTED_NAME                               # 'A1-base', its name in E136's score functions
S_WIRINGS, T_WIRINGS, ALL_WIRINGS = M.S_WIRINGS, M.T_WIRINGS, M.ALL_WIRINGS
FIT_WIRINGS: Tuple[str, ...] = M.MAP_WIRINGS            # ('real', 'M1'): the hemibrain and one re-draw
MAP_WIRINGS: Tuple[str, ...] = ('real',)                # the maps' reads: the hemibrain alone
OTHER_WIRINGS: Tuple[str, ...] = tuple(w for w in S_WIRINGS if w not in FIT_WIRINGS)        # P1, P2
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0


# ---------------------------------------------------------------------------
# the standing bars (the lock records them; the design's gates are the lock's own)

BAR = 0.063                                             # the megamat stage error's (Tom, 2026-12-20)
SE_TIMES = M.SE_TIMES
KEEP_SHARE = 0.5
DRAWS_BEATEN = 4
MEASURED_P = 0.05
N_RHO_PERMS = 10_000
SEED = 208
HOLD_TOL = 0.005                                        # E136's: a response rate further from its target is not held


# ---------------------------------------------------------------------------
# the sites: a registry. A site's parameters are read by the fits, the tests, the lanes and the score through it alone

SITE_K, SITE_P = 'pnkc', 'ornpn'
APL_SITES: Tuple[str, ...] = M.SITES
GAIN_SITES: Tuple[str, ...] = (SITE_K, SITE_P) + APL_SITES
S_MAX = M.S_MAX                                         # ln 4: a quarter to four times
ENTERS: Tuple[str, ...] = ('wiring', 'pn', 'model', 'start', 'apl', 'breadth', 'map', 'power')
MAP_KEYS: Tuple[str, ...] = ('n', 'invceiling', 'thr')


@dataclass(frozen=True)
class Site:
    """A place in the model where a read may carry parameters.

    Attributes:
        name: ASCII letters and digits (it goes into labels and file names).
        words: what one parameter is, in plain English.
        enters: how the parameters enter a read (ENTERS, the module docstring).
        key: what they set there: a field of `LobeTerms` ('pn'), a model kwarg ('model'), a parameter of the start
            ('start'), a number of the curve (MAP_KEYS), the site whose gains follow the profile ('power').
        params: the parameters' names, one gain a glomerulus for a site `by_glomerulus`; their number is the site's.
        link: 'factor' (a parameter multiplies, its coordinate the natural log, 1 where nothing is changed) or 'value' (the
            coordinate itself, 0 where nothing is changed).
        bounds: the coordinate's range, 0 inside it; for the curve's numbers the range of the number itself (the exponent's
            log), from which the form's own is taken (`bounds_in`).
        by_glomerulus: whether the deals to other glomeruli move its parameters.
        multiplier: (coordinates by parameter) -> the free step's multiplier that gives E190's dose, ValueError where it
            has none; None: the free step is taken as solved.
    """
    name: str
    words: str
    enters: str
    params: Callable[[], Sequence[str]]
    key: str = ''
    link: str = 'factor'
    bounds: Tuple[float, float] = (-S_MAX, S_MAX)
    by_glomerulus: bool = True
    multiplier: Optional[Callable[[Mapping[str, float]], float]] = None

    def bounds_in(self, form: str) -> Tuple[float, float]:
        """The coordinate's range in a form of APL: 0 is the form's own setting."""
        if self.enters != 'map':
            return self.bounds
        c = form_of(form).settings
        if c is None:
            raise ValueError(f'{form}: {self.name} sets a curve, and this form has none')
        own = {'n': float(np.log(c['n'])), 'invceiling': 1.0 / c['ceiling'], 'thr': c['thr']}[self.key]
        return self.bounds[0] - own, self.bounds[1] - own

    def scale_in(self, form: str) -> float:
        """The coordinate per unit of a fit's variable: the fits work in a box of +-ln 4 (E190's), so a parameter's prior
        width is that box at its farther bound; 1 for gains within a quarter to four times."""
        return float(max(abs(b) for b in self.bounds_in(form)) / S_MAX)

    def dose_in(self, form: str) -> float:
        """The coordinate of its map read: a factor of 2 (a half where 2 leaves the range); for a value half the way to the
        farther end of its range (the upper of two)."""
        lo, hi = self.bounds_in(form)
        if self.link == 'factor':
            return float(np.log(2.0)) if np.log(2.0) <= hi + 1e-12 else -float(np.log(2.0))
        return (hi if hi >= -lo - 1e-12 else lo) / 2.0

    def value(self, c: float) -> float:
        return float(np.exp(float(c))) if self.link == 'factor' else float(c)

    def values(self, coords: Mapping[str, float]) -> Dict[str, float]:
        """The parameters' values of coordinates by parameter (exactly 1, or 0, at a coordinate of 0)."""
        return {str(p): self.value(c) for p, c in dict(coords).items()}

    def record(self) -> dict:
        """What the lock records of the site: a site whose record has changed is refused under it."""
        ps = [str(p) for p in self.params()]
        return dict(words=self.words, enters=self.enters, key=self.key, n_params=len(ps), params=ps, link=self.link,
                    bounds=[float(b) for b in self.bounds], by_glomerulus=self.by_glomerulus,
                    scaled_free_step=self.multiplier is not None)


SITES: Dict[str, Site] = {}


def register_site(site: Site) -> Site:
    """Adds a site to the registry. No fit, test, lane or score names a site; the lock's cells do."""
    ok = site.name.isascii() and site.name.isalnum() and site.enters in ENTERS and site.link in ('factor', 'value')
    if not ok or not site.bounds[0] <= 0.0 <= site.bounds[1] or not site.bounds[0] < site.bounds[1]:
        raise ValueError(f'{site}')
    if site.enters == 'apl' and site.name not in APL_SITES or site.enters == 'map' and site.key not in MAP_KEYS or \
            site.enters == 'power' and site.key not in SITES:
        raise ValueError(f'{site.name}: {site.enters} {site.key!r}')
    SITES[site.name] = site
    return site


LN_SITES: Tuple[str, ...] = ('ornlna', 'pnlnshare', 'lnsc', 'lnadd', 'normadd', 'normsc', 'lnornb', 'lnpnq0', 'lnpnq1',
                             'latexc')
CALYX_SITES: Tuple[str, ...] = ('aplboutonsc', 'kckcsc', 'breadthk')
CURVE_SITES: Tuple[str, ...] = ('mapn', 'mapcap', 'mapthr')
POWER_SITES: Dict[str, str] = {f'pow{t}': t for t in (SITE_P, SITE_K) + APL_SITES}
NORM_START = 1017.3029960275284                          # the fitted model's additive term, from which its range is taken
NORM_RANGE = (10.0, 10_000.0)


def _register_sites() -> None:
    def one(name, words, enters, key, param, **kw):
        register_site(Site(name, words, enters, lambda: [param], key, by_glomerulus=False, **kw))
    def ln(x):
        return float(np.log(x))
    register_site(Site(SITE_K, "one factor per glomerulus on the PN->KC weights of every claw fed by that glomerulus's "
                       "boutons, over the claws' mean", 'wiring', free_glomeruli,
                       multiplier=lambda c: dose_multiplier(c, claw_glomeruli())))
    register_site(Site(SITE_P, 'one factor per glomerulus on the drive that its PN reads from its own ORN terminals, over the '
                       "36 glomeruli's mean", 'pn', free_glomeruli, 'gains',
                       multiplier=lambda c: dose_multiplier(c, free_glomeruli())))
    for s in APL_SITES:
        register_site(Site(s, f"E190's site {s}: one factor per glomerulus on the weights to or from APL there, over the "
                           "units' mean", 'apl', free_glomeruli, multiplier=lambda c, s=s: apl_multiplier(s, c)))
    v = dict(link='value')
    one('ornlna', "ORN->LN: a glomerulus's weight in the LN pool's drive is its counted ORN->LN synapses to this power", 'pn',
        'a', 'a', bounds=(0.0, 2.0), **v)
    one('pnlnshare', "PN->LN: the share of the LN pool's drive that is read from the PNs' rates", 'pn', 'phi', 'share',
        bounds=(0.0, 1.0), **v)
    one('lnsc', "LN->LN: a factor on the LN pool's own scale (olfsysm's ln_inhsc)", 'model', 'ln_inhsc', 'x',
        bounds=(-ln(20.0), ln(20.0)))
    one('lnadd', "LN->LN: a factor on the LN pool's own additive term (olfsysm's ln_inhadd)", 'model', 'ln_inhadd', 'x',
        bounds=(-ln(20.0), ln(20.0)))
    one('normadd', "LN->ORN: a factor on the normalization's additive term (olfsysm's pn_inhadd)", 'model', 'pn_inhadd', 'x',
        bounds=(ln(NORM_RANGE[0] / NORM_START), ln(NORM_RANGE[1] / NORM_START)))
    one('normsc', "LN->ORN: a factor on the normalization's scale (olfsysm's pn_inhsc)", 'model', 'pn_inhsc', 'x',
        bounds=(-ln(10.0), ln(10.0)))
    one('lnornb', "LN->ORN: a glomerulus's sensitivity is its counted LN->ORN synapses per ORN to this power", 'pn', 'b', 'b',
        bounds=(0.0, 2.0), **v)
    one('lnpnq0', "LN->PN: the size of the lateral signal's subtraction, the same for every glomerulus, as a share of the "
        "lock's largest", 'pn', 'q0', 'share', bounds=(0.0, 1.0), **v)
    one('lnpnq1', "LN->PN: the size of the part of the subtraction that follows the counted LN->PN synapses per PN, as a "
        "share of the lock's largest", 'pn', 'q1', 'share', bounds=(0.0, 1.0), **v)
    one('latexc', "lateral excitation: the share of the other glomeruli's mean input added to a PN's drive", 'pn', 'x', 'x',
        bounds=(0.0, 0.5), **v)
    one('aplboutonsc', "a factor on the fitted model's APL->bouton scale", 'start', 'wAPLPN_scale', 'x')
    one('kckcsc', "a factor on the fitted model's KC-KC scale", 'start', 'wKCKC_scale', 'x')
    one('breadthk', "the exponent of the breadth weighting of the APL->KC weights, added to the base's 2", 'breadth', '', 'k',
        bounds=(-2.0, 0.0), **v)
    of = "of the curve from APL's potential to its inhibition"
    one('mapn', f"the exponent {of}, a factor on the form's own", 'map', 'n', 'n', bounds=(ln(0.5), ln(6.0)))
    one('mapcap', f"1 over the ceiling {of} (in units of its reference), added to the form's own; 0: none", 'map',
        'invceiling', 'invceiling', bounds=(0.0, 0.75), **v)
    one('mapthr', f"the threshold {of} (in units of its reference), added to the form's own", 'map', 'thr', 'thr',
        bounds=(0.0, 0.67), **v)
    for s, t in POWER_SITES.items():
        one(s, f"the power of the measured profile that sets {t}'s 36 gains", 'power', t, 'power',
            bounds=(0.0, 1.5) if t == SITE_P else (-1.0, 1.0), **v)


# ---------------------------------------------------------------------------
# what a read's sites need beside their parameters

@dataclass(frozen=True)
class ReadContext:
    """`profiles`: per gain site the log of its measured profile over its mean, by glomerulus (in an odor fold's read the
    one measured without the fold's odors); `lobe`: the counted profiles and constants of the antennal-lobe terms; `deal`:
    each glomerulus with the one whose values it takes ({}: its own)."""
    profiles: Mapping[str, Mapping[str, float]] = field(default_factory=dict)
    lobe: L8.LobeContext = L8.LobeContext()
    deal: Mapping[str, str] = field(default_factory=dict)


def deal_of(seed: int) -> Dict[str, str]:
    """The deal of a seed: one permutation of the 36 glomeruli (E188's)."""
    free = free_glomeruli()
    return {g: free[i] for g, i in zip(free, M._e188().permutation_of(len(free), int(seed)))}


def context_of(lock: Mapping, fold: Optional[int] = None, seed: Optional[int] = None) -> ReadContext:
    """The context of a listed read under the lock: its fold's profiles, its deal applied to the counted profiles too."""
    pr, lobe = lock['profiles'], lock['lobe']
    prof = {t: (d['all'] if fold is None or 'folds' not in d else d['folds'][int(fold)]) for t, d in pr.items()}
    lc = L8.LobeContext(lobe['counted'], float(lobe['kappa']), float(lobe['q_max']))
    deal = {} if seed is None else deal_of(seed)
    return ReadContext(prof, L8.dealt_context(lc, deal) if deal else lc, deal)


def acting(coords: Mapping[str, Mapping[str, float]], context: ReadContext = ReadContext()) -> Dict[str, Dict[str, float]]:
    """A read's coordinates as the model takes them (pure): each profile's power written out as its site's log-gains, and
    every site by glomerulus dealt."""
    out: Dict[str, Dict[str, float]] = {}
    for s, co in coords.items():
        S = SITES[s]
        to = out.setdefault(S.key if S.enters == 'power' else s, {})
        if S.enters == 'power':
            p = float(co.get('power', 0.0))
            co = {g: p * float(v) for g, v in context.profiles[S.key].items()} if p else {}
        for g, v in co.items():
            to[str(g)] = to.get(str(g), 0.0) + float(v)
    if context.deal:
        out = {s: {g: v.get(h, 0.0) for g, h in context.deal.items()} if SITES[s].by_glomerulus else v
               for s, v in out.items()}
    return out


def over_units(factors: Mapping[str, float], units: Sequence[str]) -> Dict[str, float]:
    """A site's factors by glomerulus divided by their mean over its units (E190's rule; pure), for every glomerulus that
    has a unit, one without a factor at 1 before the division; exactly 1 where every factor is."""
    f = np.array([float(factors.get(str(u), 1.0)) for u in units])
    m = float(f.mean())
    return {str(u): float(factors.get(str(u), 1.0)) / m for u in dict.fromkeys(units)}


# ---------------------------------------------------------------------------
# the forms of APL: any units with any map

APL_UNITS: Dict[str, str] = {'': 'one APL', 'L0': "APL as its arbor's 529 uncoupled units",
                             'G': 'APL as one unit per glomerulus', 'ZQ4': "APL as the calyx's quadrants",
                             'L1': "APL as its arbor's 529 units coupled as E162's 1"}
MAP_WORDS: Dict[str, str] = {'P2': 'the power 2', 'P4': 'the power 4', 'H': 'a release threshold',
                             'S': 'saturating release', N.GAIN: 'the gain (divisive)'}
MAP_WHERE: Dict[str, str] = {'c': 'at the claws', 'b': 'at the boutons', 'cb': 'at the claws and the boutons'}
LIN_ARMS: Tuple[str, ...] = tuple(f'{N.LIN}-{x}' for x in N.SITES)
GAIN_LIN = 'DLIN-b'                                     # a gain at the claws, the curve at the boutons from its linear setting
GAIN_ARM = f'{N.GAIN}-c'                                # E191's gain at the claws, which that is at its start
STEEP_ARM = 'P4-c'
BASE_NAME_RE = re.compile(r'[a-z][a-z0-9]{0,11}')
FORM_RE = re.compile(rf'{FITTED}({BASE_NAME_RE.pattern})?(L0|L1|G|ZQ4)?(?:-(.+))?')


def arm_parts(arm: str) -> Tuple[str, str]:
    """(map, where) of an arm: E191's, or the curve at its linear setting at any site ('LIN-c'; 'DLIN-b' with a gain at the
    claws), from which a fit moves the curve's numbers; (N.LINEAR, '') for a base."""
    if arm in LIN_ARMS:
        return N.LIN, arm.partition('-')[2]
    if arm == GAIN_LIN:
        return N.LIN, 'b'
    m, where = N.parse_arm(arm)
    if m.startswith(N.FROZEN):
        raise ValueError(f'{arm}: a frozen curve is not a form here')
    return m, where


@dataclass(frozen=True)
class Form:
    """A form of APL at the fitted model: its units (APL_UNITS) and its map from APL's activity to its inhibition
    (`arm_parts`), on the fitted model or on the changed base that the lock's design names (`base`, lower case). Its name:
    'A1', 'A1L0', 'A1-P4-c', 'A1bfG-LIN-cb'."""
    units: str = ''
    arm: str = N.LINEAR
    base: str = ''

    def __post_init__(self):
        if self.units not in APL_UNITS or (self.base and not BASE_NAME_RE.fullmatch(self.base)):
            raise ValueError(f'{self}')
        arm_parts(self.arm)

    @property
    def map(self) -> str:
        return arm_parts(self.arm)[0]

    @property
    def where(self) -> str:
        return arm_parts(self.arm)[1]

    @property
    def gain(self) -> bool:
        """Whether APL divides the claws' or the boutons' drive (E191's gain; held with its wider bracket)."""
        return self.arm == GAIN_LIN or self.map == N.GAIN

    @property
    def name(self) -> str:
        return f'{FITTED}{self.base}{self.units}' + ('' if self.arm == N.LINEAR else f'-{self.arm}')

    @property
    def linear(self) -> str:
        """The same units on the same base with no map: its name."""
        return Form(self.units, base=self.base).name

    @property
    def settings(self) -> Optional[Dict[str, float]]:
        """The curve's own exponent, ceiling and threshold (in units of the reference); None where it is no curve."""
        if self.map == N.LIN:
            return dict(n=1.0, ceiling=float('inf'), thr=0.0)
        c = N.ALL_CURVES.get(self.map)
        return None if c is None else {k: float(c[k]) for k in ('n', 'ceiling', 'thr')}

    @property
    def words(self) -> str:
        m, c = self.map, self.settings
        text = ', linear' if m == N.LINEAR else f', {MAP_WORDS[m]} {MAP_WHERE[self.where]}' if m in MAP_WORDS else \
            f", a curve of exponent {c['n']:g}, ceiling {c['ceiling']:.3g} and threshold {c['thr']:g} {MAP_WHERE[self.where]}"
        return APL_UNITS[self.units] + text + (' beside a gain (divisive) at the claws' if self.arm == GAIN_LIN else '') + \
            (f', on the changed base {self.base}' if self.base else '')


def form_of(name: str) -> Form:
    """The form of its name (ValueError for a name that is none)."""
    m = FORM_RE.fullmatch(str(name))
    if m is None:
        raise ValueError(f'{name!r}: not a form at the fitted model')
    f = Form(m[2] or '', m[3] or N.LINEAR, m[1] or '')
    if f.name != name:
        raise ValueError(f'{name!r}')
    return f


def base_form(form: str) -> str:
    """The form whose base reads serve as a form's: its own, but the units' linear one for a curve at its linear setting,
    where olfsysm's curve returns APL's potential exactly (E191's identities linF, linL0 and linZQ4), and E191's gain at the
    claws for that with the linear setting at the boutons."""
    f = form_of(form)
    return Form(f.units, GAIN_ARM, f.base).name if f.arm == GAIN_LIN else f.linear if f.map == N.LIN else form


# ---------------------------------------------------------------------------
# the breadth weighting, and what a changed base has

SOURCES: Dict[str, str] = {
    'record': ("the breadth of record (E83's `wiring_parts`): the bouton base at its own tuned parameters, E3's saved run "
               "without APL at olfsysm's default antennal lobe, on the re-drawn wirings the same model"),
    'fitted': "the fitted model's own saved run without APL on the panel's input, at its own threshold and normalization"}
BREADTH_PANELS: Tuple[str, ...] = (APL16, PANEL, V2)


@dataclass(frozen=True)
class Breadth:
    """The breadth weighting of the APL->KC weights: each KC's spike count without APL, summed over the odors of the panels
    ('+' between two) in one source's run (`SOURCES`), less the odors `without` (abbreviations, at any concentration), to
    the power `exponent` (0: no weighting). The defaults are the present fits'."""
    source: str = 'record'
    panel: str = APL16
    without: Tuple[str, ...] = ()
    exponent: float = 2.0

    def __post_init__(self):
        object.__setattr__(self, 'without', tuple(sorted(str(o) for o in self.without)))
        if self.source not in SOURCES or set(self.panels) - set(BREADTH_PANELS) or not float(self.exponent) >= 0.0:
            raise ValueError(f'{self}')

    @property
    def panels(self) -> Tuple[str, ...]:
        return tuple(self.panel.split('+'))

    @property
    def of_record(self) -> bool:
        """Whether its counts are the breadth of record's (every odor of the APL16 input, E83's source)."""
        return self.source == 'record' and self.panel == APL16 and not self.without


def change_of(design: Mapping, form: str, fold: Optional[int] = None, folds: Optional[Sequence[Sequence[str]]] = None,
              own: str = '') -> Optional[Breadth]:
    """What the base in force has beside the fitted model: its breadth weighting, None for the fitted model's weights as they
    are. In an odor fold's read (`fold`) it is taken without the fold's odors, from the same source; with `own` (a panel)
    without that panel's odors: from the APL16 input, or, where that has no other odor, from megamat and validation2."""
    b = form_of(form).base
    br = Breadth(**design['bases'][b]['breadth']) if b else None
    if fold is not None and design['fold_breadth']:
        br = br or Breadth()
        br = replace(br, without=br.without + tuple(folds[int(fold)]))
    if own:
        br = br or Breadth()
        drop = tuple(panel_abbrevs(own))
        br = replace(br, without=br.without + drop, panel=br.panel if own != APL16 else f'{PANEL}+{V2}')
    return br


# ---------------------------------------------------------------------------
# the read list's kinds and the outcomes

WHAT: Tuple[str, ...] = ('base', 'map', 'fit', 'fold', 'onT', 'onS', 'deal', 'perm', 'guarded', 'panel', 'panelown',
                         'carried', 'refit')
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'step', 'what', 'cell', 'sites', 'form', 'label', 'panel', 'wiring',
                                 'half', 'profiles', 'site', 'param', 'fit', 'stepno', 'candidate', 'size', 'point',
                                 'fold', 'deal', 'without', 'listed', 'listed_host', 'listed_commit')
ROW_META: Tuple[str, ...] = tuple(c for c in LIST_COLUMNS if c not in ('order', 'tag', 'profiles', 'listed',
                                                                       'listed_host', 'listed_commit'))
OUTCOMES: Dict[str, str] = {
    'z': 'an identity fails',
    'd': 'no cell falls where fitted',
    'c': 'a cell falls where fitted and no point is a candidate',
    'b': 'megamat only: a candidate that fails the odors left out, the deals, the permuted flies or a panel',
    'a': 'a fit holds: it goes to Tom and Yang with every free number listed',
    'e': "beside, which block: what the feedforward gains, the LN numbers and APL's gains each add, fit against "
         'fit, and what each site does alone',
    'f': 'beside, nonlinear APL: whether the gains refitted under a nonlinear curve add to the linear fit under '
         "one APL, whether a local form adds to one APL, and where the curve's numbers end",
    'g': 'beside, few numbers: whether a cell of few numbers alone gives a candidate',
    'h': "beside, measured correlates: the gains against E135's measured gains and the counted synapses, and at "
         "the PN stage alone against the dendrites by E135's rule",
    'i': "beside, the breadth: the base with its breadth taken again, where the exponent ends, what the folds' own"
         ' breadths change',
    'j': "beside, spontaneous rates: each site's fitted gains against Hallem's spontaneous rates on the glomeruli "
         "that have one, and one number on them on step 2's maps at K and P"}

CHOICES: Tuple[dict, ...] = tuple(dict(id=i, point=p, chosen=c) for i, p, c in (
    ('gate_value',
     "what 'falls where fitted' and the folds' 0.010 are read from (OPEN: it can move a gate by the base's own "
     'change)',
     "the fitted model's own loss on the fit wirings against the fit half ('Every gate is read from that value'); "
     "the fall from the base in force and from the cell's start are beside"),
    ('base_rule',
     "step 0's rule for the base's breadth",
     "'within 0.020 of 0.934' in both directions, on T against half b; 'no stage further over all views' on the "
     "eight wirings against all the flies by E139's spreads; a base read that cannot hold a response rate is not "
     'kept'),
    ('fold_breadth',
     "a fold's breadth",
     "from the same source as the base in force, less the fold's odors at any concentration; with the breadth of "
     "record that is E161's per-odor run of the bouton base"),
    ('own_odors_out',
     "'with their own odors left out of the breadth' (OPEN for the APL16 input: all 16 odors are its own)",
     "validation2: the APL16 input's odors less validation2's; the APL16 input: the same source's run on megamat "
     "and validation2 less the APL16 input's odors, an odor that both panels have at one concentration once"),
    ('candidate',
     "'a candidate'",
     'the fall on T against half b by more than 0.063, its standard error and near-tie beside; the stages on '
     "strength in the same reading; the guard is E139's verdict rule on the eight wirings at E139's spreads, all "
     "from the fitted model's saved runs"),
    ('references',
     "a curve's reference, 'fixed in the lock' (OPEN: the lock can fix the rule and the fitted model's values "
     'only)',
     "E191's rule: the mean APL potential, over units, megamat's odors and the response window, of the same units'"
     ' linear form on the base in force, per wiring, the same on every panel and in every fold; the bases of the '
     "local forms on the six other wirings are read as 'refs' (12 reads beside the entry's sum of 3,199, under the"
     ' cap)'),
    ('map_reads',
     "'a set step' for a number that is no gain",
     'a factor at x2 (x1/2 where x2 leaves its range), another number half the way to the farther end of its '
     'range; on the hemibrain alone'),
    ('box',
     'numbers of mixed kinds in one ridge',
     "the fits work in E190's box of +-ln 4: a number's coordinate is scaled so that the farther end of its range "
     'is there (its prior width); each solve is inside every range, one-sided ones too; the guarded solve is '
     "E190's and is clipped after it"),
    ('free_dose',
     "the bounded least squares' dose",
     "E190's: a site's step scaled to a factor with a 90th over 10th percentile of 4 over its units (claws at K, "
     "the 36 glomeruli at P, E190's units at APL's sites); numbers that are no gains as solved"),
    ('normalized',
     "'each site's factors divided by their mean'",
     "over the wiring's claws at K, over the 36 glomeruli at P, over E190's units at APL's sites"),
    ('curve_start',
     "'the curve switched on at its linear setting'",
     "every linear start has olfsysm's curve on at the claws and the boutons with exponent 1, no ceiling and no "
     "threshold, which returns APL's potential exactly; its saved base is the form with no curve; the gain's start"
     " is E191's gain at the claws with the curve at the boutons at that setting"),
    ('dropped',
     "'cannot hold both response rates'",
     "E139's rule: a factor at its bracket's bound or a rate further than 0.005 from its target, on either fit "
     'wiring; the same rule keeps a point from being accepted and a map read from being used'),
    ('profiles',
     'the profile powers',
     "a site's 36 log-gains are the power times the log of the profile over its mean over the 36 glomeruli, 0 for "
     "one without a value; E135's gains are its fits' start (the measured gain over the PN stage's own, 1 where "
     "the dendrites do not follow) from the fit half's flies at the fitted model's normalization"),
    ('counted',
     'the counted profiles of the LN connections',
     "E209's male CNS rows, 'combined' (36 of the 36 glomeruli whole; the hemibrain 33): ORN->LN and PN->LN as a "
     "glomerulus's totals, LN->ORN per ORN, LN->PN per uniglomerular PN; a glomerulus outside the 36 is at the "
     'mean'),
    ('kappa_q',
     'kappa and the largest q',
     "at the fitted model's PN stage on megamat while the odor is on: kappa over all 54 glomeruli, q_max over "
     'those with input; q0 and q1 are given as shares of q_max'),
    ('first_loss',
     "a cell's folds that rise",
     'left-out falls are read as they are, negative ones too; a few-number cell without folds counts as 0'),
    ('nested',
     "'keep half of the chosen point's fall' (OPEN: which fall is the denominator)",
     "the nested falls on odors left out, pooled, over the tested point's own fall on every odor, both on the fit "
     "wirings against half b; per fold the cell is chosen by half a's falls on the other three folds with the tie "
     "rule, none where every cell with folds rises there and one took none; a site's first step alone is no cell"),
    ('deals',
     "the five deals of 'gains or profiles'",
     "one permutation of the 36 glomeruli at every gain site, every profile and every counted profile; E190's "
     'seeds, kept where what goes by glomerulus correlates with itself dealt within +-0.25; beyond a deal: lower '
     'on T against half b by more than 0.063 one-fly units'),
    ('permuted',
     "'the same fit made to flies with permuted odor labels'",
     "E184's two sets of ten permutations, both candidates (48 reads), at most two steps; compared where fitted, "
     "each fall from the fitted model's loss against the same flies, the true fit's at its lowest loss within two "
     'steps; it must exceed both'),
    ('tested',
     'which cells the tests take',
     "those of up to three steps; each site's first step alone is a reading for (e); a cell whose steps never "
     'lowered its start has no point'),
    ('guarded',
     'the guarded point',
     "read on the fit wirings beside a tested point that is outside the guard there (the fitted model's error by "
     'stage over all views plus its spread); it is not tested further'),
    ('refits',
     "'its four folds refitted in full'",
     "up to three steps on the cell's map without the fold's odors, every read with the fold's breadth and "
     "profiles; they start from the cell's start as read with the whole breadth"),
    ('carried',
     'the two forms a candidate is carried into',
     "the calyx's quadrants (E191's ZQ4) and the arbor's 529 units coupled as E162's 1, on T, each beside its own "
     "linear base; a fold's or a panel's own curve reference is never taken"),
    ('sites_off',
     'taking a site of gains out',
     'its profile power goes too; the fits get names of their own and the decisions are made again without it'),
    ('dendrites',
     '(h) at the PN stage alone',
     "each joint fit's table of PN rates against half b's dendrites in E135's reading, kept by E135's rule against"
     " the fitted model's own table; the odors are those that the fits saw"),
    ('spontaneous',
     '(j)',
     "Hallem's table as olfsysm has it (the lock has its values); per fit the largest |rho| over its sites of free"
     ' gains; on the maps one number a site on the z-scored log rate, 0 for a glomerulus without one; the labels '
     'are dealt among the glomeruli that have a rate'),
    ('cmix',
     'the control mixtures',
     "as uploaded, of record (E136's `score_panels`), with megamat's units beside (E137's)")))


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests

fresh = M.fresh
_host, _now, _js, _write_json, _read_json = M._host, M._now, M._js, M._write_json, M._read_json
_sha256_file, _commits, rss_gb, _put_parquet, _name = M._sha256_file, M._commits, M.rss_gb, M._put_parquet, M._name


def _e135():
    from experiments import E135_antennal_lobe_dendrites as E135
    return E135


def _e163():
    from experiments import E163_claw_forms as E163
    return E163


def _e204():
    from experiments import E204_dendrite_fall_levels as E204
    return E204


def out_dir() -> Path:
    """<shared>/results/E208_feedforward_glomerulus_gains/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def _sub(name: str) -> Path:
    d = out_dir() / name
    d.mkdir(parents=True, exist_ok=True)
    return d


def profiles_dir() -> Path:
    return _sub('profiles')


def entries_dir() -> Path:
    return _sub('entries')


def archive_dir() -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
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


def _replace_text(p: Path, text: str) -> None:
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, p)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    """`name` in out_dir() (written through a temporary file; dicts and lists as JSON)."""
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list, tuple))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(_js(x)) if isinstance(x, (dict, list, tuple)) else x)
    p = out_dir() / name
    _replace_text(p, flat.to_csv(index=False))
    return p


def free_glomeruli() -> List[str]:
    """The 36 glomeruli with megamat input that carry a gain (E184's free ones, from its lock)."""
    return M.free_glomeruli()


_CLAWS: Dict[str, pd.DataFrame] = {}


def hemibrain_claws() -> pd.DataFrame:
    """The hemibrain's claw x bouton matrix in synapses, from the connectome's tables (no simulation), as E163's
    `synapse_claw_weights` makes it (which holds its rows, columns and non-zero entries to the family's wiring's)."""
    if 'real' not in _CLAWS:
        from experiments import E10_joint_fit as J
        from pyolfsysm import mb_model as PM
        S = PM.connectome_wPNKC(**PM.get_connectome_wPNKC_params(dict(J.base_kws(None), claw_weight='synapses')))
        if ((S.to_numpy() > 0).sum(axis=1) != 1).any():
            raise RuntimeError('a claw without exactly one synapse-weighted entry')
        _CLAWS['real'] = S
    return _CLAWS['real']


def claw_glomeruli() -> List[str]:
    """Each claw's glomerulus on the hemibrain's wiring (the units of the PN->KC gains' dose)."""
    from experiments import E75_glomerulus_apl_profile as E75
    return E75.claw_glomeruli(hemibrain_claws()).astype(str).tolist()


def panel_orn(panel: str) -> pd.DataFrame:
    """A panel's ORN input (E134's `panel_input`)."""
    from experiments import E134_population_baseline as B
    if panel not in (PANEL,) + PANELS:
        raise ValueError(f'{panel=}')
    return B.panel_input(panel)


def panel_abbrevs(panel: str) -> List[str]:
    """A panel's odors as abbreviations (E161's)."""
    return M._e161().panel_abbrevs(panel)


# ---------------------------------------------------------------------------
# the inputs of a read (pure where they take their inputs)

def scale_wiring(W: pd.DataFrame, factors: Mapping[str, float]) -> pd.DataFrame:
    """The PN->KC site: the claw x bouton matrix with every claw's weight times the factor of its bouton's glomerulus over
    the claws' mean factor (E163's `scale_columns`; a glomerulus without a factor is at 1 before the division)."""
    from experiments import E75_glomerulus_apl_profile as E75
    f = over_units(factors, E75.claw_glomeruli(W).astype(str).tolist())
    return _e163().scale_columns(W, pd.Series(f, dtype=float), level='glomerulus')


def lobe_terms(values: Mapping[str, Mapping[str, float]]) -> L8.LobeTerms:
    """The antennal-lobe terms of the 'pn' sites' parameters (site -> values by parameter; pure): the ORN->PN factors over
    their mean over the 36 glomeruli, the others as they are."""
    kw: Dict[str, object] = {}
    for s, v in values.items():
        S = SITES[s]
        if S.enters != 'pn':
            raise ValueError(f'{s} does not act on the PN stage')
        kw[S.key] = over_units(v, free_glomeruli()) if S.key == 'gains' else float(next(iter(v.values()), 0.0))
    return L8.LobeTerms(**kw)


def pn_table(stage, terms: Optional[L8.LobeTerms] = None, context: ReadContext = ReadContext()) -> Tuple[pd.DataFrame, dict]:
    """The PN rates (glomeruli x odors, Hz, 'preset' reading) of a PN stage (E135's port) with the antennal-lobe terms
    (`L8.run_lobe`); without `terms` the stage's own table. An entry within E204's OWN_TOL_HZ of its own rate is set to it;
    every other entry is held inside the rates that the model's PN reaches with its own LN by E135's `clip_table`. Returns
    (the table, its record)."""
    E135 = _e135()
    own = stage.run(reading='preset')
    if terms is None:
        return own, dict(kind="the stage's own table", n=int(own.size), n_at_own=int(own.size), clip=None)
    T = L8.run_lobe(stage, terms, context.lobe).reindex(index=own.index, columns=own.columns)
    same = np.abs(T.to_numpy() - own.to_numpy()) <= _e204().OWN_TOL_HZ
    held, clip = E135.clip_table(T.mask(same), stage.rate_bounds(), list(stage.glomeruli), None, E135.CLIP_POLICY)
    out = own.where(same, held)
    return out, dict(kind='antennal-lobe terms', n=int(out.size), n_at_own=int(same.sum()), clip=clip, terms=terms.__dict__)


def breadth_counts(breadth: Breadth, wiring: str) -> Tuple[pd.DataFrame, List[str]]:
    """(KCs x stimuli, spike counts without APL; each stimulus's abbreviation) behind a breadth: E161's run of the bouton
    base on the odors on hand (whose APL16 columns give the breadth of record exactly), or the fitted model's own saved runs
    on the panels, a stimulus that two panels share once."""
    if breadth.source == 'record':
        E161 = M._e161()
        counts, st = E161.on_hand_counts(wiring), E161.on_hand()[1]
        st = st[[bool(set(breadth.panels) & set(str(i).split('+'))) for i in st['inputs']]]
        return counts[list(st['key'])], [str(a) for a in st['abbrev']]
    parts, seen = [], set()
    for p in breadth.panels:
        c = start_of(wiring, p)[1].conditions['off']['spike_counts']
        names = [str(x[-1] if isinstance(x, tuple) else x) for x in c.columns]
        keep = [i for i, x in enumerate(names) if x not in seen]
        seen |= set(names)
        c = c.iloc[:, keep]
        c.columns = [names[i] for i in keep]
        parts.append(c)
    counts = parts[0] if len(parts) == 1 else pd.concat([x.reindex(parts[0].index) for x in parts], axis=1)
    if counts.isna().any().any():
        raise RuntimeError(f"{breadth} on {wiring}: the panels' runs have other KCs")
    return counts, [str(H.odor_abbrev(c)) for c in counts.columns]


def saved_breadth(wiring: str) -> pd.Series:
    """The breadth of record from saved runs alone (the sum over the APL16 input's 16 odors; step 0's identity holds it to
    `wiring_parts`' own, which takes one simulation of the bouton base)."""
    return M._e161().breadth_over(breadth_counts(Breadth(), wiring)[0].astype(float))


def breadth_series(breadth: Breadth, wiring: str, rec: Optional[pd.Series] = None) -> pd.Series:
    """Each KC's breadth, by KC id: the series of record (`rec`; default `wiring_parts`') where it is that, else the sum
    over the kept odors, in its order."""
    if rec is None:
        from experiments import E83_cross_wiring_fit as E83
        rec = E83.wiring_parts(wiring)['breadth']
    if breadth.of_record:
        return rec
    counts, abbrevs = breadth_counts(breadth, wiring)
    keep = [i for i, a in enumerate(abbrevs) if a not in breadth.without]
    if not keep:
        raise ValueError(f'{breadth}: no odor left')
    out = M._e161().breadth_over(counts.iloc[:, keep].astype(float))
    if len(out) != len(rec) or set(out.index) != set(rec.index):
        raise RuntimeError(f"{breadth} on {wiring}: other KCs than the breadth of record's")
    return out.reindex(rec.index)


def breadth_factors(series: pd.Series, exponent: float) -> pd.Series:
    """The factor that a breadth puts on each KC's APL->KC weights (E161's `weighted` on weights of 1)."""
    one = pd.Series(1.0, index=pd.MultiIndex.from_arrays([series.index, range(len(series))],
                                                         names=[H.KC_ID_LEVEL, 'claw']))
    return pd.Series(M._e161().weighted(one, series, float(exponent)).to_numpy(dtype=float), index=series.index)


def breadth_record(breadth: Breadth, wiring: str, rec: Optional[pd.Series] = None) -> dict:
    """A breadth on a wiring as the lock records it: its bytes by sorted KC id, the KCs without a spike (a share) and the
    range of the factors on the APL->KC weights. `rec` as `breadth_series` takes it."""
    s = breadth_series(breadth, wiring, rec).sort_index()
    f = breadth_factors(s, breadth.exponent)
    return dict(sha256=hashlib.sha256(s.to_numpy(dtype=float).tobytes()).hexdigest(), n_kcs=int(len(s)),
                share_silent=float((s == 0).mean()), spikes_mean=float(s.mean()), factor_min=float(f.min()),
                factor_max=float(f.max()))


def apl_weights(wiring: str, gains: Mapping[str, Mapping[str, float]], breadth: Optional[Breadth] = None):
    """The four unscaled APL weights of a read: E190's `point_weights` of the 'apl' sites' log-gains; with a `breadth`
    the same (E183's `arm_weights` of one raw part a site) on APL->KC weights with that breadth weighting (E161's
    `weighted`). Returns (weights, base weights, the wiring's claw x bouton matrix, the factors' record)."""
    prof = {x: pd.Series(v, dtype=float) for x, v in gains.items()}
    if breadth is None:
        return M.point_weights(FITTED, wiring, prof)
    from experiments import E83_cross_wiring_fit as E83
    E183 = M._e183()
    bw, W = E183.base_weights(FITTED, wiring)
    bw = dict(bw, wAPLKC_unscaled=M._e161().weighted(E83.wiring_parts(wiring)['wnorm']['wAPLKC'],
                                                     breadth_series(breadth, wiring), breadth.exponent))
    sites = [x for x in APL_SITES if x in prof]
    if not sites:
        return {c: bw[c] for c in E183.CELLS}, bw, W, dict(parts=[], cells=[])
    w, rec = E183.arm_weights(E183.ArmSpec('E190', FITTED, tuple(E183.Part(x, x, 'raw') for x in sites), 'E190'), bw, W,
                              prof)
    return w, bw, W, rec


_STAGES: Dict[tuple, tuple] = {}


def fitted_stage(wiring: str, panel: str, params: Mapping[str, float], kws: Mapping):
    """The fitted model's PN stage on a wiring and an input as E135's port (E204's `base_stage` of a build of the model,
    which checks the port against olfsysm's own layers); cached in the process: a read's own parameters of olfsysm's are
    set on it (`L8.stage_at`) and its run checked against the table. Returns (stage, record)."""
    key = (wiring, panel, json.dumps(_js(dict(kws)), sort_keys=True))
    if key not in _STAGES:
        built = _e163().build_model(wiring, panel, dict(params), kws=dict(kws))
        _STAGES[key] = _e204().base_stage(built)
        del built
        gc.collect()
    return _STAGES[key]


# ---------------------------------------------------------------------------
# a read: the fitted model with its parameters, in a form of APL

def start_of(wiring: str, panel: str):
    """The fitted model's start on a wiring and panel: (its APL-on parameters, its saved run): E171's on megamat, E192's
    `fitted_panel_start` on another panel."""
    return M._e171().start_of(FITTED, wiring, PANEL) if panel == PANEL else Q.fitted_panel_start(wiring, panel)


def build_coupled(wiring: str, panel: str, params: Mapping[str, float], kws: Mapping, W: pd.DataFrame):
    """The fitted model with APL split into the arbor's 529 units coupled as E162's 1 (E83's `build_simulator` for units,
    with a claw x bouton matrix of its own): `kcq.apl_units.units_simulator` with the hemibrain's tables. The four weights
    are set after it, as for every form. Returns (built, claw reader, build record)."""
    from experiments import E10_joint_fit as J
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from experiments.E77_input_screen import _scalar_kws
    from kcq import stage_readings as R
    E162, E187 = M._e162(), M._e187()
    P, p, orn = E83.wiring_parts(wiring), dict(params), panel_orn(panel)
    full = dict(J.base_kws(None), **kws, **E162.units_kws(E162.coupling_value('1'), E187.L0_TABLES),
                kc_kc_inh=p['wKCKC_scale'], kc_kc_tau=J.TAU)
    wn = P['wnorm']
    sim, cells, units = AU.units_simulator(orn, p, full, W, dict(
        wAPLKC=J.breadth_weights(wn['wAPLKC'], P['breadth'], E83.BREADTH_K), wKCAPL=wn['wKCAPL'], wAPLPN=wn['wAPLPN'],
        wPNAPL=wn['wPNAPL']))
    AU.check_support(units['support'])
    if W is P['W']:
        AU.check_built_vs_given(units['built_vs_given'])
    info = dict(model=B.FAMILY, wiring=wiring, kws=_scalar_kws({k: v for k, v in full.items() if k != 'pn_rates'}),
                apl_unit_build=units, e163_W_sha256=None if W is P['W'] else _e163()._sha(W.to_numpy()),
                **B._override_record(None, {k: v for k, v in kws.items()}))
    built = B._simulator_built(sim, cells, W, p, orn, R.STAGE_FILES, info)
    return built, AU.UnitsClawReader(), dict(units, coupling='1', coupling_value=E162.coupling_value('1'))


def set_form_units(built, form: Form, wiring: str, W: pd.DataFrame):
    """The form's APL units set on a build of the fitted model: E162's 529 uncoupled arbor units (E190 a2's
    `unit_tables`), the calyx's quadrants (a2's merged tables, E190's lock) or one unit per glomerulus (E185's
    own-channel tables on the wiring's connections, E187's mixing), each by E185's `set_units`. Returns (claw reader or
    None, build record or None); under one APL (None, None). The readers follow the run's map (E191's)."""
    if not form.units:
        return None, None
    E185, E187 = M._e185(), M._e187()
    if form.units == 'G':
        from experiments import E75_glomerulus_apl_profile as E75
        lk = E187.context_check('G', E187.require_lock(check_git=False))
        units, mix = [str(u) for u in lk['units']], E187.g_mixing(lk)
        rec = E185.set_units(built, E185.channel_tables(W, units, mix, name=f'{E187.G_ARM}@{wiring}'))
        inner = E185.ChannelClawReader(mix.to_numpy(),
                                       E185.unit_index(units, E75.claw_glomeruli(W).to_numpy(), 'claws'),
                                       E185.unit_index(units, W.columns.get_level_values('glomerulus'), 'boutons'))
        rec.update(form=form.name, units=units)
        return N.g_reader(inner), rec
    a2 = M._a2()
    lock190 = M.require_lock(check_git=False)
    if form.units == 'L0':
        rec = E185.set_units(built, a2.unit_tables())
        rec.update(tables_are_e162s=rec['tables_sha256'] == M._e162().HEMIBRAIN_TABLES_SHA256)
    else:
        rec = E185.set_units(built, a2.context_tables(form.units, lock190))
        rec.update(partition=form.units, partition_sha256=a2.context_record(form.units, lock190)['sha256'])
    rec.update(form=form.name)
    return AU.UnitsClawReader(), rec


def form_reference(form: Form, wiring: str) -> Optional[float]:
    """A curve's reference on a wiring, the same on every panel and in every fold: E191's rule (the mean of the base's APL
    potential over units, megamat's odors and the response window, APL on) of the form's units, linear, on the base in
    force. None where the form is no curve."""
    if form.settings is None:
        return None
    if form.linear == FITTED:
        return N.reference(FITTED, wiring, PANEL)
    run = base_run(form.linear, wiring, PANEL)
    if run is None:
        raise FileNotFoundError(f"{form.name}: {form.linear}'s base on {wiring} is not saved")
    return N.reference_of(run.conditions['on']['apl'])


def map_settings(form: Form, coords: Optional[Mapping[str, Mapping[str, float]]] = None) -> Optional[Dict[str, float]]:
    """A curve's exponent, ceiling and threshold: the form's own with the 'map' sites' changes (`coords`: site ->
    coordinates by parameter); None for a form that is no curve. ValueError outside what olfsysm's curve takes."""
    c = form.settings
    for site, v in (coords or {}).items():
        if c is None:
            raise ValueError(f'{form.name}: {site} sets a curve, and this form has none')
        key, x = SITES[site].key, SITES[site].value(next(iter(v.values()), 0.0))
        if key == 'n':
            c = dict(c, n=c['n'] * x)
        elif key == 'thr':
            c = dict(c, thr=c['thr'] + x)
        elif x != 0.0:
            inv = 1.0 / c['ceiling'] + x
            c = dict(c, ceiling=1.0 / inv if inv > 1e-12 else float('inf'))
    if c is not None and not (c['n'] > 0.0 and c['ceiling'] > 1.0 and -1e-12 <= c['thr'] < 1.0):
        raise ValueError(f'{form.name}: {c} is not a curve')
    return c if c is None else dict(c, thr=max(c['thr'], 0.0))


def set_map(built, form: Form, ref: Optional[float], settings: Optional[Mapping[str, float]]) -> dict:
    """The form's map set on a build before its simulations: E191's `apply_arm` for its arms as they are, else the same
    curve option at `settings` (beside E191's gain at the claws where the form has one). Returns the record that E191's
    `check_form` holds the run to."""
    if form.map != N.LIN and settings == form.settings:
        return N.apply_arm(built, form.arm, ref)
    N.require_option()
    from pyolfsysm.mb_model import set_apl_curve_params
    rec = N.apply_arm(built, GAIN_ARM) if form.arm == GAIN_LIN else {}
    mp = built.vars()[0]
    if ref is None:
        raise ValueError(f'{form.name}: a curve needs its reference')
    if 'b' in form.where and not bool(mp.pn.preset_wAPLPN):
        raise RuntimeError(f"{form.name}: a curve at the boutons needs the boutons' APL weights")
    p = {k: True for k in N.CURVE_SWITCHES[form.where]}
    p.update(apl_curve_ref=float(ref), apl_curve_n=float(settings['n']), apl_curve_thr=float(settings['thr']))
    if np.isfinite(settings['ceiling']):
        p['apl_curve_ceiling'] = float(settings['ceiling'])
    set_apl_curve_params(mp, p)
    return dict(rec, arm=form.arm, **p)


def one_reader(form: Form, mp):
    """The claw reader of a form under one APL (E191's `one_apl_reader`): it reads the curve that the built model has."""
    arm = GAIN_ARM if form.arm == GAIN_LIN else N.arm_name('P2', form.where) if form.map == N.LIN else form.arm
    return N.one_apl_reader(arm, mp)


def acts_without_apl(coords: Mapping[str, Mapping[str, float]]) -> bool:
    """Whether a read's (acting) sites change what the KCs do with APL off."""
    return any(SITES[s].enters in ('wiring', 'pn', 'model') or s == 'kckcsc' for s in coords)


def hold_and_run(form: Form, wiring: str, panel: str, coords: Mapping[str, Mapping[str, float]], label: str,
                 context: ReadContext = ReadContext(), breadth: Optional[Breadth] = None) -> dict:
    """A read, as E191's `hold_and_run_arm` at the fitted model, with any set of sites in any form of APL: the fitted
    model from its own saved run on the panel (`start_of`) with the 'start' sites' scales, built by E163's `build_model`
    with E171's kwargs of the fitted model and the 'model' sites', the claw x bouton matrix changed by the 'wiring' site and
    one table of PN rates by the 'pn' sites (`pn_table`, through `pn_rates`; none where they are not in the read); the four
    unscaled APL weights (`apl_weights` of the 'apl' sites' gains and of the breadth) set in place; the form's units and
    its map at its settings (`map_settings`); both response counts of the start run held; both conditions run with every
    stage saved, which must give the hold's outputs exactly. A site named in `coords` is taken through its path even with
    nothing changed (the identities). `breadth`: the base's, None for the fitted model's weights as they are.

    With a table the run's PN rates must be the table's (E135's `run_pn_check`). In a local form APL acts on nothing when
    it is off: the APL-off run must equal the start's where nothing upstream of APL is changed.

    Returns E190's dict (out, hold, params, params_off, targets, read_targets, built, start_run, start_params, thresholds,
    build, apl_off, potentials, seconds, peak_rss_gb, weights, base_weights, W, factor_record) with 'form', 'pn' (the
    table's record), 'pn_table', 'coords' (as listed), 'acting' (as the model takes them), 'model_kws', 'breadth' (the
    `Breadth`, None for the weights of record as they are) and 'breadth_series'."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E135, E161, E171, E187 = _e135(), M._e161(), M._e171(), M._e187()
    act = acting(coords, context)
    by = {e: {s: v for s, v in act.items() if SITES[s].enters == e} for e in ENTERS}
    val = {s: SITES[s].values(v) for s, v in act.items()}
    settings = map_settings(form, by['map'])
    for s in by['breadth']:
        b0 = breadth or Breadth()
        breadth = replace(b0, exponent=float(b0.exponent) + float(next(iter(val[s].values()), 0.0)))
    t0 = time.time()
    p_run, start = start_of(wiring, panel)
    p0 = dict(p_run)
    for s in by['start']:
        p0[SITES[s].key] = float(p0[SITES[s].key]) * float(next(iter(val[s].values()), 1.0))
    orn = panel_orn(panel)
    with M._family_module() as F:
        read_targets = F.read_targets(wiring, panel, orn.shape[1], R.require_lock())
    base_kws = dict(E171.base_kws(FITTED, wiring, panel) or {})
    kws = dict(base_kws)
    for s in by['model']:
        k = SITES[s].key
        kws[k] = float(kws.get(k, E135.OLFSYSM_DEFAULTS[k])) * float(next(iter(val[s].values()), 1.0))
    own_kws = dict(kws)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)

    w, bw, W0, frec = apl_weights(wiring, by['apl'], breadth)
    W = W0
    for s in by['wiring']:
        W = scale_wiring(W, val[s])
    table, pn_rec, stage = None, None, None
    if by['pn']:
        stage, srec = fitted_stage(wiring, panel, p_run, base_kws)
        stage = L8.stage_at(stage, {k: float(v) for k, v in kws.items() if k in E135.GLOBAL_PARAMS})
        table, pn_rec = pn_table(stage, lobe_terms({s: val[s] for s in by['pn']}), context)
        pn_rec['stage'] = srec
        kws['pn_rates'] = E135.input_columns(E135.route1_pn_rates(table, stage.glomeruli), orn)
    if form.units == 'L1':
        built, reader, build = build_coupled(wiring, panel, p0, kws, W)
        E187._set_cells(built, w)
    else:
        built = _e163().build_model(wiring, panel, p0, kws=kws, W=W)
        E187._set_cells(built, w)
        reader, build = set_form_units(built, form, wiring, W0)
    built.info.update(base=FITTED)
    ref = form_reference(form, wiring)
    frm = set_map(built, form, ref, settings)
    if not form.units:
        reader = one_reader(form, built.vars()[0])
    hd = N.hold(built, p0, targets[:2], size, label, form.gain)
    if int(hd['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hd['on'][0].size} entries, the saved run {size}")
    off = None
    if form.units:
        off = dict(against=None, why='what the KCs do with APL off is changed') if acts_without_apl(act) else \
            M._e162().apl_off_check(hd, start)
    p, poff = dict(hd['params']), dict(hd['params_off'])
    AU.RECORDS.clear()
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff, claw_reader=reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hd[c][1]) or B._differ(out[c]['responses'], hd[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    N.check_form(built, frm)
    if table is not None:
        pn_rec['run_check'] = E135.run_pn_check(built, stage, table, stage.glomeruli, None, tol=E135.ROUTE1_TOL_HZ,
                                                strict=True)
    pot = None
    if form.units == 'G':
        pot = M._e185().potentials_table(list(AU.RECORDS), build['units'])
        build['factored_checks'] = reader.checks
    elif form.units:
        pot = M._e162().potentials_table(list(AU.RECORDS), int(build['n_units']))
    AU.RECORDS.clear()
    rv = built.vars()[1]
    return dict(out=out, hold=hd, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(), build=build,
                apl_off=off, potentials=pot, form=dict(frm, name=form.name, units=form.units or 'one', base=form.base,
                                                       reference=ref, settings=settings), model_kws=own_kws,
                breadth=breadth, breadth_series=None if breadth is None else breadth_series(breadth, wiring),
                weights=w, base_weights=bw, W=W, factor_record=frec, pn=pn_rec, pn_table=table,
                coords={s: dict(v) for s, v in coords.items()}, acting=act, seconds=round(time.time() - t0, 1),
                peak_rss_gb=E187._peak_rss_gb())


# ---------------------------------------------------------------------------
# names, profile files and the read list

def read_tag(form: str, label: str, panel: str, wiring: str) -> str:
    """'<form>-<label>_<panel>_<wiring>', e.g. 'A1-E208m-pnkc-DM2-x2_megamat_real', 'A1L0-base_megamat_P3'."""
    if form_of(form).name != form or panel not in (PANEL,) + PANELS or wiring not in ALL_WIRINGS:
        raise ValueError(f'{form=} {panel=} {wiring=}')
    return f'{form}-{_name(label)}_{panel}_{wiring}'


def map_label(site: str, param: str, form: str) -> str:
    """'E208m-<site>-<parameter>-x<value>': the value that its map read in the form sets."""
    S = SITES[site]
    return _name(f'E208m-{site}-{param}-x{M.mult_label(round(S.value(S.dose_in(form)), 6))}')


def point_label(fid: str, k: int, cand: str, m: float) -> str:
    return _name(f'E208f-{fid}-s{int(k)}-{cand}-x{M.mult_label(m)}')


def profile_text(coords: Mapping[str, float]) -> str:
    """A profile file's text: param, coord (the log-gain of a factor), sorted by parameter, the nonzero ones."""
    rows = sorted((str(g), float(v)) for g, v in coords.items() if float(v) != 0.0)
    if any(',' in g for g, _ in rows):
        raise ValueError(f'a comma in a parameter name: {[g for g, _ in rows]}')
    return 'param,coord\n' + ''.join(f'{g},{v!r}\n' for g, v in rows)


def _sha_of(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def write_profile(name: str, coords: Mapping[str, float]) -> Tuple[str, str]:
    """profiles/<name>.csv; one written before must hold the same bytes. Returns (name, sha256)."""
    p = profiles_dir() / f'{_name(name)}.csv'
    text = profile_text(coords)
    if p.exists():
        if p.read_text() != text:
            raise RuntimeError(f'{p}: written before with other values; remove it by hand if that is meant')
    else:
        _replace_text(p, text)
    return name, _sha_of(text)


def load_profile(name: str, sha256: str) -> Dict[str, float]:
    """A profile's coordinates by parameter, its file's sha256 the read list's (RuntimeError otherwise)."""
    p = profiles_dir() / f'{name}.csv'
    text = p.read_text() if p.exists() else ''
    if _sha_of(text) != str(sha256):
        raise RuntimeError(f"{p.name} is not the read list's (sha256 {str(sha256)[:8]}...)")
    return {g: float(v) for g, _, v in (x.partition(',') for x in text.splitlines()[1:])}


def row_coords(row: Mapping) -> Dict[str, Dict[str, float]]:
    """A listed read's coordinates by site."""
    return {s: load_profile(nm, sha) for s, (nm, sha) in json.loads(str(row.get('profiles') or '{}') or '{}').items()}


def _row(what: str, step: str, form: str, label: str, wiring: str, profiles: Mapping[str, Sequence[str]],
         sites: Sequence[str] = (), panel: str = PANEL, half: str = 'fit', **kw) -> dict:
    if what not in WHAT or set(profiles) - set(SITES):
        raise ValueError(f'{what=} {sorted(profiles)}')
    bad = set(kw) - set(LIST_COLUMNS)
    if bad:
        raise ValueError(f'columns {sorted(bad)}')
    sites = list(dict.fromkeys([*sites, *profiles]))
    return dict(tag=read_tag(form, label, panel, wiring), step=str(step), what=what, form=form, label=label, panel=panel,
                wiring=wiring, half=half, sites=' '.join(sites),
                profiles=json.dumps({s: list(profiles[s]) for s in sites if s in profiles}), **kw)


def map_rows(site: str, step: str, form: str, write: bool = True) -> List[dict]:
    """A site's map reads in a form: each parameter once at its dose there, on the hemibrain's wiring, megamat."""
    S, rows = SITES[site], []
    for g in S.params():
        name, co = map_label(site, g, form), {str(g): S.dose_in(form)}
        prof = {site: write_profile(name, co) if write else
                (name, _sha_of(profile_text(co)))}
        rows += [_row('map', step, form, name, w, prof, site=site, param=g, size=M.mult_label(S.value(S.dose_in(form))))
                 for w in MAP_WIRINGS]
    return rows


def base_rows(form: str, step: str, wirings: Sequence[str], own: bool = True, half: str = 'fit') -> List[dict]:
    """The base reads that a form's reads need and that are not saved: the form's own (`own`) and, for a curve, the same
    units' linear one on the same base, which sets the curve's reference; megamat."""
    f = form_of(form)
    need = [x for x in (f.linear if f.settings is not None else None, base_form(form) if own else None) if x]
    return [_row('base', step, x, BASE_LABEL, w, {}, half=half) for x in dict.fromkeys(need) for w in base_missing(x, wirings)]


READ_LIST = 'read_list.csv'


def read_list() -> pd.DataFrame:
    """read_list.csv (the folder made `fresh` first), every column as text but 'order'."""
    fresh(out_dir())
    p = out_dir() / READ_LIST
    if not p.exists():
        return pd.DataFrame(columns=list(LIST_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    return df


def over_budget(n_by_step: Mapping[str, int], design: Mapping) -> Dict[str, int]:
    """What a read list would pass (pure): each step beyond its budget and 'cap' beyond the cap, the identities counted in
    step 0."""
    n = {str(k): int(v) for k, v in n_by_step.items()}
    n['0'] = n.get('0', 0) + len(identities_wanted(design))
    budget = {str(s['id']): int(s['budget']) for s in design['steps']}
    over = {w: k for w, k in n.items() if k > budget.get(w, 0)}
    total = sum(n.values())
    return dict(over, cap=total) if total > int(design['read_cap']) else over


def append_reads(rows: Sequence[dict], design: Mapping) -> pd.DataFrame:
    """Adds rows to the read list after the last (a tag listed before kept as it is), refusing past a step's budget or
    the cap: then nothing is added. Returns the list."""
    old = read_list()
    have = set(old['tag']) if len(old) else set()
    new = []
    for r in rows:
        if r['tag'] not in have:
            have.add(r['tag'])
            new.append({k: ('' if r.get(k) is None else r.get(k)) for k in LIST_COLUMNS})
    if not new:
        return old
    start = int(old['order'].max()) + 1 if len(old) else 0
    stamp = dict(listed=_now(), listed_host=_host(), listed_commit=str(H.code_commits().get('queue_commit', '')))
    for i, r in enumerate(new):
        r.update(order=start + i, **stamp)
    df = pd.DataFrame(new, columns=list(LIST_COLUMNS)).astype({'order': int})
    if len(old):
        df = pd.concat([old, df], ignore_index=True)
    over = over_budget(df.groupby('step').size().to_dict(), design)
    if over:
        raise RuntimeError(f"the read list would pass a budget or the cap: {over} (cap {design['read_cap']})")
    _replace_text(out_dir() / READ_LIST, df.to_csv(index=False))
    return df


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first)."""
    fresh(out_dir())
    fs = [pd.read_csv(f, float_precision='round_trip') for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def done_tags() -> set:
    return set(reads_table()['tag'].astype(str))


def load_run(tag: str):
    """A saved read of this experiment by its tag, None if absent; a mixture run is not opened here (`run_of`)."""
    from kcq import stage_readings as R
    fresh(*read_dirs())
    try:
        return R.load_step3_run(tag, dirs=read_dirs())
    except (FileNotFoundError, ValueError):
        return None


def sites_out(design: Mapping) -> set:
    """The sites taken out by the design's 'sites_off', each with the power of a profile on its gains."""
    off = set(design.get('sites_off') or ())
    return off | {s for s, t in POWER_SITES.items() if t in off}


def row_open(row: Mapping, design: Mapping) -> Tuple[bool, str]:
    """Whether the design lets a listed read run, and why not (pure): not one that uses a site taken out."""
    off = set(str(row.get('sites') or '').split()) & sites_out(design)
    return (False, f"{', '.join(sorted(off))} taken out") if off else (True, '')


def row_waits(row: Mapping) -> str:
    """What a listed read waits for: a curve needs its reference, its units' linear base on the wiring, megamat ('' where it
    waits for nothing)."""
    f = form_of(str(row['form']))
    if f.settings is None or not base_missing(f.linear, [str(row['wiring'])]):
        return ''
    return f"{f.linear}'s base"


# ---------------------------------------------------------------------------
# the design (the lock's 'design') and what follows from it

PATHS: Dict[str, Tuple[str, ...]] = {
    'wiring': (SITE_K, f'pow{SITE_K}'),
    'table': (SITE_P, f'pow{SITE_P}', *LN_SITES),
    'apl': (*APL_SITES, *(f'pow{s}' for s in APL_SITES), 'aplboutonsc', 'kckcsc'),
    'curve': CURVE_SITES,
    'breadth': ('breadthk',)}                           # step 0's identities: every number at its start, path by path
ONE = 'one'                                             # one APL, in the names of cells and fits; the other units by theirs
LIN, STEEP, SAT, GAIN = 'lin', 'steep', 'sat', 'gain'   # the starts of the curve
STARTS: Dict[str, str] = {LIN: 'LIN-cb', STEEP: STEEP_ARM, SAT: 'S-b', GAIN: GAIN_LIN}
STEP_IDS: Tuple[str, ...] = ('0', '1', '2', '3', '4', '5', 'refs')
GATE_KEYS: Tuple[str, ...] = ('fold_fall', 'adds', 'tie', 'max_points', 'max_candidates')
N_SIZES, N_CANDS = len(M.STEP_SIZES), 2
CARRIED_UNITS: Tuple[str, ...] = ('ZQ4', 'L1')
OWN_PANELS: Tuple[str, ...] = (V2, APL16)


def units_of(u: str) -> str:
    return '' if u == ONE else u


def design_of(lock: Mapping) -> dict:
    """The design in force: the lock's 'design' with each amendment's 'design_changes' over it in order ('sites_off',
    'read_cap', 'gates' and 'base_rule' alone may change)."""
    d = json.loads(json.dumps(lock['design']))
    for a in M.amendments_of(lock):
        ch = a.get('design_changes') or {}
        bad = set(ch) - {'sites_off', 'read_cap', 'gates', 'base_rule'}
        if bad:
            raise ValueError(f'an amendment changes {sorted(bad)}')
        d.update({k: dict(d[k], **v) if isinstance(v, dict) else v for k, v in ch.items()})
    return check_design(d)


def check_design(design: Mapping) -> dict:
    """The design, checked against the code (ValueError): registered sites, cells whose forms take them, starts and bases
    that exist, every gate, and budgets that hold what the design can ask for (`reads_per_step`) under the cap."""
    d = dict(design)
    if set(d.get('sites_off') or ()) - set(GAIN_SITES):
        raise ValueError(f"sites_off {d['sites_off']}: a site of gains, {GAIN_SITES}")
    for c, sites in d['cells'].items():
        if set(sites) - set(SITES) or len(set(sites)) != len(sites) or not sites:
            raise ValueError(f'cell {c}: {sites}')
        _name(c)
    if set(d['cells']) != {'FEW', 'FF', 'FFLN', 'ALL', *(f'S{s}' for s in GAIN_SITES)}:
        raise ValueError(f"cells {sorted(d['cells'])}")
    for u, ss in d['starts'].items():
        if units_of(u) not in ('', 'L0', 'G') or LIN not in ss or set(ss) - set(STARTS):
            raise ValueError(f'starts {u}: {ss}')
        for s in ss:
            f = Form(units_of(u), STARTS[s])
            for x in d['cells']['FEW'] + d['cells']['ALL']:
                S = SITES[x]
                lo, hi = S.bounds_in(f.name)
                if not lo - 1e-12 <= 0.0 <= hi + 1e-12 or not lo - 1e-9 <= S.dose_in(f.name) <= hi + 1e-9:
                    raise ValueError(f'{f.name}: {x} starts outside its range, or its map read is')
                for e in (lo, hi) if S.enters == 'map' else ():
                    map_settings(f, {x: {str(p): e for p in S.params()}})
    if ONE not in d['starts']:
        raise ValueError('no start under one APL')
    for b, spec in d['bases'].items():
        if not BASE_NAME_RE.fullmatch(b) or not str(spec.get('words', '')).strip():
            raise ValueError(f'the base {b!r}: lower-case letters and digits, and its words')
        Breadth(**spec['breadth'])
    if d['base_rule']['try'] not in d['bases'] or not float(d['base_rule']['within']) >= 0:
        raise ValueError(f"base_rule {d['base_rule']}")
    if tuple(d['map_wirings']) != MAP_WIRINGS or set(GATE_KEYS) - set(d['gates']) or not isinstance(d['fold_breadth'], bool):
        raise ValueError(f"map_wirings {d['map_wirings']}, gates {d['gates']}, fold_breadth {d['fold_breadth']}")
    if tuple(str(s['id']) for s in d['steps']) != STEP_IDS:
        raise ValueError(f"the steps are {STEP_IDS}")
    need = reads_per_step(d)
    small = {str(s['id']): (need[str(s['id'])], int(s['budget'])) for s in d['steps'] if need[str(s['id'])] > int(s['budget'])}
    if small:
        raise ValueError(f'steps that may ask for more reads than their budgets (reads, budget): {small}')
    return d


def cell_sites(design: Mapping, cell: str) -> List[str]:
    """A cell's sites without those taken out."""
    off = sites_out(design)
    return [s for s in design['cells'][cell] if s not in off]


def n_params(sites: Sequence[str]) -> int:
    return sum(len(SITES[s].params()) for s in sites)


def reads_per_step(design: Mapping) -> Dict[str, int]:
    """The most reads that each step can ask for (pure): what the flow lists where every gate opens and every fit takes
    all its steps."""
    d, nw, nf = design, len(FIT_WIRINGS), M.N_FOLDS
    step = N_CANDS * N_SIZES * nw                       # one step of a true fit
    fit, fold = M.MAX_STEPS * step, nf * N_SIZES * nw
    few, gains = cell_sites(d, 'FEW'), [s for s in cell_sites(d, 'ALL') if s in GAIN_SITES]
    starts = [(u, s) for u, ss in d['starts'].items() for s in ss]
    maps = n_params(gains) * len(MAP_WIRINGS)
    g = d['gates']
    nt, no = len(T_WIRINGS), len(OTHER_WIRINGS)
    perm = len(M.PERM_TARGETS) * M.PERM_MAX_STEPS * step
    # a point: T, its deals, its fits to permuted flies, the two other wirings, a guarded point
    point = nt + M.N_LABEL_DRAWS * nt + perm + no + N_SIZES * nw
    nc = int(g['max_candidates'])
    return {
        '0': len(identities_wanted(d)) + len(ALL_WIRINGS) + nw * sum((u, s) != (ONE, LIN) for u, s in starts) + nf * nw,
        '1': len(starts) * (n_params(few) * len(MAP_WIRINGS) + fit + fold),
        '2': maps + len(gains) * step + 3 * (fit + fold) + maps + fit + fold,
        '3': 3 * (maps + fit + fold),
        '4': int(g['max_points']) * point,
        '5': (nc * len(ALL_WIRINGS) * (len(PANELS) + len(OWN_PANELS)) + 2 * len(CARRIED_UNITS) * nt + nf * fit),
        'refs': sum(u != ONE for u in d['starts']) * (nt + no)}


def identities_wanted(design: Mapping) -> Tuple[str, ...]:
    """Step 0's identities: every path (PATHS) on the fit's wirings, '<path>@<wiring>'."""
    return tuple(f'{p}@{w}' for w in FIT_WIRINGS for p in PATHS)


# ---------------------------------------------------------------------------
# the profiles, the constants and the lock

def _log_profile(values: Mapping[str, float]) -> Dict[str, float]:
    """The log of a profile over its mean over the 36 glomeruli that have it, 0 (the mean) for one without (missing, or not
    above 0)."""
    v = {g: float(values.get(g, np.nan)) for g in free_glomeruli()}
    ok = [x for x in v.values() if x > 0]
    if not ok:
        raise ValueError('a profile without a value above 0')
    m = float(np.mean(ok))
    return {g: float(np.log(x / m)) if x > 0 else 0.0 for g, x in v.items()}


def fitted_port():
    """The fitted model's PN stage on megamat without a build of the model: E207's stage of the family at the fitted model's
    normalization (the PN stage does not depend on the wiring)."""
    from experiments import E207_antennal_lobe_sensitivity as E207
    kws = M._e171().base_kws(FITTED, 'real', PANEL)
    return L8.stage_at(E207.stage_of_port(PANEL), {k: float(kws[k]) for k in ('pn_inhadd', 'pn_inhsc')})


def measured_gains(stage, folds: Sequence[Sequence[str]]) -> dict:
    """E135's measured gains at ORN->PN as its fits start from them (`measured_gain_start`: the measured gain over the
    stage's own, 1 for a glomerulus whose dendrites do not follow its terminals), from the fit half's flies, over every
    megamat odor and without each fold's."""
    from experiments import E207_antennal_lobe_sensitivity as E207
    AL = _e135()
    ctx = E207.step1_context(stage)
    if set(ctx.odors) != {o for f in folds for o in f}:
        raise RuntimeError("E135's odors are not the folds'")

    def one(drop):
        odors = [o for o in ctx.odors if o not in set(drop)]
        t = ctx.fit_t['half_a'](odors)
        st = AL.measured_for(t, ctx.orn, ctx.orn_partners, ctx.partner_names)['step']
        return AL.measured_gain_start(st, AL.model_gains(stage, None, ctx.gl, odors))
    return dict(all=one(()), folds=[one(f) for f in folds], flies=list(ctx.halves['half_a']), glomeruli=list(ctx.gl))


def synapses_per_claw() -> Dict[str, float]:
    """The hemibrain's PN->KC synapses per claw by glomerulus: each claw's count over the mean over the claws, the mean
    over a glomerulus's claws."""
    S = hemibrain_claws()
    syn = pd.Series(S.to_numpy(dtype=float).sum(axis=1), index=claw_glomeruli())
    return {str(k): float(v) for k, v in (syn / syn.mean()).groupby(level=0).mean().items()}


def counted_apl() -> Dict[str, Dict[str, float]]:
    """APL's counted weight per bouton or claw by glomerulus at each of the five sites, on the hemibrain's wiring: the
    means whose logs E190's lock holds for its counted cell (0 there: no counted weight)."""
    logs = M.require_lock(check_git=False)['amendment_p2']['counted_cell']['counted_log']
    return {s: {str(g): float(np.exp(v)) if v != 0.0 else 0.0 for g, v in logs[s].items()} for s in APL_SITES}


def lock_profiles(folds: Sequence[Sequence[str]]) -> dict:
    """The measured profile behind each site's power, as the log over the mean by glomerulus (`_log_profile`)."""
    meas = measured_gains(fitted_port(), folds)
    out = {SITE_P: dict(source=("E135's measured gains (its fits' start: over the PN stage's own gain, 1 where the dendrites "
                                "do not follow), the fit half's flies at the fitted model's normalization"),
                        flies=meas['flies'], n_measured=len(meas['glomeruli']), all=_log_profile(meas['all']),
                        folds=[_log_profile(f) for f in meas['folds']]),
           SITE_K: dict(source="the hemibrain's PN->KC synapses per claw", all=_log_profile(synapses_per_claw()))}
    for s, v in counted_apl().items():
        out[s] = dict(source=f"{M.COUNTED_WEIGHT[s][0]}: APL's counted weight per {M.COUNTED_WEIGHT[s][1]}, the hemibrain",
                      all=_log_profile(v))
    return out


def lock_lobe() -> dict:
    """The antennal-lobe terms' counted profiles (E209's table by its sha256, the dataset that holds more of the 36
    glomeruli whole) and constants (kappa and q_max at the fitted model)."""
    table, free = L8.counted_table(), free_glomeruli()
    whole = L8.whole_glomeruli(table, free)
    if max(whole, key=lambda k: (whole[k], k)) != L8.COUNTED_DATASET:
        raise RuntimeError(f'the glomeruli held whole are {whole}, and the profiles are from {L8.COUNTED_DATASET}')
    c = L8.constants_of(fitted_port())
    return dict(table=f'results/{L8.COUNTED_FILE}', sha256=L8.COUNTED_SHA256, dataset=L8.COUNTED_DATASET,
                variant=L8.COUNTED_VARIANT, glomeruli_whole=whole, columns={k: v[2] for k, v in L8.COUNTED.items()},
                counted=L8.counted_profiles(table, free), kappa=c['kappa'], q_max=c['q_max'], constants=c,
                limits=("the table of PN rates carries a term's evoked rate alone: its own time course (the PN->LN loop's "
                        'delay) and its effect on the rates before the odor are the model\'s own'))


def fitted_losses() -> Dict[str, float]:
    """The fitted model's megamat stage error on strength of the fit wirings' mean views against the fit half ('fit', the
    value that every fall where fitted is read from) and the held-out half ('held'), from its saved runs."""
    E184 = M._e184()
    runs = {w: M._e171().start_of(FITTED, w, PANEL)[1] for w in FIT_WIRINGS}
    out = {}
    for kind in ('fit', 'held'):
        E = E184.read_entries(runs, kind)
        v = E184.s_mean(E, list(FIT_WIRINGS))
        out[kind] = float(M.loss_of(E184.residuals(E, v, weights=E184.entry_weights(E, v))))
    return out


def entry_text(spec: Mapping[str, str]) -> str:
    """An entry's text in one of the shared directory's notes: from its heading ('from') to the next line that starts with
    'to'."""
    text = (H.shared_dir() / spec['note']).read_text()
    a = text.index(spec['from'])
    b = text.find('\n' + spec['to'], a)
    return text[text.rfind('\n', 0, a) + 1:b + 1 if b > 0 else len(text)].rstrip() + '\n'


def standing_bars() -> dict:
    """The bars that no design sets: megamat's, each stage's own spread (E139's, the SD over the family's eight wirings,
    on strength and over every view) and the held-out panels' (E191's)."""
    e139 = _read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    stages = tuple(M._e136().LOSS_STAGES)
    allv = e139['beside']['spreads_all_views']
    return dict(megamat=BAR, se_times=SE_TIMES, keep_share=KEEP_SHARE, draws_beaten=DRAWS_BEATEN,
                stage_error=float(e139['spreads']['stage']), stage_error_all_views=float(allv['stage']),
                stages={s: float(e139['spreads'][s]) for s in stages}, stages_all_views={s: float(allv[s]) for s in stages},
                stages_source='E139_normalization_ladder/classes.json',
                panels={Q.key_name(k): v for k, v in N.PANEL_HOLD_BARS.items()}, kiwi=Q.KIWI_SPREAD)


def start_records(design: Mapping) -> Dict[str, dict]:
    """Every start of the design, in words, with its curve (a ceiling of None: none) and the values that its map reads set."""
    out = {}
    for u, ss in design['starts'].items():
        for s in ss:
            f = Form(units_of(u), STARTS[s])
            c = f.settings
            out[f.name] = dict(units=u, start=s, words=f.words, curve=dict(
                c, ceiling=c['ceiling'] if np.isfinite(c['ceiling']) else None),
                doses={x: SITES[x].value(SITES[x].dose_in(f.name)) for x in cell_sites(design, 'FEW')},
                ranges={x: [SITES[x].value(b) for b in SITES[x].bounds_in(f.name)] for x in CURVE_SITES})
    return out


def lock_contents(design: Mapping, status: str = 'draft') -> dict:
    """The lock of a design: the design as given, and what follows from it and the code (the registry's record of its
    sites, the starts, the profiles, constants and breadths, the bars, the fits' rules, the folds, the reads a step can
    ask for, the entry's text, the choices)."""
    E184 = M._e184()
    d = check_design(json.loads(json.dumps(design)))
    text = entry_text(d['spec'])
    folds = E184.fold_odors(M._megamat_odors())
    need = reads_per_step(d)
    return _js(dict(
        experiment=EXPERIMENT, status=status, script=SCRIPT, design=d, entry_text=text, entry_sha256=_sha_of(text),
        base=("the fitted model (E136's A1), both response counts of its own saved run on the wiring and panel held in "
              'every read (megamat at 0.0915 with APL on)'),
        wirings=dict(maps=list(MAP_WIRINGS), fit=list(FIT_WIRINGS), S=list(S_WIRINGS), T=list(T_WIRINGS)),
        loss=("E136's megamat stage error on strength by odor (E139's measure), on the mean views of the fit's two "
              'wirings against the fit half (half a), in one-fly units'),
        fitted_loss=fitted_losses(),
        sites={s: SITES[s].record() for s in sorted({x for c in d['cells'].values() for x in c})}, starts=start_records(d),
        free_glomeruli=free_glomeruli(), free_glomeruli_source=dict(lock='E184_lock.json',
                                                                   sha256=M.e184_lock().get('sha256')),
        profiles=lock_profiles(folds), lobe=lock_lobe(),
        breadth={b: {w: breadth_record(Breadth(**spec['breadth']), w, saved_breadth(w)) for w in ALL_WIRINGS}
                 for b, spec in {'record': dict(breadth={}), **d['bases']}.items()},
        breadth_sources=SOURCES, spontaneous=spontaneous_rates(),
        references={FITTED: {w: N.reference(FITTED, w, PANEL) for w in ALL_WIRINGS}}, bars=standing_bars(), outcomes=OUTCOMES,
        fit_rules=dict(source="E190's", step_sizes=list(M.STEP_SIZES), candidates=['ridge', 'free'],
                       free_ratio=M.FREE_RATIO, max_steps=M.MAX_STEPS, min_step_fall=M.MIN_STEP_FALL,
                       perm_max_steps=M.PERM_MAX_STEPS, perm_sets=[list(s) for s in E184.PERM_SETS],
                       folds=folds, fold_seed=E184.FOLD_SEED,
                       deals=dict(n=M.N_LABEL_DRAWS, first_seed=M.LABEL_FIRST_SEED, band=M.DRAW_BAND)),
        n_params={c: n_params(cell_sites(d, c)) for c in d['cells']}, identities=list(identities_wanted(d)),
        reads_at_most=dict(need, all=sum(need.values())), choices=list(CHOICES), time=_now(), host=_host(),
        **{k: v for k, v in _commits().items() if str(k).endswith(('_commit', '_dirty'))}))


def write_lock(final: bool = False) -> dict:
    """experiments/E208_lock.json written again from the design it holds: a draft, under which no read runs, unless
    `final`. A final lock is not rewritten: then `write_amendment`. Commit it, then `copy_lock`."""
    old = json.loads(LOCK_COPY.read_text())
    if old.get('status') == 'final':
        raise RuntimeError('the lock is final: change it with --part amend')
    rec = lock_contents(old['design'], 'final' if final else 'draft')
    LOCK_COPY.write_text(json.dumps(rec, indent=1) + '\n')
    return rec


def write_amendment(changes: Mapping[str, object], why: str) -> dict:
    """A change of the design written over a final lock as E190's amendments are (every earlier entry kept byte for byte,
    the new one appended, with who decided and why in `why`; `design_of` says what may change); commit it, then
    `copy_lock`."""
    if not changes or not str(why).strip():
        raise ValueError('a change and a reason are needed')
    old_text = LOCK_COPY.read_text()
    old = json.loads(old_text)
    if old.get('status') != 'final':
        raise RuntimeError('the lock is a draft: edit its design and run --part lock')
    am = dict(id=f'd{len(M.amendments_of(old)) + 1}', design_changes=dict(changes), why=str(why))
    design_of(dict(old, amendment_x=am))
    rec = M.amended_lock(old, am, _sha256_file(LOCK_COPY))
    text = json.dumps(_js(rec), indent=1) + '\n'
    if not M.amended_from(text, old_text):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    LOCK_COPY.write_text(text)
    return rec


def copy_lock(check_git: bool = True) -> str:
    """The committed lock copied to results/.../lock.json, refused unless committed and final, and unless the shared copy
    is absent, the same or the lock before its amendments (E192's protocol). Returns its sha256."""
    from kcq import stage_readings as R
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    mine = LOCK_COPY.read_text()
    if json.loads(mine).get('status') != 'final':
        raise PermissionError(f'{LOCK_COPY.name} is a draft')
    fresh(out_dir())
    if lock_path().exists():
        cur = lock_path().read_text()
        if cur == mine:
            return _sha256_file(lock_path())
        if not M.amended_from(mine, cur):
            raise PermissionError(f'{LOCK_COPY.name} is not {lock_path()} amended: not copied')
    _replace_text(lock_path(), mine)
    return _sha256_file(lock_path())


def sites_off_now(lock: Mapping) -> List[str]:
    """The sites taken out by the lock or by an amendment that the shared copy has already: a lane at an older commit, or
    one that is running, takes none of their reads from then on."""
    out = list(design_of(lock).get('sites_off') or ())
    for a in M.amendments_of(_read_json(lock_path()) or {}):
        out = list((a.get('design_changes') or {}).get('sites_off', out))
    return out


def require_lock(check_git: bool = True) -> dict:
    """The final lock, committed with no uncommitted change (unless not `check_git`), results/.../lock.json the same
    bytes or the same lock with amendments appended (E190's rule), its sites as the registry has them now and E209's table
    the one it names; 'design' is the design in force (`design_of`). PermissionError otherwise."""
    from kcq import stage_readings as R
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    mine = LOCK_COPY.read_text()
    lock = json.loads(mine)
    if lock.get('status') != 'final':
        raise PermissionError(f'{LOCK_COPY.name} is a draft: no read runs')
    changed = [s for s, r in lock['sites'].items() if s not in SITES or _js(SITES[s].record()) != r]
    if changed or lock['bars']['megamat'] != BAR or lock['lobe']['sha256'] != L8.COUNTED_SHA256:
        raise PermissionError(f"the code's sites, bar or counted table are not the lock's: {changed or BAR}")
    fresh(out_dir())
    if not lock_path().exists() or not M.amended_from(lock_path().read_text(), mine):
        raise PermissionError(f'{lock_path()} is neither {LOCK_COPY.name} nor it amended (--part copy-lock)')
    lock['design'] = dict(design_of(lock), sites_off=sites_off_now(lock))
    lock['sha256'] = _sha256_file(LOCK_COPY)
    lock['results_sha256'] = _sha256_file(lock_path())
    return lock


def _repo_roots() -> List[Path]:
    import hong2p
    import pyolfsysm
    return [Path(H.HERE).resolve(), Path(pyolfsysm.__file__).resolve().parents[1],
            Path(hong2p.__file__).resolve().parents[1]]


def dirty_modules(roots: Optional[Sequence[Path]] = None) -> List[str]:
    """The Python files this process has loaded from this repository, olfsysm (pyolfsysm) or hong2p that git does not
    track or that have uncommitted changes. Another session's unfinished files beside them do not count."""
    files = {Path(f).resolve() for m in list(sys.modules.values()) for f in [getattr(m, '__file__', None)] if f}
    bad = []
    for root in (_repo_roots() if roots is None else [Path(r).resolve() for r in roots]):
        mine = sorted(str(f.relative_to(root)) for f in files
                      if f.suffix == '.py' and f.is_relative_to(root) and 'venv' not in f.relative_to(root).parts)
        if not mine:
            continue

        def git(*a):
            return subprocess.run(['git', '-C', str(root), *a, '--', *mine], capture_output=True, text=True, check=True
                                  ).stdout.splitlines()
        tracked = set(git('ls-files'))
        bad += [f'{root.name}/{f}' for f in sorted((set(mine) - tracked) | set(git('diff', '--name-only', 'HEAD')))]
    return bad

READ_MODULES: Tuple[str, ...] = (
    'E10_joint_fit', 'E69_kc_firing_ceiling', 'E75_glomerulus_apl_profile', 'E77_input_screen', 'E83_cross_wiring_fit',
    'E92_gain', 'E134_population_baseline', 'E135_antennal_lobe_dendrites', 'E139_normalization_ladder',
    'E163_claw_forms', 'E204_dendrite_fall_levels', 'E207_antennal_lobe_sensitivity', 'E208_antennal_lobe_terms')


def require_clean() -> None:
    """RuntimeError unless every module a read runs is committed (those imported on use are imported first); the harness
    refuses an olfsysm that is not a clean build of its checkout's C++ (E190's rule)."""
    import importlib
    for f in (M._e136, M._e161, M._e162, M._e171, M._e183, M._e184, M._e185, M._e187, M._e188, M._e189, M._a2):
        f()
    for m in READ_MODULES:
        importlib.import_module(f'experiments.{m}')
    bad = dirty_modules()
    if bad:
        raise RuntimeError(f'uncommitted code would run: {bad[:8]}; commit it first')


# ---------------------------------------------------------------------------
# step 0, the identities

def identity_path() -> Path:
    return out_dir() / 'identity.json'


def identity(which: str) -> dict:
    """One of step 0's identities, '<path>@<wiring>': every number that enters by the path (PATHS) at its start and every
    gain at 1, taken through the path, against the fitted model's saved megamat run (E171's start): the claw x bouton matrix;
    the table of PN rates with olfsysm's own numbers of the lobe set beside it; APL's weights with the start's scales; the
    curve switched on at its linear setting; the breadth of record as a sum over the APL16 input's 16 odors. Exact with 0
    differing counts and responses with APL on and off and both of the hold's factors exactly 1."""
    path, _, wiring = which.partition('@')
    co = {s: {str(p): 0.0 for p in SITES[s].params()} for s in PATHS[path]}
    form = Form('', 'LIN-cb') if path == 'curve' else form_of(FITTED)
    br = Breadth() if path == 'breadth' else None
    zero = {t: {g: 0.0 for g in free_glomeruli()} for t in GAIN_SITES}
    rr = hold_and_run(form, wiring, PANEL, co, f'E208 identity {which}', ReadContext(profiles=zero), br)
    rec = dict(against=str(rr['start_run'].tag), differ=Q.counts_differ(rr['out'], rr['start_run']),
               thr_factor=float(rr['hold']['thr_factor']), apl_factor=float(rr['hold']['apl_factor']),
               hold_n_sims=int(rr['hold']['n_sims']), params_equal_start=_js(rr['params']) == _js(rr['start_params']),
               pn=rr['pn'], seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    same = True
    if br is not None:
        s = M._e161().breadth_over(breadth_counts(br, wiring)[0].astype(float)).reindex(rr['breadth_series'].index)
        same = bool(np.array_equal(s.to_numpy(dtype=float), rr['breadth_series'].to_numpy(dtype=float)))
        rec['sum_over_odors_is_the_series'] = same
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()) and rec['thr_factor'] == 1.0
                        and rec['apl_factor'] == 1.0 and same)
    del rr
    gc.collect()
    return rec


def part_identity(which: Optional[Sequence[str]] = None) -> dict:
    """Step 0: each identity, written to identity.json as it ends (one recorded exact under this lock is not run again).
    A check that raises is a failed identity, outcome (z); a missing file is not (it ends the part)."""
    lock = require_lock()
    require_clean()
    chain = M._lock_chain(lock) | {lock['results_sha256']}
    wanted = identities_wanted(lock['design'])
    for k in (which or wanted):
        if k not in wanted:
            raise ValueError(f'{k!r}: one of {wanted}')
        fresh(out_dir())
        old = _read_json(identity_path()) or {}
        if (old.get(k) or {}).get('exact') and old[k].get('lock_sha256') in chain:
            print(f'E208 identity {k}: recorded exact before', flush=True)
            continue
        r = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), lock_sha256=lock['sha256'],
                 **_commits())
        try:
            r.update(identity(k))
        except (RuntimeError, ValueError) as e:
            r.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
        _write_json(identity_path(), dict(_read_json(identity_path()) or {}, **{k: _js(r)}))
        print(f"E208 identity {k}: exact {r['exact']}, differ {r.get('differ')}, hold x{r.get('thr_factor')} / "
              f"x{r.get('apl_factor')}{', ' + r['error'] if 'error' in r else ''}", flush=True)
    return _read_json(identity_path())


def identity_state(lock: Mapping, rec: Optional[Mapping] = None) -> str:
    """'exact' (every identity the design asks for exact under the lock or one it was amended from), 'failed' (one
    failed: outcome (z)) or 'missing'."""
    if rec is None:
        fresh(out_dir())
        rec = _read_json(identity_path()) or {}
    chain = M._lock_chain(lock) | {x for x in (lock.get('results_sha256'),) if x}
    ex = [(rec.get(k) or {}).get('exact') if (rec.get(k) or {}).get('lock_sha256') in chain else None
          for k in identities_wanted(lock['design'])]
    return 'failed' if any(x is False for x in ex) else 'exact' if ex and all(x is True for x in ex) else 'missing'


# ---------------------------------------------------------------------------
# the lanes

def identities_of_record(row: Mapping) -> Dict[str, str]:
    """The identities of record a read stands on beside step 0: E171's for the fitted model; off megamat E192's
    amendment a1's (its start); under a map or in a local form E191's part I (E190's for one unit per glomerulus, whose
    units are E187's, and for the coupled units)."""
    form, panel = form_of(str(row['form'])), str(row['panel'])
    out = dict(M.identities_of_record(dict(context=FITTED, panel=PANEL)))
    if panel != PANEL:
        out['E192 a1'] = Q.identity_state(Q.require_lock(check_git=False), Q.A1_IDENTITIES)
    if form.units in ('G', 'L1'):
        out['E190'] = M.identity_state(M.require_lock(check_git=False))
    if form.units in ('L0', 'ZQ4') or form.arm != N.LINEAR:
        out['E191'] = N.identity_state(N.require_lock(check_git=False))
    if form.settings is not None:
        out['E191 curve'] = N.identity_state(N.require_lock(check_git=False), N.OPTION_IDENTITIES)
    return out


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with its tables beside (<tag>_params.csv: every site's
    parameters' values), its row in reads_<host>_<lane>.csv (the tuned threshold and APL scales as absolute values, APL
    on and off, and the hold's factors beside the fitted model's) and its provenance (E190's `save_read` with this
    experiment's listed read)."""
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183, F = M._e161(), M._e183(), M._e136()
    tag, wiring, panel = str(row['tag']), str(row['wiring']), str(row['panel'])
    out, hd, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    br = rr.get('breadth')
    if br is not None:
        tab['breadth'] = rr['breadth_series'].reindex(tab.index).to_numpy()
    pv = pd.DataFrame([dict(site=s, param=g, coord=float(c), value=SITES[s].value(c))
                       for s, v in rr['coords'].items() for g, c in v.items()],
                      columns=['site', 'param', 'coord', 'value'])
    meta = {k: str(row.get(k, '')) for k in ROW_META}
    build, pn = rr.get('build') or {}, rr.get('pn') or {}
    curve = rr['form'].get('settings') or {}
    bracket = list(N.GAIN_APL_BRACKET) if form_of(meta['form']).gain else \
        list(E161.HOLD_FORMS[E161.HOLD_FORM]['apl_bracket'])
    info = _js(dict({k: v for k, v in meta.items() if k != 'form'}, model='C2', reading='read', experiment=EXPERIMENT,
                    tag=tag, apl_form=meta['form'], start=FITTED, profiles=str(row['profiles']), params=p,
                    params_off=poff, start_params=rr['start_params'], start_run=rr['start_run'].tag,
                    hold_form=E161.HOLD_FORM, apl_bracket=bracket, form=rr['form'], coords=rr['coords'],
                    factor_record=rr['factor_record'], pn=pn or None, apl_off=rr.get('apl_off'),
                    acting=rr['acting'], model_kws=rr['model_kws'], breadth=None if br is None else br.__dict__,
                    apl_unit_build={k: v for k, v in build.items() if k != 'units'} or None,
                    hold={k: v for k, v in hd.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith(('e183_', 'e163_', 'extra_kws.'))}))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        _put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
        pv.to_csv(Path(d) / f'{tag}_params.csv', index=False)
        if rr.get('pn_table') is not None:
            _put_parquet(rr['pn_table'], Path(d) / f'{tag}_pn_table.parquet')
        if rr.get('potentials') is not None:
            _put_parquet(rr['potentials'], Path(d) / f'{tag}_unit_potentials.parquet')
    fr = (rr['factor_record'] or {}).get('parts') or []
    clip = pn.get('clip') or {}
    rec = dict(tag=tag, **meta, start=FITTED, profiles=str(row['profiles']), hold_form=E161.HOLD_FORM,
               n_units=int(build.get('n_units', 1)), **{k: float(v) for k, v in p.items()},
               **{f'off_{k}': float(v) for k, v in poff.items()},
               **{f'start_{k}': float(v) for k, v in rr['start_params'].items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        rec.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    co = E183.read_coresponse(rr, tag, wiring) if panel == PANEL else \
        E183.read_coresponse(rr, tag, wiring, panel, M._e189().V2_CO_READING) if panel == V2 else {}
    off = rr.get('apl_off') or {}
    rec.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hd['thr_factor'], apl_factor=hd['apl_factor'], at_bound_thr=hd['at_bound_thr'],
               at_bound_apl=hd['at_bound_apl'], hold_n_sims=hd['n_sims'], apl_off_against=off.get('against'),
               apl_off_spike_counts_differ=off.get('apl_off_spike_counts_differ'),
               value_min=float(pv['value'].min()) if len(pv) else None,
               value_max=float(pv['value'].max()) if len(pv) else None,
               factor_min=min((r['factor_min'] for r in fr), default=1.0),
               factor_max=max((r['factor_max'] for r in fr), default=1.0), curve_reference=rr['form'].get('reference'),
               curve_n=curve.get('n'), curve_ceiling=curve.get('ceiling'), curve_thr=curve.get('thr'),
               **{f'breadth_{k}': None if br is None else ' '.join(v) if isinstance(v, tuple) else v
                  for k, v in (br or Breadth()).__dict__.items()},
               pn_rates_set=rr.get('pn_table') is not None, pn_n_clipped=clip.get('n_clipped'),
               pn_share_clipped=clip.get('share_clipped'),
               **{f'{c}_sha256': built.info['e183_weights_sha256'][c] for c in E183.CELLS},
               W_sha256=built.info.get('e163_W_sha256'), **co, seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'],
               host=_host(), lane=lane, time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               input_sha256=frame_sha256(built.orn), lock_sha256=lock['sha256'], **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', rec)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')}, params=p,
                               params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return rec


def run_read(row: Mapping, lock: Mapping) -> dict:
    """One listed read without claiming or saving: `hold_and_run` with its profiles' parameters, in the context of its odor
    fold and deal (`context_of`) and on the base's breadth (`change_of`), whose counts must be those the lock records."""
    form, wiring, panel = form_of(str(row['form'])), str(row['wiring']), str(row['panel'])

    def number(k):
        return None if row.get(k) in (None, '') else int(row[k])
    fold, own = number('fold'), str(row.get('without') or '')
    if form.base:
        rec = lock['breadth'][form.base][wiring]
        if breadth_record(Breadth(**lock['design']['bases'][form.base]['breadth']), wiring)['sha256'] != rec['sha256']:
            raise RuntimeError(f"{row['tag']}: the base's breadth on {wiring} is not the lock's")
    br = change_of(lock['design'], form.name, fold, lock['fit_rules']['folds'], own)
    return hold_and_run(form, wiring, panel, row_coords(row), f"E208 {row['tag']}",
                        context_of(lock, fold, number('deal')), br)


def read(row: Mapping, lane: str, lock: Mapping, reclaim: bool = False) -> Optional[dict]:
    """One listed read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed
    elsewhere; released on failure), refused unless the design lets it run and its identities of record are exact."""
    from experiments import E134_population_baseline as B
    tag = str(row['tag'])
    ok, why = row_open(row, lock['design'])
    if not ok:
        raise RuntimeError(f'{tag}: {why}')
    bad = {k: s for k, s in identities_of_record(row).items() if s != 'exact'}
    if bad:
        raise RuntimeError(f'{tag}: the identities of record are {bad}')
    if tag in done_tags():
        return None
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E208 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(row, lock)
        out = save_read(row, rr, lane, lock)
        print(f"E208 {tag}: {out['seconds']:.0f} s, peak {out['peak_rss_gb']} GB, response rate on {out['rate_on']:.4f} "
              f"/ off {out['rate_off']:.4f}, hold x{out['thr_factor']:.4g} / x{out['apl_factor']:.4g} in "
              f"{out['hold_n_sims']} simulations", flush=True)
        del rr
        gc.collect()
        return out
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed map read is the one that the lock's sites and starts give: its label and its
    parameter's coordinate."""
    for r in rl[rl['what'] == 'map'].to_dict('records') if len(rl) else []:
        S, g = SITES[r['site']], r['param']
        name = map_label(r['site'], g, r['form'])
        want = {r['site']: [name, _sha_of(profile_text({g: S.dose_in(r['form'])}))]}
        if r['label'] != name or json.loads(r['profiles']) != want or r['wiring'] not in MAP_WIRINGS:
            raise RuntimeError(f"{r['tag']}: a map read that is not the lock's")


def part_read(lane: str, reverse: bool = False, reclaim: bool = False, what: Optional[Sequence[str]] = None,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of the read list in its order (from the end with `reverse`; only the kinds `what` where given), by claims,
    skipping what is done, claimed elsewhere, waits for its reference or uses a site taken out, under the committed final
    lock, committed code and exact identities (a failed one stops every lane: outcome (z)). The list is read again after
    each read, so rows listed meanwhile are taken; the lane ends when none is left to it. Once the memory passes
    `max_rss_gb` the process exits with EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    require_clean()
    st = identity_state(lock)
    if st == 'failed':
        raise RuntimeError('an identity of step 0 failed (outcome (z)); no read runs')
    if st != 'exact':
        log(f'E208 lane {lane}: step 0 is not recorded exact under this lock (--part identity); no read runs yet')
        return 0
    n, tried = 0, set()
    while True:
        rl = read_list().sort_values('order', ascending=not reverse)
        check_listed(rl, lock)
        lock['design'] = dict(lock['design'], sites_off=sites_off_now(lock))
        if what:
            rl = rl[rl['what'].isin(what)]
        done = done_tags()
        row = next((r for r in rl.to_dict('records') if r['tag'] not in done and r['tag'] not in tried
                    and row_open(r, lock['design'])[0] and not row_waits(r)), None)
        if row is None:
            break
        tried.add(row['tag'])
        if read(row, lane, lock, reclaim) is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E208 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E208 lane {lane}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open, what it waits for or why it is closed), and the counts."""
    rl = read_list()
    design = require_lock(check_git=False)['design']
    done = done_tags()
    cdir = _sub('claims')
    fresh(cdir)
    claims = {p.name for p in cdir.glob('*')}

    def state(r):
        if r['tag'] in done or r['tag'] in claims:
            return 'done' if r['tag'] in done else 'claimed'
        ok, why = row_open(r, design)
        return why if not ok else f'waits for {row_waits(r)}' if row_waits(r) else 'open'
    rl['state'] = [state(r) for r in rl.to_dict('records')]
    if len(rl):
        log(rl.groupby(['step', 'what', 'state']).size().to_string())
    log(f"{len(rl)} reads listed and {len(identities_wanted(design))} identities, of the cap {design['read_cap']}")
    return rl


# ---------------------------------------------------------------------------
# the entries of the loss: the frame is the fitted model on the fit's two wirings

KINDS: Tuple[str, ...] = ('fit', 'views')               # strength against half a; every view against half a (the wall)
BASE_LABEL = 'base'
_FRAMES: Dict[str, object] = {}
_WEIGHTS: Dict[tuple, tuple] = {}                 # (kind, the reference's bytes): (its frame, the weights)


def _read_kind(runs: Mapping[str, object], kind: str, stages=None, perms: bool = False):
    if kind in ('fit', 'held'):
        return M._e184().read_entries(runs, kind, perms=perms, stages=stages)
    return M.read_entries_all(runs, 'fit', stages=stages)


def frame(kind: str):
    """The fitted model's entries on the fit's wirings (E184's `Entries`; `kind` 'fit': strength against half a with the
    means of E136's 20 permuted references; 'held': strength against half b; 'views': every view against half a), cached in
    entries/frame_<kind>.parquet."""
    if kind in _FRAMES:
        return _FRAMES[kind]
    E184 = M._e184()
    p = entries_dir() / f'frame_{kind}.parquet'
    if p.exists():
        f = pd.read_parquet(p)
    else:
        runs = {w: M._e171().start_of(FITTED, w, PANEL)[1] for w in FIT_WIRINGS}
        E = _read_kind(runs, kind, perms=kind == 'fit')
        f = E.frame.copy()
        for k, m in E.perm_means.items():
            f[f'perm{k}'] = np.asarray(m, dtype=float)
        _put_parquet(f, p)
    pc = [c for c in f.columns if str(c).startswith('perm')]
    _FRAMES[kind] = E184.Entries(frame=f.drop(columns=pc),
                                 stages=tuple(dict.fromkeys(f.index.get_level_values('stage'))),
                                 perm_means={int(c[4:]): f[c].to_numpy(dtype=float) for c in pc})
    return _FRAMES[kind]


def frame_weights(kind: str, mean: Optional[np.ndarray] = None) -> np.ndarray:
    """Every entry's weight at the fitted model's mean views (E190's: every point is weighted as the base)."""
    E184, E = M._e184(), frame(kind)
    key = (kind, None if mean is None else np.asarray(mean).tobytes())
    if key not in _WEIGHTS or _WEIGHTS[key][0] is not E:
        _WEIGHTS[key] = (E, E184.entry_weights(E, E184.s_mean(E, list(FIT_WIRINGS)), mean))
    return _WEIGHTS[key][1]


def e191_base_tag(form: str, wiring: str) -> Optional[str]:
    """E191's saved megamat read of a map under one APL at the fitted model with no gain, its tag; None for any other
    form."""
    f = form_of(form)
    return None if f.units or f.base or f.map in (N.LINEAR, N.LIN) else N.read_tag(FITTED, f.arm, PANEL, wiring)


def _on_hand(tag: str, dirs: Sequence[Path]) -> bool:
    return any((Path(d) / f'{tag}_run.json').exists() for d in dirs)


def base_run(form: str, wiring: str, panel: str = PANEL):
    """A form's base (no gain): the fitted model's saved run, this experiment's base read, or E191's saved read of the
    map; None if none is on hand."""
    form = base_form(form)
    if form == FITTED:
        return start_of(wiring, panel)[1]
    r = load_run(read_tag(form, BASE_LABEL, panel, wiring))
    t = e191_base_tag(form, wiring) if panel == PANEL else None
    return r if r is not None or t is None else N.load_run(t)


def base_missing(form: str, wirings: Sequence[str], panel: str = PANEL) -> List[str]:
    """The wirings on which a form's base has no saved read."""
    form = base_form(form)
    if form == FITTED:
        return []
    fresh(*N.read_dirs())
    return [w for w in wirings if not _on_hand(read_tag(form, BASE_LABEL, panel, w), read_dirs())
            and not (panel == PANEL and e191_base_tag(form, w) and _on_hand(e191_base_tag(form, w), N.read_dirs()))]


def entry_values(form: str, label: str, wiring: str, kind: str) -> Optional[np.ndarray]:
    """A read's entries (or a form's base's, label 'base') aligned to `frame(kind)`, cached in
    entries/<tag>_<kind>.parquet; None while the run is not on hand."""
    E0 = frame(kind)
    form = base_form(form) if label == BASE_LABEL else form
    if form == FITTED and label == BASE_LABEL and wiring in E0.frame.columns:
        return E0.frame[wiring].to_numpy(dtype=float)
    tag = read_tag(form, label, PANEL, wiring)
    p = entries_dir() / f'{tag}_{kind}.parquet'
    if p.exists():
        return pd.read_parquet(p)['value'].reindex(E0.frame.index).to_numpy(dtype=float)
    run = base_run(form, wiring) if label == BASE_LABEL else load_run(tag)
    if run is None:
        return None
    s = _read_kind({wiring: run}, kind, stages=E0.stages).frame[wiring].reindex(E0.frame.index)
    _put_parquet(pd.DataFrame({'value': s}), p)
    return s.to_numpy(dtype=float)


def mean_views(per_wiring: Sequence[np.ndarray]) -> np.ndarray:
    """The wirings' mean views (E184's NaN-aware mean)."""
    fr = pd.DataFrame(np.array(per_wiring).T)
    return M._e184().s_mean(M._e184().Entries(frame=fr, stages=()), list(fr.columns))


def reads_held() -> Dict[str, bool]:
    """Every done read's tag and whether its hold met both response rates (neither factor at its bracket's bound, both rates
    within E136's 0.005 of their targets)."""
    def ok(r):
        flags = [str(r.get(k)).lower() in ('true', '1', '1.0') for k in ('at_bound_thr', 'at_bound_apl')]
        off = [abs(float(r[f'rate_{c}']) - float(r[f'frac_{c}_target'])) for c in ('on', 'off')]
        return not any(flags) and max(off) <= HOLD_TOL
    return {str(r['tag']): ok(r) for r in reads_table().to_dict('records')}


def point_values(form: str, label: str, held: Mapping[str, bool], kinds: Sequence[str] = ('fit', 'views')) -> Optional[dict]:
    """A point's mean views on the fit's wirings per kind (`frame`; 'v' against half a, 'v_all' over every view, 'v_held'
    against half b) and whether its holds were met; None while one of its reads is not done (RuntimeError for a done read
    that does not load: NFS)."""
    out = {}
    tags = [read_tag(form, label, PANEL, w) for w in FIT_WIRINGS]
    if label != BASE_LABEL and not all(t in held for t in tags):
        return None
    for kind in kinds:
        vals = [entry_values(form, label, w, kind) for w in FIT_WIRINGS]
        if any(v is None for v in vals):
            if label == BASE_LABEL:
                return None
            raise RuntimeError(f'{form} {label}: a read is done but does not load (NFS: try again later)')
        out[{'fit': 'v', 'views': 'v_all', 'held': 'v_held'}[kind]] = mean_views(vals)
    return dict(out, held=all(held.get(t, True) for t in tags))


def point_residuals(CM, v: np.ndarray, target: str) -> np.ndarray:
    """A point's residuals against a fit's flies (targets x entries), weighted as the fitted model's (E190's form)."""
    E184, E = M._e184(), frame('fit')
    if target == 'true':
        return np.atleast_2d(E184.residuals(E, v, weights=frame_weights('fit')))
    return np.array([E184.residuals(E, v, mean=E.perm_means[i], weights=frame_weights('fit', E.perm_means[i]))
                     for i in E184.PERM_SETS[M.PERM_TARGETS.index(target)]])


def held_residuals(v_held: np.ndarray) -> np.ndarray:
    """A point's residuals against half b, weighted as the fitted model's."""
    return M._e184().residuals(frame('held'), v_held, weights=frame_weights('held'))


def all_residuals(v_all: np.ndarray) -> np.ndarray:
    return M._e184().residuals(frame('views'), v_all, weights=frame_weights('views'))


def wall_errors(v_all: np.ndarray) -> Dict[str, float]:
    """Each megamat stage's error over every view of the fit's wirings' mean views."""
    E184 = M._e184()
    return E184.errors_of(frame('views'), E184.residuals(frame('views'), v_all))


def reference_loss(target: str = 'true') -> float:
    """The fitted model's own loss on the fit's wirings against a fit's flies: every fall where fitted is read from it."""
    E = frame('fit')
    v = M._e184().s_mean(E, list(FIT_WIRINGS))
    return float(M.loss_of(point_residuals(None, v, target)))


def wall_reference(lock: Mapping) -> dict:
    """The guard on the fit's wirings (E190's wall): the fitted model's error over every view by stage plus that stage's
    own spread."""
    base = wall_errors(M._e184().s_mean(frame('views'), list(FIT_WIRINGS)))
    sp = lock['bars']['stages_all_views']
    return dict(base={s: base[f'{s}_error'] for s in sp}, spreads=dict(sp),
                ceiling={s: base[f'{s}_error'] + float(v) for s, v in sp.items()})


# ---------------------------------------------------------------------------
# the maps

def maps_ready(sites: Sequence[str], form: str, held: Mapping[str, bool]) -> bool:
    """Whether every map read of the sites in a form is done, and the form's start on the fit's wirings on hand."""
    return (all(read_tag(form, map_label(s, g, form), PANEL, w) in held for s in sites for g in SITES[s].params()
                for w in MAP_WIRINGS) and not base_missing(form, FIT_WIRINGS))


def site_columns(site: str, form: str, held: Mapping[str, bool]) -> Tuple[Dict[str, np.ndarray], Dict[str, str]]:
    """A site's map in a form (entries x parameters, by kind, weighted as the fitted model's mean views), per unit of a
    fit's variable (`Site.scale_in`): each parameter's change from the form's start on the hemibrain's wiring over its
    dose; 0 for one whose map read could not hold a response rate (it stays where it changes nothing)."""
    S = SITES[site]
    params, dose, scale = list(S.params()), S.dose_in(form), S.scale_in(form)
    out, excluded = {}, {}
    for kind in KINDS:
        w0 = frame_weights(kind)
        base = {w: entry_values(form, BASE_LABEL, w, kind) for w in MAP_WIRINGS}
        A = np.zeros((len(w0), len(params)))
        for j, g in enumerate(params):
            lab = map_label(site, g, form)
            if not all(held[read_tag(form, lab, PANEL, w)] for w in MAP_WIRINGS):
                excluded[f'{site}:{g}'] = 'a map read whose hold did not meet a response rate'
                continue
            cols = []
            for w in MAP_WIRINGS:
                v = entry_values(form, lab, w, kind)
                if v is None:
                    raise RuntimeError(f'{site} {g} {w}: a map read is done but does not load (NFS: try again later)')
                cols.append((v - base[w]) / dose)
            A[:, j] = w0 * np.nan_to_num(mean_views(cols)) * scale
        out[kind] = A
    return out, excluded


def assemble_cell(cell: str, sites: Sequence[str], form: str, blocks: Mapping[str, Mapping[str, np.ndarray]],
                  base: Mapping, excluded: Mapping[str, str]):
    """A cell's linearization at a form's base (E190's CellMap, its coordinates every parameter of the cell's sites in
    order, scaled to the box): the sites' maps side by side; the base's residuals on the fit's wirings against half a and
    each permuted reference."""
    E184 = M._e184()
    E = frame('fit')
    names = [f'{s}:{g}' for s in sites for g in SITES[s].params()]
    perm = {k: E184.residuals(E, base['v'], mean=m, weights=frame_weights('fit', m)) for k, m in E.perm_means.items()}
    return M.CellMap(cell=cell, context=form, names=names, to_gains=np.eye(len(names)),
                     A=np.hstack([blocks[s]['fit'] for s in sites]),
                     r0=E184.residuals(E, base['v'], weights=frame_weights('fit')), r0_perm=perm, odors=E.odors_of(),
                     stage=np.asarray(E.frame.index.get_level_values('stage')), stages=E.stages,
                     A_all=np.hstack([blocks[s]['views'] for s in sites]), r0_all=all_residuals(base['v_all']),
                     stage_all=np.asarray(frame('views').frame.index.get_level_values('stage')),
                     excluded={k: v for k, v in excluded.items() if k.partition(':')[0] in sites})


def cell_map(cell: str, sites: Sequence[str], form: str, held: Mapping[str, bool], columns: Optional[dict] = None):
    """A cell's CellMap in a form from its saved map reads (`columns`: the sites' columns taken before, by site and form,
    added to)."""
    columns = {} if columns is None else columns
    for s in sites:
        if (s, form) not in columns:
            columns[(s, form)] = site_columns(s, form, held)
    bl = {s: columns[(s, form)] for s in sites}
    return assemble_cell(cell, sites, form, {s: b[0] for s, b in bl.items()}, point_values(form, BASE_LABEL, held),
                         {k: v for b in bl.values() for k, v in b[1].items()})


def sites_of(names: Sequence[str]) -> List[str]:
    """The sites of a fit's variables ('<site>:<parameter>'), in order."""
    return list(dict.fromkeys(n.partition(':')[0] for n in names))


def split_coords(names: Sequence[str], u: Sequence[float], form: str) -> Dict[str, Dict[str, float]]:
    """A point's coordinates by site and parameter in a form (the nonzero ones; a site with none left out)."""
    out: Dict[str, Dict[str, float]] = {}
    for n, v in zip(names, np.asarray(u, dtype=float)):
        if v != 0.0:
            s, _, g = n.partition(':')
            out.setdefault(s, {})[g] = float(v) * SITES[s].scale_in(form)
    return out


def variable_bounds(names: Sequence[str], form: str) -> np.ndarray:
    """Each variable's range in a fit's box (variables x 2)."""
    by = {s: np.array(SITES[s].bounds_in(form)) / SITES[s].scale_in(form) for s in sites_of(names)}
    return np.array([by[n.partition(':')[0]] for n in names])


def inside_box(CM, u: Sequence[float]) -> np.ndarray:
    """A point inside the box (E190's `clip_box`) and each site's own range."""
    b = variable_bounds(CM.names, CM.context)
    return np.clip(np.asarray(M.clip_box(CM, np.asarray(u, dtype=float)), dtype=float), b[:, 0], b[:, 1])


def at_ends(names: Sequence[str], u: Sequence[float], form: str) -> np.ndarray:
    """Which of a point's variables are at an end of their range."""
    u, b = np.asarray(u, dtype=float), variable_bounds(names, form)
    return (u != 0) & ((u <= b[:, 0] + 1e-9) | (u >= b[:, 1] - 1e-9))


# ---------------------------------------------------------------------------
# the solves (pure where they take their inputs)

def dose_multiplier(scores: Mapping[str, float], units: Sequence[str], ratio: float = M.FREE_RATIO) -> float:
    """The multiplier that gives log-gains a factor whose 90th over 10th percentile over `units` (each unit's glomerulus)
    is `ratio` (E183's `dose_scale` rule); ValueError where the percentiles coincide."""
    E183 = M._e183()
    x = np.array([float(scores.get(str(g), 0.0)) for g in units])
    lo, hi = np.quantile(x, E183.QUANTILES, method=E183.QUANTILE_METHOD)
    if not hi > lo:
        raise ValueError(f"the step's 10th and 90th percentiles coincide ({lo})")
    return float(np.log(ratio) / (hi - lo))


def apl_multiplier(site: str, scores: Mapping[str, float]) -> float:
    """The multiplier at one of APL's sites (E183's `dose_scale` over its units on the hemibrain's wiring, of which it
    reads each one's glomerulus and KC alone)."""
    E183, S = M._e183(), hemibrain_claws()
    units = S.columns if E183.SITES[site][1] == 'bouton' else S.index
    return E183.dose_scale(site, scores, S, pd.Series(1.0, index=units), M.FREE_RATIO)[0]


def free_step(names: Sequence[str], step: np.ndarray, form: str) -> Tuple[np.ndarray, dict]:
    """The free step scaled site by site to E190's dose (`Site.multiplier`; a site without one takes it as solved); a site
    whose part cannot be dosed is left at 0."""
    step = np.asarray(step, dtype=float)
    out, rec = np.zeros_like(step), {}
    of = np.array([n.partition(':')[0] for n in names])
    for site, co in split_coords(names, step, form).items():
        try:
            a = 1.0 if SITES[site].multiplier is None else float(SITES[site].multiplier(co))
        except ValueError as e:
            rec[site] = dict(multiplier=0.0, why=str(e))
            continue
        out[of == site] = a * step[of == site]
        rec[site] = dict(multiplier=a)
    return out, rec


@contextlib.contextmanager
def solved_inside(bounds: np.ndarray):
    """E184's solves (`ridge` and what calls it: `loo_loss`, `choose_lambda`, `ridge_solution`) with each variable inside
    its own range (`bounds`, variables x 2) in place of +-ln 4, for the block: a one-sided number is never solved under its
    bound."""
    from scipy.optimize import lsq_linear
    E184, b = M._e184(), np.asarray(bounds, dtype=float)
    own = E184.ridge

    def ridge(A, r0, lam, s_max=None):
        k = A.shape[1]
        AA, y = (np.vstack([A, np.sqrt(lam) * np.eye(k)]), np.concatenate([-r0, np.zeros(k)])) if lam > 0 else (A, -r0)
        return lsq_linear(AA, y, bounds=(b[:, 0], b[:, 1]), method='bvls' if k <= 80 else 'trf').x
    E184.ridge = ridge
    try:
        yield E184
    finally:
        E184.ridge = own


def solve_candidates(CM, x_cur: np.ndarray, R_cur: np.ndarray, A: np.ndarray, drop_odors: Sequence[str] = ()
                     ) -> Dict[str, dict]:
    """A step's two candidates (E190's `solve_candidates` for any sites, inside each parameter's own range): 'ridge', its
    strength chosen by leaving one odor out, and 'free', the bounded least squares scaled to the dose; the entries of
    `drop_odors` never enter."""
    x_cur = np.asarray(x_cur, dtype=float)
    rows = M._rows(CM, drop_odors)
    with solved_inside(variable_bounds(CM.names, CM.context)) as E184:
        odors = [o for o in E184.panel_odors_of(CM.odors) if o not in set(drop_odors)]
        R0p = np.atleast_2d(R_cur) - (A @ x_cur)[None, :]
        rbar = R0p.mean(axis=0)
        lam, tab = E184.choose_lambda(A, R0p, CM.odors, rows=rows, odors=odors)
        x = E184.ridge(A[rows], rbar[rows], lam)
        xf = E184.ridge(A[rows], rbar[rows], 0.0)
    st, rec = free_step(CM.names, xf - x_cur, CM.context)
    return dict(ridge=dict(x=x, step=x - x_cur, lam=lam, lam_rel=float(tab.loc[tab['lam'] == lam, 'rel'].iloc[0])),
                free=dict(x=xf, step=st, scale=rec))


# ---------------------------------------------------------------------------
# the fits (E190's repeated steps)

FITS_FILE, GATES_FILE, PREDICTIONS_FILE = 'fits.json', 'gates.json', 'map_predictions.json'


def fit_id(units: str, start: str, cell: str, off: Sequence[str] = (), tail: str = '') -> str:
    """'one-lin-ALL', 'G-steep-FEW'; '-no<site>' for a design with a site taken out; `tail`: 'pA' for a fit to flies with
    permuted labels, 'f2' for one without an odor fold."""
    return '-'.join([units, start, cell, *(f'no{s}' for s in sorted(off)), *([tail] if tail else [])])


def load_fits() -> dict:
    fresh(out_dir())
    return _read_json(out_dir() / FITS_FILE) or dict(fits={}, order=[])


def load_gates() -> dict:
    fresh(out_dir())
    return _read_json(out_dir() / GATES_FILE) or {}


def point_rows(fit: Mapping, label: str, u: Sequence[float], what: str, step: str, wirings: Sequence[str],
               half: str = 'fit', panel: str = PANEL, form: Optional[str] = None, as_label: Optional[str] = None, **kw
               ) -> List[dict]:
    """A point's profile files (one a site, '<label>-<site>') and its reads on `wirings`; `as_label`: the reads' own label
    where the point is read another way (a deal, a panel's own odors left out of the breadth)."""
    prof = {s: write_profile(f'{label}-{s}', co) for s, co in split_coords(fit['names'], u, fit['context']).items()}
    return [_row(what, step, form or fit['context'], as_label or label, w, prof, sites=fit['sites'], panel=panel, half=half,
                 cell=fit['cell'], fit=fit['fit'], **dict(fit.get('row') or {}, **kw)) for w in wirings]


def list_step(fit: dict, CM, A: np.ndarray, R_cur: np.ndarray) -> List[dict]:
    """Solves the fit's next step at its current point and returns its reads: three sizes of each candidate on the fit's
    wirings (E190's `list_step`); the step's record goes into `fit`."""
    k = int(fit['k']) + 1
    x_cur = np.asarray(fit['x'], dtype=float)
    cands = solve_candidates(CM, x_cur, R_cur, A, fit.get('drop_odors') or ())
    step = dict(k=k, x_from=x_cur.tolist(), listed=_now(), labels={},
                candidates={c: {a: (v.tolist() if isinstance(v, np.ndarray) else _js(v)) for a, v in d.items()}
                            for c, d in cands.items()})
    rows = []
    for c, d in cands.items():
        step['labels'][c] = {}
        for m in M.STEP_SIZES:
            lab, x = point_label(fit['fit'], k, c, m), inside_box(CM, x_cur + float(m) * d['step'])
            step['labels'][c][M.mult_label(m)] = dict(label=lab, size=m, x=x.tolist())
            rows += point_rows(fit, lab, x, fit['what'], fit['step'], FIT_WIRINGS, stepno=k, candidate=c, size=m)
    fit['steps'].append(step)
    fit.update(k=k, status='stepping')
    return rows


def label_x(fit: Mapping, label: str) -> np.ndarray:
    """The variables of a fit's point."""
    for st in fit.get('steps') or []:
        for p in M.step_labels(st):
            if p['label'] == label:
                return np.asarray(p['x'], dtype=float)
    pts = (fit.get('guarded') or {}).get('points') or {}
    if label in pts:
        return np.asarray(pts[label], dtype=float)
    raise KeyError(label)


def fit_maps(fit: Mapping, CM, values_of) -> Tuple[np.ndarray, np.ndarray]:
    """A fit's maps after its secant updates, replayed from its accepted points (E190's `fit_maps`)."""
    A, A_all = CM.A.copy(), CM.A_all.copy()
    R, Ra = M.target_r0(CM, fit['target']), CM.r0_all
    for s in fit.get('secant') or []:
        val, dx = values_of(s['label']), np.asarray(s['dx'], dtype=float)
        Rn = point_residuals(CM, val['v'], fit['target'])
        A = M.apply_secant(A, dx, (Rn - np.atleast_2d(R)).mean(axis=0))
        if 'v_all' in val:
            Rna = all_residuals(val['v_all'])
            A_all = M.apply_secant(A_all, dx, Rna - Ra)
            Ra = Rna
        R = Rn
    return A, A_all


def best_loss(fit: Mapping, steps: Optional[int] = None) -> float:
    """A fit's lowest simulated loss, its start's where no point lowered it (pure); `steps`: within its first steps."""
    f = fit if steps is None else dict(fit, steps=(fit.get('steps') or [])[:steps], guarded=None)
    rec = M.fit_points(f).get('record')
    return float(rec['loss']) if rec else float(fit['loss0'])


def ended(fit: Optional[Mapping]) -> bool:
    return bool(fit) and fit.get('status') == 'ended'


def record_label(fit: Mapping) -> Optional[str]:
    """A fit's point of record (its lowest simulated loss), None where no point lowered its start's."""
    return (M.fit_points(dict(fit, guarded=None)).get('record') or {}).get('label')


def advance_fit(fit: dict, CM, wall: Optional[Mapping], held: Mapping[str, bool], log=print) -> List[dict]:
    """One fit's advance (E190's): decides its current step once its reads are in, then lists its next, up to its own
    number of steps. Returns the reads to list."""
    true = fit['kind'] != 'perm'
    cache: Dict[str, Optional[dict]] = {}

    def values_of(label):
        if label not in cache:
            cache[label] = point_values(fit['context'], label, held, ('fit', 'views') if true else ('fit',))
        return cache[label]
    if fit['status'] == 'stepping':
        st = fit['steps'][-1]
        vals = {p['label']: values_of(p['label']) for p in M.step_labels(st)}
        if any(v is None for v in vals.values()):
            return []
        A, A_all = fit_maps(fit, CM, values_of)
        if true:
            fit.setdefault('R_all', CM.r0_all.tolist())
        _, _, why = M.decide_step(fit, CM, A, A_all if true else None, vals, wall if true else None,
                                  residuals_of=point_residuals, wall_errors_of=wall_errors,
                                  all_residuals_of=all_residuals)
        if fit['status'] == 'ready' and int(fit['k']) >= int(fit['max_steps']):
            fit.update(status='ended', ended=f"{fit['k']} steps")
        log(f"E208 advance {fit['fit']} step {st['k']}: losses { {k: round(v, 4) for k, v in st['losses'].items()} }; "
            f'{why}')
    if fit['status'] in ('new', 'ready'):
        A, _ = fit_maps(fit, CM, values_of)
        R = np.asarray(fit['R'], dtype=float) if 'R' in fit else M.target_r0(CM, fit['target'])
        return list_step(fit, CM, A, R)
    return []


def guarded_rows(fit: dict, CM, wall: Mapping, held: Mapping[str, bool], step: str) -> List[dict]:
    """The guarded point's reads (E190's): the constrained solve from the fit's end, at three sizes on the fit's wirings,
    where the point of record is outside the guard there; decided by `decide_guarded`."""
    rec = M.fit_points(dict(fit, guarded=None)).get('record')
    if rec is None or rec.get('inside'):
        fit['guarded'] = dict(status='none', why='the point of record is inside the guard' if rec else 'no point')
        return []
    A, A_all = fit_maps(fit, CM, lambda lab: point_values(fit['context'], lab, held))
    sol = M.guarded_solution(CM, A, A_all, np.asarray(fit['R'], dtype=float), np.asarray(fit['R_all'], dtype=float),
                             np.asarray(fit['x'], dtype=float), wall['ceiling'])
    pts, rows = {}, []
    for m in M.STEP_SIZES:
        lab = _name(f"E208g-{fit['fit']}-x{M.mult_label(m)}")
        x = inside_box(CM, float(m) * sol['x'])
        pts[lab] = x.tolist()
        rows += point_rows(fit, lab, x, 'guarded', step, FIT_WIRINGS, candidate='guarded', size=m)
    fit['guarded'] = dict(status='listed', points=pts, met_pred=sol['met'], predicted=sol['predicted'],
                          loss_pred=sol['loss_pred'], listed=_now())
    return rows


def decide_guarded(fit: dict, CM, wall: Mapping, held: Mapping[str, bool]) -> None:
    """The guarded points' losses and whether each is inside the guard, once their reads are in."""
    g = fit.get('guarded') or {}
    if g.get('status') != 'listed':
        return
    vals = {lab: point_values(fit['context'], lab, held) for lab in g['points']}
    if all(v is not None for v in vals.values()):
        g.update(losses={lab: M.loss_of(point_residuals(CM, v['v'], 'true')) for lab, v in vals.items()},
                 inside={lab: bool(M.inside_wall(wall_errors(v['v_all']), wall)) for lab, v in vals.items()},
                 held={lab: bool(v['held']) for lab, v in vals.items()}, status='decided')


# ---------------------------------------------------------------------------
# megamat's odors left out: the folds, and the choices made on them

def fold_label(fid: str, i: int, size: float) -> str:
    return _name(f'E208o-{fid}-{int(i)}-x{M.mult_label(size)}')


def fold_base_label(i: int) -> str:
    return f'{BASE_LABEL}-o{int(i)}'


def fold_rows(fit: Mapping, CM, folds: Sequence[Sequence[str]]) -> List[dict]:
    """The four odor folds of a cell: the ridge's first step solved on the map without each fold's odors' entries, read at
    three sizes on the fit's wirings with the fold's own breadth and profiles."""
    rows = []
    for i, fo in enumerate(folds):
        st = solve_candidates(CM, np.zeros(CM.k), M.target_r0(CM, 'true'), CM.A, fo)['ridge']['step']
        for m in M.STEP_SIZES:
            rows += point_rows(fit, fold_label(fit['fit'], i, m), inside_box(CM, float(m) * st), 'fold', fit['step'],
                               FIT_WIRINGS, candidate='ridge', size=m, fold=i)
    return rows


def fold_base_rows(form: str, n: int = M.N_FOLDS) -> List[dict]:
    """The base in force with each fold's breadth, on the fit's wirings."""
    return [_row('base', '0', form, fold_base_label(i), w, {}, fold=i) for i in range(n) for w in FIT_WIRINGS]


def fold_sums(points: Mapping[int, Mapping[float, Mapping]], base: Mapping[int, Mapping], folds: Sequence[Sequence[str]],
              odors: Sequence[Tuple[str, ...]]) -> Optional[dict]:
    """A cell's folds (pure): per fold the size with the lowest loss on the odors kept (half a; a size whose holds were not
    met is not taken) and the sums of squared weighted residuals on its left-out odors, the cell's and its base's with the
    same breadth, against both halves. `points`: fold -> size -> dict(a=, b=, held=) of residuals, `base`: fold -> the
    same. None where a fold has no size that held."""
    out = dict(size=[], cell_a=[], cell_b=[], base_a=[], base_b=[])
    for i, fo in enumerate(folds):
        own = np.array([bool(set(o) & set(fo)) for o in odors])
        ok = {m: float(np.sum(np.asarray(p['a'])[~own] ** 2)) for m, p in points[i].items() if p['held']}
        if not ok:
            return None
        m = min(ok, key=lambda x: (ok[x], x))
        out['size'].append(m)
        for h in 'ab':
            out[f'cell_{h}'].append(float(np.sum(np.asarray(points[i][m][h])[own] ** 2)))
            out[f'base_{h}'].append(float(np.sum(np.asarray(base[i][h])[own] ** 2)))
    return out


def left_out_fall(sums: Optional[Mapping], half: str = 'a', without: Optional[int] = None) -> float:
    """The left-out fall (pure): the base's pooled loss on the folds' own odors less the cell's, both with the folds'
    breadths; `without`: over the other folds; 0 for a cell that took no folds."""
    if not sums:
        return 0.0
    keep = [i for i in range(len(sums['size'])) if i != without]
    return float(np.sqrt(sum(sums[f'base_{half}'][i] for i in keep)) - np.sqrt(sum(sums[f'cell_{half}'][i] for i in keep)))


def ranked(falls: Mapping[str, float], tie: float) -> List[str]:
    """Cells by their left-out falls, the largest first (pure); of those within `tie` of the largest left, the start that is
    steep at the claws goes first, then one unit per glomerulus, then the larger fall."""
    left, out = dict(falls), []
    while left:
        top = max(left.values())
        near = [c for c, f in left.items() if f >= top - tie - 1e-12]
        near.sort(key=lambda c: (c.split('-')[1] != STEEP, c.split('-')[0] != 'G', -left[c], c))
        out.append(near[0])
        del left[near[0]]
    return out


def nested_choice(sums: Mapping[str, Optional[Mapping]], tie: float) -> Optional[dict]:
    """'Holds on odors left out', read nested (pure): for each fold the cell is chosen on the other three (`ranked`, half a;
    none where every cell with folds rises there and a cell took none), and its fall on the fold's own odors is read
    against half b (and, beside, half a), the folds pooled. None where no cell took folds."""
    cells = {c: s for c, s in sums.items() if s}
    if not cells:
        return None
    n = len(next(iter(cells.values()))['size'])
    chosen, tot = [], {k: 0.0 for k in ('cell_a', 'cell_b', 'base_a', 'base_b')}
    for i in range(n):
        falls = {c: left_out_fall(s, 'a', i) for c, s in cells.items()}
        c = ranked(falls, tie)[0]
        if falls[c] < 0 and len(cells) < len(sums):
            c = None
        chosen.append(c)
        ref = cells[c or next(iter(cells))]
        for h in 'ab':
            tot[f'base_{h}'] += ref[f'base_{h}'][i]
            tot[f'cell_{h}'] += ref[f'{"cell" if c else "base"}_{h}'][i]
    return dict(chosen=chosen, **{f'fall_{h}': float(np.sqrt(tot[f'base_{h}']) - np.sqrt(tot[f'cell_{h}'])) for h in 'ab'})


# ---------------------------------------------------------------------------
# the deals to other glomeruli

def by_glomerulus(coords: Mapping[str, Mapping[str, float]], context: ReadContext) -> Dict[str, np.ndarray]:
    """What of a point goes by glomerulus (pure), as logs over the 36: each site's gains (a profile's power written out) and
    the counted profiles at their powers; the counted part of the subtraction as its size times the profile."""
    free = free_glomeruli()
    out = {s: np.array([v.get(g, 0.0) for g in free]) for s, v in acting(coords, replace(context, deal={})).items()
           if SITES[s].by_glomerulus}
    for s, key in (('ornlna', 'orn_ln'), ('lnornb', 'ln_orn'), ('lnpnq1', 'ln_pn')):
        c = float(next(iter((coords.get(s) or {}).values()), 0.0))
        if c:
            x = np.array([float(context.lobe.profiles[key].get(g, 1.0)) for g in free])
            out[s] = c * (x if s == 'lnpnq1' else np.log(np.where(x > 0, x, 1.0)))
    return {s: v for s, v in out.items() if v.std() > 0}


def deals(coords: Mapping[str, Mapping[str, float]], context: ReadContext, first_seed: int = M.LABEL_FIRST_SEED,
          n: int = M.N_LABEL_DRAWS, band: float = M.DRAW_BAND, max_seeds: int = 10_000) -> List[dict]:
    """The deals of a point's gains and profiles to other glomeruli (E190's `label_draws` for any sites; pure): one
    permutation of the 36 at every site and counted profile (`acting` applies it), kept when what goes by glomerulus
    correlates with itself dealt within +-`band` (Pearson), seeds in order; [] for a point with nothing by glomerulus."""
    parts, free = by_glomerulus(coords, context), free_glomeruli()
    if not parts:
        return []
    at, out, seed = {g: i for i, g in enumerate(free)}, [], int(first_seed)
    while len(out) < n:
        if seed - first_seed >= max_seeds:
            raise RuntimeError(f'{max_seeds} seeds kept only {len(out)} deals')
        d = deal_of(seed)
        idx = np.array([at[d[g]] for g in free])
        r = float(np.corrcoef(np.concatenate(list(parts.values())), np.concatenate([v[idx] for v in parts.values()]))[0, 1])
        if M._e188().kept_draw(r, band):
            out.append(dict(seed=seed, r=r))
        seed += 1
    return out


def deal_label(label: str, j: int) -> str:
    return _name(f"E208d-{label.partition('-')[2]}-{int(j)}")


# ---------------------------------------------------------------------------
# the verdicts on megamat (pure where they take their values)

@contextlib.contextmanager
def registered(loaders: Mapping[str, object]):
    """E136's module (measure strength, E139's `e136`) with `loaders` as its variants and its outputs in this
    experiment's folder, for the block (E191's `registered`)."""
    with M._family_module() as F, F.paths(out=out_dir()):
        for n, ld in loaders.items():
            F.register_variant(n, ld)
        try:
            yield F
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)


def name_of(form: str, label: str) -> str:
    return BASE_NAME if (form, label) == (FITTED, BASE_LABEL) else f'{form}-{label}'


def loaders_of(names: Sequence[Tuple[str, str]]) -> Dict[str, object]:
    """E136's loaders of (form, label) reads by `name_of`, and the fitted model's own (E192's `fitted_loader`)."""
    def one(form, label):
        if label == BASE_LABEL:
            return lambda pt, claw_after=False: base_run(form, pt.wiring, pt.panel)
        return lambda pt, claw_after=False: load_run(read_tag(form, label, pt.panel, pt.wiring))
    out = {name_of(f, lb): one(f, lb) for f, lb in names if (f, lb) != (FITTED, BASE_LABEL)}
    out[BASE_NAME] = Q.fitted_loader()
    return out


def change_record(arm: Optional[Mapping[str, Mapping[str, float]]], base: Optional[Mapping[str, Mapping[str, float]]],
                  bar: float = BAR) -> dict:
    """The change of the megamat stage error, a point's less its base's on the same wirings (pure): its mean, 'falls' (below
    minus the bar), standard error (SD over sqrt(n)), 'near_tie' (the bar within twice that standard error of the change)
    and each stage's mean change; None while a wiring is missing."""
    if not arm or not base or set(arm) != set(base):
        return dict(change=None, se=None, falls=None, near_tie=None, stages={})
    d = {w: {k: float(arm[w][k]) - float(base[w][k]) for k in base[w]} for w in base}
    x = np.array([v['stage'] for v in d.values()])
    m = float(x.mean())
    se = float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else 0.0
    return dict(change=m, se=se, falls=bool(m < -bar), near_tie=bool(abs(m + bar) <= SE_TIMES * se),
                changes={w: v['stage'] for w, v in d.items()},
                stages={k: float(np.mean([v[k] for v in d.values()])) for k in next(iter(d.values())) if k != 'stage'})


def stage_errors(F, names: Sequence[str], lock: Mapping, wirings: Sequence[str] = ALL_WIRINGS) -> Dict[str, dict]:
    """Per name (registered with E136) and view set ('strength', 'all_views') each wiring's megamat stage error and stages'
    errors on `wirings` against all the flies, by E136's `score_megamat`; None while a run is missing."""
    stages, out = tuple(lock['bars']['stages']), {}
    for n in names:
        out[n] = {}
        for key, views in (('strength', 'measure'), ('all_views', None)):
            sc = F.score_megamat(n, stages, None, list(wirings), views=views)
            out[n][key] = None if sc is None else F.megamat_values(sc, stages, list(wirings))
    return out


def guard_verdict(F, name: str, lock: Mapping, base: str = BASE_NAME) -> dict:
    """E139's verdict on a point on the eight wirings against all the flies, from the fitted model (E136's `compare` and
    `classify`'s rule at the lock's spreads): 'improves' where megamat's stage error on strength falls by more than twice its
    standard error and no stage is further beyond its spread on strength or over all views; 'worse' names those that are.
    None while a wiring is unread."""
    v = stage_errors(F, (name, base), lock)
    if any(x is None for y in v.values() for x in y.values()):
        return dict(improves=None, worse=None)
    b, ws = lock['bars'], list(ALL_WIRINGS)

    def cmp(key, k, spread):
        return F.compare({w: v[name][key][w][k] for w in ws}, {w: v[base][key][w][k] for w in ws}, float(spread), ws)
    top = cmp('strength', 'stage', b['stage_error'])
    worse = [s for s, sp in b['stages'].items() if cmp('strength', s, sp)['worse_than_spread']]
    guard = {s: cmp('all_views', s, sp) for s, sp in b['stages_all_views'].items()}
    worse += [f'{s}, all views' for s, c in guard.items() if c['worse_than_spread']]
    return dict(improves=bool(top['improves'] and not worse), worse=worse, change=top['change'], se=top['se'],
                all_views={s: c['change'] for s, c in guard.items()})


def candidate_of(t_b: Mapping, guard: Mapping, bars: Mapping) -> Optional[bool]:
    """'A candidate' (pure): on T against half b megamat's stage error is under the fitted model's by more than the bar and
    no stage is further beyond its spread, and the guard over all views on eight wirings reads 'improves'; None while
    unread."""
    if t_b.get('change') is None:
        return None
    if not t_b['falls'] or any(c > float(bars['stages'][s]) for s, c in t_b['stages'].items() if s in bars['stages']):
        return False
    return guard.get('improves')


def base_rule_of(level: float, worse_all_views: Sequence[str], held: bool, rule: Mapping) -> bool:
    """Step 0's rule for the base's breadth (pure): kept where megamat's stage error on T against half b is within the
    rule's distance of the fitted model's, no stage is further over all views beyond its spread and both response rates are
    held."""
    return bool(held and abs(float(level) - float(rule['reference'])) <= float(rule['within']) and not worse_all_views)


# ---------------------------------------------------------------------------
# the flow (no simulation): the design's steps, its gates, choices and stop rule

class Flow:
    """One pass over the design: what is done, the maps of the cells asked for, the rows to list (`rows`) and what is still
    undecided (`waiting`). The decisions are kept in gates.json once made: 'base' (step 0's rule), and per set of sites taken
    out ('decisions') the starts dropped, the cells chosen, the gates, the points tested and the candidates."""

    def __init__(self, lock: Mapping, fits: dict, gates: dict, log=print):
        self.lock, self.d, self.fits, self.gates, self.log = lock, lock['design'], fits, gates, log
        self.off = sorted(self.d.get('sites_off') or ())
        self.dec = gates.setdefault('decisions', {}).setdefault('-'.join(['all', *(f'no{s}' for s in self.off)]), {})
        self.g = self.d['gates']
        self.folds = lock['fit_rules']['folds']
        self.held = reads_held()
        self.maps: Dict[tuple, object] = {}
        self.columns: Dict[Tuple[str, str], tuple] = {}
        self.sums: Dict[str, Optional[dict]] = {}
        self.rows: List[dict] = []
        self.waiting: List[str] = []
        self._wall: Optional[dict] = None

    # -- helpers

    def form(self, units: str, start: str) -> str:
        return Form(units_of(units), STARTS[start], self.gates['base']['name']).name

    def linear(self) -> str:
        """The base in force: one APL, linear."""
        return Form(base=self.gates['base']['name']).name

    def wait(self, what: str) -> None:
        self.waiting.append(what)

    def wall(self) -> dict:
        self._wall = self._wall or wall_reference(self.lock)
        return self._wall

    def cm(self, fit: Mapping):
        key = (' '.join(fit['sites']), fit['context'])
        if key not in self.maps:
            self.maps[key] = cell_map(fit['cell'], fit['sites'], fit['context'], self.held, self.columns)
        return self.maps[key]

    def cells(self) -> List[Tuple[str, str]]:
        return [(u, s) for u, ss in self.d['starts'].items() for s in ss]

    def open_starts(self) -> List[Tuple[str, str]]:
        return [(u, s) for u, s in self.cells() if f'{u}-{s}' not in self.dec['dropped']]

    # -- step 0

    def base(self) -> bool:
        """The base with its breadth taken again on the eight wirings, and the rule that keeps it. Whether it is decided."""
        if 'base' in self.gates:
            return True
        name = self.d['base_rule']['try']
        f = Form(base=name).name
        self.rows += base_rows(f, '0', ALL_WIRINGS, half='held')
        if base_missing(f, ALL_WIRINGS):
            self.wait("step 0's rule for the base's breadth")
            return False
        held = all(self.held.get(read_tag(f, BASE_LABEL, PANEL, w), True) for w in ALL_WIRINGS)
        r = base_reading(self.lock, f)
        kept = base_rule_of(r['T_b'], r['worse_all_views'], held, self.d['base_rule'])
        self.gates['base'] = dict(r, name=name if kept else '', kept=kept, tried=name, held=held, time=_now())
        self.log(f"E208 advance: the base {name} reads {r['T_b']:.4f} one-fly units on T against half b, the fitted model "
                 f"{r['T_b_fitted']:.4f}; {'kept' if kept else 'the breadth of record stays'}")
        return True

    def starts(self) -> None:
        """Each cell's start and the folds' bases, on the fit's wirings; a start that cannot hold a response rate is
        dropped."""
        self.dec.setdefault('dropped', {})
        for u, s in self.cells():
            f = self.form(u, s)
            self.rows += base_rows(f, '0', FIT_WIRINGS)
            if base_missing(f, FIT_WIRINGS):
                self.wait(f'the start {u}-{s}')
            elif not all(self.held.get(read_tag(base_form(f), BASE_LABEL, PANEL, w), True) for w in FIT_WIRINGS):
                if f'{u}-{s}' not in self.dec['dropped']:
                    self.log(f'E208 advance: the start {u}-{s} cannot hold both response rates: dropped')
                self.dec['dropped'][f'{u}-{s}'] = 'its start cannot hold both response rates'
        self.rows += fold_base_rows(self.linear())

    # -- a cell

    def cell(self, u: str, s: str, cell: str, step: str, max_steps: int = M.MAX_STEPS, folds: Optional[float] = -np.inf,
             tail: str = '', **kw) -> Optional[dict]:
        """A cell's maps, fit and folds as far as the reads that are in allow (its sites' maps listed at `step`, but those
        of the few-number cells at step 1); `folds`: the least fall from the fitted model at which it takes them (None: it
        takes none). Returns the fit once it has ended with its folds in, None before."""
        sites, form = cell_sites(self.d, cell), self.form(u, s)
        fid = fit_id(u, s, cell, self.off, tail)
        few = set(cell_sites(self.d, 'FEW'))
        if fid not in self.fits['fits']:
            self.rows += [r for x in sites for r in map_rows(x, '1' if x in few else step, form)]
            if not maps_ready(sites, form, self.held):
                self.wait(f"{fid}'s maps")
                return None
            CM = self.cm(dict(cell=cell, sites=sites, context=form))
            target = tail if tail in M.PERM_TARGETS else 'true'
            fit = M.new_fit(fid, cell, 'perm' if tail in M.PERM_TARGETS else 'true', target, CM, kw.get('drop') or (), form)
            fit.update(units=u, start=s, sites=sites, step=step, max_steps=max_steps, what=kw.get('what', 'fit'),
                       row=kw.get('row') or {}, reference=reference_loss(target))
            self.fits['fits'][fid] = fit
            self.fits['order'].append(fid)
            self.log(f"E208 advance: {fid} ({CM.k} parameters) starts at a loss of {fit['loss0']:.4f}")
            if not tail:
                self.predict(fid, CM)
        fit = self.fits['fits'][fid]
        if not ended(fit):
            self.rows += advance_fit(fit, self.cm(fit), None if fit['kind'] == 'perm' else self.wall(), self.held, self.log)
        if not ended(fit):
            self.wait(f'the fit {fid}')
            return None
        if folds is None or self.fall(fit) < folds:
            return fit
        if 'folds_listed' not in fit:
            self.rows += fold_rows(fit, self.cm(fit), self.folds)
            fit['folds_listed'] = _now()
        if not self.folds_in(fit):
            self.wait(f"{fid}'s folds")
            return None
        return fit

    def predict(self, fid: str, CM) -> None:
        """The maps' prediction of a cell before its first step, with the 20 permuted references' (E190's
        `cell_prediction`), into map_predictions.json."""
        with solved_inside(variable_bounds(CM.names, CM.context)):
            pred = M.cell_prediction(fid, CM.linear_map())
        f = out_dir() / PREDICTIONS_FILE
        _write_json(f, dict(_read_json(f) or {}, **{fid: _js(dict(pred, excluded=CM.excluded, time=_now()))}))
        self.log(f"E208 advance: {fid}'s linear fall {pred['true']['fall_linear']:.4f}, on odors left out "
                 f"{pred['true']['fall_loo']:.4f} one-fly units, from its start")

    def fall(self, fit: Mapping) -> float:
        """A fit's fall where fitted, from the fitted model's own loss."""
        return float(fit['reference']) - best_loss(fit)

    def folds_in(self, fit: Mapping) -> bool:
        tags = [read_tag(fit['context'], fold_label(fit['fit'], i, m), PANEL, w) for i in range(len(self.folds))
                for m in M.STEP_SIZES for w in FIT_WIRINGS]
        tags += [read_tag(self.linear(), fold_base_label(i), PANEL, w) for i in range(len(self.folds)) for w in FIT_WIRINGS]
        return all(t in self.held for t in tags)

    def both_halves(self, form: str, label: str) -> dict:
        v = point_values(form, label, self.held, ('fit', 'held'))
        return dict(a=point_residuals(None, v['v'], 'true')[0], b=held_residuals(v['v_held']), held=v['held'])

    def fold_bases(self) -> Dict[int, dict]:
        return {i: self.both_halves(self.linear(), fold_base_label(i)) for i in range(len(self.folds))}

    def fold_reads(self, fid: str) -> Optional[dict]:
        """A cell's folds (`fold_sums`); None for a cell that took none."""
        fit = self.fits['fits'][fid]
        if fid not in self.sums:
            self.sums[fid] = None if 'folds_listed' not in fit or not self.folds_in(fit) else fold_sums(
                {i: {m: self.both_halves(fit['context'], fold_label(fid, i, m)) for m in M.STEP_SIZES}
                 for i in range(len(self.folds))}, self.fold_bases(), self.folds, frame('fit').odors_of())
        return self.sums[fid]

    def left_out(self, fid: str) -> float:
        return left_out_fall(self.fold_reads(fid))

    def choose(self, key: str, starts: Sequence[Tuple[str, str]]) -> Optional[Tuple[str, str]]:
        """The start with the largest left-out fall of its few-number cell (`ranked`), kept in the decisions; None while a
        cell is out or where none is left."""
        if key not in self.dec:
            fids = {f'{u}-{s}': fit_id(u, s, 'FEW', self.off) for u, s in starts if (u, s) in self.open_starts()}
            if any(self.few.get(k) is None for k in fids):
                self.wait(f'the start for {key}')
                return None
            falls = {k: self.left_out(f) for k, f in fids.items()}
            self.dec[key] = dict(start=ranked(falls, float(self.g['tie']))[0] if falls else None, falls=falls, time=_now())
        st = self.dec[key]['start']
        return tuple(st.split('-')) if st else None

    # -- the steps

    def run(self) -> 'Flow':
        """Lists what the reads that are in allow, step by step."""
        if not self.base():
            return self
        self.starts()
        self.few = {f'{u}-{s}': self.cell(u, s, 'FEW', '1', folds=float(self.g['fold_fall']))
                    for u, s in self.open_starts() if not base_missing(self.form(u, s), FIT_WIRINGS)}
        self.joint()
        fits = [f for f in self.fits['fits'].values() if self.mine(f)]
        if self.waiting:
            return self
        self.dec['closed'] = not any(self.eligible(f) for f in fits)
        if not self.dec['closed']:
            self.tests(fits)
            if not self.waiting:
                self.panels()
        return self

    def mine(self, fit: Mapping) -> bool:
        """Whether a fit is one of this design's cells: with its sites, true, on every odor."""
        return fit['fit'] == fit_id(fit['units'], fit['start'], fit['cell'], self.off)

    def eligible(self, fit: Mapping) -> bool:
        """Whether a cell falls where fitted, by its own point of record (a site's first step alone is not a cell that the
        tests take)."""
        return fit['max_steps'] > 1 and record_label(fit) is not None and self.fall(fit) > BAR

    def joint(self) -> None:
        """Steps 2 and 3: the free gains under one APL from the linear start, refitted from the best nonlinear one, then
        inside a local form, two more behind the gate."""
        sites = [s for s in GAIN_SITES if s in cell_sites(self.d, 'ALL')]
        done = {}
        if (ONE, LIN) in self.open_starts():
            for s in sites:
                self.cell(ONE, LIN, f'S{s}', '2', max_steps=1, folds=None)
            for c in ('FF', 'FFLN', 'ALL'):
                done[c] = self.cell(ONE, LIN, c, '2')
        local = [u for u in self.d['starts'] if u != ONE]
        one = self.choose('one', [(u, s) for u, s in self.cells() if u == ONE and s != LIN])
        best = self.choose('local', [(u, s) for u, s in self.cells() if u != ONE and s != LIN])
        f1 = self.cell(*one, 'ALL', '2') if one else None
        f2 = self.cell(*best, 'ALL', '3') if best else None
        if 'one' not in self.dec or 'local' not in self.dec or (one and not f1) or (best and not f2):
            return
        if 'adds' not in self.dec:
            by = best_loss(f1) - best_loss(f2) if f1 and f2 else None
            self.dec['adds'] = dict(lower_by=by, opens=bool(by is not None and by > float(self.g['adds'])), time=_now())
            self.log(f"E208 advance: the local form's fit is lower than one APL's by {by} one-fly units: step 3's two gated "
                     f"fits {'run' if self.dec['adds']['opens'] else 'are not run'}")
        if self.dec['adds']['opens']:
            for u in local:
                if u != best[0]:
                    st = self.choose('other', [(u, s) for s in self.d['starts'][u] if s != LIN])
                    if st:
                        self.cell(*st, 'ALL', '3')
            if (best[0], LIN) in self.open_starts():
                self.cell(best[0], LIN, 'ALL', '3')

    def tests(self, fits: Sequence[Mapping]) -> None:
        """Step 4: at most four points that fall where fitted, by their cells' left-out falls: T and the two other wirings,
        five deals, two fits to flies with permuted labels, a guarded point beside; and the linear bases that a local form's
        curves take their references from."""
        if 'points' not in self.dec:
            falls = {f['fit']: self.left_out(f['fit']) for f in fits if self.eligible(f)}
            order = ranked(falls, float(self.g['tie']))
            self.dec['points'] = [dict(fit=f, label=record_label(self.fits['fits'][f]), left_out=falls[f])
                                  for f in order[:int(self.g['max_points'])]]
            self.dec['points_order'] = order
        for p in self.dec['points']:
            fit = self.fits['fits'][p['fit']]
            CM, x = self.cm(fit), label_x(fit, p['label'])
            f = form_of(fit['context'])
            if f.units:
                self.rows += base_rows(f.linear, 'refs', T_WIRINGS + OTHER_WIRINGS, half='held')
            if 'deals' not in p:
                p['deals'] = deals(split_coords(fit['names'], x, fit['context']), context_of(self.lock))
            rows = point_rows(fit, p['label'], x, 'onT', '4', T_WIRINGS, half='held')
            rows += point_rows(fit, p['label'], x, 'onS', '4', OTHER_WIRINGS, half='held')
            for j, d in enumerate(p['deals']):
                rows += point_rows(fit, p['label'], x, 'deal', '4', T_WIRINGS, half='held', deal=d['seed'],
                                   as_label=deal_label(p['label'], j))
            if 'guarded' not in fit:
                rows += guarded_rows(fit, CM, self.wall(), self.held, '4')
            decide_guarded(fit, CM, self.wall(), self.held)
            self.rows += rows
            if any(r['tag'] not in self.held for r in rows) or (fit.get('guarded') or {}).get('status') == 'listed' or \
                    f.units and base_missing(f.linear, T_WIRINGS + OTHER_WIRINGS):
                self.wait(f"{p['fit']}'s tests")
            for t in M.PERM_TARGETS:
                self.cell(fit['units'], fit['start'], fit['cell'], '4', M.PERM_MAX_STEPS, None, t, what='perm')

    def panels(self) -> None:
        """Step 5: the first two of the tested points that are candidates on megamat, on the held-out panels and with their
        own odors left out of the breadth; the first one carried into two other forms and its folds refitted in full."""
        if 'candidates' not in self.dec:
            cl = megamat_verdicts(self.lock, [(self.fits['fits'][p['fit']], p['label']) for p in self.dec['points']])
            self.dec['verdicts'] = [dict(fit=p['fit'], label=p['label'], **c) for p, c in zip(self.dec['points'], cl)]
            self.dec['candidates'] = [dict(fit=c['fit'], label=c['label']) for c in self.dec['verdicts']
                                      if c['candidate']][:int(self.g['max_candidates'])]
        for i, c in enumerate(self.dec['candidates']):
            fit = self.fits['fits'][c['fit']]
            x, f = label_x(fit, c['label']), form_of(fit['context'])
            rows = [r for p in PANELS for r in point_rows(fit, c['label'], x, 'panel', '5', ALL_WIRINGS, 'all', p)]
            for p in OWN_PANELS:
                rows += point_rows(fit, c['label'], x, 'panelown', '5', ALL_WIRINGS, 'all', p, without=p,
                                   as_label=own_label(c['label']))
            if i == 0:
                for u in CARRIED_UNITS:
                    g = Form(u, f.arm, f.base)
                    rows += base_rows(g.linear, '5', T_WIRINGS, half='held')
                    rows += point_rows(fit, c['label'], x, 'carried', '5', T_WIRINGS, 'held', form=g.name)
                for k, fo in enumerate(self.folds):
                    self.cell(fit['units'], fit['start'], fit['cell'], '5', folds=None, tail=f'f{k}', what='refit', drop=fo,
                              row=dict(fold=k))
            self.rows += rows
            if any(r['tag'] not in self.held for r in rows):
                self.wait(f"{c['fit']}'s panels and carried forms")


def own_label(label: str) -> str:
    return _name(f"E208w-{label.partition('-')[2]}")


def base_reading(lock: Mapping, form: str) -> dict:
    """A changed base's megamat stage error on T against each half beside the fitted model's (one-fly units, the mean over the
    wirings), and its guard on the eight wirings (`guard_verdict`; 'worse_all_views': the stages further over all views)."""
    nm = name_of(form, BASE_LABEL)
    with registered(loaders_of([(form, BASE_LABEL)])) as F:
        v = {rd: M._e189().reading_scores(F, [nm, BASE_NAME], rd)[1] for rd in ('T_b', 'T_a')}
        g = guard_verdict(F, nm, lock)
    return dict({rd: x[nm]['stage'] for rd, x in v.items()}, **{f'{rd}_fitted': x[BASE_NAME]['stage'] for rd, x in v.items()},
                guard=g, worse_all_views=[s for s in g['worse'] if s.endswith(', all views')])


def megamat_verdicts(lock: Mapping, points: Sequence[Tuple[Mapping, str]]) -> List[dict]:
    """The tested points' verdicts on megamat from the fitted model (`candidate_of`): on T against each half and on the eight
    wirings, with the guard."""
    names = [(f['context'], lab) for f, lab in points]
    with registered(loaders_of(names)) as F:
        nm = [name_of(*n) for n in names]
        vals = {rd: M._e189().reading_scores(F, [*nm, BASE_NAME], rd)[0] for rd in ('T_b', 'T_a', 'all8')}
        out = []
        for n in nm:
            r = {rd: change_record(vals[rd].get(n), vals[rd].get(BASE_NAME)) for rd in vals}
            g = guard_verdict(F, n, lock)
            out.append(dict(**r, guard=g, candidate=candidate_of(r['T_b'], g, lock['bars'])))
    return out


ADVANCE_LOCK = 'advance.lock'


@contextlib.contextmanager
def advance_guard():
    """One advance or score at a time over every host (E190's: mkdir of results/.../advance.lock; one older than four
    hours is stale)."""
    d = out_dir() / ADVANCE_LOCK
    try:
        d.mkdir()
    except FileExistsError:
        age = time.time() - d.stat().st_mtime
        if age < M.ADVANCE_STALE_S:
            raise RuntimeError(f'{d} is held ({age / 60:.0f} min old): another advance or score runs')
        (d / 'holder.json').unlink(missing_ok=True)
        d.rmdir()
        d.mkdir()
    _write_json(d / 'holder.json', dict(host=_host(), pid=os.getpid(), time=_now()))
    try:
        yield
    finally:
        (d / 'holder.json').unlink(missing_ok=True)
        d.rmdir()


def part_advance(log=print) -> dict:
    """The advance (no simulation; one process at a time, under the committed final lock, committed code and exact
    identities): goes through the design's steps (`Flow`) and lists whatever the reads that are in allow. The reads are listed
    before fits.json and gates.json are written, so an advance refused by a budget leaves no trace."""
    lock = require_lock()
    require_clean()
    st = identity_state(lock)
    if st != 'exact':
        raise RuntimeError(f"step 0 is {st}: nothing is advanced{' (outcome (z))' if st == 'failed' else ''}")
    with advance_guard():
        n0 = len(read_list())
        fits, gates = load_fits(), load_gates()
        while True:
            flow = Flow(lock, fits, gates, log).run()
            n = len(read_list())
            rl = append_reads(flow.rows, lock['design'])
            stamp = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits())
            fits.update(stamp)
            gates.update(stamp, waiting=flow.waiting)
            _write_json(out_dir() / FITS_FILE, _js(fits))
            _write_json(out_dir() / GATES_FILE, _js(gates))
            if len(rl) == n:
                break
        log(f"E208 advance: {len(rl) - n0} reads listed, {len(rl)} in all; waits for {len(flow.waiting)}: "
            f"{'; '.join(flow.waiting[:12]) or 'nothing'}")
    return dict(listed=len(rl) - n0, total=len(rl), waiting=flow.waiting)


# ---------------------------------------------------------------------------
# the readings beside (pure where they take their values)

def panel_verdict(changes: Mapping[str, Optional[Mapping]], flags: Sequence[str] = ()) -> dict:
    """A candidate on the held-out panels (pure on E192's `panel_changes`): it pays where a gate panel's error is worse
    beyond its bar, or a realism band is left that the fitted model keeps; it holds once every gate panel is read and
    none pays; None while one is not read (`missing`). The kiwi mixtures are beside."""
    gate = {Q.key_name(k): changes.get(Q.key_name(k)) for k in N.PANEL_HOLD_BARS}
    worse = [k for k, v in gate.items() if v is not None and float(v['change']) > float(v['bar'])]
    missing = [k for k, v in gate.items() if v is None]
    flags = [f for f in flags if f]
    pays = bool(worse or flags)
    return dict(holds=False if pays else None if missing else True, pays_on=worse, missing=missing, flags=flags)

TESTS: Tuple[str, ...] = ('candidate', 'keeps_on_odors', 'beyond_deals', 'beyond_permuted', 'holds_on_panels')
TEST_WORDS: Dict[str, str] = {
    'candidate': 'a candidate on megamat', 'keeps_on_odors': 'holds on odors left out',
    'beyond_deals': 'beyond four of five deals to other glomeruli',
    'beyond_permuted': 'falls further where fitted than the fits to flies with permuted labels',
    'holds_on_panels': 'no held-out panel pays'}


def verdicts_of(p: Mapping) -> dict:
    """A tested point's verdicts (pure). `p`: 'candidate' (`candidate_of`); 'change' (on T against half b); 'keep_share' (the
    nested falls over its own); 'deals' (the deals' changes on T, [] where it has nothing by glomerulus: the other tests
    decide); 'fall' and 'permuted' (the falls where fitted of its fit and of the two to permuted flies, the same number of
    steps); 'panels' (`panel_verdict` or None). Each test True, False or None while unread; `holds` over all, `fails` those
    failed."""
    def beaten(xs):
        return None if p.get('change') is None or any(x is None for x in xs) else \
            int(sum(p['change'] < float(x) - BAR for x in xs))
    c = dict(candidate=p['candidate'])
    k = p.get('keep_share')
    c['keeps_on_odors'] = None if k is None else bool(k >= KEEP_SHARE)
    c['n_deals_beaten'] = beaten(p['deals']) if p.get('deals') is not None else None
    c['beyond_deals'] = True if p.get('deals') == [] else None if c['n_deals_beaten'] is None else \
        c['n_deals_beaten'] >= DRAWS_BEATEN
    pf = p.get('permuted')
    c['beyond_permuted'] = None if not pf or any(x is None for x in pf) else all(p['fall'] > x for x in pf)
    c['holds_on_panels'] = (p.get('panels') or {}).get('holds')
    v = [c[t] for t in TESTS]
    c['holds'] = False if any(x is False for x in v) else True if all(x is True for x in v) else None
    c['fails'] = [t for t in TESTS if c[t] is False]
    return c


def outcome_of(identity: str, points: Sequence[Mapping], waiting: Sequence[str] = (), falls: bool = False) -> dict:
    """The outcome (pure): the first of (z), (d), (c), (b), (a) that applies, once nothing is waited for: (z) an identity
    failed; (d) no cell falls where fitted (`falls` False); (c) no tested point is a candidate; (b) none of the candidates
    passes every test; (a) one does."""
    def out(letter, why):
        return dict(letter=letter, why=why, words=OUTCOMES.get(letter))
    if identity == 'failed':
        return out('z', 'an identity failed')
    if identity != 'exact':
        return out(None, 'step 0 is not finished')
    if waiting:
        return out(None, f"waits for {len(waiting)}: {'; '.join(list(waiting)[:4])}")
    if not falls:
        return out('d', f'no cell falls by more than {BAR} one-fly units where fitted')
    cand = [p for p in points if p.get('candidate')]
    if not cand:
        return out('c', 'no tested point is a candidate')
    ok = [p['label'] for p in cand if p.get('holds') is True]
    if ok:
        return out('a', ', '.join(ok))
    if any(p.get('holds') is None for p in cand):
        return out(None, "a candidate's test is not read")
    return out('b', '; '.join(f"{p['label']} fails: {', '.join(TEST_WORDS[k] for k in p['fails'])}" for p in cand))


def adds_record(loss: Optional[float], other: Optional[float], adds: float) -> dict:
    """'Adds', fit against fit (pure): a cell's loss where fitted under another's by more than the gate."""
    by = None if loss is None or other is None else float(other) - float(loss)
    return dict(lower_by=by, adds=None if by is None else bool(by > adds))


def follow_record(gains: Mapping[str, float], measured: Mapping[str, float], n: int = N_RHO_PERMS, seed: int = SEED
                  ) -> dict:
    """(f) (pure): the Spearman ρ over glomeruli between fitted log-gains and a measured quantity's logs, its two-sided
    permutation p, 'follows' below MEASURED_P."""
    from scipy.stats import rankdata
    gl = sorted(set(gains) & set(measured))
    a, b = (rankdata([float(d[g]) for g in gl]) for d in (gains, measured))
    if len(gl) < 4 or a.std() == 0 or b.std() == 0:
        return dict(n=len(gl), rho=None, p=None, follows=None)
    a, b = (a - a.mean()) / a.std(), (b - b.mean()) / b.std()
    rho = float(a @ b / len(gl))
    rng = np.random.default_rng(seed)
    null = np.array([a @ b[rng.permutation(len(gl))] for _ in range(int(n))]) / len(gl)
    p = float((1 + np.sum(np.abs(null) >= abs(rho) - 1e-12)) / (1 + int(n)))
    return dict(n=len(gl), rho=rho, p=p, follows=bool(p < MEASURED_P))


def measured_quantities() -> Dict[str, Dict[str, float]]:
    """(h)'s measured logs by glomerulus: at K the hemibrain's PN->KC synapses per claw, at P E135's gains from all seven PN
    flies without the glomeruli that do not follow their terminals, at APL's sites its counted weight per bouton or claw."""
    fit = _read_json(H.results_dir('E135_antennal_lobe_dendrites') / 'step1_fits.json')['all_flies']['all']
    left = set(fit.get('not_following') or ())
    q = {SITE_K: synapses_per_claw(), SITE_P: {g: v for g, v in fit['R2']['gains'].items() if g not in left}, **counted_apl()}
    return {s: {str(g): float(np.log(v)) for g, v in d.items() if v > 0} for s, d in q.items()}


SPONTANEOUS_FILE = 'preprocessed_hallem/hallem_sfr.csv'
N_MAP_DEALS = 200
MAP_FALL = 0.021                                        # the planner's reading for (j)'s one number on a map


def spontaneous_rates() -> dict:
    """Hallem's measured spontaneous ORN rates (Hz) on the 36 glomeruli that have one, from olfsysm's table: (j)'s."""
    import pyolfsysm
    p = Path(pyolfsysm.__file__).parent / 'data' / SPONTANEOUS_FILE
    s = pd.read_csv(p, index_col='glomerulus').iloc[:, 0]
    return dict(file=f'pyolfsysm/data/{SPONTANEOUS_FILE}', sha256=_sha256_file(p), units='Hz',
                rates={g: float(s[g]) for g in free_glomeruli() if g in s.index})


def spontaneous_gains(gains: Mapping[str, Mapping[str, float]], rates: Mapping[str, float], n: int = N_RHO_PERMS,
                      seed: int = SEED) -> dict:
    """(j) (pure): the Spearman ρ of each site's fitted log-gains with the spontaneous rates over the glomeruli that have
    one, and the largest |ρ| over the sites against `n` deals of the rates' labels (one deal for every site)."""
    from scipy.stats import rankdata
    gl = sorted(rates)

    def z(v):
        r = rankdata(v)
        return (r - r.mean()) / r.std() if r.std() > 0 else np.zeros(len(r))
    s = [k for k, v in gains.items() if np.std([float(v.get(g, 0.0)) for g in gl]) > 0]
    if not s:
        return dict(n=len(gl), rho={}, largest=None, share=None)
    G, r = np.array([z([float(gains[k].get(g, 0.0)) for g in gl]) for k in s]), z([rates[g] for g in gl])
    rho = G @ r / len(gl)
    rng = np.random.default_rng(seed)
    null = np.array([np.abs(G @ r[rng.permutation(len(gl))]).max() for _ in range(int(n))]) / len(gl)
    top = float(np.abs(rho).max())
    return dict(n=len(gl), rho={k: float(x) for k, x in zip(s, rho)}, largest=top, n_deals=int(n),
                largest_deals_median=float(np.median(null)), largest_deals_p95=float(np.quantile(null, 0.95)),
                share=float(np.mean(null >= top - 1e-12)))


def spontaneous_map(CM, site: str, rates: Mapping[str, float], n: int = N_MAP_DEALS, seed: int = SEED) -> dict:
    """(j) on a site's map, to first order (E190's step 0 for its counted cell; no read): one number that sets the site's
    log-gains to the z-scored log of the spontaneous rates (0 for a glomerulus without one): the ridge's predicted fall where
    fitted and on odors left out (E184's `ridge_solution`), against `n` deals of the rates' labels. 'shows': a fall on odors
    left out of MAP_FALL or more, beyond 0.95 of the deals."""
    E184 = M._e184()
    gl = sorted(rates)
    z = E184.zscore(pd.Series([float(np.log(rates[g])) for g in gl], index=gl)).to_numpy(dtype=float)
    A = CM.A[:, [CM.names.index(f'{site}:{g}') for g in gl]]
    base = CM.linear_map()

    def one(v):
        sol = E184.ridge_solution(replace(base, A=(A @ v)[:, None], glomeruli=[site]))
        return dict(fall_linear=sol['fall_pred'], fall_loo=sol['fall_loo'], score=float(sol['scores'][0]))
    rng = np.random.default_rng(seed)
    true, null = one(z), [one(z[rng.permutation(len(z))]) for _ in range(int(n))]
    share = {k: float(np.mean([x[k] >= true[k] - 1e-12 for x in null])) for k in ('fall_linear', 'fall_loo')}
    return dict(site=site, n=len(gl), n_deals=int(n), **true, share_linear=share['fall_linear'], share_loo=share['fall_loo'],
                shows=bool(true['fall_loo'] >= MAP_FALL and share['fall_loo'] < 0.05))


def grid_chance(pred: Mapping[str, Mapping], cells: Sequence[str], base: str) -> Optional[dict]:
    """The chance of the grid on the maps (pure): the largest predicted left-out fall over the few-number cells, from the base
    in force's loss, for the true flies and for each of E136's 20 permuted references; `base`: the cell whose start is the base.
    None while a cell's prediction is out."""
    if base not in pred or any(c not in pred for c in cells):
        return None

    def top(get):
        l0 = get(pred[base])['loss0']
        return max(l0 - (get(pred[c])['loss0'] - get(pred[c])['fall_loo']) for c in cells)
    perms = [top(lambda p, k=k: p['perms'][k]) for k in pred[base]['perms']]
    true = top(lambda p: p['true'])
    return dict(true=true, permuted_median=float(np.median(perms)), permuted_max=float(max(perms)),
                n_permuted_at_least=int(sum(x >= true for x in perms)), n_permuted=len(perms), n_cells=len(cells))


def dendrites_of(lock: Mapping, points: Sequence[Tuple[str, Mapping[str, Mapping[str, float]]]]) -> List[dict]:
    """(h) at the PN stage alone (no model run): each point's table of PN rates on megamat (its ORN->PN gains and its numbers
    of the antennal lobe) against the dendrites of the flies that no fit used, in E135's reading, beside the fitted model's
    own; 'kept' by E135's rule (`keep_rung`: lower by more than twice the paired standard error over the flies' draws). The
    odors are those the fits saw."""
    from experiments import E207_antennal_lobe_sensitivity as E207
    AL, own = _e135(), fitted_port()
    ctx, cx = E207.step1_context(own), context_of(lock)
    t = ctx.read_t['half_b']

    def read_one(table):
        return (float(AL.read_prediction(table, t).parts['matrix/values']), AL.held_out_draws(table, t))
    p0, d0 = read_one(own.run(reading='preset'))
    rows = [dict(point='the fitted model', error=p0, change=0.0, se=None, kept=None)]
    for name, coords in points:
        act = acting(coords, cx)
        kws = {k: float(v) for k, v in M._e171().base_kws(FITTED, 'real', PANEL).items() if k in AL.GLOBAL_PARAMS}
        for s, v in act.items():
            if SITES[s].enters == 'model':
                k = SITES[s].key
                kws[k] = kws.get(k, AL.OLFSYSM_DEFAULTS[k]) * next(iter(SITES[s].values(v).values()))
        terms = lobe_terms({s: SITES[s].values(v) for s, v in act.items() if SITES[s].enters == 'pn'})
        p, d = read_one(pn_table(L8.stage_at(own, kws), terms, cx)[0])
        kept, se = AL.keep_rung(d, d0, p, p0)
        rows.append(dict(point=name, error=p, change=p - p0, se=se, kept=kept))
    return rows


# ---------------------------------------------------------------------------
# the score (no simulation)

def _panels_of(F, name: str, extra: dict, E139) -> dict:
    """A point on the held-out panels against the fitted model (E192's `panel_changes`, on the eight wirings), its APL16
    reads' bands and APL effect and the mixtures' readings beside into `extra`; {} where none is read."""
    pv = {n: F.panel_values(F.score_panels(n, wirings=list(ALL_WIRINGS)), n) for n in (name, BASE_NAME)}
    if not any(pv[name].values()):
        return {}
    a16 = {n: F.apl16_rows(n) for n in (name, BASE_NAME)}
    fl = {n: F.realism_of(r) for n, r in a16.items()}
    ch = Q.panel_changes(pv[name], pv[BASE_NAME], list(ALL_WIRINGS))
    for r in a16[name].to_dict('records') if len(a16[name]) else []:
        run = F.load_read(F.ReadPoint(name, APL16, r['wiring'], None))
        extra.setdefault('apl16', []).append(dict(r, name=name, **{
            f'cal_{k}': v for k, v in E139.apl_effect_parts(E139.run_outputs(run)).items()}))
    if any(v for k, v in pv[name].items() if k[0] == MIXTURES):
        for n in (name, BASE_NAME):
            extra.setdefault('mixtures', []).extend(F.score_e137_beside(n).to_dict('records'))
    return dict(panel_changes=ch, panels=panel_verdict(ch, [f'{w}: {t}' for w, t in fl[name].items()
                                                            if t and not fl[BASE_NAME].get(w)]))


def cell_rows(flow: Flow) -> List[dict]:
    """Every cell of the design that has a fit: its losses where fitted, its falls from the fitted model, from the base in
    force and from its own start, its left-out falls against both halves, and where its numbers ended."""
    base = M.loss_of(point_residuals(None, point_values(flow.linear(), BASE_LABEL, flow.held, ('fit',))['v'], 'true'))
    rows = []
    for fit in flow.fits['fits'].values():
        if not flow.mine(fit):
            continue
        lab, best = record_label(fit), best_loss(fit)
        sums = flow.fold_reads(fit['fit'])
        x = label_x(fit, lab) if lab else np.zeros(len(fit['names']))
        co, form = split_coords(fit['names'], x, fit['context']), form_of(fit['context'])
        c = map_settings(form, {s: v for s, v in co.items() if SITES[s].enters == 'map'}) or {}
        num = {s: SITES[s].value(next(iter(co.get(s, {}).values()), 0.0)) for s in fit['sites'] if len(SITES[s].params()) == 1
               and SITES[s].enters != 'map'}
        rows.append(dict(fit=fit['fit'], units=fit['units'], start=fit['start'], cell=fit['cell'], form=fit['context'],
                         words=form.words, status=fit['status'], ended=fit.get('ended'), n_params=len(x),
                         n_at_ends=int(at_ends(fit['names'], x, fit['context']).sum()), label=lab,
                         loss_fitted_model=fit['reference'], loss_base=base, loss_start=fit['loss0'], loss=best,
                         fall=fit['reference'] - best, fall_from_base=base - best, fall_from_start=fit['loss0'] - best,
                         falls_where_fitted=bool(ended(fit) and fit['reference'] - best > BAR),
                         left_out_fall=left_out_fall(sums) if sums else None,
                         left_out_fall_b=left_out_fall(sums, 'b') if sums else None, fold_sizes=sums and sums['size'],
                         curve_n=c.get('n'), curve_ceiling=c.get('ceiling'), curve_thr=c.get('thr'),
                         **{f'x_{s}': v for s, v in num.items()}))
    return rows


def adds_rows(cells: Mapping[str, Mapping], flow: Flow) -> List[dict]:
    """(e) and (f), fit against fit ('adds'): the blocks under one APL from the linear start, the nonlinear refit against
    the linear one, the local forms against one APL's nonlinear fit."""
    def fid(st, cell):
        return fit_id(*st, cell, flow.off) if st else None

    def start(key):
        s = (flow.dec.get(key) or {}).get('start')
        return s.split('-') if s else None
    lin, one, loc, oth = (ONE, LIN), start('one'), start('local'), start('other')
    pairs = [('the feedforward gains', fid(lin, 'FF'), None), ('the LN and calyx numbers and the curve beside them',
                                                               fid(lin, 'FFLN'), fid(lin, 'FF')),
             ("APL's gains beside those", fid(lin, 'ALL'), fid(lin, 'FFLN')),
             ('the few numbers', fid(lin, 'FEW'), None),
             ('gains refitted under a nonlinear curve', fid(one, 'ALL'), fid(lin, 'ALL')),
             ('a local form', fid(loc, 'ALL'), fid(one, 'ALL')), ('the other local form', fid(oth, 'ALL'), fid(one, 'ALL')),
             ('that local form from its linear start', fid((loc[0], LIN) if loc else None, 'ALL'), fid(one, 'ALL')),
             ('the nonlinear start in the local form', fid(loc, 'ALL'), fid((loc[0], LIN) if loc else None, 'ALL'))]

    def loss(f):
        r = cells.get(f) or {}
        return r.get('loss') if r.get('status') == 'ended' else None
    base = next(iter(cells.values()), {}).get('loss_base')
    return [dict(what=w, fit=a, against=b or 'the base in force',
                 **adds_record(loss(a), loss(b) if b else base, float(flow.g['adds']))) for w, a, b in pairs]


def point_rows_of(flow: Flow, extra: dict) -> List[dict]:
    """The tested points with their verdicts (`verdicts_of`): megamat, the nested falls on odors left out, the deals, the fits
    to permuted flies, the panels (with their own odors left out of the breadth beside), the forms they were carried into and
    the folds refitted in full."""
    from experiments import E139_normalization_ladder as E139
    pts = flow.dec.get('points') or []
    if not pts:
        return []
    fits = [flow.fits['fits'][p['fit']] for p in pts]
    nest = nested_choice({f['fit']: flow.fold_reads(f['fit']) for f in flow.fits['fits'].values()
                          if flow.mine(f) and f['max_steps'] > 1}, float(flow.g['tie']))
    base_b = float(np.sqrt(np.sum(flow.both_halves(flow.linear(), BASE_LABEL)['b'] ** 2)))
    recs = []
    for p, fit in zip(pts, fits):
        own = base_b - float(np.sqrt(np.sum(flow.both_halves(fit['context'], p['label'])['b'] ** 2)))
        pf = [flow.fits['fits'].get(fit_id(fit['units'], fit['start'], fit['cell'], flow.off, t)) for t in M.PERM_TARGETS]
        rf = [flow.fits['fits'].get(fit_id(fit['units'], fit['start'], fit['cell'], flow.off, f'f{k}'))
              for k in range(len(flow.folds))]
        refit = None
        if all(ended(f) and record_label(f) for f in rf):
            s = fold_sums({k: {1.0: flow.both_halves(f['context'], record_label(f))} for k, f in enumerate(rf)},
                          flow.fold_bases(), flow.folds, frame('fit').odors_of())
            refit = s and {h: left_out_fall(s, h) for h in 'ab'}
        guard = (M.fit_points(fit).get('guarded') or {})
        recs.append(dict(fit=fit['fit'], label=p['label'], cell=fit['cell'], form=fit['context'], left_out=p['left_out'],
                         fall_where_fitted=flow.fall(fit), fall=float(fit['reference']) - best_loss(fit, M.PERM_MAX_STEPS),
                         permuted=[float(f['reference']) - best_loss(f) if ended(f) else None for f in pf],
                         nested=nest, fall_b_fit_wirings=own,
                         keep_share=None if nest is None else nest['fall_b'] / own if own > 0 else 0.0,
                         deal_labels=[deal_label(p['label'], j) for j in range(len(p.get('deals') or []))],
                         refitted_folds=refit, guarded=guard.get('label'), guarded_loss=guard.get('loss')))
    forms = [Form(u, form_of(r['form']).arm, form_of(r['form']).base) for r in recs for u in CARRIED_UNITS]
    names = [(r['form'], lab) for r in recs for lab in (r['label'], own_label(r['label']), *r['deal_labels'])]
    names += [(g.name, r['label']) for r in recs for g in forms] + [(g.linear, BASE_LABEL) for g in forms]
    out = []
    with registered(loaders_of(list(dict.fromkeys(names)))) as F:
        nm = list(dict.fromkeys([*(name_of(*n) for n in names), BASE_NAME]))
        vals = {rd: M._e189().reading_scores(F, nm, rd)[0] for rd in ('T_b', 'T_a', 'all8')}

        def ch(rd, form, label, base=BASE_NAME):
            return change_record(vals[rd].get(name_of(form, label)), vals[rd].get(base))
        for r in recs:
            f, n = r['form'], name_of(r['form'], r['label'])
            g = guard_verdict(F, n, flow.lock)
            r.update({rd: ch(rd, f, r['label']) for rd in vals}, guard=g)
            r.update(candidate=candidate_of(r['T_b'], g, flow.lock['bars']), change=r['T_b']['change'],
                     deals=[ch('T_b', f, d)['change'] for d in r['deal_labels']])
            r.update(_panels_of(F, n, extra, E139))
            r['panels_own_odors_out'] = _panels_of(F, name_of(f, own_label(r['label'])), {}, E139).get('panel_changes')
            for u in CARRIED_UNITS:
                h = Form(u, form_of(f).arm, form_of(f).base)
                own = name_of(h.linear, BASE_LABEL)
                r[f'carried_{u}'] = dict(from_fitted=ch('T_b', h.name, r['label'])['change'],
                                         from_its_linear=ch('T_b', h.name, r['label'], own)['change'])
            for rd in vals:
                for q in (n, BASE_NAME):
                    extra.setdefault('stages', []).extend(dict(name=q, reading=rd, wiring=w, **v)
                                                          for w, v in (vals[rd].get(q) or {}).items())
            out.append(dict(r, **verdicts_of(r)))
    return out


def part_score(log=print) -> dict:
    """The score (no simulation; run any time after the first advance): the outcome; every cell and every tested point; and
    beside, (e) to (j), the chance of the grid on the maps, the bands and the APL effect of every APL16 read ("Realism flag:"
    lines to post). Writes score.json and score_cells, _adds, _points, _stages, _params, _spontaneous, _dendrites, _apl16 and
    _mixtures.csv."""
    t0 = time.time()
    lock = require_lock(check_git=False)
    ident, gates = identity_state(lock), load_gates()
    if ident != 'exact' or 'base' not in gates:
        res = outcome_of(ident, [], ['the base in force'])
        _write_json(out_dir() / 'score.json', _js(dict(time=_now(), host=_host(), outcome=res, identity=ident, **_commits())))
        log(f"E208 score: outcome {res['letter'] or 'none yet'} ({res['why']})")
        return res
    flow = Flow(lock, load_fits(), gates, log)
    extra: Dict[str, list] = {}
    rl = read_list()
    waiting = [r['tag'] for r in rl.to_dict('records') if r['tag'] not in flow.held and row_open(r, lock['design'])[0]]
    waiting += list(gates.get('waiting') or ()) if 'waiting' in gates else ['the first advance']
    cells = {r['fit']: r for r in cell_rows(flow)}
    adds = adds_rows(cells, flow)
    points = point_rows_of(flow, extra)
    falls = any(flow.eligible(f) for f in flow.fits['fits'].values() if flow.mine(f) and ended(f))
    res = outcome_of(ident, points, waiting, falls)
    params, follows, spont, dend = [], [], [], []
    meas, rates = measured_quantities(), lock['spontaneous']['rates']
    for fid, r in cells.items():
        if not r['label']:
            continue
        fit = flow.fits['fits'][fid]
        x = label_x(fit, r['label'])
        by = split_coords(fit['names'], x, fit['context'])
        ends = dict(zip(fit['names'], at_ends(fit['names'], x, fit['context'])))
        params += [dict(fit=fid, label=r['label'], site=s, param=g, coord=by.get(s, {}).get(str(g), 0.0),
                        value=SITES[s].value(by.get(s, {}).get(str(g), 0.0)), at_end=bool(ends[f'{s}:{g}']),
                        measured_log=(meas.get(s) or {}).get(str(g))) for s in fit['sites'] for g in SITES[s].params()]
        gains = {s: {g: by.get(s, {}).get(g, 0.0) for g in free_glomeruli()} for s in fit['sites'] if s in GAIN_SITES}
        follows += [dict(fit=fid, site=s, **follow_record(v, meas[s])) for s, v in gains.items()]
        if gains:
            spont.append(dict(what='fitted gains', fit=fid, **spontaneous_gains(gains, rates)))
        if r['cell'] in ('FF', 'FFLN', 'ALL'):
            dend.append((fid, by))
    lin = flow.form(ONE, LIN)
    for s in (SITE_K, SITE_P):
        if s not in sites_out(lock['design']) and maps_ready([s], lin, flow.held):
            spont.append(dict(what='map', fit=lin, **spontaneous_map(flow.cm(dict(cell=f'S{s}', sites=[s], context=lin)), s,
                                                                    rates)))
    dend = dendrites_of(lock, dend) if dend else []
    few = [fit_id(u, s, 'FEW', flow.off) for u, s in flow.cells() if f'{u}-{s}' not in (flow.dec.get('dropped') or {})]
    fb = {}
    if all(read_tag(flow.linear(), fold_base_label(i), PANEL, w) in flow.held for i in range(len(flow.folds))
           for w in FIT_WIRINGS):
        fb = {i: {h: float(np.sqrt(np.sum(v[h] ** 2))) for h in 'ab'} for i, v in flow.fold_bases().items()}
    for r in extra.get('apl16', []):
        if isinstance(r.get('realism_flag'), str) and r['realism_flag']:
            log(f"Realism flag: {r['name']} on the APL16 input, {r['wiring']}: {r['realism_flag']}")
    stages = pd.DataFrame(extra.get('stages', []))
    if len(stages):
        _write_csv(stages.drop_duplicates(subset=['name', 'reading', 'wiring']), 'score_stages.csv')
    for rows, name in ((list(cells.values()), 'cells'), (adds, 'adds'), (points, 'points'), (params, 'params'),
                       (spont, 'spontaneous'), (dend, 'dendrites'), (extra.get('apl16', []), 'apl16'),
                       (extra.get('mixtures', []), 'mixtures')):
        if rows:
            _write_csv(pd.DataFrame(rows), f'score_{name}.csv')
    whole = flow.both_halves(flow.linear(), BASE_LABEL)
    rec = dict(
        time=_now(), host=_host(), lock_sha256=lock['sha256'], identity=ident, outcome=res, decisions=flow.dec,
        beside=dict(
            e=dict(words=OUTCOMES['e'], adds=adds,
                   sites_alone={f: r['fall'] for f, r in cells.items() if r['cell'][1:] in SITES}),
            f=dict(words=OUTCOMES['f'], ends={f: {k: r[k] for k in ('curve_n', 'curve_ceiling', 'curve_thr')}
                                              for f, r in cells.items()}),
            g=dict(words=OUTCOMES['g'], candidates=[p['label'] for p in points if p['cell'] == 'FEW' and p['candidate']]),
            h=dict(words=OUTCOMES['h'], follows=follows, dendrites=dend),
            i=dict(words=OUTCOMES['i'], base=gates['base'],
                   exponent={f: 2.0 + r.get('x_breadthk', 0.0) for f, r in cells.items()},
                   loss_with_the_folds_breadths=fb,
                   loss_with_the_whole={h: float(np.sqrt(np.sum(whole[h] ** 2))) for h in 'ab'}),
            j=dict(words=OUTCOMES['j'], readings=spont),
            grid=grid_chance(_read_json(out_dir() / PREDICTIONS_FILE) or {}, few, fit_id(ONE, LIN, 'FEW', flow.off))),
        n_reads=len(flow.held), n_listed=len(rl), n_waiting=len(waiting), sites_off=flow.off,
        notes=['every APL16 number, and the breadth, involves paa, euc and -aPine, whose ORN input is at another '
               'concentration'],
        seconds=round(time.time() - t0, 1), **_commits())
    _write_json(out_dir() / 'score.json', _js(rec))
    log(f"E208 score: outcome {res['letter'] or 'none yet'} ({res['why']}); {rec['seconds']:.0f} s")
    return rec


# ---------------------------------------------------------------------------
# variants.csv, for the model-output archive

def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), one row per read the archive holds (read/<tag>_run.json): its listed read, its form of
    APL, its parameters' files, the hold and E190's VARIANT_READ_COLUMNS (the tuned threshold and APL scales as absolute
    values, the hold's factors) from the tag's row of the reads (no simulation). A run with no row is refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    fresh(arch / 'read')
    reads, rl = reads_table().set_index('tag'), read_list().set_index('tag')
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if tag not in reads.index or tag not in rl.index:
            unread.append(tag)
            continue
        row, lr = reads.loc[tag], rl.loc[tag]
        f = form_of(lr['form'])
        rows.append(dict(tag=tag, variant=tag, subdir='read', start=FITTED, start_run=d.get('start_run'),
                         model=d.get('model'), reading=d.get('reading', 'read'), hold_form=d.get('hold_form'),
                         apl_bracket=json.dumps(d.get('apl_bracket')), form=f.name, form_words=f.words,
                         apl_units=f.units or 'one', map=f.map, map_site=f.where, base=f.base,
                         **{k: lr[k] for k in ROW_META if k != 'form'}, profiles=lr['profiles'],
                         pn_rates_sha256=d.get('extra_kws.pn_rates'),
                         **{c: row.get(c) for c in M.VARIANT_READ_COLUMNS + (
                             'value_min', 'value_max', 'curve_reference', 'curve_n', 'curve_ceiling', 'curve_thr',
                             *(f'breadth_{k}' for k in Breadth().__dict__), 'pn_rates_set', 'pn_n_clipped', 'W_sha256',
                             'host', 'lane', 'time', 'lock_sha256', 'queue_commit', 'pyolfsysm_commit')}))
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads or the list: {sorted(unread)[:5]}')
    if not rows:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    df = pd.DataFrame(rows)
    df.to_csv(Path(out) if out is not None else out_dir() / 'variants.csv', index=False)
    return df


# ---------------------------------------------------------------------------

PARTS: Tuple[str, ...] = ('lock', 'amend', 'copy-lock', 'identity', 'advance', 'read', 'list', 'score', 'variants')


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--final', action='store_true', help='lock: final, so that reads may run under it')
    ap.add_argument('--changes', type=json.loads, default={}, metavar='JSON',
                    help='amend: the design\'s changes, e.g. \'{"sites_off": ["ornpn"]}\'')
    ap.add_argument('--why', default='', help='amend: who decided it, when and why')
    ap.add_argument('--which', nargs='+', metavar='PATH@WIRING', help='identity: only these')
    ap.add_argument('--lane', help='read: <host> or <host>-<n>')
    ap.add_argument('--reverse', action='store_true', help='read: from the end of the list')
    ap.add_argument('--reclaim', action='store_true', help="read: take over a dead lane's claims")
    ap.add_argument('--what', nargs='+', choices=WHAT, help='read: only these kinds of read')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB)
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock(a.final)
        print(f"{LOCK_COPY}: {rec['status']}, reads at most {rec['reads_at_most']}, cap {rec['design']['read_cap']}, sites off "
              f"{rec['design'].get('sites_off') or 'none'}")
    elif a.part == 'amend':
        rec = write_amendment(a.changes, a.why)
        print(f"{LOCK_COPY}: amended, sites off {design_of(rec).get('sites_off') or 'none'}; commit it, then "
              '--part copy-lock')
    elif a.part == 'copy-lock':
        print(f'{lock_path()}: {copy_lock()}')
    elif a.part == 'identity':
        part_identity(a.which)
    elif a.part == 'advance':
        part_advance()
    elif a.part == 'read':
        if not a.lane or not set(a.lane) <= M.NAME_OK:
            ap.error('--lane <host>-<n> is needed')
        part_read(a.lane, a.reverse, a.reclaim, a.what, a.max_rss_gb)
    elif a.part == 'list':
        part_list()
    elif a.part == 'score':
        part_score()
    elif a.part == 'variants':
        print(f'{len(write_variants())} rows')
    return 0


_register_sites()

if __name__ == '__main__':
    raise SystemExit(main())
