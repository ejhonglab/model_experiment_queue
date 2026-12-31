#!/usr/bin/env python3
"""E208, parameters by glomerulus along the feedforward path, fitted on megamat's stages at the fitted model: gains on
the PN->KC weights and at the ORN->PN step, alone, together and with the gains to and from APL, in any form of APL. The
entry (planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 10:42, from Tom's question of
2026-12-31 in hal's terminal) is in the shared directory's notes/dec31_feedforward_entries.txt, its reasoning in
dec31_feedforward_planner.md. Tom widened it the same day (hal's chat post of 11:29): the other antennal-lobe connections
and the earlier search over APL are to join. A planner writes that design; until it is in the lock, the lock is a draft
and no read runs.

So the code holds no design. Three things are kept apart:

- The sites are a registry (`Site`, `register_site`): a name, its parameters, their range, their map doses and how they
  enter a read: the claw x bouton matrix ('wiring'), the table of PN rates ('pn'; every antennal-lobe site of a read
  writes into one `ALTerms`, and one run of E135's port of the PN stage gives the table, through olfsysm's option
  `pn_rates`) or E190's weights to and from APL ('apl'). Registered: 'pnkc', 'ornpn' and E190's five. A new
  antennal-lobe term is one `register_site` call.
- A form of APL (`Form`) is any of its units (one; the arbor's 529 uncoupled units; one per glomerulus; the calyx's
  quadrants) with any of E191's maps. A read, and a fit, takes any set of sites in any form.
- The design is the lock's 'design' (experiments/E208_lock.json): the cells (named sets of sites), the steps (kinds
  STEP_KINDS) with their fits, forms, panels, budgets and gates, the stop rule, the cap, the sites taken out. The draft
  holds the entry as it was written.

What holds whatever the design: the base is the fitted model (E136's A1), both response counts of its own saved run held
in every read (E139's hold); maps and fits read the hemibrain's wiring and one re-draw (real, M1) against the fit half of
the flies; the fits are E190's repeated steps, by import; a fit that falls where fitted by more than 0.063 (megamat stage
error, one-fly units) gets E190's tests; the outcomes are (z), (d), (c), (b), (a), with (e) and (f) beside.

To finalize: write the design into the lock (and register its new sites here), `--part lock` to see what follows from it,
`--part lock --final`, commit, `--part copy-lock` (the second copy, results/.../lock.json, which every read checks).
Later changes are amendments: `--part amend --changes '{"sites_off": ["ornpn"]}' --why '...'` takes the ORN->PN site out.

Parts (CLI `--part`): lock [--final]; amend; copy-lock; identity [--which ...]; advance (no simulation: lists what the
reads that are in allow; run it whenever a lane runs dry); read --lane <host>-<n> [--reverse] [--what ...]
[--max-rss-gb G] (claims, resumable, exit 75 to be restarted); list; score; variants.

Outputs: results/E208_feedforward_glomerulus_gains/ (lock.json, identity.json, profiles/, read_list.csv,
reads_<host>_<lane>.csv, provenance_*.json, claims/, entries/, map_predictions.json, fits.json, gates.json, score.json,
score_*.csv, variants.csv); runs in outputs/E208.../read/ and the archive's data/model_outputs/E208.../read/ (E134's
step-3 layout, with <tag>_params.csv and <tag>_factors, _boutons, _pn_table and _unit_potentials.parquet beside).

Usage (from the repository root, once the lock is final):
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

# ---------------------------------------------------------------------------
# the sites: a registry. A site's parameters are read by the fits, the tests, the lanes and the score through it alone

SITE_K, SITE_P = 'pnkc', 'ornpn'
APL_SITES: Tuple[str, ...] = M.SITES
S_MAX = M.S_MAX                                         # ln 4: a quarter to four times
ENTERS: Tuple[str, ...] = ('wiring', 'pn', 'apl', 'map', 'breadth')
UPSTREAM: Tuple[str, ...] = ('wiring', 'pn')            # what the KCs receive with APL off


@dataclass
class ALTerms:
    """What a read's antennal-lobe sites change in E135's port of the PN stage; each such site writes its parameters here
    and one run of the stage takes them all: E135's `Terms` (factors on a PN's own drive, lateral terms), its global
    parameters, or `extra` with a `runner(stage, terms)` for a layer that E135's port does not have (e.g. E207's
    sensitivity to the lateral signal). Whatever they change, the model gets a table of PN rates."""
    gains: Dict[str, float] = field(default_factory=dict)
    laterals: List[Tuple[str, str, float]] = field(default_factory=list)
    params: Dict[str, float] = field(default_factory=dict)
    extra: Dict[str, object] = field(default_factory=dict)
    runner: Optional[Callable] = None

    def run(self, stage) -> pd.DataFrame:
        """The PN rates (glomeruli x odors, Hz, the reading `pn_rates` is given in)."""
        if self.runner is not None:
            return self.runner(stage, self)
        return stage.run(params=self.params or None, reading='preset',
                         terms=_e135().Terms(gains=dict(self.gains), laterals=list(self.laterals)))


@dataclass(frozen=True)
class Site:
    """A place in the model where a read may carry parameters.

    Attributes:
        name: ASCII letters and digits (it goes into labels and file names).
        words: what one parameter is, in plain English.
        enters: 'wiring' (the claw x bouton matrix), 'pn' (the table of PN rates), 'apl' (E190's weights to or from APL),
            'map' (the settings of the form's map from APL's activity to its inhibition) or 'breadth' (the breadth
            weighting of the APL->KC weights).
        params: the parameters' names, one gain a glomerulus for a site `by_glomerulus`; their number is the site's.
        link: 'factor' (a parameter multiplies, its coordinate the natural log, 1 where nothing is changed) or 'value' (the
            coordinate itself, 0 where nothing is changed).
        bounds: the coordinate's range, 0 inside it.
        doses: the values of its map reads, one or two of them.
        by_glomerulus: whether the deals to other glomeruli move its parameters.
        apply: 'wiring': (W, values by parameter) -> W; 'pn': (ALTerms, values by parameter, stage) -> None; 'map':
            (`map_settings`, values) -> settings; 'breadth': (Breadth, values) -> Breadth; 'apl': None.
        multiplier: (coordinates by parameter) -> the free step's multiplier that gives E190's dose, ValueError where it
            has none; None: the free step is taken as solved.
    """
    name: str
    words: str
    enters: str
    params: Callable[[], Sequence[str]]
    link: str = 'factor'
    bounds: Tuple[float, float] = (-S_MAX, S_MAX)
    doses: Tuple[float, ...] = (2.0, 0.5)
    by_glomerulus: bool = True
    apply: Optional[Callable] = None
    multiplier: Optional[Callable[[Mapping[str, float]], float]] = None

    @property
    def scale(self) -> float:
        """The coordinate per unit of a fit's variable: the fits work in a box of +-ln 4 (E190's), 1 for gains within a
        quarter to four times."""
        return max(abs(self.bounds[0]), abs(self.bounds[1])) / S_MAX

    def value(self, c: float) -> float:
        return float(np.exp(float(c))) if self.link == 'factor' else float(c)

    def coord(self, v: float) -> float:
        return float(np.log(float(v))) if self.link == 'factor' else float(v)

    def values(self, coords: Mapping[str, float]) -> Dict[str, float]:
        """The parameters' values of coordinates by parameter (exactly 1, or 0, at a coordinate of 0)."""
        return {str(p): self.value(c) for p, c in dict(coords).items()}

    def record(self) -> dict:
        """What the lock records of the site: a site whose record has changed is refused under it."""
        ps = [str(p) for p in self.params()]
        return dict(words=self.words, enters=self.enters, n_params=len(ps), params=ps, link=self.link,
                    bounds=[float(b) for b in self.bounds], doses=[float(d) for d in self.doses],
                    by_glomerulus=self.by_glomerulus, scaled_free_step=self.multiplier is not None)


SITES: Dict[str, Site] = {}


def register_site(site: Site) -> Site:
    """Adds a site to the registry (an antennal-lobe term: `enters` 'pn' and an `apply` that writes into ALTerms). No
    fit, test, lane or score names a site, so nothing else changes; the lock's design then uses it in its cells."""
    ok = site.name.isascii() and site.name.isalnum()
    if not ok or site.enters not in ENTERS or site.link not in ('factor', 'value') or not 1 <= len(site.doses) <= 2 or \
            not site.bounds[0] <= 0.0 <= site.bounds[1] or site.scale <= 0 or \
            (site.apply is None) != (site.enters == 'apl'):
        raise ValueError(f'{site}')
    if site.enters == 'apl' and site.name not in APL_SITES:
        raise ValueError(f"{site.name}: the sites to and from APL are E190's {APL_SITES}")
    SITES[site.name] = site
    return site


def _apply_ornpn(terms: ALTerms, values: Mapping[str, float], stage) -> None:
    terms.gains.update({g: v for g, v in values.items() if g in set(stage.glomeruli)})


def _apply_mapn(settings: Mapping[str, float], values: Mapping[str, float]) -> dict:
    return dict(settings, n=float(settings['n']) * float(values.get('n', 1.0)))


def _apply_mapcap(settings: Mapping[str, float], values: Mapping[str, float]) -> dict:
    v = float(values.get('invceiling', 0.0))
    inv = 1.0 / float(settings['ceiling']) + v
    return dict(settings) if v == 0.0 else dict(settings, ceiling=1.0 / inv if inv != 0.0 else float('inf'))


def _apply_mapthr(settings: Mapping[str, float], values: Mapping[str, float]) -> dict:
    return dict(settings, thr=float(settings['thr']) + float(values.get('thr', 0.0)))


def _apply_breadthk(breadth: 'Breadth', values: Mapping[str, float]) -> 'Breadth':
    return replace(breadth, exponent=float(breadth.exponent) + float(values.get('k', 0.0)))


def _register_sites() -> None:
    register_site(Site(SITE_K, "one factor per glomerulus on the PN->KC weights of every claw fed by that glomerulus's "
                       'boutons', 'wiring', free_glomeruli, apply=lambda W, v: scale_wiring(W, v),
                       multiplier=lambda c: dose_multiplier(c, claw_glomeruli())))
    register_site(Site(SITE_P, 'one factor per glomerulus on the drive that its PN reads from its own ORN terminals, the '
                       'normalization reading the recorded input', 'pn', free_glomeruli, apply=_apply_ornpn,
                       multiplier=lambda c: dose_multiplier(c, free_glomeruli())))
    for s in APL_SITES:
        register_site(Site(s, f"E190's site {s}: one factor per glomerulus on the weights to or from APL there", 'apl',
                           free_glomeruli, doses=(M.MAP_DOSE,), multiplier=lambda c, s=s: apl_multiplier(s, c)))
    one = "of the map from APL's activity to its inhibition"
    register_site(Site('mapn', f"the power {one}, a factor on the form's own", 'map', lambda: ['n'], by_glomerulus=False,
                       apply=_apply_mapn))
    register_site(Site('mapcap', f"1 over the ceiling {one} (in units of its reference), added to the form's own; 0: none",
                       'map', lambda: ['invceiling'], link='value', bounds=(0.0, 0.9), doses=(0.25,), by_glomerulus=False,
                       apply=_apply_mapcap))
    register_site(Site('mapthr', f"the threshold {one} (in units of its reference), added to the form's own", 'map',
                       lambda: ['thr'], link='value', bounds=(0.0, 0.9), doses=(0.25,), by_glomerulus=False,
                       apply=_apply_mapthr))
    register_site(Site('breadthk', "the exponent of the breadth weighting of the APL->KC weights, added to the base's",
                       'breadth', lambda: ['k'], link='value', bounds=(-2.0, 2.0), doses=(0.5, -0.5), by_glomerulus=False,
                       apply=_apply_breadthk))


# ---------------------------------------------------------------------------
# the forms of APL: any units with any map

APL_UNITS: Dict[str, str] = {'': 'one APL', 'L0': "APL as its arbor's 529 uncoupled units",
                             'G': 'APL as one unit per glomerulus', 'ZQ4': "APL as the calyx's quadrants"}
MAP_WORDS: Dict[str, str] = {'P2': 'the power 2', 'P4': 'the power 4', 'H': 'a release threshold',
                             'S': 'saturating release', N.GAIN: 'the gain (divisive)'}
MAP_WHERE: Dict[str, str] = {'c': 'at the claws', 'b': 'at the boutons', 'cb': 'at the claws and the boutons'}


LIN_ARMS: Tuple[str, ...] = tuple(f'{N.LIN}-{x}' for x in N.SITES)
BASE_NAME_RE = re.compile(r'[a-z][a-z0-9]{0,11}')
FORM_RE = re.compile(rf'{FITTED}({BASE_NAME_RE.pattern})?(L0|G|ZQ4)?(?:-(.+))?')


def arm_parts(arm: str) -> Tuple[str, str]:
    """(map, where) of an arm: E191's (its gated settings too, e.g. 'P1p5-cb', 'S4-c'), or the curve at its linear setting
    at any site ('LIN-c'), from which a fit moves the map's settings; (N.LINEAR, '') for a base."""
    if arm in LIN_ARMS:
        return N.LIN, arm.partition('-')[2]
    m, where = N.parse_arm(arm)
    if m.startswith(N.FROZEN):
        raise ValueError(f'{arm}: a frozen curve is not a form here')
    return m, where


@dataclass(frozen=True)
class Form:
    """A form of APL at the fitted model: its units (APL_UNITS) and its map from APL's activity to its inhibition
    (`arm_parts`), in any combination, on the base or on one of the changed bases that the lock's design names (`base`,
    lower case). Its name: 'A1', 'A1L0', 'A1-P4-c', 'A1G-D-cb', 'A1weak-LIN-cb'."""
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
    def name(self) -> str:
        return f'{FITTED}{self.base}{self.units}' + ('' if self.arm == N.LINEAR else f'-{self.arm}')

    @property
    def linear(self) -> str:
        """The same units on the same base with no map: its name."""
        return Form(self.units, base=self.base).name

    @property
    def settings(self) -> Optional[Dict[str, float]]:
        """The map's own power, ceiling and threshold (in units of the reference); None where it is no curve."""
        if self.map == N.LIN:
            return dict(n=1.0, ceiling=float('inf'), thr=0.0)
        c = N.ALL_CURVES.get(self.map)
        return None if c is None else {k: float(c[k]) for k in ('n', 'ceiling', 'thr')}

    @property
    def words(self) -> str:
        m, c = self.map, self.settings
        text = ', linear' if m == N.LINEAR else f', {MAP_WORDS[m]} {MAP_WHERE[self.where]}' if m in MAP_WORDS else \
            f", a map of power {c['n']:g}, ceiling {c['ceiling']:.3g} and threshold {c['thr']:g} {MAP_WHERE[self.where]}"
        return APL_UNITS[self.units] + text + (f', on the changed base {self.base}' if self.base else '')

    @property
    def reference_form(self) -> Optional[str]:
        """The form whose base sets a curve's reference: the same units, linear; None where the map needs none."""
        return None if self.settings is None else self.linear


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
    """The form whose base reads serve as a form's: its own, but the units' linear one for a map at its linear setting,
    where olfsysm's curve returns APL's potential exactly (E191's identities linF, linL0 and linZQ4)."""
    f = form_of(form)
    return f.linear if f.map == N.LIN else form


# ---------------------------------------------------------------------------
# the breadth weighting, and the changes of the base that a lock may name

LOBES: Dict[str, str] = {
    'family': "the family's antennal lobe: the bouton base with APL off (what every fit so far has)",
    'fittedpn': "the bouton base with the fitted model's PN normalization alone, at the base's threshold, APL off",
    'fitted': "the fitted model itself: its own saved run on the panel's input with APL off, at its own threshold"}
BREADTH_PANELS: Tuple[str, ...] = (APL16, PANEL, V2)


@dataclass(frozen=True)
class Breadth:
    """The breadth weighting of the APL->KC weights: each KC's spike count with APL off, summed over a panel's odors at an
    antennal lobe (`LOBES`), less the odors `without` (abbreviations, at any concentration), to the power `exponent` (0:
    no weighting). The defaults are the present fits'."""
    lobe: str = 'family'
    panel: str = APL16
    without: Tuple[str, ...] = ()
    exponent: float = 2.0

    def __post_init__(self):
        object.__setattr__(self, 'without', tuple(sorted(str(o) for o in self.without)))
        if self.lobe not in LOBES or self.panel not in BREADTH_PANELS or not float(self.exponent) >= 0.0:
            raise ValueError(f'{self}')

    @property
    def is_family(self) -> bool:
        """Whether its counts are the family's own (every odor of the APL16 input, the family's antennal lobe)."""
        return self.lobe == 'family' and self.panel == APL16 and not self.without


@dataclass(frozen=True)
class BaseChange:
    """What a changed base has beside the fitted model: `kws` (model kwargs over the fitted model's, e.g. pn_inhadd and
    pn_inhsc), `breadth` (None: the family's weights as they are), `fold_breadth` (whether an odor fold's reads take the
    breadth without the fold's odors), `coords` (fixed coordinates by site and parameter)."""
    kws: Mapping[str, float] = field(default_factory=dict)
    breadth: Optional[Breadth] = None
    fold_breadth: bool = False
    coords: Mapping[str, Mapping[str, float]] = field(default_factory=dict)


NO_CHANGE = BaseChange()


def base_change(spec: Mapping, fold_odors: Optional[Sequence[str]] = None) -> BaseChange:
    """A changed base as the design writes it: {'words', 'kws', 'breadth': Breadth's fields, 'fold_breadth', 'coords'},
    each optional but the words; in a fold's read with `fold_breadth`, its breadth without the fold's odors too."""
    d = dict(spec)
    if not str(d.pop('words', '')).strip():
        raise ValueError(f'a changed base needs its words: {spec}')
    br = d.pop('breadth', None)
    ch = BaseChange(breadth=None if br is None else Breadth(**dict(br, without=tuple(br.get('without') or ()))), **d)
    bad = [k for k, v in ch.kws.items() if k.startswith('_') or k == 'pn_rates' or not isinstance(v, (int, float, bool))]
    if bad:
        raise ValueError(f'a changed base sets numbers or switches of the model alone, not {bad}')
    for site, co in ch.coords.items():
        lo, hi = SITES[site].bounds
        if SITES[site].enters == 'map':
            raise ValueError(f"a changed base: {site} is the form's to set (its name, or a fit's site)")
        if set(co) - {str(p) for p in SITES[site].params()} or not all(lo <= float(v) <= hi for v in co.values()):
            raise ValueError(f'a changed base: {site} {co}')
    if ch.fold_breadth and fold_odors is not None:
        b = ch.breadth or Breadth()
        ch = replace(ch, breadth=replace(b, without=b.without + tuple(fold_odors)))
    return ch


def change_of(design: Mapping, form: str, fold: Optional[int] = None, folds: Optional[Sequence[Sequence[str]]] = None
              ) -> BaseChange:
    """The base's changes in a form under a design (`NO_CHANGE` for the fitted model itself)."""
    b = form_of(form).base
    if not b:
        return NO_CHANGE
    return base_change(design['bases'][b], None if fold is None else folds[int(fold)])


# ---------------------------------------------------------------------------
# the read list, the steps of a design and the outcomes

STEP_KINDS: Tuple[str, ...] = ('identities', 'maps', 'fits', 'tests', 'cross', 'panels')
WHAT: Tuple[str, ...] = ('base', 'map', 'fit', 'guarded', 'onT', 'onS', 'fold', 'deal', 'perm', 'permT', 'cross', 'panel')
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'step', 'what', 'cell', 'sites', 'form', 'label', 'panel', 'wiring',
                                 'half', 'profiles', 'site', 'param', 'fit', 'stepno', 'candidate', 'size', 'point',
                                 'fold', 'listed', 'listed_host', 'listed_commit')
ROW_META: Tuple[str, ...] = tuple(c for c in LIST_COLUMNS if c not in ('order', 'tag', 'profiles', 'listed',
                                                                       'listed_host', 'listed_commit'))
OUTCOMES: Dict[str, str] = {
    'z': 'an identity fails',
    'd': 'no fit falls where fitted beyond the bar',
    'c': 'a fit falls where fitted and not on the wirings and flies it did not use',
    'b': ('megamat only: the fall holds on other wirings and flies, and it fails the odor folds or a control, or a stage '
          'or a panel pays'),
    'a': 'a fit holds: a candidate, which goes to Tom and Yang with its gains listed',
    'e': 'beside, the cross: whether any form of APL or any map changes what the gains do',
    'f': ("beside: whether the fitted gains follow a measured quantity: the hemibrain's PN->KC synapse counts per claw "
          "by glomerulus for the PN->KC gains, E135's measured gains for the ORN->PN ones"),
}

# the choices this code makes where the entry leaves one; the lock lists them with the design's own open points
CHOICES: Tuple[dict, ...] = (
    dict(id='factors_not_normalized', point="whether a feedforward site's factors are divided by their mean, as E190's",
         chosen='no: the entry defines the factors themselves, and a gain moves its own glomerulus alone; the hold '
                'absorbs an overall scale only through the threshold and APL'),
    dict(id='map_columns', point='a map column',
         chosen="two doses: the central difference on each wiring; one dose: the change from the form's base (E190's, at "
                "APL's sites, x2 alone); the mean of the two wirings; a parameter with a map read whose hold ended at a "
                'bound is left unchanged'),
    dict(id='free_scale', point="the free candidate's dose",
         chosen=("E190's: the step's factor has a 90th over 10th percentile of 4 over the site's units: the hemibrain's "
                 "claws for the PN->KC gains, the glomeruli's PNs (one a glomerulus) for the ORN->PN ones, E190's units at "
                 "APL's sites; a site without such units takes the step as solved")),
    dict(id='box', point='parameters with other ranges',
         chosen=("the fits work in E190's box of +-ln 4, each parameter's coordinate scaled to it by its widest bound; a "
                 "one-sided range is clipped after the solve")),
    dict(id='holds_on_T', point="'the held-out half' and 'the wirings and flies it did not use'",
         chosen="E190's: a fall on T by more than the bar and twice its standard error against half b (of record) and "
                'half a both'),
    dict(id='folds', point='the four odor folds',
         chosen=("E190's: the ridge's first step solved without each fold's odors, simulated on the fit's wirings at the "
                 "size accepted at the first step (1 where none was); the share kept is the folds' pooled fall on their "
                 "own odors over the first step's fall on the same entries, at least half")),
    dict(id='deals', point='the five deals of the gains to other glomeruli, beyond four',
         chosen=("E190's label draws (one permutation of the glomeruli at every site with one parameter a glomerulus, the "
                 "others kept; correlation with the point within +-0.25; seeds from 2026121701), read on T against half b, "
                 "for the point of record and, where it is another, the guarded point; a deal is beaten when the point's "
                 'change is lower by more than 0.063 (E190 used the bar in force then, 0.020)')),
    dict(id='permuted_flies', point='the same fit to flies with permuted odor labels',
         chosen="E190's: two fits (its two sets of ten permutations), the free candidate, at most two steps, their "
                "points of record on T; the true fit's fall on T must exceed each one's by more than 0.063"),
    dict(id='all_views', point="'all eight wirings over all three views'",
         chosen=("the point's megamat stage error on the eight wirings against all the flies lower than its base's by "
                 "more than 0.063 and twice its standard error, and no stage worse than its base's beyond that stage's "
                 "own spread, on strength or over every view (E139's spreads)")),
    dict(id='base_of_a_form', point='what a fit inside a form is compared with',
         chosen=("on megamat its form's own base (the same APL without the gains), with the change from the fitted model "
                 'beside; on the held-out panels the fitted model')),
    dict(id='map_settings', point="a map's settings as a fit's parameters",
         chosen=("one-parameter sites: 'mapn' (the power, a factor on the form's own), 'mapcap' (1 over the ceiling, added) "
                 "and 'mapthr' (the threshold, added), both in units of the reference; from the linear setting ('A1-LIN-cb') "
                 "they start at the fitted model exactly. The reference stays E191's (the mean APL potential of the form's "
                 'linear base), and the gain map has no setting beside the APL scale that the hold sets')),
    dict(id='breadth_fitted', point="the breadth 'at the fitted model's antennal lobe'",
         chosen=("both readings can be named: 'fittedpn', the family's bouton base with the fitted model's PN normalization "
                 "alone (its threshold kept, no KC-KC inhibition; one simulation a wiring), and 'fitted', the fitted model's "
                 'own saved APL-off run (its held threshold too: about 37 spikes a KC on the hemibrain\'s wiring against the '
                 "family's 7, so the 1 added to every count weighs less)")),
    dict(id='breadth_folds', point="an odor fold with the breadth taken without the fold's odors",
         chosen=("the fold's fall is from a base read with the same breadth; the map and the first step stay those of the "
                 'breadth over every odor')),
    dict(id='outcome_order', point="'the first of (z), (d), (c), (b), (a) that applies' with several fits",
         chosen=('(c) when no fit that falls where fitted holds on T; (b) when one holds on T and none passes every '
                 'test; (a) when one passes every test')),
    dict(id='cross_point', point='which gains the cross reads',
         chosen=("the point of record of the named step's fit with the largest fall where fitted, on T against half b, each "
                 "form from its own base; E191's saved bases are used where it has them")),
    dict(id='candidate_wirings', point="a candidate's wirings",
         chosen="the panels on all eight wirings (E190's); megamat on T is read in the tests"),
    dict(id='cmix', point="'the control mixtures are read as uploaded, of record, with megamat's units beside'",
         chosen="E136's `score_panels` (as uploaded, the gate) and `score_e137_beside` (E137's readings, beside)"),
    dict(id='measured_gains', point="(f)'s measured quantities and rule",
         chosen=("K: the log of the hemibrain's PN->KC synapses per claw, the mean over a glomerulus's claws (E163's "
                 "`synapse_claw_weights`); P: the log of E135's gains from all seven PN flies (step1_fits.json, "
                 "all_flies/all/R2: 28 glomeruli less those not following their terminals); 'follows' at a Spearman ρ "
                 'over glomeruli with a two-sided permutation p below 0.05, its sign given')),
)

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


def claw_glomeruli() -> List[str]:
    """Each claw's glomerulus on the hemibrain's wiring (the units of the PN->KC gains' dose)."""
    from experiments import E75_glomerulus_apl_profile as E75
    return E75.claw_glomeruli(M._e183().base_weights(FITTED, 'real')[1]).astype(str).tolist()


def panel_orn(panel: str) -> pd.DataFrame:
    """A panel's ORN input (E134's `panel_input`)."""
    from experiments import E134_population_baseline as B
    if panel not in (PANEL,) + PANELS:
        raise ValueError(f'{panel=}')
    return B.panel_input(panel)


# ---------------------------------------------------------------------------
# the inputs of a read (pure where they take their inputs)

def scale_wiring(W: pd.DataFrame, factors: Mapping[str, float]) -> pd.DataFrame:
    """The PN->KC site: the claw x bouton matrix with every claw's weight times the factor of its bouton's glomerulus
    (E163's `scale_columns`; a glomerulus without a factor keeps 1)."""
    f = pd.Series({str(g): float(v) for g, v in dict(factors).items()}, dtype=float)
    return _e163().scale_columns(W, f, level='glomerulus')


def pn_table(stage, values: Optional[Mapping[str, Mapping[str, float]]] = None) -> Tuple[pd.DataFrame, dict]:
    """The PN rates (glomeruli x odors, Hz, 'preset' reading) of the fitted model's PN stage (E135's port) with the
    antennal-lobe sites' parameters (`values`: site -> values by parameter), all in one run of the stage (`ALTerms`);
    without `values` the stage's own table. An entry within E204's OWN_TOL_HZ of its own rate is set to it; every other
    entry is held inside the rates that the model's PN reaches with its own LN by E135's `clip_table`. Returns (the
    table, its record)."""
    E135 = _e135()
    own = stage.run(reading='preset')
    if values is None:
        return own, dict(kind="the stage's own table", n=int(own.size), n_at_own=int(own.size), clip=None)
    terms = ALTerms()
    for s, v in values.items():
        if SITES[s].enters != 'pn':
            raise ValueError(f'{s} does not act on the PN stage')
        SITES[s].apply(terms, v, stage)
    T = terms.run(stage).reindex(index=own.index, columns=own.columns)
    same = np.abs(T.to_numpy() - own.to_numpy()) <= _e204().OWN_TOL_HZ
    held, clip = E135.clip_table(T.mask(same), stage.rate_bounds(), list(stage.glomeruli), None, E135.CLIP_POLICY)
    out = own.where(same, held)
    return out, dict(kind='antennal-lobe parameters', n=int(out.size), n_at_own=int(same.sum()), clip=clip,
                     sites=sorted(values), values={s: dict(v) for s, v in values.items()})


def fittedpn_counts(wiring: str) -> pd.DataFrame:
    """E161's `on_hand_counts` with the fitted model's PN normalization: the bouton base at its own parameters, APL off, on
    the odors on hand (KCs x stimulus keys, spike counts); one simulation a wiring, cached in breadth/."""
    path = _sub('breadth') / f'{wiring}_fittedpn_off_spike_counts.parquet'
    if path.exists():
        return pd.read_parquet(path)
    from pyolfsysm import mb_model
    E161 = M._e161()
    init, kws, _ = E161._base(wiring)
    sim, _ = mb_model.make_fixed_param_kc_simulator(E161.on_hand()[0], initial_params=init,
                                                    **dict(kws, **M._e171().base_kws(FITTED, wiring, PANEL)))
    counts = sim(dict(init, **E161.APL_OFF))[1].astype(float)
    counts.columns = pd.Index(E161._stim_columns(counts), name='stimulus')
    _put_parquet(counts, path)
    return counts


def breadth_counts(breadth: Breadth, wiring: str) -> Tuple[pd.DataFrame, List[str]]:
    """(KCs x stimuli, spike counts with APL off; each stimulus's abbreviation) behind a breadth (`LOBES`): E161's run of
    the bouton base on the odors on hand (whose APL16 columns give the family's breadth exactly), the same with the fitted
    model's PN normalization, or the fitted model's own saved run on the panel."""
    if breadth.lobe != 'fitted':
        E161 = M._e161()
        counts, st = E161.on_hand_counts(wiring) if breadth.lobe == 'family' else fittedpn_counts(wiring), E161.on_hand()[1]
        st = st[[breadth.panel in str(i).split('+') for i in st['inputs']]]
        return counts[list(st['key'])], [str(a) for a in st['abbrev']]
    counts = start_of(wiring, breadth.panel)[1].conditions['off']['spike_counts']
    return counts, [str(H.odor_abbrev(str(c[-1] if isinstance(c, tuple) else c))) for c in counts.columns]


def breadth_series(breadth: Breadth, wiring: str) -> pd.Series:
    """Each KC's breadth, by KC id: the family's own series where it is the family's, else the sum over the kept odors."""
    from experiments import E83_cross_wiring_fit as E83
    fam = E83.wiring_parts(wiring)['breadth']
    if breadth.is_family:
        return fam
    counts, abbrevs = breadth_counts(breadth, wiring)
    keep = [i for i, a in enumerate(abbrevs) if a not in breadth.without]
    if not keep:
        raise ValueError(f'{breadth}: no odor left')
    out = M._e161().breadth_over(counts.iloc[:, keep].astype(float))
    if len(out) != len(fam) or set(out.index) != set(fam.index):
        raise RuntimeError(f"{breadth} on {wiring}: other KCs than the family's")
    return out.reindex(fam.index)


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
    which checks the port against olfsysm's own layers); cached in the process. Returns (stage, record)."""
    key = (wiring, panel, json.dumps(_js(dict(kws)), sort_keys=True))
    if key not in _STAGES:
        built = _e163().build_model(wiring, panel, dict(params), kws=dict(kws))
        _STAGES[key] = _e204().base_stage(built)
        del built
        gc.collect()
    return _STAGES[key]


# ---------------------------------------------------------------------------
# a read: the fitted model with its gains, in a form of APL

def start_of(wiring: str, panel: str):
    """The fitted model's start on a wiring and panel: (its APL-on parameters, its saved run): E171's on megamat, E192's
    `fitted_panel_start` on another panel."""
    return M._e171().start_of(FITTED, wiring, PANEL) if panel == PANEL else Q.fitted_panel_start(wiring, panel)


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


def form_reference(form: Form, wiring: str, panel: str) -> Optional[float]:
    """A curve's reference (E191's rule: the mean of the base's APL potential over units, megamat's odors and the
    response window, APL on): of the fitted model's own run under one APL (E191's `reference`), of this experiment's base
    read of the same units, linear, in a local form or on a changed base. None where the map needs none."""
    if form.reference_form is None:
        return None
    if form.reference_form == FITTED:
        return N.reference(FITTED, wiring, panel)
    run = base_run(form.reference_form, wiring, panel)
    if run is None:
        raise FileNotFoundError(f"{form.name}: {form.reference_form}'s base on {wiring} ({panel}) is not saved")
    apl = run.conditions['on']['apl']
    own = None if panel == PANEL else [o for o in H.MEGAMAT12 if o in set(map(str, apl.index))] or None
    return N.reference_of(apl, own)


def map_settings(form: Form, values: Optional[Mapping[str, Mapping[str, float]]] = None) -> Optional[Dict[str, float]]:
    """A curve's power, ceiling and threshold: the form's own with the 'map' sites' changes (`values`: site -> values by
    parameter); None for a form that is no curve. ValueError outside what olfsysm's curve takes."""
    c = form.settings
    for site, v in (values or {}).items():
        if c is None:
            raise ValueError(f'{form.name}: {site} sets a curve, and this form has none')
        c = SITES[site].apply(c, v)
    if c is not None and not (c['n'] > 0.0 and c['ceiling'] > 1.0 and 0.0 <= c['thr'] < 1.0):
        raise ValueError(f'{form.name}: {c} is not a curve')
    return c


def set_map(built, form: Form, ref: Optional[float], settings: Optional[Mapping[str, float]]) -> dict:
    """The form's map set on a build before its simulations: E191's `apply_arm` for its arms as they are, else the same
    curve option at `settings`. Returns the record that E191's `check_form` holds the run to."""
    if form.map != N.LIN and settings == form.settings:
        return N.apply_arm(built, form.arm, ref)
    N.require_option()
    from pyolfsysm.mb_model import set_apl_curve_params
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
    return dict(arm=form.arm, **p)


def hold_and_run(form: Form, wiring: str, panel: str, coords: Mapping[str, Mapping[str, float]], label: str,
                 own_table: bool = False, same_gains=None, change: BaseChange = NO_CHANGE) -> dict:
    """A read, as E191's `hold_and_run_arm` at the fitted model, with any set of sites in any form of APL: the fitted
    model from its own saved run on the panel (`start_of`), built by E163's `build_model` with E171's kwargs of the fitted
    model, the claw x bouton matrix changed by the 'wiring' sites and one table of PN rates by the 'pn' sites
    (`pn_table`, through `pn_rates`); the four unscaled APL weights (`apl_weights` of the 'apl' sites' gains and, where
    the base or a 'breadth' site changes it, the breadth weighting) set in place; the form's units and its map at its
    settings (`map_settings`); both response counts of the start run held; both conditions run with every stage saved,
    which must give the hold's outputs exactly. A site named in `coords` is taken through its path even with nothing
    changed (the identities). `change`: what a changed base has beside the fitted model.

    With a table (or `own_table`: the stage's own) the run's PN rates must be the table's (E135's `run_pn_check`). In a
    local form APL acts on nothing when it is off: the APL-off run must equal the start's where nothing upstream of APL
    is changed, and `same_gains`' (the same parameters' saved run under one APL) where something is.

    Returns E190's dict (out, hold, params, params_off, targets, read_targets, built, start_run, start_params, thresholds,
    build, apl_off, potentials, seconds, peak_rss_gb, weights, base_weights, W, factor_record) with 'form', 'pn' (the
    table's record), 'pn_table', 'coords' (the base's fixed ones included), 'breadth' (the `Breadth`, None for the family's
    weights as they are) and 'breadth_series'."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E135, E161, E171, E187 = _e135(), M._e161(), M._e171(), M._e187()
    if set(coords) & set(change.coords):
        raise ValueError(f'{label}: {sorted(set(coords) & set(change.coords))} are fixed in the base')
    coords = {**change.coords, **coords}
    by = {e: {s: dict(v) for s, v in coords.items() if SITES[s].enters == e} for e in ENTERS}
    settings = map_settings(form, {s: SITES[s].values(v) for s, v in by['map'].items()})
    breadth = change.breadth or (Breadth() if by['breadth'] else None)
    for s, v in by['breadth'].items():
        breadth = SITES[s].apply(breadth, SITES[s].values(v))
    t0 = time.time()
    p0, start = start_of(wiring, panel)
    orn = panel_orn(panel)
    with M._family_module() as F:
        read_targets = F.read_targets(wiring, panel, orn.shape[1], R.require_lock())
    kws = dict(E171.base_kws(FITTED, wiring, panel) or {}, **change.kws)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)

    w, bw, W0, frec = apl_weights(wiring, by['apl'], breadth)
    W = W0
    for s, v in by['wiring'].items():
        W = SITES[s].apply(W, SITES[s].values(v))
    table, pn_rec, stage = None, None, None
    if own_table or by['pn']:
        stage, srec = fitted_stage(wiring, panel, p0, kws)
        table, pn_rec = pn_table(stage, {s: SITES[s].values(v) for s, v in by['pn'].items()} or None)
        pn_rec['stage'] = srec
        kws['pn_rates'] = E135.input_columns(E135.route1_pn_rates(table, stage.glomeruli), orn)
    built = _e163().build_model(wiring, panel, p0, kws=kws, W=W)
    E187._set_cells(built, w)
    built.info.update(base=FITTED)
    reader, build = set_form_units(built, form, wiring, W0)
    ref = form_reference(form, wiring, panel)
    frm = set_map(built, form, ref, settings)
    if not form.units:
        reader = N.one_apl_reader(N.arm_name('P2', form.where) if form.map == N.LIN else form.arm, built.vars()[0])
    hd = N.hold(built, p0, targets[:2], size, label, form.map == N.GAIN)
    if int(hd['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hd['on'][0].size} entries, the saved run {size}")
    off = None
    if form.units:
        off = apl_off_against(hd, same_gains, label) if change.kws or any(by[e] for e in UPSTREAM) else \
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
                                                       reference=ref, settings=settings),
                breadth=breadth, breadth_series=None if breadth is None else breadth_series(breadth, wiring),
                weights=w, base_weights=bw, W=W, factor_record=frec, pn=pn_rec, pn_table=table,
                coords={s: dict(v) for s, v in coords.items()}, seconds=round(time.time() - t0, 1),
                peak_rss_gb=E187._peak_rss_gb())


def apl_off_against(hold: Mapping, saved, label: str) -> dict:
    """A local form's APL-off run with feedforward gains against the same gains' saved run under one APL: 0 differing
    counts and responses (APL off, the units act on nothing), RuntimeError otherwise; a record that it was not checked
    where that run is not on hand."""
    if saved is None:
        return dict(against=None, why="the same gains' run under one APL is not on hand")
    E161 = M._e161()
    resp, counts = hold['off']
    rec = dict(against=str(saved.tag), thr_factor=float(hold['thr_factor']),
               apl_off_spike_counts_differ=E161._differ(counts, saved.conditions['off']['spike_counts']),
               apl_off_responses_differ=E161._differ(resp, saved.conditions['off']['responses']))
    if rec['apl_off_spike_counts_differ'] != 0 or rec['apl_off_responses_differ'] != 0:
        raise RuntimeError(f"{label}: the APL-off check fails (the builder's failure, not a result): {rec}")
    return rec


# ---------------------------------------------------------------------------
# names, profile files and the read list

def read_tag(form: str, label: str, panel: str, wiring: str) -> str:
    """'<form>-<label>_<panel>_<wiring>', e.g. 'A1-E208m-pnkc-DM2-x2_megamat_real', 'A1L0-base_megamat_P3'."""
    if form_of(form).name != form or panel not in (PANEL,) + PANELS or wiring not in ALL_WIRINGS:
        raise ValueError(f'{form=} {panel=} {wiring=}')
    return f'{form}-{_name(label)}_{panel}_{wiring}'


def map_label(site: str, param: str, dose: float) -> str:
    return _name(f'E208m-{site}-{param}-x{M.mult_label(dose)}')


def point_label(fid: str, k: int, cand: str, m: float) -> str:
    return _name(f'E208f-{fid}-s{int(k)}-{cand}-x{M.mult_label(m)}')


def profile_text(coords: Mapping[str, float]) -> str:
    """A profile file's text: param, coord (the log-gain of a factor), sorted by parameter, the nonzero ones."""
    rows = sorted((str(g), float(v)) for g, v in coords.items() if float(v) != 0.0)
    return pd.DataFrame(rows, columns=['param', 'coord']).to_csv(index=False)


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
    if not p.exists() or _sha256_file(p) != str(sha256):
        raise RuntimeError(f"{p.name} is not the read list's (sha256 {str(sha256)[:8]}...)")
    df = pd.read_csv(p, float_precision='round_trip', dtype={'param': str})
    return {str(g): float(v) for g, v in zip(df['param'], df['coord'])}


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


def map_rows(site: str, step: str, form: str = FITTED, write: bool = True) -> List[dict]:
    """A site's map reads in a form: each parameter at its site's doses on the fit's wirings, megamat."""
    S, rows = SITES[site], []
    for g in S.params():
        for d in S.doses:
            name, co = map_label(site, g, d), {str(g): S.coord(d)}
            prof = {site: write_profile(name, co) if write else (name, _sha_of(profile_text(co)))}
            rows += [_row('map', step, form, name, w, prof, site=site, param=g, size=M.mult_label(d))
                     for w in FIT_WIRINGS]
    return rows


def base_rows(form: str, step: str, wirings: Sequence[str], panel: str = PANEL, own: bool = True, half: str = 'fit'
              ) -> List[dict]:
    """The base reads that a form's reads need and that are not saved: the form's own (`own`) and, for a curve, the same
    units' linear one on the same base, which sets the curve's reference."""
    need = [f for f in (form_of(form).reference_form, base_form(form) if own else None) if f]
    return [_row('base', step, f, BASE_LABEL, w, {}, panel=panel, half=half)
            for f in dict.fromkeys(need) for w in base_missing(f, wirings, panel)]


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
    """What a read list would pass (pure): each step beyond its budget and 'cap' beyond the cap, the identities counted
    in it."""
    budget = {str(s['id']): int(s['budget']) for s in design['steps']}
    over = {w: int(n) for w, n in n_by_step.items() if n > budget.get(w, 0)}
    total = int(sum(n_by_step.values())) + len(identities_wanted(design))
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


def row_open(row: Mapping, design: Mapping) -> Tuple[bool, str]:
    """Whether the design lets a listed read run, and why not (pure): not one that uses a site taken out."""
    off = set(str(row.get('sites') or '').split()) & set(design.get('sites_off') or ())
    return (False, f"{', '.join(sorted(off))} taken out") if off else (True, '')


def row_waits(row: Mapping) -> str:
    """What a listed read waits for: a curve needs its reference, its units' linear base on the wiring and panel ('' where
    it waits for nothing)."""
    f = form_of(str(row['form']))
    if f.reference_form is None or not base_missing(f.reference_form, [str(row['wiring'])], str(row['panel'])):
        return ''
    return f"{f.reference_form}'s base"


def design_of(lock: Mapping) -> dict:
    """The design in force: the lock's 'design' with each amendment's 'design_changes' over it in order: 'sites_off'
    (the sites taken out) and 'read_cap' replaced, 'bases', 'cells' and 'steps' added to."""
    d = json.loads(json.dumps(lock['design']))
    for a in M.amendments_of(lock):
        ch = a.get('design_changes') or {}
        bad = set(ch) - {'sites_off', 'read_cap', 'bases', 'cells', 'steps'}
        if bad:
            raise ValueError(f'an amendment changes {sorted(bad)}')
        for k in ('sites_off', 'read_cap'):
            if k in ch:
                d[k] = ch[k]
        if set(ch.get('cells') or {}) & set(d['cells']) or set(ch.get('bases') or {}) & set(d.get('bases') or {}) or \
                {str(s['id']) for s in ch.get('steps') or []} & {str(s['id']) for s in d['steps']}:
            raise ValueError('an amendment adds bases, cells and steps, and changes none')
        d['bases'] = dict(d.get('bases') or {}, **(ch.get('bases') or {}))
        d['cells'].update(ch.get('cells') or {})
        d['steps'] += ch.get('steps') or []
    return check_design(d)


def check_sites_in(sites: Sequence[str], form: str, design: Mapping) -> None:
    """ValueError unless a form takes the sites over their whole range: a map's settings a curve that stays one, the
    breadth's exponent at least 0, and no site that the form's base fixes."""
    f, ch = form_of(form), change_of(design, form)
    if set(sites) & set(ch.coords):
        raise ValueError(f'{form}: {sorted(set(sites) & set(ch.coords))} are fixed in its base')
    for x in list(sites) + list(ch.coords):
        S = SITES[x]
        for c in S.bounds if S.enters in ('map', 'breadth') else ():
            v = S.values({p: c for p in S.params()})
            map_settings(f, {x: v}) if S.enters == 'map' else S.apply(ch.breadth or Breadth(), v)


def check_design(design: Mapping) -> dict:
    """The design, checked against the code (ValueError): registered sites, cells of them, changed bases and forms that
    exist, sites that their forms take, step kinds with what each needs, gates on earlier steps, panels and budgets."""
    d = dict(design)
    for b, spec in (d.get('bases') or {}).items():
        if not BASE_NAME_RE.fullmatch(b):
            raise ValueError(f'the changed base {b!r}: lower-case letters and digits')
        try:
            base_change(spec)
        except (TypeError, KeyError) as e:
            raise ValueError(f'the changed base {b}: {e}') from e
    if set(d.get('sites_off') or ()) - set(SITES):
        raise ValueError(f"sites_off {d['sites_off']}: the sites are {sorted(SITES)}")
    for c, sites in d['cells'].items():
        if set(sites) - set(SITES) or len(set(sites)) != len(sites) or not sites:
            raise ValueError(f'cell {c}: {sites}')
        _name(c)
    seen: Dict[str, dict] = {}
    for s in d['steps']:
        i, kind = str(s['id']), s['kind']
        if i in seen or kind not in STEP_KINDS or int(s['budget']) < 0:
            raise ValueError(f'step {i}: {kind}')
        if 'when' in s and (str(s['when']['step']) not in seen or not {'fall_over', 'fall_at_least'} & set(s['when'])):
            raise ValueError(f"step {i}: the gate {s['when']}")
        for f in s.get('fits') or []:
            if f['cell'] not in d['cells']:
                raise ValueError(f"step {i}: the cell {f['cell']}")
        for f in [x.get('form', FITTED) for x in s.get('fits') or []] + list(s.get('forms') or []) + \
                [s.get('form', FITTED)]:
            if form_of(f).base and form_of(f).base not in (d.get('bases') or {}):
                raise ValueError(f'step {i}: {f} is on a base that the design does not name')
        for f in s.get('fits') or []:
            check_sites_in(d['cells'][f['cell']], f.get('form', FITTED), d)
        if kind == 'maps':
            check_sites_in([x for x in s.get('sites') or () if x in SITES], s.get('form', FITTED), d)
        known = set(SITES) | ({'own'} if kind == 'identities' else set())
        if set(s.get('sites') or ()) - known or set(s.get('panels') or ()) - set(PANELS):
            raise ValueError(f'step {i}: {s}')
        need = dict(identities=('sites',), maps=('sites',), fits=('fits', 'tests'), cross=('of', 'forms'), panels=('of', 'panels'))
        missing = [k for k in need.get(kind, ()) if k not in s]
        if missing:
            raise ValueError(f'step {i}: {missing} missing')
        of = [str(x) for x in (s['of'] if isinstance(s.get('of'), list) else [s['of']] if 'of' in s else [])]
        if any(seen.get(o, {}).get('kind') != 'fits' for o in of):
            raise ValueError(f'step {i}: of {of}, which are not earlier fits')
        for c in {f['cell'] for o in of for f in seen[o]['fits']} if kind == 'cross' else ():
            for f in s['forms']:
                check_sites_in(d['cells'][c], f, d)
        seen[i] = s
    for s in d['steps']:
        if s['kind'] == 'fits' and str(s['tests']) not in seen:
            raise ValueError(f"step {s['id']}: its tests' step {s['tests']}")
    stop = d.get('stop')
    if stop and (str(stop['step']) not in seen or 'fall_over' not in stop or
                 {str(c) for c in stop['closes']} - set(seen)):
        raise ValueError(f'the stop rule {stop}')
    return d


@dataclass(frozen=True)
class FitSpec:
    """A fit that the design asks for: its id, the cell's name, its sites, the form it is fitted in, its step and the step
    that its tests count in."""
    fit: str
    cell: str
    sites: Tuple[str, ...]
    form: str
    step: str
    tests: str


def planned_fits(design: Mapping) -> List[FitSpec]:
    """The design's fits in its order (pure). A site taken out leaves its cells (their names say so); a cell left empty,
    or the same as one before it in the same form, is dropped: without the ORN->PN site the design's K, P and both are
    K."""
    off = set(design.get('sites_off') or ())
    out, seen = [], set()
    for s in design['steps']:
        for f in s.get('fits') or []:
            full, form = tuple(design['cells'][f['cell']]), f.get('form', FITTED)
            sites = tuple(x for x in full if x not in off)
            if not sites or (frozenset(sites), form) in seen:
                continue
            seen.add((frozenset(sites), form))
            cell = f['cell'] + ('' if sites == full else '-without-' + '-'.join(x for x in full if x in off))
            out.append(FitSpec(fit_id(cell, form), cell, sites, form, str(s['id']), str(s['tests'])))
    return out


def planned_maps(design: Mapping, write: bool = False) -> List[dict]:
    """The reads of the design's ungated map steps: they are listed first, and the lock names them."""
    off = set(design.get('sites_off') or ())
    return [r for s in design['steps'] if s['kind'] == 'maps' and 'when' not in s
            for x in s['sites'] if x not in off for r in map_rows(x, str(s['id']), s.get('form', FITTED), write)]


def identities_wanted(design: Mapping) -> Tuple[str, ...]:
    """The identities the design asks for: every site in it (and the stage's own table, 'own') on the fit's wirings,
    '<site>@<wiring>', without the sites taken out ('own' only with a site at the PN stage)."""
    off = set(design.get('sites_off') or ())
    kinds = [k for s in design['steps'] if s['kind'] == 'identities' for k in s['sites'] if k not in off]
    if not any(k in SITES and SITES[k].enters == 'pn' for k in kinds):
        kinds = [k for k in kinds if k != 'own']
    return tuple(f'{k}@{w}' for w in FIT_WIRINGS for k in kinds)


# ---------------------------------------------------------------------------
# the lock and the checkout

def entry_text(spec: Mapping[str, str]) -> str:
    """An entry's text in one of the shared directory's notes: from its heading ('from') to the next entry's ('to')."""
    text = (H.shared_dir() / spec['note']).read_text()
    a = text.index(spec['from'])
    b = text.find(spec['to'], a)
    return text[text.rfind('\n', 0, a) + 1:text.rfind('\n', 0, b) + 1 if b > 0 else len(text)].rstrip() + '\n'


def standing_bars() -> dict:
    """The bars that no design sets: megamat's, each stage's own spread (E139's, the SD over the family's eight wirings,
    on strength and over every view) and the held-out panels' (E191's)."""
    e139 = _read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    stages = tuple(M._e136().LOSS_STAGES)
    return dict(megamat=BAR, se_times=SE_TIMES, keep_share=KEEP_SHARE, draws_beaten=DRAWS_BEATEN,
                stages={s: float(e139['spreads'][s]) for s in stages},
                stages_all_views={s: float(e139['beside']['spreads_all_views'][s]) for s in stages},
                stages_source='E139_normalization_ladder/classes.json',
                panels={Q.key_name(k): v for k, v in N.PANEL_HOLD_BARS.items()}, kiwi=Q.KIWI_SPREAD)


def form_records(design: Mapping) -> Dict[str, dict]:
    """Every form that a design's steps name, in words, with its map's settings (a ceiling of None: none)."""
    fs = [x for s in design['steps'] for x in [f.get('form', FITTED) for f in s.get('fits') or []] +
          list(s.get('forms') or []) + [s.get('form', FITTED)]]

    def one(f):
        c = f.settings
        return dict(words=f.words, map=None if c is None else dict(c, ceiling=c['ceiling'] if np.isfinite(c['ceiling'])
                                                                   else None))
    return {f: one(form_of(f)) for f in dict.fromkeys(fs)}


def site_records(design: Mapping) -> Dict[str, dict]:
    """The registry's record of every site that a design's cells and steps name."""
    used = {s for c in design['cells'].values() for s in c} | {x for s in design['steps'] for x in s.get('sites') or []}
    return {s: SITES[s].record() for s in sorted(used & set(SITES))}


def lock_contents(design: Mapping, status: str = 'draft') -> dict:
    """The lock of a design: the design as given, and what follows from it and the code (the registry's record of its
    sites, the bars, the fits' rules, the folds, the map reads with their profiles' sha256, the entry's text)."""
    E184 = M._e184()
    d = check_design(json.loads(json.dumps(design)))
    text = entry_text(d['spec']) if d.get('spec') else None
    keep = ('tag', 'step', 'what', 'form', 'label', 'panel', 'wiring', 'profiles')
    return _js(dict(
        experiment=EXPERIMENT, status=status, script=SCRIPT, design=d,
        entry_text=text, entry_sha256=None if text is None else _sha_of(text),
        base=("the fitted model (E136's A1), both response counts of its own saved run on the wiring and panel held in "
              'every read (megamat at 0.0915 with APL on)'),
        wirings=dict(fit=list(FIT_WIRINGS), S=list(S_WIRINGS), T=list(T_WIRINGS)),
        loss=("E136's megamat stage error on strength by odor (E139's measure), on the mean views of the fit's two "
              'wirings against the fit half (half a)'),
        sites=site_records(d), forms=form_records(d),
        free_glomeruli=free_glomeruli(), free_glomeruli_source=dict(lock='E184_lock.json',
                                                                   sha256=M.e184_lock().get('sha256')),
        bars=standing_bars(),
        fit_rules=dict(source="E190's", step_sizes=list(M.STEP_SIZES), candidates=['ridge', 'free'],
                       free_ratio=M.FREE_RATIO, max_steps=M.MAX_STEPS, min_step_fall=M.MIN_STEP_FALL,
                       perm_max_steps=M.PERM_MAX_STEPS, perm_sets=[list(s) for s in E184.PERM_SETS],
                       folds=E184.fold_odors(M._megamat_odors()), fold_seed=E184.FOLD_SEED,
                       deals=dict(n=M.N_LABEL_DRAWS, first_seed=M.LABEL_FIRST_SEED, band=M.DRAW_BAND)),
        planned=dict(fits=[f.__dict__ for f in planned_fits(d)], identities=list(identities_wanted(d)),
                     n_map_reads=len(planned_maps(d))),
        reads=dict(maps=[{k: r[k] for k in keep} for r in planned_maps(d)]),
        choices=list(CHOICES), time=_now(), host=_host(),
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


def locked_sites(lock: Mapping) -> Dict[str, dict]:
    """The sites' records that the lock holds, those that its amendments brought in included."""
    out = dict(lock['sites'])
    for a in M.amendments_of(lock):
        out.update(a.get('sites') or {})
    return out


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
    n = len(M.amendments_of(old)) + 1
    am = dict(id=f'd{n}', design_changes=dict(changes), why=str(why))
    new = site_records(design_of(dict(old, amendment_x=am)))
    am['sites'] = {s: r for s, r in new.items() if s not in locked_sites(old)}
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
    bytes or the same lock with amendments appended (E190's rule), its sites as the registry has them now; 'design' is the
    design in force (`design_of`). PermissionError otherwise."""
    from kcq import stage_readings as R
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    mine = LOCK_COPY.read_text()
    lock = json.loads(mine)
    if lock.get('status') != 'final':
        raise PermissionError(f'{LOCK_COPY.name} is a draft: no read runs')
    changed = [s for s, r in locked_sites(lock).items() if s not in SITES or _js(SITES[s].record()) != r]
    if changed or lock['bars']['megamat'] != BAR:
        raise PermissionError(f"the code's sites or bar are not the lock's: {changed or BAR}")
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
    'E163_claw_forms', 'E204_dendrite_fall_levels')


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
    """One of step 0's reads, '<site>@<wiring>' with every parameter of the site where it changes nothing, taken through
    the site's path, or 'own@<wiring>', the fitted model's own table of PN rates through the option: against the fitted
    model's saved megamat run (E171's start); a map's setting at the curve's linear setting. Exact with 0 differing counts
    and responses with APL on and off and both of the hold's factors exactly 1."""
    kind, _, wiring = which.partition('@')
    co = {} if kind == 'own' else {kind: {str(p): 0.0 for p in SITES[kind].params()}}
    form = Form('', 'LIN-cb') if kind in SITES and SITES[kind].enters == 'map' else form_of(FITTED)
    rr = hold_and_run(form, wiring, PANEL, co, f'E208 identity {which}', own_table=kind == 'own')
    rec = dict(against=str(rr['start_run'].tag), differ=Q.counts_differ(rr['out'], rr['start_run']),
               thr_factor=float(rr['hold']['thr_factor']), apl_factor=float(rr['hold']['apl_factor']),
               hold_n_sims=int(rr['hold']['n_sims']), params_equal_start=_js(rr['params']) == _js(rr['start_params']),
               pn=rr['pn'], seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()) and rec['thr_factor'] == 1.0
                        and rec['apl_factor'] == 1.0)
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
    units are E187's)."""
    form, panel = form_of(str(row['form'])), str(row['panel'])
    out = dict(M.identities_of_record(dict(context=FITTED, panel=PANEL)))
    if panel != PANEL:
        out['E192 a1'] = Q.identity_state(Q.require_lock(check_git=False), Q.A1_IDENTITIES)
    if form.units == 'G':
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
    bracket = list(N.GAIN_APL_BRACKET) if form_of(meta['form']).map == N.GAIN else \
        list(E161.HOLD_FORMS[E161.HOLD_FORM]['apl_bracket'])
    info = _js(dict({k: v for k, v in meta.items() if k != 'form'}, model='C2', reading='read', experiment=EXPERIMENT,
                    tag=tag, apl_form=meta['form'], start=FITTED, profiles=str(row['profiles']), params=p,
                    params_off=poff, start_params=rr['start_params'], start_run=rr['start_run'].tag,
                    hold_form=E161.HOLD_FORM, apl_bracket=bracket, form=rr['form'], coords=rr['coords'],
                    factor_record=rr['factor_record'], pn=pn or None, apl_off=rr.get('apl_off'),
                    base_change=rr.get('change'), breadth=None if br is None else br.__dict__,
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


def run_read(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """One listed read without claiming or saving (`hold_and_run` with its profiles' parameters, on the changed base that
    the lock's design gives its form, without the odors of its fold where that base says so)."""
    form, co = form_of(str(row['form'])), row_coords(row)
    fold = None if row.get('fold') in (None, '') else int(row['fold'])
    ch = change_of(lock['design'], form.name, fold, lock['fit_rules']['folds']) if form.base else NO_CHANGE
    same = None
    if form.units and (ch.kws or any(SITES[s].enters in UPSTREAM for s in {**co, **ch.coords})):
        same = load_run(read_tag(Form(base=form.base).name, str(row['label']), str(row['panel']), str(row['wiring'])))
    rr = hold_and_run(form, str(row['wiring']), str(row['panel']), co, f"E208 {row['tag']}", same_gains=same, change=ch)
    return dict(rr, change=None if ch is NO_CHANGE else _js({k: v for k, v in ch.__dict__.items() if k != 'breadth'}))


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
    """RuntimeError unless every listed read of the design's ungated map steps is the lock's (tag and profiles)."""
    fixed = {r['tag']: r['profiles'] for r in lock['reads']['maps']}
    steps = {str(s['id']) for s in lock['design']['steps'] if s['kind'] == 'maps' and 'when' not in s}
    steps &= {r['step'] for r in lock['reads']['maps']}
    for r in rl[rl['step'].isin(steps)].to_dict('records') if len(rl) else []:
        if json.loads(r['profiles']) != json.loads(fixed.get(r['tag'], 'null')):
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


def _read_kind(runs: Mapping[str, object], kind: str, stages=None, perms: bool = False):
    if kind == 'fit':
        return M._e184().read_entries(runs, 'fit', perms=perms, stages=stages)
    return M.read_entries_all(runs, 'fit', stages=stages)


def frame(kind: str):
    """The fitted model's entries on the fit's wirings against half a (E184's `Entries`; `kind` 'fit' on strength with the
    means of E136's 20 permuted references, 'views' on every view), cached in entries/frame_<kind>.parquet."""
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
    return E184.entry_weights(E, E184.s_mean(E, list(FIT_WIRINGS)), mean)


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
    """Every done read's tag and whether its hold met both rates (neither factor at its bracket's bound)."""
    def flag(x):
        return str(x).lower() in ('true', '1', '1.0')
    return {str(r['tag']): not (flag(r.get('at_bound_thr')) or flag(r.get('at_bound_apl')))
            for r in reads_table().to_dict('records')}


def point_values(form: str, label: str, held: Mapping[str, bool], views: bool = True) -> Optional[dict]:
    """A point's mean views on the fit's wirings against half a ('v'; over every view 'v_all') and whether its holds were
    met; None while one of its reads is not done (RuntimeError for a done read that does not load: NFS)."""
    out = {}
    tags = [read_tag(form, label, PANEL, w) for w in FIT_WIRINGS]
    if label != BASE_LABEL and not all(t in held for t in tags):
        return None
    for kind, key in (('fit', 'v'), ('views', 'v_all'))[:2 if views else 1]:
        vals = [entry_values(form, label, w, kind) for w in FIT_WIRINGS]
        if any(v is None for v in vals):
            if label == BASE_LABEL:
                return None
            raise RuntimeError(f'{form} {label}: a read is done but does not load (NFS: try again later)')
        out[key] = mean_views(vals)
    return dict(out, held=all(held.get(t, True) for t in tags))


def point_residuals(CM, v: np.ndarray, target: str) -> np.ndarray:
    """A point's residuals against a fit's flies (targets x entries), weighted as the fitted model's (E190's form)."""
    E184, E = M._e184(), frame('fit')
    if target == 'true':
        return np.atleast_2d(E184.residuals(E, v, weights=frame_weights('fit')))
    return np.array([E184.residuals(E, v, mean=E.perm_means[i], weights=frame_weights('fit', E.perm_means[i]))
                     for i in E184.PERM_SETS[M.PERM_TARGETS.index(target)]])


def all_residuals(v_all: np.ndarray) -> np.ndarray:
    return M._e184().residuals(frame('views'), v_all, weights=frame_weights('views'))


def wall_errors(v_all: np.ndarray) -> Dict[str, float]:
    """Each megamat stage's error over every view of the fit's wirings' mean views."""
    E184 = M._e184()
    return E184.errors_of(frame('views'), E184.residuals(frame('views'), v_all))


def wall_reference(form: str, lock: Mapping, held: Mapping[str, bool]) -> dict:
    """The wall of a form's fits (E190's): its base's error over every view by stage plus that stage's own spread."""
    base = wall_errors(point_values(form, BASE_LABEL, held)['v_all'])
    sp = lock['bars']['stages_all_views']
    return dict(base={s: base[f'{s}_error'] for s in sp}, spreads=dict(sp),
                ceiling={s: base[f'{s}_error'] + float(v) for s, v in sp.items()})


# ---------------------------------------------------------------------------
# step 1, the maps

def map_column(values: Sequence[np.ndarray], coords: Sequence[float], base: np.ndarray) -> np.ndarray:
    """A parameter's change of the entries per unit coordinate on one wiring (pure): between its two map reads, or from
    the base to its one."""
    if len(values) == 1:
        return (values[0] - base) / float(coords[0])
    return (values[0] - values[1]) / (float(coords[0]) - float(coords[1]))


def map_labels(site: str, param: str) -> List[str]:
    return [map_label(site, param, d) for d in SITES[site].doses]


def maps_ready(sites: Sequence[str], form: str, held: Mapping[str, bool]) -> bool:
    """Whether every map read of the sites in a form is done, and the form's base on the fit's wirings on hand."""
    return (all(read_tag(form, lb, PANEL, w) in held for s in sites for g in SITES[s].params()
                for lb in map_labels(s, g) for w in FIT_WIRINGS) and not base_missing(form, FIT_WIRINGS))


def site_columns(site: str, form: str, held: Mapping[str, bool]) -> Tuple[Dict[str, np.ndarray], Dict[str, str]]:
    """A site's map in a form (entries x parameters, by kind, weighted as the fitted model's mean views), per unit of a
    fit's variable (`Site.scale`): each parameter's column the mean of the two wirings' (`map_column`), 0 for one with a
    read whose hold ended at a bound (it stays where it changes nothing)."""
    S = SITES[site]
    params, dc = list(S.params()), [S.coord(d) for d in S.doses]
    out, excluded = {}, {}
    for kind in KINDS:
        w0 = frame_weights(kind)
        base = {w: entry_values(form, BASE_LABEL, w, kind) for w in FIT_WIRINGS}
        A = np.zeros((len(w0), len(params)))
        for j, g in enumerate(params):
            labs = map_labels(site, g)
            if not all(held[read_tag(form, lb, PANEL, w)] for lb in labs for w in FIT_WIRINGS):
                excluded[f'{site}:{g}'] = 'a map read whose hold ended at a bound'
                continue
            cols = []
            for w in FIT_WIRINGS:
                v = [entry_values(form, lb, w, kind) for lb in labs]
                if any(x is None for x in v):
                    raise RuntimeError(f'{site} {g} {w}: a map read is done but does not load (NFS: try again later)')
                cols.append(map_column(v, dc, base[w]))
            A[:, j] = w0 * np.nan_to_num(mean_views(cols)) * S.scale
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


def cell_map(cell: str, sites: Sequence[str], form: str, held: Mapping[str, bool]):
    """A cell's CellMap in a form from its saved map reads."""
    bl = {s: site_columns(s, form, held) for s in sites}
    return assemble_cell(cell, sites, form, {s: b[0] for s, b in bl.items()}, point_values(form, BASE_LABEL, held),
                         {k: v for b in bl.values() for k, v in b[1].items()})


def sites_of(names: Sequence[str]) -> List[str]:
    """The sites of a fit's variables ('<site>:<parameter>'), in order."""
    return list(dict.fromkeys(n.partition(':')[0] for n in names))


def split_coords(names: Sequence[str], u: Sequence[float]) -> Dict[str, Dict[str, float]]:
    """A point's coordinates by site and parameter (the nonzero ones; a site with none left out)."""
    out: Dict[str, Dict[str, float]] = {}
    for n, v in zip(names, np.asarray(u, dtype=float)):
        if v != 0.0:
            s, _, g = n.partition(':')
            out.setdefault(s, {})[g] = float(v) * SITES[s].scale
    return out


def inside_box(CM, u: Sequence[float]) -> np.ndarray:
    """A point inside the box (E190's `clip_box`) and each site's own bounds."""
    u = np.asarray(M.clip_box(CM, np.asarray(u, dtype=float)), dtype=float)
    b = np.array([np.array(SITES[n.partition(':')[0]].bounds) / SITES[n.partition(':')[0]].scale for n in CM.names])
    return np.clip(u, b[:, 0], b[:, 1])


def at_ends(names: Sequence[str], u: Sequence[float]) -> np.ndarray:
    """Which of a point's variables are at an end of their range."""
    u = np.asarray(u, dtype=float)
    b = np.array([np.array(SITES[n.partition(':')[0]].bounds) / SITES[n.partition(':')[0]].scale for n in names])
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
    """The multiplier at one of APL's sites (E183's `dose_scale` over its units on the hemibrain's wiring)."""
    E183 = M._e183()
    bw, W = E183.base_weights(FITTED, 'real')
    return E183.dose_scale(site, scores, W, bw[E183.SITES[site][0]], M.FREE_RATIO)[0]


def free_step(names: Sequence[str], step: np.ndarray) -> Tuple[np.ndarray, dict]:
    """The free step scaled site by site to E190's dose (`Site.multiplier`; a site without one takes it as solved); a site
    whose part cannot be dosed is left at 0."""
    step = np.asarray(step, dtype=float)
    out, rec = np.zeros_like(step), {}
    of = np.array([n.partition(':')[0] for n in names])
    for site, co in split_coords(names, step).items():
        try:
            a = 1.0 if SITES[site].multiplier is None else float(SITES[site].multiplier(co))
        except ValueError as e:
            rec[site] = dict(multiplier=0.0, why=str(e))
            continue
        out[of == site] = a * step[of == site]
        rec[site] = dict(multiplier=a)
    return out, rec


def solve_candidates(CM, x_cur: np.ndarray, R_cur: np.ndarray, A: np.ndarray, kind: str,
                     drop_odors: Sequence[str] = ()) -> Dict[str, dict]:
    """A step's candidates (E190's `solve_candidates` for any sites): 'ridge', its strength chosen by leaving one odor
    out, and 'free', the bounded least squares scaled to the dose; a fit to flies with permuted labels the free one
    alone."""
    E184 = M._e184()
    rows = M._rows(CM, drop_odors)
    odors = [o for o in E184.panel_odors_of(CM.odors) if o not in set(drop_odors)]
    R0p = np.atleast_2d(R_cur) - (A @ x_cur)[None, :]
    rbar = R0p.mean(axis=0)
    out = {}
    if kind != 'perm':
        lam, tab = E184.choose_lambda(A, R0p, CM.odors, rows=rows, odors=odors)
        x = E184.ridge(A[rows], rbar[rows], lam)
        out['ridge'] = dict(x=x, step=x - x_cur, lam=lam, lam_rel=float(tab.loc[tab['lam'] == lam, 'rel'].iloc[0]))
    xf = E184.ridge(A[rows], rbar[rows], 0.0)
    st, rec = free_step(CM.names, xf - x_cur)
    out['free'] = dict(x=xf, step=st, scale=rec)
    return out


def dealt(names: Sequence[str]) -> bool:
    """Whether any of a fit's parameters is one a glomerulus, so that its deals to other glomeruli exist."""
    return any(SITES[s].by_glomerulus for s in sites_of(names))


def deals(names: Sequence[str], u: Sequence[float], first_seed: int = M.LABEL_FIRST_SEED, n: int = M.N_LABEL_DRAWS,
          band: float = M.DRAW_BAND, max_seeds: int = 10_000) -> List[dict]:
    """The deals of a point's gains to other glomeruli (E190's `label_draws` for any sites; pure): one permutation of the
    glomeruli at every site with one parameter a glomerulus, the other sites' parameters kept; kept when the dealt gains'
    Pearson correlation with the point's lies within +-`band`, seeds in order."""
    E188 = M._e188()
    u = np.asarray(u, dtype=float)
    of = np.array([x.partition(':')[0] for x in names])
    where = [np.flatnonzero(of == s) for s in sites_of(names) if SITES[s].by_glomerulus]
    if not where or len({len(i) for i in where}) != 1:
        raise ValueError(f'{sites_of(names)}: no one permutation of the glomeruli deals these')
    moved = np.concatenate(where)
    out, seed = [], int(first_seed)
    while len(out) < n:
        if seed - first_seed >= max_seeds:
            raise RuntimeError(f'{max_seeds} seeds kept only {len(out)} deals')
        perm, y = E188.permutation_of(len(where[0]), seed), u.copy()
        for i in where:
            y[i] = u[i[perm]]
        r = float(np.corrcoef(u[moved], y[moved])[0, 1]) if u[moved].std() > 0 else float('nan')
        if E188.kept_draw(r, band):
            out.append(dict(seed=seed, r=r, x=y))
        seed += 1
    return out


# ---------------------------------------------------------------------------
# step 2, the fits (E190's repeated steps)

FITS_FILE, GATES_FILE = 'fits.json', 'gates.json'
ROLES: Tuple[str, ...] = ('record', 'guarded', 'ridge')     # a fit's points; the first two are tested and classed


def fit_id(cell: str, form: str = FITTED, target: str = 'true') -> str:
    """'KP', 'KP-pA' (to flies with permuted labels), 'A1L0-KP' (in a form)."""
    return ('' if form == FITTED else f'{form}-') + cell + ('' if target == 'true' else f'-{target}')


def load_fits() -> dict:
    fresh(out_dir())
    return _read_json(out_dir() / FITS_FILE) or dict(fits={}, order=[])


def load_gates() -> dict:
    fresh(out_dir())
    return _read_json(out_dir() / GATES_FILE) or {}


def point_rows(fit: Mapping, label: str, u: Sequence[float], what: str, step: str, wirings: Sequence[str],
               half: str = 'fit', panel: str = PANEL, form: Optional[str] = None, **kw) -> List[dict]:
    """A point's profile files (one a site, '<label>-<site>') and its reads on `wirings`."""
    prof = {s: write_profile(f'{label}-{s}', co) for s, co in split_coords(fit['names'], u).items()}
    return [_row(what, step, form or fit['context'], label, w, prof, sites=fit['sites'], panel=panel, half=half,
                 cell=fit['cell'], fit=fit['fit'], **kw) for w in wirings]


def list_step(fit: dict, CM, A: np.ndarray, R_cur: np.ndarray) -> List[dict]:
    """Solves the fit's next step at its current point and returns its reads: three sizes of each candidate on the fit's
    wirings (E190's `list_step`); the step's record goes into `fit`."""
    k = int(fit['k']) + 1
    x_cur = np.asarray(fit['x'], dtype=float)
    cands = solve_candidates(CM, x_cur, R_cur, A, fit['kind'])
    step = dict(k=k, x_from=x_cur.tolist(), listed=_now(), labels={},
                candidates={c: {a: (v.tolist() if isinstance(v, np.ndarray) else _js(v)) for a, v in d.items()}
                            for c, d in cands.items()})
    perm, rows = fit['kind'] == 'perm', []
    for c, by in M.candidate_points(CM, x_cur, cands).items():
        step['labels'][c] = {}
        for m, x in by.items():
            lab, x = point_label(fit['fit'], k, c, m), inside_box(CM, x)
            step['labels'][c][M.mult_label(m)] = dict(label=lab, size=m, x=x.tolist())
            rows += point_rows(fit, lab, x, 'perm' if perm else 'fit', fit['test_step'] if perm else fit['step'],
                               FIT_WIRINGS, stepno=k, candidate=c, size=m)
    fit['steps'].append(step)
    fit.update(k=k, status='stepping')
    return rows


def label_x(fit: Mapping, label: str) -> np.ndarray:
    """The variables of a fit's point."""
    for st in fit.get('steps') or []:
        for p in M.step_labels(st):
            if p['label'] == label:
                return np.asarray(p['x'], dtype=float)
    g = fit.get('guarded') or {}
    if label in (g.get('points') or {}):
        return np.asarray(g['points'][label], dtype=float)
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


def fall_of(fit: Optional[Mapping]) -> Optional[float]:
    """A fit's fall where fitted: its base's loss less its lowest simulated one, 0 where no point lowered it (pure; None
    while it steps or does not exist)."""
    if not fit or fit.get('status') != 'ended':
        return None
    rec = M.fit_points(fit).get('record')
    return float(fit['loss0']) - float(rec['loss']) if rec else 0.0


def settled(fit: Optional[Mapping]) -> bool:
    """Whether a fit has ended and its guarded step, where one was listed, is decided."""
    return bool(fit) and fit.get('status') == 'ended' and \
        (fit['kind'] == 'perm' or (fit.get('guarded') or {}).get('status') in ('none', 'decided'))


def advance_fit(fit: dict, CM, wall: Optional[Mapping], held: Mapping[str, bool], log=print) -> List[dict]:
    """One fit's advance (E190's): decides its current step once its reads are in, then lists its next step, or once it
    has ended the guarded step (where it falls by more than the bar and no simulated point is inside the wall). Returns
    the reads to list."""
    true = fit['kind'] != 'perm'
    cache: Dict[str, Optional[dict]] = {}

    def values_of(label):
        if label not in cache:
            cache[label] = point_values(fit['context'], label, held, views=true)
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
        log(f"E208 advance {fit['fit']} step {st['k']}: losses { {k: round(v, 4) for k, v in st['losses'].items()} }; "
            f'{why}')
    if fit['status'] in ('new', 'ready'):
        A, _ = fit_maps(fit, CM, values_of)
        R = np.asarray(fit['R'], dtype=float) if 'R' in fit else M.target_r0(CM, fit['target'])
        return list_step(fit, CM, A, R)
    if fit['status'] == 'ended' and true:
        g = fit.get('guarded')
        if g is None:
            return guarded_rows(fit, CM, wall, values_of)
        if g['status'] == 'listed':
            vals = {lab: values_of(lab) for lab in g['points']}
            if any(v is None for v in vals.values()):
                return []
            g.update(losses={lab: M.loss_of(point_residuals(CM, v['v'], 'true')) for lab, v in vals.items()},
                     inside={lab: bool(M.inside_wall(wall_errors(v['v_all']), wall)) for lab, v in vals.items()},
                     held={lab: bool(v['held']) for lab, v in vals.items()}, status='decided')
    return []


def guarded_rows(fit: dict, CM, wall: Mapping, values_of) -> List[dict]:
    """The guarded step's reads after a true fit ends (E190's `guarded_rows` at this experiment's bar)."""
    if not fall_of(fit) > BAR or 'guarded' in M.fit_points(fit):
        fit['guarded'] = dict(status='none', why='does not fall where fitted beyond the bar' if not fall_of(fit) > BAR
                              else 'a simulated point is inside the wall')
        return []
    A, A_all = fit_maps(fit, CM, values_of)
    sol = M.guarded_solution(CM, A, A_all, np.asarray(fit['R'], dtype=float), np.asarray(fit['R_all'], dtype=float),
                             np.asarray(fit['x'], dtype=float), wall['ceiling'])
    pts, rows = {}, []
    for m in M.STEP_SIZES:
        lab = _name(f"E208g-{fit['fit']}-x{M.mult_label(m)}")
        x = inside_box(CM, float(m) * sol['x'])
        pts[lab] = x.tolist()
        rows += point_rows(fit, lab, x, 'guarded', fit['step'], FIT_WIRINGS, candidate='guarded', size=m)
    fit['guarded'] = dict(status='listed', points=pts, met_pred=sol['met'], predicted=sol['predicted'],
                          loss_pred=sol['loss_pred'], listed=_now())
    return rows


# ---------------------------------------------------------------------------
# step 3, the tests of a fit

def fold_rows(fit: Mapping, CM, folds: Sequence[Sequence[str]], own_base: bool = False) -> List[dict]:
    """The four odor folds (E190's `fold_rows`): the ridge's first step solved on the map without each fold's odors'
    entries, at the size accepted at the fit's first step, on the fit's wirings. With `own_base` (the form's base takes
    its breadth without the fold's odors) each fold's base read too."""
    s1 = fit['steps'][0]
    size = next((v['size'] for v in M.step_labels(s1) if v['label'] == s1.get('accepted')), 1.0)
    rows = []
    for i, fo in enumerate(folds):
        c = solve_candidates(CM, np.zeros(CM.k), M.target_r0(CM, 'true'), CM.A, 'true', fo)['ridge']
        x = inside_box(CM, float(size) * np.asarray(c['step'], dtype=float))
        rows += point_rows(fit, fold_label(fit['fit'], i), x, 'fold', fit['test_step'], FIT_WIRINGS, candidate='ridge',
                           size=size, fold=i)
        if own_base:
            rows += [_row('base', fit['test_step'], base_form(fit['context']), fold_base_label(i), w, {}, fold=i)
                     for w in FIT_WIRINGS]
    return rows


def fold_label(fid: str, i: int) -> str:
    return _name(f'E208o-{fid}-{int(i)}')


def fold_base_label(i: int) -> str:
    return f'{BASE_LABEL}-o{int(i)}'


def deal_label(label: str, j: int) -> str:
    return _name(f"E208d-{label.partition('-')[2]}-{int(j)}")


def fold_keep(CM, folds: Sequence[Sequence[str]], fold_r: Mapping[int, np.ndarray], step1_r: np.ndarray,
              base_r: Optional[Mapping[int, np.ndarray]] = None) -> dict:
    """'Keeps half of the fall on odors left out' (E190's `fold_keep`; pure on the residuals): the folds' pooled fall on
    their own odors' entries over the first step's simulated fall on the same entries. `base_r`: each fold's own base,
    from which its fall is taken (None: the fit's base)."""
    pooled, base, hit = np.zeros(len(CM.r0)), np.array(CM.r0, dtype=float), np.zeros(len(CM.r0), dtype=bool)
    for i, fo in enumerate(folds):
        own = ~M._rows(CM, fo)
        pooled[own] = np.asarray(fold_r[i])[own]
        if base_r is not None:
            base[own] = np.asarray(base_r[i])[own]
        hit |= own
    l0, lb, lf, l1 = (float(np.sqrt(np.sum(np.asarray(r)[hit] ** 2))) for r in (CM.r0, base, pooled, step1_r))
    keep = (lb - lf) / (l0 - l1) if l0 > l1 else float('nan')
    return dict(loss0=l0, loss_folds_base=lb, loss_folds=lf, loss_step1=l1, keep_share=keep,
                holds=bool(keep >= KEEP_SHARE) if np.isfinite(keep) else None)


def tested_points(fit: Mapping) -> Dict[str, str]:
    """A settled fit's points to read on the wirings it did not use: {label: role}, each label once."""
    pts, out = M.fit_points(fit), {}
    for role in ROLES:
        if role in pts:
            out.setdefault(pts[role]['label'], role)
    return out


def test_rows(fit: Mapping, CM, folds: Sequence[Sequence[str]], own_base: bool = False) -> List[dict]:
    """The tests of a fit that falls where fitted (its fits to flies with permuted labels are fits of their own): its
    points on T against half b and on the other two wirings; the folds; five deals each of the point of record and the
    guarded one, on T; its form's base on the wirings it did not use."""
    step, rows = fit['test_step'], []
    rows += base_rows(fit['context'], step, T_WIRINGS + OTHER_WIRINGS, half='held')
    for lab, role in tested_points(fit).items():
        x = label_x(fit, lab)
        rows += point_rows(fit, lab, x, 'onT', step, T_WIRINGS, half='held', point=role)
        rows += point_rows(fit, lab, x, 'onS', step, OTHER_WIRINGS, half='held', point=role)
        if role != 'ridge' and dealt(fit['names']):
            for j, d in enumerate(deals(fit['names'], x)):
                rows += point_rows(fit, deal_label(lab, j), d['x'], 'deal', step, T_WIRINGS, half='held', point=role,
                                   size=d['seed'])
    return rows + fold_rows(fit, CM, folds, own_base)


def gate_met(when: Mapping, fall: float) -> bool:
    """Whether a largest fall where fitted meets a gate: 'fall_over' (above it) or 'fall_at_least' (pure)."""
    return fall > float(when['fall_over']) if 'fall_over' in when else fall >= float(when['fall_at_least'])


def step_states(design: Mapping, falls: Mapping[str, Mapping[str, Optional[float]]]) -> Dict[str, str]:
    """Each step's state (pure): 'runs', 'waits' (a gate's step is not decided) or 'closed'. A step runs when its own
    gate ('when') is met and, for those the stop rule closes, the stop rule's too. `falls` per fits step gives each fit's
    fall where fitted, None while it steps; a step that is closed closes what is gated on it."""
    stop, out = design.get('stop'), {}
    for s in design['steps']:
        i = str(s['id'])
        conds = [s['when']] if 'when' in s else []
        if stop and i in {str(c) for c in stop['closes']}:
            conds.append(stop)
        st = set()
        for c in conds:
            r = str(c['step'])
            f = list((falls.get(r) or {}).values())
            st.add('closed' if out[r] == 'closed' else 'waits' if out[r] == 'waits' or not f or None in f else
                   'runs' if gate_met(c, max(f)) else 'closed')
        out[i] = 'closed' if 'closed' in st else 'waits' if 'waits' in st else 'runs'
    return out


def falls_by_step(design: Mapping, fits: Mapping) -> Dict[str, Dict[str, Optional[float]]]:
    """Per fits step each planned fit's fall where fitted, None while it steps or has not started."""
    out: Dict[str, dict] = {str(s['id']): {} for s in design['steps'] if s['kind'] == 'fits'}
    for f in planned_fits(design):
        out[f.step][f.fit] = fall_of(fits['fits'].get(f.fit))
    return out


# ---------------------------------------------------------------------------
# the stop rules and the gates (pure)

def cross_rows(fit: Mapping, label: str, forms: Sequence[str], step: str) -> List[dict]:
    """The cross's reads: a point's fixed parameters in every form on T, and each form's base where none is saved."""
    u, rows = label_x(fit, label), []
    for form in forms:
        rows += base_rows(form, step, T_WIRINGS, half='held')
        rows += point_rows(fit, label, u, 'cross', step, T_WIRINGS, half='held', form=form, point='record')
    return rows


# ---------------------------------------------------------------------------
# the advance (no simulation)

class _Pass:
    """One pass of the advance over the design's steps: what is done, the maps of the cells asked for, the rows to
    list."""

    def __init__(self, lock: Mapping, fits: dict, gates: dict, log):
        self.lock, self.design, self.fits, self.gates, self.log = lock, lock['design'], fits, gates, log
        self.specs = planned_fits(self.design)
        self.held = reads_held()
        self.maps: Dict[tuple, object] = {}
        self.rows: List[dict] = []

    def cm(self, fit: Mapping):
        key = (fit['cell'], fit['context'])
        if key not in self.maps:
            self.maps[key] = cell_map(fit['cell'], fit['sites'], fit['context'], self.held)
        return self.maps[key]

    def start(self, spec: FitSpec, target: str = 'true') -> None:
        """Starts a fit once its maps are in, records the maps' prediction, and lists its first step."""
        fid = fit_id(spec.cell, spec.form, target)
        if fid in self.fits['fits'] or not maps_ready(spec.sites, spec.form, self.held):
            return
        CM = self.cm(dict(cell=spec.cell, sites=spec.sites, context=spec.form))
        fit = M.new_fit(fid, spec.cell, 'true' if target == 'true' else 'perm', target, CM, (), spec.form)
        self.fits['fits'][fid] = dict(fit, sites=list(spec.sites), step=spec.step, test_step=spec.tests)
        self.fits['order'].append(fid)
        self.log(f"E208 advance: {fid} ({CM.k} parameters) starts at a loss of {fit['loss0']:.4f}")
        if target == 'true':
            pred = M.cell_prediction(fid, CM.linear_map())
            f = out_dir() / 'map_predictions.json'
            _write_json(f, dict(_read_json(f) or {}, **{fid: _js(dict(pred, excluded=CM.excluded, time=_now()))}))
            self.log(f"E208 advance: {fid}'s linear fall {pred['true']['fall_linear']:.4f}, on odors left out "
                     f"{pred['true']['fall_loo']:.4f}")
        self.advance(fid)

    def advance(self, fid: str) -> None:
        fit = self.fits['fits'][fid]
        if not settled(fit):
            wall = wall_reference(fit['context'], self.lock, self.held) if fit['kind'] != 'perm' else None
            self.rows += advance_fit(fit, self.cm(fit), wall, self.held, self.log)

    def tests(self, spec: FitSpec) -> None:
        """A settled fit's tests where it falls by more than the bar, listed once; its permuted fits' points on T."""
        fit = self.fits['fits'].get(spec.fit)
        if not settled(fit) or not fall_of(fit) > BAR:
            return
        if 'tests_listed' not in fit:
            fit['fold_bases'] = change_of(self.design, spec.form).fold_breadth
            self.rows += test_rows(fit, self.cm(fit), self.lock['fit_rules']['folds'], fit['fold_bases'])
            fit['tests_listed'] = _now()
        for t in M.PERM_TARGETS:
            self.start(spec, t)
            pf = self.fits['fits'][fit_id(spec.cell, spec.form, t)]
            rec = M.fit_points(pf).get('record') if settled(pf) else None
            if rec and 'onT_listed' not in pf:
                self.rows += point_rows(pf, rec['label'], label_x(pf, rec['label']), 'permT', pf['test_step'], T_WIRINGS,
                                        half='held', point='record')
                pf['onT_listed'] = _now()

    def run(self) -> List[dict]:
        planned = {fit_id(s.cell, s.form, t) for s in self.specs for t in ('true',) + M.PERM_TARGETS}
        for fid in list(self.fits['order']):
            if fid in planned:
                self.advance(fid)
        falls = falls_by_step(self.design, self.fits)
        states = step_states(self.design, falls)
        self.gates.update(states=states, falls=falls)
        off = set(self.design.get('sites_off') or ())
        for s in self.design['steps']:
            i = str(s['id'])
            if states[i] != 'runs':
                continue
            if s['kind'] == 'maps':
                self.rows += [r for x in s['sites'] if x not in off for r in map_rows(x, i, s.get('form', FITTED))]
            elif s['kind'] == 'fits':
                for spec in (x for x in self.specs if x.step == i):
                    if spec.fit not in self.fits['fits']:
                        self.rows += base_rows(spec.form, i, FIT_WIRINGS)
                        self.rows += [r for x in spec.sites for r in map_rows(x, i, spec.form)]
                    self.start(spec)
                    if states[spec.tests] == 'runs':
                        self.tests(spec)
            elif s['kind'] == 'cross':
                self.cross(s, falls)
            elif s['kind'] == 'panels':
                self.panels(s)
        return self.rows

    def cross(self, s: Mapping, falls: Mapping[str, Mapping[str, Optional[float]]]) -> None:
        """A cross step: the fixed parameters of the named step's best fit in every form of the step's list, listed once
        that step's fits have ended."""
        g, i = self.gates.setdefault('cross', {}), str(s['id'])
        f = falls[str(s['of'])]
        if i in g or not f or None in f.values():
            return
        fit = self.fits['fits'][max(f, key=lambda c: (f[c], c))]
        rec = M.fit_points(fit).get('record')
        if settled(fit) and rec:
            g[i] = dict(fit=fit['fit'], label=rec['label'], forms=list(s['forms']), listed=_now())
            self.rows += cross_rows(fit, rec['label'], s['forms'], i)

    def panels(self, s: Mapping) -> None:
        """A panels step: each point that passes every test on megamat on the step's panels, on the eight wirings, once
        its fit's tests are in."""
        g, i = self.gates.setdefault('panels', {}), str(s['id'])
        of = [str(x) for x in (s['of'] if isinstance(s['of'], list) else [s['of']])]
        for spec in (x for x in self.specs if x.step in of):
            fit = self.fits['fits'].get(spec.fit)
            if f'{i}:{spec.fit}' in g or not settled(fit) or not tests_in(self.fits, spec, self.held):
                continue
            rows = point_classes(self.lock, self.fits, [spec], self.held)
            pts = [r['label'] for r in rows if r['passes_megamat'] is True]
            g[f'{i}:{spec.fit}'] = dict(points=pts, panels=list(s['panels']), time=_now())
            for p in s['panels'] if pts else []:
                self.rows += base_rows(spec.form, i, ALL_WIRINGS, panel=p, own=False, half='all')
                self.rows += [r for lab in pts for r in point_rows(fit, lab, label_x(fit, lab), 'panel', i, ALL_WIRINGS,
                                                                   half='all', panel=p, point='candidate')]


def test_tags(fit: Mapping) -> List[str]:
    """The tags of a fit's own tests (its points on the wirings it did not use, their deals, the folds)."""
    form, out = fit['context'], []
    for lab, role in tested_points(fit).items():
        out += [read_tag(form, lab, PANEL, w) for w in T_WIRINGS + OTHER_WIRINGS]
        if role != 'ridge' and dealt(fit['names']):
            out += [read_tag(form, deal_label(lab, j), PANEL, w) for j in range(M.N_LABEL_DRAWS) for w in T_WIRINGS]
    if fit.get('fold_bases'):
        out += [read_tag(base_form(form), fold_base_label(i), PANEL, w) for i in range(M.N_FOLDS) for w in FIT_WIRINGS]
    return out + [read_tag(form, fold_label(fit['fit'], i), PANEL, w) for i in range(M.N_FOLDS) for w in FIT_WIRINGS]


def perm_tags(fit: Mapping) -> List[str]:
    """The tags of a permuted fit's point of record on T (none where no point lowered its loss)."""
    rec = M.fit_points(fit).get('record')
    return [read_tag(fit['context'], rec['label'], PANEL, w) for w in T_WIRINGS] if rec else []


def tests_in(fits: Mapping, spec: FitSpec, held: Mapping[str, bool]) -> bool:
    """Whether every read of a fit's tests, its permuted fits' and its base's included, is done."""
    fit = fits['fits'].get(spec.fit)
    if not settled(fit) or 'tests_listed' not in fit or not all(t in held for t in test_tags(fit)) or \
            base_missing(spec.form, ALL_WIRINGS):
        return False
    perms = [fits['fits'].get(fit_id(spec.cell, spec.form, t)) for t in M.PERM_TARGETS]
    return all(settled(p) and all(t in held for t in perm_tags(p)) for p in perms)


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
    identities): goes through the design's steps and lists whatever the reads that are in allow, by its gates and stop
    rule: the maps, the fits' steps, their tests, the cross, the panels. The reads are listed before fits.json and
    gates.json are written, so an advance refused by a budget leaves no trace."""
    lock = require_lock()
    require_clean()
    st = identity_state(lock)
    if st != 'exact':
        raise RuntimeError(f"step 0 is {st}: nothing is advanced{' (outcome (z))' if st == 'failed' else ''}")
    with advance_guard():
        n0 = len(read_list())
        fits, gates = load_fits(), load_gates()
        while True:
            rows = _Pass(lock, fits, gates, log).run()
            n = len(read_list())
            rl = append_reads(rows, lock['design'])
            stamp = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits())
            fits.update(stamp)
            gates.update(stamp)
            _write_json(out_dir() / FITS_FILE, _js(fits))
            _write_json(out_dir() / GATES_FILE, _js(gates))
            if len(rl) == n:
                break
        log(f"E208 advance: {len(rl) - n0} reads listed, {len(rl)} in all; steps {gates['states']}; "
            f"{ {f: fits['fits'][f]['status'] for f in fits['order']} }")
    return dict(listed=len(rl) - n0, total=len(rl), states=gates['states'])


# ---------------------------------------------------------------------------
# the classes (pure where they take their values)

def change_record(arm: Optional[Mapping[str, Mapping[str, float]]], base: Optional[Mapping[str, Mapping[str, float]]],
                  bar: float = BAR) -> dict:
    """The change of the megamat stage error, a point's less its base's on the same wirings (pure): its mean, standard
    error (SD over sqrt(n)), 'falls' (below minus the bar and minus twice the standard error) and 'near_tie' (the bar
    within twice the standard error of the change); None while a wiring is missing."""
    if not arm or not base or set(arm) != set(base):
        return dict(change=None, se=None, falls=None, near_tie=None)
    d = {w: float(arm[w]['stage']) - float(base[w]['stage']) for w in base}
    x = np.array(list(d.values()))
    m = float(x.mean())
    se = float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else 0.0
    return dict(change=m, se=se, falls=bool(m < -bar and -m > SE_TIMES * se), near_tie=bool(abs(m + bar) <= SE_TIMES * se),
                changes=d)


def difference_record(form: Mapping, one: Mapping, bar: float = BAR) -> dict:
    """Whether a form changes what the gains do (pure on two `change_record`s on the same wirings): the change in the form
    less the change under one linear APL, 'changes' past the bar and twice its standard error, 'lead' past twice the
    standard error alone."""
    if form.get('change') is None or one.get('change') is None:
        return dict(diff=None, diff_se=None, changes=None, lead=None)
    x = np.array([form['changes'][w] - one['changes'][w] for w in one['changes']])
    m = float(x.mean())
    se = float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else 0.0
    beyond = abs(m) > SE_TIMES * se
    return dict(diff=m, diff_se=se, changes=bool(beyond and abs(m) > bar), lead=bool(beyond and not abs(m) > bar))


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


MEGAMAT_TESTS: Tuple[str, ...] = ('holds_on_T', 'keeps_on_odors', 'beyond_deals', 'beyond_permuted', 'holds_all_views')
TEST_WORDS: Dict[str, str] = {
    'holds_on_T': 'falls on the wirings and flies it did not use', 'keeps_on_odors': 'keeps half on odors left out',
    'beyond_deals': 'beyond four of five deals', 'beyond_permuted': 'beyond the fits to flies with permuted labels',
    'holds_all_views': 'holds on all eight wirings over all three views', 'holds_on_panels': 'no held-out panel pays'}


def classes_of(p: Mapping) -> dict:
    """A tested point's classes (pure). `p`: 'fall_fitted'; 'T_b', 'T_a', 'all8' (`change_record`s); 'folds'
    (`fold_keep`); 'deals' and 'permuted' (the changes on T against half b of the five deals and the two permuted fits);
    'worse' (the stages worse than the fitted model's beyond their spreads on the eight wirings, None while unread);
    'panels' (`panel_verdict` or None). Each test True, False or None while a read is missing; `passes_megamat` over
    megamat's five, `holds` with the panels, `fails` those failed. 'dealt' False: no parameter is one a glomerulus, so
    there is no deal to beat, and the other tests decide."""
    tb, ta, a8 = p['T_b'], p['T_a'], p['all8']
    c = dict(falls_where_fitted=bool(p['fall_fitted'] > BAR))
    c['holds_on_T'] = None if tb['falls'] is None or ta['falls'] is None else bool(tb['falls'] and ta['falls'])
    c['keeps_on_odors'] = (p.get('folds') or {}).get('holds')

    def beaten(xs, n):
        if xs is None or len(xs) < n or any(x is None for x in xs) or tb['change'] is None:
            return None
        return int(sum(tb['change'] < float(x) - BAR for x in xs))
    nd, npm = beaten(p.get('deals'), M.N_LABEL_DRAWS), beaten(p.get('permuted'), len(M.PERM_TARGETS))
    c.update(n_deals_beaten=nd, beyond_deals=None if nd is None else nd >= DRAWS_BEATEN,
             beyond_permuted=None if npm is None else npm == len(M.PERM_TARGETS),
             holds_all_views=None if a8['falls'] is None or p.get('worse') is None else
             bool(a8['falls'] and not p['worse']),
             holds_on_panels=(p.get('panels') or {}).get('holds'))

    def both(keys):
        v = [c[k] for k in keys]
        return False if any(x is False for x in v) else True if all(x is True for x in v) else None
    c['passes_megamat'] = both(('falls_where_fitted',) + tuple(k for k in MEGAMAT_TESTS
                                                                if k != 'beyond_deals' or p.get('dealt', True)))
    c['holds'] = both(('passes_megamat', 'holds_on_panels'))
    c['fails'] = [k for k in MEGAMAT_TESTS + ('holds_on_panels',) if c[k] is False]
    return c


def outcome_of(identity: str, points: Sequence[Mapping], waiting: Sequence[str] = (),
               largest: Optional[float] = None, cross: Sequence[Mapping] = (), follows: Sequence[Mapping] = (),
               words: Mapping[str, str] = OUTCOMES) -> dict:
    """The outcome (pure), CHOICES 'outcome_order': (z) an identity failed; (a) a point passes every test; then, once
    nothing is waited for: (d) no fit falls where fitted beyond the bar; (b) none passes every test and one holds on the
    wirings and flies it did not use; (c) none holds there. No letter while reads or fits are out, or while the only thing
    unread of a point that fails nothing is a panel (`provisional` 'a'). (e) and (f) beside."""
    beside = dict(e=dict(words=words.get('e'), forms=[r['form'] for r in cross if r.get('changes')],
                         leads=[r['form'] for r in cross if r.get('lead')],
                         changes=(None if not cross or any(r.get('changes') is None for r in cross)
                                  else any(r['changes'] for r in cross))),
                  f=dict(words=words.get('f'), follows=[dict(r) for r in follows]))

    def out(letter, why, **kw):
        return dict(letter=letter, why=why, words=words.get(letter), beside=beside, **kw)
    if identity == 'failed':
        return out('z', 'an identity failed')
    if identity != 'exact':
        return out(None, 'step 0 is not finished')
    pts = [p for p in points if p.get('falls_where_fitted')]
    if any(p.get('holds') is True for p in pts):
        return out('a', ', '.join(p['label'] for p in pts if p.get('holds') is True))
    if waiting:
        return out(None, f'waits for {len(waiting)}: {"; ".join(list(waiting)[:4])}')
    if not pts:
        return out('d', f"the largest fall where fitted is {largest if largest is None else round(largest, 4)}, "
                        f'{BAR} asked')
    prov = [p['label'] for p in pts if p.get('passes_megamat') is True and p.get('holds') is None]
    if prov:
        return out(None, 'every test on megamat passed, and a held-out panel is not read', provisional='a', points=prov)
    on_t = [p for p in pts if p.get('holds_on_T') is True]
    if on_t:
        return out('b', '; '.join(f"{p['label']} fails: {', '.join(TEST_WORDS[k] for k in p['fails'])}" for p in on_t))
    if any(p.get('holds_on_T') is None for p in pts):
        return out(None, 'a point is not read on T')
    return out('c', 'no fit that falls where fitted falls on T against both halves')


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
    """(f)'s measured logs by glomerulus: at K the hemibrain's PN->KC synapses per claw (E163's `synapse_claw_weights`,
    the mean over a glomerulus's claws); at P E135's gains from all seven PN flies, those of glomeruli that do not follow
    their terminals left out."""
    from experiments import E75_glomerulus_apl_profile as E75
    from experiments import E83_cross_wiring_fit as E83
    syn = _e163().synapse_claw_weights()
    g = E75.claw_glomeruli(E83.wiring_parts('real')['W']).astype(str)
    k = syn.groupby(g.reindex(syn.index).to_numpy()).mean()
    fit = _read_json(H.results_dir('E135_antennal_lobe_dendrites') / 'step1_fits.json')['all_flies']['all']
    left = set(fit.get('not_following') or ())
    return {SITE_K: {str(a): float(np.log(v)) for a, v in k.items() if v > 0},
            SITE_P: {str(a): float(np.log(v)) for a, v in fit['R2']['gains'].items() if a not in left}}


# ---------------------------------------------------------------------------
# the score (no simulation)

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


def stages_worse(F, name: str, base: str, lock: Mapping, wirings: Sequence[str] = ALL_WIRINGS) -> Optional[List[str]]:
    """The stages whose error on the eight wirings against all the flies is above the base's beyond that stage's own
    spread, on strength ('<stage>') or over every view ('<stage>, all views'), by E136's `compare`; None while unread.
    It scores megamat alone (E191's `guard_record` would read the family's mixture runs for the same spreads, which are
    E139's saved ones here)."""
    out = []
    for views, key, word in (('measure', 'stages', ''), (None, 'stages_all_views', ', all views')):
        sp = lock['bars'][key]
        vals = {}
        for n in (name, base):
            sc = F.score_megamat(n, tuple(sp), None, list(wirings), views=views)
            if sc is None:
                return None
            vals[n] = F.megamat_values(sc, tuple(sp), list(wirings))
        out += [s + word for s, v in sp.items()
                if F.compare({w: vals[name][w][s] for w in wirings}, {w: vals[base][w][s] for w in wirings}, float(v),
                             list(wirings)).get('worse_than_spread')]
    return out


def folds_of(lock: Mapping, fit: Mapping, spec: FitSpec, held: Mapping[str, bool]) -> Optional[dict]:
    """A fit's odor folds from its saved reads (`fold_keep`); None while one is missing or no first step was accepted."""
    folds, form = lock['fit_rules']['folds'], spec.form
    fv = {i: point_values(form, fold_label(fit['fit'], i), held, views=False) for i in range(len(folds))}
    s1 = fit['steps'][0].get('accepted') if fit['steps'] else None
    v1 = point_values(form, s1, held, views=False) if s1 else None
    bv = {i: point_values(base_form(form), fold_base_label(i), held, views=False) for i in fv} if fit.get('fold_bases') \
        else None
    if v1 is None or any(v is None for v in [*fv.values(), *(bv or {}).values()]):
        return None
    CM = cell_map(spec.cell, spec.sites, form, held)
    return fold_keep(CM, folds, {i: point_residuals(CM, v['v'], 'true')[0] for i, v in fv.items()},
                     point_residuals(CM, v1['v'], 'true')[0],
                     bv and {i: point_residuals(CM, v['v'], 'true')[0] for i, v in bv.items()})


def point_classes(lock: Mapping, fits: Mapping, specs: Sequence[FitSpec], held: Mapping[str, bool],
                  panels: bool = False, extra: Optional[dict] = None) -> List[dict]:
    """The classes of each tested point of the settled fits of `specs` that fall where fitted (`classes_of`): against its
    form's own base on megamat, with the change on T from the fitted model beside ('T_b_fitted'), and with `panels`
    against the fitted model on the held-out ones, each APL16 read's bands and APL effect into `extra['apl16']`, the
    mixtures' readings beside (E137's units) into `extra['mixtures']` and each point's levels by stage into
    `extra['stages']`."""
    from experiments import E139_normalization_ladder as E139
    E189 = M._e189()
    names, plan = [(FITTED, BASE_LABEL)], []
    for spec in specs:
        fit = fits['fits'][spec.fit]
        names.append((spec.form, BASE_LABEL))
        pf = [fits['fits'].get(fit_id(spec.cell, spec.form, t)) for t in M.PERM_TARGETS]
        perms = [M.fit_points(p).get('record') if p else None for p in pf]
        for lab, role in tested_points(fit).items():
            dl = [deal_label(lab, j) for j in range(M.N_LABEL_DRAWS)] if role != 'ridge' and dealt(fit['names']) else []
            plan.append((spec, fit, lab, role, dl, perms, all(settled(p) for p in pf)))
            names += [(spec.form, x) for x in [lab, *dl, *(p['label'] for p in perms if p)]]
    names = list(dict.fromkeys(names))
    keeps = {s.fit: folds_of(lock, fits['fits'][s.fit], s, held) for s in specs}     # outside `registered`
    out = []
    with registered(loaders_of(names)) as F:
        vals = {rd: E189.reading_scores(F, [name_of(*n) for n in names], rd)[0] for rd in ('T_b', 'T_a', 'all8')}
        for spec, fit, lab, role, dl, perms, perms_in in plan:
            form = spec.form
            nm, bn = name_of(form, lab), name_of(form, BASE_LABEL)

            def change(rd, label, base=bn):
                return change_record(vals[rd].get(name_of(form, label)), vals[rd].get(base))
            p = dict(fall_fitted=float(fit['loss0']) - float(next(v['loss'] for v in M.fit_points(fit).values()
                                                                  if v['label'] == lab)),
                     T_b=change('T_b', lab), T_a=change('T_a', lab), all8=change('all8', lab),
                     T_b_fitted=change('T_b', lab, BASE_NAME), folds=keeps[spec.fit],
                     deals=[change('T_b', d)['change'] for d in dl] if dl else None, dealt=dealt(fit['names']),
                     permuted=None if not perms_in else [0.0 if r is None else change('T_b', r['label'])['change']
                                                         for r in perms],
                     worse=stages_worse(F, nm, bn, lock) if role != 'ridge' else None)
            if panels and role != 'ridge':
                p.update(_panels_of(F, nm, extra if extra is not None else {}, E139))
            if extra is not None:
                for rd in vals:
                    for n in (nm, bn, BASE_NAME):
                        for w, v in (vals[rd].get(n) or {}).items():
                            extra.setdefault('stages', []).append(dict(name=n, reading=rd, wiring=w, **v))
            tb = [t for t in test_tags(fit) if t.startswith(f'{form}-{lab}_') and not held.get(t, True)]
            ends = at_ends(fit['names'], label_x(fit, lab))
            out.append(dict(label=lab, fit=fit['fit'], cell=spec.cell, form=form, role=role, **p, **classes_of(p),
                            holds_at_bound=tb, n_at_ends=int(ends.sum()), n_params=len(ends)))
    return out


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


def cross_records(label: str, forms: Sequence[str], held: Mapping[str, bool]) -> List[dict]:
    """A cross step's table: per form the fixed parameters' change from the form's own base on T against half b, whether
    it falls beyond the bar, the same under one linear APL, whether the form changes what the parameters do, and whether
    they fall beyond the bar in this form alone ('falls_only_here': what a refit inside it would start from)."""
    names = [(f, lb) for f in [FITTED, *forms] for lb in (BASE_LABEL, label)]
    with registered(loaders_of(names)) as F:
        vals = M._e189().reading_scores(F, [name_of(*n) for n in names], 'T_b')[0]

    def rec(form):
        return change_record(vals.get(name_of(form, label)), vals.get(name_of(form, BASE_LABEL)))
    one, rows = rec(FITTED), []
    for f in forms:
        r = rec(f)
        at = [w for w in T_WIRINGS if not held.get(read_tag(f, label, PANEL, w), True)]
        falls = False if at and r['falls'] is not None else r['falls']
        rows.append(dict(form=f, words=form_of(f).words, change=r['change'], se=r['se'], falls=falls, holds_at_bound=at,
                         change_one=one['change'], falls_one=one['falls'],
                         falls_only_here=None if falls is None or one['falls'] is None else bool(falls and not one['falls']),
                         **difference_record(r, one)))
    return rows


def waiting_on(design: Mapping, fits: Mapping, states: Mapping[str, str], rl: pd.DataFrame, done) -> List[str]:
    """What is still out (pure on its inputs): the open listed reads, the steps whose gate is undecided, the fits of the
    running steps that have not started, ended or been given their tests."""
    out = [r['tag'] for r in rl.to_dict('records') if r['tag'] not in done and row_open(r, design)[0]]
    out += [f'step {i}' for i, s in states.items() if s == 'waits']
    for f in planned_fits(design):
        fit = fits['fits'].get(f.fit)
        if states.get(f.step) == 'runs' and not settled(fit):
            out.append(f'the fit {f.fit}')
        elif states.get(f.tests) == 'runs' and settled(fit) and fall_of(fit) > BAR:
            if 'tests_listed' not in fit:
                out.append(f"{f.fit}'s tests")
            out += [f'the fit {p}' for p in (fit_id(f.cell, f.form, t) for t in M.PERM_TARGETS)
                    if not settled(fits['fits'].get(p))]
    return out


def part_score(log=print) -> dict:
    """The score (no simulation; run any time): every tested point's classes with its panels, the crosses, the gains
    against the measured quantities, the bands and the APL effect of every APL16 read ("Realism flag:" lines to post),
    and the outcome. Writes score.json, score_points.csv, score_stages.csv, score_cross.csv, score_params.csv,
    score_apl16.csv and score_mixtures.csv."""
    t0 = time.time()
    lock = require_lock(check_git=False)
    design = lock['design']
    ident = identity_state(lock)
    fits, gates, held = load_fits(), load_gates(), reads_held()
    falls = falls_by_step(design, fits)
    states = step_states(design, falls)
    specs = [s for s in planned_fits(design) if s.fit in fits['fits']]
    extra: Dict[str, list] = {}
    use = [s for s in specs if 'tests_listed' in fits['fits'][s.fit]]
    points = point_classes(lock, fits, use, held, panels=True, extra=extra) if use else []
    cross = [dict(step=i, fit=g['fit'], label=g['label'], **r) for i, g in (gates.get('cross') or {}).items()
             for r in cross_records(g['label'], g['forms'], held)]
    param_rows, follows = [], []
    meas = measured_quantities() if specs else {}
    for s in specs:
        fit = fits['fits'][s.fit]
        rec = M.fit_points(fit).get('record')
        if not rec:
            continue
        u = label_x(fit, rec['label'])
        ends = dict(zip(fit['names'], at_ends(fit['names'], u)))
        by = split_coords(fit['names'], u)
        for x in s.sites:
            co = {str(g): by.get(x, {}).get(str(g), 0.0) for g in SITES[x].params()}
            param_rows += [dict(fit=s.fit, label=rec['label'], site=x, param=g, value=SITES[x].value(c),
                                at_end=bool(ends[f'{x}:{g}']), measured_log=(meas.get(x) or {}).get(g))
                           for g, c in co.items()]
            if x in meas:
                follows.append(dict(fit=s.fit, site=x, **follow_record(co, meas[x])))
    rl = read_list()
    waiting = waiting_on(design, fits, states, rl, held)
    ended = [v for f in falls.values() for v in f.values() if v is not None]
    res = outcome_of(ident, [p for p in points if p['role'] != 'ridge'], waiting, max(ended, default=None), cross,
                     follows, design.get('outcomes') or OUTCOMES)
    for r in extra.get('apl16', []):
        if isinstance(r.get('realism_flag'), str) and r['realism_flag']:
            log(f"Realism flag: {r['name']} on the APL16 input, {r['wiring']}: {r['realism_flag']}")
    stages = pd.DataFrame(extra.get('stages', []))
    if len(stages):
        _write_csv(stages.drop_duplicates(subset=['name', 'reading', 'wiring']), 'score_stages.csv')
    for rows, name in ((points, 'score_points.csv'), (cross, 'score_cross.csv'), (param_rows, 'score_params.csv'),
                       (extra.get('apl16', []), 'score_apl16.csv'), (extra.get('mixtures', []), 'score_mixtures.csv')):
        if rows:
            _write_csv(pd.DataFrame(rows), name)
    rec = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], identity=ident, states=states,
               falls_where_fitted=falls, outcome=res, follows=follows, n_reads=len(held), n_listed=len(rl),
               n_waiting=len(waiting), sites_off=list(design.get('sites_off') or ()),
               notes=['every APL16 number involves paa, euc and -aPine, whose ORN input is at another concentration'],
               seconds=round(time.time() - t0, 1), **_commits())
    _write_json(out_dir() / 'score.json', _js(rec))
    log(f"E208 score: outcome {res['letter'] or 'none yet'} ({res['why']}); falls where fitted {falls}; "
        f"{rec['seconds']:.0f} s")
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
    ap.add_argument('--which', nargs='+', metavar='SITE@WIRING', help='identity: only these')
    ap.add_argument('--lane', help='read: <host> or <host>-<n>')
    ap.add_argument('--reverse', action='store_true', help='read: from the end of the list')
    ap.add_argument('--reclaim', action='store_true', help="read: take over a dead lane's claims")
    ap.add_argument('--what', nargs='+', choices=WHAT, help='read: only these kinds of read')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB)
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock(a.final)
        print(f"{LOCK_COPY}: {rec['status']}, {rec['planned']['n_map_reads']} map reads, fits "
              f"{[f['fit'] for f in rec['planned']['fits']]}, sites off {rec['design'].get('sites_off') or 'none'}")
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
