#!/usr/bin/env python3
"""E183, the per-glomerulus gains to and from APL screened at fixed profiles in the best family (experiment_priorities.md
E183; the shared directory's notes/new_directions_2026-12-14.md, its entry, its Addendum and its Second addendum; planned
by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 11:28; approved by Tom 2026-12-14 about 11:20 and
11:50). Profiles over glomeruli applied at fixed values at five sites of APL's weights, each read holding both response
rates at its base's own counts; no fit, no search, no olfsysm change.

STUB (interface first): the profile files' format and the functions' signatures are fixed here; the bodies follow.

Profile files (`load_profile`): results/E183_glomerulus_apl_screen/profiles/<NAME>.csv, one row per glomerulus, columns
'glomerulus' (the hemibrain's names, as the wirings' bouton index carries them) and 'score' (a float; a glomerulus not
listed scores 0). An optional 'site' column restricts a row to one site (SITES' keys, or 'any'/empty for every site),
so that one file can carry a profile per site (E184's one-glomerulus map files). NAME is ASCII ([A-Za-z0-9_-]). Names
read: B (the breadth rebuilt, raw scores, a cell-form profile on K0), C (megamat's co-responder glomeruli), Cv
(validation2's), P (C permuted, the control), R (the strength residual's), the sets E (E75.E15_EIGHT at 1), D_megamat
(the eight most driven without megamat's odors, at 1), X8a and X8b (eight random driven glomeruli matched to E in summed
claws, at 1); the runner writes E, D_megamat, X8a and X8b itself (`write_rule_profiles`), step 0 the others.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E183_glomerulus_apl_screen'
SCRIPT = 'experiments/E183_glomerulus_apl_screen.py'
LOCK_COPY = H.HERE / 'experiments' / 'E183_lock.json'
PANEL = 'megamat'

# site -> (the simulator's closure cell, E75's form, the unit whose factor's percentiles set a dose)
SITES: Dict[str, Tuple[str, str, str]] = {
    'aplkc': ('wAPLKC_unscaled', 'cell', 'kc'),          # APL->KC by the claws' glomeruli (E75's cell form)
    'aplclaw': ('wAPLKC_unscaled', 'claw', 'claw'),      # APL->claw, each claw by its own glomerulus
    'aplbouton': ('wAPLPN_unscaled', 'bouton', 'bouton'),  # APL->bouton by glomerulus
    'boutonapl': ('wPNAPL_unscaled', 'bouton', 'bouton'),  # bouton->APL by glomerulus
    'kcapl': ('wKCAPL_unscaled', 'cell', 'kc'),          # KC->APL by the claws' glomeruli (the cell form on KC->APL)
}
PROFILE_COLUMNS: Tuple[str, ...] = ('glomerulus', 'score')


def profiles_dir() -> Path:
    """results/E183_glomerulus_apl_screen/profiles/ (created)."""
    d = H.results_dir(EXPERIMENT) / 'profiles'
    d.mkdir(parents=True, exist_ok=True)
    return d


def load_profile(name: str, site: Optional[str] = None, root: Optional[Path] = None) -> pd.Series:
    """A profile's scores by glomerulus (profiles/<name>.csv; rows of other sites dropped where a 'site' column is
    given)."""
    p = (Path(root) if root is not None else profiles_dir()) / f'{name}.csv'
    df = pd.read_csv(p)
    missing = [c for c in PROFILE_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f'{p.name}: no column {missing}')
    if 'site' in df.columns and site is not None:
        s = df['site'].fillna('any').astype(str)
        df = df[s.isin([site, 'any', ''])]
    if df['glomerulus'].duplicated().any():
        raise ValueError(f'{p.name}: a glomerulus twice for site {site}')
    return pd.Series(df['score'].to_numpy(dtype=float), index=df['glomerulus'].astype(str), name=name)


def site_factor(site: str, scores: Mapping[str, float], W: pd.DataFrame, w: pd.Series) -> pd.Series:
    """The factor a profile puts on one site's unscaled weights `w` (indexed as the cell), divided by its mean."""
    raise NotImplementedError


def dose_scale(site: str, scores: Mapping[str, float], W: pd.DataFrame, w: pd.Series, ratio: float) -> float:
    """The multiplier on `scores` that makes the site's factor's 90th over 10th percentile `ratio` (over KCs, claws or
    boutons, SITES' unit)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError('E183: the runner is being written')


if __name__ == '__main__':
    main()
