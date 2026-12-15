#!/usr/bin/env python3
"""E187, the per-glomerulus gains inside a local APL (experiment_priorities.md E187, planned by a Fable subagent,
claude-fable-5-2, spawned from atlas 2026-12-14 22:40; approved by Tom 2026-12-14 (night), relayed by hal 2026-12-15
03:04; moved in by atlas 2026-12-15 03:05). The screen's four leading arms (E183) read again with APL as the hemibrain's
529 arbor units, uncoupled (E162's U0), and as one unit per glomerulus (E185's own channel at beta 1). Reads at fixed
values named beforehand; no fit, no search, no input factor, no olfsysm change.

STUB: the interface only; the bodies are written next (they raise NotImplementedError until then).
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E187_glomerulus_gains_local_apl'
SCRIPT = 'experiments/E187_glomerulus_gains_local_apl.py'
LOCK_COPY = H.HERE / 'experiments' / 'E187_lock.json'
LOCK_NAME = 'lock.json'
CANONICAL_NAME = 'the per-glomerulus gains inside a local APL'
PANEL = 'megamat'
BASE = 'F'
IDENTITY_WIRING = 'P3'
HEMIBRAIN = 'real'

# the contexts: L0, the hemibrain's 529 arbor units uncoupled (E162's U0); G, one unit per glomerulus, its own channel
# at beta 1 (E185's ch-own-b100); 'one', the single APL (E183's path), for step 2's controls not on record
CONTEXTS: Tuple[str, ...] = ('L0', 'G')
ONE = 'one'
# the four arms, by the screen's names (E183's ARMS)
GAINS: Tuple[str, ...] = ('F-C-aplbouton-d1', 'F-E-aplbouton-x2', 'F-Cr-kcapl-d1', 'F-Cr-boutonapl-d1')


@dataclass(frozen=True)
class ArmSpec:
    """One arm of E187.

    Attributes:
        name: '<context>-<gain without its base>', e.g. 'L0-C-aplbouton-d1', 'G-Cr-kcapl-d1', 'one-Pr-kcapl-d1';
            '<context>-base' for a context's own base read (only where no saved run exists).
        context: 'L0', 'G' or 'one'.
        gain: the screen's arm whose profile parts it applies ('F-C-aplbouton-d1', ...), or E187's own one-APL
            control ('F-Pr-kcapl-d1', 'F-Pr-boutonapl-d1'); '' for a base.
        step: '1', '2' (controls, gated) or 'base'.
        role: 'test', 'control' or 'base'.
        control: the arm(s) in the same context its 'specific' is read against.
        description: in plain words.
    """
    name: str
    context: str
    gain: str
    step: str
    role: str = 'test'
    control: Tuple[str, ...] = ()
    description: str = ''


ARMS: Dict[str, ArmSpec] = {}
STEP1: Tuple[str, ...] = ()


def out_dir() -> Path:
    """<shared>/results/E187_glomerulus_gains_local_apl/ (created)."""
    raise NotImplementedError


def read_dirs() -> List[Path]:
    """The local run folder and the archive's (outputs/E187.../read/, data/model_outputs/E187.../read/)."""
    raise NotImplementedError


def read_tag(arm: str, wiring: str, panel: str = PANEL) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'L0-C-aplbouton-d1_megamat_real'."""
    raise NotImplementedError


def parse_tag(tag: str) -> Tuple[str, str, str]:
    """(arm, panel, wiring) of a read tag."""
    raise NotImplementedError


def context_wirings(context: str) -> Tuple[str, ...]:
    """A context's wirings: T and the hemibrain wiring for L0, T for G and the single APL."""
    raise NotImplementedError


def planned_reads(step: str = '1', arms: Optional[Sequence[str]] = None,
                  listing: Optional[Mapping] = None) -> List[Tuple[str, str]]:
    """(arm, wiring) of a step's reads in a forward lane's order: step 1's 36; step 2's as its listing names them;
    'base', the context bases with no saved run (none where all are saved)."""
    raise NotImplementedError


def arm_weights(arm: str, wiring: str, lock: Optional[Mapping] = None) -> Tuple[Dict[str, pd.Series], dict]:
    """An arm's four unscaled APL weights on a wiring: E183's `arm_weights` of its gain's parts on E183's
    `base_weights('F', wiring)` (the profiles checked against the lock); a base's are the family's (every score 0)."""
    raise NotImplementedError


def build_context(context: str, wiring: str, params: Mapping[str, float], weights: Mapping[str, pd.Series],
                  lock: Mapping):
    """The family's model in a context on megamat's input at `params` with `weights` as its four unscaled APL weights:
    L0 E162's `build_units` at coupling 0 then the weights set in place; G E183's `build_with` then E185's own-channel
    tables (`channel_tables`, `set_units`); 'one' E183's `build_with`. Returns (built, claw reader, build record)."""
    raise NotImplementedError


def hold_and_run(context: str, wiring: str, weights: Mapping[str, pd.Series], lock: Mapping, label: str) -> dict:
    """A context's model with `weights` from the family's saved megamat run, both response counts held at that run's
    own (E161's `hold_arm`), the APL-off check in a local context, both conditions run with every stage saved and the
    claws read with their own unit's inhibition."""
    raise NotImplementedError


def identity_on(context: str, wiring: str = IDENTITY_WIRING, write: bool = True) -> dict:
    """Part I: a context with every score 0 against its base's saved megamat read on P3 (E162's U0, E185's
    ch-own-b100): 0 differing spike counts and responses with APL on and off, the held parameters the saved read's."""
    raise NotImplementedError


def identity_state(context: str, lock: Optional[Mapping] = None) -> str:
    """'exact', 'failed' or 'missing': part I of a context under the committed lock (identity_P3.json, keyed by the
    lock's sha256)."""
    raise NotImplementedError


def part_read(lane: str, step: str = '1', arms: Optional[Sequence[str]] = None, reverse: bool = False,
              reclaim: bool = False, max_rss_gb: Optional[float] = None, log=print) -> int:
    """A lane of a step's reads, claimed per read, under the committed lock and exact part I."""
    raise NotImplementedError


def lock_contents() -> dict:
    """The definitions the lock fixes."""
    raise NotImplementedError


def write_lock() -> dict:
    """experiments/E187_lock.json and results/.../lock.json, byte-identical; commit it before any read."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock with its sha256 in 'sha256'; PermissionError otherwise."""
    raise NotImplementedError


def context_classes(arm_vals: Mapping[str, Mapping[str, float]], base_vals: Mapping[str, Mapping[str, float]],
                    one_vals: Mapping[str, Mapping[str, float]], fam_vals: Mapping[str, Mapping[str, float]],
                    arm_co: Mapping[str, Mapping[str, float]], base_co: Mapping[str, Mapping[str, float]],
                    one_co: Mapping[str, Mapping[str, float]], fam_co: Mapping[str, Mapping[str, float]]) -> dict:
    """'The local APL changes what the gain does' (pure): the arm's change in its context against its change under one
    APL (the screen's reads), per wiring of T, on megamat's stage error and the co-response's error."""
    raise NotImplementedError


def orders_of(arm_vals: Mapping[str, Mapping[str, float]], base_vals: Mapping[str, Mapping[str, float]],
              arm_co: Mapping[str, Mapping[str, float]], base_co: Mapping[str, Mapping[str, float]]) -> dict:
    """'The order's' in L0 (pure, E162's class): the hemibrain wiring's change outside the range of T's four by more
    than the bar."""
    raise NotImplementedError


def outcome_letter(identity_failed: bool, rows: Sequence[Mapping]) -> dict:
    """The entry's outcome, the first of (z), (a), (b), (c) that applies (pure)."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The classes of the entry on T against the held-out half; score_arms.csv, score.json, the gates' listings."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()
