#!/usr/bin/env python3
"""E172, whether the clones of the calyx carry the model's co-responders: the hemibrain's KC lineages read in the
wiring and among the model's co-responders, by the rules of the co-responders read like for like (E160)
(experiment_priorities.md, E172; proposed by atlas's Fable planner, claude-fable-5-2, 2026-12-09 14:10; approved by Tom
2026-12-09 about 13:57, in atlas's terminal: "go ahead with the lineage read"; moved and claimed by atlas 2026-12-09
14:09). Connectome tables and saved runs only: no simulation of a model's responses, no fit, no search, no gate
adopted, no setting chosen.

STUB (interface first): the parts' signatures and docstrings; the bodies follow.

Parts (CLI `--part`): identities and lock (part L), t, g, w, o, k, score (part S).
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from kcq import harness as H
from kcq import kc_lineages as KL

EXPERIMENT = 'E172_kc_lineages'
SCRIPT = 'experiments/E172_kc_lineages.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E172_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-09 13:56'


def lineage_table() -> pd.DataFrame:
    """Pratyush's lineage table (kcq.kc_lineages), with its sha256 in attrs."""
    raise NotImplementedError


def model_kcs() -> pd.DataFrame:
    """The family's hemibrain KCs (kc_id): the wiring's KC type, the table's lineage and fine type, E160's zones and
    frame coordinates."""
    raise NotImplementedError


def identities(log=print) -> dict:
    """Part L's three identities: the table's counts, part W's five classes of record against part_w_variance.csv, the
    zone read's hemibrain thirds and sectors against part_zone_variance.csv."""
    raise NotImplementedError


def make_lock(log=print) -> dict:
    """experiments/E172_lock.json and results/E172_kc_lineages/lock.json, the same bytes, with the content sha256."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock (PermissionError before it)."""
    raise NotImplementedError


def part_t(log=print) -> dict:
    """Part T, the table against the calyx (no model value of the somata)."""
    raise NotImplementedError


def part_g(log=print) -> dict:
    """Part G, the lineages in the wiring: Cramer's V between a claw's glomerulus and its KC's lineage on the eight
    wirings against 1,000 permutations of the lineages among KCs (all, within KC type, within KC type and sector)."""
    raise NotImplementedError


def part_w(log=print) -> dict:
    """Part W, lineage as a class of the model's co-responders (E160's part W and zone read with a lineage)."""
    raise NotImplementedError


def part_o(log=print) -> dict:
    """Part O, the bound: E160's zone rule with a lineage in the zone's place."""
    raise NotImplementedError


def part_k(log=print) -> dict:
    """Part K, the inhibition among KCs by lineage: the share of the hemibrain's counted matrix's weight that joins KCs
    of one lineage, against the share of pairs and permutations within KC type and within KC type and sector."""
    raise NotImplementedError


def score(log=print) -> dict:
    """Part S: the outcome letters from the parts' records, by the lock."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=['identities', 'lock', 't', 'g', 'w', 'o', 'k', 'score'])
    a = ap.parse_args(argv)
    fn = {'identities': identities, 'lock': make_lock, 't': part_t, 'g': part_g, 'w': part_w, 'o': part_o,
          'k': part_k, 'score': score}[a.part]
    fn()


if __name__ == '__main__':
    main()
