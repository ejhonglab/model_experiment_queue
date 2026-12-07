#!/usr/bin/env python3
"""The APL16 distance-matrix figures that a page's `!button[...](results/apl_effect/matrices/<name>.png)` opens, for
the models of the stage-target experiments (Tom, 2026-12-07: the same buttons as the APL16 Summary's best-models table,
on every table of the other pages, starting with "Calyx organization effects").

A button's figure is kcq.apl_effect's `draw`: the KC data's row (the control flies, APL output blocked (TNT), their
difference) above the model's (APL on, APL off, their difference, with the APL-effect loss, its mean and ρ on the per-pair
APL effect against the KC data), each the cosine distance across KCs on the 16 APL16 odors, the model's on spike counts as
the APL16 Summary's buttons read them. A name is one of:
- `data`: the KC data alone;
- `<results folder>__<tag>`: a variant of an earlier experiment, from its results/<folder>/model_pair_distances_long.csv
  (kcq.apl_effect's own path);
- `stage__<source>__<arm>`: a stage-target model from its saved APL16 runs, the distances the mean over the wirings it
  was read on (E83's `population` of each run's `pair_distances(o, 'raw')`), its response rates the mean over them.
  `<source>` is one of SOURCES: 'E136' (the best family, 'family', and E136's arms such as A1, by E136's `load_read`),
  'E161', 'E162', 'E163' and 'E164' (each experiment's `load_variant_run`, which reads only runs under its committed lock;
  E163's arm is '<arm>_<base>', e.g. 'C1_fam'; E162's 'U<coupling>').
The figures go to <shared>/results/apl_effect/matrices/<name>.png, where the page builder embeds them.

Usage: ./venv/bin/python -m reports.stage_matrices reports/calyx_organization_template.md [more templates]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import apl_effect as A
from kcq import harness as H

STAGE_PREFIX = 'stage__'
APL16 = 'apl16'


def _e136_loader(arm: str, wiring: str):
    from experiments import E136_stage_population_fit as F
    return F.load_read(F.ReadPoint(arm, APL16, wiring, None))


def _variant_loader(module: str) -> Callable[[str, str], object]:
    def load(arm: str, wiring: str):
        import importlib
        m = importlib.import_module(f'experiments.{module}')
        return m.load_variant_run(SimpleNamespace(arm=arm, panel=APL16, wiring=wiring))
    return load


SOURCES: Dict[str, Callable[[str, str], object]] = {
    'E136': _e136_loader,
    'E161': _variant_loader('E161_kc_specific_gains'),
    'E162': _variant_loader('E162_local_apl'),
    'E163': _variant_loader('E163_claw_forms'),
    'E164': _variant_loader('E164_apl_evenness_stages'),
}


def wirings() -> Tuple[str, ...]:
    from experiments import E136_stage_population_fit as F
    return tuple(F.WIRINGS)


def parse_stage(name: str) -> Tuple[str, str]:
    """(source, arm) of a `stage__<source>__<arm>` name; ValueError for any other."""
    if not name.startswith(STAGE_PREFIX):
        raise ValueError(name)
    source, sep, arm = name[len(STAGE_PREFIX):].partition('__')
    if not sep or source not in SOURCES or not arm:
        raise ValueError(f'{name!r}: not stage__<source>__<arm> with a source of {sorted(SOURCES)}')
    return source, arm


def run_outputs(run) -> Dict[str, tuple]:
    """{'on', 'off'}: (responses, spike counts) of a saved APL16 run, odors by abbreviation."""
    from kcq import stage_readings as R
    out = {}
    for c in R.CONDITIONS:
        r, s = run.conditions[c]['responses'], run.conditions[c]['spike_counts']
        ren = {k: str(k).split(' @ ')[0] for k in s.columns}
        out[c] = (r.rename(columns=ren), s.rename(columns=ren))
    return out


def stage_model(source: str, arm: str, wirings_: Optional[Sequence[str]] = None) -> Optional[dict]:
    """A stage-target model's APL16 pair distances (the mean over the wirings it was read on, cosine on spike counts),
    its mean response rates with APL on and off, and the wirings read; None where no run is saved."""
    from experiments import E83_cross_wiring_fit as E83
    load = SOURCES[source]
    ds, rates, read = [], [], []
    for w in (wirings_ or wirings()):
        run = load(arm, w)
        if run is None:
            continue
        o = run_outputs(run)
        ds.append(E83.pair_distances(o, 'raw'))
        rates.append({c: float((o[c][0].to_numpy(dtype=float) > 0.5).mean()) for c in o})
        read.append(w)
    if not ds:
        return None
    d = E83.population(ds)
    return dict(on=d['on'], off=d['off'], wirings=read,
                rates=dict(rate_on=float(np.mean([r['on'] for r in rates])),
                           rate_off=float(np.mean([r['off'] for r in rates]))))


# ---------------------------------------------------------------------------
# the buttons of a template

def _cells(line: str) -> List[str]:
    return [c.strip() for c in line.strip().strip('|').split('|')]


def _plain(text: str) -> str:
    t = re.sub(r'\{span=\d+\}', '', text)
    t = re.sub(r'\s*<br>\s*', ', ', t)
    t = re.sub(r'!button\[[^\]]*\]\([^)]*\)', '', t)
    return re.sub(r'[*`]', '', t).strip(' ,')


def button_labels(template: str) -> Dict[str, str]:
    """{figure name: label} for every matrices button of a template: the row's first cell, with the column's header
    where the first cell is empty or only names the buttons, and the button's own text where it is not 'matrices'."""
    out: Dict[str, str] = {}
    header: List[str] = []
    pending: List[str] = []
    for ln in template.split('\n'):
        if not ln.startswith('|'):
            header, pending = [], []
            continue
        cells = _cells(ln)
        if all(re.fullmatch(r':?-{3,}:?', c) for c in cells if c):
            header = pending[-1] if pending else []
            continue
        if not header:
            pending.append(cells)
            continue
        for k, cell in enumerate(cells):
            for text, name in A.BUTTON.findall(cell):
                first = _plain(cells[0]) if cells else ''
                col = _plain(header[k]) if k < len(header) else ''
                row = first if first and 'matrices' not in first.lower() else ''
                parts = [p for p in (row, col if not row else '', text if text != 'matrices' else '') if p]
                out[name] = ': '.join(parts) or name
    return out


def draw_button(name: str, label: str, data_on: pd.Series, data_off: pd.Series, by_variant: Optional[pd.DataFrame]
                ) -> Path:
    """Draws one button's figure (module docstring) and returns its path."""
    out = A.OUT / 'matrices' / f'{name}.png'
    if name == 'data':
        A.draw(name, "KC data (Yang's APL16 recordings): the control flies (APL on), APL output blocked (TNT) (APL off) "
               'and their difference', data_on, data_off, None, out)
        return out
    target = H.apl_effect(data_on, data_off)
    if name.startswith(STAGE_PREFIX):
        source, arm = parse_stage(name)
        m = stage_model(source, arm)
        if m is None:
            raise KeyError(f'button {name!r}: no saved APL16 run of {arm!r} in {source}')
        model = dict(on=m['on'], off=m['off'], stats=H.apl_effect_stats(m['on'], m['off'], target),
                     rates=m['rates'], flag='')
        A.draw(name, f"{label}  ({source}, {arm}; cosine on spike counts, the mean over {len(m['wirings'])} wirings: "
               f"{' '.join(m['wirings'])})", data_on, data_off, model, out)
        return out
    folder, _, tag = name.partition('__')
    pairs = A.model_pairs(A.RESULTS / folder).get(tag)
    if pairs is None:
        raise KeyError(f'button {name!r}: no saved distances for tag {tag!r} in results/{folder}')
    r = None
    if by_variant is not None:
        row = by_variant[(by_variant.folder == folder) & (by_variant.tag == tag)]
        r = row.iloc[0] if len(row) else None
    model = dict(on=pairs[0], off=pairs[1], stats=H.apl_effect_stats(*pairs, target),
                 rates=None if r is None else dict(rate_on=r.rate_on, rate_off=r.rate_off),
                 flag=r.realism_flag if r is not None and isinstance(r.realism_flag, str) else '')
    A.draw(name, f'{label}  ({folder}, {tag})', data_on, data_off, model, out)
    return out


def make_figures(templates: Sequence[Path]) -> List[str]:
    """Draws every matrices button's figure of `templates`; returns the names drawn."""
    labels: Dict[str, str] = {}
    for t in templates:
        labels.update(button_labels(Path(t).read_text()))
    if not labels:
        return []
    data_on, data_off = H.yang_mean_rdm('TNT3c'), H.yang_mean_rdm('TNT')
    bv = A.OUT / 'by_variant.csv'
    by_variant = pd.read_csv(bv) if bv.exists() else None
    made = []
    for name, label in labels.items():
        draw_button(name, label, data_on, data_off, by_variant)
        made.append(name)
    return made


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('templates', nargs='+', type=Path)
    a = ap.parse_args(argv)
    made = make_figures(a.templates)
    print(f'{len(made)} figures -> {A.OUT / "matrices"}: {", ".join(made)}', flush=True)


if __name__ == '__main__':
    main()
