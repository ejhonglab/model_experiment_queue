#!/usr/bin/env python3
"""The antennal-lobe terms of E208 (experiments/E208_feedforward_glomerulus_gains.py) at the level of the PN stage: one run
of E135's port of olfsysm's ORN, LN and PN layers with E207's two forms of a sensitivity to the lateral signal, and the
terms that those do not have. No model is run here; the rates go to the model as a table (olfsysm's `pn_rates`).

The terms (`LobeTerms`), each at the model's own value by default, where the port returns E135's floats:

- gains: a factor per glomerulus on the drive that its PN reads from its own ORN terminals (E135's gain).
- a (ORN->LN): glomerulus g's weight in the LN pool's drive, its counted ORN->LN synapses to the power a, over the mean.
- phi (PN->LN): the pool's drive is (1 - phi) x the weighted ORN mean + phi x kappa x the PNs' mean at the step before,
  weighted by the counted PN->LN synapses to the same power a; the LN and PN layers are then stepped in one loop.
- b (LN->ORN): s_g, the counted LN->ORN synapses per ORN to the power b over the mean, in E207's presynaptic form.
- q0, q1 (LN->PN): q_g = q0 + q1 x the counted LN->PN synapses per PN over the mean, in E207's postsynaptic form.
- x (lateral excitation): the drive gains x / (n - 1) of every other glomerulus's input, over the n glomeruli with input.

The LN pool's own two numbers and the normalization's two are olfsysm's parameters: they are the stage's (`stage_at`).

The counted profiles are step 1's table of E209 (`counted_profiles`, by its sha256), divided by their mean over the 36
glomeruli of the fits; any other glomerulus is at the mean. The constants kappa and q_max come from the fitted model's own
stage on megamat (`constants_of`) and are written into the lock.
"""
from __future__ import annotations

import hashlib
import io
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E207_antennal_lobe_sensitivity as E207
from kcq import harness as H

COUNTED_FILE = 'E209_antennal_lobe_wiring/class_glomeruli.csv'                  # under the shared directory's results/
COUNTED_SHA256 = 'f6220b8cb5334454538c65d0f92a7d53fda2d053b22d3f1563bd7e9fbe40402f'
COUNTED_DATASET, COUNTED_VARIANT = 'malecns', 'combined'
# a connection's counted synapses by glomerulus: the column, and what it is multiplied by (None: per neuron as it is)
COUNTED: Dict[str, Tuple[str, Optional[str], str]] = {
    'orn_ln': ('orn_ln_per_orn', 'n_orn', "the glomerulus's ORN->LN synapses, all its ORNs'"),
    'pn_ln': ('pn_ln_per_pn', 'n_upn', "the glomerulus's PN->LN synapses, all its uniglomerular PNs'"),
    'ln_orn': ('ln_orn_per_orn', None, 'LN->ORN synapses per ORN'),
    'ln_pn': ('ln_pn_per_pn', None, 'LN->PN synapses per uniglomerular PN')}


# ---------------------------------------------------------------------------
# the counted profiles and the constants

def counted_table(path: Optional[Path] = None, sha256: str = COUNTED_SHA256) -> pd.DataFrame:
    """E209's table by glomerulus and class; ValueError where its bytes are not those of `sha256` (the lock's)."""
    p = H.shared_dir() / 'results' / COUNTED_FILE if path is None else Path(path)
    raw = p.read_bytes()
    got = hashlib.sha256(raw).hexdigest()
    if got != sha256:
        raise ValueError(f'{p}: sha256 {got[:12]}..., not the {str(sha256)[:12]}... of the lock')
    return pd.read_csv(io.BytesIO(raw), float_precision='round_trip')


def whole_glomeruli(table: pd.DataFrame, glomeruli: Sequence[str], variant: str = COUNTED_VARIANT) -> Dict[str, int]:
    """Per dataset how many of the glomeruli it holds whole by E209's inventory: its table averages the sides that hold a
    glomerulus whole, so one that no side does has no number of ORNs there."""
    return {str(d): int(t.set_index('glomerulus')['n_orn'].reindex(list(glomeruli)).notna().sum())
            for d, t in table[table['variant'] == variant].groupby('dataset')}


def counted_profiles(table: pd.DataFrame, glomeruli: Sequence[str], dataset: str = COUNTED_DATASET,
                     variant: str = COUNTED_VARIANT) -> Dict[str, Dict[str, float]]:
    """The four connections' counted synapses by glomerulus (COUNTED); ValueError where one is missing or not above 0."""
    t = table[(table['dataset'] == dataset) & (table['variant'] == variant)].set_index('glomerulus')
    t = t.reindex(list(glomeruli))
    out = {}
    for k, (col, per, _) in COUNTED.items():
        v = t[col].astype(float) if per is None else t[col].astype(float) * t[per].astype(float)
        if not (v > 0).all():
            raise ValueError(f'{k}: no count for {list(v.index[~(v > 0)])} in {dataset} ({variant})')
        out[k] = {str(g): float(x) for g, x in v.items()}
    return out


@dataclass(frozen=True)
class LobeContext:
    """What the lock fixes of the terms: the counted profiles by connection (COUNTED's names), kappa (Hz of ORN mean per Hz
    of PN mean) and q_max (Hz per unit of the lateral signal), the size of q0 and of q1 at a share of 1."""
    profiles: Mapping[str, Mapping[str, float]] = field(default_factory=dict)
    kappa: float = 1.0
    q_max: float = 0.0


def constants_of(stage) -> Dict[str, float]:
    """kappa and q_max at a stage (the fitted model's on megamat): the mean ORN rate over the mean PN rate, over the
    stage's glomeruli and odors while the odor is on; and the size at which q times the mean lateral signal then is half of
    the mean evoked rate of the PNs whose glomerulus has input."""
    sp, orn = stage.sp, stage.orn()
    inhA, inhB = stage.ln(sp)
    on = AL.windows(sp, 'preset')[0]
    pn = AL.pn_layer(sp, stage.spont, orn, inhA, inhB, full=True)
    evoked = AL.pn_layer(sp, stage.spont, orn, inhA, inhB, reading='preset')
    has = input_glomeruli(stage)
    orn_mean, pn_mean = float(orn[:, :, on].mean()), float(pn[:, :, on].mean())
    signal, resp = float(E207.lateral_signal(inhA, inhB)[:, on].mean()), float(evoked[has].mean())
    return dict(kappa=orn_mean / pn_mean, q_max=0.5 * resp / signal, orn_mean_hz=orn_mean, pn_mean_hz=pn_mean,
                lateral_signal_mean=signal, pn_evoked_mean_hz=resp, n_glomeruli=int(orn.shape[1]), n_with_input=int(has.sum()))


def input_glomeruli(stage) -> np.ndarray:
    """Which of a stage's glomeruli have input on its panel (boolean)."""
    return (stage.delta.to_numpy(dtype=float) != 0).any(axis=1)


def power_weights(profile: Mapping[str, float], power: float, glomeruli: Sequence[str]) -> np.ndarray:
    """A profile to a power, over the mean of that over the profile's glomeruli, for each of `glomeruli` (1, the mean, for
    one that the profile lacks); exactly 1 everywhere at power 0."""
    if float(power) == 0.0:
        return np.ones(len(glomeruli))
    v = np.array(list(profile.values()), dtype=float)
    if not v.size or not (v > 0).all():
        raise ValueError('a counted profile must be above 0')
    w = (v / v.mean()) ** float(power)
    by = dict(zip(map(str, profile), w / w.mean()))
    return np.array([by.get(str(g), 1.0) for g in glomeruli])


# ---------------------------------------------------------------------------
# the terms and their run

@dataclass
class LobeTerms:
    """The terms of the module docstring, each at the model's own value by default; q0 and q1 in shares of the context's
    q_max."""
    gains: Dict[str, float] = field(default_factory=dict)
    a: float = 0.0
    phi: float = 0.0
    b: float = 0.0
    q0: float = 0.0
    q1: float = 0.0
    x: float = 0.0

    def check(self) -> 'LobeTerms':
        if self.a < 0 or self.b < 0 or self.q0 < 0 or self.q1 < 0 or not 0 <= self.phi <= 1 or not 0 <= self.x <= 1 or \
                any(not v >= 0 for v in self.gains.values()):
            raise ValueError(f'{self}')
        return self


def stage_at(stage, params: Mapping[str, float]):
    """A PN stage at other values of olfsysm's own parameters of the lobe (E135's GLOBAL_PARAMS), on the same input."""
    if not params:
        return stage
    out = AL.PNStage(stage.delta, pd.Series(stage.spont, index=stage.delta.index), stage.sp.with_global(params))
    out._orn, out._ln = stage._orn, stage._ln                   # the ORN layer reads none of them; the LN's key has them
    return out


def lateral_drive(orn: np.ndarray, spont: np.ndarray, gain: np.ndarray, x: float, has: np.ndarray) -> np.ndarray:
    """The ORN rates (odors x glomeruli x steps) whose own-glomerulus drive is that of the gains with the lateral
    excitation: spont + gain x own input + x / (n - 1) x the summed input of the other glomeruli, over the n with input."""
    n = int(has.sum())
    if n < 2:
        raise ValueError(f'{n} glomeruli with input: no lateral excitation')
    d = orn - spont[None, :, None]
    others = d[:, has].sum(axis=1, keepdims=True) - d
    out = d * gain[None, :, None]
    out[:, has] += float(x) / (n - 1) * others[:, has]
    return out + spont[None, :, None]


def coupled_layers(sp, spont: np.ndarray, orn: np.ndarray, drive_orn: np.ndarray, w_orn: np.ndarray, w_pn: np.ndarray,
                   phi: float, kappa: float, gain: np.ndarray, s: np.ndarray, q: np.ndarray, reading: str = 'preset'
                   ) -> np.ndarray:
    """E135's `ln_layer_mean` and E207's `pn_layer_sens` stepped in one loop, the LN pool driven by (1 - phi) x the
    weighted ORN mean + phi x kappa x the weighted PN mean at the step before; at phi 0 their results to the bit.

    Args:
        orn, drive_orn: the ORN rates that the LN pool and the PNs' drives read (odors x glomeruli x steps).
        w_orn, w_pn: the glomeruli's weights in the pool's two means.
        gain, s, q: per glomerulus, as `pn_layer_sens`.

    Returns:
        The evoked rates in `reading`, glomeruli x odors (Hz)."""
    O, G, T = orn.shape
    m = weighted_mean(orn, w_orn)
    scaling = float(G) / float(sp.n_physical_gloms)
    pot, resp, inh_ln = np.full(O, 300.0), np.ones(O), np.zeros(O)
    A, B = np.full(O, 50.0), np.full(O, 50.0)
    L = E207.lateral_signal(A, B)
    spont_pn = spont * sp.pn_inhsc / (spont.sum() + sp.pn_inhadd)
    win, pre = AL.windows(sp, reading)
    pn = np.broadcast_to(spont[None, :], (O, G)).copy()
    acc_w, acc_p = pn * win[0], pn * pre[0]
    inh = np.zeros((O, 1))
    subtract = bool(np.any(q != 0))
    plain = bool(np.all(w_pn == 1.0))
    for t in range(1, T):
        pool = (1.0 - phi) * m[:, t - 1] + phi * kappa * (pn if plain else pn * w_pn[None, :]).mean(axis=1)
        dA, dB = -A + resp, -B + resp
        dLN = -pot + np.power(pool * scaling, 3.0) / scaling / 2.0 * inh_ln
        A = A + dA * sp.dt / sp.ln_tauGA
        B = B + dB * sp.dt / sp.ln_tauGB
        inh_ln = sp.ln_inhsc / (sp.ln_inhadd + A)
        pot = pot + dLN * sp.dt / sp.ln_taum
        resp = (pot - sp.ln_thr) * (pot > sp.ln_thr)
        drive = (drive_orn[:, :, t - 1] - spont[None, :]) * gain
        d = -pn + spont_pn[None, :] + 200.0 * np.tanh((drive + sp.pn_offset) * sp.pn_tanhsc / 200.0 * inh)
        if subtract:
            d = d - q * L[:, None]
        L = E207.lateral_signal(A, B)
        inh = sp.pn_inhsc / (sp.pn_inhadd + s * (0.25 * A)[:, None] + s * (0.75 * B)[:, None])
        pn = pn + d * sp.dt / sp.pn_taum
        pn = np.where(0.0 < pn, pn, 0.0)
        if win[t]:
            acc_w += pn
        if pre[t]:
            acc_p += pn
    return (acc_w / win.sum() - acc_p / pre.sum()).T


def weighted_mean(orn: np.ndarray, w: np.ndarray) -> np.ndarray:
    """The ORN rates' mean over glomeruli with weights (odors x steps); the plain mean, the same floats, at weights 1."""
    return orn.mean(axis=1) if np.all(w == 1.0) else (orn * w[None, :, None]).mean(axis=1)


def run_lobe(stage, terms: Optional[LobeTerms] = None, context: LobeContext = LobeContext(), reading: str = 'preset'
             ) -> pd.DataFrame:
    """The PNs' evoked rates (the stage's glomeruli x odors, Hz) with the terms: E207's `pn_layer_sens` on the LN layer of
    the weighted ORN mean, or `coupled_layers` where the PNs drive the LN pool."""
    te = (LobeTerms() if terms is None else terms).check()
    gl, sp, spont, orn = stage.glomeruli, stage.sp, stage.spont, stage.orn()
    unknown = set(te.gains) - set(gl)
    if unknown:
        raise KeyError(f'not glomeruli of the stage: {sorted(unknown)}')

    def profile(name, power):
        return power_weights(context.profiles[name], power, gl) if power else np.ones(len(gl))
    gain = np.array([float(te.gains.get(g, 1.0)) for g in gl])
    s = profile('ln_orn', te.b)
    q = np.full(len(gl), te.q0 * context.q_max)
    if te.q1:
        q = q + te.q1 * context.q_max * power_weights(context.profiles['ln_pn'], 1.0, gl)
    w_orn = profile('orn_ln', te.a)
    drive = orn
    if te.x:
        drive, gain = lateral_drive(orn, spont, gain, te.x, input_glomeruli(stage)), np.ones(len(gl))
    if te.phi:
        out = coupled_layers(sp, spont, orn, drive, w_orn, profile('pn_ln', te.a), te.phi, context.kappa, gain, s, q, reading)
    else:
        inhA, inhB = stage.ln(sp) if te.a == 0 else AL.ln_layer_mean(sp, weighted_mean(orn, w_orn), orn.shape[1])
        out = E207.pn_layer_sens(sp, spont, drive, inhA, inhB, np.arange(len(gl)), gain, s, q, reading)
    return pd.DataFrame(out, index=gl, columns=stage.odors)


def dealt_context(context: LobeContext, deal: Mapping[str, str]) -> LobeContext:
    """The context with every counted profile moved to other glomeruli: g takes the value of deal[g]."""
    return replace(context, profiles={k: {g: v[deal.get(g, g)] for g in v} for k, v in context.profiles.items()})
