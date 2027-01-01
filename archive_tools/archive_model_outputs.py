#!/usr/bin/env python3
"""Copies an experiment's model outputs, with their parameters, to the shared archive.

The archive is <shared>/data/model_outputs/E<n>_<short-description>/ (same name as the
experiment's results/ and outputs/ folders), organized by experiment regardless of the host
that ran it. Per experiment it holds: every KC x odor matrix the run saved (parquet;
<variant>_<condition>_spike_counts.parquet = total spikes per KC per odor,
<variant>_<condition>_responses.parquet = at least 2 spikes), any other data files the run
wrote next to them (tuned_params.json, wPNKC matrices, sweep tables, run logs),
params.csv (the stats table's identifying and parameter columns: tag, variant, base, seed,
thresholds, APL / KC-KC scales, sweep parameters), provenance.json from results/, and a
README.md listing the variants. The top-level README.md gets one row per experiment.

    ./venv/bin/python archive_tools/archive_model_outputs.py E16_claw_saturation [E19_... ...]
    ./venv/bin/python archive_tools/archive_model_outputs.py --all          # every outputs/E* folder
    ./venv/bin/python archive_tools/archive_model_outputs.py --inputs       # ORN input + base wirings
    ./venv/bin/python archive_tools/archive_model_outputs.py --all --params-only   # rebuild every params.csv
    ./venv/bin/python archive_tools/archive_model_outputs.py E98_apl_response_strength --exclude tmp,cache,B/old_46stim
        # leave out folders under outputs/<name>/ that hold no model outputs of the experiment (pytest temp
        # folders, caches of other experiments' runs, superseded runs); glob patterns allowed (B/*/*_held_*)

Experiments whose step folders repeat their files' names (FOLDER_PREFIXES; E102's B/<step>/<wiring>_...) have the
step put before each name in the archive, so that every variant's name is unique (olfdb finds a model's files by its
tag in their names, not by their folder); a copy archived earlier under the bare name is removed. DEFAULT_EXCLUDE
lists, per experiment, what is never copied (scratch checks, copies of runs archived elsewhere).

File and folder names are ASCII only (CLAUDE.md); names with other characters are rejected.
"""
from __future__ import annotations

import argparse
import fnmatch
import json
import shutil
import socket
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd

from kcq import harness as H

ARCHIVE = H.shared_dir() / 'data' / 'model_outputs'
# identifying columns, every model parameter a script has put in its table (fit_mb_model kwargs,
# olfsysm parameters, input / wiring modifications), fit settings, and a few output rates. Add
# to this list whenever a script records a new parameter column; params.csv is what the
# archive README points at for regenerating a variant.
PARAM_COLS = ['tag', 'variant', 'base', 'config', 'kind', 'point', 'part', 'seed', 'target_rate', 'target',
    'fixed_thr', 'fixed_thr_mean', 'fixed_thr_is_vector', 'thr_factor', 'thr_scale_homeo_full',
    'thr_scale_homeo_data', 'stage0_fixed_thr', 'stage0_thr_factor', 'wAPLKC', 'wKCAPL',
    'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'kc_apl_factor', 'wKCKC_scale',
    'kc_kc_inh', 'kc_kc_tau', 'wkckc', 'claw_thr', 'claw_thr_width', 'claw_thr_subgain', 'claw_sat', 'form',
    'claw_pow', 'claw_pow_ref', 'bouton_ves_p', 'bouton_tau_r', 'alpha', 'gain_min', 'gain_max', 'gain', 'glomeruli',
    'gain_glomeruli', 'factor', 'scaled_odors', 'k', 'm', 'breadth', 'breadth_k', 'n_claws_active_to_spike',
    'coinput_factor', 'apl_unit_coupling', 'coupling', 'kc_set', 'kc_scale', 'bouton_scale', 'ext_inh_scale',
    'pn_inhadd', 'pn_inhsc', 'pn_apl_multiplier', 'multibouton_claws', 'claw_weight', 'wiring', 'wiring_seed',
    'wiring_file', 'wiring_tag',
    'apl_drive', 'pn_claw_to_apl', 'apl_inh_divisive', 'bouton_inh_divisive', 'base_params', 'breadth_def', 'apl_kc_factor',
    'arm', 'orn_input', 'multiplier_min', 'multiplier_max', 'multiplier_geomean', 'scale_min', 'scale_max', 'cal_readout_param',
    'init_params', 'aplpn_max', 'aplpn_fixed', 'aplkc_min',
    'kc_refractory_period', 'kc_adapt_inc', 'kc_adapt_tau', 'adapt_strength', 'apl_factor', 'ref_experiment', 'ref_fit',
    'time_stim_end', 'time_end', 'apl_taum', 'count_kernel_rise', 'count_kernel_decay', 'option', 'value', 'fixed_thr_off',
    'kc_thr_input_exp', 'breadth_kept', 'prepass_thr_factor', 'prepass_fixed_thr',
    'rel', 'start_experiment', 'start_tag', 'breadth_from', 'kckc', 'kckc_factor',
    'max_count_on', 'max_count_off', 'claw_inh_pool', 'allow_net_inh_per_claw', 'ext_inh_kc_max',
    'aplpn_hold', 'aplkc_flat', 'aplkc_flat_size', 'aplkc_flat_unit', 'stimuli',
    'apl_residual', 'apl_residual_fitted', 'apl_residual_lo', 'apl_residual_hi', 'off_wAPLKC_scale', 'off_wAPLPN_scale',
    'change', 'search', 'size', 'panel', 'connectome', 'pn2kc_connections', 'kckc_matrix', 'kckc_matrix_tag', 'off_kckc_scale',
    'mbc1_inh', 'mbc1_tau', 'mbc1_thr', 'mbc1_pooled', 'mbc1_claws_only', 'wMBC1_scale',
    'init_from', 'init_thr', 'loss_variant', 'method', 'maxfev', 'kckc0', 'thr0_factor',
    # E135's and E136's variants.csv: both conditions' absolute parameters ('off_': APL off), E136's runs' folder,
    # reading, fit evaluation and searched coordinates
    'off_fixed_thr', 'off_wKCAPL_scale', 'off_wPNAPL_scale', 'off_wKCKC_scale', 'model', 'subdir', 'reading', 'eval',
    'z_aplpn', 'z_kckc', 'z_claw_thr', 'z_inhadd', 'z_inhsc',
    # E142's step1_variants.csv: the E135 table a run imposed, its route, the APL->bouton factor and the PN stage
    'table_arm', 'route', 'aplpn_factor', 'pn_stage',
    # E147's variants.csv: the read's step, setting, ORN input fly and its deviation, the hold's start and its factors
    # against the setting's own point, and the input's hash
    'step', 'setting', 'fly', 'input_deviation', 'start', 'thr_vs_own', 'apl_vs_own', 'input_sha256',
    # E149's variants.csv: the pick (a saved evaluation of one megamat fit), its cell and the loss that picked it
    'cell', 'pick', 'loss',
    # E150's variants.csv: the read's part-B input (validation2 or the mixtures) and its input variant
    'input', 'input_variant',
    # E151's variants.csv: the saved point a part-B setting is (<experiment>:<variant>)
    'source',
    # E158's variants.csv: the grid cell's additive term, step 2's added glomeruli and their permutation, the hold's
    # targets and bounds, and whether the read is held
    'inhadd_level', 'added_glomeruli', 'permutation_form', 'target_on', 'target_off', 'at_bound_thr', 'at_bound_apl',
    'held',
    # E161's variants.csv: the arm's role and definition (the two breadth exponents, the threshold factor's form and
    # power, the drive's leave-out, the stimuli a leave-out arm kept), the hold's form, the per-KC factors' summary and
    # the breadth's hash, the family's saved run a read started from, the family's builder kwargs and the wiring's fit
    'role', 'apl_exp', 'kcapl_exp', 'thr_form', 'thr_power', 'drive_leave_out', 'n_stimuli_kept', 'hold_form',
    'kc_thr_factor_min', 'kc_thr_factor_max', 'thr_max_over_min', 'wAPLKC_kc_cv', 'wKCAPL_kc_cv', 'breadth_sha256',
    'start_run', 'n_spikes_for_response', 'one_row_per_claw', 'prat_boutons', 'prat_claws', 'use_connectome_APL_weights',
    'fit_folder', 'fit_tag',
    # E162's variants.csv: the APL units' coupling value, their tables ('hemibrain' or a permuted draw) with the tables'
    # sha256 and the number of units, the hold's simulations, and where the family's saved run came from
    'coupling_value', 'tables', 'tables_sha256', 'n_units', 'hold_n_sims', 'start_source',
    # E163's variants.csv: the arm's role, G2's power, the claw x bouton matrix's sha256 (G1, G2a, G2b), whether a
    # threshold arm's run is read with its claws before or after the threshold, the breadth behind APL->KC, the name the
    # base is scored under, the KCs' mean threshold after the hold and the KCs' response rates at a low concentration
    'power', 'W_sha256', 'claws', 'breadth_source', 'base_reference', 'thr_mean', 'low_rate_on', 'low_rate_off',
    'n_kcs', 'n_glomeruli', 'rate_on', 'rate_off', 'rate_acute_off', 'rate_homeo_full_off',
    'rate_homeo_data_off', 'error',
    # E164's variants.csv: the arm's APL->KC shape (counted, Q1, Q2, Q3, X1, X2 or QP) and KC->APL weights (family or
    # Q3), the claws and KCs at zero weight, and the hashes of the weights to and from APL
    'aplkc_shape', 'kcapl_shape', 'claws_zero_share', 'weights_sha256', 'kcapl_sha256', 'prepass_thr_factor',
    'prepass_fixed_thr',
    # E166's variants.csv: the wirings a fit is read on and the half of each stage's flies it is scored against, whether
    # the hold reached both counts exactly, and the hold's start (the wiring's held megamat point with the fit's factors)
    'read_set', 'read_half', 'held_exact', 'start_fixed_thr', 'start_wAPLKC_scale',
    # E167's variants.csv: the calyx (H, L or R), the form's draw (seed) and dose, and the KC-KC matrix read with its
    # sha256 (the lock's; outputs/E167_calyx_neighbourhood_kckc/matrices/<matrix>.parquet)
    'calyx', 'draw', 'dose', 'matrix', 'matrix_sha256',
    # E171's variants.csv: the arm's form (the fill of zero-count claws, the rescale), the set's size, the set's and
    # the rest's response rates with APL on, the set's share of the APL->KC weight after and before the dose, and the
    # dosed table's summed weight over the base's
    'fill', 'rescale', 'n_set', 'set_rate_on', 'rest_rate_on', 'set_weight_share', 'set_weight_share_base',
    'wAPLKC_sum_ratio',
    # E170's variants.csv: the fit's two new coordinates (the power of a KC's drive on its threshold, the breadth
    # exponent minus 2), every coordinate's value (APL->bouton and KC-KC factors, the power, the per-claw threshold in Hz,
    # the exponent), and the KC threshold factor's range
    'z_power', 'z_bexp', 'value_aplpn', 'value_kckc', 'value_power', 'value_claw_thr', 'value_bexp', 'exponent',
    'thr_factor_min', 'thr_factor_max',
    # E174's variants.csv: the cell's additive term (the PN gain is 'gain', the calyx 'calyx') and the hold's APL-off /
    # APL-on ratio (empty: the wiring's own)
    'term', 'ratio',
    # E175's variants.csv: the pulse a read ran at (s; the simulation to 0.25 s after it)
    'pulse',
    # E176's variants.csv: threshold accommodation in the KCs (olfsysm's kc_accom_k, no units, 0 off; kc_accom_tau, s)
    'kc_accom_k', 'kc_accom_tau',
    # E184's variants.csv: the site of the per-glomerulus gains, the profile file read (results/<name>/profiles/) and
    # its sha256, the solution and the multiple of its scores, the map's glomerulus, and the range of the profile's
    # factor over the boutons
    'site', 'profile', 'profile_sha256', 'solution', 'multiple', 'glomerulus', 'factor_min', 'factor_max',
    # E185's variants.csv: the weight of the pair matrix in a unit's drive and the units' spread of potential
    'beta', 'unit_potential_cv_on',
    # E187's variants.csv: the APL context (L0, G or one), the screen's gain read in it with its parts' sites, profiles,
    # doses and signs, and the multipliers that set the doses on the wiring
    'context', 'sites', 'profiles', 'doses', 'signs', 'multipliers',
    # E188's variants.csv: the profile's sign (-1: reversed) and the step a read was made in ('step' above)
    'sign',
    # E189's variants.csv: the hold ('family': E139's hold of record, one factor on APL->KC, KC->APL and bouton->APL;
    # 'bouton': one factor on the APL->bouton scale alone)
    'hold',
    # E190's variants.csv: the point's label, the read list's wave, the fit and its step number, the step's candidate
    # (ridge, free, lsq, one) and the half of the flies a fit was made against
    'label', 'wave', 'fit', 'stepno', 'candidate', 'half',
    # E191's variants.csv: the map (D, P2, P4, H, S or a gated curve) and its site ('site' above), the curve's olfsysm
    # settings (pyolfsysm's apl_curve_*; the reference in the potential's units, the ceiling in the reference's), the
    # reference the read used, and the hold's bracket on the tied APL factor
    'map', 'reference', 'apl_curve_claws', 'apl_curve_boutons', 'apl_curve_ref', 'apl_curve_n', 'apl_curve_ceiling',
    'apl_curve_thr', 'apl_bracket',
    # E195's variants.csv: what drives APL (olfsysm's pn_claw_to_apl: True the claws' input, False the KCs' spikes,
    # named above) and whether the boutons' input to APL is kept (False: the bouton->APL scale at 0)
    'boutons_to_apl',
    # E202's variants.csv: the fit's call (its index in the search; 'fit' above, the fit or the twin) and the
    # depletion's coordinate (ln of the release probability over 0.01; bouton_ves_p above)
    'call', 'z_dep',
    # E200's variants.csv: the PN stage's other global parameters (olfsysm's LN scale and additive term, the PN tanh
    # scale; absolute values) and E135's per-glomerulus terms of a rung (JSON: the gains and the lateral terms)
    'ln_inhsc', 'ln_inhadd', 'pn_tanhsc', 'pn_terms',
    # E196's variants.csv: the window whose measured input a read was given (record, early or late), whether it is
    # E142's imposed arm, and that arm's dendrite table and the sha256 of its table of PN rates
    'window', 'imposed', 'dendrites', 'table_sha256',
    # E204's variants.csv: arm L's line (its name and late = a x early - b), the read the arm's windows are read
    # against, the dendrite tables' unit and the sha256 of the read's curve, dendrite table and record
    'line', 'line_a', 'line_b', 'record_tag', 'units', 'curve_sha256', 'dendrites_sha256', 'record_sha256',
    # E205's variants.csv: the cell's step (step1 or beside; 'step' above) and group beside, its antennal lobe (the
    # PN normalization is pn_inhadd and pn_inhsc above), the term ('kind' above), its time constant and its two sizes
    # as solved, the solve's status, the kernel's tau beside, and whether the cell passes at the PN stage
    'beside_group', 'antennal_lobe', 'term_tau', 'term_sub', 'term_gain', 'size_status', 'kernel_tau',
    'pn_stage_passes', 'pn_stage_failed',
    # E206's variants.csv: what the sized term reads (term_reading: one_size, dendrites, terminals, their draft-rule
    # twins <profile>_change_error, or deal; not 'reading', other experiments' column of another meaning) and the
    # deal's index, each odor way's s, beta's place at its bound and each odor way's beta ('beta' above: the profile's
    # coefficient), and the sizes on the 28 (JSON; every other glomerulus s)
    'term_reading', 'deal', 'term_sub_A_to_B', 'term_sub_B_to_A', 'beta_at_bound', 'beta_A_to_B', 'beta_B_to_A',
    'term_sizes']
# each name once: a name listed twice made a table's column twice in params.csv (E164's prepass_thr_factor and
# prepass_fixed_thr, E195's pn_claw_to_apl, read back as '<name>.1')
PARAM_COLS = list(dict.fromkeys(PARAM_COLS))
STATS_NAMES = ['stats_variants.csv', 'models.csv', 'wkckc_controls.csv', 'sweep.csv']
# archive folders whose params.csv (and file names / README) were rebuilt by hand, so that olfdb lists one
# row per saved model; re-archiving them would overwrite that with the stats tables' rows (and, for E6, copy
# back the old file names), so they are skipped unless --force-hand-built is passed. Each folder's
# params_migration_log.csv says what was done.
HAND_BUILT = {
    'E6_readout_window': 'files renamed <base>_<window>_<condition>_spike_counts.parquet, one row per base x window (2026-11-09)',
    'E36_spike_apl': 'rows spk_base_thr40 / spk_base_thr70 added from tuned_params.json (2026-11-09)',
    'E43_model_trial_noise': 'params.csv is the two models ref40 / base70; the noise statistics are in noise_statistics_rows.csv (2026-11-09)',
    'E49_low_conc_kc': 'params.csv written by hand: E49 has none of the tables params.csv is built from (2026-11-09)',
}

# experiments whose params.csv is built from these tables only (names in results/<name>/ or outputs/<name>/): their other
# summary tables are readings, not model variants (E120: part A's a1_ / a2_ / a3_summary.csv read other experiments'
# archives, b_stage_summary_*.csv reads part B's runs; variants.csv has one row per saved stage run)
PARAMS_TABLES = {
    'E120_bouton_stage_measured': ('variants.csv',),
    # E200: one row per saved PN table of step 1 (`--part variants`); its score and step tables are readings
    'E200_diagnostic_odors_pn_stage': ('variants.csv',),
    # E134: one row per saved step-3 run; its *_summary.csv tables (step 1's flies) are readings
    'E134_population_baseline': ('variants.csv',),
    # E135: one row per saved step-2 run; its score tables are readings
    'E135_antennal_lobe_dendrites': ('variants.csv',),
    # E136: one row per run its script wrote into the archive (`--part variants`, from each run's <tag>_run.json)
    'E136_stage_population_fit': ('measure_strength/variants.csv',),
    # E139: one row per run its script wrote into the archive (`--part variants`: read/, fit_<arm>/, extended/)
    'E139_normalization_ladder': ('variants.csv',),
    # E141: one row per run its script wrote into the archive (`--part variants`: read/, extended/)
    'E141_kckc_rise_forms': ('variants.csv',),
    # E142: one row per step-1 run its script wrote into the archive (`--part variants`); step 0 runs no model
    'E142_dendrite_bouton_step': ('step1_variants.csv',),
    # E144: one row per read its script wrote into the archive (`--part variants`: read/)
    'E144_a1_malecns_calyces': ('variants.csv',),
    # E145: one row per run its script wrote into the archive (`--part variants`: <cell>/fit_A1/, <cell>/read/, the
    # control's X/fit_A1_perm*/)
    'E145_stage_fit_replication': ('variants.csv',),
    # E147: one row per read its runner wrote into the archive (`--part variants`: step1/, step2/, step6a/)
    'E147_megamat_input_flies': ('variants.csv',),
    # E149: one row per run its runner wrote into the archive (`--part variants`: identity/, step<k>/, step2's extended/)
    'E149_two_view_picks': ('variants.csv',),
    # E150: one row per run its runner wrote into the archive (`--part variants`: step5/, step6/, step7/)
    'E150_heldout_panels_calyx': ('variants.csv',),
    # E151: one row per run its runner wrote into the archive (`--part variants`: step6/, step7/)
    'E151_validation2_other_flies': ('variants.csv',),
    # E158: one row per run its runner (experiments/E158_calyx_grid_reads.py, `--part variants`) wrote into the archive
    # (grid/, own_glomeruli/, model_flies/)
    'E158_calyx_released_panels': ('variants.csv',),
    # E161: one row per read its script wrote into the archive (`--part variants`: read/); its reads_*.csv and score_*.csv
    # tables are the reads' records and readings
    'E161_kc_specific_gains': ('variants.csv',),
    # E162: one row per read its script wrote into the archive (`--part variants`: read/); its reads_*.csv and score_*.csv
    # tables are the reads' records and readings
    'E162_local_apl': ('variants.csv',),
    # E163: one row per run its script wrote into the archive (`--part variants`: read/, part I's base runs and the
    # threshold arms' runs read with the claws after the threshold included); its reads_*.csv and score_*.csv tables are
    # the reads' records and readings
    'E163_claw_forms': ('variants.csv',),
    # E164: one row per read its script wrote into the archive (`--part variants`: read/); its reads_*.csv and score_*.csv
    # tables are the reads' records and readings
    'E164_apl_evenness_stages': ('variants.csv',),
    # E166: one row per read its script wrote into the archive (`--part variants`: read/); its reads_*.csv and score_*.csv
    # tables are the reads' records and readings
    'E166_fits_model_flies': ('variants.csv',),
    # E167: one row per read its script wrote into the archive (`--part variants`: read/); its reads_*.csv and score_*.csv
    # tables are the reads' records and readings
    'E167_calyx_neighbourhood_kckc': ('variants.csv',),
    # E171: one row per read its script wrote into the archive (`--part variants`: read/); its reads_*.csv and score_*.csv
    # tables are the reads' records and readings
    'E171_oracle_coresponders_stages': ('variants.csv',),
    # E170: one row per run its lanes wrote into the archive (`--part variants`: the fits' archived evaluations in
    # fit_<arm>/ and the reads in read/); its fit_history_*.csv, reads_*.csv and score_*.csv tables are records and
    # readings
    'E170_calyx_gains_fit': ('variants.csv',),
    # E174: one row per run its lanes wrote into the archive (`--part variants`: the reads in read/ and part C's runs on
    # E98's extended input in extended/); its reads_*.csv tables are the reads' records
    'E174_pn_gain_ladder': ('variants.csv',),
    # E175: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv and
    # score_*.csv tables are the reads' records and readings
    'E175_flies_pulse_stages': ('variants.csv',),
    # E176: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv and
    # score_*.csv tables are the reads' records and readings
    'E176_threshold_accommodation': ('variants.csv',),
    # E177: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv and
    # score_*.csv tables are the reads' records and readings
    'E177_bouton_depletion_pulses': ('variants.csv',),
    # E178: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv and
    # score_*.csv tables are the reads' records and readings
    'E178_additive_term_pulses': ('variants.csv',),
    # E180: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv and
    # score_*.csv tables are the reads' records and readings
    'E180_building_inhibition': ('variants.csv',),
    # E181: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv and
    # score_*.csv tables are the reads' records and readings
    'E181_bound_and_depletion_terms': ('variants.csv',),
    # E183: one row per read its lanes wrote into the archive (analyses/E183_writeup_tables.py: read/); its reads_*.csv,
    # score*.csv and step0/ tables are the reads' records and readings
    'E183_glomerulus_apl_screen': ('variants.csv',),
    # E184: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, score_*.csv,
    # solutions_*, sensitivity_* and writeup_*.csv tables are the reads' records and readings
    'E184_glomerulus_apl_fit': ('variants.csv',),
    # E185: one row per read its lane wrote into the archive (`--part variants`: read/); its reads_*.csv and score*
    # tables are the reads' records and readings
    'E185_glomerulus_apl_channels': ('variants.csv',),
    # E186: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, steady/ and
    # score_*.csv tables are the reads' records, the steady states and the readings
    'E186_apl_plasticity_rule': ('variants.csv',),
    # E187: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv and score*
    # tables are the reads' records and readings
    'E187_glomerulus_gains_local_apl': ('variants.csv',),
    # E188: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, score*,
    # gates.json and step0* tables are the reads' records and readings
    'E188_permuted_control_redrawn': ('variants.csv',),
    # E189: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, score*,
    # gates.json, step0* and writeup_views_all8.csv tables are the reads' records and readings
    'E189_bouton_draws_fall': ('variants.csv',),
    # E190: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, score*,
    # gates.json, fits.json, step0* and writeup_*.csv tables are the reads' records and readings
    'E190_glomerulus_apl_site_fits': ('variants.csv',),
    # E191: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, score*,
    # gates.json, step0*, identity_P3.json and writeup* tables are the reads' records and readings
    'E191_apl_output_maps': ('variants.csv',),
    # E192: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, score*,
    # gates.json, step0*, identity_P3.json, entries/ and writeup* tables are the reads' records and readings
    'E192_fitted_gains_panels': ('variants.csv',),
    # E193: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, fits.json,
    # step0*, identity_P3.json, profiles/ and entries/ are the reads' records and readings
    'E193_pooled_glomerulus_gains': ('variants.csv',),
    # E195: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, score*,
    # gates.json, step0* and identity_real.json are the reads' records and readings
    'E195_apl_drive_stages': ('variants.csv',),
    # E198: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, score*,
    # step0.json and identity_<digest>.* are the reads' records and readings
    'E198_pulse_bar_panels': ('variants.csv',),
    # E202: one row per read its lanes wrote into the archive (`--part variants`: read/); its reads_*.csv, calls_*.json,
    # points/, score*, step0* and identity_<digest>.* are the reads' records and readings
    'E202_pulse_stage_fit': ('variants.csv',),
    # E196: one row per read of step 2 (`--part variants`: read/); its reads_*.csv, step2.csv and writeup_*.csv are
    # the reads' records and readings, its windows_*.csv and inventory_*.csv the recordings'
    'E196_input_pulse_windows': ('variants.csv',),
    # E204: one row per read (`--part variants`: read/); its reads_*.csv, score.csv, window_errors.csv, placement.csv
    # and writeup_*.csv are the reads' records and readings
    'E204_dendrite_fall_levels': ('variants.csv',),
    # E205: one row per cell of step 1 and beside (`--part variants`, from the records alone); its step1_cells/,
    # beside_cells/, step1*.json and beside*.json are the cells' readings
    'E205_pn_stage_fall': ('variants.csv',),
    # E206: one row per sized term read at step 1 (`--part variants`, from the records alone); its step0*,
    # step1_cells/, step1*, writeup_* and the lock are the readings
    'E206_fall_by_glomerulus': ('variants.csv',),
    # E207: one row per read of amendment a1's step 2 (experiments/E207_a1_reads.py, `--part variants`: a1_reads/); E207's
    # own rungs had no read, and its other tables and a1's are the fits' readings
    'E207_antennal_lobe_sensitivity': ('a1/variants.csv',),
}

# experiments whose archive holds no KC matrices, or other files the README's general text does not describe: a
# paragraph the README gives after that text
README_NOTES = {
    'E200_diagnostic_odors_pn_stage': (
        'No KC was run: the model outputs are the PN stage alone (E135\'s PNStage: olfsysm\'s ORN, LN and PN layers). '
        '`step1/<tag>.parquet` holds one table per setting and pulse (the stage\'s glomeruli x the 41 stimuli, '
        'megamat\'s 17 and the 24 diagnostics; PN rates in Hz after the pulse\'s reading), `fly_<f>_<pulse>` and '
        '`flyB_<f>_<pulse>` the nine model flies at the family\'s setting with inputs (A) and (B). params.csv has one '
        'row per table (tag = the file name), every parameter of its stage as an absolute value.'),
    'E196_input_pulse_windows': (
        'Step 2\'s 18 reads in read/ (tag <base>_<window>_megamat_<wiring>, or A1_imposed_<window>_megamat_<wiring> '
        'for E142\'s imposed arm; the base A1 (the fitted model) or F (the unrefitted family), the window record, early '
        'or late, the wiring real or M1), in E134\'s step-3 layout with <tag>_orn.parquet (the ORN input the read was '
        'given) and, for the imposed arm, <tag>_pn_table.parquet (the PN rates imposed). The window inputs were made '
        'from data/megamat_orn_pn_windows/window_tables.csv (step 1\'s tables from Tom\'s ORN and PN-dendrite '
        'recordings); no trace is copied here, and the recordings\' timing caches are left out. params.csv has one row '
        'per read, every parameter as an absolute value with APL on and off.'),
    'E204_dendrite_fall_levels': (
        'The 32 reads in read/ (tag <arm>_<base>_<window>_megamat_<wiring>; the arm T (the dendrite tables), L (the '
        'fitted line) or the shapes scaling, subtraction and dose; the base A1 (the fitted model) or F (the unrefitted '
        'family); the window record, early, late, or route for amendment a1\'s two route reads; the wiring real or '
        'M1), in E134\'s step-3 layout with <tag>_orn.parquet (the megamat ORN input of record, the same for every '
        'read) and <tag>_pn_table.parquet (the PN rates given by pn_rates). The dendrite tables were made from '
        'data/megamat_orn_pn_windows/window_tables.csv (E196\'s); no trace is copied here. The shapes are read '
        'against arm L\'s record read at A1. params.csv has one row per read, every parameter as an absolute value '
        'with APL on and off, with the PN stage\'s global parameters and arm L\'s line.'),
    'E205_pn_stage_fall': (
        'No KC was run and no PN-rate table was saved: every run is the PN stage alone (E180\'s step-0 port of '
        'olfsysm\'s ORN, LN and PN layers at megamat\'s 3 s pulse, with a term), read as the PN dendrites and as the '
        'boutons, and its readings are records in results/E205_pn_stage_fall/ (step1_cells/<cell>.json, '
        'beside_cells/<group>.<cell key>.json, step1.json, beside.json, the lock lock.json). This folder holds the '
        'run logs and params.csv, one row per cell (tag = the cell\'s name), with its antennal lobe\'s PN '
        'normalization, the term, its time constant and its sizes as absolute values; with the lock and the code at '
        'the commit in provenance.json they make every reading again.'),
    'E206_fall_by_glomerulus': (
        'No KC was run and no PN-rate table was saved: step 0 reads the recordings only (the shared directory\'s '
        'data/megamat_orn_pn_windows/), and every run of step 1 is the PN stage alone (E205\'s port of olfsysm\'s ORN, '
        'LN and PN layers at megamat\'s 3 s pulse, with E205\'s subtraction given a size per glomerulus), read as the '
        'PN dendrites and as the boutons. Its readings are records in results/E206_fall_by_glomerulus/ '
        '(step1_cells/<cell>.json, step1.json, step0.json, writeup_*.csv, the lock lock.json). This folder holds hal\'s '
        'step-1 logs (one a cell, and the launcher\'s) and params.csv, one row per sized term (tag '
        '<cell>.<reading>: E205\'s one-size cell, the dendrites\' profile, the terminals\' profile, each with the '
        'draft rule\'s beta beside, and the 20 deals), with its antennal lobe\'s PN normalization, the subtraction, '
        'its time constant, s and beta, and the sizes on the 28 glomeruli as absolute values; with the lock and the '
        'code at the commit in provenance.json they make every reading again.'),
}

# experiments whose step folders repeat their files' names: per folder pattern (fnmatch on the file's folder under
# outputs/<name>/), the prefix put before the file's name in the archive, '{0}', '{1}', ... the folder's path parts,
# so that each variant's name is unique (E102: B/<step>/<wiring>_held_on_... in every step's folder)
FOLDER_PREFIXES = {
    'E102_antennal_lobe_normalization': (('B/*', 'B_{1}_'), ('D/runs/B/*', 'D_{3}_'), ('E/B/*', 'E_{2}_'),
                                         ('H/B/*', 'H_{2}_')),
}
# per experiment, the paths under outputs/<name>/ never copied (as --exclude, which adds to them): E102's start checks
# (one evaluation of E10 each, in a scratch folder whose file names are the refits'), the refits' 16-odor copies under
# D/runs (E10's own outputs are archived at the top) and the references part E's score copies beside its points
DEFAULT_EXCLUDE = {
    'E102_antennal_lobe_normalization': ('D/start_check', 'D/runs/B/*/*_held_*', 'E/B/*/unchanged_none_*',
                                         'E/B/*/refit_D_*', 'E/B/*/E95_f1_*'),
    # E97: part B's per-point claims (lane bookkeeping) and the scoring caches
    'E97_glomerulus_claw_shares': ('claims', 'distances_cache.pkl', 'coresponse_cache.pkl'),
    # E196: the recordings' timing caches (frame and valve times from ThorSync, step 0's), not model outputs
    'E196_input_pulse_windows': ('timing',),
}
# experiments whose script writes its runs into the archive folder itself, from every host that ran them, so that no
# host's outputs/<name>/ holds them all: nothing is copied; params.csv, the provenance files (at their paths under
# results/<name>/), the folder's README and the index row are written from what the archive holds
IN_PLACE = {
    'E136_stage_population_fit': ('each fit\'s archived evaluations in measure_<name>/fit_<arm>/ (tag '
                                  '<arm>_e<eval>_<wiring>), every read in measure_<name>/read/ (tag <arm>_<panel>_<wiring>)'),
    'E139_normalization_ladder': ('every read in read/ (tag <variant>_<panel>_<wiring>), step 3\'s best evaluation in '
                                  'fit_<arm>/ (tag <arm>_e<eval>_<wiring>) and the beside step\'s runs in '
                                  'extended/<variant>/B/<step>/ (E102\'s part-B layout: tag <wiring>, unique with its subdir)'),
    'E141_kckc_rise_forms': ('every read in read/ (tag <variant>_<panel>_<wiring>) and the beside step\'s runs in '
                             'extended/<variant>/B/<step>/ (E102\'s part-B layout: tag <wiring>, unique with its subdir)'),
    'E142_dendrite_bouton_step': 'every step-1 run in step1/ (tag <panel>_<arm>_<wiring>)',
    'E144_a1_malecns_calyces': ('every read in read/ (tag <calyx>_<setting>_<panel>_<wiring>; the calyx H, L or R, the '
                                'wiring real or a within-type claw permutation P1 to P3)'),
    'E145_stage_fit_replication': ('per cell (X, F, W) its fit\'s archived evaluations in <cell>/fit_A1/ (tag '
                                   'A1_e<eval>_<wiring>, unique with its subdir) and its reads in <cell>/read/ (tag '
                                   '<cell>_A1_<panel>_<wiring>); the four-factor control\'s evaluations in X/fit_A1_perm*/'),
    'E147_megamat_input_flies': ('every read in step<step>/<setting>/<wiring>/<fly>/ (tag <setting>_<panel>_<fly>_<wiring>; '
                                 'the setting family, A1, their free readings familyfree and A1free, or step 6a\'s '
                                 'familymeas and familyperm; the fly one of the nine megamat ORN flies, f0 to f8)'),
    'E149_two_view_picks': ('every read in step<k>/<pick>/<panel>/<wiring>/ (tag <pick>_<panel>_<wiring>; the pick '
                            '<cell>e<eval>, a saved evaluation of one megamat fit), step 2\'s extended runs in '
                            'step2/<pick>/extended/B/<step>/ (E102\'s part-B layout: tag <wiring>, unique with its subdir) '
                            'and the identity runs in identity/<pick>/ (tag identity_<pick>_<wiring>)'),
    'E150_heldout_panels_calyx': ('every read in step<k>/<setting>/<input>/<wiring>/<fly>/ (tag '
                                  '<setting>_<input>_<fly>_<wiring>; the setting family, A1, F1000 or K1000, the '
                                  'input validation2 or mixtures, the fly one of its ORN input flies f0, f1, ... '
                                  'or zero for step 5\'s identity runs)'),
    'E151_validation2_other_flies': ('every read in step<k>/<setting>/validation2/<wiring>/<fly>/ (tag '
                                     '<setting>_validation2_<fly>_<wiring>; the setting B, D1.8, D5.8, S, N or G at '
                                     'pn_inhadd 1000, the fly one of validation2\'s ORN input flies f0 to f5, or zero '
                                     'for step 6\'s identity runs)'),
    'E158_calyx_released_panels': ('every read in <part>/read/: the grid\'s in grid/ (tag <cell>_<panel>_<wiring>; the '
                                   'cell a<pn_inhadd>_k<KC-KC factor>_b<APL->bouton factor>), step 2\'s in '
                                   'own_glomeruli/ (tag own_<setting>_<input>_<variant>_<wiring>; the setting family or A1, '
                                   'the variant zero, measured or perm1) and step 5\'s in model_flies/ (tag '
                                   'fly_<cell>_<input>_<fly>_<wiring>; the fly one of the panel\'s ORN input flies f0, f1, '
                                   '... or zero for the identity runs)'),
    'E161_kc_specific_gains': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm K0, KP1, KP2, B1, B2, T1, T2, '
                               'T3, H1, H2, D1, D2 or DL, the panel megamat, validation2, mixtures or apl16, the wiring '
                               'real, P1 to P4 or M1 to M3), each with <tag>_factors.parquet (every KC\'s breadth, '
                               'weights to and from APL and threshold factor); the APL-off runs behind the breadths and '
                               'the drives over the odors on hand stay in results/E161_kc_specific_gains/onhand/ and '
                               'prepass/'),
    'E162_local_apl': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm U0, U0.3, U1, U3 or Umax, the APL '
                       'units\' coupling, with the hemibrain\'s unit tables, or U0_perm1, U1_perm1, U0_perm2 or U1_perm2, '
                       'permuted units, on the hemibrain wiring only; the panel megamat, validation2, mixtures or apl16, '
                       'the wiring real, P3, P4, M2 or M3), each with <tag>_units.json (the unit tables\' summary) and '
                       '<tag>_unit_potentials.parquet (each unit\'s potential by odor and window); the identities and the '
                       'builder check are records in results/E162_local_apl/ (identity_<wiring>.json, '
                       'builder_check.json), with no runs saved'),
    'E163_claw_forms': ('every read in read/ (tag <arm>_<base>_<panel>_<wiring>; the arm C1 or C2, a per-claw threshold, '
                        'G1, G2a or G2b, a glomerulus gain, or B, part I\'s base through the arms\' path; the base fam, '
                        'the unrefitted family, or inhadd314, its calyx at the additive term 314 of the antennal lobe\'s '
                        'normalization; the panel megamat, validation2, mixtures or apl16, the wiring real, P1 to P4 or M1 '
                        'to M3), each with <tag>_factors.parquet (every KC\'s type, claws and threshold after the hold); '
                        'beside the APL16 reads <tag>_extended_<on|acute_off>_<responses|spike_counts>.parquet (the KCs '
                        'at a low concentration, E98\'s extended input), beside the threshold arms\' megamat reads '
                        '<tag>_clawafter (the claws read after the threshold); the identities are records in '
                        'results/E163_claw_forms/identity_<wiring>.json'),
    'E164_apl_evenness_stages': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm Q1, Q2, Q3, X1, X2 or R3, APL\'s '
                                 'weights evened or taken from all its counted synapses on a KC, QP1 or QP2, the counted '
                                 'claw weights exchanged among KCs of one type and claw number, or D1L, E161\'s D1 with the '
                                 'drive leaving the read panel\'s odors out; the panel megamat, validation2, mixtures or '
                                 'apl16, the wiring real, P1 to P4 or M1 to M3), each with <tag>_factors.parquet (every '
                                 'KC\'s type, claws, claw-count group, counts, weights to and from APL, threshold factor '
                                 'and threshold); the identities are records in '
                                 'results/E164_apl_evenness_stages/identity_<wiring>.json, D1L\'s breadths in its '
                                 'prepass/'),
    'E166_fits_model_flies': ('every read in read/<fit>/<wiring>/<fly>/ (tag <fit>_megamat_<fly>_<wiring>; the fit F, '
                              'E145\'s fit against the other flies, read on P3, P4, M2 and M3, or W, its fit on the '
                              'other wirings, read on real, P1, P2 and M1, each at its classed point; the fly one of the '
                              'nine megamat ORN flies f0 to f8, E147\'s input flies), with every stage saved; the '
                              'identities are records in results/E166_fits_model_flies/identity/, their runs local'),
    'E167_calyx_neighbourhood_kckc': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm DA<draw>-<dose>, the '
                                      'hemibrain\'s KC-KC matrix drawn by claw distance alone, ZP<draw>-<dose>, its '
                                      'senders permuted within zone cell and KC type, or <calyx>-KD-<dose> / '
                                      '<calyx>-KS-<dose>, a male calyx (L or R) given the hemibrain\'s density or its '
                                      'shares by pair of KC types; the dose D1, D1.8 or D5.8 of the calyx\'s own KC-KC '
                                      'scale; the panel megamat, validation2, mixtures or apl16; the wiring P3, P4, M2 or '
                                      'M3 on the hemibrain, real or P1 to P3 on a male calyx), with every stage saved; '
                                      'the built KC-KC matrices in matrices/<calyx>-<form>[<draw>].parquet, copied from '
                                      'hal\'s outputs/E167_calyx_neighbourhood_kckc/matrices/ at the write-up (the '
                                      'columns saved as strings: cast back to int64, each matrix\'s E77 frame_sha256 is '
                                      'the lock\'s; H-NN0 is step 0\'s nearest-neighbour matrix, used in no read); the '
                                      'identities are records in '
                                      'results/E167_calyx_neighbourhood_kckc/identity/'),
    'E171_oracle_coresponders_stages': ('every read in read/ (tag <arm>_x<dose>_<panel>_<wiring>; the arm <base>-<set>, '
                                        'the APL->KC weights of a set of KCs multiplied by the dose: the base F, the '
                                        'unrefitted family, K, the family without its breadth weighting of APL (E161\'s '
                                        'K0), S, the family\'s calyx at the additive term 1000 of the antennal lobe\'s '
                                        'normalization, or A1, the fit of all megamat stages; the set N, KCs at four or '
                                        'more megamat odors with APL on, X, the broadest KCs without APL that hold half '
                                        'of the co-responses, R1 or R2, draws outside N, or V, N\'s rule on validation2; '
                                        'F-Ne14 is F-N without the fill of zero-count claws, F-Nsum F-N rescaled to the '
                                        'base\'s summed weight; the dose x2 to x1000; the panel megamat, validation2, '
                                        'mixtures or apl16; the wiring real, P1 to P4 or M1 to M3), with every stage '
                                        'saved and <tag>_factors.parquet (every KC\'s type, claws, set, counts, weights '
                                        'to and from APL, breadth and threshold); the sets are in the lock '
                                        '(results/E171_oracle_coresponders_stages/lock.json), the identities are '
                                        'records in results/E171_oracle_coresponders_stages/identity_real.json; '
                                        'logs/ holds hal\'s lane logs, copied at the write-up (disco\'s stays on '
                                        'disco)'),
    'E170_calyx_gains_fit': ('each fit\'s archived evaluations in fit_<arm>/ (tag <arm>_e<eval>_<wiring>; the arm '
                             'E170con, the constrained fit (its lowest excess, evaluation 154), E170twin, the twin under '
                             'strength alone (its classed point, evaluation 142, and its lowest excess, 20), or E170perm, '
                             'the control on odor-permuted flies (its best, 158, and its lowest excess, 90); the S wirings '
                             'real, P1, P2, M1), and every read in read/ (tag <point>_<panel>_<wiring>: the twin\'s point '
                             'on megamat on T and on validation2, the mixtures and the APL16 input on all eight wirings, '
                             'the control\'s best on megamat on T, the start at the APL16 input; a megamat read with a '
                             'per-claw threshold also as <tag>_clawafter, its claws read after the threshold); the model '
                             'is the family at the antennal lobe\'s additive term 1000 with the five coordinates in each '
                             'run.json; every other evaluation\'s stages stay on the host that ran it (viki, disco)'),
    'E174_pn_gain_ladder': ('every read in read/ (tag <variant>_<panel>_<wiring>; the variant <calyx>_a<term>_g<gain>[_r'
                            '<ratio>]: the calyx F, the family\'s, or BK, the fitted model\'s (E136\'s A1: APL->bouton '
                            'x0.155, KC-KC x3.24), the additive term of the antennal lobe\'s normalization at the PN '
                            'stage (1000, 3141 or 10000), the PN gain on the scale of E77\'s inhsc_for (0p36, 1, 2p4 or '
                            '6), and the hold\'s APL-off / APL-on ratio (r1p6, r2p9; none: the wiring\'s own); A1_r1p6 '
                            'and A1_r2p9 are the fitted model at a ratio; the panel megamat, validation2, mixtures or '
                            'apl16; the wiring real, P1 to P4 or M1 to M3), with every stage saved; part C\'s runs on '
                            'E98\'s extended input in extended/<variant>/B/inhadd1000/ (<wiring>_point.json is the '
                            'run\'s record of its hold); the cells on record (the family\'s calyx at 1000 and 3141 at x1, '
                            'E139\'s, and the fitted calyx at 1000 at x1, E158\'s grid cell a1000_k3p24_b0p155) are in '
                            'their own experiments\' archives; the definitions are in the lock '
                            '(results/E174_pn_gain_ladder/lock.json), the identities are records in '
                            'results/E174_pn_gain_ladder/identity.json; the reads were made on olfsysm b1e89d7 (hal, '
                            'and viki\'s first nine) and cde8ac3 with the accommodation option off (viki since '
                            '2026-12-10 22:10)'),
    'E175_flies_pulse_stages': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm a base, family (the '
                                'unrefitted family), calyx1000 (the family\'s calyx at the additive term 1000) or '
                                'fitted (E136\'s A1 at its classed point), or a base with an adaptation, -dep0.01 / '
                                '-dep0.03 (bouton depletion at release probability 0.01 / 0.03, recovery over 1 s) or '
                                '-ceil3 (the firing ceiling, its adaptation over 3 s); the panel megamat at 3 s, apl16 '
                                'at 2 s, validation2 or mixtures at 3 s; the wiring real, P1 to P4 or M1 to M3), with '
                                'every stage saved over each named window as <tag>_<condition>_<stage>_<window>_win'
                                '.parquet (the windows and the record in each run.json) and the spike times as '
                                '<tag>_<condition>_spike_times.parquet; the definitions are in the lock '
                                '(results/E175_flies_pulse_stages/lock.json), the identities are records in '
                                'results/E175_flies_pulse_stages/identity.csv'),
    'E176_threshold_accommodation': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm a base of E175\'s, family '
                                     '(the unrefitted family) or calyx1000 (the family\'s calyx at the additive term '
                                     '1000), with threshold accommodation in the KCs, -a<tau in ms><h|t> (the ladder\'s '
                                     'k at which the largest count halves or falls to a tenth, at 50, 150 or 500 ms; '
                                     'kc_accom_k and kc_accom_tau in params.csv), -kk0 with KC-KC at zero, -p05 at the '
                                     '0.5 s pulse, or fitted (E136\'s A1 at its classed point); the panel megamat at 3 s, '
                                     'apl16 at 2 s, validation2 or mixtures at 3 s; the wiring real, P1 to P4 or M1 to M3), '
                                     'in E175\'s layout (every stage over each named window, the spike times); the '
                                     'definitions are in the lock (results/E176_threshold_accommodation/lock.json), the '
                                     'identities are records in results/E176_threshold_accommodation/identity_<code '
                                     'state>.json; olfsysm cde8ac3'),
    'E177_bouton_depletion_pulses': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm a base of E175\'s, '
                                     'calyx1000 (the family\'s calyx at the additive term 1000) or fitted (E136\'s A1 at '
                                     'its classed point), with bouton depletion -dep0.01 / -dep0.03 (the steady state, '
                                     'release probability x recovery; bouton_ves_p and bouton_tau_r in params.csv), -r3 '
                                     'with the recovery over 3 s instead of 1 s, -p05 at the 0.5 s pulse; calyx1000-p05 '
                                     'is the calyx at 1000 without depletion at the 0.5 s pulse; the panel megamat at 3 s, '
                                     'apl16 at 2 s, validation2 or mixtures at 3 s, every panel at 0.5 s for -p05; the '
                                     'wiring real, P1 to P4 or M1 to M3), in E175\'s layout (every stage over each named '
                                     'window, the boutons\' pre-odor output, the spike times); the arms at the calyx at '
                                     '1000 at the flies\' pulses on megamat and the APL16 input are E175\'s reads, in '
                                     'E175\'s archive; the definitions are in the lock '
                                     '(results/E177_bouton_depletion_pulses/lock.json), the identities are records in '
                                     'results/E177_bouton_depletion_pulses/identity_<code state>.json; olfsysm cde8ac3'),
    'E178_additive_term_pulses': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm one of E174\'s cells with '
                                  '\'-\' for \'_\', F-a<term>-g<gain> on the family\'s calyx factors or BK-a<term>-'
                                  'g<gain> on the fitted model\'s two factors (APL->bouton x0.155, KC-KC x3.24), at '
                                  'the antennal lobe\'s additive term 3141 or 10000 and the PN gain x0.36 or x1, read '
                                  'on E175\'s runner at the flies\' pulse; the panel megamat at 3 s, apl16 at 2 s, '
                                  'validation2 or mixtures at 3 s; the wiring real, P1 to P4 or M1 to M3), in E175\'s '
                                  'layout (every stage over each named window as <tag>_<condition>_<stage>_<window>'
                                  '_win.parquet, the spike times as <tag>_<condition>_spike_times.parquet); the '
                                  'definitions are in the lock (results/E178_additive_term_pulses/lock.json), the '
                                  'identities are records in results/E178_additive_term_pulses/identity_<code '
                                  'digest>.json'),
    'E180_building_inhibition': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm a base of E175\'s, family '
                                 '(the unrefitted family) or fitted (E136\'s A1 at its classed point), with APL\'s time '
                                 'constant slowed, -taum1 / -taum3 (apl_taum 1 s / 3 s for olfsysm\'s 0.05 s; apl_taum in '
                                 'params.csv), both response rates held again; the panel megamat at 3 s or apl16 at 2 s; '
                                 'the wiring P3, P4, M2 or M3), in E175\'s layout (every stage over each named window, '
                                 'APL\'s activity by window, the spike times); the bases\' reads are E175\'s, in E175\'s '
                                 'archive; step 0 (experiments/E180_step0.py) ran no mushroom-body simulation and saved '
                                 'no run; the definitions are in the lock (results/E180_building_inhibition/lock.json), '
                                 'the identities are records in results/E180_building_inhibition/identity_<code '
                                 'digest>.json; olfsysm cde8ac3'),
    'E181_bound_and_depletion_terms': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm a base, fitted '
                                       '(E136\'s A1 at its classed point) or BK-a3141-g1 (E174\'s cell BK_a3141_g1, '
                                       'the fitted model\'s calyx at the additive term 3141, E178\'s arm), with '
                                       'bouton depletion -dep0.01 / -dep0.02 / -dep0.03 (release probability over '
                                       'a recovery of 1 s) or -dep0.01-r0.2 (0.05 over 0.2 s; bouton_ves_p and '
                                       'bouton_tau_r in params.csv) and / or a bound, -ceil3 (E175\'s firing ceiling: '
                                       'kc_refractory_period, kc_adapt_inc, kc_adapt_tau) or -a500t (E176\'s '
                                       'threshold accommodation: kc_accom_k, kc_accom_tau), -p05 at the 0.5 s '
                                       'pulse; the panel megamat at 3 s, apl16 at 2 s, validation2 or mixtures at '
                                       '3 s; the wiring real, P1 to P4 or M1 to M3), in E175\'s layout (every stage '
                                       'over each named window, the spike times); the definitions are in the lock '
                                       '(results/E181_bound_and_depletion_terms/lock.json), the identities are '
                                       'records in results/E181_bound_and_depletion_terms/identity_<code '
                                       'digest>.json'),
    'E183_glomerulus_apl_screen': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm <base>-<profile>-<site>-'
                                   '<dose>: the base F, the unrefitted family, or K, the family without its breadth '
                                   'weighting (E161\'s K0); the profile B (the breadth rebuilt from a KC\'s claws), C '
                                   '(megamat\'s co-responders\' glomeruli), Cr (C reversed), Cv (validation2\'s), R (the '
                                   'strength residual\'s), P (C permuted, a control), E (E14\'s eight), D (the eight most '
                                   'driven without megamat), X8a / X8b (random eights, controls) or BC (B with C); the '
                                   'site aplkc, aplclaw, aplbouton, boutonapl or kcapl; the dose d1 / d2 (a factor\'s 90th '
                                   'over 10th percentile 4 or 16), x2 / x4 (a set\'s factor) or raw; the panel megamat, '
                                   'or apl16 and validation2 for amendment a2; the wiring P3, P4, M2 or M3), in E134\'s '
                                   'step-3 layout with <tag>_factors.parquet (per KC) and <tag>_boutons.parquet (per bouton); '
                                   'the profiles are in results/E183_glomerulus_apl_screen/profiles/, the definitions in '
                                   'its lock.json (amended a1 and a2), step 0\'s tables in step0/; the identities are '
                                   'records there (identity_P3.json, identity_apl16_P3.json, '
                                   'identity_validation2_P3.json)'),
    'E184_glomerulus_apl_fit': ('every read in read/ (tag <base>-<profile>_<panel>_<wiring>; the base F, the '
                                'unrefitted family, or A1, the fit of all megamat stages; the profile '
                                'E184m-aplbouton-<glomerulus>-x2 or -x0p5, the map\'s one glomerulus at APL->bouton x2 '
                                'or x1/2, or E184p-aplbouton-<solution>-x<multiple>, a solution (ridge, structured, '
                                'sparse, constrained), an odor-permuted control (permA, permB), a label draw (label1, '
                                'label2) or an odor fold (fold0 to fold3) at a multiple of its scores (x0p5, x1, x1p5, '
                                'x2); the panel megamat, validation2, mixtures or apl16; the wiring real, P1 to P4 or M1 '
                                'to M3), in E183\'s runner\'s layout with <tag>_factors.parquet (per KC) and '
                                '<tag>_boutons.parquet (every bouton\'s glomerulus and its APL->bouton and bouton->APL '
                                'weights, the read\'s and the base\'s); the profiles are in '
                                'results/E184_glomerulus_apl_fit/profiles/, the definitions in its lock.json'),
    'E185_glomerulus_apl_channels': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm ch-<matrix>-b<beta x '
                                     '100>, APL as 54 units, one per glomerulus, each claw and bouton inhibited by its '
                                     'own glomerulus\'s unit and driving the units by (1 - beta) equal shares plus '
                                     'beta times a row of the pair matrix: own (the identity), coact (co-activity over '
                                     'the 27 stimuli megamat leaves out), prox (bouton territories over the hemibrain\'s '
                                     '529 APL arbor units) or coactperm1 / coactperm2 (coact with its labels permuted); '
                                     'the panel megamat; the wiring P3, P4, M2 or M3), each with <tag>_units.json (the '
                                     'unit tables\' summary) and <tag>_unit_potentials.parquet (each unit\'s potential); '
                                     'the pair matrices are in the lock (results/E185_glomerulus_apl_channels/'
                                     'lock.json), part I and the builder check are records there (identity_P3.json, '
                                     'builder_check.json), with no runs saved'),
    'E186_apl_plasticity_rule': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm G-A, G-B, V-A or V-B, a '
                                 'plasticity rule\'s steady state over the APL16 input (A) or the odors on hand (B), '
                                 'Gf-A to Vf-B the same from the family\'s factors, G-BL, V-BL, N1-BL or N2-BL with the '
                                 'read panel\'s stimuli left out, N1-A to N2-B the drive\'s form at exponent 1 or 2, '
                                 'C100, C10 or X1 the range controls, F, N0-A or CL part I\'s identities; the panel '
                                 'megamat, validation2, mixtures or apl16, the wiring real, P1 to P4 or M1 to M3), each '
                                 'with <tag>_factors.parquet (every KC\'s factor on its counted APL->KC weights, the '
                                 'family\'s, its breadth and threshold after the hold); the steady states (every KC\'s '
                                 'factor, the passes\' traces) are records in results/E186_apl_plasticity_rule/steady/, '
                                 'the definitions in its lock.json'),
    'E187_glomerulus_gains_local_apl': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm <context>-<profile>-'
                                        '<site>-<dose>: the context L0 (APL as the 529 units of Pratyush\'s segmentation '
                                        'of the hemibrain\'s APL arbor, uncoupled: E162\'s U0), G (one APL unit per '
                                        'glomerulus, each driven by and inhibiting its own glomerulus\'s boutons and '
                                        'claws: E185\'s own channel at beta 1) or one (the single APL); the profile C '
                                        '(megamat\'s co-responders\' glomeruli, E183\'s), Cr (C reversed), E (E14\'s '
                                        'eight) or Pr (P reversed, P being C permuted: a control); the site aplbouton, '
                                        'boutonapl or kcapl; the dose d1 (a factor\'s 90th over 10th percentile 4) or x2 '
                                        '(the set\'s factor); the panel megamat; the wiring P3, P4, M2, M3 or real), in '
                                        'E134\'s step-3 layout with <tag>_factors.parquet (per KC) and '
                                        '<tag>_boutons.parquet (per bouton), and in L0 and G <tag>_units.json (the unit '
                                        'tables\' summary) and <tag>_unit_potentials.parquet (each unit\'s potential); '
                                        'the contexts\' bases are E162\'s and E185\'s saved reads, in their archives; the '
                                        'profiles are E183\'s (results/E183_glomerulus_apl_screen/profiles/), the '
                                        'definitions in results/E187_glomerulus_gains_local_apl/lock.json, part I a '
                                        'record there (identity_P3.json), with no runs saved'),
    'E188_permuted_control_redrawn': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm <context>-<profile>-'
                                      '<site>-<dose>: the context F (the single APL, the unrefitted family), L0 '
                                      '(APL as the 529 units of Pratyush\'s segmentation of the hemibrain\'s APL '
                                      'arbor, uncoupled: E187\'s L0) or G (one APL unit per glomerulus: E187\'s G); '
                                      'the profile C (megamat\'s co-responders\' glomeruli, E183\'s) or a draw P1 to '
                                      'P5 (C\'s values permuted among the 36 driven glomeruli, seeds 2026121501 to '
                                      '2026121505), with r for the profile reversed; the site aplkc, kcapl or '
                                      'aplbouton; the dose d1 or d2 (a factor\'s 90th over 10th percentile 4 or 16); '
                                      'the panel megamat, validation2, mixtures or apl16; the wiring real, P1 to P4 '
                                      'or M1 to M3), in E134\'s step-3 layout with <tag>_factors.parquet (per KC), '
                                      '<tag>_boutons.parquet (per bouton) and <tag>_units.json, and in L0 and G '
                                      '<tag>_unit_potentials.parquet (each unit\'s potential); the arms of record '
                                      'on megamat on T are E183\'s and E187\'s reads, in their archives; the draws\' '
                                      'files are in results/E188_permuted_control_redrawn/profiles/, the definitions '
                                      'in its lock.json, part I a record there (identity_P3.json), with no runs '
                                      'saved'),
    'E189_bouton_draws_fall': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm <base>-<profile>-aplbouton-'
                               '<dose>: the base F (the unrefitted family, E139\'s hold of record: one factor on '
                               'APL->KC, KC->APL and bouton->APL) or Fb (the family held at the boutons: one factor on '
                               'the APL->bouton scale alone); the profile a draw P1 to P5 (E188\'s: C\'s values '
                               'permuted among the 36 driven glomeruli, seeds 2026121501 to 2026121505), C '
                               '(megamat\'s co-responders\' glomeruli, E183\'s), D (E184\'s drive profile), or the '
                               'counted APL->bouton weights per bouton evened (Ev), sharpened (Sh) or dealt to other '
                               'glomeruli (K1, K2: seeds 2026121601 and 2026121602), with r for the profile reversed; '
                               'the dose d1 or d2 (a factor\'s 90th over 10th percentile 4 or 16) or raw (unscaled); '
                               'the panel megamat; the wiring real, P1 to P4 or M1 to M3), in E134\'s step-3 layout '
                               'with <tag>_factors.parquet (per KC), <tag>_boutons.parquet (per bouton) and '
                               '<tag>_units.json; P1 and P2 at dose 1 on T are E188\'s reads, in its archive, and the '
                               'arms of record E183\'s, E184\'s and E187\'s, in theirs; E189\'s own profile files are '
                               'in results/E189_bouton_draws_fall/profiles/, the definitions in its lock.json, part I a '
                               'record there (identity_P3.json), with no runs saved'),
    'E190_glomerulus_apl_site_fits': ('every read in read/ (tag <context>-<label>_<panel>_<wiring>; the context F (the '
                                      'single APL, the unrefitted family), L0 (APL as the 529 units of Pratyush\'s '
                                      'segmentation of the hemibrain\'s APL arbor, uncoupled: E187\'s L0), L1 (the same '
                                      'at coupling 1: E162\'s U1), G (one APL unit per glomerulus: E187\'s G), K0 (the '
                                      'family without its breadth weighting: E161\'s), A1 (the fitted model: E136\'s), '
                                      'or Z<partition> (amendment a2: APL as equal compartments of the arbor, H2, Q4, '
                                      'R3, C12, K64 or H1); the label base (the context with no gain), '
                                      'E190m-<site>-<glomerulus>-x2 (a map column), E190c-<site>-<kind> (a counted arm), '
                                      'E190z-<context>-z<site>-c<compartment>-x2 (a compartment-gain map column), '
                                      'E190f-<fit>-s<k>-<candidate>-x<size> (a fit\'s step), E190d-<fit>-f<i>-x<size> '
                                      '(an odor fold) or E190l-<point>-d<j> (a label draw); the panel megamat; the '
                                      'wiring real, P1 to P4 or M1 to M3), in E134\'s step-3 layout with '
                                      '<tag>_factors.parquet (per KC), <tag>_boutons.parquet (per bouton), '
                                      '<tag>_units.json and, in a local or compartment context, '
                                      '<tag>_unit_potentials.parquet (each unit\'s potential); every read\'s gains are '
                                      'its profile files in results/E190_glomerulus_apl_site_fits/profiles/ (sha256 in '
                                      'the read list), the fits\' steps in fits.json there, the definitions in its '
                                      'lock.json, part I a record there (identity_P3.json), with no runs saved'),
    'E191_apl_output_maps': ('every read in read/ (tag <context>-<arm>_<panel>_<wiring>; the context F (the single '
                             'APL, the unrefitted family), ZH2, ZR3, ZQ4, ZC12 or ZK64 (APL as E190 a2\'s equal '
                             'compartments of the arbor: the halves, the thirds from core to shell, the quadrants, their '
                             'twelve cells, 64 merged neighbourhoods), L0 (the 529 units of Pratyush\'s segmentation of '
                             'the hemibrain\'s APL arbor, uncoupled: E187\'s L0), L1 (the same at coupling 1), G (one APL '
                             'unit per glomerulus: E187\'s G), A1 (the fitted model: E136\'s), K0 (the family without its '
                             'breadth weighting: E161\'s) or K0L0 (K0 in L0\'s units); the arm <map>-<site>, the map D '
                             '(olfsysm\'s divisive gain), P2 or P4 (the reference times a^2 or a^4), H (a^4 with a ceiling '
                             'at twice the reference), S (saturating, ceiling twice the reference) or T67 (a release '
                             'threshold at 0.67 of the reference), with a a unit\'s potential over the reference, the '
                             'site c (APL->claw), b (APL->bouton) or cb (both), or base (the context with no map); the '
                             'panel megamat or apl16; the wiring real, P1 to P4 or M1 to M3), in E134\'s step-3 layout '
                             'with <tag>_factors.parquet (per KC), <tag>_boutons.parquet (per bouton), <tag>_units.json '
                             'and, in a local or compartment context, <tag>_unit_potentials.parquet (each unit\'s '
                             'potential); the contexts\' bases are E190\'s, E187\'s, E162\'s and E171\'s, in their archives, '
                             'but K0L0\'s, read here; '
                             'the definitions are in results/E191_apl_output_maps/lock.json, part I a record there '
                             '(identity_P3.json), with no runs saved'),
    'E192_fitted_gains_panels': ('every read in read/ (tag <context>-<label>_<panel>_<wiring>; part P: the context F '
                                 '(the unrefitted family) or A1 (the fitted model: E136\'s A1), the label one of E190\'s '
                                 'two points, E190f-joint-s3-free-x0p5 (J, 180 gains at five sites) or '
                                 'E190f-aplbouton-s2-free-x0p5 (B, 36 gains at APL->bouton), or their label draws '
                                 'E190l-<point>-d1 / -d2, the panel validation2, mixtures, apl16 or (A1 on S) megamat; '
                                 'part D: the context Fk1 or Fk0p5 (the family with APL\'s breadth weighting at '
                                 'exponent 1 or 0.5, its 2), A1k0 (the fitted model at exponent 0) or C3141k2 / C3141k0 '
                                 '(E174\'s cell BK_a3141_g1, the fitted model\'s calyx at the PN normalization\'s '
                                 'additive term 3141, at exponent 2 or 0), the arm base (linear APL) or D-c (olfsysm\'s '
                                 'divisive gain at the claws, E191\'s), the panel megamat; the wiring real, P1 to P4 or '
                                 'M1 to M3), in E134\'s step-3 layout with <tag>_factors.parquet (per KC), '
                                 '<tag>_boutons.parquet (per bouton) and <tag>_units.json; each read holds its start '
                                 'run\'s two response counts (the start in variants.csv); E190\'s megamat reads of the '
                                 'points and draws, the family\'s and the fitted model\'s saved runs and E174\'s cell are '
                                 'in their archives; the gains are E190\'s profile files in '
                                 'results/E190_glomerulus_apl_site_fits/profiles/ (sha256 in the read list), the '
                                 'definitions in results/E192_fitted_gains_panels/lock.json (amendment a1 appended), '
                                 'part I a record there (identity_P3.json), with no runs saved'),
    'E193_pooled_glomerulus_gains': ('every read in read/ (tag <context>-<label>_<panel>_<wiring>; the context F (the '
                                     'unrefitted family) with the label E193m-<site>-<glomerulus>-x2 (a map read: one '
                                     'glomerulus at x2 at APL->bouton or KC->APL), E193f-<fit>-s<k>-<candidate>-x<size> '
                                     '(a fit\'s point: Pb, Pk, Pbk on the three-panel loss, W-Pbk on megamat alone, '
                                     '<cell>-pA / -pB to odor-permuted flies) or E193d-<fit>-f<i>-x<size> (an odor '
                                     'fold); or the context Fk0p5 (the family with APL\'s breadth weighting at exponent '
                                     '0.5) with the arm base (linear APL) or D-c (olfsysm\'s divisive gain at the '
                                     'claws); or the context A1 (the fitted model, E136\'s) with a fit\'s point of '
                                     'record (a gated read); the panel megamat, validation2, apl16 or mixtures; the '
                                     'wiring real, P1 to P4 or M1 to M3), in E134\'s step-3 layout with '
                                     '<tag>_factors.parquet (per KC) and <tag>_boutons.parquet (per bouton); each read '
                                     'holds its base\'s two response counts on its own panel (the family\'s, or at A1 '
                                     'the fitted model\'s from its saved run on the panel; the start in variants.csv); '
                                     'the gains are the profile files in results/E193_pooled_glomerulus_gains/profiles/ '
                                     '(sha256 in the read list), the fits\' records fits.json, the definitions in '
                                     'results/E193_pooled_glomerulus_gains/lock.json (amendments p2 and p2b appended), '
                                     'part I a record there (identity_P3.json), with no runs saved'),
    'E195_apl_drive_stages': ('every read in read/ (tag <base>-<arm>_<panel>_<wiring>; the base F (the unrefitted '
                              'family) or A1 (the fitted model: E136\'s A1); the arm S (APL driven by the KCs\' spikes '
                              'alone: pn_claw_to_apl off, the bouton->APL scale at 0), Sb (the KCs\' spikes with the '
                              'boutons\' input: pn_claw_to_apl off) or C (the claws\' input alone: the bouton->APL scale '
                              'at 0); the panel megamat, apl16, validation2 or mixtures; the wiring real, P1 to P4 or M1 '
                              'to M3), in E134\'s step-3 layout with <tag>_factors.parquet (per KC) and '
                              '<tag>_boutons.parquet (per bouton); each read holds its base\'s two response counts on '
                              'its own panel (the start in variants.csv); the bases\' runs are E134\'s, E90\'s and '
                              'E136\'s, in their archives; the definitions in results/E195_apl_drive_stages/lock.json, '
                              'part I a record there (identity_real.json), with no runs saved'),
    'E198_pulse_bar_panels': ('every read in read/ (tag <arm>_<panel>_<wiring>; part B: the arm family-<fly> (the '
                              'unrefitted family with input fly f0 to f8\'s own ORN input, E147\'s reproducible '
                              'deviation; held as E147 held its model flies, from the wiring\'s fit to E134\'s held '
                              'targets) on megamat at the flies\' 3 s pulse on P3, P4, M2 and M3; part P: E181\'s arm '
                              'BK-a3141-g1-a500t (threshold accommodation, k 5.42 over 0.5 s, at the cell BK_a3141_g1) '
                              'by E181\'s step 2, megamat at 3 s and the APL16 input at 2 s on real, P1, P2 and M1, '
                              'validation2 and the mixtures at 3 s on all eight), in E175\'s layout (E134\'s step-3 '
                              'files, every named window as <tag>_<on|acute_off>_<stage>_<window>_win.parquet, the spike '
                              'times as <tag>_<on|acute_off>_spike_times.parquet); the definitions in '
                              'results/E198_pulse_bar_panels/lock.json, step I records there '
                              '(identity_<digest>.json and .csv), with no runs saved'),
    'E207_antennal_lobe_sensitivity': ('amendment a1\'s reads in a1_reads/ (tag megamat_<arm>_<wiring>; the arm base, the '
                                       'fitted model with nothing imposed, family-Wa, the PN rates of the kept weighting '
                                       'of the LN pool at the family\'s normalization on the 28 shared glomeruli, or '
                                       'family-Wa_perm, the same with the gains and weights of the 28 permuted; the wiring '
                                       'real or M1), in E134\'s step-3 layout with <tag>_pn_table.parquet (the PN rates '
                                       'imposed); params.csv\'s pn_terms (JSON) has each fold\'s normalization, ln_inhsc, '
                                       'power, scale, gains and weights as applied. E207\'s own rungs had no read'),
    'E202_pulse_stage_fit': ('every read in read/ (tag <arm>_<panel>_<wiring>; the arm fitp<k> the fit\'s call k at '
                             'megamat\'s 3 s pulse on real and M1, twinp<k>-p05 the twin\'s at 0.5 s, fitpt and twinpt '
                             'their best calls on T (and, on a fall, the held-out panels), -p05 at the half-second '
                             'pulse; E136\'s A1 at the point\'s four coordinates with the bouton depletion at its '
                             'release probability, recovery 1 s, both response rates held again at the pulse), in '
                             'E175\'s layout (E134\'s step-3 files, every named window, the spike times); the points in '
                             'results/E202_pulse_stage_fit/points/, the calls in calls_fit.json and calls_twin.json, '
                             'the definitions in lock.json, step I records there (identity_<digest>.json and .csv), '
                             'with no runs saved'),
}
# folders of outputs withheld from queue work (e.g. E97's withheld_2026-11-15/, built from connectome tables that queue
# work does not use; CLAUDE.md, "Connectome data"): never copied, at any depth
WITHHELD_PREFIX = 'withheld_'


def excluded(rel: str, exclude) -> bool:
    """Whether the path `rel` (relative to outputs/<name>/) is excluded: under a folder of withheld outputs
    (WITHHELD_PREFIX), equal to or under one of `exclude`, or matching one as a glob pattern."""
    if any(part.startswith(WITHHELD_PREFIX) for part in rel.split('/')[:-1]):
        return True
    return any(rel == x or rel.startswith(x.rstrip('/') + '/') or fnmatch.fnmatchcase(rel, x) for x in exclude)


def archive_rel(name: str, rel: Path) -> Path:
    """Where a file of outputs/<name>/ goes in the archive: `rel`, with FOLDER_PREFIXES' prefix for its folder put
    before its name when one applies."""
    folder = rel.parent.as_posix()
    for pattern, prefix in FOLDER_PREFIXES.get(name, ()):
        if fnmatch.fnmatchcase(folder, pattern):
            return rel.parent / (prefix.format(*rel.parent.parts) + rel.name)
    return rel


# condition names used in the output file names (longest first, so 'acute_off' wins over 'off')
CONDITIONS = ('homeo_full_off', 'homeo_data_off', 'acute_off', 'off', 'on')


def split_variant_condition(filename: str):
    """'<variant>_<condition>_spike_counts.parquet' -> (variant, condition); condition may
    contain underscores (acute_off), so it is matched against CONDITIONS."""
    stem = filename
    for suffix in ('_spike_counts.parquet', '_responses.parquet'):
        if stem.endswith(suffix):
            stem = stem[:-len(suffix)]
            break
    for c in CONDITIONS:
        if stem.endswith('_' + c):
            return stem[:-len(c) - 1], c
    return stem, ''


def ascii_only(name: str) -> None:
    if not name.isascii():
        raise ValueError(f'non-ASCII name: {name!r}')


def archive_experiment(name: str, host: str, params_only: bool = False, force_hand_built: bool = False,
                       exclude: tuple = ()) -> dict:
    """Copies outputs/<name>/ to the archive and (re)builds its params.csv and README.

    With `params_only`, only params.csv and the provenance files are refreshed (from the shared
    results/ tables and the tables already in the archive folder), so it works for experiments
    whose local outputs are on another host; the README row is left as it is. An experiment in IN_PLACE has its
    runs written into the archive by its script, so nothing is copied and the rest is written from the archive.
    `exclude`: paths relative to outputs/<name>/ (folders or files) that are not copied.
    """
    src = H.HERE / 'outputs' / name
    res = H.results_dir(name) if (H.shared_dir() / 'results' / name).exists() else None
    ascii_only(name)
    if name in HAND_BUILT and not force_hand_built:
        print(f'!!! {name} SKIPPED: its params.csv was rebuilt by hand ({HAND_BUILT[name]}); re-archiving would overwrite it. '
            'Update it by hand (and its params_migration_log.csv), or pass --force-hand-built and redo the hand edits.', file=sys.stderr)
        return dict(name=name, host=host, n_files=0, n_variants=0, conditions='', skipped=True)
    dst = ARCHIVE / name
    in_place = name in IN_PLACE
    if params_only or in_place:
        if not dst.exists():
            raise FileNotFoundError(f'{dst} (nothing archived yet; run without --params-only on the host that ran it)'
                                    if params_only else f'{dst} (its script writes the runs there; nothing written yet)')
        src = dst
    elif not src.exists():
        raise FileNotFoundError(src)
    dst.mkdir(parents=True, exist_ok=True)
    n_files = 0
    exclude = tuple(DEFAULT_EXCLUDE.get(name, ())) + tuple(exclude)
    for p in ([] if params_only or in_place else sorted(src.rglob('*'))):
        if not p.is_file() or p.suffix in ('.pyc', '.html'):
            continue   # .html: artifact pages live in reports/, not here
        rel = p.relative_to(src)
        if excluded(rel.as_posix(), exclude):
            continue
        ascii_only(rel.as_posix())
        arel = archive_rel(name, rel)
        target = dst / arel
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists() or target.stat().st_size != p.stat().st_size:
            shutil.copy2(p, target)
        if arel != rel and (dst / rel).is_file():
            # the copy archived before the folder prefix applied
            (dst / rel).unlink()
        n_files += 1
    # parameters: the stats tables' identifying / parameter columns
    frames = []
    # the fixed names plus any per-experiment summary / stats / fits table (atlas's
    # experiments write E<n>_summary.csv, window_stats.csv, fits.csv, ...)
    tables = []
    for d in ([res] if res else []) + [src]:
        if name in PARAMS_TABLES:
            tables.extend(d / t for t in PARAMS_TABLES[name])
            continue
        for sname in STATS_NAMES:
            tables.append(d / sname)
        for pat in ('*_summary.csv', 'stats*.csv', 'window_stats.csv', 'fits.csv', 'variants.csv'):
            tables.extend(sorted(d.glob(pat)))
    seen = set()
    for sp in tables:
        if sp in seen:
            continue
        seen.add(sp)
        for _ in (0,):
            if sp.exists():
                df = pd.read_csv(sp, float_precision='round_trip')
                keep = [c for c in PARAM_COLS if c in df.columns]
                if keep:
                    d = df[keep].copy(); d.insert(0, 'source_table', sp.name); frames.append(d)
    params = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    if len(params):
        params.to_csv(dst / 'params.csv', index=False)
    missing_params = not len(params) and any(dst.rglob('*_spike_counts.parquet'))
    if missing_params:
        # E49 (2026-11-08) was archived with spike counts and no params.csv, so olfdb listed none of its models
        print(f'!!! {name}: spike count files archived but NO params.csv built: none of the tables it is built from '
            f'({", ".join(STATS_NAMES)}, *_summary.csv, stats*.csv, window_stats.csv, fits.csv, variants.csv) exists in '
            f'results/{name}/ or outputs/{name}/. Write params.csv by hand (one row per saved model, tag = the file names\' '
            'variant) or save the run\'s table under one of those names, then re-run.', file=sys.stderr)
    if res:
        # provenance.json, plus the per-fit provenance_<tag>.json the joint-fit scripts write
        for pf in sorted(res.rglob('provenance*.json') if in_place else res.glob('provenance*.json')):
            (dst / pf.relative_to(res)).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(pf, dst / pf.relative_to(res))
    if in_place:
        n_files = sum(1 for f in dst.rglob('*') if f.is_file() and f.name not in ('README.md', 'params.csv')
                      and not f.name.startswith('provenance'))
    if params_only:
        return dict(name=name, host=host, n_files=len(list(dst.rglob('*'))), n_variants=params['tag'].nunique() if 'tag' in params.columns else len(params), conditions='', params_only=True,
            missing_params=missing_params)
    parsed = [split_variant_condition(p.name) for p in list(dst.rglob('*_spike_counts.parquet'))
        + list(dst.rglob('*_responses.parquet'))]
    variants = sorted({v for v, _ in parsed})
    conds = sorted({c for _, c in parsed if c})
    copied = (f'Written in place by the experiment\'s script from every host that ran it: {IN_PLACE[name]}. This README, '
              f'params.csv and the provenance files written {datetime.now():%Y-%m-%d %H:%M} on host {host}. '
              if in_place else f'Copied {datetime.now():%Y-%m-%d %H:%M} from host {host} (`outputs/{name}/` of the '
              'model_experiment_queue checkout). ')
    lines = [f'# {name}: model outputs', '',
        copied +
        f'{n_files} files; {len(variants)} variants; conditions: {", ".join(conds) if conds else "(see file names)"}.', '',
        'Files: `<variant>_<condition>_spike_counts.parquet` (KCs x odors, total spikes per KC per odor), '
        '`<variant>_<condition>_responses.parquet` (same shape, 1 = at least 2 spikes); rows indexed by hemibrain '
        'KC body ID (and type), columns the odor at its concentration. `params.csv`: identifying and parameter '
        'columns of the stats tables (tag = variant name used in the file names); `provenance.json`: script, '
        'commit hashes, base kwargs and sweep settings; run logs as written. Regenerate with the script named in '
        'provenance.json at the recorded commit (`queue_commit`, of ejhonglab/model_experiment_queue; in provenance '
        'written before 2026-11-11, `al_analysis_commit`, of al_analysis, where the scripts were), with the base kwargs '
        'there and the tuned parameters in params.csv.', '']
    if name in FOLDER_PREFIXES:
        lines += ['In ' + ', '.join(f'`{pat}`' for pat, _ in FOLDER_PREFIXES[name]) + ' each file\'s name begins with its folder\'s '
                  'step (' + ', '.join(f'`{pre}`' for _, pre in FOLDER_PREFIXES[name]) + ', the folder\'s path parts from 0), '
                  f'which `outputs/{name}/` does not have: the same names repeat in every step\'s folder there.', '']
    if name in README_NOTES:
        lines += [README_NOTES[name], '']
    if variants:
        lines += ['Variants:', ''] + [f'- `{v}`' for v in variants] + ['']
    (dst / 'README.md').write_text('\n'.join(lines))
    return dict(name=name, host=host, n_files=n_files, n_variants=len(variants), conditions=', '.join(conds), missing_params=missing_params)


def save_inputs() -> None:
    from experiments.E3_drive_dependent_gain import BOUTON, BASES
    from experiments.E4_substrate import CLAWS
    from pyolfsysm.mb_model import fit_mb_model
    dst = ARCHIVE / 'inputs'; dst.mkdir(parents=True, exist_ok=True)
    orn = H.apl16_orn_deltas()
    orn.to_csv(dst / 'orn_deltas_apl16.csv')
    bases = {'claw_base': dict(CLAWS), 'claw_dynamics_base': dict(BASES['claw-dynamics']), 'bouton_base': dict(BOUTON),
        'hemibrain_wd20_base': dict(BASES['hemibrain-wd20'])}
    meta = {}
    for bname, kws in bases.items():
        _, _, wPNKC, pd0 = fit_mb_model(orn, fixed_thr=100.0, wAPLKC=0.1, **kws, make_plots=False, silent=True)
        wPNKC.to_parquet(dst / f'wPNKC_{bname}.parquet')
        meta[bname] = dict(kwargs={k: (v if isinstance(v, (int, float, str, bool)) else str(v)) for k, v in kws.items()},
            shape=list(wPNKC.shape), index_levels=list(wPNKC.index.names), column_levels=list(wPNKC.columns.names))
    (dst / 'bases.json').write_text(json.dumps(meta, indent=1))
    (dst / 'README.md').write_text('# Inputs shared by all experiments\n\n'
        '- `orn_deltas_apl16.csv`: the ORN input matrix (glomeruli x the 16 APL16 odors; odor-evoked rate changes in Hz '
        'relative to the Hallem spontaneous rates olfsysm adds), as `kcq.harness.apl16_orn_deltas()` returns it. '
        'paa, euc and -aPine are at substituted ORN concentrations (see the harness).\n'
        '- `wPNKC_<base>.parquet`: the PN->KC claw weight matrix of each standard base (rows: claws with KC id / type / '
        'coordinates; columns: glomeruli, or glomerulus / PN / bouton for the bouton base); `bases.json`: the fit_mb_model '
        'kwargs that build each. Experiments that modified the wiring saved their own matrices (substrate experiment E4; '
        'per-glomerulus gains of E20 are (median peak / peak)^alpha on the bouton base columns, peaks in its glomerulus_peaks.csv).\n')
    print('inputs saved:', sorted(p.name for p in dst.iterdir()))


def update_index(rows: list) -> None:
    ARCHIVE.mkdir(parents=True, exist_ok=True)
    idx = ARCHIVE / 'README.md'
    head = ('# Model outputs of the KC-remapping experiments\n\n'
        'One folder per experiment, `E<n>_<short-description>` (the same name as its `results/` folder and its entry in '
        '`experiment_priorities.md`), regardless of the host that ran it. Each holds the KC x odor spike-count and response '
        'matrices of every model variant and condition, the variants\' parameters (`params.csv`, `tuned_params.json` where '
        'written), `provenance.json` (script, commit hashes, base kwargs, sweep settings), the run logs and a README listing '
        'the variants. `inputs/` holds what all experiments share: the ORN input matrix and the standard PN->KC wiring matrices. '
        'File and folder names are ASCII only. Add or refresh a folder with `archive_tools/archive_model_outputs.py` from the repository root.\n\n'
        + REBUILD_README + '\n\n'
        '| experiment | host | files | variants | conditions | copied |\n|---|---|---|---|---|---|\n')
    existing = {}
    if idx.exists():
        for line in idx.read_text().splitlines():
            if line.startswith('| E') or line.startswith('| inputs'):
                existing[line.split('|')[1].strip()] = line
    for r in rows:
        existing[r['name']] = f"| {r['name']} | {r['host']} | {r['n_files']} | {r['n_variants']} | {r['conditions']} | {datetime.now():%Y-%m-%d %H:%M} |"
    idx.write_text(head + '\n'.join(existing[k] for k in sorted(existing, key=lambda s: (len(s.split('_')[0]), s))) + '\n'
        + rebuild_table())


# the rebuild archives (archive_tools/rebuild_archive.py, pyolfsysm.rebuild), described in the index's head
REBUILD_README = (
    '`<experiment>/rebuild/<tag>/` (some fits; listed at the end): a rebuild archive of one fitted model, enough to run '
    'it on any ORN input without the model_experiment_queue repository or the rest of this directory, with olfsysm\'s '
    '`pyolfsysm.rebuild` (`load_archive`; `simulate_at` or `simulate_archive` to run it as fitted, returning '
    '`fit_mb_model`\'s outputs; `make_simulator` with `tune_threshold` or `pyolfsysm.tuning.hold_rates` to re-tune it). '
    'Files: `rebuild.json` (format `pyolfsysm.rebuild/1`; `params`: the fitted threshold and APL / KC-KC scales as '
    'absolute values; `model_kws`: the scalar `fit_mb_model` kwargs; `apl_off`: the acute APL-off condition; '
    '`response_criterion`: two or more spikes; `files`: each file with its sha256; `wiring` (hemibrain, or the shuffle '
    'and seed, or the re-drawn matrix it came from), `gain` (gain and glomeruli), `breadth` (exponent, base parameters, '
    'definition), `aplpn_cap`, `operating_point`, `fit` (its fits.csv row and provenance, with the olfsysm commit it ran '
    'at), `built_by`, `checks`), `wPNKC.parquet` (the claw x bouton wiring as fitted, any gain applied), '
    '`wAPLKC.parquet`, `wKCAPL.parquet`, `wAPLPN.parquet`, `wPNAPL.parquet` (the unscaled APL weights as fitted, APL->KC '
    'breadth-weighted; absolute weight = the column times `params[\'<name>_scale\']`), `orn_deltas.parquet` (the fit\'s '
    'ORN input), `breadth.parquet`, and `expected_<responses|spike_counts>_<on|acute_off>.parquet` (the fit\'s saved '
    'outputs). Written by `archive_tools/rebuild_archive.py`, which keeps an archive only if its own rebuild reproduces '
    'every saved spike count and response with APL on and off (`--check` re-checks; each check is appended to '
    '`checks`).')


def rebuild_table() -> str:
    """The index's list of rebuild archives (`<experiment>/rebuild/<tag>/rebuild.json`), with their last check."""
    rows = []
    for js in sorted(ARCHIVE.glob('E*/rebuild/*/rebuild.json')):
        try:
            rec = json.loads(js.read_text())
        except (OSError, ValueError):
            continue
        ch = (rec.get('checks') or [{}])[-1]
        diffs = [ch.get(r, {}).get(c, {}).get('spike_count_diffs') for r in ('fit_mb_model', 'simulator') for c in ('on', 'off')]
        rows.append(f"| `{js.parent.relative_to(ARCHIVE).as_posix()}` | {'yes' if ch.get('ok') else 'NO'} | "
            f"{' / '.join('-' if d is None else str(d) for d in diffs)} | {str(ch.get('time', ''))[:16].replace('T', ' ')} |")
    if not rows:
        return ''
    return ('\n## Rebuild archives\n\n| archive | reproduces the fit | differing spike counts (fit_mb_model on / off, '
        'simulator on / off) | last checked (UTC) |\n|---|---|---|---|\n' + '\n'.join(rows) + '\n')


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('experiments', nargs='*')
    ap.add_argument('--all', action='store_true')
    ap.add_argument('--inputs', action='store_true')
    ap.add_argument('--params-only', action='store_true',
        help='only rebuild params.csv from the shared results tables (works for any host\'s experiments)')
    ap.add_argument('--exclude', default='',
        help='comma-separated paths under outputs/<name>/ not to copy (e.g. tmp,cache: pytest temp folders, caches)')
    ap.add_argument('--force-hand-built', action='store_true',
        help=f'also re-archive the folders whose params.csv was rebuilt by hand ({", ".join(HAND_BUILT)}), overwriting it')
    args = ap.parse_args()
    host = socket.gethostname()
    if args.inputs:
        save_inputs()
    names = args.experiments
    if args.all:
        where = ARCHIVE if args.params_only else (H.HERE / 'outputs')
        names = sorted(p.name for p in where.glob('E*') if p.is_dir())
    rows = []
    for n in names:
        r = archive_experiment(n, host, params_only=args.params_only, force_hand_built=args.force_hand_built,
                               exclude=tuple(x.strip() for x in args.exclude.split(',') if x.strip()))
        if r.get('skipped'):
            continue
        rows.append(r)
        print(f"{n}: {r['n_files']} files, {r['n_variants']} variants -> {ARCHIVE / n}" + (' (params.csv only)' if args.params_only else ''))
    if rows and not args.params_only:
        update_index(rows)
    missing = [r['name'] for r in rows if r.get('missing_params')]
    if missing:
        sys.exit(f'!!! no params.csv for {", ".join(missing)} (see above); olfdb will list none of their models')


if __name__ == '__main__':
    main()
