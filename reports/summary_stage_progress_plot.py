#!/usr/bin/env python3
"""The Summary's stage-target progress plot: the best model so far on each statistic of the stage target, against
experiment completion time (CLAUDE.md, "Summary reports", "The stage-target progress plot waits for the first fit to a
stage"; its reading as ruled on 2026-11-25 by a Fable subagent, claude-fable-5-2, spawned from hal 11:35).

Series, in one-fly units (lower is better; 1: as far from the flies' mean as one fly is from the others): the megamat
stage error on strength by odor and each megamat stage's strength error (PN dendrites, PN boutons, KC claws, KC
somata); the KC somata's strength error on validation2, on the control mixtures as uploaded and on the APL16 panel with
APL on and with APL off. As descriptions, in a second panel: the APL-effect loss and its pattern part under the
calibrated readout (the APL16 panel, a held-out test).

One reading per series. A series' level is the unrefitted best family's value, the mean over its eight wirings against
all the flies (`levels`). A variant run on all eight wirings and fitted to no flies is drawn at its own value; a fitted
variant at the level plus its change from the family where it was not fitted (the T wirings and, at a fitted stage, the
held-out half of the flies, with the family read there too: the change rule 3 gates on, from its experiment's
classes). No point for a variant outside the realism bands, one read on fewer than four wirings, one with a response
rate not held at its target on any wiring, a control fit or a fit to permuted flies. Hollow points (shown; no
staircase steps on them; ruled 2026-11-26 by a Fable subagent, claude-fable-5-2, spawned from viki 19:30): every
variant but the family's own readings and those that their experiment's score classes as holding (rule 3: megamat
only, a fall at another stage's or view's cost, does not improve, no class, an experiment scored without these classes
and a form whose draws do not share a class), a value that holds a stage the variant was fitted to or set from, on
flies not held out (the PN dendrites of
the antennal-lobe fits and of the imposed recordings, and a megamat stage error that includes them), and a variant on
another brain's wiring (the male CNS's calyces), drawn from its calyx's own family's value against all the flies plus
its change from that family. An experiment's point is its lowest filled variant, else its lowest hollow one; each
series' staircase is the running best of its filled points. A step smaller than the family's spread over its
wirings (E136's classes.json `spreads`; the APL effect has none) is a near-tie with the best before it, not a gain:
the popups and the table under the plot say which each step is (ruled 2026-12-09 by a Fable subagent,
claude-fable-5-2, spawned from atlas 04:57).

The experiments read (`ADAPTERS`; one function each, from the experiment's own committed tables):
- E134, the models as populations at every recorded stage: the best family as fitted and held at the megamat flies'
  response rate (score_stage_table.csv, each stage's default reading; writeup_panels.csv; writeup_apl16_models.csv);
  its beside models are read on one wiring each (no point);
- E135, the antennal lobe held to the recorded PN dendrites: its arms on eight wirings, but the permuted controls
  (score_scores.csv, score_apl_effect.csv, score_realism.csv);
- E136, the best family fitted to all megamat stages at once: its arms but the permuted control (classes.json's changes
  on T against the held-out half, score_apl16.csv, in its measure's folder);
- E139, the weaker antennal-lobe normalization without the calyx refit: F at the four rungs, fitted to no flies, on
  all eight wirings against all the flies (score_megamat.csv's 'all' half, score_panels.csv, score_apl16.csv); B, K
  and step 3's refit A0 at 314 as fitted (classes.json, T against the held-out half); A1 beside is E136's;
- E141, the rise of the inhibition among KCs: its arms, all on E139's B at 1000, as fitted (classes.json); S outside
  a realism band and P and T, whose reads stopped after their holds failed, without a point; B, K and A1 beside are
  E139's and E136's;
- E142, the step from the PN dendrites to the PN boutons: the amended main arm, the arm with APL→bouton ×0.155 alone
  and the lock's main arm (no class: its holds fail), as fitted, from the step-1 score's tables on T against the
  held-out half (score_step1_megamat.csv, score_step1_panels.csv, score_step1_apl16.csv; step1_classes.json's classes);
  their dendrites and stage errors hollow (imposed); no point for the permuted controls, the arms stopped by claim and
  E135's arms re-scored beside;
- E144, A1 and its parts on the male CNS's two calyces: the settings read on a calyx's four wirings, each against its
  calyx's own family on the same wirings (classes.json, score_apl16.csv), drawn from that family's value against all
  the flies (score_megamat.csv, score_panels.csv) plus that change, all hollow (a variant on another brain's wiring);
  the settings read on one wiring (all of H's, F, Dabs) and those without a class (L's D5.8) without a point;
- E145, the stage fit made again in three other cells of wirings by halves of the flies: X, F and W, each read on its
  four read wirings against its read half (classes.json's cells; the APL effect from score_apl16.csv), all hollow by
  their classes (X none, at KC–KC's bound; F one stage at another's cost; W strength at another view's cost); its
  cell A1 beside is E136's arm. E145's four-factor control is a yardstick, with no point;
- E149, the megamat fits' picks under strength and sharing: the four picks and F's strength pick beside, each read
  where its fit did not search (classes.json's picks, E145's cell records), all hollow by their final classes;
- E161, the KC-specific gains under the stage target: its ten gain arms (B1, B2, T1, T2, T3, H1, H2, D1, D2, DL), each
  one KC-specific gain at fixed scales on the unrefitted family, fitted to no flies, so read on all eight wirings
  against all the flies (classes.json's `all_eight`; the APL effect from score_apl16.csv) and drawn at the level plus
  that change, all hollow by their class (does not improve); no point for its controls K0, KP1 and KP2 (KP2 also
  outside a realism band on M3) (ruled 2026-12-04 by a Fable subagent, claude-fable-5-2, spawned from viki 02:08);
- E162, a local APL in the best family: its five couplings between APL's arbor units (U0, U0.3, U1, U3, Umax), fitted
  to no flies and read on the five wirings they ran on (the hemibrain's and four re-drawn) against all the flies
  (classes.json's `arms_detail[arm].gate`, E136's `compare` over the five; the APL effect from score_apl16.csv over the
  same five), drawn at the level plus that change, all hollow by E139's gate (does not improve), with the experiment's
  own class beside it in the popup; no point for the four permuted-unit reads (controls, on the hemibrain wiring only)
  (ruled 2026-12-04 by a Fable subagent, claude-fable-5-2, spawned from viki 05:12);
- E163, the feedforward forms at the claws under the stage target: its ten variants (C1, C2, G1, G2a, G2b, each at the
  family and at the family's calyx with the additive term 314), fitted to no flies (the weaker base a rung of the
  normalization, with no fitted factor), so read on all eight wirings against all the flies and drawn at the level
  plus the change from the family on the same wirings (score_megamat.csv, score_panels.csv, score_apl16.csv, their
  rows 'family'): its own value, not its change from its own base. G1 at 314 and G2a at the family have points, hollow
  by their class (does not improve, against the own base: classes.json's `cls`), G1 at 314's popup with its change from
  its own base (the normalization ladder's setting) beside; no point outside a realism band on any wiring (C1 at both
  bases, G1 at the family, G2a at 314, G2b at both), not held (C2 at both), nor for part I's runs (the bases, drawn
  under E134 and E139), N2 (not read) and G1's reads on the hemibrain's wiring alone (one wiring of eight) (ruled
  2026-12-04 by a Fable subagent, claude-fable-5-2, spawned from viki 09:12);
- E164, the evenness of APL's weights under the stage target: its seven arms but the controls (Q1, Q2, Q3, X1 and X2,
  the counted APL→KC weights evened among KCs or over a KC's claws; R3, the KC→APL weights evened; D1L, E161's D1
  with the read panel's odors left out of the drive), each at fixed scales on the unrefitted family, fitted to no
  flies: Q1 to X2 and D1L read on all eight wirings against all the flies (classes.json's `all_eight`; the APL effect
  from score_apl16.csv), R3 on the four it was read on, T (`on_T`, "read on T against all the flies"), each drawn at
  the level plus that change; all hollow, by their class (does not improve) or, for R3, by its lack of one; D1L's popup
  with its cost on the APL16 panel (the error over all three views beyond its spread with APL on and off); no point
  for its controls QP1 and QP2 (yardsticks, not models) (ruled 2026-12-04 by a Fable subagent, claude-fable-5-2,
  spawned from viki 21:08);
- E167, the inhibition among KCs by calyx neighbourhood: its own arms, classed as E141's and E144's are (score.json's
  `classes`, E136's form), read as those two experiments' are. The hemibrain's forms (DA and ZP, at each dose and draw)
  carry E139's B at 1000 (A1's APL→bouton ×0.155, fitted on S against the fit half), so they are read as fitted, on T
  against the held-out half (the APL effect on T from score_apl16.csv), hollow unless the form at its dose is classed
  as holding in every draw (score.json's `reading.forms`: a form's class is the one its draws share, and a form whose
  draws differ has none, so DA at D1.8, 'megamat only' and 'holds', is hollow in both draws); the popup gives the
  draw's own class and names a near-tie (E167's `near_tie`) (ruled 2026-12-09 by a Fable subagent, claude-fable-5-2,
  spawned from atlas 04:57). The male calyces' (KD and KS on L and R at D1.8 and D5.8) are each read
  against its calyx's own family on its four wirings, drawn from that family's value against all the flies plus that
  change, all hollow (E144's rule). No point outside a realism band on any wiring, with a hold that fails or without a
  class; the reads beside (E139's B, E141's D1.8, D5.8 and S, E144's settings) are drawn under their own experiments;
- E174, the PN stage without its lateral term, along its gain, with APL's strength read under it: its cells at fixed
  scales, drawn as E139's and E141's are. The cells with the fitted model's calyx (BK_*, A1's APL→bouton ×0.155 and
  KC–KC ×3.24, fitted on S against the fit half) read as fitted, on T against the held-out half (classes.json's
  changes; the APL effect on T from score_apl16.csv), hollow unless classed as holding (BK_a1000_g1, whose megamat
  reads are E158's grid cell on record, drawn here since E158 has no adapter). The cells with the family's calyx (F_*)
  fitted to no flies, on all eight wirings against all the flies (score_megamat.csv's 'all' half), megamat's series
  only, all hollow; F_a1000_g1 and F_a3141_g1 are E139's F_inhadd1000 and F_inhadd3141, drawn under E139. No point for
  a cell outside a realism band (BK_a1000_g2p4), one whose hold fails (F_a10000_g6), the ten ratio arms (megamat held
  at a ratio other than each wiring's own: another operating point than every megamat value of the plot), nor the
  family and A1 beside (ruled 2026-12-11 by a Fable subagent, claude-fable-5-2, spawned from viki 12:30);
- E177, the depletion at the PN boutons under the weaker normalization, at both pulses: its two depletions at the
  family's calyx at the additive term 1000 at the 0.5 s pulse (calyx1000-dep0.01-p05, calyx1000-dep0.03-p05), at fixed
  values and fitted to no flies, on all eight wirings against all the flies, drawn at the level plus the change from
  the family on the same wirings as E139's F settings are (its score tables' rows of pulse 'half': score_megamat.csv's
  'all' half in the measure's view, score_panels.csv's strength rows, score_apl16.csv), both hollow by their class
  (megamat only, read on T against the held-out half); no point for the reads at a flies' pulse (megamat, validation2
  and the mixtures at 3 s, the APL16 input at 2 s: another reading than the one of every series), for the two arms at
  the fitted model at 0.5 s (megamat alone, with no held-out panel and no APL16 read, so no realism band at that
  pulse), nor for calyx1000-p05 (E139's F at 1000 is drawn under E139) (ruled 2026-12-13 by a Fable subagent,
  claude-fable-5-2, spawned from viki 2026-12-13 11:51);
- E181, a bound on the late firing and the depletion at the fitted model's calyx, at two additive terms: one point.
  The fitted model with the depletion at 0.01 and the firing ceiling at 0.5 s ('fitted-dep0.01-ceil3-p05') carries the
  stage fit's calyx scales, so it is drawn as a fitted model: on T against the held-out half, at each series' level
  plus its change from the family (`classes.half['fitted-dep0.01-ceil3-p05'].e139`), with the APL effect from
  score_apl16.csv's rows at pulse 'half' on T, and filled only if its class is "holds". Not drawn: its other four arms
  at 0.5 s (megamat alone, with no held-out panel and no realism band read at that pulse; 'fitted-dep0.01-a500t-p05'
  has no class, a hold fails); its ten arms at the flies' pulses (another reading than every line's); and its
  references (the family, the fitted model, the cell at 3141 and the fitted model with the depletion at 0.01, which
  their own experiments draw or rule) (ruled 2026-12-15 by a Fable subagent, claude-fable-5-2, spawned from hal
  2026-12-15 05:36);
- E184, the per-glomerulus gains to and from APL fitted on megamat's stages: the point of record (the sparse solution
  at ×1) is a fitted variant read where it was not fitted. It is drawn at each level plus its change from the family:
  megamat's stage error and stages on T against the held-out half (score_F_aplbouton.json's
  `per_point.sparse.change_T_mean` and `stage_change`), and the held-out panels as its experiment scored them
  (`panel_change`). Its panels are on the eight wirings, since no panel entered the fit on any wiring; the popup says
  so. The APL effect comes from its APL16 reads (writeup_apl16.csv). The point is hollow: megamat's stage error does
  not fall where it was not fitted (E184's "megamat only"; "does not improve" in E139's words). No point for the
  ridge, the structured solution and the constrained twin (megamat alone on T, with no held-out panel and no APL16
  read), nor for the fits to odor-permuted flies, the label-permuted profiles and the odor folds (yardsticks, not
  models) (ruled 2026-12-15 by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-15 01:05);
- E186, a plasticity rule for APL's weights onto the KCs: its rules and its forms on a KC's input, each setting APL's
  weights onto the KCs at fixed scales on the unrefitted family, fitted to no flies, so drawn at each series' level
  plus the change from the family on the wirings read, against all the flies, all hollow. G-B, V-B and Vf-B on all
  eight wirings at every panel (score.json's `classes.<arm>.all_eight`; the APL effect from score_apl16.csv), by their
  class (does not improve); V-A, Vf-A, N1-A, N2-A, N1-B and N2-B on T's four wirings (`on_T`), megamat's and the APL16
  input's series only, with no class of record. Not drawn: G-A (its steady state settled on two wirings, and a variant
  read on fewer than four has no point), and the lock's controls of the range C100, C10 and X1 (yardsticks, not
  models, as E161's K0) (ruled 2026-12-15 by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-15 13:02);
- E188, the permuted control of the per-glomerulus gains drawn again: one point. The co-responders' profile on APL's
  weights onto the KCs at dose 2 ('F-C-aplkc-d2': the screen's arm, which E188's step 2 read on S and at every panel)
  sets APL's weights at fixed scales on the unrefitted family and is fitted to no flies, so it is read on all eight
  wirings against all the flies (score.json's `step2['F-C-aplkc-d2'].all_eight`; the APL effect from writeup_apl16.csv)
  and drawn at each series' level plus that change, hollow by its class (does not improve). Not drawn: the five draws
  and P of record (controls: yardsticks, not models, as E161's K0); C reversed at KC→APL and every arm inside a local
  APL (megamat alone on T against the held-out half, with no held-out panel and no APL16 read: E183's and E187's
  rulings); and the draw read at validation2 beside (a control) (ruled 2026-12-15 by a Fable subagent,
  claude-fable-5-2, spawned from atlas 2026-12-15 19:07);
- E192, the fitted per-glomerulus gains read on the held-out panels: four points, E190's joint point J and its
  APL→bouton point B at the unrefitted family and at the fitted model (score_points.csv's 'F-J', 'F-B', 'A1-J', 'A1-B').
  Each is a fitted variant read where it was not fitted, drawn at each level plus its change from the family: megamat's
  stage error and stages on T against the held-out half (score.json's `levels.T_b`), the held-out panels on the eight
  wirings for the family's pairs (megamat was the only panel in E190's loss: E184's ruling) and on T for the fitted
  model's (writeup_panels_summary.csv), and the APL effect likewise (writeup_apl16.csv). All four hollow: the family's
  pairs are megamat only by E139's class with the panels (validation2's KC somata over every view beyond their
  spread), and the fitted model's pairs keep the panels on strength inside near-ties while validation2 pays over every
  view, with megamat's odor folds failed for both points (E190). Not drawn: J's and B's label draws (controls:
  yardsticks, not models) and part D's ten arms (megamat alone on T against each half, with no held-out panel and no
  APL16 read: E191's ruling) (ruled 2026-12-20 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-20
  09:18);
- E193, the per-glomerulus gains to and from APL fitted on megamat, validation2 and the APL16 panel at once:
  eight points, the three fits' points of record and ridge points at the unrefitted family (score.json's
  `points`) and the two points read at the fitted model (`fitted_model`). Each is a fitted variant read where it
  was not fitted, drawn at each level plus its change from the family: megamat's stage error and stages on T
  against the held-out half (writeup_stages_T.csv's reading 'T_b'), the panels on T
  (writeup_panels_summary.csv's reading 'T': the fits were made on S), and the APL effect likewise
  (writeup_apl16.csv, against the family's in E192's writeup_apl16.csv). All eight hollow: no cell holds on
  odors left out (outcome (b)), no point holds by E139's class, and at validation2 and on the APL16 panel a
  value holds flies that the fit was fitted to (validation2's six flies and the APL16 recordings are in its
  loss). Not drawn: its fits to odor-permuted flies (controls: yardsticks, not models), and megamat's own fit of
  both sites and part G's arms (megamat alone, with no held-out panel and no APL16 read: E190's and E191's
  rulings) (ruled 2026-12-21 by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-21 00:33);
- E195, APL driven by the KCs' spikes under the stage target, with and without the boutons' input to APL: one
  point, its final candidate 'A1-Sb' (the fitted model with the KCs' spikes and the boutons' input to APL:
  score.json's `finals`), read on megamat's eight wirings, at every held-out panel and on the APL16 input
  inside every band. It carries the stage fit's calyx scales, so it is drawn as a fitted model: megamat's
  stage error and stages on T against the held-out half (writeup_stages.csv's reading 'T_b', less the
  family's in E192's score.json `levels.T_b`), the panels on T (E192's writeup_panels_summary.csv's 'A1-base'
  at 'T' plus the mean over T of its `panel_changes`, less the family's at 'T'), and the APL effect likewise
  (score_apl16.csv on T, less the family's at 'T' in E192's writeup_apl16.csv). Hollow: megamat's stage error
  does not fall (E139's class against the fitted model: does not improve), and the lock's "stands in" reads
  false inside near-ties. Not drawn: its five other read sets ('A1-S', 'A1-C', 'F-S', 'F-Sb', 'F-C'), read on
  the hemibrain's wiring and M1 alone (a variant read on fewer than four wirings has no point) (ruled
  2026-12-21 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 02:36).
Not read either: E147 (a population reading, not a variant of the family) and E148 (saved evaluations re-read).
Not drawn: E170, the calyx's gains fitted in combination: its constrained fit has no fitted point, the twin's point
is outside a realism band (on three of eight wirings), its control is a fit to permuted flies (a yardstick), and its
start is E139's F at 1000, drawn under E139 (ruled 2026-12-09 by a Fable subagent, claude-fable-5-2, spawned from
viki 20:09).
Not drawn: E175, the megamat stages and the APL16 somata at the flies' pulses: every read is at a flies' pulse
(megamat, validation2 and the mixtures at 3 s, the APL16 input at 2 s), another reading than the one of every series,
the model's 0.5 s pulse; its 0.5 s twins are E134's family, E139's F at 1000 and E136's A1, drawn under those (ruled
2026-12-12 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-12 02:36).
Not drawn: E176, threshold accommodation in the KCs: its classed reads are at a flies' pulse (megamat, validation2 and
the mixtures at 3 s, the APL16 input at 2 s), another reading than the one of every series, the model's 0.5 s pulse;
its two megamat twins at 0.5 s (calyx1000-a500t-p05, calyx1000-kk0-a500t-p05) are descriptions in no class, megamat
alone, scored against the held-out half only, with no APL16 read and so no realism band at that pulse; their base is
E139's F at 1000, drawn under E139 (ruled 2026-12-12 by a Fable subagent, claude-fable-5-2, spawned from viki
2026-12-12 13:13).
Not drawn: E178, the antennal lobe's additive term read again at the flies' pulse: every read is at a flies' pulse
(megamat, validation2 and the mixtures at 3 s, the APL16 input at 2 s), another reading than the one of every series,
the model's 0.5 s pulse; its six cells' 0.5 s twins are E174's cells, drawn under E174, and E139's F at 3141, drawn
under E139 (ruled 2026-12-13 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 15:06).
Not drawn: E180, an inhibition that builds during the pulse: every read of its slowed arms is at a flies' pulse
(megamat at 3 s, the APL16 input at 2 s, on T's four wirings), another reading than the one of every series, the
model's 0.5 s pulse; step 2's megamat reads at 0.5 s were not made, and step 0 ran no mushroom-body model; its bases'
0.5 s twins are E134's family and E136's A1, drawn under those (ruled 2026-12-13 by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-13 19:56).
Not drawn: E183, the per-glomerulus gains to and from APL screened at fixed profiles: its megamat reads were scored
against the held-out half alone, on T's four wirings, where the plot reads a variant fitted to no flies against all
the flies (E161's to E164's arms; E164's R3 on T). Thirty-nine of its 41 arms are megamat alone, with no held-out
panel and no APL16 read (E176's and E177's rulings). The two arms read at validation2 and on the APL16 input stand in
the fourth table of its section of the Summary. One of its arms, 'F-C-aplkc-d2', has since been read on S and at
every panel by E188 and is drawn under E188 (ruled 2026-12-15 by a Fable subagent, claude-fable-5-2, spawned from
atlas 2026-12-15 01:05).
Not drawn: E185, APL as glomerulus channels mixed by a measured pair matrix: megamat alone on T against the held-out
half, with no held-out panel and no APL16 read, so no realism band. Its two permuted draws are controls (ruled
2026-12-15 by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-15 01:05).
Not drawn: E187, the per-glomerulus gains inside a local APL: megamat alone on T against the held-out half, with no
held-out panel and no APL16 read, so no realism band. Each arm's change is from its local context's own base: E162's
U0, drawn under E162, and E185's own channel at β 1, not drawn. Its one control (P reversed at KC→APL) is a control
(ruled 2026-12-15 by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-15 08:34).
Not drawn: E189, the permuted draws' fall at APL→bouton read on the other flies, wirings and panels: megamat alone,
with no held-out panel and no APL16 read, so no realism band (E176's, E177's, E185's and E187's rulings). Eight of its
arms were read on all eight wirings against all the flies, megamat only; seven are classed "strength at another view's
cost" and one "does not improve" (gates.json's `2.candidates`), so their megamat points would be hollow and no
staircase would step. Its other arms are megamat alone on T (ruled 2026-12-15 by a Fable subagent, claude-fable-5-2,
spawned from viki 2026-12-15 22:23).
Not drawn: E190, the per-glomerulus gains to and from APL fitted at every site, alone and jointly: megamat alone in all
2,504 reads, with no held-out panel and no APL16 read, so no realism band (E176's, E177's, E185's, E187's and E189's
rulings). Its points read on all eight wirings against all the flies (score.json's `eight`, score_a2_points.csv's
`guard_class`) are megamat only by the odor folds, "strength at another view's cost" or "does not improve", so their
megamat points would be hollow and no staircase would step. Two of them (J, the joint point, and B, the point at
APL→bouton) are read at the held-out panels and on the APL16 input by E192, which draws or rules them (ruled
2026-12-20 by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-20 01:32).
Not drawn: E191, nonlinear maps from APL's activity to its inhibition, under one APL and in the calyx's compartments:
its megamat reads were scored against each half of the flies on T's four wirings, where the plot reads a variant
fitted to no flies against all the flies (E183's ruling). 138 of its 144 arms are megamat alone, with no held-out
panel and no APL16 read. The six arms of wave A, read on the APL16 input inside every band, do nothing on megamat and
stand in the third table of its section of the Summary. K0-D-c and K0L0-D-c, read on all eight wirings on megamat
alone, are "strength at another view's cost" on a base that is a control (E161's K0) (ruled 2026-12-20 by a Fable
subagent, claude-fable-5-2, spawned from atlas 2026-12-20 01:32).
Not drawn: E197, what megamat's gate can still tell at its bar, and where room is left: no model was run and no
variant was read. A setting with a megamat stage's view replaced by the flies' fit-half mean (stage-perfect, or
entry-perfect for one odor) is arithmetic on saved views: a yardstick, not a model, as a control fit is. Its three
settings at 0.5 s are the series' level (E134's family), E136's A1 and E181's 'fitted-dep0.01-ceil3-p05', drawn
under those; at the flies' pulses they are E175's and E181's reads, another reading than the one of every series
(ruled 2026-12-21 by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-21 12:11).
Not drawn: E198, megamat's bar at the flies' pulses, with the held-out panels of the fall there that had none:
every read is at a flies' pulse (megamat, validation2 and the mixtures at 3 s, the APL16 input at 2 s), another
reading than the one of every series, the model's 0.5 s pulse (E175's ruling). Part B's 36 reads are the
unrefitted family with each ORN fly's own input: a population reading whose spread is the bar, a yardstick and
not a variant of the family, as E147's is. Part P's arm is E181's 'BK-a3141-g1-a500t', listed under E181 among
its arms at the flies' pulses; with its panels read its class is megamat only, so its point would be hollow
(ruled 2026-12-21 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 19:56).
Not drawn: E201, the falls at the flies' pulses through the flies' sampling: no model was run and no variant was
read anew. It reads E181's and E198's saved settings once against all the flies and recomputes their classes on
E143's resamples of the flies; a share of the resamples says how firmly a class stands, and classes no model
anew. Its settings at the flies' pulses are another reading than the one of every series, and E181's
'fitted-dep0.01-ceil3-p05' at 0.5 s is drawn under E181 (ruled 2026-12-21 by a Fable subagent,
claude-fable-5-2, spawned from atlas 2026-12-21 20:22).
Not drawn: E203, what the held-out panels' costs at megamat's falls rest on: no model was run and no variant was
read anew. It reads the saved control-mixture runs of 29 settings since E136 as uploaded and in megamat's units
(E137's reader); a class under a second reading of one panel classes no model anew. The series of the control
mixtures keeps the reading as uploaded, which stays of record. Its settings at the flies' pulses are another
reading than the one of every series, and those at 0.5 s are drawn under their own experiments (ruled
2026-12-21 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 22:30).
Not drawn: E200, the antennal lobe's stage on the diagnostic odors, at the ORN terminals and the PN dendrites: the PN
stage alone was run (66 PN tables), with no calyx, so it has no megamat stage error, no KC stage and no held-out
panel's somata, and the diagnostic odors are no series of the plot. Its 15 settings are saved ones (E136's family
and A1's antennal lobe, E139's and E174's terms and gains, E135's R1 and R3), drawn under their own experiments
where they are drawn (ruled 2026-12-21 by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 23:02).
Not drawn: E196, the megamat ORN terminals and PN dendrites over the pulse, with the saved models on each window's
measured input: its step 1 read recordings and no model. Step 2's 18 reads are megamat alone on the hemibrain's
wiring and M1, fewer than four wirings, on window inputs with no response rate held again, so they have no megamat
stage error of record, no held-out panel and no read on the APL16 input. Each arm's record read is E136's family or
A1, drawn under those, and the imposed arm is E142's rule on two windows' tables, a lead (ruled 2026-12-22 by a
Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 19:08).
Not drawn: E204, the PN dendrites' fall over the pulse given to the saved models as levels: its 32 reads are megamat
alone on the hemibrain's wiring and M1, fewer than four wirings, each on a window's levels at the PN stage with no
response rate held again. They are read as a fall within an arm, late over early, and not against the stage target,
so they have no megamat stage error of record, no held-out panel and no read on the APL16 input. Arm L's record reads
return A1's and E136's family's saved megamat runs, which are drawn under their own experiments; arm T's record read
is a new arrangement of the recorded dendrites on E142's route, with no stage error of record. Its letter stands
under amendment a1; as locked, Part I failed and the entry ended at (z) (ruled 2026-12-22 by a Fable subagent,
claude-fable-5-2, spawned from hal 2026-12-22 21:53).
Not drawn: E205, a fall made at the PN stage over the pulse, held to the flies' dendrites: the PN stage alone was
run (the numpy port of olfsysm's ORN, LN and PN layers at megamat's 3 s pulse; 46 cells, 22 of record and 24
beside), with no calyx, so it has no megamat stage error, no KC stage, no held-out panel's somata and no read on
the APL16 input. Its letter is (d): no term passed at the PN stage, so step 2, its only step with mushroom-body
reads, was not run and no olfsysm option was written. Its cells without a term are A1's antennal lobe, E178's
cell at 3141 and E136's family's, drawn under their own experiments where they are drawn (ruled 2026-12-22 by a
Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 22:49).
Not drawn: E206, the PN dendrites' fall over the pulse by glomerulus, and a term with sizes per glomerulus at the PN
stage: step 0 read the lab's recordings alone, and step 1 the PN stage alone (E205's numpy port of olfsysm's ORN, LN
and PN layers at megamat's 3 s pulse; 8 cells, each with one size, two profiles and 20 deals, 200 parameter rows),
with no calyx, so it has no megamat stage error, no KC stage, no held-out panel's somata and no read on the APL16
input. Its letter is (c): no cell with the dendrites' profile passes at the PN stage, so megamat was not read with a
term and no olfsysm option was written. Its one-size cells are E205's saved cells, which are not drawn either (ruled
2026-12-23 by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-23 00:25).
Not drawn: E207, a sensitivity to lateral inhibition per glomerulus at the antennal lobe's stage, held to the recorded PN
dendrites: steps 0 and 1 and amendment a1's fits ran the PN stage alone (E135's numpy port), with no calyx. a1's step 2 is
six megamat reads on the hemibrain's wiring and M1, fewer than four wirings, megamat alone with no held-out panel and no read
on the APL16 input: the base (A1's saved megamat run, drawn under E136), the kept rung's table of PN rates (family-Wa) and
its permuted table, a control. Megamat's stage error changes by -0.022 (standard error 0.011) against the held-out half,
inside the bar of 0.063, so its point would be open if drawn (ruled 2026-12-31 by a Fable subagent, claude-fable-5-2, spawned
from viki 2026-12-31 16:42).
Not drawn: E209, what the antennal lobe's wiring predicts, class of connection by class: no model was run. It sets synapse
counts of the hemibrain's and the male CNS's antennal lobes against E135's recordings and measured gains, E207's fitted
sensitivities and Hong and Wilson 2015's table, with dealt labels as the control. Its letter is (d), so step 3, its only
step with a model, was not run (ruled 2026-12-31 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 16:42).
A variant at fixed scales that carries a fitted arm's parameters (E139's B and K, E141's arms, E142's arms, E144's
settings: A1's APL→bouton ×0.155 or KC–KC rise, fitted on S against the fit half) is read as a fitted one, where those
were not fitted: on wirings outside S and, at the megamat stages, against the held-out half; each experiment's own
classes are read there. E144's change is from each male calyx's own family (E130's fit of the family on that calyx,
as each of the hemibrain's wirings has its own fit of the family), added to that family's own value against all the
flies, and its points are hollow (ruled 2026-11-26 by a Fable subagent, claude-fable-5-2, spawned from viki 19:31).
Not read (nothing of their own to draw): E137, the held-out panels read like for like (new readings of the flies,
with the family and yardsticks re-read); E138, the odors that carry the strength error (no simulation, saved runs'
entries); E140, aa at the step from the claws to the somata (no simulation; its step 1 did not run); E143, the megamat
stage error through the flies' sampling (no simulation; resamples of the flies under saved runs).
An experiment counts once it is completed in the experiment index (`--include E<n>` dates a running one now, for a
preview). Writes, under <shared>/results/summary_progress/:

    stage_progress_points.csv   one row per experiment, variant and series (drawn or not, and why)
    stage_progress_best.csv     the running best per series, with each step from the best before it, the
                                series' spread and whether the step is a near-tie
    stage_progress_plot.html    the plot (inline SVG + script), inserted by md_to_artifact.py's `%%% html <path>` line

Usage (reports/build_summary.py runs it; `--skip-stage-progress-plot` there skips it):
    ./venv/bin/python reports/summary_stage_progress_plot.py [--include E136]
"""
from __future__ import annotations

import argparse
import html
import json
from datetime import datetime
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

from kcq import harness as H
from reports.report_values import verdict_words

OUT = H.shared_dir() / 'results' / 'summary_progress'
RESULTS = H.shared_dir() / 'results'
STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
WIRINGS = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
T_WIRINGS = ('P3', 'P4', 'M2', 'M3')
MIN_WIRINGS = 4               # a variant read on fewer wirings has no point
READING = 'curve_noise'       # every stage's default reading (kcq.stage_readings.DEFAULT_READINGS)
IMPROVE_SE = 2.0              # E136's bar: a fall of this many standard errors over wirings (its IMPROVE_SE)

# series: key -> (label, panel); panel 'stage' (one-fly units) or 'apl' (the APL effect, a description)
SERIES: Dict[str, tuple] = {
    'stage_error': ('the megamat stage error, strength by odor', 'stage'),
    'pn_dendrite': ('PN dendrites, strength by odor', 'stage'),
    'pn_bouton': ('PN boutons, strength by odor', 'stage'),
    'kc_claw': ('KC claws, strength by odor', 'stage'),
    'kc_soma': ('KC somata, strength by odor', 'stage'),
    'validation2': ('KC somata on validation2', 'stage'),
    'cmix': ('KC somata on the control mixtures, as uploaded', 'stage'),
    'apl16_on': ('KC somata on the APL16 panel, APL on', 'stage'),
    'apl16_off': ('KC somata on the APL16 panel, APL off', 'stage'),
    'apl_loss': ('the APL-effect loss, calibrated readout', 'apl'),
    'apl_pattern': ('its pattern part', 'apl'),
}
SERIES_COLORS = {
    'stage_error': ('#1f2328', '#e6edf3'),
    'pn_dendrite': ('#2a78d6', '#3987e5'), 'pn_bouton': ('#83b1ed', '#8cbaf7'),
    'kc_claw': ('#1baf7a', '#199e70'), 'kc_soma': ('#008300', '#2a9d2a'),
    'validation2': ('#eda100', '#c98500'), 'cmix': ('#e87ba4', '#d55181'),
    'apl16_on': ('#bc4c00', '#e0823d'), 'apl16_off': ('#f0a875', '#f4b88f'),
    'apl_loss': ('#8250df', '#a475f9'), 'apl_pattern': ('#c2a5f0', '#c9b0fb'),
}
Y_MAX = {'stage': 2.0, 'apl': 0.12}


def _mean(x) -> float:
    x = pd.Series(list(x), dtype=float).dropna()
    return float(x.mean()) if len(x) else np.nan


def _per_wiring(rows: pd.DataFrame, col: str = 'view_strength') -> pd.DataFrame:
    """From one variant's rows (stage, wiring, `col`) at the megamat stages: per wiring each stage's value and the
    megamat stage error (the root mean square over the four stages); empty without all four."""
    p = rows.pivot_table(index='wiring', columns='stage', values=col, aggfunc='first')
    if not set(STAGES) <= set(p.columns):
        return pd.DataFrame()
    p = p[list(STAGES)].dropna()
    p['stage_error'] = np.sqrt((p[list(STAGES)] ** 2).mean(axis=1))
    return p


def _point(exp, variant, series, value, reading, drawn=True, filled=True, why='', **popup) -> dict:
    """One variant's value on one series: `value` as drawn, `drawn` False for no point, `filled` False for a hollow one
    (`why` says which and why); `popup` the fitted variant's details (arm and family readings, change, se, bar, class,
    the control's fall)."""
    return dict(exp=exp, variant=variant, series=series, value=value, reading=reading, drawn=bool(drawn),
                filled=bool(filled and drawn), why=why, popup=json.dumps(popup) if popup else '')


HOLDS = 'holds'
RULE3 = ('not a hold (rule 3: a fall that is megamat only, or bought at another stage or view, is no improvement; '
         'ruled 2026-11-26 by a Fable subagent, claude-fable-5-2, spawned from viki 19:30)')
NOT_HELD = 'a response rate not held at its target (not at the operating point)'


def _class_hollow(cls: Optional[str], reasons: Sequence[str] = ()) -> Optional[str]:
    """Why a variant's points are hollow by its class: None for a variant its experiment classes as holding (rule 3),
    else its other class or its lack of one (a staircase steps only on the family's readings and on a hold)."""
    if cls == HOLDS:
        return None
    if not cls or str(cls).startswith('no class'):
        return 'no class' + (': ' + '; '.join(reasons) if reasons else '')
    return f'{cls}: {RULE3}'


def _hold_fails(reasons: Sequence[str]) -> List[str]:
    """The reasons that say a hold failed: a variant with any has no point (NOT_HELD)."""
    return [str(r) for r in reasons or [] if str(r).startswith('a hold fails')]


def _e134_dir() -> Path:
    return RESULTS / 'E134_population_baseline'


def _e136_dir() -> Path:
    return RESULTS / 'E136_stage_population_fit' / 'measure_strength'


def levels() -> Dict[str, float]:
    """Each series' level: the unrefitted best family held at the megamat flies' response rate (E134's held runs), the
    mean over its eight wirings against all the flies; the APL16 panel from its own fits (E134's writeup_apl16_models.csv,
    curve and noise), the APL effect from E136's score of the same runs (score_apl16.csv) when present."""
    d = _e134_dir()
    t = pd.read_csv(d / 'score_stage_table.csv')
    t = t[(t.group == 'megamat_held') & (t.reading == READING) & (t.condition == 'on') & (t.panel == 'megamat')
          & t.wiring.isin(WIRINGS)]
    p = _per_wiring(t)
    out = {k: float(p[k].mean()) for k in p.columns}
    pan = pd.read_csv(d / 'writeup_panels.csv').set_index('panel')
    for k in ('validation2', 'cmix'):
        if k in pan.index:
            out[k] = float(pan.loc[k, 'held_strength'])
    a = pd.read_csv(d / 'writeup_apl16_models.csv')
    for c in ('on', 'off'):
        x = a[(a.model == 'the best family, eight wirings') & (a.condition == c)]
        if len(x):
            out[f'apl16_{c}'] = float(x.curve_noise_strength.iloc[0])
    pa = _e136_dir() / 'score_apl16.csv'
    if pa.exists():
        f = pd.read_csv(pa)
        f = f[f.arm == 'family']
        if len(f):
            out.update(apl_loss=_mean(f.cal_loss), apl_pattern=_mean(f.cal_pattern))
    return out


def e134_points() -> List[dict]:
    """E134's variants: the best family held at the megamat flies' response rate (the level itself) and as fitted, each
    on its eight wirings and fitted to no flies, so drawn at its own value; the beside models, read on one wiring each,
    have no point."""
    d = _e134_dir()
    t = pd.read_csv(d / 'score_stage_table.csv')
    t = t[(t.reading == READING) & (t.condition == 'on') & (t.panel == 'megamat') & t.stage.isin(STAGES)
          & ~t.wiring.isin(['mean', 'common'])]
    pan = pd.read_csv(d / 'writeup_panels.csv').set_index('panel')
    apl = pd.read_csv(d / 'writeup_apl16_models.csv')
    lv = levels()
    out = []
    groups = {'megamat_held': ("the best family, held at the megamat flies' response rate", 'held_strength'),
              'megamat_fitted': ('the best family, as fitted', 'fitted_strength')}
    for g, (label, pcol) in groups.items():
        p = _per_wiring(t[t.group == g])
        reading = f'{len(p)} wirings against all flies'
        for k in p.columns:
            out.append(_point('E134', label, k, float(p[k].mean()), reading))
        for k in ('validation2', 'cmix'):
            if k in pan.index:
                out.append(_point('E134', label, k, float(pan.loc[k, pcol]), 'eight wirings against all flies'))
        for c in ('on', 'off'):
            x = apl[(apl.model == 'the best family, eight wirings') & (apl.condition == c)]
            if len(x):
                out.append(_point('E134', label, f'apl16_{c}', float(x.curve_noise_strength.iloc[0]),
                                  "the APL16 panel: the family's own fits on eight wirings, against all recordings"))
        for k in ('apl_loss', 'apl_pattern'):
            if k in lv:
                out.append(_point('E134', label, k, lv[k], "the family's own APL16 fits on eight wirings (read in "
                                  "E136's score)"))
    beside = sorted(set(t.group) - set(groups))
    for g in beside:
        out.append(_point('E134', g.replace('_megamat', '').replace('_', ' '), 'stage_error', np.nan, 'one wiring',
                          drawn=False, why='read on fewer than four wirings'))
    return out


E135_ARMS = {'imposed': 'the recorded dendrites imposed', 'imposed_dff': 'the recorded dendrites imposed, table in dF/F',
             'R1': "R1 (the PN stage's global parameters fitted to the dendrites)",
             'rung': 'R3 (the highest kept rung)', 'imposed_route2_repeat': 'route 2 (the solved input), real wiring'}
# E135's dendrites are fitted to or set from all the PN flies, so its dendrite values and the stage errors that hold
# them are hollow
E135_HOLLOW = ('pn_dendrite', 'stage_error')
# and E135 was scored without rule 3's classes, so every point of it is hollow (ruled 2026-11-26)
E135_NO_CLASS = 'no class: scored without the classes of rule 3'


def e135_points() -> List[dict]:
    """E135's arms but the permuted controls: the megamat stages and the APL16 panel (score_scores.csv, the default
    reading), the calibrated APL effect (score_apl_effect.csv), on eight wirings and fitted to no KC or bouton flies, so
    drawn at their own values; every point hollow (scored without rule 3's classes; the dendrites and the stage errors
    that hold them also set from the PN flies, E135_HOLLOW); no point for an arm on fewer than four wirings or outside
    the realism bands (score_realism.csv)."""
    d = RESULTS / 'E135_antennal_lobe_dendrites'
    s = pd.read_csv(d / 'score_scores.csv')
    s = s[(s.reading == READING) & ~s.wiring.isin(['mean', 'common'])]
    real = pd.read_csv(d / 'score_realism.csv')
    ae = pd.read_csv(d / 'score_apl_effect.csv')
    out = []
    for arm, label in E135_ARMS.items():
        bad = [f for f in real[real.arm == arm].realism_flag if isinstance(f, str) and f.strip()]
        p = _per_wiring(s[(s.group == f'megamat_{arm}') & (s.condition == 'on') & (s.panel == 'megamat')
                          & s.stage.isin(STAGES)])
        drawn, why = True, ''
        if bad:
            drawn, why = False, 'outside the realism bands: ' + bad[0]
        elif len(p) < MIN_WIRINGS:
            drawn, why = False, f'read on {len(p)} wiring{"s" if len(p) != 1 else ""}'
        reading = f'{len(p)} wiring{"s" if len(p) != 1 else ""} against all flies'
        for k in p.columns:
            hw = ('the PN dendrites are fitted to or set from all the PN flies; ' if k in E135_HOLLOW else '') + \
                E135_NO_CLASS
            out.append(_point('E135', label, k, float(p[k].mean()), reading, drawn, False, why or hw))
        a = s[(s.group == f'apl16_{arm}') & (s.stage == 'kc_soma') & (s.panel == 'apl16')]
        for c in ('on', 'off'):
            x = a[a.condition == c]
            if len(x):
                out.append(_point('E135', label, f'apl16_{c}', _mean(x.view_strength),
                                  f'the APL16 panel, {x.wiring.nunique()} wirings, against all recordings',
                                  drawn and x.wiring.nunique() >= MIN_WIRINGS, False, why or E135_NO_CLASS))
        e = ae[ae.arm == arm]
        if len(e):
            for k, col in (('apl_loss', 'cal_apl_effect_rmse'), ('apl_pattern', 'cal_apl_effect_rmse_centered')):
                out.append(_point('E135', label, k, _mean(e[col]), f'{e.wiring.nunique()} wirings',
                                  drawn and e.wiring.nunique() >= MIN_WIRINGS, False, why or E135_NO_CLASS))
    return out


E136_ARMS = {'A0': 'A0, the family refitted', 'A1': 'A1, with the PN normalization searched',
             'A2': "A2, APL's inhibition of the claws as a gain", 'A3': 'A3, the per-claw threshold free',
             'A4': 'A4, without the inhibition among KCs'}
E136_PANELS = {'validation2': 'validation2/validation2/on', 'cmix': 'mixtures/cmix/on', 'apl16_on': 'apl16/apl16/on',
               'apl16_off': 'apl16/apl16/off'}


def e136_points() -> List[dict]:
    """E136's arms but the permuted control (fitted): each drawn at the level plus its change from the unrefitted family
    on T (classes.json: against the held-out half at the megamat stages, against all the panel's flies on a held-out
    panel; the APL effect from score_apl16.csv, the mean over T of the arm minus the family); hollow unless classed
    as holding (rule 3; `_class_hollow`); no point outside the realism bands (any wiring's flag in score_apl16.csv)."""
    d = _e136_dir()
    cl = json.loads((d / 'classes.json').read_text()) if (d / 'classes.json').exists() else {}
    if not cl.get('classes'):
        return []
    a = pd.read_csv(d / 'score_apl16.csv') if (d / 'score_apl16.csv').exists() else pd.DataFrame()
    lv = levels()
    cf = cl.get('control_fall')
    out = []
    for arm, label in E136_ARMS.items():
        r = cl['classes'].get(arm)
        if not r or r.get('cls') == 'reads missing':
            continue
        cls = r.get('cls')
        flags = [f for f in (a[a.arm == arm].realism_flag if len(a) else []) if isinstance(f, str) and f.strip()]
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        hw = _class_hollow(cls, r.get('reasons') or [])
        filled = hw is None
        if drawn and not filled:
            why = hw
        comps = {'stage_error': (r.get('megamat') or {}, 'the held-out wirings (T) against the held-out half'),
                 **{s: ((r.get('stages') or {}).get(s) or {}, 'the held-out wirings (T) against the held-out half')
                    for s in STAGES},
                 **{k: ((r.get('panels') or {}).get(key) or {}, "the held-out wirings (T) against all the panel's flies")
                    for k, key in E136_PANELS.items()}}
        for k, (c, where) in comps.items():
            if not c.get('complete') or k not in lv:
                continue
            se = c.get('se')
            out.append(_point('E136', label, k, lv[k] + float(c['change']), where, drawn, filled, why,
                              arm=c.get('arm'), family=c.get('ref'), change=c.get('change'), se=se,
                              bar=-IMPROVE_SE * se if se is not None else None, cls=cls, control_fall=cf,
                              where=where))
        if len(a):
            fam = a[(a.arm == 'family') & a.wiring.isin(T_WIRINGS)].set_index('wiring')
            x = a[(a.arm == arm) & a.wiring.isin(T_WIRINGS)].set_index('wiring')
            for k, col in (('apl_loss', 'cal_loss'), ('apl_pattern', 'cal_pattern')):
                ws = [w for w in T_WIRINGS if w in x.index and w in fam.index]
                if len(ws) < MIN_WIRINGS or k not in lv:
                    continue
                ch = _mean(x.loc[ws, col] - fam.loc[ws, col])
                out.append(_point('E136', label, k, lv[k] + ch, 'the held-out wirings (T)', drawn, filled, why,
                                  arm=_mean(x.loc[ws, col]), family=_mean(fam.loc[ws, col]), change=ch, cls=cls,
                                  control_fall=cf, where='the held-out wirings (T)'))
    return out


# ---------------------------------------------------------------------------
# the readings shared by the adapters from E139 on: a variant's comparisons with the family (E136's `compare` dicts),
# from its experiment's classes or from its score tables, and its points at the level plus each change

T_HELD = 'the held-out wirings (T) against the held-out half'
T_PANEL = "the held-out wirings (T) against all the panel's flies"
ALL8 = 'all eight wirings against all the flies (fitted to none)'
ALL8_PANEL = "all eight wirings against all the panel's flies (fitted to none)"
# the series of the held-out panels and the APL effect: (panel, condition) of the score_panels tables, and the column
# of the score_apl16 tables
PANEL_SERIES = {'validation2': ('validation2', 'on'), 'cmix': ('cmix', 'on'), 'apl16_on': ('apl16', 'on'),
                'apl16_off': ('apl16', 'off')}
APL_SERIES = {'apl_loss': 'cal_loss', 'apl_pattern': 'cal_pattern'}
# each series' spread in the classes' spreads (the family's SD over its eight wirings); the APL effect has none
SPREAD_KEYS = {'stage_error': 'stage', **{s: s for s in STAGES}, **E136_PANELS}


def _compare(arm_v: Dict[str, float], base_v: Dict[str, float], spread: float, wirings: Sequence[str]) -> dict:
    """E136's `compare` (experiments/E136_stage_population_fit.py) on table values (per wiring): the change over
    `wirings` (the variant minus the family on the same wiring), its standard error over the wirings (the larger of
    half the spread and the changes' SD over sqrt(n)) and the two means; incomplete where a wiring is missing."""
    ch = [arm_v[w] - base_v[w] for w in wirings if w in arm_v and w in base_v
          and np.isfinite(arm_v[w]) and np.isfinite(base_v[w])]
    if len(ch) < len(wirings) or not len(ch):
        return dict(n=len(ch), complete=False)
    sd = float(np.std(ch, ddof=1)) if len(ch) > 1 else np.nan
    se = float(max(spread / 2.0 if np.isfinite(spread) else 0.0, sd / np.sqrt(len(ch))))
    return dict(n=len(ch), complete=True, change=float(np.mean(ch)), se=se, spread=spread,
                arm=float(np.mean([arm_v[w] for w in wirings])), ref=float(np.mean([base_v[w] for w in wirings])))


def _by_wiring(df: pd.DataFrame, key: str, name: str, value: str, **sel) -> Dict[str, float]:
    """{wiring: value} of the rows of `df` whose `key` column is `name` (and each `sel` column its value)."""
    x = df[df[key].astype(str) == name]
    for c, v in sel.items():
        x = x[x[c].astype(str) == str(v)]
    return {str(w): float(v) for w, v in zip(x.wiring, x[value]) if str(w) not in ('mean', 'common', 'mean_S',
                                                                                    'mean_T')}


def _class_comps(r: dict, where: str = T_HELD, panel_where: str = T_PANEL) -> Dict[str, tuple]:
    """A classes record's comparisons (E136's form: 'megamat', 'stages', 'panels'), per series with where it was read."""
    return {'stage_error': (r.get('megamat') or {}, where),
            **{s: ((r.get('stages') or {}).get(s) or {}, where) for s in STAGES},
            **{k: ((r.get('panels') or {}).get(key) or {}, panel_where) for k, key in E136_PANELS.items()}}


def _table_comps(mega: pd.DataFrame, panels: pd.DataFrame, apl: pd.DataFrame, name: str, family: str,
                 wirings: Sequence[str], half: str, spreads: Dict[str, float], where: str, panel_where: str,
                 apl_where: str, key: str = 'variant', panel_key: str = 'arm', apl_key: str = 'arm') -> Dict[str, tuple]:
    """A variant's comparisons with `family` from its experiment's score tables, on `wirings`: the megamat stages and
    their stage error against `half` of the flies (score_megamat: 'stage' and each stage's column), the held-out panels'
    KC somata against all their flies (score_panels' 'error', strength by odor), the calibrated APL effect
    (score_apl16)."""
    out = {}
    if len(mega):
        for k, col in (('stage_error', 'stage'), *((s, s) for s in STAGES)):
            out[k] = (_compare(_by_wiring(mega, key, name, col, half=half),
                               _by_wiring(mega, key, family, col, half=half),
                               float(spreads.get(SPREAD_KEYS[k], np.nan)), wirings), where)
    if len(panels):
        p = panels[panels.stage.astype(str) == 'kc_soma'] if 'stage' in panels else panels
        for k, (pan, cond) in PANEL_SERIES.items():
            out[k] = (_compare(_by_wiring(p, panel_key, name, 'error', panel=pan, condition=cond),
                               _by_wiring(p, panel_key, family, 'error', panel=pan, condition=cond),
                               float(spreads.get(SPREAD_KEYS[k], np.nan)), wirings), panel_where)
    out.update(_apl_comps(apl, name, family, wirings, apl_where, apl_key))
    return out


def _apl_comps(apl: pd.DataFrame, name: str, family: str, wirings: Sequence[str], where: str,
               key: str = 'arm') -> Dict[str, tuple]:
    """The calibrated APL effect's loss and pattern part (score_apl16's cal_loss, cal_pattern): the variant minus the
    family on `wirings`, with no standard error (as E136's adapter reads it)."""
    out = {}
    if not len(apl):
        return out
    for k, col in APL_SERIES.items():
        c = _compare(_by_wiring(apl, key, name, col), _by_wiring(apl, key, family, col), np.nan,
                     wirings)
        out[k] = (dict(c, se=None), where)
    return out


def _flags(apl: pd.DataFrame, name: str, key: str = 'arm') -> List[str]:
    """The realism flags of a variant's APL16 reads (score_apl16's realism_flag), as '<wiring>: <flag>'."""
    if not len(apl) or 'realism_flag' not in apl:
        return []
    x = apl[(apl[key].astype(str) == name) & ~apl.wiring.astype(str).isin(['mean', 'common'])]
    return [f'{w}: {f}' for w, f in zip(x.wiring, x.realism_flag) if isinstance(f, str) and f.strip()]


def _emit(exp: str, label: str, comps: Dict[str, tuple], lv: Dict[str, float], drawn: bool = True, why: str = '',
          hollow: Optional[Dict[str, str]] = None, cls: Optional[str] = None, control_fall: Optional[float] = None,
          fitted: bool = True, level_note: Optional[str] = None,
          own: Optional[Dict[str, tuple]] = None) -> List[dict]:
    """A variant's points: each complete comparison drawn at the series' level plus its change (`lv`, `levels`), with
    the popup's readings; `hollow` the series drawn open, by reason ('*' every series); `fitted` False for a variant
    fitted to no flies, read on all eight wirings (no bar: the class is read elsewhere); `level_note` names a level
    that is not the unrefitted family's (E144's calyx families), and the popup then gives it; `own` per series a
    variant's comparison with its own base when that base is not the family, as (comparison, the base in words): the
    popup gives that change beside the one drawn (E163's arms at the weaker normalization). None complete: one row on
    the stage error, not drawn, saying why."""
    hollow, own = hollow or {}, own or {}
    out = []
    for k, (c, where) in comps.items():
        if not c.get('complete') or k not in lv:
            continue
        se = c.get('se')
        hw = hollow.get(k, hollow.get('*'))
        oc, ob = own.get(k, ({}, ''))
        out.append(_point(exp, label, k, lv[k] + float(c['change']), where, drawn, hw is None,
                          why if (why or not drawn) else (hw or ''), arm=c.get('arm'), family=c.get('ref'),
                          change=c.get('change'), se=se, bar=-IMPROVE_SE * se if fitted and se is not None else None,
                          cls=cls, control_fall=control_fall, where=where,
                          **(dict(level=lv[k], level_note=level_note) if level_note else {}),
                          **(dict(own_base=ob, own_change=oc.get('change'), own_arm=oc.get('arm'),
                                  own_ref=oc.get('ref')) if oc.get('complete') else {})))
    if not out:
        out.append(_point(exp, label, 'stage_error', np.nan, '-', drawn=False,
                          why=why or 'no comparison with the family on four wirings or more'))
    return out


def _undrawn(exp: str, label: str, why: str) -> dict:
    """A variant with no point (a control, a reference, a beside arm drawn under its own experiment), on the stage
    error, saying why."""
    return _point(exp, label, 'stage_error', np.nan, '-', drawn=False, why=why)


E139_LABELS = {'F_inhadd100': "the family's calyx, pn_inhadd 100", 'F_inhadd314': "the family's calyx, pn_inhadd 314",
               'F_inhadd1000': "the family's calyx, pn_inhadd 1000",
               'F_inhadd3141': "the family's calyx, pn_inhadd 3141",
               'B_inhadd314': 'APL→bouton ×0.155, pn_inhadd 314', 'B_inhadd1000': 'APL→bouton ×0.155, pn_inhadd 1000',
               'K_inhadd1000': 'KC–KC ×3.24, pn_inhadd 1000', 'A0_inhadd314': 'A0 refitted at pn_inhadd 314'}


def e139_points() -> List[dict]:
    """E139's settings: F at the four rungs (the family's calyx, a ladder of the normalization fitted to no flies) on
    all eight wirings against all the flies (score_megamat.csv's 'all' half, score_panels.csv, score_apl16.csv),
    the class beside as read on T; B and K (A1's APL→bouton ×0.155 or KC–KC ×3.24, fitted on S against the fit half)
    and step 3's refit A0 at 314 on T against the held-out half (classes.json; the APL effect on T from
    score_apl16.csv); hollow unless classed as holding (rule 3: every one of them), no point outside the realism bands
    or with a hold that fails; A1 beside is E136's arm."""
    d = RESULTS / 'E139_normalization_ladder'
    cl = json.loads((d / 'classes.json').read_text())
    mega, pan, apl = (pd.read_csv(d / f) for f in ('score_megamat.csv', 'score_panels.csv', 'score_apl16.csv'))
    lv, spreads = levels(), cl.get('spreads') or {}
    ref = cl.get('reference', 'family')
    out = []
    for v in [*cl.get('variants', []), *cl.get('fitted', [])]:
        r = cl['classes'].get(v) or {}
        label, cls = E139_LABELS.get(v, v), r.get('cls')
        flags = _flags(apl, v)
        if _hold_fails(r.get('reasons')):
            out.append(_undrawn('E139', label, NOT_HELD + ': ' + '; '.join(_hold_fails(r.get('reasons')))))
            continue
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        hw = _class_hollow(cls, r.get('reasons') or [])
        hollow = {'*': hw} if hw else None
        if r.get('setting') == 'F':
            comps = _table_comps(mega, pan, apl, v, ref, WIRINGS, 'all', spreads, ALL8, ALL8_PANEL,
                                 'all eight wirings (fitted to none)')
            out += _emit('E139', label, comps, lv, drawn, why, hollow,
                         f'{cls} (its class, read on T against the held-out half)', fitted=False)
        else:
            comps = {**_class_comps(r), **_apl_comps(apl, v, ref, T_WIRINGS, 'the held-out wirings (T)')}
            out += _emit('E139', label, comps, lv, drawn, why, hollow, cls, r.get('control_fall'))
    if cl.get('beside_arm'):
        out.append(_undrawn('E139', f"{cl['beside_arm']} (beside)", "E136's arm, drawn under E136"))
    return out


E141_LABELS = {'D1.8_inhadd1000': "D1.8: KC–KC ×1.8, on E139's B at 1000",
               'D5.8_inhadd1000': "D5.8: KC–KC ×5.83, on E139's B at 1000",
               'N_inhadd1000': "N: KC–KC ×3.24 with APL on, ×1 with APL off, on E139's B at 1000",
               'G_inhadd1000': "G: APL's inhibition of the claws as a gain, KC–KC ×1, on E139's B at 1000",
               'P_inhadd1000': "P: a uniform neuron in the matrix's place, on E139's B at 1000",
               'T_inhadd1000': "T: one neuron per KC type, on E139's B at 1000",
               'S_inhadd1000': "S: the matrix shuffled within type pairs, on E139's B at 1000"}


def e141_points() -> List[dict]:
    """E141's arms, all at E139's B at 1000 (A1's APL→bouton ×0.155, fitted on S against the fit half), so read as
    fitted: on T against the held-out half (classes.json; the APL effect on T from score_apl16.csv); hollow unless
    classed as holding (rule 3: D1.8 and D5.8 hold); no point outside the realism bands (classes.json's flagged
    wirings or score_apl16.csv's flags: S, P), with a hold that fails (T) or with no comparison on T; B and K beside are
    E139's, A1 E136's."""
    d = RESULTS / 'E141_kckc_rise_forms'
    cl = json.loads((d / 'classes.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv')
    lv, ref = levels(), cl.get('reference', 'family')
    out = []
    for v in cl.get('variants', []):
        r = cl['classes'].get(v) or {}
        label, cls = E141_LABELS.get(v, v), r.get('cls')
        flags = [f'{w}: {f}' for w, f in (r.get('flagged_wirings') or {}).items()] or _flags(apl, v)
        comps = {**_class_comps(r), **_apl_comps(apl, v, ref, T_WIRINGS, 'the held-out wirings (T)')}
        if flags:
            drawn, why = False, 'outside the realism bands: ' + flags[0]
        elif _hold_fails(r.get('reasons')):
            drawn, why = False, NOT_HELD + ': ' + '; '.join(_hold_fails(r.get('reasons')))
        elif not (r.get('megamat') or {}).get('complete'):
            drawn, why = False, 'no reading on T: ' + '; '.join(r.get('reasons') or [str(cls)])
        else:
            drawn, why = True, ''
        hw = _class_hollow(cls, r.get('reasons') or [])
        out += _emit('E141', label, comps, lv, drawn, why, {'*': hw} if hw else None, cls, r.get('control_fall'))
    for v in cl.get('beside_e139') or []:
        out.append(_undrawn('E141', f'{v} (beside)', "E139's setting, drawn under E139"))
    if cl.get('beside_arm'):
        out.append(_undrawn('E141', f"{cl['beside_arm']} (beside)", "E136's arm, drawn under E136"))
    return out


E142_LABELS = {'E142_a1stage_imposed': "the dendrites imposed on A1's own PN stage (the amended main arm)",
               'E142_imposed_aplpn': "the dendrites imposed on the family's PN stage, APL→bouton ×0.155 alone",
               'E142_imposed_a1': "the dendrites imposed on the family's PN stage, A1's two calyx factors (the lock's "
                                  "main arm)"}
# E142's dendrites are set from all the PN flies (imposed), so its dendrite values and the stage errors that hold them
# are hollow
E142_HOLLOW = ('pn_dendrite', 'stage_error')
E142_NO_CLASS = "no class of rule 3: the step's own classes, not a hold"


def e142_points() -> List[dict]:
    """E142's step-1 arms with A1's calyx factors (fitted on S against the fit half), read as fitted: on T against the
    held-out half (score_step1_megamat.csv), the APL16 somata on T (score_step1_panels.csv) and the APL effect on T
    (score_step1_apl16.csv), each against the unrefitted family there; every point hollow (scored with the step's own
    classes, not rule 3's; the dendrites and the stage error also set from all the PN flies); no point for an arm
    whose hold fails (the lock's main arm, NOT_HELD); the class as amended (step1_classes.json) in the popup. No point
    for the permuted controls, for the arms read on fewer than four wirings (stopped by claim) and for E135's imposed
    arms re-scored beside (drawn under E135)."""
    d = RESULTS / 'E142_dendrite_bouton_step'
    sc = json.loads((d / 'step1_classes.json').read_text())
    mega, pan, apl = (pd.read_csv(d / f) for f in ('score_step1_megamat.csv', 'score_step1_panels.csv',
                                                   'score_step1_apl16.csv'))
    e136 = _e136_dir() / 'classes.json'
    spreads = {**(json.loads(e136.read_text()).get('spreads', {}) if e136.exists() else {}), **sc.get('spreads', {})}
    lv = levels()
    carry, hides = sc['classes'].get('dendrites_carry') or {}, sc['classes'].get('apl_hides_step') or {}
    n_read: Dict[str, int] = {}
    for row in sc.get('holds_table') or []:
        if str(row.get('panel', 'megamat')) == 'megamat':
            n_read[row['variant']] = int(row['n_read'])
    out = []
    for v in sc.get('variants', []):
        if v in ('family', 'A1'):
            continue
        label = E142_LABELS.get(v, v)
        if v.startswith('E135_'):
            out.append(_undrawn('E142', label, "E135's arm re-scored beside, drawn under E135"))
            continue
        if v.endswith('_perm'):
            out.append(_undrawn('E142', label, 'a permuted control'))
            continue
        if n_read.get(v, 0) < MIN_WIRINGS:
            out.append(_undrawn('E142', label, f'read on {n_read.get(v, 0)} of 8 wirings (the rest stopped by claim '
                                                'after a hold failed)'))
            continue
        bad = sc.get('holds_failed', {}).get(v) or []
        flags = _flags(apl, v, 'variant')
        if bad:
            out.append(_undrawn('E142', label, f'{NOT_HELD}: a hold fails on {len(bad)} of 8 wirings'))
            continue
        if v == carry.get('arm'):
            cls = f"the dendrites carry under the calyx that holds: {carry.get('cls')}"
        elif v in (hides.get('kept') or []):
            cls = f"APL at the boutons hides the step: {hides.get('cls')}"
        else:
            cls = 'no class'
        # scored without rule 3's classes, so hollow at every series (ruled 2026-11-26)
        hollow = {'*': E142_NO_CLASS,
                  **{k: 'the PN dendrites are set from all the PN flies (imposed); ' + E142_NO_CLASS
                     for k in E142_HOLLOW}}
        comps = _table_comps(mega, pan, apl, v, 'family', T_WIRINGS, 'held', spreads, T_HELD, T_PANEL,
                             'the held-out wirings (T)', apl_key='variant')
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        out += _emit('E142', label, comps, lv, drawn, why, hollow, cls)
    return out


E144_CALYCES = {'H': "the hemibrain with 'argmax' claws", 'L': "the male CNS's left calyx",
                'R': "the male CNS's right calyx"}
E144_SETTINGS = {'F': 'F (pn_inhadd 1000)', 'B': 'B (pn_inhadd 1000, APL→bouton ×0.155)',
                 'D1.8': "D1.8 (B with the calyx's KC–KC ×1.8)", 'A1': "A1 (B with the calyx's KC–KC ×3.24)",
                 'D5.8': "D5.8 (B with the calyx's KC–KC ×5.83)", 'Dabs': "Dabs (B with L's KC–KC at 85.6)"}


E144_HOLLOW = ("a variant on another brain's wiring: drawn from its calyx's own family against all the flies plus its "
               "change from that family; no staircase steps on it")
# an E167 draw that holds of a form whose draws differ; {draws} as '<E167_DRAWS> <class>, ...'
E167_DRAWS_DIFFER = ("no class for the form at this dose: its draws differ ({draws}); a form's class is the one that its "
                     "draws share (E167's rule for two draws), and a class that differs between readings is no class "
                     "(ruled 2026-12-09 by a Fable subagent, claude-fable-5-2, spawned from atlas 04:57)")
E167_NO_FORM = 'no class: no reading of the form in score.json'


def _e144_levels(fam: str, wirings: Sequence[str], mega: pd.DataFrame, panels: pd.DataFrame,
                 apl: pd.DataFrame) -> Dict[str, float]:
    """A male calyx's levels: its own family (E130's fit of the family there) read against all the flies, the mean over
    `wirings` (the megamat stages and their stage error from score_megamat.csv's half 'all', the held-out panels' KC
    somata from score_panels.csv, the calibrated APL effect from score_apl16.csv), as `levels` reads the hemibrain's
    family over its eight wirings; a series missing on any of `wirings` has no level."""
    out = {}

    def put(k, v):
        if all(w in v and np.isfinite(v[w]) for w in wirings):
            out[k] = float(np.mean([v[w] for w in wirings]))
    if len(mega):
        for k, col in (('stage_error', 'stage'), *((s, s) for s in STAGES)):
            put(k, _by_wiring(mega, 'variant', fam, col, half='all'))
    if len(panels):
        p = panels[panels.stage.astype(str) == 'kc_soma'] if 'stage' in panels else panels
        for k, (pan, cond) in PANEL_SERIES.items():
            put(k, _by_wiring(p, 'variant', fam, 'error', panel=pan, condition=cond))
    if len(apl):
        for k, col in APL_SERIES.items():
            put(k, _by_wiring(apl, 'variant', fam, col))
    return out


def e144_points() -> List[dict]:
    """E144's settings on the male CNS's two calyces (and on the hemibrain with 'argmax' claws), each against its
    calyx's own family (E130's fit of the family there) on the same wirings. Ruled 2026-11-26 (a Fable subagent,
    claude-fable-5-2, spawned from viki 19:31): a setting on another brain's wiring is drawn from its calyx's own
    family's value against all the flies (`_e144_levels`) plus its change from that family (the megamat stages against
    the held-out half, as its settings carry A1's factors fitted on S against the fit half; the held-out panels against
    all their flies, classes.json; the APL effect on the same wirings, score_apl16.csv), and every such point is hollow
    (E144_HOLLOW). No point for a setting read on fewer than four wirings (every one on H's real wiring, F and Dabs),
    outside the realism bands, or without a class (L's D5.8, whose real wiring's hold failed); the calyces' families
    are the references."""
    d = RESULTS / 'E144_a1_malecns_calyces'
    cl = json.loads((d / 'classes.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv')
    mega = pd.read_csv(d / 'score_megamat.csv') if (d / 'score_megamat.csv').exists() else pd.DataFrame()
    panels = pd.read_csv(d / 'score_panels.csv') if (d / 'score_panels.csv').exists() else pd.DataFrame()
    out = []
    for v, r in cl['classes'].items():
        cx, st = r.get('calyx', v.split('_')[0]), r.get('setting', v.split('_', 1)[-1])
        label = f'{E144_CALYCES.get(cx, cx)}: {E144_SETTINGS.get(st, st)}'
        ws = list(r.get('wirings') or [])
        if len(ws) < MIN_WIRINGS:
            out.append(_undrawn('E144', label, f'read on {len(ws)} wiring{"s" if len(ws) != 1 else ""}'))
            continue
        cls, ref = r.get('cls'), r.get('reference', f'{cx}_family')
        if _hold_fails(r.get('reasons')):
            out.append(_undrawn('E144', label, NOT_HELD + ': ' + '; '.join(_hold_fails(r.get('reasons')))))
            continue
        if cls == 'no class':
            out.append(_undrawn('E144', label, 'no class: ' + '; '.join(r.get('reasons') or [])))
            continue
        flags = [f'{w}: {f}' for w, f in (r.get('flagged_wirings') or {}).items()] or _flags(apl, v, 'variant')
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        name = E144_CALYCES.get(cx, cx)
        where = f"{name}'s {len(ws)} wirings against the held-out half, beside the family's own fit there"
        pwhere = f"{name}'s {len(ws)} wirings against all the panel's flies, beside the family's own fit there"
        comps = {**_class_comps(r, where, pwhere),
                 **_apl_comps(apl, v, ref, ws, f"{name}'s {len(ws)} wirings, beside the family's own fit there",
                              'variant')}
        lv = _e144_levels(ref, ws, mega, panels, apl)
        out += _emit('E144', label, comps, lv, drawn, why, {'*': E144_HOLLOW}, cls, r.get('control_fall'),
                     level_note=f"{name}'s own family's ({len(ws)} wirings, all flies)")
    for cx in sorted({str(r.get('calyx')) for r in cl['classes'].values()}):
        out.append(_undrawn('E144', f'{E144_CALYCES.get(cx, cx)}: the family',
                            "the reference of its calyx's settings (E130's fit of the family there)"))
    return out


S_WIRINGS = tuple(w for w in WIRINGS if w not in T_WIRINGS)
E145_CELLS = ('X', 'F', 'W')


def _cell_points(exp: str, label: str, cell: dict, apl: pd.DataFrame, lv: Dict[str, float],
                 control_fall: Optional[float], cls: Optional[str] = None,
                 reasons: Optional[Sequence[str]] = None) -> List[dict]:
    """One fitted point read where it was not fitted (E145's cell record: E136's `compare` dicts in 'cls', its
    read wirings and read half): drawn at the level plus its change from the unrefitted family where it is read (the
    megamat stages against its read half, the held-out panels against all their flies, the APL effect on its read
    wirings from `apl`), with the control fit's fall in the popup; hollow unless its class holds (`cls`, default the
    record's); no point on fewer than four wirings, outside the realism bands or with a hold that fails."""
    r = cell.get('cls') or {}
    ws = list(cell.get('read_wirings') or [])
    if len(ws) < MIN_WIRINGS:
        return [_undrawn(exp, label, f'read on {len(ws)} wiring{"s" if len(ws) != 1 else ""}')]
    cls = r.get('cls') if cls is None else cls
    reasons = list(r.get('reasons') or []) if reasons is None else list(reasons)
    if _hold_fails(reasons):
        return [_undrawn(exp, label, NOT_HELD + ': ' + '; '.join(_hold_fails(reasons)))]
    variant = cell.get('variant', label)
    flags = _flags(apl, variant)
    drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
    name = 'T' if set(ws) == set(T_WIRINGS) else 'S' if set(ws) == set(S_WIRINGS) else f'{len(ws)} wirings'
    where = f"the read wirings ({name}) against the held-out half ({cell.get('read_half')})"
    comps = {**_class_comps(r, where, f"the read wirings ({name}) against all the panel's flies"),
             **_apl_comps(apl, variant, 'family', ws, f'the read wirings ({name})')}
    hw = _class_hollow(cls, reasons)
    return _emit(exp, label, comps, lv, drawn, why, {'*': hw} if hw else None, cls,
                 r.get('control_fall') if r.get('control_fall') is not None else control_fall)


def e145_points() -> List[dict]:
    """E145's three new cells, each A1's form fitted on one set of four wirings against one half of the flies and read
    on the other four against the other half (classes.json's `cells`, E136's form; `_cell_points`). Every cell is hollow
    by its class (rule 3: X has none, at KC–KC's bound; F one stage at another's cost; W strength at another view's
    cost). Cell A1 is E136's arm, drawn under E136."""
    d = RESULTS / 'E145_stage_fit_replication'
    cl = json.loads((d / 'classes.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv') if (d / 'score_apl16.csv').exists() else pd.DataFrame()
    lv, cf = levels(), cl.get('control_fall')
    out = []
    for c in E145_CELLS:
        cell = cl.get('cells', {}).get(c)
        if cell:
            out += _cell_points('E145', f"{c}: {cell.get('label', c)}", cell, apl, lv, cf)
    if (cl.get('cells') or {}).get('A1'):
        out.append(_undrawn('E145', 'A1 (beside)', "E136's arm, drawn under E136"))
    return out


E149_LOSSES = {'L1': 'strength and sharing', 'L0': 'strength'}


def e149_points() -> List[dict]:
    """E149's picks: the evaluation each megamat fit would have ended at under strength and sharing (L1; A1e46, Xe21,
    Fe86, We24), and F's strength pick as picked beside (L0; Fe116), each read at fixed parameters where its fit did not
    search (classes.json's `picks`, E145's cell records; `_cell_points`) with its final class (`cls_final`: rule 3 with
    E139's price and the no-class rules); all hollow by class (A1e46 and We24 megamat only, Xe21 and Fe116 one stage
    at another's cost, Fe86 no class, no better than the control fit)."""
    d = RESULTS / 'E149_two_view_picks'
    cl = json.loads((d / 'classes.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv') if (d / 'score_apl16.csv').exists() else pd.DataFrame()
    lv = levels()
    out = []
    for name, cell in (cl.get('picks') or {}).items():
        loss = E149_LOSSES.get(str(cell.get('loss')), str(cell.get('loss')))
        label = (f"{name}: cell {cell.get('cell')}'s pick under {loss}, evaluation {cell.get('eval')} "
                 f"({cell.get('label', '')})")
        cls = cell.get('cls_final', (cell.get('cls') or {}).get('cls'))
        reasons = cell.get('no_class_reasons')
        out += _cell_points('E149', label, cell, apl, lv, (cell.get('cls') or {}).get('control_fall'), cls,
                            reasons if reasons is not None else None)
    return out


ALL8_APL = 'all eight wirings (fitted to none)'
# E161's labels where its classes.json's description names other arms (T3); DL's is built from dl_choice
E161_LABELS = {'T3': 'T3: B1 with T1 (the breadth over all the odors on hand, on APL→KC at exponent 2 and on KC→APL at '
                     'exponent 1)'}


def _e161_label(v: str, r: dict, dl: Optional[dict] = None) -> str:
    """An E161 arm's label: its name and its description in classes.json (`spec.description`, '->' written '→'), T3
    spelled out, and DL with the power that E161's `choose_dl` chose (classes.json's `dl_choice`)."""
    if v in E161_LABELS:
        return E161_LABELS[v]
    if v == 'DL' and dl and dl.get('arm') and dl.get('power') is not None:
        return (f"DL: each KC's threshold times (drive / mean drive) ** {float(dl['power']):g}, the drive leaving the "
                f"read panel's odors out ({dl['arm']}'s power, the better of D1 and D2 on T)")
    return f"{v}: {str((r.get('spec') or {}).get('description') or v).replace('->', '→')}"


def e161_points() -> List[dict]:
    """E161's ten gain arms (B1, B2, T1, T2, T3, H1, H2, D1, D2, DL), each one KC-specific gain changed at fixed scales
    on the unrefitted family with both response rates held again: fitted to no flies, so read on all eight wirings
    against all the flies (classes.json's `all_eight`, E136's `compare`; the APL effect from score_apl16.csv), as
    E139's rungs F are, each drawn at the level plus its change from the family on the same wirings; hollow by class
    (rule 3: every arm does not improve), with the class of record (read on all eight wirings) in the popup. An arm
    without an all-eight record is read on T against all the flies. No point on fewer than four wirings, outside the
    realism bands or with a hold that fails; none for the controls K0, KP1 and KP2 (yardsticks, not models; KP2 also
    leaves a realism band on M3). Ruled 2026-12-04 by a Fable subagent, claude-fable-5-2, spawned from viki 02:08."""
    d = RESULTS / 'E161_kc_specific_gains'
    cl = json.loads((d / 'classes.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv')
    lv, ref, dl = levels(), cl.get('reference', 'family'), cl.get('dl_choice') or {}
    out = []
    for v in cl.get('gain_arms', []):
        r = cl['classes'].get(v) or {}
        label, cls = _e161_label(v, r, dl), r.get('cls')
        ws = list(r.get('wirings') or [])
        rec = r.get('all_eight') or r.get('on_T') or {}
        reasons = list(rec.get('reasons') or [])
        if len(ws) < MIN_WIRINGS:
            out.append(_undrawn('E161', label, f'read on {len(ws)} wiring{"s" if len(ws) != 1 else ""}'))
            continue
        if r.get('held') is False or _hold_fails(reasons) or r.get('holds_failed'):
            fails = _hold_fails(reasons) or [str(x) for x in r.get('holds_failed') or []] or \
                [str(r.get('why_no_class', 'not held'))]
            out.append(_undrawn('E161', label, NOT_HELD + ': ' + '; '.join(fails)))
            continue
        flags = _flags(apl, v)
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        hw = _class_hollow(cls, reasons)
        if r.get('all_eight'):
            comps = {**_class_comps(rec, ALL8, ALL8_PANEL), **_apl_comps(apl, v, ref, WIRINGS, ALL8_APL)}
            note = 'read on all eight wirings against all the flies'
        else:
            comps = {**_class_comps(rec, 'the held-out wirings (T) against all the flies (fitted to none)', T_PANEL),
                     **_apl_comps(apl, v, ref, T_WIRINGS, 'the held-out wirings (T)')}
            note = 'read on T against all the flies'
        out += _emit('E161', label, comps, lv, drawn, why, {'*': hw} if hw else None, f'{cls} (its class, {note})',
                     fitted=False)
    for v in cl.get('control_arms', []):
        flags = _flags(apl, v)
        out.append(_undrawn('E161', _e161_label(v, cl['classes'].get(v) or {}, dl),
                            'a control of the arms (a yardstick, not a model)'
                            + ('; also outside the realism bands: ' + flags[0] if flags else '')))
    return out


_NUMBER_WORDS = {1: 'one', 2: 'two', 3: 'three', 4: 'four', 5: 'five', 6: 'six', 7: 'seven', 8: 'eight'}
# E162's own classes (classes.json's `couplings[c].cls`) in words, for the popup beside E139's gate
E162_OWN = {'nothing': 'nothing',
            'between': 'values and no class (it moves on one to three of the wirings; ruled after the score, point 2)'}


def _e162_label(arm: str, d: dict) -> str:
    """An E162 arm's label: its name and its coupling between APL's arbor units in words (classes.json's
    `arms_detail[arm]`: `coupling`, `coupling_value`), and for a permuted control its draw."""
    c, val = str(d.get('coupling', '')), d.get('coupling_value')
    if c == 'max' and val is not None:
        out = f"{arm}: coupling {float(val):.1f} between APL's arbor units, the largest the time step allows"
    elif val is not None and float(val) == 0.0:
        out = f"{arm}: coupling 0 between APL's arbor units (the units uncoupled)"
    else:
        out = f"{arm}: coupling {c} between APL's arbor units"
    tables = str(d.get('tables', 'hemibrain'))
    if tables != 'hemibrain':
        out += f", the units permuted among the claws and among the boutons ({tables.replace('perm', 'draw ')})"
    return out


def e162_points() -> List[dict]:
    """E162's five couplings (U0, U0.3, U1, U3, Umax: the hemibrain's APL arbor as coupled units at the claws and the
    boutons, in the unrefitted family with its response counts held), fitted to no flies, so each read against all
    the flies on the five wirings it ran on (the hemibrain's and four re-drawn: classes.json's `wirings.U`): drawn at
    the series' level (the family on its eight wirings) plus the mean over its five wirings of the coupling minus the
    family on the same wiring and flies (`arms_detail[arm].gate`, E136's `compare` over the five; the APL effect from
    score_apl16.csv over the same five). Every point hollow by E139's gate (every coupling does not improve), with the
    experiment's own class beside it in the popup ('nothing', or values and no class for 0.3). No point on fewer than
    four wirings, outside the realism bands or with a hold that fails; none for the four permuted-unit reads (controls,
    on the hemibrain wiring only). Ruled 2026-12-04 by a Fable subagent, claude-fable-5-2, spawned from viki 05:12."""
    d = RESULTS / 'E162_local_apl'
    cl = json.loads((d / 'classes.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv') if (d / 'score_apl16.csv').exists() else pd.DataFrame()
    lv, ref = levels(), cl.get('reference', 'family')
    detail, couplings = cl.get('arms_detail') or {}, cl.get('couplings') or {}
    out = []
    for v in cl.get('arms') or list(detail):
        r = detail.get(v) or {}
        label = _e162_label(v, r)
        if str(r.get('tables', 'hemibrain')) != 'hemibrain':
            out.append(_undrawn('E162', label, 'a control of the couplings (the units permuted, read on the hemibrain '
                                               'wiring only; a yardstick, not a model)'))
            continue
        failed = set(r.get('failed_wirings') or [])
        ws = [w for w in (r.get('wirings') or (cl.get('wirings') or {}).get('U') or []) if w not in failed]
        if len(ws) < MIN_WIRINGS:
            out.append(_undrawn('E162', label, f'read on {len(ws)} wiring{"s" if len(ws) != 1 else ""}'))
            continue
        g = r.get('gate') or {}
        reasons = list(g.get('reasons') or [])
        if r.get('holds_failed') or _hold_fails(reasons):
            fails = _hold_fails(reasons) or [str(x) for x in r.get('holds_failed') or []]
            out.append(_undrawn('E162', label, NOT_HELD + ': ' + '; '.join(fails)))
            continue
        rf = r.get('realism_flags') or (cl.get('realism', {}).get(v) or {}).get('flagged') or {}
        flags = ([f'{w}: {f}' for w, f in rf.items()] if isinstance(rf, dict) else [str(f) for f in rf]) or \
            _flags(apl, v)
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        cls = g.get('cls', r.get('gate_cls'))
        hw = _class_hollow(cls, reasons)
        n, k = len(ws), len([w for w in ws if w != 'real'])
        its = (f"its {_NUMBER_WORDS.get(n, n)} wirings (the hemibrain's and {_NUMBER_WORDS.get(k, k)} re-drawn)"
               if 'real' in ws else f'its {_NUMBER_WORDS.get(n, n)} wirings')
        comps = {**_class_comps(g, f'{its}, against all the flies (fitted to none)',
                                f"{its}, against all the panel's flies (fitted to none)"),
                 **_apl_comps(apl, v, ref, ws, f'{its}, fitted to none')}
        own = (couplings.get(str(r.get('coupling'))) or {}).get('cls')
        note = (f"{cls} (E139's gate, over its {_NUMBER_WORDS.get(n, n)} wirings against all the flies); the "
                f"experiment's own class: {E162_OWN.get(own, own) if own else 'none recorded'}")
        out += _emit('E162', label, comps, lv, drawn, why, {'*': hw} if hw else None, note, g.get('control_fall'),
                     fitted=False)
    return out


# E163's arms and bases in words (its ARMS and BASES); C1's and C2's Hz at 314 come from the lock's quantile rule
E163_LEVELS = {'C1': 40.0, 'C2': 70.0}
E163_FORMS = {'G1': 'claw weights by synapse count',
              'G2a': 'the drive normalization from the ORN recordings at power 0.5',
              'G2b': 'the drive normalization from the ORN recordings at power 1',
              'N2': 'the claw coincidence rule at two claws'}
E163_BASES = {'fam': 'at the family', 'inhadd314': "at the family's calyx with the additive term 314"}
# the bases' saved runs as E163's score reads them (classes.json's `references`), in words
E163_REFERENCES = {'family': 'the unrefitted family',
                   'F_inhadd314': "the normalization ladder's setting at the additive term 314 (E139's F_inhadd314)"}


def _e163_label(arm: str, base: str, lock: Optional[dict] = None) -> str:
    """An E163 variant's label: its arm and its base in words; C1's and C2's per-claw threshold in Hz (at 314 the Hz
    at the same quantile of the claws' drive, the lock's `quantile_rule`)."""
    if arm in E163_LEVELS:
        q = (((lock or {}).get('quantile_rule') or {}).get('pooled') or {}).get(arm) or {}
        hz = float(q.get('level_fam', E163_LEVELS[arm]))
        if base == 'fam':
            form = f'a per-claw threshold of {hz:g} Hz'
        elif q.get('level_weak') is not None:
            form = (f"a per-claw threshold of {float(q['level_weak']):.1f} Hz (the quantile of the claws' drive that "
                    f"{hz:g} Hz is at the family)")
        else:
            form = f"a per-claw threshold at the quantile of the claws' drive that {hz:g} Hz is at the family"
    else:
        form = E163_FORMS.get(arm, arm)
    return f'{arm}: {form}, {E163_BASES.get(base, base)}'


def e163_points() -> List[dict]:
    """E163's ten variants (C1, C2, G1, G2a and G2b, each at the family and at the family's calyx with the additive
    term 314 of the antennal lobe's normalization), each one claw form at fixed scales with both response rates held
    again: fitted to no flies (the weaker base is a rung of the normalization with the family's calyx and carries no
    fitted factor), so each read on its wirings against all the flies and drawn at the series' level plus its mean
    change from the family on the same wirings (score_megamat.csv's half 'all', score_panels.csv and score_apl16.csv,
    their rows named 'family'): its own value, not its change from its own base. Hollow by its class (classes.json's
    `cls`, read against its own base: G1 at 314 and G2a at the family do not improve), with that class in the popup
    and, at 314, the change from its own base (the normalization ladder's setting) beside the one drawn. No point on
    fewer than four wirings, with a hold that fails (`held`, `holds_failed`, `failed_wirings`: C2 at both bases),
    outside a realism band on any wiring (`realism`: C1 at both bases, G1 at the family, G2a at 314, G2b at both),
    for part I's runs (the bases, drawn under E134 and E139), for N2 (not read) and for G1's reads on the hemibrain's
    wiring alone (one wiring of its eight). Ruled 2026-12-04 by a Fable subagent, claude-fable-5-2, spawned from viki
    09:12."""
    d = RESULTS / 'E163_claw_forms'
    cl = json.loads((d / 'classes.json').read_text())
    lock = json.loads((d / 'lock.json').read_text()) if (d / 'lock.json').exists() else {}
    mega, pan, apl = (pd.read_csv(d / f) if (d / f).exists() else pd.DataFrame()
                      for f in ('score_megamat.csv', 'score_panels.csv', 'score_apl16.csv'))
    lv, spreads = levels(), cl.get('spreads') or {}
    refs = cl.get('references') or {'fam': 'family', 'inhadd314': 'F_inhadd314'}
    out = []
    for v in cl.get('variants', []):
        r = cl['classes'].get(v) or {}
        arm, base = r.get('arm', v.split('_', 1)[0]), r.get('base', v.split('_', 1)[-1])
        label, ref = _e163_label(arm, base, lock), r.get('reference', refs.get(base, 'family'))
        ws = list(r.get('wirings') or [])
        rec = r.get('all_eight') or r.get('on_T') or {}
        reasons = list(rec.get('reasons') or [])
        if len(ws) < MIN_WIRINGS:
            out.append(_undrawn('E163', label, f'read on {len(ws)} wiring{"s" if len(ws) != 1 else ""}'))
            continue
        if r.get('held') is False or r.get('holds_failed') or r.get('failed_wirings') or _hold_fails(reasons):
            fails = [str(r['why_no_class'])] if r.get('why_no_class') else _hold_fails(reasons)
            failed = [str(x) for x in r.get('holds_failed') or []]
            out.append(_undrawn('E163', label, NOT_HELD + ': ' + '; '.join(fails or ['a hold fails'])
                                + (f" (failed holds: {', '.join(failed)})" if failed else '')))
            continue
        flags = [f'{w}: {f}' for w, f in (r.get('realism') or {}).items() if isinstance(f, str) and f.strip()] or \
            _flags(apl, v, 'name')
        if flags:
            out.append(_undrawn('E163', label, 'outside the realism bands: ' + '; '.join(flags)))
            continue
        cls = r.get('cls')
        hw = _class_hollow(cls, reasons or ([str(r['why_no_class'])] if r.get('why_no_class') else []))
        if set(ws) == set(WIRINGS):
            where, pwhere, awhere, note = ALL8, ALL8_PANEL, ALL8_APL, 'read on all eight wirings against all the flies'
        else:
            its = 'the held-out wirings (T)' if set(ws) == set(T_WIRINGS) else f'its {len(ws)} wirings'
            where, pwhere = (f'{its} against all the flies (fitted to none)',
                             f"{its} against all the panel's flies (fitted to none)")
            awhere, note = f'{its} (fitted to none)', f'read on {its} against all the flies'
        comps = _table_comps(mega, pan, apl, v, 'family', ws, 'all', spreads, where, pwhere, awhere, key='name',
                             panel_key='arm', apl_key='name')
        own = None
        if ref != 'family':
            # the class's own comparisons, against the base on the same wirings and flies, beside the one drawn
            base_words = E163_REFERENCES.get(ref, ref)
            own = {k: (c, base_words) for k, (c, _) in {**_class_comps(rec), **_apl_comps(apl, v, ref, ws, '', 'name')}
                   .items()}
            note = f'{cls} (its class, against its own base, {base_words}, {note})'
        else:
            note = f'{cls} (its class, {note})'
        out += _emit('E163', label, comps, lv, True, '', {'*': hw} if hw else None, note, rec.get('control_fall'),
                     fitted=False, own=own)
    for b, ref in refs.items():
        under = "the series' level, drawn under E134" if ref == 'family' else 'drawn under E139'
        out.append(_undrawn('E163', f"B: {E163_REFERENCES.get(ref, ref)} (part I, the base {E163_BASES.get(b, b)})",
                            f"a base of the arms, not a variant: part I's runs (B, C0 and G0) return it; {under}"))
    if cl.get('n2'):
        out.append(_undrawn('E163', f"N2: {E163_FORMS['N2']}", str(cl['n2'])))
    for v in dict.fromkeys(str(x.get('name')) for x in cl.get('hemibrain_g1') or []):
        arm, base = v.split('_', 1)
        out.append(_undrawn('E163', _e163_label(arm, base, lock) + ", on the hemibrain's wiring alone (beside)",
                            "read on one wiring of its eight (values and no class), beside its reading on all eight"))
    return out


# E164's arms in plain words (its ARMS' descriptions write the counts as symbols); an arm not named here is labelled
# from its classes.json description (`spec.description`, '->' written '→')
E164_LABELS = {
    'Q1': "Q1: the placement evened, a KC's counted APL synapses spread evenly over its claws",
    'Q2': "Q2: APL's counted amounts evened among KCs with the same number of claws, placed as each KC's counted "
          "synapses lie",
    'Q3': "Q3: both evened, every claw at the mean count per claw of the KCs with its number of claws",
    'X1': "X1: all of APL's counted synapses on a KC in the calyx, those off its claws included, spread evenly over "
          "its claws",
    'X2': "X2: all of APL's counted synapses on a KC, the calyx's and the peduncle's, spread evenly over its claws",
    'R3': "R3: the KCs' weights onto APL evened as in Q3, from their own counts, APL's weights onto the KCs as counted",
    'QP1': "QP1: each KC's counted claw weights exchanged with those of a KC of the same type and number of claws, "
           "draw 1",
    'QP2': "QP2: each KC's counted claw weights exchanged with those of a KC of the same type and number of claws, "
           "draw 2",
    'D1L': "D1L: the threshold at the lower power of a KC's drive, with the read panel's odors left out"}
# the held-out panels of the classes' records in words, for an arm's cost in its popup
E164_PANEL_WORDS = {'validation2/validation2/on': 'validation2', 'mixtures/cmix/on': 'the control mixtures',
                    'apl16/apl16/on': 'the APL16 panel with APL on', 'apl16/apl16/off': 'the APL16 panel with APL off'}


def _e164_label(v: str, r: dict) -> str:
    """An E164 arm's label: E164_LABELS, else its name and its description in classes.json."""
    if v in E164_LABELS:
        return E164_LABELS[v]
    return f"{v}: {str((r.get('spec') or {}).get('description') or v).replace('->', '→')}"


def _e164_cost(rec: dict) -> str:
    """The held-out panels a classes record names as worse (`panel_worse`) in words, each with its change and spread:
    from the guard (the error over all three views) where that rises beyond its spread, else on strength by odor; ''
    for none."""
    parts: Dict[str, List[str]] = {}
    for k in rec.get('panel_worse') or []:
        g, p = (rec.get('guard') or {}).get(k) or {}, (rec.get('panels') or {}).get(k) or {}
        c, what = (g, 'over all three views') if g.get('worse_than_spread') else (p, 'on strength by odor')
        if c.get('change') is None:
            continue
        parts.setdefault(what, []).append(f"{E164_PANEL_WORDS.get(k, k)} ({float(c['change']):+.3f} against a spread "
                                          f"of {float(c['spread']):.3f})")
    return ''.join(f"; its cost: the error {what} rises beyond its spread on {' and '.join(x)}"
                   for what, x in parts.items())


def e164_points() -> List[dict]:
    """E164's arms but its controls (Q1, Q2, Q3, X1 and X2, the counted APL→KC weights evened among KCs or over a
    KC's claws; R3, the KC→APL weights evened; D1L, E161's D1 with the read panel's odors left out of the drive), each
    at fixed scales on the unrefitted family with both response rates held again: fitted to no flies, so read against
    all the flies and drawn at the series' level plus its change from the family on the same wirings. Q1 to X2 and D1L
    on all eight wirings (classes.json's `all_eight`, E136's `compare`; the APL effect from score_apl16.csv), R3 on the
    four it was read on, T (`on_T`), with the note "read on T against all the flies". Every point hollow: Q1 to X2 and
    D1L by their class (does not improve), R3 with none (`cls` null: read on T only); D1L's popup names its cost, the
    APL16 panel's error over all three views beyond its spread with APL on and off (`panel_worse`, the `guard`
    records). No point on fewer than four wirings, outside the realism bands (score_apl16.csv's flags) or with a hold
    that fails; none for the controls QP1 and QP2 (yardsticks, not models). Ruled 2026-12-04 by a Fable subagent,
    claude-fable-5-2, spawned from viki 21:08."""
    d = RESULTS / 'E164_apl_evenness_stages'
    cl = json.loads((d / 'classes.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv') if (d / 'score_apl16.csv').exists() else pd.DataFrame()
    lv, ref = levels(), cl.get('reference', 'family')
    controls = list(cl.get('control_arms') or [])
    out = []
    for v in [a for a in cl.get('arms') or [] if a not in controls]:
        r = cl['classes'].get(v) or {}
        label, cls = _e164_label(v, r), r.get('cls')
        ws = list(r.get('wirings') or [])
        rec = r.get('all_eight') or r.get('on_T') or {}
        reasons = list(rec.get('reasons') or [])
        if len(ws) < MIN_WIRINGS:
            out.append(_undrawn('E164', label, f'read on {len(ws)} wiring{"s" if len(ws) != 1 else ""}'))
            continue
        if r.get('held') is False or _hold_fails(reasons) or r.get('holds_failed'):
            fails = _hold_fails(reasons) or [str(x) for x in r.get('holds_failed') or []] or \
                [str(r.get('why_no_class', 'not held'))]
            out.append(_undrawn('E164', label, NOT_HELD + ': ' + '; '.join(fails)))
            continue
        flags = _flags(apl, v)
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        hw = _class_hollow(cls, reasons or ([str(r['why_no_class'])] if not cls and r.get('why_no_class') else []))
        if r.get('all_eight'):
            comps = {**_class_comps(rec, ALL8, ALL8_PANEL), **_apl_comps(apl, v, ref, WIRINGS, ALL8_APL)}
            note = 'read on all eight wirings against all the flies'
        else:
            comps = {**_class_comps(rec, 'the held-out wirings (T) against all the flies (fitted to none)', T_PANEL),
                     **_apl_comps(apl, v, ref, T_WIRINGS, 'the held-out wirings (T)')}
            note = 'read on T against all the flies'
        if cls:
            note = f'{cls} (its class, {note})'
        else:
            note = f"no class: {r.get('why_no_class') or 'none recorded'}; {note}"
        out += _emit('E164', label, comps, lv, drawn, why, {'*': hw} if hw else None, note + _e164_cost(rec),
                     rec.get('control_fall'), fitted=False)
    for v in controls:
        flags = _flags(apl, v)
        out.append(_undrawn('E164', _e164_label(v, cl['classes'].get(v) or {}),
                            'a control of the arms (a yardstick, not a model)'
                            + ('; also outside the realism bands: ' + flags[0] if flags else '')))
    return out


E167_FORMS = {'DA': 'the matrix by claw distance alone',
              'ZP': 'the counted matrix with its senders permuted within zone cell and KC type',
              'KD': "its matrix given the hemibrain's density", 'KS': "its matrix given the hemibrain's shares by pair "
                                                                     "of KC types"}
E167_DOSES = {'D1': '×1', 'D1.8': '×1.8', 'D5.8': '×5.83'}
E167_DRAWS = {0: 'first draw', 1: 'second draw'}


def _e167_label(v: str, r: dict) -> str:
    """An E167 arm's label: on the hemibrain its form, draw and dose at E139's B at 1000 (as E141_LABELS); on a male
    calyx the calyx, E144's setting at its dose and the form."""
    form, dose = r.get('form'), r.get('dose')
    if r.get('wirings'):
        cx = v.split('-')[0]
        return f"{E144_CALYCES.get(cx, cx)}: {E144_SETTINGS.get(dose, dose)}, {E167_FORMS.get(form, form)} ({v})"
    return (f"{v}: {E167_FORMS.get(form, form)}, {E167_DRAWS.get(r.get('draw'), r.get('draw'))}, "
            f"KC–KC {E167_DOSES.get(dose, dose)}, on E139's B at 1000")


def e167_points() -> List[dict]:
    """E167's own arms (score.json's `classes` with source E167), classed as E141's and E144's are. The hemibrain's
    forms, at E139's B at 1000, read as fitted: on T against the held-out half (`_class_comps`; the APL effect on T
    from score_apl16.csv), hollow unless the form at its dose is classed as holding in every draw (score.json's
    `reading.forms`: a form's class is the one its draws share, and a form whose draws differ has none, so DA at D1.8,
    'megamat only' and 'holds', is hollow in both draws: E167_DRAWS_DIFFER; a form without a reading: E167_NO_FORM).
    The male calyces' forms each against its calyx's own family on its four wirings, drawn from that family's value
    against all the flies (`_e144_levels`) plus that change, all hollow (E144_HOLLOW), as `e144_points`. The popup
    gives the draw's own class (" (this draw)" where its form has more than one) and names a near-tie (E167's
    `near_tie`) (ruled 2026-12-09 by a Fable subagent, claude-fable-5-2, spawned from atlas 04:57). No point outside
    the realism bands (the record's flagged wirings or score_apl16.csv's flags), with a
    hold that fails, without a class or without a comparison on four wirings; the reads beside (E139's, E141's and
    E144's) are drawn under their own experiments, and the calyces' families are the references."""
    d = RESULTS / 'E167_calyx_neighbourhood_kckc'
    sc = json.loads((d / 'score.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv')
    mega = pd.read_csv(d / 'score_megamat.csv') if (d / 'score_megamat.csv').exists() else pd.DataFrame()
    panels = pd.read_csv(d / 'score_panels.csv') if (d / 'score_panels.csv').exists() else pd.DataFrame()
    forms = (sc.get('reading') or {}).get('forms') or {}
    lv = levels()
    out = []
    for v, r in sc['classes'].items():
        if r.get('source') != 'E167':
            src = r.get('source') or 'another experiment'
            out.append(_undrawn('E167', f'{v} (beside)', f"{src}'s read, drawn under {src}"))
            continue
        label, cls, reasons = _e167_label(v, r), r.get('cls'), list(r.get('reasons') or [])
        shown = f'{cls}, a near-tie' if r.get('near_tie') else cls
        flags = [f'{w}: {f}' for w, f in (r.get('flagged_wirings') or {}).items()] or _flags(apl, v, 'variant')
        if _hold_fails(reasons):
            out.append(_undrawn('E167', label, NOT_HELD + ': ' + '; '.join(_hold_fails(reasons))))
            continue
        if flags:
            out.append(_undrawn('E167', label, 'outside the realism bands: ' + flags[0]))
            continue
        if not cls or str(cls).startswith('no class'):
            out.append(_undrawn('E167', label, 'no class: ' + '; '.join(reasons or ['none recorded'])))
            continue
        ws = list(r.get('wirings') or [])
        if not ws:
            comps = {**_class_comps(r), **_apl_comps(apl, v, 'family', T_WIRINGS, 'the held-out wirings (T)',
                                                    'variant')}
            draws = list((forms.get(f"{r.get('form')}-{r.get('dose')}") or {}).get('draws') or [])
            hw = _class_hollow(cls, reasons)
            if hw is None and not draws:
                hw = E167_NO_FORM
            elif hw is None and any(c != HOLDS for c in draws):
                hw = E167_DRAWS_DIFFER.format(draws=', '.join(f'{E167_DRAWS.get(i, f"draw {i}")} {c}'
                                                              for i, c in enumerate(draws)))
            if len(draws) > 1:
                shown = f'{shown} (this draw)'
            out += _emit('E167', label, comps, lv, True, '', {'*': hw} if hw else None, shown, r.get('control_fall'))
            continue
        if len(ws) < MIN_WIRINGS:
            out.append(_undrawn('E167', label, f'read on {len(ws)} wiring{"s" if len(ws) != 1 else ""}'))
            continue
        cx = v.split('-')[0]
        ref, name = r.get('reference', f'{cx}_family'), E144_CALYCES.get(cx, cx)
        where = f"{name}'s {len(ws)} wirings against the held-out half, beside the family's own fit there"
        pwhere = f"{name}'s {len(ws)} wirings against all the panel's flies, beside the family's own fit there"
        comps = {**_class_comps(r, where, pwhere),
                 **_apl_comps(apl, v, ref, ws, f"{name}'s {len(ws)} wirings, beside the family's own fit there",
                              'variant')}
        out += _emit('E167', label, comps, _e144_levels(ref, ws, mega, panels, apl), True, '', {'*': E144_HOLLOW},
                     shown, r.get('control_fall'), level_note=f"{name}'s own family's ({len(ws)} wirings, all flies)")
    for ref in ('family', *sorted({str(r['reference']) for r in sc['classes'].values() if r.get('reference')})):
        out.append(_undrawn('E167', f'{ref} (reference)', 'the reference of its calyx\'s arms'))
    return out


E174_CALYCES = {'F': "the family's calyx", 'BK': "the fitted model's calyx (APL→bouton ×0.155, KC–KC ×3.24)"}
# the cells that are E139's settings on record, drawn under E139
E174_ON_E139 = {'F_a1000_g1': 'F_inhadd1000', 'F_a3141_g1': 'F_inhadd3141'}
E174_ON_E158 = 'BK_a1000_g1'
E174_RATIO = ("a ratio arm: megamat held at a ratio of the response rates with APL off and on other than each "
              "wiring's own, so at another operating point than every megamat value of the plot")
E174_F_HOLLOW = 'fitted to no flies and read on megamat only'


def _e174_label(v: str, r: dict) -> str:
    """An E174 cell's label: its calyx, additive term, PN gain and ratio (classes.json's `labels`), and its name."""
    lb = r.get('labels') or {}
    cx, term, gain, ratio = lb.get('calyx'), lb.get('term'), lb.get('gain'), lb.get('ratio')
    at = f', the ratio of the response rates with APL off and on {float(ratio):g}' if ratio else ''
    if cx == 'A1':
        return f'the fitted model (A1){at} ({v})'
    if cx not in E174_CALYCES or term is None or gain is None:
        return v
    out = f"{E174_CALYCES[cx]}, pn_inhadd {float(term):,.0f}, PN gain ×{float(gain):g}{at} ({v})"
    return out + (", E158's grid cell on record" if v == E174_ON_E158 else '')


def e174_points() -> List[dict]:
    """E174's cells at fixed scales, drawn as E139's and E141's are. The cells with the fitted model's calyx (BK_*:
    A1's APL→bouton ×0.155 and KC–KC ×3.24, fitted on S against the fit half) read as fitted, on T against the held-out
    half (classes.json's changes; the APL effect on T from score_apl16.csv), hollow unless classed as holding
    (BK_a1000_g1, E158's grid cell on record, drawn here since E158 has no adapter). The cells with the family's calyx
    (F_*) are fitted to no flies: on all eight wirings against all the flies (score_megamat.csv's 'all' half), megamat's
    series only, all hollow, their class beside as read on T; F_a1000_g1 and F_a3141_g1 are E139's (E174_ON_E139). No
    point outside a realism band (BK_a1000_g2p4), with a hold that fails (F_a10000_g6), for the ten ratio arms
    (E174_RATIO; four also fail their holds), nor for the family and A1 beside (ruled 2026-12-11 by a Fable subagent,
    claude-fable-5-2, spawned from viki 12:30)."""
    d = RESULTS / 'E174_pn_gain_ladder'
    cl = json.loads((d / 'classes.json').read_text())
    mega, apl = pd.read_csv(d / 'score_megamat.csv'), pd.read_csv(d / 'score_apl16.csv')
    lv, spreads = levels(), cl.get('spreads') or {}
    ref = cl.get('reference', 'family')
    ratio_arms = set(cl.get('ratio_arms') or [])
    megamat_keys = ('stage_error', *STAGES)
    out = []
    for v in cl.get('variants', []):
        r = cl['classes'].get(v) or {}
        label, cls, reasons = _e174_label(v, r), r.get('cls'), list(r.get('reasons') or [])
        if v in ratio_arms:
            fails = _hold_fails(reasons)
            out.append(_undrawn('E174', label, E174_RATIO + ('; ' + NOT_HELD if fails else '')))
            continue
        if v in E174_ON_E139:
            out.append(_undrawn('E174', label, f"E139's {E174_ON_E139[v]}, drawn under E139"))
            continue
        if _hold_fails(reasons):
            out.append(_undrawn('E174', label, NOT_HELD + ': ' + '; '.join(_hold_fails(reasons))))
            continue
        flags = [f'{w}: {f}' for w, f in (r.get('flagged_wirings') or {}).items()] or _flags(apl, v)
        if flags:
            out.append(_undrawn('E174', label, 'outside the realism bands: ' + flags[0]))
            continue
        hw = _class_hollow(cls, reasons)
        if (r.get('labels') or {}).get('calyx') == 'F':
            comps = _table_comps(mega, pd.DataFrame(), pd.DataFrame(), v, ref, WIRINGS, 'all', spreads, ALL8,
                                 ALL8_PANEL, 'all eight wirings (fitted to none)')
            comps = {k: c for k, c in comps.items() if k in megamat_keys}
            out += _emit('E174', label, comps, lv, True, '', {'*': hw or E174_F_HOLLOW},
                         f'{cls} (its class, read on T against the held-out half)', fitted=False)
        else:
            comps = {**_class_comps(r), **_apl_comps(apl, v, ref, T_WIRINGS, 'the held-out wirings (T)')}
            out += _emit('E174', label, comps, lv, True, '', {'*': hw} if hw else None, cls, r.get('control_fall'))
    if cl.get('fitted'):
        out.append(_undrawn('E174', f"{cl['fitted']} (beside)", "E136's arm, drawn under E136"))
    out.append(_undrawn('E174', f'{ref} (reference)', 'the reference of its cells'))
    return out


E177_BASES = {'calyx1000': "the family's calyx at the additive term 1000", 'fitted': 'the fitted model (A1)'}
# the base whose arms at 0.5 s have points, and its own reading there (E139's F at 1000, the change beside)
E177_CALYX = 'calyx1000'
E177_OWN_BASE = "the family's calyx at the additive term 1000 (E139's F at 1000)"
E177_FLIES = ("read at a flies' pulse (megamat, validation2 and the mixtures at 3 s, the APL16 input at 2 s): another "
              "reading than the one of every series, the model's 0.5 s pulse")
E177_FITTED_HALF = ('megamat alone at 0.5 s, with no held-out panel and no APL16 read, so no realism band at that '
                    "pulse (E176's ruling for its twins)")
E177_BASE_TWIN = ("the base's twin on the APL16 input at 0.5 s through this path, a reference of the depletion's own "
                  "change: E139's F at 1000 is drawn under E139")
E177_REFS_HALF = {'family': "the reference of its classes at 0.5 s: the series' level, drawn under E134",
                  'calyx1000': "the base of its calyx's arms at 0.5 s: E139's F at 1000, drawn under E139",
                  'fitted': "the base of its fitted model's arms at 0.5 s: E136's A1, drawn under E136"}


def _e177_label(arm: str, r: dict) -> str:
    """An E177 arm's label: its base, its depletion by its steady state (release probability times recovery, the
    release probability at the recovery over 1 s) and a slowed recovery, its pulse, and its name."""
    words = [E177_BASES.get(str(r.get('base')), str(r.get('base')))]
    steady = r.get('steady_product')
    if steady is None and r.get('bouton_ves_p') is not None:
        steady = float(r['bouton_ves_p']) * float(r.get('bouton_tau_r') or 1.0)
    if steady is not None:
        words.append(f'with the depletion at {float(steady):g}')
        if r.get('slowed'):
            words.append(f"its recovery slowed to {float(r['bouton_tau_r']):g} s")
    words.append('at the 0.5 s pulse' if r.get('pulse') is not None else "at the flies' pulses")
    return f"{', '.join(words)} ({arm})"


def e177_points() -> List[dict]:
    """E177's two depletions at the family's calyx at the additive term 1000 at the 0.5 s pulse, at fixed values and
    fitted to no flies, read as E139's F settings are: on all eight wirings against all the flies, at the level plus the
    change from the family on the same wirings (its score tables' rows of pulse 'half': score_megamat.csv's 'all' half
    in the measure's view, score_panels.csv's strength rows, score_apl16.csv), both hollow by their class (classes.json's
    `classes.half[arm].e139.cls`, read on T against the held-out half), with the change from their own base (E139's F
    at 1000, on the same wirings and flies) beside in the popup. No point for a hold that fails or a read outside a
    realism band; none for the reads at a flies' pulse (`classes.flies` and `slowed`: another reading than the one of
    every series), for the fitted model's two arms at 0.5 s (megamat alone, with no held-out panel and no APL16 read,
    so no realism band at that pulse), for calyx1000-p05 (the base's twin on the APL16 input) nor for the references
    (ruled 2026-12-13 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 11:51)."""
    d = RESULTS / 'E177_bouton_depletion_pulses'
    cl = json.loads((d / 'classes.json').read_text())
    mega, pan, apl = (pd.read_csv(d / f) for f in ('score_megamat.csv', 'score_panels.csv', 'score_apl16.csv'))
    mega = mega[(mega.pulse.astype(str) == 'half') & (mega.views.astype(str) == 'measure')]
    pan = pan[(pan.pulse.astype(str) == 'half') & (pan.views.astype(str) == 'strength')]
    apl = apl[apl.pulse.astype(str) == 'half']
    lv, spreads = levels(), (cl.get('spreads') or {}).get('half') or {}
    refs = (cl.get('refs') or {}).get('half') or {}
    family, own_ref = refs.get('family', 'family'), refs.get(E177_CALYX, 'F_inhadd1000')
    flags_half = (cl.get('realism_flags') or {}).get('half') or {}
    failed = [str(t) for t in cl.get('failed_holds') or []]
    out = []
    for arm, r in ((cl.get('classes') or {}).get('half') or {}).items():
        label, name = _e177_label(arm, r), str(r.get('name') or f'E177:{arm}@record')
        if str(r.get('base')) != E177_CALYX:
            out.append(_undrawn('E177', label, E177_FITTED_HALF))
            continue
        e = r.get('e139') or {}
        cls, reasons = e.get('cls'), list(e.get('reasons') or [])
        fails = _hold_fails(reasons) + [t for t in failed if t.startswith(f'{arm}_')]
        if fails:
            out.append(_undrawn('E177', label, NOT_HELD + ': ' + '; '.join(fails)))
            continue
        flags = [f'{w}: {f}' for w, f in (flags_half.get(name) or {}).items() if f] or _flags(apl, name)
        if flags:
            out.append(_undrawn('E177', label, 'outside the realism bands: ' + flags[0]))
            continue
        hw = _class_hollow(cls, reasons)
        comps = _table_comps(mega, pan, apl, name, family, WIRINGS, 'all', spreads, ALL8, ALL8_PANEL,
                             'all eight wirings (fitted to none)', key='name')
        own = {k: (c, E177_OWN_BASE) for k, (c, _) in
               _table_comps(mega, pan, apl, name, own_ref, WIRINGS, 'all', spreads, ALL8, ALL8_PANEL,
                            'all eight wirings (fitted to none)', key='name').items()}
        out += _emit('E177', label, comps, lv, True, '', {'*': hw} if hw else None,
                     f'{cls} (its class, read on T against the held-out half)', fitted=False, own=own)
    for arm, r in [*((cl.get('classes') or {}).get('flies') or {}).items(), *(cl.get('slowed') or {}).items()]:
        out.append(_undrawn('E177', _e177_label(arm, r), E177_FLIES))
    if cl.get('base_twin_half'):
        twin = str(cl['base_twin_half'])
        out.append(_undrawn('E177', f"{E177_BASES[E177_CALYX]}, on the APL16 input at the 0.5 s pulse ({twin})",
                            E177_BASE_TWIN))
    for key, ref in refs.items():
        out.append(_undrawn('E177', f'{ref} (reference, 0.5 s)', E177_REFS_HALF.get(key, 'a reference of its classes')))
    for key, ref in ((cl.get('refs') or {}).get('flies') or {}).items():
        out.append(_undrawn('E177', f"{ref} (reference, the flies' pulses)", 'a reference of its classes, ' + E177_FLIES))
    return out


E181_BASES = {'fitted': 'the fitted model (A1)',
              'BK-a3141-g1': "the fitted model's calyx at the additive term 3141 (E178's BK-a3141-g1)"}
E181_BOUNDS = {'ceil3': 'the firing ceiling', 'a500t': 'the rising threshold'}
E181_MEGAMAT_HALF = 'megamat alone at 0.5 s, with no held-out panel and no realism band read at that pulse'
E181_REFS = {'family': "the series' level, drawn under E134", 'fitted': "E136's A1 and E175's, drawn or ruled there",
             'fitted-dep0.01': "E177's arm, drawn or ruled under E177",
             'BK-a3141-g1': "E174's cell and E178's, drawn or ruled there"}


def _e181_label(arm: str, r: dict) -> str:
    """An E181 arm's label: its base, its depletion by its steady state (release probability times recovery) with a
    recovery other than 1 s, its bound, its pulse, and its name."""
    label = E181_BASES.get(str(r.get('base')), str(r.get('base')))
    kws, mods = r.get('kws') or {}, []
    if r.get('depletion') and kws.get('bouton_ves_p') is not None:
        tau = float(kws.get('bouton_tau_r') or 1.0)
        mods.append(f"the depletion at {float(kws['bouton_ves_p']) * tau:g}"
                    + (f', its recovery over {tau:g} s' if tau != 1.0 else ''))
    if r.get('bound'):
        mods.append(E181_BOUNDS.get(str(r['bound']), str(r['bound'])))
    if mods:
        label += ' with ' + ' and '.join(mods)
    pulse = 'at the 0.5 s pulse' if r.get('pulse') is not None else "at the flies' pulses"
    return f'{label}, {pulse} ({arm})'


def e181_points() -> List[dict]:
    """E181's arms at 0.5 s read at every held-out panel (classes.json's `panels_read`: the 0.5 s twins of the arms its
    score named for step 3p, here 'fitted-dep0.01-ceil3-p05'), drawn as fitted models: each carries the stage fit's
    calyx scales, so on T against the held-out half, at each series' level plus its change from the family
    (`classes.half[arm].e139`), with the APL effect from score_apl16.csv's rows at pulse 'half' on T, filled only if
    classed as holding. No point for a hold that fails or a read outside a realism band; none for its other arms at
    0.5 s (megamat alone, with no held-out panel and no realism band read at that pulse; one with no class, a hold
    fails), its arms at the flies' pulses (another reading than every series') nor its references (the family, the
    fitted model, the cell at 3141 and the fitted model with the depletion at 0.01, drawn or ruled under their own
    experiments). Ruled 2026-12-15 by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-15 05:36."""
    d = RESULTS / 'E181_bound_and_depletion_terms'
    cl = json.loads((d / 'classes.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv')
    apl = apl[apl.pulse.astype(str) == 'half']
    lv = levels()
    refs = (cl.get('refs') or {}).get('half') or {}
    family = refs.get('family', 'family')
    flags_half = (cl.get('realism_flags') or {}).get('half') or {}
    failed = [str(t) for t in cl.get('failed_holds') or []]
    out = []
    for arm, r in ((cl.get('classes') or {}).get('half') or {}).items():
        label, name = _e181_label(arm, r), f'E181:{arm}@record'
        e = r.get('e139') or {}
        cls, reasons = e.get('cls'), list(e.get('reasons') or [])
        fails = _hold_fails(reasons) + [t for t in failed if t.startswith(f'{arm}_')]
        if not r.get('panels_read'):
            st = str(r.get('status') or '')
            out.append(_undrawn('E181', label, E181_MEGAMAT_HALF
                                + (f' ({st})' if st.startswith('no class') else '')))
            continue
        if fails:
            out.append(_undrawn('E181', label, NOT_HELD + ': ' + '; '.join(fails)))
            continue
        flags = [f'{w}: {f}' for w, f in (flags_half.get(name) or {}).items() if f] or _flags(apl, name)
        if flags:
            out.append(_undrawn('E181', label, 'outside the realism bands: ' + flags[0]))
            continue
        hw = _class_hollow(cls, reasons)
        comps = {**_class_comps(e), **_apl_comps(apl, name, family, T_WIRINGS, 'the held-out wirings (T)')}
        out += _emit('E181', label, comps, lv, True, '', {'*': hw} if hw else None, cls)
    for arm, r in ((cl.get('classes') or {}).get('flies') or {}).items():
        out.append(_undrawn('E181', _e181_label(arm, r), E177_FLIES))
    for pk, words in (('half', '0.5 s'), ('flies', "the flies' pulses")):
        for key, ref in ((cl.get('refs') or {}).get(pk) or {}).items():
            out.append(_undrawn('E181', f'{ref} (reference, {words})',
                                'a reference of its classes: ' + E181_REFS.get(key, 'drawn or ruled under its own '
                                                                                    'experiment')))
    return out


# E184's one round: its site and base (score_F_aplbouton.json), its solutions and controls in words
E184_SITE, E184_BASE = 'aplbouton', 'F'
E184_SOLUTIONS = {'ridge': 'the ridge over 36 gains', 'structured': 'the structured solution',
                  'sparse': 'the sparse solution', 'constrained': 'the constrained twin'}
E184_MEGAMAT_ALONE = 'megamat alone on T, with no held-out panel and no APL16 read'
E184_YARDSTICK = 'a yardstick, not a model'
E184_CONTROLS = {'permA': 'odor-permuted control A (a fit to odor-permuted flies)',
                 'permB': 'odor-permuted control B (a fit to odor-permuted flies)',
                 'label1': "label draw 1 (the ridge's glomerulus labels permuted)",
                 'label2': "label draw 2 (the ridge's glomerulus labels permuted)"}
E184_PANEL_WHERE = "all eight wirings against all the panel's flies (no panel entered the fit on any wiring)"
E184_APL_WHERE = 'all eight wirings (no panel entered the fit on any wiring)'


def e184_points() -> List[dict]:
    """E184's point of record (score_F_aplbouton.json's `point_of_record`: the sparse solution at ×1), a fitted variant
    read where it was not fitted, drawn at each level plus its change from the family: megamat's stage error and
    stages on T against the held-out half (`per_point[point].change_T_mean`, with the classes' standard error over T's
    four wirings, and `stage_change`; the readings beside from writeup_stages.csv), the held-out panels as its
    experiment scored them (`panel_change`, on the eight wirings, since no panel entered the fit on any wiring: the
    popup says so) and the APL effect from its APL16 reads (writeup_apl16.csv, the point against the family on the
    eight wirings). Hollow: megamat's stage error does not fall where it was not fitted (E184's "megamat only"; "does
    not improve" in E139's words). No point outside the realism bands (`bands_kept`, writeup_apl16.csv's flags) or
    with a hold that fails (variants.csv's record reads); none for the ridge, the structured solution and the
    constrained twin (megamat alone on T, with no held-out panel and no APL16 read), nor for the fits to odor-permuted
    flies, the label-permuted profiles and the odor folds (yardsticks, not models). Ruled 2026-12-15 by a Fable
    subagent, claude-fable-5-2, spawned from atlas 2026-12-15 01:05."""
    d = RESULTS / 'E184_glomerulus_apl_fit'
    sc = json.loads((d / f'score_{E184_BASE}_{E184_SITE}.json').read_text())
    point, c = str(sc['point_of_record']), sc.get('classes') or {}
    pts, per = sc.get('points') or {}, sc.get('per_point') or {}
    mult = (pts.get(point) or {}).get('multiple')
    label = (f"{E184_SOLUTIONS.get(point, point)} at ×{float(mult):g}, the point of record (gains at APL→bouton by "
             f"glomerulus, fitted on S against the fit half)") if mult is not None else point
    st = pd.read_csv(d / 'writeup_stages.csv').set_index('point')
    apl = pd.read_csv(d / 'writeup_apl16.csv')
    var = pd.read_csv(d / 'variants.csv')
    out = []
    pp = per.get(point) or {}
    ch = [float(x) for x in pp.get('change_T') or []]
    reads = var[(var.solution.astype(str) == point) & var.part.isin(['record_T', 'record_panel'])]
    held_fail = [f'{p} {w}' for p, w, t, a in zip(reads.panel, reads.wiring, reads.at_bound_thr, reads.at_bound_apl)
                 if str(t).lower() in ('true', '1', '1.0') or str(a).lower() in ('true', '1', '1.0')]
    flags = _flags(apl, point, 'point')
    if len(ch) < MIN_WIRINGS:
        out.append(_undrawn('E184', label, f'read on {len(ch)} wiring{"s" if len(ch) != 1 else ""}'))
    elif held_fail:
        out.append(_undrawn('E184', label, NOT_HELD + ': ' + '; '.join(held_fail)))
    elif flags or not sc.get('bands_kept'):
        out.append(_undrawn('E184', label, 'outside the realism bands: ' + (flags[0] if flags else 'bands not kept')))
    else:
        if c.get('improves_and_holds'):
            cls = HOLDS
        elif c.get('megamat_only'):
            cls = ("megamat only: it falls where fitted and not on T against the held-out half (\"does not improve\" "
                   "in E139's words)")
        else:
            cls = "does not improve (E139's words)"
        t_of = lambda name, k: float(st.loc[name, f'T_{k}']) if name in st.index and f'T_{k}' in st else None
        comps = {'stage_error': (dict(complete=True, n=len(ch), change=float(pp['change_T_mean']),
                                      se=float(c['se']) if c.get('se') is not None else None,
                                      arm=t_of(point, 'stage'), ref=t_of('family', 'stage')), T_HELD)}
        for s in STAGES:
            v = (pp.get('stage_change') or {}).get(s)
            if v is not None:
                comps[s] = (dict(complete=True, n=len(ch), change=float(v), se=None, arm=t_of(point, s),
                                 ref=t_of('family', s)), T_HELD)
        for k, key in E136_PANELS.items():
            v = (sc.get('panel_change') or {}).get(key)
            if v is not None:
                comps[k] = (dict(complete=True, n=len(WIRINGS), change=float(v), se=None), E184_PANEL_WHERE)
        comps.update(_apl_comps(apl, point, 'family', WIRINGS, E184_APL_WHERE, 'point'))
        hw = _class_hollow(cls)
        out += _emit('E184', label, comps, levels(), True, '', {'*': hw} if hw else None, cls)
    for name in (n for n in E184_SOLUTIONS if n != point and n in pts):
        out.append(_undrawn('E184', E184_SOLUTIONS[name], E184_MEGAMAT_ALONE))
    for name, words in E184_CONTROLS.items():
        if name in per or name in pts or name in (sc.get('controls') or {}):
            out.append(_undrawn('E184', words, E184_YARDSTICK))
    if sc.get('folds'):
        out.append(_undrawn('E184', 'the odor folds (the ridge fitted without a part of the odors)', E184_YARDSTICK))
    return out


E186_CONTROL = 'a control of the range (a yardstick, not a model)'


def _e186_label(arm: str, r: dict) -> str:
    """An E186 arm's label: its name and its description in score.json's classes (`spec.description`)."""
    return f"{arm}: {str((r.get('spec') or {}).get('description') or arm).replace('->', '→')}"


def e186_points() -> List[dict]:
    """E186's rules and forms on a KC's input (score.json's `arms` but the lock's `control_arms`), each setting APL's
    weights onto the KCs at fixed scales on the unrefitted family with both response rates held again: fitted to no
    flies, so read against all the flies and drawn at the series' level plus its change from the family on the same
    wirings, all hollow. The arms read on all eight wirings at every panel (`classes[arm].all_eight`: G-B, V-B, Vf-B;
    the APL effect from score_apl16.csv) by their class (does not improve); those read on T's four wirings alone
    (`on_T`: V-A, Vf-A and the forms N1-A to N2-B), on megamat's and the APL16 input's series only, with no class of
    record (its `why_no_class`). No point on fewer than four wirings (G-A, whose steady state settled on two), outside
    the realism bands (score.json's `realism_flags`, score_apl16.csv's flags) or with a hold that fails; none for the
    controls of the range C100, C10 and X1 (yardsticks, not models, as E161's K0). Ruled 2026-12-15 by a Fable
    subagent, claude-fable-5-2, spawned from hal 2026-12-15 13:02."""
    d = RESULTS / 'E186_apl_plasticity_rule'
    sc = json.loads((d / 'score.json').read_text())
    lock = json.loads((d / 'lock.json').read_text())
    apl = pd.read_csv(d / 'score_apl16.csv') if (d / 'score_apl16.csv').exists() else pd.DataFrame()
    lv, cl = levels(), sc.get('classes') or {}
    controls = list(lock.get('control_arms') or [])
    flagged = sc.get('realism_flags') or {}
    out = []
    for v in [a for a in sc.get('arms') or cl if a not in controls]:
        r = cl.get(v) or {}
        label, cls = _e186_label(v, r), r.get('cls')
        ws = list(r.get('wirings') or [])
        rec = r.get('all_eight') or r.get('on_T') or {}
        reasons = list(rec.get('reasons') or [])
        if len(ws) < MIN_WIRINGS:
            steady = r.get('steady') or {}
            settled = [w for w, s in steady.items() if (s or {}).get('settled')]
            out.append(_undrawn('E186', label, f'read on {len(ws)} wiring{"s" if len(ws) != 1 else ""}'
                                + (f'; its steady state settled on {len(settled)} of {len(steady)} wirings'
                                   if steady and len(settled) < len(steady) else '')))
            continue
        if r.get('held') is False or _hold_fails(reasons) or r.get('holds_failed'):
            fails = _hold_fails(reasons) or [str(x) for x in r.get('holds_failed') or []] or \
                [str(r.get('why_no_class', 'not held'))]
            out.append(_undrawn('E186', label, NOT_HELD + ': ' + '; '.join(fails)))
            continue
        flags = [f'{w}: {f}' for w, f in (flagged.get(v) or {}).items() if f] or _flags(apl, v)
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        hw = _class_hollow(cls, reasons or ([str(r['why_no_class'])] if not cls and r.get('why_no_class') else []))
        if r.get('all_eight'):
            comps = {**_class_comps(rec, ALL8, ALL8_PANEL), **_apl_comps(apl, v, 'family', WIRINGS, ALL8_APL)}
            note = 'read on all eight wirings against all the flies'
        else:
            comps = {**_class_comps(rec, 'the held-out wirings (T) against all the flies (fitted to none)', T_PANEL),
                     **_apl_comps(apl, v, 'family', T_WIRINGS, 'the held-out wirings (T)')}
            note = 'read on T against all the flies'
        note = (f'{cls} (its class, {note})' if cls
                else f"no class: {r.get('why_no_class') or 'none recorded'}; {note}")
        out += _emit('E186', label, comps, lv, drawn, why, {'*': hw} if hw else None, note, fitted=False)
    for v in controls:
        out.append(_undrawn('E186', _e186_label(v, cl.get(v) or {}), E186_CONTROL))
    return out



E188_CONTROL = 'a control (a yardstick, not a model, as E161\'s K0)'
E188_MEGAMAT_ALONE = ("megamat alone on T against the held-out half, with no held-out panel and no APL16 read (E183's "
                      "and E187's rulings)")


def _e188_label(arm: str, r: dict) -> str:
    """An E188 arm's label: its name and its description in score.json's `arms`."""
    return f"{arm}: {str(r.get('description') or arm).replace('->', '→')}"


def e188_points() -> List[dict]:
    """E188's arms that its step 2 read on all eight wirings at every panel (score.json's `step2`: the co-responders'
    profile on APL's weights onto the KCs at dose 2, 'F-C-aplkc-d2'), each setting APL's weights at fixed scales on the
    unrefitted family and fitted to no flies: read against all the flies (`step2[arm].all_eight`, E139's class there;
    the APL effect from writeup_apl16.csv against its 'family' rows on the eight wirings) and drawn at each series'
    level plus that change, hollow by its class (does not improve). No point on fewer than four wirings, outside the
    realism bands (`step2[arm].apl16.flags`, writeup_apl16.csv's flags) or with a hold that fails. None for its other
    arms (score.json's `arms`): the five draws and P of record are controls (yardsticks, not models, as E161's K0), the
    draw read at validation2 beside among them; C reversed at KC→APL, the screen's other arms of record and every arm
    inside a local APL are megamat alone on T against the held-out half, with no held-out panel and no APL16 read
    (E183's and E187's rulings). Ruled 2026-12-15 by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-15
    19:07."""
    d = RESULTS / 'E188_permuted_control_redrawn'
    sc = json.loads((d / 'score.json').read_text())
    apl = pd.read_csv(d / 'writeup_apl16.csv') if (d / 'writeup_apl16.csv').exists() else pd.DataFrame()
    lv, arms, step2 = levels(), sc.get('arms') or {}, sc.get('step2') or {}
    out = []
    for v, r in step2.items():
        label = _e188_label(v, arms.get(v) or {})
        rec, cls = r.get('all_eight') or {}, r.get('cls')
        reasons = list(rec.get('reasons') or [])
        n = int((rec.get('megamat') or {}).get('n') or 0)
        if not r.get('complete') or n < MIN_WIRINGS:
            out.append(_undrawn('E188', label, f'read on {n} wiring{"s" if n != 1 else ""} in step 2'
                                + ('' if r.get('complete') else ' (its reads not all done)')))
            continue
        if _hold_fails(reasons):
            out.append(_undrawn('E188', label, NOT_HELD + ': ' + '; '.join(_hold_fails(reasons))))
            continue
        flags = ([f'{w}: {f}' for w, f in ((r.get('apl16') or {}).get('flags') or {}).items() if f]
                 or _flags(apl, v, 'name'))
        drawn, why = (False, 'outside the realism bands: ' + flags[0]) if flags else (True, '')
        hw = _class_hollow(cls, reasons)
        comps = {**_class_comps(rec, ALL8, ALL8_PANEL), **_apl_comps(apl, v, 'family', WIRINGS, ALL8_APL, 'name')}
        note = (f'{cls} (its class, read on all eight wirings against all the flies)' if cls
                else 'no class; read on all eight wirings against all the flies')
        out += _emit('E188', label, comps, lv, drawn, why, {'*': hw} if hw else None, note, fitted=False)
    beside = {str((r.get('draw_at_validation2') or {}).get('draw')) for r in step2.values()
              if (r.get('draw_at_validation2') or {}).get('draw')}
    for v, r in arms.items():
        if v in step2 or not r.get('scored'):
            continue
        if r.get('role') in ('draw', 'control of record'):
            why = E188_CONTROL + ('; read at validation2 beside' if v in beside else '')
        else:
            why = E188_MEGAMAT_ALONE
        out.append(_undrawn('E188', _e188_label(v, r), why))
    return out


# E192's four pairs of a point and a base, by score_points.csv's `name` (E192's `p_name`)
E192_PAIRS = {'F-J': "the joint fit's gains at the family", 'F-B': 'the gains at APL→bouton at the family',
              'A1-J': "the joint fit's gains at the fitted model",
              'A1-B': 'the gains at APL→bouton at the fitted model'}
E192_DRAWS = ('Jd1', 'Jd2', 'Bd1', 'Bd2')
E192_FITTED_CLASS = ("adds to the fitted model and keeps its panels on strength, inside near-ties (the lock's class); "
                     "over every view validation2's KC somata are worse than the fitted model's beyond their spread (a "
                     "reading beside)")
E192_FITTED_HOLLOW = ("no class that holds: megamat only by megamat's odor folds (E190), and a panel class that rests "
                      "on near-ties")
E192_CONTROL = 'a control: a yardstick, not a model'
E192_MEGAMAT_ALONE = 'megamat alone on T against each half of the flies, with no held-out panel and no APL16 read'
E192_APL_T = 'the held-out wirings (T)'
E192_STARTS = {'F': 'the family', 'A1': 'the fitted model', 'C3141': 'the cell at 3141'}


def _e192_true(x) -> bool:
    return str(x).strip().lower() in ('true', '1', '1.0')


def _e192_flags(apl: pd.DataFrame, name: str) -> List[str]:
    """A pair's realism flags in writeup_apl16.csv (`n_flagged` and `flags` at either reading), as
    '<wiring>: <flag>'."""
    out = []
    for _, r in apl[apl.name.astype(str) == name].iterrows():
        if not float(r.get('n_flagged') or 0):
            continue
        try:
            fl = json.loads(r['flags']) if isinstance(r.get('flags'), str) else {}
        except ValueError:
            fl = {}
        out += [f'{w}: {f}' for w, f in fl.items() if f] or [f"{r['reading']}: {int(r['n_flagged'])} flagged"]
    return out


def _e192_d_label(r) -> str:
    """A part D arm's label: its name and what it is (score_arms.csv's arm, start and breadth exponent)."""
    what = 'the gain at the claws' if str(r['arm']) == 'D-c' else 'linear APL'
    start = E192_STARTS.get(str(r['start']), str(r['start']))
    return f"{r['name']}: part D, {what} at {start} with the breadth weighting's exponent {float(r['exponent']):g}"


def e192_points() -> List[dict]:
    """E192's four pairs of a point and a base (score_points.csv's 'F-J', 'F-B', 'A1-J', 'A1-B': E190's joint point J
    and its APL→bouton point B at the unrefitted family and at the fitted model), each a fitted variant read where it
    was not fitted, drawn at each level plus its change from the family. Megamat's stage error and stages on T against
    the held-out half (score.json's `levels.T_b`, the pair's minus the family's; the standard error score_points.csv's
    `se_T_b` for the family's pairs on the stage error). The held-out panels' strength by odor
    (writeup_panels_summary.csv): the family's pairs on the eight wirings (reading 'all8': megamat was the only panel in
    E190's loss, E184's ruling), the fitted model's on T (reading 'T', the pair's level less the family's). The APL
    effect likewise (writeup_apl16.csv's `cal_loss_mean` and `cal_pattern_mean`). For the fitted model's pairs the popup
    also gives the change from the fitted model (`change_T_b` on megamat, each panel's `change` at reading 'T'). All
    hollow: the family's pairs by E139's class with the panels (`e139_class`, "megamat only"), the fitted model's pairs
    by a class that rests on near-ties while validation2 pays over every view. No point with a realism flag
    (`n_flagged`) or a hold at a bound (`at_bound`). None for the label draws (controls) and part D's arms
    (score_arms.csv: megamat alone on T against each half, with no held-out panel and no APL16 read). Ruled 2026-12-20
    by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-20 09:18."""
    d = RESULTS / 'E192_fitted_gains_panels'
    sc = json.loads((d / 'score.json').read_text())
    pts = pd.read_csv(d / 'score_points.csv')
    pts = pts.set_index(pts.name.astype(str))
    pan = pd.read_csv(d / 'writeup_panels_summary.csv')
    pan = pan[pan.views.astype(str) == 'strength']
    apl = pd.read_csv(d / 'writeup_apl16.csv') if (d / 'writeup_apl16.csv').exists() else pd.DataFrame()
    lt = (sc.get('levels') or {}).get('T_b') or {}
    lv, fam = levels(), lt.get('family') or {}
    out = []

    def _row(df, name, reading, key=None):
        x = df[(df.name.astype(str) == name) & (df.reading.astype(str) == reading)]
        if key is not None:
            x = x[x.key.astype(str) == key]
        return x.iloc[0] if len(x) else None

    for name, label in E192_PAIRS.items():
        if name not in pts.index or name not in lt:
            continue
        p = pts.loc[name]
        on_family = name.startswith('F-')
        if _e192_true(p.get('at_bound')):
            out.append(_undrawn('E192', label, NOT_HELD + ': a hold at a bound'))
            continue
        flags = _e192_flags(apl, name) if len(apl) else []
        if flags:
            out.append(_undrawn('E192', label, 'outside the realism bands: ' + flags[0]))
            continue
        comps, own = {}, {}
        for k in ('stage_error',) + STAGES:
            kk = 'stage' if k == 'stage_error' else k
            if kk not in lt[name] or kk not in fam:
                continue
            se = float(p['se_T_b']) if on_family and k == 'stage_error' and pd.notna(p.get('se_T_b')) else None
            comps[k] = (dict(complete=True, n=len(T_WIRINGS), change=float(lt[name][kk]) - float(fam[kk]), se=se,
                             arm=float(lt[name][kk]), ref=float(fam[kk])), T_HELD)
        reading = 'all8' if on_family else 'T'
        for k, key in E136_PANELS.items():
            a, f = _row(pan, name, reading, key), _row(pan, 'family', reading, key)
            if a is None or f is None:
                continue
            if on_family:
                comps[k] = (dict(complete=True, n=int(a['n']), change=float(a['change']), se=float(a['se']),
                                 arm=float(a['level']), ref=float(a['base_level'])), E184_PANEL_WHERE)
            else:
                comps[k] = (dict(complete=True, n=int(a['n']), change=float(a['level']) - float(f['level']), se=None,
                                 arm=float(a['level']), ref=float(f['level'])), T_PANEL)
                own[k] = (dict(complete=True, change=float(a['change']), se=float(a['se']), arm=float(a['level']),
                               ref=float(a['base_level'])), 'the fitted model')
        if len(apl):
            a, f = _row(apl, name, reading), _row(apl, 'family', reading)
            if a is not None and f is not None:
                for k, col in APL_SERIES.items():
                    comps[k] = (dict(complete=True, n=int(a['n']), se=None, arm=float(a[f'{col}_mean']),
                                     ref=float(f[f'{col}_mean']),
                                     change=float(a[f'{col}_mean']) - float(f[f'{col}_mean'])),
                                E184_APL_WHERE if on_family else E192_APL_T)
        if on_family:
            cls = str(p['e139_class']) if pd.notna(p.get('e139_class')) else None
            hw = _class_hollow(cls)
        else:
            cls, hw = E192_FITTED_CLASS, E192_FITTED_HOLLOW
            ref = lt.get('A1-base', {}).get('stage')
            arm = float(lt[name]['stage'])
            own['stage_error'] = (dict(complete=True, change=float(p['change_T_b']), se=float(p['se_T_b']), arm=arm,
                                       ref=float(ref) if ref is not None else arm - float(p['change_T_b'])),
                                  'the fitted model')
        out += _emit('E192', label, comps, lv, True, '', {'*': hw} if hw else None, cls, own=own or None)
    for key in E192_DRAWS:
        pair = f'F-{key[0]}'
        out.append(_undrawn('E192', f'label draw {key[1:]} of {E192_PAIRS[pair]} (its gains dealt to other '
                                    f'glomeruli)', E192_CONTROL))
    arms = d / 'score_arms.csv'
    if arms.exists():
        for _, r in pd.read_csv(arms).iterrows():
            out.append(_undrawn('E192', _e192_d_label(r), E192_MEGAMAT_ALONE))
    return out


E193_SITES = {'Pb': 'APL→bouton', 'Pk': 'KC→APL', 'Pbk': 'both sites'}
E193_ROLES = {'record': 'its point of record', 'ridge': 'its ridge point'}
E193_BASES = {'F': 'at the family', 'A1': 'at the fitted model'}
E193_HOLLOW = ("no class that holds: its cell keeps under half of its fall on odors left out of all three "
               "panels (outcome (b), the odors given)")
E193_IN_LOSS = ("a value that holds flies the fit was fitted to: validation2's six flies and the APL16 "
                "recordings are in its loss; and no class that holds")
# the series whose values hold flies that E193's fits were fitted to
E193_IN_LOSS_SERIES = ('validation2', 'apl16_on', 'apl16_off', 'apl_loss', 'apl_pattern')
E193_CONTROL = 'a control: a yardstick, not a model'
E193_MEGAMAT_ALONE = 'megamat alone, with no held-out panel and no APL16 read'


def _e193_label(name: str, fit: str, role: str) -> str:
    """A point's label: its fit's site, its role in the fit and its base ('F-...' or 'A1-...')."""
    return (f"{fit}: the gains at {E193_SITES.get(fit, fit)} fitted on three panels at once, "
            f"{E193_ROLES.get(role, role)}, {E193_BASES.get(name.split('-')[0], name.split('-')[0])}")


def e193_points() -> List[dict]:
    """E193's eight points: the three fits' points of record and ridge points at the unrefitted family (score.json's
    `points`, 'F-<label>') and the two points read at the fitted model (`fitted_model`, 'A1-<label>'), each a fitted
    variant read where it was not fitted, drawn at each level plus its change from the family. Megamat's stage error and
    stages on T against the held-out half (writeup_stages_T.csv's reading 'T_b', the name's minus the family's; the
    standard error score_points.csv's `megamat_se_T_b` for the family's points on the stage error). The panels'
    strength by odor on T (writeup_panels_summary.csv's reading 'T': the fits were made on S), the name's level less
    the family's; for the family's points that is the row's own change, with its standard error. The APL effect
    likewise (writeup_apl16.csv's `cal_loss_mean` and `cal_pattern_mean` at 'T', less the family's in E192's
    writeup_apl16.csv, the same saved runs). For the points at the fitted model the popup also gives the change from
    the fitted model (`fitted_model`'s `change_T_b` on megamat, each panel's `change` at 'T' from 'A1-base'). All
    hollow, with the class in the popup (`e139_class`, at the fitted model `e139_class_vs_fitted`): E193_HOLLOW, and on
    validation2, the APL16 panel and the APL effect E193_IN_LOSS. No point with a realism flag (`n_flagged`), with the
    bands not kept (`bands_kept`) or with a hold at a bound (variants.csv's `at_bound_thr`, `at_bound_apl`). None for
    the fits to odor-permuted flies (controls), megamat's own fit of both sites and part G's two arms (megamat alone).
    Ruled 2026-12-21 by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-21 00:33."""
    d = RESULTS / 'E193_pooled_glomerulus_gains'
    sc = json.loads((d / 'score.json').read_text())
    pts = pd.read_csv(d / 'score_points.csv')
    pts = pts.set_index(pts.name.astype(str))
    st = pd.read_csv(d / 'writeup_stages_T.csv')
    st = st[st.reading.astype(str) == 'T_b'].set_index('name')
    pan = pd.read_csv(d / 'writeup_panels_summary.csv')
    pan = pan[pan.views.astype(str) == 'strength']
    apl = pd.read_csv(d / 'writeup_apl16.csv') if (d / 'writeup_apl16.csv').exists() else pd.DataFrame()
    apl192 = RESULTS / 'E192_fitted_gains_panels' / 'writeup_apl16.csv'
    apl_fam = pd.read_csv(apl192) if apl192.exists() else pd.DataFrame()
    var = pd.read_csv(d / 'variants.csv') if (d / 'variants.csv').exists() else pd.DataFrame()
    lv = levels()
    out = []

    def _row(df, name, reading, key=None):
        x = df[(df.name.astype(str) == name) & (df.reading.astype(str) == reading)]
        if key is not None:
            x = x[x.key.astype(str) == key]
        return x.iloc[0] if len(x) else None

    def _at_bound(context, label) -> bool:
        if not len(var):
            return False
        x = var[(var.context.astype(str) == context) & (var.label.astype(str) == label)]
        return any(_e192_true(v) for c in ('at_bound_thr', 'at_bound_apl') if c in x for v in x[c])

    roles = {str(p['label']): (str(p['fit']), str(p.get('role') or 'record')) for p in sc.get('points') or []}
    entries = [(str(p['name']), str(p['label']), p) for p in sc.get('points') or [] if p.get('t_read')]
    entries += [(str(r['name']), str(r['label']), r) for r in sc.get('fitted_model') or []]
    for name, lab, rec in entries:
        on_family = name.startswith('F-')
        fit, role = roles.get(lab, (lab, 'record'))
        label = _e193_label(name, fit, role)
        if name not in st.index or 'family' not in st.index:
            continue
        p = pts.loc[name] if name in pts.index else {}
        bands = p.get('bands_kept') if on_family else rec.get('bands_kept')
        if _at_bound(name.split('-')[0], lab):
            out.append(_undrawn('E193', label, NOT_HELD + ': a hold at a bound'))
            continue
        flags = _e192_flags(apl, name) if len(apl) else []
        if flags:
            out.append(_undrawn('E193', label, 'outside the realism bands: ' + flags[0]))
            continue
        if bands is not None and pd.notna(bands) and not _e192_true(bands):
            out.append(_undrawn('E193', label, 'outside the realism bands: the bands not kept'))
            continue
        comps, own = {}, {}
        for k in ('stage_error',) + STAGES:
            col = 'stage' if k == 'stage_error' else k
            a, f = float(st.loc[name, col]), float(st.loc['family', col])
            se = (float(p['megamat_se_T_b']) if on_family and k == 'stage_error' and pd.notna(p.get('megamat_se_T_b'))
                  else None)
            comps[k] = (dict(complete=True, n=len(T_WIRINGS), change=a - f, se=se, arm=a, ref=f), T_HELD)
        for k, key in E136_PANELS.items():
            a, f = _row(pan, name, 'T', key), _row(pan, 'family', 'T', key)
            if a is None or f is None:
                continue
            if on_family:
                comps[k] = (dict(complete=True, n=int(a['n']), change=float(a['change']), se=float(a['se']),
                                 arm=float(a['level']), ref=float(a['base_level'])), T_PANEL)
            else:
                comps[k] = (dict(complete=True, n=int(a['n']), change=float(a['level']) - float(f['level']), se=None,
                                 arm=float(a['level']), ref=float(f['level'])), T_PANEL)
                own[k] = (dict(complete=True, change=float(a['change']), se=float(a['se']), arm=float(a['level']),
                               ref=float(a['base_level'])), 'the fitted model')
        if len(apl) and len(apl_fam):
            a, f = _row(apl, name, 'T'), _row(apl_fam, 'family', 'T')
            if a is not None and f is not None:
                for k, col in APL_SERIES.items():
                    comps[k] = (dict(complete=True, n=int(a['n']), se=None, arm=float(a[f'{col}_mean']),
                                     ref=float(f[f'{col}_mean']),
                                     change=float(a[f'{col}_mean']) - float(f[f'{col}_mean'])), E192_APL_T)
        if on_family:
            cls = str(p['e139_class']) if pd.notna(p.get('e139_class')) else None
        else:
            cls = rec.get('e139_class_vs_fitted')
            if 'A1-base' in st.index and rec.get('change_T_b') is not None:
                own['stage_error'] = (dict(complete=True, change=float(rec['change_T_b']),
                                           se=float(rec['se_T_b']) if rec.get('se_T_b') is not None else None,
                                           arm=float(st.loc[name, 'stage']), ref=float(st.loc['A1-base', 'stage'])),
                                      'the fitted model')
        hollow = {'*': E193_HOLLOW, **{k: E193_IN_LOSS for k in E193_IN_LOSS_SERIES}}
        out += _emit('E193', label, comps, lv, True, '', hollow, cls, own=own or None)
    for fid, c in (sc.get('cells') or {}).items():
        if c.get('kind') == 'perm':
            out.append(_undrawn('E193', f"{fid}: the fit at {E193_SITES.get(c.get('cell'), c.get('cell'))} to "
                                        f"odor-permuted flies, set {str(c.get('target'))[1:]}", E193_CONTROL))
        elif c.get('kind') == 'mega':
            out.append(_undrawn('E193', f"{fid}: megamat's own fit at {E193_SITES.get(c.get('cell'), c.get('cell'))}",
                                E193_MEGAMAT_ALONE))
    g = sc.get('part_g') or {}
    for arm, what in ((g.get('base'), 'linear APL'), (g.get('arm'), 'the gain at the claws')):
        if arm:
            out.append(_undrawn('E193', f"{arm}: part G, {what} at the family with the breadth weighting's exponent "
                                        f"0.5", E193_MEGAMAT_ALONE))
    return out


E195_ARMS = {'S': "the KCs' spikes alone", 'Sb': "the KCs' spikes with the boutons' input",
             'C': "the claws' input alone"}
E195_BASES = {'A1': 'at the fitted model', 'F': 'at the family'}
E195_HOLLOW = ("no class that holds: megamat's stage error does not fall (E139's class against the fitted "
               "model: does not improve), and the lock's \"stands in\" reads false inside near-ties")


def _e195_label(name: str) -> str:
    """A read set's label: its name ('<base>-<arm>'), its drive and its base, as the Summary's tables word them."""
    base, _, arm = name.partition('-')
    return f"{name}: {E195_ARMS.get(arm, arm)}, {E195_BASES.get(base, base)}"


def e195_points() -> List[dict]:
    """E195's one point: each name of score.json's `finals` with `read` true ('A1-Sb' alone, the fitted model with the
    KCs' spikes and the boutons' input to APL). It carries the stage fit's two calyx scales, so it is drawn as a fitted
    model is, at each level plus its change from the family. Megamat's stage error and stages on T against the
    held-out half: writeup_stages.csv's row of the name at reading 'T_b', wiring 'mean', less the family's in E192's
    score.json `levels.T_b.family` (the same saved runs; E195's own tables hold the family on the screen's two wirings
    only). The panels' strength by odor on T: E192's writeup_panels_summary.csv's level of 'A1-base' at reading 'T',
    plus the mean over T of `finals[name].panel_changes[key].changes`, less the family's level there. The APL effect:
    score_apl16.csv's `cal_loss` and `cal_pattern`, the mean over the name's rows on T, less the family's
    `cal_loss_mean` and `cal_pattern_mean` at 'T' in E192's writeup_apl16.csv. No standard error is drawn. The popup
    gives the change from the fitted model beside the one drawn (writeup_stages.csv's `change_<column>` and
    `se_<column>` at 'T_b'; at each panel the mean over T above), and the class (`finals[name].guard.cls`) beside the
    lock's kind. Hollow on every series (E195_HOLLOW). No point with a realism flag (`finals[name].flags`, or
    `bands_kept` false) or with a hold at a bound (writeup_holds.csv's `at_bound` on any of the name's rows). None for
    its other read sets (score.json's `rows`), read on the screen's two wirings (a variant read on fewer than four
    wirings has no point). Ruled 2026-12-21 by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21
    02:36."""
    d = RESULTS / 'E195_apl_drive_stages'
    d192 = RESULTS / 'E192_fitted_gains_panels'
    sc = json.loads((d / 'score.json').read_text())
    st = pd.read_csv(d / 'writeup_stages.csv')
    a16 = pd.read_csv(d / 'score_apl16.csv') if (d / 'score_apl16.csv').exists() else pd.DataFrame()
    holds = pd.read_csv(d / 'writeup_holds.csv') if (d / 'writeup_holds.csv').exists() else pd.DataFrame()
    sc192 = json.loads((d192 / 'score.json').read_text())
    fam = ((sc192.get('levels') or {}).get('T_b') or {}).get('family') or {}
    pan = pd.read_csv(d192 / 'writeup_panels_summary.csv')
    pan = pan[pan.views.astype(str) == 'strength']
    apl192 = pd.read_csv(d192 / 'writeup_apl16.csv') if (d192 / 'writeup_apl16.csv').exists() else pd.DataFrame()
    lv = levels()
    out = []

    def _row(df, name, reading, **sel):
        x = df[(df.name.astype(str) == name) & (df.reading.astype(str) == reading)]
        for c, v in sel.items():
            x = x[x[c].astype(str) == v]
        return x.iloc[0] if len(x) else None

    finals = {str(n): f for n, f in (sc.get('finals') or {}).items() if f.get('read')}
    for name, f in finals.items():
        label = _e195_label(name)
        if len(holds) and any(_e192_true(v) for v in holds[holds.name.astype(str) == name].get('at_bound', [])):
            out.append(_undrawn('E195', label, NOT_HELD + ': a hold at a bound'))
            continue
        flags = [f'{w}: {fl}' for w, fl in (f.get('flags') or {}).items() if fl]
        if flags:
            out.append(_undrawn('E195', label, 'outside the realism bands: ' + flags[0]))
            continue
        if f.get('bands_kept') is not None and not _e192_true(f.get('bands_kept')):
            out.append(_undrawn('E195', label, 'outside the realism bands: the bands not kept'))
            continue
        comps, own = {}, {}
        r, rb = _row(st, name, 'T_b', wiring='mean'), _row(st, 'A1-base', 'T_b', wiring='mean')
        if r is not None:
            for k in ('stage_error',) + STAGES:
                col = 'stage' if k == 'stage_error' else k
                if col not in fam or pd.isna(r.get(col)):
                    continue
                a, fv = float(r[col]), float(fam[col])
                comps[k] = (dict(complete=True, n=int(r['n']), change=a - fv, se=None, arm=a, ref=fv), T_HELD)
                if pd.notna(r.get(f'change_{col}')):
                    ch = float(r[f'change_{col}'])
                    se = float(r[f'se_{col}']) if pd.notna(r.get(f'se_{col}')) else None
                    ref = float(rb[col]) if rb is not None and pd.notna(rb.get(col)) else a - ch
                    own[k] = (dict(complete=True, change=ch, se=se, arm=a, ref=ref), 'the fitted model')
        for k, key in E136_PANELS.items():
            ch = (((f.get('panel_changes') or {}).get(key) or {}).get('changes') or {})
            a1, fr = _row(pan, 'A1-base', 'T', key=key), _row(pan, 'family', 'T', key=key)
            if a1 is None or fr is None or not all(w in ch and ch[w] is not None for w in T_WIRINGS):
                continue
            d_t = float(np.mean([float(ch[w]) for w in T_WIRINGS]))
            arm = float(a1['level']) + d_t
            comps[k] = (dict(complete=True, n=len(T_WIRINGS), change=arm - float(fr['level']), se=None, arm=arm,
                             ref=float(fr['level'])), T_PANEL)
            own[k] = (dict(complete=True, change=d_t, se=None, arm=arm, ref=float(a1['level'])), 'the fitted model')
        if len(a16) and len(apl192):
            x = a16[(a16.name.astype(str) == name) & a16.wiring.astype(str).isin(T_WIRINGS)]
            fr = _row(apl192, 'family', 'T')
            if fr is not None and x.wiring.nunique() == len(T_WIRINGS):
                for k, col in APL_SERIES.items():
                    a = float(x[col].mean())
                    comps[k] = (dict(complete=True, n=int(x.wiring.nunique()), se=None, arm=a,
                                     ref=float(fr[f'{col}_mean']), change=a - float(fr[f'{col}_mean'])), E192_APL_T)
        guard = f.get('guard') or {}
        cls = (f"{guard.get('cls') or 'no class'} (E139's class against the fitted model, on its eight wirings); the "
               f"lock's kind: {f.get('kind') or 'none recorded'}")
        out += _emit('E195', label, comps, lv, True, '', {'*': E195_HOLLOW}, cls, own=own or None)
    for name in sc.get('rows') or {}:
        if str(name) in finals:
            continue
        ws = set()
        for df in (st, a16):
            if len(df):
                ws |= set(df[df.name.astype(str) == str(name)].wiring.astype(str)) - {'mean', 'common'}
        n = len(ws)
        why = (f'read on {n} wiring{"s" if n != 1 else ""}' if n < MIN_WIRINGS
               else "not a final candidate (score.json's `finals`)")
        out.append(_undrawn('E195', _e195_label(str(name)), why))
    return out


ADAPTERS: Dict[str, Callable[[], List[dict]]] = {'E134': e134_points, 'E135': e135_points, 'E136': e136_points,
                                                 'E139': e139_points, 'E141': e141_points, 'E142': e142_points,
                                                 'E144': e144_points, 'E145': e145_points, 'E149': e149_points,
                                                 'E161': e161_points, 'E162': e162_points, 'E163': e163_points,
                                                 'E164': e164_points, 'E167': e167_points,
                                                 'E174': e174_points, 'E177': e177_points, 'E181': e181_points,
                                                 'E184': e184_points, 'E186': e186_points, 'E188': e188_points,
                                                 'E192': e192_points, 'E193': e193_points, 'E195': e195_points}
# the canonical names (CLAUDE.md), for an experiment not yet in the index as completed
CANONICAL = {'E134': 'the models as populations at every recorded stage',
             'E135': 'the antennal lobe held to the recorded PN dendrites',
             'E136': 'the best family fitted to all megamat stages at once',
             'E139': 'the weaker antennal-lobe normalization without the calyx refit, along its strength',
             'E141': 'the rise of the inhibition among KCs beside the weaker antennal-lobe normalization, along its '
                     'dose and in other forms',
             'E142': 'the step from the PN dendrites to the PN boutons by itself, with the recorded dendrites under '
                     "the stage fit's calyx",
             'E144': "the weaker antennal-lobe normalization and the rise of the inhibition among KCs on the male "
                     "CNS's two calyces",
             'E145': 'the fit of all megamat stages made again on the other wirings and the other halves of the flies',
             'E149': "the megamat fits' picks under strength and sharing read where they were not fitted",
             'E161': 'the KC-specific gains under the stage target: the breadth that weights APL taken over more odors '
                     "and on both directions of the KC–APL loop, and a KC's threshold scaled to its input",
             'E162': "a local APL in the best family: APL as the hemibrain's arbor units at the claws and the boutons, "
                     'along the coupling',
             'E163': 'the feedforward forms at the claws under the stage target',
             'E164': "the evenness of APL's weights under the stage target: APL's counted synapses evened among KCs "
                     "and over a KC's claws in the best family, with the two leads of the KC-specific gains checked",
             'E167': "the inhibition among KCs by calyx neighbourhood, and the features of the hemibrain's matrix moved "
                     "into the male CNS's two calyces",
             'E174': "the PN stage without its lateral term, along its gain, with APL's strength read under it",
             'E177': 'the depletion at the PN boutons under the weaker normalization, at both pulses',
             'E181': "a bound on the late firing and the depletion at the fitted model's calyx, at two additive terms",
             'E184': "the per-glomerulus gains to and from APL fitted on megamat's stages",
             'E186': "a plasticity rule for APL's weights onto the KCs: whether a KC's own activity, run to a steady "
                     "state, makes the family's breadth weighting",
             'E188': 'the permuted control of the per-glomerulus gains drawn again',
             'E192': 'the fitted per-glomerulus gains read on the held-out panels, with the gain at the claws along '
                     'the breadth weighting',
             'E193': 'the per-glomerulus gains to and from APL fitted on megamat, validation2 and the APL16 panel at '
                     'once, with odors left out of all three as the test',
             'E195': "APL driven by the KCs' spikes under the stage target, with and without the boutons' input to "
                     "APL"}


def floors() -> Dict[str, float]:
    """The flies' floors the plot draws: the megamat stages' (E134's flies_views.csv, strength by odor, the megamat
    stage error's as the root mean square of the four) and the APL-effect loss's and pattern part's (the registry)."""
    v = pd.read_csv(_e134_dir() / 'flies_views.csv')
    v = v[(v.panel == 'megamat') & (v.level == 'view') & (v.name == 'strength') & v.stage.isin(STAGES)]
    f = {str(s): float(g.floor.iloc[0]) for s, g in v.groupby('stage')}
    reg = json.loads(H.data_targets_path().read_text())
    out = dict(stage_error=float(np.sqrt(np.mean([f[s] ** 2 for s in STAGES]))) if set(STAGES) <= set(f) else np.nan,
               stage_min=min(f.values()) if f else np.nan, stage_max=max(f.values()) if f else np.nan)
    for k, key in (('apl_loss', 'apl_effect_rmse_floor'), ('apl_pattern', 'apl_effect_pattern_floor')):
        x = reg.get(key)
        out[k] = float(x['value']) if isinstance(x, dict) else np.nan
    return out


def series_spreads() -> Dict[str, float]:
    """Each series' spread: the family's SD over its eight wirings, from E136's classes.json `spreads` (SPREAD_KEYS);
    none for the APL effect's two series, nor for any series without that file."""
    p = _e136_dir() / 'classes.json'
    sp = (json.loads(p.read_text()).get('spreads') or {}) if p.exists() else {}
    return {k: float(sp[key]) for k, key in SPREAD_KEYS.items() if key in sp}


def _f(x) -> float:
    return float(x) if x is not None and pd.notna(x) else np.nan


def _new_best_words(step, spread, near) -> str:
    """A new best's line in its popup: with its step from the best before it and, where the series has one, the
    family's spread, inside which the step is a near-tie (ruled 2026-12-09 by a Fable subagent, claude-fable-5-2,
    spawned from atlas 04:57)."""
    step, spread = _f(step), _f(spread)
    if not np.isfinite(step):
        return 'a new best at the time'
    if not np.isfinite(spread):
        return f'a new best at the time, by {step:.3f}'
    if near:
        return (f"a new best at the time, by {step:.3f}: inside the family's spread there ({spread:.3f}), a near-tie "
                f"with the best before it")
    return f"a new best at the time, by {step:.3f}: beyond the family's spread there ({spread:.3f})"


def _step_cell(step, spread, near) -> str:
    """The table's "step from the best before it" for a series' latest best ('—' for its first)."""
    step, spread = _f(step), _f(spread)
    if not np.isfinite(step):
        return '—'
    if not np.isfinite(spread):
        return f'{step:.3f}'
    if near:
        return f"{step:.3f}, inside the family's spread ({spread:.3f}): a near-tie"
    return f"{step:.3f}, beyond the family's spread ({spread:.3f})"


def collect(include: Sequence[str] = ()) -> pd.DataFrame:
    """Every adapter's points, dated by the experiment's completion in the index (or now, for `include`); per
    experiment and series its point (the lowest filled drawn variant, else the lowest hollow one: 'best_of_exp'), and
    each series' running best over the filled points ('running_best', 'new_best'). At each new best after a series'
    first: its step from the best before it ('step'), the series' spread (`series_spreads`: 'spread') and whether the
    step is smaller than that spread, a near-tie with the best before it ('near_tie_step'); the APL effect's series
    have no spread, so neither field."""
    from reports.summary_progress_plot import experiment_index
    idx = experiment_index().set_index('exp')
    now = datetime.now().replace(second=0, microsecond=0)
    rows = []
    for exp, fn in ADAPTERS.items():
        if exp in idx.index:
            # the index's name up to its first parenthesis (the rest is the design in brief)
            when, name = idx.loc[exp, 'completed'], str(idx.loc[exp, 'name']).split(' (')[0]
        elif exp in include:
            when, name = now, CANONICAL.get(exp, exp) + ' (running)'
        else:
            continue
        for r in fn():
            rows.append(dict(r, completed=when, name=name))
    pts = pd.DataFrame(rows)
    if not len(pts):
        return pts
    pts['best_of_exp'] = False
    ok = pts.drawn & np.isfinite(pts.value.astype(float))
    for _, g in pts[ok].groupby(['exp', 'series']):
        f = g[g.filled]
        pts.loc[(f if len(f) else g).value.astype(float).idxmin(), 'best_of_exp'] = True
    pts = pts.sort_values(['completed', 'exp', 'series', 'value']).reset_index(drop=True)
    pts['running_best'] = np.nan
    pts['new_best'] = False
    pts['step'] = np.nan
    pts['spread'] = np.nan
    pts['near_tie_step'] = pd.Series([None] * len(pts), index=pts.index, dtype=object)
    spreads = series_spreads()
    for k, g in pts[pts.best_of_exp].groupby('series'):
        best = np.inf
        for i in g.sort_values('completed').index:
            if pts.loc[i, 'filled'] and float(pts.loc[i, 'value']) < best - 1e-12:
                if np.isfinite(best):
                    step = best - float(pts.loc[i, 'value'])
                    pts.loc[i, 'step'] = step
                    if k in spreads:
                        pts.loc[i, 'spread'] = spreads[k]
                        pts.at[i, 'near_tie_step'] = bool(step < spreads[k])
                best = float(pts.loc[i, 'value'])
                pts.loc[i, 'new_best'] = True
            pts.loc[i, 'running_best'] = best if np.isfinite(best) else np.nan
    return pts


def plot_html(pts: pd.DataFrame, fl: Dict[str, float], lv: Optional[Dict[str, float]] = None) -> str:
    """The figure: a panel per kind of series (one-fly units; the APL effect), each series' experiments' points (hollow
    ones open) and its running best as a staircase, the reference lines fixed in the legend; `lv` the series' levels
    (`levels`), named in a fitted point's popup."""
    lv = lv or {}
    best = pts[pts.best_of_exp]

    def steps(r):
        return (getattr(r, 'step', np.nan), getattr(r, 'spread', np.nan), getattr(r, 'near_tie_step', None))
    panels = []
    for pk, title, refs in (('stage', 'one-fly units (lower is better)',
                             [dict(y=1.0, label='one fly: as far from the flies\' mean as one fly is from the others',
                                   cls='ref-one'),
                              dict(y=fl.get('stage_error', np.nan), cls='ref-floor',
                                   label=f"the flies' floor (the megamat stages {fl.get('stage_min', np.nan):.2f} to "
                                         f"{fl.get('stage_max', np.nan):.2f}; the stage error's "
                                         f"{fl.get('stage_error', np.nan):.2f})")]),
                            ('apl', 'the APL effect on the APL16 panel, a description (lower is better)',
                             [dict(y=fl.get('apl_loss', np.nan), cls='ref-floor',
                                   label=f"the flies' floor of the loss ({fl.get('apl_loss', np.nan):.3f}) and of the "
                                         f"pattern part ({fl.get('apl_pattern', np.nan):.3f})"),
                              dict(y=fl.get('apl_pattern', np.nan), cls='ref-floor', label='')])):
        series = []
        for k, (label, panel) in SERIES.items():
            if panel != pk:
                continue
            sub = best[best.series == k].sort_values('completed')
            if not len(sub):
                continue
            series.append(dict(key=k, label=label, light=SERIES_COLORS[k][0], dark=SERIES_COLORS[k][1], points=[
                dict(t=r.completed.isoformat(timespec='minutes'), exp=r.exp, name=r.name, variant=r.variant,
                     reading=r.reading, value=round(float(r.value), 4), filled=bool(r.filled), why=r.why or '',
                     best=None if not np.isfinite(r.running_best) else round(float(r.running_best), 4),
                     new=bool(r.new_best), level=round(float(lv[k]), 4) if k in lv else None,
                     new_words=_new_best_words(*steps(r)) if r.new_best else '',
                     step_cell=_step_cell(*steps(r)) if r.new_best else '',
                     fit=json.loads(r.popup) if r.popup else None) for r in sub.itertuples()]))
        if series:
            panels.append(dict(key=pk, title=title, ymax=Y_MAX[pk],
                               refs=[r for r in refs if np.isfinite(r['y'])], series=series))
    data_json = json.dumps(panels).replace('&', '&amp;').replace('</', '<\\/')
    tbl = ['<table><tr><th>statistic</th><th class="num">best so far</th><th>set by</th>'
           '<th>step from the best before it</th></tr>']
    for p in panels:
        for s in p['series']:
            setters = [q for q in s['points'] if q['new']]
            if not setters:
                continue
            setter = setters[-1]
            tbl.append(f"<tr><td>{html.escape(s['label'])}</td><td class=\"num\">{setter['value']:.3f}</td>"
                       f"<td>{html.escape(setter['exp'] + ': ' + setter['name'] + ', ' + setter['variant'])} "
                       f"({html.escape(setter['reading'])})</td><td>{html.escape(setter['step_cell'])}</td></tr>")
    tbl.append('</table>')
    css = """
<style>
.sprog { position: relative; --p-ink: var(--ink, #1f2328); --p-muted: var(--muted, #57606a); --p-line: var(--line, #d8dee4); --p-bg: var(--bg, #fff); margin: 14px 0 6px; }
.sprog svg { width: 100%; height: auto; display: block; font: 12px -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; }
.sprog .grid line { stroke: var(--p-line); stroke-width: 1; }
.sprog .axis text { fill: var(--p-muted); } .sprog .axis line { stroke: var(--p-line); }
.sprog .ptitle { fill: var(--p-ink); font-weight: 600; }
.sprog .step { fill: none; stroke-width: 2; stroke-linejoin: round; }
.sprog .ref-one { stroke: var(--p-ink); stroke-width: 1.5; stroke-dasharray: 2,4; }
.sprog .ref-floor { stroke: var(--p-muted); stroke-width: 1.2; stroke-dasharray: 7,4; }
.sprog .pt { stroke: var(--p-bg); stroke-width: 1.5; cursor: pointer; } .sprog .pt.hit { fill: transparent; stroke: none; }
.sprog .legend { display: flex; flex-wrap: wrap; gap: 6px 18px; margin: 8px 0 0; font-size: 0.86em; color: var(--p-ink); }
.sprog .legend .item { display: flex; align-items: center; gap: 7px; cursor: pointer; user-select: none; }
.sprog .legend .item.fixed { cursor: default; }
.sprog .legend .sw { width: 14px; height: 14px; border-radius: 3px; border: 1px solid rgba(0,0,0,0.15); }
.sprog .legend .sw.ref-one { background: none; border: 0; height: 0; width: 22px; border-top: 2px dotted var(--p-ink); border-radius: 0; }
.sprog .legend .sw.ref-floor { background: none; border: 0; height: 0; width: 22px; border-top: 2px dashed var(--p-muted); border-radius: 0; }
.sprog .legend .item.off { opacity: 0.4; } .sprog .legend .item.off .sw { background: var(--p-line) !important; }
.sprog .tip { position: absolute; pointer-events: none; background: var(--p-bg); color: var(--p-ink); border: 1px solid var(--p-line); border-radius: 6px; padding: 7px 9px; font-size: 0.82em; line-height: 1.35; box-shadow: 0 2px 8px rgba(0,0,0,0.12); max-width: 380px; display: none; z-index: 5; }
.sprog .tip .muted { color: var(--p-muted); }
.sprog .note { color: var(--p-muted); font-size: 0.86em; margin-top: 6px; }
.sprog details { margin-top: 8px; font-size: 0.9em; } .sprog details summary { cursor: pointer; color: var(--p-muted); }
</style>"""
    script = """
<script>
(function () {
  var root = document.getElementById('stage-progress-plot');
  var panels = JSON.parse(root.getAttribute('data-panels'));
  var dark = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches;
  var NS = 'http://www.w3.org/2000/svg';
  function el(tag, attrs, parent) { var e = document.createElementNS(NS, tag); for (var k in attrs) e.setAttribute(k, attrs[k]); if (parent) parent.appendChild(e); return e; }
  var times = [];
  panels.forEach(function (P) { P.series.forEach(function (s) { s.points.forEach(function (p) { p.time = new Date(p.t).getTime(); times.push(p.time); }); }); });
  var t0 = Math.min.apply(null, times), t1 = Math.max.apply(null, times);
  var pad = (t1 - t0) * 0.06 || 6 * 3600000; t0 -= pad; t1 += pad;
  var tip = root.querySelector('.tip');
  function f3(v, sign) { return v === null || v === undefined ? '–' : (sign && v > 0 ? '+' : '') + Number(v).toFixed(3); }
  function showTip(evt, s, p, seg) {
    var h = (seg ? '<b>best so far on: ' + s.label + '</b><br>' : '<b>' + p.exp + ': ' + p.name + '</b><br>completed ' + p.t.replace('T', ' ') + '<br>') +
      s.label + ': <b>' + p.value.toFixed(3) + '</b>' + (seg ? ' (' + p.exp + ')' : '') + '<br>variant: ' + p.variant;
    if (p.fit) {
      h += '<br><span class="muted">drawn at ' + (p.fit.level_note ? 'the ' + p.fit.level_note + ' ' + f3(p.fit.level) : 'the unrefitted family’s ' + f3(p.level) + ' (eight wirings, all flies)') + ' plus its change where it was not fitted, on ' + p.fit.where +
        ': the variant ' + f3(p.fit.arm) + ', the family ' + f3(p.fit.family) + ', change ' + f3(p.fit.change, true) +
        (p.fit.se !== undefined && p.fit.se !== null ? ' (SE ' + f3(p.fit.se) + ', bar ' + f3(p.fit.bar, true) + ')' : '') +
        (p.fit.own_change !== undefined && p.fit.own_change !== null ? '; its change from its own base, ' + p.fit.own_base + ': ' +
          f3(p.fit.own_change, true) + ' (the variant ' + f3(p.fit.own_arm) + ', the base ' + f3(p.fit.own_ref) + ')' : '') +
        '; verdict: ' + p.fit.cls + (p.fit.control_fall !== null && p.fit.control_fall !== undefined ? '; the control fit’s fall ' + f3(p.fit.control_fall) : '') + '</span>';
    } else {
      h += '<br><span class="muted">read on ' + p.reading + '</span>';
    }
    if (!p.filled && p.why) h += '<br><span class="muted">hollow: ' + p.why + '</span>';
    if (!seg && p.new) h += '<br>' + (p.new_words || 'a new best at the time');
    tip.innerHTML = h;
    tip.style.display = 'block';
    var r = root.getBoundingClientRect();
    var left = evt.clientX - r.left + 14, top = evt.clientY - r.top - 10;
    if (left + 400 > r.width) left = Math.max(0, evt.clientX - r.left - 410);
    tip.style.left = left + 'px'; tip.style.top = top + 'px';
  }
  function hideTip() { tip.style.display = 'none'; }
  var groups = {};
  panels.forEach(function (P, pi) {
    var W = 920, Hh = pi === 0 ? 400 : 230, m = {l: 58, r: 18, t: 26, b: 40};
    var iw = W - m.l - m.r, ih = Hh - m.t - m.b;
    function x(t) { return m.l + (t - t0) / (t1 - t0) * iw; }
    function y(v) { v = Math.max(0, Math.min(P.ymax, v)); return m.t + (P.ymax - v) / P.ymax * ih; }
    var div = document.createElement('div'); root.querySelector('.chart').appendChild(div);
    var svg = el('svg', {viewBox: '0 0 ' + W + ' ' + Hh, role: 'img', 'aria-label': P.title + ', the best model so far against completion time'}, div);
    var grid = el('g', {'class': 'grid'}, svg), axis = el('g', {'class': 'axis'}, svg);
    var tt = el('text', {x: m.l, y: 15, 'class': 'ptitle'}, svg); tt.textContent = P.title;
    var nt = 5;
    for (var i = 0; i <= nt; i++) {
      var v = P.ymax * i / nt;
      el('line', {x1: m.l, x2: W - m.r, y1: y(v), y2: y(v), 'stroke-dasharray': '2,4'}, grid);
      var tx = el('text', {x: m.l - 8, y: y(v) + 4, 'text-anchor': 'end'}, axis); tx.textContent = P.ymax < 1 ? v.toFixed(2) : v.toFixed(1);
    }
    P.refs.forEach(function (r) { el('line', {x1: m.l, x2: W - m.r, y1: y(r.y), y2: y(r.y), 'class': r.cls}, svg); });
    var d0 = new Date(t0); d0.setMinutes(0, 0, 0); d0.setHours(Math.ceil(d0.getHours() / 6) * 6);
    var first = true;
    for (var d = new Date(d0); d.getTime() <= t1; d.setHours(d.getHours() + 6)) {
      var t = d.getTime(), hh = d.getHours();
      el('line', {x1: x(t), x2: x(t), y1: m.t + ih, y2: m.t + ih + 5}, axis);
      var tl = el('text', {x: x(t), y: m.t + ih + 18, 'text-anchor': 'middle'}, axis);
      tl.textContent = (hh === 0 || first) ? (d.getMonth() + 1) + '/' + d.getDate() + ' ' + ('0' + hh).slice(-2) + ':00' : ('0' + hh).slice(-2) + ':00';
      first = false;
    }
    el('line', {x1: m.l, x2: W - m.r, y1: m.t + ih, y2: m.t + ih}, axis);
    P.series.forEach(function (s) {
      var color = dark ? s.dark : s.light;
      var g = el('g', {'data-key': s.key}, svg); groups[s.key] = g;
      var setters = s.points.filter(function (p) { return p.new; });
      setters.forEach(function (p, i) {
        var next = setters[i + 1];
        var xs = x(p.time), xe = next ? x(next.time) : W - m.r, yy = y(p.best);
        var dd = 'M' + xs + ' ' + (i === 0 ? yy : y(setters[i - 1].best)) + ' V' + yy + ' H' + xe;
        el('path', {d: dd, 'class': 'step', stroke: color}, g);
        var hit = el('path', {d: dd, 'class': 'step', stroke: 'transparent', 'stroke-width': 12}, g);
        hit.addEventListener('mousemove', function (evt) { showTip(evt, s, p, true); });
        hit.addEventListener('mouseleave', hideTip);
      });
      s.points.forEach(function (p) {
        if (p.filled) el('circle', {cx: x(p.time), cy: y(p.value), r: p.new ? 5 : 4, fill: color, 'fill-opacity': p.new ? 1 : 0.55, 'class': 'pt'}, g);
        else el('circle', {cx: x(p.time), cy: y(p.value), r: 4, fill: 'none', stroke: color, 'stroke-width': 1.6}, g);
        var hit = el('circle', {cx: x(p.time), cy: y(p.value), r: 11, 'class': 'pt hit'}, g);
        hit.addEventListener('mousemove', function (evt) { showTip(evt, s, p, false); });
        hit.addEventListener('mouseleave', hideTip);
      });
    });
    var legend = document.createElement('div'); legend.className = 'legend'; div.appendChild(legend);
    P.refs.forEach(function (r) {
      if (!r.label) return;
      var it = document.createElement('span'); it.className = 'item fixed';
      var sw = document.createElement('span'); sw.className = 'sw ' + r.cls;
      var tx = document.createElement('span'); tx.textContent = r.label;
      it.appendChild(sw); it.appendChild(tx); legend.appendChild(it);
    });
    P.series.forEach(function (s) {
      var it = document.createElement('span'); it.className = 'item';
      var sw = document.createElement('span'); sw.className = 'sw'; sw.style.background = dark ? s.dark : s.light;
      var tx = document.createElement('span'); tx.textContent = s.label;
      it.appendChild(sw); it.appendChild(tx); legend.appendChild(it);
      it.addEventListener('click', function () { var off = it.classList.toggle('off'); groups[s.key].style.display = off ? 'none' : ''; });
    });
  });
})();
</script>"""
    return (css + '\n<figure class="sprog" id="stage-progress-plot" data-panels=\'' + data_json.replace("'", '&#39;')
            + "'>\n<div class=\"chart\" style=\"position:relative\"></div><div class=\"tip\"></div>\n"
            '<div class="note">A fitted model is drawn at the unrefitted family\'s value on its eight wirings against '
            'all flies plus the model\'s change from the family where it was not fitted (the held-out wirings and, at a '
            'fitted stage, the held-out half of the flies). Each point is one experiment\'s best model on that statistic, '
            'among the models inside the realism bands and read on four wirings or more (filled and larger when it was '
            'the best so far; open when the model has no verdict or the value holds a stage it was fitted to or set from; '
            'points above the top of a panel are drawn at its top); the staircase is the best so far over the filled '
            'points. A step smaller than the family\'s spread over its wirings is a near-tie with the best before it; '
            'the popups and the table say which each step is. Hover a point or a step for the experiment, the model '
            'and its readings; click a legend entry to hide or show its line.</div>\n'
            '<details><summary>Table: the best so far on each statistic</summary>' + ''.join(tbl) + '</details>\n'
            '</figure>' + script + '\n')


def _verdict_json(s: str) -> str:
    """A point's popup (JSON) with every string value worded by `verdict_words`; keys are left alone."""
    def walk(o):
        if isinstance(o, str):
            return verdict_words(o)
        if isinstance(o, dict):
            return {k: walk(v) for k, v in o.items()}
        if isinstance(o, list):
            return [walk(v) for v in o]
        return o
    return json.dumps(walk(json.loads(s))) if s else s


def verdict_text(pts: pd.DataFrame) -> pd.DataFrame:
    """`pts` with the text that the plot shows ("why" and the popups) saying "verdict" where the results files and
    this module's strings say "class" for a variant's result (Yang, 2026-12-31). Only the drawn page changes: the
    points' logic and the CSV tables keep the files' own words."""
    out = pts.copy()
    for col in ('why', 'name'):
        if col in out.columns:
            out[col] = [verdict_words(v) if isinstance(v, str) else v for v in out[col]]
    if 'popup' in out.columns:
        out['popup'] = [_verdict_json(v) if isinstance(v, str) else v for v in out['popup']]
    return out


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--include', nargs='*', default=[], help='running experiments to date now (a preview)')
    ap.add_argument('--out', type=Path, default=OUT, help='where to write (default results/summary_progress/)')
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    pts = collect(a.include)
    if not len(pts):
        print('no experiment with stage-target tables is completed yet; nothing written')
        return
    pts.to_csv(a.out / 'stage_progress_points.csv', index=False)
    pts[pts.new_best][['series', 'exp', 'name', 'completed', 'variant', 'value', 'reading', 'step', 'spread',
                       'near_tie_step', 'popup']].to_csv(a.out / 'stage_progress_best.csv', index=False)
    (a.out / 'stage_progress_plot.html').write_text(plot_html(verdict_text(pts), floors(), levels()))
    pd.set_option('display.width', 200)
    print(pts[pts.best_of_exp].pivot_table(index='series', columns='exp', values='value').round(3).to_string())
    print(f"wrote {a.out / 'stage_progress_plot.html'}, {int(pts.best_of_exp.sum())} points over {pts.exp.nunique()} "
          f"experiments")


if __name__ == '__main__':
    main()
