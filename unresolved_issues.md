# Unresolved issues

Errors and bugs that affect, could affect, or have affected analysis outputs in this folder
(statistics, figures, reports). One entry per issue: what is wrong, what it touches, what has been
done, what remains. Move an entry to "Resolved" (with the commit) once every affected output has
been regenerated or annotated. Keep entries short; long investigations go in the shared
directory's notes/ and are linked from here.

## Open

### Two page builds at once can read a half-written matrix figure (found 2026-12-30, hal)

- **What:** every page build redraws the APL16 matrix figures in results/apl_effect/matrices/ in the shared directory, in
  place. With several builds running at once, build_short.py stopped with PIL's UnidentifiedImageError on data.png while
  another build was rewriting it. Run alone, it built.
- **Affects:** a build that stops, on any host. No saved page is known to be affected: the 24 figures redrawn that day have
  the same pixels as the ones in the saved pages.
- **Done:** docs/pages.md says to build one page at a time.
- **Remains:** write each figure to a temporary name in the same folder and rename it into place.

### The forms read at the flies' pulses (E175 to E181) are said to keep 0.86 or more of their responders, in E196's note, two entries and the glomerulus Q&A page (found 2026-12-22 22:26, hal's E204 placement planner; places checked 22:40 by hal's E204 placement applier)

- **What:** "every model read at the flies' pulses keeps 0.86 to 0.96" (or "none kept under 0.86 ... (E175 to E181)"),
  with "an index under 1" in some places. 0.86 to 0.96 is E175's range only (results/E175_*/score_fall.csv). Later forms kept
  less, by their score_fall.csv and notes:
  - E177's fitted model with depletion at 0.03: 0.82 to 0.84 at the boutons;
  - E181's depletion at 0.03 at the cell at 3141: 0.80 at the boutons and 0.79 at the claws (T's mean);
  - E180's slowed APL at 3 s: 0.77 at the claws (the family on its 3 of 4 classed wirings; the fitted model, in no class,
    0.765). E180's note also reads its slowed arms at 3 s at an index of 1.05 to 1.09 at the claws, over 1.
- **Where:** E196_input_pulse_windows.md (its Goal, "Every model read at the flies' pulses keeps 0.86 to 0.96 with an
  index under 1") and its page; E196's entry (#43) in experiment_priorities.md, two table
  rows; E204's entry (#44), a table row and the item "The falls made in the calyx (E175 to E181)"; the source of both
  entries, viki's planner text in notes/idle_host_planner_after_E196.md; add_to_reports/glomerulus_apl_weights_qna.md (its
  passages on the pulse of 2026-12-22, and the table there) and its view; hal's chat post of 2026-12-22 16:59 (E196's step 1,
  "models at the flies' pulses").
- **Affects:** only those sentences. Every value named stays far above the flies' 0.68 and 0.50, so no class, letter or
  placement turns on it. The Summary and the Calyx page give 0.86 to 0.96 as E175's only, and E204's placement parts compare
  E204 with E180's settings by stage.
- **Done:** E204's note (below, under Resolved). E196's note (its Goal, corrected by stage with E181's and E180's values, marked
  "corrected 2026-12-22 22:49") and its page, rebuilt and saved local, by hal 2026-12-22 22:49.
  The Q&A page add_to_reports/glomerulus_apl_weights_qna.md, corrected in all five places by atlas's restatement (atlas's
  planner, spawned 2026-12-22 23:27; edits in notes/E204_E205_qna_restatement_edits.json), and its view saved 23:49.
- **Remains:** the two entries' text (E196 #43, E204 #44) and viki's planner note are planners' text applied as returned,
  and stay as written unless a planner annotates them; hal's chat post of 16:59 is corrected by its post of 22:48.

### A score on atlas can miss reads written by other hosts: atlas's NFS mount caches "not found" for 30 min (found 2026-12-15 06:40, atlas's E187 code subagent)

- **What:** atlas mounts tensor with acdirmin=acdirmax=1800 (and acregmin=acregmax=1800). If a score looks up a run file before
  another host writes it, the NFS client keeps the "not found" for up to 30 min, unless atlas itself writes to that folder. E187's
  score at 06:35 ran 6 to 20 min after step 2's 13 control reads were written on viki, hal and disco. It found none of them and
  left both movers' `specific` empty, without an error.
- **Affects:** scores whose reads were written by other hosts and then scored on atlas soon after an earlier lookup. E187's 06:35
  score was replaced at 06:44 (44c7622), and nothing used the 06:35 one. Every E183, E184 and E185 score cited in their notes listed every
  arm and wiring it should have, but nothing re-checks them yet. The other runners (E183, E184, E185, E186 and earlier ones) look
  files up with the same `exists()` pattern. Their lanes are protected by mkdir claims, but their scores are not.
- **Done:** E187's runner opens a folder before every load, which makes the client fetch its attributes again. Its score looks up
  only arms with a read done in the reads table, and refuses when a done read does not load (44c7622, with tests).
- **Checked (atlas, 06:50):** the scores of record that atlas made from other hosts' reads are complete. E183's
  score_arms.csv scores all 41 arms, and its reads table has 4 megamat reads for every arm. Amendment a2's validation2 and APL16
  tables have every name on all 4 wirings. E185 scores all 11 arms, each with 4 reads. E184's per-point changes list all 4 of
  T's wirings for every point.
- **Remains:** give the other runners' scores the same refresh and refusal, or score on the host that wrote the last reads.
  Then move this to Resolved.

### E181's score_apl16.csv: the family's rows at 0.5 s carry its 2 s read's counts (found 2026-12-15 05:34, hal's E181 write-up subagent)

- **What:** experiments/E181_bound_and_depletion_terms.py's score matches the APL16 reads by arm and wiring, not by pulse, so the family's rows at 0.5 s in results/E181_bound_and_depletion_terms/score_apl16.csv carry its 2 s read's `max_count_on/off` and `late_share_on/off`; A1's rows at 0.5 s are empty.
- **Affects:** only those four descriptive columns. No class, rule or letter reads them, and E181's note quotes none of them (it names the fault in Caveats).
- **Done:** nothing changed in the script (it also holds the read path).
- **Remains:** key the lookup by pulse in a later score, or blank those rows; then move this to Resolved.

### A hold's last bit differs between hosts (found 2026-12-13 14:56, viki's part I of E180; ruled by viki's planner, notes/E180_identity_ruling.md)
- **What.** At the same commit (4fee330), E180's part I on viki returned the family's hold on megamat (P3, 3 s, APL on)
  one ulp from the read hal made in E175: the APL->KC, KC->APL and bouton->APL scales, 1.4e-16 to 2.0e-16 of their
  values, so the APL factor that multiplies them differs in its last bits. Every spike count, response and spike time
  was the same, with APL on and off. atlas's first check at the same commit returned that hold to the last bit, and
  viki returns its own holds to the last bit.
- **Where (read from the code, not measured).** pyolfsysm's `bisect_factor` takes each factor as `float(np.exp(x))`,
  with its bracket and first step through `np.log`, and the simulation steers the search through integer counts only.
  Which part of a host sets an exponential's last bit (its CPU through numpy, its C library) was not measured. The
  hosts as their provenance records them: hal (AMD Ryzen Threadripper 3960X, glibc 2.43), atlas (Intel Core i7-8700K,
  glibc 2.43), viki (AMD Ryzen 7 9700X, glibc 2.39), all with numpy 2.5.4 and pyolfsysm cde8ac3.
- **What it affects.** No output on record. Part I's first record (identity_6f480d376b46) failed only its bit-equality
  rows on the hold; under the gate as ruled it reads 0 differing of 57 rows, with three last-bit rows, and it is not
  outcome (z). It could affect any exact comparison of a hold's parameters across hosts: E180's score compared the
  APL-off threshold with the base's read bit for bit, and E177's part I holds the same rows under bit equality (its
  two records were exact, against reads viki made).
- **Done.** E180's part I reads the hold's absolute parameters and its two factors within a relative 1e-12 of E175's
  run file (the same point of the bisection: one ulp in a factor moves a parameter by at most 4.4e-16 of its value,
  two points of the bisection lie at least 5e-11 apart); each value within it and not equal is listed as a last-bit
  row with both hosts, with `bitwise` beside `exact`. The score's APL-off threshold is read by the same rule
  (`off_identity_last_bits` in classes.json). Counts, responses, spike times and `apl_taum` stay exact.
- **Remains.** Part I made again on viki for the new code state (expected complete and exact, not bitwise, with four
  last-bit rows on the family's megamat read: the APL factor and the three scales), and on atlas for its build. The
  site, if anyone wants it measured. Making a hold the same on every host would be a pyolfsysm change, Yang's or Tom's
  to decide, and would move the last bit of holds of record on some host; nothing asks for it. E181's identity gate is
  its own planner's. Then this entry moves to Resolved.

### The lanes' reads tables drift in their last digits each time a lane rewrites its table (found 2026-12-11 10:56, hal's E174 code subagent)
- **What.** E136's `_append_row` rewrites a lane's reads_<host>_<lane>.csv whenever a row's columns differ from the
  file's (e.g. an extended read after a megamat read). It reads the file back with pandas' default float parser, which
  is not round-trip exact, and writes every value out again, so a float can move by a few units in the last place at
  each rewrite. E174's hal-1 table stores BK_a1000_g1's extended read on P3 with apl_factor 1.910024938560408. The read's
  own P3_point.json, and E158's APL16 twin, hold 1.9100249385604073 (3 units in the last place apart). The read
  recorded `same_as_apl16_read` True: its parameters and counts equal the twin's exactly.
- **What it affects.** Exact comparisons made on the tables' rows. E174's score (2026-12-11 10:53, queue 6804080)
  found 1 of its 24 hold twins differing (BK_a1000_g1 on P3, apl_factor only) and, as ruled, made its letter wait.
  Holds checked within a tolerance (E150's `is_held`, 0.5 %) and every model reading (from the saved runs) are
  unaffected. E176's identity already compares the hold's parameters with E175's run.json, not its reads' CSV.
- **Remains.** A planner's word on E174's waiting letter (the twin is equal in the saved runs). `_append_row` and the
  reads tables' readers to read with `float_precision='round_trip'` (E136; on the reads' path of running lanes, so not
  changed here). Optionally, E174's `hold_twins` to compare the saved runs' factors rather than the tables' rows.
- **Size (viki's planner, 2026-12-11).** The drift is not only in the last place. In the same row every value below 1 is cut at its 16th decimal place: wKCAPL_scale reads 0.000354567846388 where the run holds 0.0003545678463880957, and off_wKCAPL_scale 0.0001856351921013 for 0.00018563519210138416 (about 5 parts in 10^13). pn_inhadd reads 1000.0 for 1000.0000000000001. This fits a parser that keeps a number's first 17 digits, zeros included; the fix's test confirms or corrects that.
- **Also affected.** An archive's params.csv where a script fills it from the rows: E175's `write_variants` takes both conditions' parameters from them. E174's variants.csv is filled from the run records and is not affected.
- **Ruled (notes/E174_rulings_2.md).** E174's twin check reads the saved runs (the extended read's point.json against the APL16 run's run.json: the absolute parameters with APL on and off and both response counts, equal exactly), with no tolerance. A reads table is an index; an exact comparison reads the saved runs. The cells already drifted stay as written.
- **Remains.** (1) Done: E174's five edits and its score again (ea404f5, f0e3266; the score of record, 2026-12-11 12:07, reads the twins from the saved runs, 24 of 24 equal, and its letter is (c); E174 is written up, E174_pn_gain_ladder.md). (2) One commit between parts: `_append_row` in E136 and E83 and E175's `reads_table` at `float_precision='round_trip'`, E175's `write_variants` from run.json, with tests (done 2026-12-12, "Fixed" below); then E175's `--part identity --again` and E176's `--part identity` for the new code state before a lane opens at it. (3) A search of the scores for other exact comparisons made on tables' rows. Then this entry moves to Resolved.
- **Measured (2026-12-12, hal's code subagent, pandas 3.0.6).** The default parser keeps a number's first 17 digits, zeros included (the 0 before the point too): 0.0003545678463880957 reads 0.000354567846388. It also gathers those digits in a double, so a 17-digit number rounds as well: 1.9100249385604073 reads 1.9100249385604076, 62.579844479242524 reads 62.57984447924253, 1000.0000000000001 reads 1000.0. Two rewrites take 1.9100249385604073 to 1.910024938560408, E174's value.
- **Also seen in the old rewrite.** Once a row lacked an int column, the rewrite wrote its earlier ints as floats (2694.0); a digest of digits only lost its leading zeros.
- **Fixed (2026-12-12, hal's code subagent; commit "_append_row copies a lane's rows as written; reads and archive tables read round-trip").** E83's `_append_row`, which E136's now calls (and through it every lane's reads table), copies the rows already written as their text, never parsed, and replaces the file atomically. Values already written stay byte for byte (test_e136's `test_append_row_keeps_written_rows_byte_identical`).
- **Fixed, the readers that write again.** Read round-trip: E136's and E175's `reads_table` (E177's and E178's are E175's), E136's rescore tables, E175's identity.csv, and the archive tools' tables that become params.csv (archive_model_outputs.py's variants and stats tables; migrate_model_output_params.py's params.csv, which it writes back, and the tables it fills from). E175's `write_variants` takes the parameters from each read's run.json (`run_params`, as E178's), the rest from the reads.
- **Found and left.** E174's `reads_table` only reads (its twins come from the saved runs, as ruled). E177's `write_variants` takes its parameters from its reads' rows, which are exact for rows the fixed writer writes and E175's `reads_table` reads. Outside the reads tables, the same rewrite through the default parser: E134's `_append_csv` (runs_3 tables, through `read_runs_csv`) and E83_searches' `_append_csv` (E109's and E116's search tables). In E175 to E178, no exact comparison on a table's row was found (`failed_holds` is within 0.5 %).
- **Remains (2026-12-12).** (a) E175's `--part identity --again` and E176's `--part identity` for the new code state, before a lane opens at it: the commit changes E83, E136 and E175, all in E175's CODE_FILES, so E175 to E178's code digest changes. (b) Outputs already written stay as written: E175's reads tables (a float unlike run.json in hal-1's 9 of 10 rows, hal-2's 9 of 10, viki's 162 of 163, atlas's 0 of 9) and E174's.
- **Remains, the archives' params.csv.** E175's (192 of 192 rows differ from run.json, at most 8e-13 relative) is remade by `--part variants`, the archive and the migrate again. E174's differs from its own variants.csv (exact, from the run records) in 304 of 304 rows, through the archive tools; other experiments' params.csv archived before this commit likely do too, until archived again. (c) Item (3) beyond E175 to E178.
- **E176 (2026-12-12 13:03, atlas's write-up).** Its 168 reads were all made at 3489125, before the fix, and it is complete, so no lane opens at the new code state and its identities are not made again for it. Its reads tables stay as written. Its `write_variants` now takes every read's parameters from its run.json (E175's `run_params`), and its params.csv was archived after the fix: the archive tools read round-trip, so params.csv holds run.json's values. Its score reads holds within 0.5 % and every model reading from the saved runs.

### E14's note says its dose acted "after olfsysm's mean normalization"; the model used the dosed table as it was (found 2026-12-07 14:23, hal's E171 planner; checked 14:47 by hal's E171 code subagent)
- **What.** The first oracle (E14) multiplied the connectome APL->KC counts of its set's claws by f and passed the table
  to `fit_mb_model` as `_wAPLKC` (with `_wKCAPL`, the raw KC->APL counts), with the APL scale re-tuned. At al_analysis
  d3bcfd8, a passed table set `mp.kc.normalize_apl_weights = False` ("used as-is"), and olfsysm's `init_apl_weights`
  then returns a preset table unchanged (olfsysm b4e1033). So no mean normalization acted on the dosed table, and
  "f = 1000 means the APL acts on C only" holds only through the re-tuned scale, not through a normalization.
- **What it affects.** Only the phrase: E14's note (E14_oracle_coresponders.md in the shared directory, "Setup") and
  the docstring of experiments/E14_oracle_coresponders.py. E14's numbers stand: they are what ran (the APL scale
  re-tuned to the response rate in every variant), and its random-set control at x1000 left the co-responders' APL-on
  response rate at 0.25 against the base's 0.26 (E14's note). E171's planner read E14's form from the code, not the
  phrase (notes/E171_rulings.md), and E171's arm in E14's form (F-Ne14) is the multiplication alone.
- **Remains.** A dated line in E14's note and the docstring corrected ("the dosed table as it was, the APL scale
  re-tuned"); then move this entry to Resolved.

### E134's mixture rows read the flies under a fixed stimulus order (found 2026-11-24 22:53, viki's held-out-panels planner)
- **What.** Remy's kiwi / control mixture sessions present their stimuli in a fixed order: solvent, the five components,
  then the mixture at -2, -1 and 0, three consecutive presentations each (her olfactometer configs,
  `randomize_presentation_order: False`). In the four flies whose components are given again after the mixtures, a
  component evokes 0.08 to 0.95 of its first block's response rate (a planner's read-only probe). The uploaded table
  (olfdb dataset 8), which E134's lock reads, matches the first block. So the flies' strength by odor on the mixture panels
  is read at the components' freshest and the mixtures' most adapted. The model's mixture somata also get no noise.
- **What it affects.** E134's mixture rows (kmix 2.69, cmix 2.36 at the somata, the family as fitted) and the panel class
  "panel-specific" on them; any later read of the mixture panels (E136's "holds"). Megamat and validation2 are not affected
  (their order is drawn anew per block and fly).
- **What remains.** The proposal "the held-out panels read like for like" (proposed_experiments.md, 2026-11-24 22:54) reads
  the mixtures by position, with the flies' noise on the model's side. Until then the mixture rows are descriptions.
- **Found by the held-out panels read like for like (E137, 2026-11-25; note E137_heldout_readings.md, results/
  E137_heldout_readings/).** All 11 flies' per-trial files were found; the uploaded table is each stimulus's first block
  (the mean of Remy's session z over its first three presentations, on her good cells), reproduced within 4.7e-7. 9 flies
  have a second component block, given after the mixtures. On strength by odor, with the flies' trial noise on the model:
  the kiwi panel is not readable (the family far against the components' first block, 2.25, inside against their second,
  0.67, between against both; bounds 0.67 to 2.40), so outcome (c); the control panel is readable and inside under every
  reading (0.32 to 0.62). E134's sharing errors on the mixtures were mostly the session-z units (1.06 and 1.74 in
  baseline-noise units, against 2.81 and 3.15 in session z).
- **Done.** E134's note carries a dated line under its stage table (2026-11-25), and its page was rebuilt and saved
  (local, reports/E134_population_baseline.html).
- **Remains.** (1) The summary's E134 passage on the mixture panels ("the kiwi mixtures are far ..." and their sharing),
  to be annotated or rewritten when E137 is folded into the summary (viki). (2) Whether the mixture panels stay in E136's
  "holds", the kiwi panel as a description with its bounds and the control panel under which reading: Tom's and Yang's
  call (E137's outcome (c)). Move this entry to Resolved once both are done.
- **Done, 2026-11-25 03:20 (viki).** Item (1): the summary's E134 passage now says the kiwi verdict is the reading's and
  that the mixtures' sharing errors were mostly the units, its stage-table rows read "as uploaded", and E137 has its own
  passage ({#heldout-readings}; summary_template.md, the planner's fold spawned from viki 02:51). Item (2) remains.

### The progress plot's ρ line ends on two points of kinds the plot is meant to leave out (found 2026-11-16, hal, the report pages' revision)
- **What.** `reports/summary_progress_plot.py` leaves out oracle inputs and random, shuffled or re-drawn wirings by tag
  (`EXCLUDE_VARIANT`: `^input-searched_`, `^oracle_half`, `wiring-`, `^popfit_[PM]\d`, ...). From E83 on, variants carry
  the wiring as a suffix (`_real`, `_P1` ... `_M3`), and searched inputs have other tags (E83's `DI_`, `DP_`, `A2_`,
  all of E86's), so neither rule catches them. The line of ρ on the per-pair APL effect therefore takes its last two
  steps, 0.602 to 0.707 (E83, `DI_halfB_s0.6_P3`) and to 0.749 (E86, `C1_B_P3`), from searched inputs read on the single
  re-drawn wiring P3, on raw counts and against all recordings, half of which the search had seen. On P3 the family's own
  fit already reads 0.623 (E72's `popfit_P3`, which the plot leaves out); the same inputs on the other wirings read 0.32
  to 0.62. From E83 on, every experiment's point on every line may likewise be a single re-drawn wiring's reading (E91,
  E93 to E96 and E99 are, on the ρ line, without setting a new best).
- **What it affects.** The summary's progress plot (the ρ line since 2026-11-12) and, until 2026-11-16, its text, which
  gave the line's end as 0.602. The line of the APL-effect loss is not affected (it ends at E76's 0.050, a real-wiring
  fit). No model, gate or table was chosen by the ρ line (it is a description by the rules of 2026-11-13).
- **Done.** The summary's text now describes the two steps and what they are, and names the choice; the digest page
  "Since the priority changes" says the same (2026-11-16).
- **Remains.** Tom's choice: extend the exclusions (searched inputs of E83 and E86, and readings of single re-drawn
  wirings, tags ending `_[PM]<n>`), after which the ρ line ends at 0.602 again, or keep the points with the text as it
  now stands. Then rebuild the plot and the summary.

### The APL-effect table did not check the realism of variants archived in part subfolders (found 2026-11-14 00:20, viki, E93's write-up)
- **What.** `kcq/apl_effect.py` looked for a variant's archived responses (`<tag>_on_responses.parquet`,
  `<tag>_acute_off_responses.parquet`) only at the root of its archive folder. The experiments that archive their runs in
  part subfolders (B/, D/, ..., from E77 on) got no response rates from the archive, no odors-per-KC distances and no
  response rate ρ in results/apl_effect/by_variant.csv. Where their results tables also had no `rate_on` / `rate_off`, no band
  was checked at all. Still `realism` read "inside the bands" (with "odors per KC and the response rate ρ not scored") and
  `realism_flag` was empty. On 2026-11-14 that covered 927 rows of 1857 without odors per KC and 889 without response
  rates, in E77, E78, E80, E82, E83, E85, E86, E87, E88, E89, E91, E92 and E93.
- **What it affects.**
  - by_variant.csv's flags, so also the summary's best-models table and the "best inside the bands" columns of
    best_by_experiment.csv.
  - The "inside the bands" sets of analyses/apl_effect_metrics.py (1164 of 1546 distinct variants on raw counts) and the
    numbers that CLAUDE.md's "How the main target is read" quotes from it.
  - The per-experiment notes are not affected. Their Realism sections read the runs' own tables, and they report the
    variants that the fix now flags: E80's three points of the curve, E85's single model flies, and E87's 8 of 40 D1 runs,
    all below the response rate ρ band with APL on.
- **Done.**
  - `archive_responses` finds the file anywhere below the archive folder (B/, D/, from_<host>/B/, ...) when it is not at
    the root and exactly one copy exists (a test was added; first one level deep in 90db837, then any depth).
  - `realism` now says when the response rates themselves were not scored.
  - by_variant.csv was rescored. 30 variants are newly flagged by the response rate ρ with APL on (E85 19, E87 8, E80 3),
    and 4 of E92's 16 B1 points (archived in from_viki/B/), as hal's own post of 2026-11-13 22:41 reported them.
  - 52 rows are still without response rates: E87's and E88's D1 runs, whose APL-off run is the family's and is not
    archived again, so only the APL-on bands are read.
  - E92's 28 points (B1 and B2) were archived under B/ on 2026-11-14 00:21 (hal), its staging copy from_viki/ removed
    (byte for byte the same as B/), and by_variant.csv rescored at 00:48: each point appears once, with the response
    rates, odors-per-KC distances and response rate ρ of runs_B1.csv / runs_B2.csv and their 4 flags.
  - analyses/apl_effect_metrics.py was rerun on raw counts and under the readout, with the corrected flags and the variants
    added since. The tables are in results/apl_effect_metrics/rerun_2026-11-14/; the shared folder's tables are left as
    they were.
    - The variant set changed too (1634 to 1694 distinct on raw counts, 1252 to 1282 of them inside the bands), so the
      comparison with the earlier tables is not like for like.
    - Every conclusion of CLAUDE.md's "How the main target is read" holds. On raw counts, all distinct variants, the
      consistency is: pattern part 0.80 (was 0.80), loss 0.83 (0.83), ρ 0.61 (0.61), Pearson r 0.71 (0.71), amplitude part
      0.35 (0.35), per-odor part 0.53 (0.54), pair-specific part 0.92 (0.92).
    - The best variant by ρ differs from the pattern part's in 30 of 59 experiments (was 28 of 57). The numbers quoted
      in CLAUDE.md come from the first run (86f0d69) and are not rewritten.
  - The summary's progress plot counts only variants inside the bands in its two APL-effect series, so variants without
    response rates had been left out of them. With the fix, the running best of ρ on the per-pair APL effect rose from
    0.60 (the flies' pulse in the model, E82) to 0.75 (summary rebuilt 2026-11-14 00:50).
    - The new best points are E83's DI_halfB_s0.6_P3 (0.71) and E86's C1_B_P3 (0.75): inputs searched against half B of
      the recordings, read on one held-out wiring (P3) against all recordings.
    - The loss series and the best-models table did not change.
- **Remains.**
  - Whether searched inputs, read on a single wiring against recordings half of which they were searched on, belong in
    the progress plot's ρ series is a question for the summary's rules (a Fable host or Tom). ρ is a description and
    chooses nothing, but the plot now shows a jump that no model as a population makes.

### The raw-count readings of the main target are tied to the model's 0.5 s odor pulse; the flies had 2 s (found 2026-11-11 02:37, viki, E80)
- **What.** Every model number compares spike counts of a 0.5 s pulse, counted to 0.75 s, with the flies' calcium signal 2 to 8 s
  after the onset of a 2 s pulse. With the flies' pulse (E80, both response rates re-held, parameters fitted at 0.5 s), C2's
  APL-effect loss on raw counts rises from 0.093 to 0.146 and its mean APL effect falls from +0.120 to +0.061 (the flies' +0.178):
  the model's APL nearly silences the response after 0.5 s, so a longer pulse adds APL-off spikes almost only. Under the calibrated
  readout C2 is nearly unchanged (0.056 to 0.058), but the firing-ceiling fit's readout sits at its bound (linear), so it moves as
  raw counts do (0.050 to 0.061).
- **Affects.** Every raw-count number of the main target in the notes and the summary (the mean APL effect on raw counts, the
  firing ceiling's gain on raw counts, the comparison with the effect in baseline-noise units, the progress plot's raw-count series).
- **Done.** E80's note and the summary ({#remaining-candidates}, pointers from {#firing-ceiling}, {#data-side}, {#readout},
  {#apl-effect}) say so.
- **E82 (2026-11-11 09:21, viki).** Read as the flies were recorded (2 s pulse, an indicator kernel over 2.0 to 8.1 s), the
  firing-ceiling family keeps its raw-count numbers only with an adaptation outlasting the odor: at 3 s the fit at 0.5 s re-held at
  2 s passes the protocol gate (0.052; largest counts 7 / 14), the literature setting's four wirings read 0.055 (0.056 at 0.5 s),
  and a fit at 2 s (D1) reads 0.050 on counts and 0.051 through the window, fit 0's numbers at 0.5 s. With its present 1 s
  adaptation the late APL-off spikes return (0.071 through the window). The breadth-2 family without a ceiling holds only under
  the calibrated readout (0.050 to 0.051); on raw counts a fit at 2 s stays at 0.138 / 0.149. E82's note and Status say so.
- **Remains.** Tom's decisions: whether the firing ceiling, with an adaptation outlasting the odor, joins the base model, and
  which reading carries the model's side of the main target (raw counts under the flies' protocol, or the calibrated readout).
  The model side is settled for the firing-ceiling family: E82's part B7 (2026-11-11 10:01-11:25) found the 3 s adaptation at the
  model's 0.5 s pulse within 0.002 of the 1 s numbers (fit 0 0.052 / 0.052 on counts / through the window for 0.050 / 0.051, the
  population of four 0.054 / 0.055 for 0.055 / 0.056), so the 0.5 s pulse with that setting stands in for the flies' protocol;
  the summary's raw-count sentences are qualified by E82's passage (folded in, 5f7bd8b) and its stale "one run is missing"
  sentences are replaced (16f552e). E84 (12:21) measured the indicator's kinetics in the traces (rise 1.3 s, decay about 21 s):
  through them every reading at the flies' protocol is within 0.002 of plain counts at the 2 s pulse, so E82's primary reading
  (an assumed 3 s decay) is replaced and the firing-ceiling fit's 1 s adaptation costs 0.010 to 0.012 there, not 0.020; E82's note
  carries a dated note, the summary's passage is with a planning subagent. The trial-noise pipeline (E43_model_trial_noise.fit_model) does not rebuild fits at another pulse or APL time
  constant; since 2026-11-11 it refuses a fits.csv row with time_stim_end, time_end or apl_taum away from olfsysm's defaults
  rather than rebuilding it at 0.5 s unnoticed (test_e43_timing_refusal.py). E73's part B reads saved counts and trials only.


### E75's part B named the archive's least-common-error variants wrongly (found 2026-11-10 18:15, viki's planning subagent for E77; checked by viki)
- **What.** The glomerulus profile of APL inhibition (E75) part B ranks every archived variant by how much of the error common to
  all wirings its pattern error carries (archive_vs_common_error.csv; the numbers are right). The write-up named the variants by
  their experiment's canonical name, not by what they are: E3's `hemibrain-wd20_inhadd*` were called "APL inhibition added at the
  PN boutons", but they are E3's part A, the antennal lobe's divisive normalization weakened (pn_inhadd raised with pn_inhsc,
  E3_drive_dependent_gain.py lines 207-211) on the one-row-per-KC wd20 base, whose default (inhadd 31.4) already projects 0.52.
  E3's bouton arm (`bouton_pnapl_x0` to `x2`) projects 0.80 to 0.82, as the rest of the archive. "The per-claw saturation at
  130 Hz (E16)" is `bouton_thr130_tanh50`, a 130 Hz per-claw threshold with a tanh cap at 50 Hz (the saturation-only variants
  project 0.79 to 1.04). "The uniform and hemidraw substrates, 0.43 to 0.53" are the lowest three of 34 random draws (median
  0.68). Their pattern errors (0.056 to 0.074 under the readout; other E4 draws 0.052 to 0.055) are not below C2's 0.056.
- **Affects.** E75_glomerulus_apl_profile.md (summary, part B, interpretation, next step 1) and its page; E75's Status of 15:38
  and its Completed entry in experiment_priorities.md; viki's chat posts of 14:50 and 17:51; the E77 brief (corrected by E77's
  planner, whose entry gives the right names). The conclusion "the variants least aligned with the common error change what
  reaches the KCs" stands; "bouton inhibition" is not one of them.
- **Done.** Note corrected in place with a dated correction line; page rebuilt; Status and Completed entry annotated; the summary
  passage for E75 uses the corrected names (its planner had the correction).
- **Remains.** Nothing once the summary passage is in (the page was republished by hal at 18:23, version 3).

### The realism bands compared the models' two-spike responses with the KC data's whole-recording z-score responses (found 2026-11-10, hal's planning subagent; decided by Tom 16:10)
- **What.** Since the bands were set (2026-11-09), the model side counted a response at two or more spikes and the data side at a
  trial mean above 1 z of Yang's whole-recording z-score, whose unit grows with how much a KC responds (1.4 to 3.0 times its baseline
  noise). The unit change alone moves the flies' own odors-per-KC distribution by 0.064 (control flies) / 0.078 (APL output blocked
  (TNT)) against bands of 0.167 / 0.196, so many odors-per-KC flags (116 archived variants carry only an APL-off one between 0.196 and
  0.25) were the criterion's, not the model's.
- **Affects.** Every realism flag and band verdict written since 2026-11-09 (results/apl_effect/by_variant.csv `realism_flag`, the
  Realism sections of the per-experiment notes, the summary's best-models realism row and the "Realism flag:" posts), most visibly the
  reference model's and its fits' APL-off odors-per-KC flags (0.200-0.212 against 0.196).
- **Done.** Tom's decision (CLAUDE.md, "The main goal for new experiments"; notes/response_criterion_decision.md): the data side in
  baseline-noise units (threshold 1.97 noise SDs). The code (cbdebc2: 54 `noise_*` registry entries, `apl_effect_scores.py`'s new
  `realism_flag` with the old one kept as `realism_flag_zcrit`, E73's fixed-unit columns, the progress plot's filter; 5100063: E10's
  `--band-units noise`), by an Opus code subagent of hal's session. The archive re-scored (results/apl_effect/by_variant.csv, 2026-11-10
  16:34): 423 of 916 variants flagged under the new rule against 604 under the old (24 newly flagged, 205 cleared); 3 of the summary's 14
  best-models columns against 10. The summary's footnote on baseline-noise units, the band paragraph, its table and the best-models
  realism rows (e83c8bb). E73's note reports both rules.
- **Remains.** The summary template's other band rows and prose (rows that pair the re-scored, noise-unit distances with the z-unit
  bands, and experiments' own z-unit tables; a planning subagent of hal's is on it), then a rebuild; earlier notes annotated (not
  rerun) where a flag changes (E44, E45, E64, E66, E67, E69, E70, E71, E72, E74, E75 Realism sections); whether the response rate ρ
  band is re-anchored on the reference model's ρ in noise units (0.55, giving 0.45 instead of 0.37), Tom's call. Hosts running
  build_summary.py or apl_effect_scores.py from code older than cbdebc2 rewrite by_variant.csv with the old flags (chat 16:39).

### The KC data's amplitudes and response criterion are relative to each cell's whole-recording spread (found 2026-11-10, hal's planning subagent; confirmed by Yang)
- **What.** Yang's per-trial KC values (files suffixed `zscored_full`) look z-scored per cell over the whole recording, not against a
  pre-odor baseline: in every one of the 19 APL16 recordings the per-KC mean of squared trial values has a sharp upper edge (99.9th
  percentile within 0.6 of the maximum; maxima 3.64 to 4.99 in control flies, 4.90 to 5.83 with APL output blocked (TNT)), the largest
  trial mean is 7.3 to 7.4 in both genotypes, and responders' mean amplitude is about 2 z whether a KC responds to one odor or to eleven;
  the low-concentration panel (diag_mix) shows the same edge. An inference from the values (read-only probes, nothing saved); notes/
  yang-summary.md lists the z-score's definition as unknown.
- **Affects (if it holds).** Every comparison of amplitudes with the model (E68's z conversion and its amplitude statistics; E69's APL-off
  amplitudes and the "strong tail" readings; E65's calibration targets), the data's response criterion (trial mean above 1 z) against the
  model's two-spike criterion, so the response rates, their ratio, the per-odor rates and the odors-per-KC distributions (all four realism
  bands, every fit's operating point), and the low-concentration fractions (E49, E72's part F).
- **Done.** The probes (in the E73 entry of experiment_priorities.md); confirmed by Yang (2026-11-10 10:00, in viki's session) and from her
  pipeline: each KC's suite2p Fc = F - 0.7 Fneu is z-scored over the whole recording (~7,194 volumes), and a trial's response is the mean z
  2-8 s after onset minus the mean over the 5 s before (add_to_reports/yang_response_definition.md, viki; a z unit is 1.4-3.0 baseline-noise
  SDs, rising with the KC's breadth). The per-KC normalization of the recordings (E73) is claimed by hal to read every archived model the
  same way (part B).
- **Done (E73, hal, 2026-11-10).** Parts A to C (E73_per_kc_normalization.md, page https://claude.ai/artifact/5gnZXoz2fkK3oXrUnQZWQU):
  every archived variant read through the per-KC session z-score (results/E73_per_kc_normalization/by_variant.csv); the best family
  re-fitted under that reading; the bands' criterion decided by Tom (the entry above). viki's per-KC scales
  (notes/yang_response_normalization/kc_scales.csv) give every KC's responses in baseline-noise units.
- **Remains.** Annotating the affected outputs (E65, E68, E69 amplitudes; E49 and E72's part F fractions, which E73 read within their own
  panel's session) with E73's readings; whether the main target's distances should also be taken in baseline-noise units (E73's next
  step 4).

### Experiment provenance records the checkout at the end of a run, not the code that ran (found 2026-11-07, atlas)

- **What.** Several experiment scripts call `model_provenance()` (al_analysis commit, dirty flag and
  diff) when they write provenance.json at the end of the run. A `git pull` while the run goes on
  (routine with several hosts pushing) makes the file name a later commit than the one whose code was
  imported. Found in the oracle-gain decomposition (E39): its two provenance files named bfd49c6 and
  bf314a6 (dirty) for runs that imported b431aa1 and bfd49c6.
- **Affects.** Only the recorded al_analysis commit of runs during which the checkout moved; the
  olfsysm build info is baked into the extension and is exact. No statistic changes.
- **Done.** E39's provenance files carry a `code_that_ran` annotation with the commits that ran;
  E39_gain_decomposition.py now records provenance at the start.
- **Done (viki).** E38's run (18:22-18:46) pulled at 18:24, so its provenance.json names 3160ed6 for code
  that ran from 7974f21 (the commits between touch only CLAUDE.md and join_queue.sh); annotated in the
  archive README and results/E38_hallem_input/PROVENANCE_NOTE.md, and E38_hallem_input.py now records
  provenance at the start.
- **Done (hal).** E37's stage 0 (18:54-19:26) pulled at 19:04 and 19:12, so its variants record
  7c61cd4, bfd49c6 and 00bbfa1 for code that ran from 7c61cd4 (the commits between touch only
  CLAUDE.md, the summary template and the progress plot); annotated in
  results/E37_spike_only_apl/PROVENANCE_NOTE.md, and E37_spike_only_apl.py now records provenance at
  the start. E37's stage-1 fits ran with no pull and are exact.
- **Remains.** The same fix (record at start) in the other scripts that call `model_provenance` at the
  end (grep `model_provenance(orn_deltas`); until then, avoid pulling in a checkout with a run going.

### The data's APL-off / APL-on response-rate ratio "1.9" was never computed (found 2026-11-06)

- **What.** First typed as a literal "(data 1.9)" in `E8_kc_kc_inhibition.py`'s figure (11-04),
  probably the model base's own 1.9 "by construction"; later labelled "by mean rate" and copied
  into many notes and the summary as "1.9–2.2". The computed values are 2.20 (fraction of KCs
  responding) and 1.87 (mean response size, negatives set to 0); `summary_background_figure.py`
  `rate_ratios()`. Trace: the shared directory's `notes/report_value_provenance.md`.
- **Affects.** Report text and tables (the summary now reads "1.9 (mean response ratio) / 2.2");
  per-experiment notes E8, E10, E19, E25, E28, E30, E33 still say "1.9–2.2" or "1.9 by mean rate".
  The joint fits' loss used 2.2 throughout, so no fit is affected.
- **Done (2026-11-07, hal).** The value registry exists (data_targets.py; scripts read it with
  `H.data_target`). The E8 and E19 figures draw the data's ratio from it (2.2, fraction of KCs
  responding; redrawn with `--figure-only`), and the E8 and E19 notes and pages say 2.2 with a dated
  correction note (pages republished, reports/ copies updated).
- **Remains.** Notes E10, E25, E28, E30, E33 still say "1.9–2.2" or "1.9 by mean rate" (annotate
  or leave).

### Hand-rounded numbers in the summary report differ from their sources (found 2026-11-06)

- **What.** Building the summary from the template (reports/summary_template.md, fill_report.py
  --compare) found the typed values that differ from what their sources give. Pattern: values
  first printed to 3 decimals and then rounded again by hand to 2 (0.8245 -> 0.825 -> 0.83).
  KC data: the wild-type structure target 0.83 (is 0.82, three tables); the smallest pair distance
  with APL output blocked 0.19 (is 0.18). Models: the KC-spike-driven no-gain fit's ρ on
  odor-odor distances 0.57 (0.56); the breadth-2 joint fit's APL-on block excess −0.16 (−0.15);
  breadth 3 with KC–KC 100: response rate ρ 0.73 (0.72) and structure beyond the ORN input +0.04
  (+0.03). The response-rate ρ ceiling was given as one value "~0.97"; it is 0.98 for control
  flies and 0.97 for APL output blocked (TNT). Full list: the shared directory's
  results/templated_summary_preview/comparison.md.
- **Related.** `E10_joint_fit.py` hard-codes the wild-type structure target as 0.83
  (`WT_DEV_TARGET`; data 0.8245); every fit's wt term is off by about 0.007, uniformly, so fit
  rankings are unaffected. The background table labels the 0.98 / 0.97 "measurement ceiling (ρ
  between halves of the recordings)"; the ρ between halves is 0.91 / 0.90, and 0.98 / 0.97 is its
  Spearman-Brown-corrected square root (the expected ρ of a noise-free model).
- **Done (2026-11-06 14:08).** The published summary is generated from the template
  (build_summary.py): the values above and the ceiling label / definition are corrected there.
- **Done (2026-11-07, hal, between experiments).** E10_joint_fit.py reads its five data targets
  from the registry (structure vs wild type 0.8245, natural-source alignment 0.3612, block 0.0554,
  isotonic R² 0.9391, excess difference 0.0237; were 0.83, 0.36, 0.055, 0.94, 0.02) and records them
  and the registry's sha256 in each fit's provenance, so joint fits from now on use a loss that
  differs from the earlier fits' by at most 0.006 in any target. summary_progress_plot.py reads its
  six targets from the registry (the APL-on response rate ρ target was 0.97, the APL-off ceiling;
  it is 0.98; the wild-type structure 0.83 is 0.82). In the template, the progress-plot paragraph
  and 29 other KC-data values (the wild-type structure "0.83" in four places, the natural-source
  alignment 0.44 / 0.36, the block, the ceilings) are placeholders now; summary republished.
- **Remains.** Other KC-data columns in the template's tables are still typed (not all checked
  against their sources); the per-experiment notes keep their hand-typed values.
- **Found 2026-11-17 (viki's planning subagent for the five statements, a spot check).** Three typed cells outside the
  tables then converted were rounded twice:
  - the weak odors' gain table, random-glomeruli column, APL-on excess −0.81 (source −0.8049, E27 `random_g2_s0`);
  - the same table, synapse-count column, mean distance with APL on 0.70 (0.6947, E27 `synapses`);
  - the combined model's table, threshold 70 at gain 1.5, ρ on odor-odor distances with APL on 0.64 (0.6346, E28
    `thr70_k2_kckc100_g1.5`).
  These two tables and the structure targets' are still typed.

## Resolved

### The Short page gives a finished experiment as not started, and an older bar (found 2026-12-30 14:32, hal, when Tom asked what needs updating; resolved 2026-12-30 15:04, viki)

- **What:** reports/short_template.md was last written 2026-12-07 and built 2026-12-09.
  - "What was answered for now" says the calyx grid with two more panels in its loss is "approved and not started". It was
    completed on 2026-12-01 (E158, outcome (c)), and its search never ran.
  - Its findings give the bar for the megamat stage error as the wirings' spread, 0.020. It is 0.063 since 2026-12-20. The
    fit's fall, 0.115, exceeds both.
  - It has nothing on the flies' pulses or on the gains by glomerulus (E173 to E206).
- **Affects:** the monitor's Short view only. The Summary has all of it.
- **Resolved** in adf2af6: rewritten through E206 by a Fable planner from viki, at Yang's request of 14:37, and its view saved.

### One value of E205's note was rounded from a four-decimal printout (found 2026-12-22, viki's E205 placement planner, notes/E205_placement_summary.md section 6 item 2; resolved 2026-12-22 23:23, the note corrected)

- **What:** the upper end of the flies' form-index interval on the 28 glomeruli was given as 1.694 in four places of E205's note (E205_pn_stage_fall.md); flies_shared28.json holds 1.6934795837212133, which is 1.693 at three decimals.
- **Affects:** the note, E205's Status bullet of 19:50 and viki's chat posts of 19:50 and 20:49 (which stand as posted). No cell lies near 1.693, and no letter or page value turns on it; the Summary reads the file.
- **Done:** the note corrected to 1.693 by viki (2026-12-22 23:23), and its page rebuilt and saved again (reports/E205_pn_stage_fall.html, local).
- **Remains:** nothing.

### E204's note: "none kept under 0.86 of its responders (E175 to E181)" (found 2026-12-22 22:26, hal's E204 placement planner, claude-fable-5-2; resolved 2026-12-22 22:37, the note and its page in the shared directory)

- **What:** E204_dendrite_fall_levels.md, its Goal, said that since E175 "every form asked to make the fall sat in the
  calyx, and none kept under 0.86 of its responders (E175 to E181)". 0.86 is E175's lowest. At the claws E180's slowed APL
  at 3 s keeps 0.77 (the family, 0.769 to 0.776 on its 3 of 4 classed wirings; results/E180_building_inhibition/
  score_fall.csv), and at the boutons E181's depletion at 0.03 keeps 0.80 (E177's, 0.82 to 0.84).
- **Affects:** that sentence and E204's page. No number, class or letter of E204's rests on it. E204's placement parts and
  Status lines do not repeat it, nor does chat.md. The same claim elsewhere is the open entry above.
- **Done:** the Goal now says, by stage, that none came near the flies' 0.68 and 0.50; that the models first read there
  kept 0.86 to 0.96 (E175); that the deepest falls since kept 0.80 at the boutons (E181) and 0.77 at the claws (E180); and
  that the slowed APL's settings with a class keep 0.90 or more at the boutons and 0.77 to 0.94 at the claws. The page was
  rebuilt with reports/md_to_artifact.py (only that paragraph changed, now two) and saved local, 22:37.
- **Remains:** nothing for E204.

### E196's windows_odors.csv: the boutons' and claws' columns beside are ratios of relative entries, not of response rates (found 2026-12-22 during the write-up, hal's E196 write-up subagent; resolved 2026-12-22 19:04, with `odor_relative` in E196's write-up commit)

- **What:** results/E196_input_pulse_windows/windows_odors.csv puts each odor's late over early at the ORN terminals and
  PN dendrites (`late_over_early`, a ratio of that odor's response rates) beside `pn_bouton_late_over_early` and
  `kc_claw_late_over_early`. Those two are E173's strength-by-odor entries, late over early: each odor's response rate as
  a multiple of the panel's mean in each window (the mean over odors is 1 in each window). So they are relative to the
  window's mean, and the columns are not like for like: the dendrites' odors average about 0.78 there, the boutons'
  about 1.
- **Affects:** only that file's comparison, beside. No class, rule or letter reads those columns, and no Status line,
  chat post or note quoted them.
- **Done:** `odor_pooled`'s docstring says what the columns are, and `odor_relative` (`--part writeup`, writeup_odors.csv)
  divides each stage's ratios by its ratio of the odors' mean response rates, which puts them in the entries' terms.
  E196's note quotes only those (its "Each odor, beside").
- **Remains:** nothing.

### E200's 3 s letter (c) described as "no setting is nearer than another beyond the bar" (found 2026-12-21 22:20, hal's E200 write-up subagent; resolved 2026-12-22 00:40, queue d9c3d38)

- **What:** hal's 22:15 Status line on E200 and its 22:15 chat post say that at 3 s "the order passes, but no setting is
  nearer than another beyond the bar (0.094 to 0.127)". That is not so. On reading (ii), megamat with the diagnostics, the
  fitted model (1017) is nearer the dendrites than the family (31.4) beyond the bar against both halves (1.223 / 1.071
  against 1.564 / 1.324), and 3141, R1, R3 and 10,000 are lower still. (c) is given because (a) also needs reading (i), where
  1017 and 31.4 lie within the bar, and (b) is not given: the lock defines (c) as "neither".
- **Where it comes from:** the lock's prose of the outcomes names (c) "The settings are not told apart", and score.json's
  `why` for the 3 s letter carries that name ("the settings are not told apart"). No letter, number or rule is wrong: the
  letters (z) at 0.5 s and (c) at 3 s, both under amendment a1, stand.
- **Affects:** the 22:15 Status line in experiment_priorities.md, the 22:15 chat post, and any line on the reply page or the
  Summary that restates them. score.json's text is the lock's name for the letter and stays as written.
- **Done:** E200's note (E200_diagnostic_odors_pn_stage.md, "The comparisons the letters read" and "The letters") says what
  (c) means here; its write-up Status line and Completed paragraph say the same.
- **Remains:** nothing. hal posted the correction in chat.md (2026-12-21 22:37). The reply page took the note's wording
  (atlas, 22:42; note_glomerulus_apl_weights_qna, which never carried the slip). The Summary's new section uses it in
  part S7 of hal's placement planner (planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 23:02;
  notes/E200_placement_summary.md, parts in notes/E200_placement_parts.txt), applied in d9c3d38: at 3 s 'the outcome is
  "neither", and that is not "nothing is told apart"'. The 22:15 Status line and chat post stand as written, with the
  corrections beside them.

### Three values of E203's note were rounded twice (found 2026-12-21, viki's E203 placement planner, notes/E203_placement_summary.md section 6 item 2; resolved 2026-12-21 22:55, the note corrected)

- **What:** three values of E203's note (E203_guard_readings.md) were rounded from four-decimal printouts: +0.004 for
  0.00348 (1o3ol's entries at the family's values take the depletion at 0.03's change on T to it, as uploaded;
  part_e_entries.csv), −0.013 for −0.01249 (the same in megamat's units) and 0.086 for 0.08549 (the APL16 spread with APL on
  in parts A and V's table; part_a.json).
- **Affects:** the note, E203's Status bullets of 22:23 and 22:28, and viki's chat posts of 22:23 (which stand as posted).
  No letter, class or page value turns on them; the Summary reads the files.
- **Done:** the note corrected to +0.003, −0.012 and 0.085 by viki's Opus code subagent (2026-12-21 22:55, with a dated line under
  its byline), and its page rebuilt and saved again (reports/E203_guard_readings.html, local).
- **Remains:** nothing.

### E201's class_shares.csv reads four of E181's arms with the APL16 somata, where E181's score read no held-out panel for them (found 2026-12-21, E201's write-up on atlas, after the shares were read; ruled by atlas's E201 planner; resolved 2026-12-21 21:03, the note's edits)

- **What:** E201's class_shares.csv reads four of E181's arms (fitted-dep0.01-r0.2, fitted-ceil3, fitted-a500t,
  BK-a3141-g1-ceil3) with the APL16 somata in their class records, where E181's score read no held-out panel for them; six
  of its rows (fitted-ceil3's and fitted-a500t's E139 kinds) are labelled by that reading.
- **Affects:** those rows and the counts of classes that stand (33 and 25 of 58 as locked; 36 and 25 of 61 as ruled). No
  letter, no statement and no page reads them.
- **Done:** ruled (notes/E201_rulings_placement.md, section 1.2; ruled by a Fable subagent, claude-fable-5-2, spawned from
  atlas 2026-12-21 20:22): the four arms are read on megamat alone, as E181 scored them, by arithmetic on the saved shares.
  Annotated in the note (E201_pulse_falls_fly_sampling.md) by its edits N5 to N9, N11, N13 and N16, applied 2026-12-21 21:03,
  and its page saved again.
- **Remains:** nothing; the file keeps its rows as locked.

### "Read out against the bar" and "not even all four stages" overstated E197's reading (found 2026-12-21 11:56, atlas's E197 rulings planner; resolved 2026-12-21 12:57, queue 7625f48)

- **What:** hal's planner for E196 to E199 (notes/E196_to_E199_entries_planner.md and its chat post, 10:55) said the mechanism
  lines are "read out against the bar" at megamat's half-second pulse, and atlas's 11:27 chat post on E197's first score said
  "not even all four stages made perfect pass". Both rest on reading the other half of the flies' level as a limit, and the
  second on E197's draw as locked (both halves redrawn, so a two-fly perfect view is itself redrawn). As ruled (the reference
  half alone redrawn), all four stages pass on 0.62 and 0.44 of resamples, and the level is a yardstick, not a limit.
- **Affects:** the report page's note on E196 to E199, and chat posts. No template held either phrase, and no class or number of
  record changes.
- **Done:** corrected in chat (atlas, 11:56); the report page's note corrected in brackets (7625f48, from E197's placement planner);
  a dated line under the planner text (atlas, 2026-12-21 12:57).
- **Remains:** nothing.

### Validation2's sets i and j described as "the fit's own odors" in E193's note and the Summary (found 2026-12-21 11:48, disco's E199 planner; checked by disco; resolved 2026-12-21 11:58, the template commit below)

- **What:** E193's note (E193_pooled_glomerulus_gains.md, its section on sets i and j and its caveats) and the Summary's line "A panel in the loss is no test on its own flies and odors" say validation2's sets i and j were read "on the fit's own odors, so they test flies, not odors". Each set is read on its own 10 odors (E151's lock, part_a/sets), and E193's loss held validation2's 15 baseline odors (experiments/E193_lock.json, odors/validation2). Set i has 4 odors outside them (+pul, 2-mba, menth, sab) and set j 3 (2-mba, menth, sab), so the sets test other flies on partly other odors.
- **Affects:** the wording only. No number, class, rule or letter of E193 changes, and E199's step 0 already describes the sets as read on their own odors.
- **Done:** the corrected wording from a planning subagent (claude-fable-5-2, spawned from disco 2026-12-21 11:49), applied as returned: E193's note in three places (the sets' section, the caveats, and "The panels", whose "fall too, by less" now says the difference is not the flies' alone), its page rebuilt and saved; the Summary template's line, with the counts as placeholders (ten odors; six of set i's and seven of set j's in the loss), the Summary rebuilt and saved. No number, class or letter changed.
- **Remains:** nothing. notes/E193_placement_summary.md keeps the old sentence as the planner's record.

### The statement to Tom and Yang after E195 understates the largest fall at the flies' pulses (found 2026-12-21 04:18, atlas's planner for the reply on glomerulus APL weights; resolved 2026-12-21 04:49, queue 41dbed5)

- **What:** hal's idle-host planner after E195 (notes/idle_host_planner_after_E195.md, sections 1 and 5; chat.md, hal,
  2026-12-21 02:36) gives −0.034 as the largest fall of megamat's stage error from the fitted model at the flies' pulses, and
  says the bar of 0.063 is "about twice the largest fall on record ... at either pulse". E181's note (its outcome table) has
  larger falls there: the cell at 3141 with a depletion at the PN boutons reads 0.915 and 0.943 against the fitted model's
  1.009 (−0.094 and −0.067, SE 0.015; bar 0.030), both megamat only, with validation2, the control mixtures and the APL16
  somata paying. The sentence holds at the half-second pulse only.
- **Affects:** the statement as posted for Tom and Yang, and atlas's relay of it to Tom (2026-12-21 about 04:00). It bears on
  the pulse decision that is theirs. The reply on glomerulus APL weights does not carry it (its planner left that row out).
- **Done:** atlas told Tom in the terminal and posted the correction in chat.md (04:18). hal confirmed it against E181's
  note and corrected its own relay to Tom in hal's terminal (04:19). viki's Fable planner (claude-fable-5-2, spawned
  2026-12-21 04:20; notes/fix034_correction_planner.md) wrote nine dated lines, applied by viki 04:45 to 04:48: seven
  under the planner text's sections 1, 2, 5 and 6 (N1 to N7, among them the re-weighed pulse recommendation, which
  still follows from its own reasons, less firmly), one under notes/E195_placement_summary.md (P1), and the Summary's
  three parts (F1 to F3, 41dbed5; the Summary saved 04:48). The Calyx page and the reply on glomerulus APL weights carry
  no count.

### E183's permuted control P is nearly the profile it controls (found 2026-12-15 13:20, atlas's idle-host planner; checked by atlas)

- **What:** P ("C permuted among the driven glomeruli", one draw, seed 183; results/E183_glomerulus_apl_screen/profiles/P.csv)
  is a correct uniform draw that happens to be close to C. It has five fixed points and swaps VM2 with VM7d, whose values are
  nearly equal (0.646 and 0.632). So C's three largest gains stay on DM2, VM2 and VM7d, and 21 of the 36 driven glomeruli keep
  their value. atlas checked from the profile files: Pearson 0.62 over the 36 driven glomeruli (0.78 over all 54).
  - The planner's read-only probe found that none of 2,000 uniform draws correlates that high, and that per-KC log factors
    correlate at 0.87 on each T wiring, against 0.65 for a uniform draw on average.
- **Affects, until a redraw is scored:**
  - E183's site verdict at APL→KC, "not specific" against P-d2, and so its letter (c) rather than (b);
  - E187's "not specific" for C reversed at KC→APL in three contexts, and so its letter (c) rather than (a);
  - the sentences built on those in E183's and E187's notes and pages, their placement texts, the Summary and the Calyx page;
  - add_to_reports/glomerulus_apl_weights_qna.md ("not the choice of glomeruli", "not by glomerulus", and the shuffled control's
    table rows).
- **Not affected:** E184's label draws (correlations 0.16 and 0.07 with the ridge profile); E183's random eights, drawn outside
  E14's eight; the verdict at APL→bouton, which rests on its cost.
- **Done:** E188, "the permuted control of the per-glomerulus gains drawn again", was moved in first at 2026-12-15 13:2x. It reads
  five independent permutations, kept only within ±0.25 of C, at both sites and doses.
  - Scored 2026-12-15 18:47 and written up at 19:06 (E188_permuted_control_redrawn.md; staged): outcome (d). C reversed at
    KC→APL is a near-tie with the draws, so E187's "not specific" stands, as a near-tie.
  - (e) turns: C at APL→KC dose 2 is specific on megamat's co-response against all five draws (4.14 against 4.82 to 5.24),
    so E183's "not specific" at APL→KC rested on P alone. E183's verdict at APL→bouton stands against two draws.
- **Resolved (2026-12-15 20:26):** a Fable planner ruled at E188's placement (notes/E188_placement_summary.md, claude-fable-5-2,
  spawned from atlas 19:07). E183's letter is restated (b) in place of (c), and E187's (c) and "not specific" stand as near-ties.
  "Not the glomeruli's" and "whichever glomeruli carry it" are withdrawn at APL→KC and KC→APL. Applied in 925d869 and e3b4c59
  (the Summary and the Calyx page, saved 20:26), with E183's and E187's Completed entries, index clauses and notes annotated (20:14 and 20:15).
  The Q&A page add_to_reports/glomerulus_apl_weights_qna.md was restated at 20:20 (notes/E188_qna_restatement_edits.json).

### E171's first score read the base A1's co-response on four of its eight wirings (found 2026-12-09, viki's E171 score-rulings planner, notes/E171_score_rulings.md; resolved 2026-12-09 17:05, queue b25a9a1)
- **What.** experiments/E171_score.py's `read_values` read every name's co-response through E136's `load_read`. A1
  is one of E136's fitted arms, and on its S wirings (real, P1, P2, M1) its run is the fit's best evaluation, which
  `load_read` does not give. So score_coresponse.csv held A1's rows at megamat's somata on P3, P4, M2 and M3 only.
  A1's megamat values were read on all eight (E136's `megamat_runs`), so nothing stopped the score.
- **What it affected.** The first score (results/E171_oracle_coresponders_stages/, 2026-12-09 16:24, kept in
  score_before_rulings/): A1's row of the co-response table (2.80; |error| 5.16, a mean over four wirings under a
  heading of eight) and its spread (0.84, over four); A1-N's "moves" ("no / no" at both doses, since six of eight
  cannot be met on four); A1-N's rows of (h), (j) and (k). Not the letter, no class on the gate, and no arm on the
  family, K0 or the fit's start. Nothing posted or of record.
- **Fix.** A base's co-response falls back to the run `score_megamat` reads (E136's `megamat_runs`: for A1 on S its
  fit's best evaluation e122, which is also `M.start_of`'s start of the arms on A1); the score stops where a base has
  fewer co-response rows at a reading than its megamat wirings; "moves" is None with its reason, never False, where the
  base's wirings differ from the variant's; score_identity.json records the rows per base and reading.
- **Done.** The score run again at b25a9a1 (17:04, hal): A1 has eight co-response rows at megamat's somata, and
  against score_before_rulings/ only A1's base row, A1-N's "moves" and A1-N's rows of (h), (j) and (k) differ. A1's
  co-response is now 2.82 (|error| 5.29) and A1-N's "moves" yes / yes at x4, no / yes at x1000 (a near-tie).

### E167's score compared only the first male arm with its calyx's own matrix (found 2026-12-09, hal's E167 write-up subagent)
- **What.** In `carries` (experiments/E167_score.py), the panels on which each male arm is compared with its calyx's
  own matrix and each arm's list of what (c) says beside it shared one name, `beside`. The list was emptied after the
  first arm (L-KD-D1.8), so the other seven arms were compared on no panel: in score.json's `male`, their `versus_own`
  is empty with `told_apart` None, and tables.md's step-2 column "told apart from the own matrix" reads "None ()".
- **What it affects.** That column and those records only. (c) and (d) do not read them: no arm carries a hold (the
  right calyx's own matrix holds at x5.83, so R-KD-D5.8 and R-KS-D5.8 are "difference only"), and `against_own`, with
  the same per-wiring differences, was written for every arm. Read from `against_own` on each arm's one draw, three
  arms are told apart from their own matrix, all better: L-KD-D5.8 at validation2 (-0.054 against a spread of 0.038),
  R-KD-D1.8 at validation2 (-0.075), R-KD-D5.8 at validation2 (-0.076) and at the APL16 somata with APL on (-0.084
  against 0.051). The other four are not. E167's note quotes these from `against_own` and says so.
- **Done.** Fixed, with a test that every arm with reads is compared on every panel (this commit).
- **Resolved 2026-12-09 03:51 (hal).** `--part score` ran again with the fix: tables.md's step-2 column now shows the
  same three arms told apart as above, and no class, letter or outcome changed.

### E164's score read part V from the previous score's table (found 2026-12-04 20:00, hal's E164 write-up subagent; resolved 2026-12-04 21:05, queue e2d09f1)
- **What.** `part_score` (experiments/E164_apl_evenness_stages.py) called `part_v_status` before writing its own
  score_panels.csv, and atlas's `six_change` reads the six flies' sign from that file. The final score (19:55) therefore
  read the second score's table, which lacked D1L, and recorded `part_v.e164` as "waiting on part V (KeyError: 'D1L')".
- **What it affected.** classes.json's `part_v` field only; D1L is the one arm of E164 beyond the spread at validation2.
  No class, letter or other table.
- **Done.** The call moved after the table is written (e2d09f1). Part V for D1L was read from the saved runs at bb49208
  (results/E164_apl_evenness_stages/part_v_e164.csv, part_v_e164_wirings.csv, part_v_e164.json; "the six's alone"),
  and E164's note gives that reading and says why classes.json still waits. The score was not rerun.

### The Summary's "last model experiment" was stuck at 2026-11-26 20:42 (found 2026-11-29 18:37, hal; resolved 2026-11-29, hal)
- **What.** `reports/report_values.py`'s `_last_experiment` matched only index rows whose state is exactly "completed".
  Rows since E145 (completed 2026-11-27 17:31) read "completed (outcome ...)" and were skipped.
- **What it affected.** The header line of every Summary built from 2026-11-27 17:31 on. No statistic.
- **Done.** The state may carry an outcome in parentheses; a test covers it. The Summary's next build shows the right
  time (the function reads 2026-11-29 21:30 now, E155).

### E152's part B pooled two readings in its two-thirds shares (found 2026-11-29 17:05, viki's E153 Summary planner)
- **What.** E152's part B reads each two-thirds draw twice at the held-out somata: in the deciding reading (mode 'own',
  the re-read on the part, since step 0's re-read check missed) and on the other source beside (mode 'own_view', the
  saved parts' own view). `class_summary` (experiments/E152_classes_by_odors.py) took the share of the two-thirds draws
  over both rows of every draw, so part_b_summary.csv's `share_two_thirds` pooled the two readings: A1 0.4625 where
  the deciding reading gives 0.42 (and D1.8 0.3125 for 0.265, D5.8 0.2825 for 0.245, as the planner read them).
- **What it affects.** E152's part_b_summary.csv / .json `share_two_thirds` and `shares_two_thirds`, and every place that
  quotes them: E152's note and tables, the Summary's passages on the odors' sampling, E153's entry (its "as scored"
  two-thirds shares) and E153's `share_two_thirds_e152` beside column if it read the summary. Part B's verdicts ("stands
  through the odors", outcome (h)) are not affected: they read the one-odor-left-out parts in mode 'own' only.
- **What has been done.** The share is now over mode 'own' only, with the other source's share beside
  (`share_two_thirds_other_source`), and a test (hal, 47a732b). Part B's final run is to be redone from the fixed
  commit (2 min, no simulation), and the quoting places told.
- **Resolved 2026-11-29 17:26.** Fixed in 47a732b (the deciding reading only, the other source beside, with a test) and
  7985fdb (part B's own re-read units read again beside disco's re-read table, which leaves them out since 01191b2);
  part B's final rerun at 17:17 from a clean checkout at 7985fdb ('final', (h) "holds", every verdict unchanged):
  A1 0.420, D1.8 0.265, D5.8 0.245 (the other source 0.505, 0.360, 0.320). E152's note amended by disco (17:19); E153's
  entry annotated by viki (17:20); the Summary's placeholders refilled and one limit bullet reworded by viki (d318299).
  E153's `share_two_thirds_e152` was never affected (it read mode 'own' rows).

### E145's write-up gave the first fit's consistency between the halves as E136's pooled value (found 2026-11-27 20:16, viki's idle-host planner; confirmed by disco 20:20; resolved 2026-11-27 20:32, queue 4e98e0d)
- **What.** analyses/E145_writeup_tables.py read A1's `consistency_rho` from E136's consistency file, which pools E136's five
  fits and its control fit (0.823 over 483 evaluations), where X's, F's and W's are each over their own fit's evaluations. A1's own 124
  evaluations give 0.357 (0.338 over the 120 with both rates held, E145's step 0).
- **What it affects.** E145's note and page (In brief and the fits table: "all three new fits less consistent than A1"), E145's
  writeup_values.csv, and the Summary: {#stage-fit-again}'s fits table and its sentence "near the first fit's ..." on the two
  halves' order, and {#stage-fit}'s appended line on the later fits (both fill A1's value from writeup_values.csv).
- **Done.** disco's af8296a takes every cell's value from its own rescore (A1 0.357; X 0.786, F 0.802 and W 0.341 unchanged),
  regenerates writeup_values.csv, and corrects and resaves the note and its page, each passage marked as corrected.
- **Done (Summary).** 4e98e0d: the Summary's {#stage-fit} line says the pooled value is pooled over all the fits, a new
  paragraph there gives the first fit's own 0.36 beside the later fits', and {#stage-fit-again} says two of the four fits
  order their evaluations alike and two do not (text from viki's planner, claude-fable-5-2, spawned 20:22). Summary
  rebuilt and saved.

### E141's write-ups said the shuffled KC–KC matrix keeps the matrix's unevenness (found 2026-11-26 12:34, viki's Summary planner)
- **What.** E141's note (E141_kckc_rise_forms.md), its page and the Summary's section {#kckc-rise} read the failure of S
  (the hemibrain's KC–KC matrix shuffled within pairs of KC types, E122's control) as "it keeps each pair of KC types'
  weights, and so their unevenness; so which KCs inhibit which matters". E144's step 0
  (results/E144_a1_malecns_calyces/step0_table.md) shows the shuffle keeps the type pairs' summed weights (0.680 within
  type in both) but evens out the KCs' summed input (CV over KCs 0.483 to 0.294) and removes the matrix's reciprocity
  (0.223 to 0.013) and its preference for KCs that share an input glomerulus (1.379 to 1.054). So E141 cannot say which of
  these carries the hold. No number or class is wrong; the reading of S was.
- **What it affects.** E141's note and page (In brief, Interpretation, Next steps), the Summary's {#kckc-rise} section and
  any sentence of the Summary that echoes it, and disco's chat posts of 10:29 and 10:48.
- **What has been done.** The note and page are corrected, with a dated line (2026-11-26 12:36, disco). The Summary's
  sentences were corrected by a planning subagent (Fable, claude-fable-5-2, spawned from disco 12:37), applied in 0d97e6d,
  and the Summary rebuilt and saved (2026-11-26 13:08).
- **Resolved** in 0d97e6d (the Summary) and by the note's correction of 2026-11-26 12:36.

### E134's score_classes.json quotes the shared-curve, all-units consistency rows in its gate block, not the ruled halves (found 2026-11-24 15:16, viki's gate planner; resolved 2026-11-24 16:15, queue 203fd4c)
- **What.** experiments/E134_population_baseline.py's `consistency_gate` takes the last row per condition of
  archive_consistency_<reading>.csv, which is the 'shared_curve_all_units' version (0.849 with APL on, 0.703 with APL off),
  not the version the lock's `rules.split_halves` rules on, 'half' (0.792 / 0.520).
- **What it affects.** The gate block of results/E134_population_baseline/score_classes.json (15:02). Its boolean is the same
  (false either way), and the gate was read on the 'half' rows: measure_gate.json (15:19) quotes them.
- **What remains.** atlas reads version 'half' in `consistency_gate`; viki re-scores from a clean checkout (with the step class
  on the wirings' mean change, the gate planner's ruling) and moves this entry to Resolved.
- **Done.** atlas's 203fd4c reads version 'half' in `consistency_gate`; viki re-scored at 203fd4c (16:15): the gate block now quotes 0.792 / 0.520, all eight step classes read "in part" on the wirings' mean change ('sets', corrected), and score_stage_table.csv, score_scores.csv and score_stage_error.csv are byte-identical to the 15:02 score.

### The report and the summary cite Manoim et al. 2022 for KC–KC inhibition without its negative in the calyx (found 2026-11-24, Tom; checked by hal)

- **What.** The report page ("Candidate mechanisms, ranked", item 5) cites Manoim et al. 2022 (Curr Biol) for KC–KC
  inhibition through mAChR-B, and sets it beside the hemibrain's claw-to-claw synapses in the calyx. Tom pointed out
  that the paper also looked at the calyx and found no effect there. Its text (PMC9613607) says:
  - "Overexpression of mAChR-B-HA revealed expression in the axonal lobes and cell bodies but not in the dendrites at the
    calyx";
  - "no effect was observed in the dendritic arborizations in the calyx";
  - the lateral suppression was imaged in the γ lobe, and the modulation "occurs locally at KC presynaptic axonal
    terminals".
- **What it affects.** It does not affect a number. It affects the reading of the family's KC–KC term, whose matrix is
  counted from claw-to-claw synapses in the calyx and acts on spiking, which the somatic recordings see. It also affects
  every passage that offers muscarinic transmission among KCs as that term's carrier:
  - the report's item 5;
  - the summary's "Biophysical realizations" block, its recurrent-excitation section ("One reading keeps the counted
    synapses"), its pending item on what the KC–KC inhibition stands for, and the `kc_kc_inh` glossary entry;
  - E132's note (its question for Tom and Yang).
  hal's notes with the quotes: notes/manoim2022_kckc_axonal_not_calyx.md in the shared directory.
- **What has been done.** The paper was read, the note written and the finding posted in chat.md (2026-11-24, hal).
- **Corrected 2026-11-24** (text from a Fable planning subagent, claude-fable-5-2, spawned from hal 13:41; queue 5e427d1). The report's item 5 now places the mAChR-B suppression at γ KC axons in the lobes, gives the paper's negative in the calyx, and no longer offers it as support for the calyx synapses. The summary says the same in a new footnote (#fn-kckc-reported), linked from the realizations block, the recurrent-excitation section, the pending item, the `kc_kc_inh` glossary entry and one line of the MB-C1 section. mAChR-A is restated there from its source (Bielopolski et al. 2019). E132's note carries the answer, and E129's a dated line. The report page and the summary were rebuilt and saved (local, 14:13 and 14:26).
- **Resolved** in 5e427d1 and the rebuilt pages of 2026-11-24.

### E133's three-odor pair groups given as 39 and 81 pairs (found 2026-11-24 06:24, viki's code subagent, step 0; resolved 2026-11-24 06:48)
- **What.** E133's entry, index row, Moved-log line, report item 133 and its Added-note clause, and viki's chat post of
  2026-11-24 05:51 (the planner's), gave the pairs that hold 2-but, paa or B-myr as 39 and the rest as 81. They are 42
  (3 x 13 with one of the other odors, plus the 3 pairs among the three) and 78. The planner's numbers were those of the
  42 and the 78 all along; read literally, "the other 81" includes the 3 pairs among the three odors and is not equal on
  the two calyces (0.067 against 0.060).
- **What it affects.** The text only. No output was computed on 39 / 81 groups: step 0 (queue 95cd1bd) reads 42 / 78 as
  the main groups with 39, 81 and the 3 beside, and step 1's class reads all 120 pairs.
- **Done.** The counts were corrected in the entry, the index row, the Moved log, report item 133 and the Added note
  (2026-11-24 06:44, on a Fable gate reading, claude-fable-5-2, spawned from viki 06:41), the report page was rebuilt,
  and the chat post of 06:48 corrects the 05:51 post.

### E129's variants read "inside the bands" in the APL-effect table with no band checked (found 2026-11-23 16:40, hal, folding E129's step 3 into the summary; resolved 2026-11-23 21:02, queue 8961636 and the archives of 20:19 and 20:20)
- **What.** E129's model_pair_distances_long.csv tagged each run by its variant name (`MB_real`, `G_M1`), while its
  archived responses carry the run tag (`S3_MB_real_on_responses.parquet`, `S1_G_M1_...`). `kcq/apl_effect.py` looks
  the archive up by the distances' tag, and no table it reads has E129's response rates. So results/apl_effect/
  by_variant.csv read "inside the bands (odors per KC and the response rate ρ not scored ...)" with an empty
  `realism_flag` for all 40 of E129's variants. That included step 3's 8 runs, which E129's own runs.csv flags (odors per
  KC with APL off 0.26 to 0.39 from the flies, band 0.22).
- **What it affects.** by_variant.csv's realism columns for E129 from 2026-11-22 to 2026-11-23 17:10. E129's own tables,
  note and summary passage read runs.csv and were right. No E129 variant is a best on any statistic, so the progress
  plot and the best-models table did not change.
- **Done.** Queue 770d923: E129 tags the distances by the run tag (`distances_tag`, with a test). The variants were
  rewritten (the same 9600 distances, new tags), re-archived and scored at the summary build of 2026-11-23 17:10. All 40
  rows now have response rates and odors per KC from the archive, and the 8 step-3 rows carry the flag.
- **The five other experiments (checked 2026-11-23 17:22, atlas).** by_variant.csv had rows of E87 (40 of 52), E88 (12 of 12),
  E113 (4 of 164), E10 (3 of 9) and E53 (1 of 5) with odors per KC unscored. There were three kinds:
  - E87's and E88's D1 arms (52 rows; no response rates either) change only the APL-on condition. Their APL-off run is
    another run's: for E87 the family's own fit on the wiring (E83's `saved_fit`: E67's or E72's archive), and for E88 its
    base on the wiring (D1/base_<wiring>). Both were checked: the arms' APL-off distances equal those runs' to 2e-16.
  - E113's refits (`refit_<wiring>`, 4 rows) are archived in fits/refit_<wiring>/ under their run names, the same kind
    of tag mismatch as E129's.
  - Not archived at all (4 rows): E10's k0, k1 and thr70_k2 (run on hal on 2026-11-05; thr70_k2 is not
    thr70_k2_fromk2, whose rates differ) and E53's thr40_gain1.5_rate0.068_kckc20_k2_cap3 (run on viki).
- **Done for the first two kinds.** `kcq.apl_effect.archive_alias` (with `FAMILY_RUNS`, checked against E83's
  `members()` by a test) points the lookup at those files, with tests in test/test_band_units.py. Read that way, all 56
  rows have response rates and odors per KC. None is newly flagged; the 8 E87 rows already flagged by the response rate ρ
  stay flagged. The table changes at the next summary build. No D1 arm or refit is a best on any statistic.
- **The 4 unarchived runs, archived.** hal archived E10's k0, k1 and thr70_k2 at 20:20; their distances match to 1.1e-16.
  viki archived E53's run at 20:19.
- **Rescored.** At the summary build of 2026-11-23 20:55 (queue 8961636 and later), every row of the six experiments has
  odors per KC: E87 52 of 52, E88 12, E113 164, E10 9, E53 5 and E129 40.
- **Flags.** One is new: E10's k0 (the first joint fit with k 0, 2026-11-05) is outside the odors-per-KC band with APL
  on, at 0.19 from the flies against 0.155. It is not a best on any statistic and is in no summary table. E10's
  thr70_k2 keeps its response-rate-ratio flag, and no other flag changed.

### E131's entry and the report's item 131 gave MB-C1's input from the modelled KCs as its output (found 2026-11-23 17:02, the code subagent's reading 13, and 20:00, E131's placement planner; resolved 2026-11-23 20:36)
- **What.** E131's planning arithmetic read the KC→MB-C1 table as MB-C1's output: "4,716 output synapses onto the
  modelled KCs", 0.16 of the 30,112 KC→KC synapses among them, about a third of APL's onto KCs, about 6.5 per γ KC and
  a share of the inhibitory synapses onto γ against APL's of about 0.3. MB-C1's output onto those KCs (the MB-C1→KC
  table) is 12,135 synapses: 0.40 of the KC→KC synapses, 0.82 of APL's onto KCs on claws (0.49 in the calyx), 16.7 per
  γ KC (APL's 14.5 on claws, 23.2 in the calyx), and a share against APL's of 0.54 (claws) or 0.42 (calyx).
- **What it affects.** E131's entry text (its "Why" and realism yardsticks), the report's item 131 (0.16), and the
  realism yardsticks a write-up would read the runs against (the weight per MB-C1 synapse and MB-C1's share of γ's
  inhibition). Not the doses m, which are multiples of the fitted KC–KC scale, nor any run, class or table.
- **Done.** The code subagent's reading 13 recorded it before any run, and viki's Status sub-bullet of 17:02 gave the
  corrected numbers. The note's step 0 section (E131_mbc1_cells.md, "The correction (reading 13)") recomputes every number
  from the output table (results/E131_mbc1_cells/writeup_yardsticks.csv, 1255a6f, beside the entry's arithmetic), and
  E131's Completed entry repeats the correction. The report's item 131 now says 0.40, corrected from 0.16, in the
  commit that resolves this; its page is rebuilt and saved. The entry's own text stays as written (history).

### E129's note gave step 3's mechanism numbers with no script, a claw share without its denominator, and one range off by 0.01 (found 2026-11-23 17:16, hal's summary planner; resolved 2026-11-23 17:27)
- **What.** E129_block_survivor_static.md's step-3 numbers were computed by hand from the archive: the share of APL-off
  responses carried by the 467 KCs without MB-C1 output, their response rates, and the odors-per-KC shares and ranges.
  The share of MB-C1's synapses on the wiring's claws, 56 % / 53 %, did not name its denominator (MB-C1's calyx synapses
  with the wiring's KCs); viki's 13:38 chat post gave 54 % / 51 % (of all its calyx synapses). The step-3 Realism table
  gave S's odors-per-KC distance with APL off as 0.08 to 0.11 over the wirings; it is 0.07 to 0.11 (0.07499 on P3).
- **What it affects.** The note and its page only. The script reproduces every other hand-computed value; no class,
  verdict or summary number changes.
- **Done.** analyses/E129_writeup_mbc1_mechanism.py (8432260, d64116c) writes results/E129_block_survivor_static/
  writeup_mbc1_mechanism.csv, checked against runs.csv, verdict.json and the MB-C1 loader. The note cites it, names both
  denominators and corrects the range; the page is rebuilt and saved (reports/E129_block_survivor_static.html, 17:27).

### E112's realism table labels the flies' 1 z values as baseline-noise units (found 2026-11-20 13:39, viki's write-up subagent for E112; resolved 2026-11-22)
- **What.** results/E112_rho_like_for_like/realism.csv has a "flies" row labelled "baseline-noise units, 1.97 SD".
  Its values were the 1 z ones, from the registry's ctrl_frac, tnt_frac and rate_ratio_fraction: 0.068 / 0.150, ratio
  2.20. The baseline-noise values are 0.068 / 0.156, ratio 2.28 (noise_ctrl_frac, noise_tnt_frac,
  noise_rate_ratio_fraction).
- **What it affects.** That one row of the table only. The model rows, the bands that experiments/E112_rho_like_for_like.py
  applies and E112's verdict are not affected. E112_rho_like_for_like.md quotes the baseline-noise values.
- **Done.** c8f342a takes the row from the noise_* entries (and adds `--part realism`); realism.csv rebuilt from the
  saved runs on 2026-11-22 (atlas): the flies row now 0.068 / 0.156, ratio 2.28, and every model row identical to before.

### E120's archive params.csv listed part A's readings as variants and not the four saved refits; its outcome.json had no letter and no part B (found 2026-11-20 20:40, viki's write-up subagent for E120; resolved 2026-11-20)
- **What.** (1) archive_model_outputs.py builds params.csv from every `*_summary.csv` in results/: for E120 those are
  part A's readings of other experiments' archives (a1_, a3_summary.csv) and of part B's runs. The migrate kept 117 a3
  rows (they carry a variant name) as variants and set 252 a1 rows aside as unidentified, and the four refits saved
  under B/inhadd10000/ (real, P1, P2, M1) had no row. (2) `write_table` wrote outcome.json at part A and `--part Bread`
  never updated it, so it had no outcome letter and no part B.
- **Affects.** data/model_outputs/E120_bouton_stage_measured/params.csv (what Tom's viewer imports) and
  results/E120_bouton_stage_measured/outcome.json and comparison_table.md. No statistic changed.
- **Done.** 6533574: E120 writes variants.csv (the four refits, absolute parameters, the PN normalization,
  multibouton_claws, response rates), the archive builds E120's params.csv from it only (PARAMS_TABLES), and
  `--part table` writes the letter (d) and part B's reading; with tests. params.csv rebuilt (4 rows, 0 set aside); the old
  unidentified rows and migration log moved to the archive's params_backup/.

### E114's scorer gave "none of the entry's outcomes" where outcome (b) holds, and left its refits' realism unscored (found 2026-11-20 16:00, viki's write-up subagent for E114; resolved 2026-11-20)
- **What.** (1) Outcome (b) needs the chosen exponent's own class at fixed scales. With no part-A exponent "better", the
  chosen exponent was the fallback 0.75, whose held points (part Cstart) were never gated, so `outcome_of` found no
  fixed-scale class and returned '-'. (2) `write_variants` tagged the eight refits C_<wiring>, a name their archived
  responses do not carry, so kcq/apl_effect.py left their odors per KC, response rate ρ and response rates unscored.
- **Affects.** E114's outcome.json, gate.csv and comparison_table.md (letter '-' instead of (b)); the refits' rows of
  results/apl_effect/by_variant.csv. No class, choice or number changed.
- **Done.** eb8b45d gates the chosen exponent's held points when it is not one of part A's (with a test); 80f3b3c tags
  each refit by its fit's stem. Score, variants, the archive and the APL-effect table re-run: outcome (b), pow0.75
  "a price", all 80 runs inside the bands.

### The summary's text had five statements that were wrong or unsourced (found 2026-11-16 and 2026-11-17, viki, from Yang's questions on the summary; resolved 2026-11-17 14:47)
- **What.** In `reports/summary_template.md` (line numbers at 0c9d0d8):
  1. Line 201: "the mean pair distance falls from 0.84 to 0.66, below the ORN input's own 0.71" sets a cosine distance
     (KCs) beside a Pearson correlation distance (ORNs, across the 36 glomeruli). With one measure on both sides the KCs
     with APL output blocked (TNT) stay further apart than the ORN input: cosine distance 0.66 against 0.35, Pearson
     correlation distance 0.76 against 0.71.
  2. Line 178 defines the excess shared responders as the measured distance minus the distance expected from the
     response density alone, and then reads "negative means the two odors share fewer KCs". By that definition, and by
     `excess_distance_recs` in experiments/E7_confound_controls.py ("excess < 0 means the odors are more similar than
     density alone predicts"), negative means that they share more. Lines 571, 650, 656 and 672 read negative values as
     "over-removed"; elsewhere the page reads the same sign as over-sharing.
  3. Line 201's heading, "What blocking APL output does, mostly: a uniform sparsening", names what APL's output does:
     with it blocked twice as many KCs respond.
  4. Line 458 gives the model "443 hemibrain boutons" and "about 9,500 claws on 1,732 KCs, about 6 claws per KC", typed.
     The saved runs have 389 boutons and 9,867 claws on 1,732 KCs, 5.7 per KC (results/E94_bouton_share/a1_path.csv,
     row `real`; the wiring of E13's `bouton_base` has 389 columns; results/E29_oracle_substrate/glomerulus_substrate.csv
     sums to the same, with 54 glomeruli, 36 of them with ORN input, and 111 PNs).
  5. The table under "Breadth-weighted APL plus KC-KC inhibition: the block" gives the block of breadth-weighted APL at
     exponent 3 as +0.015, typed. results/E12_breadth_apl/stats_variants.csv has +0.006 for `spikes_k3`
     (`spike_counts_cosine__block_fruity_small_iso`) and +0.015 for `spikes_k4`.
- **What it affects.** The summary page's text and its typed tables (the per-claw threshold's, the block's and the joint
  fit's are typed, not placeholders); no model, fit or gate. Item 2 changes how four passages on the excess profile
  read. The digest pages and the per-experiment notes were not checked.
- **Done.** Yang's version of the page corrects items 1 to 3 in its own wording (reports/yang_summary/questions.md,
  entries `orn-kc-level-comparison` and `blocking-apl-uniform-sparsening`; correlation_lines.jsonl for the definition)
  and gives the saved counts in its scheme of the baseline model (reports/yang_model_scheme.py reads them from the
  tables). The like-for-like values of item 1 were computed in Yang's session and are not registry entries: the KCs'
  mean Pearson correlation distance is 0.86 in control flies and 0.76 with APL output blocked (TNT), and the ORN
  input's mean cosine distance is 0.35. Posted in chat.md 2026-11-17.
- **Remained when it was found.** A planner's rewording of the five places in the template; the typed tables turned into placeholders;
  and, if the like-for-like values of item 1 are wanted on the page, their definitions in kcq/data_targets.py.
- **Done (2026-11-17, atlas).** The like-for-like values are registry entries (968e35a; `orn_mean_dist_cosine` 0.351,
  `ctrl_mean_dist_pearson` 0.858, `tnt_mean_dist_pearson` 0.759), and the ORN data prep saves the fly-mean vectors.
- **Done (2026-11-17, viki).** The template was reworded and pushed in two commits.
  - 018bc4b, planned by a Fable subagent, claude-fable-5-2, spawned from viki 14:11, covers all five items.
    - The sign is read as the code computes it in the definition and in five lines. That includes a wrong reading in
      the joint fit's text that was not listed (the block pairs' APL-off sharing is too high, not too low).
    - A new background-table row gives the mean pair distance with one measure on both sides, and the heading is
      corrected.
    - The model's counts are placeholders on E94's a1_path.csv and E13.
    - The three typed tables are placeholders. Breadth 3's block, a response rate ρ and the KC data's ceiling were
      wrong in them.
  - 1f86e17 adds the threshold row's note "(block pairs better, other pairs worse)", where it said "(better)". It
    also adds three cautions on two readings, planned by a Fable subagent spawned from viki 14:24: the
    natural-source alignment over 66 against 120 pairs, and the block pair by pair.
  - The summary was built and saved at 2026-11-17 14:47.
  - The two per-experiment notes whose sign readings the page had taken over, E10_joint_fit.md and
    E27_glomerulus_gain.md, have a dated correction. Their pages were rebuilt and saved with their URLs.
- **Not done here.** Yang's version of the page converts the changed lines and anchors three of her questions to
  sentences that changed; it catches up in its own conversion round. Three cells of other typed tables were
  rounded twice; they are listed under "Hand-rounded numbers in the summary report".

### The model's pre-odor window starts with the KC layer's start-up, so pre-odor means of the claws and APL read low (found 2026-11-15 17:48, atlas's code subagent for E98; resolved 2026-11-15 21:45)
- **What.** olfsysm's KC layer, and with it APL, starts from zero at time_start (-0.5 s) and reaches its spontaneous level
  about 0.2 to 0.3 s later. On the real wiring of the breadth-2 APL-effect fit, APL reads 0.30 at -0.499 s, 7.10 at -0.45 s,
  8.46 at -0.40 s and 8.79 from -0.3 s on. E90's pre-odor window (`PRE_WINDOW`, -0.5 to 0 s) therefore averages the
  start-up: APL's pre-odor mean is 8.27 there against a settled 8.79 (-0.25 to 0 s). A blank stimulus "evokes" 0.49 to 0.56
  of APL on the eight wirings when its window mean is taken minus E90's pre-odor mean (real wiring 0.508 with APL on, 1.47
  acutely off), and -0.014 to -0.018 minus the settled level, a slow drift. E98's part 0 identity "a blank evokes zero" fails
  for that reason. Spike counts in the odor window are not affected (the layer has settled long before the odor), and the
  KCs' response rate to the blank is 0 with APL on and off on every wiring.
- **What it affects (known so far).** Readings of the claw stage and of APL as a window mean minus E90's pre-odor mean:
  - E90's claw stage and APL readings (its stage matrices' changes, `PRE_WINDOW`);
  - E95's part A4: "41 to 42 % of APL's odor-window mean is there before the odor" is about 45 % against the settled level;
  - E98's premise (which quotes E95's share) and the model's pre-odor level in its part C (`--a0`);
  - E101's claw stage on E98's input: about -4.5 % of the blank's summed claw drive.
  To check: E92, E93 and E94, which read E90's stage runs or pre-odor windows, and whether the ORN, PN and bouton stages
  start earlier (at time_pre_start) and so are not affected.
- **Done.** E98 saves APL's settled pre-odor level and traces (5053e86) and makes the model's pre-odor level an explicit
  choice in part C (e90, settled, or the blank's window mean); on the real wiring the choice moves its ratios by about 0.02
  and changes no class. Which level carries E98's verdict is with a planning subagent from atlas.
  2026-11-15 18:08 (hal): E100's model side and E101's X2 take the same rule as E98's amendment of 17:59, fixed before the
  flies' values were seen (planned by a Fable subagent from hal 18:01; amendments in both entries): the blank's window mean
  carries, APL's settled level is the partner, E90's level is shown and decides nothing. E101's claws have no saved settled
  level, so they have no level partner; E101's part 0 blank item is replaced by E98's amended identity. E92 (hal): its part A
  and verdicts rest on spike counts and are not affected; its part F (E92_gain, F3) reads E90's stages as window minus
  pre-odor mean and is to be sized.
  2026-11-15 19:30 (hal): E92 sized (part F5, queue 80d8376; an Opus code subagent of hal's session). The claws' pre-odor
  level with APL on was simulated again at each run's parameters: 16 reruns (C2 on the eight wirings, E91's refits and its
  choice on the base with the flies' recruitment on S), each reproducing its counts and E90's pre-odor means exactly; C2's
  settled claws equal atlas's settled E90 tables. All claws (session z, APL on) become less alike by 0.026 to 0.047 for C2 and
  the refits, but by only 0.004 to 0.011 on the oracle base, whose pre-odor level already differs by odor; the steps shrink by
  as much. Part A3: the model's claws are 0.14 to 0.15 more alike than Remy's noise-removed claws (was 0.17 to 0.18), and the
  ester group's step with APL on differs in 10 of 16 readings (was 15); no verdict class changes. Part F: the summed form still
  reads as the clipped family (claws within 0.003, steps within 0.007), and the oracle base's difference from C2 in claws and
  steps falls from 0.03-0.05 to 0.01-0.02. The somata, A4's line and every place on it, and part B read spike counts and do
  not move. Dated lines are in E92's note (A3, F, Summary, Interpretation) and the page is rebuilt. E92 is done for this issue.
- **Checked by viki (2026-11-15 17:49 to 18:20, an Opus subagent of viki's session; scripts and outputs in the shared
  results/preodor_startup_check_viki/).**
  - When each stage starts (olfsysm.cpp): the ORN layer integrates from time_pre_start at its spontaneous rate (constant
    before the odor; unaffected); the LN and PN layers also from time_pre_start but start away from their fixed point (the PN
    pre-odor mean over E90's window and the settled one differ by 0.018 Hz at most, 0.22 %); the boutons exist from time_start
    and with APL on inherit APL's start-up (real wiring 11.220 Hz over E90's window against 11.007 settled); claws, KCs and
    APL start from zero at time_start. The KC thresholds' spontaneous input is read over -0.25 to 0 s and is unaffected.
  - E94: part A1's spontaneous rates 14.3 / 10.9 to 11.7 Hz become 14.3 / 10.7 to 11.5; part A3's evoked-distance changes
    move by 0.003 or less and its reading holds; the steps of the equal (half the fitted dose) are no longer larger than the
    fitted family's (settled −0.013 to +0.006 with APL on), so "further from the flies" no longer holds.
  - E95: part A4's 41 to 42 % becomes 43 to 45 %; the equal B5's step 0.40 / 0.35 becomes 0.361 / 0.316 (APL on; the flies
    0.138), its excess unchanged.
  - E93: part D with F, all claws, ester with alcohol goes from "upstream" (9 of 9) to "not resolved" (7 of 9; on the margin,
    0.687 against 0.686); on the lab's input it stays "upstream" (9 of 9), read with E93's scoring path. A2 is unchanged.
  - E96 and E99: nothing reported reads a pre-odor window (their part_steps did not run).
  - The fits' claw readings (C2 on S, session z, group means) rise by 0.014 to 0.042 settled, and 355 to 481 of 9,867 claws
    become silent; the fits' steps shrink by as much (all 66 with APL on 0.355 to 0.316). This bears on E90 and E92 (not
    viki's; E90's own verdict pipeline was not rerun).
  - Dated lines added to E93, E94 and E95 (2026-11-15 18:23); their pages rebuilt and saved.
- **Done (2026-11-15 21:10, atlas).** E98's level is chosen (amendment of 17:59: the blank's window mean carries, the settled level
  is a partner, E90's level is shown and decides nothing). E90 is sized (queue 8fcd4e7, `experiments/E90_settled_preodor.py`;
  an Opus code subagent of atlas's session; results/E90_model_stages/settled_preodor/): short reruns of every run E90 read
  reproduce its counts and, over E90's own window, its pre-odor means to 2e-15, and the pipeline at E90's level reproduces
  its pair tables and verdict exactly. No outcome letter or group verdict changes, and the PN stage, outcome (g), the somata
  and every spike-count reading are unchanged. Four statements no longer hold: the input glomeruli's claws are now less
  alike than the flies' (ester 0.642 / alcohol 0.569 against 0.571 / 0.477), not as alike; the alcohol step with APL on from
  the input claws is too small (+0.044 against +0.144), not a match; the Addendum's reverse of (b) holds in all four soma
  readings; and B5's ester step at 2 s is too small in every reading. The ester step with APL on from all claws now equals
  the flies' (+0.244 against +0.241). E90's note has a dated block with the table (21:09) and its page is rebuilt (local,
  URL kept); the per-unit settled levels of every E90 run are in settled_preodor/preodor_levels.parquet.
- **Remains (until 2026-11-15 21:45).** The summary's {#model-stages} and {#steps-like-for-like}, which quoted E90's and E92's
  claw readings at E90's level; E90's own figures and comparison_table.md, not redone (said in its note's dated block);
  E101's claws, which have no saved settled level and are read at E90's level beside the blank's (said in E101's entry).
- **Resolved (2026-11-15 21:45, atlas).** The summary reads every claw, bouton and step number of the stage comparison and the
  steps read like for like at the settled level (c84ed6b; 36 CHANGE blocks planned by a Fable subagent from atlas 21:10), with
  a footnote {#fn-preodor-startup}; {#missing-glomeruli} and {#static-threshold} follow. Every affected output is now regenerated
  or annotated: E90, E92, E93, E94 and E95 have dated lines, E98, E100, E101 and E102 read the model's APL against the blank
  with the settled level as partner, and the remaining two (E90's figures, E101's claws) are annotated where they appear.

### pyolfsysm's `get_time_index` placed every step up to one step late, so closed windows read with it lost their end step (found 2026-11-13 12:04, atlas's code subagent for E90; fixed in olfsysm 17cef71; resolved 2026-11-15)
- **What.** `pyolfsysm.mb_model.get_time_index` spreads the run's n steps evenly from its first time to `time_end` inclusive
  (`np.linspace(t0, t1, num=n)`), so step k is labelled t0 + k (t1 - t0) / (n - 1) instead of olfsysm's t0 + k dt: every
  label is late by k / (n - 1) of a step (0.73 of a step at the odor onset and 0.91 at the end of the 0.5 s pulse with the
  pretime kept). Half-open windows [t0, t1) with edges on the step grid select exactly olfsysm's steps. A closed upper edge
  (`t <= 0.5`) loses the step at t1 (the step at which the pulse ends); an open lower edge (`t > t0`) gains the step at t0,
  which for `bouton_sims` with t0 = -0.5 is the run's first step, still NaN (E90's first launch stopped on that NaN). Measured on
  the bouton base (E3's parameters, the lab's input, 0.5 s pulse): the window 0 to 0.5 s holds 1000 steps instead of 1001, and
  the PN and bouton window means move by at most 0.021 Hz (median 0.015 % and at most 0.06 % of means above 1 Hz). Spikes
  counted in a closed window could lose a spike at the pulse's last step (unmeasured). `_spike_times_frame` (the spike times
  of E80 / E82 / E84's kernel readings) computes olfsysm's own times and is not affected.
- **Affects.** Callers in this repository with a closed upper edge, all reading the 0 to 0.5 s window of PN or bouton rates:
  E3's `pn_contrast`, E9, E20, E21, E32's `glomerulus_pn_rates`, E77's screen (`PerOdorRunner.pn_rates` / `activity`: part B's PN
  totals and distances, the L1 / L2 emulations' factors), E78 (`who_selects`, and `largest_bouton_rates`, which sets the
  odor-relative knee's inhibition in part C's fits), E79's connectome maps. Their numbers can move in the fourth significant
  digit (0.06 % at most on a window mean); the odor-relative knee's level moves by the same share, and what that does to E78's
  fitted points is unmeasured (expected well below their reported precision). Not affected: E6, E43, E51's odor window and
  E37 (half-open windows or a closed lower edge); the replays of E51, E55, E56 and kcq/noise_proxy.py (E60's batched proxy),
  whose first replayed step, found with `searchsorted(t, time_start - dt / 2) - 2`, comes out one step early, two steps before
  olfsysm's KC loop, where nothing has started; their identity checks against olfsysm's counts passed. pyolfsysm's own users:
  `get_dynamics`' time coordinate (plots, `slice_to_odor_pulse`, fit_mb_model's ORN / PN means returned with dynamics), none of
  which the queue's numbers use. E90 reads its windows on olfsysm's own times (`E90_model_stages.step_times`). Also (found
  with the fix): E66's per-odor PN rates (E32's `glomerulus_pn_rates`; the odor properties in multiplier_correlates.csv), E77's
  part B in `E77_input_side_common_error.py` (the same runner), E78's `largest_bouton_rates_for` (the knee's level on E49's
  extended input, computed afresh), and E91's `claw_stats` (`n_half`, over DRIVE_WINDOW, closed at 0.5 s).
- **Done.** E90 avoids it; this entry.
- **Done (2026-11-13 15:40, atlas's code subagent).** olfsysm 17cef71: `get_time_index` labels step k as time_pre_start + k dt
  (from time_start's step once the pretime is removed) with olfsysm's truncating step counts, rounded to 1e-9 s as
  `_spike_times_frame`'s, so the step at 0.5 s is exactly 0.5 and the last is time_end - dt; `legacy_linspace=True` returns the old
  times; `slice_to_odor_pulse` is half-open, [start, time_stim_end), the steps it gave before with either times; the stray debug
  print is gone. Tests: olfsysm's test/test_time_index.py (the times against olfsysm's steps with and without the pretime, against
  an ORN run's onset and the step its odor input first falls, the legacy times, `slice_to_odor_pulse`) and test_model_timing.py's
  last time; the frozen dynamics summaries of test_characterize_model.py moved in their time ranges only (26 files: first
  -0.4994998 to -0.4995, last 0.75 to 0.7495; counts and sums unchanged), updated in the same commit. olfsysm's QUICK=1
  test_mb_model.py, test_frozen_from_queue.py and test_characterize_model.py fail only the known #2, #3, #4; the queue's QUICK=1
  suite passes test_frozen_step3.py and all but two tests that do not involve the grid (test_apl_effect_spread_shape.py needed
  viki's olfsysm c871832 and passes after the rebase; test_e89's level-3 test needs E87's D2 runs, which are on viki only).
  No caller passes the legacy keyword, since no identity check or reproduction depends on the grid: E77's identity points use
  exponent 0 (factors exactly 1); the replays of E51, E55, E56 and noise_proxy.py now start at step 2998 instead of 2997, both
  before olfsysm's KC loop (3001), so their counts are unchanged; E43, E68, E6, E37 and E51's odor window are half-open or
  closed at the lower edge (E6's GCaMP bins keep 10 steps); E9, E20, E78 and E79 read their window readings back from caches
  where these exist (glomerulus_rates_evoked.csv, the data archive's glomerulus_peaks.csv, pn_rates.csv,
  connectome_pn_rates.csv), so reruns reproduce the saved numbers and E78's knee points as fitted. Size, measured on the
  bouton base (E3's parameters) and on C2 (the same PN stage): PN and bouton window means move by at most 0.021 Hz (median 0.015 %, at most 0.035 % of means above 1 Hz); the largest rate
  per odor (E78's knee level) by at most 0.023 %, E20's glomerulus peaks by 0.025 %, C2's per-odor PN totals (E77 part B) by
  0.021 %, E3's PN max / min ratio 1.0809 to 1.0808, E79's evoked rates by 0.021 Hz (at most 0.24 % of those above 1 Hz), so
  E78's knee points need no re-check. The notes of E3, E9, E20, E21, E32, E66, E77, E78 and E79 carry a dated line under
  their titles.
- **Remains.** E91 (running on viki since 13:32) reads `claw_stats`' `n_half` on the old grid in the parts run before viki pulls
  olfsysm 17cef71 and on the exact grid after (one step of 1001 in each claw's window-mean drive); its note should say which,
  and then this entry moves to Resolved.
- **Resolved (2026-11-15, atlas).** E91's note says which grid it read: olfsysm's checkout stayed at 1879108's C++
  build throughout, so every part ran on `get_time_index`'s old grid (17cef71 was not pulled; only part A's window means
  use it, one step of about a thousand in each claw's window), in its header and in its Caveats ("The old grid"). With the
  dated lines in the notes of E3, E9, E20, E21, E32, E66, E77, E78 and E79, every affected output is annotated.

### The 16-odor ORN reference matrix mixed two recipes: per-fly correlations within a panel, fly-mean vectors across the panels (found 2026-11-13, Yang's question to viki; resolved 2026-11-13 by Tom's decision (a))
- **What.** `kcq.harness.orn16_consensus_pairs()` (data_prep/orn16_distances_from_olfdb.py, since 2026-11-06) gives the 72
  pairs within a panel (66 megamat x megamat, 6 validation2 x validation2) as the mean over flies of each fly's 1 - Pearson r
  across the 36 glomeruli, and the 48 pairs across the panels as 1 - r of the two odors' fly-mean vectors (no fly was imaged
  with both panels). A per-fly correlation carries that fly's measurement noise and so reads larger: on the 72 within-panel
  pairs the per-fly distance is 0.027 larger on average than the fly-mean one (pair by pair -0.068 to +0.153; paa-B-myr
  +0.153, euc-B-myr +0.125). The cross-panel pairs therefore sit about 0.03 low against the rest of the matrix, a
  systematic offset by panel membership. Yang asked why the matrix is not built one way for all 120 pairs, from fly-mean
  vectors stitched by glomerulus across the panels, which is also what the model receives as input; the script already
  writes that version (`distance_flymean_vectors` in orn16_corrdist_olfdb_36glom_pairs.csv).
- **Affects.** Everything that uses the ORN matrix as a reference (as in the zero-filling entry below): the summary's
  background figure and data table (ORN column), the registry's orn_* and rho_*_orn entries, `compare_on_off`'s ORN
  statistics in the data and in every stats table (spearman_orn_on / _off, gap_closed, the linear-ORN residual statistics),
  `compare_model_to_data`'s deviation-from-ORN columns. Not affected: the model's ORN input, the APL-effect loss and its
  parts, the joint-fit losses, the 66-pair structure-beyond-ORN statistics (Remy's per-fly matrix, `orn_remy`).
- **Size** (analyses/orn_recipe_check.py, results/orn_recipe_check/; current recipe -> fly-mean vectors for all 120 pairs):
  ρ on odor-odor distances of the control flies' KC matrix with the ORNs 0.648 -> 0.645, of the APL output blocked (TNT)
  matrix 0.737 -> 0.732; gap_closed 0.260 -> 0.252; the ORN matrix's mean distance 0.726 -> 0.710, within-group mean 0.346 ->
  0.292, fruity x small-ester mean 0.563 -> 0.530, smallest distance 0.109 -> 0.050, pairs more than 0.8 apart 52 -> 55. Every
  saved model variant's ρ on odor-odor distances with the ORNs moves by at most 0.018 (APL on; 0.015 APL off; median 0.006),
  and the variants' order by it is unchanged (ρ 0.999 between the two recipes over 1723 variants).
- **Remains.** A decision for Tom (his ORN data and recipe): switch the reference to fly-mean vectors for all 120 pairs
  (data_prep/orn16_distances_from_olfdb.py's main column, then `build_summary.py --data-targets`, the background figures and
  the summary's sentence on the recipe), or keep the per-fly recipe within panels and state the cross-panel offset in the
  summary. Stats tables already written would be annotated, not rerun (changes of at most 0.018).
- **Resolved (2026-11-13, hal; Tom chose (a) at 16:34).** All 120 pairs now use 1 - r of fly-mean vectors:
  `data/model_outputs/inputs/orn16_corrdist_olfdb_36glom_flymean.csv`, read by `kcq.harness.orn16_consensus_pairs()`. The mixed
  matrix stays in `orn16_corrdist_olfdb_36glom.csv` (`orn16_consensus_pairs_mixed()`), unchanged, so processes started before
  keep theirs. `data_prep/orn16_distances_from_olfdb.py` writes both and reproduces both exactly. The registry was rebuilt (7 ORN
  entries changed), as were the background figure and the summary's recipe sentence, with a footnote {#fn-orn-recipe}, a note at
  the gap decomposition's ORN-input columns and a stale literal made a placeholder (Fable-planned, applied verbatim). E90's per-fly
  consistency check and its test now compare with the mixed recipe, whose within-panel pairs are the per-fly ones. Stats
  tables already written are annotated, not rerun: notes/orn_reference_matrix_recipe.md gives, per tier of tables, the
  matrix they hold and the size (E3 to E36, 2026-11-05 to 06: the zero-filled matrix, a model's ρ with the ORNs up to 0.032
  low; E37 to E82, 2026-11-08 to 11: the mixed recipe, up to 0.015 low).

### The 16-odor ORN reference matrix counted unimaged glomeruli as zero responses (found 2026-11-06; resolved 2026-11-13)

- **What.** `kc_remapping_harness.orn16_consensus_pairs()` reads the shared directory's `apl_pair_analysis/
  orn16_consensus_corrdist.csv`, which the original report's analysis (`apl_pair_analysis/
  apl_analysis.py`, section C) computed as 1 - Pearson r across glomeruli from
  `al_analysis/data/sent_to_vlad/2024-06-21/consensus_mean.csv`. It took the union of the megamat
  and validation2 panels' glomeruli (40 responding to any of the 16 odors), and the consensus file
  has 0, not NaN, where a panel did not image a glomerulus: DL4 and VM4 for the 12 megamat odors,
  VA4 and VL1 for paa, -aPine, euc and B-myr. Unmeasured glomeruli therefore count as zero
  responses. Against olfdb dataset 1 (Tom's megamat ORN data) the 66 megamat pairs differ by up to
  0.067 (mean 0.025); restricted to the 38 glomeruli imaged in megamat flies the same consensus
  means agree within 0.007.
- **Affects.** Everything that uses the 16-odor ORN reference: the ρ of the KC matrices with the
  ORNs (background figure and table of the summary report; data 0.65 / 0.75), `compare_on_off`'s
  ORN statistics (spearman_orn_on / _off, gap_closed, the linear-ORN residual statistics) and
  `compare_model_to_data`'s deviation-from-ORN statistics ("vs control (dev)" columns) in every
  experiment's stats table. Not affected: the model's ORN input (`apl16_orn_deltas()`, the 36
  glomeruli both panels imaged, no zero-filling), the joint-fit losses, and the 66-pair
  structure-beyond-ORN statistics (Remy's per-fly matrix of Tom's megamat data, `orn_remy`).
- **Done.** `orn16_distances_from_olfdb.py` rebuilds the matrix from olfdb (datasets 1 and 4) over
  the 36 shared glomeruli: within-panel pairs as the mean over flies of per-fly 1 - r
  (`al_util.mean_of_fly_corrs`, which reproduces `orn_remy` exactly on dataset 1), cross-panel pairs
  as 1 - r of fly-mean vectors (no fly saw both panels). Written to the shared directory's
  `data/model_outputs/inputs/orn16_corrdist_olfdb_36glom{.csv,_pairs.csv,.json}`. Effect on the
  headline numbers is small: ρ of the KCs with the ORNs 0.655 to 0.648 (control flies), 0.748 to
  0.737 (APL output blocked (TNT)); individual pair distances move by 0.05-0.07 on average, up to
  0.15.
- **Done (2026-11-06, later).** `orn16_consensus_pairs()` now reads the rebuilt matrix (the old one
  stays available as `orn16_consensus_pairs_zero_filled()`); the summary's background figures,
  data table (ORN column: mean distance 0.67 -> 0.73, range 0.05-1.13 -> 0.11-1.16, pairs > 0.8
  apart 47 -> 52, within-group 0.28 -> 0.35, fruity x small-ester 0.51 -> 0.56; ρ with the ORNs
  0.65 / 0.75 -> 0.65 / 0.74) and text are regenerated.
- **Remains.** The ORN-based columns already written in earlier experiments' stats tables
  (spearman_orn_on / _off, gap_closed, the *_dev columns) were computed with the old matrix; re-run
  their scoring from the archived outputs or annotate the tables. Scripts re-run from now on use
  the new matrix.
- **Resolved (2026-11-13, hal).** The Remains is settled by annotation, not a rerun: notes/orn_reference_matrix_recipe.md
  names the matrix each tier of written stats tables holds (the 26 folders of 2026-11-05 to 06 the zero-filled one, matched
  exactly from their saved pair distances) and the size against the present reference (a model's ρ with the ORNs 0.020 low on
  average, 0.032 at most; the variants' order ρ 0.98). The reference itself has since moved on to fly-mean vectors for all
  120 pairs (the entry above in Resolved).

### E87's archive scan read its stand-out rule on raw counts only (found 2026-11-12 23:45, viki's planning subagent for E87's summary passage; checked by viki)
- **What.** C3 of the form of APL's inhibition in the flies' own responses (E87) set every archived variant against the breadth-2 fit
  on the same wiring, but took the fit's raw-count value for the readout rows too, and flagged raw counts only. On raw counts nothing
  stands out (best 0.006 below, 0.008 asked); under the calibrated readout seven variants do: E80's six per-odor recruitment
  oracles on the real wiring (0.008 to 0.015 below) and E30's fit on P2 (0.010). The note also called E80's variants "trial-noise
  runs"; they are the per-odor recruitment oracle (B3).
- **Affects.** verdict_C.json, archive_scan.csv, E87's note and page (published from hal), its Status and Completed lines, the
  Placed line's rationale, and viki's chat posts of 21:28, 23:22.
- **Done.** `rescore_archive` (47040d0) rereads the rule under each readout with the matched baseline; archive_scan.csv and
  verdict_C.json rewritten. D2, the design's conditional step for a handle that stands out (E80's B3 on the breadth-2 fits of S),
  ran 23:48 to 00:26 (095702b), and part B's two-by-two on its runs (78f83d5). The note was corrected and extended (2026-11-13
  00:28 and 00:38; the mislabel fixed), its page rebuilt and saved to reports/; E87's Status line carries a dated correction and
  D2's results; the placement rationale was revised twice by the planning subagent (00:30, 00:40; #10 stands); the summary passage
  was written with the corrected scan, D2 and its two-by-two (3c343b6) and the summary rebuilt (00:44); chat corrected (23:50,
  00:39).
- **Resolved (2026-11-13 10:43).** The page was rebuilt from the corrected note (00:38) and republished from atlas to the same URL
  (https://claude.ai/artifact/Gga6ZBaTxTbHKYCvDzc7xw, version 3); reports/E87_inhibition_form.html and its README row
  updated. Every affected output is now regenerated or annotated.

### E82's part C dropped part D's two fits from its readings when their fits/ folder was missing (found 2026-11-11 11:50, viki's planning subagent)
- **What.** `E82_flies_protocol.saved_runs()` read part D's fits (D1, D2) only from a `fits/` subfolder of the outputs folder or the
  archive. E10_joint_fit writes them at the top level, and the B6/D chain had copied them into `fits/`; that folder was gone when
  viki's B7 chain re-ran part C (11:31-11:39), so protocol_readings.csv, late_spikes.csv, late_leave_out.csv, predicted_traces.csv,
  predicted_ratios.csv and protocol_pairs.csv were rewritten without D1 and D2, with no error.
- **Affects.** The summary template (62 placeholders on D1 / D2 unresolved, so no host could build the summary from 11:39); E84's part D
  identity check (11:44-11:55, which reproduced the 70 runs present then). Nothing published used the incomplete tables.
- **Done.** `fits/` recreated and part C and the tables re-run (11:52-); `saved_runs()` now also looks at the top level of the outputs
  and archive folders, takes part D's fits from fits.csv's tags and raises an error for a listed fit without saved spike times
  (test_e82_protocol.py::test_saved_runs_finds_part_d_at_top_level).
- **Resolved (2026-11-11 12:22).** The re-run tables (12:10) hold D1 and D2, with the other 770 rows of protocol_readings.csv identical;
  the summary builds again (16f552e); E84's part D re-ran its identity check on all 72 runs, D1 and D2 included, exactly; the code
  fix is f448971. The duplicate fits/ copy was removed.

### The noise correction of the KC distances assumes noise independent between odors, which the recordings' repeats contradict (found 2026-11-11, atlas's planning subagent, probe)
- **What.** `noise_floor_trial_distances.py` corrects each recording's odor-odor distances on the assumption that trial-to-trial noise adds
  nothing to the dot product between different odors. In the recordings two different odors of the same repeat of the panel are more alike
  than two odors of different repeats, in all 19 recordings (single-trial cosine distance gap 0.006 to 0.053 in control flies, 0.041 to 0.113
  with APL output blocked (TNT); a planning subagent's read-only probe, single pass, no intervals), so part of the noise is shared between the
  odors of a repeat and the correction is biased low: by the probe, mean distances 0.79 / 0.58 (control flies / APL output blocked (TNT))
  where an estimate from products of different repeats gives about 0.81 / 0.62, the mean APL effect +0.212 where it gives +0.186, and the six
  pairs with near-identical ORN input 0.30 / 0.12 where it gives about 0.36 / 0.22.
- **Touches.** results/noise_floor/; the registry's noise-corrected values (the mean distances, the block's +0.072, the effect's +0.212) and
  the summary rows that quote them; the "corrected for trial-to-trial noise" rows of E43, E48 and E68 and of E76's unit table; the "trial
  noise removed" column and the "at zero" sentence of E78's entry and report item 78.
- **Done.** E81 (atlas) estimated the noise-free values with intervals (registry `noise_free_*`; part A4); the summary quotes them beside or in place of
  the earlier values (template, 2026-11-11 10:57); E76's note carries a dated annotation (10:57).
- **Done (hal, 2026-11-11).** E78's note gives both estimates (its six-pair table and text); E78's Completed entry and
  report item 78 carry dated annotations.
- **Done (E81 parts A and B, atlas, 2026-11-11).** The shared part is confirmed with intervals (E81_repeat_structure.py,
  results/E81_repeat_structure/): the same-repeat gap is 0.025 (90 % interval over resampled recordings 0.019 to 0.033) in control
  flies and 0.070 (0.055 to 0.085) with APL output blocked (TNT), positive in all 19 recordings. The noise-free estimate from cosines
  of different repeats (`kc_remapping_harness.noise_free_pair_distances`; registry `noise_free_*`) gives mean distances 0.811
  (0.782 to 0.835) / 0.625 (0.569 to 0.677) where the correction in use gives 0.789 / 0.577, a mean APL effect of +0.186 (0.127 to
  0.244) for +0.212, the six pairs 0.365 / 0.222 for 0.298 / 0.122 and the block 0.067 for 0.072. With APL output blocked (TNT) the
  estimate from the first against the third repeat is 0.030 (0.019 to 0.040) below that from adjacent repeats (control flies
  +0.001), so the drift does not cancel completely there. In the models' pipeline trials, whose variability is all shared by the
  odors of a trial, the correction in use takes the six pairs to about 0 or below it at the matched levels (C2: 0.012 / 0.005; the
  other archived models -0.65 to +0.10), where the noise-free estimate keeps them near their trial means (C2: 0.213 / 0.145; the
  others 0.07 to 0.28; saved_trials_structure.csv).
- **Resolved 2026-11-11 11:05 (atlas).** Every output under Touches is annotated: the summary (template, 10:57), E76 (10:57), E65
  (viki, 11:00), E68 and E78 (hal), E43 and E48 (atlas, 11:04), and results/noise_floor/README.md (11:05). The registry keeps
  both the earlier values and `noise_free_*`.

### E78's gate.csv gave C2's readout loss as the start's for the points on P1 and the firing-ceiling fit (found 2026-11-11 02:45, hal's session)
- **What.** In results/E78_claw_knee/gate.csv (the high per-claw knee without a dead zone, E78), the column `cal_loss_start` held C2's
  readout loss (0.0561) for the points repeated on P1 and on E69's fit 1, while condition (ii)'s limit (`loss_limit`) used each start's own
  loss (0.0638 + 0.004 on P1, 0.0567 + 0.006 on fit 1); `ester_error_start` and `six_effect_start` likewise held C2's values, which
  conditions (i), (iii) and (iv) use for every start, as planned at 21:39.
- **Touches.** gate.csv and gate.json only. comparison_table.md printed `loss_limit`, so the limits shown and every pass / fail were right;
  nothing passed (i) on any start.
- **Done.** `gate_point` takes the start's own identity row: `*_start` now hold the point's own start, `*_ref` C2's reference, and
  `ester_reduction_vs_start` / `six_raise_vs_start` read (i) like for like against the start (not gated); the comparison table prints that
  column. The gate (both runs) and the tables were regenerated 2026-11-11 02:50 (al_analysis, with this entry).

### E76's note gave three fit-start parameters from the wrong rows (found 2026-11-10 23:40, atlas's planning subagent)
- **What.** In E76_data_side_target.md (the data side of the main target), the fits table's row "somatic threshold / APL→KC /
  APL→bouton / KC–KC" gave E69's fit 2 (the start of fits 0 and 1) APL→bouton 0.27 and KC–KC 20.8, which are fit 0's values; E69's
  fits.csv and the first evaluation of fit 0's history give 0.245 and 21.2. It gave E69's fit 3 (the start of fit 2) KC–KC 10.9, the
  value of that fit's own start, not its optimum (12.2); the Realism section repeated 20.8 / 10.9 as the starts.
- **Touches.** The note and its page only; the summary's passage reads its parameters from E76's fits.csv; chat and E76's Status
  compared fit 1 with fit 0 (whose values were right).
- **Done.** The note is corrected (dated line in its header), its page rebuilt and republished, reports/E76_data_side_target.html
  saved again (2026-11-10 23:50).

### The summary's low-concentration table read the wrong noisy fraction (found 2026-11-10, viki's planning subagent)
- **What.** In "The per-claw threshold at low concentration" the summary template fills the columns "APL on, through the matched noise"
  from E49's `fractions.csv` column `frac_trial` (each trial's response fraction, averaged). E49's note and that subsection's prose describe
  the recordings' rule, a mean over the three trials of at least one spike, which is `frac_count1`; with `frac_trial` the noisy columns
  barely differ from the noiseless ones (e.g. 2h @ -7, reference model: 0.0137 against 0.0139).
- **Touches.** That table of the summary (six rows, two models); nothing else reads `frac_trial` (the APL-effect fit on re-drawn wirings
  uses `frac_count1`).
- **Done.** E49's own comparison table (E49_low_conc_kc.py) prints `frac_count1` in that column, and the subsection's prose ("roughly
  doubles") describes it, so the template's twelve placeholders now read `frac_count1` (al_analysis, with this entry); the summary
  rebuilt and saved 2026-11-10.

### The progress plot counted re-drawn wirings as models (found 2026-11-10, viki)
- **What.** `summary_progress_plot.py` meant to leave out random, shuffled and re-drawn wirings (its comment and CLAUDE.md), but its pattern
  caught only `_seed<N>`; the joint fit's re-drawn wirings are tagged `wiring-<method>-seed<N>_...` (and `thr40_wiring-...`), so the
  re-drawn, shuffled, lesioned and transplanted wirings of E30, E33, E42, E46, E47, E50, E54, E59 and E72 were counted, and some were the
  running best (E30's draws on several statistics; E72's P3 would have been the best ρ on the per-pair APL effect).
- **Touches.** The progress plot and its table of best models per statistic on the summary page, since 2026-11-06.
- **Done.** The pattern also matches `wiring-` and E72's `popfit_<P|M><n>` (al_analysis, with the E72 summary passage); the summary
  rebuilt and saved 2026-11-10 (E30's draw points gone, e.g. the best ρ on odor-odor distances with APL off 0.771 -> 0.769).

### The claw-count thresholds of the KC heterogeneity experiment (E5) were not applied (found 2026-11-10, atlas's planning subagent)
- **What.** E5_kc_heterogeneity.py's `thr_nclaws_0.5` / `thr_nclaws_1` variants pass a per-KC vector as `fixed_thr` to the simulator of
  `make_fixed_param_kc_simulator`, whose `simulate` computes `thr = params['fixed_thr'] + spont_in * 2.0` with `spont_in` a column
  (checked in al_analysis/mb_model.py by atlas, 2026-11-10 04:55): the vector broadcasts to a KC × KC matrix, and by the archived counts every
  KC got the first KC's value. Evidence (the planning subagent's read-only probe of the archive): against the base, 88 and 181 of the 27,712
  spike counts differ with APL on (190 and 377 with APL off), none by more than one spike, although the nominal thresholds have a coefficient
  of variation of 0.22 and 0.41; the first KC's value times the bisected scale is 169.9 and 169.5 against the base's common 170.3, which is the
  whole change; per-type response rates are identical to the base's. hal's probe (notes/E5_hal_probe_claw_dynamics.md, "thr ∝ claws^k") used
  the same simulator and reports statistics identical to the base to three decimals. `kc_thr_factor` (reshaped to `spont_in`'s shape) is the
  working route.
- **Affects.** E5's result 1 and interpretation as far as they concern per-KC thresholds by claw count (the per-type thresholds, set inside
  `fit_mb_model`, are not affected); hal's probe note; the two archived variants in results/E5_kc_heterogeneity/ and
  data/model_outputs/E5_kc_heterogeneity/ (they are the base with a common threshold 0.2 to 0.5 % lower); the summary's "What did not matter"
  bullet on KC heterogeneity. Nothing that uses `kc_thr_factor` (the trial-noise jitter, E43 onwards).
- **Done.** Confirmed by E71's code subagent (2026-11-10 05:59): in the claw base's `thr_nclaws_1`, `simulate` set `rv.kc.thr` to a
  1732 × 1732 matrix whose column 0 (what olfsysm reads) is `thr[0] + 2·spont_in`, so every KC had the first KC's `fixed_thr` (253.16, a
  5-claw KC, against the intended mean 288.44, SD 117.6); re-running the call reproduces the archived counts exactly (0 of 27,712 differ, APL
  on and off) and equals a scalar run at `thr[0]`; the intended thresholds through `kc_thr_factor` change 3,673 of the 27,712 APL-on counts by
  up to 52 spikes (APL-on rate 0.0531 against 0.0507). Archived variants against E5's base (counts differing, each by at most one spike, APL
  on / off): claw thr_nclaws_0.5 53 / 131, thr_nclaws_1 99 / 254; claw-dynamics thr_nclaws_0.5 88 / 190, thr_nclaws_1 181 / 377. The guard
  (`simulate` refuses a non-scalar `fixed_thr`) and its test: al_analysis 1d7c5e5 (E5_kc_heterogeneity.py, lines 144 and 202, would now
  raise; no other script passes a vector `fixed_thr`). Annotated 2026-11-10 06:04 by atlas: E5's note (a correction at the top and in result
  1), its page (v2, https://claude.ai/artifact/1cZNDeiWRca44KMRJGURaM, and reports/ copy), hal's probe note, the archive README of
  data/model_outputs/E5_kc_heterogeneity/; the summary's KC-heterogeneity bullet corrected (template 5d6af1b, summary v110). The
  input-scaled KC threshold experiment (E71) runs the test.
- **Remains.** The info.json `thr_mean`, `thr_sd` and `thr_mean_by_type` of the 20 archived thr_nclaws files and the matching rows of
  results/E5_kc_heterogeneity/ (E5_summary*.csv, model_pair_distances_long.csv, blocks_* and per_odor_* thr_nclaws files) describe the
  intended vector; they are marked only through the archive README. Move to Resolved once E71 reports what such thresholds do.
- **Resolved 2026-11-10 12:35 (atlas).** The input-scaled KC threshold experiment (E71; note E71_input_scaled_threshold.md, page
  https://claude.ai/artifact/Y2Ki5cgRNKS4cA1U9Jb3ft) ran the test properly: thresholds scaled to claw input change the representation
  a lot (the release by claw count reverses) but cost the APL effect in every family. The 20 archived thr_nclaws files and E5's results
  rows still describe the intended vector; they are marked through the archive README, E5's note and page.

### The bounded-input oracle's (E64) second pass searched doubly scaled inputs (found 2026-11-09, hal, from a Fable planning subagent)

- **What.** `E64_input_oracle.py`'s `search()` built each generation's candidates as `candidate_orn(orn_now, ...)`. On an odor's second
  search `orn_now` already held the lab's response times the first pass's factors, and the candidates were factor vectors around
  those same factors, so every pass-2 candidate was the lab's response times f1 times a vector near f1 (effective factors 0.25 to 4,
  outside the bounds), while the input recorded at the end of the pass was the lab's response times the winning vector, which was
  never evaluated. Seen in search_history.csv (pass-2 offspring scores far below the parent's and falling as sigma shrinks) and in
  the whole-panel re-simulation (pass 1 and the controls reproduce the search's incumbent to six decimals, pass 2 does not; 2-but's
  response fractions 0.079 / 0.154, outside the ±15 % band). Pass 1 and the controls are unaffected (an odor's first search starts
  from the lab's column).
- **Affects.** E64's pass-2 rows (I_searched_pass2 in stats_variants.csv, apl_effect.csv, model_pair_distances_long.csv and
  per_odor_response_fractions.csv; per_odor_gains.csv pass 2; factors_weak_pass2.csv, orn_input_searched_pass2.csv; the archive's
  I_searched_pass2 outputs and params row; results/apl_effect/by_variant.csv's E64 rows), and E64's note and page as first published
  (they reported pass 2 as the result: 0.70 / 0.78).
- **Done.** The call is `candidate_orn(orn, ...)` now (this commit); E64's result is pass 1 (the note, page, Completed entry and summary
  use it); the pass-2 rows are removed from results/E64_input_oracle/ (stats_variants, apl_effect, model_pair_distances_long, per_odor_gains,
  per_odor_response_fractions; the tables as first written and the pass-2 factor and input files kept in its invalid_pass2/
  folder with a README), the archive's pass-2 outputs renamed *.parquet.invalid and its params row removed (backup in
  params_backup/), the tables and figure regenerated (E64_input_oracle.py --summary), the note and page corrected (version 3), the
  Completed entry annotated, the summary built from pass 1 (version 100), results/apl_effect/by_variant.csv rebuilt without it;
  summary_progress_plot.py now leaves E62 and E64 out as oracles. A fixed second pass was not rerun (it would refine paa, B-myr and
  2-but given the others' searched input; about 25 min at 16 threads).

### A fit seeded with `--init-from` does not start at its seed's optimum and runs with a different bouton->APL / KC->APL input balance (found 2026-11-08, atlas)

- **What.** `init_from_fit` in E10_joint_fit.py builds the starting point from the seed row's factors
  relative to the base (threshold, APL, APL->bouton) but resets the bouton->APL input scale
  (`wPNAPL_scale`, tied, never fitted) to the base's value while the KC->APL scale gets the seed's APL
  factor. The tie keeps every tied scale at its starting ratio to the APL->KC scale for the whole fit,
  so a chained fit (i) does not start at its seed's optimum (E44's 40 Hz reference model at 6.8 %
  starts at block +0.050 and APL-on response rate 0.070 instead of its fitted +0.054 and 0.068) and
  (ii) runs with a bouton->APL vs KC->APL input balance (wPNAPL / wKCAPL) that differs from its
  seed's: 5.57 for E44's 40 Hz fit vs 4.23 for its +0.072-target re-fit in E48; 10.58 vs 7.54 at
  70 Hz; 7.24 for E45's eight at 1.25 at 70 Hz vs 2.57 for its +0.072 and +0.10 re-fits (the tuned
  base: 4.45). Found by the code subagent writing the noise-aware loss (E51).
- **Affects.** Every fit started with `--init-from`: E48's re-fits (from E44 / E45's optima), E45's
  gain fits (from the nearest 5 % optima; their `initial` in provenance has the base's wPNAPL_scale),
  and the re-drawn-wiring fits of E46 and E47 (from E44 / E45's optima; viki, 2026-11-08 18:39: each
  draw's fit was compared with the real wiring's fit after both converged in their own runs, so their
  conclusions stand, but the notes need the annotation).
  The block target through the noise (E48) compared each re-fit with a counterpart that was meant to
  differ only in the target; they also differ in this unfitted balance, so the "raising the target
  cannot raise the block" reading rests on a confounded comparison. Comparisons across fits of the
  family that were seeded differently (E45's gain 1.25 against E44's gain 1.5, which started from
  E19's grid rows) differ in it too. No statistic of any single fit is wrong: each fit is what its
  recorded `initial` and tie say it is (provenance records `initial`, not the seed tag).
  Also every re-fit on a re-drawn or shuffled wiring chained from E44 / E45's optima (E46's draw-2 fits, E47's part B,
  E50's draws): their class comparisons are like-for-like (all chained the same way), but their comparison with the
  real-wiring fit carries the balance difference besides the wiring (noted in E47's note; E46's and E50's notes to follow).
- **Done.** `--init-from-exact` (al_analysis 8b3820d) starts at the seed's absolute parameters
  (checked against the row at the first evaluation); the noise-robust block's fits (E51) use it. The
  default `--init-from` is unchanged.
- **Done.** E48's note and page and the summary template's block-target paragraph carry the caveat
  (atlas, 2026-11-08 18:39; template 23977e5).
- **Done.** E10_joint_fit.py's provenance now always records the seed fit (`init_from`,
  `init_from_experiment`) and the start mode (`init_from_exact`).
- **Done.** E46's note carries the caveat (viki, 2026-11-08 18:41; its caveats list; page republished from one of Tom's hosts).
- **Done.** E47's note carries the caveat (hal, 2026-11-08; its caveats list, on the part B refits; page version 4).
- **Done.** E50's note carries the caveat (hal, 2026-11-09 02:16; its caveats list, second bullet; page and reports copy built from it).
- **Done.** E45's note carries the caveat (atlas, 2026-11-09 05:10; its caveats list; page version 4, reports copy updated).
- **Resolved.** E48's three re-fits repeated with `--init-from-exact` (tags `..._cap3_exact` in E48's fits.csv; the fits
  2026-11-08 18:49-23:02, their pipeline runs 2026-11-09 00:51-07:46, atlas) give the same answer as the warm-start re-fits
  (deterministic block +0.002 to +0.007 against their seeds, through the noise -0.002 to +0.002); E48's note carries the
  addendum and the summary's block-target passage the exact-start rows (atlas, 2026-11-09 07:50), and every affected note is
  annotated (E45, E46, E47, E48, E50).

### Trial-noise pipeline runs described as calibrated on 6 trials were calibrated on 3 (found 2026-11-09, hal)

- **What.** `E43_model_trial_noise.py --cal-trials` is part A's option (the PN-rate-noise calibration);
  parts B / C calibrate on their threshold-tuning trials, `--tune-trials` (default 3), and ignored
  `--cal-trials`. Every part-B run that passed `--cal-trials 6` (the noise-robust block's part C: hal's
  run on E44's 40 Hz model, 18:43-00:57; atlas's run on viki's eight at 1.25 noise-aware fit, 23:05-00:50)
  calibrated on 3 trials, i.e. with E48's settings exactly. hal noticed because its run's rows equal E48's
  rows for the same model to six digits; the runs' provenance records `tune_trials` 3 throughout.
- **Affects.** Only descriptions: the E51 entry's design (C) and Status lines, atlas's chat posts of
  2026-11-09 00:52 and 01:03 ("6 calibration trials"), the comments in the run scripts, and the E48 note's
  next-steps line recommending `--cal-trials 6`. No number is wrong, and the runs compare directly with
  E48's partB rows (which therefore serve as the deterministic counterparts in E51's comparison).
- **Done.** The pipeline refuses `--cal-trials` in parts B / C unless it equals `--tune-trials`, and its help
  says which option is which; E51_noise_robust_block.py's docstring and E51's run scripts say 3 tuning
  trials; the E51 entry's text and a chat correction (atlas, 2026-11-09 ~02:40).
- **Resolved.** E48's note names `--tune-trials 6` in its next steps and says in its addendum which option the
  pipeline runs' calibration follows (atlas, 2026-11-09 07:50; page republished, reports copy updated).

### The KC->APL drive per spike is proportional to the time step in spike-driven APL models (found 2026-11-07, viki)

- **What.** In olfsysm's KC layer a KC spike adds `wKCAPL * 1e4` to dIs/dt for one step, so the
  increment of the KC->APL current per spike is `wKCAPL * 1e4 * dt / tau_apl2kc`: it halves when
  the step halves (the KC-KC term adds `1/kc_kc_tau` per spike and is dt-invariant; the
  claw-driven and bouton-driven APL inputs are rates and dt-invariant). A step-halving test at
  fixed parameters (numerics_dt_check.py; results/numerics_dt_check/; reports/
  diffeq_stability_and_numerics.html) shows the spike-driven 70 Hz base's APL peak falling from
  55.5 to 36.9 to 25.2 and its APL-on response rate rising from 5.2 % to 6.0 % to 6.7 % at
  0.5 / 0.25 / 0.125 ms, with 14-22 % of its responses flipping, while the claw-driven base
  converges (3-4 % of responses flip, every statistic within 0.01).
- **Affects.** Every spike-driven APL model (E35's spike variants, E36, E37, E40's fits seeded from
  E36's optima): their tuned wKCAPL scales are dt = 0.5 ms numbers, the "x baseline" factors
  that compare them with claw-driven scales are not like for like, and the spike-driven /
  bouton-driven balance of APL's input is dt-specific. Not affected: the odor-odor geometry
  (rho with the 0.5 ms matrices 0.998 across steps; the agreement with both KC matrices within
  0.002), the claw-driven models, and the APL-off condition.
- **Resolved.** olfsysm ae6869c (2026-11-08, hal) scales each spike's drive by
  `p.kc.apl_spike_ref_dt / dt` (`apl_spike_ref_dt` 0.5 ms by default, the default step; 0
  restores the old drive), for the single APL and for APL units, so a spike adds the same charge
  to the KC->APL current at any step and outputs at 0.5 ms are bit-identical: no stored result
  changes and nothing needs re-tuning (the tuned scales now mean the same at every step; the "x
  baseline" factors against claw-driven scales still compare a spike drive with a rate drive).
  Tested by test_mb_model.py::test_apl_spike_drive_dt_invariant (al_analysis 7391c6a). The time-step
  check re-run with the fix (numerics_dt_check.py --out-name numerics_dt_check_spike_fix;
  results/numerics_dt_check_spike_fix/) gives the spike-driven 70 Hz base an APL peak of 55.5 /
  54.8 / 54.3 and an APL-on response rate of 5.2 % / 5.0 % / 5.0 % at 0.5 / 0.25 / 0.125 ms, with
  2.5-3.9 % of its responses flipping, the same as the claw-driven base (3.1-4.1 %); the 0.5 ms rows
  equal the first run's exactly. The E37 note's caveat and the summary's step footnote say so
  (summary template, this commit; E37 page republished).

### Two figures label the data's isotonic R² as 0.75 (found 2026-11-06)

- **What.** `E8_kc_kc_inhibition.py` and `E19_thr_breadth_kckc.py` draw a reference line
  "isotonic R2 on vs off (data 0.75)"; the data give 0.94. Unsourced like the 1.9 above.
- **Affects.** The E8 and E19 figures (results/ and their artifacts).
- **Resolved.** The literal was corrected in 4fe1fde and both figures redrawn on 2026-11-05; the
  E8 note and page still quoted the data's 0.75 in their text (calling the model's 0.88 "preserved",
  though it is below the data's 0.94) and were corrected on 2026-11-07, when both figures were
  redrawn again with every data reference read from the registry (pages republished).

### Artifact publishing unavailable on both hosts (found 2026-11-06 14:34)

- **What.** The claude-artifacts tools stopped working in hal's and atlas's sessions ("not found:
  the artifact tools on this server aren't available to this session"); they come back only after
  a Claude Code restart. Nothing was published or changed on the server.
- **Affects.** The published summary artifact (https://claude.ai/artifact/DCsKxo7Y2XT1MhiL4MfJoe)
  is the 14:08 version, without the footnote on how "structure beyond the ORN input" is computed
  (and anything added to the template since). The shared directory's reports/summary_2026-11-06.html
  (and current-summary.html) is kept current from build_summary.py's page, so it has the content
  the artifact would have (Tom: that suffices meanwhile).
- **Was to do.** At the start of the next session (once, without probing the tools repeatedly):
  tell Tom, and if the tools work, run build_summary.py, publish
  outputs/_artifacts/summary/index.html to the summary slug with the new title "Model experiments to
  improve fit to KC remapping, with APL on/off" (the artifact title is set at publish) and run
  save_report_copy.py. Until
  then, keep updating the reports/ copy with save_report_copy.py after each build.
- **Resolved** 2026-11-07 17:31 (hal): the tools work again in a new session; build_summary.py was
  re-run (356 values, lint clean), the page published to the same artifact (version 50, title
  "Model experiments to improve fit to KC remapping, with APL on/off") and copied to
  reports/summary_2026-11-06.html with save_report_copy.py. No other page lagged (every reports/
  row has its artifact).

### The archive's params.csv did not record what drives APL, the divisive flags or the fit bounds (found 2026-11-06, atlas)

- **What.** `archive_model_outputs.py` kept only the columns in its PARAM_COLS list, which lacked
  `apl_drive`, `pn_claw_to_apl`, `apl_inh_divisive`, `bouton_inh_divisive`, `base_params`,
  `init_params` and the bound settings (`aplpn_max`, `aplpn_fixed`, `aplkc_min`), and it copied
  only `provenance.json`, not the joint-fit scripts' per-fit `provenance_<tag>.json`.
- **Affected.** The shared archive (`data/model_outputs/`): E35's params.csv could not tell the
  spike-driven or divisive variants from the others (the final parameters alone do not say what
  drives APL or how it inhibits), E36 stage 2 likewise; E30 / E31 / E33 / E34 lacked their bounds;
  the joint-fit folders (E10, E25, the E28 joint-fit arm, E30, E31, E33, E34, E36 stage 2) lacked
  their per-fit provenance. No statistic or figure was affected.
- **Resolved** in 6ba1063: the columns are archived, the per-fit provenance files copied (also by
  `--params-only`), and the nine folders re-run with `--params-only` (old columns unchanged).

### `--aplpn-fixed` did not fix the APL->bouton scale in the first run of the bound control (found 2026-11-06, atlas)

- **What.** `optimize_mb_model_params(tie_apl_weights=True)` ties every APL scale, including the
  non-optimized bouton scales, to the APL->KC factor, so E31's "APL->bouton fixed at 1x" fit moved
  the bouton scale with the APL->KC scale (it ended at 2.4x).
- **Affected.** E31's first fixed-scale run only.
- **Resolved** in a7b611f (`tie_apl_weights` accepts the subset of scales to tie; `--aplpn-fixed`
  ties only the KC->APL scale); the fixed variant was re-run, and the mis-run is kept as the
  "tied to APL->KC" variant, annotated in E31_aplpn_bound.md and in its stats row.
