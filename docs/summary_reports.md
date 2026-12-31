# Summary reports

Read before writing or planning any text of a summary page (the Summary, the APL16 Summary, the Short page, the final
report). The canonical experiment names are at the end; add each new experiment's name there when it moves into the
priority list (test/test_claude_md_budget.py checks that every experiment in the report's list has one). Three of the
rules below (no walls of text, odor names, genotype labels) hold for every page, note and reply, and are in CLAUDE.md,
"Summary reports".

Moved word for word from CLAUDE.md on 2026-12-07 (CLAUDE.md at e36e666). In the text, "this file", "above" and
"below" refer to CLAUDE.md as it stood then. The sections it names are now in CLAUDE.md or in the docs/ file that
CLAUDE.md's table under "About this file and docs/" gives. Where CLAUDE.md summarizes a rule that is here in full, this
text holds.

## Writing results (notes, chat, reports, replies to me)

### Summary reports (the all-experiments summary and the final report)

- **No experiment IDs in the text**, not even in parentheses: refer to experiments by the
  canonical short names below (same wording every time). The one place IDs appear is a
  collapsed "Experiment key" right under the title (a `??? Experiment key ...` / `???`
  block in the markdown, which md_to_artifact.py renders as a details element, collapsed by
  default): one bullet per experiment, `E<n>: <canonical name> (completed / running / not
  started)`, so a reader can match the page to the per-experiment notes. The Summary's key lists the
  experiments the page names; the APL16 Summary's lists all of them as it stood. Per-experiment
  notes and chat keep "plain-English name (E<n>)".
- **"Verdict", not "class"** (Yang, 2026-12-31: "when referring to 'class' like this, use the word 'verdict' instead (unless that substitution would be wrong sometimes). make sure no summary report uses class (this meaning of it), or update if needed"). A variant's result under the gate (holds,
  megamat only, pays, a near-tie, worse, not worse) is its verdict: "the verdict of record", "the verdicts since the
  stage fit", "given no verdict". "Class" keeps its other meanings: KC classes or types, classes of connection, a
  neuron's class field. Placeholder keys, file and column names, anchors and code keep their names (part_m_classes.csv
  and the like). This holds for every page, note and reply (CLAUDE.md, "Writing results").
- **Two summaries, and which one is kept current** (Tom, 2026-11-25: "have a fable xhigh write a new summary for results along this line of goals. rename the current summary APL16 Summary, and have the new one just be 'Summary'"; the text of these rules planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-11-25 10:25). The Summary (`reports/summary_template.md`,
  built by `reports/build_summary.py`, saved as `summary_all_experiments`, the monitor's "Summary" view) is organized
  along the stage target ("The main goal for new experiments"). The APL16 Summary (`reports/apl16_summary_template.md`,
  built by `reports/build_apl16_summary.py`, saved as `apl16_summary` with `reports/current-apl16-summary.html`, the
  monitor's "APL16 Summary" view) is the summary as it was organized around the APL effect until then. **The APL16
  Summary's experiments end where the Summary was rewritten for the stage target** (2026-11-25). Its final version
  (Yang, 2026-12-30) corrects its framing and says what became of its pending work. It is rebuilt only on request, from its own template, and nothing is folded into it. Every experiment completed from then on is folded into
  the Summary (its key, its section, the tables it bears on, the pending list), also where it bears on the APL effect:
  its APL-effect statistics go in as a held-out test. The rules below hold for both pages unless they name one.
- **Background first.** Before any model number, the Summary shows what is recorded: the stage-recordings figure
  (`results/summary_stages/stage_recordings.png`: the flies' three views at each megamat stage), a table of the
  megamat panel's five stages (what is imaged, the unit, flies, odors read, response criterion), a table of the panels
  and their roles, and how the flies' views change from stage to stage. Then how a model is compared with the flies:
  one-fly units, the floor and one fly against the others per stage and view, like for like, the numbers that are
  compared, why strength by odor alone chooses and gates (the split-half table) and the gating rules. Only then the
  stage table and the models. (The APL16 Summary's background is the APL16 data: the ORN input matrix, the control KC
  matrix and the APL-blocked KC matrix for the 16 odors; what the ORN->KC remapping looks like in control flies; and
  what blocking APL output changes.)
- **Table of contents.** Every summary report starts with a two-level table of contents (its
  `##` and `###` headings, linked): a `[TOC]` line right after the title, which
  `md_to_artifact.py` expands.
  The Footnotes section appears in it without its sub-entries (Tom, 2026-11-06): every footnote is
  linked from the first place in the text that relies on it, and the converter's lint fails on a
  footnote nothing links to.
- **Figures open full screen.** Every static (non-interactive) figure in a summary report opens
  full screen when clicked (or focused and Enter): scaled to fill the screen, closed by a click,
  Esc or the x in the top right. `md_to_artifact.py` does this for every figure written as
  `![caption](path)` (on every page it builds), so static figures are always embedded that way,
  never as hand-written `<img>` or through `%%% html`; interactive plots inserted with `%%% html`
  (the progress plot) keep their own controls and are not affected.
- **The summary is generated from a template; numbers come from their sources** (since
  2026-11-06). Edit `reports/summary_template.md` in this repository (git), never the generated
  `add_to_reports/summary_all_experiments.md` (overwritten on every build; the name carries no date,
  the page's own header carries the edit time; the last
  hand-typed version is in the shared directory's notes/summary_backups/). A number that has a
  source is a placeholder `{{key ~ spec}}` (spec a Python format spec, e.g. `.2f`, `+.3f`; `|`
  is not allowed inside, it separates table cells): `data:<name>` (or `.lo` / `.hi` of its 90 %
  interval) for KC / ORN data values, computed in `kcq/data_targets.py` (add new data values there,
  with a definition, never as literals); `<EXP>[/<table.csv>]:<tag or col=value;...>:<column>`
  for one cell of an experiment's results table (comma-separated column alternatives allowed);
  `json:<file>:<path>` for a value in a JSON file of the shared directory (a lock, a verdict; `len(<path>)` for a
  count); `const:<file>:<NAME>[.<index>]` for a constant of this repository's code (a band edge, a threshold, a count
  of draws), read from the file; `min:` / `max:` before a table key for the extreme over the rows it selects (never a
  row picked by hand because it is the lowest; `col!=value` excludes rows, `*` selects all);
  `lit:<text> # <source>` only for values with no computed source, with the source stated (Tom, 2026-11-25: hand-typed
  values are fed through these keys wherever a file holds them).
  Never round a printed value by hand (the hand-typed summary had ±0.01 errors from rounding
  3-decimal printouts again). "KC data" rows and the best-models table must be all placeholders
  (the build lints them); new tables should be too. Build with `./venv/bin/python
  reports/build_summary.py` (`--data-targets` first rebuilds the registry, needed when a data input
  changes): it regenerates the progress plot, fills the template (failing on unknown keys),
  writes the plain markdown to add_to_reports/ with a sidecar
  (`summary_all_experiments.values.json`: every value's file, row, column, sha256 and
  commit) and builds `outputs/_artifacts/summary/index.html` with a source tooltip on every
  filled value. `./venv/bin/python reports/fill_report.py --check <sidecar>` lists values whose sources
  changed since the build.
- **Pages are generated, not hand-converted.** Write the summary as markdown, convert it with
  `md_to_artifact.py` (handles `###`, list items and paragraphs wrapped over several lines,
  tables, figures embedded from `![caption](path)`), and do not publish while its lint
  reports anything (leftover `###`, `**`, backticks, link syntax, line breaks inside list
  items). Read the produced HTML's structure (headings, list items, tables) once before
  publishing; the artifact renders exactly that file.
- Numbers in tables with the data value and the model baseline alongside (see above); prose
  says what moved and whether it reached the data.

- **Third person throughout.** Summary reports (and the final report) are read by people other than
  Tom: never address the reader or Tom in the second person ("your megamat data"); name data
  by what they are ("the megamat ORN recordings, 9 flies"). Replies to Tom in the terminal and
  chat may still say "you".
- **No provenance chatter.** Summary reports never mention which host or which model / agent
  ran, wrote or requested anything, do not open with a status list of what is completed,
  running or started, and have no byline or "Artifact: ..." line. The page starts with the
  title, "Summary" (the earlier page's is "APL16 Summary"; no timestamp in either), then one de-emphasized line,
  "last model experiment: {{meta:last_experiment}}, edited: {{meta:generated}}" (both filled at build time as
  YYYY-MM-DD HH:MM, no comma inside a timestamp; the converter renders the first paragraph under the title muted; the
  APL16 Summary's first value is a `lit:`, its last experiment, and the same paragraph says that
  it is the final version, what it covers and where later results are), then the first content section.
- **The stage-target progress plot waits for the first fit to a stage.** The Summary carries no progress plot until
  the best family fitted to all megamat stages at once is scored. From then on the section right after "Where the best
  models stand on the stage target" holds `%%% html results/summary_progress/stage_progress_plot.html`, generated by
  `reports/summary_stage_progress_plot.py` (never drawn by hand) before every rebuild.
  - **Layout.** Against experiment completion time: one point per experiment and series, a staircase per series, each
    series the running best of its own statistic. One-fly units, lower is better.
  - **Series.** The megamat stage error on strength by odor and each megamat stage's strength error, with lines at 1
    ("one fly") and at the flies' floor in the legend and not hideable; the KC somata's strength error on validation2,
    on the control mixtures as uploaded and on the APL16 panel with APL on and off; and, as descriptions, the
    APL-effect loss and its pattern part under the calibrated readout.
  - **One reading per series** (ruled 2026-11-25 on disco's question of 11:20; planned by a Fable subagent,
    claude-fable-5-2, spawned from hal 2026-11-25 11:35). A series' level is the unrefitted best family's value: the
    mean over its eight wirings against all the flies, as the stage table gives it. Every other variant is drawn at that
    value plus its change from the family: the mean over its wirings of the variant minus the family on the same wiring
    and the same flies. For a variant run on all eight wirings and fitted to no flies, that is its own value. A variant
    on another brain's wiring (a male calyx) is drawn from that calyx's own family instead: the family's value there
    against all the flies, the mean over the calyx's wirings, plus the variant's change from it (ruled 2026-11-26 on
    hal's questions of 19:46; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-26 19:30).
  - **A fitted variant's change is read where it was not fitted:** on the four wirings it was not fitted on and, at a
    fitted stage, against the held-out half of the flies, with the family read there too. It is the change that rule 3
    gates on. The readings themselves are not plotted: against half of the flies every model reads higher (the family
    1.049 in place of 0.919 on the four held-out wirings, E136's score), off the scale of the lines and of the stage
    table. A setting at fixed scales that carries a factor fitted to megamat flies (the stage fit's bouton scale or its
    scale of the inhibition among KCs) is a fitted variant, whatever else is set beside it. A setting that carries none
    (a rung of the antennal lobe's normalization with the family's calyx) is fitted to no flies: it is read on all eight
    wirings against all the flies, with the verdict that its experiment read.
  - **Popups.** A fitted point's popup gives the two readings behind it (the variant's and the family's on the
    held-out wirings and flies), the change with its standard error over wirings and its bar, the verdict, and the
    control fit's fall. A note under the plot says in one sentence how fitted points are drawn.
  - **No point:** a variant outside the realism bands; a variant read on fewer than four wirings; a variant with a
    response rate that could not be held at its target on any wiring (it is not at the operating point); a control fit
    or any fit to permuted flies (yardsticks, not models).
  - **Hollow points** are shown, and no staircase steps on them. A staircase steps only on the family's own readings and
    on a variant that its experiment's score judges as holding: by rule 3 a fall that is megamat only, or bought at
    another stage's or another view's cost, is not an improvement. So a point is hollow if its variant has any other
    verdict (megamat only, one stage at another's cost, strength at another view's cost, does not improve) or none (no
    better than its control fit, at a bound, a verdict that differs between readings, an experiment scored without these
    verdicts). It is hollow too if its value holds a stage the variant was fitted to or set from, on flies not held out
    of that fit: the PN dendrites of the antennal-lobe fits and of the imposed recordings, and a megamat stage error
    that includes them. And it is hollow on another brain's wiring: a step is a change of the model, not of the brain.
    An experiment's point is its lowest filled variant, or its lowest hollow one if none is filled. (Ruled 2026-11-26 on
    hal's questions of 19:46, with the drawing rules above; planned by a Fable subagent, claude-fable-5-2, spawned from
    viki 2026-11-26 19:30.)
  - **A form drawn more than once** is one variant, and its verdict is the one that all its draws share, as its
    experiment reads it. A form whose draws differ has no verdict, so each draw's point is hollow, with the draw's own
    verdict in its popup. The first case: the matrix by distance alone at 1.8 times the family's scale, "megamat only"
    in one draw and "holds" in the other. It is the rule above for a verdict that differs between readings. (Ruled
    2026-12-09 on atlas's question of 04:57; planned by a Fable subagent, claude-fable-5-2, spawned from atlas
    2026-12-09 04:57.)
  - **A near-tie hold stays filled, and a near-tie step is marked.** A hold whose deciding margin is under its
    standard error keeps the verdict "holds", so its point is filled and a staircase may step on it, as on the two doses
    of the inhibition among KCs. A step smaller than the family's spread over its wirings is a near-tie with the best
    before it, not a gain (rules 3 and 5 of the main goal): the popup and the table under the plot say so, with the
    step and the spread, and so does the Summary's text. The two APL-effect series have no spread, and give the step
    alone. (The same ruling.)
  - **The APL16 Summary keeps its own plot:** the section right after its "Where the best models stand" is the
    interactive plot of how far the best model so far has closed the gap to the KC data on each statistic
    (`./venv/bin/python reports/summary_progress_plot.py` writes `results/summary_progress/progress_plot.html`, which
    build_summary.py regenerates; oracle constructions and random / shuffled wirings are excluded in the script).
- **Pending work goes at the bottom, with context.** Experiments still running or not yet run
  are described near the end, each with what it tests, the possible outcomes and what each
  outcome would mean for the picture, not as a bare list.
- **Every statistic in plain English.** Say what a number is of (e.g. "the distance between
  two odors' KC population responses, one minus their cosine similarity, averaged over the
  120 odor pairs"), define each statistic once in plain words where it first appears (a
  short definitions list after the first figure works), and avoid shorthand such as
  "split-half ceiling" or "iso R2" without that explanation; "the agreement between two halves
  of the recordings, the most any model could reach" is the register to use.

- **Tables.** A column whose cells are mostly numbers is right-aligned as a whole (header
  included; ranges, "a / b" pairs and dashes count as numbers) and kept narrow so the values
  of neighbouring columns sit close together; `md_to_artifact.py` does this from the cell
  contents. Columns that belong together get a spanning header row: every row before the
  `|---|` separator is a header row and a cell ending in `{span=N}` spans N columns, centered
  (e.g. `| | ORNs | KCs {span=2} |` over `| | | control flies | APL output blocked (TNT) |`).
  The data columns are labelled "ORNs" and "KCs" (parallel and short), never "ORN input", in
  tables and figure panels alike; prose may still say "the ORN input". A table that lists
  statistics down its first column with numbers to compare across the other columns has
  "statistic" as its first header cell: `md_to_artifact.py` then right-aligns the first column
  (next to the numbers) and centers the table on the page.
- **Parameter-list headers.** In tables meant for comparing numbers across columns (the
  best-models table and the like), a header that names a model by its parameters puts one
  parameter per line, with `<br>` inside the cell (`md_to_artifact.py` renders it as a line
  break in table cells; anywhere else its lint flags it): `breadth 3<br>KC–KC 100`, not
  "breadth 3 × KC–KC 100"; the "×" or "+" joining parameters is dropped once each has its own
  line. A descriptive part goes first, on its own line(s) ("grid point", `joint fit<br>structure
  targets`, "the reference model"), then the parameters in a fixed order (per-claw threshold,
  breadth, KC–KC, glomerulus gain, APL bounds). When columns share parameters, the shared ones
  go in a spanning header row (`{span=N}`) and only what differs in the row below. The same
  applies to a header listing what a column's "a / b / c" values are (`APL→bouton /<br>APL→KC<br>(×
  baseline)`) and to a first-column header listing the table's fixed settings. Headers that
  name statistics stay on one line for now.
- **The best-models table (the Summary).** Columns: the flies, the best family as fitted and held at the megamat
  flies' response rate, then each variant read at every megamat stage. Rows, all placeholders: the megamat stage error
  on strength by odor; each megamat stage's strength error, with the flies' floor and most atypical fly; beside, the
  megamat stage error over all three views and the somata's sharing and breadth; the held-out panels' KC-somata strength
  errors (validation2, the control mixtures as uploaded, the kiwi mixtures as two bounds and never a verdict, the APL16
  panel with APL on and off); the realism rows with the KC data's values (response rates on megamat and on the APL16
  panel, their ratio, response rate ρ, odors per KC, wirings outside a band); and the seven APL-effect rows as a
  held-out test (loss, mean, pattern part, amplitude / shape, the model's spread as a multiple of the flies', ρ and
  Pearson r on the per-pair APL effect), read through the calibrated readout. A second table gives the models that are
  not variants of the family. Every table of models in the Summary, the Short page and the Calyx organization effects
  page carries APL16 matrix buttons (Tom, 2026-12-07: "yes, add the buttons to the Summary and Short pages too"), drawn
  by reports/stage_matrices.py. The APL16 Summary's best-models table
  (Tom, 2026-11-09; rows added 2026-11-13 16:22) carries the seven APL-effect rows on results/apl_effect/by_variant.csv
  and the response rates with APL on and off, and ends with a row of buttons, one under every column, written
  `!button[matrices](results/apl_effect/matrices/<results folder>__<tag>.png)` (the KC data column:
  `.../matrices/data.png`), each opening the column's distance matrices full screen; `kcq/apl_effect.py` draws every
  figure a button in either template names.
- **Natural-source alignment is three numbers (Tom, 2026-11-08).** Every table, comparison
  script and summary analysis that gives the natural-source alignment gives it with APL on,
  with APL off and as the difference (APL on minus APL off), never APL off alone: three rows
  ("natural-source alignment, APL on" / ", APL off" / ", APL on minus off") or one row
  "natural-source alignment, APL on / off / on minus off" with "a / b / c" cells. The KC data's
  values are the registry's ctrl_vcf, tnt_vcf and vcf_apl_effect; in the template a difference
  is `{{diff:<key> -- <key> ~ +.2f}}`. Every stats table and fits.csv carries the APL-on value
  as `spike_counts_cosine__on_spearman_resid_vs_vcf_hyp` (the loss only scores APL off, as
  `fit_vcf_off`), so comparison scripts take it from there.

- **Distance-matrix figures.** Panel titles name only what is shown ("ORN input", "KCs,
  control flies", "KCs, APL output blocked (TNT)"); the distance function appears once per
  panel, in the colorbar label, by its name alone ("cosine distance across glomerular
  responses": no "(1 - cosine similarity)" gloss, never a bare "similarity"); scatter axes say
  "...: cosine distance". The definition in words belongs in the text, once.
  Long subplot titles are split over two lines, the statistic in parentheses on the second.
- **The background figures.** The Summary's is the stage-recordings figure (`reports/summary_stage_figures.py`, run by
  build_summary.py, which also draws the Summary's other stage figures in `results/summary_stages/`), with no Pearson
  twin: its sharing row is a cosine distance on which units respond, by the view's definition. The six-panel
  distance-matrix figure and its Pearson twin belong to the APL16 Summary: right under it a collapsed `??? ` block holds
  the same six panels with Pearson correlation instead of cosine distance (`reports/summary_background_figure.py`
  writes both). Matrices of correlations (signed values centered on 0) use olfdb's blue-white-red Oklab colormap,
  lightness linear in |value|, white at 0 (`kcq.harness.oklab_diverging_cmap()`), on a symmetric scale; the ORN matrix
  there is one minus the Pearson correlation across the 36 glomeruli of the model's ORN input, between fly-mean vectors
  for all 120 pairs (`orn16_consensus_pairs()`), so in the cosine figure the ORN panel is labelled "Pearson correlation
  distance".
- **Opaque terms and methods.** A technical term the main text needs but should not stop to
  explain (isotonic, ...) gets a hover definition: put a `%%% hover` block (lines
  `term: definition`, closed by `%%%`) anywhere in the markdown and `md_to_artifact.py` wraps
  every whole-word use in paragraphs, lists and tables with a dotted underline that shows the
  definition on hover. A method that deserves a real explanation (how it is done, why it was
  chosen, what the alternatives were and why not) goes in a "Footnotes" section at the very
  end of the page (`## Footnotes {#footnotes}`, one `### ... {#fn-<id>}` per note) and the
  phrase in the text that uses it is linked there with `[phrase](#fn-<id>)`. Headings take an
  explicit `{#id}`; without one they get a slug of their text.
  Standing footnotes: the Summary carries one-fly units and the floor, the monotone curve per stage, the response
  criteria, the realism bands, the APL-effect statistics and the odor concentrations per dataset (with the
  substitution rule); the APL16 Summary carries the monotone (isotonic) fit (how, why, alternatives) and the odor
  concentrations per dataset (a table of Yang's APL16 KC concentrations against the ORN data used, with the
  substitution rule), linked from the concentration caveat in the data section.

Canonical experiment names for summary reports:

| ID | name used in summary reports |
|---|---|
| E1 | the APL knockout baseline |
| E2 | local APL units |
| E3 | APL inhibition of PN boutons (drive-dependent APL gain) |
| E4 | the PN->KC wiring substrate |
| E5 | KC heterogeneity |
| E6 | the readout window and time constants |
| E7 | the data-only confound controls |
| E8 | KC-KC lateral inhibition |
| E9 | structured centrifugal input to the calyx |
| E10 | the joint fit to both matrices |
| E11 | claw coincidence with claw-level inhibition |
| E12 | breadth-weighted APL |
| E13 | the bouton base with claw coincidence |
| E14 | oracle co-responder suppression |
| E15 | the breadth x shared-input APL rule |
| E16 | per-claw saturation and the per-claw threshold |
| E17 | panel-general glomerulus scores and the APL-synapse anatomy check |
| E18 | bouton vesicle depletion |
| E19 | the threshold x breadth x KC-KC grid |
| E20 | per-glomerulus drive normalization |
| E21 | the APL-blocked sharing diagnostic |
| E22 | the softer per-claw knee |
| E23 | the weak-odor responder analysis |
| E24 | input scaling for the terpenes and 1-octanol |
| E25 | the joint fit with the structure-beyond-ORN targets in the loss |
| E26 | the supralinear per-claw transfer |
| E27 | the oracle glomerulus gain for the weak-input odors |
| E28 | the oracle glomerulus gain in the combined model |
| E29 | the hemibrain substrate check for the oracle glomeruli |
| E30 | the replication of the structure-loss joint fits on re-drawn wiring |
| E31 | the APL->bouton bound control |
| E32 | the ORN->PN stage and the weak odors |
| E33 | the combined model on re-drawn wiring |
| E34 | the combined model with interpretable bounds |
| E35 | divisive APL inhibition |
| E36 | KC-spike-driven APL |
| E37 | spike-only APL (the bouton input to APL removed) |
| E38 | Hallem's receptor data as the weak odors' input |
| E39 | the oracle gain decomposed by glomerulus |
| E40 | the reduced gain sets in the joint fit |
| E41 | the sub-threshold claw gain |
| E42 | the reduced gain sets on a re-drawn wiring |
| E43 | the model's trial-to-trial variability |
| E44 | the operating point |
| E45 | the glomerulus gain at the data's operating point |
| E46 | the operating-point fits on a re-drawn wiring |
| E47 | the wiring feature behind the block |
| E48 | the block target through the noise |
| E49 | the low-concentration KC data as constraints |
| E50 | the fitted block on more shuffle draws |
| E51 | the noise-robust block |
| E52 | the glomerulus pairs behind the natural-source alignment |
| E53 | KC-KC lateral inhibition as the carrier of a noise-robust block |
| E54 | the gain and the wiring behind the natural-source alignment |
| E55 | the margin proxy for the block through the noise |
| E56 | the network-aware margin proxy |
| E57 | building the natural-source alignment back (the convergence transplant) |
| E58 | the glomerulus gain as the carrier of a noise-robust block |
| E59 | the co-input-preserving shuffle |
| E60 | the batched proxy as the block term of a fit |
| E61 | the per-pair decomposition of the gap in ρ on odor-odor distances |
| E62 | the per-odor rate oracle |
| E63 | the two-ρ fit |
| E64 | the weak-input odors' input as a bounded oracle |
| E65 | the compressive readout of the model's spike counts |
| E66 | the per-odor profile of the APL effect |
| E67 | the APL-effect fits |
| E68 | the low end of the readout |
| E69 | the firing ceiling for the KCs |
| E70 | the high-firing KCs that survive APL |
| E71 | the input-scaled KC threshold |
| E72 | the APL-effect fit on re-drawn wirings (the model as a population of flies) |
| E73 | the per-KC normalization of the recordings |
| E74 | the APL effect split by odors per KC |
| E75 | the glomerulus profile of APL inhibition |
| E76 | the data side of the main target |
| E77 | the input side of the error common to all wirings |
| E78 | the high per-claw knee without a dead zone |
| E79 | the APL calyx maps against the connectome |
| E80 | the flies' pulse in the model and the remaining candidates for the common error |
| E81 | the flies' variability across the three repeats |
| E82 | the flies' recording protocol in the model |
| E83 | the input and APL's glomerulus profile fitted on several wirings at once |
| E84 | the time course of the APL effect in the flies' traces |
| E85 | the ORN input as a population of flies |
| E86 | the controls and the replication of the reduced searched input |
| E87 | the form of APL's inhibition in the flies' own responses |
| E88 | the common error split into who responds and how strongly |
| E89 | the co-response read with a checked estimate and the breadth weighting inside the models' APL |
| E90 | the model's stages against the flies' stages |
| E91 | APL's inhibition on the KC's summed drive |
| E92 | the claw-to-soma steps read like for like and APL's inhibition as a gain at the claw |
| E93 | the measured input for the glomeruli without ORN input |
| E94 | the PN boutons' share of APL's inhibition |
| E95 | APL's inhibition as a static threshold raise per KC |
| E96 | APL's synapses on the KCs outside the claws |
| E97 | the glomeruli's shares of the claws in other connectomes |
| E98 | the strength of APL's response in the flies against the model's APL |
| E99 | the evenness of APL's weights among KCs and over a KC's claws |
| E100 | the flies' APL at the weak odors and at the panel's concentrations |
| E101 | the flies' APL against their KC claws in the dual-colour recordings |
| E102 | the antennal lobe's normalization at the strength the flies' APL asks for |
| E103 | the flies' APL across odors in the held-out vial series |
| E104 | the flies' KCs beside their APL along concentration |
| E105 | the KCs' response rates at the weak odors read like for like |
| E106 | the gap in ρ on odor-odor distances read by what could close it |
| E107 | the four validation2 odors in the panel their ORN input was recorded in |
| E108 | paa's input at the flies' concentration |
| E109 | the input of paa, B-myr and 2-but searched for ρ on odor-odor distances on held-out wirings and recordings |
| E110 | KC-KC inhibition held at zero in the best family |
| E111 | a residual APL output in the blocked flies in place of KC-KC inhibition |
| E112 | ρ on odor-odor distances read as the recordings are made |
| E113 | the searched input of paa, B-myr and 2-but inside the ORN flies' spread, reduced and fitted again |
| E114 | a compressive map from the ORN recordings to the input rates |
| E115 | the megamat gap against two sets of flies and the yardstick of the price in response rate ρ |
| E116 | the input of paa and B-myr searched against a second set of flies and taken from Hallem's receptor data |
| E117 | the megamat odors' input searched for ρ on odor-odor distances |
| E118 | the KC types in the best family and in the recordings |
| E119 | the model's boutons, claws and claw-to-soma step against the per-ROI recordings |
| E120 | the bouton stage held to the recorded boutons |
| E121 | the rise of the input by odor and by glomerulus |
| E122 | one feedback neuron that survives the block in place of KC-KC inhibition |
| E123 | the form of the inhibition among KCs: draws of the shuffle, random sparse matrices and the inhibition as a part of APL |
| E124 | the inhibition among KCs as a part of APL, fitted with a KC-KC scale for each condition |
| E125 | the part of the inhibition among KCs that outlasts the block: a pooled neuron or a KC's own feedback in place of the matrix |
| E126 | the ladder of the pooled survivor: one neuron per KC type along the dose and KC groups without type |
| E127 | an expansive output at the PN boutons |
| E128 | the flies' bouton totals by tuning group |
| E129 | the inhibition that outlasts the block reduced to a static level |
| E130 | the best family on the male CNS's two calyces |
| E131 | MB-C1's two cells beside the inhibition among KCs |
| E132 | recurrent excitation among KCs with a pooled inhibition |
| E133 | the differences between the hemibrain and the male CNS's left calyx moved one at a time |
| E134 | the models as populations at every recorded stage |
| E135 | the antennal lobe held to the recorded PN dendrites |
| E136 | the best family fitted to all megamat stages at once |
| E137 | the held-out panels read like for like |
| E138 | the odors that carry the strength error and the glomeruli that feed them |
| E139 | the weaker antennal-lobe normalization without the calyx refit, along its strength |
| E140 | aa at the step from the claws to the somata |
| E141 | the rise of the inhibition among KCs beside the weaker antennal-lobe normalization, along its dose and in other forms |
| E142 | the step from the PN dendrites to the PN boutons by itself, with the recorded dendrites under the stage fit's calyx |
| E143 | the megamat stage error through the flies' sampling |
| E144 | the weaker antennal-lobe normalization and the rise of the inhibition among KCs on the male CNS's two calyces |
| E145 | the fit of all megamat stages made again on the other wirings and the other halves of the flies |
| E146 | what could make the flies' step from the PN dendrites to the PN boutons |
| E147 | the megamat stage error read on model flies with each ORN fly's own input |
| E148 | the megamat fits' saved evaluations read on sharing and breadth and under other losses |
| E149 | the megamat fits' picks under strength and sharing read where they were not fitted |
| E150 | what each panel's flies can decide about the calyx and about the additive term of the antennal lobe's normalization |
| E151 | validation2's reading of the calyx on its other flies and odors and with each ORN fly's own input |
| E152 | the stage errors through the odors' sampling, with the two rules for partial panels on planted partial panels |
| E153 | the verdicts since the fit of all megamat stages read under strength with sharing and under sharing alone, through the flies' and the odors' sampling |
| E154 | the sharing error split into its level and its pattern, with the verdicts since the fit of all megamat stages read under strength with the pattern of sharing |
| E155 | the saved settings against the no-step yardstick on the pattern of sharing and on strength by odor, at every megamat stage and at the held-out somata |
| E156 | the no-step yardstick read as the model is read: the saved settings against their own input, the populations of model flies against theirs, and each setting's own stage before as the prediction for its next |
| E157 | the dendrite recordings read as the model's boutons are read: the bouton step's counting and reading on the flies' own dendrites and on each setting's |
| E158 | the calyx read on a grid and fitted with validation2's baseline flies and the APL16 recordings in its loss |
| E159 | the older megamat soma recordings read held out: the saved settings and the calyx grid's cells at their somata |
| E160 | the co-response and the number of odors per KC read at matched response rates at every soma reading, and what the model's co-responders are made of |
| E161 | the KC-specific gains under the stage target: the breadth that weights APL taken over more odors and on both directions of the KC–APL loop, and a KC's threshold scaled to its input |
| E162 | a local APL in the best family: APL as the hemibrain's arbor units at the claws and the boutons, along the coupling |
| E163 | the feedforward forms at the claws under the stage target |
| E164 | the evenness of APL's weights under the stage target: APL's counted synapses evened among KCs and over a KC's claws in the best family, with the two leads of the KC-specific gains checked |
| E165 | the co-response on the odors that megamat and the APL16 panel share: the best family and the arms that moved the co-response against two sets of flies at one response rate |
| E166 | the megamat fits made again read on model flies: the fits against the other flies and on the other wirings with each ORN fly's own input |
| E167 | the inhibition among KCs by calyx neighbourhood, and the features of the hemibrain's matrix moved into the male CNS's two calyces |
| E168 | the mixtures' rise over their dilutions at the saved settings |
| E169 | how many flies a soma reading needs to order the calyx |
| E170 | the calyx's gains fitted in combination, with megamat's co-response held inside the flies' range and the same fit under strength alone beside |
| E171 | the oracle co-responder suppression in the best family under the stage target, with the same oracle on the family without its breadth weighting of APL |
| E172 | the hemibrain's KC lineages read in the wiring and among the model's co-responders |
| E173 | the megamat stages in the flies by response window |
| E174 | the PN stage without its lateral term, along its gain, with APL's strength read under it |
| E175 | the megamat stages and the APL16 somata at the flies' pulses, window by window |
| E176 | threshold accommodation in the KCs |
| E177 | the depletion at the PN boutons under the weaker normalization, at both pulses |
| E178 | the antennal lobe's additive term read again at the flies' pulse |
| E179 | the form of the flies' fall over the pulse |
| E180 | an inhibition that builds during the pulse: APL slowed, and two forms at the PN stage |
| E181 | a bound on the late firing and the depletion at the fitted model's calyx, at two additive terms |
| E182 | the verdicts at the flies' pulses through the flies' sampling |
| E183 | the per-glomerulus gains to and from APL screened at fixed profiles |
| E184 | the per-glomerulus gains to and from APL fitted on megamat's stages |
| E185 | APL as glomerulus channels mixed by a measured pair matrix |
| E186 | a plasticity rule for APL's weights onto the KCs: whether a KC's own activity, run to a steady state, makes the family's breadth weighting |
| E187 | the per-glomerulus gains inside a local APL |
| E188 | the permuted control of the per-glomerulus gains drawn again |
| E189 | the permuted draws' fall at APL→bouton read on the other flies, wirings and panels |
| E190 | the per-glomerulus gains to and from APL fitted at every site, alone and jointly |
| E191 | nonlinear maps from APL's activity to its inhibition, under one APL and in the calyx's compartments |
| E192 | the fitted per-glomerulus gains read on the held-out panels, with the gain at the claws along the breadth weighting |
| E193 | the per-glomerulus gains to and from APL fitted on megamat, validation2 and the APL16 panel at once, with odors left out of all three as the test |
| E195 | APL driven by the KCs' spikes under the stage target, with and without the boutons' input to APL |
| E196 | the megamat ORN terminals and PN dendrites over the pulse, with the saved models on each window's measured input |
| E197 | what megamat's gate can still tell at its bar, and where room is left |
| E198 | megamat's bar at the flies' pulses, with the held-out panels of the fall there that had none |
| E199 | the calyx fitted again under APL driven by the KCs' spikes |
| E200 | the antennal lobe's stage on the diagnostic odors, at the ORN terminals and the PN dendrites |
| E201 | the falls at the flies' pulses through the flies' sampling |
| E202 | the fit of megamat's stages made at the flies' pulses |
| E203 | what the held-out panels' costs at megamat's falls rest on |
| E204 | the PN dendrites' fall over the pulse given to the saved models as levels |
| E205 | a fall made at the PN stage over the pulse, held to the flies' dendrites |
| E206 | the PN dendrites' fall over the pulse by glomerulus, and a term with sizes per glomerulus at the PN stage |
| E207 | a sensitivity to lateral inhibition per glomerulus at the antennal lobe's stage, held to the recorded PN dendrites |
| E208 | feedforward gains by glomerulus fitted with the antennal lobe's LN connections and the search of APL's gains, forms and maps |
| E209 | what the antennal lobe's wiring predicts, class of connection by class |
