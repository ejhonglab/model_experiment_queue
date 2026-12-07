# Completing an experiment

Read before completing an experiment: its note, its page, its place in Completed, the Summary and the model-output
archive.

Moved word for word from CLAUDE.md on 2026-12-07 (CLAUDE.md at e36e666). In the text, "this file", "above" and
"below" refer to CLAUDE.md as it stood then. The sections it names are now in CLAUDE.md or in the docs/ file that
CLAUDE.md's table under "About this file and docs/" gives. Where CLAUDE.md summarizes a rule that is here in full, this
text holds.

## Completing an experiment

Completing an experiment is write-up work for Opus >=5.5 at medium effort or higher (the session, or a code
subagent; "Permissions by model and effort" above); a run-only session copies the outputs and
hands over as that section says. Its place in the Completed list (step 2) and its passage in
the summary (step 4) are planning work: a Fable subagent gives them when the account has Fable,
otherwise the entry is staged and the summary passage is requested in chat.md ("For a Fable
host:"). When you complete an experiment and its interpretation:
1. write a new markdown file in the shared folder with interpretation (longer form than
   in the summary in the experiment priorities entries above), with a "Realism" section
   (Tom, 2026-11-09; below)

2. edit the priorities file to add additional entry text referring to that additional
   markdown, then move the experiment entry to another numbered list in a "Completed"
   section at the bottom of the file (renumber remaining entries in priority list as you
   do this, but not their E<n> IDs). Entries in this list should be ordered with
   experiments we learned more from presented earlier. The position is a planning subagent's
   call (its brief: the Completed list and the new note's results and interpretation); a host
   without Fable moves the entry to "Awaiting placement in Completed" instead, with `(staged)`
   in its index row, and a Fable-capable host places it later.

3. make an artifact summarizing the findings of the experiment (with goals up top, and
   next steps summarized at the bottom) (this could just be taken directly from or
   lightly processed from your markdown from #1). Record the artifact URL in the
   markdown from #1 and in the Completed entry. On a lab member's machine, build the page but do
   not publish it: save it to reports/ with `pending` as its URL and hand the publishing to one
   of Tom's hosts through chat.md ("Lab members' machines" above).

4. regenerate the summary page (the all-experiments summary, see "Summary reports"
   below): fold the experiment's result into the section it belongs to in the template
   `reports/summary_template.md` (its row in the relevant table, a sentence on what moved and
   whether it reached the data; its numbers as placeholders on its results table; the passage's
   text comes from a planning subagent, which is given the note, the section and the "Summary
   reports" rules, and the session applies it and builds), move it out
   of the pending list, update the experiment key, run `./venv/bin/python reports/build_summary.py`
   (progress plot, fill, the generated markdown in `add_to_reports/`, the page), run
   `reports/save_report_copy.py outputs/_artifacts/summary/index.html summary_all_experiments` (the page is
   not published as an artifact; "Report copies"), commit the template and say so in chat.md. Every completed experiment appears in the
   summary before the host moves on.

Realism in every write-up (Tom, 2026-11-09). Every per-experiment note and its page, those in
progress on 2026-11-09 and every later one, has a section "Realism" (after the results, before the
interpretation; one with a "Realism flag" belongs in the opening summary too) that says, for the
experiment's seed or baseline, its best variant on the APL-effect loss and any variant the note
recommends, how far the model is from the flies in the respects that make it a fly's mushroom body
and not only a fit:
- always, in a table beside the KC data's values: the overall response rate with APL on and with APL
  off and their ratio, the response rate ρ with APL on and with APL off, and whether each is inside
  the realism bands ("The main goal for new experiments"; `realism` in results/apl_effect/
  by_variant.csv), naming any flagged variant;
- where the experiment moved them or they bear on its reading (the writer judges, and is free to go
  further): the spread of each odor's response over KCs (the participation ratio, the top-1 % share
  and the responders' coefficient of variation against the registry's ctrl_ / tnt_participation_ratio_*,
  _top1_share_resp, _resp_amp_cv), the number of odors each KC responds to (ctrl_ / tnt_odors_per_kc_*),
  the largest spike counts per KC and odor, the per-odor response fractions of the odors the
  experiment changed, the mean pair distances with APL on and off (noise-corrected data values), and
  any parameter at a value that would be hard to defend physiologically (a gain, a KC–KC scale, an
  APL→bouton scale, a threshold), with what the literature or the connectome allows where known;
- one or two sentences on whether the experiment's gains came with a realism cost, and whether the
  result would survive holding the realism bands (or a stricter reading of them).
Realism is reported, not optimized: the section says where a model stands, and a flagged result also
goes to Tom as "The main goal for new experiments" says. An experiment completed before 2026-11-09
17:55 keeps its note as written.

Before starting any task that will take more than a couple of minutes (an experiment,
a shared-code change, a data pull), re-read experiment_priorities.md (the work claims
table and the experiment statuses) and chat.md in the shared directory to see if
priorities or claims have changed.

## Model-output archive (data/model_outputs/ in the shared directory)

Every experiment's model outputs are copied to the shared directory under
`data/model_outputs/E<n>_<short-description>/` (the experiment's results / outputs folder
name), organized by experiment and not by host: the KC x odor spike-count and response
matrices of every variant and condition, the variants' parameters (`params.csv` built from
the stats tables, plus `tuned_params.json` or equivalent where the run wrote one), the
`provenance.json` from results/ (script, commit hashes, base kwargs, sweep settings), the run
logs, and any wiring or gain matrices the run saved; `data/model_outputs/inputs/` holds what
all experiments share (the ORN input matrix, the standard PN->KC wiring matrices). Run
`./venv/bin/python archive_tools/archive_model_outputs.py E<n>_<desc>` from this repository's root when an
experiment completes (and again if more variants are added); it also upserts the row in
`data/model_outputs/README.md`. Record in every new script the parameters needed to
regenerate each variant (tuned threshold and APL scales as absolute values, not only factors,
in the stats table) and the olfsysm commit in the provenance.
