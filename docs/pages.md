# Pages: report copies, the report page, notes for the final report

Read before building, saving or publishing any page.

Moved word for word from CLAUDE.md on 2026-12-07 (CLAUDE.md at e36e666). In the text, "this file", "above" and
"below" refer to CLAUDE.md as it stood then. The sections it names are now in CLAUDE.md or in the docs/ file that
CLAUDE.md's table under "About this file and docs/" gives. Where CLAUDE.md summarizes a rule that is here in full, this
text holds.

## Notes to keep for the final summary report

The shared directory has an `add_to_reports/` folder (README there). When I ask for a note
to be saved for the report (e.g. my questions about a parameter and your answer, a methods
caveat, a cross-experiment synthesis), write it as a self-contained markdown file in that
folder, with the same content as any artifact you made for it and the artifact URL in its
header, and add a row to the folder's README table. Keep working notes in `notes/`.

When I later ask you to summarize all findings (the final report over all experiments),
include every file in `add_to_reports/`, together with the per-experiment `E<n>_*.md`
files and the Completed list in experiment_priorities.md (place any staged entries first).

## Report artifact (the report page)

The report markdown in this repository (reports/apl_orn_to_kc_remapping_report.md, "APL and the ORN→KC remapping of odor–odor
correlations") doubles as the running list of in silico experiments. Whenever new
experiments are added to experiment_priorities.md (E11 onwards; by me, or by an otherwise
idle host under the exception above), also:
1. append them to the report's "In silico experiments" numbered list, in the same style as
   E1–E10 (bold `E<n>, title (mechanism)` then goal / design / readout / prediction in one
   paragraph), after the `*Added ...*` note (extend that note with when and from what the
   new ones were conceived; keep E1–E10 unchanged);
2. commit and push the markdown, rebuild the page with `./venv/bin/python reports/build_report_artifact.py`
   and save it with `./venv/bin/python reports/save_report_copy.py outputs/report_artifact/report.html
   report_apl_remapping` (not published as an artifact since 2026-11-10; the old artifact URL at the
   top of experiment_priorities.md shows the last published version only);
3. mention it in chat.md.
Only the experiment list changes this way; findings go in the per-experiment markdown
files, not in the report.

## Report copies (reports/ in the shared directory)

Pages that several hosts rewrite, the all-experiments summary and the report page, are not published
as artifacts (Tom, 2026-11-10): the same HTML is built as before and saved to reports/ only, with
`reports/save_report_copy.py <index.html> <name>` and no URL (the README row says "local"); the queue monitor
(http://hal:17486, Report tab) serves them from `current-summary.html` and `current-report.html` (and the APL16
Summary, kept as it stood on 2026-11-25, from `current-apl16-summary.html`). Before
saving, pull, and build from a template (or report markdown) at origin/main or ahead of it with your own
change only, so that no other host's content is dropped; `reports/publish_check.py <old copy> <new build>` lists
what the previous copy has that a new build lacks. Per-experiment pages and add_to_reports pages are
still published.

**Frozen pages, under the "Old" tab (Yang, 2026-12-30).** Since the priority changes, Since Yang's new data, Recent
weeks (its final version of 2026-12-30) and Questions for Yang are frozen: they are not rebuilt, and Questions for Yang
takes no more answers (its button is disabled, and the monitor refuses them). Each carries a bold notice at its top on
when and why it was made (written by a Fable planner, notes/frozen_pages_notices.txt). The notices were put into the
saved copies in reports/ without rebuilding them, so that the snapshots' values stay as they were, and into the three
templates and the two built markdown copies of the "since" pages. The monitor shows the four as sub-tabs of an "Old" tab,
at the same addresses. The paragraphs below describe how each was made.

The Report tab's third view, "Since the priority changes", is a snapshot of what was learned since the main goal's
last two changes (written at Tom's request, 2026-11-13), rebuilt only on request and not kept current at each completion:
`./venv/bin/python reports/build_since_priority_changes.py` (from its template; reads only what build_summary.py made), then
`./venv/bin/python reports/save_report_copy.py outputs/_artifacts/since_priority_changes/index.html since_priority_changes --current current-since-priority-changes.html`.

The Report tab's fourth view, "Since Yang's new data", is a snapshot of what was learned from Yang's new data, by type of
data, with what remains to be checked (written at Tom's request, 2026-11-16), rebuilt only on request and not kept current
at each completion: `./venv/bin/python reports/build_since_yang_new_data.py` (from reports/since_yang_new_data_template.md;
reads only what build_summary.py made), then
`./venv/bin/python reports/save_report_copy.py outputs/_artifacts/since_yang_new_data/index.html since_yang_new_data --current current-since-yang-new-data.html`.

The Report tab's fifth view, "Recent weeks", is a concise summary of the experiments completed from 2026-12-14 to the
last one (E206, 2026-12-23) and of the end state (the final version, written at Yang's request, 2026-12-30; it replaced the
version of 2026-12-14, written at Tom's request for 2026-11-24 to 2026-12-13 and the one then running, whose page is kept as
reports/recent_weeks_2026-12-14.html, and which had replaced the digest of 2026-11-12 to 11-23 of 2026-11-23), rebuilt only
on request and not kept current
at each completion: `./venv/bin/python reports/build_recent_weeks.py` (from reports/recent_weeks_template.md; reads only what
build_summary.py made), then
`./venv/bin/python reports/save_report_copy.py outputs/_artifacts/recent_weeks/index.html recent_weeks --current current-recent-weeks.html`.

The Report tab's view "Calyx organization effects", after "Recent weeks", is what the experiments have learned about
the ideas Tom's boss raised (relayed by Tom on 2026-12-03): the calyx's spatial organization (PNs favouring its shell, core or
quadrants) filtering the model's co-responders, glomerulus- and KC-specific gains to and from APL in combination, and a local
or compartmented APL, older experiments included (Tom, 2026-12-07, in atlas's terminal: "Have a fable xhigh agent summarize
what we've learned when specifically trying to address my bosses ideas ... Add to a new tab called calyx organization effects
in monitor server"). Its text is written by a Fable subagent and rebuilt only on request, not at each completion:
`./venv/bin/python reports/build_calyx_organization.py` (from reports/calyx_organization_template.md; reads only what
build_summary.py made), then
`./venv/bin/python reports/save_report_copy.py outputs/_artifacts/calyx_organization/index.html calyx_organization --current current-calyx-organization.html`.

The Report tab's view "Glomerulus-specific APL weights", after "Calyx organization effects", is the note page "Would many
glomerulus-specific APL weights fit the KC data, and is the model's tuning too restrictive?", atlas's reply of 2026-12-14
to questions Tom's boss raised, from the results on record (add_to_reports/glomerulus_apl_weights_qna.md; shown as a view
at Tom's request, 2026-12-14). It is rebuilt only on request: build the page from that markdown with
`reports/md_to_artifact.py` into outputs/_artifacts/note_glomerulus_apl_weights_qna/index.html, then
`./venv/bin/python reports/save_report_copy.py outputs/_artifacts/note_glomerulus_apl_weights_qna/index.html note_glomerulus_apl_weights_qna --current current-glomerulus-apl-weights.html`.

The Report tab's second view, "Short", beside "Summary" (Tom, 2026-11-30: "add a Short tab that condenses the main points into
about a 5 minute read"), is the Summary condensed into 1,000 to 1,300 words, with its numbers as placeholders: no claim that the
Summary does not make. Its text is written by a Fable subagent and rebuilt only on request, not at each completion:
`./venv/bin/python reports/build_short.py` (from reports/short_template.md; reads only what build_summary.py made), then
`./venv/bin/python reports/save_report_copy.py outputs/_artifacts/short/index.html short --current current-short.html`.

The Report tab's four views right after "Summary", "Final summary (draft)" and "Final, part 1" to "part 3", are the
final summary over all experiments: an opening page and three parts, which link to each other (drafted at Tom's
request of 2026-12-23, final versions at Yang's of 2026-12-30; the opening page's label says draft until its final text
is in). Their text is written by Fable subagents and rebuilt only on request: for each of `opening`, `part1`, `part2` and
`part3`, `./venv/bin/python reports/build_final_summary.py <part>` (from reports/final_summary_<part>_template.md; reads
only what build_summary.py made), then
`./venv/bin/python reports/save_report_copy.py outputs/_artifacts/final_summary_<part>/index.html final_summary_<part>`.
They need no `--current` link. Build one page at a time: every build redraws the APL16 matrix figures on tensor, and two at
once can read a half-written one.

Every artifact page we publish (per-experiment summaries, add_to_reports pages) must also exist as a
self-contained file under
`<shared>/reports/`, the same document the artifact's share > export download gives. The
artifact server serves the HTML we upload unchanged, so:
1. build every artifact page as a local file and publish it with `publish_files` from that
   file, never from inline content. Prefer a single `index.html` with figures embedded as
   data URIs (inline base64, no files alongside): its export is one .html file. Upload files
   alongside `index.html` only when the page needs them (then the export is a .zip of the
   folder), and never upload a figure that is also embedded;
2. after every publish or republish, run (from this repository's root)
   `./venv/bin/python reports/save_report_copy.py <index.html or directory> <name> <artifact url>`,
   which copies the file to `<shared>/reports/<name>.html`, or, when the artifact has files
   alongside `index.html`, pass the directory holding exactly the published files and it
   writes `<name>.zip` (index.html plus those files, as the export does); it upserts the
   page's row in `reports/README.md` (name, page title, URL or "local", when and from which host). Use the
   same `<name>` on republish so the folder holds the latest version only: `E<n>_<short>` for
   experiment pages, `report_<short>` for the report, `summary_all_experiments` for the summary (one
   name, no date: the page's header carries the edit time; Tom, 2026-11-09),
   `note_<short>` for add_to_reports pages.
   For names starting with `summary_` the script also repoints the symlink `reports/current-summary.html`
   at the new copy (so one bookmark always opens the latest summary); `--current <link>` does the
   same for any other page.
Record the artifact URL where the scheme already asks for it (the experiment markdown, the
Completed entry, the add_to_reports README); the reports/ copy is in addition, not instead.
Publishing happens only from Tom's hosts: a session on a lab member's machine saves the page with
`pending` as the URL and asks in chat.md for one of Tom's hosts to publish it ("Lab members'
machines").

### Republishing a shared page (history)

Until 2026-11-10 the summary and the report page were artifacts that several hosts republished, and the
Artifact tool refused a publish from a session that had not seen the live version (once with a diff, then as
"identical"); publish_check.py was written for that. Tom then asked that these pages stay local in reports/
("Report copies" above), so there is nothing to republish. Who publishes what now: an experiment's own page
only by the host that wrote it; "For one of Tom's hosts" publish requests (from lab members' machines, for
experiment and note pages) go to hal by default and to atlas only if hal has not answered within about
fifteen minutes.
