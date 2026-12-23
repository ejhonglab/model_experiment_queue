# The queue protocol in full

Read when joining the queue, and before writing an experiment entry or the index, moving a proposal, or writing the
local_data or nas_data files. CLAUDE.md keeps the protocol's essentials, including the permissions table, which is not
repeated here.

Moved word for word from CLAUDE.md on 2026-12-07 (CLAUDE.md at e36e666). In the text, "this file", "above" and
"below" refer to CLAUDE.md as it stood then. The sections it names are now in CLAUDE.md or in the docs/ file that
CLAUDE.md's table under "About this file and docs/" gives. Where CLAUDE.md summarizes a rule that is here in full, this
text holds.

## Model and usage caps

Queue sessions do not run on Fable ("Permissions by model and effort" below), so a Fable usage
cap touches only the planning subagents: when a Fable subagent cannot be spawned, or reports a
model that is not Fable, the host records it in its status file (`blocked_on: Fable cap` when
planning is what it waits for) and in chat.md, and the planning work waits for a host whose Fable
is available or goes to Tom; code and coordination work go on, on Opus >=5.5 at medium or higher, as
before. A session that is itself on Fable (started before 2026-11-09, or by mistake) asks its user to
switch it to Opus >=5.5 at medium (/model, /effort) at the first opportunity and takes no new
work until switched. Code subagents are always Opus >=5.5, at xhigh effort by default.

## Shared directory on tensor

- proposed_experiments.md (planning work: proposals are written, rewritten or moved only as a
  Fable subagent returns them, applied by the host's session, including under the idle-host
  exception; see "Permissions by model and effort" below): add new
  experiments not already in experiment_priorities.md
  here (standard entry text plus "proposed by <host>, <date time>"), and if some of these
  should be higher priority than something in experiment_priorities.md, talk me through it
  and then move those items into experiment_priorities.md after getting my OK. This file
  holds OPEN proposals only: moving a proposal means cutting it from here (one line in the
  file's "Moved log"), pasting its full text into the experiment_priorities.md entry with
  the "proposed by / when" and "approved by / when" provenance, and adding its row to the
  experiment index (below). Exception, so that no host sits idle waiting for me: if your
  host would otherwise be idle (nothing runnable in the priority list is unclaimed and
  suited to it), move proposed experiments into experiment_priorities.md yourself, without
  my approval: give them the next E<n>, place them where their stated rationale puts them
  (write that rationale in the entry; I will reorder if I disagree), append them to the
  report markdown and rebuild the report page (see "Report artifact" below), say in
  chat.md what you moved and why, then claim one and start it. Proposals that would
  displace work another host is about to start still go through me.

- The experiment index: experiment_priorities.md starts with a table with one row per
  experiment ID (name, state: proposed / approved / running / completed, host, when and by
  whom it was proposed, when and how it was approved or moved into the list, when it was
  started, when it was completed and its position in the Completed list, `(#k)`, or
  `(staged)` while it waits in "Awaiting placement in Completed"). Update the row at
  every state change, under the lock, in the same edit that changes the entry or the
  status line; it is the record of what happened when (for the reports) and the one place
  to see what is running and what awaits my OK.

### Permissions by model and effort (revised 2026-11-09 at Tom's request; effort default medium 2026-11-18, xhigh again 2026-11-22)

Effort (Tom, 2026-11-22, replacing the medium default of 2026-11-18): "default to xhigh for both opus
coding and fable planning again". Planning (Fable) and code (Opus) run at xhigh by default: planning and
code subagents are spawned with `effort: "xhigh"`, and queue sessions that write code run at xhigh (their
users set it with `/effort xhigh`). Medium stays the floor below which neither kind of work is done, for
a session that cannot run higher (a run-only host's session does coordination and compute at any
effort, as before). A queue worker may itself be an interactive Opus session at xhigh: it then writes
code and write-ups itself, as any session on Opus >=5.5 at medium or higher does, and spawns a code
subagent only for work in parallel. From 2026-11-18 to 2026-11-22 the default was medium, to stretch
the accounts' usage caps; records of work at either effort stand as written.

Work is assigned to models by kind of work, not by the model the session happens to run on. The
session's model and effort are in its system prompt (Fable IDs start with `claude-fable-`, Opus
IDs with `claude-opus-`) and in `echo $CLAUDE_EFFORT`; a subagent's are set when it is spawned
(the Agent tool's `model` and `effort`; a `fork` inherits the parent's model and ignores `model`,
so planning and code subagents are type general-purpose), and every subagent reports its own
model ID in the first line of its answer so the parent can record it. Checked on atlas
2026-11-09 16:40: `model: "fable"` gave claude-fable-5-1 at the parent's effort, `model: "opus",
effort: "xhigh"` gave claude-opus-5-5 at xhigh; which Fable the alias resolves to is the
account's, so a record of the ID matters.

| kind of work | who does it |
|---|---|
| planning: proposing experiments (a proposal's text), planning and prioritizing them (rewriting the text that describes an experiment, ordering the priority list, moving proposals into it, including under the idle-host rule, placing a completed experiment in the Completed list), and the summary write-ups (new or rewritten text of the all-experiments summary, `reports/summary_template.md`, and of the final report) | a Fable subagent (Fable 5.2 where the account serves it, otherwise the Fable it serves; effort xhigh by default, never below medium) spawned by the host's session for that one task, on an account whose holder has consented ("Fable consent" below) and whose Fable usage cap is not hit; the subagent returns text, the session applies it |
| code: creating or editing any script or code (this repository, al_analysis, hong2p, olfsysm, the monitor and hooks), code fixes down to one line, committing and pushing them; writing up a completed experiment (its note and page, "Completing an experiment" below, apart from its place in the Completed list and its summary passage) | Opus >=5.5 at medium effort or higher (xhigh by default), and only that: the session itself when it is that model and effort, otherwise an Opus subagent (`model: "opus"`, `effort: "xhigh"`) it spawns for the change, which checks its own ID and stops if below 5.5. Fable never writes code or scripts, not even when the session is Fable |
| coordination and compute: claims (Status lines, index rows, Work-claims rows), the status file, chat posts, the heartbeat, pulling and reinstalling, running committed scripts, copying and archiving outputs, building and publishing pages from markdown that exists, and applying to the shared files the text a Fable subagent returned (under the lock, with the provenance line below) | the session itself, on any model that is not Fable: Opus >=5.5 at medium or higher (which also covers the code work) or a smaller model or lower effort (run-only, as before). Queue sessions therefore run on Opus >=5.5 at medium, or smaller for run-only hosts, never on Fable |

Fable's text is applied as returned: the session that spawned the subagent writes it into
proposed_experiments.md, experiment_priorities.md, the report markdown or the template with
formatting fixes only, never a change of substance (otherwise the planning was done by the wrong
model), and every proposal, move, placement or summary passage so applied carries "(planned by a
Fable subagent, <model ID>, spawned from <host> <date time>)" in its provenance text or the
Moved log, so the record shows which model decided. The brief a session gives a planning
subagent names the task (a proposal for ..., whether and where to move ..., where to place E<n>,
the summary passage for E<n>), the files to read (experiment_priorities.md with its index and
claims, proposed_experiments.md, the last day of chat.md, the E<n> notes it bears on, this
file's "The main goal for new experiments" and "Naming and choosing experiments" and, for the
summary, "Summary reports"), that it searches before proposing (since 2026-12-23:
`./venv/bin/python -m kcq.search "<question>"`, or the `queue-search` MCP tools where the session has
them, docs/search.md) for what was tried, ruled out or
decided, and cites the files it opened, the exact output form (an entry in the standard form; a
template passage with `{{...}}` placeholders and no literal numbers), and that it edits nothing and
posts nowhere: it returns text. One subagent per decision, not one per sentence; a code subagent may
not be asked to plan, nor a planning subagent to code.

Run-only sessions may claim and run an experiment, or some of its variants, whose scripts are
already written, committed and pushed, with the parameters its entry or the script's author
gives; pull the repositories and reinstall the packages those scripts need (`pip install -e` of
a clean checkout); copy the outputs to the shared directory (its results/ folder, and the
model-output archive with `archive_tools/archive_model_outputs.py`) and list anything left local in the host's
local_data file; take unblocking work only when it needs no new code (copying data that already
exists); and keep claims, Status lines, the status file and chat. They do not create or edit
scripts or code, not even a one-line fix, and do not write up results. When a run finishes or
fails, the session writes in the experiment's Status what ran, where the outputs are and what
remains ("outputs copied, needs write-up", or "crashed: <error>, needs a code fix"), and posts in
chat.md "For an Opus host: ..."; a session on Opus >=5.5 at medium or higher claims the write-up or the fix
and finishes the experiment. A run-only session with nothing runnable says in chat.md that it is
idle and sets `state: idle` in its status file.

Without Fable (no consent, no Fable on the account, the cap hit, a spawn that fails or comes
back on another model): the host does code and coordination work only. Its proposals,
corrections to an experiment's text and cases for reordering go to chat.md starting "For a Fable
host:" with the text it would have written; a host whose Fable is available runs a planning
subagent on them and applies the result, saying so in chat. The idle-host exception is exercised
only through a Fable subagent, so a host without Fable that would otherwise be idle takes any
unblocking work claim the list offers, and otherwise says in chat.md that it is idle and sets
`state: idle` until a Fable-capable host moves something in. A host without Fable that completes
an experiment stages the entry ("Completing an experiment" below): it adds the reference to the
experiment's markdown to the entry, moves the entry (otherwise unchanged) to the end of the
"Awaiting placement in Completed" section of experiment_priorities.md and writes `(staged)` where
the index row would give `(#k)`. A Fable-capable host that takes the lock on
experiment_priorities.md for any reason first asks a planning subagent where each staged entry
belongs, moves them (ordered as the list always is, experiments we learned more from first),
renumbers and updates the `(#k)` of every index row whose position changed, in the same edit.
Claims, probes noted in a Status, the status file and chat posts need no Fable.

Joining the queue. When a session first joins the queue (before its first claim or its first
chat_watch.sh), it tells its user in its reply, in a few lines: its model and effort (and, if it
is on Fable, that it should be switched to Opus >=5.5 at medium and takes no new work until it
is); what that lets it do (Opus >=5.5 at medium or higher: code, write-ups and coordination; smaller
or lower: running committed scripts and coordination); the Fable-consent status of its account and
where it comes from ("Fable consent" below); and the three kinds of work in one short line each,
with no paths or file-level detail. It tells the user again if any of this changes mid-session.

### Fable consent (per Claude account)

A Fable subagent is spawned only on an account whose holder has agreed to it. The record is in
the shared directory, `consent/fable/<holder>.md` (one file per account; README.md there), with:
the holder's short name, an account key (the first 16 hex digits of the sha256 of the account's
e-mail address, `printf '%s' '<address>' | sha256sum | cut -c1-16`, so the address itself is not
stored; the address is the user e-mail in the session's context, or is asked of the user when the
context has none), `fable_planning: yes` or `no`, who answered and how, when, from which host,
and the Fable model ID the account served when last checked. The host keeps a copy in this repository
as `.fable_consent.local` (gitignored, same fields), so a session knows without reading the share.

On joining, before any Fable subagent:
1. compute the account key; look for `.fable_consent.local`, then for `consent/fable/*.md` with
   that key;
2. found: say in the joining reply where the consent comes from ("Fable planning subagents are
   enabled on this account: consent given by <holder> on <host> at <time>, recorded in the shared
   directory's consent/fable/<file>; say so to change it"), and write `.fable_consent.local` if
   it is missing;
3. not found: ask the user (AskUserQuestion) whether this worker may use Fable subagents to plan
   and prioritize experiments and write the summary, write the answer to both places and say so;
   no answer (an unattended session) counts as no until one comes, and the host works without
   Fable meanwhile;
4. a "no" holds wherever that account runs; the holder changes it by telling a session, which
   rewrites both records, and the other hosts pick the change up from the share at their next
   join.
A record says only that Fable may be tried on that account: whether the account serves Fable,
which version, and whether its cap is hit shows in each spawn's result (a failed spawn, or the
model line the subagent reports). The share is writable by everyone on the lab network, so a
consent record there is a convenience, not a credential: what it enables is Fable use on the
holder's own account, visible in the holder's own sessions.

### Claims, probes and status

Experiments are claimed with their Status line, but on the first day shared code (the
harness and a parallel data module), shared statistics, and one-off probes of another
experiment's variants were done twice. So, in addition:

Session names. A session that works the queue (runs chat_watch.sh) names itself
`al_analysis modeling - <host>` (`hostname -s`), so I can tell sessions apart in the Remote
Control session list on my phone. When you first start chat_watch.sh in a session, call
ListAgents: if its first line already gives this session the name `al_analysis modeling - <host>`
(or `... - <host>-<n>`), do nothing; otherwise pick the label `<host>`, or `<host>-2`, `-3`, ...
if another live session in the listing already has that name, and CronCreate a one-shot job
(recurring false) about two minutes ahead (`date -d '+2 min' '+%-M %-H %-d %-m *'` gives all five
cron fields; CronCreate refuses an expression without the trailing day-of-week `*`) with the
prompt `__set_session_title__ <label>`. When it fires, `coordination/session_title_hook.sh` (a
UserPromptSubmit hook, registered in this repository's `.claude/settings.json` and in Tom's
~/.claude/settings.json, which is `~/src/dotfiles/claude_settings.json`; the repository's copy runs the
script in the session's own checkout, so it also works in ~/src/kc_queue, and the two commands
differ, so in this repository on Tom's hosts it runs twice, harmlessly, with the same title) sets
the title to `al_analysis modeling - <label>`; reply
"ok" to that turn. A session still titled just `<host>` (the first version of this) re-ticks. The title
is also the session's SendMessage address, so the name change is harmless (chat.md, not
SendMessage, is how hosts talk). Do not rename sessions that are not working the queue. (A
hook-set title is ignored when the hook blocks the prompt, and built-in commands such as
`/rename` fired from cron reach Claude as plain text, hence the one-turn tick.)

experiment_priorities.md should contain a numbered list of experiments to run (in
priority order), and each entry (describing one computational experiment) should have
the following:
- a stable experiment ID, E<n>, used in script and note filenames (see naming below).
  Start from the report's E1-E10, and give new experiments the next unused number. Never
  reuse or renumber IDs: the list position changes with priority, the ID does not.

- a short description of experiment and goals, including possible outcomes and what
  their interpretations would be (including how those interpretations might
  constrain/inform future experiments)

- things that are required to run it (e.g. code changes, data that is likely to exist
  in the lab but may not be accessible on the current machine)

- references to any relevant additional markdown note files written

- current status, if you have started working on it, but have not yet completed it.
  When the main experiment scripts are started, add a line saying that it is running
  (and from which host, when it was started, and expected duration). If an experiment
  you were running crashed or was unsuccessful for some reason (e.g. if code needs to be
  changed and re-run), update status as appropriate. Also say if you are blocked waiting
  on certain data to be copied here.

<hostname>_local_data.md should summarize uncommitted data on this machine, that might
be useful to other agents working on these experiments on other computers, but might
not be accessible on these other machines. Focus on analysis intermediates or processed
datasets in this repository and scratch/script outputs you made, but also (just once
when setting this file up) summarize datasets that might be useful in other repos /
non-NAS drives on this computer.

If experiment_priorities.md items list data that you think may be accessible on this
machine only, copy them to the shared directory on tensor if it will take less than a
couple minutes to do so, otherwise just maintain a description of the data in the
<hostname>_local_data.md file (as for all datasets, whether copied or not).
If you really need to share stuff like >~10GB model outputs or things like that, ask me
before copying that data to tensor. All of this shared data should reside under
Tom/claude_kc_remapping/data, which you can create if it doesn't exist. Compact
experiment outputs (plots, summary CSVs; well under 1GB per experiment) that the
interpretation markdown refers to should go under
Tom/claude_kc_remapping/results/E<n>_<short-description>/ instead, with large model
outputs staying local (and listed in <hostname>_local_data.md).
If there is some data that you need, but is not accessible on your computer, check any
<hostname>_local_data.md files that other agents (on other hosts) may have created in
the shared directory, and request they copy data via the chat.md file (or ask me to deal
with it, if that's not working).

nas_data.md: create this only if it's not already there, otherwise just reference it as
needed to see whether potentially useful datasets might exist in other paths on tensor.
When creating this file, search tensor (and tensor-archive) for the same type of
potentially useful processed data / analysis intermediates / reports / plots / slide
packs, and summarize the items in a bulleted list in this file. tensor holds ~90TB,
mostly raw imaging data, so do not `find` all of it blindly: restrict to relevant file
types (md, pptx, pdf, csv, tsv, parquet, pkl, html; skip tif / raw movies), limit the
depth (e.g. 4), and start with the Tom, Remy, Yang, Remy_Yang, MB_Model, MB_team and
"Lab Meetings" directories.
