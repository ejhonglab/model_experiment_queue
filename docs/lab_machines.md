# Lab members' machines

The owner's setup and Tom's approval of a machine's keys, the deploy keys' limits, and publishing for those machines.
CLAUDE.md keeps the rules for sessions on those machines and the checks Tom's hosts make after each pull.

Moved word for word from CLAUDE.md on 2026-12-07 (CLAUDE.md at e36e666). In the text, "this file", "above" and
"below" refer to CLAUDE.md as it stood then. The sections it names are now in CLAUDE.md or in the docs/ file that
CLAUDE.md's table under "About this file and docs/" gives. Where CLAUDE.md summarizes a rule that is here in full, this
text holds.

## Lab members' machines

Lab members can run queue sessions on their own machines, with their own Claude accounts
(README.md in this repository has the steps for the machine's owner and for Tom). The owners only set
the machine up; the work is done by their Claude sessions, which follow these instructions as
sessions on Tom's hosts do. Once per machine:
1. `git clone https://github.com/ejhonglab/model_experiment_queue ~/src/kc_queue/model_experiment_queue`,
   then run `~/src/kc_queue/model_experiment_queue/coordination/join_queue.sh`. The queue
   gets a tree of its own, ~/src/kc_queue, so that nothing already on the machine (the owner's
   checkouts in ~/src, their Python environments) is used or changed. The script restarts itself
   in a clean environment (so an active conda environment or venv changes nothing), installs the
   system packages it lacks with sudo apt install after showing the commands and asking (Python
   3.14 with its headers and venv module, from the deadsnakes PPA on Ubuntu releases that do not
   package it, a C++ compiler, git, ssh, curl), offers to install Claude Code if it is missing
   (Anthropic's installer, no sudo), clones al_analysis, olfsysm and hong2p into ~/src/kc_queue, asks for a git name and email if none are set (queue
   sessions commit, so it exits if they are declined), makes a new venv,
   ~/src/kc_queue/model_experiment_queue/venv, from a system Python with those three installed editable (it
   never uses or changes a venv it did not make), makes an SSH deploy key for each repository the
   machine cannot already push to (only pushes use it: fetches stay anonymous HTTPS, and the
   machine's own GitHub logins and other repositories are untouched), puts the public keys in push_keys/<host>/ in the shared directory, checks that the
   experiment inputs load and a model fit runs, and prints the keys' fingerprints, each hash on a
   line of its own (`--full-tests` also runs this repository's tests and the QUICK=1 suites of
   olfsysm and al_analysis, which took about 2.5 h on hal). A machine that joined before the queue had a
   repository of its own (2026-11-11; its folder was ~/src/kc_queue/al_analysis/scripts/
   claude_pair_remapping_experiments) does the same, with its sessions stopped first: the script
   moves that folder's outputs/, from_yang/ and .fable_consent.local into the new checkout and makes
   one new key, for model_experiment_queue, which Tom approves as below.
2. The owner sends Tom the fingerprints (by Slack, email or in person, not through the shared
   directory) and Tom runs `coordination/approve_push_keys.sh <host>` on one of his hosts, which adds them as
   write-enabled deploy keys once he confirms (it prints the fingerprints the same way, to match
   by eye); join_queue.sh offers to wait for this, checking every minute, and `coordination/join_queue.sh
   --check` on the machine shows whether each checkout can push. `coordination/approve_push_keys.sh --list` lists the keys added so far and
   the hosts waiting, and `--revoke <host>` removes a host's keys.
3. Queue sessions start in this repository (`cd ~/src/kc_queue/model_experiment_queue && claude`),
   since Claude Code reads `.claude/settings.json` (the session-title,
   queue-monitor and queue-tree hooks) only from the folder a session starts in; accept its
   workspace-trust prompt. Start them on Opus >=5.5 at xhigh effort (or a smaller model for a
   run-only host), not on Fable; the first session on a machine also runs the Fable-consent step
   ("Fable consent" under "Permissions by model and effort") and tells the owner where its
   account's consent record comes from, or asks.

- Queue sessions work only in ~/src/kc_queue: its model_experiment_queue, al_analysis, olfsysm and
  hong2p, and the venv ~/src/kc_queue/model_experiment_queue/venv (call it by its path, as
  ./venv/bin/... from that model_experiment_queue). Nothing else under ~/src may be changed,
  built, installed from or run: those checkouts and environments are the owner's. Where these
  instructions or older notes say ~/src/model_experiment_queue, ~/src/al_analysis, ~/src/olfsysm or
  ~/src/hong2p, read the copies in ~/src/kc_queue. At session start (and after
  compaction) queue_session_hook.sh puts the venv first on every shell command's PATH, removes an
  active conda environment's settings, and says this in the session's context (and each
  subagent's); queue_guard.py refuses edits and shell commands that name other paths in ~/src.
- A deploy key pushes to its one repository only, and there it can only add commits to the
  default branch: the default branches refuse force pushes and deletions from everyone, creating,
  updating or deleting any other branch or any tag is refused to everyone but the repositories'
  admins, and Actions runs get a read-only token (github_rules.sh, which Tom runs, sets and
  checks this). If a push fails, run `coordination/join_queue.sh --check`; a revoked key is for Tom to sort
  out.
- Sessions on these machines publish no artifacts at all (a publish from them lands in the machine
  owner's claude.ai account, not Tom's). They build every page they are responsible for (an
  experiment's page, a note's page) with md_to_artifact.py as usual, save it with
  `reports/save_report_copy.py <index.html> <name> pending` (the README row's URL column reads "pending"
  until a session on one of Tom's hosts fills it), write "pending (to be published from one of
  Tom's hosts)" wherever the scheme records the artifact URL, and post "For one of Tom's hosts:
  publish reports/<name>.html (markdown <path>)" in chat.md. A session on one of Tom's hosts then
  publishes it into Tom's account, writes the URL into the markdown, rebuilds and republishes the
  page, runs save_report_copy.py with the URL, and puts the URL where the scheme asks for it (the
  experiment markdown, the Completed entry, the add_to_reports README). The summary page and the
  report page are not artifacts ("Report copies" below): any host, a lab member's included, rebuilds
  them after pushing its change to `reports/summary_template.md` or the report markdown and saves
  them to reports/ with save_report_copy.py; no request to Tom's hosts is needed.
