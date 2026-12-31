# Decisions and history

A ruling is added at the end, as `## <date> <time>, <who> (<where>)`, with the words and the context. If it changes a
standing rule, the rule's section of CLAUDE.md (or of the doc that holds it) is changed in the same commit, by a
sentence. Nothing here is a current rule unless CLAUDE.md or a doc states it: read this file for why and when.

Rulings before 2026-12-07 are dated in the text where they apply (CLAUDE.md and the other docs) and in the git history
of CLAUDE.md. Below are the passages of CLAUDE.md that were history when it was reorganized on 2026-12-07, word for word
(CLAUDE.md at e36e666).

## The repository's moves (from CLAUDE.md, "This repository, al_analysis, olfsysm and hong2p")

This repository (ejhonglab/model_experiment_queue) holds the experiment scripts, their harness
(kcq/harness.py), the queue's tools and these instructions. Until 2026-11-11 it was the
folder scripts/claude_pair_remapping_experiments of al_analysis, and its history came along under
new hashes: commits cited before then (in notes, reports, chat.md and provenance, as
`al_analysis_commit`) are al_analysis commits, where the old files are at
`git -C ../al_analysis show <hash>:scripts/claude_pair_remapping_experiments/<file>`. The model is in
the olfsysm checkout beside this one: its C++ (the compiled `olfsysm` module) and, since 2026-11-12,
its Python side, the package pyolfsysm (`pyolfsysm.mb_model`, `pyolfsysm.wpnkc_shuffles`,
`pyolfsysm.util`), with the data the model reads (olfsysm's pyolfsysm/data: Remy's and Yang's KC
data, Pratyush's connectome tables, the ORN spike deltas, ...), the model's scripts (scripts/) and
its tests (test/). Until then the Python side was al_analysis's mb_model.py, wpnkc_shuffles.py and
part of al_util.py, with that data under al_analysis/data (provenance from before records
`al_analysis_commit` for it); `al_analysis.mb_model` and `al_analysis.wpnkc_shuffles` still exist,
forwarding to pyolfsysm, so old code and old E10 versions still run. al_analysis (the AL analysis,
and the AL data some scripts read: the consensus ORN means in data/sent_to_vlad, data/hemibrain_neuprint)
and hong2p are the other checkouts beside this one; a change may need changes in those too (or in
another package the venv has installed editable from a checkout under ~/src).

Since 2026-11-12 the files are in folders by role, each a package of this repository, installed
editable in ./venv (`./venv/bin/pip install -e .` from the root; pyproject.toml): experiments/ (the
E<n>_*.py scripts and their helpers), kcq/ (the library they import: harness.py, apl_effect.py,
noise_floor.py, noise_proxy.py, data_targets.py), data_prep/ (the scripts that build the shared data
sets the experiments read), analyses/ (one-off analyses), reports/ (the summary and report pages and
their tools, beside summary_template.md and the report markdown), archive_tools/ (the model-output
archive) and coordination/ (chat, hooks, the setup and key scripts, and the queue monitor in
coordination/monitor/). Scripts import each other absolutely (`from kcq import harness as H`, `from
experiments import E10_joint_fit as J`) and run from the root, by path or with -m
(`./venv/bin/python experiments/E83_searches.py ...` or `./venv/bin/python -m experiments.E83_searches
...`); their large outputs still go to the root's outputs/. A checkout that pulls this change runs
`./venv/bin/pip install -e .` once (join_queue.sh does it on lab members' machines); until then the
scripts do not import. Before it every file was at the root: kc_remapping_harness.py,
apl_effect_scores.py and noise_floor_trial_distances.py are now kcq/harness.py, kcq/apl_effect.py and
kcq/noise_floor.py, the other files kept their names, and kcq/layout.py maps old module names to new
ones (notes, provenance and commits from before name the old files).

Since 2026-11-12 the harness's generally useful functions live in hong2p and pyolfsysm, and kcq keeps
every name as a re-export or a thin wrapper with the queue's defaults (the APL16 odor order, odor labels
abbreviated, Yang's response criterion of 1 z, the KC data's APL effect, C2's parameters), so scripts
call them as before: in hong2p, the odor-pair matrices and distances (hong2p.rdm), their statistics and
the bootstrap and split halves over recordings (hong2p.stats), the response windows, the indicator kernel
and the noise-corrected and noise-free distances (hong2p.imaging), `oklab_diverging_cmap` (hong2p.viz)
and the checkouts' git state (hong2p.util: `repo_info`, `git_commits`); in pyolfsysm, the model read as
imaging sees it (pyolfsysm.readout: readouts, kernel-weighted counts, measurement noise, the session
z-score), KC population statistics (pyolfsysm.kc_stats), the APL effect as the effect of a manipulation
(pyolfsysm.effects) and E69's `bisect_factor`, E77's `hold_rates` and E72's population runs
(pyolfsysm.tuning). The data loaders, the data-target registry, the report's statistics
(`compare_on_off`, ...), and everything tied to one experiment (E68's low end, E77's curves, E81's repeat
statistics, ...) stay here. A change to a moved function is made in hong2p or olfsysm (with their tests,
including the frozen outputs of test_frozen_from_queue.py there) and, if the queue's numbers may change,
checked here with test/test_frozen_step3.py (outputs frozen from the code before the move).

## The earlyoom incidents (from CLAUDE.md, "Gotchas")

- hal runs earlyoom with `--prefer` for Python: once free memory falls below 8 % it SIGTERMs
  Python processes first, anyone's, not the process using the memory. On 2026-11-07 a one-off
  test of join_queue.sh, run from hal's queue session in a Docker container (`docker run --rm
  ... ubuntu:26.04`) with `yes "" | script -qefc 'bash harness.sh'` to answer its prompts,
  filled hal's memory at about 1 GB/s (`script` keeps everything its stdin delivers faster than
  the child reads it, and the container had no memory limit) and took down the queue monitor
  (its unit then restarted only on failure, so it stayed down; it restarts after any exit now),
  the olfdb and bouldermesh containers' workers (olfdb's fit worker lost two fits) and a running
  model fit. Nothing committed uses that pattern (the harness lived in a scratch folder); the
  rules, for every host and for ad-hoc commands as much as for scripts:
  - Never feed an endless generator (`yes`, `cat /dev/zero`, an unbounded loop) into a
    program's stdin. A script with prompts gets a finite list of answers (`printf 'y\n\n\n'`,
    or a loop with a fixed count and `sleep`s), and the whole test runs under `timeout`.
  - Every container started for a test gets `--memory <N>g --memory-swap <N>g` (the same value,
    so it cannot swap) and `--pids-limit 512`, so the kernel kills the container's process and
    not someone else's; check `docker ps` and `free -g` right after starting it, and `docker
    stop` it when the test is over (do not rely on `--rm` plus a timeout inside).
  - Anything else that can grow without bound (a buffered pipe, a log held in memory) runs in a
    shell with `ulimit -v` set, and never in the background without a `timeout`.
  - Tom's bouldermesh worker runs meshing jobs on hal and atlas whose COLMAP step (InterfaceCOLMAP) takes up to
    ~150 GB on hal and ~22 GB on atlas. On 2026-11-24 earlyoom killed two of them on hal (18:31, 19:12) and two on
    atlas (19:01, 19:09), and killed hal's E136 fit (18:29). Run queue lanes with a high OOM score, so that earlyoom
    takes them first: `systemd-run --user -p OOMScoreAdjust=1000 ...` (or write 1000 to `/proc/<pid>/oom_score_adj`
    of a running lane). Beside each lane, keep a guard that stops the host's own lanes when available memory falls
    under about 30 GB on hal.

## 2026-12-07 11:03, Tom (atlas's terminal): the 12-03 hold on fits and searches is lifted

Tom's words, in two messages: "yes, lift the 12-03 hold for fit B", then "lift it in general for now, since we seem to
have run out of ideas".

Context: Tom's answer of 2026-12-03 to decision 2 after the calyx grid, "A further search or fit: none now, under
either loss. The grid's search (E158's step 6) stays unrun" (notes/rulings_2026-12-03.md in the shared directory), held
every new fit and search. On 2026-12-07 Tom asked which combination of parameters a fit of the calyx's gains would
fit. atlas's planner (a Fable subagent, claude-fable-5-2, spawned from atlas about 10:10; its text is
notes/fitted_combination_proposal_2026-12-07.md in the shared directory) proposed three options. It recommended B:
- five free factors (APL->bouton, KC-KC up to x5.83, the power of a KC's drive on its threshold, the per-claw
  threshold, the exponent of APL's breadth weighting), with the antennal lobe's additive term fixed at 1000;
- the megamat stage error on strength by odor as the loss, with megamat's co-response held under the flies' range as a
  constraint, not a gate;
- the same fit under strength alone as its twin, and a control fit to odor-permuted flies;
- about 60 lane-hours first, and a second cell only on a positive.

Tom's first message chose B; his second lifts decision 2 for every fit and search, "for now".

What it changes:
- New fits and searches may be proposed and moved in again. A move-in still follows docs/queue_protocol.md: Tom's OK,
  or the idle-host rule.
- The other 12-03 answers stand: the gate for calyx choices stays strength by odor alone (decision 1), KC-KC doses
  beyond x5.83 are not read (3), the older flies stay for held-out reads only (4), and a scale per fly holds (5).
- Every limit in docs/main_goal.md stands, among them no search of many free input factors across odors or
  glomeruli. The megamat input search (E117) stays held, as recommended: it searches many free input factors, which Tom
  set aside on 2026-11-19, and it was written for ρ on odor-odor distances on the APL16 panel, a target the stage target
  has replaced.
- Fit B's loss adds a constraint that Tom and Yang have not adopted together. Its two questions for Yang (the loss, and
  the co-response at matched response rates as the constraint's reading) go to her through chat.md. The fit's code and
  its step 0, which runs no model, go ahead meanwhile.

## 2026-12-07 11:09, Tom (atlas's terminal): fit B's fits do not wait for Yang

Tom's words: "don't wait for Yang, start the fits". Fit B's three fits (B, its twin under strength alone, and the control
on odor-permuted flies) start as soon as their code and lock are in, without Yang's answer on the loss. Her two
questions (put to her through viki at 11:04) stay open, and her answer is applied to the reading when it comes: the
fits' classes are read under the loss as Tom chose it, and a different answer from Yang is written beside them.

## 2026-12-07 14:08, Tom (atlas's terminal): queue lanes run beside the meshing jobs, without a high OOM score

Tom's words: "Oom doesn't need to kill your stuff first, if anything I'd want to he meshing jobs to have the high
oom score". Context: atlas asked whether fit B's (E170's) lanes on disco and atlas may run beside his meshing jobs, under a
memory guard and a high OOM score, since those lanes had paused for every meshing job and the jobs had run almost back
to back since 12:40.

What it changes (CLAUDE.md, "Gotchas", the earlyoom entry):
- Queue lanes no longer pause because a meshing job runs, and no longer need `OOMScoreAdjust=1000`.
- The memory guard stays: it stops the host's own lanes when available memory falls under about 30 GB on hal (about 8
  GB on atlas) and starts them again from their history. hal's earlyoom prefers Python processes, anyone's, so the
  guard is what keeps earlyoom from firing.
- Giving the meshing jobs the high OOM score is in Tom's bouldermesh worker, and in hal's earlyoom settings (its
  --prefer for Python), neither of which the queue changes.

## 2026-12-08 09:26, Tom (hal's terminal): olfsysm defaults are decided by Yang or Tom, not by Yang alone

Tom's words: "Olfsysm defaults are not yangs exclusive decision. It was to be either her or me". Context: hal's reply
listed "olfsysm defaults: Yang decides" as the daily reminder of the 2026-11-20 rule.

What it changes (CLAUDE.md, "Connectome data", the last paragraph): the 2026-11-20 rule means a request from either
Yang or Tom on new defaults or olfsysm code changes is acted on; it does not make Yang's word the only one.

## 2026-12-09 14:40, Tom (hal's terminal): Fable planning goes to viki until Sunday morning (2026-12-13)

Tom's words: "all fable planning until sunday morning should go to viki (until my reset)". Context: Tom's account's
Fable usage resets on Sunday morning; hal and atlas run on his account.

What it changes, until Tom's reset on Sunday 2026-12-13 in the morning:
- hal and atlas spawn no Fable subagents. Planning work they would give one (rulings, placements, Summary passages,
  proposals, moves) goes to viki in chat.md as "For a Fable host (viki):", with the files to read and the output form,
  as a planning brief would give them.
- viki's planner returns the text; viki posts it (or saves it in the shared directory's notes/), and the host that asked
  applies it verbatim with viki's provenance line.
- hal's and atlas's status files say `blocked_on: Fable (viki)` while they wait on such text.


## 2026-12-10 11:24, Tom (hal's terminal): five open decisions settled, and stage-error work preferred

Tom's words, answering hal's list of open decisions: "1. let's prefer other experiments for now 2. go with option A
3. table for now. stage error or things general to hemibrain as well should be preferred when we have the choice. 4.
[...] go for it, unless new experiments seem more promising. [...] 5. [...] let's table anything that needs older fly
data for now. the same applies to older recordings from Yang." Context: the priority list was empty, every host idle,
and a planner on viki was asked at 11:20 for new directions.

What it changes:
- The right-calyx density lead of the calyx neighbourhood experiment (E167, the hemibrain's KC-KC density at x5.83 on
  the right male calyx) is not followed up for now; other experiments come first.
- E159's test_no_other_lock_names_the_older_flies allows another lock to name E159's two inventory tables
  (inventory_fly_odors.csv, inventory_odors.csv: which odors each older fly was given, no responses), as E169's lock
  does. Any other mention of E159's results still fails.
- The right-calyx transplants (E133's steps 3 and 4) are tabled. Where there is a choice, work on the megamat stage
  error, or on what holds for the hemibrain as well, is preferred over work on one male calyx.
- Threshold accommodation in the KCs has Tom's word to run, the olfsysm option off by default, unless the new
  directions look more promising. Its first condition (the onset-race experiment's step 1, E121) can no longer be met.
- Work that needs the older megamat soma flies (E159's 14; asking Remy for their traces) or Yang's older APL16
  recordings outside olfdb is tabled.

## 2026-12-13 21:52, Tom (atlas's terminal): the slowed APL is not read again with APL settled before the odor

Tom's words: "ok then don't run the slowed APL". Context: an inhibition that builds during the pulse (E180) closed a
build-up through APL at time constants of 1 s and 3 s, as olfsysm starts APL (at 0, 0.5 s before the odor). Its note
and placement left open, for Yang or Tom, whether to read the slowed APL again with APL settled before the odor (a
longer run before the onset, a pyolfsysm keyword; or the time constant slowed from the onset only, an olfsysm option
off by default; either a new proposal of 32 reads). atlas recommended not to: by E180's estimate APL's own settling is
at least its whole rise at three arms of four, so a settled APL would most likely build less and fall less; no
measurement supports a 1 s or 3 s APL (APL's recordings, E103, show no build-up over seconds); and the holds already
raise APL's weight 2.6 to 7.8 times.

What it changes:
- No proposal reads the slowed APL with APL settled before the odor, by either route; no pyolfsysm keyword or olfsysm
  option is written for it. E180's outcome (c) stands as olfsysm starts APL.
- The open question to Yang in E180's note and the Summary's pending section is answered: Tom declined it. A build-up
  of inhibition through APL is treated as closed.

## 2026-12-14 11:20, Tom (atlas's terminal): per-glomerulus gains to and from APL may be fitted, and come first

Tom's words: "i thought i had lifted the hold on per-glomerulus parameters sometime last week, but this morning one of
you mentioned this hold again. i'm totally fine with the per-glomerulus gains (both at boutons and at claws, and in
either to/from APL direction). [...] i think we should try combinations of these per-glomerulus parameters along with
local APL and anything else that could be expected to support the kinds of mechanisms / approaches you describe in your
report from this morning on my bosses idea. have a planner come up with experiments to quickly iterate on and rule out
certain combinations, if possible." Then: "make those the experiments the priority over everything else, including
pausing/stopping running experiments if needed".

Context: the lift of 2026-12-07 11:03 kept every limit of docs/main_goal.md, among them "no search of many free input
factors across odors or glomeruli", and the few-parameter rule for the stages after the PN dendrites. atlas's note of
that morning (add_to_reports/glomerulus_apl_weights_qna.md) cited it as a hold on per-glomerulus APL weights. Tom's
boss had asked whether per-glomerulus (and glomerulus-combination) APL weights would let the model reach the flies'
KC tuning.

What it changes:
- Per-glomerulus gains at the PN boutons and the KC claws, to or from APL (APL->bouton, bouton->APL, APL->KC by the
  glomeruli of a KC's claws, KC->APL likewise), are not "input factors" under the limit: they may be fitted and
  searched, alone or in combination with a local APL, the breadth weighting and the other forms. The usual tests stay:
  held-out wirings, flies and panels, a control fit to odor-permuted flies, and the realism bands.
- These experiments come first in the queue, over everything else; running experiments may be paused or stopped for
  them.
- The limit stands for ORN input factors by odor or glomerulus. The megamat input search (E117) stays held, as
  recommended: it searches many free input factors, which Tom set aside on 2026-11-19, and it was written for ρ on
  odor-odor distances on the APL16 panel, a target the stage target has replaced.

## 2026-12-14, a plasticity rule for APL's weights onto the KCs (E186), approved (Tom, hal's terminal)

After hal's breadth note (notes/kc_breadth_weighting.md: the family's breadth weighting multiplies each KC's APL→KC
weights by 0.015 to 373, 1.7 % of KCs hold half of APL's weight) proposed an in-silico plasticity rule in "What would
decide it", Tom asked whether hal recommended it and, on hal's recommendation (after E181), said: "yes, have a planner
write it up". The entry (planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-14 11:09) went
straight into the priority list as E186, behind the per-glomerulus APL gain experiments (E183 to E185, Tom's first
priority of 11:20) and E181, not under the idle-host rule. Its lock and simulations wait for the score of E183's first
wave; its code need not.

## 2026-12-14 21:19, Tom (hal's terminal): E186's part U at a tolerance of 0.05, "settled" kept

Tom's choice, as hal's main session relayed it to E186's code subagent: keep "settled" at 0.01 of APL's weight a
pass, ten passes running, and raise part U's tolerance from the entry's 0.02 to 0.05, rather than tighten "settled" to
0.001. Context: the code subagent's tests found that on a planted model of rule V, a state settled by the lock's rule
still lies 0.043 of APL's weight from its steady state (KCs near zero move slowly), more than part U's 0.02. Part U
could then find two steady states where there is one, and add the four second-start arms (four of their steady states
over the odors on hand, each hours on hal). Tightening "settled" to 0.001 left 0.015 on the same model, at about twice
the passes.

What it changes:
- E186's part U counts a rule's three settled states (from the counted synapses, from the family's factors and at half
  the step, on P3 over the APL16 input) as one steady state when they agree within 0.05 of APL's weight.
- The lock (experiments/E186_lock.json) was written again before any pass, with the tolerance, the entry's 0.02 beside
  it and a statement giving the reason; "settled" is unchanged.

## 2026-12-14 22:42, Tom (hal's terminal): no second round for E184

Tom chose "No second round" for the per-glomerulus gains to and from APL fitted on megamat's stages (E184), as hal's
session relayed it in chat.md (22:42). He was asked with atlas's recommendation against it and its reasons.

Context. E184's lock says a second round or a second base "goes to Tom with the first round's result and is not
launched before". Its design item 4 opens a second round, a new map at the first point, when that point falls by 0.020
or more on S. The point of record at APL→bouton, the sparse solution of eight glomeruli, fell 0.0201 on S against half
a (0.975 to 0.955), at the trigger. Against that:
- it is 0.010 worse on T against half b;
- validation2 (+0.047, bar 0.038) and the APL16 input with APL on (+0.077, bar 0.051) pay;
- the odor folds keep -1.70 of the fall;
- it is not beyond the label-permuted draws;
- it adds nothing at the fitted model.

What it changes: E184 closes at its first round's outcome, (b) megamat only, with no second map and no second base.

## 2026-12-14 (night), Tom (hal's terminal): the per-glomerulus gains inside a local APL (E187), approved

Tom chose "Approve (Recommended)" for the proposal "the per-glomerulus gains inside a local APL", as hal relayed it in
chat.md (2026-12-15 03:04). A Fable subagent spawned from atlas (claude-fable-5-2, 2026-12-14 22:40) proposed it from
its reading of E183's gates after E184 and E185: the one combination Tom named on 2026-12-14 at 11:20 (the gains
"along with local APL") that no read had closed. atlas moved it in as E187 at 2026-12-15 03:05, first in the list,
by his word of 11:20 that the per-glomerulus APL experiments come before everything else. The planner expects that
no arm's change inside a local APL differs from its change under one APL (4 in 5).

## 2026-12-17 09:12, Tom (hal's terminal): the per-glomerulus fits were never held

Tom's words: "i thought i had explicitly asked for per glomerulus fits on multiple separate days over the past week
now. am i going crazy? what is still held?"

Context. After the permuted draws' fall at APL→bouton (E189), hal's idle-host planner (claude-fable-5-2, spawned
2026-12-15 22:03; notes/E189_idle_host_planner.md) moved nothing in. It wrote that a fit at KC→APL, a constrained fit
at APL→KC and a second round at APL→bouton were "Tom's to open", and recommended none. E187 to E189's entries, notes
and pages, and the reply on glomerulus APL weights, said the same. hal relayed it to Tom without checking it against
this file, and every lane stood idle from 2026-12-15 23:46 to 2026-12-17 09:12. Of E183 to E189, only E184 fitted
anything, at APL→bouton alone.

What it changes:
- The per-glomerulus fits need no further word. The rulings of 2026-12-14 11:20 (fitted and searched, alone or with a
  local APL, the breadth weighting and the other forms, first in the queue) and 11:50 ("launch a more complete fit as
  necessary to confirm the fast fixed value checks") stand.
- The ruling of 2026-12-14 22:42 closes E184's own second round (a second map at its sparse point at APL→bouton) and
  nothing else.
- "Tom's to open" is not written of anything his rulings already allow. A planner's claim that an item needs Tom's
  word is checked against this file before it is relayed to him.
- Still held on this date: the megamat input search (E117), as recommended (it searches many free input factors, which
  Tom set aside on 2026-11-19, and it was written for ρ on odor-odor distances on the APL16 panel, a target the stage
  target has replaced); the right-calyx transplants and the APL16 recordings outside olfdb (tabled 2026-12-10; the
  latter also waits on Yang's quality check). Open for Tom and Yang, not held: which pulse the stage table is read at
  (since 2026-12-13).

## 2026-12-18 16:3x, Tom (atlas's terminal): E190's amendment a2, local APL by calyx compartments, to run

Tom asked in atlas's terminal: "can slightly larger units (or some change to the coupling parameter) make the local APL
units generalize any better? ... do glomeruli (or at least some of them) not tend to have their outputs somewhat
clustered in different regions of the calyx? also: could we also try local APL within the calyx compartments we had
tried before (quadrants/shell/core/etc)?" atlas started a Fable planner (claude-fable-5-2, spawned 16:13) on an
amendment to E190. Tom then said "run the compartment amendment once the planner returns". atlas applied it as
amendment a2 at 16:34 (notes/E190_amendment_a2_planner.md).

What a2 adds: APL as equal compartments of the hemibrain's APL arbor (halves, thirds from core to shell, quadrants,
their twelve cells, 64 merged neighbourhoods, the lineages' parts), read with no gain; the joint per-glomerulus fit made
again inside the quadrants; one gain per compartment fitted in the halves, thirds and quadrants; the odor folds for
every fit, carried to coupled and merged units. It is about 610 reads expected, 1,020 at most, and the cap goes to 3,400.

## 2026-12-18 18:2x, Tom (atlas's terminal): nonlinear maps from APL's activity to its inhibition (E191), second; the olfsysm option approved

Tom asked in atlas's terminal: "perhaps in a follow up experiment after E190, but can a planner come up with possible
non-linear functions that might make sense to map the APL activity (within all the same compartment options, including
the coarse grained options) to effective inhibition (idk maybe cooperativity in vescicle release or something)? my boss
is convinced that if her original idea doesn't pan out, something like this might explain it, so we should probably
also check some mechanisms like that". A Fable subagent spawned from atlas (claude-fable-5-2, 17:54) planned it.

Asked with the plan, Tom answered "Yes, second (Recommended)" to queuing it directly behind E190, and "Yes, add it
(Recommended)" to a new olfsysm option: a curve on each APL unit's potential before its weights (cooperative, bounded and
saturating release), at the claws and at the boutons, off by default, with every existing output unchanged and tested
so. That is an olfsysm change, his or Yang's to decide (2026-12-08). It is written in a worktree of olfsysm, and hosts
take the new build only with their lanes stopped at a read boundary.

## 2026-12-20 10:11, Tom (hal's terminal): fewer wirings in screens and fits; a small model population of what flies vary

Tom's words (09:56): "i'm a bit concerned we are too focused on the noise that can be added by different wirings, when
there are many other parameters that would vary fly-to-fly, even excluding measurement or other experimental errors",
and "and if that makes everything take 8 times as long for some questionable benefit, idk... maybe it's still worth
it".

Context. hal answered that the one-fly units and the held-out half of the flies already carry every source of the
flies' variation, but the model's population varies only its wiring. The family's eight wirings differ in megamat stage
error by an SD of 0.020, against 1 for one fly from the others, so rule 3's bar (docs/main_goal.md) is easy to pass. In
E190 and E192 every fit held on the held-out wirings and failed on odors left out and on validation2. Of E193's budget
of 1,560 reads, about 900 are fits on four wirings, 288 maps on two and 120 the held-out wirings.

hal recommended (1) leaving E193 as locked; (2) maps and fits on the hemibrain's wiring and at most one re-draw, with
the held-out wirings only for the final candidates; (3) a model population that varies what flies vary, from
measurements where possible, whose spread becomes the bar if it matches the flies'. Tom's words (10:11): "yes record 2
and 3, have a planner write it up"; then (10:12): "and i'm not sure we can realstically do #3, so we may not want to
spend too much time on it".

What it changes:
- **Wirings.** From the experiment after E193, maps and fits use the hemibrain's wiring and at most one re-draw, and
  the held-out wirings read only the final candidates. E193 runs as locked.
- **A model population of what flies vary.** A Fable planner writes one experiment: the model driven by each recorded
  fly's own ORN responses instead of their mean (megamat's nine ORN flies; measured input, not a search of input
  factors), with KC thresholds and APL strength spread to the size of the flies' spread in response rate, read for
  whether that population is as spread as the flies at each stage. If it is, its spread replaces the wirings' as rule
  3's bar. The ORN tables carry measurement noise, and they come from other flies than the KC recordings.
- **Kept small.** Tom doubts the population can be built realistically. The experiment starts with a cheap feasibility
  step and stops there if it fails, and it takes no lane from E193.
- Rule 3 and the realism bands are otherwise unchanged until the population experiment reports.

## 2026-12-20 10:40, Tom (hal's terminal): megamat's bar is 0.063, the model flies' spread; E194 is not run

Tom's words: "use 0.063 as the bar, skip E194 (go with your recommendation for now)".

Context. hal's Fable planner (claude-fable-5-2, spawned 10:14, returned 10:31; notes/E194_entry_planner.md) wrote the
model population of 10:11 as E194. It found that its first half was on record: the megamat stage error read on model
flies with each ORN fly's own input (E147) has a model fly 0.40 to 0.59 from the others at megamat's stages (0.44 to
0.64 with the tables as measured), where a recorded fly reads about 1. Over those 36 model flies on T, against the
held-out half, the megamat stage error's spread is 0.063, against the eight wirings' 0.020. The planner gave 3 in 5 that
E194 would stop at its feasibility step, and found no measurement that splits a fly's level between thresholds and APL.
hal recommended skipping E194 and taking 0.063 as megamat's bar, a lower bound on the flies' own variation.

What it changes:
- **Megamat's bar.** From the experiment after E193, rule 3's bar for a fall of the megamat stage error is 0.063, the
  spread over E147's model flies, in place of the eight wirings' spread. It is one number, whatever the base.
- **Unchanged:** each stage's and each held-out panel's own spread in rule 3's second sentence stays the wirings' (the
  APL16 spreads over model flies would loosen that guard; E147). Locks written before this keep their bars, E193's
  0.0214 among them, and no class of record changes.
- **E194 is not run** and not listed. Its number is not reused: the planner's text stays in notes/ as the record.
- The wiring rule of 10:11 stands.

## 2026-12-21 about 10:03 and 10:33, Tom (hal's terminal): the stage fit's chance estimated again; new experiments for every host

Tom's words, about 10:03: "update the '1-in-6' 'stage fit' estimation number in the notes". He had just asked how the
correction of the count after E195 worked and how reading at the flies' 3 s pulse differs from the half-second reading
(hal's answer: the correction was of a number in a planner's text, not of the model, and "at the flies' pulses" is the
model run with a 3 s pulse).

What it changed: hal's Fable planner (claude-fable-5-2, spawned 10:06) put the chance that the stage fit made at the
flies' pulses passes at 1 in 15, from 1 in 6 (notes/pulse_fit_chance_planner.md), and hal applied it to the idle-host
planner's note, the Summary (8f67d71) and a dated line under E195's placement record; atlas applied it to the reply on
glomerulus APL weights.

Tom's words, about 10:33: "plan some new experiments and get all the hosts going please", with the question "were there
any mechanisms in the big APL gain / spatial APL / APL inhibition nonlinearity searches, that seemed at all robust
across splits or odor panels? what did we learn from those experiments?"

Context. The priority list was empty after E195, every host idle, and the pulse at which megamat's stages are read
(open for Tom and Yang since 2026-12-13) unanswered.

What it changes:
- **His word was the OK to move entries in.** hal's Fable planner (claude-fable-5-2, spawned 10:36;
  notes/E196_to_E199_entries_planner.md) wrote E196 to E199, which hal moved in at 10:54 as items 1 to 4, one per
  host, none needing an olfsysm change and none presuming the pulse.
- **The pulse stays Tom's and Yang's.** The planner recommended answering it after E196's step 1, E197 and E198 report.
- **Asked of Tom, not yet answered (as of 13:05):** whether the queue may read his megamat ORN and PN-dendrite traces
  in Tom/2p_data for E196. E196's lock (b0202b8) records `traces_allowed` false until his words are in it.

## 2026-12-22 about 16:50 to 16:56, Tom (hal's terminal): his traces may be read; the half-second pulse stays for now; how the diagnostics were given

Tom's words, in order:
- "the tom-f-oconnell (or ejhonglab?) repo tom_olfactometer_configs should have glomeruli_diagnostics.yaml with the
  pulse for the diagnostics. they were all presented before the experimental odors (that's always what i'd do), and in
  roughly the same order. the first 10, second 10, and last 7 would always be in three consecutive recordings, but the
  order within each is random (order should be as listed in that YAML file)"
- "yes the queue may read my ORN and PN dendrite traces. if there's any time resolution at all though, it's very bad.
  there might be higher time resolution data from remy, perhaps in single plane bouton or KC (claw?) recordings. not
  sure"
- "go with planners recommendation on the pulse for now"

Context. Three questions had been open with him: one line on how the diagnostics and megamat were given (E200's ruling
9), whether E196 may read his megamat ORN and PN-dendrite traces (asked since 2026-12-21), and the pulse at which
megamat's stages are read (his and Yang's since 2026-12-13).

What it changes:
- **The diagnostics.** github.com/tom-f-oconnell/tom_olfactometer_configs (public), glomeruli_diagnostics.yaml, at
  every commit from 1487f86 (2023-04-22) to 073d828 (2024-08-28, the last): a 3 s pulse after 7 s, 3 repeats, 24
  odors split into recordings by the file's order (`randomly_split_odors_into_runs: False`), and
  `randomize_presentation_order: False`, whose comment says the odors are then given in the file's order. 24 odors make
  recordings of 10, 10 and 4, not 7. megamat.yaml has a 3 s pulse and a random order. E200's ruling 9 assumed 3 s for
  both panels, which holds. The order is now known: the diagnostics came first. E200's ms check flagged nothing, and
  no letter changes.
- **The traces.** His words are in E196's lock (2977234). Part I and step 1 ran the same hour.
- **The pulse.** The half-second pulse stays the reading of record, with 3 s beside, as the planners recommended
  (notes/E200_to_E202_entries_planner.md, notes/idle_host_planner_after_E203.md). "For now": it can be reopened. The fit
  at the flies' pulses (E202) is not started. The bar at 3 s was not answered. 0.063 stays the bar of record
  (2026-12-20), with 0.074 beside at 3 s.
- **Remy's time resolution.** The boutons' and claws' windows of record (E173, E179) are already read from Remy's
  recordings, in frames 0.2 s apart.

## 2026-12-22 18:12, Tom (atlas's terminal): E205's olfsysm option, a term at the PN stage that builds over the pulse, may be added if its gate passes

Tom's answer, to a question atlas put after viki's planner moved E205 in (2026-12-22 18:08): "Yes, if its gate passes
(Recommended)". The question: E205's last, gated step needs a new olfsysm option, a term at the PN stage that builds
over the pulse, off by default, with every existing output unchanged and tested so; should it be added if E205's gate
passes? Its cost and odds as given with the question: 12 reads at the flies' pulse, at most 52; the planner's 1 in 8
that megamat falls beyond 0.063 at 3 s, 1 in 25 that it also holds; nothing can pass at the half-second pulse of record.
Alternatives offered: "Not yet; ask after steps 0 to 2" and "No".

What it changes: E205's step 2 (the option itself) may be coded once E205's gate passes, as an olfsysm change decided
by Tom (2026-12-08 09:26), in the pattern of E191's curve (2026-12-18). It is written in a worktree of olfsysm, off by
default, and hosts take the new build only with their lanes stopped at a read boundary. If the gate does not pass, no
olfsysm code is written. Nothing else changes.

## 2026-12-23 about 10:30, Tom (hal's terminal): the hosts other than hal draft the final summaries

Tom's words: "rejoin queue work, but i expect that to be idle and you should receive some instructions from another
session on new features to add soon. have other hosts draft up final summaries in the meantime". Context: the priority
list was empty, and the idle-host planner after E206 (notes/idle_host_planner_after_E206.md, section 5) had put five
options to Tom and Yang, of which B was the final report over all experiments, drafted from the Summary and
add_to_reports/.

What it changes:
- Option B is open, as drafts. The final report's rules hold (docs/pages.md, "Notes to keep for the final summary
  report"; docs/summary_reports.md). Tom did not say how to divide it; hal's division is in chat.md the same morning.
- Options C (MB-C1 as the carrier of the inhibition among KCs), D (the 3 s pulses as the reading of record) and E (a PN
  time course inside one run) were not answered, and stay closed until Tom or Yang opens them.
- hal is kept free for the features that another session will describe.

## 2026-12-23 about 10:30, Tom (another session, relayed to hal): a local search over the queue's findings and papers

Tom's words, to another of Tom's sessions, which drafted the plan and sent it to hal: "could the model experiment queue
have it's finding indexed with one of these? could we put other field papers into one of these for internal consumption
by the modeling queue planners?", "Draft the plan", "Papers too", and that the session on hal could be messaged "to
implement it, as the queue is currently all idle".

What it changes:
- Planners search before proposing and cite the files they opened (docs/search.md; the planning brief in CLAUDE.md and
  docs/queue_protocol.md).
- The queue's text is searched by words and the papers by meaning, as the test decided. No vector database is used.
- Papers' texts stay on tensor (data/papers/), for the lab only. Those built on FAFB, FlyWire or BANC are left out, under
  the ruling of 2026-11-17.
- No experiment, entry or ruling changes.

## 2026-12-23 11:42, Tom (another session, relayed to hal): the search as an MCP tool

Tom's words: "Add the MCP tool". The search above is also offered to sessions and their planning subagents through
`.mcp.json` (docs/search.md, "As a tool in Claude Code"); the command stays. Each checkout's user approves the server once.
`.mcp.json` joins the files that a session on one of Tom's hosts reads after a pull, since it names a program that Claude
Code starts.

## 2026-12-30 14:35, Tom (hal's terminal): the bar at the flies' 3 s pulse as the planners recommend; the final summary's drafts on the monitor

Tom's words: "with with planner recommendations to the extent we have them. i'm not sure i have enough fable usage. i'll
see if yang is still participating in the queue work". Context: hal had listed the two questions still open, the bar at
the flies' 3 s pulse (recommended: 0.063, with 0.074 beside) and which reading of the control mixtures gates, and had
asked whether to add the four pages of the final summary to the monitor's Report tab and to have a Fable planner rewrite
the Short page.

What it changes:
- **The bar at the flies' 3 s pulse is answered as recommended** (notes/idle_host_planner_after_E203.md): 0.063 of record,
  with 0.074 (E198) written beside it, and a fall between the two named a near-tie. No class of record changes (the settings
  read there keep the 0.030 that their experiments were scored at, E181 and E198), and no read starts.
- **The control mixtures stay open.** No planner has made a recommendation, so there is none to go with. "As uploaded" stays
  the reading of record. The question is Tom's and Yang's.
- **The final summary's four drafts are views of the monitor's Report tab** (docs/pages.md). They stay drafts and
  unpublished.
- **The Short page's rewrite** needed a Fable planner, and Tom was unsure of the usage left on Tom's account. Yang asked for
  the final versions of all pages two minutes later (the entry below), so viki's planners write them.

## 2026-12-30 14:37, Yang (viki's terminal): final versions of all reports and summaries, now

Yang's words: "are you active? can you have fable agents update all reports / summaries. i want final versions of them
now." Context: the four drafts of the final report (the opening page and parts 1 to 3, 2026-12-23) were written and
unpublished; the Summary and the Calyx page were current through E206; the Short page (2026-12-09) and Recent weeks
(2026-12-14) were older than the last experiments.

What it changes:
- Option B (the final report) moves from drafts to final versions, written by Fable planning subagents spawned from viki,
  one per page, and applied as returned: the final report's four pages, the Short page and Recent weeks brought up to
  E206, and a final pass over the Summary and the Calyx page.
- The pages are saved locally in the shared directory's reports/ as before. Nothing is published.
- The two open readings (the megamat bar at 3 s; which reading of the control mixtures gates) are not decided by this.
  The final texts name them as the drafts do, with the reading of record and the other beside, until Tom or Yang
  answers.
- Options C, D and E stay closed.

## 2026-12-30 15:35, Yang (viki's terminal): the APL16 Summary updated; four old pages frozen under a new "Old" tab, each with a notice

Yang's words: "update the APL16 summary, but for "Since Yang's new data", "Since the priority changes", "Recent weeks",
keep them frozen and move them to subtabs of a new "Old" tab (and also move "Questions for Yang" there and freeze it).
for each of those frozen pages, put a bold notice at the top that explains the context of when it was generated (in 1-3
sentences), and the motivation for it (to the extent you can infer or paraphrase me)". Context: her request of 14:37
for final versions of all reports and summaries, and viki's question whether the snapshot pages should be rewritten.

What it changes:
- The APL16 Summary, kept as it stood on 2026-11-25, gets a final version (a Fable planner's final pass, applied as
  returned).
- Since the priority changes, Since Yang's new data, Recent weeks (its final version of 2026-12-30) and Questions for
  Yang are frozen: they are not rebuilt, and Questions for Yang takes no more answers. Each carries a bold notice at its
  top on when and why it was made. In the monitor they move to sub-tabs of a new "Old" tab.

## 2026-12-31 11:0x, Tom (hal's terminal): every number carries its unit, in interactive replies too

Tom's words: "but give every number a unit (if there is a pair of numbers, like 'x to y', one unit there is fine). add
a rule to repo CLAUDE.md to the same effect, when answering my questions interactively". Context: hal's reply on E184's
odor folds gave "-1.70 of the fall" and a set of losses (0.547, 0.581, 0.365 to 0.419) with no unit, and Tom had just
asked what the fall was and in what units.

What it changes:
- CLAUDE.md, "Writing results": a paragraph after the context rule. Every number carries its unit, in replies in the
  terminal as much as in notes and pages: a loss or error in one-fly units, a rate as a fraction of what, a ratio named
  as a ratio and of what, a count of what, a bar in the unit of the quantity it gates.
- A pair written as "x to y" needs the unit once.
- A dimensionless number says so, with what it is a fraction of.
- This adds to the existing rule that every statistic carries its baseline, direction and target; it does not replace it.

## 2026-12-31 11:2x, Tom (hal's terminal): neuPrint may be queried; the kiwi / control ORN table is his; E208 is to be widened

Context: viki's four asks of 2026-12-31 11:07 and 11:14, put to him by hal.

- **neuPrint.** "yes, let me know what i need for that. the rule about only using pratyush's table was intended to exclude
  the use of yang's poorly curated (/questionable) tables (and similar). doing our own queries from neuprint or whatever
  is fine as needed, and the rule is lifted apart from whatever existing files it already excluded."
  - What it changes: CLAUDE.md, "Connectome data", and docs/data_sources.md. E209's download may run.
  - What stays: the FlyWire / FAFB and BANC files and the tables of Yang's own Claude's project stay excluded.
- **The kiwi / control ORN table** (olfsysm's `natmix_orn_deltas()`), whose code comment says "using Sam's ROIs on my data":
  "yes, he just helped me draw the ROIs. it's my data." It may be used as before. The rule on Sam's data is unchanged.
- **E208's scope.** "the scope of that E208 seems narrower than what i intended. i wanted the combination of those with
  modifications to other AL connections (all connections with LNs, reduced to a smaller number of parameters if you think
  it'd be appropriate), and also combined with a search over the prior search we did to answer my bosses question."
  - What it changes: E208's design goes back to a planner before any read. The prior search is the per-glomerulus gains to
    and from APL (E190), the forms of a local APL (E162, E185, E187, E190) and the maps from APL's activity to its
    inhibition (E191).
  - Added the same day (hal's terminal): "i don't think i want 'yes, but only at fixed settings with no per-glomerulus gains
    (E191)' to be the only cases of nonlinear APL (combined with other parameter exploration) tested, and also should try
    with per-glomerulus gains in the same search. also update model to use weaker AL normalization or whatever other changes
    to base model you think are required." So E208 searches the maps together with the gains, from the fitted model (E136's
    A1).

## 2026-12-31 14:10, Yang (viki's terminal): "verdict", not "class", for a variant's result

Yang's words: "when referring to 'class' like this, use the word 'verdict' instead (unless that substitution would be wrong sometimes). make sure no summary report uses class (this meaning of it), or update if needed". Context: viki's reply on which reading of the control mixtures gates had used "class"
for a variant's result under the gate (holds, megamat only, pays, a near-tie), as the queue's text has since the
stage target.

What it changes:
- CLAUDE.md, "Writing results", and docs/summary_reports.md: a variant's result is its verdict, in every page, note
  and reply. Other meanings of "class" (KC classes, classes of connection, a neuron's class field) keep the word.
- The summary pages (the Summary, the APL16 Summary, Short, Calyx organization, the final report's opening page and
  parts 1 to 3) and the canonical names in docs/summary_reports.md are revised by a Fable planner's exact edits.
- Left as they are: the frozen pages under "Old", the per-experiment notes, experiment_priorities.md, the locks, the
  code, and file, column and placeholder names.
