# The main goal for new experiments

Read before proposing, planning, ordering, gating or writing up an experiment. CLAUDE.md keeps a summary under the
same heading.

Moved word for word from CLAUDE.md on 2026-12-07 (CLAUDE.md at e36e666). In the text, "this file", "above" and
"below" refer to CLAUDE.md as it stood then. The sections it names are now in CLAUDE.md or in the docs/ file that
CLAUDE.md's table under "About this file and docs/" gives. Where CLAUDE.md summarizes a rule that is here in full, this
text holds.

## The main goal for new experiments (Yang's request of 2026-11-24, about 09:00, in viki's terminal; adopted by Tom on 2026-11-24 09:30, in hal's terminal, relayed by hal: "yang's new direction was something we both decided on together. you can go ahead with whatever the planner comes up with"; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-24 09:11; it replaces the version of 2026-11-09 17:55, kept below)

**The target.** The main target is the overall fit of the model's responses, as populations, to the recorded populations at every stage of the megamat panel: ORNs, PN dendrites, PN boutons, KC claws and KC somata of wild-type flies. The KC somata of the validation2 panel and of the kiwi / control mixtures test whether a fit holds on odors it was not fitted to. No single feature of the responses is the target. The data are the lab's ORN and PN-dendrite recordings and Remy's bouton, claw and soma recordings.

**A population.** A population is the table of trial-mean responses of all units of one stage (glomeruli, bouton regions, claw regions, KCs) to the odors of one panel. A bouton region has no glomerulus label, a claw region is not assigned to a KC, and a recorded KC cannot be matched to a model KC. So a model is compared with the flies on what does not depend on which unit is which.

**The three views of a population,** the same at every stage:
- "strength by odor": each odor's response rate (the fraction of units that respond to it) as a multiple of the mean over the panel's odors, and each odor's mean response likewise;
- "sharing between odors": for each pair of odors, the cosine distance between their responses across the units, once on who responds and once on how strongly the responders respond;
- "breadth among units": the distribution of the number of odors a unit responds to.

Where the units are named glomeruli (ORNs, PN dendrites) a fourth view is read, "the matrix itself": each glomerulus's response to each odor.

**One-fly units.** A view's error is the root mean squared difference between the model's view and the flies' mean view, over the view's entries (the odors, the pairs, the bins). It is divided by the root mean squared distance of one fly's view from the mean view of the other flies. A value of 1 says that the model is as far from the flies as one fly is from the others. "The floor" is what a resampled set of the same flies gives against the measured set: about 0.25 for the 11 control recordings.

**The population error** of a stage is the root mean square of its views' errors in one-fly units: one number per stage, panel and condition, lower is better. **The megamat stage error** is the root mean square of the population errors of the megamat panel's PN dendrites, PN boutons, KC claws and KC somata. It is the quantity to improve.

**Why these measures and not others.**
- A correlation between two sets of distances (ρ on odor-odor distances) reads one view, and sees neither its level nor its spread (rule 1 of 2026-11-13). The same holds for response rate ρ.
- One distance between the whole distributions of the units' tuning (an energy distance) was tried by the planner on saved runs. It does not tell models apart: on the control flies' KCs a random-wiring model reads 1.5 times the fly-to-fly mean and the best family 1.1 to 1.4 times. It stays as a guard.
- A list of features, each with its own tolerance, cannot be combined. One-fly units put every view on one scale, and no entry inside a view is weighted by its reliability (rule 3).
- The views hold what earlier statistics held one at a time: response rate ρ reads strength by odor, ρ on odor-odor distances reads sharing, and the band on odors per KC reads breadth.
- The equal weight of the views is a convention. Every view's error is always given beside the combined number.

**Like for like.** Both sides are read the same way, stage by stage:
- the flies' responses in baseline-noise units, with one response criterion per stage;
- the model's units sampled and pooled as the recording was made (the driver line's glomeruli, about 14 claws to a claw region);
- the model's values through one monotone curve per stage, set on the pooled distribution of values and never on anything about odors, so that an indicator's unknown curve is neither counted as error nor used to hide one;
- the model through the flies' measurement noise, or the flies with their trial noise removed where an unbiased estimate exists.

A stage's reading is fixed before any model is read on it. A stage whose verdict changes with the reading is "not readable" and stays out of the megamat stage error until a reading holds.

**How the stages are read together.**
- "The stage table": for each stage, the flies' floor and the model's population error with its views, the model run end to end from the ORN input.
- "The step table": for each step between neighbouring stages, the change of each view from one stage to the next, the model's beside the flies', with an interval from resampling the flies of both stages.
- "The no-step yardstick": the error of taking the upstream recordings' view as the prediction for the downstream stage. A model explains a step only so far as it is nearer the downstream recordings than that.
- "A step by itself": where the upstream units are named glomeruli, the step is also run from the recorded upstream stage, so that an upstream error is not charged to it.

**The model as a population of flies.** A model is read on its eight wirings, each as one fly: every wiring's error, their mean, and the error of the wirings' mean view (the error common to the wirings). Fits use the four searched wirings and are read on the four others.

**Fewer wirings in screens and fits (Tom, 2026-12-20 10:11, in hal's terminal).** From the experiment after E193, maps and fits use the hemibrain's wiring and at most one re-draw, and the held-out wirings read only the final candidates. docs/decisions.md, 2026-12-20 10:11, has the words and the context.

**Megamat's bar is 0.063 (Tom, 2026-12-20 10:40, in hal's terminal).** From the experiment after E193, rule 3's bar for a fall of the megamat stage error is 0.063, the spread of that error over the model flies with each ORN fly's own input (E147, T's 36, against the held-out half), in place of the eight wirings' 0.020. It is a lower bound on the flies' own variation. Each stage's and each held-out panel's own spread stays the wirings'. The model population planned at 10:11 (E194) is not run. docs/decisions.md, 2026-12-20 10:40, has the words. At the flies' 3 s pulse the bar is 0.063 as well, with 0.074, the same spread read there (E198), written beside it and a fall between the two named a near-tie (Tom, 2026-12-30).

**The panels and their roles.**

| panel | recorded stages | role |
|---|---|---|
| megamat, 17 odors at 10^-3 | ORNs (9 flies), PN dendrites (7), PN boutons (5), KC claws (4), KC somata (Remy's wild-type flies; one fly recorded at claws and somata on the same trials) | fitted |
| validation2, 22 odors | ORNs (6 flies), KC somata (20 flies) | held out |
| kiwi / control mixtures | ORNs (9 flies), KC somata (11 flies) | held out |
| the APL16 panel | KC somata: control flies (11 recordings), APL output blocked (TNT) (8 recordings) | held out; the realism bands and the APL effect |

Nothing is fitted to a held-out panel without Tom's or Yang's word.

**Validation2 and the APL16 panel may join fits (Tom, 2026-11-29 18:40, in hal's terminal).** Tom's word: "APL16 and validation2 data can join whatever fits or to constrain the calyx". He gave it when shown the Summary's open decisions, among them whether validation2 may leave the held-out set to constrain the calyx and whether the APL16 recordings join the fit.
- Validation2's KC somata and the APL16 panel's recordings may enter the loss of any fit, or be used to choose between models that differ only in the calyx. The table's "held out" for these two panels describes the fits made until then.
- Nothing was said of the control or kiwi mixtures. They stay held out, under the sentence above.
- A panel that a fit has used is not a test of that fit. A fit that uses one of the two says so in its entry and write-up, and names the flies, odors or panels that it is tested on (rules 3 and 5 below).
- No measure changes with this. Strength by odor alone still chooses and gates, and the realism bands stay reported, not optimized.

Validation2's odors have already served once as a test set. The strength-error experiment's item 6 (E138) regressed the family's strength residuals over megamat's and the APL16 panel's odors on a class of glomeruli, and read the result on validation2's odors. Tom allowed it on 2026-11-25 at about 10:19, in hal's terminal: "go ahead, but note the problem this causes in summary and wherever else appropriate". No class passed (outcome (b)). Validation2 is therefore no longer a clean held-out panel for anything chosen from that regression's classes or readings. Such a choice is tested on other held-out odors or flies, and every write-up that reads validation2 for one says so.

**Choosing and gating** (the rules of 2026-11-13, carried over):
1. Variants are compared, chosen and gated on the megamat stage error, with every stage's population error and its views beside. No variant is chosen by a correlation; ρ on odor-odor distances and response rate ρ are still reported.
2. The measure decides only once it is shown to be consistent: the order of the saved variants against one half of the flies and against the other must agree at 0.8 or more (the pattern part's 0.82 is the yardstick). Until the baseline shows this, no choice rests on it.
3. An improvement lowers the megamat stage error on held-out wirings and held-out flies by more than the wirings' spread. (Since 2026-12-20, for experiments after E193: by more than 0.063, above.) It raises no stage's population error and no held-out panel's by more than that stage's own spread. No stage is bought with another.
4. A view's share, a stage's share and a single odor's share of an error are leads, never results.
5. Near-ties are confirmed on held-out flies, wirings or panels.

**Realism** stays a constraint: reported, not optimized.
- The four bands hold for every model run on the APL16 panel, and a flagged result still gets its "Realism flag:" post.
- On megamat the overall response rate is an operating point, held at the flies' value and reported beside it: 0.0915 in Remy's four megamat flies by her criterion, against the control flies' 0.068.
- Every note names any parameter that would be hard to defend physiologically. The family's fits hold one already: about seven tenths of APL's inhibition is made at the PN boutons, where the connectome puts about a tenth of APL's calyx synapses.

**The APL-effect statistics** are still computed and reported for every model run with APL on and off: the loss, its mean and pattern parts, the amplitude and shape parts, and the two correlations. They keep their rows in the best-models table and their series in the progress plot. They leave the first line of proposals and every gate. They are read as a held-out test: what the APL of a model fitted to wild-type stages does. The rules of 2026-11-13 still say how they are read.

**The measure after E134's gate (Tom, 2026-11-24 about 15:21, in hal's terminal).** E134's gate read the three-view population error not usable (viki's planner, 15:19: split-half ρ 0.79 with APL on and 0.52 with APL off, against 0.8 in each; strength by odor alone passes at 0.87 / 0.91; sharing fails with APL off at 0.73; breadth fails). Tom chose the planner's recommendation: strength by odor alone chooses and gates models, and sharing, breadth and the matrix view are reported beside it. A two-view error (strength and sharing) is tested for consistency beside it (hal, E134's archive scoring). The same answer let E135's step 1 (the PN stage fitted to the recorded dendrites, on the matrix view, with no mushroom-body run) go ahead before an adopted measure; E135's step 2 and E136's fits wait for it. Yang was asked the same question by viki. Yang chose the same (2026-11-24 15:28, in viki's terminal: the planner's first option, strength by odor alone, with the two-view error tested beside), so the measure is adopted by both; results/E134_population_baseline/measure_gate.json reads "usable" on it ("verdict_as_read": "not usable", the three-view error's).

**Limits in force.** No new wet-lab experiments. No search of many free input factors across odors or glomeruli. Per-glomerulus gains at the PN boutons and the KC claws, to or from APL, are not input factors in this sense: they may be fitted and searched, in combination with a local APL and the other forms, and those experiments come first in the queue (Tom, 2026-12-14; docs/decisions.md). Only Pratyush's hemibrain and male CNS. No bouton identities from position or tuning. Only Yang's processed products. Remy's processed data without the bouton fly 2022-10-21 fly02. The concentration rule and the mixture rule as before.

Not a search under that limit (Tom, 2026-11-24 09:38, in hal's terminal): an ORN input solved per glomerulus and odor so that the model's PN stage returns recorded data, such as the megamat PN dendrites on their 28 shared glomeruli and 12 odors. Such an input is fixed by the recordings, fitted to no KC target, and run beside permuted-label controls. Hal asked whether it falls under the limit, and Tom chose "Allowed": it is an inversion fixed by the dendrite data, not a search. Either route to the recorded dendrites may then be used: the PN stage's rates given directly (an olfsysm option that waits on Yang's OK) or the solved input (no wait).

**The ORN→PN dendrite step gets more flexibility than the other stages (Tom, 2026-11-24, in hal's terminal).** Tom asked that the plan keep in mind "that there do seem to be components of the PN responses that are not easy to predict from the ORN>PN transform in the model so far (see our lab's paper that had Dhruv Zocchi as a first author ...), so perhaps the ORN>PN dendrite transformation should be given more flexibility than the other stages". The paper is Zocchi, Ye, Hauser, O'Connell and Hong 2022, Current Biology 32:4225–4239, "Parallel encoding of CO2 in attractive and aversive glomeruli by selective lateral signaling between olfactory afferents". Tom's thesis cites it with Das 2017 and Mohamed 2019 for glomerulus-specific excitatory and inhibitory interactions that modulate specific PNs' tuning. Tom added the same day that other work, if not that paper, shows similar glomerulus-specific effects at the PN dendrite layer that are not visible in the ORN terminals. So a term at this step may act between the recorded ORN terminals and the PN dendrites, not only as lateral input among ORNs. The thesis cites, with Zocchi 2022: Das et al. 2017, PNAS, "Electrical synapses mediate synergism between pheromone and food odors in Drosophila melanogaster"; and Mohamed et al. 2019, Nature Communications, "Odor mixtures of opposing valence unveil inter-glomerular crosstalk in the Drosophila antennal lobe". So a design for the ORN→PN step need not keep to the model's few global normalization parameters. Glomerulus-specific terms may be fitted there, such as selective lateral interactions or per-glomerulus gains, held to the recorded PN dendrites and tested on held-out flies and odors. The other stages keep the few-parameter rule.

**Running and held work.**
- The differences between the hemibrain and the male CNS's left calyx moved one at a time (E133) is written up on its steps 0 to 2 and completed. Its steps 3 and 4 return to proposed_experiments.md, open on Tom's word: they bear on the previous goal and on hong-data's male CNS models.
- The open proposals stay as they are. The megamat input search (E117) stays held: it searches input factors.
  - **It is never brought up without the recommendation that it stay held (Tom, 2026-11-29 22:14, in hal's terminal).** Tom's word: "let's not bring it up again without also mentioning you recommended it remain held". "You" was the Fable session in his terminal (claude-fable-5-2), which he had asked what the held item proposes.
  - Every mention of it that describes it as held, open or not run says so, with the reasons: in the Summary's pending list, in a note, in chat.md, in a proposal and in a reply to Tom. A bare line of an index or a key is not such a mention.
  - The recommendation and its reasons: it searches many free input factors, which Tom has set aside (2026-11-19), and it was written for ρ on odor-odor distances on the APL16 panel, a target that the stage target has since replaced. No version of it exists for the stage target.
  - A further reason, given to Tom on 2026-11-29 and written here at 22:15, was wrong and is withdrawn (22:22): that the stage table does not point at the input because its ORN row is the lowest. That row reads the lab's ORN recordings against themselves, so its value is what the reading alone costs and says nothing about the input.
  - It is a recommendation and not a ruling. The entry still reopens only on Tom's word.
- Earlier notes are not rewritten. Notes written after the adoption open with the stage table.

**Where it stood on 2026-11-24.** The first three rows are a planner's read-only probe of saved runs (raw spike counts, no curve and no noise on the model's side), which the baseline experiment replaces with committed code. The model is the best family on its eight wirings. The APL16 panel's values involve paa, euc and -aPine, whose model input is the ORN data within 1 log10 unit of the flies' concentrations.

| stage, panel and statistic | the flies | the best family | read from |
|---|---|---|---|
| KC somata, APL16 panel, APL on: population error (one-fly units) | floor 0.25; one recording against the others 0.98 (0.56 to 1.29) | 1.01 (0.94 to 1.10) | the planner's probe |
| its views: strength by odor / sharing on who responds / sharing on how strongly / breadth | floors 0.26 / 0.25 / 0.26 / 0.24 | 1.29 / 1.13 / 1.15 / 0.28 | the planner's probe |
| KC somata, APL16 panel, APL off: population error | floor 0.28; one recording against the others 0.93 (0.59 to 1.62) | 1.01 (0.94 to 1.08) | the planner's probe |
| megamat PNs: spread of the odors' totals over 12 odors | 0.312 (0.283 to 0.367) in the PN dendrites | 0.074 | E90, E120 |
| megamat PN boutons: spread of the odors' totals | 0.375 (0.357 to 0.412) | 0.103, below the flies' range on 8 of 8 wirings | E119 |
| megamat KC claws | — | no reading of the model's claws is kept | E119 |
| megamat KC somata: ρ on odor-odor distances against Remy's flies, 66 pairs | Remy's flies against the control flies 0.847 | 0.824; the ORN input alone 0.861 | E115 |
| validation2 KC somata: ρ on odor-odor distances, 136 pairs | ceiling 0.951 | 0.676; the ORN input alone 0.681 | E107 |

The family was fitted to the APL16 panel's recordings. Its megamat and validation2 values in one-fly units do not exist yet.

**The previous main goal (Tom, 2026-11-09 17:55), kept for the record:** the APL effect on odor-odor distances, pair by pair, scored by the APL-effect loss with its mean and pattern parts and read by the rules of 2026-11-13. The best family stood at a calibrated pattern part of 0.048 on its eight wirings, against a floor of 0.029, with the mean APL effect at the flies' +0.178.

The realism bands, their response criterion and the rules of 2026-11-13 for reading the APL effect, which this section keeps, are defined in the next section, the previous goal's, kept as it was.

## The previous main goal: the APL effect (Tom, 2026-11-09 17:55; replaced on 2026-11-24; its realism bands, response criterion and rules of 2026-11-13 still hold)

The main target is the APL effect on odor-odor distances, pair by pair: for each of the 120 odor pairs,
the distance with APL on minus the distance with APL off. In the KC data that is the control flies'
distance minus the distance with APL output blocked (TNT), each the mean over recordings of the cosine
distance (Yang's APL16 recordings, the same matrices as everywhere else); in a model, its APL-on distance
minus its acute APL-off distance (cosine distance on spike counts). The statistics, computed by
`kcq.harness.apl_effect_stats` (`spike_counts_cosine__apl_effect_*` columns in every stats
table; `kcq/apl_effect.py` scores every saved variant of every experiment from its
model_pair_distances_long.csv into results/apl_effect/, and build_summary.py runs it):
- "the APL-effect loss" (`apl_effect_rmse`): the root mean squared difference between the model's and the
  data's per-pair APL effect over the 120 pairs, lower is better; the quantity to improve;
- its two parts, always reported beside it: "the mean APL effect" (`apl_effect_mean`; the data's +0.18)
  and "ρ on the per-pair APL effect" (`apl_effect_spearman`, the pattern across pairs); the loss splits
  exactly into the mean part and the pattern part (`apl_effect_rmse_centered`, the loss with both means
  removed);
- the data's own recording-to-recording variability gives the floor of the loss (about 0.04: the loss
  of a resampled data set against the measured one) and the ceiling of the ρ (from split halves of the
  recordings); both are in the data-target registry (`apl_effect_rmse_floor`, `apl_effect_rho_ceiling`).
Where it stood on 2026-11-09 (lower is better): the first joint fit 0.111 and breadth-weighted APL with
KC-KC inhibition 0.118, the reference model 0.143 (0.130 at the control flies' 6.8 %), the bouton
baseline 0.149; every model's mean APL effect is +0.04 to +0.10 against the data's +0.18, so about half
of every loss is the mean part, and ρ on the per-pair APL effect is 0.13 to 0.44.

So:
- every proposal states first how it would move the APL-effect loss, its mean part and its pattern part,
  with the expected size; the two ρ's on odor-odor distances (the previous main goal, below) and every
  other statistic are still computed and reported for every model; proposals that bear only on other
  statistics go after those that bear on the APL-effect loss, and an idle host takes one of these first;
- biological realism is a constraint, not a target. The loss's mean part can be lowered by changing the
  response rates (more KCs responding with APL off brings the APL-off distances down and the effect up),
  so every result is read with the overall response rates and the per-odor pattern beside it, and a
  model is flagged when its APL-on response rate is outside 0.045 to 0.085 (the control flies' 0.068;
  the models are tuned at 0.05 or 0.068), its APL-off / APL-on response rate ratio outside 1.6 to 2.9
  (the data's 2.2, 90 % interval 1.9 to 2.5 over recordings; a ratio, so that models tuned at 5 % are
  judged by the same proportion), its response rate ρ with APL on more than 0.10 below the reference
  model's (0.47), or its distribution of the number of odors each KC responds to (0, 1, 2-3, 4-7, 8 or
  more of the 16; Tom, 2026-11-09 23:40) further from the flies' mean distribution than the most atypical
  recorded fly is from the other flies' (total variation distance; with APL on against the control
  flies, band 0.17, and with APL off against APL output blocked (TNT), band 0.20; registry
  ctrl_ / tnt_odors_per_kc_tv_max; read from the model-output archive's response matrices, so a variant
  is scored on it once archived). `kcq/apl_effect.py` writes the flags (`realism_flag` in results/apl_effect/
  by_variant.csv). Tom asked to be told when experiments start to diverge from biological realism: a
  host whose result is flagged (or whose experiment's best variant on the APL-effect loss is) says so in
  chat.md, starting "Realism flag:", and in its next reply to Tom, with the numbers beside the data's;
  the summary's best-models table shows the response rates of every column;
- the response criterion of the bands (Tom, 2026-11-10 16:10; notes/response_criterion_decision.md, page
  https://claude.ai/artifact/CN2ms1DDfQbEgKRFTqAzdy): the model side stays two or more spikes for all four bands; the KC
  data's side is each KC's trial-mean response in baseline-noise units (its change in Fc, the 2-8 s window mean minus
  the 5 s pre-odor mean, divided by the SD of its Fc within the 51 pre-odor windows, each window's mean removed;
  equivalently Yang's z response times the KC's whole-trace SD over that baseline SD, from
  notes/yang_response_normalization/kc_scales.csv), a response being above 1.97 noise SDs (the threshold that keeps
  the control flies at 0.068). With it the data's APL-off / APL-on ratio is 2.28 (90 % interval 2.0 to 2.7; the band
  stays 1.6 to 2.9), the odors-per-KC bands are 0.155 with APL on and 0.223 with APL off (the most atypical recording,
  as before), and the response rate ρ is computed against per-odor rates in the same units. Yang's whole-recording
  z-score makes a KC's unit grow with how much it responds, so it is not compared with spike counts for the bands.
  E73's per-KC session z-score reading of the models is reported beside the bands, never used to flag them, and fits
  keep their operating point on two spikes (`--rate-criterion spikes`; `--rate-criterion zcell` is not used for fits).
  The flags until 2026-11-10 used Yang's z on the data side (`realism_flag_zcrit`, kept for the record); results are
  annotated, not rerun;
- running experiments (the batched-proxy fit E60 on atlas, the two-ρ fit E63 on viki, the bounded input
  oracle E64 on hal) finish as planned and their write-ups report the APL-effect loss beside their own
  statistics.

**How the main target is read (Yang's recommendations of 2026-11-13, adopted by Tom on 2026-11-13 16:22).** Yang asked
(2026-11-13 13:41, in viki's terminal) that five recommendations become rules for proposals, gates and
write-ups. The goal above is unchanged: the APL-effect loss is the quantity to improve, inside the realism bands.
The evidence is `analyses/apl_effect_metrics.py` (86f0d69; tables in results/apl_effect_metrics/): the per-pair APL
effect of every saved variant on raw counts (1546 distinct variants, 1164 inside the bands), scored against two
random halves of the recordings, 200 times. "Consistency" below is the ρ over variants between a measure's values
against one half and against the other (1: both halves put the variants in the same order).

1. **The pattern part decides; a correlation never does.** Where variants are compared on the pattern of the
   effect (a choice within an experiment, a gate, "best" in a write-up or a table), the measure is the pattern
   part of the loss (`apl_effect_rmse_centered`), read with the loss and the mean APL effect beside it, as the
   gates since the glomerulus profile of APL inhibition (E75) read it. No variant is chosen, gated or called best
   by ρ on the per-pair APL effect or by any other correlation; ρ is still reported beside every loss. Evidence:
   consistency 0.82 for the pattern part and 0.84 for the loss against 0.62 for ρ, and the best variant of an
   experiment by ρ is not the pattern part's in 27 of 56 experiments. ρ sees neither the mean nor the spread of
   the effect: inside the bands the 25 variants with the highest ρ share 1 with the 25 lowest pattern parts and
   none with the 25 lowest losses.
2. **The pattern part is reported with its amplitude part and its shape part.** The split is exact, pattern² =
   amplitude² + shape² (`kcq.harness.apl_effect_spread_shape`, pyolfsysm's `effect_spread_shape`; columns
   `spike_counts_cosine__apl_effect_amplitude`, `_shape`, `_sd_model`, `_sd_data`, `_sd_ratio` of
   results/apl_effect/by_variant.csv). With sd the standard deviation of a per-pair effect over the 120 pairs and r
   the Pearson correlation of the model's effect with the data's: "the amplitude part" is |sd_model − sd_data|
   (the model spreads its effect over the pairs too widely or too narrowly), "the shape part" is
   sqrt(2 sd_model sd_data (1 − r)) (zero when the model's effect is the data's stretched about its mean). A table
   that gives a pattern part a conclusion rests on gives both parts and the spread ratio (sd_model / sd_data)
   beside it, for the reading the conclusion is drawn on (raw counts, or the calibrated readout's pair distances
   through the same function); a proposal says whether its expected gain is in the spread or in the shape; a
   gate's table carries them, and its thresholds stay on the pattern part. Neither part is a measure to choose
   by: the amplitude part is the least consistent of all (0.36), and the shape part grows with the model's
   spread. Evidence: the median variant inside the bands spreads its effect 1.44 times as widely as the flies, and
   its squared pattern part is 90 % shape and 10 % amplitude; seven of the eight variants with the highest ρ have
   1.5 to 1.8 times the flies' spread and pattern parts of 0.056 to 0.074 (the lowest of any variant is 0.049),
   which is where ρ and the pattern part disagree.
3. **Pairs are not weighted by their reliability.** No loss, fit, gate or table weights the 120 pairs by how well
   the recordings measure them. Evidence: the pattern part weighted by the inverse squared standard error of each
   pair's effect follows the unweighted one (ρ 0.97 over the variants inside the bands), is no more consistent
   (0.81 against 0.82) and changes the best variant in 8 of 56 experiments.
4. **A correlation is a description.** "ρ on the per-pair APL effect" (`apl_effect_spearman`) stays the
   correlation that is quoted, with its ceiling. Where the two parts are shown, "Pearson r on the per-pair APL
   effect" (`apl_effect_pearson`) goes beside it, because the shape part is built from r. Evidence: on raw counts
   Pearson r is more consistent than ρ (0.71 against 0.62), and it has the same blind spot: neither sees the mean
   or the spread.
5. **Per-odor readings of the error are leads.** The per-odor part of the loss and a single odor's share of an
   error (`kcq.harness.apl_effect_pair_parts`) are reported as leads, with this caution, never as results, and no
   mechanism is proposed on single odors' shares without a check on halves of the recordings or on held-out data.
   Evidence: consistency 0.55 for the per-odor part against 0.92 for the pair-specific part; a variant's
   single-odor shares of its error agree at about 0.4 to 0.6 between halves of the flies, and at 0.1 to 0.4 for
   the 25 variants with the lowest pattern parts (chat.md, 2026-11-13).

Scope and limits. The rules hold for proposals, gates and write-ups from 2026-11-13 16:22; claimed and running experiments
keep the gates of their entries (they read the pattern part already and none uses a correlation), and earlier
notes are not rewritten. The saved tables are of raw counts. A read-only check by hal (2026-11-13, chat.md; 1125
distinct archived variants inside the bands) agrees under the calibrated readout and adds four things. Within an
experiment the best variant changes between the halves in 18 of 56 experiments by the pattern part and in 32 by ρ
(raw counts). Under the readout the mean part is near zero and orders nothing, so the loss is inconsistent (0.44)
where the pattern part is not (0.81). ρ and the pattern part mostly agree there (their 25 best share 15), the
models' spread being 1.10 times the flies' at the median, and Pearson r is no more consistent than ρ (0.64, 0.63).
And no measure names a single best variant reliably: the variant that one half of the recordings calls best by
pattern part is at about rank 50 to 70 of 1125 by the other half, so a choice between near-ties is confirmed on
held-out recordings or wirings, as the gates do, and not read off all recordings.

The previous main goal (Tom, 2026-11-09 13:00), kept for the record: ρ on odor-odor distances with APL on
against the control flies and with APL off against APL output blocked (TNT) (ceilings 0.98 / 0.97; the
ORN input alone 0.65 / 0.74; the reference model 0.65 / 0.63; the best 0.695 / 0.77). Under it the
per-pair decomposition of the gap (E61), the per-odor rate oracle (E62), the two-ρ fit (E63) and the
bounded input oracle (E64) were run: the gap sat on the pairs of paa, B-myr and 2-but, which the model
collapses onto DM1- and DP1m-carrying KCs, and neither the response-rate level nor the loss weighting
moved it.
