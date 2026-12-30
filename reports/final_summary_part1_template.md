# Final summary, part 1: the APL16 panel and the APL effect

last model experiment: {{meta:last_experiment}}, edited: {{meta:generated}}. Part 1, the APL16 panel and the APL effect: what blocking APL output does in the flies, and what a model needs for it. This is the final version. [Part 2](final_summary_part2.html) covers the megamat stages, [part 3](final_summary_part3.html) the work that followed, and [the opening page](final_summary_opening.html) what the three parts say together.

[TOC]

%%% hover
APL16 panel: The sixteen odors whose KC responses were recorded at the somata in control flies and in flies with APL output blocked (TNT): 2h, IaA, pa, 2-but, eb, ep, 6al, t2h, 1-8ol, 1-5ol, 1-6ol, ms, paa, -aPine, euc and B-myr.
per-pair APL effect: For each pair of the panel's odors, the cosine distance between the two odors' KC responses with APL on minus their distance with APL off. In the flies it is the control flies' distance minus the distance with APL output blocked (TNT). It is positive where APL moves two odors apart.
APL-effect loss: The root mean squared difference between a model's and the flies' per-pair APL effect over all pairs of the panel. Lower is better. Its floor is the loss of a resampled set of the recordings against the measured set.
pattern part: What is left of the APL-effect loss once the model's and the flies' mean effects are removed: how far the model moves other pairs than the flies do. Lower is better.
best family: The model that the work on the APL16 panel ended with: an APL weighted by each KC's breadth, APL's inhibition of the PN boutons and an inhibition among KCs. Four parameters were fitted to the per-pair APL effect at the control flies' response rate, on the hemibrain's wiring and on seven re-drawn wirings, each by itself.
calibrated readout: A saturating function of a model KC's spike count, with its half-saturation set on the model's own counts with APL on, so that spike counts are compared with a calcium signal that compresses large responses.
re-drawn: Of the PN→KC wiring: a randomized version of the hemibrain's wiring in which each KC keeps its number of claws and each glomerulus its number of claws. A model on a re-drawn wiring stands for another fly with the same statistics.
realism bands: Four ranges that every model run on the APL16 panel is held to: the response rate with APL on, the ratio of the response rates with APL off and with APL on, the response rate ρ with APL on, and the distribution of the number of odors per KC. A model's response is two or more spikes, and a response of the flies is counted in units of each KC's baseline noise.
oracle: A manipulation that is handed part of the answer, such as which KCs or which glomeruli to change. A ceiling test, never a mechanism.
common error: The part of the best family's pattern error that every one of its wirings shares: the per-pair APL effect of the mean over the wirings minus the flies', each side's mean removed, through the calibrated readout.
megamat: The odor panel that is recorded at every stage from the ORNs to the KC somata, in wild-type flies. It shares most of its odors with the APL16 panel.
validation2: A second odor panel recorded at the ORNs and the KC somata of wild-type flies. Its ORN recordings give the model's input for paa, -aPine, euc and B-myr.
megamat stage error: The root mean square of the errors of four megamat stages, the PN dendrites, the PN boutons, the KC claws and the KC somata, on how strongly each odor drives a stage. Each is in units of one fly's distance from the other flies, and lower is better. Models are chosen and gated on it since 2026-11-24.
half-second pulse: The pulse of every fit and of every value of record: the model is run for half a second and read over it.
%%%

??? Experiment key: the ID of each experiment of this part and the name used for it
- E1: the APL knockout baseline (completed)
- E2: local APL units (completed)
- E3: APL inhibition of PN boutons, the drive-dependent APL gain (completed)
- E4: the PN→KC wiring substrate (completed)
- E5: KC heterogeneity (completed)
- E6: the readout window and time constants (completed)
- E7: the data-only confound controls (completed)
- E8: KC–KC lateral inhibition (completed)
- E9: structured centrifugal input to the calyx (completed)
- E10: the joint fit to both matrices (completed)
- E11: claw coincidence with claw-level inhibition (completed)
- E12: breadth-weighted APL (completed)
- E13: the bouton base with claw coincidence (completed)
- E14: oracle co-responder suppression (completed)
- E15: the breadth × shared-input APL rule (completed)
- E16: per-claw saturation and the per-claw threshold (completed)
- E17: panel-general glomerulus scores and the APL-synapse anatomy check (completed)
- E18: bouton vesicle depletion (completed)
- E19: the threshold × breadth × KC–KC grid (completed)
- E20: per-glomerulus drive normalization (completed)
- E21: the APL-blocked sharing diagnostic (completed)
- E22: the softer per-claw knee (completed)
- E23: the weak-odor responder analysis (completed)
- E24: input scaling for the terpenes and 1-8ol (completed)
- E25: the joint fit with the structure-beyond-ORN targets in the loss (completed)
- E26: the supralinear per-claw transfer (completed)
- E27: the oracle glomerulus gain for the weak-input odors (completed)
- E28: the oracle glomerulus gain in the combined model (completed)
- E29: the hemibrain substrate check for the oracle glomeruli (completed)
- E30: the replication of the structure-loss joint fits on re-drawn wiring (completed)
- E31: the APL→bouton bound control (completed)
- E32: the ORN→PN stage and the weak odors (completed; the joint-fit stage not needed)
- E33: the combined model on re-drawn wiring (completed)
- E34: the combined model with interpretable bounds (completed)
- E35: divisive APL inhibition (completed)
- E36: KC-spike-driven APL (completed)
- E37: spike-only APL, the bouton input to APL removed (completed)
- E38: Hallem's receptor data as the weak odors' input (completed)
- E39: the oracle gain decomposed by glomerulus (completed)
- E40: the reduced gain sets in the joint fit (completed)
- E41: the sub-threshold claw gain (completed)
- E42: the reduced gain sets on a re-drawn wiring (completed)
- E43: the model's trial-to-trial variability (completed)
- E44: the operating point (completed)
- E45: the glomerulus gain at the data's operating point (completed)
- E46: the operating-point fits on a re-drawn wiring (completed)
- E47: the wiring feature behind the block (completed)
- E48: the block target through the noise (completed)
- E49: the low-concentration KC data as constraints (completed)
- E50: the fitted block on more shuffle draws (completed)
- E51: the noise-robust block (completed)
- E52: the glomerulus pairs behind the natural-source alignment (completed)
- E53: KC-KC lateral inhibition as the carrier of a noise-robust block (completed)
- E54: the gain and the wiring behind the natural-source alignment (completed)
- E55: the margin proxy for the block through the noise (completed)
- E56: the network-aware margin proxy (completed)
- E57: building the natural-source alignment back (the convergence transplant) (completed)
- E58: the glomerulus gain as the carrier of a noise-robust block (completed)
- E59: the co-input-preserving shuffle (completed)
- E60: the batched proxy as the block term of a fit (completed)
- E61: the per-pair decomposition of the gap in ρ on odor-odor distances (completed)
- E62: the per-odor rate oracle (completed)
- E63: the two-ρ fit (completed)
- E64: the weak-input odors' input as a bounded oracle (completed)
- E65: the compressive readout of the model's spike counts (completed)
- E66: the per-odor profile of the APL effect (completed)
- E67: the APL-effect fits (completed)
- E68: the low end of the readout (completed)
- E69: the firing ceiling for the KCs (completed)
- E70: the high-firing KCs that survive APL (completed)
- E71: the input-scaled KC threshold (completed)
- E72: the APL-effect fit on re-drawn wirings (completed)
- E73: the per-KC normalization of the recordings (completed)
- E74: the APL effect split by odors per KC (completed)
- E75: the glomerulus profile of APL inhibition (completed)
- E76: the data side of the main target (completed)
- E77: the input side of the error common to all wirings (completed)
- E78: the high per-claw knee without a dead zone (completed)
- E79: the APL calyx maps against the connectome (completed)
- E80: the flies' pulse in the model and the remaining candidates for the common error (completed)
- E81: the flies' variability across the three repeats (completed)
- E82: the flies' recording protocol in the model (completed)
- E83: the input and APL's glomerulus profile fitted on several wirings at once (completed)
- E84: the time course of the APL effect in the flies' traces (completed)
- E85: the ORN input as a population of flies (completed)
- E86: the controls and the replication of the reduced searched input (completed)
- E87: the form of APL's inhibition in the flies' own responses (completed)
- E88: the common error split into who responds and how strongly (completed)
- E89: the co-response read with a checked estimate and the breadth weighting inside the models' APL (completed)
- E90: the model's stages against the flies' stages (completed)
- E91: APL's inhibition on the KC's summed drive (completed)
- E92: the claw-to-soma steps read like for like and APL's inhibition as a gain at the claw (completed)
- E93: the measured input for the glomeruli without ORN input (completed)
- E94: the PN boutons' share of APL's inhibition (completed)
- E95: APL's inhibition as a static threshold raise per KC (completed)
- E96: APL's synapses on the KCs outside the claws (completed)
- E97: the glomeruli's shares of the claws in other connectomes (completed)
- E98: the strength of APL's response in the flies against the model's APL (completed)
- E99: the evenness of APL's weights among KCs and over a KC's claws (completed)
- E100: the flies' APL at the weak odors and at the panel's concentrations (completed)
- E101: the flies' APL against their KC claws in the dual-colour recordings (completed)
- E102: the antennal lobe's normalization at the strength the flies' APL asks for (completed)
- E103: the flies' APL across odors in the held-out vial series (completed)
- E104: the flies' KCs beside their APL along concentration (completed)
- E105: the KCs' response rates at the weak odors read like for like (completed)
- E106: the gap in ρ on odor-odor distances read by what could close it (completed)
- E107: the four validation2 odors in the panel their ORN input was recorded in (completed)
- E108: paa's input at the flies' concentration (completed)
- E109: the input of paa, B-myr and 2-but searched for ρ on odor-odor distances on held-out wirings and recordings (completed)
- E110: KC-KC inhibition held at zero in the best family (completed)
- E111: a residual APL output in the blocked flies in place of KC-KC inhibition (completed)
- E112: ρ on odor-odor distances read as the recordings are made (completed)
- E113: the searched input of paa, B-myr and 2-but inside the ORN flies' spread, reduced and fitted again (completed)
- E114: a compressive map from the ORN recordings to the input rates (completed)
- E115: the megamat gap against two sets of flies and the yardstick of the price in response rate ρ (completed)
- E116: the input of paa and B-myr searched against a second set of flies and taken from Hallem's receptor data (completed)
- E117: the megamat odors' input searched for ρ on odor-odor distances (not started; set aside)
- E118: the KC types in the best family and in the recordings (completed)
- E119: the model's boutons, claws and claw-to-soma step against the per-ROI recordings (completed)
- E120: the bouton stage held to the recorded boutons (completed)
- E121: the rise of the input by odor and by glomerulus (completed)
- E122: one feedback neuron that survives the block in place of KC-KC inhibition (completed)
- E123: the form of the inhibition among KCs: draws of the shuffle, random sparse matrices and the inhibition as a part of APL (completed)
- E124: the inhibition among KCs as a part of APL, fitted with a KC-KC scale for each condition (completed)
- E125: the part of the inhibition among KCs that outlasts the block: a pooled neuron or a KC's own feedback in place of the matrix (completed)
- E126: the ladder of the pooled survivor: one neuron per KC type along the dose and KC groups without type (completed)
- E127: an expansive output at the PN boutons (completed)
- E128: the flies' bouton totals by tuning group (completed)
- E129: the inhibition that outlasts the block reduced to a static level (completed)
- E130: the best family on the male CNS's two calyces (completed)
- E131: MB-C1's two cells beside the inhibition among KCs (completed)
- E132: recurrent excitation among KCs with a pooled inhibition (completed)
- E133: the differences between the hemibrain and the male CNS's left calyx moved one at a time (completed)
???

## In brief {#brief}

The experiments of this part were read on two targets that have since been replaced: the two KC distance matrices and the block until 2026-11-09, and then the per-pair APL effect until 2026-11-24. Since then the target is the recorded populations at every stage, and the APL effect is a test that gates nothing. Each finding says how firm it is, and [later work](#later) qualifies several. The experiments behind each section are named [at the end](#notes).

1. **In the flies, APL's output thins every odor's response alike and moves every pair of odors apart.** With APL output blocked (TNT), {{data:noise_rate_ratio_fraction ~ .1f}} times as many KCs respond, by about the same factor for every odor. *How firm: {{data:n_recordings_ctrl ~ w}} recordings of control flies and {{data:n_recordings_tnt ~ w}} with APL output blocked (TNT), on the APL16 panel only.*

2. **One group of pairs is moved further than the common trend: the block.** The nine pairs of a fruity ester with a small ester lie {{data:block ~ +.3f}} above the monotone relation between the two KC matrices. *How firm: told from zero as a group, and about half of it goes with single odors.*

3. **The effect is made at the odor's onset, and the flies' own responses give its form:** an inhibition that all KCs share and that grows with the odor's response. *How firm: held on recordings that the form was not chosen on. Put into a model, it does no better than the model's own APL.*

4. **A model with one APL at the connectome's weights gives about a quarter of the flies' mean effect and no block.** Three additions made the best family: an APL weighted by each KC's breadth, APL's inhibition of the PN boutons, and an inhibition among KCs that outlasts the block. *How firm: {{E72/population.csv:group=all:n_wirings ~ w}} wirings, each fitted alone, on the APL16 panel only.*

5. **Most of the missing mean was the reading.** Raw spike counts were compared with a calcium signal. Through the calibrated readout the best family has the flies' mean effect, inside the realism bands. *How firm: on all eight wirings. Which reading the target takes was never settled.*

6. **The pattern across pairs is not matched, and nothing moved it where it was not fitted.** The family's pattern part is {{E72/population.csv:group=all:cal_pattern ~ .3f}} against a floor of {{data:apl_effect_pattern_floor ~ .3f}}, where lower is better: too little effect among the esters and too much among the alcohols. *How firm: every change was tested on held-out wirings and on halves of the recordings, and one held, at about half the size that its test asked.*

7. **The inhibition among KCs is needed, and no carrier for it is named.** Without it the pattern part rises from {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=cal:all_pattern ~ .3f}} to {{E110_no_kckc/readings.csv:kind=B;unit=all8;readout=cal:all_pattern ~ .3f}}, which is worse. *How firm: held on eight wirings, and found again under the stage target (part 2). The order among the forms that nearly replace it is a lead.*

8. **The family's APL differs from the flies' APL where the two can be compared.** It acts mostly at the PN boutons, and it keeps its strength along concentration where the flies' APL loses about half. *How firm: on all eight wirings. The concentration reading rests on one session's estimate of paa's input.*

9. **The gap in ρ on odor-odor distances follows the model's input.** The pairs of paa and B-myr carry about half of it. *How firm: read on three panels. A searched input held on held-out wirings and recordings, at a price in response rate ρ. Every such number involves paa's substituted concentration.*

## What blocking APL output does in the flies {#flies}

KC somata were imaged for the odors of the APL16 panel in control flies and in flies whose APL output is blocked by tetanus toxin. The distance between two odors is one minus the cosine similarity of their KC population responses, taken per recording and averaged over the recordings. The model's input for paa, euc and -aPine was recorded at other concentrations than the KC flies were given, which bears on [every model number that involves them](#caveats).

![The KC data behind the per-pair APL effect (odors in group order). Left: KCs, control flies (APL on). Middle: KCs, APL output blocked (TNT) (APL off). Right: the per-pair APL effect, APL on minus APL off; red marks a pair that APL output moves apart, blue one that it would bring closer, and every pair is red.](results/apl_effect/matrices/data.png)

| statistic | KC data | interval over resampled recordings |
|---|---|---|
| response rate, control flies / APL output blocked (TNT) | {{data:noise_ctrl_frac ~ .3f}} / {{data:noise_tnt_frac ~ .3f}} | — |
| ratio of the two response rates | {{data:noise_rate_ratio_fraction ~ .2f}} | {{data:noise_rate_ratio_fraction.lo ~ .2f}} to {{data:noise_rate_ratio_fraction.hi ~ .2f}} |
| mean distance between two odors, control flies / APL output blocked (TNT) | {{data:ctrl_mean_dist ~ .2f}} / {{data:tnt_mean_dist ~ .2f}} | — |
| ρ on odor-odor distances between the two KC matrices | {{data:rho_ctrl_tnt ~ .2f}} | — |
| mean per-pair APL effect | {{data:apl_effect_mean ~ +.3f}} | {{data:apl_effect_mean.lo ~ +.3f}} to {{data:apl_effect_mean.hi ~ +.3f}} |
| the block | {{data:block ~ +.3f}} | {{data:block.lo ~ +.3f}} to {{data:block.hi ~ +.3f}} |
| floor of the APL-effect loss / of its pattern part | {{data:apl_effect_rmse_floor ~ .3f}} / {{data:apl_effect_pattern_floor ~ .3f}} | — |

**A thinning that is the same for every odor.** Blocking APL output multiplies each odor's response rate by about the same factor: its spread across the odors is {{data:supp_spread ~ .2f}}, where the recordings' noise alone gives {{data:supp_noise ~ .2f}}. The order of the pairs is largely kept. About half of the gain in similarity follows from the higher response density alone.

**The block is a group effect.** All nine fruity × small-ester pairs lie above the monotone relation. With each odor's own deviation taken out, {{diff:yang_pair/summary.csv:statistic=block_predicted_from_odors:value -- yang_pair/summary.csv:statistic=block_mean_resid:value ~ +.3f}} of the block's {{data:block ~ +.3f}} is left, narrowly told from zero.

**The effect is made early.** In the flies' traces it is largest during the odor pulse: without the trial noise its mean is {{E84/effect_by_window.csv:subset=all;units=z;estimator=noise_free;window=pulse;statistic=effect_mean:value ~ +.3f}} over the pulse and {{E84/effect_by_window.csv:subset=all;units=z;estimator=noise_free;window=target;statistic=effect_mean:value ~ +.3f}} in the later window that the target uses.

**Its form can be read from the flies alone.** An inhibition that every KC shares, growing with the odor's response over all KCs, turns the responses with APL output blocked (TNT) into the control flies' distances. An inhibition among KCs of similar tuning is not what the recordings show.

## What a model needs for it {#model}

The model runs ORNs, PNs, PN boutons, KC claws and KC somata on the hemibrain's wiring, with one APL neuron that inhibits the claws and the boutons. Blocking APL is modelled as setting its output weights to zero with nothing tuned again.

The models on the APL16 panel. Lower is better for the loss and its pattern part. The three earlier models are single runs on the hemibrain's wiring, and the family's columns read the mean over its eight wirings, as the flies' matrices are means over recordings.

| | | the earlier models, raw spike counts {span=3} | the best family, eight wirings {span=2} |
| statistic | KC data | the baseline:<br>one APL at the<br>connectome's weights | the first joint fit:<br>breadth weighting and<br>inhibition among KCs | the reference model:<br>with a per-claw threshold<br>and an oracle gain | raw spike counts | calibrated readout |
|---|---|---|---|---|---|---|
| mean per-pair APL effect | {{data:apl_effect_mean ~ +.3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:spike_counts_cosine__apl_effect_mean ~ +.3f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:spike_counts_cosine__apl_effect_mean ~ +.3f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:spike_counts_cosine__apl_effect_mean ~ +.3f}} | {{E72/population.csv:group=all:raw_mean ~ +.3f}} | {{E72/population.csv:group=all:cal_mean ~ +.3f}} |
| APL-effect loss | floor {{data:apl_effect_rmse_floor ~ .3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:spike_counts_cosine__apl_effect_rmse ~ .3f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:spike_counts_cosine__apl_effect_rmse ~ .3f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:spike_counts_cosine__apl_effect_rmse ~ .3f}} | {{E72/population.csv:group=all:raw_loss ~ .3f}} | {{E72/population.csv:group=all:cal_loss ~ .3f}} |
| pattern part of the loss | floor {{data:apl_effect_pattern_floor ~ .3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:spike_counts_cosine__apl_effect_rmse_centered ~ .3f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:spike_counts_cosine__apl_effect_rmse_centered ~ .3f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:spike_counts_cosine__apl_effect_rmse_centered ~ .3f}} | {{E72/population.csv:group=all:raw_pattern ~ .3f}} | {{E72/population.csv:group=all:cal_pattern ~ .3f}} |
| the block | {{data:block ~ +.3f}} | {{E13:bouton_base:spike_counts_cosine__block_fruity_small_iso ~ +.3f}} | {{E10:k2:spike_counts_cosine__block_fruity_small_iso ~ +.3f}} | {{E44/fits.csv:tag=thr40_gain1.5_rate0.068_k2_cap3:spike_counts_cosine__block_fruity_small_iso ~ +.3f}} | {{E72/population.csv:group=all:raw_block ~ +.3f}} | {{E72/population.csv:group=all:cal_block ~ +.3f}} |
| response rate, APL on / APL off | {{data:noise_ctrl_frac ~ .3f}} / {{data:noise_tnt_frac ~ .3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:rate_on ~ .3f}} / {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:rate_off ~ .3f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:rate_on ~ .3f}} / {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:rate_off ~ .3f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:rate_on ~ .3f}} / {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:rate_off ~ .3f}} | {{E72/population.csv:group=all:rate_on ~ .3f}} / {{E72/population.csv:group=all:rate_off ~ .3f}} | {{E72/population.csv:group=all:rate_on ~ .3f}} / {{E72/population.csv:group=all:rate_off ~ .3f}} |
| response rate ρ, APL on | — | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:rate_rho_on ~ .2f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:rate_rho_on ~ .2f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:rate_rho_on ~ .2f}} | {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=raw:run_rate_rho_on ~ .2f}} | {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=raw:run_rate_rho_on ~ .2f}} |
| APL16 distance matrices | !button[KC data](results/apl_effect/matrices/data.png) | !button[matrices](results/apl_effect/matrices/E13_bouton_coincidence__bouton_base.png) | !button[matrices](results/apl_effect/matrices/E10_joint_fit__k2.png) | !button[matrices](results/apl_effect/matrices/E44_operating_point__thr40_gain1.5_rate0.068_k2_cap3.png) | !button[matrices](results/apl_effect/matrices/stage__E136__family.png) | |

**The realism bands** ask for a response rate with APL on between {{const:kcq/apl_effect.py:RATE_ON_BAND.0 ~ .3f}} and {{const:kcq/apl_effect.py:RATE_ON_BAND.1 ~ .3f}}, a response rate with APL off of {{const:kcq/apl_effect.py:RATE_RATIO_BAND.0 ~ .1f}} to {{const:kcq/apl_effect.py:RATE_RATIO_BAND.1 ~ .1f}} times that, and a response rate ρ with APL on of {{const:kcq/apl_effect.py:RATE_RHO_MIN ~ .2f}} or more. The fourth asks that the number of odors per KC be distributed no further from the flies' than in the most atypical recording. The baseline is outside the fourth, and the other columns are inside all four.

**One APL at the connectome's weights acts as a uniform gain.** The baseline moves the pairs apart by about a quarter of the flies' mean and gives no block.

**Three additions make the best family.**

- **Breadth-weighted APL** makes each KC's weight from APL grow with how broadly the KC responds without APL. It carries the mean: with the weighting removed and the response rates held, the family's mean effect falls from {{E89/readings_C.csv:arm=C1;weighting=F_k2;unit=S;readout=cal:mean_effect ~ +.3f}} to {{E89/readings_C.csv:arm=C1;weighting=none;unit=S;readout=cal:mean_effect ~ +.3f}} on four of its wirings, away from the flies' {{data:apl_effect_mean ~ +.3f}}.
- **APL's inhibition of the PN boutons** sets how many KCs are released when APL is removed, and the family's match needs it at about its fitted strength.
- **An inhibition among KCs that outlasts the block,** weighted by the hemibrain's synapse counts between KCs, gives the block and the pattern ([below](#second-inhibition)). An oracle had shown what has to be removed: the KCs that respond to both ester groups with APL off.

**The missing mean was mostly the reading.** Through the calibrated readout the family's mean effect is the flies', with the pattern part unchanged. A firing ceiling set from whole-cell recordings does the same at the source. Both remove the block of the reference model, which a few over-driven KCs had carried.

**The best family is a family, not one wiring.** Fitted again on seven re-drawn wirings it ends near the same loss, and one wiring's loss carries a term from the draw as large as the margins between fits. Scored alone, the wirings have pattern parts of {{min:E72/stats_variants.csv:*:cal_pattern ~ .3f}} to {{max:E72/stats_variants.csv:*:cal_pattern ~ .3f}}, {{E135_antennal_lobe_dendrites/writeup_values.csv:arm=family;stage=kc_soma;panel=apl16;condition=apl_effect;statistic=cal_apl_effect_rmse_centered_mean:value ~ .3f}} on average, which is the reading of parts 2 and 3. From then on a change counted only if it held on wirings and on a half of the recordings that it was not chosen on.

**What all eight wirings get wrong is the same.** Through the readout the family's effect is too small among 2h, IaA, pa, eb, ep and ms, the pairs of the block and around it, and too large among 1-8ol, 1-5ol, 1-6ol and 6al. Nearly all of that common error is shape: its amplitude part is {{E93/spread.csv:input=I0;unit=all8;readout=cal;pairs=all;target=z8:amplitude ~ .3f}} and its shape part {{E93/spread.csv:input=I0;unit=all8;readout=cal;pairs=all;target=z8:shape ~ .3f}}. The family's own block is smaller than the flies' through the readout.

![Left: the error common to the eight wirings, per pair: the per-pair APL effect of the mean over the wirings minus the KC data's, both means removed, under the calibrated readout (blue: the model's effect is too small; red: too large). Right: the correlation over the pairs between each wiring's per-pair error and the common error.](results/E72_wiring_population/E72_common_error.png)

**One change held where it was not fitted, and it is small.** An input searched glomerulus by glomerulus lowers the pattern part on other wirings and on the half of the recordings that its search never saw, by {{E86/gate.csv:change=gate:g ~ .4f}} where its test asked {{lit:0.003 # GATE_GAIN in experiments/E86_reduced_input_candidate.py, a tuple assignment that a const: key cannot read ~ .3f}}. The entries that its searches agree on have no support in recordings of the PN dendrites.

**Two mechanisms of the first target are not in the best family:** a per-claw threshold and an oracle gain on the glomeruli of the weak-input odors. Both cost ρ on odor-odor distances or response rate ρ, and the best fit to the APL effect has neither.

### The inhibition that outlasts the block {#second-inhibition}

What stands in the place of the best family's inhibition among KCs, through the calibrated readout, on all eight wirings against all recordings. Both response rates are held in every row, and a row is at fixed scales unless it says fitted.

| in the place of the inhibition among KCs | pattern part<br>(lower is better) | mean per-pair<br>APL effect | what it shows |
|---|---|---|---|
| KC data | floor {{data:apl_effect_pattern_floor ~ .3f}} | {{data:apl_effect_mean ~ +.3f}} | — |
| the best family: the hemibrain's matrix, with APL on and off | {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=cal:all_pattern ~ .3f}} | {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=cal:mean_effect ~ +.3f}} | the reference |
| nothing, with the rest fitted again | {{E110_no_kckc/readings.csv:kind=B;unit=all8;readout=cal:all_pattern ~ .3f}} | {{E110_no_kckc/readings.csv:kind=B;unit=all8;readout=cal:mean_effect ~ +.3f}} | needed |
| a residual APL output in the blocked flies, fitted | {{E111/readings.csv:kind=C;unit=all8;readout=cal:all_pattern ~ .3f}} | {{E111/readings.csv:kind=C;unit=all8;readout=cal:mean_effect ~ +.3f}} | the fit sets the residue near zero |
| one neuron that pools all KCs | {{E123/readings.csv:kind=U;unit=all8;readout=cal:all_pattern ~ .3f}} | {{E123/readings.csv:kind=U;unit=all8;readout=cal:mean_effect ~ +.3f}} | recovers most of the gain and misses its class |
| the matrix with its partners shuffled within pairs of KC types, the first of four draws | {{E123/readings.csv:kind=SH0;unit=all8;readout=cal:all_pattern ~ .3f}} | {{E123/readings.csv:kind=SH0;unit=all8;readout=cal:mean_effect ~ +.3f}} | keeps the gain, and costs response rate ρ |
| the matrix with APL on only, fitted | {{E124/readings.csv:kind=A2;unit=all8;readout=cal:all_pattern ~ .3f}} | {{E124/readings.csv:kind=A2;unit=all8;readout=cal:mean_effect ~ +.3f}} | keeps a little over half of the gain |
| one static level for all KCs in the blocked flies | {{E129/readings.csv:kind=G;unit=all8;readout=cal:all_pattern ~ .3f}} | {{E129/readings.csv:kind=G;unit=all8;readout=cal:mean_effect ~ +.3f}} | no better than nothing |
| MB-C1's two cells beside the matrix, at the matrix's weight | {{E131/readings.csv:kind=B100;unit=all8;readout=cal:all_pattern ~ .3f}} | {{E131/readings.csv:kind=B100;unit=all8;readout=cal:mean_effect ~ +.3f}} | costs |

**What the rows say together.** What outlasts the block has to follow the KCs' spikes during the odor and to couple KCs to one another. It need not be the hemibrain's partners, and up to about half of its weight may be one neuron per KC type. The forms that keep the gain differ by a few thousandths, so their order is a lead.

**No carrier is named.** MB-C1, the one other calyx neuron in the tables, lands on the γ KCs and silences them as its weight grows. The one inhibition among KCs shown in flies acts at the γ KCs' axons, and its receptor's knockdown had no effect in the calyx dendrites (Manoim et al. 2022). Whether the toxin's block of APL is complete has not been checked.

### On a second mapped brain {#second-brain}

Fitted on the male CNS's two calyces as they are, the family's pattern part is {{E130/fits/malecns-right_s2/fits.csv:cx-malecns-right_rate0.068_aplboth_kcm-malecns-right_k2_cap3_s2:fit_apl_cal_pattern ~ .3f}} on the right calyx, inside the eight wirings' range of {{min:E72/stats_variants.csv:*:cal_pattern ~ .3f}} to {{max:E72/stats_variants.csv:*:cal_pattern ~ .3f}}, and {{E130/fits/malecns-left/fits.csv:cx-malecns-left_rate0.068_aplboth_kcm-malecns-left_k2_cap3:fit_apl_cal_pattern ~ .3f}} on the left, above it, where lower is better. The inhibition among KCs helps on both.

The left calyx's distance sits on the pairs of 2-but, paa and B-myr, and with the hemibrain's values of APL's weight by glomerulus at the boutons it loses more than half of it. That is a lead, which the later fits of such weights weaken ([below](#later)). Its further steps were set aside for work that holds on the hemibrain as well.

## The family's APL against the flies' APL {#flies-apl}

| statistic | the flies | the best family, eight wirings |
|---|---|---|
| share of what APL takes from the claws' drive that is taken at the PN boutons | not measured; the connectome puts {{E94/a2_connectome.csv:set=calyx, all:share_pn ~ .2f}} to {{E94/a2_connectome.csv:set=calyx, assigned, KCs with a type:share_pn ~ .2f}} of APL's calyx synapses on PN boutons | {{min:E94/a1_path.csv:wiring!=mean;wiring!=common:bouton_share ~ .2f}} to {{max:E94/a1_path.csv:wiring!=mean;wiring!=common:bouton_share ~ .2f}} |
| APL's response to paa diluted tenfold, over its response before the dilution | {{E98/a3_ratios.csv:ratio_id=V2;reading=order_matched;subset=all:ratio ~ .2f}} ({{E98/a3_ratios.csv:ratio_id=V2;reading=order_matched;subset=all:lo90 ~ .2f}} to {{E98/a3_ratios.csv:ratio_id=V2;reading=order_matched;subset=all:hi90 ~ .2f}}) | {{E98/comparison_table.csv:comparison=V2, paa at 10^-5 from validation2/diag:model_linear_min ~ .2f}} to {{E98/comparison_table.csv:comparison=V2, paa at 10^-5 from validation2/diag:model_linear_max ~ .2f}} |
| response rate of the γ KCs with APL on, beside the αβ KCs' | not measured | {{E118/by_type.csv:kc_type=g;wiring=population:rate_on ~ .3f}} beside {{E118/by_type.csv:kc_type=ab;wiring=population:rate_on ~ .3f}} |
| coefficient of variation of the PN boutons' summed response across megamat's odors | {{E119/a1_totals.csv:reading=flies:mean ~ .2f}} | {{E119/a1_totals.csv:reading=rate;pool=1;cond=on:mean ~ .2f}} |

**For a KC, the family's APL is close to a fixed raise of the threshold,** most of it made at the boutons. In the flies' own responses the inhibition grows with the odor's response instead. Holding the bouton path near the connectome's share has a price on the pattern part after every refit.

**Along concentration the family's APL is flatter than the flies', and the flatness is made before APL.** The model's antennal lobe evens out the odors' total drive, and APL follows it. Weakened until the family's APL falls as the flies' does, the normalization raises the pattern part from {{E102/b_readings.csv:unit=all8;kind=population;readout=cal;step=identity:z8_pattern ~ .3f}} to {{E102/b_readings.csv:unit=all8;kind=population;readout=cal;step=inhadd1000:z8_pattern ~ .3f}} at fixed scales, which is worse, and by less after a refit. Across odors the recordings of APL do not constrain the family, since their series disagree.

**At weak odors the reading decides.** Whether the family's KCs respond too little to weak input turns on the estimate of the input, the set of flies and how a response is counted.

**The γ KCs and the boutons.** The family holds its γ KCs at well under half of the αβ KCs' response rate with APL on, and no response rates by KC type have been measured. Its PN boutons are far more even across odors than the flies'. Part 2 begins there.

## The gap in ρ on odor-odor distances {#rho-gap}

| reading | APL on | APL off |
|---|---|---|
| the flies: ceiling from halves of the recordings | {{data:ctrl_ceiling ~ .2f}} | {{data:tnt_ceiling ~ .2f}} |
| the ORN input alone, Pearson correlation distance | {{E106/input.csv:input=orn_pearson;subset=all120:rho_on ~ .2f}} | {{E106/input.csv:input=orn_pearson;subset=all120:rho_off ~ .2f}} |
| the model's own input, cosine distance | {{E106/input.csv:input=input_cosine;subset=all120:rho_on ~ .2f}} | {{E106/input.csv:input=input_cosine;subset=all120:rho_off ~ .2f}} |
| the best family, eight wirings | {{E106/conditions.csv:family=family;reading=population;subset=all120:rho_on ~ .2f}} | {{E106/conditions.csv:family=family;reading=population;subset=all120:rho_off ~ .2f}} |
| the family without the pairs of paa and B-myr | {{E106/odors.csv:family=family;condition=on;odors=paa and B-myr:rho_without ~ .2f}} | {{E106/odors.csv:family=family;condition=off;odors=paa and B-myr:rho_without ~ .2f}} |
| change with a searched input of paa, B-myr and 2-but, on held-out wirings and recordings | {{E109/gate.csv:which=six;reference=I0;size=0.6:mean_gain_on ~ +.3f}} | {{E109/gate.csv:which=six;reference=I0;size=0.6:mean_gain_off ~ +.3f}} |
| change with three entries of that input lowered inside the ORN flies' spread, with no search | {{E113/gate.csv:name=D2:mean_gain_on ~ +.3f}} | {{E113/gate.csv:name=D2:mean_gain_off ~ +.3f}} |

**The gap is the input's.** The family's two ρ's are level with those of its own input's cosine distance. On two other panels it adds nothing to its input either. Against a second set of wild-type flies on megamat's pairs it has {{E115/a_two_sets.csv:reader=family;remy=corr;condition=on:rho_remy ~ .2f}} where the ORN input alone has {{E115/a_two_sets.csv:reader=input orn_pearson;remy=corr;condition=on:rho_remy ~ .2f}}, and the two sets of flies agree with each other at {{data:rho_ctrl_remy_soma ~ .2f}}. On validation2 it has {{E107/c_rhos.csv:panel=validation2;reader=family;reading=fitted;member=pop;remy=table_cos;set=136;subset=all:rho ~ .2f}} where the input has {{E107/a_rhos.csv:panel=validation2;reader=orn;remy=table_cos;set=136;subset=all:rho ~ .2f}}, for a ceiling of {{E107/a_ceilings.csv:panel=validation2;metric=cosine;set=136;subset=all:ceiling ~ .2f}}.

**paa and B-myr are held together by the input.** With APL on the family holds the two {{E107/a_verdict_pair.csv:reading=cosine on spike counts:distance ~ .2f}} apart, where the control flies hold them {{E107/a_verdict_pair.csv:source=control flies (Yang):distance ~ .2f}} apart. paa's concentration is not the reason. Wild-type flies given paa at the ORN input's own concentration hold the two {{E107/a_verdict_pair.csv:source=Remy, validation2 KC somata;reading=table_cos:distance ~ .2f}} apart, where that ORN input has them {{E107/a_verdict_pair.csv:source=ORN input (validation2, 36 glomeruli);reading=cosine:distance ~ .2f}} apart. An input for paa extrapolated to the KC flies' concentration raises the two ρ's by less than its test asked.

**A changed input raises both ρ's where it was not fitted, and leaves the APL effect where it was.** An input of the three odors, searched within a factor of two, carries to four other wirings and to the half of the recordings that its search never saw. Response rate ρ changes by as much as {{E109/gate.csv:which=six;reference=I0;size=0.6:worst_d_rate_rho_on ~ .3f}} from the family's {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=raw:run_rate_rho_on ~ .2f}}, about what control changes of the input cost.

## What did not work {#negatives}

Each row is a kind of change, with the first experiment that read it. The later experiments of each kind are in the key and in the APL16 Summary.

| what was changed | what it showed | how firm |
|---|---|---|
| where APL acts in space (local APL units) | the compartments of APL's arbor give the geometry of one APL, at any coupling | early model; the same later in the best family ([below](#later)) |
| the wiring (the PN→KC wiring substrate) | no wiring gives the flies' structure better than random wirings do, and a second brain's shares of the claws gain nothing | the hemibrain, its shuffles and the male CNS's shares |
| differences among KCs (KC heterogeneity) | thresholds and APL weights by KC type leave the geometry, and a threshold scaled to a KC's input costs the APL effect | not adopted |
| time (the readout window and time constants) | neither the window, the pulse, APL's time constant nor the rise of the input makes the block or the common error | the model and the flies' traces agree |
| feedback from outside the calyx (structured centrifugal input to the calyx) | the lateral horn's cells that project to the calyx are broadly tuned: their inhibition changes nothing at the KC somata, and at the boutons it silences single odors | early model |
| the algebra of APL's inhibition (divisive APL inhibition) | a division acts as a shift of the threshold, and in the best family a gain at the claw or at the boutons costs | four wirings; none went on to the held-out ones |
| what drives APL (KC-spike-driven APL) | the KCs' spikes even the suppression across odors and leave the structure, and an even suppression and the block compete | first target; read again later ([below](#later)) |
| the transfer at the bouton and the claw (bouton vesicle depletion) | depletion and a cap on a claw move every statistic the wrong way, and a hard knee about doubles the pattern part | closed for the APL effect; read again for the flies' pulses ([below](#later)) |
| APL's weight by glomerulus (the glomerulus profile of APL inhibition) | a fitted profile does not predict the pairs of an odor left out | held-out odors, wirings and recordings; the same later for fitted gains ([below](#later)) |
| the input (the input side of the error common to all wirings) | no fixed change lowers the pattern part, and each ORN fly's own input and measured responses for empty glomeruli are level | eight wirings; one searched input held, small ([above](#model)) |
| the first target's other statistics (the block target through the noise; the glomerulus pairs behind the natural-source alignment) | fitting the block through the flies' trial noise does not find a noise-robust one, and the alignment of the KC distances with natural-source statistics depends on the embedding | set aside with the first target |

## How the work that followed bears on these findings {#later}

What parts 2 and 3 found that bears on a finding of this part. None is overturned. The nearest to a contradiction is whether the partners of the inhibition among KCs matter, and neither verdict is firm.

| finding of this part | what the work that followed found | where |
|---|---|---|
| the family's standing on the APL effect | every setting that lowers megamat's stage error raises the pattern part: the family fitted to megamat's stages reads {{E136/measure_strength/writeup_values.csv:arm=A1;stage=kc_soma;panel=apl16;condition=apl_effect;half=all;statistic=apl_effect_pattern_mean:value ~ .3f}} against the family's {{E135_antennal_lobe_dendrites/writeup_values.csv:arm=family;stage=kc_soma;panel=apl16;condition=apl_effect;statistic=cal_apl_effect_rmse_centered_mean:value ~ .3f}}, both as the mean of the wirings scored alone | part 2 |
| the family's standing among models | a ranking on the APL effect is not a ranking on the stages: read as populations at every megamat stage the family is about one fly's distance from the flies, with a megamat stage error of {{E134_population_baseline/writeup_stage_error.csv:group=megamat_held;wiring=model:stage_error_strength ~ .3f}}, where a fly against the other flies reads one | part 2 |
| the antennal lobe's normalization, priced here on the APL effect | weakened, it is the one change that lowers megamat's stage error where it was not fitted | part 2 |
| the bouton path, needed at its fitted strength | in the fit to megamat's stages its share falls from {{E195/writeup_holds.csv:name=F-S;panel=megamat:base_bouton_share_screen ~ .2f}} to {{E195/writeup_holds.csv:name=A1-S;panel=megamat:base_bouton_share_screen ~ .2f}} on megamat | part 3 |
| the inhibition among KCs, needed whoever the partners | it stays, larger, and neither a pooled neuron nor the shuffled matrix holds in its place; the shuffle also evens the KCs' summed inhibition and removes the matrix's reciprocity, so which part of that structure carries the hold is not separated | part 2 |
| the family's co-responders match the flies' | on the APL16 panel only: at megamat's and validation2's somata its KCs respond together more often than the flies', and an oracle on APL's weights removes about half of that excess at megamat while the APL16 panel's somata pay | part 2 |
| a local APL changes nothing | the same in the best family, at any coupling | part 2 |
| a per-claw threshold is not in the family | it brings the KCs that respond together nearer the flies only at a cost on megamat's stage error | part 2 |
| the KCs' spikes as APL's drive leave the structure | megamat's stage error does not tell the drives of APL apart | part 3 |
| a fitted profile of APL's weight by glomerulus does not predict an odor left out | gains by glomerulus to and from APL fit the odors that they are given and do not keep their fall on odors left out, which weakens the lead at the second brain's boutons | part 3 |
| the breadth weighting, the family's setting hardest to defend | no rule on a KC's own activity makes it | part 3 |
| a depletion at the PN boutons, closed for the APL effect | at the flies' pulses it is in both settings that hold as scored, each a near-tie with no measurement behind its value | part 3 |
| the firing ceiling gives the readout's mean at the source | it is one of two candidate bounds on the late firing of a model run for seconds, and neither is chosen | part 3 |
| every number of this part is of a model run for {{json:results/E175_flies_pulse_stages/lock.json:identity_pulse ~ .1f}} s, where the APL16 panel's flies were given {{json:results/E175_flies_pulse_stages/lock.json:pulses.apl16 ~ .0f}} s | the half-second pulse stays the reading of record; through the calibrated readout the family's pattern part reads {{E192/writeup_apl16.csv:name=family;reading=T:cal_pattern_mean ~ .3f}} at the half-second pulse and {{json:results/E181_bound_and_depletion_terms/descriptions.json:price.flies.fitted-dep0.01-ceil3.by_target.z8.family_T ~ .3f}} at the flies' pulses, on its held-out wirings; at megamat's stages every model reads further from the flies at the flies' pulses | part 3 |

## Caveats {#caveats}

- **Concentrations.** The ORN input for paa was recorded at a tenth of the concentration that the KC flies were given, and for -aPine and euc at a half and a quarter of a log10 unit above it. Every statistic over all pairs of the panel is affected, and most of all the pairs of paa, which carry much of the gap in ρ on odor-odor distances.
- **One mapped brain carries the family.** Seven of its eight wirings are shuffles of the hemibrain's, and on a second brain one calyx of two is outside their range.
- **The block is chronic in the flies and acute in the model.** The flies' doubled response rate argues against a full compensation.
- **The recordings' unit moves the mean and not the pattern.** Each KC's trace is z-scored over its whole recording. In units of each KC's baseline noise the flies' mean effect is {{data:noise_apl_effect_mean ~ +.3f}} for {{data:apl_effect_mean ~ +.3f}}, with ρ={{data:noise_apl_effect_rho_vs_z ~ .2f}} on the per-pair APL effect between the two units.
- **Two recordings stand apart.** Two of the {{data:n_recordings_tnt ~ w}} recordings with APL output blocked (TNT) are stronger than the others and decay faster. Results that depend on them were given with and without them.
- **Some readings are withheld, and some recordings were not read.** Two readings of APL's maps in the calyx rest on connectome tables whose use is on hold, and nothing is concluded from them. Every count used here is from the hemibrain or the male CNS. Further recordings of the panel, outside the lab's database, wait on a check of their quality.
- **What the realism bands do not see.** With APL off the family's responses sit in fewer KCs than the flies'. Its breadth weighting spreads APL's weight very unequally and is its setting hardest to defend.

## What stays open {#open}

**No experiment is running, and none waits to be run.** A word from those who direct the project, new data or a new form would start work again. Four questions of this part stay open.

- **Whether flies silence their γ KCs as the family does.** No response rates by KC type have been measured.
- **What carries the inhibition that outlasts the block.** MB-C1 driven by the PNs and the KCs together, and the multiglomerular PNs, were never run.
- **The input of paa, euc and -aPine at the concentrations that the KC flies were given.** A fit cannot decide it, and new recordings are outside the limits that this work was given.
- **How the APL effect is read.** The choices of its unit and its reading were never made. Since it became a test it is read through the calibrated readout, at the half-second pulse.

**Three options stay closed until one of those who direct the project opens them:** MB-C1 as a named carrier of the inhibition among KCs, which bears on this part, the flies' pulses as the reading of record, and a PN time course inside one run (part 3).

## Notes kept for the report that bear on this part {#notes}

The notes kept for the final report that bear on this part, with where each is used. The fold under the table names the experiments behind each section.

| note | where it bears on this part |
|---|---|
| the APL16 Summary, kept as it stood on 2026-11-25 | the long form of this part, with a section for each experiment |
| the digests of what was learned since the main goal's changes, and from the recordings that arrived later | the common error, and the recordings' unit, time course and maps of APL, at more length |
| how the KC responses of the APL16 panel are made | the caveat on the recordings' unit |
| how two sets of KC recordings agree | the yardstick for megamat's pairs in the section on the gap |
| the coincidence rule at the claws; bouton depletion and PN spiking | the per-claw threshold, and the depletion row of "What did not work" |
| response rates by KC type in three models | the γ row of the table on APL, and the first open question |
| what Manoim et al. 2022 measured in the calyx; MB-C1's inputs and the multiglomerular PNs | the carrier of the inhibition among KCs |
| the reply on glomerulus-specific APL weights | its first answer rests on this part's fitted profile of APL's weight by glomerulus, and its later sections are part 3's |

??? The experiments behind each section, by their names in the key
The rows of "What did not work" name their own.

| section | experiments |
|---|---|
| What blocking APL output does in the flies | the data-only confound controls; the time course of the APL effect in the flies' traces; the form of APL's inhibition in the flies' own responses |
| What a model needs for it: the earlier models | the bouton base with claw coincidence; the joint fit to both matrices; the combined model with interpretable bounds; the operating point |
| the three additions | APL inhibition of PN boutons, the drive-dependent APL gain; KC–KC lateral inhibition; breadth-weighted APL; the co-response read with a checked estimate and the breadth weighting inside the models' APL; oracle co-responder suppression |
| the reading and the family | the compressive readout of the model's spike counts; the firing ceiling for the KCs; the APL-effect fits; the APL-effect fit on re-drawn wirings |
| the common error and the change that held | the measured input for the glomeruli without ORN input; the controls and the replication of the reduced searched input |
| the two mechanisms left out | per-claw saturation and the per-claw threshold; the oracle glomerulus gain for the weak-input odors |
| The inhibition that outlasts the block: what stands in its place | KC-KC inhibition held at zero in the best family; a residual APL output in the blocked flies in place of KC-KC inhibition; one feedback neuron that survives the block in place of KC-KC inhibition; the form of the inhibition among KCs: draws of the shuffle, random sparse matrices and the inhibition as a part of APL; the inhibition among KCs as a part of APL, fitted with a KC-KC scale for each condition |
| what has to outlast the block, and MB-C1 | the part of the inhibition among KCs that outlasts the block: a pooled neuron or a KC's own feedback in place of the matrix; the ladder of the pooled survivor: one neuron per KC type along the dose and KC groups without type; the inhibition that outlasts the block reduced to a static level; MB-C1's two cells beside the inhibition among KCs |
| On a second mapped brain | the best family on the male CNS's two calyces; the differences between the hemibrain and the male CNS's left calyx moved one at a time |
| The family's APL against the flies' APL: its sites and its strength | the PN boutons' share of APL's inhibition; the strength of APL's response in the flies against the model's APL; the antennal lobe's normalization at the strength the flies' APL asks for; the flies' APL at the weak odors and at the panel's concentrations; the flies' APL across odors in the held-out vial series |
| weak odors, the KC types and the stages | the KCs' response rates at the weak odors read like for like; the KC types in the best family and in the recordings; the model's boutons, claws and claw-to-soma step against the per-ROI recordings |
| The gap in ρ on odor-odor distances | the gap in ρ on odor-odor distances read by what could close it; the four validation2 odors in the panel their ORN input was recorded in; paa's input at the flies' concentration; the input of paa, B-myr and 2-but searched for ρ on odor-odor distances on held-out wirings and recordings; the searched input of paa, B-myr and 2-but inside the ORN flies' spread, reduced and fitted again; the megamat gap against two sets of flies and the yardstick of the price in response rate ρ |
| Caveats: the pulse, the recordings' unit and the withheld readings | the flies' pulse in the model and the remaining candidates for the common error; the flies' recording protocol in the model; the per-KC normalization of the recordings; the data side of the main target; the APL calyx maps against the connectome |
???
