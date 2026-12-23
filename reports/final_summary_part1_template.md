# Final summary, part 1: the APL16 panel and the APL effect

last model experiment: {{meta:last_experiment}}, edited: {{meta:generated}}. A draft of the first of three parts: what blocking APL output does in the flies, and what a model needs for it. Parts 2 and 3 cover the work on the recorded stages that followed.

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
%%%

??? Experiment key: the ID of each experiment and the name used for it in this page
- E2: local APL units (completed)
- E4: the PN→KC wiring substrate (completed)
- E5: KC heterogeneity (completed)
- E6: the readout window and time constants (completed)
- E7: the data-only confound controls (completed)
- E12: breadth-weighted APL (completed)
- E14: oracle co-responder suppression (completed)
- E16: per-claw saturation and the per-claw threshold (completed)
- E18: bouton vesicle depletion (completed)
- E27: the oracle glomerulus gain for the weak-input odors (completed)
- E35: divisive APL inhibition (completed)
- E36: KC-spike-driven APL (completed)
- E65: the compressive readout of the model's spike counts (completed)
- E67: the APL-effect fits (completed)
- E69: the firing ceiling for the KCs (completed)
- E72: the APL-effect fit on re-drawn wirings, the model as a population of flies (completed)
- E75: the glomerulus profile of APL inhibition (completed)
- E77: the input side of the error common to all wirings (completed)
- E84: the time course of the APL effect in the flies' traces (completed)
- E86: the controls and the replication of the reduced searched input (completed)
- E87: the form of APL's inhibition in the flies' own responses (completed)
- E94: the PN boutons' share of APL's inhibition (completed)
- E98: the strength of APL's response in the flies against the model's APL (completed)
- E102: the antennal lobe's normalization at the strength the flies' APL asks for (completed)
- E105: the KCs' response rates at the weak odors read like for like (completed)
- E106: the gap in ρ on odor-odor distances read by what could close it (completed)
- E107: the four validation2 odors in the panel their ORN input was recorded in (completed)
- E109: the input of paa, B-myr and 2-but searched for ρ on odor-odor distances on held-out wirings and recordings (completed)
- E110: KC-KC inhibition held at zero in the best family (completed)
- E118: the KC types in the best family and in the recordings (completed)
- E119: the model's boutons, claws and claw-to-soma step against the per-ROI recordings (completed)
- E123: the form of the inhibition among KCs: draws of the shuffle, random sparse matrices and the inhibition as a part of APL (completed)
- E130: the best family on the male CNS's two calyces (completed)
- E131: MB-C1's two cells beside the inhibition among KCs (completed)
- E134: the models as populations at every recorded stage (completed)
- E136: the best family fitted to all megamat stages at once (completed)
- E141: the rise of the inhibition among KCs beside the weaker antennal-lobe normalization, along its dose and in other forms (completed)
- E162: a local APL in the best family: APL as the hemibrain's arbor units at the claws and the boutons, along the coupling (completed)
- E171: the oracle co-responder suppression in the best family under the stage target, with the same oracle on the family without its breadth weighting of APL (completed)
- E175: the megamat stages and the APL16 somata at the flies' pulses, window by window (completed)
- E193: the per-glomerulus gains to and from APL fitted on megamat, validation2 and the APL16 panel at once, with odors left out of all three as the test (completed)
- E195: APL driven by the KCs' spikes under the stage target, with and without the boutons' input to APL (completed)
???

## In brief {#brief}

The experiments of this part were read on two targets that have since been replaced: until 2026-11-09 the two KC distance matrices and the block, and from then until 2026-11-24 the per-pair APL effect. Since then the target is the recorded populations at every stage, and the APL effect is a test that no fit sees. Each finding says how firm it is.

- **In the flies, APL's output thins every odor's response alike and moves every pair of odors apart.** With APL output blocked (TNT), {{data:noise_rate_ratio_fraction ~ .1f}} times as many KCs respond, by about the same factor for every odor. How firm: a property of {{data:n_recordings_ctrl ~ w}} recordings of control flies and {{data:n_recordings_tnt ~ w}} with APL output blocked (TNT), on the APL16 panel only.
- **One group of pairs is moved further than the common trend: the block.** The nine pairs of a fruity ester with a small ester lie {{data:block ~ +.3f}} above the monotone relation between the two KC matrices. How firm: told from zero as a group, and about half of it goes with single odors.
- **The effect is made at the odor's onset, and the flies' own responses give its form:** an inhibition that all KCs share and that grows with the odor's response. How firm: held on recordings that the form was not chosen on. In a model it does no better than the model's own APL.
- **A model with one APL at the connectome's weights gives about a quarter of the flies' mean effect and no block.** Three additions made the best family: an APL weighted by each KC's breadth, APL's inhibition of the PN boutons, and an inhibition among KCs that outlasts the block. How firm: {{E72/population.csv:group=all:n_wirings ~ w}} wirings, each fitted alone, on the APL16 panel only.
- **Most of the missing mean was the reading.** Raw spike counts were compared with a calcium signal. Through the calibrated readout the best family has the flies' mean effect inside the realism bands. How firm: on all eight wirings. Which reading the target takes was never settled.
- **The pattern across pairs is not matched, and nothing moved it where it was not fitted.** The family's pattern part is {{E72/population.csv:group=all:cal_pattern ~ .3f}} against a floor of {{data:apl_effect_pattern_floor ~ .3f}}: too little effect among the esters and too much among the alcohols. How firm: every change was tested on held-out wirings and on halves of the recordings, and one held, at about half the size that its test asked.
- **The inhibition among KCs is needed, and no carrier for it is named.** Without it the pattern part rises to {{E110_no_kckc/readings.csv:kind=B;unit=all8;readout=cal:all_pattern ~ .3f}}. How firm: APL16 only, and the order among the forms that nearly replace it is a lead.
- **The family's APL differs from the flies' APL where the two can be compared.** It acts mostly at the PN boutons, and it keeps its strength along concentration where the flies' APL loses about half. How firm: on all eight wirings. The concentration reading rests on one session's estimate of paa's input.
- **The gap in ρ on odor-odor distances follows the model's input.** The pairs of paa and B-myr carry about half of it. How firm: a searched input held on held-out wirings and recordings, at a price in response rate ρ. Every such number involves paa's substituted concentration.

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

**A thinning that is the same for every odor.** Blocking APL output multiplies each odor's response rate by about the same factor: its spread across the odors is {{data:supp_spread ~ .2f}}, where the recordings' noise alone gives {{data:supp_noise ~ .2f}}. The order of the pairs is largely kept. About half of the gain in similarity follows from the higher response density alone (the data-only confound controls).

**The block is a group effect.** All nine fruity × small-ester pairs lie above the monotone relation. With each odor's own deviation taken out, {{diff:yang_pair/summary.csv:statistic=block_predicted_from_odors:value -- yang_pair/summary.csv:statistic=block_mean_resid:value ~ +.3f}} of the block is left, narrowly told from zero.

**The effect is made early.** In the flies' traces it is largest during the odor pulse: without the trial noise its mean is {{E84/effect_by_window.csv:subset=all;units=z;estimator=noise_free;window=pulse;statistic=effect_mean:value ~ +.3f}} over the pulse and {{E84/effect_by_window.csv:subset=all;units=z;estimator=noise_free;window=target;statistic=effect_mean:value ~ +.3f}} in the later window that the target uses (the time course of the APL effect in the flies' traces).

**Its form can be read from the flies alone.** An inhibition that every KC shares, growing with the odor's response over all KCs, turns the responses with APL output blocked (TNT) into the control flies' distances. An inhibition among KCs of similar tuning is not what the recordings show (the form of APL's inhibition in the flies' own responses).

## What a model needs for it {#model}

The model runs ORNs, PNs, PN boutons, KC claws and KC somata on the hemibrain's wiring, with one APL neuron that inhibits the claws and the boutons. Blocking APL is modelled as setting its output weights to zero with nothing tuned again.

The models on the APL16 panel. Lower is better for the loss and its pattern part. The three earlier models are single runs on the hemibrain's wiring.

| | | the earlier models, raw spike counts {span=3} | the best family, eight wirings {span=2} |
| statistic | KC data | the baseline:<br>one APL at the<br>connectome's weights | the first joint fit:<br>breadth weighting and<br>inhibition among KCs | the reference model:<br>with a per-claw threshold<br>and an oracle gain | raw spike counts | calibrated readout |
|---|---|---|---|---|---|---|
| mean per-pair APL effect | {{data:apl_effect_mean ~ +.3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:spike_counts_cosine__apl_effect_mean ~ +.3f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:spike_counts_cosine__apl_effect_mean ~ +.3f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:spike_counts_cosine__apl_effect_mean ~ +.3f}} | {{E72/population.csv:group=all:raw_mean ~ +.3f}} | {{E72/population.csv:group=all:cal_mean ~ +.3f}} |
| APL-effect loss | floor {{data:apl_effect_rmse_floor ~ .3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:spike_counts_cosine__apl_effect_rmse ~ .3f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:spike_counts_cosine__apl_effect_rmse ~ .3f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:spike_counts_cosine__apl_effect_rmse ~ .3f}} | {{E72/population.csv:group=all:raw_loss ~ .3f}} | {{E72/population.csv:group=all:cal_loss ~ .3f}} |
| pattern part of the loss | floor {{data:apl_effect_pattern_floor ~ .3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:spike_counts_cosine__apl_effect_rmse_centered ~ .3f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:spike_counts_cosine__apl_effect_rmse_centered ~ .3f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:spike_counts_cosine__apl_effect_rmse_centered ~ .3f}} | {{E72/population.csv:group=all:raw_pattern ~ .3f}} | {{E72/population.csv:group=all:cal_pattern ~ .3f}} |
| the block | {{data:block ~ +.3f}} | {{E13:bouton_base:spike_counts_cosine__block_fruity_small_iso ~ +.3f}} | {{E10:k2:spike_counts_cosine__block_fruity_small_iso ~ +.3f}} | {{E44/fits.csv:tag=thr40_gain1.5_rate0.068_k2_cap3:spike_counts_cosine__block_fruity_small_iso ~ +.3f}} | {{E72/population.csv:group=all:raw_block ~ +.3f}} | {{E72/population.csv:group=all:cal_block ~ +.3f}} |
| response rate, APL on / APL off | {{data:noise_ctrl_frac ~ .3f}} / {{data:noise_tnt_frac ~ .3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:rate_on ~ .3f}} / {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:rate_off ~ .3f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:rate_on ~ .3f}} / {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:rate_off ~ .3f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:rate_on ~ .3f}} / {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:rate_off ~ .3f}} | {{E72/population.csv:group=all:rate_on ~ .3f}} / {{E72/population.csv:group=all:rate_off ~ .3f}} | {{E72/population.csv:group=all:rate_on ~ .3f}} / {{E72/population.csv:group=all:rate_off ~ .3f}} |
| response rate ρ, APL on | — | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:rate_rho_on ~ .2f}} | {{apl_effect/by_variant.csv:folder=E10_joint_fit;tag=k2:rate_rho_on ~ .2f}} | {{apl_effect/by_variant.csv:folder=E44_operating_point;tag=thr40_gain1.5_rate0.068_k2_cap3:rate_rho_on ~ .2f}} | {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=raw:run_rate_rho_on ~ .2f}} | {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=raw:run_rate_rho_on ~ .2f}} |

**The realism bands** ask for a response rate with APL on between {{const:kcq/apl_effect.py:RATE_ON_BAND.0 ~ .3f}} and {{const:kcq/apl_effect.py:RATE_ON_BAND.1 ~ .3f}}, and a response rate with APL off of {{const:kcq/apl_effect.py:RATE_RATIO_BAND.0 ~ .1f}} to {{const:kcq/apl_effect.py:RATE_RATIO_BAND.1 ~ .1f}} times that. They ask for a response rate ρ with APL on of {{const:kcq/apl_effect.py:RATE_RHO_MIN ~ .2f}} or more, and for a distribution of the number of odors per KC no further from the flies' than the most atypical recording is. The baseline is outside the last band, and the other columns are inside all four.

**One APL at the connectome's weights acts as a uniform gain.** The baseline moves the pairs apart by about a quarter of the flies' mean and gives no block.

**Three additions make the best family.**

- **Breadth-weighted APL** makes each KC's weight from APL grow with how broadly the KC responds without APL. It carries the mean: with the weighting removed and the response rates held, the family's mean effect falls from {{E89/readings_C.csv:arm=C1;weighting=F_k2;unit=S;readout=cal:mean_effect ~ +.3f}} to {{E89/readings_C.csv:arm=C1;weighting=none;unit=S;readout=cal:mean_effect ~ +.3f}} on four of its wirings.
- **APL's inhibition of the PN boutons** sets how many KCs are released when APL is removed, and the family's match needs it at about its fitted strength.
- **An inhibition among KCs that outlasts the block,** weighted by the hemibrain's synapse counts between KCs, gives the block and the pattern ([below](#second-inhibition)). An oracle had shown what has to be removed: the KCs that respond to both ester groups with APL off (oracle co-responder suppression).

**The missing mean was mostly the reading.** The flies' distances are on a calcium signal that compresses large responses. Through the calibrated readout the family's mean effect is the flies', with the pattern part unchanged (the compressive readout of the model's spike counts). A firing ceiling set from whole-cell recordings does the same at the source (the firing ceiling for the KCs). Both remove the block of the reference model, which a few over-driven KCs had carried.

**The best family is a family, not one wiring.** Fitted again on seven re-drawn wirings it ends near the same loss, and one wiring's loss carries a term from the draw as large as the margins between fits (the APL-effect fits; the APL-effect fit on re-drawn wirings). From then on a change counted only if it held on wirings and on a half of the recordings that it was not chosen on.

**What all eight wirings get wrong is the same.** Through the readout the family's effect is too small among 2h, IaA, pa, eb, ep and ms, where the flies have the block, and too large among 1-8ol, 1-5ol, 1-6ol and 6al. Nearly all of that common error is shape: its amplitude part is {{E93/spread.csv:input=I0;unit=all8;readout=cal;pairs=all;target=z8:amplitude ~ .3f}} and its shape part {{E93/spread.csv:input=I0;unit=all8;readout=cal;pairs=all;target=z8:shape ~ .3f}}. The family's own block is smaller than the flies' through the readout.

![Left: the error common to the eight wirings, per pair: the per-pair APL effect of the mean over the wirings minus the KC data's, both means removed, under the calibrated readout (blue: the model's effect is too small; red: too large). Right: the correlation over the pairs between each wiring's per-pair error and the common error.](results/E72_wiring_population/E72_common_error.png)

**One change held where it was not fitted, and it is small.** An input searched glomerulus by glomerulus lowers the pattern part on other wirings and on the half of the recordings that its search never saw, by {{E86/gate.csv:change=gate:g ~ .4f}} where its test asked {{lit:0.003 # GATE_GAIN in experiments/E86_reduced_input_candidate.py, a tuple assignment that a const: key cannot read ~ .3f}}. The entries that its searches agree on have no support in recordings of the PN dendrites (the controls and the replication of the reduced searched input).

**Two mechanisms of the first target are not in the best family:** a per-claw threshold (per-claw saturation and the per-claw threshold) and an oracle gain on the glomeruli of the weak-input odors (the oracle glomerulus gain for the weak-input odors). Both cost ρ on odor-odor distances or response rate ρ, and the best fit to the APL effect has neither.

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

**What the rows say together.** What outlasts the block has to follow the KCs' spikes during the odor and to couple KCs to one another. It need not be the hemibrain's partners, and up to about half of its weight may be one neuron per KC type. The forms that keep the gain differ by a few thousandths, so their order is a lead (KC-KC inhibition held at zero in the best family; the form of the inhibition among KCs: draws of the shuffle, random sparse matrices and the inhibition as a part of APL).

**No carrier is named.** MB-C1, the one other calyx neuron in the tables, lands on the γ KCs and silences them as its weight grows (MB-C1's two cells beside the inhibition among KCs). The one inhibition among KCs shown in flies acts at the γ KCs' axons, and its receptor's knockdown had no effect in the calyx dendrites (Manoim et al. 2022). Whether the toxin's block of APL is complete has not been checked.

### On a second mapped brain {#second-brain}

Fitted on the male CNS's two calyces as they are, the family's pattern part is {{E130/fits/malecns-right_s2/fits.csv:cx-malecns-right_rate0.068_aplboth_kcm-malecns-right_k2_cap3_s2:fit_apl_cal_pattern ~ .3f}} on the right calyx, inside the eight wirings' range of {{min:E72/stats_variants.csv:*:cal_pattern ~ .3f}} to {{max:E72/stats_variants.csv:*:cal_pattern ~ .3f}}, and {{E130/fits/malecns-left/fits.csv:cx-malecns-left_rate0.068_aplboth_kcm-malecns-left_k2_cap3:fit_apl_cal_pattern ~ .3f}} on the left, above it (the best family on the male CNS's two calyces). The inhibition among KCs helps on both. The left calyx's distance sits on the pairs of 2-but, paa and B-myr. Given the hemibrain's values of APL's weight by glomerulus at the boutons it loses more than half of that distance, which is a lead.

## The family's APL against the flies' APL {#flies-apl}

| statistic | the flies | the best family, eight wirings |
|---|---|---|
| share of what APL takes from the claws' drive that is taken at the PN boutons | not measured; the connectome puts {{E94/a2_connectome.csv:set=calyx, all:share_pn ~ .2f}} to {{E94/a2_connectome.csv:set=calyx, assigned, KCs with a type:share_pn ~ .2f}} of APL's calyx synapses on PN boutons | {{min:E94/a1_path.csv:wiring!=mean;wiring!=common:bouton_share ~ .2f}} to {{max:E94/a1_path.csv:wiring!=mean;wiring!=common:bouton_share ~ .2f}} |
| APL's response to paa diluted tenfold, over its response before the dilution | {{E98/a3_ratios.csv:ratio_id=V2;reading=order_matched;subset=all:ratio ~ .2f}} ({{E98/a3_ratios.csv:ratio_id=V2;reading=order_matched;subset=all:lo90 ~ .2f}} to {{E98/a3_ratios.csv:ratio_id=V2;reading=order_matched;subset=all:hi90 ~ .2f}}) | {{E98/comparison_table.csv:comparison=V2, paa at 10^-5 from validation2/diag:model_linear_min ~ .2f}} to {{E98/comparison_table.csv:comparison=V2, paa at 10^-5 from validation2/diag:model_linear_max ~ .2f}} |
| response rate of the γ KCs with APL on, beside the αβ KCs' | not measured | {{E118/by_type.csv:kc_type=g;wiring=population:rate_on ~ .3f}} beside {{E118/by_type.csv:kc_type=ab;wiring=population:rate_on ~ .3f}} |
| coefficient of variation of the PN boutons' summed response across odors | {{E119/a1_totals.csv:reading=flies:mean ~ .2f}} | {{E119/a1_totals.csv:reading=rate;pool=1;cond=on:mean ~ .2f}} |

**For a KC, the family's APL is close to a fixed raise of the threshold,** most of it made at the boutons. In the flies' own responses the inhibition grows with the odor's response instead. Holding the bouton path near the connectome's share has a price on the pattern part after every refit (the PN boutons' share of APL's inhibition).

**Along concentration the family's APL is flatter than the flies', and the flatness is made before APL.** The model's antennal lobe evens out the odors' total drive, and APL follows it (the strength of APL's response in the flies against the model's APL). Weakened until the family's APL falls as the flies' does, the normalization raises the pattern part from {{E102/b_readings.csv:unit=all8;kind=population;readout=cal;step=identity:z8_pattern ~ .3f}} to {{E102/b_readings.csv:unit=all8;kind=population;readout=cal;step=inhadd1000:z8_pattern ~ .3f}} at fixed scales, and by less after a refit (the antennal lobe's normalization at the strength the flies' APL asks for).

**At weak odors the reading decides.** Whether the family's KCs respond too little to weak input turns on the estimate of the input, the set of flies and how a response is counted (the KCs' response rates at the weak odors read like for like).

**The γ KCs and the boutons.** The family holds its γ KCs at well under half of the αβ KCs' response rate with APL on, and no response rates by KC type have been measured (the KC types in the best family and in the recordings). Its PN boutons are far more even across odors than the flies' (the model's boutons, claws and claw-to-soma step against the per-ROI recordings). Part 2 begins there.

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

**The gap is the input's.** The family's two ρ's are level with those of its own input's cosine distance (the gap in ρ on odor-odor distances read by what could close it). On two other panels it adds nothing to its input either. Against a second set of flies on the megamat pairs it has {{E115/a_two_sets.csv:reader=family;remy=corr;condition=on:rho_remy ~ .2f}} where the ORN input alone has {{E115/a_two_sets.csv:reader=input orn_pearson;remy=corr;condition=on:rho_remy ~ .2f}}. On validation2 it has {{E107/c_rhos.csv:panel=validation2;reader=family;reading=fitted;member=pop;remy=table_cos;set=136;subset=all:rho ~ .2f}} where the input has {{E107/a_rhos.csv:panel=validation2;reader=orn;remy=table_cos;set=136;subset=all:rho ~ .2f}}, for a ceiling of {{E107/a_ceilings.csv:panel=validation2;metric=cosine;set=136;subset=all:ceiling ~ .2f}}.

**paa and B-myr are held together by the input.** With APL on the family holds the two {{E107/a_verdict_pair.csv:reading=cosine on spike counts:distance ~ .2f}} apart, where the control flies hold them {{E107/a_verdict_pair.csv:source=control flies (Yang):distance ~ .2f}} apart. paa's concentration is not the reason. Wild-type flies given paa at the ORN input's own concentration hold the two {{E107/a_verdict_pair.csv:source=Remy, validation2 KC somata;reading=table_cos:distance ~ .2f}} apart, where that ORN input has them {{E107/a_verdict_pair.csv:source=ORN input (validation2, 36 glomeruli);reading=cosine:distance ~ .2f}} apart (the four validation2 odors in the panel their ORN input was recorded in).

**A changed input raises both ρ's where it was not fitted, and leaves the APL effect where it was.** An input of the three odors, searched within a factor of two, carries to four other wirings and to the half of the recordings that its search never saw (the input of paa, B-myr and 2-but searched for ρ on odor-odor distances on held-out wirings and recordings). Response rate ρ changes by as much as {{E109/gate.csv:which=six;reference=I0;size=0.6:worst_d_rate_rho_on ~ .3f}}, about what control changes of the input cost.

## What did not work {#negatives}

Each row is a kind of change, with the first experiment that read it. The later experiments of each kind are in the APL16 Summary.

| what was changed | what it showed | how firm |
|---|---|---|
| where APL acts in space (local APL units) | the compartments of APL's arbor give the geometry of one APL, at any coupling | early model; the same later in the best family ([below](#later)) |
| the wiring (the PN→KC wiring substrate) | no wiring gives the flies' structure better than random wirings do, and a second brain's shares of the claws gain nothing | the hemibrain, its shuffles and the male CNS's shares |
| differences among KCs (KC heterogeneity) | thresholds and APL weights by KC type leave the geometry, and a threshold scaled to a KC's input costs the APL effect | not adopted |
| time (the readout window and time constants) | neither the window, the pulse, APL's time constant nor the rise of the input makes the block or the common error | the model and the flies' traces agree |
| the algebra of APL's inhibition (divisive APL inhibition) | a division acts as a shift of the threshold, and in the best family a gain at the claw or at the boutons costs | four wirings; none went on to the held-out ones |
| what drives APL (KC-spike-driven APL) | the KCs' spikes even the suppression across odors and leave the structure, and an even suppression and the block compete | first target; read again later ([below](#later)) |
| the transfer at the bouton and the claw (bouton vesicle depletion) | depletion and a cap on a claw move every statistic the wrong way, and a hard knee about doubles the pattern part | closed for the APL effect |
| APL's weight by glomerulus (the glomerulus profile of APL inhibition) | a fitted profile does not predict the pairs of an odor left out | held-out odors, wirings and recordings |
| the input (the input side of the error common to all wirings) | no fixed change lowers the pattern part, and each ORN fly's own input and measured responses for empty glomeruli are level | eight wirings; one searched input held, small ([above](#model)) |

## How the work that followed bears on these findings {#later}

**The gains on the stages cost the APL effect.** Each setting that lowers the megamat stage error raises the pattern part (the best family fitted to all megamat stages at once). The weaker antennal-lobe normalization, priced here on the APL effect, is what lowers the error before the calyx there. Refitted to the stages, the bouton path's share falls.

**The inhibition among KCs stays, larger, and there the matrix's own structure matters.** Under the stage target neither a pooled neuron nor the shuffled matrix holds in its place. The shuffle also evens the KCs' summed inhibition and removes the matrix's reciprocity, so which part of that structure carries the hold is not separated (the rise of the inhibition among KCs beside the weaker antennal-lobe normalization, along its dose and in other forms).

**The family's co-responders match the flies' on the APL16 panel only.** At megamat's somata its KCs respond together more often than the flies', and an oracle on APL's weights removes about half of that excess (the oracle co-responder suppression in the best family under the stage target, with the same oracle on the family without its breadth weighting of APL).

**Three negative results were read again in the best family, with the same outcome.**

- A local APL changes nothing (a local APL in the best family: APL as the hemibrain's arbor units at the claws and the boutons, along the coupling).
- The megamat stage error does not tell the drives of APL apart (APL driven by the KCs' spikes under the stage target, with and without the boutons' input to APL).
- Gains by glomerulus to and from APL keep none of their fall on odors left out (the per-glomerulus gains to and from APL fitted on megamat, validation2 and the APL16 panel at once, with odors left out of all three as the test).

**Every number of this part is of a model run for half a second,** where the flies of the APL16 panel were given two seconds. Through the calibrated readout the family's standing did not depend on the pulse. At megamat's stages, models run at the flies' pulse keep responders that the flies lose (the megamat stages and the APL16 somata at the flies' pulses, window by window).

**A ranking on the APL effect is not a ranking on the stages.** Read as populations at every megamat stage the family is about one fly's distance from the flies (the models as populations at every recorded stage).

## Caveats {#caveats}

- **Concentrations.** The ORN input for paa was recorded at a tenth of the concentration that the KC flies were given, and for -aPine and euc at a half and a quarter of a log10 unit above it. Every statistic over all pairs of the panel is affected, and most of all the pairs of paa, which carry much of the gap in ρ on odor-odor distances.
- **One mapped brain carries the family.** Seven of its eight wirings are shuffles of the hemibrain's, and on a second brain one calyx of two is outside their range.
- **The block is chronic in the flies and acute in the model.** The flies' doubled response rate argues against a full compensation.
- **The recordings' unit moves the mean and not the pattern.** Each KC's trace is z-scored over its whole recording. In units of each KC's baseline noise the flies' mean effect is {{data:noise_apl_effect_mean ~ +.3f}} for {{data:apl_effect_mean ~ +.3f}}, with ρ={{data:noise_apl_effect_rho_vs_z ~ .2f}} on the per-pair APL effect between the two units.
- **Two recordings stand apart.** Two of the {{data:n_recordings_tnt ~ w}} recordings with APL output blocked (TNT) are stronger than the others and decay faster. Results that depend on them were given with and without them.
- **Some readings are withheld.** Two readings of APL's maps in the calyx rest on connectome tables whose use is on hold, and nothing is concluded from them. Every count used here is from the hemibrain or the male CNS.
- **What the realism bands do not see.** With APL off the family's responses sit in fewer KCs than the flies'. Its breadth weighting spreads APL's weight very unequally and is its setting hardest to defend.

## What stays open {#open}

- **Whether flies silence their γ KCs as the family does.** No response rates by KC type have been measured.
- **What carries the inhibition that outlasts the block.** MB-C1 driven by the PNs and the KCs together, and the multiglomerular PNs, were never run.
- **The input of paa, euc and -aPine at the concentrations that the KC flies were given.** A fit cannot decide it.
- **How the APL effect is read.** The choices of its unit and its reading were never made. Since it became a test it is read through the calibrated readout, at the half-second pulse.
