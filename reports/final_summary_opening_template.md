# Final summary, opening page: the goal, what was learned and what is open

last model experiment: {{meta:last_experiment}}, edited: {{meta:generated}}. The opening page of the final report, in its final version: the goal, what was learned, where the three parts must be read together and what is open.

[TOC]

%%% hover
one-fly units: The unit of every error of the stage work. The root mean squared difference between the model's view and the flies' mean view, divided by the same difference for one fly against the mean of the other flies. At 1 the model is as far from the flies as one fly is from the others, and lower is better.
megamat stage error: The root mean square of the strength errors of four megamat stages, the PN dendrites, the PN boutons, the KC claws and the KC somata, each in one-fly units. It is the number that models are chosen and gated on. Lower is better.
strength by odor: Each odor's response rate, the fraction of units that respond to it, and each odor's mean response, both as multiples of their mean over the panel's odors.
best family: The model that the work on the APL16 panel ended with, on eight wirings: the hemibrain's and seven randomized versions of it, each fitted by itself to the KC recordings of the APL16 panel and to nothing else. Its APL weights each KC by how broadly the KC responds, it inhibits the PN boutons as well as the claws, and it has an inhibition among KCs.
the fitted model: The first fit of the best family to all megamat stages with the antennal lobe's normalization searched, made at the half-second pulse on half of the family's wirings against half of each stage's flies and read on the others. It is one fit.
The fitted model: The first fit of the best family to all megamat stages with the antennal lobe's normalization searched, made at the half-second pulse on half of the family's wirings against half of each stage's flies and read on the others. It is one fit.
held-out panels: The panels recorded at the KC somata that no fit of the megamat stages alone used: validation2, the control mixtures, and the APL16 panel with APL on and with APL off. One choice among cells of the calyx (part 2) and one fit of gains by glomerulus (part 3) had validation2's baseline flies and the APL16 panel's somata in their loss. That fit is tested on odors left out of all its panels, and the control mixtures were in no loss.
APL16 panel: The sixteen odors whose KC responses were recorded at the somata in control flies and in flies with APL output blocked (TNT).
per-pair APL effect: For each pair of the APL16 panel's odors, the cosine distance between the two odors' KC responses with APL on minus their distance with APL off. In the flies it is the control flies' distance minus the distance with APL output blocked (TNT).
pattern part: What is left of the APL-effect loss, the root mean squared difference between a model's and the flies' per-pair APL effect, once the model's and the flies' mean effects are removed. Its floor is what a resampled set of the recordings gives against the measured set. Lower is better.
calibrated readout: A saturating function of a model KC's spike count, with its half-saturation set on the model's own counts with APL on, so that spike counts are compared with a calcium signal that compresses large responses.
breadth weighting: In the best family, the growth of each KC's weight from APL with the number of odors that the KC responds to without APL.
oracle: A manipulation that is handed part of the answer, such as which KCs or which glomeruli to change. A ceiling test, never a mechanism.
co-response: Over a panel's pairs of odors, the number of KCs that respond to both odors of a pair, divided by the number expected if each odor's responders were independent. It is 1 at chance, and it gates nothing.
flies' pulses: The odor pulses that the flies were given, which last several seconds. A model at the flies' pulses is run for that long with both of its response rates held again, and read over the flies' windows.
half-second pulse: The pulse of every fit and of every value of record: the model is run for half a second and read over it.
additive term: The constant in the denominator of the antennal lobe's normalization in the model. The larger it is, the weaker the lateral inhibition among glomeruli.
control fit: A fit made as the real one, to flies whose odor labels are permuted. Its fall says how much a fit of that freedom gains from the flies' numbers alone.
near-tie: A verdict read by a margin inside its standard error or on too few draws of the resampled flies, or a fall between the two bars at the flies' pulses. It is confirmed on other flies, wirings or panels before it counts.
realism bands: Four ranges that every model run on the APL16 panel is held to: the response rate with APL on, the ratio of the response rates with APL off and with APL on, the response rate ρ with APL on, and the distribution of the number of odors per KC.
%%%

## The goal, and how a model was judged {#goal}

**The question.** What does a model of the fly's olfactory pathway need in order to respond to odors as the flies do, and to change as they do when APL's output is blocked? The model runs from the ORNs to the KC somata on the hemibrain's wiring, with one APL neuron.

**Three parts, under targets that changed,** each with a key of its experiments:

- [**Part 1, the APL16 panel and the APL effect.**](final_summary_part1.html) KC somata in control flies and in flies with APL output blocked (TNT). The target was first the two KC distance matrices, and then how far APL's output moves each pair of odors apart.
- [**Part 2, the megamat stages.**](final_summary_part2.html) Since 2026-11-24 the target is the recorded populations at every stage of one panel, megamat, and the APL effect is a test that gates nothing.
- [**Part 3, the flies' pulses, the gains by glomerulus and the room left.**](final_summary_part3.html) The same target at the pulses that the flies were given, with APL's weights freed by glomerulus.

**How a model was judged.** Part 1 reads the pattern part of the APL-effect loss against the flies' floor. Parts 2 and 3 read the megamat stage error on strength by odor, in one-fly units: at 1 a model is as far from the flies as one fly is from the others, and lower is better. One half of the flies predicts the other at {{E136/measure_strength/writeup_values.csv:arm=yardstick_half_to_half;stage=four_stages;panel=megamat;condition=on;half=held;statistic=stage_error:value ~ .3f}}.

**What counts.** A change "holds" if it lowers the megamat stage error by more than a bar where it was not fitted, and moves no megamat stage and no held-out panel away from the flies beyond its spread. If a panel pays, it is "megamat only". "Held" is found again where it was not chosen, and "a lead" is one fit, one reading or one share of an error.

**One caveat runs through every part.** Every number of the APL16 panel involves paa, euc and -aPine, whose ORN input was recorded at other concentrations than the KC flies were given.

## What was learned {#learned}

1. **Blocking APL's output thins every odor's response alike and moves every pair of odors apart, and a model reaches the mean of that effect and not its pattern.** Through a calibrated readout the best family has the flies' mean effect, and its pattern part stays at {{E72/population.csv:group=all:cal_pattern ~ .3f}} against a floor of {{data:apl_effect_pattern_floor ~ .3f}}. *How firm: the flies' effect is one panel's. The family's standing is held on eight wirings, and the readout was never settled (part 1).*

2. **At megamat's stages that family stands about one fly from the flies, and one change brings it nearer where it was not fitted: a weaker antennal-lobe normalization.** The gain is made at the PN dendrites and the PN boutons. It repeats in {{json:results/E145_stage_fit_replication/classes.json:len(experiment.cells_scored) ~ w}} fits made again, on a second brain, with any odor left out and at the flies' pulses. *How firm: held, the one improvement of the stage work that is (part 2).*

3. **After the PNs the flies on hand decide little, and no form of APL lowers megamat's stage error at no cost.** Megamat's soma flies do not order models that differ only in the calyx. With the breadth weighting kept, a local APL, nonlinear release and another drive do not lower it beyond its bar. Gains by glomerulus fitted to three panels keep {{E193/score_cells.csv:fit=Pb:keep_share ~ .2f}}, {{E193/score_cells.csv:fit=Pk:keep_share ~ .2f}} and {{E193/score_cells.csv:fit=Pbk:keep_share ~ .2f}} of their fall on odors left out, where a half was asked. *How firm: held as negatives for the flies and the gains, megamat only for the other forms (parts 2 and 3).*

4. **The two targets trade.** Every setting that lowers the megamat stage error raises the pattern part of the APL effect. The fitted model's values would also be hard to defend: an additive term {{E136/measure_strength/writeup_values.csv:arm=A1;stage=factor;panel=megamat;condition=on;half=fit_S;statistic=inhadd:value ~ .1f}} times the family's, and an inhibition among KCs {{E136/measure_strength/writeup_values.csv:arm=A1;stage=factor;panel=megamat;condition=on;half=fit_S;statistic=kckc:value ~ .2f}} times, with no named carrier. *How firm: held, in every such setting (part 2).*

5. **An inhibition among KCs is needed under both targets, and nothing is named to carry it.** Without it the family's pattern part rises from {{E110_no_kckc/readings.csv:kind=family;unit=all8;readout=cal:all_pattern ~ .3f}} to {{E110_no_kckc/readings.csv:kind=B;unit=all8;readout=cal:all_pattern ~ .3f}}, and in a fit to the stages megamat's KC somata move away from the flies, from {{E136/measure_strength/writeup_values.csv:arm=family;stage=kc_soma;panel=megamat;condition=on;half=held;statistic=strength_mean:value ~ .3f}} to {{E136/measure_strength/writeup_values.csv:arm=A4;stage=kc_soma;panel=megamat;condition=on;half=held;statistic=strength_mean:value ~ .3f}} one-fly units. *How firm: the need is held on eight wirings. Its form and its partners are a lead (part 1).*

6. **The flies lose responders over the pulse, from the PN dendrites on, and the model has no mechanism for it.** From early to late the flies' PN dendrites keep {{json:results/E196_input_pulse_windows/windows.json:stages.pn_dendrite.kept.late_over_early ~ .2f}} of their responders, the PN boutons {{E173/part_change_summary.csv:criterion=stage;stage=pn_bouton:late_over_early ~ .2f}} and the KC claws {{E173/part_change_summary.csv:criterion=stage;stage=kc_claw:late_over_early ~ .2f}}. With a depletion, a firing ceiling, a rising KC threshold or a slowed APL, the model's deepest falls keep {{min:E181/score_fall.csv:arm=BK-a3141-g1-dep0.03;stage=pn_bouton:ratio ~ .2f}} to {{max:E181/score_fall.csv:arm=BK-a3141-g1-dep0.03;stage=pn_bouton:ratio ~ .2f}} at the boutons and {{min:E180/score_fall.csv:arm=family-taum3;stage=kc_claw;regions_differ=False:ratio ~ .2f}} to {{max:E180/score_fall.csv:arm=family-taum3;stage=kc_claw;regions_differ=False:ratio ~ .2f}} at the claws. *How firm: held in the flies, under an amended read at the dendrites. The model's lack is megamat only (part 3).*

7. **The model's distances between odors follow its input, and the room left under megamat's gate is before the calyx.** On the APL16 panel the family's ρ on odor-odor distances with APL on is {{E106/conditions.csv:family=family;reading=population;subset=all120:rho_on ~ .2f}}, level with its own input's {{E106/input.csv:input=input_cosine;subset=all120:rho_on ~ .2f}}, for a ceiling of {{data:ctrl_ceiling ~ .2f}}. The fitted model stands {{E197/writeup_part_a.csv:setting=fitted;pulse=half;set=pn_dendrite+pn_bouton+kc_claw+kc_soma:fall ~ .3f}} above the flies' own halves, for a bar of {{json:results/E198_pulse_bar_panels/score.json:part_b.half_second_bar ~ .3f}}, and {{E197/writeup_part_a.csv:setting=fitted;pulse=flies;set=pn_dendrite+pn_bouton+kc_claw+kc_soma:fall ~ .3f}} above at the flies' pulses, {{E197/writeup_part_a.csv:setting=fitted;pulse=flies;set=pn_dendrite+pn_bouton:fall ~ .3f}} of it in the PN stages. *How firm: read on three panels, and arithmetic against a yardstick (parts 1 and 3).*

## The headline numbers {#numbers}

One reading to a row, and lower is better for both errors. The baseline is one run on the hemibrain's wiring, in raw spike counts on the APL effect, where the other two models are read through the calibrated readout. It is outside one of the realism bands, on the number of odors per KC, and the other two are inside all four.

| statistic | the flies | the baseline:<br>one APL at the<br>connectome's weights | the best family | the fitted model | part and section |
|---|---|---|---|---|---|
| mean per-pair APL effect,<br>APL16 panel | {{data:apl_effect_mean ~ +.3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:spike_counts_cosine__apl_effect_mean ~ +.3f}} | {{E135_antennal_lobe_dendrites/writeup_values.csv:arm=family;stage=kc_soma;panel=apl16;condition=apl_effect;statistic=cal_apl_effect_mean_mean:value ~ +.3f}} | {{E136/measure_strength/writeup_values.csv:arm=A1;stage=kc_soma;panel=apl16;condition=apl_effect;half=all;statistic=apl_effect_mean_mean:value ~ +.3f}} | part 1, "What a model needs for it" |
| pattern part of the APL-effect loss:<br>the wirings as one population /<br>the mean of wirings each scored alone | floor {{data:apl_effect_pattern_floor ~ .3f}} | {{apl_effect/by_variant.csv:folder=E13_bouton_coincidence;tag=bouton_base:spike_counts_cosine__apl_effect_rmse_centered ~ .3f}} | {{E72/population.csv:group=all:cal_pattern ~ .3f}} / {{E135_antennal_lobe_dendrites/writeup_values.csv:arm=family;stage=kc_soma;panel=apl16;condition=apl_effect;statistic=cal_apl_effect_rmse_centered_mean:value ~ .3f}} | — / {{E136/measure_strength/writeup_values.csv:arm=A1;stage=kc_soma;panel=apl16;condition=apl_effect;half=all;statistic=apl_effect_pattern_mean:value ~ .3f}} | part 1, the same section;<br>part 2, finding 10 |
| megamat stage error against all the flies:<br>as fitted / held at the megamat flies' response rate | floors {{min:E136/measure_strength/writeup_values.csv:arm=flies;statistic=floor:value ~ .2f}} to {{max:E136/measure_strength/writeup_values.csv:arm=flies;statistic=floor:value ~ .2f}} | {{E134_population_baseline/writeup_stage_error.csv:group=bouton_baseline_megamat;wiring=model:stage_error_strength ~ .3f}} / — | {{E134_population_baseline/writeup_stage_error.csv:group=megamat_fitted;wiring=model:stage_error_strength ~ .3f}} / {{E134_population_baseline/writeup_stage_error.csv:group=megamat_held;wiring=model:stage_error_strength ~ .3f}} | — | part 2, "What is recorded";<br>the Summary, "Other models on strength by odor" |
| megamat stage error on the wirings and flies that<br>the first fit did not use, half-second pulse | {{E136/measure_strength/writeup_values.csv:arm=yardstick_half_to_half;stage=four_stages;panel=megamat;condition=on;half=held;statistic=stage_error:value ~ .3f}}: one half of the flies<br>as the prediction for the other | — | {{E136/measure_strength/writeup_values.csv:arm=family;stage=four_stages;panel=megamat;condition=on;half=held;statistic=stage_error_mean:value ~ .3f}} | {{E136/measure_strength/writeup_values.csv:arm=A1;stage=four_stages;panel=megamat;condition=on;half=held;statistic=stage_error_mean:value ~ .3f}} | part 2, "What moved each stage" |
| the same at the flies' pulses | {{E174/writeup_values.csv:arm=flies;stage=stage;panel=megamat;condition=on;half=held;statistic=half_to_half:value ~ .3f}} | — | {{E197/part_a_stages.csv:setting=family;pulse=flies;direction=record:megamat ~ .3f}} | {{E197/part_a_stages.csv:setting=fitted;pulse=flies;direction=record:megamat ~ .3f}} | part 3, "The megamat stages at the two pulses" |
| responders kept at the KC claws, late over early;<br>the models as first read at the flies' pulses | {{E173/part_change_summary.csv:criterion=stage;stage=kc_claw:late_over_early ~ .2f}} | — | {{min:E175/score_fall.csv:arm=family;stage=kc_claw:ratio ~ .2f}} to {{max:E175/score_fall.csv:arm=family;stage=kc_claw:ratio ~ .2f}} | {{min:E175/score_fall.csv:arm=fitted;stage=kc_claw:ratio ~ .2f}} to {{max:E175/score_fall.csv:arm=fitted;stage=kc_claw:ratio ~ .2f}} | part 3, "The fall over the pulse, in the flies and in the model" |
| co-response at megamat's KC somata,<br>where chance is at one | {{E160/part_m_classes.csv:key=class_saved_family_megamat_kc_soma_curve_noise:flies_mean ~ .2f}} | — | {{E160/part_m_classes.csv:key=class_saved_family_megamat_kc_soma_curve_noise:model_mean ~ .2f}} | — | part 2, finding 9 |
| share of APL's inhibition that is made at<br>the PN boutons, on megamat, on two wirings | not measured | — | {{E195/writeup_holds.csv:name=F-S;panel=megamat:base_bouton_share_screen ~ .2f}} | {{E195/writeup_holds.csv:name=A1-S;panel=megamat:base_bouton_share_screen ~ .2f}} | part 3, "Other forms of APL" |
| APL16 distance matrices | !button[KC data](results/apl_effect/matrices/data.png) | !button[matrices](results/apl_effect/matrices/E13_bouton_coincidence__bouton_base.png) | !button[matrices](results/apl_effect/matrices/stage__E136__family.png) | !button[matrices](results/apl_effect/matrices/stage__E136__A1.png) | |

## Where the parts must be read together {#together}

**One quantity, several readings.** Some quantities carry several values across the parts, because the reading changed and the model did not. A value is compared only with others of its own reading: against half of the flies every model reads higher.

| quantity | value | the reading it belongs to | where it is used |
|---|---|---|---|
| the family's megamat stage error | {{E134_population_baseline/writeup_stage_error.csv:group=megamat_fitted;wiring=model:stage_error_strength ~ .3f}} | as fitted, eight wirings against all the flies | the table above |
| | {{E134_population_baseline/writeup_stage_error.csv:group=megamat_held;wiring=model:stage_error_strength ~ .3f}} | the same, held at the megamat flies' response rate | parts 1 and 2 |
| | {{E136/measure_strength/writeup_values.csv:arm=family;stage=four_stages;panel=megamat;condition=on;half=held;statistic=stage_error_mean:value ~ .3f}} | the held-out wirings against the held-out half of the flies | every change in parts 2 and 3 |
| | {{E147/score_populations.csv:population=family/megamat;reading=all;stage=megamat_stage_error:lab_common ~ .3f}} / {{E147/score_populations.csv:population=family/megamat;reading=all;stage=megamat_stage_error:population_error ~ .3f}} | the wirings' mean view at the averaged ORN input /<br>a population of model flies, each with one ORN fly's own input | part 2, finding 11 |
| | {{E197/part_a_stages.csv:setting=family;pulse=flies;direction=record:megamat ~ .3f}} | the held-out wirings and flies, at the flies' pulses | part 3 |
| the bar for a fall of<br>megamat's stage error | {{E136/measure_strength/writeup_values.csv:arm=A1;stage=four_stages;panel=megamat;condition=on;half=held;statistic=bar:value ~ .3f}} | the spread over the eight wirings | part 2's verdicts, and part 3's<br>gains and other forms of APL |
| | {{json:results/E181_bound_and_depletion_terms/classes.json:spreads.flies.stage ~ .3f}} | the same spread at the flies' pulses | part 3's verdicts at the flies' pulses, as scored |
| | {{json:results/E198_pulse_bar_panels/score.json:part_b.half_second_bar ~ .3f}} | the spread over model flies, in half-second runs | of record since 2026-12-20, at both pulses |
| | {{json:results/E198_pulse_bar_panels/score.json:bars.at 3 s ~ .3f}} | the same spread at megamat's pulse | written beside it at the flies' pulses |
| the fall of a control fit | {{E136/measure_strength/writeup_values.csv:arm=A0_perm;stage=four_stages;panel=megamat;condition=on;half=held;statistic=control_fall:value ~ .3f}} | the calyx's scales alone searched | part 2's verdicts |
| | {{json:results/E145_stage_fit_replication/control.json:fall ~ .3f}} | every factor of the stage fit searched | part 2, "What stays open" |
| | {{json:results/E170_calyx_gains_fit/classes.json:control_fall ~ .3f}} | five gains of the calyx searched | the Summary only |
| the family's pattern part | {{E72/population.csv:group=all:cal_pattern ~ .3f}} | the eight wirings as one population | part 1 |
| | {{E135_antennal_lobe_dendrites/writeup_values.csv:arm=family;stage=kc_soma;panel=apl16;condition=apl_effect;statistic=cal_apl_effect_rmse_centered_mean:value ~ .3f}} | the mean of the eight wirings, each scored alone | parts 1 and 2 |
| | {{E192/writeup_apl16.csv:name=family;reading=T:cal_pattern_mean ~ .3f}} / {{json:results/E181_bound_and_depletion_terms/descriptions.json:price.flies.fitted-dep0.01-ceil3.by_target.z8.family_T ~ .3f}} | the mean of the held-out wirings:<br>at the half-second pulse / at the flies' pulses | part 1's table of the later work /<br>part 3's caveats |
| the fitted model's pattern part | {{E136/measure_strength/writeup_values.csv:arm=A1;stage=kc_soma;panel=apl16;condition=apl_effect;half=all;statistic=apl_effect_pattern_mean:value ~ .3f}} | the mean of the eight wirings, each scored alone,<br>at the half-second pulse | parts 1 and 2 |
| | {{json:results/E181_bound_and_depletion_terms/descriptions.json:price.flies.fitted.by_target.z8.value_T ~ .3f}} | the mean of the held-out wirings, at the flies' pulses | part 3's caveats |
| the family's co-response error<br>at megamat's KC somata | {{json:results/E161_kc_specific_gains/classes.json:classes.D1.coresponse.megamat/kc_soma.base_mean_abs_error ~ .2f}} | all eight wirings | part 2, and part 3's activity rules |
| | {{E188/score_arms.csv:F-C-aplkc-d2:co_error_base ~ .2f}} | the held-out wirings | part 3's profile and its gain at the claws |
| aa's share of the family's squared strength<br>error at megamat's KC somata | {{E138/entries.csv:panel=megamat;condition=on;group=family_fitted;reading=e134;flies=all;row=common;odor=aa:view_share ~ .2f}} | as fitted, against all the flies | part 2's caveats |
| | {{E139/writeup_values.csv:arm=family;stage=kc_soma;panel=megamat;condition=on;half=held;statistic=aa_share_mean:value ~ .2f}} / {{E139/writeup_values.csv:arm=F_inhadd1000;stage=kc_soma;panel=megamat;condition=on;half=held;statistic=aa_share_mean:value ~ .2f}} | the held-out wirings and flies:<br>the family / under the weaker normalization | the Summary only |
| share of APL's inhibition<br>made at the PN boutons | {{min:E94/a1_path.csv:wiring!=mean;wiring!=common:bouton_share ~ .2f}} to {{max:E94/a1_path.csv:wiring!=mean;wiring!=common:bouton_share ~ .2f}} | the family's eight wirings, on the APL16 panel | part 1 |
| | {{E195/writeup_holds.csv:name=F-S;panel=megamat:base_bouton_share_screen ~ .2f}} / {{E195/writeup_holds.csv:name=A1-S;panel=megamat:base_bouton_share_screen ~ .2f}} | on megamat, on two of the wirings:<br>the family / the fitted model | parts 1 and 3 |
| | {{E136/measure_strength/writeup_values.csv:arm=family;stage=calyx;panel=megamat;condition=on;half=held;statistic=bouton_share_mean:value ~ .2f}} / {{E136/measure_strength/writeup_values.csv:arm=A1;stage=calyx;panel=megamat;condition=on;half=held;statistic=bouton_share_mean:value ~ .2f}} / {{E136/measure_strength/writeup_values.csv:arm=A0;stage=calyx;panel=megamat;condition=on;half=held;statistic=bouton_share_mean:value ~ .2f}} | on megamat, on the held-out wirings: the family /<br>the fitted model / the calyx's two scales refitted alone | the Summary only |

**How to read the other rows.**

- **The bars.** "Beyond its bar" means the bar of the part that says it, and no verdict of record was restated when the bar rose or was answered. The first fit's changes from the family, {{E136/measure_strength/writeup_values.csv:arm=A1;stage=four_stages;panel=megamat;condition=on;half=held;statistic=change:value ~ +.3f}} at the half-second pulse and {{json:results/E175_flies_pulse_stages/classes.json:classes.fitted.fall.megamat.change ~ +.3f}} at the flies' pulses, exceed every bar. The fit made again against the other flies falls by {{json:results/E145_stage_fit_replication/classes.json:cells.F.cls.fall ~ .3f}}, beyond the wirings' spread only.
- **The control fits.** Part 2's "beyond the control fit's fall" is against the weakest. The first fit's fall exceeds all three, that of the fit against the other flies only the weakest, and a refit of the calyx's two scales alone none. In part 3 the fits of gains by glomerulus fall further on flies with permuted odor labels than on the real ones.
- **The shares.** aa's share is a lead under either reading. The bouton path's share belongs to a fit and to the wirings read: part 1's match on the APL effect needs the path at its fitted strength, and a fit to the stages lowers it. None is near the {{E94/a2_connectome.csv:set=calyx, all:share_pn ~ .2f}} to {{E94/a2_connectome.csv:set=calyx, assigned, KCs with a type:share_pn ~ .2f}} of APL's calyx synapses that the connectome puts on PN boutons.

**Where one part's finding qualifies another's.**

- **The fitted model's hold has one verdict, and five readings against it.** As scored it holds, the verdict of record. It is megamat only at the flies' pulses, with the control mixtures in megamat's units, with one odor left out and on the hemibrain's own wiring alone. With the flies resampled it holds on {{E143_megamat_fly_sampling/class_shares.csv:table=E136_stage_population_fit;arm=A1:share_scored ~ .2f}} of the draws. Read it as a lead beside a fall that is held.
- **The held-out panels were not held out of every fit.** One choice among cells of the calyx (part 2) and one fit of gains by glomerulus (part 3) had validation2's baseline flies and the APL16 panel's somata in their loss. So the APL effect is a test that gates nothing, and not one that no fit has seen.
- **Whether the partners of the inhibition among KCs matter is the nearest to a contradiction.** On the APL effect the matrix with its partners shuffled keeps the family's pattern part, and under the stage target it does not hold in the matrix's place. The shuffle also evens the KCs' summed inhibition and removes the matrix's reciprocity, so which part of the matrix's structure matters is not separated. Neither verdict is firm.
- **The antennal lobe's normalization is priced in part 1 and wanted in part 2.** Weakened, it raises the family's pattern part from {{E102/b_readings.csv:unit=all8;kind=population;readout=cal;step=identity:z8_pattern ~ .3f}} to {{E102/b_readings.csv:unit=all8;kind=population;readout=cal;step=inhadd1000:z8_pattern ~ .3f}}, and it is the one change that lowers megamat's stage error where it was not fitted. Both stand: it is the trade in one parameter.
- **The co-responders.** The family's excess is at megamat's and validation2's somata, and not on the APL16 panel. An oracle removes about half of it while the APL16 panel's somata pay, and no mechanism removes it at no cost. In part 3 a profile by glomerulus moves it on megamat alone, and activity rules bring it into or near the flies' range at a cost on strength by odor.
- **Depletion is closed in part 1 and is in part 3's only holds.** In part 1 it moves every statistic the wrong way, and is closed for the APL effect. At the flies' pulses the two settings that hold as scored both carry one, as near-ties at one value with no measurement behind it. Neither part offers it as a mechanism.
- **Every value of parts 1 and 2 is of a model run for {{json:results/E175_flies_pulse_stages/lock.json:identity_pulse ~ .1f}} s,** where the flies were given {{json:results/E175_flies_pulse_stages/lock.json:pulses.apl16 ~ .0f}} s on the APL16 panel and {{json:results/E175_flies_pulse_stages/lock.json:pulses.megamat ~ .0f}} s on megamat. Part 1's standing did not depend on the pulse. At megamat the fall before the calyx stands at the flies' pulses, and the hold does not.
- **The recorded dendrites.** Part 2 finds that imposing them brings no later stage nearer the flies. Part 3 adds that the flies' fall over the pulse begins there, and that the model's calyx passes on only a part of that fall when it is given as levels.
- **Strength by odor gates, and at the claws and the somata it does not order models.** The megamat stage error passes because the stages before the calyx carry it: without the boutons it fails. So megamat's gate reads the antennal lobe, and for the calyx it decides little.
- **Four negative results repeat under both targets:** a local APL, the drive of APL, a per-claw threshold and APL's weights by glomerulus. Part 3 weakens part 1's lead on those weights at a second brain's boutons, and finds no rule on a KC's own activity that makes the breadth weighting, part 1's setting hardest to defend.
- **Realism.** In parts 2 and 3 no setting named in a finding leaves a realism band, and each part's caveats name the flagged arms read beside them.

## The end state, and what is open {#open}

**No experiment is running, and none waits to be run.** Nothing read since the fitted model lowers megamat's stage error beyond the bar of record and holds: the largest falls from it are {{E192/score_points.csv:name=A1-J:change_T_b ~ +.3f}} at the half-second pulse, inside the bar, and {{json:results/E181_bound_and_depletion_terms/classes.json:classes.flies.BK-a3141-g1-dep0.03.adds.change ~ +.3f}} at the flies' pulses, megamat only. After the last read, no allowed run was judged to have about {{lit:one chance in ten # notes/idle_host_planner_after_E206.md in the shared directory, section 1, reason 1: the criterion and the judgment of the read of what could run next, not a computed value}} of clearing the bar. A word from those who direct the project, new data or a new form would start work again.

**One reading is open with the two who direct the project, and three options stay closed until one of them opens one.** The bar for a fall read at the flies' pulses was answered on 2026-12-30.

| item | where it stands | what is on record |
|---|---|---|
| the bar for a fall read at the flies' pulses | answered on 2026-12-30<br>by one of the two | {{json:results/E198_pulse_bar_panels/score.json:part_b.half_second_bar ~ .3f}} of record, with {{json:results/E198_pulse_bar_panels/score.json:bars.at 3 s ~ .3f}} written beside it; a fall between<br>the two is a near-tie, and no verdict changed |
| which reading of the control mixtures gates: as uploaded,<br>the reading of record, or in megamat's units | open, with the two | no recommendation was made; {{json:results/E203_guard_readings/score.json:len(letters.turns) ~ w}} holds turn between<br>the two, and an answer starts no model run |
| which control fit a verdict is held to; how aa enters strength<br>by odor; whether the co-response is read as a guard | asked earlier and<br>not answered (part 2) | the verdicts use the weakest control fit, and<br>aa out of the mean is a lead on the measure |
| how the APL effect is read: its unit and its reading | never chosen (part 1) | read through the calibrated readout at the<br>half-second pulse since it became a test |
| option: MB-C1 as a named carrier of the<br>inhibition among KCs | closed until one of<br>the two opens it | bears on realism and not on the error |
| option: the flies' pulses as the reading of record,<br>with a fit made there | closed, likewise | recommended against |
| option: PN rates that change within one run, to read<br>the claws' further loss over the pulse | closed, likewise | recommended against; it needs an<br>option of the model's code |
| the half-second pulse of record, strength by odor alone as the gate,<br>one model at the averaged input as a stage's reading,<br>an equal weight for the PN boutons | answered, and<br>not reopened | theirs to reopen |

**What only new recordings could settle,** outside the limits that this work was given: whether flies silence their γ KCs as the family does; the ORN input of paa, euc and -aPine at the KC flies' concentrations; what makes the dendrites' fall over the pulse; and the calyx, which megamat's {{E134_population_baseline/writeup_stage_table.csv:group=megamat_fitted;stage=kc_soma:n_flies ~ w}} soma flies do not decide.

## Notes kept for the report {#notes}

Each note kept for the final report is covered by a part, in that part's section of notes.

| note | covered in |
|---|---|
| the APL16 Summary | part 1 |
| the digest of what was learned since the main goal's changes | part 1 |
| the digest of what was learned from the recordings that arrived later | part 1 |
| how the KC responses of the APL16 panel are made | part 1 |
| how two sets of KC recordings agree | parts 1 and 2 |
| the coincidence rule at the claws | part 1 |
| bouton depletion and PN spiking | parts 1 and 3 |
| response rates by KC type in three models | part 1 |
| what Manoim et al. 2022 measured in the calyx | parts 1 and 2 |
| MB-C1's inputs and the multiglomerular PNs | parts 1, 2 and 3 |
| the reply on glomerulus-specific APL weights | parts 1, 2 and 3 |
| the Summary | parts 2 and 3 |
| the short page | parts 2 and 3 |
| the page on the calyx's organization | parts 2 and 3 |
| the digest of recent weeks | parts 2 and 3 |
