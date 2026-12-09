# Calyx organization effects

written 2026-12-07 at Tom's request; last model experiment: {{meta:last_experiment}}, built: {{meta:generated}}

This page sums up what the model experiments have learned about three ideas that Tom's supervisor raised and that Tom relayed on 2026-12-03. All three concern KCs that respond to several odors in the model and not in the flies. Tom asked how exhaustively each idea has been tried, whether the evidence says that it is or is not behind those KCs, and what to do next. Six experiments were read for these questions from 2026-12-03 to 2026-12-05, the first of them was read again by calyx zone on 2026-12-07, and earlier experiments bear on them. The Summary tab holds every table and method.

The three ideas, as relayed:

1. **The calyx's space.** Some PNs project more to the calyx's outer shell or to its inner core, or within quadrants. That order should be enough to filter out some of the co-responders that the model has and the flies lack.
2. **Gains in combination.** Glomerulus-specific feedforward gains, perhaps with their gains to and from APL, together with KC-specific gains to and from APL, weighted by breadth or otherwise.
3. **A local APL.** A compartmented or local APL, alone or together with the gains.

**APL16 distance matrices.** Most tables end in a column of buttons. Each opens, for the model of its row, the cosine distances between the KC responses to the 16 odors of the APL16 panel: the KC data's row (the control flies, APL output blocked (TNT), their difference) above the model's (APL on, APL off, their difference). A model of the stage target is shown as the mean over the wirings it was read on, on spike counts. An earlier experiment is shown by its saved variant with the lowest APL-effect loss, named in the figure's title.

[TOC]

%%% hover
co-response: Of the KCs of one panel: over the panel's pairs of odors, the number of KCs that respond to both odors of a pair, divided by the number expected if each odor's responders were independent. It is 1 at chance. It is read beside the measures that gate, and it gates nothing.
co-responders: KCs that respond to both odors of a pair. A model with too many of them, at the same response rate, has too few KCs that respond to one odor alone.
one-fly units: An error divided by the root mean squared distance of one fly from the mean of the other flies. A value of 1 says that the model is as far from the flies as one fly is from the others. Lower is better.
most atypical fly: Of the flies of one reading, the fly that lies furthest from the mean of the others, in one-fly units. A model is inside at a reading if it lies no further from the flies' mean than that fly does.
best family: The model that the earlier work ended with, on eight wirings: the hemibrain's and seven re-drawn versions of it, each fitted by itself to the KC recordings of the APL16 panel and to nothing else. Its APL weights each KC by how broadly the KC responds, it inhibits the PN boutons as well as the claws, and it has an inhibition among KCs.
re-drawn: Of the PN→KC wiring: a randomized version of the hemibrain's wiring, made either by permuting the claws among the KCs of each type or by a shuffle that keeps every glomerulus pair's count of shared KCs. A claw's place in the calyx then no longer goes with its glomerulus.
held-out: Not used to fit or to choose the model that is read on it: flies, odors, wirings or a whole panel.
megamat stage error: The root mean square, over the megamat panel's PN dendrites, PN boutons, KC claws and KC somata, of each stage's error on strength by odor, in one-fly units. It is the number that models are chosen and gated on. Lower is better.
strength by odor: One of the three views of a population: each odor's response rate (the fraction of units that respond to it) and each odor's mean response, both as multiples of their mean over the panel's odors. It alone chooses and gates.
sharing between odors: One of the three views of a population: for each pair of odors, the cosine distance between their responses across the units, once on which units respond and once on how strongly the responders respond.
breadth among units: One of the three views of a population: the distribution, over the units, of the number of odors that a unit responds to.
zone: A part of the calyx by position, defined on the calyx's own frame from its PN→KC synapses: the core, middle and shell thirds by distance from its centre, halves along each of its three axes, and four sectors about its long axis. A KC's zone is that of the centroid of its PN→KC synapses. On the male CNS the tables' own calyx modules are read as zones too.
bar: The spread, as a standard deviation, of the unchanged best family over its eight wirings. A change that is smaller than the bar is not told apart from a change of wiring.
free on the gate: Of a change that moves the co-response toward the flies: nothing that the gate or its guards read gets worse by more than its bar.
matched response rates: A model's response criterion moved until its response rate is each fly's own, before the co-response is taken. The flies' co-response rises with the criterion, so models are read this way as well as by the reading of record.
reading of record: The default reading of the KC somata: the model's values through one monotone curve set on the pooled values, with the flies' trial noise and the flies' response criterion.
fixed scales: A change run in the fitted model with its parameters left as they are, apart from the two that are set again so that the response rates with APL on and with APL off stay the unchanged model's. Not a fit.
a lead: A finding that points somewhere and decides nothing: a view's, a stage's, a wiring's or a single odor's share of an error, or a difference that is smaller than its bar.
probe: A planner's read-only look at saved runs or tables, not committed code. Its numbers are leads until committed code repeats them.
near-tie: A verdict that changes with the reading, or that rests on the smallest count that its rule allows.
oracle: A manipulation that is handed part of the answer. A ceiling test, never a mechanism.
stage target: The main goal since 2026-11-24: the fit of the model's responses, as populations, to the recorded populations at every stage of the megamat panel, with other panels held out as tests.
APL16 panel: The 16 odors of the KC soma recordings made in control flies (11 recordings) and in flies with APL output blocked (TNT) (8 recordings). The best family was fitted to them. The model's input for paa, euc and -aPine is ORN data within 1 log10 unit of the flies' concentrations.
megamat: The panel of 17 odors at 10^-3 that is recorded at every stage: ORNs, PN dendrites, PN boutons, KC claws and KC somata (four soma flies). The best family was not fitted to it.
validation2: A panel of 22 odors with ORN recordings and KC soma recordings in 20 flies: six baseline flies and two further sets. Held out from the best family's fit.
control mixtures: A panel of mixtures and their components with KC soma recordings. Held out from every fit.
lead glomerulus: Of a KC, the glomerulus of its most strongly driven claw.
reference model: An earlier fitted model with breadth-weighted APL, APL at the PN boutons and an inhibition among KCs, as the best family has, and in addition a per-claw threshold and a gain of 1.5 on eight glomeruli. It was fitted to other targets of the APL16 panel.
bouton baseline: The model with APL inhibition at the PN boutons and the claws, before any of the earlier work's other mechanisms: no breadth weighting, no inhibition among KCs and no per-claw threshold.
APL-effect loss: The root mean squared difference, over the 120 odor pairs of the APL16 panel, between the model's and the flies' per-pair APL effect: the distance between two odors with APL on minus their distance with APL off. The main target of the earlier work. Lower is better.
pattern part: The part of the APL-effect loss that is left once the model's and the flies' mean effects are removed. Lower is better.
calibrated readout: A saturating function of a model KC's spike count n, n / (n + k), applied before the model's distances between odors are taken, as a calcium indicator compresses large counts.
common error: The part of the best family's error on the earlier target that every one of its wirings shares.
fruity × small-ester block: On the APL16 panel, how much further apart the pairs of a fruity ester and a small ester lie in control flies than a monotone curve predicts from their distances with APL output blocked (TNT). It is +0.055 in the flies. A target of the earlier work, reported only since 2026-11-19.
natural-source alignment: The Spearman ρ, over the 66 pairs of megamat odors, between the KC distances' residual around their linear ORN prediction and the pairs' distance by natural source. A statistic of the earlier work, reported only since 2026-11-19.
on hold: Not to be used until cleared: nothing new is read from the material, and no number, figure or verdict that rests on it is shown.
quality caveat: The experimenter has released these recordings for use and has not checked their quality.
%%%

??? Experiment key: the ID of each experiment named on this page, the name used for it and its state on 2026-12-07
- E2: local APL units (completed)
- E4: the PN->KC wiring substrate (completed)
- E5: KC heterogeneity (completed)
- E8: KC-KC lateral inhibition (completed)
- E9: structured centrifugal input to the calyx (completed)
- E12: breadth-weighted APL (completed)
- E14: oracle co-responder suppression (completed)
- E15: the breadth x shared-input APL rule (completed)
- E17: panel-general glomerulus scores and the APL-synapse anatomy check (completed)
- E19: the threshold x breadth x KC-KC grid (completed)
- E20: per-glomerulus drive normalization (completed)
- E27: the oracle glomerulus gain for the weak-input odors (completed)
- E28: the oracle glomerulus gain in the combined model (completed)
- E39: the oracle gain decomposed by glomerulus (completed)
- E40: the reduced gain sets in the joint fit (completed)
- E47: the wiring feature behind the block (completed)
- E59: the co-input-preserving shuffle (completed)
- E71: the input-scaled KC threshold (completed)
- E72: the APL-effect fit on re-drawn wirings (the model as a population of flies) (completed)
- E75: the glomerulus profile of APL inhibition (completed)
- E79: the APL calyx maps against the connectome (completed)
- E83: the input and APL's glomerulus profile fitted on several wirings at once (completed)
- E89: the co-response read with a checked estimate and the breadth weighting inside the models' APL (completed)
- E99: the evenness of APL's weights among KCs and over a KC's claws (completed)
- E100: the flies' APL at the weak odors and at the panel's concentrations (completed)
- E101: the flies' APL against their KC claws in the dual-colour recordings (completed)
- E103: the flies' APL across odors in the held-out vial series (completed)
- E117: the megamat odors' input searched for ρ on odor-odor distances (not started; held)
- E118: the KC types in the best family and in the recordings (completed)
- E130: the best family on the male CNS's two calyces (completed)
- E133: the differences between the hemibrain and the male CNS's left calyx moved one at a time (completed)
- E141: the rise of the inhibition among KCs beside the weaker antennal-lobe normalization, along its dose and in other forms (completed)
- E154: the sharing error split into its level and its pattern, with the classes since the fit of all megamat stages read under strength with the pattern of sharing (completed)
- E160: the co-response and the number of odors per KC read at matched response rates at every soma reading, and what the model's co-responders are made of (completed)
- E161: the KC-specific gains under the stage target: the breadth that weights APL taken over more odors and on both directions of the KC–APL loop, and a KC's threshold scaled to its input (completed)
- E162: a local APL in the best family: APL as the hemibrain's arbor units at the claws and the boutons, along the coupling (completed)
- E163: the feedforward forms at the claws under the stage target (completed)
- E164: the evenness of APL's weights under the stage target: APL's counted synapses evened among KCs and over a KC's claws in the best family, with the two leads of the KC-specific gains checked (completed)
- E165: the co-response on the odors that megamat and the APL16 panel share: the best family and the arms that moved the co-response against two sets of flies at one response rate (completed)
- E167: the inhibition among KCs by calyx neighbourhood, and the features of the hemibrain's matrix moved into the male CNS's two calyces (completed)
- E169: how many flies a soma reading needs to order the calyx (completed)
- E170: the calyx's gains fitted in combination, with megamat's co-response held inside the flies' range and the same fit under strength alone beside (running)
- E171: the oracle co-responder suppression in the best family under the stage target, with the same oracle on the family without its breadth weighting of APL (running)
- E172: the hemibrain's KC lineages read in the wiring and among the model's co-responders (not started)
???

## In brief {#brief}

- **What the model has and the flies lack.** Where the best family was not fitted, its responding KCs respond together more often than the flies'. The co-response at megamat's KC somata is 2.85 in the family and 1.93 in the flies. On the APL16 panel, which the family was fitted to, it is 2.76 against the flies' 2.80. The model lacks narrow responders more than it has extra broad ones ([the co-responders](#co-responders)).
- **How exhaustively the ideas were tried.** Each has been read in the best family under the stage target, at fixed scales: ten KC-specific gains, five couplings of a local APL, two per-claw thresholds, three glomerulus gains and six ways of evening APL's weights. The model's co-responders were also read by the zone of the calyx that each KC lies in, on three calyces. Earlier, on the APL16 panel's targets, the same kinds of mechanism went through single runs, a grid and four rounds of joint fits. None of the new forms was fitted, and no combination of them was run.
- **Whether the ideas are behind the excess.**
  - **The calyx's space: unlikely, by every reading made so far.** The order is real in the connectome tables. The hemibrain's wiring carries it as connectivity, and that wiring has the same excess as seven versions of it without the order: 2.76 against a mean of 2.86. Read directly, a KC's zone explains under 0.01 of the variance of its number of odors on each of three calyces, where the lead glomerulus explains 0.141. A filter by zone moves the co-response away from the flies, and a local APL moved nothing ([idea 1](#space)).
  - **Gains in combination: behind a part of the excess, and not shown to be behind the rest.** The earlier mechanisms removed 0.69 of the excess of the model before them. Of the new forms two move the co-response toward the flies, and both pay for it. A fitted combination was approved on 2026-12-07 and is running, and its result is not presumed ([idea 2](#gains-combinations)).
  - **A local APL: closed in the forms that were run.** As the 529 units of the hemibrain's APL arbor, APL changes neither the megamat stage error nor the co-response, in the early model or in the best family. No zone of the calyx holds the co-responders, so a local inhibition has none to find zone by zone ([idea 3](#local-apl)).
- **What comes next.** Two experiments are running: a fit of five gains in combination, and an oracle that suppresses the model's own co-responders in the best family. The fit was approved on 2026-12-07, when Tom lifted the hold of 2026-12-03 on fits and searches. The inhibition among KCs by calyx neighbourhood was read by 2026-12-09: its reads cannot say whether that inhibition needs place, and permuted within zones its matrix does not stand in for the counted one ([idea 1](#space-next)). The co-responders were read zone by zone on 2026-12-07, and no zone carries them. Most other steps still wait on a decision ([what is open](#open)).
- **How firm this is.** Megamat has four soma flies, and the co-response cannot choose between models by the rule set for a measure. How many soma flies would be enough is not told by those four ([what is open](#open)). Every result is of a mechanism at fixed scales in one family of models. Probes and leads are marked as such.

## What the model's co-responders are, and how far they lie from the flies {#co-responders}

The first of the six experiments was the co-response and the number of odors per KC read at matched response rates at every soma reading, and what the model's co-responders are made of. It read recordings and saved runs only, and it fitted nothing. Its claims at three held-out readings were written down before those readings were made, and each was read once.

The co-response of the best family, held at each panel's response rate, against the flies'. The family's value is the mean over its eight wirings, and an error is the family's value minus the flies' mean in one-fly units. The family is above at a reading if it is higher than the flies' mean by more than the most atypical fly's distance on six of the eight wirings, by both readings

| KC somata (number of flies) | when read | the flies | the best family | error, reading of record | error, matched response rates | wirings above, of eight |
|---|---|---|---|---|---|---|
| megamat (4) | first | 1.93 | 2.85 | +5.46 | +7.09 | 8 |
| validation2's baseline flies (6) | first | 2.10 | 3.66 | +2.26 | +2.42 | 8 |
| the APL16 panel, APL on (11 recordings; fitted to) | first | 2.80 | 2.76 | −0.06 | +0.21 | 0 |
| the APL16 panel, APL off (8 recordings; fitted to) | first | 2.43 | 2.43 | 0.00 | +0.18 | 0 |
| validation2's set i (8) | once, on a written claim | 2.56 | 2.89 | +0.45 | +0.41 | 0 |
| validation2's set j (6) | once, on a written claim | 1.70 | 3.56 | +4.23 | +3.80 | 8 |
| the control mixtures, against the components' first block (4) | once, on a written claim | 2.76 | 4.15 | +1.73 | +1.80 | 6 |
| APL16 distance matrices | | !button[KC data](results/apl_effect/matrices/data.png) | !button[matrices](results/apl_effect/matrices/stage__E136__family.png) | | | |

- **The excess shows where the family was not fitted.** At megamat and at validation2's baseline flies it is above on all eight wirings. On the APL16 panel it is inside the flies' spread with APL on and with APL off.
- **Every saved model reads the same way at megamat.** All 27 saved settings of the family's antennal lobe and calyx, every new cell of a grid of the calyx, and the family on the male CNS's two calyces are above there. So the excess does not depend on the calyx's scales, on the wiring or on the brain.
- **Two of the three written claims held.** Set j is above on all eight wirings, and the control mixtures on six, the fewest that the class allows. At set i the family is inside. The confirmation rests on one clear reading and one near-tie.
- **The model lacks narrow responders more than it has extra broad ones.** At the response rate of megamat's two flies that respond less, the model leaves 0.64 of its KCs silent against the flies' 0.51. It gives 0.27 of its KCs one to three odors against 0.42, and 0.09 four or more against 0.06.
- **The excess sits in the strong responses.** At megamat the model's co-response is 1.48 times the flies' at the criterion of record and 0.98 times at a criterion of 2 noise SDs.
- **It appears between the claws and the somata.** By the sharing error split into its level and its pattern, the family's level of sharing on which units respond reads +0.29 one-fly units at megamat's KC claws and −0.98 at its KC somata. A negative level says that the model's odors lie nearer one another than the flies'.
- **The flies' own APL changes the co-response in the same direction, as a lead.** At the control flies' response rate, the flies' co-response is higher by 1.40 (+0.88 to +1.95) with APL output blocked (TNT), with more silent KCs (+0.08) and fewer narrow responders (−0.09). The model's excess looks like the flies' with less effective inhibition.
- **With APL off the same kind of KC had been seen on the earlier target.** There the best family makes 10 to 13 % of its KCs respond to eight or more of the 16 odors, against 7 % in the flies with APL output blocked (TNT). A third of the responses that blocking APL adds go to the 14 % of KCs with nine or more claws (the input-scaled KC threshold).

What the model's co-responders are made of: the share of the variance of a KC's number of megamat odors that each class of KCs explains, in the family on its eight wirings. A class carries the co-responders at 0.10 or more on six of the eight wirings, and it is a handle under that and above the permutations

| class of KCs | share of the variance of a KC's number of odors | the same with the class permuted among KCs, 95th percentile | verdict |
|---|---|---|---|
| the lead glomerulus | 0.141 | 0.030 | carries |
| the KC's weight from APL, before the breadth weighting | 0.080 | 0.004 | a handle |
| the KC's number of claws | 0.071 | 0.010 | a handle |
| the KC type | 0.063 | 0.003 | a handle |
| how many claws carry half of a response's drive | 0.009 | 0.007 | a handle |
| the zone of the calyx that the KC lies in, by its thirds from core to shell | 0.008 | 0.003 | a handle, and none within KC type: a near-tie |

- **The lead glomerulus carries them, as a lead.** KCs led by DM2 are 12 % of KCs and hold 29 % of the co-responses, those led by VM2 6 % and 16 %, and those led by VM7d 4 % and 9 %. These are megamat's three most strongly driven glomeruli in the ORN input, so the carry may be the input's strength as much as the wiring's.
- **A KC's zone carries none of them.** No kind of zone explains more than 0.008 at the mean on any of three calyces, and the handle here does not stand against permutations within the KC type ([idea 1](#space-zone)).
- **A KC's weight from APL says which KCs, not how many.** The quarter of KCs with the lowest weight holds 46 % of the co-responses and the highest quarter 4 %. Evening those weights was read later and leaves the co-response where it was ([idea 3](#local-apl)).
- **No rule that removes responses reaches the flies at no cost.** As a bound, removing the KCs at four or more odors brings the co-response to the flies' and raises the soma strength error by 0.24. Dividing each KC by a power of its own largest values does so for 0.047, against a spread over the wirings of 0.032. Removing single-claw responses stops at 2.16, and removing the KCs led by the strongest glomeruli at 2.55. Removing the zone that is richest in co-responders raises it, to 3.17.
- **The earlier mechanisms removed a part of the excess.** On the hemibrain's wiring the bouton baseline reads 3.83 at megamat and the family as fitted 2.53, for the flies' 1.93. That is 0.69 of the baseline's excess by the reading of record, 0.51 at matched response rates and 0.38 at validation2's baseline flies.
- **An oracle had shown what removing them can do.** On the APL16 panel an APL that inhibits the 8 to 11 % of KCs that respond to both ester groups without APL four to eight times harder than the rest gives the fruity × small-ester block at its measured size, at a cost in the per-odor response rates (oracle co-responder suppression).

### Against a second set of flies {#second-flies}

Megamat's flies and the control flies of the APL16 panel were recorded by different experimenters. So "not fitted" and "another set of flies" had not been told apart. The co-response on the odors that megamat and the APL16 panel share read both sets and both of the family's runs on the 12 shared odors, at one response rate.

The co-response on the 12 odors that both panels hold, 66 pairs. The family's values are means over its eight wirings

| | the flies {span=2} | the best family {span=2} |
| reading | megamat's flies (4) | control flies (11 recordings) | megamat run | run on the APL16 input |
|---|---|---|---|---|
| every fly and run at the control flies' response rate, 0.0747 | 2.57 | 2.93 | 3.87 | 3.41 |
| every fly and run at megamat's flies' response rate, 0.1029 | 2.17 | 2.44 | 3.15 | 2.77 |
| each set at its own criterion | 2.22 | 3.03 | 3.11 | 3.37 |
| APL16 distance matrices | | !button[KC data](results/apl_effect/matrices/data.png) | | !button[matrices](results/apl_effect/matrices/stage__E136__family.png) |

- **The excess at megamat is the model's.** At one response rate the megamat run lies above megamat's flies and above the control flies' mean on every wiring.
- **It is not a large excess over the control flies.** By the control flies' spread the megamat run is inside: it lies beyond their most atypical recording on 3 of 8 wirings only.
- **The two sets of flies are not told apart at one response rate.** Their gap is 0.36, with an interval of −0.03 to 0.74. At their own criteria they differ by 0.80, mostly because megamat's flies respond at a higher rate on these odors.
- **The fit to the APL16 panel hides a part of the excess.** On the 12 shared odors the family's run on the APL16 input lies 0.47 above the control flies' mean, about one of their one-fly units. On all 16 odors it is inside.

### What limits these readings {#co-responder-limits}

- **The co-response describes and cannot choose.** Two halves of the APL16 recordings order the saved settings by its error at 0.24 with APL on and −0.70 with APL off, where 0.8 is asked of a measure. At megamat and at validation2 every setting lies above the flies, so the test says little there.
- **Megamat has four soma flies at two response levels.** Its one-fly unit for the co-response is 0.17, so its errors run large in one-fly units.
- **How many soma flies would be enough is not told by the four.** How many flies a soma reading needs to order the calyx was read on 2026-12-07, on strength by odor and not on the co-response. To order settings that differ only in the calyx, megamat's four would need about {{E169/part_m_parts.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own:need ~ .0f}} flies to a half, and only a lower bound of {{E169/part_m_parts.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own:lower_bound ~ .1f}} is firm. Counting older recordings, {{E169/part_o_flies.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own;flies=with the fifth and every older fly:n_flies ~ .0f}} megamat soma flies exist, and {{E169/part_o_flies.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own;flies=with the fifth and the 4 readable:n_flies ~ w}} can be read now ([what is open](#open)).
- **It is in no gate.** Whether the co-response at matched response rates is read beside the gate as a guard is asked of Tom and Yang and not answered.
- **The APL16 panel's numbers involve paa, euc and -aPine,** whose model input is ORN data within 1 log10 unit of the flies' concentrations.

## Idea 1: the calyx's space {#space}

### What the literature says, as far as it was checked {#space-literature}

A planning read on 2026-12-03 checked these papers at the level of abstracts and records, unless the table says otherwise. No paper was read in full for this page.

| what is reported | source | how far it was checked |
|---|---|---|
| the mushroom body is four clonal units | Ito et al. 1997, Development 124:761 | abstract or record |
| in the adult calyx the clones' dendrites keep to separate spaces | Zhu, Chiang and Lee 2003, Development 130:2603 | abstract or record |
| KC dendrites form 17 complementary domains by clone and birth order, aligned with a map of PN axons | Lin et al. 2007, Cell 128:1205 | abstract or record |
| PN terminals form three zones that the calyx and the lateral horn share, and KC dendrites cross them | Tanaka et al. 2004, Curr Biol 14:449 | abstract or record |
| the inputs to single KCs look random | Caron et al. 2013, Nature 497:113 | abstract or record |
| the wiring is random with biases that form without sensory activity | Hayashi et al. 2022, Curr Biol 32:4000 | abstract or record |
| non-random sampling tied to where PN axons lie, with a model that discriminates the favoured inputs better | Zheng et al. 2022, Curr Biol 32:3334 | abstract; built on a connectome outside the two that this work may use, so it is named and no number of it is quoted |
| APL acts locally, and its calyx response follows where the PN input is | Amin et al. 2020, eLife 9:e56954; Prisco et al. 2021, eLife 10:e74172 | abstract or record |
| the four clonal groups of α/β KCs form subregions of the calyx, and in a model the calyx's spatial structure has only a modest effect on the KCs' representation | Li et al. 2020 | as cited in the note on the clone proxy; how fully it was read is not recorded |
| KCs take spatially co-located inputs from an orderly map of PN boutons | Thornton-Kolbe et al. | as cited in the same note; how it was read is not recorded |

- **Which is "the paper on quadrants" is a guess.** The planning read took Ito et al. 1997, Zhu, Chiang and Lee 2003 and Lin et al. 2007 to be the likely ones. A later note adds Armstrong et al. 1998, on four calyx quadrants of the α/β KCs, from an abstract-level summary.
- **The anatomy is established and the function is not.** No verified paper shows zones of the calyx filtering co-responders in recordings. One paper claims a functional gain in a model, and one reports that the effect of the calyx's structure in a model is modest.

### What the connectome tables hold {#space-tables}

The spatial order was read from the hemibrain's and the male CNS's tables as curated by Pratyush, with 200 permutations for each number. A zone was defined for every model KC on all three calyces: 1,732 KCs in the hemibrain, 1,864 and 1,884 in the male CNS's left and right calyces.

| calyx | PN boutons | glomeruli | share of a bouton's position that its glomerulus explains (labels permuted, 95th percentile) | mean distance of a KC's claws from their centroid, µm | the same with claws permuted among KCs, µm |
|---|---|---|---|---|---|
| hemibrain | 404 | 54 | 0.34 (0.16) | 10.5 | 16.4 |
| male CNS, left | 527 | 54 | 0.35 (0.12) | 10.4 | 15.9 |
| male CNS, right | 508 | 53 | 0.36 (0.12) | 10.8 | 16.5 |

- **The calyx has the order that the idea needs.** A glomerulus's boutons sit together: its label explains about a third of a bouton's position, two to three times the permuted level. In the hemibrain it explains 0.60 along one axis, for a permuted 0.17. A KC's claws lie about two thirds as far apart as claws dealt at random.
- **The shell, the core and the quadrants are readable by position.** The radial thirds and the sectors of the zone tables are those parts. They are of a KC's place, and the glomerulus's share above is of a PN bouton's place.
- **KC types are not spread evenly over them.** Between the main plane's quadrants and KC type, Cramér's V is 0.21 to 0.34. So a reading by zone has to be made within KC type, and it was ([below](#space-zone)).
- **Quadrants by lineage can now be read, on the hemibrain.** A table of the neuroblast lineage of 1,928 hemibrain KCs, from Pratyush's curation, was added on 2026-12-09: four lineages of 429 to 543 KCs. Of the 1,866 hemibrain KCs that have a zone, 1,786 have a lineage. Each lineage holds every main KC type, in nearly equal numbers for the α/β and α′/β′ types and less evenly for the γ KCs. So a lineage is less tied to KC type than a zone is.
- **A lineage leans to a sector and is not one.** Each lineage's largest sector holds 0.39 to 0.60 of its KCs, and each sector's largest lineage holds 0.44 to 0.54 of the sector's. So the sectors that were read by position stood in for the clones only loosely. The read by lineage is approved and not yet made ([what is open](#open)).
- **The male CNS has no lineage table.** A proxy from the dendrites' positions found four stable groups of the late-born α/β KCs, mirrored between the two male calyces, and nothing tied the other KC types to them. It was not a usable stand-in for clone labels. It can now be checked against the hemibrain's lineages.

### How much of the order the model's wiring already carries {#space-wiring}

The best family runs on the hemibrain's wiring and on seven re-drawn versions of it. On the hemibrain's wiring a claw's place goes with its glomerulus, as in the brain. On the re-drawn ones it does not. So a comparison of the two reads whether the order matters as connectivity.

| experiment | target | what was compared | how it came out | the number that decided it | APL16 distance matrices |
|---|---|---|---|---|---|
| the PN->KC wiring substrate | the APL16 panel | the hemibrain's claw wiring against four kinds of shuffle of it, in the early model | the real wiring matches the flies' pair structure no better than its shuffles | agreement of the model's and the control flies' deviations from the ORN prediction: 0.05 on the real wiring, 0.18 to 0.30 as the means of the four kinds of shuffle | !button[matrices](results/apl_effect/matrices/E4_substrate__uniform_sp0.05_seed18.png) |
| the wiring feature behind the block | the APL16 panel | fitted models on the real wiring and on four kinds of shuffle, then fitted again | the fruity × small-ester block is the fit's and not the wiring's. What the real wiring alone carries is the natural-source alignment | block +0.055 refitted on a wiring with every claw re-assigned at random, the flies' +0.055; natural-source alignment, APL on / APL off: 0.34 / 0.36 to 0.37 on the real wiring, 0.21 to 0.27 / 0.22 to 0.31 on the shuffles, the flies' 0.44 / 0.36; APL on minus off at or below zero on every wiring, the flies' +0.08 | !button[matrices](results/apl_effect/matrices/E47_wiring_features__A_thr40_gain1.5_claw_permutation-seed5_retuned.png) |
| the co-input-preserving shuffle | the APL16 panel | shuffles that keep every glomerulus pair's count of shared KCs, on other KCs | the pairwise counts do not bring back what the real wiring carries with APL off, and no wiring moves ρ on odor-odor distances | ρ on odor-odor distances 0.65 to 0.67 with APL on and 0.64 to 0.67 with APL off on every wiring | !button[matrices](results/apl_effect/matrices/E59_coinput_shuffle__M_thr40_gain1.5_curveball_matched-seed2_retuned.png) |
| the APL-effect fit on re-drawn wirings (the model as a population of flies) | the APL16 panel | the best family fitted on the real wiring and on seven re-drawn ones | the real wiring stands in the middle, and the family's error is common to all eight | APL-effect loss through the calibrated readout 0.056 on the real wiring, 0.047 to 0.064 on the others (floor 0.039) | !button[matrices](results/apl_effect/matrices/E72_wiring_population__wiring-curveball_within_type_matched-seed1_rate0.068_aplboth_refr3_adapt0.04142t1000_k2_cap3.png) |
| the best family on the male CNS's two calyces | the APL16 panel | the family fitted on a second brain's two calyces | the left calyx reads worse than every hemibrain wiring, and the right inside their range | pattern part through the calibrated readout 0.0715 (left) and 0.0608 (right), for 0.047 to 0.064 over the eight hemibrain wirings | !button[matrices](results/apl_effect/matrices/E130_malecns_family__cx-malecns-right_rate0.068_aplboth_kckc0_kcm-malecns-right_k2_cap3.png) |
| the co-response and the number of odors per KC read at matched response rates at every soma reading, and what the model's co-responders are made of | the stage target | the family's co-response at megamat on the hemibrain's wiring against the seven re-drawn ones | the hemibrain's wiring is not special | 2.76 against a mean of 2.86, 0.10 apart, where the most atypical re-drawn wiring lies 0.16 from the others; the flies' 1.93 | !button[matrices](results/apl_effect/matrices/stage__E136__family.png) |
| a local APL in the best family | the stage target | what a local APL changes on the hemibrain's wiring, where a claw and its bouton share a place, minus the same on four re-drawn wirings | nothing follows the order: the sign turns with the reading | megamat stage error +0.004 to +0.010 (bar 0.020); co-response's error −0.42 to −0.13 by the reading of record and +0.12 to +0.50 at matched response rates (spreads 0.637 and 0.736) | !button[coupling 1](results/apl_effect/matrices/stage__E162__U1.png) !button[largest coupling](results/apl_effect/matrices/stage__E162__Umax.png) |

- **As connectivity the order filters nothing that was measured.** The model with the real map and the models with the map scrambled have the same excess of co-responders. On the megamat stage error the hemibrain's wiring reads 0.905, inside the eight wirings' range of 0.889 to 0.936.
- **A second brain does not change this.** On the male CNS's two calyces the family is above the flies at megamat on the co-response, as on the hemibrain.
- **What the real wiring was found to carry is small and lies elsewhere.** On the earlier target it was the natural-source alignment, a statistic that is reported only since 2026-11-19. No reading has tied it to place in the calyx.

### What a zone explains of the model's broad KCs {#space-zone}

The direct reading was made on 2026-12-07, from the zone tables and saved runs, with no model run. It is the sixth class of the table of classes ([above](#co-responders)), and its rules were fixed with that table's, before any class was read.

The share of the variance of a KC's number of megamat odors that the KC's zone explains, in the best family at megamat's KC somata by the reading of record: the mean over a calyx's wirings, with the largest wiring in parentheses. The zones were permuted 200 times among all KCs and 200 times among the KCs of each type. A kind of zone carries the co-responders at 0.10 or more on six of eight wirings, or three of four, and it is a handle under that and above the permutations on as many.

| calyx (wirings) | kind of zone | share of the variance of a KC's number of odors | permuted among all KCs, 95th percentile | permuted within KC type, 95th percentile | verdict | verdict within KC type |
|---|---|---|---|---|---|---|
| hemibrain (8) | thirds from core to shell | 0.0078 (0.0138) | 0.0034 | 0.0109 | a handle | none |
| hemibrain (8) | halves along the second axis | 0.0038 (0.0065) | 0.0022 | 0.0109 | a handle | none |
| hemibrain (8) | halves along the first and third axes, and the sectors | 0.0003 to 0.0043 (0.0150) | 0.0021 to 0.0044 | 0.0020 to 0.0156 | none | none |
| male CNS, left (4) | all five kinds, and the calyx modules | 0.0013 to 0.0078 (0.0195) | 0.0019 to 0.0064 | 0.0019 to 0.0060 | none | none |
| male CNS, right (4) | halves along the third axis | 0.0053 (0.0129) | 0.0019 | 0.0030 | a handle | none |
| male CNS, right (4) | the other four kinds, and the calyx modules | 0.0001 to 0.0041 (0.0093) | 0.0019 to 0.0053 | 0.0023 to 0.0060 | none | none |
| for scale: the lead glomerulus, hemibrain (8) | — | 0.141 (0.177) | 0.030 | — | carries | — |

- **No zone carries the co-responders, on any calyx.** A class that carries explains 0.10 or more. No kind of zone explains more than 0.008 at the mean over a calyx's wirings, or more than 0.020 on any one wiring. The lead glomerulus explains 0.141.
- **What a zone explains is mostly the KC type's.** Two kinds of zone on the hemibrain and one on the right male calyx lie above their permutations among all KCs. KC types lie unevenly over the zones. Against permutations within the KC type the hemibrain's thirds lie above on two of eight wirings and the right calyx's halves on two of four, where six and three are asked. So the handles are near-ties.
- **Where the co-responders sit.** On the hemibrain's eight wirings the shell third holds 0.30 of the KCs and 0.38 of the co-responses, and the core third 0.35 and 0.27. That is a small tilt toward the shell.
- **A filter by zone does not reach the flies.** As a bound, the KCs of the zone that is richest in co-responders were removed with the response rate held: the shell third on seven wirings and a sector on the eighth, 351 to 522 KCs. The co-response rises on every wiring, from 2.85 to 3.17 at the mean, where the flies read 1.93. The responses pass to other KCs. The soma strength error rises by 0.075, against a spread over the wirings of 0.032.
- **The other readings agree.** At validation2's two other sets of flies and at the control mixtures no kind of zone is a handle, with mean shares of 0.0002 to 0.0059. On raw spike counts the family's classes are the same. In the first fit to all megamat stages, on four wirings, three kinds of zone are handles and none stands within KC type.
- **Each brain's own wiring reads a little higher, as a lead.** On a re-drawn wiring a KC keeps its zone and its claws take other boutons, so only a brain's own wiring can show the PNs' order acting through a zone. The hemibrain's own reads 0.014 for the thirds, against at most 0.012 on its re-drawn versions, and 0.015 against at most 0.008 for the sectors. The male calyces' own wirings reach 0.019 and 0.013, against at most 0.006 on theirs. At validation2's two other sets the hemibrain's own reaches 0.030, against at most 0.005.
- **Even there a zone explains a quarter of what the lead glomerulus does, or less.** On the hemibrain's own wiring the lead glomerulus explains 0.147 at megamat, and 0.120 and 0.125 at validation2's two other sets. These are single wirings. The comparisons on the male calyces and at validation2 are read off the saved tables' rows.
- **What it means for the idea.** In the model, where a KC lies in the calyx says almost nothing about how many odors it responds to. Most of the little it says is found on the re-drawn wirings too, where a claw's place no longer goes with its glomerulus, so it is not the PNs' order. With no zone that holds the co-responders, a filter that acts zone by zone has nothing to act on, whatever its mechanism.
- **What it does not read.** A zone is of a whole KC, by the centroid of its claws, which lie about 10.5 µm from it. Zones of single claws or of PN boutons were not read. Quadrants by lineage were not read either: the hemibrain's lineage table arrived on 2026-12-09, and that read is approved and not yet made ([above](#space-tables)). A later experiment asked something else, whether the inhibition among KCs needs place, and its reads cannot say ([below](#space-next)).
- **One earlier reading is withheld.** Whether inhibition that follows the calyx space that glomeruli share carries the common error was read in the APL calyx maps against the connectome. It rests on connectome tables that are on hold, and no number or verdict of it is shown.

### What the inhibition among KCs by calyx neighbourhood told {#space-next}

The inhibition among KCs by calyx neighbourhood was approved by Tom on 2026-12-07 and read by 2026-12-09. It read the one mechanism of the best family that follows place: the inhibition among KCs, whose weights are the hemibrain's counted contacts between claws. Nothing was fitted.

- **Why this mechanism.** Under the stage target only the hemibrain's own matrix stood where a pooled neuron or a matrix shuffled within pairs of KC types did not (the rise of the inhibition among KCs beside the weaker antennal-lobe normalization, along its dose and in other forms). On held-out wirings and flies the megamat stage error reads 0.931 to 0.936 with it, for 1.049 in the unrefitted family. Those verdicts are near-ties under resampling of megamat's flies.
- **What the matrices show, with no model run.** In the hemibrain 0.172 of the matrix's weight joins KCs whose claws lie within 1 µm, where 0.028 of the pairs of KCs lie. On the male calyces it is 0.128 and 0.129, for 0.022 of the pairs. The male matrices are about two thirds as dense.
- **What was run.** On the hemibrain, the counted matrix against a matrix by claw distance alone, and against the counted matrix with partners permuted within a zone and a KC type. Both keep each KC's number of partners and its weights. On each male calyx, its own matrix was given the hemibrain's density or its shares by pair of KC types. There were 72 reads at fixed scales, at up to 5.83 times the family's scale.
- **Whether the inhibition needs place: the reads cannot say.** At 5.83 times the family's scale the megamat stage error reads 0.926 to 0.937 under every form, against 0.936 with the counted matrix and 1.049 in the unrefitted family (lower is better). No form is told apart from the counted matrix, whose own hold is a near-tie. None holds: by distance alone the somata's other views get worse.
- **On the zones.** The matrix permuted within zones keeps the zone cells and the shares by pair of KC types exactly. It holds at neither dose, and at the larger one it moves the APL16 somata with APL on away from the flies by 0.079 and 0.076 from the family, where the spread is 0.051. So the zones do not stand in for the counted matrix. With the co-responders read by zone ([above](#space-zone)), nothing so far points to the shell, the core or a sector as the filter.
- **On the male calyces: one lead and no carrier.** The shares by pair of KC types move nothing. On its one draw, the hemibrain's density on the right calyx is nearer the flies than that calyx's own matrix at validation2's somata (−0.076, spread 0.038) and at the APL16 somata with APL on (−0.084, spread 0.051). It raises the pattern part of the APL-effect loss, 0.078 against 0.072, and lowers response rate ρ with APL on, 0.51 against 0.58. Following it up needs Tom's word ([what is open](#open)).
- **Realism.** Response rate ρ with APL on falls below the band's 0.37 on two single wirings: the matrix shuffled within pairs of KC types at 0.36, and the matrix permuted within zones at the larger dose at 0.28. Their means over four wirings are 0.49 and 0.48, and the family reads 0.73.
- **What it did not tell.** It lowered no error and chose no dose. It did not read PN projection zones or a local APL. It cannot separate the receptor, the site, survival through the block of APL's output or adaptation. Every number of the APL16 panel involves paa, euc and -aPine.
- **The carrier in the fly is unknown.** The one reported lateral suppression among KCs, in Manoim et al. 2022, is at the γ KCs' axons in the lobe, through mAChR-B. That paper finds no mAChR-B at the calyx dendrites and no effect of its knockdown there. Dendritic mAChR-A (Bielopolski et al. 2019) and a calyx-local, uneven loop through APL stay open. Both papers were read in full on 2026-12-07 for Tom's question about it.

## Idea 2: glomerulus- and KC-specific gains to and from APL {#gains}

### What was tried on the APL16 panel's targets {#gains-earlier}

These experiments were scored on the earlier targets: the distances between odors on the APL16 panel with APL on and with APL off, and later the APL effect pair by pair. A lower loss is better there.

| experiment | which gain it tried | how it came out | the number that decided it, where one did | APL16 distance matrices |
|---|---|---|---|---|
| KC heterogeneity | KC-specific: thresholds and APL coupling by KC type | no pair-specific structure. Its thresholds by claw number were later found not to have been applied | ρ on odor-odor distances with the control flies 0.55 with APL coupling scaled by type, 0.55 without | !button[matrices](results/apl_effect/matrices/E5_kc_heterogeneity__claw_sp0.05_type_abprime_x2.png) |
| breadth-weighted APL | KC-specific, from APL: the APL→KC weight by the KC's breadth to a power | every statistic moves toward the flies with the power. It removes the non-specific shared responders and half of the ester groups' | ρ on odor-odor distances with the control flies 0.573 unweighted, 0.642 at the third power (ceiling 0.97) | !button[matrices](results/apl_effect/matrices/E12_breadth_apl__spikes_k2.png) |
| the breadth x shared-input APL rule; panel-general glomerulus scores and the APL-synapse anatomy check | KC-specific, from APL, by the glomeruli of a KC's claws | the rule makes the fruity × small-ester block only if its glomeruli are chosen from the two ester groups. No score from the whole panel does, and the hemibrain's APL synapses are, if anything, placed against those glomeruli | a description of which KCs to remove, not a mechanism; no single number | !button[shared-input rule](results/apl_effect/matrices/E15_breadth_shared_apl__claw-dynamics_coinc3_sp0.05_k2_m1.png) !button[panel-general scores](results/apl_effect/matrices/E17_panel_general_apl__claw-dynamics_coinc3_sp0.05_blockset_k2_m1.png) |
| KC-KC lateral inhibition | KC-specific, not through APL | by itself a weak second APL. With the breadth weighting it removes co-responders of the two ester groups | those KCs, 12 % of all, supply 55 to 67 % of the ester responses lost and receive 25 to 42 % of those gained | !button[matrices](results/apl_effect/matrices/E8_kc_kc_inhibition__breadth3_tau0.3_kckc30.png) |
| the threshold x breadth x KC-KC grid | a per-claw threshold, the breadth weighting and the inhibition among KCs in combination | complementary and additive. What stays unexplained points at the input | ρ on odor-odor distances with APL off at most 0.68 (ceiling 0.97) | !button[matrices](results/apl_effect/matrices/E19_thr_breadth_kckc__thr40_k2_kckc0.png) |
| per-glomerulus drive normalization | glomerulus-specific, feedforward: each glomerulus's peak made equal | worse: an odor's recruitment then follows which glomeruli were boosted | no single number | !button[matrices](results/apl_effect/matrices/E20_glomerulus_gain__a1_thr40.png) |
| the oracle glomerulus gain for the weak-input odors; the oracle glomerulus gain in the combined model | glomerulus-specific, feedforward, as an oracle: 1.5 on eight glomeruli | it recruits the weak odors and costs the strongly driven esters. In the combined model the gain and the fruity × small-ester block compete | ms from 0.002 to 0.042 of KCs with APL off (the flies' 0.116); block +0.050 without the gain and −0.001 with it (the flies' +0.055) | !button[weak-input odors](results/apl_effect/matrices/E27_glomerulus_gain__oracle_g3.png) !button[combined model](results/apl_effect/matrices/E28_gain_combined__thr40_k2_kckc30_g1.png) |
| the oracle gain decomposed by glomerulus; the reduced gain sets in the joint fit | which of the eight glomeruli matter | one glomerulus, DC2, carries the gain's structural benefit, and it is not a weak-odor glomerulus | fitted again with DC2 alone, the loss then in use reads 1.60 against 1.72 with all eight | !button[by glomerulus](results/apl_effect/matrices/E39_gain_decomposition__thr70__only_DM1.png) !button[reduced sets](results/apl_effect/matrices/E40_reduced_gain_set__thr40_gain1.5_k2_core3_cap3.png) |
| structured centrifugal input to the calyx | glomerulus-specific inhibition at the PN boutons, by the hemibrain's centrifugal synapses | it silences the odors of a few glomeruli and the response rates collapse | response rate ρ, APL on / APL off: from 0.68 / 0.80 to 0.31 / 0.45 (ceilings 0.98 / 0.97) | !button[matrices](results/apl_effect/matrices/E9_centrifugal_input__bouton_bouton_s5.png) |
| the input-scaled KC threshold | KC-specific: a threshold scaled to the KC's summed claw weight | it spreads the release of KCs with APL off as in the flies, and the APL effect pays in every family | APL-effect loss worse by 0.011 to 0.015 after a refit in two families | !button[matrices](results/apl_effect/matrices/E71_input_scaled_threshold__c2ceil_base.png) |
| the glomerulus profile of APL inhibition; the input and APL's glomerulus profile fitted on several wirings at once | glomerulus-specific, from APL: APL's weight by glomerulus at the KC, the claw or the bouton | one glomerulus doubled moves little. A fitted profile fails on odors left out, and searched on four wirings it carries a little and costs more | APL-effect loss 0.054 to 0.063 with one glomerulus doubled, 0.056 unchanged (floor 0.039); gain where not fitted 0.0018 and 0.0017, with 0.003 asked | !button[profile](results/apl_effect/matrices/E75_glomerulus_apl_profile__C2_D2s1_cell_ridge_x0.5.png) !button[several wirings](results/apl_effect/matrices/E83_cross_wiring_fit__DI_halfB_s0.6_M1.png) |
| the co-response read with a checked estimate and the breadth weighting inside the models' APL | KC-specific, from APL: twelve other breadth weightings | at best level with the family's own | the others are worse by 0.004 to 0.022 on the pattern part | !button[matrices](results/apl_effect/matrices/E89_apl_breadth_weighting__C2_F_k2_M1.png) |
| the differences between the hemibrain and the male CNS's left calyx moved one at a time | glomerulus-specific, from APL: APL's synapses at the boutons by glomerulus, exchanged between two brains | it closes about 0.6 of the second brain's gap, in one direction only | 0.0097 of a gap of 0.0164 on the left calyx, and 0.0036 the other way | !button[matrices](results/apl_effect/matrices/E133_calyx_transplants__S2_B_hemibrain-argmax_seed3.png) |
| the KC types in the best family and in the recordings | KC-specific by type, as a description | the family's APL nearly silences its γ KCs. No recording says whether flies do | response rate with APL on 0.035 in the γ KCs and 0.088 in the α/β KCs | — |

The best family is what this work left: the breadth weighting of APL→KC, APL at the PN boutons and the inhibition among KCs, with no per-claw threshold and no glomerulus gain. The combinations were fitted on the APL16 panel only.

### What was tried under the stage target {#gains-stage}

Two experiments read the gains in the best family at fixed scales, on all eight wirings, with megamat held out: the KC-specific gains under the stage target, and the feedforward forms at the claws under the stage target.

Each change against the best family. The family's megamat stage error is 0.918 with a bar of 0.020, and lower is better. Its co-response at megamat's somata is 2.85 for the flies' 1.93, and its error there is 5.46 one-fly units with a spread of 0.64. A change moves the co-response toward the flies if that error falls by more than the spread on six of the eight wirings

| change to the best family | megamat stage error, change | co-response at megamat's somata | its error (wirings that fall, of eight) | what it costs or shows | APL16 distance matrices |
|---|---|---|---|---|---|
| APL's breadth weighting removed (a control) | +0.010 | 3.52 | 9.43 (0) | the weighting is what keeps the family near the flies off its own panel | !button[matrices](results/apl_effect/matrices/stage__E161__K0.png) |
| the breadth taken over all 55 stimuli on hand | +0.002 | 2.93 | 5.92 (0) | it moves the co-response at validation2 only, and not once validation2's odors are left out of the breadth | !button[matrices](results/apl_effect/matrices/stage__E161__B1.png) |
| the KCs' output to APL weighted by the breadth, at two exponents | +0.023 and +0.070 | 2.85 and 2.84 | 5.47 and 5.39 (0) | the megamat stage error rises beyond the bar, at the PN boutons and the KC claws | !button[exponent 1](results/apl_effect/matrices/stage__E161__T1.png) !button[exponent 2](results/apl_effect/matrices/stage__E161__T2.png) |
| a KC's threshold scaled to its summed PN→claw weight, at two powers | +0.002 and +0.002 | 2.85 and 2.89 | 5.44 (2) and 5.71 (0) | nothing moves | !button[power 0.25](results/apl_effect/matrices/stage__E161__H1.png) !button[power 0.5](results/apl_effect/matrices/stage__E161__H2.png) |
| a KC's threshold scaled to its drive, at the power 0.5 | +0.007 | 2.64 | 4.19 (6) | the APL16 panel's error over all three views rises from 0.875 to 0.938 with APL on (bar 0.031) and from 0.896 to 1.200 with APL off (bar 0.029) | !button[matrices](results/apl_effect/matrices/stage__E161__D1.png) |
| the same at the power 1 | −0.008 | 3.41 | 8.80 (0) | the co-response moves away. Thresholds differ 316 times between KCs, against 9.0 in the family | !button[matrices](results/apl_effect/matrices/stage__E161__D2.png) |
| a per-claw threshold of 40 Hz | +0.075 | 2.58 | 3.86 (7) | the megamat stage error rises beyond the bar on every wiring | !button[matrices](results/apl_effect/matrices/stage__E163__C1_fam.png) |
| a per-claw threshold of 70 Hz | not held | — | — | the response rate with APL off cannot be kept on any of the four wirings read | — (not held) |
| each claw weighted by its count of PN→KC synapses in the hemibrain | −0.002 | 3.13 | 7.13 (0) | the co-response moves away, on the hemibrain's wiring as on the re-drawn ones | !button[matrices](results/apl_effect/matrices/stage__E163__G1_fam.png) |
| each glomerulus's weights scaled toward an equal peak input, at the power 0.5 | +0.047 | 2.84 | 5.40 (0) | the megamat stage error rises beyond the bar | !button[matrices](results/apl_effect/matrices/stage__E163__G2a_fam.png) |
| the same at the power 1 | +0.120 | 2.79 | 5.07 (3) | response rate ρ with APL on falls under its realism band on all eight wirings | !button[matrices](results/apl_effect/matrices/stage__E163__G2b_fam.png) |

- **No change lowers the megamat stage error beyond its bar.** By the rule for an improvement, none is one.
- **The two glomerulus gains carry no free factor per glomerulus.** One is the connectome's synapse counts and the other is one exponent on the ORN peaks. The second lowers the weights of DM2, VM2 and VM7d, the glomeruli that lead the co-responders, and still does not help at an acceptable cost.
- **Gains to and from APL by glomerulus were not read under the stage target.** Their earlier readings are in the table above.

### The two changes that move the co-response, and their trade {#gains-trade}

- **Two changes move the co-response toward the flies, and neither reaches them.** The threshold scaled to a KC's drive at the power 0.5 brings it from 2.85 to 2.64, and the per-claw threshold of 40 Hz to 2.58, for the flies' 1.93.
- **The threshold scaled to the drive is a near-tie, and it pays on the panel that the family was fitted to.** It moves on six of eight wirings by the reading of record and on five at matched response rates. The APL16 panel's breadth among units and sharing between odors get worse, and 0.45 of the family's mean APL effect is lost.
- **The per-claw threshold moves it under both readings, and pays on strength by odor.** The megamat stage error rises by 0.075 for a bar of 0.020, and the APL16 panel's strength error by about 0.26. It asks for APL→KC scales of 4.1 to 7.5 times the family's, and response rate ρ with APL on falls under its realism band on two wirings.
- **How the per-claw threshold works.** It removes the KCs that sum several weaker claws: the share of responses that rest on one claw rises from 0.53 to 0.87. It also answers a weak odor less. The KCs' response rate to ma at 10^-7 falls from 0.0136 to 0.0101, for the flies' 0.050.
- **Against a second set of flies the two keep their move.** On the 12 odors that megamat and the APL16 panel share, at one response rate, each moves the megamat run toward megamat's flies by 0.42 of the family's excess of 1.30. Neither run reaches those flies on any wiring.

### The leads at validation2 {#gains-validation2}

- **At the full power of the drive, validation2's strength error falls.** It falls by 0.246 for a bar of 0.038, and by 0.218 with validation2's odors left out of the drive. Read at validation2's two other sets of flies the fall is found again, at −0.165 and −0.166.
- **It is one view bought with another.** Sharing between odors gets worse by 0.94 to 1.28 at those two sets, the control mixtures pay, and the thresholds differ by more than 300 times between KCs. So it is a lead.
- **At the power 0.5, with the read panel's odors left out, the move of the co-response stays at validation2 only.** It moves on 8 of 8 wirings at validation2's baseline flies and on 5 of 8 at megamat. Its small fall of validation2's strength error at the six baseline flies, −0.042, turns into a rise at the two other sets, +0.074 and +0.067.
- **Validation2 is not cleanly held out for these gains.** The drive, the breadth and the ORN peaks were taken over the inputs of every panel on hand, unless a row says that they were left out.

### Combinations {#gains-combinations}

- **The combination that was asked about was proposed and then withdrawn.** By its own rule it was to run only if two of the three mechanism experiments gave a change that is free on the gate. None did.
- **The combinations that exist do not close the excess.** The best family is one. The reference model adds a per-claw threshold and a glomerulus gain: its co-response at megamat is 2.58 on one wiring, for the family's 2.53 as fitted on the same wiring and the flies' 1.93. Its strength error at megamat's somata is 1.12 against the family's 0.90, and at validation2 1.37 against 1.05.
- **A fitted combination is running, and its result is not presumed.** Every new form had been read alone, at fixed scales. On 2026-12-07 Tom lifted the hold of 2026-12-03 on fits and searches, first for this fit and then in general, for now. The experiment is the calyx's gains fitted in combination, with megamat's co-response held inside the flies' range and the same fit under strength alone beside.
- **What is fitted.** Five gains together, with the additive term of the antennal lobe's normalization fixed at {{json:results/E139_normalization_ladder/classes.json:classes.F_inhadd1000.rung ~ .0f}}: APL's inhibition of the PN boutons, the inhibition among KCs up to {{E141/writeup_values.csv:arm=D5.8_inhadd1000;stage=four_stages;panel=megamat;condition=on;half=held;statistic=kckc_factor:value ~ .2f}} times the family's scale, the power of a KC's drive on its threshold, the per-claw threshold and the exponent of APL's breadth weighting. None is per glomerulus or per odor, so the glomerulus-specific gains of this idea are not in the fit.
- **The question it asks.** Strength by odor, the gate, does not see which KCs respond together, and under it alone the one filter that was fitted before, the per-claw threshold, went to zero. This fit keeps strength as its loss and takes its point only where megamat's co-response lies inside the flies' range, at matched response rates. The result is the price of that on strength by odor, against the same fit under strength alone.
- **The ceiling.** It lies above the mean of the flies that the fit is made against by the distance of the most atypical megamat fly, {{json:results/E170_calyx_gains_fit/lock.json:constraint.ceilings.a.atyp_units ~ .2f}} of megamat's one-fly units: a co-response of {{json:results/E170_calyx_gains_fit/lock.json:constraint.ceilings.a.ceiling ~ .2f}}, for those flies' {{json:results/E170_calyx_gains_fit/lock.json:constraint.ceilings.a.half_mean ~ .2f}}. The fit reads the co-response at matched response rates, where the family's error is {{E160/part_m_classes.csv:key=class_saved_family_megamat_kc_soma_curve_noise:matched_error_mean ~ .2f}} of those units, for {{E160/part_m_classes.csv:key=class_saved_family_megamat_kc_soma_curve_noise:error_mean ~ .2f}} by the reading of record.
- **How far the saved changes are from it.** At matched response rates the fit's start, the family's calyx at the additive term {{json:results/E139_normalization_ladder/classes.json:classes.F_inhadd1000.rung ~ .0f}}, reads {{E160/part_m_classes.csv:key=class_saved_e139_f_inhadd1000_megamat_kc_soma_curve_noise:matched_error_mean ~ .2f}}. The threshold scaled to the drive at the power {{json:results/E164_apl_evenness_stages/classes.json:classes.D1L.spec.thr_power ~ .1f}}, with the read panel's odors left out of the drive as in the fit, reads {{json:results/E164_apl_evenness_stages/classes.json:classes.D1L.coresponse_matched.megamat/kc_soma.arm_mean_abs_error ~ .2f}}, and the per-claw threshold of {{json:results/E163_claw_forms/lock.json:quantile_rule.levels.fam.C1 ~ .0f}} Hz {{json:results/E163_claw_forms/classes.json:classes.C1_fam.coresponse_matched.megamat/kc_soma.arm_mean_abs_error ~ .2f}}.
- **If no evaluation meets the ceiling,** these gains in combination do not remove the excess, and the idea closes for these forms: a search's failure and not a proof. If it is met only against the fit's own two soma flies, the question goes to more megamat soma flies. How many would be enough has been read on strength by odor only, and megamat's four cannot say ([what is open](#open)).
- **If the ceiling is met at a price,** the price on strength by odor goes to Tom and Yang, stage by stage. If it is met within the bar, with every realism band kept, the point is a candidate and not a base, and it is fitted again on other wirings and flies.
- **What limits it.** Megamat has {{json:results/E160_coresponders/lock.json:readings.megamat/kc_soma.n_flies ~ w}} soma flies, two to a half, and no megamat fit has found the same calyx twice, so the result is a price and a direction and not calyx values. The loss adds a constraint that Tom and Yang have not adopted together: Yang has been asked, and by Tom's word of 2026-12-07 the fits do not wait for her answer. The co-response stays out of every gate and chooses nothing.
- **What a combination should keep** is the family's breadth weighting. Without it the co-response rises from 2.85 to 3.52 at megamat and from 3.66 to 4.73 at validation2's baseline flies.

## Idea 3: a local or compartmented APL {#local-apl}

| experiment | what it asked | how it came out | the number that decided it | APL16 distance matrices |
|---|---|---|---|---|
| local APL units | whether APL split into the 529 units of the hemibrain's APL arbor, at seven couplings, changes the distances between odors in the early model | nothing changes at any coupling. The units carry odor-specific patterns, and each KC averages over them | ρ=0.997 to 0.999 on odor-odor distances between the models with units and the model with one APL | — |
| the APL calyx maps against the connectome | what the flies' own APL does across the calyx (12 recordings of single planes, 8 flies) | the maps are reliable and mostly one map for all odors. Two readings against the wiring are withheld with the connectome tables on hold | one common map holds 88 to 96 % of a recording's summed squares; two presentations of a stimulus correlate at 0.95 | — |
| the flies' APL across odors in the held-out vial series | whether the odor-specific remainder of those maps is the odor's | it is, in a series that carries the quality caveat | the remainder returns with another vial of the same odor at r 0.80 to 0.89 and not with another odor, at −0.50 to 0.15 | — |
| the flies' APL at the weak odors and at the panel's concentrations | whether maps predicted from the hemibrain's and the male CNS's wiring can be tested on the recordings | no pair of odors can be tested on one imaged plane of another fly | power 0.05 to 0.34, where 0.8 is needed | — |
| the flies' APL against their KC claws in the dual-colour recordings | whether APL's calcium follows the claws' activity place by place | not decided while the leak of APL's colour into the KC channel is not known | no number carries a verdict | — |
| a local APL in the best family | whether the same 529 units, at the claws and the boutons, at five couplings, move the megamat stage error or the co-response | neither moves. The PN boutons get worse and the KC claws better by about their bars, and the two cancel | megamat stage error −0.001 to +0.002 (bar 0.020); co-response at megamat 2.84 to 2.87 for the family's 2.81 on the same five wirings and the flies' 1.93 | !button[coupling 1](results/apl_effect/matrices/stage__E162__U1.png) !button[largest coupling](results/apl_effect/matrices/stage__E162__Umax.png) |
| the evenness of APL's weights among KCs and over a KC's claws | which property of APL's counted synapses loses the mean APL effect on the earlier target | the inequality among KCs with the same number of claws, not the placement over a KC's claws | mean APL effect +0.148 with the inequality kept and +0.181 with it removed (the flies' +0.178) | !button[matrices](results/apl_effect/matrices/E99_apl_weight_evenness__K2_offclaw_d2_M1.png) |
| the evenness of APL's weights under the stage target | whether the model's co-responders are the KCs that APL's counted synapses leave under-inhibited | no. Evening the weights changes which KCs respond together and not how often | megamat stage error +0.002 to +0.013 (bar 0.020); co-response 2.83 with both evened, for the family's 2.85 and the flies' 1.93 | !button[amounts evened](results/apl_effect/matrices/stage__E164__Q2.png) !button[both evened](results/apl_effect/matrices/stage__E164__Q3.png) |

- **A local APL is closed in the best family at the couplings read.** The reason given for the early model was that a KC averages over five to six claws spread through the calyx. A bouton is one place, and the family makes about 0.70 of its APL inhibition there, so the units were run again with the bouton path. Nothing moved.
- **By zone a local inhibition has nothing to find.** With one APL, a KC's zone explains under 0.01 of the variance of its number of odors on each of three calyces, and removing the zone that is richest in co-responders raises the co-response ([idea 1](#space-zone)). The same reading with APL split into its units was planned for the hemibrain's wiring and was not made.
- **The claws are clustered, and not confined.** A KC's claws lie 10.5 µm from their centroid in the hemibrain, for 16.4 µm if dealt at random. A unit of APL's arbor still meets claws of many KCs.
- **The flies' APL is mostly global, with a measured local part.** The common map holds 88 to 96 % of a recording. The model's units share 0.860 to 0.967 of their evoked map over the couplings, which spans the flies' range. With each odor's mean removed the model's maps are less alike between odors than the flies': 0.68 to 0.73 against 0.74 to 0.83.
- **Nothing ties that local part to the wiring.** The predictions from bouton positions are withheld or lack the power to be tested, and the dual-colour reading is undecided.
- **Who and not how many.** With APL's counted weights evened, the fifth of KCs with the least APL holds 0.257 of the co-responses, down from 0.367 and near its share of KCs, 0.20. Other KCs take their place, and an exchange of the weights among like KCs does the same (0.276 and 0.281).
- **Compartments by KC type gave no handle.** APL coupling scaled by type made no pair-specific structure in the early model. The family's APL nearly silences its γ KCs, and no recording gives the flies' response rates by type.
- **A parameter that is hard to defend stays.** The family's 0.70 of APL's inhibition at the PN boutons stands against 0.105 of APL's calyx synapses there in the hemibrain.

## What has not been tried, and what is running {#open}

| what has not been tried | why not | what it needs |
|---|---|---|
| the co-responders by zone with APL split into its local units | planned in the local APL experiment for the hemibrain's wiring, and not made. With one APL no zone carries them ([idea 1](#space-zone)) | a reading of saved runs, with no model run; no class depends on it |
| zones of single claws or of PN boutons | the zone that was read is of a whole KC, by the centroid of its claws, which lie about 10.5 µm from it | a new proposal |
| the hemibrain's density on the right male calyx, followed up: a second draw, added contacts reciprocated at the calyx's own share, and the calyx without its six most uneven KCs | the one draw read is a lead: nearer the flies than the calyx's own matrix at validation2's somata and at the APL16 somata with APL on, at a cost on the APL effect and on response rate ρ ([idea 1](#space-next)) | Tom's word; none is a fit or a dose beyond 5.83 times the family's |
| quadrants by lineage | the hemibrain's lineage table arrived on 2026-12-09. No table gives the male CNS's lineages, and the proxy for them fails its checks | approved on 2026-12-09 and not yet made: a read of the table and of saved runs, with no model run ([below](#open)) |
| a fit of the forms outside the five that are being fitted, a fit with the additive term searched, and a fit with validation2 or the APL16 panel in its loss | the fit that is running frees five gains on megamat's stages alone, with the additive term fixed ([idea 2](#gains-combinations)). Left out, since at fixed scales they moved nothing or raised the megamat stage error: the evenness of APL's weights, the breadth weighting on the KCs' output to APL, a threshold by summed claw weight, a local APL's coupling and the exponent on the glomeruli's ORN peaks | a new proposal: Tom lifted the hold on fits and searches on 2026-12-07, for now |
| the combination at fixed scales | withdrawn by its own rule: no experiment gave a change that is free on the gate | a new proposal |
| a free gain per glomerulus, feedforward or from APL | the limit on searches of many free input factors (Tom, 2026-11-19). Glomerulus-specific terms are open only at the step from the ORNs to the PN dendrites (Tom, 2026-11-24) | Tom's word |
| gains to and from APL by glomerulus under the stage target | read on the earlier target only | a form with no free factor per glomerulus, such as a profile given by position |
| a local APL at the claws alone or the boutons alone, a local field at the boutons with a length scale of its own, and a local APL on the male CNS | the proposal for the local field was withdrawn when nothing followed the calyx's order. The male CNS needs a loader in the model's code | a new proposal on Tom's word, and Yang's word for the code |
| a graded per-claw threshold, and a rule that asks two driven claws for a spike | the first was not in the experiment. The second switches off the inhibition among KCs as the model stands | a planner's call, and Yang's word for a change of the model's code |
| APL's breadth-weighted weights evened among KCs | only the counted synapses were evened. Their spread over KCs is 0.69, as a coefficient of variation, against about 5 for the breadth-weighted weights | a planner's call |
| the co-response as a guard beside the gate, and what two sets of flies differ by as a yardstick | questions of the measure | Tom's and Yang's word; asked, not answered |
| more megamat soma flies | megamat's four cannot say how many would be enough. By the reading of record about {{E169/part_o_flies.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own;flies=megamat four:flies_needed ~ .0f}} would be needed, {{E169/part_o_flies.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own;flies=with the fifth and every older fly:n_flies ~ .0f}} exist and {{E169/part_o_flies.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own;flies=with the fifth and the 4 readable:n_flies ~ w}} can be read now. The older flies were given parts of the panel, and {{E169/part_o_odors.csv:odor=aa:older_flies ~ w}} of them aa | Tom's and Yang's word: how aa enters strength by odor at megamat's somata, and whether the older flies' traces are asked for |
| the flies' response rates by KC type | the lab has no such recordings | driver lines for each type, if they exist |

- **Running: the calyx's gains fitted in combination.** Three fits on megamat's stages alone: one with megamat's co-response held inside the flies' range, its twin under strength alone, and a control on flies with permuted odor labels. Its code and its lock come first, and by Tom's word of 2026-12-07 the fits then start without waiting for Yang's answer on the loss ([idea 2](#gains-combinations)).
- **Running: the oracle co-responder suppression in the best family.** Tom approved it on 2026-12-07, and the arms on the family without the breadth weighting were added at his question. APL's weight onto the model's own broad responders is multiplied by up to a thousand, with the response rates held. It says how far a choice of KCs for APL could lower the co-response, and at what price on strength by odor: a ceiling for the gains of idea 2 that act through APL, and not a mechanism.
- **Approved and not yet made: the hemibrain's KC lineages read in the wiring and among the model's co-responders.** Tom approved it on 2026-12-09. It reads the lineage table and saved runs, and runs no model. It asks whether the four lineages sample the glomeruli differently in the hemibrain's wiring, and whether a KC's lineage says how many odors the KC responds to in the best family, by the rules of the table of classes.
  - If a lineage carries the co-responders, the quadrants are a handle that position was not, and the question of a mechanism goes to Tom.
  - If it shows on the hemibrain's own wiring alone, the PNs' order reaches the KCs through the clones, as a lead on one brain.
  - If it shows nowhere, the first idea has been read in every form that the hemibrain's tables allow: the shell, the core, and the quadrants by position and by lineage.
- **Read by 2026-12-09: the inhibition among KCs by calyx neighbourhood.** Its reads cannot say whether the inhibition among KCs needs place, and permuted within zones its matrix does not stand in for the counted one. One lead is left, the hemibrain's density on the right male calyx, and it needs Tom's word to follow up ([above](#space-next)).
- **Read on 2026-12-07: the co-responders by zone.** No zone carries them on any of three calyces, and a filter by zone moves the co-response away from the flies ([idea 1](#space-zone)).
- **Read on 2026-12-07: how many flies a soma reading needs to order the calyx.** It ran no model. On strength by odor two halves of megamat's four soma flies order the settings that differ only in the calyx at {{E169/part_m_curves.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own;view=strength;half=2:median ~ .2f}} without aa's entry, where {{json:results/E169_flies_per_half/lock.json:thresholds.decided_median ~ .1f}} is asked. Their need is {{E169/part_m_parts.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own:need ~ .1f}} flies to a half, from {{E169/part_m_parts.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own:range_min ~ .1f}} to no number at all as each fly is left out, and the lower bound, {{E169/part_m_parts.csv:reading=megamat/kc_soma/no_aa;set=nine;mode=own:lower_bound ~ .1f}}, is the firm number. No soma reading with more flies gives a number that could stand in for it.
- **A lead from that read, and two questions.** With aa taken out of the mean that each odor's strength is a multiple of, the same four flies order those settings at {{E169/part_m_curves.csv:reading=megamat/kc_soma/part16;set=nine;mode=own;view=strength;half=2:median ~ .2f}}, with a need of about {{E169/part_m_parts.csv:reading=megamat/kc_soma/part16;set=nine;mode=own:need ~ .0f}}. How aa enters strength by odor there is a question of the measure. It and whether the older flies' traces are asked for are Tom's and Yang's. The read says nothing of how many flies the co-response would need, which is what the fit's ceiling rests on.
- **Why little else moved.** After the six experiments, nearly every further step waited on a decision. The one on a fit was given on 2026-12-07. Still waiting: Yang's word on the fit's loss, the co-response as a guard, the two sets of flies as a yardstick, and a dose of the inhibition among KCs beyond 5.83 times the family's. Added on 2026-12-07 by the read of how many flies a soma reading needs: how aa enters strength by odor at megamat's somata, and whether the older megamat soma flies' traces are asked for.
- **Not proposed: the megamat odors' input searched for ρ on odor-odor distances.** It is held, and it is recommended to stay held. It searches many free input factors, which Tom set aside on 2026-11-19. It was written for ρ on odor-odor distances on the APL16 panel, a target that the stage target has replaced. Tom's lift of 2026-12-07 on fits and searches does not reopen it, and it reopens only on his word.
- **Limits that stay in force.** Only the hemibrain and the male CNS as curated by Pratyush are used. No new wet-lab experiment is planned: a result that ends in "a recording would test this" is a prediction to report.
