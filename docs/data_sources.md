# Data sources

Where the data beyond the queue's loaders are, and what Remy and Yang sent. The rules for using them (concentrations,
mixtures, connectomes) are in CLAUDE.md.

Moved word for word from CLAUDE.md on 2026-12-07 (CLAUDE.md at e36e666). In the text, "this file", "above" and
"below" refer to CLAUDE.md as it stood then. The sections it names are now in CLAUDE.md or in the docs/ file that
CLAUDE.md's table under "About this file and docs/" gives. Where CLAUDE.md summarizes a rule that is here in full, this
text holds.

Yang's per-recording APL16 KC data (TNT: olfdb dataset 19, TNT3c: dataset 20; per trial,
per hemisphere) is in the lab's odor response database olfdb (the hong-data repo,
deployed at /opt/olfdb on hal, served at http://hal:8080; HTTP API listed in its
design.md, e.g. `/api/datasets`, `/api/download?ids=<id>&format=long`). It also has
Remy's kiwi/control-mixture KC data and my megamat and validation2 ORN glomerulus data.
Copies of Yang's two datasets, plus per-recording RDMs (Pearson and cosine) and per-odor
response fractions computed from them, are in the shared directory under
data/yang_apl16_kc_olfdb/ (made by data_prep/yang_apl16_kc_data.py in this repository; re-run it to
regenerate).

Yang had her own Claude develop an independent static MB (KC+APL) model. That work (Oct
2026) is on tensor under Tom/claude_APL_modeling_YZ4TC/Claude_APL_analysis/, with APL
synapse tables from four connectomes and a comparison of her model against her
per-recording TNT / TNT3c KC data (8 TNT recordings from 7 flies, 11 TNT3c recordings
from 8 flies). It is separate work and still in progress, and it is unclear how much we
gain from the model itself, but the reports may be worth reading (start with
apl_synapses_markdown_combined_2026-10-23.md). The per-recording data itself is not in
that folder.

Tom's olfactometer configs (the stimulus YAMLs his recordings were made with) are in the public repository
github.com/tom-f-oconnell/tom_olfactometer_configs: glomeruli_diagnostics.yaml, megamat.yaml, validation2.yaml and
others, with the timing in `pre_pulse_s`, `pulse_s` and `post_pulse_s`. In Tom's words (2026-12-22) the diagnostics
"were all presented before the experimental odors (that's always what i'd do)", in three consecutive recordings split
by the file's order (docs/decisions.md, 2026-12-22).

A local copy of my thesis is at ~/src/oconnell_thomas_2026_thesis (clone it from
github.com/tom-f-oconnell/oconnell_thomas_2026_thesis if missing). The .tex source is
easier to search than the PDF.

## Connectome data (Tom, 2026-11-17)

Our own queries of neuPrint and the like are allowed as needed (Tom, 2026-12-31, in hal's terminal); the files that the
rule already excluded stay excluded (docs/decisions.md, 2026-12-31). The first pull is the antennal lobe of the hemibrain
and the male CNS, by data_prep/fetch_al_connectome.py, into the shared directory's data/al_connectome_neuprint/.

Exception (Tom, 2026-11-20 14:36, in hal's terminal): hong-data's model tables (hong-data bdf546c,
reference_data/make_connectome.py, built from Pratyush's male-CNS run 2026-10-25-17-31-06) are outside the hold and
may be read, as a cross-check or as a source. Tom also said, in the same exchange, that olfsysm's `multibouton_claws`
default becomes 'argmax' everywhere ("make it default for everything, and rebuild outputs for hong-data using this. set
explicit flags in old code as needed to reproduce"), and: "also listen to yang for now in general on new defaults or
olfsysm code changes" (until he says he wants to be in full charge again). On 2026-11-23 he kept 'argmax' after the
hemibrain refit under it scored slightly worse than the family's 'first' fit (E130: +0.0025 on the calibrated pattern
part, all in the shape part): "keep argmax. it seems like it would make the most sense in general"; some metrics
getting worse is not reason enough to go back. The queue's existing fits keep 'first', pinned.

MB-C1 (Tom, 2026-11-23 13:37, in hal's terminal: "coordinate with viki and let that agent do what it thinks makes sense
with MB-C1 too, including changes to connectomes table in claude.md"). Pratyush's hemibrain MB-C1 tables are part of his
curated hemibrain and inside the rule: KC claw to and from MB-C1 (the 2025-12-09 export, whose claw IDs are the
wiring's) and PN bouton to and from MB-C1 (2025-12-05), in olfsysm's pyolfsysm/data/from_pratyush/2025-12-05/. pyolfsysm
reads them with `connectome_MBC1_weights` and `connectome_MBC1_KCKC_weights` (olfsysm ce3e20b, at Yang's request). The
hemibrain has two MB-C1_R cells with about half the synapses each; by Yang's defaults (2026-11-23) the KC x KC matrix pools
them as one neuron and counts all of each KC's calyx synapses with MB-C1, whatever their claw (about half are on the
wiring's claws). Pratyush's male-CNS MBC1 tables (data/Male-CNS_Tom/) are inside the rule as his male CNS, but nothing
loads them yet; the MB-C1 to APL tables are not read. Nothing else in the hold changes.

KC lineages (Tom, 2026-12-09, in atlas's terminal: "i added a csv KC_Lineages-VH.csv under data/ in the shared nas
folder. it has some lineage information that pratyush provided for the hemibrain connectome"). The shared directory's
data/KC_Lineages-VH.csv gives each of 1,928 hemibrain KCs (bodyId, Type, Instance) its neuroblast lineage, MBp1 to MBp4
(483, 429, 543 and 473 KCs). It is Pratyush's, of his hemibrain, and so inside the rule. 1,786 of the 1,866 KCs of
E160's hemibrain zone table have a lineage; 142 of the table's KCs are not in that zone table. Each lineage holds every
KC type but the rare gamma subtypes, and each leans to its own sector of the calyx (E160's zone_sector).

## Data from Remy and Yang

If they are useful, there should be copies of Remy's KC data and some of Yang's KC data
(the latter to lower concentrations of odors, expected to produce more distinct spatial
activity patterns in the APL). Remy's megamat KC data is loaded by
`load_remy_megamat_kc_responses` in pyolfsysm.mb_model (olfsysm) and Yang's by
`load_yang_kc_data` in al_analysis's scripts/model_yang_mixtures.py. The data itself is mostly
in the olfsysm checkout, under pyolfsysm/data/from_remy and
pyolfsysm/data/from_yang/20260415_YZtransfer (al_analysis/data/... until 2026-11-12).

I asked Remy for her current analysis (on the same paper, one version of which was
presented in chapter 2 of my thesis), and she sent me all the contents of the shared directory's
from_remy/.
On first run, make a markdown file in the shared NAS folder (as notes/remy-summary.md)
that summarizes what Remy sent me, in particular as relevant to these computational
experiments.

Make a similar notes/yang-summary.md file to describe anything Yang sent me
(also only on first run), or if I add / tell you about new stuff from either of them.
Some of her slides summarizing her data are in from_yang/ (these powerpoints are >100MB
each, so they are gitignored and only in the shared directory's copy of from_yang/).
