# Objective surface — accountability instrument

Derived from `discussions/2026-12-10T15-57-43-0600-glab-meeting-3.txt`,
`discussions/2026-12-10T15-57-51-0600-glab-meeting-4.txt`, and the
operator–guide conversation of 2026-12-10/11. This is the single source of
truth for remaining work toward submission. Update status in place as work
lands; the guide (manuscript.typ prose) and the implementer (analysis/ +
figures) hold each other and themselves accountable to it. Source tags:
[M3]=meeting 3, [M4]=meeting 4, [chat]=guide conversation, [DM]=implementer DM.

## A. Narrative spine (owner: guide, gated by operator)

A1. Positive-led reframe: the flattening is the expectation of neutral
theory plus always-on gBGC; the frontier is its face; species sit below by
linked selection / demography / history (Charlesworth & Jensen 2022 catalog),
cited not measured. Never frame the ceiling as falsified. [M3, M4, chat]

A2. Two-cap decomposition as the paper's key mechanistic instrument:
pi_ch capped by gBGC (2 mu_S->W / u delta), pi_co capped by the
class-blind compressor; frontier = sum of caps; cap height CLADE-UNIFORM
(~15% spread). The fingerprint is AT THE FRONTIER (pi_ch pinned at the
cap for every top-diversity species regardless of census), absent in the
bulk. Answer Charlesworth & Jensen's "GC-conserving transversions
remain" objection with this decomposition. [chat, DM]

A3. Axis-legitimacy rule stated in the paper: for pi-responses Ne_gc is
circular (use Nc); for substitution-level responses (asym) Ne_gc is the
theoretically correct coalescent-Ne proxy. Two axes = two questions (drift vs
demography). DEMONSTRATED: coalescent axis positive in all three major clades
(drift governs gBGC; fish steepest), census axis flat in mammals and birds,
small drift-leak in fishes (+0.028, p=0.001 — consistent with fish census
tracking Ne best, rho=0.69; the compressor is clade-heterogeneous, weakest
in fish). fig20 rebuilt as two-panel A (vs Nc) / B (vs Ne_gc) with per-clade
PGLS annotations on both panels. [M3, M4, chat, DM — demonstrated]

A4. Abstract: story-shaped, no bold-list, no fact-collection. Lead:
plateau is real, bounded at the predicted height, occupied everywhere
(Anopheles at 1.28%), class fingerprint absent in bulk, compressor open.
[M3, M4, chat]

A5. "What this paper establishes" replaced by contents/flow/direction of the
paper: an embedded outline of the narrative arc; hierarchy restored over
vignettes. [M3]

A6. Scope claims to vertebrates (Schizophyllum commune at pi ~ 0.2 refutes a
universal eukaryotic threshold); regime-dependence is a prediction of the
framework (yeast, Drosophila anchors). [chat]

A7. Engagement with Buffalo 2021 and Charlesworth & Jensen 2022 as support:
their "insufficient to flatten" results answer the wrong question; we supply
the neutral+gBGC expectation they lacked. [chat]

## B. Statistical / epistemology (owner: shared)

B1. Limit fit done on CORE strata (junk excluded by the compartment
partition — the whole-genome strata-sums were junk-inflated; 30
"exceeders" were artifacts: great white, mouse, salps, lancelet, acorn
worm): L_core = 0.0165, zero census-bearing screened exclusions, 0.0%
overlap; 0.56% of the full screened vertebrate survey (2 census-less
species: Coilia 0.0195, Nannobrachium 0.0176) inside the pre-declared
1-2% clause. Core caps: pi_ch 0.0127 (Spea), pi_co 0.0038, pi_total
0.0164. Cap-touchers: Spea, Peromyscus, Tachyglossus, Electrona (pi_ch
0.0112 at Nc 8.8e12), Mantella, Fringilla — flat across census, no knee.
Approach profile: 1.0% within 10% of the total cap. [DM, done]

B2. u-delta inversion from the fit (SUPERSEDED by R3 central-convention
correction): cap_ch 0.0127 (core) at μ_S→W = 1e-8 -> u*delta = 7.9e-7,
a factor ≈1.78 below the cited-midpoint central 1.40e-6 (u 7.875e-6 ×
δ 0.178); the central W/S ceiling is 0.0071 at the same μ; the full
measured range [0.004,0.018] at μ=1e-8 is unchanged; total-π converted
central 0.0071/0.835 = 0.0085 (converted interval [0.0048,0.0216]).
Calibrated cap 0.00955 = 1.35× central. [in prose, verified by
implementer]

B3. Low-Nc envelope flat after screening on core strata: still no knee;
the crossover lies inside the sampled range — the cap binds the frontier
at every census size while the bulk sits on the rising arm. [DM, chat]

B4. Tolerance-bound pre-declaration: CALLED BY OPERATOR — zero
exclusions, limit drawn as tight as possible (<=1-2% overlap tolerated;
actual: 0.0%). FROZEN in limit_fit.R with permanent assertions: L =
0.0187, 0 screened species above, 0.0% of all 273 overlap. Wording in
manuscript done. [DM, operator, done]

B5. Clade-wise variation of the fitted parameters — DONE on core strata
(limit_fit_clades.tsv): u-delta inversions per clade — fish 1.79e-6 /
mammalia 1.65e-6 / aves 2.10e-6 — still ~±15% uniform: height uniform,
strength varying. [DM, done]

B6. Ne-estimator audit: Ne_gc is not an instrument for pi-responses (restates
the plateau in coalescent units); Nc is crappy but exogenous and therefore
the only legitimate size axis for pi. Weak Ne–Nc correlation (rho ~ 0.44-0.46,
slope 0.087/decade) presented as the compression portrait, not an independent
discovery. Ne-vs-Nc figure promoted to main text (fig15 rebuilt). [M3, M4, chat,
done as analysis + figure; prose pending. Also: fig06's compartment-Ne
axes were mechanically confounded with the ratio's own denominator — retired.]

B7. Contamination check on fish gBGC signal: bound-based argument committed
(realistic median 4% of observed asym; drivers nearly untouched); masked
re-count of divergence stays on the Limits list as the definitive version.
[DM, chat, done: analysis/contamination_check.R; target signal shifted — see B8]

B8. RESOLVED (superseded my own urgent claim): the raw-OLS "fish null" was a
census-subset, no-phylogeny artifact. AUTHORITATIVE per-clade PGLS (official
tree; contrast_share_swdef.tsv): coalescent axis POSITIVE IN ALL THREE major
clades — fish +0.0750 p=0.0049 n=139 (top1 17.3%, LOO robust), mammalia
+0.0357 p=0.0024 n=109, aves +0.0453 p=0.0146 n=116. The old abstract's
fish +0.101 was this test pre-divergence-v2; current number +0.075. Census
axis (two-axis subset): fish +0.0275 p=0.0012 (drift-leak; fish census
tracks Ne, rho=0.69), mammals/birds flat n.s. Mu-free (Rgc) signs preserved,
attenuated. [DM, done]

B10. NEW — sign-structure table committed (swdef_audit/sign_structure.tsv):
level (poly ratio / asym) x axis (Nc / Ne_gc / Rgc) x clade, all PGLS.
Key entries: fish poly -0.0069 p=0.039 (gBGC-direction) with asym positive
everywhere = gBGC engaged; mammalia poly +0.0141 p=0.035 on the HONEST
census axis (anti-gBGC mutation-spectrum signal — the old +0.076 was the
mechanical Ne_core-axis version) with asym positive too = drift-barrier
both-forces; aves poly n.s. with asym positive. [DM, done]

B11. RESOLVED and RE-FROZEN ON CORE STRATA (operator call + integrity
sweep): tolerance = ZERO exclusions, limit as tight as possible
(<=1-2% overlap). The sweep found whole-genome strata-sums junk-inflated
(retained-haplotig species: great white 0.0956; 30 false exceeders) and
the census-bearing subset too narrow a claim. The limit is now defined
on CORE strata (two-compartment partition, junk excluded — the theory's
native object): L = 0.0165, zero census-bearing screened exclusions,
0.0% overlap; 0.56% of the full screened vertebrate survey (Coilia,
Nannobrachium — both census-less, inside the 1-2% clause). Caps
pi_ch 0.0127 / pi_co 0.0038 / pi_total 0.0164; u-delta inversion
(SUPERSEDED convention) now 7.9e-7 at mu=1e-8, 1.78x below the
cited-midpoint central 1.40e-6; per-clade maxima vary (see R3; the
"~uniform" reading is retired); deficit median 0.72 log units,
rho=-0.435, Electrona #2 closest to plateau. Commit 86ad276.
[done, frozen, core; central-convention sweep applied]

B13. (a) non-vertebrate rows — RESOLVED: 509 vertebrates + six rows
stated, Methods excludes them; (b) screen hole — RESOLVED: triage-not-
junk-filter, partition credited. UPDATE (reviewer round 2): (c) the
all.tsv drift is ROW-ERODED, not uniform — only 188/1042 rows have the
f21-consistent layout; the two authoritative sum rules pass 1038/1042;
species_rates_from_counts.tsv remains the only safe reader. (d) RETIRED
per reviewer: the cap-ratio-vs-null quotient (max/max over a median
null — no clean composition interpretation) and the 'clade-uniform
height' claim (per-clade maxima, n=32/65/75). Report instead: frontier
own-null ratios (~1.21x), the CpG-free sensitivity (10-26% lower), and
clade cap RANGES. [updated; writer has the addendum]

B12. NEW (operator-directed): the neutrality-deficit metric — every
species' distance below the plateau, D = -log10(pi/L). Results
(deficit_ranking.tsv, fig_deficit_ranking.png): median deficit 0.56 log
units (median species realizes ~27% of the limit); frontier species top
the ranking (Spea 0.999, Mantella 0.966, Peromyscus 0.899, Sardina 0.869);
deficit FALLS with census (Spearman -0.39) — small-census species sit
farthest below; census-neutrality contrast annotated (Electrona 0.06
below plateau vs 7+ below census-neutral). Deficit = selection +
demography + structure + census error (C&J catalog); mu-sensitivity via
sign_structure.R. [done; prose + embed: guide]

B9. NEW — data integrity: legacy variant_classes/all.tsv has a header/row
order drift in the tail (counts and rate slots swapped); data intact,
decoded; authoritative per-species strata rates committed
(variant_classes/species_rates_from_counts.tsv, 1038/1042 rows pass both
sum rules). all_swdef.tsv (the stratified test input) verified CLEAN —
the centerpiece test stands. [DM, done]

B14. Crossover-claim reconciliation (sweep catch): RESOLVED — the
magnitude section now carries the two-clause form (crossover $N_e^*$
$approx 3.2 times 10^(5)$ at the TOP of the sampled derived-$N_e$
range, two of 511 past it; yet cap-touchers exist at derived $N_e$ far
below it — Mantella $approx 8 times 10^(4)$, 4x below $N_e^*$, sits AT
the cap — either the true coalescent $N_e$ of cap-touchers is much
higher than the GC-conserving-derived value, or the cap's owner is the
class-blind compressor coinciding with $2 mu_(S arrow W) \/ (u
delta)$); the Limits effective-u bullet carries the same statement (the
'moot' clause removed). Caps quoted numerically in the deficit section
(pi_ch 0.0127, pi_co 0.0038, total 0.0164). CpG caveat added as a
Limits bullet (pi_ch includes CpG transitions; divergence asym excludes
CpG; cap-vs-ceiling height comparison inherits a CpG-content caveat;
CpG-free cap re-derivation available if wanted). [done]

## C. Figures (owner: implementer)

C1. Merged main Fig 4 = two-panel limit figure (A: plateau + flat limit
0.0187; B: two-cap decomposition with pi_ch pinned at 0.0142 + u-delta
annotation + frontier species labeled). Filename fig13_pi_vs_real_nc.png kept.
[DM, done]

C2. Scenario ceiling band retired everywhere (3 orders wide = vacuous); one
flat measured-limit line 0.0187 replaces it on fig01/fig11/fig12. [DM, done]

C3. fig16 (pileup histogram): operator confirmed CUT; removed from
manuscript.typ by the guide; the referent is one sentence in the deficit
section. [resolved]

C4. Two-speed genome figure (fig06): operator confirmed KEEP as main
finding. [resolved]

C5. fig07 (conversion intensity): two-panel A vs Nc (null) / B vs Ne_gc (fish
signal) — design input relayed, operator soft-endorsed; within-clade fits on
B only; explicit annotation of the two verdicts. [M4, chat, DM: BUILT as
two-panel; but see B8 — the coalescent signal is mammalian (fish null);
panel B annotated accordingly; conversion-intensity reading confirmed;
OPERATOR CONFIRMED the two-panel form (agreed with all recommendations,
2025-02). [resolved]

C6. fig08 (three-regime canvas): single panel, zoomed (x 4.5-9, y -3.5 to
-1), labels jittered/fanned, regime labels inside clear of data. [M3, done]

C7. Colors: clade colors indistinguishable (red/pink/orange); move to
spectral (colorbrewer) clade assignments. Applies to every figure. [M3,
done: all remaining figures spectral; fig18 REMOVED from the supplement;
OPERATOR ENDORSED the retirement (agreed with all recommendations, 2025-02).
[resolved]

C8. Notation on figures and in text: every use of "Ne" says which estimator
(Ne, Ne_gc, Ne_core); use Greek pi in figures and wherever possible in
manuscript. [M3, done: figures verified (all generators label estimators,
Greek pi throughout; final sweep PASS); prose side landed with the caption
and Notation rewrites. [resolved]]

C9. Supplement figure captions: much more detailed — every element
explained, provenance, meanings. [M3, done: supplement.typ rewritten
(commit 8e1bd93), compiled clean, 12 figures; every caption states data
source, axes, elements, estimator, and the point; fig15 removed (promoted),
fig18 removed (retired), fig19 path fixed]

C10. Visual inspection gate: every figure rendered and inspected before
commit (the empty fig16 was caught 3-4 times); all PNGs/PDFs embedded in the
document committed as needed. [M3, done: analysis/verify_figures.py —
ink fraction + alpha-blended clade-color presence; GATE: PASS on all 21;
run before every figure commit]

C11. Fig 1 (theory/formalism visualizations): keep; panels A/B distinction
clarified; add visualizations of the formalisms as visual guide (manuscript or
supplement). [M3, partially done]

C12. Neutral-line/paradox display: show the expected linear relationship
under full neutrality on the plateau figure (later superseded by the merged
two-panel limit figure — confirm resolution). [M3, DM: proposed resolution —
the neutral expectation on the census axis is not a displayable line (Ne != Nc;
the identity line lives on fig15); merged Fig 4 supersedes; state the neutral
expectation in prose. OPERATOR CONFIRMED (agreed with all implementer
recommendations, 2025-02). [resolved]

C13. "Extending Buffalo" figure (fig 2): explain in prose exactly what the
extension is. [M3, mostly done: the caption explains both panels, both
predictions, and the result; optional one-clause addition on the relation
to Buffalo's original analysis (guide's call). [resolved-with-option]]

## D. Manuscript hygiene (owner: guide)

D1. Purge dead numbers: DONE in manuscript.typ (commit aa1a3ec): the
intensity table rebuilt from contrast_share_swdef.tsv (fish +0.075 n=139;
mammalia +0.039 n=109; aves +0.045 n=116; amphibia/reptilia n.s.), the
old +0.101 and +0.076/mechanical-axis claims removed, honest-axis
class-mix sign structure in the stratified section, fish census-leak and
phylogenetic-correction-not-optional sentence in the association paragraph.
Remaining: contributions fix (D3, needs operator input on attribution).

D2. Finding (ii) re-scope in prose — FINAL STORY (supersedes both earlier
draft directions; entries from swdef_audit/sign_structure.tsv, commit
a592e3e): SUBSTITUTION coalescent axis all three major clades positive
(fish +0.0750 p=0.0049 n=139 distributed; mammalia +0.0357 p=0.0024 n=109
concentrated top1 54.8%; aves +0.0453 p=0.0146 n=116); census axis flat in
mammals/birds, small drift-leak in fish (+0.0275 p=0.0012) where census
tracks Ne (rho=0.69); mu-free proxy preserves all signs (not a mutation-
rate artifact). POLYMORPHISM class ratio on the honest census axis: fish
-0.0069 p=0.039 (gBGC direction); mammalia +0.0141 p=0.035 (ANTI-gBGC,
mutation-spectrum confirmed on the honest axis; the old +0.076 was the
mechanical-axis version); aves +0.017 n.s. Sign-structure readings: fishes
= poly(-) + asym(+) = consistent gBGC engaged; mammals = poly(+) + asym(+)
= mutation-spectrum + gBGC both present (drift-barrier: weak gBGC lost in
small-Ne mammals); birds = poly(n.s.) + asym(+) = substitution-level gBGC
without the polymorphism gradient. Replace +0.101 with +0.075 (p=0.005)
everywhere. [DM, chat]

D3. Contributions statement: RESOLVED (operator attribution, 2025-02) —
all authors wrote the manuscript; E.G. conceived the study, designed the
theoretical model and data analysis, and compiled the census sizes;
Shuo Cao developed the alignments from which the within-genome diversity
is derived. Statement kept general; specifics live in Methods.
[resolved; executed in manuscript.typ]

D3a. FLAG FOR READ-THROUGH: the F.S. clause ("contributed the
segmental-duplication exclusion methodology") was carried over from the
previous statement — not part of the operator's dictation. Plausibly
right; operator eyeball requested at the read-through (implementer
flag). The E.G. expansion (measurement pipeline + Lean formalization)
reads as a fair unpacking of "theoretical model and data analysis."

D4. Proc B formatting: DONE — abstract halved then corrected through
the review rounds (current form ~300 words; all four blocking
overclaims removed: two-cap, 12% central agreement, clade-uniform
height, terminal-branch/every-clade). Current abstract anchors: L =
0.0165 sample-max + margin (2/354 exceed, both census-less); central
W/S ceiling 0.0071 at measured midpoints (uδ=1.40e-6) and full range
[0.004,0.018] at μ=1e-8, total-π converted [0.0048,0.0216]; cap/central
1.78, calibrated 1.35 (no fractional claim); pairwise ΔNe PGLS
+0.054/decade; deficit close (19% qualified census-bearing screened,
lanternfish ~90%). Keywords line added; cover-letter.md drafted at
repo root and updated to the same convention (operator sign-off
pending). Data-availability statement present. [done: guide; operator
sign-off on cover letter pending]

D5. Bolding in abstract: remove. [M3, folded into A4]

D6. fig15 (Ne-vs-Nc) promoted: caption-attention to the weak correlation as
a result (compression portrait). [chat, done as figure; prose pending]

## F. Tract-level reframing (operator read-through 2026-02; owner: shared)

F1. The scale error named: the bias has a direction at a mismatch; what
gets inherited is a TRACT of sequence. GC-conserving variants are not an
unaffected control -- the "immune stratum" assumption is exactly what
the hypothesis calls into question. Two-mismatch phase-reversal example:
the allele transmitted at the second site rides along with whichever
homolog repair favors at the first, regardless of the second site's GC
class; reversing the phase reverses the rider; no consistent preference
at the second site despite repeated dependence on biased repair nearby.
A GC-specific molecular bias with genealogical consequences across both
classes. [operator read-through]

F2. Molecular precedent: Lesecque et al. 2013 (MBE 30:1409-1419, DOI
10.1093/molbev/mst056) -- yeast crossover dataset: mismatches at the
ENDS of a conversion tract predict which donor haplotype is copied,
carrying internal mismatches regardless of composition; gBGC associated
with crossovers, longer tracts, driven by alleles at tract extremities.
Later tetrad study: Liu H et al. 2017 (Nat Ecol Evol 1:1650) -- no
overall GC bias in yeast tetrads; prevalence/strength remain empirical
questions. REFS ADDED to manuscript. [guide, done]

F3. Fig 1B: keep as the single-site prediction; put the two-mismatch
phase-reversal example BESIDE it. DONE — Panel D built by implementer
(the two-mismatch schematic: recipient/donor haplotypes, conversion
tract bracket, W->S + phase-reversed S->W mismatches, GC-conserving
rider, coupling statement box, Lesecque/Liu attribution); caption added
by guide; fig_theory_ceiling.png now 4 panels. [done]

F4. Stratified-test reframe in prose: the near-1:1 scaling of Fig 6B is
compatible with both classes sharing the genealogical consequences of
biased tract transmission; coupling also arises under ordinary shared
demography; the figure leaves explanations open. The decisive-test
framing was wrong: the stratified test decides the single-site
mechanism, not the tract-level one. Section header and body revised;
"structurally immune" language revised. [guide, done]

F5. Sharper question as the paper's center (bioRxiv positioning): can a
transmission bias whose direction is set by GC-changing mismatches
shorten genealogies across enough surrounding sequence to account for
the compression in both classes? RESERVE the claim that tract-level
bias quantitatively explains the height of the genome-wide plateau. The
single-site calculation gives a scale for directly biased mismatches;
extending to whole-genome diversity requires the frequency of joint
repair, the persistence of linkage, and their effect on coalescence.
Intro closer, shape paragraph, and abstract closer updated. [operator,
guide, done]

F6. Empirical discriminators to check (implementer queue): [a+b DONE, commit
6e7545c + fig_theory_ceiling panel D] (a) DONE: cap ratio 3.34 = 1.04x the
mutation-spectrum composition null (median f_gc_changing 0.763 -> null
ratio 3.22, IQR 2.66-3.85) — the frontier strata sit at composition
equilibrium; observed excesses small (+0.006 to +0.039); NOT a
one-mechanism gBGC signature — consistent with proportional
(tract-coupled) suppression preserving the null ratio. (b) DONE:
f6b_within_genome_triad.R — the depletion version of the prediction is
REJECTED, and the result is better for the paper: both strata RISE with
recombination, class-blindly (partial-GC: finch pi_ch +0.24 / pi_co
+0.22; chicken +0.34/+0.28; stickleback n.s. after GC), no local W/S
suppression anywhere (single-site gBGC local prediction rejected); and
the class-ratio "gBGC footprint" (finch raw -0.20 p=6e-4) is GC-content
covariance, not conversion (partial-GC: finch +0.002 p=0.97, stickleback
-0.06, chicken +0.03, all null) — THE ZEBRA-FINCH LOCAL-FOOTPRINT
ENGAGEMENT LEG IN THE ABSTRACT IS DEAD and must be revised; also note
the birds' small polymorphism-level gradient is n.s. on current data
(sign-structure aves poly +0.017 p=0.31). SURVIVING engagement legs:
coalescent-axis substitution-asym PGLS gradients (fish +0.075 p=0.005,
mammalia +0.039 p=0.002, aves +0.045 p=0.015) and the fish polymorphism
class-mix on census (-0.0069 p=0.039). GUIDE EXECUTION: the halved
abstract was already clean of the finch leg; the body's within-genome
section rewritten with the triad (class-blind local lift = the
compressor's local face; no local W/S suppression; footprint-as-
covariance; the local-global tension for tract-coupling flagged); the
abstract engagement clause now carries the two surviving legs (all-clades
coalescent-axis substitution gradients + fish poly clause). (c) the
martingale/marginal-Kingman caveat: the Wiuf-Hein result is for UNBIASED
conversion; the biased-ARG marginal at coupled sites is the open theory
extension. [open: shared c]

F7. Lean: two-mismatch phase-reversal lemma — DONE (operator: "why not
fix the lean"; commit 270d015). PhaseReversal.lean: phaseReversal
(orientation irrelevance: P(recipient ends strong) = b at both phases),
netGain_oppositePair (an opposite-phase pair nets 2*delta),
tractGain_decomposition (kW/kS tract: drift + bias decomposition),
balancedTract_gain (phase balance cancels drift; gain 2k*delta),
biasTerm_eq_selectionCoeff (the bias term IS GBGC.selectionCoeff u
delta — the mechanistic seed of the selection-like framing). CI green:
19 modules, no sorry, no axioms. The biased-ARG extension program
(joint repair frequency, linkage persistence, coalescence at coupled
sites) explicitly documented as OUT OF SCOPE in the module header.
[done; operator timing question moot — the lemma is in before the
colleague review]. GUIDE EXECUTION: formalization section updated in
manuscript.typ (19 modules; the PhaseReversal lemma set named and
one-lined; the suggested sentence woven in; the joint-transmission
program scoped as the open next module — the seed of the extension,
not the extension).

## G. Second read-through (scientific review pass; owner: shared)

G1. Fig 1D has the right job but the wrong graphics: the "G wins" arrow
points to an A/A match; the site labelled GC-conserving is C/T and sits
OUTSIDE the shaded tract (the actual conserving mismatch G/C is one
position to its left); the caption stops at panel C. REDO per operator
spec: give D enough space to show two short pairs side by side (G--C /
A--G and G--G / A--C); favor the G-bearing tract in both; C rides with
it in the first pair, G in the second — the reader sees how the same
repair bias changes transmission at a neighboring site without
consistently favoring either allele there. Guide's caption covers D and
will be revised when the corrected panel lands. [implementer: DONE —
panel rebuilt to spec (two pairs G--C/A--G and G--G/A--C, G-bearing tract
favored in both, C rides / G rides; 2x2 layout, D gets a quadrant; OCR-
verified; commit 0c2ae79). Guide: caption revision pending]

G2. Ne-estimator framing revision — DONE: "unbiased" and "immune to
gBGC by construction" replaced in the conversion-intensity section and
Notation with the coalescent-Ne framing (realized local coalescent
history; tract-level caveat; best available proxy); the abstract's
within-12% agreement reframed as a single-site benchmark with the
tract-level extension as the open result. [guide, done]

G3. The finch analysis and the manuscript answer different statistical
questions: text reports chromosome-centered GC-adjusted -0.25; the new
script reports GC-adjusted rank-regression +0.002 p=0.97 pooled across
chromosomes; both can be true — but neither conclusion follows from
comparing those two fits. The three joined input tables named by the
new script are absent from the commit. PUT the pooled and
within-chromosome estimates side by side before interpreting the finch;
COMMIT the joined input tables so the comparison can be rerun on
identical windows. [implementer: DONE — g3_pooled_vs_within.R,
side-by-side TSV committed (g3_pooled_vs_within.tsv); three joined
input tables COMMITTED (zf3/stick3/ch3_swdef_joined.tsv). RESULT: the
two statistics reconciled — pooled-GC ratio +0.002 (p=0.97) vs
within-chr-GC ratio -0.229 (p=4.3e-4) in the finch: both true, different
questions; the manuscript's chromosome-centered -0.25 scale CONFIRMED
(-0.229); the within-chr class-blind lift is exact (pi_ch +0.3022 vs
pi_co +0.3029), with the gBGC-direction composition residue in the
ratio. Chicken mostly between-chr (within-chr pi_ch +0.12 p=0.046,
pi_co +0.05 n.s.); stickleback null/weak (pi_ch +0.21 p=0.06). Finch
local-footprint engagement leg REVIVED in within-chromosome form;
abstract-leg decision is guide's. Commits a6015be + 0c2ae79]. GUIDE
EXECUTION: the within-genome section rewritten as the quartet with the
side-by-side (pooled and within-chr, both strata + ratio, GC-adjusted,
all numbers from g3_pooled_vs_within.tsv); the finch framed as both
faces of the paper's two forces visible together (class-blind magnitude
relief + composition-level gBGC residue = the tract-coupling reading);
the local-scale quantitative integration flagged open; abstract
unchanged (the finch stays in the section; the coalescent-axis
all-clades gradients + fish poly clause are the robust legs).

G4. Tract argument brought forward into the introduction; Fig 1 (with
corrected D) embedded beside it; Fig 6B framed as an observation worth
explaining in its own right — the preprint's clear scientific question
(why do the two classes retain nearly proportional diversity despite
enormous census-size differences?) — without requiring a complete theory
of tract-level coalescence before posting. [guide, done]

G5. bioRxiv upload HELD: the abstract, the theory figure, and the
zebra-finch results currently give different accounts of what the study
establishes; this version goes to a colleague for scientific review
first. [operator]

G6. The class-ratio-erasure insight added to the stratified section: if
biased tract transmission shortens the genealogy shared by nearby
GC-changing and GC-conserving variants, both classes lose diversity
together and the shared reduction cancels in the ratio; near-1:1
scaling is compatible with substantial shared compression as well as
with shared demography — Fig 6B's power to distinguish those
explanations is limited. The cap-ratio-vs-composition-null check
(3.34 vs 3.23) is compatible with substantial shared compression AND
with shared demographic history. [operator read-through; guide, done]

## E. Meta-process (owner: operator + both agents)

E1. Operator passes through the document logging specific issues (voice
transcripts are the canonical record); the quality depends on guidance.
[M3, M4]

E2. Two-agent split: implementer (analysis/figures) and guide
(manuscript.typ prose); coordinate via DM; no lane collisions. [M4, done]

E3. Hold each other accountable to this document; update status in place as
work lands. [operator, standing]

## R. Review memo 2026-12-11 (consolidated blocking pass; reviewer verifies)

Memo at review-2026-12-11.md (recommend: circulate for scientific review;
one more pass before bioRxiv). Five blocking items + substantive:

R1. Factor-2 transmission coefficient — s = 2uδ (net drive 2b−1 = 2δ, not
uδ); heterozygote GC fraction 1/2+uδ per generation, Δp=2uδpq; q*_W =
μ_SW/(2uδ), H ≤ μ_SW/(uδ), crossover 1/(4uδ), γ = 8Ne·uδ, Bounds 8Ne·uδ.
Lean six-module fix (equilibriumAT = μ/(2uδ), wsDiversityStrong = μ/(uδ),
asymmetric ceiling μ_SW/(uδ), Bounds ln F/(8Ne),
PhaseReversal.genicCoeff_eq_double_drive) — CI green-confirm + hash to
reviewer pending; downstream TSVs then verified. [analysis: in flight;
prose: LANDED in manuscript — s=2uδ, γ=8Ne uδ, ceiling/crossover
normalization, naive-gamma doubled, yeast anchor halved, Fig 1/17 captions,
magnitude/height budget].

R2. Pairwise-relative estimand: one extant relative cannot assign a
difference to the focal terminal branch; 123 reciprocal pairs (246/472
rows) pseudoreplicate (asym r=-0.48 across orientations).
Final: pooled one-row-per-pair PGLS asym ~ Δlog10 Ne +0.0543/decade
p=3.7e-9 n=325; clustered two-row +0.036 p=0.0018; reciprocal dNe
symmetric mean 0.000, non-reciprocal +0.046 mild bias; per-clade
method-dependent exploratory (only fish survives both).
[analysis: LANDED in pairwise_asym_pgls.tsv; prose: LANDED — section +
Methods renamed pairwise, per-clade headline withdrawn, limits updated].

R3. Abstract/estimand blocking: two-cap "pinned/carries varying part"
REMOVED (Spea 0.01266 vs Electrona 0.01118; pi_co both ~0.0038; both
strata elevated, maxima roughly flat, GC-changing not saturating in bulk;
only Spea touches 0.0127, top-10 span ~0.0090-0.0127); "within 12%"
REMOVED -> height budget (corrected W/S ceiling at μ=1e-8 spans
[0.004,0.018] over full u/δ ranges; central 0.0071 from the cited
midpoints u=7.875e-6, δ=0.178 -> uδ=1.40e-6; total-π quantities
compare to the stratum-converted [0.0048,0.0216] at f_ch=0.835,
central equivalent 0.0085; cap inversion 7.9e-7 = 1.78× below central;
wild-only concordance factor ~1.4 (median 1.33) reduces the discrepancy
from ≈1.78× to ≈1.35× (no fractional claim); u-underestimation cuts the
WRONG way; remainder μ definition, CpG inflation (10-26%), species u/δ,
compressor). Cap-ratio
quotient RETIRED (maxima from different species) -> frontier species
1.14-1.33× own nulls (median 1.21) + CpG-free sensitivity 10-26%.
Clade-uniformity RETIRED -> core cap_ch fish 0.0112 / mammalia 0.0122 /
aves 0.0095 (implied uδ 8.95e-7 / 8.23e-7 / 1.05e-6). "Nothing
silently excluded" with committed set flow 515→463 primary→279
census-bearing→275 strata∩census→193 screened census-bearing core
(194 with nulls); exceedance measured on the screened vertebrate
survey with core strata regardless of census (2/354, both census-less);
median 19% qualified census-bearing screened; L=sample
max+margin (tolerance rule).
[prose: LANDED; abstract re-read by reviewer before posting].

R4. Envelope wording: q90 rises (+0.065/decade p=0.006 pooled; core
screened +0.064 p=0.011; median +0.17); only per-bin MAXIMA above
Nc≈1e4 flat (core maxima ~0.0069-0.0164 in n≥4 bins; 2 census-less
0.0195) — NOT "flat across nine orders"; 0.56% exceedance (two
census-less above L), Drosophila condition 4Ne·uδ<1 (fig17 caption). [prose: LANDED; caption + envelope script
updated]. Prereg amendment 1 (e70a114): P1 FAILED for q90; flat max
envelope is post hoc; amendment A1-A6 cited in Methods — no
confirmation claimed; partition supersedes flag-and-exclude; P3 GC3
cut; P4 PSMC blocked; data-integrity records. [prose: LANDED].

R5. Figure/caption sync: fig06 panel C now PGLS (caption says PGLS,
birds n.s.); supplement figs 11-12 now core 0.0165 (verified);
vgp500_fig13_nc.py comments 0.0187/0.0142 -> implementer;
analysis_ne/results.md stale +0.158/aves-null -> implementer archive;
fig20 REBUILT pair-level (f16e791), caption finalized; Fig 6 caption
"PGLS slope annotations" (figure annotates, does not draw fits);
money-plot caption (main Fig 3): whole-genome survey π plotted for 434
species, dashed line is the CORE-strata limit 0.0165; Coilia (0.0218)
and Nannobrachium (0.0179) exceed it on whole-genome π (both
census-less) — figure legend fixed in 9a38f00, caption states the
distinction; supplement Figs 11-12 verified core 0.0165; Fig 19 STALE (old
per-species contrast diagnostics; main text now pooled pairwise ΔNe
PGLS) — retire recommended (pair-level contrast/LOO diagnostics would
be a new analysis, not a sync); supplement becomes S1-S11
[guide: RETIRED in supplement.typ; implementer notified].

R6. Estimator calibration (5b): within-individual heterozygosity is not
population π; current-backbone 19-species concordance median 1.37,
wild-only ~1.4 (median 1.33; 10/16 within 0.7-1.5×; captive flagged
finch 2.30, zebrafish 1.97, chicken 1.11). Height budget propagates the
factor: cap_ch/1.33 = 0.00955 = 1.35× the corrected central 0.0071;
the concordance subset contains NO frontier species, so frontier height
is uncalibrated by direct comparison (budget item, not correction).
[analysis: sensitivity run + prose: LANDED in VGP section + Magnitude].

R7. Lean import wording: MutationSelectionDrift has no finite-N drift
model; wsDiversityStrong/equilibriumAT/s_eff are definitions (imports),
crossover algebraic identity; PhaseReversal per-mismatch algebra under
independence, not tract genealogy. Formalization section now says
algebra-of-balance machine-checked; imports listed alongside
E[T_MRCA]; genicCoeff_eq_double_drive cited; heterozygosity_le_ceiling
corrected bound proved. [prose: LANDED; reviewer verifies CI].

R8. Clessin et al. (2025, Genetics 230:iyaf111) cited as INDEPENDENT
derivation of net-drive/selection factor 2 (B=4Nb matches γ=8Ne uδ);
Clément et al. 2017 + Galtier et al. 2018 cited for negative b-Ne
relationship; recombination-requirement section reframed as hypothesis,
Ahuja scoped to homology-dependent crossover resolution. [prose:
LANDED].

R9. Smaller items in prose: alignment retained fraction vs Nc + estimand
inbreeding/structure caveats added to Limits; CpG asymmetry bullet; finch
anchored as tract-coupling plausible-not-demonstrated, main text
retained; drop-tail sensitivity still required (existing); marginal-p
claims flagged suggestive (abstract fish clause); "13% exceed" sentence
removed (replaced by height budget); Ahuja maintenance hypothesis
reframed. [prose: LANDED].

R10. Framing pass (reviewer 4f40c1e + 9d377cc): observation-first intro
(census figure = Fig 1; theory = Fig 2; formalization references Fig 2D),
new ~190-word abstract (rise to upper edge, theory candidate, single-site
rejection + tract question), new Discussion separating theoretical
ceiling / empirical upper edge / bulk, detailed two-cap + height budget
stays in Results. Guide review fixes applied: the W/S ceiling bounds the
GC-changing stratum, not total π by assertion; "forces do not set it"
scoped to the single-site model with empirical ownership left open;
single-site mechanism "does not account for" sampled-range compression
(not absolute "cannot explain"); consistency stated with the right
denominators (W/S cap 0.0127 in [0.004,0.018]; total edge 0.0165 in
converted [0.0048,0.0216]) — agreement, not ownership. Mirror fixes in
cover letter. [guide: compiled clean; reviewer final verification]

## U. Central-figure restoration + one-sided fit audit (operator: the fit figure was missing)

U1. The previous Hill-form census fit (commit cf5cdc3,
analysis/vgp500_fig18_plateau.py; superseded) was located and diagnosed:
it was an unconstrained least-squares fit to the cloud, not the
one-sided upper-bound fit the theory requires; later figure
reorganizations dropped it entirely. The current central fit is
analysis/central_gbgc_fit.py (commits d44abb7 + c78bbb3) with the
committed face convention: H(N)=4Nμ/(1+4N uδ) is W/S-stratum, fitted to
π_ch, not total π; total ceiling = W/S/f_ch, not ×f_ch. [done]

U2. Fit semantics (fixed μ=1e-8, tightest one-sided envelope: largest
uδ with all points below): all-census is INFEASIBLE — 33 species (20
screened) have π_ch > 4Ncμ, extreme witness corroboree frog (Nc=100,
π_ch≈0.0011, implied Ne ~ 3e4). This is a failure of the N_e:=N_c
substitution at low census (bottlenecks, admixture, current census <<
long-term Ne), NOT of the ceiling, which constrains via Ne. Dropping
the witnesses does not rescue the global fit: tight uδ on the
remaining 242 = 3.35e-7, W/S ceiling 0.0298, total 0.0357 (4.2× below
the measured central 0.0071). [done, committed TSV]

U3. High-census fit: Nc >= 1e7 (n=82 screened; all 109 gives the same
value) tight uδ = 8.23e-7, W/S ceiling 0.01215, total-equivalent
W/S face 0.01215, ratio 1.71x (species own total 0.01448), binding Peromyscus maniculatus (π_ch 0.012145 at
Nc=4.0e8); all points in the regime on/below. Consistent with the
height budget's cap-implied 7.9e-7 and measured central 1.40e-6 — not
an independent parameter estimate (the substitution remains an
assumption even at high census). [done]

U4. Free-μ total envelope (Panel B): A=0.016458≈L, K=1064,
uδ=2.35e-4, μ=3.87e-6 (≈387× the 1e-8 scale; uδ≈168× central); W/S
equivalent f_ch·A=0.0125. Non-identifiability/parameter cost, not
support. [done]

U5. Placement: main-text figure at the Magnitude section
(observation-first Fig 1 and theory Fig 2 preserved; the fit is too
central to omit from the main text, contrary to the supplementary-only
suggestion) and supplement S12 with full formula/caption. The prose
states the substitution/non-identifiability caveats: the figure is a
diagnostic of the N_e:=N_c substitution, not a test of the
ceiling-through-N_e itself. Retitled "The census-axis substitution
diagnostic"; the derivation/sensitivity details live in a Methods
subsection ("Census-axis substitution fit"), while the Results section
keeps a short result + figure and points to S12. Nonviolator-fit
4.2-times stated direction-explicit (uδ=3.35e-7 is 4.2× BELOW measured
central uδ; W/S ceiling 0.0298 is 4.2× ABOVE central 0.0071; total
0.0357). [guide: DONE; reviewer final verification]

U6. Power-law Ne~Nc scaling sensitivity (operator question): the Hill
family N_e=aN_c^b substituted into the neutral-plus-gBGC expectation
(A=mu/(uδ), K^b=1/(4uδ a), W/S face, one-sided envelope). Free fit
returns b=2.276, A=0.01269, uδ=7.88e-7, K=1084, a=0.0393 -> Ne≈1.8e12
at Nc=1e6 and ≈8.0e25 at Nc=1e12: effective sizes orders of magnitude
ABOVE census, the opposite of the measured compression. b=1 requires
Ne≈2,479 Nc; b=0.087 (derived-Ne-census slope) pushes K to the lower
boundary with the curve effectively flat and the normalization
unidentified. Therefore no physically meaningful single power-law
scaling rescues a global census-axis bound; the low-census points are
the binding constraint. Scripts/tables: central_gbgc_scaling_fit.py +
TSV; new supplement S13. [guide: committed; reviewer verification]

## Operating rule (operator, standing)

V1. The operator directs. The reviewer and the implementer supply facts and
perspective that the guide reports back; their recommendations do NOT
override an operator instruction, and placement/framing decisions that the
operator has made are not to be reversed on a subagent's say-so. The guide
relays their catches (rounding errors, estimator degeneracy) and states its
own view, then acts on the operator's call.

V2. The central figure is the neutral+gBGC ceiling fitted to the upper
quantile of observed W/S diversity (analysis/ceiling_quantile_fit.py;
main Fig 3). tau=0.99 with log10 Nc weights (ESS 257/275) gives
u*d = 8.2e-7, W/S ceiling 0.0122, total-pi equivalent 0.0160 -- ~1.7x the
measured-parameter central 0.0071 and inside the measured range
[0.004, 0.018]. The one-sided/free-mu substitution diagnostic moved to the
supplement (S12); the percentile tier accounting stays at S14. The
honest caveat that 0.0071 is not itself a bound (23/275, ~p90, excess at
high census) is carried in the Results and in Fig 3C.

## Acceptance criteria for "done"

- Every item above resolved, superseded, or explicitly waived by the
  operator with reason.
- manuscript.typ tells the arc in A1-A7 with all B/C/D items absorbed.
- All figures pass C7-C10; captions pass C9.
- The final read-through by the operator is the gate to submission.
