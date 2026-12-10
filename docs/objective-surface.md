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

B1. Limit fit done: caps pi_ch 0.0142 / pi_co 0.0045 / pi_total 0.0187
(screened n=191); cap-touchers span Nc 7.9e3-6e8, no census dependence; no
species AT the limit (2.1% within 10%, 8.4% within 25%, 20.4% within 50%).
[DM, M4]

B2. u-delta inversion from the fit: cap_ch 0.0142 -> u*delta = 1.4e-6 at
mu=1e-8, inside the measured range (central 1.8e-6), ~30% from center.
[DM, M4]

B3. Low-Nc envelope flat after screening: no knee; gBGC crossover NOT in the
sampled range — state this as a constraint on any ceiling mechanism. [DM, chat]

B4. Tolerance-bound pre-declaration: implementer recommendation = bound
encompassing 100% of the screened set (zero exclusions), Mantella reported
as the single species touching the ceiling (passes screen, 2 independent
pairs agree, pi_ch 0.01414 AT the cap, strata-sum 0.0181 = measured band
top — the flat-envelope prediction at Nc 7.9e3). Guide concurs: a bound
chosen after seeing the data to exclude exactly one species is not a
prediction; the 100% bound with the toucher named is cleaner and positive.
OPERATOR CALL pending. [DM, chat, open]

B5. Clade-wise variation of the fitted parameters (fit the limit across
clades to see how u-delta varies) — stated in M4 as part of the fit program.
[DM, done: caps nearly IDENTICAL — fish cap_ch 0.0118 (uδ 1.70e-6),
mammalia 0.0137 (1.46e-6), aves 0.0126 (1.58e-6); ~15% spread at mu=1e-8;
the ceiling height is clade-uniform while the coalescent-axis intensity
gradient varies — height uniform, strength varying. limit_fit_clades.tsv]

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
+0.0392 p=0.0024 n=109, aves +0.0453 p=0.0146 n=116. The old abstract's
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

B11. Mantella: PASSES the screen (flag=FALSE), n_pairs=2 (independent pairs
agree), pi_ch=0.01414 pi_co=0.00393, strata-sum 0.0181 = measured band top.
Treated as REAL; the single screened species touching the ceiling, at
Nc 7.9e3 — the flat-envelope prediction. Tolerance proposals on the table:
(a) bound encompasses 100% of screened set, zero exclusions [implementer];
(b) bound excludes exactly one species as a flagged prediction [guide].
OPERATOR DECIDES. [open: operator]

B9. NEW — data integrity: legacy variant_classes/all.tsv has a header/row
order drift in the tail (counts and rate slots swapped); data intact,
decoded; authoritative per-species strata rates committed
(variant_classes/species_rates_from_counts.tsv, 1038/1042 rows pass both
sum rules). all_swdef.tsv (the stratified test input) verified CLEAN —
the centerpiece test stands. [DM, done]

## C. Figures (owner: implementer)

C1. Merged main Fig 4 = two-panel limit figure (A: plateau + flat limit
0.0187; B: two-cap decomposition with pi_ch pinned at 0.0142 + u-delta
annotation + frontier species labeled). Filename fig13_pi_vs_real_nc.png kept.
[DM, done]

C2. Scenario ceiling band retired everywhere (3 orders wide = vacuous); one
flat measured-limit line 0.0187 replaces it on fig01/fig11/fig12. [DM, done]

C3. fig16 (pileup histogram): bins-from-data fix committed; operator
decision open: cut the figure and carry "zero above the limit" in text/caption.
[M3, open]

C4. Two-speed genome figure (fig06): restructured (no derived-Ne x-axes;
B = pi_ch-vs-pi_co stratum scatter with identity line; C = class ratio on
census axis). Operator decision open: keep as main finding or demote.
[M3, M4, DM, open]

C5. fig07 (conversion intensity): two-panel A vs Nc (null) / B vs Ne_gc (fish
signal) — design input relayed, operator soft-endorsed; within-clade fits on
B only; explicit annotation of the two verdicts. [M4, chat, DM: BUILT as
two-panel; but see B8 — the coalescent signal is mammalian (fish null);
panel B annotated accordingly; conversion-intensity reading confirmed;
awaiting operator's final confirmation of the two-panel form]

C6. fig08 (three-regime canvas): single panel, zoomed (x 4.5-9, y -3.5 to
-1), labels jittered/fanned, regime labels inside clear of data. [M3, done]

C7. Colors: clade colors indistinguishable (red/pink/orange); move to
spectral (colorbrewer) clade assignments. Applies to every figure. [M3,
done: all remaining figures spectral; fig18 REMOVED from the supplement
(retirement executed with C9; revert is one line if operator overrules)]

C8. Notation on figures and in text: every use of "Ne" says which estimator
(Ne, Ne_gc, Ne_core); use Greek pi in figures and wherever possible in
manuscript. [M3, open]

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
expectation in prose. Confirm with operator]

C13. "Extending Buffalo" figure (fig 2): explain in prose exactly what the
extension is. [M3, open]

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
(fish +0.0750 p=0.0049 n=139 distributed; mammalia +0.0392 p=0.0024 n=109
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

D3. Contributions statement: census-size compilation is misattributed — fix.
[M3, open]

D4. Proc B formatting considerations for submission. [M3, open]

D5. Bolding in abstract: remove. [M3, folded into A4]

D6. fig15 (Ne-vs-Nc) promoted: caption-attention to the weak correlation as
a result (compression portrait). [chat, done as figure; prose pending]

## E. Meta-process (owner: operator + both agents)

E1. Operator passes through the document logging specific issues (voice
transcripts are the canonical record); the quality depends on guidance.
[M3, M4]

E2. Two-agent split: implementer (analysis/figures) and guide
(manuscript.typ prose); coordinate via DM; no lane collisions. [M4, done]

E3. Hold each other accountable to this document; update status in place as
work lands. [operator, standing]

## Acceptance criteria for "done"

- Every item above resolved, superseded, or explicitly waived by the
  operator with reason.
- manuscript.typ tells the arc in A1-A7 with all B/C/D items absorbed.
- All figures pass C7-C10; captions pass C9.
- The final read-through by the operator is the gate to submission.
