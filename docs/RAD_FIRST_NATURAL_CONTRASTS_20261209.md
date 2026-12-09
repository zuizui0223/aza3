# RAD-first natural contrasts: from taxonomic puzzle to an ecological test (2026-12-09)

> **2026-12-09 follow-up:** [Existing Japanese MIG-seq evidence and the contact-ancestry identifiability gate](RAD_FIRST_CONTACT_ANCESTRY_IDENTIFIABILITY_20261209.md) is now required before interpreting the contact as a two-parent hybrid zone. JP17K07524 reported geographically structured variation in subsection Reflexae; the parent-reference distinction must be independently tested. The five-pair tree screen below remains descriptive. The idealized marker-information calculation does not provide empirical Cirsium evidence.

## One question, not another catalogue of traits

When genomes mix, which parts of a reproductive phenotype can cross species boundaries independently, and which remain coupled? In Cirsium, a natural contact zone can supply the missing combinations of head orientation and protective envelope, letting us test whether phenotypic coupling is retained despite genomic mixing.

Primary candidate: C. microspicatum × C. yezoense. Both have published 2n=34. The National Museum of Nature and Science describes frequent natural hybrid-like plants at contact, including larger heads in the microspicatum-like plants and spines/glands in yezoense-like plants. This is morphological evidence for a candidate contact system, **not a verified genetic hybrid frequency**. Microspicatum has geographically variable stickiness; do not code all of it as sticky. Yezoense has nodding heads, ascending phyllaries and a nonsticky involucre. Verify local parents, sex, stage, peduncle length, plant/head size and microsite before interpreting differences.

Sources:
- https://www.kahaku.go.jp/research/db/botany/azami/detail.html?no=7
- https://www.kahaku.go.jp/research/db/botany/azami/detail.html?no=60

## Executed public-tree screening

[Five-contrast audit](../data/evidence/radfirst_natural_contrast_public_audit_v1_20261209.json) was computed from the EAzami 40-tip Comp1061-compatible ML reconstruction at pinned commit c9870e91604ed1514344ddc8f765eae5237dbf27. The underlying authority table has 24 scored/partially scored concepts and the frozen cytotype table has 9 concepts. This is not the Moreyra final 350-locus tree, a dated tree, or newly generated RAD data. Distances are sums of branch lengths in substitutions/site; support labels are SH-aLRT/UFBoot.

| Contrast | Patristic distance | Support of MRCA | Purpose |
|---|---:|---|---|
| microspicatum / yezoense | 0.0092236382 | 76.9/32 | Candidate same-ploidy contact system |
| yezoense / sieboldii | 0.0123177231 | 53.6/39 | Downward and nonsticky, different typical phyllary posture; not sister species |
| alpicola / aomorense | 0.0084266734 | 100/100 | 6x / 2x sister tips, both upward |
| dipsacolepis / lineare | 0.0137472578 | 100/100 | Both upward, differing stickiness; lineare cytotype unverified here |
| kiotoense / microspicatum | 0.0392494077 | 100/100 | Former variety relationship does not imply sister status |

These are selected descriptive contrasts, not independent replicated evolutionary events. Unknown states are not filled from relatives. The contact contrast is a natural-history priority, not the closest or highest-support pair by definition.

## Minimal prospective study

1. Verify currently occupied contact populations and permissions, plus two or more parental-reference populations per taxon where feasible. Establish actual cytotypes; avoid using head morphology to define genomic admixture. Plan the first 24–48 specimens for technical RAD QC, not a powered full hybrid-zone study. If a genuine admixed population is unavailable, keep the study question and screen another independently documented contact system before choosing outcomes.
2. In each plant measure head gravity angle, peduncle length, head diameter, phyllary posture/gap, true spine and gland/stickiness, sex (including gynodioecy), and developmental stage. Link vouchers, leaf DNA, cytotype and environmental data. Include plants of different morphologies without selecting only obvious intermediates.
3. Estimate genome-wide ancestry with shared homologous RAD loci, stringent locus-dropout sensitivity and independent parental references. Test whether traits co-vary along the ancestry gradient or whether specific combinations persist that cannot be explained by the shared ancestry gradient, parental phenotypic covariance, size, sex, developmental stage and local environment. Predefine continuous traits, missingness, uncertainty in ancestry estimates and the comparison model. A novel parental-trait combination is distinct from a transgressive trait outside both parental ranges. Do not infer adaptive introgression, the origin of causal alleles, or genetic modularity from residual phenotypic covariance alone. Replicate contact sites and use common-garden material if feasible to separate plasticity and inheritance.
4. Test an informative morphology contrast for actual pollen deposition, enemy oviposition/damage, and mature filled achenes. In a common environment or matched ecological context, compare the new combination against both parental configurations. Measure each outcome separately; final seed performance may not increase. Only feasible, authorized manipulations identify causal morphological effects.

## Predictions with interpretability

- Traits track shared ancestry: parental configurations remain coupled, or at least the null model explains the observations.
- Traits follow distinct ancestry/phenotypic patterns, and repeatable recombinant-like configurations appear: evidence consistent with partial phenotypic reassembly in contact, requiring further genetic validation.
- A reassembled configuration preserves effective pollination while reducing enemy damage compared with appropriate parental controls: functional trade-off relief is supported in that context if uncertainty and replication are adequate; infer selection only with relevant fitness and inheritance evidence.

The 2x/6x contrast is a **separate** follow-up, not proof that doubling created diversity. Estimate repeated cytotype transitions and obtain independent contrasts before estimating a ploidy effect. Allopolyploid ancestry and gene-dose issues remain subject to the RAD-first QC.

## Decision

Start from the natural 2x contact system rather than a nationwide catalogue of candidate causal loci. Nationwide RAD phylogeny still supplies evolutionary context. Retain the GROW focused O/B experiment as the bounded dissertation core. Expanded hybrid work is contingent on field evidence, actual sample access, ethical/conservation permissions, a RAD technical pilot and sufficient replication. No wet-lab data, sample acquisition, collection permission or causal ecological results were generated in this audit.
