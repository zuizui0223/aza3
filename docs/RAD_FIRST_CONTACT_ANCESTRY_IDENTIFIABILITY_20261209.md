# RAD-first contact study: distinguish gene flow from geographic continuity before explaining head reassembly

Date: 2026-12-09. Prospective design plus an executed idealized analytical calculation. No new Cirsium tissue, genotypes, permits, field observations or causal ecological results.

## A consequential Japanese precedent

The completed KAKEN project JP17K07524 (Uehara, Ito and Watanabe, FY2017–2020) explicitly compared Japanese Cirsium morphology and reduced-representation genotypes. Its final report says that for seven diploid taxa in subsection Reflexae, MIG-seq revealed geographically structured variation, substantial within-population variation and no significant among-species variation in the reported analysis. It also describes C. microspicatum within the C. kiotoense group and overlapping morphological variation in microspicatum versus the named Kazusa form/species. These statements neither prove synonymy nor quantify gene flow. The report uses RAD-seq in its overview and MIG-seq in the detailed methods/results; obtain original protocols and individual matrices before attempting a reanalysis. Its figures could not be inspected via the PDF image retrieval; the evidence here is restricted to the accessible report text.

Sources: https://kaken.nii.ac.jp/ja/file/KAKENHI-PROJECT-17K07524/17K07524seika.pdf ; https://cir.nii.ac.jp/crid/1040000781967042816

This is in tension with the reconstructed public Comp1061 tree in our five-contrast audit: its sampled kiotoense and microspicatum tips are not immediate sisters and have patristic distance 0.0392494077 substitutions/site. A sample-level marker/tree discrepancy is not evidence of introgression by itself. Taxon concepts, population coverage, voucher identity, orthology and geography need checking in both data sets. Do not give either study automatic priority.

The natural microspicatum–yezoense contact system remains the first candidate, not a confirmed hybrid system: https://www.kahaku.go.jp/research/db/botany/azami/detail.html?no=7 and https://www.kahaku.go.jp/research/db/botany/azami/detail.html?no=60. Both species have published 2n=34. Morphological contact records cannot identify genomic hybrid ancestry. The published broad phenology overlaps in September–October; current sympatry, flowering, reference differentiation and authorized access are unverified.

## Revised biological question

When head traits differentiate faster or differently than genome-wide ancestry, is this because geographically continuous populations vary, genetically distinct lineages exchange trait components, or selection retains certain reproductive configurations despite mixing? First test which history is supported. Then ask whether morphological combinations maintain effective pollination, enemy exclusion and realized seed production in a shared environment. Trait differences alone are not evidence of reproductive isolation.

Relevant precedents:
- Wiens & Colella (2025), Molecular Ecology Resources, https://doi.org/10.1111/1755-0998.14039: spatial isolation-by-distance can mimic admixture in PCA and STRUCTURE; ancestry–interspecific heterozygosity triangle plots improve recent-hybrid discrimination.
- Bradburd, Coop & Ralph (2018), Genetics, https://doi.org/10.1534/genetics.118.301333: spatial versus discrete genetic structure and cross-validation.
- Stone et al. (published 2026-11-05), Evolution, https://doi.org/10.1093/evolut/qpag199: conspicuous floral divergence and genomic barriers need not coincide. This directly limits novelty claims for the generic idea of decoupling flower traits and reproductive isolation.
- Bureš et al. (2024), Plant Biology, https://doi.org/10.1111/plb.13653: intergeneric allotetraploid origin of C. vulgare investigated with RAD-seq. RAD-based hybrid-origin detection in thistles is not itself novel.

## Executed marker-information diagnostic

Code: ../analysis/audit_idealized_hybrid_identifiability_v1.mjs
Receipt: ../data/evidence/idealized_hybrid_identifiability_exact_binomial_v1_20261209.json

At independent biallelic markers with parental allele frequencies 0.5-d/2 and 0.5+d/2, the expected heterozygosity of an F1 is 0.5+d^2/2. A random-mating population at the geographic midpoint has H=0.5. Under the assumed independent unlinked loci, F2 offspring of random F1 gametes also have the same marginal genotype distribution as that midpoint population. This is a deliberately simplified counterexample, not a demographic inference about thistles.

The exact AUC from the two binomial heterozygote counts uses the probability of correct ordering plus half the probability of a tie.

| Parental frequency difference d | 100 markers | 500 markers | 1,000 markers | 5,000 markers |
|---|---:|---:|---:|---:|
| 0.1 | 0.528 | 0.563 | 0.588 | 0.691 |
| 0.2 | 0.611 | 0.736 | 0.814 | 0.977 |
| 0.4 | 0.872 | 0.994 | 0.999838 | >0.999999 |
| 0.6 | 0.995 | >0.999999 | >0.999999 | >0.999999 |

All 16 values were recalculated using a second implementation with log-factorials and normalized log-PMFs. Maximum absolute disagreement 1.52e-13. The Python runtime was unavailable (session-capacity limit), so the independent numerical check used JavaScript. F2-versus-midpoint AUC is 0.5 in the specified model, irrespective of marker number. Real allele-frequency estimation uncertainty, linked markers, missingness, read-depth error and locus ascertainment are omitted. These values are not empirical AUC estimates or validated sample-size calculations for Cirsium.

## A concrete prospective pilot (not a field collection order)

Proposed slots, contingent on permissions, site census and viable tissue:
- Two putative noncontact reference populations per named form/species, six plants each: 24 individuals. Seek spatial replication and environmental comparability; labels remain provisional.
- Two independent verified contact populations, eight plants each: 16 individuals. Sample spatially and independently of conspicuous morphology; do not select only suspected hybrids.
- Four technical replicate libraries spanning references/contact and DNA quality: four additional libraries.
- Total: 40 biological individuals, 44 libraries. This is a technical and model-identifiability pilot within the existing 24–48 library/individual scale, not a powered ecological experiment. If sites or access do not exist, do not fill slots from convenience populations.

Same-individual data: plant/voucher ID, locality key (private coordinates), actual cytotype, continuous gravity-referenced head angle, true head and involucre dimensions, peduncle, phyllary opening and spine geometry, glands/adhesiveness, sex, bud/flowering stage, plant display, light/moisture and flowering context. The parent names must not be assigned solely from the target traits. In particular, microspicatum stickiness varies geographically and yezoense is gynodioecious.

### Decision gates

1. Shared-locus, ploidy, replicate, locus-dropout and DNA quality gates already in RAD-first. Estimate empirical reference allele-frequency contrast with uncertainty; do not substitute assumed d values. Use LD-pruned or block-aware marker information.
2. Compare a spatial-continuity model (IBD/geographic covariates) to a model allowing lineage differentiation using held-out geographic blocks or independent contact sites. Test predictions with actual sampling geometry. PCA/ADMIXTURE are descriptive, not proof of admixture. If references are not distinguishable, do not estimate a literal two-parent hybrid index or label F1/F2/backcross.
3. If references are distinguishable, estimate ancestry and interclass heterozygosity jointly; compare contact populations with noncontact controls. Use genotype uncertainty and realistic simulated null/alternative distributions parameterized by pilot frequencies; assess effects of LD, reference selection, dropout and geography. Do not infer an exact generation solely from a mean ancestry proportion. A continuous model and historical introgression can coexist; classify unresolved cases accordingly.
4. Compare a common ancestry–morphology trend with trait-specific deviations and environmental/developmental covariates. Ask whether specific trait combinations occur beyond observed reference distributions, controlling for sex and size. Separate new combinations of parental states from transgressive values. Residual trait associations alone do not establish genetically independent modules.
5. Only if contrasting configurations actually occur in viable replicated populations, compare effective pollen deposition, confirmed egg-laying/seed damage and mature filled achenes on linked heads. A same-context control and authorized manipulation are needed for a causal morphology claim; inheritance, selection and adaptive introgression have additional requirements.

If spatial continuity is sufficient, the contact research remains informative as trait differentiation within a geographic genetic continuum. If admixture is supported, test component exchange and its ecological consequences. If ancestry is not identifiable, report it; do not force a hybrid narrative.

## Immediate practical consequence

Request the existing project-level sample/voucher crosswalk, preservation type, chromosome-count/cytotype provenance, locality coverage, marker/library protocol, raw reads/VCF and reuse conditions through the planned collaborator handoff. Ito was a co-investigator in JP17K07524; whether its original data, target taxa or retained tissue are included in the proposed handoff is unknown. The public intake still contains zero received-sample rows. No access, contact site or sample supply is assumed. Prioritize checking those materials and the distinction between geographic continuity and discrete lineage ancestry before any new order. Keep the polyploid comparisons and nationwide RAD tree as separate follow-up layers rather than confounding them with this first diploid contrast.
