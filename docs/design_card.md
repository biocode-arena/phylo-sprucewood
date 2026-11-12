# Design card: sprucewood (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.465 | 0.643 |
| raxml-ng-fast | 0.478 | 0.500 |
| veryfasttree | 0.465 | 0.643 |
| iqtree-fast | 0.571 | 0.643 |
| veryfasttree-cuda | 0.465 | 0.643 |

fasttree, veryfasttree, iqtree-fast and veryfasttree-cuda explain the largest share of this tool's components alone (0.643).

## Outside the library

RUS is 0.071: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.071; counting them as unexplained gives 0.238.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.071, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| topology_search | `topology_search/stochastic_search/iterated_perturbation_search/random_nni_perturbation` | published_in_field | IQ-TREE perturbs a tree of its candidate set by 0.5(n-3) random NNIs, hill-climbs, and stops after 100 unsuccessful perturbations; its predecessor IQPNNI removed a random fraction of taxa and reinserted them by important quartet puzzling. | src/phylo.cpp:1419-1419; src/phylo.cpp:1424-1424; src/phylo.cpp:1434-1434; src/phylo.cpp:1475-1475; src/phylo.cpp:1479-1479; src/phylo.cpp:1638-1638; src/phylo.cpp:1639-1639 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| parameter_optimisation | Five DNA exchangeabilities are optimized one at a time in log space by side probes and a parabolic or directional proposal, retaining the best candidate or the old value. | No listed method fits this finite-probe coordinate optimizer: it does not implement a bracketing Brent search, derivative-root Newton-Raphson iteration, or joint approximate-Hessian search. The univariate_search family fits, but its available methods do not. |
| parameter_optimisation | A prescribed sequence interleaves branch sweeps, rate reassignment and DNA exchangeability sweeps around topology-search phases, followed by final branch smoothing. | The schedule family fits, but alternating_rounds specifically requires repeated branch/model-parameter rounds until score gain falls below a threshold; the extraction establishes a prescribed phase schedule, not that convergence loop. Several cited line ranges have generic likelihood snippets, so the detailed ordering relies on the CONFIRMED row summary. |
| starting_tree | For fewer than four taxa, the default path returns a star directly and bypasses distance calculation, model fitting and search. | No starting_tree family or method describes direct construction of this degenerate star; it is not random topology sampling or distance, parsimony, likelihood or quartet assembly. The size cutoff and assigned branch-length constant are not separate components. |

Slots in which the mapping found no component: model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 358 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
