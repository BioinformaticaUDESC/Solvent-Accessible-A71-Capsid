# Changelog

## v2.0.0 — 2026-12-15 — revision in response to peer review

Every figure below comes from a script in this repository, over the 22 complexes
of Table 4. Negative results are stated as such.

### Comparison against a fitted combination (review item 2.1)

Logistic models fitted leave-one-complex-out, mean per-complex AUC: accessible
area 0.830, radial percentile 0.808, the two combined 0.863, outward-cone
occupancy 0.882, all three 0.897.

- cone − combination, resampling complexes: **+0.019 (95% CI +0.005 to +0.033)**
- cone − combination, resampling the nine virus groups: **+0.009 (−0.010 to +0.027)**
- all three − combination, by virus group: **+0.011 (−0.031 to +0.056)**
- removing coxsackievirus B3 (7 of 22 structures, 99 of 278 contacts) reduces the
  two differences to **+0.003** and **−0.015**

**The descriptor does not outperform the fitted combination on mean ranking
accuracy.** The per-complex interval was carried by one virus.

### Matched-sensitivity comparison, no fitting (items 2.1, 2.5)

Cone held at the calibrated threshold of 106; each comparator given, leave-one-
complex-out, the threshold reproducing the same aggregate sensitivity.

| descriptor | sensitivity | specificity | NPV | PPV |
|---|---|---|---|---|
| outward cone | 0.9670 | **0.6447** | 0.9970 | 0.1165 |
| radial percentile | 0.9599 | 0.4809 | 0.9949 | 0.0817 |
| accessible area | 0.9709 | 0.4095 | 0.9955 | 0.0761 |

- specificity, cone − radial: **+0.164 (+0.151 to +0.180)**
- specificity, cone − accessible area: **+0.235 (+0.194 to +0.270)**
- reproduced at sensitivity targets 0.80 / 0.90 / 0.95: **+0.138 / +0.130 / +0.156**
  over radial and **+0.100 / +0.174 / +0.232** over accessible area
- **negative predictive value does not separate the three**: at most 0.003 apart,
  every paired interval includes zero. NPV was removed from the summary of the
  criterion's performance.

### Separability versus threshold transferability

With the threshold optimised inside each held-out complex at its realised
sensitivity (a ceiling, not a performance estimate): separability cone − radial
**+0.099 / +0.100 / +0.100**, cone − accessible area **+0.084 / +0.174 / +0.214**.
Transfer loss favours the cone over radial (**+0.039 / +0.031 / +0.056**,
intervals excluding zero) but not over accessible area (intervals including
zero). The two components sum exactly to the advantage measured with the
transferred threshold.

### Conjunctive and disjunctive rules (item 2.4)

The conjunction with the **radial percentile** remains worse than the cone alone,
as previously reported. The conjunction with an **accessible-area floor** is
different and is adopted for the high-sensitivity regime:

| target | cone sens / spec | cone AND area sens / spec |
|---|---|---|
| 0.80 | 0.8512 / 0.7573 | 0.8046 / 0.7850 |
| 0.90 | 0.9158 / 0.6849 | **0.9314 / 0.7299** |
| 0.95 | 0.9546 / 0.6508 | **0.9633 / 0.6948** |

- specificity gain at 0.90 and 0.95: **+0.045 (+0.038 to +0.053)** and
  **+0.044 (+0.037 to +0.056)**
- sensitivity change at those targets: **+0.016 and +0.009, both intervals
  including zero** — sensitivity is not improved, it is unchanged within error
- better on at least one axis and worse on neither in **20 of 22** and
  **21 of 22** complexes
- at target 0.80 it is an exchange, not a gain: sensitivity −0.047 (−0.103 to −0.009)
- the disjunctive form is worse at every target

Mechanism: of the 407 residues the cone admits and the area floor removes, **four
are receptor contacts (0.98% against a prevalence of 4.69%)**, and their
accessible area has a median of 1.56 Å² against 42.42 Å² for those retained.
These are outward-facing cavities within the shell.

### Pre-registered re-execution of the docking campaign

The pre-registration declared 2 contexts × 2 restraint arms × 3 seeds =
**12 runs**. **Seven were executed**: the six of the isolated arm, and one of the
six of the assembled arm.

- isolated arm, 6 runs × 100 poses: residue 22 appears in **0 of 600**;
  enrichment 0.98 (0.88 to 1.07); displacement AUC 0.374
- assembled arm, 1 run, 100 retained poses: **36 of 100 poses contact residue 22**,
  all from inside — partner centroid radius 86.75 to 90.82 Å against an inner
  shell radius of ~106.8 Å, and the 36 contacting poses occupy 90.08 to 90.82 Å,
  the outermost of the distribution. None survives the pre-registered exclusion.

The particle centre used for those radii was recovered as the fixed point of 314
symmetry operators extracted from the patch (`code/redocking/V144_centro_particula.py`),
residual 0.000 Å, rank 3; it agrees with the value obtained by superposition in
December, and the per-pose radii reproduce the previously reported 86.7–90.8 Å.

### Reconstruction audit

- **8B8R**: our expansion of the deposited operators places 78 atoms per operator
  within 0.5 Å of another atom, minimum interatomic distance 0.1103 Å against
  1.2112 Å in the 6I2K control, and returns 41 residues above the 954-atom
  ceiling. Whether this arises from the deposit or from our reading of its
  operator records is not resolved. The 26-complex columns were removed from
  Supplementary Table S2 for this reason.
- The four complexes excluded from the primary comparison — 8B8R, 7C9W, 6EIT,
  6ADR — are exactly those recorded as failing the reconstruction tolerance.

### Parvoviridae reported separately (item 2.10)

Six complexes, all adeno-associated virus: 6IHB, 6JCQ, 6JCS, 6NZ0, 7KPN, 7TI5,
family read from each deposit's own mmCIF records. Reported separately rather
than pooled: an atom count in a fixed-radius cone is not comparable between a
T=1 parvovirus capsid and a picornavirus capsid of different diameter.

These figures use the `blocking` column of the earlier V49 pipeline, not
`cone_45_30`. The two differ for **1 residue in 7,026** on the side of the
threshold 106 (0.014%), measured over the 22 complexes present in both sets.

### Methods corrections

- the accessibility truncation margin is **25.0 Å**, not 15 Å; the exact
  requirement for the largest probe is ri + rj + 2 × 10.0 Å = 23.8 Å, so no
  tabulated value changes — only the Methods sentence was wrong
- the physical ceiling is stated as **954 atoms** (16,563 Å³ × 0.0576)
- the title no longer calls the site docking-selected

### Known limits, unchanged

- **no independent physical measure of accessibility (item 2.2)**: the descriptor
  counts material along a direction and has not been checked against a probe-
  accessibility or channel-detection calculation. Identified as the principal
  outstanding validation.
- descriptor design used structures that also belong to the reference set; the
  two-half split buys independence for the threshold, not for the design
- the reference set is dominated by Picornaviridae sharing a capsid architecture,
  so the effective number of independent observations is below 22

## v1.1.0 — 2026-11-26

Benchmark records, analysis scripts, Figure 5 and the artifact map. Archived at
Zenodo under concept DOI 10.5281/zenodo.24539096.

## v1.0.2 and earlier

See the git history.
