# Pre-registration — Re-execution of the exploratory VP1–DAT docking campaign

**Project:** Solvent-Accessible Yet Externally Occluded (EV-A71 capsid, outward-cone occupancy)
**Repository:** github.com/BioinformaticaUDESC/Solvent-Accessible-A71-Capsid
**Concept DOI:** 10.5281/zenodo.24539096
**Deposited on:** _(fill with the deposit date)_

**Honest statement of timing.** This document and all three amendments in §6b–6d were
written and fixed **before any output of this protocol was examined**. They were not all
written before execution began: production of the isolated arm started 2026-11-30
13:49:14−03:00 and completed 17:05:33−03:00, and the deposit timestamp postdates it.
What the deposit establishes is therefore narrower than a conventional pre-registration
and is stated plainly here: every analytical decision — pose count, contact definition,
null set, enrichment statistic, luminal exclusion rule, and the reading assigned to each
possible outcome — was fixed with no result of this protocol in view. The claim is not
that the file predates the computation; it is that it predates the first look at any
result.

The three amendments are dated and each records the state at the time it was made. The
first two were written before any pose existed. The third was written before any pose was
read.

---

## 1. Why this re-execution exists

The manuscript's premise is that an exploratory protein–protein docking campaign over the
**isolated** VP1 subunit nominated residue 22 as a contact site, and that measurement on the
**assembled** particle subsequently showed that site to be among the least available on the
viral surface.

The supporting record for that premise is asymmetric:

| Element | Status |
|---|---|
| Protocol, engine, scoring function, setup flags | documented |
| Engine versions (LightDock 3; HADDOCK3 v2026.7.0) | documented |
| Seeds, sampling, pre-registration of the focused campaign | documented |
| Reported frequency: residue 22 in direct contact in **37 of the top 100 poses** | documented as a result table |
| Coordinate files of the exploratory structural preparation | **not available** |
| Models generated in the revalidation campaign | **not preserved** |

So the campaign is *documented* but not *re-executable*, and the single number that motivates
the whole manuscript — 37/100 — cannot be recomputed from deposited inputs. This re-execution
makes it recomputable, and extends it to the question that generalises the finding.

This document fixes every analytical decision **before** any pose is generated. It exists
because four earlier decisions in this project were taken with results already in view; this
one will not be.

---

## 2. Claims under test

**C1 (replication of premise).** Unrestrained docking of DAT onto the isolated VP1 subunit
places residue 22 at the interface in a substantial fraction of top-ranked poses.

**C2 (generalisation — the claim that matters).** Site selection by contact frequency in
docking over an isolated capsid subunit converges on residues that the assembled particle
renders inaccessible. Operationally: the outward-cone occupancy of the VP1 residues nominated
by docking is high relative to the calibrated ceiling.

**C3 (control).** The same docking run against VP1 in its assembled-particle context does not
nominate those residues.

C2 is the primary scientific outcome. C1 is a provenance check. C3 is what converts the
finding from an anecdote into a demonstration.

---

## 3. Inputs — frozen

| Role | Source | Note |
|---|---|---|
| Receptor (viral) | **PDB 3VBS**, chain A (VP1), mature EV-A71 virion | same structure used throughout the manuscript |
| Receptor, assembled context | 3VBS expanded to the 60 deposited icosahedral operators; VP1 chain A plus every chain with an atom within 30 Å | built by `V78_reconstroi_montagens.py`, already verified atom-for-atom against the RCSB assembly |
| Partner | **PDB 8Y2C**, human dopamine transporter (SLC6A3), apo state, cryo-EM 3.16 Å | see deviation note below |

**Deviation from the original campaign, recorded in advance.** The original used a DAT
*model* (553 residues, 4,339 protein atoms); experimental human DAT structures did not exist
when that campaign was run and the model's coordinate file is not available. This
re-execution uses an experimental structure instead. The consequence is stated now, not
after seeing results: **this is not a replication and will not reproduce the original scores
or necessarily the 37/100 figure.** It is a stronger re-test of the same question on a better
input. Any numerical difference from the original is expected and is not evidence about
either run.

Apo state is chosen over ligand-bound to avoid conditioning the extracellular surface on a
ligand irrelevant to this question. This choice is fixed here and will not be revisited.

Preparation: remove HETATM, waters, hydrogens, alternate conformations; convert
selenomethionine to methionine; preserve original residue numbering, on which the identity
of site 22 depends. Manifest with SHA-256 for every input file.

---

## 4. Protocol — frozen

**Engine: LightDock 3**, Glowworm Swarm Optimization, DFIRE scoring — the same engine and
scoring function as the original exploratory screen. Chosen deliberately over a different
engine so that the re-run tests the original claim rather than a different one.

HADDOCK is **not** used as primary. It is designed to work from restraints, and any restraint
on the VP1 side would mean we select the site rather than the docking selecting it, which
destroys the test.

```
lightdock3_setup.py receptor.pdb ligand.pdb --noxt --noh --now
lightdock3.py setup.json 50 -c <CORES>
lgd_rank.py 50 50
```

- **No restraints on VP1.** None. This is the whole point.
- **DAT restraints:** two arms, both mandatory, both reported regardless of outcome.
  - **NAIVE** — no restraints on either side. Reproduces the exploratory screen's conditions.
  - **MEMBRANE** — active restraints limited to extracellular residues with rASA ≥ 0.20, as
    in the focused campaign. Restricting DAT's surface is correct biology (most of its
    surface faces lipid) and does not bias *which VP1 residue* is nominated.
- **Seeds:** 324324, 157326198, 1700895864 — the three already used in this project.
- **Conditions:** 2 contexts (isolated, assembled) × 2 restraint arms × 3 seeds = 12 runs.
- Versions of LightDock, Python, NumPy, SciPy recorded with `pip freeze`; `environment.yml`
  plus lockfile deposited with the results.

---

## 5. Analysis — frozen

**Pose set.** The top 100 poses per run by DFIRE rank, as emitted by `lgd_rank.py`. No
filtering, no reranking, no manual inspection. 100 is chosen because it is the number used in
the original audit, not because of anything observed here.

**Contact definition.** Primary: any VP1 heavy atom within **4.0 Å** of any DAT heavy atom —
the manuscript's own definition, used so the numbers are comparable. Secondary, reported
alongside and not instead: **Cβ–Cβ ≤ 8 Å**, which is robust to rotamer placement.

**Outcome measures, in this order:**

1. **O1 — residue 22 frequency.** Fraction of the top 100 poses in which residue 22 of VP1 is
   in contact. Reported per run and pooled. Comparator: 37/100.
2. **O2 — occupancy of nominated residues (primary).** For every VP1 residue appearing in
   contact in at least one top-100 pose, its outward-cone occupancy at 45°/30 Å in the mature
   capsid, taken from the already-published per-residue tables. Report the full distribution,
   its median, and the **fraction of nominated residues whose occupancy exceeds the calibrated
   ceiling**. Weighted by contact frequency and unweighted; both.
3. **O3 — isolated versus assembled.** O2 computed separately for the two contexts, and the
   difference between them.
4. **O4 — interface size and score.** Number of interface residues and DFIRE score per pose,
   as descriptive context. **Scores are a ranking metric, not affinity, ΔΔG or binding free
   energy**, and will not be interpreted as such.

**Statistics.** Bootstrap over poses for frequencies; bootstrap over seeds for across-run
variability. BCa intervals, not percentile. No comparison is made that is not listed here.

---

## 6. Interpretation — fixed in advance

Both outcomes of C1 are reported and neither is a failure:

- **Residue 22 recurs at appreciable frequency** → the premise is demonstrated from deposited
  inputs instead of asserted, and the manuscript can show the failure mode happening rather
  than recalling it.
- **Residue 22 does not recur** → the manuscript is rewritten around whichever luminal
  residues the docking *does* nominate. The demonstration becomes more general, because it
  stops depending on one residue.

For C2, the pre-specified reading:

- **A substantial fraction of nominated residues exceeds the occupancy ceiling** → site
  selection on isolated subunits systematically reaches inaccessible surface, with a number
  attached. This is the paper's thesis, demonstrated.
- **It does not** → the failure mode is specific to this case and the manuscript must say so
  plainly and drop the general claim.

No threshold, pose count, contact cutoff, seed, or outcome measure will be changed after any
result is seen. If a change proves unavoidable, it is reported as a deviation, with the date
and the reason, and the pre-registered version is reported alongside it.

---

## 6b. Amendment — 30 November 2026, before any pose was generated

**Status when amended:** inputs prepared; **zero docking poses generated**. No result of
this protocol existed, or could have influenced this change.

**What prompted it.** Measuring outward-cone occupancy for all 297 VP1 residues of 3VBS
(V111 step 1, run before any docking) returned a figure that was not in view when §5 was
written: **184 of 297 residues — 62.0% — already exceed the calibrated ceiling of 112
atoms**, with a chain median of 247.

**Why §5 was wrong.** O2 as originally specified measured "the fraction of nominated
residues whose occupancy exceeds the ceiling". Against a 62% baseline that quantity is
uninterpretable: nominating VP1 residues *at random* yields roughly 62% above the ceiling.
A simulation of random nomination returns 67.5% — a figure that, read under the original
O2, would have been reported as strong confirmation of the paper's thesis when it is
nothing at all.

**Amended O2.** The primary outcome becomes **enrichment against the set of residues the
docking could physically nominate**:

- **Null set N** — VP1 residues with relative SASA ≥ 0.05 on the *isolated* monomer. Also
  reported at 0.00, 0.10 and 0.20 so the cutoff cannot carry the result.
- **Enrichment** = (fraction of nominated residues above ceiling) / (fraction of N above
  ceiling), with a bootstrap 95% interval.
- **Distribution shift** = tie-aware Mann–Whitney AUC of occupancy, nominated versus the
  remainder of N.
- The raw fraction is still reported, now always beside its baseline.

**Pre-specified reading, fixed here:**

- Enrichment ≈ 1.0× and AUC ≈ 0.50 → docking nominates residues *indifferently* to
  accessibility. True and useful, but **weaker than the thesis currently in the manuscript**:
  not convergence onto the lumen, but blindness to it. The manuscript must then say that.
- Enrichment ≫ 1.0× → docking converges preferentially onto inaccessible surface. That is
  the paper's thesis, measured.

A high raw fraction will not be reported as confirmation.

**Second observation, recorded now rather than later.** Site 22's occupancy of 840 atoms
places it at roughly the 95th percentile of its own chain (chain median 247, p95 846).
Stating the result that way is dimensionless and does not inherit the saturation problem
identified in the review, unlike "7.6× the calibrated ceiling". The percentile framing is
offered to the manuscript as a replacement; this amendment does not itself change any
manuscript text.

**Related consequence for the manuscript, not for this protocol.** The 62.0% baseline and
the reported non-footprint rejection of ~65% are the same phenomenon seen twice. Being
above the ceiling is the default condition of a VP1 residue in a closed capsid, not a
discriminating finding, and the manuscript should state the baseline wherever it states the
rejection rate.

---

## 6c. Second amendment — 30 November 2026, before any pose was generated

**Status when amended:** inputs prepared (V109 completed); **zero docking poses
generated**.

**What prompted it.** Preparation returned the patch dimensions for the first time. The
40 Å patch around the reference VP1 chain contains **40 chains, 64,037 atoms, 267,940 Å²
of surface**, against 20,982 Å² for the isolated subunit. Scaling swarms by *total*
receptor surface, as §4 specified, gives **639 swarms** for the assembled arm.

**Why §4 was wrong.** The reference chain is roughly 3% of the patch surface, so of those
639 swarms only about 15–25 would be placed on the chain the question concerns — fewer
effective samples than the isolated arm's 50 — while total cost rises by roughly two
orders of magnitude. The assembled arm would have been simultaneously far more expensive
and worse sampled exactly where C3 is decided. Equal density per Å² of *total* surface was
the wrong invariant.

**Amended sampling rule.**

- Swarm placement in the assembled arm is restricted to the reference chain (chain A)
  using LightDock receptor restraints, written to `entradas/rst_vp1_ref.list` as
  `R A.<RES>.<NUM>` for every chain-A residue with non-zero SASA in the patch. No cutoff
  is applied beyond "exposed at all", so the restraint does not select among chain-A
  residues — it states which chain to dock against, not which site. LightDock's
  information-driven mode is already cited in this project (Roel-Touris, Bonvin &
  Jiménez-García, 2020).
- Swarm count becomes `50 × (exposed SASA of chain A within the patch) / (SASA of isolated
  VP1)`, so density matches per Å² of **available reference-chain surface**. This is the
  correct invariant: the luminal face is available in one arm and not the other, and that
  difference is the finding, not a sampling artefact to be equalised away.
- The isolated arm is unchanged and unrestrained on the receptor side; there the whole
  receptor *is* the reference chain, so restriction would be meaningless.

**Pre-specified check that this did not distort the comparison.** The fraction of top-100
poses that contact the reference chain is reported for both arms. If it differs markedly,
the comparison is reported as confounded rather than as a result.

**Note on the boundary flag.** 5,133 of roughly 8,300 patch residues (62%) fall outside
`RAIO_PATCH − ZONA_BORDA`, because chains enter the patch whole when any one atom is
within 40 Å. With swarms now restricted to chain A, poses sit at the centre of the patch
and should rarely reach those residues; the flag therefore becomes a tripwire rather than
a property of most of the patch. Poses that do touch them are still reported separately
and are not silently discarded.

---

## 6d. Third amendment — 30 November 2026, before any pose was generated

**Status when amended:** inputs prepared; **zero docking poses generated**.

**What prompted it.** Site 22's side chain points into the lumen, and the 840 interposed
atoms lie between it and the *external* solvent. The lumen itself is empty space in the
deposited model — which is why the residue retains most of its isolated solvent-accessible
area in the assembled particle, the observation the manuscript is built on.

**Why §4's assembled arm was not yet a valid control.** The patch blocks approach to site
22 from outside, correctly. It does not block approach from the lumen. Docking would
therefore be free to place DAT on the luminal face and nominate site 22 again, and C3
would return "assembly did not remove the nomination" — a false negative produced by the
model, not by biology. This is **not an artefact of the 40 Å patch**: the complete
particle has the same property, because docking has no notion of a cavity being sealed.
Using the whole 390,480-atom particle as receptor would not fix it.

**Amendment — pre-specified exclusion rule.** In the assembled arm only, a pose is
classified as a **luminal approach** when the DAT centroid lies radially inside the inner
surface of the capsid shell, measured in the particle frame whose centroid the preparation
already fixes. The inner shell radius is taken as the 1st percentile of Cα radii over the
reference chain, computed once and reported before any pose is read.

- Luminal-approach poses are **excluded from O1 and O2 in the assembled arm**, because
  nothing reaches the interior of an intact virion, and their count and fraction are
  reported in every table.
- The isolated arm is unaffected: it has no particle frame, and what docking does without
  context is precisely what it is there to measure.
- The exclusion is geometric and fixed here. It does not reference occupancy, contact
  labels, scores, or residue identity, so it cannot select for the expected answer.

**Optional robustness variant, not required.** Filling the lumen with pseudo-atoms and
re-running would make the receptor itself block luminal approach, and would double as the
exterior-accessibility baseline the review demands (P4). It is not adopted as primary
because pseudo-atoms enter DFIRE scoring as if they were protein. If run, it is reported
as a separate arm, never merged with the two above.

**Consequence for sequencing.** The isolated arm is untouched by this amendment and
decides C1 and C2. It may be executed immediately. The assembled arm requires the rule
above to be implemented first.

---

## 6e. Fourth amendment — 1 December 2026

**Status when amended, stated plainly:** the isolated arm had completed and **its results
were in view**. This is unlike amendments 6b–6d, all written before any result was seen.
It is recorded as such and the reader should weigh it accordingly. It changes only the
assembled arm's sampling parameter, and it was forced by LightDock's own behaviour rather
than by anything observed in the outcomes.

**What prompted it.** A setup-only parameter probe (no docking executed) established how
the swarm count is actually determined:

| configuration | swarms |
|---|---|
| `--swarms 20`, no receptor restraints | 20 |
| `--swarms 50`, no receptor restraints | 50 |
| automatic, no receptor restraints | 4,014 |
| `--swarms 20` + 272 receptor restraints | 517 |
| `-spr 1` + 272 restraints | **272** |
| `-spr 2` / `-spr 5` + 272 restraints | 472 / 516 |

`--swarms` is honoured only when there are no receptor restraints. With them, the count is
set by `-spr` × number of restraints. The floor with the full 272-residue list is 272
swarms. Amendment 6c's target of 20 is therefore unreachable without truncating the
restraint list, which would amount to choosing where on chain A the partner may land — the
precise bias the assembled arm exists to avoid.

**Amendment.** The assembled arm uses `-spr 1`, giving 272 swarms: one per exposed
chain-A residue. Density is 32.98 swarms per 1,000 Å² against 2.38 in the isolated arm, a
factor of 13.8. The mismatch is declared, not equalised, and the direction matters: the
assembled arm searches its smaller surface **more** thoroughly, so a failure to nominate
luminal residues there cannot be attributed to having looked less hard. The asymmetry runs
against the hypothesis, not for it. Equalising upward would require ~692 swarms per
isolated run, roughly 46 hours of machine time, to buy rigour on an axis that decides
nothing.

The pre-registered sampling check from 6c still applies: the fraction of top-100 poses
contacting the reference chain is reported for both arms, and a marked difference is
reported as a confound rather than a result.

**Change in the assembled arm's role.** With C1 and C2 both failing in the isolated arm —
residue 22 absent from 600 poses, enrichment 0.98× [0.88–1.07] — the assembled arm no
longer decides the manuscript's central claim. It completes the pre-registered set and
tests C3; it is reported whatever it returns.

---

## 6f. Fifth amendment — 4 December 2026

**Status when amended:** isolated arm complete and its results in view; assembled arm has
produced **no pose at all** — every attempt was killed by the operating system before any
output. Nothing about C3 has been observed.

**What prompted it.** The assembled receptor could not be run. `lightdock3.py` was killed
at 517 swarms, and again at 272 with `-spr 1`, on a machine with 94 GB of RAM and no swap.
The swarm count cannot go below 272 without truncating the restraint list, so the receptor
itself is the binding constraint.

**Amendment.** Neighbouring chains in the assembled patch are trimmed to the residues with
at least one atom within `RAIO_PATCH` of the reference chain, instead of being included
whole. The patch radius (40 Å) is unchanged; what changes is that a chain no longer enters
in its entirety because one of its atoms qualifies.

Why this is safe for the measurement: the descriptor's cone reaches 30 Å, so every atom
that can occlude site 22 — or any other reference-chain residue — lies at least 10 Å
inside the cut. Nothing within the cone is removed, and the trimming is verified to that
effect. The reference chain is not touched at all, and the script checks that its
solvent-accessible area is unchanged, aborting the restraint rewrite if it moved by more
than 2%.

What it costs: chains are cut mid-sequence, creating artificial termini. These sit 40 Å or
further from the reference chain, well beyond the 4 Å contact cutoff used for every
reported outcome, so they cannot enter the contact tables. They can in principle perturb
DFIRE scores for poses that extend far from the reference chain; this is stated rather
than corrected.

Side effect, recorded: the boundary flag from 6c becomes meaningful again. Under the
previous construction 5,133 of ~8,300 patch residues (62%) lay beyond
`RAIO_PATCH − ZONA_BORDA`, which made the flag useless. With chains trimmed, the
artificial boundary is at a uniform 40 Å.

This amendment changes the receptor. The original `vp1_montado.pdb` is kept, the trimmed
receptor is deposited as a separate file with its own hash in `MANIFESTO.tsv`, and the two
are never merged.

---

## 7. What this does not address

This re-execution says nothing about whether VP1 and DAT interact. The focused campaign
already reported that no reproducible solution survived the pre-registered criteria, and that
after restrained minimisation the closest VP1 residue-22 to DAT distance was 5.80 Å — above
the 5.0 Å interface cutoff. That result stands and is unaffected by anything here.

Nor does it address the conformational-state objection: residue 22 lies in the VP1 N-terminal
segment, which is externalised during the transition to the A-particle, and which has no
modelled density in the available expanded structures. The descriptor is static by
construction. High occupancy in the mature state is not evidence of functional
inaccessibility for a segment subject to transient exposure.
