# Review items mapped to the scripts that answer them

Every number is from a run recorded in `CHANGELOG.md`. The analysis scripts are
read-only over the data and print what they computed.

| item | question | script | result |
|---|---|---|---|
| 2.1 | does the descriptor beat a simple combination? | `code/benchmark/V127_combinacao_por_complexo.py`, `V129_ganho_condicional.py`, `V131_triagem_corrigida.py`, `V132_separabilidade_vs_transferencia.py` | **No** on mean AUC (+0.009, CI −0.010 to +0.027 by virus group). **Yes** at a fixed threshold without fitting (+0.164 and +0.235 of specificity at matched sensitivity) |
| 2.2 | independent physical accessibility reference | — | **Not done.** Conceded as the principal outstanding validation |
| 2.3 | non-independence of the reference set | `code/benchmark/V126_virus_receptor_e_loo.py` | Nine virus groups; leave-one-virus / receptor / study-out reported. Resampling by group is used for every interval |
| 2.4 | conjunctive versus disjunctive rules | `code/benchmark/V136_inventario_e_regras.py`, `V137_regra_conjuntiva.py` | Conjunction with accessible area adopted for the high-sensitivity regime; disjunction worse at every target; conjunction with radial percentile remains worse |
| 2.5 | full performance matrix | `code/benchmark/V123_diagnostico_22.py`, `V131_triagem_corrigida.py` | Sensitivity, specificity, PPV, NPV at four operating points with intervals resampled by virus group; PR-AUC 0.179 against a baseline of 0.047 |
| 2.6 | parental geometry of 23BG and 23PS | — | **Open.** The manuscript reports that no complete-particle coordinates are present in those deposits and also quotes a cone occupancy of 525 for them. Those two statements need reconciling before the paragraph can stand |
| 2.10 | Parvoviridae reported separately | `code/export/V147_tabela4_parvo.py` | Six AAV complexes reported separately; see `data/figures_v32/tabela4_parvoviridae.tsv` |
| 2.11 | neurological framing | — | Editorial. The text already limits the reading to one site on one capsid protein |

## Audits run during the revision

| what | script | finding |
|---|---|---|
| saturation against the physical ceiling | `V118`, `V119`, `V123` | Nmax p99.5 fell to 874, below the 954 ceiling; maximum 991 (7XXA, 1.04×) |
| residues above the ceiling | `V120_anomalia_contagem.py` | located; all traced to 8B8R |
| coincident atoms in 8B8R | `V121_8b8r_sobreposicao.py` | 78 per operator within 0.5 Å; minimum 0.1103 Å against 1.2112 Å in 6I2K |
| all 26 assemblies | `V122_auditoria_montagens.py` | only 8B8R anomalous; elsewhere ~2 atoms per operator, normal near icosahedral axes |
| dispersion between complexes | `V130_robustez_e_triagem.py` | cone sd 0.067 against 0.084 for the combination; resampled by virus group **not** distinguishable from zero |
| particle centre for the docking radii | `V144_centro_particula.py` | fixed point of 314 operators, residual 0.000 Å, rank 3 |

## Errors found in this repository's own code, and corrected

Recorded because they changed reported numbers.

- **Biased tie-breaking.** An earlier version of the matched-sensitivity
  comparison broke ties between equally sensitive thresholds by taking the
  smallest, which forces the comparator to the trivial all-positive rule and
  inflated the cone's apparent advantage. `V131` takes the largest, which is the
  threshold of highest specificity among those reaching the target.
- **Predictive values returned as zero where undefined**, producing means over
  empty cells. They are now returned as missing and the complex is dropped from
  that mean, declared in the output.
- **Pose coordinates compared across frames** before superposition, giving
  distances of ~313 Å. `V117_corrige_referencial.py` applies Kabsch
  superposition first and aborts above 0.5 Å RMSD.
- **Static chain matched by atom count** between pose and reference, which fails
  when the docking engine drops a single atom. `V145_exporta_redocking.py`
  matches by (residue number, atom name) and uses the intersection.
- **A sphere fit to the shell patch** placed the particle centre 40 Å off, with
  the shell minimum at 66.8 Å instead of ~106.8 Å. Replaced by the symmetry
  fixed-point method in `V144_centro_particula.py`, which carries its acceptance
  criterion in the script and refuses to emit a centre that fails it.
