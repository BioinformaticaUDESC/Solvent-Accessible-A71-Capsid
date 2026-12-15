# Reproducing the revision's figures

Python 3.10 with `numpy`, `scipy` and `gemmi`. Every script is read-only over
the data in this repository.

The analyses run over the 22 complexes of Table 4, which are selected from the
26 in `data/benchmark/per_residue/` by the `veredito` column of
`data/benchmark/results/V94_inclusao.tsv`. The scripts read that record
themselves; point them at it with `REGISTRO_INCLUSAO=` if it is not at the
default path. The descriptor tables are not duplicated anywhere in this
repository.

The virus annotation is produced first, because every confidence interval in the
revision resamples virus groups rather than complexes:

```bash
python3 code/benchmark/V126_virus_receptor_e_loo.py data/benchmark/per_residue
# writes the editable annotation TSV; check it, then export its path:
export ANOTACAO=<path to the annotation TSV>
```

Then:

```bash
# AUC of the five variable sets, leave-one-complex-out
python3 code/benchmark/V127_combinacao_por_complexo.py data/benchmark/per_residue

# the same, resampled by virus group, plus the influence of each group
python3 code/benchmark/V129_ganho_condicional.py data/benchmark/per_residue

# matched-sensitivity comparison without fitting
LIMIAR_CONE=106 python3 code/benchmark/V131_triagem_corrigida.py data/benchmark/per_residue

# separability versus threshold transferability
python3 code/benchmark/V132_separabilidade_vs_transferencia.py data/benchmark/per_residue

# conjunctive and disjunctive rules, with the mechanism test
python3 code/benchmark/V137_regra_conjuntiva.py data/benchmark/per_residue

# export the tables in data/figures_v32
python3 code/export/V140_exporta_figuras.py data/benchmark/per_residue
CIF=<mmCIF directory> python3 code/export/V147_tabela4_parvo.py data/per_residue
```

The docking run tree is not versioned — 3,432 `gso_*.out` files and 800 poses
across eight runs, several gigabytes. `data/figures_v32/tabela3a_redocking_poses.tsv`
carries the per-pose quantities the analysis uses. To rebuild it from a local run
tree:

```bash
python3 code/redocking/V144_centro_particula.py <assembled patch>.pdb
REFERENCIA=<static receptor>.pdb CENTROIDE=<x,y,z from V144> \
  python3 code/redocking/V145_exporta_redocking.py <runs directory>
```

`V144` prints the centre only if it passes the acceptance criterion written into
the script: shell minimum near 106.8 Å, rank 3, residual below 2 Å.
