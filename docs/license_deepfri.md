# DeepFRI license check (PPD-10)

Checked on 2026-12-13 against the upstream repository
`https://github.com/flatironinstitute/DeepFRI`, commit
`3bd6c7eae67894ccedbe1117e33b3abe544bca71`.

## Code

- License: **BSD 3-Clause**. Copyright (c) 2021, Flatiron Institute.
- The license allows use, change and redistribution, also in commercial
  products, if we keep the copyright notice and the license text and we do not
  use the names of the copyright holder or contributors to promote our product.
- We install the code in the Docker image and do not copy it into this
  repository. The image keeps `/opt/DeepFRI/LICENSE`.

## Pretrained weights

- The weights come from `https://users.flatironinstitute.org/~renfrew/DeepFRI_data/`
  (`newest_trained_models.tar.gz`, 872 MB, sha256
  `5eeb6de4962910b1e25efe963f6ae7fcad898bd5c519e2c387e171fc5993733c`
  — verify again before a release).
- The download page and the README give **no separate license** for the
  weights. Treat them as research data from the DeepFRI paper
  (Gligorijević et al., *Nature Communications* 2021).
- Decision: use the weights for research and MVP work. Before any commercial
  release, ask the Flatiron Institute for written permission or retrain the
  models from the published training data.

## Data used at inference

- Structure files come from RCSB PDB and AlphaFold DB. The PDB data is free to
  use; AlphaFold DB data is under CC BY 4.0 and needs attribution.
- GO annotations come from UniProt-GOA. They are free to use with attribution.
