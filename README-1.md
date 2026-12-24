## Hi, I'm Laide Rasaki 👋

PhD candidate in **Crop Science** **(Plant Breeding and Genomics)** at North Carolina State University.
I connect long-read genomics and epigenomics with applied crop improvement: PacBio HiFi methylation,
T2T genome assembly and annotation, GWAS, genomic prediction, and breeding data systems.

- 🔬 Current research: comparative DNA methylome of Upland and Pima cotton (PacBio HiFi)
- 📄 Recent: [Genome and methylome of the root crop table beet](https://doi.org/10.1038/s41598-026-77397-6), *Scientific Reports* (2026)
- 🧬 ORCID: [0000-0002-5594-6827](https://orcid.org/0000-0002-5594-6827)
- 💼 LinkedIn: https://www.linkedin.com/in/laide-abbas-rasaki

### Latest result

**Does analysing four wheat environments jointly beat analysing them one at a time?** Only for lines that have already
been grown somewhere. After reproducing the Crossa et al. (2010) benchmark within ±0.05 as a validation gate,
multi-environment models added ~0.10 predictive ability for partly tested lines and essentially nothing for untested
ones. One of the four environments proved genetically *negatively* correlated with the other three — and the model
that pools environments ranked lines there slightly worse than chance (r = −0.02).
→ [wheat-genomic-prediction](https://github.com/Olaraym/wheat-genomic-prediction) ·
[full report](https://github.com/Olaraym/wheat-genomic-prediction/blob/main/docs/REPORT.md)

### Portfolio projects (public data, fully reproducible)

| Project | What it shows | Status | Headline result |
| --- | --- | --- | --- |
| [wheat-genomic-prediction](https://github.com/Olaraym/wheat-genomic-prediction) | Mixed models, GBLUP/Bayesian genomic prediction, G×E | 🟢 Complete (Dec 2026) | 11 models benchmarked; multi-environment models gain **+0.10 for partly tested lines, ~0 for untested**; rank-reversing environment breaks pooled analysis |
| [plant-dnalm-expression](https://github.com/Olaraym/plant-dnalm-expression) | Deep learning, plant DNA language models, gene expression prediction | 🔵 v0.1 done (Nov 2026); full version Feb 2027 | Frozen AgroNT embeddings: mean test Spearman **0.58 vs. 0.34** for k-mers across 56 *Arabidopsis* tissues |
| [cassava-brapi-warehouse](https://github.com/Olaraym/cassava-brapi-warehouse) | BrAPI, SQL, breeding data engineering | 🟡 Planned (Feb 2027) | – |
| [arabidopsis-magic-qtl](https://github.com/Olaraym/arabidopsis-magic-qtl) | QTL mapping in a 19-founder MAGIC population (R/qtl2) | 🟡 Planned (Mar 2027) | – |
| [methylation-expression-nfcore](https://github.com/Olaraym/methylation-expression-nfcore) | nf-core/rnaseq, containers, AWS, methylation–expression integration | 🟡 Planned (May 2027) | – |

Status key: 🟡 planned · 🔵 in progress / first version done · 🟢 complete

### Tools I use
Python · R (BGLR, rrBLUP, testthat) · Bash · Linux/HPC (SLURM) · Git · Conda · PyTorch / Hugging Face (DNA language models) · scikit-learn · PacBio HiFi · HapHiC · BRAKER · SyRI · Breedbase
