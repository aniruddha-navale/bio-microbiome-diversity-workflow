# Microbiome Diversity Workflow

[![CI](https://github.com/aniruddha-navale/bio-microbiome-diversity-workflow/actions/workflows/ci.yml/badge.svg)](https://github.com/aniruddha-navale/bio-microbiome-diversity-workflow/actions/workflows/ci.yml)

A reproducible Snakemake workflow that takes a 16S rRNA OTU table and sample metadata and produces quality control summaries, alpha and beta diversity, ordination, statistical tests, taxonomic composition and a short report. Every step is scripted, the analysis code is unit tested, and the whole pipeline runs in a container and in continuous integration.

It runs on the public **GlobalPatterns** dataset (26 samples from soil, ocean, freshwater, sediment, human gut, skin and tongue, plus mock communities), which it downloads automatically.

## Results on GlobalPatterns

| Ordination | Alpha diversity |
| --- | --- |
| ![PCoA](docs/figures/pcoa_braycurtis.png) | ![Shannon](docs/figures/alpha_shannon.png) |

![Phylum composition](docs/figures/taxa_phylum.png)

- Community composition differs strongly between habitats (PERMANOVA on Bray-Curtis distances, pseudo-F = 9.6, p = 0.001).
- Human gut samples separate from all environmental samples along the first axis, and skin and tongue samples group together.
- Diversity differs between habitats (Kruskal-Wallis on Shannon, p = 0.005), with soil and creek water most diverse.

The input is a 500-OTU random subset of the full study table, chosen so the workflow runs in seconds. The figures demonstrate the method and should not be read as a reanalysis of the original study.

## Pipeline

```
download -> prepare (parse + QC) -> rarefy -> alpha diversity  -> report
                                          -> beta diversity
                                          -> taxa composition
```

| Step | What it does | Output |
| --- | --- | --- |
| `download` | Fetches the OTU table and mapping file | `data/raw/` |
| `prepare` | Parses QIIME formats, drops rare OTUs and shallow samples | `results/tables/counts_qc.tsv`, `qc_summary.tsv` |
| `rarefy` | Subsamples every sample to an even depth (seeded) | `counts_rarefied.tsv` |
| `alpha_diversity` | Observed features, Shannon, Gini-Simpson, Chao1, Kruskal-Wallis | `alpha_diversity.tsv`, figure |
| `beta_diversity` | Bray-Curtis distances, PCoA, PERMANOVA (999 permutations) | `pcoa_coordinates.tsv`, figure |
| `taxa_composition` | Top phyla per habitat | `phylum_by_group.tsv`, figure |
| `report` | Collects the results into Markdown | `results/report.md` |

All settings (QC thresholds, rarefaction depth, grouping column, permutations, random seed) are in [`config/config.yaml`](config/config.yaml).

## Run it

**Locally (Python 3.10+):**

```bash
pip install ".[workflow,test]"
pytest -q
snakemake --cores 2 -s workflow/Snakefile
```

**With Docker:**

```bash
docker build -t microbiome-diversity-workflow .
docker run --rm -v "$PWD/results:/workflow/results" microbiome-diversity-workflow
```

**On your own data:** point `otu_table_url` and `mapping_url` in the config to a QIIME-style OTU table and mapping file, and set `group_column` to the metadata column you want to compare.

## Project layout

```
config/config.yaml        all parameters
workflow/Snakefile        the pipeline
workflow/scripts/         one script per step
src/microdiv/             diversity, ordination, statistics and I/O functions
tests/                    pytest unit tests (known values, edge cases)
Dockerfile                container for a fully reproducible run
.github/workflows/ci.yml  tests + full workflow + Docker build on every push
```

## Design choices

- **Analysis code is separate from the workflow.** The metrics live in a small, importable package (`microdiv`), so they can be tested on their own and reused outside Snakemake.
- **Tested against known values.** For example, Shannon diversity of an even 4-species community must equal ln(4), and PCoA must reproduce Euclidean distances exactly.
- **Reproducible by default.** Fixed random seeds for rarefaction and permutation tests, pinned input URLs, and the same run in CI and in Docker.
- **Data is downloaded, not committed**, which keeps the repository small and makes the original source clear.

## Data source

Caporaso, J. G. et al. (2011). Global patterns of 16S rRNA diversity at a depth of millions of sequences per sample. *PNAS* 108 (Suppl 1), 4516 to 4522.

Files as distributed with the phyloseq R package: McMurdie, P. J. and Holmes, S. (2013). phyloseq: An R package for reproducible interactive analysis and graphics of microbiome census data. *PLoS ONE* 8(4): e61217.

## Author

Aniruddha Navale, MSc Space Technologies and Business, University of Luxembourg. Built in December 2026.

## License

MIT, see [LICENSE](LICENSE).
