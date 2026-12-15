# SeDNA Bioprospecting Pipeline
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23224099.svg)](https://doi.org/10.5281/zenodo.23224099)

This GitHub repository is archived in Zenodo with the DOI [10.5281/zenodo.23224099](https://doi.org/10.5281/zenodo.23224099) (see Citation).

Sedna is a bioinformatic pipeline dedicated to the bioprospecting analysis of Biosynthetic Gene Clusters in metagenomic data.

The tasks performed by Sedna are the following.  
**Identify BGC sequences**. To take full advantage of current and future developments in BGC prediction, our pipeline implements a plug-and-play integration of third-party BGC annotation tools. This allows us to use an ensemble approach to improve both sensitivity and specificity in BGC detection. At present, the tools included are antiSMASH, gecco, and deepBGC.  
**Creating a BGC catalog**. Since we integrate different BGC prediction tools, some BGC sequences will be predicted by more than one tool, leading to duplications in our results. To generate a catalog of unique BGC sequences, our pipeline implements a dereplication step. This process uses the contig IDs and coordinates of the BGC sequences to remove duplicates. Accordingly, this approach enables us to obtain a catalog of unique BGC sequences that integrates predictions from multiple BGC annotation tools. The dereplication is a recursive function that merges the predictions of the tools pairwise, so it works with any number of BGC annotation tools: to integrate a new tool, only a wrapper script is needed, which runs the tool and formats its output into the common format (see Outputs), together with its integration in the Nextflow pipeline (a module file, a container image, and the lines in `sedna.nf` that pass its output to the dereplication).  
**Embedding the BGCs**. To compare BGCs with each other, Sedna represents every BGC of the catalog as a vector. Instead of describing a BGC by its annotated protein domains, which needs a reference database, the vocabulary is derived from the sequences themselves: the ORFs of every BGC of every sample are clustered together with MMseqs2, and a BGC is then described by the set of clusters its ORFs fall into. Each BGC is written in two representations of that set, a multi-hot vector and a MinHash signature, so that two BGCs sharing many ORF clusters end up close to each other. Since the clustering is done over all the samples at once, the vocabulary is shared and the vectors of different samples are comparable.  
**Outputs**. For each sample, Sedna writes the predictions of each annotation tool and a dereplicated and standardized BGC dataset, plus one set of BGC vectors for the whole run. The predictions of all tools share a common format: a metadata table (`annot_metadata.tsv`) and one GenBank file per BGC, named after the antiSMASH convention. In the dereplicated dataset, the BGC classes of the different tools are mapped to a common vocabulary (`bgc_class_formatted`), and each BGC records the tools that predicted it (`tools`, `n_tools`). The dataset comes in three versions, which contain the same BGCs and differ only in the coordinates of BGCs predicted by more than one tool:
- `longest`: the longest prediction.
- `core`: the region supported by the most tools (their intersection when they all overlap).
- `extended`: from the leftmost start to the rightmost end of all predictions.

# How to install

SeDNA is a [Nextflow](https://www.nextflow.io/) pipeline. Each module runs in its own container, so the only host requirements are:

- Nextflow (≥ 24.x),
- Docker (default `standard` profile), or Apptainer (`slurm` profile),
- Python 3 (for the two setup scripts in `bin/`).

1. Clone the repository:
```
git clone https://github.com/new-atlantis-labs/SeDNA.git
cd SeDNA
```

2. Build the five module images. This must be run from the repository root:
```
bash docker/dockerbuild_commands.sh
```
On a cluster with Apptainer, cache the images on the login node instead, once they are available in the registry:
```
bin/download_imgs.py
```

3. Download the databases (antiSMASH, deepBGC) into `~/.sedna/db`:
```
bin/download_dbs.py
```
If the databases were already fetched by the old `install/get_databases.sh`, you can reuse them with `--db_dir ~/.local/share` instead.

# Getting started

Print the full list of parameters:
```
nextflow run sedna.nf --help
```

SeDNA reads a tab-separated samplesheet with one row per assembly or MAG (FASTA):

```
sample_name	fasta
OceanDNA-b11979_redu	tests/data/oceandna/OceanDNA-b11979_redu.fasta
OceanDNA-b45222_redu	tests/data/oceandna/OceanDNA-b45222_redu.fasta
OceanDNA-b9899_redu	tests/data/oceandna/OceanDNA-b9899_redu.fasta
```

The file above ships as `tests/data/from_fasta.tsv`. It lists three toy MAGs from the [OceanDNA catalog](https://www.nature.com/articles/s41597-022-01392-5), artificially subsampled to include only a few BGCs. To run the whole pipeline on them:

```
nextflow run sedna.nf \
    --from_fasta_tsv tests/data/from_fasta.tsv \
    --output_dir tests/sedna-output
```

Add `-resume` to continue an interrupted run, or to re-run with different parameters: only the modules affected by a changed parameter, and those downstream of them, are re-run. For example, changing `--overlap_thres` re-runs only module 4. Add `-profile slurm` to submit to a SLURM cluster with Apptainer.

The pipeline runs five modules:

| Module | Task | Runs |
|---|---|---|
| 1 | BGC annotation with [antiSMASH](https://github.com/antismash/antismash) | per sample |
| 2 | BGC annotation with [deepBGC](https://github.com/Merck/deepbgc) | per sample |
| 3 | BGC annotation with [GECCO](https://github.com/zellerlab/GECCO) | per sample |
| 4 | Dereplication of the three tools' predictions | per sample |
| 5 | BGC embeddings with [MMseqs2](https://github.com/soedinglab/MMseqs2) | once, over all samples |

Modules 1–3 run concurrently. Any of them can be dropped with `--skip_antismash`, `--skip_deepbgc` or `--skip_gecco`. Since the same sequences are annotated with different tools, some BGCs are predicted more than once; module 4 merges these duplicates into one catalog per sample, using the contig IDs and coordinates of the predictions. It works with any number of annotation tools, and writes the catalog in three versions (`longest`, `core`, `extended`; see Outputs). Module 5 then represents every BGC of the catalog by the clusters its ORFs fall into: it extracts the translated CDSs of each BGC, clusters the ORFs of all the samples together with MMseqs2, and writes two vector representations of each BGC's set of clusters (`multi_hot` and `minhash`). Since the clustering is global, it runs as a single task once module 4 has finished on every sample, and the vocabulary is shared, so the vectors of different samples are comparable. `--stop_at_module N` stops the pipeline after module N.

Default thresholds:

| Parameter | Default | Meaning |
|---|---|---|
| `--deepbgc_score_thres` | 0.90 | minimum deepBGC score of a BGC |
| `--deepbgc_cds_count_thres` | 3 | minimum number of CDSs of a deepBGC BGC |
| `--gecco_score_thres` | 0.80 | minimum GECCO probability of a BGC (GECCO's default) |
| `--gecco_cds_count_thres` | 3 | minimum number of CDSs of a GECCO BGC (GECCO's default) |
| `--overlap_thres` | 0.80 | minimum overlap, as a fraction of the longer BGC, for two predictions to be reported as overlapped rather than partially overlapped |
| `--derep_version` | longest | version of the catalog the ORFs of module 5 come from |
| `--identities` | 0.4+0.6 | MMseqs2 identities; `a+b` pools the vocabularies of two clusterings, so a BGC carries both a fine-grained and a coarse description |
| `--coverage` | 0.8 | MMseqs2 `-c`, the fraction of the target that must align |
| `--minhash_bits` | 4096 | length of the MinHash signature |

deepBGC detects BGCs with its own default score of 0.5, and module 2 then removes those below `--deepbgc_score_thres` or `--deepbgc_cds_count_thres` (kept in `gbks_removed/`). The deepBGC thresholds are stricter than deepBGC's defaults (score 0.5, one protein), since deepBGC can predict many false positives.

### Outputs

```
tests/sedna-output/
  intermediate/
    module-1-antismash/<sample>/      antiSMASH: gbks/, annot_metadata.tsv
    module-2-deepbgc/<sample>/        deepBGC:   gbks/, gbks_removed/, annot_metadata.tsv
    module-3-gecco/<sample>/          GECCO:     gbks/, annot_metadata.tsv
    module-4-dereplication/<sample>/  dereplicated/{longest,core,extended}/ (the BGC catalog),
                                      overlapped/, partially_overlapped/, non_overlapped/
    module-5-mmseqs2/                 MMseqs2:   orfs/, clusters/, vectors/ (all samples together)
```

The de-replicated catalog comes in three versions of the same BGCs, which differ only in the coordinates of BGCs predicted by several tools:

| Version | Coordinates |
|---|---|
| `longest` | the longest prediction |
| `core` | the region supported by the most tools (their intersection when they all overlap) |
| `extended` | from the leftmost start to the rightmost end of all predictions |

Each `module-4-dereplication/<sample>/dereplicated/<version>/annot_metadata.tsv` has the fields `acc`, `bgc_class`, `start`, `end`, `length`, `on_edge`, `contig_id`, `contig_length`, `file`, `sample_name`, `tool`, `bgc_id`, `link`, `bgc_class_formatted`, `tools`, `n_tools` and `members` (plus `core_support` in `core`). The BGC sequences themselves are in `dereplicated/<version>/gbks/` as GenBank files named `<bgc_id>.gbk`. `bgc_id` is `<tool>__<sample>__<contig>__<start>__<end>`, where `<tool>` lists all supporting tools joined by `+` in `core` and `extended`.

The final catalogs are linked in `output/<sample>`, a symlink to `intermediate/module-4-dereplication/<sample>/dereplicated`, which holds the `longest`, `core` and `extended` versions.

#### BGC embeddings (module 5)

Module 5 runs once for the whole pipeline, over the `--derep_version` catalog (`longest` by default) of every sample. It writes `module-5-mmseqs2/`:

| File | Content |
|---|---|
| `orfs/<bgc_id>.faa` | the ORFs of one BGC: the translated CDS features of its GenBank file, in GenBank order |
| `orfs/orfs.tsv` | `bgc_id`, `n_orfs`, `n_without_translation` |
| `clusters/orfs_id<identity>_cluster.tsv` | MMseqs2's representative/member pairs, one file per identity |
| `clusters/cluster_summary.tsv` | `identity`, `sequences`, `clusters`, `singletons`, `largest` |
| `vectors/multi_hot_<identity>.tsv` | `bgc_id`, `cluster`: one row per BGC and cluster, i.e. per 1 of the presence/absence vector |
| `vectors/minhash_<identity>.tsv` | `bgc_id` and `--minhash_bits` columns of 0/1 |

The ORFs are clustered with `mmseqs easy-cluster` at each `--identities` value, with `--cov-mode 1`, so a shorter sequence may join a cluster it aligns to over most of the representative's length. An identity may name one clustering (`0.4`) or the union of several (`0.4+0.6`): the vocabularies of a union are pooled into one matrix, each cluster label prefixed with the identity it came from, so a BGC carries both a fine-grained and a coarse description at once. One pair of vector files is written per `--identities` value.

The two representations describe the same set of clusters. `multi_hot` is presence/absence, with multiplicity discarded: a BGC carrying the same cluster twice still contributes one row. `minhash` is a 1-bit MinHash of that set, where two BGCs agree on a bit with probability `(1 + J) / 2`, `J` being the Jaccard index of their sets; `--seed` fixes the hash functions, so a rerun gives the same signatures.

Both are written unnormalised, because the distance belongs to whatever uses the vectors: the cosine distance normalises the multi-hot rows (for a union, jointly over the pooled vocabulary), and dividing the MinHash bits by `sqrt(n_bits / 2)` makes the Euclidean distance estimate `sqrt(1 - Jaccard)`.

Outputs of modules 1–3 are published only with `--full_output true` (the default).

# How to uninstall

Remove the images (`docker rmi ghcr.io/pereiramemo/sedna/module-{1..5}:latest`) and the database and cache directory `~/.sedna`.


# Citation

If you use Sedna in your research, please cite:

Pereira Flores, E. (2026). *pereiramemo/SeDNA: v1.0.0* (beta). Zenodo. [https://doi.org/10.5281/zenodo.23224099](https://doi.org/10.5281/zenodo.23224099)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23224099.svg)](https://doi.org/10.5281/zenodo.23224099)

```bibtex
@software{pereira_flores_2026_sedna,
  author    = {Pereira Flores, Emiliano},
  title     = {pereiramemo/SeDNA: v1.0.0},
  year      = {2026},
  publisher = {Zenodo},
  version   = {beta},
  doi       = {10.5281/zenodo.23224099},
  url       = {https://doi.org/10.5281/zenodo.23224099}
}
```

# License

Sedna is licensed under the [Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International License](https://creativecommons.org/licenses/by-nc-sa/4.0/) (CC BY-NC-SA 4.0). See the [LICENSE](LICENSE) file for the full text.

Sedna was developed at NewAtlantis Labs, which has since been acquired by Ocean BioMetrics.

For licensing questions, please contact Emiliano Pereira at [pereiramemo@gmail.com](mailto:pereiramemo@gmail.com).
