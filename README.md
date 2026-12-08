# Vibrio genome annotation and phylogenomics (PBS + Singularity + Nextflow)

```
genomes/                 <- put your two assemblies here (sample1.fasta, sample2.fasta)
setup.sh                 pull containers + download Bakta DB              (login node, once)
scripts/fetch_relatives.py  find/download/select related NCBI genomes     (login node)
main.nf / nextflow.config   Bakta -> Panaroo + GToTree -> IQ-TREE         (PBS jobs)
run_pipeline.pbs         qsub wrapper for the Nextflow head job
bin/label_tree.py        replaces accessions with species/strain names in the trees
```

## 0. Copy to the HPC

```bash
rsync -av vibrio_genomes/ user@hpc:/path/to/vibrio_genomes/
```
Put the project on a filesystem with space (scratch/project, not `$HOME`): containers ~2 GB,
Bakta light DB ~2 GB, downloaded genomes ~1–2 GB, Nextflow `work/` several GB.

## 1. One-time setup (login node, needs internet)

```bash
cd /path/to/vibrio_genomes
bash setup.sh          # or: bash setup.sh full   (~40 GB full Bakta DB)
```

Nextflow: use `module load nextflow` if your site has it, otherwise
`curl -s https://get.nextflow.io | bash` in the project folder (needs Java 17+).

## 2. Pick related genomes (login node, needs internet)

```bash
module load singularity
python3 scripts/fetch_relatives.py --queries genomes/*.fasta --outdir relatives --threads 4
```

What it does:
1. Downloads the RefSeq reference genome of every *Vibrio* species (~180 genomes).
2. Uses Mash to print the nearest species to each of your genomes (≥95 % ANI means the same species).
3. Downloads up to 25 extra complete genomes of the 2 nearest species.
4. Selects the 15 nearest genomes for each query (near-clones dropped), the reference genomes of 10 more
   nearby species for context, and a *Photobacterium* outgroup.

Check `relatives/selected_genomes.tsv` and `relatives/mash_nearest.tsv` before going on.
Useful options: `--n-closest`, `--context-species`, `--per-species`, `--include my_accessions.txt`,
`--outgroup-taxon Aliivibrio`. Setting `NCBI_API_KEY` speeds up NCBI requests.
Re-running reuses genomes already in `relatives/genomes/`.

## 3. Run the pipeline

```bash
qsub run_pipeline.pbs
```
Edit `run_pipeline.pbs` first if needed:
* `-profile pbspro` for PBS Pro/OpenPBS, or `-profile pbs` for Torque.
* Add `--queue <name>` and/or `--pbs_account <id>` if your site requires them.
* `--tree_method panaroo|gtotree|both|none` (`none` = annotate your genomes only).

CPU, memory and time per step are set in `nextflow.config`. Failed jobs killed for memory or time
are retried with more. To resume after a failure: `qsub run_pipeline.pbs` again (it uses `-resume`).

## Outputs (`results/`)

| Path | Contents |
|---|---|
| `bakta/<sample>/` | full Bakta annotation of your genomes (GFF3, GBFF, FAA, TSV, plot, …) |
| `bakta_relatives/` | Bakta annotation of the downloaded genomes (Panaroo input) |
| `panaroo/panaroo_out/` | pangenome (`gene_presence_absence.csv`, `summary_statistics.txt`, core alignment) |
| `gtotree/gtotree_out/` | single-copy-gene hits, `Aligned_SCGs.faa`, per-genome stats |
| `trees/core_genome.*` | IQ-TREE on the Panaroo core-gene nucleotide alignment |
| `trees/gtotree_scg.*` | IQ-TREE on the concatenated Gammaproteobacteria SCG protein alignment |
| `trees/*.labeled.treefile` | same trees with species/strain names, open in iTOL or FigTree |
| `pipeline_info/` | Nextflow resource report and timeline |

Branch support values are `SH-aLRT/UFBoot`. Treat a branch as well supported at ≥80/95.

## Which tree to use

* **GToTree (SCG) tree**: reliable placement across the whole genus. Use it to show which clade your isolates belong to.
* **Panaroo core-genome tree**: higher resolution among close relatives. When the selection spans many species
  the core shrinks (see `panaroo_out/summary_statistics.txt`). For a single-species tree, re-run
  `fetch_relatives.py` with `--context-species 0 --outgroup-taxon ''` and set `--outgroup <closest other species id>`.
