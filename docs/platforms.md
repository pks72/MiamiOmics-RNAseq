# Running on different platforms

The same pipeline, software versions and parameters run on every platform; only the `-profile` changes.

| Platform | Scheduler | Containers | Command |
|---|---|---|---|
| University of Miami Pegasus | IBM LSF | Apptainer | `nextflow run . -profile pegasus --lsf_project <project> ...` |
| PSC Bridges-2 (NSF ACCESS) | Slurm | Singularity | `nextflow run . -profile bridges2 --slurm_account <allocation> ...` |
| Indiana Jetstream2 (NSF ACCESS) | none (cloud VM) | Docker | `nextflow run . -profile jetstream2 --max_cpus 32 --max_memory 120.GB ...` |
| Linux / macOS workstation | none | Docker | `nextflow run . -profile docker ...` |
| Any HPC with Singularity | site default | Singularity | `nextflow run . -profile singularity ...` |
| Workstation, tools on PATH | none | none | `nextflow run . -profile local ...` |

Run the built-in test first on any new platform:

```bash
nextflow run . -profile test,docker        # or test,pegasus / test,bridges2 / test,jetstream2
```

Requirements: Nextflow >= 24.04 and Java 17+. Resource defaults are in `conf/base.config`; override them with `-c my_resources.config`.

## Pipeline-specific notes

- Tool steps use public BioContainers images (FastQC, fastp, Trim Galore, STAR, samtools, Subread, MultiQC, Python). The R/Bioconductor steps use `ghcr.io/pks72/miamiomics-rnaseq:<version>`, built from `containers/Dockerfile` (`containers/environment.yml` lists the exact packages). With `-profile conda` the same environment file is used instead of the image.
- STAR needs ~32 GB RAM for mammalian genomes. On Bridges-2 `RM-shared` the profile requests one core per 2 GB, so `process_high` (72 GB) asks for 36 cores; build the index once (`--save_reference`) and reuse it with `--star_index`.
- KEGG enrichment (`--kegg_organism`) downloads from the KEGG REST API at run time. Compute nodes on Pegasus and Bridges-2 usually have no outbound internet; leave it unset there or run the downstream mode on a login-capable node or Jetstream2.
- nf-core/rnaseq can be run with these same configs: see [nf-core-rnaseq.md](nf-core-rnaseq.md).
