# nf-scRNASeq

Nextflow (DSL2) pipeline for single-cell RNA-seq libraries: mapping (CellRanger or STARsolo) or
reuse of precomputed CellRanger output, quality control, filtering, Seurat/SCE/AnnData object
creation, overview plots and replicate-level differential expression. It follows the CaTCHseq
pipeline up to gene-level analysis only: there is no CaTCH barcode counting/collapsing, so no
barcode parameters exist here.

## Requirements

- Nextflow (tested with 26.10.4) and a Java runtime.
- Docker (or Apptainer/Singularity through a Nextflow profile) to run the task containers.
- A mapper index and reference for the `STAR` route; `CellRanger` needs its own reference.

## Samplesheet

`--libraries` takes a CSV with these required columns:

| Column | Content |
| --- | --- |
| `SampleName` | sample name; repeat the row to spread a library over several lanes |
| `Condition` | condition of the sample (treatment, timepoint, genotype) |
| `Replicate` | positive integer, mandatory even for a single replicate |
| `Lane` | positive integer, orders the FASTQ files of a library |
| `LibraryType` | `GEX` (raw FASTQ) or `CellRanger` (precomputed CellRanger output directory given in `R1`) |
| `R1` | R1 FASTQ (`.fastq.gz`) or, for `CellRanger`, the CellRanger output directory |
| `R2` | R2 FASTQ (`.fastq.gz`); required for `PIPseq`, optional otherwise |
| `CellNumber` | expected cells: `NA`, a soft constraint (`7500`) or a hard constraint (`7500!`) |
| `Chemistry` | chemistry label, e.g. `10X`, `10Xv3`, `10Xv4`, `10Xv4OCM`, `ScaleBio`, `Smart`, `PIPseq`; "Read layouts" lists where each expects CB/UMI/cDNA |
| `OCM` | optional column: 10x On-Chip Multiplexing barcode id (`OB1`-`OB4`), required on every row of an OCM chemistry (`10Xv4OCM`), empty or `NA` on all other rows; see "10x On-Chip Multiplexing (OCM)" |

Raw GEX libraries:

```csv
SampleName,Condition,Replicate,Lane,LibraryType,R1,R2,CellNumber,Chemistry
S1,ctrl,1,1,GEX,/data/S1_L001_R1_001.fastq.gz,/data/S1_L001_R2_001.fastq.gz,7500,10X
S2,trt,1,1,GEX,/data/S2_L001_R1_001.fastq.gz,/data/S2_L001_R2_001.fastq.gz,7500,10X
```

Precomputed CellRanger output (the directory is copied, never modified in place):

```csv
SampleName,Condition,Replicate,Lane,LibraryType,R1,R2,CellNumber,Chemistry
S1,ctrl,1,1,CellRanger,/data/cellranger/S1,,NA,10X
S2,trt,1,1,CellRanger,/data/cellranger/S2,,NA,10X
```

Validate a samplesheet before running:

```bash
python3 docker/scripts/python/checkSampleSheet.py samplesheet.csv
```

## Chemistry presets

STARsolo options are defined once in `nextflow/conf/chemistry.config` under
`params.chemistries` and resolved by `nextflow/lib/Chemistry.groovy`. Each entry declares a
`mode`, a one-based `geometry` (`cbStart`, `cbLen`, `umiStart`, `umiLen`, plus `barcodeRead`
where the barcode sits in R2) and an ordered `starOptions` map. The geometry is authoritative:
the `--soloCBstart/--soloCBlen/--soloUMIstart/--soloUMIlen` options are taken from it.

Supported names in the `Chemistry` column: `10X` (generic, 16 bp CB + 12 bp UMI, the default for
any name containing `10X` that is not listed below, except names containing `OCM`, which are
rejected instead of silently losing the demultiplexing), `10Xv2` (16 + 10), `10Xv3` (16 + 12),
`10Xv4` (GEM-X 3' v4, 16 + 12), `10Xv4OCM` (GEM-X 3' v4 On-Chip Multiplexing, 16 + 12, needs the
`OCM` column), `Droplet` (16 + 10), `ScaleBio` (29 + 8, barcode read 2), `Smart` (SmartSeq, no
barcode geometry) and `PIPseq` (24 + 12). `10x`, `10xv4`, `10xv4ocm`, `droplet`, `scalebio`,
`smart`, `smartseq` and `pipseq` are accepted as aliases. An entry with an `ocm` map (OCM barcode
id to inclusion list) is an OCM chemistry.

Override a preset in a `-c` config; assignments merge into the defaults, so only the changed
fields need to be given:

```groovy
params {
    chemistries {
        '10Xv2' {
            geometry {
                umiLen = 10
            }
        }
    }
}
```

The legacy overrides `star_10X`, `star_droplet`, `star_scalebio`, `star_smart` and `star_pipseq`
default to `null` and are applied when set: a string replaces the preset options (`star_10X`
applies to all 10X entries, `10X`, `10Xv2`, `10Xv3`, `10Xv4` and `10Xv4OCM`); `star_pipseq`
additionally accepts a `{ cbLen, umiLen -> ... }` closure. `--pipseq_cb_length` and
`--pipseq_umi_length` change the converted PIPseq geometry and the UMI start follows the barcode
length; the raw preprocessing geometry (`--pipseq_offset`, `--pipseq_umi_offset`) is separate and
unchanged.

## 10x On-Chip Multiplexing (OCM)

With GEM-X 3' v4 On-Chip Multiplexing, up to four samples share one GEM well and are sequenced as
one pooled GEX library. The sample of a cell is encoded in its cell barcode: positions 8-9 of the
16 nt barcode are a 2 nt overhang that identifies the OCM barcode OB1-OB4 (Cell Ranger
`SC3Pv4-polyA-OCM`, see "Read layouts"). In the bundled 3' inclusion lists the overhang is `GT`
(OB1), `CA` (OB2), `TC` (OB3) and `AG` (OB4); each list holds 921,600 barcodes and the lists do not
overlap.

Select OCM with the chemistry `10Xv4OCM` and give every row the OCM barcode of its sample in the
optional `OCM` column:

```csv
SampleName,Condition,Replicate,Lane,LibraryType,R1,R2,CellNumber,Chemistry,OCM
A,ctrl,1,1,GEX,/data/pool_S1_L001_R1_001.fastq.gz,/data/pool_S1_L001_R2_001.fastq.gz,5000,10Xv4OCM,OB1
B,trt,1,1,GEX,/data/pool_S1_L001_R1_001.fastq.gz,/data/pool_S1_L001_R2_001.fastq.gz,5000,10Xv4OCM,OB2
```

Write the samplesheet per sample, not per pool. Each sample keeps its own `SampleName`,
`Condition` and `Replicate` (so its own `<lib>` id, here `A_ctrl_1` and `B_trt_1`), its own
`CellNumber` and its own OCM barcode, exactly as for a non multiplexed sample; only the FASTQ paths
are shared:

- Every sample of the pool lists the same pooled GEX FASTQs (all lanes, one row per lane as
  usual). The identical files are what ties the samples into one pool; there is no pool column and
  no row for the pool itself. The pipeline names the pool `OCMpool-<library>` after the first GEX
  R1 file (`pool_S1_L001_R1_001.fastq.gz` gives `OCMpool-pool`), maps it once under that name and
  hands each sample its own matrix under its own id.
- A sample of the pool that should not be analysed is simply left out; its cells are reported as
  `unassigned` in the split summary (STAR) or are not assigned to any sample by Cell Ranger.
- Everything after mapping (objects, plots, DE) sees only the sample ids. The pool id appears only
  under `RAWMAPPING/`.
- The `OCM` column may be omitted for samplesheets without OCM samples and must be empty or `NA`
  for rows of other chemistries. The samplesheet checker and the workflow reject an OCM barcode
  used twice in a pool, samples that share only some of their GEX files, an OCM row without OCM
  barcode, an OCM barcode on a non OCM chemistry and precomputed (`CellRanger`) OCM libraries.

Mapping:

- STARsolo (`--mapper STAR`): the pool is mapped once against the union of the OB1-OB4 inclusion
  lists (`prepareOcmWhitelist`), with the 10X STARsolo preset and the summed `CellNumber` of all
  members as expected cells (`NA` if any member is `NA`). `splitOcmPool`
  (`docker/scripts/python/splitOcmMatrix.py`) then splits the raw and the filtered matrix into one
  matrix per sample by inclusion list membership. The per sample matrices are published to
  `RAWMAPPING/STAR/<lib>/`, the pooled STARsolo output and `<pool>_ocm_split.tsv` (barcodes,
  matrix entries and counts per sample and the `unassigned` rest) to `RAWMAPPING/STAR/<pool>/`.
- CellRanger (`--mapper CellRanger`): `runCellrangerMultiOcm` writes a Cell Ranger multi config
  for the pool with a `[samples]` section of `sample_id,ocm_barcode_ids` (plus
  `expect_cells`/`force_cells` from `CellNumber` `N`/`N!`), so Cell Ranger assigns the cells. It
  runs `cellranger count --config` with Cell Ranger 11 (the default) and `cellranger multi --csv`
  with Cell Ranger 9 or 10; older versions stop with an error (see "Cell Ranger versions").
  `--cellranger_multi_gex` adds `;` separated `key,value` lines to the `[gene-expression]` section
  (default `create-bam,false`; e.g. `create-bam,false;chemistry,SC3Pv4-polyA-OCM` to skip
  chemistry auto detection). The per sample matrices (`per_sample_outs/<lib>/`, or
  `per_sample_outs/<lib>/count/` in Cell Ranger 9) are published to `RAWMAPPING/CellRanger/<lib>/`,
  the pooled `outs` and the multi config to `RAWMAPPING/CellRanger/<pool>/`. Cell Ranger sample ids
  must match `[A-Za-z0-9_-]` and be at most 64 characters, which is checked before the run.
- `runCellrangerMultiOcm` checks that at least 95% of the cell barcodes Cell Ranger reports for a
  sample are in that sample's inclusion list and warns in the task log otherwise: the matrices stay
  usable, but translated barcodes no longer match the sequenced ones, which matters when cells are
  matched to other libraries of the same GEM well by barcode. In `SC3Pv4-polyA-OCM` only the 2 nt overhang segment is translated, the 16 nt gel bead
  barcode is checked against the untranslated `3M-3pgex-may-2023_TRU` list (the union of the four OB
  lists), so the reported barcodes are expected to be the sequenced ones. This check has only been
  run against a stub; the task log reports `X of Y cell barcodes in the OBn inclusion list`.

The inclusion lists live in `nextflow/conf/10x/ocm/` (gzipped, the 3' lists
`OB*_3M-3pgex-may-2023.txt.gz` and the 5' lists `OB*_3M-5pgex-jan-2023.txt.gz`) and are referenced
from the `ocm` map of the `10Xv4OCM` entry of `params.chemistries`; relative paths are resolved
against `nextflow/conf`. Only the 3' chemistry is defined; the 5' lists are shipped for a later 5'
preset.

## Cell Ranger versions

`Cellranger_idx`, `runCellrangerCount` and `runCellrangerMultiOcm` run in the image of
`--cellranger_container`. The pipeline does not distribute Cell Ranger and there is no public
image: whether 10x's licence allows redistributing the binaries is not verified. Bring your own
image built from the Cell Ranger tarball you downloaded from 10x, with Cell Ranger installed outside
directories a cluster bind mounts over (e.g. `/opt/cellranger-11.0.0`, not `/software`, which CBE
mounts over the image's copy) and on `PATH`. The default `ghcr.io/obenauflab/cellranger:11.0.0`
only names such an image and is not published. `docker/cellranger/` has the recipes, both expect
`cellranger-11.0.0.tar.xz` from 10x in that directory (it is git-ignored):

```bash
apptainer build cellranger-11.0.0.sif cellranger-11.def   # in docker/cellranger/, e.g. as a cluster job with ~16 GB
docker build -t cellranger:11.0.0 docker/cellranger        # Docker
```

Pass the Docker tag, or with Apptainer the image file (`/path/to/cellranger-11.0.0.sif`), as
`--cellranger_container`.
Alternatively `--cellranger_path` points at a Cell Ranger installation on the file system (its
directory, e.g. `/path/to/cellranger-11.0.0`, or the `cellranger` executable in it): the three
processes then run without container with that directory first on `PATH`, so it has to be on a
file system the tasks can see; the run stops early if there is no `cellranger` in it. The
processes read the version with `cellranger --version` at run time and adapt:

- Cell Ranger >= 8: `cellranger count` requires `--create-bam`; `--create-bam false` is added
  unless `--cellranger_params` sets it (the BAM is not used downstream).
- Cell Ranger 11: `cellranger multi` is gone (`cellranger multi is obsolete. Use: cellranger
  count`), a multi config runs with `cellranger count --config`. Plain samples still run
  `cellranger count --fastqs`, which Cell Ranger 11 turns into a multi config internally;
  `outs/filtered_feature_bc_matrix` and `outs/raw_feature_bc_matrix` stay where they were. 10x OCM
  pools use `count --config` (11) or `multi --csv` (9, 10) and need Cell Ranger >= 9.
- t-SNE is off by default since Cell Ranger 10 (hidden `--enable-tsne`); the pipeline does not use
  it, precomputed Cell Ranger output needs only `filtered_feature_bc_matrix/` and
  `raw_feature_bc_matrix/`.
- `cellranger mkref` (used by `Cellranger_idx`) is deprecated in Cell Ranger 11 in favour of
  `cellranger buildref gex` but still works.
- Older images (e.g. `nfcore/cellranger:7.1.0`) can still be selected with `--cellranger_container`
  for non OCM samples.

Source: the Cell Ranger 11.0.0 source (`lib/rust/cr_wrap/src/bin/cellranger.rs`,
`mro/rna/sc_multi_cs.mro`, tag `cellranger-11.0.0`,
https://github.com/10XGenomics/cellranger/tree/cellranger-11.0.0); the release notes are at
https://www.10xgenomics.com/support/software/cell-ranger/latest/release-notes/cr-release-notes.

## Running

```bash
nextflow run nextflow/main.nf -with-docker \
    --libraries samplesheet.csv \
    --outputDir ./OUTPUT \
    --reportsDir ./REPORTS \
    --mapper CellRanger \
    --reference /data/ref.fa.gz \
    --annotation /data/genes.gtf.gz \
    --index /data/index \
    --baseline ctrl
```

`nextflow run nextflow/main.nf --help` prints the authoritative parameter list with the live
defaults. The analysis defaults are:

| Parameter | Default | Meaning |
| --- | --- | --- |
| `--output_seurat` | `true` | publish Seurat objects |
| `--output_sce` | `false` | build and publish `SingleCellExperiment` objects |
| `--output_anndata` | `false` | publish AnnData `.h5ad` objects |
| `--run_sct` | `true` | run SCTransform and its reductions/clustering |
| `--output_sam` | `false` | STARsolo also writes the BAM as gzipped SAM text (`<library>_mapped.sam.gz`); unused by the pipeline, slow for large libraries |
| `--run_pathways` | `false` | decoupleR/progeny pathway inference (needs network access, not exercised by the baseline tests) |
| `--de_rds` | `null` | run only the DE step on precomputed Seurat `.rds`/`.rds.gz` files (comma separated); no mapping |

Disabling an export flag only stops publication: the filtered Seurat object is still built
internally and still feeds the overview plots and the DE step.

`--index` may end with a slash. An existing STAR index directory is used as it is; when the
pipeline built it (`star_idx`), it uses the `<index>.idx` link it left next to it. A path that does
not exist yet is built there from `--reference` and `--annotation`.

### Site configuration and the CBE cluster

- `--globalConfig <file>` (or the environment variable `NXF_GLOBAL_CONFIG`) includes a site
  config, e.g. executor, queue or bind mounts. A relative path is resolved against the launch
  directory. It is included after the pipeline's own configs, so its settings and `params` take
  precedence over the defaults (command-line parameters still win). Both the command-line names and
  the internal names of `default-params.config` work there (`params.cellranger_container` or
  `params.cellrangerContainer`): `nextflow/conf/param-aliases.config`, included after the site
  config, maps the command-line names of the settings the configs read themselves.
- `-profile cbe` (`nextflow/conf/cbe.config`) submits the tasks to Slurm and runs them with
  Apptainer, `--cbe_account` sets a Slurm account. Images are cached in `--cbe_container_cache`,
  by default `$NXF_APPTAINER_CACHEDIR`, else `$SCRATCHDIR/nfscrnaseq-apptainer`.
- The first time a run needs an image that is not in that cache, the Nextflow head job pulls it
  and builds the Apptainer image itself. That build (mksquashfs over all cores, its cache sized
  from the node's memory) counts against the head job, which then needs about 16 GB. Pull the
  images once beforehand as a job of their own, then the head job only finds them in the cache and
  needs a few GB:

  ```bash
  nextflow/scripts/pull_apptainer_images.sh -p cbe -l     # list the images, present or missing in the cache
  sbatch --mem=32G --cpus-per-task=4 --time=2:00:00 --wrap "nextflow/scripts/pull_apptainer_images.sh -p cbe"
  ```

  The script reads the images (every literal container of the config plus the `--*_container`
  defaults) and the cache directory from `nextflow config -flat -profile cbe`, and pulls an image
  only if its file (`ghcr.io-obenauflab-catchseq-latest.img` for
  `ghcr.io/obenauflab/catchseq:latest`) is missing. Give images of your own, e.g. a non-default
  `--cellranger_container` or `--r_container`, as arguments:
  `pull_apptainer_images.sh -p cbe <image>`. The cache is never refreshed, so after a new push of
  a `:latest` image delete its file and pull again.

## PIPseq

PIPseq libraries need `--mapper STAR`; the preprocessing runs in
`ghcr.io/obenauflab/pipspeak:latest` (`--pipseq_container`). The bundled configuration
`nextflow/conf/pipseq/pipspeak.yaml` (`--pipseq_config`) is the default and resolves its barcode
lists relative to the YAML file; those lists are staged automatically, cached deeply and the input
files are left untouched. For VBCF `24CB12UMI` barcodes use the defaults
`--pipseq_cb_length 24 --pipseq_umi_length 12 --pipseq_offset 8 --pipseq_umi_offset 10`.

Mapping and counting follow the VBCF defaults. STARsolo runs with `--soloCBwhitelist None`
(the pipspeak whitelist is not used for mapping), `--soloCellFilter EmptyDrops_CR 5000 0.99 10
45000 90000 500 0.01 20000 0.001 10000`. `--clip3pNbases` (`--pipseq_clip3p`) defaults to `0`; the
previous VBCF value is `45`, use it when the poly(A) pass below is disabled. A `CellNumber` in the
samplesheet replaces the expected-cell value of 5000. The
counts passed to the downstream steps come from the `GeneFull` matrix (exons and introns) instead
of the exonic-only `Gene` matrix.

GEX R2 is trimmed in two cutadapt passes after pipspeak, first for the Illumina adapter and then for
3' poly(A) read-through. The options of both passes are the `cutadapt` map of the `PIPseq` entry of
`params.chemistries` (`nextflow/conf/chemistry.config`): `adapter` (default `-A
AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT --minimum-length 20`) runs first, `polyA` (default `-A A{15} -O 15
-e 0.1 --minimum-length 0:25 --pair-filter=any`) second. The polyA pass cuts R2 at the first run of
at least 15 As and drops pairs whose R2 is shorter than 25 nt after the cut. An empty string skips a
pass; input, output and thread options are set by the pipeline and rejected in these strings.
Override single entries in a custom config, for example
`params { chemistries { PIPseq { cutadapt { polyA = '' } } } }` to skip poly(A) trimming.

## Read layouts

Where each chemistry expects the cell barcode (CB), the UMI and the cDNA, as configured in
`nextflow/conf/chemistry.config`. Positions are 1-based and inclusive, as in the STARsolo
`--soloCBstart`/`--soloUMIstart` options; vendor files cited below use 0-based offsets.

| Chemistry | Cell barcode | UMI | cDNA | Notes | Source |
|---|---|---|---|---|---|
| `10Xv2` | R1 1-16 (16 nt) | R1 17-26 (10 nt) | R2 | inclusion list `737K-august-2016` | Cell Ranger `SC3Pv2` [1] |
| `10Xv3` | R1 1-16 (16 nt) | R1 17-28 (12 nt) | R2 | inclusion list `3M-february-2018` | Cell Ranger `SC3Pv3-polyA` [1] |
| `10X` | R1 1-16 (16 nt) | R1 17-28 (12 nt) | R2 | generic preset, same geometry as `10Xv3` | preset |
| `10Xv4` | R1 1-16 (16 nt) | R1 17-28 (12 nt) | R2 | GEM-X 3' v4, inclusion list `3M-3pgex-may-2023` | Cell Ranger `SC3Pv4-polyA` [1] |
| `10Xv4OCM` | R1 1-16 (16 nt); the OCM barcode is the 2 nt overhang at R1 8-9, inside the CB | R1 17-28 (12 nt) | R2 | one inclusion list per OCM barcode (`nextflow/conf/10x/ocm/`), overhangs `GT`/`CA`/`TC`/`AG` for OB1-OB4 in the bundled 3' lists | Cell Ranger `SC3Pv4-polyA-OCM`: gel bead barcode offset 0 length 16, overhang offset 7 length 2, UMI offset 16 length 12 [1]; overhangs read from the bundled lists |
| `Droplet` | R1 1-16 (16 nt) | R1 17-26 (10 nt) | R2 | generic droplet preset (10x v2 geometry), check against the protocol | preset; STARsolo `CB_UMI_Simple` [2] |
| `ScaleBio` | R2 1-29 (29 nt) | R2 30-37 (8 nt) | R1 | the preset expects the three ScaleBio barcodes already concatenated in front of the UMI in R2; 29 nt matches ligation (9 nt) + RT (10 nt) + PCR (10 nt) barcode. In the native ScaleBio 3-level RNA v1.1 layout the ligation barcode is R1 1-9, the 8 nt UMI and the 10 nt RT barcode follow a splint in R1 and the PCR barcode is the i5 index read [3]. The conversion between the two is not part of this pipeline and was not checked here. | preset; ScaleBio `libV1.1.json` [3] |
| `PIPseq` | raw R1: up to 8 nt phase, bc1 (8 nt), `AACC`, bc2 (8 nt), `ACAG`, bc3 (8 nt), `CCTATTCGAG`, UMI; after pipspeak R1 1-24 (24 nt) | raw: 12 nt after `CCTATTCGAG`; after pipspeak R1 25-36 (12 nt) | R2 | converted by pipspeak before mapping, see "PIPseq" | pipspeak [4] and `nextflow/conf/pipseq/pipspeak.yaml` |
| `Smart` | none, one cell per FASTQ (pair) listed in a STARsolo manifest | none (`--soloUMIdedup Exact`) | R1 (and R2) | no barcode geometry | STARsolo `SmartSeq` [2] |

Sources:

1. 10x Genomics, Cell Ranger source, `lib/python/cellranger/chemistry_defs.json`, tag
   `cellranger-11.0.0` (commit `f704e5384c5b383150698b1563c8cef1ea9877fe`),
   https://github.com/10XGenomics/cellranger/blob/cellranger-11.0.0/lib/python/cellranger/chemistry_defs.json
2. STARsolo documentation, https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md
3. ScaleBio, ScaleRna `references/libV1.1.json` (commit `9b654ad53188fb847fea55d4eac0407a63c02181`),
   https://github.com/ScaleBio/ScaleRna/blob/9b654ad53188fb847fea55d4eac0407a63c02181/references/libV1.1.json
4. pipspeak, https://github.com/noamteyssier/pipspeak (bundled configuration: see "PIPseq")

## Output

```
OUTPUT/
├── RAWMAPPING/
│   ├── CellRanger/            # per-library CellRanger output; 10x OCM: <pool>/ (pooled outs,
│   │                          # multi config) and <lib>/ (per sample matrices)
│   └── STAR/                  # per-library STARsolo output; 10x OCM: <pool>/ (pooled output,
│                              # <pool>_ocm_split.tsv) and <lib>/ (per sample matrices)
├── QC/
│   ├── FASTQC/                # --withQC
│   └── MULTI/                 # --withQC
├── PIPseq/                    # PIPseq logs, QC tables and converted <lib>_R1/R2.fastq.gz
├── SCE/
│   ├── filtered/              # <lib>_nf-scRNASeq_filtered_seurat_sce.rds.gz
│   │                          # <lib>_nf-scRNASeq_filtered_sce.rds.gz
│   └── raw/                   # <lib>_nf-scRNASeq_unfiltered_seurat_sce.rds.gz
│                              # <lib>_nf-scRNASeq_unfiltered_sce.rds.gz
├── AnnData/
│   ├── filtered/              # <lib>_nf-scRNASeq_filtered.h5ad
│   └── raw/                   # <lib>_nf-scRNASeq_unfiltered.h5ad
├── Plots/
│   └── Overview/<lib>/        # <lib>_nf-scRNASeq_overview.pdf
│                              # <lib>_nf-scRNASeq_overview_QC_summary.tsv
│                              # <lib>_nf-scRNASeq_overview_cell_metadata.tsv
│                              # <lib>_nf-scRNASeq_overview_QC_*.pdf
└── DE/
    ├── GENES/                 # allSamples_nf-scRNASeq_DE_summary.rds.gz
    │                          # allSamples_nf-scRNASeq_DE_skipped.tsv
    │                          # DE_DESEQ2_<contrast>_GENES_all.tsv.gz
    │                          # DE_DESEQ2_<contrast>_GENES_significant.tsv.gz
    └── Plots/                 # DE_DESEQ2_<contrast>_GENES_Volcano_*.pdf
```

`<lib>` is `SampleName_Condition_Replicate` joined by underscores, with underscores inside each
field replaced by dashes. With `--filter true` the object names carry the `nf-scRNASeq.prefiltered`
infix instead of `nf-scRNASeq`.

## Differential expression

DE is computed on replicate-level pseudobulk counts (DESeq2), one contrast per non-baseline
condition against `--baseline`. A contrast is skipped, not fabricated, when the baseline condition
is absent, when only one condition is present, or when a condition has fewer than two replicates;
each skip is recorded with its reason in `DE/GENES/allSamples_nf-scRNASeq_DE_skipped.tsv`. A
`--baseline` that is none of the samplesheet conditions (compared as the DE step does, `-` and `_`
count as the same) is also reported as a warning at the start of the run. No cluster-level DE is
produced.

## Containers

All analysis tasks run in `ghcr.io/obenauflab/catchseq:latest`, overridable with `--r_container`.
The image supplies the shared R/Bioconductor dependencies while the pipeline's own R scripts are
staged into each task from `--scriptDirR`; the shared helpers (`singlecell_utils.R`,
`object_exports.R`) are adapted from the committed CaTCHseq versions. Mapping tasks use the Cell
Ranger image of `--cellranger_container` (default Cell Ranger 11, or a local installation with
`--cellranger_path`, see "Cell Ranger versions") and `ghcr.io/obenauflab/catchseq:latest` for
STAR; the OCM helpers run in `jfallmann/nfscrnaseq:main`. The container mapping lives in
`nextflow/conf/docker.config`. Building the image locally is optional — the published
image is enough to run the pipeline.

## Tests

```bash
python3 tests/test_workflow.py          # end-to-end workflow on synthetic fixtures
Rscript tests/test_gex_processing.R     # R script suite (needs the catchseq R environment)
python3 tests/test_pipseq.py            # PIPseq helper and samplesheet tests
python3 -m unittest tests.test_ocm_split tests.test_samplesheet_ocm   # OCM splitter and samplesheet checks
NEXTFLOW_BIN=<nextflow> python3 -m unittest tests.test_chemistry tests.test_ocm_workflow
                                        # chemistry presets, OCM planning, process harnesses and the OCM
                                        # workflow with stubbed STAR/cellranger (needs docker + images)
```

The fixtures are generated deterministically by `tests/make_fixtures.R`; set `NFSCRNA_FIXTURES` to
reuse an existing fixture directory instead of the default `/tmp/nfscrna-gex-fixtures`.
