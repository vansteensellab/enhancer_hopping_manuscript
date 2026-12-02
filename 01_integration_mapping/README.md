# 01_integration_mapping

Calls Sleeping Beauty (SB) integration sites from tagmentation-mapping reads. Everything in `02_sortseq` starts from the
tables this step writes. It is a Snakemake workflow and runs on a cluster.

| File | What it does |
|---|---|
| `tn5_hopping.snake` | the workflow |
| `find_putative_insertions.sh` | extracts the insertion-site reads from the mapped BAM files, one line per read |
| `map_insertions.R` | collapses the Tn5 ends of a sample into integration sites and writes the output table |

## Relation to the published pipeline

The workflow is a modified version of `krademaker/tagmap_hopping` (branch `snakefile_overhaul`), which builds on the
tagmentation-based mapping of Stern (2016). Changes:

1. All libraries of a sample (every sorted bin, both ITRs) are clustered together, so an integration's position is called
   once across bins. The pipeline's `min_depth` therefore applies to the pooled read count.
2. `map_insertions.R` reports per integration the position, the SB strand (majority orientation of all supporting reads),
   read counts in total and per reaction and orientation, the median mapping quality, and every supporting Tn5 end with its
   sorted bin, library reaction, orientation and duplicate count. The sort-seq scoring needs the Tn5 ends per bin.
3. `find_putative_insertions.sh` also reports the mapped extent of each read's mate and the template length, which identify
   the Tn5 end. It selects the same reads with the same filters as the published script.
4. Duplicates are marked with `samtools fixmate -m` + `samtools markdup --duplicate-count` instead of `sambamba markdup`, to
   record the duplicate count per Tn5 end.

Positions that remain tied are resolved at random, as in the published pipeline, but with a fixed seed (`set.seed(1)` in
`map_insertions.R`), so a rerun gives the same picks. The published tables were made without a seed and can differ at tied
positions.

## Running it

Put `find_putative_insertions.sh` and `map_insertions.R` in the `scripts/` folder of the published pipeline and run the
Snakefile from there with a config YAML (the pipeline's `template_pipeline_run.yaml` is a starting point).

Tools: Snakemake; Python 3 with pandas older than 1.0 (the Snakefile uses `.ix`) and biopython; bowtie2
(`--very-sensitive -X 2000 -I 0`); samtools (`config['samtools']`) and a samtools 1.10 or newer with `markdup`
(`config['samtools_new']`); sambamba; bedtools; bash and awk; R with data.table, argparse and GenomicRanges; the pipeline's
`read_parser.py`. The published environment pinned snakemake 4.0.0, pandas 0.20.2, samtools 1.5, sambamba 0.6.6, bedtools
2.26.0 and bowtie2 2.3.2.

Inputs, as in the published pipeline:
- files table (`input_info`): `file`, `sample_name`, `structure`, `genome`, `construct_type`, `mate`;
- pairing table (`pairing_info`): `id`, `forward`, `reverse`, `home_location`, `home_sequence`, `hybrid`. Every `id` must
  be `{sample}_P{bin}_TAG{reaction}_{Fw|Rv}` with bin and reaction numbers 1-26; all libraries of one hopping pool share
  `{sample}`;
- YAML: the published keys plus `samtools_new`, and optionally `strand_mode` (`ignore`, default) and `min_dupcount`
  (default 1).

## Output

One table per sorted sample, `insertions_collapsed/<sample>.txt`, tab-separated:

```
chr  start  end  seq  strand  region_start  region_end  read_count
read_count_fw_plus  read_count_fw_minus  read_count_rv_plus  read_count_rv_minus  mapq  tn5_ends
```

Coordinates are in the mapping reference (mm10 with the launch-site cassette and the Nanog tag inserted); `02_sortseq`
shifts them back to mm10. `tn5_ends` lists one item per read: bin letter, reaction letter, Tn5 end (signed template
length), `f`/`r` (Fw/Rv) and duplicate count. `02_sortseq` reads these tables from `DATA_DIR/<INSERTION_DIRS>`.
