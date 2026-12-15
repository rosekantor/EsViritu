# Output data directory

EsViritu writes its primary tab-delimited outputs to the directory provided with `-o/--output_dir`.
Each file is prefixed with your `--sample` name.

Location: `<OUTPUT_DIR>/`

## Files

!!! info "Detected Accessions"
    `<SAMPLE>.detected_virus.info.tsv`

    * Per-contig summary table of detected viral contigs.

    * Contains detection and quantification metrics for each contig.

!!! info "Detected Genome Assemblies"
    `<SAMPLE>.detected_virus.assembly_summary.tsv`

    * Per-assembly summary table.

    * Aggregates contig-level results at the assembly level.

!!! info "Taxonomic Profile"
    `<SAMPLE>.tax_profile.tsv`

    * Taxonomic profile table.

    * Assigns taxonomy to records based on nucleotide identity to reference. The
      consensus-to-reference identity (`consensus_ref_identity`) is used for the
      classification cutoffs when available, falling back to `avg_read_identity`.

    * Taxonomy may be reassigned via a consensus-to-reference alignment Lowest Common Ancestor; rows
      where this occurred are flagged with `adj_taxonomy`.

    * Includes a `dropped_read_count` column: reads that aligned in the initial mapping but not in the final
      mapping, counted at genus level (default) or species level (`--dropped-read-rank`).

    * See `--species-threshold` (default 0.90)

    * See `--subspecies-threshold` (default 0.95)

!!! info "Coverage Windows"
    `<SAMPLE>.virus_coverage_windows.tsv`

    * Coverage in fixed windows across each reference contig.
    
    * Useful for visualizing coverage profiles and drops/gaps.

## Notes
- Temporary/intermediate files are written under `<OUTPUT_DIR>/<SAMPLE>_temp/` (unless you set `--temp`).
  These include aligned .bam files,read-sharing comparisons, clustering summaries, coverm-like tables, and read ANI per contig.
  They will be removed automatically unless you run with `--keep`.

## Column reference for main tables

### *SAMPLE*.detected_virus.info.tsv

| Column | Type | Description |
|---|---|---|
| sample_ID | string | Sample name provided via `--sample`. |
| Name | string | Virus name from database metadata. |
| description | string | Reference sequence description. |
| Length | int | Reference contig length (bp). |
| Segment | string | Segment identifier (if applicable). |
| Accession | string | Reference contig accession ID. |
| Assembly | string | Assembly name the contig belongs to. |
| Asm_length | int | Total assembly length (bp). |
| kingdom | string | Taxonomic rank. |
| phylum | string | Taxonomic rank. |
| tclass | string | Taxonomic class (named `tclass` to avoid keyword collision). |
| order | string | Taxonomic rank. |
| family | string | Taxonomic rank. |
| genus | string | Taxonomic rank. |
| species | string | Taxonomic rank. |
| subspecies | string | Taxonomic rank. |
| adj_taxonomy | bool | True when taxonomy was reassigned via the consensus-to-reference alignment LCA. When true, `Name` is suffixed with `[tax adj: <finest taxon>]`. |
| RPKMF | float | Reads per kilobase per million filtered reads: `(read_count/(Length/1000)) / (filtered_reads_in_sample/1e6)`. |
| read_count | int | Number of reads aligned to the contig. |
| covered_bases | int | Number of bases with coverage > 0 on the contig. |
| mean_coverage | float | Mean read depth across the contig. |
| avg_read_identity | float | Average per-read alignment identity for the contig. |
| consensus_ref_identity | float | Identity of the sample consensus to the best-matching reference assembly. Null when no consensus alignment is available. |
| Pi | float | Average nucleotide diversity across covered positions. |
| filtered_reads_in_sample | int | Total filtered reads used for normalization. |

### *SAMPLE*.detected_virus.assembly_summary.tsv

| Column | Type | Description |
|---|---|---|
| sample_ID | string | Sample name provided via `--sample`. |
| filtered_reads_in_sample | int | Total filtered reads used for normalization. |
| Assembly | string | Assembly name. |
| Asm_length | int | Total assembly length (bp). |
| kingdom | string | Taxonomic rank. |
| phylum | string | Taxonomic rank. |
| tclass | string | Taxonomic class (named `tclass` to avoid keyword collision). |
| order | string | Taxonomic rank. |
| family | string | Taxonomic rank. |
| genus | string | Taxonomic rank. |
| species | string | Taxonomic rank. |
| subspecies | string | Taxonomic rank. |
| adj_taxonomy | bool | True when taxonomy was reassigned via the consensus-to-reference alignment LCA. |
| read_count | int | Number of reads aligned across contigs in the assembly. |
| covered_bases | int | Number of bases with coverage > 0 across contigs in the assembly. |
| avg_read_identity | float | Mean read identity across contigs in the assembly. |
| consensus_ref_identity | float | Identity of the assembly consensus to the best-matching reference assembly. Null when unavailable. |
| Accession | string | Comma-separated list of accessions included. |
| Segment | string | Comma-separated list of segments included. |
| RPKMF | float | Assembly-level RPKMF using `Asm_length`. |

### *SAMPLE*.virus_coverage_windows.tsv

| Column | Type | Description |
|---|---|---|
| Accession | string | Reference accession ID. |
| window_index | int | Window index (0–99). |
| window_start | int | 0-based start coordinate (inclusive). |
| window_end | int | 0-based end coordinate (exclusive). |
| average_coverage | float | Mean read depth across the window. |

### *SAMPLE*.tax_profile.tsv

| Column | Type | Description |
|---|---|---|
| sample_ID | string | Sample name provided via `--sample`. |
| filtered_reads_in_sample | int | Total filtered reads used for normalization. |
| kingdom | string | Taxonomic rank. |
| phylum | string | Taxonomic rank. |
| tclass | string | Taxonomic class (named `tclass` to avoid keyword collision). |
| order | string | Taxonomic rank. |
| family | string | Taxonomic rank. |
| genus | string | Taxonomic rank. |
| species | string | Species classification; may be `s__unclassified <genus>` when the effective identity < `--species-threshold`. |
| subspecies | string | Subspecies classification; may be `t__unclassified <species>` when the effective identity < `--subspecies-threshold`. |
| read_count | int | Sum of reads aligned to assemblies contributing to this taxon. |
| RPKMF | float | Sum of RPKMF across assemblies in this taxon. |
| avg_read_identity | float | Mean read identity across assemblies in this taxon. |
| consensus_ref_identity | float | Mean consensus-to-reference identity across assemblies in this taxon. Used (when available) in place of `avg_read_identity` for the species/subspecies cutoffs. |
| assembly_list | string | Comma-separated list of assemblies contributing to this row. |
| dropped_read_count | int | Reads (R1 and R2 counted separately, as in `read_count`) that aligned in the initial mapping but not in the final mapping, e.g. because the reference they aligned to was merged into another reference during clustering. Counted at genus level by default, or species level with `--dropped-read-rank species` (see below). Not included in `read_count`, `RPKMF` or the identity columns. |

Dropped reads are assigned the taxon of their best initial alignment(s) (highest alignment score, ties included),
using the database lineage, at the rank set by `--dropped-read-rank` (`genus` by default, or `species`). If tied
alignments disagree at that rank, the read is assigned to the lowest rank they share, with lower ranks named
`unclassified_<shared taxon>`. No identity cutoff is applied beyond the read alignment filters, so species-level
counts rest on single read alignments and are less reliable than genus-level counts.

Ranks below the counting rank are filled with the labels used for assemblies below the identity cutoffs. Genus-level
counts are placed on the row with species `s__unclassified_<genus>` and subspecies `t__unclassified_<genus>`;
species-level counts are placed on the row with the species and subspecies `t__unclassified_<species>`. These rows
can also hold assemblies that fell below the identity cutoffs, so use `dropped_read_count` and `read_count`
separately. If a taxon has dropped reads but no detected genome, a row is added with `read_count` 0 and an empty
`assembly_list`. The counts are also written to `<SAMPLE>.dropped_read_counts.tsv` in the temporary directory
(kept with `--keep True`). Tables made with different `--dropped-read-rank` values are not combined by
`summarize_esv_runs`.