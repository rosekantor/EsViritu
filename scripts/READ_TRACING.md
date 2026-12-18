# Read tracing

Scripts for following reads through EsViritu's iterative clustering and remapping, and for
viewing where reads moved or were lost.

| File | Purpose |
|---|---|
| `trace_reads.py` | Classifies every read pair by what happened to it between the initial and final mapping; writes summary tables and network tables. |
| `make_network_html.py` | Builds an interactive HTML network viewer from the `trace_reads.py` tables. |
| `network_viewer_template.html` | The page template filled in by `make_network_html.py`. Keep it next to that script. |

These scripts are not part of the installed `EsViritu` package. Run them from a clone of the repository.

## Why

EsViritu maps reads to the whole database, clusters references that share reads (assembly level, two
rounds), and remaps reads to the surviving exemplars. The final tables come from the last mapping. A read
that aligned in the first mapping can therefore be:

- kept on the same assembly,
- moved to the exemplar its assembly was merged into,
- moved to some other assembly, or
- dropped, with no alignment in the final mapping.

Read tracing reports which of these happened, per read pair and in summary, and how they relate to taxonomy.

## Requirements

- An EsViritu run made with `--keep True`, so the intermediate files exist.
- `samtools` on `PATH` (or `--samtools /path/to/samtools`).
- Python 3 with `pandas` and `numpy`.
- The database metadata table used for the run (`virus_pathogen_database.all_metadata.tsv`, with the
  columns `Accession`, `Assembly` and the taxonomy ranks).
- Internet access when you open the HTML (Cytoscape.js is loaded from cdnjs; see below).

## Usage

1. Run EsViritu with `--keep True` and note the sample name (`-s`) and output directory. The intermediates
   are in `<out>/<SAMPLE>_temp/`.

2. Trace the reads:

   ```bash
   python scripts/trace_reads.py \
     --intermediates <out>/<SAMPLE>_temp \
     --sample <SAMPLE> \
     --metadata /path/to/virus_pathogen_database.all_metadata.tsv \
     --outdir trace
   ```

   Use `--read-share-threshold` if the run did not use the default 0.33; it only changes which
   read-sharing edges are flagged as above threshold.

3. Build the viewer:

   ```bash
   python scripts/make_network_html.py --tracedir trace --sample <SAMPLE>
   ```

   This writes `trace/<SAMPLE>.network.html`, which has one tab each for the reassigned, dropped and added
   reads. To see every assembly and read flow instead, split by taxon:

   ```bash
   python scripts/make_network_html.py --tracedir trace --sample <SAMPLE> --split-by family
   ```

   `--split-by` accepts `family`, `order` or `phylum` and writes `<SAMPLE>.network_by_<rank>.html`. These
   pages are large (about 10 MB for a sample with many assemblies).

### Input files read from the intermediates directory

All are named `<SAMPLE>.<suffix>`:

- `initial.filt.bam`, `second.filt.bam`, `third.filt.bam`: the filtered BAMs of each mapping. Use the
  unsorted ones, not `*.sorted.bam`: the tracer relies on all records of a read being adjacent.
- `initial_read_comp_clust.tsv`, `second_read_comp_clust.tsv`: assembly to exemplar, for each clustering round.
- `initial_read_comp_compare.tsv`: pairwise read sharing between assemblies.

## How reads are counted and assigned

- **Unit of counting: the read pair.** Reads are tracked by query name, so R1 and R2 of a pair are one
  read here. This differs from EsViritu's `read_count`, which counts R1 and R2 separately. A pair counts as
  dropped only if neither of its reads is in the final mapping. A pair with one read kept and one lost is
  kept, so numbers here are not directly comparable to per-read counts in the EsViritu tables.
- **Unit of comparison: the assembly**, which is what EsViritu clusters, not the accession.
- **Best assembly of a read pair:** the assembly holding the primary alignment(s), scored by the summed
  alignment score (AS). For a pair whose reads have primary alignments in different assemblies, each
  assembly is scored by its own read's AS, so the higher-scoring read decides.
- **Ties** are kept as a set, so minimap2's arbitrary pick among equal hits is not reported as a reassignment.
- If no primary record passed EsViritu's alignment filters but a secondary did, the best-scoring record of
  any kind is used (counted as `no_primary_record` in the messages printed to the terminal).
- Only the three BAMs and the cluster tables are used; nothing is re-aligned.

## Statuses

Every read pair has one status and substatus (`per_read.tsv.gz`, summarised in `status_summary.tsv`).

| Status | Meaning |
|---|---|
| `kept` | Same assembly (`same_assembly`), or the initial best assembly was merged into the exemplar the pair ends on (`collapsed_to_exemplar`). |
| `reassigned_forced` | No initial-best assembly survived into the final reference set, and the pair ended on something other than its lineage exemplar. Substatus says whether the final assembly was among the pair's initial hits. |
| `reassigned_other` | An initial-best assembly survived in the final set, but the pair's final best is a different assembly. |
| `dropped` | In the initial BAM, absent from the final BAM. Substatus: `after_round1` or `after_round2` (the last BAM it appears in is the first or second), then `best_collapsed` (every initial-best assembly was merged away) or `best_survived`. |
| `added` | Absent from the initial BAM, present in the final BAM. |
| `transient_added` | Absent from the initial and final BAMs, present only in the second. |

The script warns if initial − dropped + added does not equal the final read count.

## Output files

Written to `--outdir`, named `<SAMPLE>.<name>`:

| File | Contents |
|---|---|
| `per_read.tsv.gz` | One row per read pair: status, substatus, initial and final best assembly, the exemplar the initial best merged into, number of tied assemblies at each end. |
| `status_summary.tsv` | Read pairs per status and substatus. |
| `taxonomy_summary.tsv` | Read pairs per status (`dropped`, `added`, `reassigned_*`), rank and taxon. For `added` the taxon is the final assembly's; otherwise the initial one. |
| `taxonomy_transitions.tsv` | For dropped and reassigned pairs: taxon at each rank before and after (`from_taxon`, `to_taxon`, `same_taxon`). For dropped pairs "after" is the exemplar their assembly merged into; `(no surviving exemplar)` means none exists. |
| `taxonomy_boundary_summary.tsv` | The same, reduced to how many stayed inside one taxon and how many crossed to another, per status and rank. |
| `network_nodes.tsv` | One row per assembly with at least one read in the initial or final mapping: read counts, what clustering did to it (`collapsed_round1`, `collapsed_round2`, `exemplar_final`, `not_in_final`), its exemplars and taxonomy. |
| `network_edges.tsv` | Edges of three types: `share` (read sharing in the initial mapping, as used for clustering), `collapse` (assembly merged into an exemplar, per round) and `flow` (initial best to final best, weighted by read pairs). `ADDED` and `LOST` stand in for the missing end of added and dropped pairs. |
| `network_{reassigned,dropped,added}_{nodes,edges}.tsv` and `.graphml` | Focused subgraphs for each category, with the exemplars of the endpoints added as context nodes. The GraphML files open in Cytoscape, Gephi and similar tools. |
| `network.html`, `network_by_<rank>.html` | The interactive viewers, with the data embedded. |

## The viewer

Each tab is one graph. Nodes are assemblies; the controls let you colour and size nodes by taxonomy or read
counts, set a minimum number of read pairs on flow edges, show or hide context nodes and the `LOST`/`ADDED`
node, search by assembly or taxon name, and click a node for its details. A red halo marks assemblies that
lost read pairs (wider means more).

`network.html` has one tab each for reassigned, dropped and added read pairs. The example below is the
Reassigned tab for a wastewater sample, with nodes coloured by family. Squares are assemblies in the final
reference set, circles are assemblies that were merged into an exemplar, and orange lines are read pairs
that moved to a different assembly. In this sample the clusters are mostly rotavirus, parechovirus,
astrovirus, tombusvirus and tobamovirus assemblies.

![Reassigned tab of network.html, nodes coloured by family](images/example_network.png)

The `--split-by` pages show every assembly of one taxon at a time, chosen from the menu at top right. The
example below is Coronaviridae in `network_by_family.html`, coloured by genus. Each cluster is a final
exemplar (square) with the assemblies merged into it (circles, dashed lines). A red halo marks the one
assembly that lost a read pair.

![Coronaviridae in network_by_family.html, nodes coloured by genus](images/example_network_by_family.png)

The data is embedded in each page. Cytoscape.js is loaded from cdnjs when the page opens (version pinned in
the template), so the pages need internet access. Saving the page for offline use would require
embedding that library.

## Reading the results

- Most read pairs are `kept`. The interesting categories are `dropped`, `reassigned_*` and `added`.
- For `dropped` pairs, `taxonomy_boundary_summary.tsv` compares the taxon of the dropped pair's initial best
  assembly with the taxon of the exemplar that assembly was merged into. If they match at a rank, the taxon
  is still represented in the final result at that rank. In the example sample below, 24,766 of the 25,360
  dropped pairs share a genus with their exemplar, 594 do not, and all share a family.
- Example `status_summary.tsv` (one wastewater sample): 1,709,255 kept, 25,360 dropped (1.46%),
  1,992 `reassigned_forced`, 10 `reassigned_other`, 27 `added`.

## Limitations

- Counts are per read pair; see above. A pair with one read lost and the other kept is `kept`, so it is
  not visible as a loss here.
- The intermediates must come from the same run as the final output.
