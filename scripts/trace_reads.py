#!/usr/bin/env python3
"""
trace_reads.py - follow individual reads through EsViritu's iterative
clustering/remapping, using the intermediate files EsViritu leaves in its temp
directory (run with --keep).

Inputs (all in --intermediates, named <sample>.<suffix>):
    initial.filt.bam, second.filt.bam, third.filt.bam   read-grouped (unsorted) BAMs
    initial_read_comp_clust.tsv, second_read_comp_clust.tsv   assembly -> exemplar, per round
    initial_read_comp_compare.tsv                       pairwise assembly read sharing
plus the EsViritu database metadata TSV (Accession, Assembly, taxonomy ranks).

The unit of analysis is the ASSEMBLY (what EsViritu clusters), not the accession.

The unit of counting is the READ PAIR, identified by its query name (R1 and R2
share one name). All counts in the outputs, including the columns named
"read" and "n_reads", are read pairs, not individual reads (R1 or R2), so they
are not comparable to EsViritu's read_count, which counts R1 and R2 separately.
A read pair is dropped only if neither R1 nor R2 is in the final BAM.

Per read pair we record the assemblies hit at each stage and the "best"
assembly: the assembly holding the primary alignment(s), scored by summed
alignment score (AS). Ties are kept as a set, so minimap2's arbitrary choice
among tied hits is not reported as a reassignment. If R1 and R2 of a pair have
primary alignments in different assemblies, each assembly is scored by the AS of
its own read, so the higher-scoring read decides.

Pipeline stages, and the file each one leaves:
    initial BAM  : reads mapped to the full database
    (cluster round 1: initial_read_comp_clust.tsv -> _clustered_refs.fasta)
    second BAM   : reads remapped to the round-1 exemplars
    (cluster round 2: second_read_comp_clust.tsv  -> _second_clustered_refs.fasta)
    third BAM    : reads remapped to the round-2 exemplars = EsViritu's final result

Statuses
    kept                 same assembly, or initial best collapsed into the exemplar the read ends on
    reassigned_forced    no initial-best assembly survived into the final reference set,
                         and the read ended on some other assembly than its lineage exemplar
    reassigned_other     an initial-best assembly survived in the final reference set,
                         but the read's final best is a different assembly
    dropped              in the initial BAM, absent from the final (third) BAM
    added                absent from the initial BAM, present in the final BAM
    transient_added      absent from initial and final, present only in the second BAM

Only samtools (on PATH or --samtools) and pandas/numpy are needed.
"""
import argparse
import os
import subprocess
import sys
from collections import Counter, defaultdict
from xml.sax.saxutils import escape, quoteattr

import numpy as np
import pandas as pd

# taxonomy columns of the EsViritu metadata table, coarse -> fine
RANKS = ["kingdom", "phylum", "tclass", "order", "family", "genus", "species", "subspecies"]


# ==========================================================================
# 1. BAM streaming: reads -> best assembly / all assemblies hit
# ==========================================================================
def stream_bam(bam, samtools, contig_to_asm, asm_idx, asm_names):
    """
    One pass over a read-grouped BAM (all records of a read adjacent, as in the
    unsorted minimap2 output that EsViritu writes).

    Assemblies are numbered on first sight; asm_idx / asm_names are shared
    across the three BAMs so an assembly has the same index in every stage.

    Returns (best, hits, asm_read_counts, qc)
        best[read]  -> tuple of assembly indices tied for best (sorted)
        hits[read]  -> tuple of all assembly indices the read aligns to (sorted)
        asm_read_counts[ai] -> number of reads with any alignment to assembly ai
        qc          -> Counter of data-quality tallies
    """
    best, hits = {}, {}
    asm_reads = Counter()
    qc = Counter()
    # -F 4: skip unmapped records (the filtered BAM should have none anyway)
    proc = subprocess.Popen([samtools, "view", "-F", "4", bam],
                            stdout=subprocess.PIPE, text=True, bufsize=1 << 20)

    # per-read-pair accumulators, reset whenever the query name changes
    cur = None                   # name of the read being accumulated
    prim = defaultdict(int)      # assembly -> summed AS over primary records
    anyscore = defaultdict(int)  # assembly -> max AS over any record (fallback)
    allhits = set()              # every assembly with at least one record

    def flush():
        """Finish the current read: choose its best assembly(ies) and store it."""
        if cur is None or not allhits:
            return
        if prim:
            top = max(prim.values())
            b = tuple(sorted(a for a, s in prim.items() if s == top))
        else:
            # the primary record failed EsViritu's alignment filters but a secondary
            # passed: fall back to the best-scoring record of any kind
            qc["no_primary_record"] += 1
            top = max(anyscore.values())
            b = tuple(sorted(a for a, s in anyscore.items() if s == top))
        if len(b) > 1:
            qc["tied_best"] += 1
        best[cur] = b
        hits[cur] = tuple(sorted(allhits))
        for a in allhits:
            asm_reads[a] += 1

    for line in proc.stdout:
        # QNAME FLAG RNAME ... then everything from column 12 on is optional tags
        f = line.split("\t", 11)
        name, flag, rname = f[0], int(f[1]), f[2]
        asm = contig_to_asm.get(rname)
        if asm is None:  # contig not in the metadata table: cannot assign an assembly
            qc["records_contig_not_in_metadata"] += 1
            continue
        ai = asm_idx.get(asm)
        if ai is None:
            ai = asm_idx[asm] = len(asm_names)
            asm_names.append(asm)
        if name != cur:  # new read: store the previous one and reset
            flush()
            cur = name
            prim.clear()
            anyscore.clear()
            allhits.clear()
        # alignment score (AS tag) of this record; 0 if absent
        score = 0
        if len(f) > 11:
            for t in f[11].split("\t"):
                if t.startswith("AS:i:"):
                    score = int(t[5:])
                    break
        allhits.add(ai)
        if score > anyscore.get(ai, -1):
            anyscore[ai] = score
        # primary = neither secondary (256) nor supplementary (2048)
        if not flag & (256 | 2048):
            prim[ai] += score
    flush()  # last read
    if proc.wait() != 0:
        sys.exit(f"samtools view failed on {bam}")
    qc["reads"] = len(best)
    return best, hits, asm_reads, qc


# ==========================================================================
# 2. cluster tables
# ==========================================================================
def read_clust(path):
    """Read an EsViritu *_read_comp_clust.tsv; returns {assembly: its exemplar} (exemplars map to themselves)."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    return dict(zip(df["assembly"], df["exemplar"]))


# ==========================================================================
# 3. GraphML writer (no networkx dependency)
# ==========================================================================
def write_graphml(path, nodes, edges):
    """
    nodes: DataFrame with an 'id' column plus attribute columns.
    edges: DataFrame with 'source', 'target' plus attribute columns.
    Edges with edge_type == 'share' are written undirected.
    """
    def keydefs(df, domain, skip):
        """GraphML <key> declarations: (column, graphml type, 'node'|'edge')."""
        out = []
        for c in df.columns:
            if c in skip:
                continue
            t = df[c].dtype
            gt = "long" if pd.api.types.is_integer_dtype(t) else \
                 "double" if pd.api.types.is_float_dtype(t) else \
                 "boolean" if pd.api.types.is_bool_dtype(t) else "string"
            out.append((c, gt, domain))
        return out

    def val(v):
        # GraphML booleans are lowercase
        return "true" if v is True or v is np.True_ else "false" if v is False or v is np.False_ else str(v)

    nk = keydefs(nodes, "node", {"id"})
    ek = keydefs(edges, "edge", {"source", "target"})
    with open(path, "w") as fh:
        fh.write('<?xml version="1.0" encoding="UTF-8"?>\n'
                 '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n')
        for c, gt, dom in nk + ek:
            fh.write(f'<key id="{dom[0]}_{c}" for="{dom}" attr.name="{c}" attr.type="{gt}"/>\n')
        fh.write('<graph edgedefault="directed">\n')
        for r in nodes.to_dict("records"):
            fh.write(f'<node id={quoteattr(str(r["id"]))}>')
            for c, _, _ in nk:
                v = r[c]
                if pd.notna(v):
                    fh.write(f'<data key="n_{c}">{escape(val(v))}</data>')
            fh.write("</node>\n")
        for r in edges.to_dict("records"):
            directed = ' directed="false"' if r.get("edge_type") == "share" else ""
            fh.write(f'<edge source={quoteattr(str(r["source"]))} target={quoteattr(str(r["target"]))}{directed}>')
            for c, _, _ in ek:
                v = r[c]
                if pd.notna(v):
                    fh.write(f'<data key="e_{c}">{escape(val(v))}</data>')
            fh.write("</edge>\n")
        fh.write("</graph>\n</graphml>\n")


# ==========================================================================
def main():
    # ---------------------------------------------------------------- arguments
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--intermediates", required=True, help="EsViritu temp dir (run with --keep)")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--metadata", required=True, help="DB all_metadata.tsv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--read-share-threshold", type=float, default=0.33,
                    help="threshold used in the run; flags read-sharing edges (default 0.33)")
    ap.add_argument("--samtools", default="samtools")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    p = lambda suffix: os.path.join(a.intermediates, f"{a.sample}.{suffix}")  # intermediate file path
    out = lambda suffix: os.path.join(a.outdir, f"{a.sample}.{suffix}")        # output file path

    # ------------------------------------------------------------- metadata
    # accession (BAM contig) -> assembly, and assembly -> taxonomy
    meta = pd.read_csv(a.metadata, sep="\t", dtype=str, usecols=["Accession", "Assembly"] + RANKS)
    contig_to_asm = dict(zip(meta["Accession"], meta["Assembly"]))
    tax = meta.drop_duplicates("Assembly").set_index("Assembly")[RANKS]

    # ---------------------------------------- stream the three BAMs once each
    asm_idx, asm_names = {}, []   # assembly name <-> integer index, shared by all stages
    stages = {}
    for st in ("initial", "second", "third"):
        print(f"[{st}] streaming {p(st + '.filt.bam')}", file=sys.stderr)
        best, hits, counts, qc = stream_bam(p(st + ".filt.bam"), a.samtools, contig_to_asm, asm_idx, asm_names)
        stages[st] = dict(best=best, hits=hits, counts=counts)
        print(f"[{st}] reads={qc['reads']:,} assemblies={len(counts):,} tied_best={qc['tied_best']:,} "
              f"no_primary={qc['no_primary_record']:,} "
              f"records_not_in_metadata={qc['records_contig_not_in_metadata']:,}", file=sys.stderr)
    I, S, T = stages["initial"], stages["second"], stages["third"]

    # ------------------------------------------------------------- lineage
    # r1/r2: assembly -> exemplar it was clustered into in round 1 / round 2.
    # The round-2 exemplars are exactly the final reference set.
    r1 = read_clust(p("initial_read_comp_clust.tsv"))
    r2 = read_clust(p("second_read_comp_clust.tsv"))
    final_set = set(r2.values())

    # lin_idx[assembly index] -> index of the final exemplar it collapses into,
    # following round 1 then round 2; None if the round-1 exemplar got no reads
    # in round 2 (so it is not in the final set and neither are its members)
    lin_idx = {}
    for name, ai in asm_idx.items():
        e = r2.get(r1.get(name))          # r1.get(...) is None for an unknown assembly
        lin_idx[ai] = asm_idx.get(e) if e is not None else None
    final_idx = {asm_idx[x] for x in final_set if x in asm_idx}

    # ------------------------------------------------- classify every read
    names = set(I["best"]) | set(S["best"]) | set(T["best"])
    rows = []
    for rd in names:
        ib, sb, tb = I["best"].get(rd), S["best"].get(rd), T["best"].get(rd)  # None = read absent from that BAM
        rep_i = rep_f = None   # representative initial / final assembly for flow edges
        if ib is not None and tb is None:
            # in the initial mapping but gone from the final one
            status = "dropped"
            sub = ("after_round1" if sb is None else "after_round2") + \
                  ("|best_collapsed" if not (set(ib) & final_idx) else "|best_survived")
        elif ib is None and tb is not None:
            # appears only after clustering; first_seen_round1 = already in the second BAM
            status = "added"
            sub = "first_seen_round1" if sb is not None else "first_seen_round2"
        elif ib is None and tb is None:
            status, sub = "transient_added", ""   # only the second BAM has it
        else:
            # present initially and finally: did the best assembly change, and why?
            # L = final exemplars that the initial best assemblies collapsed into
            L = {lin_idx[x] for x in ib if lin_idx.get(x) is not None}
            same = set(tb) & set(ib)
            moved = set(tb) & L
            if same:
                status, sub = "kept", "same_assembly"
                rep_i = rep_f = min(same)
            elif moved:
                status, sub = "kept", "collapsed_to_exemplar"
                rep_f = min(moved)
                rep_i = min(x for x in ib if lin_idx.get(x) == rep_f)
            elif not (set(ib) & final_idx):
                # every initial-best assembly was removed, and the read did not follow
                # the cluster to its exemplar: it was forced onto something else
                status = "reassigned_forced"
                sub = "final_best_was_initial_hit" if set(tb) & set(I["hits"][rd]) else "final_best_not_initial_hit"
            else:
                # an initial-best assembly is still in the final set but lost the read anyway
                status = "reassigned_other"
                sub = "initial_best_still_hit" if set(ib) & set(T["hits"][rd]) else "initial_best_not_hit"
        # unless a tie-aware representative was chosen above, use the first of the tied set
        if rep_i is None:
            rep_i = ib[0] if ib else -1
        if rep_f is None:
            rep_f = tb[0] if tb else -1
        rows.append((rd, rep_i, len(ib) if ib else 0, rep_f, len(tb) if tb else 0, sb is not None, status, sub))

    pr = pd.DataFrame(rows, columns=["read", "ib", "n_tied_initial", "fb", "n_tied_final", "in_second",
                                     "status", "substatus"])
    # sanity: the final read set must equal initial - dropped + added (+ nothing else)
    n_d, n_a = (pr["status"] == "dropped").sum(), (pr["status"] == "added").sum()
    if len(I["best"]) - n_d + n_a != len(T["best"]):
        print("WARNING: read counts do not reconcile (initial - dropped + added != final)", file=sys.stderr)

    # ---------------------------------------------- per-read output table
    nm = np.array(asm_names + [""], dtype=object)   # index -1 (absent) picks the trailing ""
    pr["initial_best"] = nm[pr["ib"].to_numpy()]
    pr["final_best"] = nm[pr["fb"].to_numpy()]
    pr["initial_best_lineage_exemplar"] = [
        (asm_names[lin_idx[i]] if lin_idx.get(i) is not None else "") if i >= 0 else "" for i in pr["ib"]]
    pr["in_initial"] = pr["ib"] >= 0
    pr["in_third"] = pr["fb"] >= 0
    pr.drop(columns=["ib", "fb"]).sort_values("read") \
      .to_csv(out("per_read.tsv.gz"), sep="\t", index=False)

    # ------------------------------------------------------ status summary
    summ = pr.groupby(["status", "substatus"]).size().rename("n_reads").reset_index()
    summ["fraction_of_all"] = summ["n_reads"] / len(pr)
    summ.to_csv(out("status_summary.tsv"), sep="\t", index=False)
    print("\n" + summ.to_string(index=False), file=sys.stderr)

    # -------------------------------------------------- taxonomy breakdowns
    def taxon_of(asm_series):
        """Taxonomy rows for a Series of assembly names ('' -> all-NaN row), index reset to 0..n-1."""
        return tax.reindex(asm_series.values).reset_index(drop=True)

    tx_rows, tr_rows = [], []
    for status in ("dropped", "added", "reassigned_forced", "reassigned_other"):
        sdf = pr[pr["status"] == status]
        if sdf.empty:
            continue
        # taxon the read "came from": its initial best; for added reads (no initial hit) the final best
        ref_col = "final_best" if status == "added" else "initial_best"
        ref_tax = taxon_of(sdf[ref_col])
        # taxon it "went to", to test whether the move crossed a taxonomic boundary:
        # dropped -> the exemplar its assembly collapsed into; reassigned -> its new best
        other = {"dropped": sdf["initial_best_lineage_exemplar"],
                 "reassigned_forced": sdf["final_best"],
                 "reassigned_other": sdf["final_best"]}.get(status)
        oth_tax = taxon_of(other) if other is not None else None
        for rk in RANKS:
            # reads per taxon at this rank
            for taxon, n in ref_tax[rk].fillna("unassigned").value_counts().items():
                tx_rows.append((status, rk, taxon, n))
            if oth_tax is not None:
                valid = other.values != ""     # '' = no destination (no surviving exemplar)
                src = ref_tax[rk].fillna("unassigned").values[valid]
                dst = oth_tax[rk].fillna("unassigned").values[valid]
                for (s_, d_), n in Counter(zip(src, dst)).items():
                    tr_rows.append((status, rk, s_, d_, n, s_ == d_))
                if status == "dropped":
                    tr_rows.append((status, rk, "(no surviving exemplar)", "", int((~valid).sum()), False))
    pd.DataFrame(tx_rows, columns=["status", "rank", "taxon", "n_reads"]) \
        .sort_values(["status", "rank", "n_reads"], ascending=[True, True, False]) \
        .to_csv(out("taxonomy_summary.tsv"), sep="\t", index=False)
    tr = pd.DataFrame(tr_rows, columns=["status", "rank", "from_taxon", "to_taxon", "n_reads", "same_taxon"])
    tr.to_csv(out("taxonomy_transitions.tsv"), sep="\t", index=False)
    # per status and rank: reads that stayed within one taxon vs crossed to another
    tr[tr["to_taxon"] != ""].groupby(["status", "rank", "same_taxon"])["n_reads"].sum().reset_index() \
        .to_csv(out("taxonomy_boundary_summary.tsv"), sep="\t", index=False)

    # ----------------------------------------------------- network: nodes
    # ni / nt: reads with ANY alignment (primary or not) to each assembly, initial / final BAM
    ni, nt = I["counts"], T["counts"]
    all_asm = sorted(set(ni) | set(nt))   # assemblies with >= 1 read initially or finally
    collapsed_r1 = {x for x, e in r1.items() if x != e}
    collapsed_r2 = {x for x, e in r2.items() if x != e}

    # flow table: reads grouped by (initial best -> final best); pseudo-nodes ADDED / LOST
    # stand in for the missing end of added / dropped reads
    flow = pr[pr["status"].isin(["kept", "reassigned_forced", "reassigned_other", "dropped", "added"])]
    fl = flow.assign(src=np.where(flow["initial_best"] == "", "ADDED", flow["initial_best"]),
                     dst=np.where(flow["final_best"] == "", "LOST", flow["final_best"])) \
             .groupby(["src", "dst", "status", "substatus"]).size().rename("n_reads").reset_index()

    def status_of(asm):
        """What clustering did to this assembly."""
        if asm in collapsed_r1:
            return "collapsed_round1"
        if asm in collapsed_r2:
            return "collapsed_round2"
        return "exemplar_final" if asm in final_set else "not_in_final"

    node_rows = []
    for ai in all_asm:
        asm = asm_names[ai]
        t = tax.loc[asm]
        node_rows.append(dict(id=asm, initial_reads=ni.get(ai, 0), final_reads=nt.get(ai, 0),
                              status=status_of(asm),
                              r1_exemplar=r1.get(asm, ""), r2_exemplar=r2.get(r1.get(asm, ""), ""),
                              **{rk: t[rk] for rk in RANKS}))
    nodes = pd.DataFrame(node_rows)
    nodes.to_csv(out("network_nodes.tsv"), sep="\t", index=False)

    # ----------------------------------------------------- network: edges
    # (a) read sharing in the initial mapping (what clustering used); undirected pairs.
    #     share_of_min = shared reads / reads of the smaller assembly, as in EsViritu
    cmp_df = pd.read_csv(p("initial_read_comp_compare.tsv"), sep="\t")
    cmp_df = cmp_df[cmp_df["assembly_a"] != cmp_df["assembly_b"]].copy()   # drop self rows
    cmp_df["share_of_min"] = cmp_df["n_shared_reads"] / cmp_df[["total_reads_a", "total_reads_b"]].min(axis=1)
    sh = pd.DataFrame(dict(source=cmp_df["assembly_a"], target=cmp_df["assembly_b"], edge_type="share",
                           n_reads=cmp_df["n_shared_reads"], weight=cmp_df["share_of_min"],
                           above_threshold=cmp_df["share_of_min"] >= a.read_share_threshold, detail=""))
    # (b) cluster membership: collapsed assembly -> exemplar, per round
    cl = pd.DataFrame([dict(source=m, target=e, edge_type="collapse", n_reads=np.nan, weight=np.nan,
                            above_threshold=True, detail=rnd)
                       for rnd, d in (("round1", r1), ("round2", r2)) for m, e in d.items() if m != e])
    # (c) read flow: initial best -> final best, weighted by number of reads
    fe = pd.DataFrame(dict(source=fl["src"], target=fl["dst"], edge_type="flow", n_reads=fl["n_reads"],
                           weight=fl["n_reads"].astype(float), above_threshold=True,
                           detail=fl["status"] + ":" + fl["substatus"]))
    edges = pd.concat([sh, cl, fe], ignore_index=True)
    edges.to_csv(out("network_edges.tsv"), sep="\t", index=False)

    # ------------------------------------- network: three focused subgraphs
    # reassigned / dropped / added. Each graph holds the assemblies at either end of the
    # relevant read flows ("endpoint" nodes) plus "context" nodes (the round-1/2 exemplars
    # those endpoints collapsed into) so the cluster structure is visible. Edges: this
    # status's flow edges, collapse edges, and above-threshold share edges among the
    # graph's own nodes. LOST / ADDED are pseudo-nodes for reads leaving / entering.
    node_ids = set(nodes["id"])
    subgraphs = {"reassigned": ("reassigned_",), "dropped": ("dropped",), "added": ("added",)}
    for gname, prefixes in subgraphs.items():
        # flow edges of this category that actually move reads between different nodes
        f_edges = edges[(edges["edge_type"] == "flow") & edges["detail"].str.startswith(prefixes)]
        f_edges = f_edges[f_edges["source"] != f_edges["target"]]
        if f_edges.empty:
            print(f"[{gname}] no flow edges, skipping", file=sys.stderr)
            continue
        pseudo_ids = {"LOST", "ADDED"} & (set(f_edges["source"]) | set(f_edges["target"]))
        endpoints = (set(f_edges["source"]) | set(f_edges["target"])) - {"LOST", "ADDED"}
        # exemplars (round 1 and round 2) of the endpoints that are not endpoints themselves
        context = {e for x in endpoints for e in (r1.get(x), r2.get(r1.get(x)))
                   if e is not None and e in node_ids} - endpoints
        ids = endpoints | context | pseudo_ids

        sub_nodes = nodes[nodes["id"].isin(ids)].copy()
        sub_nodes["role"] = np.where(sub_nodes["id"].isin(endpoints), "endpoint", "context")
        # reads moved out of / into each node within this graph
        out_r = f_edges.groupby("source")["n_reads"].sum()
        in_r = f_edges.groupby("target")["n_reads"].sum()
        pseudo = pd.DataFrame(dict(id=sorted(pseudo_ids), status="pseudo", role="pseudo"))
        sub_nodes = pd.concat([sub_nodes, pseudo], ignore_index=True)
        sub_nodes["flow_reads_out"] = sub_nodes["id"].map(out_r).fillna(0).astype(int)
        sub_nodes["flow_reads_in"] = sub_nodes["id"].map(in_r).fillna(0).astype(int)

        # context edges: collapse + above-threshold sharing, between nodes in this graph
        ctx_edges = edges[
            edges["source"].isin(ids) & edges["target"].isin(ids) &
            (((edges["edge_type"] == "share") & edges["above_threshold"]) | (edges["edge_type"] == "collapse"))]
        sub_edges = pd.concat([f_edges, ctx_edges], ignore_index=True)

        pre = out(f"network_{gname}")
        sub_nodes.to_csv(pre + "_nodes.tsv", sep="\t", index=False)
        sub_edges.to_csv(pre + "_edges.tsv", sep="\t", index=False)
        write_graphml(pre + ".graphml", sub_nodes, sub_edges)
        print(f"[{gname}] {len(endpoints)} endpoint + {len(context)} context nodes, "
              f"{len(f_edges)} flow / {len(ctx_edges)} context edges, "
              f"{int(f_edges['n_reads'].sum()):,} reads", file=sys.stderr)
    print(f"\nnetwork: {len(nodes):,} assemblies total. Outputs in {a.outdir}", file=sys.stderr)


if __name__ == "__main__":
    main()
