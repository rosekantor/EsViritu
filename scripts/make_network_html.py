#!/usr/bin/env python3
"""
make_network_html.py - build one self-contained interactive HTML page from the
network_{reassigned,dropped,added}_{nodes,edges}.tsv files written by trace_reads.py.

    python make_network_html.py --tracedir <outdir of trace_reads.py> --sample <sample>

Writes <tracedir>/<sample>.network.html. The data is embedded in the page; the
only external file is Cytoscape.js, loaded (pinned version) from cdnjs when the page opens.
"""
import argparse
import functools
import json
import os
import sys

import pandas as pd

GRAPHS = ["reassigned", "dropped", "added"]
RANKS = ["kingdom", "phylum", "tclass", "order", "family", "genus", "species", "subspecies"]


@functools.lru_cache(maxsize=None)
def outcome_counts(tracedir, sample):
    """
    From the full flow table: per assembly, the number of reads whose initial best
    assembly it was (best_reads) and how many of those were dropped (dropped_reads).
    """
    e = pd.read_csv(os.path.join(tracedir, f"{sample}.network_edges.tsv"), sep="\t", dtype=str,
                    keep_default_na=False)
    e = e[e["edge_type"] == "flow"].copy()
    e["n_reads"] = pd.to_numeric(e["n_reads"]).astype(int)
    best = e[e["source"] != "ADDED"].groupby("source")["n_reads"].sum().to_dict()
    dropped = e[e["detail"].str.startswith("dropped")].groupby("source")["n_reads"].sum().to_dict()
    return best, dropped


def clean(df):
    return df.astype(object).where(df.notna(), "")


def load_graph(tracedir, sample, name):
    pre = os.path.join(tracedir, f"{sample}.network_{name}")
    if not os.path.exists(pre + "_nodes.tsv"):
        return None
    nodes = clean(pd.read_csv(pre + "_nodes.tsv", sep="\t", dtype={"id": str}))
    edges = clean(pd.read_csv(pre + "_edges.tsv", sep="\t", dtype=str))
    for r in RANKS:
        if r in nodes:
            nodes[r] = nodes[r].astype(str).str.replace(r"^[a-z]__", "", regex=True)
    best, dropped = outcome_counts(tracedir, sample)
    nodes["best_reads"] = nodes["id"].map(best).fillna(0).astype(int)
    nodes["dropped_reads"] = nodes["id"].map(dropped).fillna(0).astype(int)
    ncols = ["id", "role", "status", "initial_reads", "final_reads", "flow_reads_out", "flow_reads_in",
             "best_reads", "dropped_reads", "r1_exemplar", "r2_exemplar"] + [r for r in RANKS if r in nodes]
    for c in ("initial_reads", "final_reads", "flow_reads_out", "flow_reads_in"):
        nodes[c] = pd.to_numeric(nodes[c], errors="coerce").fillna(0).astype(int)
    edges["n_reads"] = pd.to_numeric(edges["n_reads"], errors="coerce").fillna(0).astype(int)
    edges["weight"] = pd.to_numeric(edges["weight"], errors="coerce").fillna(0).round(4)
    return dict(
        nodes=nodes[ncols].to_dict("records"),
        edges=edges[["source", "target", "edge_type", "n_reads", "weight", "detail"]].to_dict("records"),
    )


def build_split(tracedir, sample, rank):
    """
    Every assembly and read flow of the sample, one graph per taxon at `rank`
    (e.g. one per family). Uses the full network_nodes / network_edges tables.

    Per graph:
      nodes  all assemblies of that taxon with >= 1 read initially or finally
      edges  collapse edges, flow edges between different assemblies (kept /
             reassigned / dropped / added), and read-sharing edges >= threshold.
             Edges are placed by their endpoints' taxon; trace_reads.py's
             output is checked for edges that would straddle two taxa (see
             `straddling`), which are reported rather than silently dropped.
      stay_reads  reads whose initial and final best assembly are the same
                  (self flows, not drawn as edges)
    """
    pre = os.path.join(tracedir, f"{sample}.network_")
    nodes = pd.read_csv(pre + "nodes.tsv", sep="\t", dtype=str, keep_default_na=False)
    edges = pd.read_csv(pre + "edges.tsv", sep="\t", dtype=str, keep_default_na=False)
    for r in RANKS:
        nodes[r] = nodes[r].str.replace(r"^[a-z]__", "", regex=True)
    for c in ("initial_reads", "final_reads"):
        nodes[c] = pd.to_numeric(nodes[c]).astype(int)
    edges["n_reads"] = pd.to_numeric(edges["n_reads"], errors="coerce").fillna(0).astype(int)
    edges["weight"] = pd.to_numeric(edges["weight"], errors="coerce").fillna(0).round(4)

    taxon_of = dict(zip(nodes["id"], nodes[rank].replace("", "unassigned")))
    pseudo = {"LOST", "ADDED"}
    edges["tx_s"] = edges["source"].map(taxon_of)
    edges["tx_t"] = edges["target"].map(taxon_of)
    # a pseudo-node takes the taxon of the real node on the other end
    edges["tx"] = edges["tx_s"].fillna(edges["tx_t"])
    # keep: all collapse and flow edges, and read-sharing edges at or above the clustering threshold
    keep = edges["edge_type"].isin(["collapse", "flow"]) | \
        ((edges["edge_type"] == "share") & (edges["above_threshold"] == "True"))
    edges = edges[keep]
    straddling = edges[edges["tx_s"].notna() & edges["tx_t"].notna() & (edges["tx_s"] != edges["tx_t"])]
    edges = edges[~edges.index.isin(straddling.index)]
    if len(straddling):
        print(f"WARNING: {len(straddling)} edges join different {rank}s and are left out "
              f"({straddling['edge_type'].value_counts().to_dict()})", file=sys.stderr)

    # self flows (same assembly before and after) become a node attribute, not an edge
    selfflow = edges[(edges["edge_type"] == "flow") & (edges["source"] == edges["target"])]
    stay = selfflow.groupby("source")["n_reads"].sum()
    edges = edges[~edges.index.isin(selfflow.index)]

    graphs, counts = {}, {}
    for tx, nd in nodes.assign(_tx=nodes["id"].map(taxon_of)).groupby("_tx"):
        ed = edges[edges["tx"] == tx]
        nd = nd.copy()
        nd["role"] = "endpoint"
        flows = ed[ed["edge_type"] == "flow"]
        nd["flow_reads_out"] = nd["id"].map(flows.groupby("source")["n_reads"].sum()).fillna(0).astype(int)
        nd["flow_reads_in"] = nd["id"].map(flows.groupby("target")["n_reads"].sum()).fillna(0).astype(int)
        nd["stay_reads"] = nd["id"].map(stay).fillna(0).astype(int)
        best, dropped = outcome_counts(tracedir, sample)
        nd["best_reads"] = nd["id"].map(best).fillna(0).astype(int)
        nd["dropped_reads"] = nd["id"].map(dropped).fillna(0).astype(int)
        ps = sorted(pseudo & (set(ed["source"]) | set(ed["target"])))
        pn = pd.DataFrame(dict(id=ps, status="pseudo", role="pseudo"))
        pn["flow_reads_out"] = pn["id"].map(flows.groupby("source")["n_reads"].sum()).fillna(0).astype(int)
        pn["flow_reads_in"] = pn["id"].map(flows.groupby("target")["n_reads"].sum()).fillna(0).astype(int)
        nd = pd.concat([nd, pn], ignore_index=True).fillna({"status": "", "r1_exemplar": "", "r2_exemplar": ""})
        ncols = ["id", "role", "status", "initial_reads", "final_reads", "flow_reads_out", "flow_reads_in",
                 "stay_reads", "best_reads", "dropped_reads", "r1_exemplar", "r2_exemplar"] + RANKS
        nd = nd.reindex(columns=ncols)
        nd[RANKS] = nd[RANKS].fillna("")
        for c in ("initial_reads", "final_reads", "stay_reads", "best_reads", "dropped_reads"):
            nd[c] = nd[c].fillna(0).astype(int)
        n_real = len(nd) - len(ps)
        graphs[tx] = dict(
            nodes=nd.to_dict("records"),
            edges=ed[["source", "target", "edge_type", "n_reads", "weight", "detail"]].to_dict("records"),
            desc=f"All {n_real} assemblies in {rank} {tx} with at least one read pair in the initial or final mapping, "
                 f"with every collapse, read flow and read-sharing edge at or above the clustering threshold.")
        counts[tx] = n_real
    order = sorted(graphs, key=lambda k: -counts[k])
    return dict(sample=sample, ranks=RANKS, mode="split", split_rank=rank, graphs=graphs, order=order,
                title=f"Read tracing network, by {rank}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tracedir", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--split-by", choices=["family", "order", "phylum"],
                    help="instead of the reassigned/dropped/added graphs, show EVERY assembly and read "
                         "flow, one graph per taxon at this rank")
    a = ap.parse_args()
    if a.split_by:
        data = build_split(a.tracedir, a.sample, a.split_by)
        suffix = f"network_by_{a.split_by}"
    else:
        data = {"sample": a.sample, "ranks": RANKS, "graphs": {}}
        for g in GRAPHS:
            d = load_graph(a.tracedir, a.sample, g)
            if d:
                data["graphs"][g] = d
        suffix = "network"
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "network_viewer_template.html")) as fh:
        tpl = fh.read()
    blob = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    out = os.path.join(a.tracedir, f"{a.sample}.{suffix}.html")
    with open(out, "w") as fh:
        fh.write(tpl.replace("__DATA__", blob).replace("__SAMPLE__", a.sample))
    print(out)


if __name__ == "__main__":
    main()
