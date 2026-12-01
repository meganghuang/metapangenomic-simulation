"""Simulate a synthetic bacterial species.

An ancestral genome made of discrete blocks ("genes") is evolved down a random
bifurcating tree.  Along every branch the simulator applies nucleotide
substitutions, short indels inside blocks, loss of accessory blocks, and gain of
accessory blocks from a pool (a stand-in for horizontal transfer).  Core blocks
are never lost.  The true tree and the true block content of every strain are
returned, so downstream reconstructions can be scored against them.
"""
from __future__ import annotations
import numpy as np

BASES = np.array([65, 67, 71, 84], dtype=np.uint8)  # A C G T


def random_seq(rng, n):
    return BASES[rng.integers(0, 4, n)]


def substitute(rng, seq, p):
    if p <= 0 or len(seq) == 0:
        return seq
    k = rng.binomial(len(seq), p)
    if k == 0:
        return seq
    idx = rng.choice(len(seq), k, replace=False)
    out = seq.copy()
    out[idx] = BASES[rng.integers(0, 4, k)]
    return out


def indels(rng, seq, rate):
    out = seq
    for _ in range(rng.poisson(rate)):
        if len(out) < 120:
            break
        L = int(rng.integers(3, 16))
        pos = int(rng.integers(0, len(out) - L))
        if rng.random() < 0.5:
            out = np.concatenate([out[:pos], out[pos + L:]])
        else:
            out = np.concatenate([out[:pos], random_seq(rng, L), out[pos:]])
    return out


def random_tree(rng, labels, depth):
    """Random bifurcating ULTRAMETRIC topology: every tip sits `depth`
    substitutions-per-site from the root, so total divergence does not grow
    with the number of strains (a species stays a species as it is sampled
    more densely)."""
    labels = list(labels)
    rng.shuffle(labels)

    def rec(ls, h):
        if len(ls) == 1:
            return {"leaf": ls[0]}
        k = int(rng.integers(1, len(ls)))
        kids = []
        for part in (ls[:k], ls[k:]):
            hc = 0.0 if len(part) == 1 else h * float(rng.uniform(0.35, 0.85))
            kids.append((rec(part, hc), h - hc))
        return {"children": kids}
    return rec(labels, depth)


def to_newick(node):
    if "leaf" in node:
        return node["leaf"]
    parts = [f"{to_newick(c)}:{b:.6f}" for c, b in node["children"]]
    return "(" + ",".join(parts) + ")"


def simulate(n_tips=32, n_core=25, n_acc_start=16, pool_size=35, block_len=500,
             depth=0.015, sub_rate=1.0, indel_rate=0.20,
             loss_rate=55.0, gain_rate=40.0, seed=0):
    """Return (genomes, true_newick, meta).

    genomes: {strain_name: {block_id: np.uint8 sequence}}
    Block ids are 'core000..' , 'acc000..'; 'accR' is the focal accessory block
    (the stand-in resistance gene) and is seeded in the root.
    """
    rng = np.random.default_rng(seed)
    core_ids = [f"core{i:03d}" for i in range(n_core)]
    pool_ids = [f"acc{i:03d}" for i in range(pool_size)] + ["accR"]
    ancestral = {b: random_seq(rng, block_len) for b in core_ids + pool_ids}

    root_blocks = dict.fromkeys(core_ids)
    root = {b: ancestral[b].copy() for b in core_ids}
    for b in list(rng.choice([p for p in pool_ids if p != "accR"],
                             size=n_acc_start, replace=False)):
        root[b] = ancestral[b].copy()
    root["accR"] = ancestral["accR"].copy()

    labels = [f"strain{i:03d}" for i in range(n_tips)]
    tree = random_tree(rng, labels, depth)
    genomes = {}

    def evolve(blocks, t):
        out = {}
        for b, s in blocks.items():
            if b.startswith("acc") and rng.random() < 1 - np.exp(-loss_rate * t):
                continue
            s = substitute(rng, s, sub_rate * t)
            s = indels(rng, s, indel_rate * t)
            out[b] = s
        absent = [p for p in pool_ids if p not in out]
        for _ in range(rng.poisson(gain_rate * t)):
            if not absent:
                break
            b = absent.pop(int(rng.integers(0, len(absent))))
            out[b] = substitute(rng, ancestral[b].copy(), sub_rate * t)
        return out

    def walk(node, blocks):
        if "leaf" in node:
            genomes[node["leaf"]] = blocks
            return
        for child, blen in node["children"]:
            walk(child, evolve(blocks, blen))

    walk(tree, root)
    meta = {"core_ids": core_ids, "pool_ids": pool_ids,
            "carriers_R": sorted(g for g, bl in genomes.items() if "accR" in bl)}
    return genomes, to_newick(tree) + ";", meta
