"""Three stand-in reconstruction routes over the same simulated genomes.

marker   : concatenate a fixed set of universal core blocks and build a tree
           (stand-in for marker-gene profiling, e.g. mOTUs / MetaPhlAn).
presence : cluster blocks into families, build a presence/absence matrix and a
           tree from Jaccard distances (stand-in for gene-level metapangenome
           profiling, e.g. PanPhlAn).
aligned  : align every block family across all genomes that carry it,
           concatenate into one supermatrix with gaps for absent blocks, and
           build a tree from base-level distances (stand-in for the proposed
           aligned-pangenome reference).

None of these are the real tools.  They are the smallest implementations that
preserve what each approach does and does not look at.
"""
from __future__ import annotations
import numpy as np
from pyfamsa import Aligner, Sequence

GAP = ord("-")
K = 9
SKETCH_BITS = 4096


# ---------------------------------------------------------------- utilities
def kmer_bits(seq: np.ndarray, k: int = K, nbits: int = SKETCH_BITS):
    """Hashed k-mer presence vector (cheap stand-in for a sequence sketch)."""
    if len(seq) < k:
        return np.zeros(nbits, dtype=np.int16)
    w = np.lib.stride_tricks.sliding_window_view(seq.astype(np.int64), k)
    h = np.zeros(len(w), dtype=np.int64)
    for i in range(k):
        h = (h * 131 + w[:, i]) % 1_000_003
    v = np.zeros(nbits, dtype=np.int16)
    v[h % nbits] = 1
    return v


def cluster_blocks(genomes, threshold=0.20, cap=512):
    """Greedy seed clustering of all blocks into families by k-mer Jaccard.

    Deliberately does not use the simulator's block ids -- a real pangenome
    tool has to discover families from sequence.
    """
    S = np.zeros((cap, SKETCH_BITS), dtype=np.int16)
    sums = np.zeros(cap, dtype=np.int32)
    n_seeds, assign = 0, {}
    for gname, blocks in genomes.items():
        for bid, seq in blocks.items():
            v = kmer_bits(seq)
            vs = int(v.sum())
            if n_seeds:
                inter = (S[:n_seeds] @ v).astype(np.float64)
                union = sums[:n_seeds] + vs - inter
                j = inter / np.maximum(union, 1)
                best = int(np.argmax(j))
                if j[best] >= threshold:
                    assign[(gname, bid)] = best
                    continue
            if n_seeds == len(S):
                S = np.vstack([S, np.zeros_like(S)])
                sums = np.concatenate([sums, np.zeros_like(sums)])
            S[n_seeds] = v
            sums[n_seeds] = vs
            assign[(gname, bid)] = n_seeds
            n_seeds += 1
    return assign, n_seeds


def poly_columns(block: np.ndarray) -> int:
    """Number of alignment columns with more than one non-gap base."""
    if block.shape[0] < 2:
        return 0
    seen = np.stack([(block == b).any(0) for b in (65, 67, 71, 84)])
    return int((seen.sum(0) > 1).sum())


def msa(seqs: dict, threads: int = 1):
    """Multiple-align {name: uint8 array} with FAMSA; returns {name: uint8}."""
    if len(seqs) == 1:
        return {k: v.copy() for k, v in seqs.items()}
    aln = Aligner(guide_tree="upgma", threads=threads).align(
        [Sequence(n.encode(), s.tobytes()) for n, s in seqs.items()])
    return {s.id.decode(): np.frombuffer(s.sequence, dtype=np.uint8) for s in aln}


def pdist_matrix(mat: np.ndarray):
    """Pairwise p-distance with pairwise deletion of gap columns."""
    n = mat.shape[0]
    D = np.zeros((n, n))
    ok = mat != GAP
    for i in range(n):
        both = ok[i] & ok[i + 1:]
        diff = (mat[i] != mat[i + 1:]) & both
        denom = both.sum(1)
        d = np.where(denom > 0, diff.sum(1) / np.maximum(denom, 1), 1.0)
        D[i, i + 1:] = d
        D[i + 1:, i] = d
    return D


def neighbor_joining(D: np.ndarray, names):
    """Saitou-Nei neighbour joining; returns an unrooted Newick string."""
    D = D.astype(float).copy()
    nodes = list(names)
    while len(nodes) > 2:
        n = len(nodes)
        tot = D.sum(1)
        Q = (n - 2) * D - tot[:, None] - tot[None, :]
        np.fill_diagonal(Q, np.inf)
        i, j = np.unravel_index(np.argmin(Q), Q.shape)
        if i > j:
            i, j = j, i
        li = 0.5 * D[i, j] + (tot[i] - tot[j]) / (2 * (n - 2))
        lj = D[i, j] - li
        new = f"({nodes[i]}:{max(li,0):.6f},{nodes[j]}:{max(lj,0):.6f})"
        dnew = 0.5 * (D[i] + D[j] - D[i, j])
        keep = [k for k in range(n) if k not in (i, j)]
        Dn = np.zeros((len(keep) + 1, len(keep) + 1))
        Dn[:-1, :-1] = D[np.ix_(keep, keep)]
        Dn[-1, :-1] = Dn[:-1, -1] = dnew[keep]
        D = Dn
        nodes = [nodes[k] for k in keep] + [new]
    return f"({nodes[0]},{nodes[1]}:{max(D[0,1],0):.6f});"


# ------------------------------------------------------------------- routes
def route_marker(genomes, core_ids, n_markers=10, threads=1):
    names = sorted(genomes)
    markers = sorted(core_ids)[:n_markers]
    cols, used = [], 0
    for bid in markers:
        aln = msa({g: genomes[g][bid] for g in names}, threads)
        L = len(next(iter(aln.values())))
        used += L
        cols.append(np.vstack([aln[g] for g in names]))
    mat = np.hstack(cols)
    return neighbor_joining(pdist_matrix(mat), names), {
        "columns_used": used, "families_used": len(markers)}


def route_presence(genomes, threads=1):
    names = sorted(genomes)
    assign, n_fam = cluster_blocks(genomes)
    P = np.zeros((len(names), n_fam), dtype=np.uint8)
    for (g, bid), f in assign.items():
        P[names.index(g), f] = 1
    n = len(names)
    D = np.zeros((n, n))
    for i in range(n):
        inter = (P[i] & P[i + 1:]).sum(1)
        union = (P[i] | P[i + 1:]).sum(1)
        d = 1 - inter / np.maximum(union, 1)
        D[i, i + 1:] = d
        D[i + 1:, i] = d
    return neighbor_joining(D, names), {
        "columns_used": 0, "families_used": n_fam, "matrix": P, "assign": assign,
        "names": names}


def route_aligned(genomes, threads=1):
    names = sorted(genomes)
    assign, n_fam = cluster_blocks(genomes)
    members = {}
    for (g, bid), f in assign.items():
        members.setdefault(f, {})[g] = genomes[g][bid]
    blocks, used, poly_by_fam = [], 0, {}
    for f in sorted(members):
        aln = msa(members[f], threads)
        L = len(next(iter(aln.values())))
        used += L
        sub = np.full((len(names), L), GAP, dtype=np.uint8)
        for gi, g in enumerate(names):
            if g in aln:
                sub[gi] = aln[g]
        blocks.append(sub)
        present = np.array([g in aln for g in names])
        if present.sum() > 1:
            poly_by_fam[f] = poly_columns(sub[present])
    mat = np.hstack(blocks)
    return neighbor_joining(pdist_matrix(mat), names), {
        "columns_used": used, "families_used": n_fam,
        "poly_by_fam": poly_by_fam, "assign": assign, "names": names}
