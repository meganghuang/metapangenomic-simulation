"""Run the three routes over simulated species of increasing size.

Outputs results/benchmark.csv (one row per route per genome count) and
results/accessory.csv (the focal-accessory-gene test).
"""
from __future__ import annotations
import csv, time, tracemalloc, sys
from pathlib import Path
import numpy as np
import dendropy
from dendropy.calculate import treecompare

sys.path.insert(0, str(Path(__file__).parent))
from simulate import simulate
import methods as M

SEED = 20260101
SIZES = [8, 16, 32, 64, 128]
OUT = Path(__file__).resolve().parent.parent / "results"


def rf(true_newick, est_newick):
    tns = dendropy.TaxonNamespace()
    t = dendropy.Tree.get(data=true_newick, schema="newick", taxon_namespace=tns)
    e = dendropy.Tree.get(data=est_newick, schema="newick", taxon_namespace=tns)
    for x in (t, e):
        x.is_rooted = False
        x.encode_bipartitions()
    n = len(tns)
    raw = treecompare.symmetric_difference(t, e)
    return raw, raw / (2 * (n - 3))


def carriers_from_assign(info, truth_key="accR"):
    """Which strains the method thinks carry the focal family."""
    fam = {f for (g, bid), f in info["assign"].items() if bid == truth_key}
    if len(fam) != 1:
        return None, len(fam)
    f = fam.pop()
    got = sorted({g for (g, bid), ff in info["assign"].items() if ff == f})
    return got, 1


def f1(truth, got):
    if got is None:
        return float("nan")
    T, G = set(truth), set(got)
    tp = len(T & G)
    if tp == 0:
        return 0.0
    p, r = tp / len(G), tp / len(T)
    return 2 * p * r / (p + r)


def main():
    OUT.mkdir(exist_ok=True)
    rows, acc_rows = [], []
    for n in SIZES:
        genomes, true_nwk, meta = simulate(n_tips=n, seed=SEED)
        total_bases = int(np.mean([sum(len(s) for s in g.values())
                                   for g in genomes.values()]))
        # reference polymorphism inside the focal accessory block
        carriers = meta["carriers_R"]
        ref_poly = 0
        if len(carriers) > 1:
            aln = M.msa({g: genomes[g]["accR"] for g in carriers})
            ref_poly = M.poly_columns(np.vstack([aln[g] for g in carriers]))

        for label, fn in [("marker", lambda: M.route_marker(genomes, meta["core_ids"])),
                          ("presence", lambda: M.route_presence(genomes)),
                          ("aligned", lambda: M.route_aligned(genomes))]:
            tracemalloc.start()
            t0 = time.perf_counter()
            nwk, info = fn()
            secs = time.perf_counter() - t0
            peak = tracemalloc.get_traced_memory()[1] / 2**20
            tracemalloc.stop()
            raw, norm = rf(true_nwk, nwk)
            rows.append(dict(n_genomes=n, route=label, seconds=round(secs, 3),
                             peak_mb=round(peak, 1), rf_raw=raw,
                             rf_normalised=round(norm, 4),
                             columns_used=info["columns_used"],
                             families_used=info["families_used"],
                             genome_bases=total_bases))
            print(f"n={n:4d} {label:9s} {secs:7.2f}s  peak {peak:7.1f} MB  "
                  f"RF* {norm:.3f}  cols {info['columns_used']}", flush=True)

            if label == "marker":
                acc_rows.append(dict(n_genomes=n, route=label, carrier_f1=0.0,
                                     poly_sites_found=0, poly_sites_true=ref_poly,
                                     note="focal gene not in the marker set"))
            else:
                got, nfam = carriers_from_assign(info)
                poly = 0
                if label == "aligned" and got is not None:
                    fam = {f for (g, bid), f in info["assign"].items() if bid == "accR"}
                    poly = info["poly_by_fam"].get(fam.pop(), 0)
                acc_rows.append(dict(
                    n_genomes=n, route=label,
                    carrier_f1=round(f1(carriers, got), 4),
                    poly_sites_found=poly, poly_sites_true=ref_poly,
                    note="presence/absence only" if label == "presence" else ""))

    with (OUT / "benchmark.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    with (OUT / "accessory.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(acc_rows[0]))
        w.writeheader(); w.writerows(acc_rows)
    print("wrote", OUT / "benchmark.csv", "and", OUT / "accessory.csv")


if __name__ == "__main__":
    main()
