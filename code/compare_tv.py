#!/usr/bin/env python3
"""Compare the outputs of ray_tv.cpp (data/ray_rho_*.tsv) with tv_ray.py
(data/tv_ray_check384.tsv, produced by `tv_ray.py 384 0.1 0.5 1.0`)."""
import csv, sys, os
D = sys.argv[1] if len(sys.argv) > 1 else "data"
mine = {}
with open(os.path.join(D, "tv_ray_check384.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        mine[(float(r["rho"]), int(r["t"]))] = r["tv"]
n_same = n_tiny = 0
for rho in ("0.1", "0.5", "1.0"):
    with open(os.path.join(D, f"ray_rho_{rho}.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = (float(rho), int(r["t"]))
            a, b = r["tv"], mine[key]
            if a == b:
                n_same += 1; status = "identical"
            elif float(rho) == 1.0 and abs(float(a)) < 1e-15 and abs(float(b)) < 1e-15:
                n_tiny += 1; status = "both below 1e-15"
            else:
                status = "DIFFERENT"
            print(f"rho={rho}\tt={key[1]}\tray_tv.cpp={a}\ttv_ray.py={b}\t{status}")
print(f"identical strings: {n_same}; both below 1e-15 (rho=1): {n_tiny}")
