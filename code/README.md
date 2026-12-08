# Programs for "Noise sensitivity of the orbital Schreier-graph factors of the simple random walk on the first Grigorchuk group"

Run from the directory that contains `code/` and `data/`.

| output | command | runtime |
|---|---|---|
| data/ray_rho_0.1.tsv, data/ray_rho_0.5.tsv, data/ray_rho_1.0.tsv | `g++ -O2 -o ray_tv code/ray_tv.cpp && ./ray_tv 384 0.1 > data/ray_rho_0.1.tsv` (likewise 0.5 and 1.0) | seconds |
| data/tv_ray_check384.tsv | `python3 code/tv_ray.py 384 0.1 0.5 1.0 > data/tv_ray_check384.tsv` (needs NumPy) | seconds |
| data/tv_ray_extended.tsv | `python3 code/tv_ray.py 1536 0.5 0.25 0.1 0.05 0.02 > data/tv_ray_extended.tsv` (needs NumPy) | about 5 minutes |
| data/compare_tv.txt | `python3 code/compare_tv.py data > data/compare_tv.txt` | instant |
| data/schreier_check.txt | `python3 code/schreier_check.py 12 > data/schreier_check.txt` | under a second |
| data/lift_check.txt | `python3 code/lift_check.py > data/lift_check.txt` | a few seconds |

`ray_tv.cpp` computes the pair law from the tree action of the generators; `tv_ray.py` computes it from the
loop-letter recursion (2) of the paper. `schreier_check.py` and `lift_check.py` are the certificates of
Remark 6.2 (they stop with an assertion error if a checked statement fails). All outputs in `data/` were
produced on 2026-12-08 with g++ and Python 3.13 / NumPy 2.5.
