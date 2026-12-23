"""
Regenerate Tables 5 and 8 and Figures 1, 4, 7 and 9 of the paper from a clean checkout, using only the
archived files in products/ (no CLASS Level-1 data or per-spectrum fit tables needed).

    python -m class_xrf.reproduce

Steps:
1. copy the folders of products/ into outputs/ (files already present are left alone);
2. derive the epoch-A mapping set (Nov 2024 - May 2026) from the primary mapping set;
3. Table 5: compare_new_sites.py on the primary mapping set, then the table writer of make_numbers.py;
4. Figure 1: an archived figure (products/figures/fig_background.png);
5. Figure 4: maps from maps_2deg.npz with LOLA contours (data/lola/ldem_4.img);
6. Figure 7: compare_epochs.py on maps_2deg_epochA/epochB.npz;
7. Table 8 and Figure 9: the archived XSM fits and refits (products/xsm).
"""
import os
import shutil
import subprocess
import sys

from class_xrf.paths import ROOT

OUT = os.path.join(ROOT, "outputs")


def run(*args):
    print("+", " ".join(args), flush=True)
    subprocess.run([sys.executable, "-m", *args], check=True, cwd=ROOT)


def main():
    src = os.path.join(ROOT, "products")
    for d, _, fs in os.walk(src):
        if d == src:
            continue
        for f in fs:
            dst = os.path.join(OUT, os.path.relpath(os.path.join(d, f), src))
            if not os.path.exists(dst):
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copy2(os.path.join(d, f), dst)

    import pandas as pd
    from class_xrf.pipeline.make_maps import parse_months
    ea = os.path.join(OUT, "maps", "mapping_set_epochA.parquet")
    if not os.path.exists(ea):
        ms = pd.read_parquet(os.path.join(OUT, "maps", "mapping_set.parquet"))
        ms[ms.month.map(parse_months("2024_11:2026_05"))].reset_index(drop=True).to_parquet(ea)

    # Tables 5 and 8
    run("class_xrf.validation.compare_new_sites", "--mapping_set", os.path.join(OUT, "maps", "mapping_set.parquet"),
        "--out", os.path.join(OUT, "validation", "new_sites.csv"))
    from class_xrf.manuscript import make_numbers
    make_numbers.new_sites_numbers()
    make_numbers.xsm_numbers()

    # Figure 7 input
    run("class_xrf.validation.compare_epochs")

    # Figures 1, 4, 7, 9
    from class_xrf.manuscript import make_figures as pf
    pf.fig_background()
    pf.fig_maps()
    pf.fig_epochs()
    pf.fig_xsm()
    print("Tables 5, 8 -> paper/tables/; Figs 1, 4, 7, 9 -> paper/figures/")


if __name__ == "__main__":
    main()
