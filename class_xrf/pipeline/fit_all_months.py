"""
Fit every month under data/raw with the published configuration (fit_month.py, one
subprocess per month so that memory stays bounded). Finished months are skipped, so an
interrupted run can be restarted. Extra arguments are passed on to fit_month.py.

Usage: python -m class_xrf.pipeline.fit_all_months [--workers 12]
Outputs: outputs/months/<month>/, outputs/run_all.log
"""
import glob
import json
import os
import subprocess
import sys
import time

from class_xrf.paths import ROOT

OUT = os.path.join(ROOT, "outputs", "months")
# instrumental amplitude 0 on the dayside, CLASS ARF, detector calibration per temperature bin,
# particle proxy band 8-17 keV
PUBLISHED = ["--gamma_zero", "--response", "arf", "--temp_cal", "--hi_band", "8", "17", "--out_root", OUT]
# its background templates are used by months without enough nightside exposures, so it runs first
TEMPLATE_MONTH = "2024/12"


def is_done(month):
    """True when every dayside spectrum of the month has been fitted."""
    path = os.path.join(OUT, month.replace("/", "_"), "calib.json")
    if not os.path.exists(path):
        return False
    with open(path) as f:
        calib = json.load(f)
    return "n_fitted" in calib and calib["n_fitted"] == calib.get("n_dayside")


def main():
    months = sorted("/".join(p.replace("\\", "/").split("/")[-2:])
                    for p in glob.glob(os.path.join(ROOT, "data", "raw", "*", "*")) if os.path.isdir(p))
    months.sort(key=lambda m: m != TEMPLATE_MONTH)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(ROOT, "outputs", "run_all.log"), "a") as log:
        for m in months:
            if is_done(m):
                print(f"skip {m}", flush=True)
                continue
            t0 = time.time()
            r = subprocess.run([sys.executable, "-m", "class_xrf.pipeline.fit_month", "--month", m]
                               + PUBLISHED + sys.argv[1:], capture_output=True, text=True, cwd=ROOT)
            print(f"{m}: exit code {r.returncode}, {time.time() - t0:.0f} s", flush=True)
            log.write(f"{m}: exit code {r.returncode}\n{r.stdout}\n")
            if r.returncode != 0:
                log.write(r.stderr[-3000:] + "\n")
            log.flush()


if __name__ == "__main__":
    main()
