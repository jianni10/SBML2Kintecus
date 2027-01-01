"""plot_results.py -- Kintecus-over-SBML overlay plots from your own RUN_ALL_CHECKS runs.

Run RUN_ALL_CHECKS.bat with --keep first, so every pack's run folder (kintcheck_work\\<ID>\\CONC.TXT) is kept.
For each run folder that has a reference in references\\<ID>.csv this writes <out>\\<ID>_overlay.png:
the SBML reference (libRoadRunner, or the delay/logic reference) as solid colored lines and the Kintecus
result as black dashed lines on top, for up to --top species with the largest SBML peak.
The title gives the match error: max over species and times of |Kintecus - SBML| / species peak.
A summary is written to <out>\\plot_index.csv.

Usage (from the biomodels folder):
    python plots\\plot_results.py                          all kept runs
    python plots\\plot_results.py --only BIOMD0000000010   only these IDs
    python plots\\plot_results.py --work D:\\runs --out D:\\plots --top 8
Needs: pip install matplotlib numpy
"""
import argparse
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import kintcheck as kc  # noqa: E402  (same folder layout as the release)

try:
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit("matplotlib and numpy are needed:  python -m pip install matplotlib numpy")

COLORS = list(plt.get_cmap("tab10").colors) + ["#e6c700", "#ff00ff", "#008080", "#bc8f8f", "#a6d854"]


def plot_one(mid, conc_path, ref_path, out_png, top):
    meta, names, scale, rows = kc.read_reference(ref_path)
    t_kin, cols = kc.read_conc(conc_path)
    if not rows or not t_kin:
        return None, "no rows"
    samp = (rows[-1][0] - rows[0][0]) / max(len(rows) - 1, 1)
    err, worst_sp, note, _ = kc.compare(t_kin, cols, names, scale, rows, samp)
    R = np.array(rows)
    order = np.argsort(t_kin)
    tk = np.array(t_kin)[order]
    ranked = sorted(range(len(names)), key=lambda j: -scale[j])
    shown = [j for j in ranked if names[j].upper() in cols][:top]
    if not shown:
        return err, note or "no species in common"
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for c, j in enumerate(shown):
        color = COLORS[c % len(COLORS)]
        ax.plot(R[:, 0], R[:, j + 1], color=color, lw=2.2, label=names[j])
        ky = np.array(cols[names[j].upper()])[order]
        m = (tk >= R[0, 0] - 1e-12) & (tk <= R[-1, 0] * (1 + 1e-9) + 1e-12)
        ax.plot(tk[m], ky[m], color="black", lw=0.9, ls=(0, (3, 2)), label="Kintecus (all species)" if c == 0 else None)
    errtxt = "n/a" if err is None else f"{100 * err:.3g}%"
    ax.set_title(f"{mid}   SBML (solid colors) vs Kintecus (black dashes)   match error {errtxt}", fontsize=10)
    ax.set_xlabel("Time (model time units)")
    ax.set_ylabel("Amount / concentration")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7, ncol=2, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    fig.tight_layout()
    fig.savefig(out_png, dpi=110)
    plt.close(fig)
    return err, note


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", default=os.path.join(ROOT, "kintcheck_work"), help="kept run folders (RUN_ALL_CHECKS --keep)")
    ap.add_argument("--refs", default=os.path.join(ROOT, "references"), help="folder with <ID>.csv references")
    ap.add_argument("--out", default=os.path.join(ROOT, "my_plots"), help="folder for the PNG files")
    ap.add_argument("--only", nargs="*", help="only these model IDs")
    ap.add_argument("--top", type=int, default=15, help="species per plot (largest SBML peaks)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    dirs = sorted(d for d in glob.glob(os.path.join(a.work, "BIOMD*")) if os.path.isdir(d))
    if a.only:
        want = {x.upper() for x in a.only}
        dirs = [d for d in dirs if os.path.basename(d).upper() in want]
    if not dirs:
        sys.exit(f"No run folders found in {a.work}. Run RUN_ALL_CHECKS.bat --keep first.")
    index = []
    for d in dirs:
        mid = os.path.basename(d)
        conc = os.path.join(d, "CONC.TXT")
        ref = os.path.join(a.refs, mid + ".csv")
        if not os.path.exists(conc):
            index.append([mid, "", "", "no CONC.TXT"]); continue
        if not os.path.exists(ref):
            index.append([mid, "", "", "no reference (nothing to compare)"]); continue
        png = os.path.join(a.out, mid + "_overlay.png")
        try:
            err, note = plot_one(mid, conc, ref, png, a.top)
        except Exception as e:  # keep going on a bad file
            index.append([mid, "", "", f"error: {e}"]); continue
        index.append([mid, "" if err is None else f"{100 * err:.6g}", png if os.path.exists(png) else "", note or ""])
        print(f"{mid}: {'n/a' if err is None else f'{100 * err:.4g}%'}")
    with open(os.path.join(a.out, "plot_index.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "match_error_percent", "plot", "note"])
        w.writerows(index)
    print(f"\n{sum(1 for r in index if r[2])} plots written to {a.out}")


if __name__ == "__main__":
    main()
