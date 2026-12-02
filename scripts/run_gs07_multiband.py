import shutil, subprocess
from pathlib import Path
import matplotlib.pyplot as plt, pandas as pd

RESULTS_DIR, FIGURES_DIR = Path("results"), Path("figures")
JULIA_SRC = Path("src/multiband_decomposition.jl")

def main() -> None:
    RESULTS_DIR.mkdir(exist_ok=True); FIGURES_DIR.mkdir(exist_ok=True)
    out_csv = RESULTS_DIR / "multiband_decomposition.csv"
    assert shutil.which("julia") and JULIA_SRC.exists(), "Julia runtime and src/multiband_decomposition.jl required."
    subprocess.run(["julia", str(JULIA_SRC), str(out_csv)], check=True)
    df = pd.read_csv(out_csv)

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 10})
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)
    palette = {"Mean_GSR": "#4C72B0", "SingleBand_Lag_Reg": "#DD8452", "Joint_Multiband_Reg": "#2A9D8F"}
    for m, grp in df.groupby("method"):
        grp = grp.sort_values("noise_std")
        axes[0].plot(grp["noise_std"], grp["arousal_r2"], marker="o", linewidth=2.0, label=m, color=palette.get(m))
        axes[1].plot(grp["noise_std"], grp["selectivity"], marker="s", linewidth=2.0, label=m, color=palette.get(m))
    axes[0].set_title("A. Arousal R2 Across Thermal Noise", fontweight="bold", loc="left")
    axes[0].set_xlabel("Thermal Noise Std"); axes[0].set_ylabel("Arousal R2")
    axes[0].grid(True, linestyle=":", alpha=0.5)
    axes[1].set_title("B. Selectivity (Arousal / Vascular Leakage)", fontweight="bold", loc="left")
    axes[1].set_xlabel("Thermal Noise Std"); axes[1].set_ylabel("Selectivity Ratio")
    axes[1].grid(True, linestyle=":", alpha=0.5)
    axes[1].legend(frameon=False, fontsize=8.5)
    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "gs07_multiband_sweep.png", bbox_inches="tight")
    print("Completed gs-07 multiband slow-arousal and fast-transient sweep.")

if __name__ == "__main__":
    main()
