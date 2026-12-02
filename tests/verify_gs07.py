from pathlib import Path
import pandas as pd

def main():
    p = Path("results/multiband_decomposition.csv")
    assert p.exists(), "Run scripts/run_gs07_multiband.py first."
    df = pd.read_csv(p)
    ar_piv = df.pivot(index="noise_std", columns="method", values="arousal_r2")
    assert (ar_piv["Joint_Multiband_Reg"] > ar_piv["Mean_GSR"]).all(), "Expected Joint_Multiband_Reg > Mean_GSR on arousal_r2."
    assert (ar_piv["Joint_Multiband_Reg"] > ar_piv["SingleBand_Lag_Reg"]).all(), "Expected Joint_Multiband_Reg > SingleBand_Lag_Reg on arousal_r2."
    sel_piv = df.pivot(index="noise_std", columns="method", values="selectivity")
    assert sel_piv.loc[0.2, "Joint_Multiband_Reg"] > sel_piv.loc[1.2, "Joint_Multiband_Reg"], "Expected higher selectivity at low noise (0.2) than high noise (1.2)."
    print("ALL GS-07 VERIFICATION GATES PASSED.")

if __name__ == "__main__":
    main()
