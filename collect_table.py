#!/usr/bin/env python3
"""Write the table of all test cases: largest deviation of the analytic forces and stress tensor from the
Richardson extrapolation of the central finite differences (DX 0.002 and 0.001 bohr) of the RPA total energy.
Usage (in the repository folder): python3 collect_table.py > table_all_test_cases.md"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "finite_differences"))
from analyse_fd import HA_PER_BOHR3_IN_BAR, read_debug_output  # noqa: E402

CASES = [
    ("regtest07", "H₂, all-electron, GAPW, AUTO_RI (input of the new regression test)", "3x3x3"),
    ("H2_all_electron", "H₂, all-electron, GAPW, s and p functions, distorted cell", "4x4x4"),
    ("Li_bcc_1000K", "Li₂ (bcc), all-electron, Fermi-Dirac 1000 K, distorted cell", "4x4x4"),
    ("Be_hcp_1000K", "Be₂ (hcp), all-electron, Fermi-Dirac 1000 K, distorted cell", "4x4x4"),
    ("LiH_all_electron_Li_GTH_H", "LiH, Li all-electron (GAPW) and H with a GTH pseudopotential", "4x4x4"),
]


def main():
    folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), "finite_differences")
    print("| case | system | k-mesh | max. force deviation (Ha/bohr) | max. stress deviation (bar) "
          "| largest stress component (bar) |")
    print("|---|---|---|---|---|---|")
    for case, system, mesh in CASES:
        v, n2, _, f2 = read_debug_output(os.path.join(folder, f"{case}_dx0.002", "run.out"))
        _, n1, a1, f1 = read_debug_output(os.path.join(folder, f"{case}_dx0.001", "run.out"))
        dforce = max(abs(f1[k][1] - (4 * f1[k][0] - f2[k][0]) / 3) for k in f1)
        s = HA_PER_BOHR3_IN_BAR / v
        dstress = max(abs(a1[i][j] - (4 * n1[i][j] - n2[i][j]) / 3) * s for i in range(3) for j in range(3))
        smax = max(abs(a1[i][j]) * s for i in range(3) for j in range(3))
        print(f"| `{case}` | {system} | {mesh} | {dforce:.1e} | {dstress:.3f} | {smax:.0f} |")


if __name__ == "__main__":
    main()
