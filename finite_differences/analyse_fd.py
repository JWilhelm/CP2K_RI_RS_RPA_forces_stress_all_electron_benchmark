#!/usr/bin/env python3
"""Compare analytical RPA forces and stress (pv_virial) with central finite differences of the RPA
total energy from CP2K RUN_TYPE DEBUG runs at DX 0.002 and 0.001 bohr, Richardson-extrapolated:
f_R = (4 f(0.001) - f(0.002)) / 3.  Usage: analyse_fd.py <case> [<case> ...] (folders <case>_dx0.002/0.001)."""
import re
import sys

HA_PER_BOHR3_IN_BAR = 2.9421015697e8
ANGSTROM_IN_BOHR = 1.0 / 0.529177210903


def read_debug_output(path):
    text = open(path).read()
    volume = float(re.search(r"CELL\| Volume \[angstrom\^3\]:\s+(\S+)", text).group(1)) * ANGSTROM_IN_BOHR**3

    def matrix(title):
        m = re.search(r"DEBUG\| " + title + r" pv_virial \[a\.u\.\]\n((?:\s*DEBUG\|.*\n){3})", text)
        if not m:
            return None
        return [[float(x) for x in line.split()[1:4]] for line in m.group(1).splitlines()]

    forces = {}
    summary = text.split("BEGIN OF SUMMARY")
    if len(summary) > 1:
        for line in summary[1].split("END OF SUMMARY")[0].splitlines():
            p = line.split()
            if len(p) >= 5 and p[1].isdigit():
                forces[(int(p[1]), p[2])] = (float(p[3]), float(p[4]))
    return volume, matrix("Numerical"), matrix("Analytical"), forces


def main():
    for case in sys.argv[1:]:
        v, n2, a2, f2 = read_debug_output(f"{case}_dx0.002/run.out")
        _, n1, a1, f1 = read_debug_output(f"{case}_dx0.001/run.out")
        print(f"== {case}")
        if f1 and f2:
            print("  force [Ha/bohr]   numerical(R)     analytical    difference")
            for key in sorted(f1):
                num = (4 * f1[key][0] - f2[key][0]) / 3
                print(f"  atom {key[0]} {key[1]}     {num:14.8f} {f1[key][1]:14.8f} {f1[key][1] - num:13.2e}")
        if n1 and n2:
            print("  stress [bar]  ij   numerical(R)    analytical    difference   (dx 0.002 diff)")
            for i in range(3):
                for j in range(3):
                    num = (4 * n1[i][j] - n2[i][j]) / 3
                    s = HA_PER_BOHR3_IN_BAR / v
                    print(f"  {'xyz'[i]}{'xyz'[j]}  {num * s:14.3f} {a1[i][j] * s:14.3f} {(a1[i][j] - num) * s:12.3f}"
                          f" {(a2[i][j] - n2[i][j]) * s:12.3f}")


if __name__ == "__main__":
    main()
