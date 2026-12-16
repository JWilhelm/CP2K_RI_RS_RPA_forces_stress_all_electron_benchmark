#!/usr/bin/env python3
"""Pressure p = -dE/dV of bcc Li at a = 3.44 Angstrom from RPA total energies E(a) of the primitive cell
(Li_c2400_a<a>.out in this folder and ../production_check_Li/run.out for a = 3.44), compared with one third
of the trace of the analytic stress tensor. E(V) is fitted by polynomials of degree 2-4 in V (plain Python, no numpy).
Usage: python3 pressure_from_energies.py"""
import glob
import os
import re


HA_PER_ANGSTROM3_IN_BAR = 2.9421015697e8 * 0.529177210903**3
here = os.path.dirname(os.path.abspath(__file__))


def energy(path):
    return float(re.findall(r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[hartree\]\s+(\S+)", open(path).read())[-1])


points = {float(re.search(r"_a(\d+\.\d+)\.out", f).group(1)): energy(f)
          for f in glob.glob(os.path.join(here, "Li_c2400_a*.out"))}
production = open(os.path.join(here, "..", "production_check_Li", "run.out")).read()
points[3.44] = energy(os.path.join(here, "..", "production_check_Li", "run.out"))
stress_trace = float(re.search(r"STRESS\| 1/3 Trace\s+(\S+)", production).group(1))


def slope_at_zero(x, y, degree):
    """dy/dx at x = 0 of the least-squares polynomial of the given degree (normal equations)."""
    n = degree + 1
    m = [[sum(xi ** (i + j) for xi in x) for j in range(n)] + [sum(yi * xi**i for xi, yi in zip(x, y))]
         for i in range(n)]
    for k in range(n):
        for i in range(k + 1, n):
            f = m[i][k] / m[k][k]
            m[i] = [mi - f * mk for mi, mk in zip(m[i], m[k])]
    c = [0.0] * n
    for i in reversed(range(n)):
        c[i] = (m[i][n] - sum(m[i][j] * c[j] for j in range(i + 1, n))) / m[i][i]
    return c[1]


a = sorted(points)
e = [points[x] for x in a]
v = [x**3 / 2.0 for x in a]
v0 = 3.44**3 / 2.0
print(" a [A]     V [A^3]      E [Ha]")
for x, y, z in zip(a, v, e):
    print(f" {x:5.2f} {y:10.5f} {z:16.10f}")
for degree in range(2, min(5, len(a))):
    p = -slope_at_zero([x - v0 for x in v], e, degree) * HA_PER_ANGSTROM3_IN_BAR
    print(f"degree {degree}: p = -dE/dV at a = 3.44 A: {p:9.1f} bar")
print(f"analytic stress, 1/3 trace:          {stress_trace:9.1f} bar")
