#!/usr/bin/env python3
"""Finite-difference checks (RUN_TYPE DEBUG) of the RI_RS_RPA forces and stress with GAPW (0261).
Writes <case>_dx<DX>/run.inp for DX 0.002 and 0.001 (Richardson extrapolation of the central differences).
Cases: all-electron H2, bcc Li (2-atom cubic cell, one atom displaced, 1000 K), hcp Be (one atom displaced,
1000 K), LiH with all-electron Li and GTH H (mixed GAPW atoms). All bases have no exponent below 0.1 bohr^-2."""
import os, sys

BASIS = {
 "H": """      2
      2 0 0 4 2
      0.1119200649 0.0912230399 0.9812902240
      0.3749477190 0.8272484291 0.0201024169
      1.4466857212 0.5468013574 -0.1892389601
      12.2488548993 0.0913601066 -0.0292233654
      2 1 1 4 2
      0.1119200649  0.0998895850  3.1905343582
      0.3749477190  0.8564017401  0.4114908553
      1.4466857212  0.5056746863  0.0950521878
      12.2488548993 -0.0298536766  0.0000000000""",
 "Li": """      5
      1 0 0 6 1
      605.7054000000 0.0022800000
      90.8609100000 0.0174600000
      20.6312700000 0.0834000000
      5.7384460000 0.2607400000
      1.7515260000 0.4726300000
      0.5463901000 0.3090700000
      2 0 0 1 1
      0.8427234000 1.0
      3 0 0 1 1
      0.1200000000 1.0
      2 1 1 1 1
      0.6000000000 1.0
      3 1 1 1 1
      0.1500000000 1.0""",
 "Be": """      5
      1 0 0 6 1
      1203.4140000000 0.0020504250
      180.2457000000 0.0157077700
      40.8000500000 0.0768315300
      11.3365400000 0.2480252000
      3.5034830000 0.4798452000
      1.1091220000 0.3371459000
      2 0 0 2 1
      1.9593420000 -0.0750455400
      0.1652013000 0.5813557000
      2 1 1 1 1
      0.8000000000 1.0
      3 1 1 1 1
      0.1800000000 1.0
      3 2 2 1 1
      0.2500000000 1.0""",
}
# H with GTH pseudopotential (LiH case): same basis as all-electron H
CASES = {
 # name: (cell lines, coords, kinds {label: (element, potential)}, smear, kmesh)
 "H2_all_electron": ("ABC 3.6 3.5 3.4", [("H", 1.00, 1.70, 1.60), ("H", 1.76, 1.78, 1.55)],
                     {"H": ("H", "ALL")}, False, "4 4 4"),
 "Li_bcc_1000K": ("A 3.45 0.00 0.00\n      B 0.03 3.40 0.00\n      C 0.00 0.02 3.50",
                  [("Li", 0.0, 0.0, 0.0), ("Li", 1.78, 1.68, 1.77)],
                  {"Li": ("Li", "ALL")}, True, "4 4 4"),
 "Be_hcp_1000K": ("A 2.29 0.00 0.00\n      B -1.145 1.98320 0.00\n      C 0.00 0.00 3.58",
                  [("Be", 0.0, 1.3221, 0.8950), ("Be", 1.1950, 0.6611, 2.6600)],
                  {"Be": ("Be", "ALL")}, True, "4 4 4"),
 "LiH_all_electron_Li_GTH_H": ("A 2.85 0.10 0.00\n      B 0.00 2.80 0.05\n      C 0.05 0.00 2.90",
                  [("Li", 0.0, 0.0, 0.0), ("H_gth", 1.47, 1.38, 1.40)],
                  {"Li": ("Li", "ALL"), "H_gth": ("H", "GTH-PBE-q1")}, False, "4 4 4"),
}

def write(name, dx, debug_forces=True, debug_stress=True):
    cell, coords, kinds, smear, kmesh = CASES[name]
    d = f"{name}_dx{dx}"
    os.makedirs(d, exist_ok=True)
    smear_txt = """      &SMEAR ON
        METHOD FERMI_DIRAC
        ELECTRONIC_TEMPERATURE [K] 1000
      &END SMEAR
""" if smear else ""
    kind_txt = ""
    for lab, (el, pot) in kinds.items():
        kind_txt += f"""    &KIND {lab}
      ELEMENT {el}
      POTENTIAL {pot}
      &BASIS ORB
{BASIS[el]}
      &END BASIS
    &END KIND
"""
    coord_txt = "\n".join(f"      {l} {x:.5f} {y:.5f} {z:.5f}" for l, x, y, z in coords)
    inp = f"""&GLOBAL
  PROJECT run
  PRINT_LEVEL MEDIUM
  RUN_TYPE DEBUG
&END GLOBAL
&DEBUG
  DEBUG_FORCES {'T' if debug_forces else 'F'}
  DEBUG_STRESS_TENSOR {'T' if debug_stress else 'F'}
  DX {dx}
  STOP_ON_MISMATCH F
&END DEBUG
&FORCE_EVAL
  METHOD Quickstep
  STRESS_TENSOR ANALYTICAL
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME ALL_POTENTIALS
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    SORT_BASIS EXP
    &KPOINTS
      SCHEME MONKHORST-PACK {kmesh}
      PARALLEL_GROUP_SIZE -1
    &END KPOINTS
    &MGRID
      CUTOFF 200
      REL_CUTOFF 40
    &END MGRID
    &QS
      METHOD GAPW
      EPS_DEFAULT 1.0E-16
      EPS_PGF_ORB 1.0E-14
    &END QS
    &SCF
      ADDED_MOS -1
      EPS_EIGVAL 1.0E-11
      EPS_SCF 1.0E-11
      MAX_SCF 500
      SCF_GUESS ATOMIC
{smear_txt}      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        BETA 0.5
        NBROYDEN 8
      &END MIXING
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
      &WF_CORRELATION
        &RI_RS_RPA
          EPS_FILTER 1.0E-10
          NUM_TIME_FREQ_POINTS 8
          &AUTO_RI
          &END AUTO_RI
          &RI_RS
            TIKHONOV 1.0E-8
          &END RI_RS
        &END RI_RS_RPA
      &END WF_CORRELATION
    &END XC
  &END DFT
  &PRINT
    &FORCES ON
    &END FORCES
    &STRESS_TENSOR ON
    &END STRESS_TENSOR
  &END PRINT
  &SUBSYS
    &CELL
      {cell}
      PERIODIC XYZ
    &END CELL
    &COORD
{coord_txt}
    &END COORD
{kind_txt}  &END SUBSYS
&END FORCE_EVAL
"""
    open(os.path.join(d, "run.inp"), "w").write(inp)
    return d

if __name__ == "__main__":
    for name in CASES:
        for dx in ("0.002", "0.001"):
            print(write(name, dx))
