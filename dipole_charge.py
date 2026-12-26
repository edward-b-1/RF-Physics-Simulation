"""Replay the 100 MHz dipole example with dipole.py. Run with Python 3.9+.

The peak phasor convention is Re{X exp(+j omega t)}. Positive current
flows toward increasing z. Each 25 mm interval carries the difference
of the endpoint currents divided by j omega. The cylindrical surface
estimate excludes the end faces and cannot resolve local edge fields.
"""
import csv
from math import pi
from pathlib import Path
from dipole import CELLS, LENGTH, RADIUS, solve

def main():
    freq = 100.0
    omega = 2*pi*freq*1e6
    eps = 8.8541878128e-12
    h = LENGTH/CELLS
    _, currents = solve(freq)
    q = [(i-j)/(1j*omega) for i,j in zip(currents, currents[1:])]
    upper = sum(q[CELLS//2:])
    assert abs(sum(q)) < 1e-22
    assert abs(upper - currents[CELLS//2]/(1j*omega)) < 1e-22
    assert max(abs(x+y) for x,y in zip(q, reversed(q))) < 1e-21
    with Path(__file__).with_name("dipole-charge.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["z_start_mm", "z_stop_mm", "Q_real_pC", "Q_imag_pC", "Q_peak_pC",
                         "line_peak_pC_per_m", "surface_peak_nC_per_m2", "normal_E_peak_V_per_m"])
        for i,value in enumerate(q):
            z = (i-CELLS//2)*h
            surface = abs(value)/(2*pi*RADIUS*h)
            writer.writerow([round(z*1000,6), round((z+h)*1000,6), value.real*1e12,
                             value.imag*1e12, abs(value)*1e12, abs(value)*1e12/h,
                             surface*1e9, surface/eps])
    print(f"Peak feed current {abs(currents[CELLS//2])*1e3:.4f} mA")
    print(f"Peak charge on one arm {abs(upper)*1e12:.4f} pC")
    print(f"Peak electron imbalance {abs(upper)/1.602176634e-19:.5g} electrons")
    print(f"Peak charge 375 to 400 mm above feed {abs(q[45])*1e12:.5f} pC")

if __name__ == "__main__":
    main()
