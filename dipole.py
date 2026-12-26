"""A small frequency-domain Maxwell solver for one straight wire in vacuum.

Run 'python dipole.py' with Python 3.9+ and no third-party packages.
Convention: peak phasors, exp(+j omega t). SI units except frequencies in MHz.
The wire is perfectly conducting. Use only with a << mesh spacing << wavelength.
"""
import cmath
import math
from math import pi

C = 299_792_458.0
ETA = 376.730313668     # vacuum wave impedance, ohms
LENGTH = 1.5            # total length, metres
RADIUS = 0.001          # wire radius, metres
CELLS = 60              # even so the middle node is the feed


def simpson(f, lo, hi, n=64):
    """Integrate a real or complex function using an even number of intervals."""
    step = (hi - lo) / n
    total = f(lo) + f(hi)
    for i in range(1, n):
        total += (4 if i % 2 else 2) * f(lo + i * step)
    return step * total / 3


def coupling(m, h, a, k):
    """Mutual impedance of two triangular current basis functions m cells apart.

    Each triangle B is 1 at its node and 0 one cell either side. Testing the
    electric field integral equation with these same triangles gives
    Z_mn = j eta/k * integral integral G [k^2 B_m B_n - B'_m B'_n] dz dz'.
    G is the outgoing Green function exp(-jkR)/(4 pi R). Approximate sources
    on the wire axis and observe on its surface, R^2 = (z-z')^2 + a^2.

    Since G only depends on separation s, integrate over common translation
    analytically. The triangle overlap is h F(x), x = |s/h - m|, where
    F is a cubic spline. The derivative overlap is -F''(x)/h.
    """
    def integrand(u):
        # s = a sinh(u) makes ds/R = du even through the narrow self peak.
        s = a * math.sinh(u)
        r = a * math.cosh(u)
        x = abs(s / h - m)
        if x < 1:
            overlap = 2/3 - x*x + x**3/2
            second = -2 + 3*x
        else:
            overlap = (2-x)**3 / 6
            second = 2-x
        return cmath.exp(-1j*k*r) * (k*k*h*overlap + second/h)

    # Split at all polynomial breakpoints.
    knots = [math.asinh((m+i)*h/a) for i in range(-2, 3)]
    value = sum(simpson(integrand, x, y) for x, y in zip(knots, knots[1:]))
    return 1j * ETA * value / (4*pi*k)


def linear_solve(A, b):
    """Gaussian elimination with partial pivoting. Overwrites A and b."""
    n = len(b)
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[p] = A[p], A[i]
        b[i], b[p] = b[p], b[i]
        for r in range(i+1, n):
            factor = A[r][i] / A[i][i]
            for j in range(i+1, n):
                A[r][j] -= factor * A[i][j]
            b[r] -= factor * b[i]
    for i in reversed(range(n)):
        b[i] = (b[i] - sum(A[i][j]*b[j] for j in range(i+1, n))) / A[i][i]
    return b


def solve(mhz, length=LENGTH, radius=RADIUS, cells=CELLS):
    """Return input impedance and complex current at every node, bottom first."""
    if cells < 4 or cells % 2 or min(length, radius, mhz) <= 0:
        raise ValueError("Use positive geometry and frequency, and even cells >= 4.")
    h = length / cells
    k = 2*pi*mhz*1e6/C
    # There is no unknown at either tip. Every interior node affects every other.
    n = cells - 1
    row = [coupling(m, h, radius, k) for m in range(n)]
    Z = [[row[abs(i-j)] for j in range(n)] for i in range(n)]
    voltage = [0j] * n
    voltage[n//2] = 1.0  # 1 V peak ideal delta-gap feed
    current = [0j] + linear_solve(Z, voltage) + [0j]
    return 1 / current[cells//2], current


def intensity(theta, mhz, current, length=LENGTH):
    """Time-averaged radiated power per steradian at polar angle theta (radians)."""
    h = length / (len(current)-1)
    k = 2*pi*mhz*1e6/C
    q = k * math.cos(theta)
    x = q*h/2
    # Integrate each triangular basis times exp(+j q z) exactly.
    area = h * ((math.sin(x)/x)**2 if x else 1)
    moment = area * sum(I * cmath.exp(1j*q*(i*h-length/2))
                        for i, I in enumerate(current))
    rE = 1j * ETA * k * math.sin(theta) * moment / (4*pi)
    return abs(rE)**2 / (2*ETA)


def resonance(lo=90., hi=110., **geometry):
    """Bisect the reactance zero around the first resonance."""
    x = lambda f: solve(f, **geometry)[0].imag
    if not x(lo) < 0 < x(hi):
        raise ValueError("Choose a frequency bracket around the first resonance.")
    for _ in range(14):
        mid = (lo+hi)/2
        if x(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (lo+hi)/2


def main():
    print(f"Free-space dipole, {LENGTH} m long, {1000*RADIUS:g} mm radius, 1 V peak")
    print("  MHz      R (ohm)    X (ohm)    |I_feed| (mA)   P_in (mW)")
    for f in range(90, 111, 2):
        z, I = solve(f)
        feed = I[CELLS//2]
        print(f"{f:5} {z.real:11.2f} {z.imag:10.2f} {1000*abs(feed):14.2f} {500*feed.real:12.3f}")
    f0 = resonance()
    z0, _ = solve(f0)
    print(f"First resonance near {f0:.2f} MHz, R = {z0.real:.1f} ohm")

    f = C / (2*LENGTH) / 1e6
    print(f"\nGeometric half wave at {f:.4f} MHz")
    for n in (20, 40, CELLS, 80):
        z, _ = solve(f, cells=n)
        print(f"{n:3} cells    Z_in = {z.real:.2f} {z.imag:+.2f}j ohm")
    z, I = solve(f)
    feed = I[CELLS//2]
    print("\nUpper arm, relative to the feed current")
    print(" z (m)     |I/I_feed|    phase (deg)    cosine model")
    for i in range(CELLS//2, CELLS+1, max(1, CELLS//20)):
        pos = LENGTH*(i/CELLS - 0.5)
        ratio = I[i]/feed
        phase = f"{math.degrees(cmath.phase(ratio)):.1f}" if ratio else "undefined"
        print(f"{pos:6.3f} {abs(ratio):13.3f} {phase:>14} {math.cos(pi*pos/LENGTH):12.3f}")

    U = lambda theta: intensity(theta, f, I)
    power = 2*pi*simpson(lambda t: U(t)*math.sin(t), 0, pi, 180)
    print(f"\nInput {500*feed.real:.5f} mW, radiated {1000*power:.5f} mW")
    print(f"Broadside directivity {10*math.log10(4*pi*U(pi/2)/power):.2f} dBi")
    print("Polar angle from upward axis, intensity relative to broadside")
    for angle in range(0, 91, 15):
        print(f"{angle:3} deg   {U(math.radians(angle))/U(pi/2):7.2%}")


if __name__ == "__main__":
    main()
