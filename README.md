# How can a perfectly conducting wire absorb power from a source?

Run **python dipole.py** in this directory. Python 3.9 or newer is enough. The calculation takes a vertical wire in vacuum, applies a sinusoidal voltage, solves for current along the wire, and integrates the outgoing power over a sphere.

Start with two lines of output. At the geometric half wavelength, the 1 V peak source supplies about 4.65 mW and a distant sphere receives about 4.65 mW. There is no heating in this model. Where does the apparent resistance at the terminals come from?

## 1. Set the problem before choosing a solver

The wire extends from $z=-0.75$ m to $+0.75$ m, with radius $a=1$ mm. A very small break at the center separates the two terminals. Drive them with $v(t)=V_0\cos(\omega t)$, where $\omega=2\pi f$ and $V_0=1$ V. This idealization omits the feed cable, support and source resistance. A real cable can carry current on its exterior and act as another part of the antenna.

We want the steady periodic state after turn-on transients have left. In complex notation the physical current is $\mathrm{Re}\{I(z)e^{j\omega t}\}$, where $j^2=-1$. A time derivative becomes multiplication by $j\omega$. Complex amplitudes encode both magnitude and phase.

In vacuum Maxwell's equations are

$$
\nabla\cdot\mathbf E=\rho/\epsilon_0,\qquad \nabla\cdot\mathbf B=0,
$$
$$
\nabla\times\mathbf E=-j\omega\mathbf B,\qquad
\nabla\times\mathbf H=\mathbf J+j\omega\epsilon_0\mathbf E,
\qquad \mathbf B=\mu_0\mathbf H.
$$

Here $\rho$ is charge per volume and $\mathbf J$ is conduction current density. Take the divergence of the last curl equation. Since the divergence of a curl vanishes, Gauss's law gives $\nabla\cdot\mathbf J=-j\omega\rho$. For a thin wire with charge per length $q$, this becomes

$$
\frac{d I}{dz}=-j\omega q.
$$

Integrating over the upper arm with zero current at the top gives $j\omega Q_{\rm upper}=I(0)$. In time, the feed current is the rate of change of charge on that arm. The bottom arm carries equal and opposite net charge. The changing electric field in vacuum contributes the displacement current term in Maxwell's equation even though no electrons cross the vacuum.

## 2. First assume the current

Define $\lambda=c/f$, $k=2\pi/\lambda$ and $L=1.50$ m. When $L=\lambda/2$ a useful starting approximation is

$$
I(z)=I_0\cos(\pi z/L).
$$

It vanishes at both tips. Its spatial derivative is steepest there, which explains the large oscillating charge density near the tips. This is a standing-wave approximation. Open ends alone do not determine the shape.

Each small piece radiates. The distance from an element at $z'$ to a distant observer at polar angle $\theta$ is approximately $r-z'\cos\theta$. The propagation delay therefore supplies a relative phase $kz'\cos\theta$. The far electric field is

$$
E_\theta \simeq
\frac{j\eta_0 k e^{-jkr}}{4\pi r}\sin\theta
\int_{-L/2}^{L/2} I(z')e^{jkz'\cos\theta}\,dz',
\qquad \eta_0=\sqrt{\mu_0/\epsilon_0}.
$$

There are two separate effects. The projection of a vertical current onto the plane transverse to propagation supplies $\sin\theta$. The integral accounts for interference. Sideways, all elements in the cosine model add in phase. Along the axis, the projection vanishes. Rotating the vertical cut around the wire gives a doughnut-shaped power pattern.

**Try the integral.** Substitute the cosine, write it as two complex exponentials and integrate. The electric field relative to the sideways value should be

$$
F(\theta)=\frac{\cos[(\pi/2)\cos\theta]}{\sin\theta}.
$$

At either pole use the limit, zero. At $60^\circ$ the relative power $|F|^2$ is $2/3$. Compare with the last few lines of the solver output. The numerical calculation uses the solved current, so the agreement is approximate.

For the near field, the far-field formula above is inadequate. For the same assumed half-wave current the magnetic field encircling the wire is

$$
H_\phi=\frac{j I_0}{4\pi s}\left(e^{-jkR_+}+e^{-jkR_-}\right),
\quad R_\pm=\sqrt{s^2+(z\mp L/2)^2},
$$

where $s$ is perpendicular distance from the axis. This ideal line-source expression applies off the wire. The two distances appear after integrating over the entire current distribution. They do not mean that only the tips emit waves. See [Orfanidis, Near Fields of Linear Antennas, section 25.1](https://eceweb1.rutgers.edu/~orfanidi/ewa/ch25.pdf).

## 3. Now let the voltage determine the current

This is the difficult part. On a perfect conductor the tangential electric field vanishes outside the feed. The unknown charge and current must produce just the fields needed to meet this boundary condition. Waves must propagate outwards at infinity.

The outgoing Green function $G(R)=e^{-jkR}/(4\pi R)$ builds in that last condition. It is the response of the scalar wave equation to a point source at a single frequency. In the thin-wire approximation take $R=\sqrt{(z-z')^2+a^2}$, placing sources on the axis and observing on the surface. The vector and scalar potentials give

$$
A_z=\mu_0\int G I(z')\,dz',\quad
\Phi=\frac{1}{\epsilon_0}\int G q(z')\,dz',\quad
E_z^{\rm self}=-j\omega A_z-\partial_z\Phi.
$$

Substitute $q=-I'/(j\omega)$ and require $E_z^{\rm self}+E_z^{\rm applied}=0$. Model the impressed field as $V_0\delta(z)$, a vanishingly short gap with a finite voltage integral. Approximate the current by a chain of straight segments, $I(z)=\sum_n I_n B_n(z)$, with a triangular function $B_n$ that peaks at node $n$ and falls to zero at its neighbors.

Multiply the field equation by each $B_m$ and integrate along the wire. Integration by parts moves the scalar potential derivative onto $B_m$. The boundary term vanishes because the triangles are zero at the tips. This gives

$$
\sum_n Z_{mn}I_n=V_0 B_m(0),
$$
$$
Z_{mn}=\frac{j\eta_0}{k}\iint G(R)
\left[k^2 B_m(z)B_n(z')-B'_m(z)B'_n(z')\right]dz\,dz'.
$$

This is the **method of moments** with Galerkin testing. Each matrix entry measures how one possible current shape affects the electric field sampled by another. The second term comes from charge. For further background see [Method of Moments for Thin Wire Antennas](https://empossible.net/wp-content/uploads/2019/08/Lecture-9c-Method-of-Moments-for-Thin-Wire-Antennas.pdf).

In **dipole.py**, read the functions in this order.

1. **solve** builds the system. Only the middle triangle is nonzero at the feed. Symmetry and equal spacing mean the coupling depends only on node separation.
2. **coupling** evaluates the double integral using the overlap of two shifted triangles to remove one integration. The other integral uses Simpson's rule.
3. **linear_solve** finds all interior currents at once. Their phases may differ. The feed gives $Z_{\rm in}=V_0/I(0)=R+jX$.
4. **intensity** evaluates the far-field integral from section 2 with the calculated current. The integral of each triangle against a complex exponential is available analytically.

## 4. Check energy and resonance

The Poynting vector $\mathbf E\times\mathbf H$ gives instantaneous energy flux. In the far field $H_\phi\simeq E_\theta/\eta_0$. For peak phasors the time-averaged power crossing a sphere is

$$
P_{\rm rad}=2\pi\int_0^\pi \frac{r^2|E_\theta|^2}{2\eta_0}\sin\theta\,d\theta.
$$

The $1/r$ fall in field amplitude precisely compensates for the growing sphere area after squaring. Compare with $P_{\rm in}=\mathrm{Re}\{V_0 I(0)^*\}/2$. With no losses, $R_{\rm rad}=2P_{\rm rad}/|I(0)|^2$ accounts for the entire real input resistance. Agreement checks internal consistency. A physical antenna can still differ because of the feed, finite conductivity and nearby objects.

**Resonance** occurs when $X=0$. Inspect 94, 96 and 98 MHz. Current leads voltage below this first crossing and lags above it. The resistance also changes with frequency, so peak current at fixed voltage need not occur exactly at resonance. Matching a 50 ohm source also requires the right resistance.

## 5. Change one thing at a time

* **Scale the geometry.** Run **python -c "import dipole as d; print(d.resonance(180,220,length=0.75,radius=0.0005))"**. Halving all dimensions doubles the resonant frequency. Keeping the original radius instead changes the proportions.
* **Change the mesh.** Compare the impedance for 20, 40, 60 and 80 cells. Keep spacing much larger than the radius and much smaller than a wavelength. Arbitrarily fine subdivision breaks the assumptions of this simplified thin-wire kernel.
* **Replace the lower arm.** Open **dipole.nec** and **monopole.nec** separately in [4nec2](https://qsl.net/4nec2/Home.htm) with the NEC-2 engine. Both specify 90 to 110 MHz sweeps and vertical radiation cuts. The monopole uses a 0.5 V feed so that the ideal image problem has the same current as the 1 V dipole. Expect roughly half the impedance, half the total power, and the same upper-hemisphere field at equal current. Directivity doubles because the power occupies half the solid angle. The first-segment feed differs slightly from an ideal point feed. See [image theory for a monopole](https://antenna-theory.com/antennas/monopole.php) and the [NEC examples](https://nec2.org/part_3/examples/examp1-4.html).
* **Introduce real ground.** First raise the entire dipole above a flat half-space. Vary its height, then the soil's relative permittivity and conductivity. This separates reflection from the problem of how to connect a rod to soil. A finite metal plate or radial wires are another experiment. Earth curvature belongs to a later study of long propagation paths.
