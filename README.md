# How can a perfectly conducting wire absorb power from a source?

Run **python dipole.py** in this directory. Python 3.9 or newer is enough. The calculation takes a vertical wire in vacuum, applies a sinusoidal voltage, solves for current along the wire, and integrates the outgoing power over a sphere.

For the analytical model, open [the field animation](dipole-fields.html) in a browser. The [readable source](dipole-fields.source.html) contains the field calculation and drawing code. The two models meet in section 2, where you can compare the approximate radiation pattern with the output of [the Python solver](dipole.py).

Start with two lines of output. At the geometric half wavelength, the 1 V peak source supplies about 4.65 mW and a distant sphere receives about 4.65 mW. There is no heating in this model. Where does the apparent resistance at the terminals come from?

## 1. Set the problem before choosing a solver

The vertical coordinate z runs from −0.75 m to +0.75 m along the wire. Its radius a is 1 mm. A very small break at the center separates the two terminals. Drive them with a sinusoidal voltage of peak amplitude 1 V and frequency f.

$$
v(t)=V_0\cos(\omega t),\qquad \omega=2\pi f.
$$

This idealization omits the feed cable, support and source resistance. A real cable can carry current on its exterior and act as another part of the antenna.

We want the steady periodic state after turn-on transients have left. A complex amplitude (a phasor) encodes magnitude and phase. Take the real part to recover the physical current at a particular time.

$$
i(z,t)=\mathrm{Re}\left\{I(z)e^{j\omega t}\right\},\qquad j^2=-1.
$$

Differentiating the exponential with respect to time multiplies it by jω. This lets us solve for a spatial distribution once at each frequency.

In vacuum Maxwell's equations are

$$
\nabla\cdot\mathbf E=\rho/\epsilon_0,\qquad \nabla\cdot\mathbf B=0.
$$

$$
\nabla\times\mathbf E=-j\omega\mathbf B,\qquad \mathbf B=\mu_0\mathbf H.
$$

$$
\nabla\times\mathbf H=\mathbf J+j\omega\epsilon_0\mathbf E.
$$

Here ρ is charge per volume and **J** is conduction current density. The last equation is the Ampère–Maxwell law. The displacement current density is proportional to the time derivative of the **electric field**. A time derivative of **charge density** appears when we take the divergence of this law and use Gauss's law.

$$
0=\nabla\cdot\mathbf J+j\omega\rho.
$$

For a thin wire with charge per length q, the same conservation law becomes

$$
\frac{d I}{dz}=-j\omega q.
$$

Integrate over the upper arm with zero current at the top.

$$
j\omega Q_{\mathrm{upper}}=I(0).
$$

In time, the feed current is the rate of change of charge on that arm. The bottom arm carries equal and opposite net charge. The changing electric field in vacuum contributes the displacement current term in Maxwell's equation even though no electrons cross the vacuum.

## 2. First assume the current

Use wavelength λ = c/f, wave number k = 2π/λ and total length L = 1.50 m. At L = λ/2 a useful starting approximation is

$$
I(z)=I_0\cos(\pi z/L).
$$

It vanishes at both tips. Its spatial derivative is steepest there, which explains the large oscillating charge density near the tips. This is a standing-wave approximation. Open ends alone do not determine the shape.

Each small piece radiates. For a distant observer at radius r and polar angle θ from the upward axis, the distance from an element at z′ and the resulting phase relative to the center are approximately

$$
R\simeq r-z'\cos\theta,\qquad \Delta\phi\simeq kz'\cos\theta.
$$

The far electric field follows by adding the contributions with these phases.

$$
E_\theta \simeq
\frac{j\eta_0 k e^{-jkr}}{4\pi r}\sin\theta
\int_{-L/2}^{L/2} I(z')e^{jkz'\cos\theta}\,dz'.
$$

The vacuum wave impedance is η₀ ≈ 377 Ω. The projection of a vertical current onto the plane transverse to propagation supplies the sin θ factor. The integral accounts for interference. Sideways, all elements in the cosine model add in phase. Along the axis, the projection vanishes. Rotating the vertical cut around the wire gives a doughnut-shaped power pattern.

**Try the integral.** Substitute the cosine, write it as two complex exponentials and integrate. The electric field relative to the sideways value should be

$$
F(\theta)=\frac{\cos[(\pi/2)\cos\theta]}{\sin\theta}.
$$

At either pole use the limit, zero. At 60° the relative power |F|² is 2/3. Compare with the last few lines of the solver output. The numerical calculation uses the solved current, so the agreement is approximate.

For the near field, the far-field formula above is inadequate. For the same assumed half-wave current the magnetic field encircling the wire is

$$
H_\phi=\frac{j I_0}{4\pi s}\left(e^{-jkR_+}+e^{-jkR_-}\right).
$$

Here s is perpendicular distance from the axis and the two distances to the tips are

$$
R_\pm=\sqrt{s^2+(z\mp L/2)^2}.
$$

This ideal line-source expression applies off the wire. The two distances appear after integrating over the entire current distribution. They do not mean that only the tips emit waves. See [Orfanidis, Near Fields of Linear Antennas, section 25.1](https://eceweb1.rutgers.edu/~orfanidi/ewa/ch25.pdf).

### How the animation obtains the other field

Imagine a vertical cut through the wire. The magnetic field circles the wire, so it passes through the cut. The electric field lies in the cut. In the vacuum surrounding the wire, conduction current density is zero. The Ampère–Maxwell law then gives the radial and axial electric components from the spatial variation of the magnetic field.

$$
E_s=-\frac{1}{j\omega\epsilon_0}\frac{\partial H_\phi}{\partial z},
\qquad
E_z=\frac{1}{j\omega\epsilon_0 s}\frac{\partial(s H_\phi)}{\partial s}.
$$

In the animation source, **electricPhasor** evaluates these derivatives analytically. **resize** stores the complex amplitudes at the drawing locations. **paint** and **drawElectric** take a snapshot at the selected phase. For any field component with complex amplitude A and cycle phase ψ, the snapshot is

$$
\mathrm{Re}\{A e^{j\psi}\}=\mathrm{Re}(A)\cos\psi-\mathrm{Im}(A)\sin\psi.
$$

The animation uses a 3 m wavelength, with phase measured from peak upward feed current. Color intensity and arrow length are compressed separately. Use them to compare directions and timing. At 90° the feed current is zero, yet the fields away from the wire still reflect earlier parts of the cycle.

### Where the magnetic field went in the wave equation

In vacuum away from charges and currents, take the curl of Faraday's law and use the Ampère–Maxwell law to eliminate the magnetic field.

$$
\nabla\times(\nabla\times\mathbf E)
=-\partial_t(\nabla\times\mathbf B)
=-\mu_0\epsilon_0\partial_t^2\mathbf E.
$$

The curl of a curl is the gradient of the divergence minus the Laplacian. The divergence vanishes here. Reversing the order of the two curl laws gives the corresponding equation for the magnetic field.

$$
\nabla^2\mathbf E=\frac{1}{c^2}\partial_t^2\mathbf E,
\qquad
\nabla^2\mathbf B=\frac{1}{c^2}\partial_t^2\mathbf B.
$$

Both fields propagate at c. Their allowed combinations still have to satisfy the original first-order Maxwell equations. See [University of Chicago, Electromagnetic Waves](https://ultracold.uchicago.edu/sites/default/files/2020_143b/2020P143bHandout10.pdf).

## 3. Now let the voltage determine the current

This is the difficult part. On a perfect conductor the tangential electric field vanishes outside the feed. The unknown charge and current must produce just the fields needed to meet this boundary condition. Waves must propagate outwards at infinity.

The outgoing Green function builds in that last condition. It is the response of the scalar wave equation to a point source at a single frequency. The thin-wire approximation places sources on the axis and observes on the surface.

$$
G(R)=\frac{e^{-jkR}}{4\pi R},\qquad R=\sqrt{(z-z')^2+a^2}.
$$

The vector and scalar potentials determine the axial electric field.

$$
A_z=\mu_0\int G I(z')\,dz',\quad
\Phi=\frac{1}{\epsilon_0}\int G q(z')\,dz'.
$$

$$
E_z^{\mathrm{self}}=-j\omega A_z-\partial_z\Phi.
$$

Eliminate q by charge conservation. Represent the voltage source as a vanishingly short gap with a finite voltage integral. Require the self-field to cancel the applied field.

$$
q=-\frac{I'}{j\omega},\qquad E_z^{\mathrm{self}}+V_0\delta(z)=0.
$$

Approximate the current by a chain of straight segments. Each triangular basis function peaks at one node and falls to zero at its neighbors.

$$
I(z)\simeq\sum_n I_n B_n(z).
$$

Multiply the field equation by each testing triangle in turn and integrate along the wire. Integration by parts moves the scalar potential derivative onto the testing triangle. The boundary term vanishes because the triangles are zero at the tips. This gives

$$
\sum_n Z_{mn}I_n=V_0 B_m(0).
$$

$$
Z_{mn}=\frac{j\eta_0}{k}\iint G(R)
\left[k^2 B_m(z)B_n(z')-B'_m(z)B'_n(z')\right]dz\,dz'.
$$

This is the **method of moments** with Galerkin testing. Each matrix entry measures how one possible current shape affects the electric field sampled by another. The second term comes from charge. For further background see [Method of Moments for Thin Wire Antennas](https://empossible.net/wp-content/uploads/2019/08/Lecture-9c-Method-of-Moments-for-Thin-Wire-Antennas.pdf).

In **dipole.py**, read the functions in this order.

1. **solve** builds the system. Only the middle triangle is nonzero at the feed. Symmetry and equal spacing mean the coupling depends only on node separation.
2. **coupling** evaluates the double integral using the overlap of two shifted triangles to remove one integration. The other integral uses Simpson's rule.
3. **linear_solve** finds all interior currents at once. Their phases may differ. Divide the applied voltage by the feed current to get the complex input impedance.
4. **intensity** evaluates the far-field integral from section 2 with the calculated current. The integral of each triangle against a complex exponential is available analytically.

## 4. Check energy and resonance

The real, instantaneous fields give the Poynting vector, the energy flux per unit area. In the far zone the electric and magnetic phasors have a simple ratio.

$$
\mathbf S(t)=\mathbf E(t)\times\mathbf H(t),\qquad H_\phi\simeq E_\theta/\eta_0.
$$

For peak phasors the time-averaged power crossing a sphere is

$$
P_{\mathrm{rad}}=2\pi\int_0^\pi \frac{r^2|E_\theta|^2}{2\eta_0}\sin\theta\,d\theta.
$$

The 1/r fall in field amplitude precisely compensates for the growing sphere area after squaring. Compare with the power delivered at the feed.

$$
P_{\mathrm{in}}=\tfrac12\mathrm{Re}\left\{V_0 I(0)^*\right\},\qquad
R_{\mathrm{rad}}=\frac{2P_{\mathrm{rad}}}{|I(0)|^2}.
$$

With no losses, radiation resistance accounts for the entire real input resistance. Agreement checks internal consistency. A physical antenna can still differ because of the feed, finite conductivity and nearby objects.

$$
Z_{\mathrm{in}}=\frac{V_0}{I(0)}=R+jX.
$$

**Resonance** occurs when the reactance X is zero. Inspect 94, 96 and 98 MHz. Current leads voltage below this first crossing and lags above it. The resistance also changes with frequency, so peak current at fixed voltage need not occur exactly at resonance. Matching a 50 Ω source also requires the right resistance.

## 5. Change one thing at a time

* **Scale the geometry.** Run **python -c "import dipole as d; print(d.resonance(180,220,length=0.75,radius=0.0005))"**. Halving all dimensions doubles the resonant frequency. Keeping the original radius instead changes the proportions.
* **Change the mesh.** Compare the impedance for 20, 40, 60 and 80 cells. Keep spacing much larger than the radius and much smaller than a wavelength. Arbitrarily fine subdivision breaks the assumptions of this simplified thin-wire kernel.
* **Replace the lower arm.** Open **dipole.nec** and **monopole.nec** separately in [4nec2](https://qsl.net/4nec2/Home.htm) with the NEC-2 engine. Both specify 90 to 110 MHz sweeps and vertical radiation cuts. The monopole uses a 0.5 V feed so that the ideal image problem has the same current as the 1 V dipole. Expect roughly half the impedance, half the total power, and the same upper-hemisphere field at equal current. Directivity doubles because the power occupies half the solid angle. The first-segment feed differs slightly from an ideal point feed. See [image theory for a monopole](https://antenna-theory.com/antennas/monopole.php) and the [NEC examples](https://nec2.org/part_3/examples/examp1-4.html).
* **Introduce real ground.** First raise the entire dipole above a flat half-space. Vary its height, then the soil's relative permittivity and conductivity. This separates reflection from the problem of how to connect a rod to soil. A finite metal plate or radial wires are another experiment. Earth curvature belongs to a later study of long propagation paths.
