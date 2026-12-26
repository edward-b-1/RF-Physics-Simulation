# Time-domain simulations

Run the commands below from the repository root. The Maxwell solvers need only Node.js. The analysis and video scripts use Python with NumPy, Pillow and imageio-ffmpeg. The renderers use the Windows Segoe UI and Consolas fonts. Movies and CSV files go in `output/video`. The JSON intermediates go in `tmp/ringdown`.

Open [charge-flow.html](charge-flow.html) or [rod-ringdown.html](rod-ringdown.html) directly in a browser for the earlier interactive examples. The first uses current phasors from [dipole.py](../dipole.py). The second includes the two original 30 ns datasets.

## Setup and finite rod

```powershell
python -m pip install numpy pillow imageio-ffmpeg
New-Item -ItemType Directory -Force tmp/ringdown
node rod-decay.js 4 90 0.75 linear > tmp/ringdown/fine.json
python simulations/render.py --fixed
python simulations/render.py
python simulations/fourier.py
python simulations/analyse.py
```

The first video keeps both axes fixed. The second magnifies the spatial profile over time and writes the samples as CSV. For the optional mesh comparison, also generate `medium.json` and `check.json` with 2 and 3 cells per radius and a duration of 45 ns before running `analyse.py`.

The 1.50 m rod is one continuous perfect conductor of radius 15 mm in vacuum. It starts with a linear distribution of charge, +1 pC on the upper half and −1 pC on the lower half. The magnetic field is initially zero. See [rod-decay.js](../rod-decay.js) for the initial electric field and the energy balance. Each outermost bar includes the corresponding end cap.

The sinusoidal projections in the CSV use the 50 bin centers and the basis $\sin(n\pi z/L)$ for odd $n$. The analysis estimates complex frequencies shared by several projections by fitting a time shift on a truncated singular vector basis. Compare several ranks, meshes and time intervals to identify stable resonances. Weak numerical poles can also appear.

## Gaussian pulse

```powershell
node simulations/pulse.js 6
python simulations/pulse_video.py
```

Optional convergence checks use the same initial data.

```powershell
node simulations/pulse.js 2
node simulations/pulse.js 4
node simulations/pulse.js 2 192
python simulations/measure.py
```

The rod has the same radius as before. We approximate a very long conductor by an infinite cylinder with a 96 m periodic axial domain. The camera shows the central 32 m over 48 ns. A light signal travels 14.39 m in this time. There are no tips in this model. Doubling the period checks the effect of neighboring copies of the initial fields.

In cylindrical coordinates, define a flux function $P$ by

$$
E_r=-\frac{P_z}{2\pi\epsilon_0 r},\qquad
E_z=\frac{P_r}{2\pi\epsilon_0 r},\qquad
H_\phi=\frac{P_t}{2\pi r}.
$$

Charge alone does not fix the initial vacuum field. For one packet we choose $P_t=0$ and

$$
P(r,z,0)=-\frac{Q}{2}\operatorname{erf}\left(\frac{z}{\sqrt{2}\,s(r)}\right),\qquad
s(r)^2=\sigma^2+(r-a)^2 .
$$

Here $Q=1$ pC, $a=15$ mm and $\sigma=15$ cm. This gives a divergence-free vacuum field, a vanishing tangential electric field on the metal, and zero initial current. At the surface, $-P_z$ is a Gaussian line charge. The electric field extends beyond that charge distribution. Another preparation can produce different pulse shapes.

The solver periodizes $u=-P_z$, so its initial Fourier integrals are $Q\exp(-k^2s^2/2)$. Maxwell's equations give

$$
\frac{1}{c^2}\partial_t^2\widehat u
= r\partial_r\left(\frac{1}{r}\partial_r\widehat u\right)-k^2\widehat u,
\qquad \partial_r\widehat u(a,k,t)=0 .
$$

The solver uses a radial finite-volume stencil and centered leapfrog updates. It keeps the radial terms for every axial wavenumber. Only the radial domain of dependence of the wall is evaluated. The axial zero mode conserves total charge per period. The pulse can change shape without a prescribed wavelength-dependent speed.

The analysis reconstructs line charge on a 2.5 mm output grid for the movie, fits a parabola through the three samples around the right peak and interpolates the two nearest half-height crossings. Width measurements start at 2 ns to avoid the overlapping launch. From 2 to 48 ns the width grows from 39.64 to 41.18 cm. Width alone cannot separate changes in the relative amplitudes of spectral components from differences in their phase velocities. The CSV records the right peak and crossings. The first 2 ns play at one quarter of the later playback rate.
