# Model, discretization and uncertainty

## 1. Controlled geometry

We model a scalar anti-plane displacement u in a 384 by 128 strip. Density equals one. The matrix shear modulus equals one and the disk modulus equals 0.25. The corresponding wave speeds are one and one half. Units are reduced. No conversion to a physical alloy or frequency is assumed.

The domain has periodic transverse boundaries and traction-free longitudinal ends. The mesh is cell centered. The six column centers are 144, 160, 176, 192, 208 and 224. Select four distinct heights from 8, 24, …, 120 without replacement. Repeat them in every aligned column. In the matched geometry, shift each column after the first by a different draw from the discrete uniform distribution on 0 through 127, wrapping heights modulo 128. Draws can coincide. Disk radius is five. The minimum periodic separation between distinct centers is 16, preventing overlap.

This intervention preserves every longitudinal slice count and all within-column separations. It changes cross-column relationships. Different seeds can yield geometries equivalent under translation or reflection. The samples represent draws from the stated generator, not necessarily distinct symmetry classes.

## 2. Governing equation

With no body force and unit density the anti-plane shear equation is

$$
u_{tt}=\partial_x(\mu\partial_xu)+\partial_y(\mu\partial_yu).
$$

Here the symbol on the left is the second time derivative of displacement u. At a perfectly bonded interface both displacement and normal shear traction are continuous. Two half-cells in series give face modulus $2\mu_i\mu_j/(\mu_i+\mu_j)$. For each neighbor j add $\mu_{ij}(u_j-u_i)$ to the integrated cell force. A free end has no outgoing face contribution. Both endpoints of an interior face receive opposite forces. This makes the discrete force operator F symmetric and negative semidefinite.

For spacing h and step Δt the update is

$$
u^{m+1}=2u^m-u^{m-1}+(\Delta t/h)^2 F u^m.
$$

The maximum propagation speed is one. The four-neighbor stencil has an upper bound of eight on the spectrum of −F. The code requires Δt/h below $1/\sqrt{2}$. The reference grid uses h = 1 and Δt = 0.5. The clean transverse Fourier mode with phase q obeys $\sin(\omega\Delta t/2)=(\Delta t/h)|\sin(q/2)|$. A unit test compares the predicted update with the implemented stencil.

## 3. Launch and measurement

Use the envelope $\exp[-r^2/(2\cdot16^2)]\cos(2\pi r/\lambda)$ with $r=x-80-t$. Evaluate it at time zero and at −Δt. This initializes a predominantly right-moving plane pulse sampled from the continuum solution. A small mismatch to the discrete dispersion remains. The clean reference uses the same initialization. Each carrier has finite bandwidth, and the fixed envelope contains different numbers of cycles for different wavelengths.

The receiver samples the two columns straddling x = 264 and averages displacement across this face. First differences in time give a half-step velocity v. Write angle brackets for a transverse mean, and let Z be the sum over time of the clean mean squared velocity.

$$
I=\frac{\sum_m\langle v_m^2\rangle}{Z},\qquad
I_0=\frac{\sum_m\langle v_m\rangle^2}{Z},\qquad S=I_0/I.
$$

Cauchy–Schwarz bounds S between zero and one. The time centroid weights the half-step sample times by mean squared velocity. It is not a first-arrival estimate. Velocity proxies can include oblique and backward waves. Signed mechanical power would require traction as well as velocity.

For each time sample take a real FFT along y. Sum the squared magnitudes over time and double the nonzero positive-frequency terms excluding the even-grid Nyquist mode. Normalize by the sum over the resulting bins. The zero-mode fraction must reproduce S. This is a transverse decomposition of the receiver, not a temporal frequency spectrum.

## 4. Energy balance

Let a and b be consecutive displacement levels. With cell area h² included, the exact leapfrog invariant is

$$
E_{m-1/2}=\tfrac12(h/\Delta t)^2\|b-a\|^2-\tfrac12 a^T F b.
$$

Substitute the update for the next level and use symmetry of F. The kinetic change cancels the difference of cross-time elastic terms. The cross term can be written as a sum over faces of the product of the two displacement differences times the face modulus. Assign half of each term to each adjacent cell. Local terms need not be positive at every instant even though total energy stays positive under the stability condition.

Partition the strip at x = 130 and 246, sum the local energies and divide by the initial invariant. Table times label the later displacement level b, so the energy corresponds to time t − Δt/2. These are stored fractions at a finite time. They do not represent asymptotic transmission coefficients. The longitudinal ends reflect. The nominal arrival of the pulse center at the far end of a clean strip is t = 304, after the observation window. The Gaussian is not compactly supported, and energy already crossing into the right region remains in that region unless it returns past x = 246.

## 5. Uncertainty and replication

For every fixed wavelength and metric form shifted minus aligned within each seed. Draw complete pairs with replacement 5,000 times, using seed 912, and report the 2.5 and 97.5 percentiles of resampled mean differences. This preserves dependence within a pair. Time comparisons use late minus early differences within seeds. The sweep contains many comparisons. Its intervals are pointwise and exploratory. The separate replication fixes the early and late times and the long wavelength selected after examining the first ensemble.

The refinement table repeats seeds 100 and 101 under (h, Δt) equal to (1, 0.5), (1, 0.25) and (0.5, 0.25). Compare the first two to isolate time error. Compare the last two at equal time step to see the combined effects of spatial resolution and disk rasterization. The area approaches the ideal value of 600π from 1,920 to 1,896. Resolution sensitivity at wavelength 36 remains untested. Energy conservation alone cannot bound phase error.

## 6. Independent extensions

A useful next study would log signed shear work at both slab boundaries and compare its integrated value with the regional energy change. Derive the correct half-step velocity and average traction consistently. A separate test could use a longer domain and late observation times to distinguish long-lived scattering from an apparent transmission deficit. Keep the endpoints fixed before sampling new seeds.

For background on finite difference wave propagation see [LeVeque, Finite Difference Methods for Ordinary and Partial Differential Equations](https://faculty.washington.edu/rjl/fdmbook/). The equations above specify this project's implementation. No published measurement or external dataset was used to construct the reported results.
