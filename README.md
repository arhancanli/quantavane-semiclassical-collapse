# Trapped spheres in exact solutions of the semiclassical Einstein equation with a regular centre

**Arhan Canli** (Quantavane, arhan@quantavane.com). Preprint, 24 December 2026, version 1.0: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed.

## The question
In the semiclassical Einstein equation the metric is classical, and its source is the mean value of the stress tensor of quantum fields. The equation contains the metric with up to four derivatives, and the state of the fields. Which solutions of the classical Einstein equations with a scalar field are limits of solutions of this equation, in all components and also at a regular centre? Is there an example, in one fixed theory, that begins with a ball of regular data in which 2m/r is small everywhere, and contains a trapped sphere later?

## What was known before
- **H. Gottschalk, D. Siemssen** ([1809.03812](https://arxiv.org/abs/1809.03812), Ann. Henri Poincaré 2021): homogeneous metrics with flat slices, as an initial value problem. Theorem 5.11 there gives smooth solutions with a Hadamard state, also for contracting data and for every curvature coupling. By an elementary remark (Section 1.4 of our paper) some of these solutions contain a ball around a regular centre without trapped spheres of symmetry, whose domain of dependence contains a trapped one, also in one fixed theory and for every radius. In this argument 2m/r is close to 1 at the edge of the ball. **So it is not new as such that a sphere becomes trapped in an exact solution with a regular centre.**
- **E.-A. Kontou, P. Meda** ([2612.37425](https://arxiv.org/abs/2612.37425), December 2026): homogeneous balls with their centre and a massless conformally coupled field, as an initial value problem with a proof of existence and uniqueness; numerically some of them cross their apparent horizon and end in a singularity. For one value of a renormalisation constant the solution is explicit, with outer spheres that can be trapped from the beginning.
- Other homogeneous metrics: **N. Pinamonti, D. Siemssen** ([1309.6303](https://arxiv.org/abs/1309.6303)), **P. Meda, N. Pinamonti, D. Siemssen** ([2007.14665](https://arxiv.org/abs/2007.14665)). Static metrics: **K. Sanders** ([2007.14311](https://arxiv.org/abs/2007.14311)).
- **B. A. Juárez-Aubry** ([2412.08402](https://arxiv.org/abs/2412.08402)): solutions without symmetry for the curvature coupling 1/2 and analytic data; whether the two-point functions are positive is left open there.
- **B. Berczi, P. M. Saffin, S.-Y. Zhou** ([2010.10142](https://arxiv.org/abs/2010.10142), [2111.11400](https://arxiv.org/abs/2111.11400)) and **J. N. Guenther, C. Hoelbling, L. Varnhorst** ([2010.13215](https://arxiv.org/abs/2010.13215), [2111.15562](https://arxiv.org/abs/2111.15562)): collapse of a quantum scalar field in a coherent state, computed numerically with regularised equations, including the centre. The idea that the classical field is the mean value and the fluctuations are the correction is used there.
- **A. Strohmaier** ([2508.00487](https://arxiv.org/abs/2508.00487)): Hadamard states for smooth families of metrics; used here.
- **D. Christodoulou** (1991), **X. Yu** ([2611.14315](https://arxiv.org/abs/2611.14315)): trapped spheres from regular data in classical solutions with a scalar field; in Yu's paper with 2m/r as small as one likes at first, for a field with mass and a homogeneous ball.
- **V. M. Braun, S. E. Derkachov, G. P. Korchemsky, A. N. Manashov** ([hep-ph/9902375](https://arxiv.org/abs/hep-ph/9902375)) and **V. M. Braun, A. N. Manashov, J. Rohrwild** ([0908.1684](https://arxiv.org/abs/0908.1684)): the integral operators that we invert in flat space (Lemma 9) are known from the evolution equations of light-ray operators in quantum chromodynamics, with the method that gives the inverse.

## What this paper proves
1. **Theorem 2.** Near each smooth spherically symmetric solution of the classical Einstein–scalar equations with a regular centre, on a compact piece that ends at a retarded time, there are, if GN is small, a metric and a Hadamard state of N massless minimally coupled scalar fields that satisfy the semiclassical Einstein equation in all components, the centre included. The smallness is uniform in the renormalisation constants, up to an explicit factor.
2. **Theorem 1.** One theory: Λ = 0 and N, G, c₃, c₄, ℓ₀ are fixed. For each η in (0,1] and each r₀ ≥ r₁(η) there is such a solution that contains a ball with a regular centre and with 2m/r ≤ η on every sphere, and to its future a trapped sphere of a radius between r₀/2 and r₀. An ingoing shell of the mean field makes it trapped, and on it the null convergence condition fails in the outgoing direction. Compared with the homogeneous solutions above this adds: 2m/r is small on the whole initial ball, in one theory and for all sufficiently large sizes, the solutions are close to a given classical solution, and the collapse is inhomogeneous, with a centre that is flat in the limit and an ingoing shell. What the homogeneous solutions have and these do not have is the evolution of data.
3. **Theorem 5.** The same as Theorem 2 for regions without a centre.
4. **Lemma 7.** At a regular centre each regular conserved spherically symmetric tensor is the classical stress tensor of a smooth symmetric function of two points that satisfies the wave equation in both and has only the angular momenta 0 and 1. This function is not positive in general; positivity is a separate step (Lemma 12). In flat space its kernel is given by a differential operator.

## What it does not prove
- The metric is found first, and the state is fitted to it. This is an inverse problem and not an evolution of given data. Nothing is said about other states or about uniqueness. Not every ball with such data is claimed to contain a trapped sphere later: for each r₀ one solution is constructed.
- The sphere is trapped because of a classical shell, and trapped spheres are stable under small perturbations. What is shown is that nothing is left over in the equation.
- The shell does not reach the centre in the region, and the region ends soon after the trapped sphere. Nothing is said about the exterior, the late interior, a singularity, an event horizon or evaporation.
- Free massless fields and spherical symmetry only. r₁ and the other constants are not computed.

## Programs
Python 3.9 or newer; only `words.py` needs a package (sympy). Each program ends with one line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1. A control is a wrong formula or a changed example that has to be rejected.
- `programs/flat.py` (exact): the inverse of the double integral of Lemma 9 on 42 polynomials, the operator T of Section 4.1, and Lemma 7 in flat space for fields with l = 2, 3, 4, with three controls.
- `programs/curved.py` (exact, power series at a point of the centre): Lemma 7 for one curved metric and one field with l = 2. The kernels are fitted to two components of the tensor, the other two are the test. Six controls.
- `programs/words.py` (exact, symbolic): the integration by parts in the proof of Lemma 10, against direct differentiation, for two weights and eight polynomials each, with controls.
- `programs/osc.py` (exact): the size of the same expression for rapidly oscillating functions, with a control.
- `programs/pulse.py` (floating point): the classical example of Section 9.1 for η = 1 and two widths of the shell, with a control.

What they test and what not: `flat.py`, `curved.py`, `words.py` and `osc.py` test the algebra of Section 4. They do **not** test the convergence of the series, the uniformity of the constants, or the loss of derivatives for curved metrics: on power series and polynomials these questions do not appear. `pulse.py` is one example without error bounds. For the rest there are only the proofs, and none of the exact solutions is computed.

## Search for earlier work
What was searched, what was not, and what was read only in part is said at the end of Section 1.4 of the paper. The search was not complete. No statement on priority is made.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
