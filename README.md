Archive: https://doi.org/10.5281/zenodo.25679877 (Concept DOI: https://doi.org/10.5281/zenodo.25679876)

# Quasi-everywhere density positivity and Hohenberg–Kohn uniqueness for interacting Coulomb systems

**Peiwei Wu** (corresponding author, z5682221@gmail.com) and **Qian Peng**  
December 27, 2026

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification code](verify.py) · [Citation metadata](CITATION.cff)

A scalar potential supported on a surface can act on states of finite kinetic energy. This makes the capacity of the zero set of the density relevant to the inverse problem. For a nonzero Coulomb coupling and at least two particles, the paper proves positivity quasi-everywhere of the square root of the one-electron density at every eigenvalue, including when exchange forces the wavefunction to vanish at particle collisions.

## Reading guide

| Result | Hypotheses and conclusion | Proof |
| --- | --- | --- |
| A | A locally Rollnik external potential and a nonzero Coulomb singularity with locally bounded remainder give a polar marginal zero set for each nonzero fermionic eigenvector. | §§2–5 |
| B | At fixed interaction and vector potential, one regular reference suffices for scalar uniqueness against continuous multiplication forms on the full kinetic domain. The one-particle distributional comparison uses a nonmagnetic reference ground state. | §6 |
| C | Local Rollnik scalar and even pair potentials give almost-everywhere nonvanishing of the configuration-space spin norm for every particle number. | §§2–3, 6 |
| D | Equal ground density and paramagnetic current in one gauge force a vector difference generating a rotation about the spatial median. Admissibility also requires the scalar identity and the ground inequality. | §7 |
| E | With the global realization in Theorem E, a vanishing local absolute form bound on the scalar functions and (37) for the interaction give continuation of flat slices and scalar uniqueness for all particle numbers. | §§8–10 |

Section 1.3 states the comparison assumptions. Both ground minima must be attained. The common-eigenvector conclusions do not extend by the same argument to independently chosen excited states. Section 6.1 treats ordered ensembles with ties. Section 11 gives an excited Coulomb state with a line of marginal zeros, extensions to additional singularities and a support criterion for measure potentials.

## Reproduction

The manuscript is self-contained in `main.tex`. With a populated Tectonic cache, run the following commands from this directory.

```sh
tectonic --only-cached main.tex
python3 -I -B verify.py
```

The verifier uses the Python standard library and requires Python 3.8 or later. A failed assertion raises an exception and yields a nonzero exit status.

| Check | Coverage |
| --- | --- |
| Restriction and scaling | 3,528 Gegenbauer coefficient positions, 8,960 cylinder symbols, 50 grid scales and 44 normal-harmonic components |
| Collision algebra | 13 four-variable blocks in degrees 2–14 with 1,820 pivots modulo 1009, 1,296 cusp factors and 15,870 reflection samples |
| Scalar and magnetic comparisons | 1,089 additive recoveries, 2,160 ordered frames including 54 minimizing ties across energies, 4,923 spectral cuts, excited-state polynomials and linear inequality endpoints |
| Oscillator examples | 15,625 particle pairs, singlet coefficients, rational bounds for the first angular crossing and 13,523 axial occupations |
| Floating-point checks | 17 smooth radial inputs with 11 branch crossings, 8,560 Riccati samples, 6,398 spectral windows and 246,784 Legendre partial sums |

Full modular rank certifies the particular finite blocks over characteristic zero. The surface normalization and the Gaussian integration-by-parts relation enter the checks as identities. The radial tests use smooth sources and do not test time atoms or either mixed operator product. The proofs of the continuum estimates, capacity statements, domain assertions and all-sector spectral bounds are analytic. The script provides no formal proof of those results.
