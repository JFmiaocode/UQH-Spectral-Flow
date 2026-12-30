# Unitary Quaternion Hessenberg Eigenvalue Problems: A Spectral Flow Approach

MATLAB implementations accompanying the manuscript *Unitary Quaternion
Hessenberg Eigenvalue Problems: A Spectral Flow Approach*.

## Overview

This repository provides the two proposed eigenvalue algorithms:

* **MPB**: matrix-valued phase bisection, based on a complex 2-by-2
Möbius recurrence and spectral counting.
* **QPB**: quaternion-structured phase bisection, based on fixed-size
real-arithmetic updates and an integer winding counter.

Both algorithms compute standard right eigenvalues directly from the
compact Schur parameters of a unitary quaternion upper Hessenberg matrix.
QPB additionally exploits the quaternion structure to work with real
arithmetic.

## Getting started

Download or clone the repository and set MATLAB's Current Folder to the
repository root. The examples use real four-component arrays; no
quaternion toolbox or additional process-monitoring software is required.
The original experiments were configured for MATLAB R2025b.

The two demos are lightweight examples for checking the implementation.
For convenience, each selected method is executed **once** per test
matrix. The paper uses repeated experimental runs. The timings
reported by these demos are illustrative and are not expected to reproduce
the exact times in the paper.

## Demo 1: Proposed algorithms

Run MPB only, QPB only, or both:

```matlab
demo\\\\\\\_UQH('MPB')
demo\\\\\\\_UQH('QPB')
demo\\\\\\\_UQH('both')
```

For a specified matrix size, angular tolerance and random seed:

```matlab
\\\\\\\[lambda,T,gamma,sigma] = demo\\\\\\\_UQH('both',64,1e-10,1);
```

The demo constructs a matrix with prescribed standard right eigenvalues,
reports the maximum angular and eigenvalue errors, solver times, spectral
count totals and midpoint stagnation diagnostics, and plots the spectrum
on the upper unit semicircle. The dense prescribed-spectrum construction
is excluded from the solver timing.

## Demo 2: Complete-spectrum computation (Section 7.4)

Run one complete-spectrum comparison at n=512:

```matlab
demo74
```

For a quick check on a smaller problem:

```matlab
demo74(32)
```

For other sizes or all four sizes considered in Section 7.4:

```matlab
demo74(1024)
demo74(\\\\\\\[512 1024 2048 4096])
```

Each method is executed once at each requested size: Complex-Eig, Q-QR,
MPB and QPB. The same random Schur parameters are used for all four.
The numerical settings follow Section 7.4: interior radii in \[0, 0.9),
angular tolerance 1e-15 for MPB and QPB, shared interval refinement,
count batch size 256, and polar normalization for MPB. For Q-QR, the
deflation tolerance is 10\*eps, with exceptional shifts enabled (period
12) and at most 200 sweeps per block.

The demo uses the first-run seed rule of the original experiment:
`20261224+100\\\\\\\*round(log2(n))+1`. It runs directly in the current MATLAB
session, without additional warm-up solves or external worker processes.
The timed portion includes representation assembly, solver preprocessing
and ordered spectrum output, but excludes random test generation and
result-file I/O.

The demo reports execution times, speedups relative to QPB, and agreement
with Complex-Eig. Results are saved in `Section\\\\\\\_7\\\\\\\_4\\\\\\\_single\\\\\\\_run/`:

* `Single\\\\\\\_run\\\\\\\_times.csv`: execution times and speedups.
* `Single\\\\\\\_run\\\\\\\_diagnostics.csv`: solver status and numerical diagnostics.
* `Single\\\\\\\_run\\\\\\\_results.mat`: computed spectra and solver information.

Differences from Complex-Eig are numerical comparisons, not certified
errors. Unavailable timing or spectrum comparisons are indicated by NaN.
Q-QR can still take a considerable amount of time for large matrices, so
we recommend beginning with a small example.

## Calling MPB and QPB directly

The public functions are named `MPB.m` and `QPB.m`, matching the
algorithm names in the manuscript.

```matlab
uqh\\\\\\\_setup;
\\\\\\\[gamma,sigma] = generate\\\\\\\_random\\\\\\\_uqh(128,1);
opt = struct('Sigma',sigma,'Driver','shared','BatchSize',256);
tol = 1e-10;

\\\\\\\[lambdaMPB,infoMPB] = MPB(gamma,tol,'positive',opt);
\\\\\\\[lambdaQPB,infoQPB] = QPB(gamma,tol,'positive',opt);
```

The input `gamma` is an n-by-4 real array in the order \[real, i, j, k].
The supplied generators use the **positive** Schur-parameter convention
of the manuscript. Pass `'positive'` explicitly: the implementation
retains the legacy default `'negative'`. Complementary parameters
`sigma` are nonnegative and have n-1 entries, or n entries ending in
zero. Supply them explicitly whenever available, especially for nearly
reducible matrices.

Both solvers use exact splitting for zero interior complementary
parameters. The QPB factored evaluation is used for
`0 < sigma(k)^2 <= 1e-4`; MPB uses optional unitary polar normalization
(`ReunitarizeMPB`, true by default). The angular tolerance is a bisection
interval-width criterion; its exact-count bound is not an unconditional
finite-precision accuracy guarantee.

The direct spectral count interface is:

```matlab
p = uqh\\\\\\\_prepare\\\\\\\_count(gamma,'QPB','positive',opt);
J = uqh\\\\\\\_eval\\\\\\\_count(p,\\\\\\\[pi/4,pi/2,3\\\\\\\*pi/4]);
```

Query angles must lie strictly in (0, pi). Real endpoints are handled
as initial bracket boundaries by the eigensolvers.

## Baseline implementations and attribution

**Complex-Eig.** MATLAB's complex eigensolver is applied to the complex
representation, with conjugate-paired eigenvalues folded to the upper
half-plane and averaged in pairs.

**Q-QR.** This is an independent, eigenvalues-only MATLAB implementation
based on the published algorithm of:

> Z. Jia, M. Wei, M.-X. Zhao, and Y. Chen, \\\\\\\*A new real
> structure-preserving quaternion QR algorithm\\\\\\\*, Journal of Computational
> and Applied Mathematics, 343 (2018), pp. 26–48.
> https://doi.org/10.1016/j.cam.2018.04.019

It is not the original authors' software. The optional exceptional-shift
strategy used here is an extension of the published shift rule, as
documented in the code. The Q-QR implementation does not fall back to
a full dense complex eigensolver.

## Repository organization

|Path|Purpose|
|-|-|
|`demo\\\\\\\_UQH.m`|standalone example for MPB and QPB|
|`demo74.m`|single-run comparison of four methods|
|`uqh\\\\\\\_setup.m`|set MATLAB search paths|
|`proposed/`|MPB, QPB and shared spectral counting and bisection|
|`baselines/`|Complex-Eig and independent Q-QR implementation|
|`utilities/`|test generators and representation/solver helpers|
|`selftest\\\\\\\_uqh.m`|optional regression checks (not a timing demo)|

## Citation

If you use the proposed algorithms, please cite the accompanying
paper:

*Jifei Miao and Michael K. Ng, ''Unitary Quaternion Hessenberg Eigenvalue Problems: A Spectral Flow Approach''*.

For Q-QR, please also cite Jia et al. (2018), as listed above.

