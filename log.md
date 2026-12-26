# Work and verification log

26 December 2026 UTC. We checked the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-090976/), [proposal 8730](https://github.com/OpenRSI-Foundation/physics-commons/issues/8730), [its analytical and finite results](https://github.com/DelicateNorman/jet-skin/blob/a5fcfa2f25b7ced58d4519f4824e3183cdd79776/proof.md), accepted-results data and same-problem issue search. The previous moving-skin estimates leave the exponent between two and four. We work directly from the stated ideal data equations and make no claim about recovering jet transport from raw scattering measurements.

## Obstruction

We applied right Abel inversion to the second family of tests. Its hard-edge part is polynomial and its remainder contains the derivative of a product. An early smaller-radius estimate would have required bounding the Abel image of a polynomial using only values of the polynomial near zero. That image uses the whole interval. We discarded that estimate and retained the full auxiliary polynomial. Bounding it first on an interval of length $nd$ and extrapolating beyond a sufficiently large multiple of that scale makes its contribution to the tail absorbable.

For the first family, truncating the logistic distribution without adjusting the polynomial can multiply the tail by exponentially large values far from the origin. We instead used the integral for a square root and retained the divided difference, so the error involves values on the segment to the random threshold. This gives a holomorphic function outside a small disk. The real comparison on the positive axis requires the replacement to be real there, which holds term by term.

We checked the maximum principle by looking separately at the inner circle, both sides and endpoints of the slit, and infinity. The barrier has uniformly small weight on a larger circle. Both signs of the square root are necessary to separate the two unknown polynomials. The comparison bounds a ratio involving the residual size, followed by a second absorption. The local approximation of the actual test uses the original smooth factor times the auxiliary polynomial, with a separate continuation of the right Abel integral. A coarse lower bound on the integral norm justifies dropping exponentially small approximation errors. The duality argument covers every smaller layer width.

## Recovery

The same nonlocal effect gives a useful construction. Inverse moments of a high-order polynomial vanishing at zero prescribe a Taylor polynomial on the skin after applying the right Abel operator. The zero constant term of that image is imposed explicitly to obtain a valid second-channel test. We checked the factorial denominators in the Cauchy system and the available exponential margin against the norm of the target polynomial. The unused Taylor coefficients control the error after division by the layer coordinate.

For the target we convolved an angular arc with a normalized fourth power of a Dirichlet-type kernel. The error is measured with the original endpoint Jacobian and then with the exponential skin factor. The first channel cancels the remaining contribution by approximating the reciprocal of the known weight on the far half of the interval. The high order of vanishing absorbs the cost on the near half. Both polynomial degrees and coefficient sums stay within the moment comparison budget.

## Checks and limits

* Rational expansion by an affine substitution verifies 544 Abel coefficients independently of the differential equation. Four Cauchy systems were inverted by rational elimination, checking the inverse bounds, prescribed coefficients, constant term and sensitivity to a tiny coefficient change, reversed order and omitted coefficient conversion.
* At 65 decimal digits we compared six divided-difference integrals with Laurent truncation and checked the sign of the error, including complex points of both imaginary signs and both signs of the threshold. Three logistic integrals agree with two alternate representations. Nine smooth Abel correction integrals agree with differentiation after integration. The comparison tolerance was $10^{-48}$.
* Two independent readings of each bound checked the global Abel tail, slit barrier, derivative and endpoint estimates, full-band moment transfer, kernel approximation, inverse system, coefficient growth, clipping to the physical interval and the quantifier on widths.

The interval $[3,7/2]$ for possible limiting exponents is an asymptotic partial result. We do not infer convergence of the exponent from these estimates.
