# Quantitative Basic Reduction for the Genus-Four Family y^5 = x(x-1)(x-t)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25775453.svg)](https://doi.org/10.5281/zenodo.25775453)

Preprint v3.0.0, December 31, 2026.

[Version DOI for v3.0.0](https://doi.org/10.5281/zenodo.25820005)

[Previous version DOI for v2.0.0](https://doi.org/10.5281/zenodo.25792454)

Concept DOI: `10.5281/zenodo.25775453` (`v1.0.0`: `10.5281/zenodo.25775454`).

**Sole responsible author** omoriray

[Paper](paper/main.pdf) | [Submission edition](paper/tlms-submission.pdf) | [Repository](https://github.com/OmoriRay/Quantitative-Basic-Reduction-Genus-Four)

Write k = Q(sqrt(5)), w = (5+sqrt(5))/2 and J = (t^2-t+1)^3/(t^2(t-1)^2).
For non-CM algebraic J with at least one real conjugate below 27/4,
write L2 and L3 for the second and third iterated natural logarithms of x.
Both counts omit an arbitrary fixed finite set. They select good basic
primes W of k(J) of residue degree one over k with 4J-27 nonsquare.
For rational J this forces p = +/-1 modulo 5 and Legendre symbol -1.
The nonsquare condition need not persist over a field containing t.

| Result | Scope |
| --- | --- |
| A | At least exp(c L2/L3^2) primes by composite CM cycles, unconditionally. |
| B | Independent single-prime bound of order L2/L3 in the same range. |
| C | Canonical CM orbit, midpoint and exact lattice discriminant. |
| Fixed-strip corollary | At least exp(c L2/L3) primes if finite-order Hecke L-functions over T, including zeta, have no zeros in Re z > theta for some fixed 1/2 <= theta < 1. |
| Preprint-dependent consequence | The same improvement follows at theta = 31/32 from [Cureton and Thorner, v2, October 14, 2026, p. 3, Theorem 1.1 and Corollary 1.2](https://hexagonmath.org/pdf/2610.00200v2#page=3). We have not independently replayed their proof. |

Theorems A, B and C are independent of that report. The smooth
degree-one estimate has error O_T(X^theta L) against main term X/D,
where L = 1 + log Nf and D = h_m 2^j for j simultaneous signs.
At 31/32, D(L + V) = o(X^(1/32)) suffices for the auxiliary pool
at X = s^A, A >= 128, s = kappa V/log V and V = L2. Exclusions
use separate tests. A positive prescription at an exclusion prime
needs a negative witness from the fixed factor or one exempt draw.
The base ray and moving-prime conditions stay fixed.

The direct argument for J in k with both values below 27/4 and
v_w(J) < 5 avoids concentration. The general argument proves
v_w(beta) >= 2^(d-2) for 2 <= d <= 5 and >= 6d-22 for d >= 5
for local linear roots at ray depth d.
Composite packing also has a proof independent of integral maximality.

For the optimal witnesses split at 2, Theorem C gives
$\mathfrak d=(4w\pi_v)$ and norm covolume $5\sqrt{5Nv}$.
Within each packing sublattice the sine product is at least
$2\sqrt{5Nv}/Y$.

The exponent constant is effective. The starting threshold is not computed.
The paper uses published foundational theorems. Finite certificates test
examples and identities and do not certify the general proofs.

## Verification results

Both editions have identical decoded page streams.
The five certificate groups report the following results.

- Real lists of 2+2 and 4+4 roots, 4 isolated flips per side, 4 parity
  pairs and 3 Lucas-certified ray norms.
- 32 CM orbit tests, Cartier ranks 2 and 0 at 11 and 29, and 4
  quaternion examples. The 3*pi^2 counterexample passes parity with
  X/pi nonintegral. Over F_4, 20 nontrivial idempotents give 180
  invertible exchange pairs with no scalar b. The squared covolume
  and separation coefficients are 125 and 20.
- 96 Dieudonne cases (16, 32, 32, 16), only b=0 permuting F_5,
  66 points over F_25, 192 Minkowski candidates and 78 classes
  (39+39, with 2 fixed by inversion). At each ramified prime there
  are 19 orbits of type (2,2) and one further orbit, (1,2) at 3
  and (2,1) at 27281.
- 104 split/nonsplit binary forms, 8 cyclotomic norms,
  625 field pairs, 6 sextic samples and 3 additional exponent margins.
- 1,023 indicator tests in a cyclic ray model of order three with up to
  four signs and one extra test, 4,096 overlap patterns with 1,695
  exemptions, and exact exponent checks at A = 128.

Additional checks cover 240 permutation pairs, eight residue fields,
nine pole orders and 588 depth comparisons (1 <= e <= 12, 2 <= d <= 50).

All 41/41 negative mutations were rejected. Thirteen regression tests change
expected results. Twenty-eight change computations, including numerical inputs.

## Reproduce

Use Python 3.11+, Node 20+ and Tectonic 0.17.0. From the repository root run

```sh
python -B scripts/verify_certificates.py
node .github/check.mjs
```

The second command compiles both identical sources, checks logs, converts
both PDFs with `node scripts/ascii-pdf.mjs`, compares decoded page streams,
checks ASCII and metadata and runs the certificates again. A local
`.tectonic-cache/` selects cached-only builds. Without it Tectonic can
download its bundle. CI adds `--compare-head` to check committed pages.
The original probes are also independently executable with Python -B.

OpenAI Codex and Gemini assisted with research, drafting, auditing and
verification. omoriray is responsible for all claims. This is a preprint.
See [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff).
