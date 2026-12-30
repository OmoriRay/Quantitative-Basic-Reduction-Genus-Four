# Quantitative Basic Reduction for the Genus-Four Family y^5 = x(x-1)(x-t)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25775453.svg)](https://doi.org/10.5281/zenodo.25775453)

Preprint v1.0.0, December 30, 2026.

Concept DOI: `10.5281/zenodo.25775453` (`v1.0.0`: `10.5281/zenodo.25775454`).

**Sole responsible author** omoriray

[Paper](paper/main.pdf) | [Submission edition](paper/tlms-submission.pdf) | [Repository](https://github.com/OmoriRay/Quantitative-Basic-Reduction-Genus-Four)

Write k = Q(sqrt(5)), w = (5+sqrt(5))/2 and J = (t^2-t+1)^3/(t^2(t-1)^2).
Theorem D gives the strongest unconditional bound and subsumes the
numerical conclusions of A and A.1. The direct argument in A avoids
5-adic concentration and assumes non-CM, J in k, both real values below
27/4 and v_w(J) < 5. Any fixed finite set may be omitted.
Here L2 and L3 denote iterated natural logarithms of x.

| Result | Scope |
| --- | --- |
| A | At least exp(c L2/L3^2) good basic primes by composite CM cycles. |
| A.1 | Rational J below 27/4 with v_5(J) <= 2, without a parity condition. |
| B | Independent Siegel-free single-prime lower bound of order L2/L3, including ramified contacts. |
| C | Canonical CM orbit, midpoint, exact lattice discriminant d = (4 w pi_v), collision estimate and counterexamples. |
| D | A for algebraic J with one real value below 27/4, including potential good reduction at 5. B also extends over k under both real inequalities. |

For the optimal witnesses split at 2, Theorem C gives
$\mathfrak d=(4w\pi_v)$ and norm covolume $5\sqrt{5Nv}$.
Within each packing sublattice the sine product is at least
$2\sqrt{5Nv}/Y$. Extending B by norm products would require new
counts for ramified contacts and the dropped prime over k(J).

The exponent constant is effective. The starting threshold is not computed.
The paper uses published foundational theorems. Finite certificates test
examples and identities and do not certify the general proofs.

## Verification results

Both editions have 33 pages and identical decoded page streams.
The four certificate groups report the following results.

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

All 20/20 negative mutations were rejected. Nine regression tests change
expected results. Eleven change computations, including numerical inputs.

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
