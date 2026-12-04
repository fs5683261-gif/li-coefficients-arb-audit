# Certified Arb audit of the Li coefficients λₙ

A rigorous ball-arithmetic (Arb) audit of the Li coefficients
λₙ for n = 1, 2, 5, 10, 20, 50, 100, with two independent routes
that agree to ~85 digits and a certified relative radius below 10⁻⁷⁵
at every n.

Author: Serafin Soria Camacho

## Results

All values below are the midpoints of the certified contour-integral
balls at 300 bits (~90 digits). `rel. radius` is the radius of the
integral ball divided by |λₙ|; the Taylor reference is evaluated at
450 bits. The two routes overlap at every n, λₙ > 0 is certified,
and every value agrees with the mpmath reference to ~20 digits.

| n | r | λₙ | integral radius | rel. radius | integral digits | Taylor digits | time |
|---|---|---|---|---|---|---|---|
| 1 | 0.500000 | 0.02309570896612103381431025 | 2.32e-87 | 1.00e-85 | 85.0 | 133.4 | 13.4 s |
| 2 | 0.500000 | 0.09234573522804667038572849 | 6.06e-87 | 6.57e-86 | 85.2 | 133.4 | 13.3 s |
| 5 | 0.666667 | 0.5755427144611774524311064 | 2.60e-86 | 4.51e-86 | 85.3 | 133.0 | 24.6 s |
| 10 | 0.818182 | 2.279339363193157743693034 | 7.36e-86 | 3.23e-86 | 85.5 | 132.1 | 50.6 s |
| 20 | 0.904762 | 8.769276872093215129599461 | 2.51e-85 | 2.87e-86 | 85.5 | 129.7 | 106.3 s |
| 50 | 0.942687 | 43.53109648837401929895197 | 2.03e-84 | 4.66e-86 | 85.3 | 121.4 | 178.6 s |
| 100 | 0.974981 | 118.60377537679132992736 | 4.02e-84 | 3.39e-86 | 85.5 | 106.8 | 258.6 s |

Full run (`--alto`, n = 1…100): 649 s. Standard run (n ≤ 20): 208 s.

## Method

**Route 1 — contour integral.** For |z| = r < 1,

λₙ = (1 / (π rⁿ⁻¹)) · Re ∫₀^π e^(−i(n−1)θ) · (ξ′/ξ)(1/(1 − re^{iθ})) / (1 − re^{iθ})² dθ,

evaluated with `acb.integral` (Arb), splitting the interval at 1 − r.
The radius r starts near the stationary point of the model bound,
r ≈ (n−1)/(n+1), and is refined by Newton iteration on the full bound,
whose logarithmic factor lowers it (r = (n−1)/(n+1+1/L), with
L = log(1/(2π(1−r)))), and asserted ≤ 0.98.
ζ′(s) inside the integrand is evaluated by a certified
Euler–Maclaurin evaluator (`dzeta_certificado`, exact Bernoulli
numbers via `Fraction`, rigorous remainder bound), validated against
ζ′(2) = −0.93754825431584375… with radius 7.01e-89.

**Route 2 — Taylor reference via Stieltjes constants.**
λₙ = Σ_{k=1}^{n} C(n,k)·σₖ, where σₖ are the coefficients of
(ξ′/ξ)(1+x), built from `acb.stieltjes` and ζ(k). It runs at
BITS + 150 bits to absorb the binomial cancellation (~0.301·n digits).

**Independent check.** `chequeo_taylor_li.py` confirms λₙ with mpmath
at 80 digits from the Taylor coefficients of log ξ(1+x) (Cauchy/DFT
on |x| = 4, N = 256). This check is high-precision but *not* certified;
the certified claim rests on routes 1 and 2 above.

## Requirements

- Python 3.12
- `python-flint` 0.9.0 (`pip install python-flint`)

```bash
pip install python-flint
python3 -u auditoria_li_arb_v2.py 300          # n = 1, 2, 5, 10, 20
python3 -u auditoria_li_arb_v2.py 300 --alto   # adds n = 50, 100
python3 chequeo_taylor_li.py                   # independent mpmath check
```

## Hypothesis and scope

The integral formula requires ξ(s) to have no zeros in the disk
|s − 1/(1−r²)| ≤ r/(1−r²). For r ≤ 0.98 this disk satisfies
Re(s) ≥ 0.505 and |Im(s)| ≤ 25, so only the classical verification of
the zeros up to height 25 is needed — a condition that holds without
assuming the Riemann Hypothesis. The published verification reaches
3×10¹² (Platt–Trudgian, 2021), far beyond what is needed here.

Certifying λₙ > 0 for finitely many n (n ≤ 100) is **not** new
evidence about the Riemann Hypothesis: that would require λₙ > 0
for *all* n. The audit certifies the values, not RH.

## History

- **v1** (`auditoria_li_arb.py`, not included): ζ′ via a ctypes bridge
  to `acb_dirichlet_zeta_jet`. Certified n ≤ 20; n = 50 returned
  `nan ± inf` after 451 s and n = 100 never ran.
- **v2** (this repo): ζ′ via certified Euler–Maclaurin, Taylor
  reference rebuilt from Stieltjes constants at BITS + 150, and the
  r ≤ 0.98 assertion. All n = 1, 2, 5, 10, 20, 50, 100 certified;
  the v1 `nan` is gone (it lived in what v2 removed: the zeta-jet
  bridge or the second-radius computation).

## Files

- `auditoria_li_arb_v2.py` — the certified audit (300 bits, bar rel < 1e-75)
- `chequeo_taylor_li.py` — independent mpmath cross-check (80 digits, not certified)
- `logs/salida_li_arb_v2.log` — standard run, n ≤ 20
- `logs/salida_li_arb_v2_alto.log` — full run, n ≤ 100
- `logs/salida_taylor_li.log`, `logs/salida_taylor_li_n100.log` — mpmath check logs

## License

MIT. See `LICENSE`.
