"""
Auditoria certificada de los coeficientes de Li lambda_n con Arb (python-flint 0.9.0).

Hipotesis declarada para la representacion integral en |z| = r < 1:
  La formula lambda_n = 1/(pi r^(n-1)) Re int_0^pi e^(-i(n-1)theta)/(1-z)^2 (xi'/xi)(1/(1-z)) dtheta
  requiere que G(z) = (xi'/xi)(1/(1-z)) / (1-z)^2 sea analitica en |z| <= r, es decir,
  que xi(s) no posea ceros en el disco imagen |s - 1/(1-r^2)| <= r/(1-r^2).
  Para r <= 0.98 este disco cumple Re(s) >= 0.505 y |Im(s)| <= 25, condicion satisfecha
  sin asumir RH, apoyada en una verificacion numerica publicada hasta T = 3e12 (Platt-Trudgian, 2021).
  Nota: certificar lambda_n > 0 para n finito (n <= 100) no aporta evidencia nueva sobre RH.

Validacion cruzada (sin asumir RH):
  Compara la integral de contorno contra la expansion exacta en s = 1 via constantes de Stieltjes:
    lambda_n = sum_{k=1}^n C(n, k) * sigma_k,   sigma_k = [x^(k-1)] (xi'/xi)(1 + x)
  evaluada a ctx.prec = BITS + 150 para absorber la perdida binomial ~0.301*n digitos.

Uso:
  python3 -u auditoria_li_arb_v2.py [bits] [--alto]
Ejemplos:
  python3 -u auditoria_li_arb_v2.py 300
  python3 -u auditoria_li_arb_v2.py 300 --alto
"""
import sys
import math
import time
from fractions import Fraction
from flint import arb, acb, ctx

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
FLAGS = {a for a in sys.argv[1:] if a.startswith("--")}

BITS = int(ARGS[0]) if ARGS else 300
BARRA_REL_DIG = 75  # exige rad / |mid| < 10^(-75)
ctx.prec = BITS
pi = arb.pi()

LAMBDA_REF_MPMATH = {
    1: arb("0.02309570896612103381"),
    2: arb("0.09234573522804667038"),
    5: arb("0.57554271446117745243"),
    10: arb("2.27933936319315774369"),
    20: arb("8.76927687209321512959"),
    50: arb("43.53109648837401929895"),
    100: arb("118.60377537679132992736"),
}


def preparar_tablas_em(bits: int):
    """Precalcula log(k) y B_{2j}/(2j)! exactos para Euler-Maclaurin de zeta'(s)."""
    M = max(32, bits // 8)
    N = max(100, bits // 3)
    logs_N = [None] + [arb(k).log() for k in range(1, N + 1)]

    # Numeros de Bernoulli pares exactos via Fraction
    B = [Fraction(0)] * (2 * M + 1)
    B[0] = Fraction(1)
    B[1] = Fraction(-1, 2)
    for m in range(2, 2 * M + 1, 2):
        s_frac = Fraction(0)
        for k in range(m):
            if B[k] != 0:
                s_frac += math.comb(m + 1, k) * B[k]
        B[m] = -s_frac / (m + 1)

    bern_coef = [None]
    for j in range(1, M + 1):
        b2j = B[2 * j]
        fac_2j = arb(2 * j + 1).gamma()
        bern_coef.append((arb(b2j.numerator) / arb(b2j.denominator)) / fac_2j)

    return N, M, logs_N, bern_coef


def dzeta_certificado(s: acb, N: int, M: int, logs_N: list, bern_coef: list) -> acb:
    """Evalua zeta'(s) con cota de resto de Euler-Maclaurin demostrada en Arb."""
    logN = logs_N[N]
    Ns = (-s * logN).exp()

    tot = -sum(logs_N[k] * (-s * logs_N[k]).exp() for k in range(2, N))
    tot -= acb(N) * Ns * (acb(logN) / (s - acb(1)) + acb(1) / ((s - acb(1)) ** 2))
    tot -= (acb(logN) * Ns) / acb(2)

    rf = s
    drf = acb(1)
    pw = Ns / arb(N)
    invN2 = arb(1) / arb(N * N)

    for j in range(1, M + 1):
        tot += bern_coef[j] * (drf - acb(logN) * rf) * pw
        f1 = s + acb(2 * j - 1)
        f2 = s + acb(2 * j)
        drf = drf * f1 + rf
        rf = rf * f1
        drf = drf * f2 + rf
        rf = rf * f2
        pw *= invN2

    # Cota rigurosa de |R'_{N,M}(s)| sobre toda la caja s
    sigma_min = s.real.mid() - s.real.rad()
    denom = sigma_min + arb(2 * M - 1)
    n_pow = arb(N) ** (arb(1) - denom)
    abs_rf = abs(rf)
    abs_drf = abs(drf)
    rem_bound = abs(bern_coef[M]) * (n_pow / denom) * (
        abs_drf + abs_rf * (logN + arb(1) / denom)
    )
    err_rad = rem_bound.mid() + rem_bound.rad()
    return tot + acb(arb(0, err_rad), arb(0, err_rad))


def verificar_dzeta(N: int, M: int, logs_N: list, bern_coef: list) -> None:
    """Valida dzeta_certificado(2) contra el valor conocido de zeta'(2)."""
    dz2 = dzeta_certificado(acb(2), N, M, logs_N, bern_coef).real
    dz2_ref = arb("-0.93754825431584375370257409456786497789786028861483")
    err = abs(dz2 - dz2_ref)
    if not (err < arb("1e-45")):
        raise AssertionError(f"Fallo en verificacion de zeta'(2): err = {err}")
    print(f"[OK] Verificacion zeta'(2) = {str(dz2.mid())[:32]}... (rad={float(dz2.rad()):.2e})\n")


def r_opt_li_heuristico(n: int) -> arb:
    """Radio heuristico en (0, 0.98] que equilibra r^-(n-1) frente a (1-r)^-2 ln(1/(2pi(1-r)))."""
    if n <= 2:
        r_res = arb("0.5")
    elif n < 40:
        r_res = arb((arb(n - 1) / arb(n + 1)).mid())
    else:
        r = arb(n - 1) / arb(n + 1)
        for _ in range(8):
            L = (arb(1) / (arb(2) * pi * (arb(1) - r))).log()
            f = -arb(n - 1) / r + (arb(2) + arb(1) / L) / (arb(1) - r)
            df = arb(n - 1) / (r ** 2) + (arb(2) + arb(1) / L - arb(1) / (L ** 2)) / ((arb(1) - r) ** 2)
            r = r - f / df
        r_res = arb(r.mid())

    assert float(r_res) <= 0.98, f"r_heur={float(r_res):.6f} excede 0.98 (limite de hipotesis del disco)"
    return r_res


def lambda_n_taylor(n_max: int) -> list:
    """
    Calcula lambda_1 .. lambda_{n_max} via constantes de Stieltjes y acb(k).zeta().
    Ejecutar con ctx.prec = BITS + 150 para absorber el factor binomial ~2^n.
    """
    pi_hi = arb.pi()
    gammas = [acb.stieltjes(m).real for m in range(n_max)]

    # H(1 + x) = 1 + sum_{m>=1} (-1)^(m-1) gamma_{m-1} / (m-1)! * x^m
    h = [arb(1)] + [
        arb((-1) ** (m - 1)) * gammas[m - 1] / arb(m).gamma() for m in range(1, n_max + 1)
    ]

    # Coeficientes c_m de H'(1 + x) / H(1 + x)
    c = []
    for m in range(n_max):
        cm = arb(m + 1) * h[m + 1] - sum(c[j] * h[m - j] for j in range(m))
        c.append(cm)

    # Coeficientes sigma_k de (xi'/xi)(1 + x)
    sigma = [arb(0), arb(1) + gammas[0] / arb(2) - (arb(4) * pi_hi).log() / arb(2)]
    for k in range(2, n_max + 1):
        zeta_k = acb(k).zeta().real
        sk = c[k - 1] + arb((-1) ** (k - 1)) + arb((-1) ** k) * (arb(1) - arb(2) ** (-k)) * zeta_k
        sigma.append(sk)

    resultados = [arb(0)]
    for n in range(1, n_max + 1):
        val = sum(arb(math.comb(n, k)) * sigma[k] for k in range(1, n + 1))
        resultados.append(val)
    return resultados


def lambda_n_circulo(n: int, r: arb, N_em: int, M_em: int, logs_N: list, bern_coef: list) -> arb:
    """Certifica lambda_n mediante acb.integral en [0, pi] sobre |z| = r."""
    half_log_pi = acb(pi.log()) / acb(2)

    def integrando(theta, analytic):
        z = acb(r) * (acb(0, 1) * theta).exp()
        one_minus_z = acb(1) - z
        if analytic and (z.contains(acb(0)) or one_minus_z.contains(acb(0))):
            return acb("nan")

        s = acb(1) / one_minus_z
        if analytic and not (s.real > 0):
            return acb("nan")

        zeta_s = s.zeta()
        if analytic and zeta_s.contains(acb(0)):
            return acb("nan")

        dzeta_s = dzeta_certificado(s, N_em, M_em, logs_N, bern_coef)
        dlog_xi = (
            (acb(1) - z ** 2) / z
            - half_log_pi
            + (s / acb(2)).digamma() / acb(2)
            + dzeta_s / zeta_s
        )
        fase = (-acb(0, n - 1) * theta).exp()
        return fase * dlog_xi / (one_minus_z ** 2)

    theta_pico = arb(1) - r
    I1 = acb.integral(integrando, acb(0), acb(theta_pico), eval_limit=10**6)
    I2 = acb.integral(integrando, acb(theta_pico), acb(pi), eval_limit=10**6)
    print(f"   I1 rad={float(I1.real.rad()):.2e} | I2 rad={float(I2.real.rad()):.2e}")
    return (I1 + I2).real / (pi * (r ** (n - 1)))


N_em, M_em, logs_N, bern_coef = preparar_tablas_em(BITS)
verificar_dzeta(N_em, M_em, logs_N, bern_coef)

dig_disp = BITS * math.log10(2.0)
barra_rel = 10.0 ** (-BARRA_REL_DIG)
indices = [1, 2, 5, 10, 20] + ([50, 100] if "--alto" in FLAGS else [])
n_max = max(indices)

print(f"=== AUDITORIA CERTIFICADA DE lambda_n | {BITS} bits (~{dig_disp:.1f} dig) | barra rel < 1e-{BARRA_REL_DIG} ===\n")

t_tay = time.perf_counter()
ctx.prec = BITS + 150
lambdas_taylor = lambda_n_taylor(n_max)
ctx.prec = BITS
dt_tay = time.perf_counter() - t_tay
print(f"Referencia Taylor via Stieltjes hasta n={n_max} a {BITS + 150} bits lista en {dt_tay*1000:.2f} ms\n")

for n in indices:
    r_heur = r_opt_li_heuristico(n)
    t0 = time.perf_counter()
    l_int = lambda_n_circulo(n, r_heur, N_em, M_em, logs_N, bern_coef)
    dt_int = time.perf_counter() - t0

    l_tay = lambdas_taylor[n]

    rad_int = float(l_int.rad())
    mid_int = float(l_int.mid())
    rel_int = rad_int / abs(mid_int)

    rad_tay = float(l_tay.rad())
    rel_tay = rad_tay / abs(float(l_tay.mid()))

    dig_rel_int = -math.log10(rel_int) if rel_int > 0 else dig_disp
    dig_rel_tay = -math.log10(rel_tay) if rel_tay > 0 else dig_disp
    overlaps = l_int.overlaps(l_tay)
    pasa_barra = rel_int < barra_rel

    diff_ref = float(abs(l_int.mid() - LAMBDA_REF_MPMATH[n]))
    dig_ref = -math.log10(diff_ref) if diff_ref > 0 else 20.0

    print(f"n = {n:3d} | r_heur = {float(r_heur):.6f} | t_int = {dt_int:.2f}s")
    print(f"   Integral : {str(l_int.mid())[:40]}... +/- {rad_int:.2e} (rel: {rel_int:.2e}, {dig_rel_int:.1f} dig)")
    print(f"   Taylor   : {str(l_tay.mid())[:40]}... +/- {rad_tay:.2e} (rel: {rel_tay:.2e}, {dig_rel_tay:.1f} dig)")
    print(f"   overlaps : {overlaps} | rel_rad < 1e-{BARRA_REL_DIG}: {pasa_barra} | diff_mpmath: ~{dig_ref:.1f} dig | lambda_{n} > 0: {bool(l_int > 0)}\n")

    if not overlaps:
        raise AssertionError(f"Discrepancia entre integral de contorno y referencia Taylor en n={n}")
    if not pasa_barra:
        raise AssertionError(f"Radio relativo {rel_int:.2e} supera la barra 1e-{BARRA_REL_DIG} en n={n}")
