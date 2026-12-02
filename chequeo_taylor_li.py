"""
Chequeo independiente de los coeficientes de Li lambda_n por coeficientes
de Taylor de log xi(1+x). No usa RH ni la integral de contorno en |z|=r.

Formula:  lambda_n = (1/(n-1)!) * d^n/ds^n [ s^(n-1) * log xi(s) ] en s = 1
con s = 1+x, log xi(1+x) = sum_k a_k x^k, da
    lambda_n = n * sum_{k=1}^n C(n-1, k-1) * a_k.

Los a_k se obtienen por Cauchy/DFT en el circulo |x| = R = 4:
    a_k = R^(-k) * (1/N) * sum_j log xi(1 + R e^{2 pi i j/N}) e^{-2 pi i j k/N}.
El radio de convergencia de log xi(1+x) es ~14.13 (primer cero de xi en
s = 1/2 +- 14.1347 i, distancia |x| = 14.13 desde s=1), asi que R=4 esta
bien dentro y el aliasing es ~(4/14.13)^N, despreciable con N=256.
La rama del logaritmo es segura en |x|=4: muestreado, Re xi > 0.34 y
|arg xi| < 0.44 rad, asi que el logaritmo principal es continuo.

Comparacion: valores certificados de Arb en salida_li_arb.log (300 bits)
y valores mpmath de referencia (integral confirmada, error <= 2e-16).

Uso: python3 chequeo_taylor_li.py
"""
from mpmath import mp, mpf, pi, log, gamma, zeta, exp, j, binomial, nstr

mp.dps = 80
R = mpf(4)
N = 256
NS = [1, 2, 3, 5, 10, 20, 50, 100]

# Valores de referencia: mpmath (integral, confirmados) y Arb (certificado).
REF_MPMATH = {
    1: '0.02309570896612103381431025',
    2: '0.09234573522804667038572849',
    3: '0.207638920554',
    5: '0.5755427144611774524311064',
    10: '2.279339363193157743693034',
    20: '8.769276872093215129599461',
    50: '43.53109648837401929895197',
    100: '118.60377537679132992736',
}
REF_ARB = {  # puntos medios de salida_li_arb.log
    1: '0.023095708966121033814310247906495291621',
    2: '0.092345735228046670385728486192067886774',
    5: '0.575542714461177452431106405492863833567',
    10: '2.279339363193157743693034057368445338074',
    20: '8.769276872093215129599461353447202228391',
}


def logxi_at(s):
    # xi(s) = 0.5 * s * (s-1) * pi^(-s/2) * Gamma(s/2) * zeta(s)
    xi = mpf('0.5') * s * (s - 1) * pi ** (-s / 2) * gamma(s / 2) * zeta(s)
    return log(xi)


def main():
    print(f"DFT de log xi(1+x): R={R}, N={N}, dps={mp.dps}")
    # Muestras en el circulo |x| = R
    L = []
    for jj in range(N):
        th = 2 * pi * jj / N
        x = R * exp(j * th)
        L.append(logxi_at(1 + x))
    print(f"  log xi en el circulo: |L| max = {float(max(abs(v) for v in L)):.3f}")

    a = {}
    for k in range(0, max(NS) + 1):
        s = mpf(0)
        for jj in range(N):
            th = 2 * pi * jj / N
            s += L[jj] * exp(-j * k * th)
        a[k] = (s / N) * R ** (-k)
    print("  a_k (k=0..6):", [nstr(a[k], 12) for k in range(7)])
    print(f"  a_20 = {nstr(a[20], 15)}   a_50 = {nstr(a[50], 15)}")

    print()
    for n in NS:
        lam = n * sum(binomial(n - 1, k - 1) * a[k] for k in range(1, n + 1))
        line = f"n={n:2d}  lambda_taylor = {nstr(lam, 30)}"
        if n in REF_ARB:
            err_arb = abs(lam - mpf(REF_ARB[n]))
            line += f"\n         vs Arb (cert.) err = {nstr(err_arb, 3)}"
        if n in REF_MPMATH:
            err_mp = abs(lam - mpf(REF_MPMATH[n]))
            line += f"\n         vs mpmath ref err = {nstr(err_mp, 3)}"
        print(line)


if __name__ == '__main__':
    main()
