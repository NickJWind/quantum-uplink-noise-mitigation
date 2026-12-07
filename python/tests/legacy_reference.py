"""Line-for-line port of the original thesis MATLAB model (UTSPaperEmulation.m,
Matched_Filtering_DayV8.m).

This file is intentionally *not* clean code. It reproduces the original
scripts exactly (trapezoidal integration with 2000 steps, the same helper
functions and the same argument order) so the test-suite can prove that the
refactored package in ``uplink`` gives the same numbers as the code used to
produce the thesis results.
"""
import math

c_ = 3e8
ER = 6.371e6
PI = math.pi


def integrate(f, a, b, nSteps=2000):
    if abs(b - a) < 1e-15:
        return 0.0
    h = (b - a) / nSteps
    s = 0.5 * (f(a) + f(b))
    for i in range(1, nSteps):
        s += f(a + i * h)
    return s * h


def psi_(x, x0, sigma):
    return (1 / (2 * PI * sigma**2)) ** 0.25 * math.exp(-0.25 * ((x - x0) / sigma) ** 2)


def Pgw1(x0, sigma, tmin, tmax):
    return integrate(lambda x: psi_(x, 0.0, sigma) ** 2, c_ * tmin, c_ * tmax)


def Pgw2(x0, sigma, tmin, tmax):
    return integrate(lambda x: psi_(x, x0, sigma) ** 2, c_ * tmin, c_ * tmax)


def GammaVal(x0, sigma, tmin, tmax):
    v = integrate(lambda x: psi_(x, 0.0, sigma) * psi_(x, x0, sigma), c_ * tmin, c_ * tmax)
    return v**2


def Fic(x0, sigma, tmin, tmax):
    p1, p2 = Pgw1(x0, sigma, tmin, tmax), Pgw2(x0, sigma, tmin, tmax)
    g = GammaVal(x0, sigma, tmin, tmax)
    if p1 <= 0 or p2 <= 0:
        return 0.5
    return 0.5 + g / (2 * p1 * p2)


def zTheta(h, theta):
    return math.sqrt(h**2 + 2 * h * ER + ER**2 * math.cos(theta) ** 2) - ER * math.cos(theta)


def zAlpha(h, alpha):
    R = ER + h
    return math.sqrt(ER**2 + R**2 - 2 * ER * R * math.cos(alpha))


def AlphaAngle(h, theta):
    ratio = (ER + zTheta(h, theta) * math.cos(theta)) / (ER + h)
    return math.acos(max(min(ratio, 1.0), -1.0))


def hTheta(z, theta):
    return math.sqrt(ER**2 + z**2 + 2 * z * ER * math.cos(theta)) - ER


def theta2(h, theta1, DG):
    a2 = DG / ER - AlphaAngle(h, theta1)
    R = ER + h
    ratio = (R * math.cos(a2) - ER) / zAlpha(h, a2)
    return math.acos(max(min(ratio, 1.0), -1.0))


def theta_e(h, DG):
    half = DG / (2 * ER)
    R = ER + h
    ratio = (R * math.cos(half) - ER) / zAlpha(h, half)
    return math.acos(max(min(ratio, 1.0), -1.0))


def Kappa0(theta, lam, Cw):
    return (1.46 * (2 * PI / lam) ** 2 * (1 / math.cos(theta)) * Cw) ** (-3 / 5)


def wSquared(w0, z, lam, K0):
    return w0**2 * (1 + ((z * lam) / (PI * w0**2)) ** 2) + 2 * ((lam * z) / (PI * K0)) ** 2


def eta_w(RA, wSq, z, sigma_tr):
    return 1 - math.exp(-2 * RA**2 / (wSq + (z * 1e-6) ** 2 + sigma_tr**2))


def eta_a(h, theta, alpha0, hTilde):
    zt = zTheta(h, theta)
    if zt <= 0:
        return 1.0
    val = integrate(lambda y: math.exp(-hTheta(y, theta) / hTilde), 0.0, zt, 2000)
    return math.exp(-alpha0 * val)


def eta_ph(RA, w0, h, theta, lam, sigma_tr, eta_m, alpha0, hTilde, Cw):
    K0 = Kappa0(theta, lam, Cw)
    z = zTheta(h, theta)
    return eta_w(RA, wSquared(w0, z, lam, K0), z, sigma_tr) * eta_a(h, theta, alpha0, hTilde) * eta_m


def ND_(RA, thetaFOV, IS, EE):
    return EE * IS * (RA * thetaFOV) ** 2


def IBB(lam, T):
    return (2 * c_ / lam**4) / (math.exp((6.626e-34 * c_) / (lam * 1.381e-23 * T)) - 1)


def NN_(lam, T, RA, thetaFOV):
    M, rM, lME = 0.14, 1737.4e3, 363300e3
    return PI * IBB(lam, T) * (RA * thetaFOV) ** 2 + ND_(RA, thetaFOV, 4.61e27, 0.3) * M * (rM / lME) ** 2


def rnight(CD, h, theta, eta_m, RA, thetaFOV, dLam, lam, T, alpha0, hTilde):
    return CD + 0.5 * eta_a(h, theta, alpha0, hTilde) * eta_m * NN_(lam, T, RA, thetaFOV) * dLam


def rday(CD, h, theta, eta_m, RA, thetaFOV, dLam, alpha0, hTilde, IS):
    return CD + 0.5 * eta_a(h, theta, alpha0, hTilde) * eta_m * ND_(RA, thetaFOV, IS, 0.3) * dLam


def _patterns(eA, eB, p0):
    pg0 = (1 - eA) * (1 - eB)
    pg1 = (eA * (1 - eB) + eB * (1 - eA)) * 0.25 + 0.0625 * eA * eB
    pg2 = 0.125 * eA * eB
    pd0, pd1, pd2 = p0**4, p0**3 * (1 - p0), p0**2 * (1 - p0) ** 2
    pm = pg2 * (pd0 + 2 * pd1 + pd2) + 2 * pg1 * (pd1 + pd2) + pg0 * pd2
    ps = 0.0 if pm <= 0 else pg2 * (pd0 + 2 * pd1 + pd2) / pm
    return 4 * pm, ps


DEFAULTS = dict(RA=0.75, w0=0.025, lam=8e-7, sigma_tr=1.03, eta_m=0.25, CD=1500.0,
                thetaFOV=1e-5, dLam=1e-9, T=300.0, alpha0=5e-6, hTilde=6600.0,
                Cw=2.2354e-12, IS=4.61e27)


def eta_and_F(h, DG, x0, sigma, tmin, tmax, day=False, matched=False,
              delta_t=0.0, sigma_time=10e-9, Tgw=40e-9, theta2_=None, **over):
    """Returns (eta, F) exactly as EtaTotNight/Fnight (or the Day versions) in the
    original scripts. ``matched=True`` follows the 'matched' branch of
    Matched_Filtering_DayV8.m (night) / V9 (day: eta over the 40 ns window)."""
    p = dict(DEFAULTS, **over)
    th = theta_e(h, DG)
    th2 = th if theta2_ is None else theta2_
    ePH_A = eta_ph(p['RA'], p['w0'], h, th, p['lam'], p['sigma_tr'], p['eta_m'], p['alpha0'], p['hTilde'], p['Cw'])
    ePH_B = eta_ph(p['RA'], p['w0'], h, th2, p['lam'], p['sigma_tr'], p['eta_m'], p['alpha0'], p['hTilde'], p['Cw'])
    if day:
        r = rday(p['CD'], h, th, p['eta_m'], p['RA'], p['thetaFOV'], p['dLam'], p['alpha0'], p['hTilde'], p['IS'])
    else:
        r = rnight(p['CD'], h, th, p['eta_m'], p['RA'], p['thetaFOV'], p['dLam'], p['lam'], p['T'], p['alpha0'], p['hTilde'])
    if matched:
        eta, _ = _patterns(ePH_A, ePH_B, math.exp(-r * Tgw))
        _, ps = _patterns(ePH_A, ePH_B, math.exp(-r * sigma_time))
        gamma = math.exp(-(c_ * delta_t) ** 2 / (8 * sigma**2)) ** 2
        fic = 0.5 + 0.5 * gamma
    else:
        eA = ePH_A * Pgw1(x0, sigma, tmin, tmax)
        eB = ePH_B * Pgw2(x0, sigma, tmin, tmax)
        eta, ps = _patterns(eA, eB, math.exp(-r * (tmax - tmin)))
        fic = Fic(x0, sigma, tmin, tmax)
    return eta, ps * fic + (1 - ps) * 0.25
