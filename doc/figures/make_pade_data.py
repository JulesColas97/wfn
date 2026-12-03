"""Data for the Pade figures of wape-air-water.tex (writes *.dat next to this file)."""
import numpy as np
from math import comb
from pathlib import Path

out = Path(__file__).parent


def milinazzo(m, alpha):
    """Rotated [m/m] Pade of sqrt(1+X): C0 + sum A_j X/(1+B_j X)  (Milinazzo 1997)."""
    j = np.arange(1, m + 1)
    a = 2 / (2 * m + 1) * np.sin(j * np.pi / (2 * m + 1)) ** 2
    b = np.cos(j * np.pi / (2 * m + 1)) ** 2
    e = np.exp(-1j * alpha)
    D = 1 + b * (e - 1)
    A = a * np.exp(-1j * alpha / 2) / D**2
    B = b * e / D
    C0 = np.exp(1j * alpha / 2) * (1 + np.sum(a * (e - 1) / D))
    return C0, A, B


def sqrt_pade(X, m, alpha):
    C0, A, B = milinazzo(m, alpha)
    X = np.asarray(X, dtype=complex)[..., None]
    return C0 + np.sum(A * X / (1 + B * X), axis=-1)


def binom_half(k):
    c = 1.0
    for i in range(k):
        c *= (0.5 - i) / (i + 1)
    return c


def exp_series(sigma, alpha, n):
    """Taylor coefficients g_k of exp(i sigma (e^{i alpha/2} sqrt(1+Y) - 1)), k<=n."""
    u = np.zeros(n + 1, dtype=complex)
    u[0] = 1j * sigma * (np.exp(1j * alpha / 2) - 1)
    for k in range(1, n + 1):
        u[k] = 1j * sigma * np.exp(1j * alpha / 2) * binom_half(k)
    g = np.zeros(n + 1, dtype=complex)
    g[0] = np.exp(u[0])
    for k in range(1, n + 1):
        g[k] = sum(l * u[l] * g[k - l] for l in range(1, k + 1)) / k
    return g


def pade_exp(sigma, alpha, m):
    """Product-form coefficients (A0,A1,B0,B1,h0) of the rotated split-step Pade."""
    g = exp_series(sigma, alpha, 2 * m)
    # sum_{l=0}^m q_l g_{k-l} = 0, k=m+1..2m, q_0=1
    M = np.array([[g[k - l] for l in range(1, m + 1)] for k in range(m + 1, 2 * m + 1)])
    q = np.concatenate(([1], np.linalg.solve(M, -g[m + 1:2 * m + 1])))
    p = np.array([sum(q[l] * g[k - l] for l in range(k + 1)) for k in range(m + 1)])
    yp = np.roots(p[::-1])  # roots of P
    yq = np.roots(q[::-1])  # roots of Q
    at, bt = -1 / yp, -1 / yq
    e = np.exp(-1j * alpha)
    return 1 + at * (e - 1), at * e, 1 + bt * (e - 1), bt * e, p[0]


def eval_exp(X, coef):
    A0, A1, B0, B1, h0 = coef
    X = np.asarray(X, dtype=complex)[..., None]
    return h0 * np.prod((A0 + A1 * X) / (B0 + B1 * X), axis=-1)


def write(name, cols, header):
    np.savetxt(out / name, np.column_stack(cols), header=header, comments="", fmt="%.6e")


if __name__ == "__main__":
    # --- Fig. 1: sqrt(1+X), m=8, rotated or not
    X = np.linspace(-10, 5, 1501)
    ex = np.sqrt(1 + X.astype(complex))
    r0 = sqrt_pade(X, 8, 0.0)
    r1 = sqrt_pade(X, 8, np.pi / 4)
    write("sqrt_pade.dat", [X, ex.real, ex.imag, r0.real, r0.imag, r1.real, r1.imag],
          "X ex_re ex_im a0_re a0_im a1_re a1_im")
    print("check X=-10 alpha=pi/4:", sqrt_pade([-10.0], 8, np.pi / 4))   # table: -0.09+3.07i
    print("check X=-2 alpha=pi/4:", sqrt_pade([-2.0], 8, np.pi / 4))     # 0.002+1.000i

    # --- Fig. 2: split-step Pade of the exponential, sigma = pi (dr = lambda/2), m=10
    sigma, m = np.pi, 10
    X = np.linspace(-10, 8, 1801)
    exact = np.exp(1j * sigma * (np.sqrt(1 + X.astype(complex)) - 1))
    cols, head = [X, np.abs(exact)], "X ex_abs"
    for al in (0.0, np.pi / 8):
        R = eval_exp(X, pade_exp(sigma, al, m))
        err = np.abs(R - exact)
        cols += [np.abs(R), np.maximum(err, 1e-16)]
        head += f" abs_{al:.2f} err_{al:.2f}"
    write("exp_pade.dat", cols, head)
    print(head)
    for al in (0.0, np.pi / 8):
        R = eval_exp(np.array([-3.0, 0.5, 5.0]), pade_exp(sigma, al, m))
        print(al, np.abs(R), "exact", np.abs(np.exp(1j*sigma*(np.sqrt(1+np.array([-3.0,.5,5.0],dtype=complex))-1))))
