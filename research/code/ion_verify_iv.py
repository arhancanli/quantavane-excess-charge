# PROGRAM B, independent of ion_verify_arb.py: vectorised float64 intervals with outward inflation, written from the
# statement only. Differences from A: variable t = cos(theta) in the kernel and x = theta only for the grid; Clenshaw
# summation instead of the three-term table; first-order (Lipschitz) lower bounds with cell-wise interval derivatives,
# no second-order Taylor step; breadth-first bisection of a rectangle list.
#   Claim: for all u >= 0, th in [0,pi]:
#   cosh(s u/2) / sqrt(2 (cosh u - cos th)) - beta cosh((s-1)u/2) - sum_j c_j P_{l_j}(cos th) cos(k_j u) exp(-u^2/(2 g_j^2)) >= 0
import json, sys, time
import numpy as np
EPS = 2.0 ** -52
INF = np.inf


def out(lo, hi, ulps=4):
    """widen by ulps units in the last place plus a denormal guard"""
    return lo - np.abs(lo) * ulps * EPS - 1e-300, hi + np.abs(hi) * ulps * EPS + 1e-300


def add(a, b): return out(a[0] + b[0], a[1] + b[1], 2)
def sub(a, b): return out(a[0] - b[1], a[1] - b[0], 2)
def mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return out(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3])),
               np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3])), 2)
def const(v):
    v = float(v); return (v - abs(v) * 2 * EPS, v + abs(v) * 2 * EPS)
def mono_up(f, a, ulps=8): return out(f(a[0]), f(a[1]), ulps)
def cosh_pos(a): return mono_up(np.cosh, a)            # a >= 0
def sinh_pos(a): return mono_up(np.sinh, a)
def sq_pos(a): return out(a[0] * a[0], a[1] * a[1], 2)
def cos_iv(a):
    """cos over an interval of any position, width < pi"""
    c0, c1 = np.cos(a[0]), np.cos(a[1]); lo, hi = np.minimum(c0, c1), np.maximum(c0, c1)
    n = np.ceil(a[0] / np.pi - 1e-12); inside = n * np.pi <= a[1] + 1e-12; even = np.mod(n, 2) == 0
    hi = np.where(inside & even, 1.0, hi); lo = np.where(inside & ~even, -1.0, lo)
    lo, hi = lo - 4e-15, hi + 4e-15                    # argument k*u is itself an interval; absolute guard for libm
    return np.maximum(lo, -1.0), np.minimum(hi, 1.0)


class Cert:
    def __init__(s, path):
        c = json.load(open(path)); s.s = float(c['s']); s.beta = float(c['beta']) * (1 + 2 * EPS)
        T = c['terms']; s.l = np.array([int(t[0]) for t in T]); s.k = np.array([float(t[1]) for t in T])
        s.g = 1 / (2 * np.array([float(t[2]) for t in T]) ** 2); s.c = np.array([float(t[3]) for t in T])
        assert (s.c >= 0).all(); s.L = int(s.l.max()); s.H0 = s.c.sum() * (1 + 1e-12)

    def radial(s, U):
        """intervals for h_l(u) and h_l'(u), l = 0..L ; U = (lo, hi) arrays of n cells -> arrays (n, L+1)"""
        n = len(U[0]); L = s.L
        h = [np.zeros((n, L + 1)), np.zeros((n, L + 1))]; d = [np.zeros((n, L + 1)), np.zeros((n, L + 1))]
        u2 = sq_pos(U)
        for l, k, g, c in zip(s.l, s.k, s.g, s.c):
            e = out(np.exp(-u2[1] * g * (1 + 4 * EPS)), np.exp(-u2[0] * g * (1 - 4 * EPS)), 8)
            ku = out(U[0] * k, U[1] * k, 3); C = cos_iv(ku); S = cos_iv(out(ku[0] - np.pi / 2, ku[1] - np.pi / 2, 4))
            t = mul(mul(e, C), const(c))
            dv = mul(mul(e, const(c)), sub(mul(const(-2 * g), mul(U, C)), mul(const(k), S)))
            h[0][:, l] += t[0]; h[1][:, l] += t[1]; d[0][:, l] += dv[0]; d[1][:, l] += dv[1]
        w = 400 * EPS * (1 + np.abs(h[0]) + np.abs(h[1])); wd = 400 * EPS * (1 + np.abs(d[0]) + np.abs(d[1]))
        return (h[0] - w, h[1] + w), (d[0] - wd, d[1] + wd)


def clenshaw_point(coef, t):
    """sum_l coef[:,l] P_l(t) at points; forward error bound returned separately"""
    L = coef.shape[1] - 1; b1 = np.zeros_like(t); b2 = np.zeros_like(t)
    for l in range(L, 0, -1): b1, b2 = coef[:, l] + (2 * l + 1) / (l + 1) * t * b1 - (l + 1) / (l + 2) * b2, b1
    return coef[:, 0] + t * b1 - 0.5 * b2, 3000 * EPS * (np.abs(coef).sum(1) + 1) * (L + 1)


def lower(cert, lo_u, hi_u, lo_x, hi_x):
    """rigorous lower bound of the claim's left side on each cell"""
    s, b = cert.s, cert.beta; mu, mx = 0.5 * (lo_u + hi_u), 0.5 * (lo_x + hi_x)
    a = (hi_u - lo_u) * 0.5 * (1 + 8 * EPS) + 1e-15; r = (hi_x - lo_x) * 0.5 * (1 + 8 * EPS) + 1e-15
    Up = (mu, mu); hP, dP = cert.radial(Up); mid = 0.5 * (hP[0] + hP[1]); rad = 0.5 * (hP[1] - hP[0]) * (1 + 1e-9)
    Hv, err = clenshaw_point(mid, np.cos(mx)); Hhi = Hv + err + rad.sum(1) * (1 + 1e-9)
    # value of the kernel part at the centre (lower bound)
    def kernel(U, X):
        C = cosh_pos(U); ct = cos_iv(X); q = sub(C, ct); q = (np.maximum(q[0], 1e-300) * 2, q[1] * 2)
        f = cosh_pos((U[0] * s / 2 * (1 - 4 * EPS), U[1] * s / 2 * (1 + 4 * EPS))); f1 = sinh_pos((U[0] * s / 2 * (1 - 4 * EPS), U[1] * s / 2 * (1 + 4 * EPS)))
        rq = out(1 / np.sqrt(q[1]), 1 / np.sqrt(q[0]), 6); r3 = mul(rq, out(1 / q[1], 1 / q[0], 4))
        sh = sinh_pos(U); st = cos_iv(out(X[0] - np.pi / 2, X[1] - np.pi / 2, 4)); st = (np.maximum(st[0], -1e-14), st[1])
        gu = sub(mul(mul(f1, const(s / 2)), rq), mul(mul(f, r3), sh)); gx = mul(mul(f, r3), st)
        return mul(f, rq), gu, (-gx[1], -gx[0])
    v, _, _ = kernel(Up, (mx, mx)); e = (s - 1) / 2; bc = b * np.cosh(e * mu) * (1 + 16 * EPS)
    val = v[0] - bc - Hhi - 1e-13 * (np.abs(v[0]) + bc + 1)
    # Lipschitz constants on the cell: interval of the centred derivative = d/du (kernel - beta cosh) - H_u, using the
    # exact values of P_l, P_l' at the centre plus Bernstein drift |P_l(cos x)-P_l(cos mx)| <= l r, |dP_l| <= l, drift <= l^2 r
    UU = (lo_u, hi_u); XX = (lo_x, hi_x); _, gu, gx = kernel(UU, XX); hC, dC = cert.radial(UU); ell = np.arange(cert.L + 1)
    t = np.cos(mx); st = np.sin(mx); P = np.ones((len(mu), cert.L + 1)); Q = np.zeros_like(P); P[:, 1] = t; Q[:, 1] = 1
    for l in range(1, cert.L): P[:, l + 1] = ((2 * l + 1) * t * P[:, l] - l * P[:, l - 1]) / (l + 1); Q[:, l + 1] = Q[:, l - 1] + (2 * l + 1) * P[:, l]
    wP = np.minimum(ell * r[:, None], 2.0) + 1e-11; Pl = (np.maximum(P - wP, -1 - 1e-11), np.minimum(P + wP, 1 + 1e-11))
    dPm = -st[:, None] * Q; wQ = np.minimum(ell ** 2 * r[:, None], 2.0 * ell) + 1e-9; Ql = (dPm - wQ, dPm + wQ)
    Hu = mul(dC, Pl); Hx = mul(hC, Ql); Hu = (Hu[0].sum(1) - 1e-10, Hu[1].sum(1) + 1e-10); Hx = (Hx[0].sum(1) - 1e-10, Hx[1].sum(1) + 1e-10)
    sb = sinh_pos((lo_u * e, hi_u * e)); sb = mul(sb, const(b * e))
    Du = sub(sub(gu, sb), Hu); Dx = sub(gx, Hx)
    lipu = np.maximum(np.abs(Du[0]), np.abs(Du[1])); lipx = np.maximum(np.abs(Dx[0]), np.abs(Dx[1]))
    first = val - (lipu * a + lipx * r) * (1 + 1e-12)
    # near the singularity: crude bound kernel >= 1/sqrt(2(cosh hi_u - cos hi_x)) and H <= H(0)
    with np.errstate(all='ignore'):
        crude = 1 / np.sqrt(2 * (np.cosh(hi_u) - np.cos(hi_x)) * (1 + 1e-12) + 1e-14) * (1 - 1e-12) - b * np.cosh(e * hi_u) * (1 + 1e-12) - cert.H0
    # NaN counts as "not proved"
    first = np.where(np.isfinite(first), first, -INF); crude = np.where(np.isfinite(crude), crude, -INF)
    return np.maximum(first, crude)


def main(path, part, parts, U=7.0, batch=6000, budget=10 ** 8):
    cert = Cert(path); t0 = time.time(); a, b = U * part / parts, U * (part + 1) / parts
    nu, nx = max(2, int(np.ceil((b - a) / 0.02))), 160
    eu, ex = np.linspace(a, b, nu + 1), np.linspace(0, np.pi + 1e-9, nx + 1)
    if part == parts - 1: eu[-1] = U + 1e-9
    Lu, Lx = np.meshgrid(eu[:-1], ex[:-1], indexing='ij'); Hu_, Hx_ = np.meshgrid(eu[1:], ex[1:], indexing='ij')
    stack = [np.stack([z.ravel() for z in (Lu, Hu_, Lx, Hx_)], 1)]; done = 0; mn = INF
    while stack:
        B = stack.pop()
        if len(B) > batch: stack.append(B[batch:]); B = B[:batch]
        v = lower(cert, *B.T); ok = v >= 0; done += len(B)
        if ok.any(): mn = min(mn, v[ok].min())
        R = B[~ok]
        if len(R):
            if (R[:, 1] - R[:, 0]).min() < 1e-6 or done > budget: print("FAIL near", R[0], v[~ok][0]); return False
            mu, mx = R[:, :2].mean(1), R[:, 2:].mean(1)
            stack.append(np.concatenate([np.stack(z, 1) for z in ((R[:, 0], mu, R[:, 2], mx), (mu, R[:, 1], R[:, 2], mx), (R[:, 0], mu, mx, R[:, 3]), (mu, R[:, 1], mx, R[:, 3]))]))
    if part == parts - 1:
        # u >= U: 2(cosh u - cos th) <= (2 cosh(u/2))^2, so left side >= e^{(s-1)u/2}/2 * [1/(1+x) - beta - beta x^{s-1}] - H0 e^{-g u^2}, x = e^{-u}
        x = np.exp(-U) * (1 + 1e-12); br = 1 / (1 + x) - cert.beta - cert.beta * x ** (cert.s - 1); tail = 0.5 * np.exp((cert.s - 1) * U / 2) * br - cert.H0 * np.exp(-cert.g.min() * U * U)
        print("tail", "PASS" if br > 0 and tail > 1 else "FAIL", f"{tail:.3g}")
        if not (br > 0 and tail > 1): return False
    print(f"B part {part}/{parts}: PASS cells={done} min={mn:.2e} t={time.time() - t0:.0f}s", flush=True); return True


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), U=float(sys.argv[4]) if len(sys.argv) > 4 else 7.0) else 1)   # optional 4th argument: cut-off U >= 7
