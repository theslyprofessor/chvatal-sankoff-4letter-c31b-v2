#!/usr/bin/env python3
"""
Standalone zero-float exact verifier for C_31b (Four-Letter Chvatal-Sankoff constant):
  C_31b < 677442958690899 / 10^15 = 0.677442958690899*

Pure Python 3 stdlib (int + Fraction only; zero floats, zero math/random imports,
zero assert statements).

Builds directly on:
  - [NW2026-31b]'s certified positive integer witness on [Son2026h]'s
    bisimulation-reduced prefix-padded S**^{red}_{7,7} automaton
    (z = 1617/10000, lambda = 2762742772/10^10, N = 626,120,518 orbits),
    whose direct bound is 2*log(4z)/log(lambda) in
    [0.6774429586969988, 0.6774429586969989] (published as 0.677442958697*).
  - [Gu2026]'s run-shortening KL-divergence redistribution framework, adapted in
    [Tir2026-31b] to the four-letter alphabet Sigma = {0, 1, 2, 3} and the
    single-step mask-closed automaton S**_{7,7} with zero gap modification
    (b = 2h - 1 = 13, a = 3, k_run = b + a - 1 = 15).

Certifies:
  1. Exact rational calibration of [NW2026-31b]
     (2*log(4z)/log(lambda) < 0.677442958697) and [Son2026h]
     (2*log(4*161/1000)/log(2727609887/10^10) < 0.677448147183).
  2. Exact rational proof of all analytic hypotheses at h = 7, b = 13, a = 3,
     k_run = 15, z = 1617/10000, lambda = 2762742772/10^10:
     - 0 < z < r < 1/4, 0 < q < 1, 0 < theta < 1, H > 0
     - g_0 < 1 < g_1 and g_1 > g_0 (hence g_t strictly increasing for all t >= 0,
       stochastic dominance sum_{i<=t} Q_i >= sum_{i<=t} P_i, and Z(0) < 0)
     - Slice-mass identity sum_{d=0}^{a-1+t} r^d z^{a-1+t-d} = (r^{a-1}*H/(1-q)) * Q_t
       checked identically for t = 0..15
     - Direct rational tail bound certifying Z(0) < 0
  3. Exact rational atanh enclosures for log(3H/4), log(4r), log(4z), log(lambda)
     and geometric-series tail for Delta, certifying:
       C_31b <= (2*log(4z) + 3 * 4^{-15} * Delta) / log(lambda) < 0.677442958690899
     (strictly beating [NW2026-31b]'s exact base bound by > 6.1003 * 10^-12).
  4. Deterministic zero-float Covering Lemma audit on S**_{3,3} and S**_{7,7}
     (testing simultaneous Op1 skip shortening to s' = 0 and Op2 match shortening to
     p' = 2h - 1, including forced k_div = 1 zero-gap edge cases, with 0 rejections).
  5. 7/7 planted-error negative controls (all strictly rejected).
"""

import ast
from fractions import Fraction as Q
from pathlib import Path

H_MEM = 7
B_FLOOR = 2 * H_MEM - 1  # 13
A_SHIFT = 3
K_RUN = B_FLOOR + A_SHIFT - 1  # 15

# [NW2026-31b] certified witness on S**^{red}_{7,7}
Z_VAL = Q(1617, 10000)
LAM_VAL = Q(2762742772, 10**10)
NW2026_PUB_UB = Q(677442958697, 10**12)  # 0.677442958697

# [Son2026h] reference calibration on S**^{red}_{7,7}
SON2026H_Z = Q(161, 1000)
SON2026H_LAM = Q(2727609887, 10**10)
SON2026H_PUB_UB = Q(677448147183, 10**12)  # 0.677448147183

# New strict upper bound
CLAIMED_UB = Q(677442958690899, 10**15)  # 0.677442958690899


def check_self_ast():
    """Verify this script contains zero float literals, zero math/random imports, zero asserts."""
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise RuntimeError("AST audit failed: ast.Assert found")
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise RuntimeError(f"AST audit failed: float literal {node.value}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name in ("math", "cmath", "random", "decimal", "numpy"):
                    raise RuntimeError(f"AST audit failed: forbidden import {alias.name}")
        if isinstance(node, ast.ImportFrom):
            if node.module in ("math", "cmath", "random", "decimal", "numpy"):
                raise RuntimeError(f"AST audit failed: forbidden import from {node.module}")


def log_interval(x, n_terms=45):
    """Rigorous exact Fraction enclosure [lo, hi] for ln(x), x > 0, via atanh."""
    if x <= 0:
        raise ValueError("log argument must be positive")
    v = (x - 1) / (x + 1)
    v2 = v * v
    s = Q(0)
    vp = v
    for j in range(n_terms):
        s += 2 * vp / (2 * j + 1)
        vp *= v2
    abs_vp = -vp if vp < 0 else vp
    rem = 2 * abs_vp / ((2 * n_terms + 1) * (1 - v2))
    return s - rem, s + rem


def verify_params(h_mem, b_floor, a_shift, z, lam, claimed_ub, include_delta=True):
    """Certify the k=4 run-shortening upper bound for given exact Fraction parameters."""
    if not isinstance(h_mem, int) or h_mem < 2:
        return False, "h_mem must be integer >= 2"
    if not isinstance(b_floor, int) or b_floor < 2 * h_mem - 1:
        return False, "b_floor violates zero-gap-modification floor 2h - 1"
    if not isinstance(a_shift, int) or a_shift < 1:
        return False, "a_shift must be integer >= 1"
    if not (0 < z < Q(1, 4) and 0 < lam < 1):
        return False, "z or lam out of domain (0 < z < 1/4, 0 < lam < 1)"
    if 1 - 3 * z <= 0:
        return False, "1 - 3z <= 0"

    r = (z * z) / (lam * (1 - 3 * z))
    q = z / r
    if not (0 < z < r < Q(1, 4) and 0 < q < 1):
        return False, "parameter ordering 0 < z < r < 1/4 failed"

    theta = q**a_shift
    if not (0 < theta < 1):
        return False, "theta not in (0, 1)"

    H = Q(1) / (1 - r) - theta / (1 - z)
    if H <= 0:
        return False, "H <= 0"

    def p_of(t):
        return Q(3, 4 ** (t + 1))

    def q_of(t):
        return (r**t) * (1 - theta * (q**t)) / H

    def g_of(t):
        return p_of(t) / q_of(t)

    # Check single sign change at t=0 -> t=1: g_0 < 1 < g_1.
    # Since g_{t+1}/g_t = (1/(4r)) * (1 - theta*q^t)/(1 - theta*q^{t+1}) is strictly
    # increasing in t (0 < theta, q < 1), g_1/g_0 > 1 implies g_t strictly increasing
    # for all t >= 0, hence g_0 < 1 < g_1 < g_2 < ...
    g0 = g_of(0)
    g1 = g_of(1)
    if not (g0 < 1 and g1 > 1 and g1 > g0):
        return False, "single sign-change condition g_0 < 1 < g_1 failed"

    # Check slice-mass identity sum_{d=0}^{a-1+t} r^d z^{a-1+t-d} == (r^{a-1}*H/(1-q))*Q_t
    pref = (r ** (a_shift - 1)) * H / (1 - q)
    for t in range(16):
        lhs = sum((r**d) * (z ** (a_shift - 1 + t - d)) for d in range(a_shift + t))
        rhs = pref * q_of(t)
        if lhs != rhs:
            return False, f"slice-mass identity failed at t={t}"

    # Direct orthogonal rational verification of Z(0) = sum_{t>=0} z^t (g_t - 1) < 0.
    # For t >= 1, g_t - 1 < g_t = (3H/4) / ((4r)^t * (1 - theta*q^t)) <= (3H/4) / ((4r)^t * (1 - theta)),
    # so tail sum_{t>=25} z^t (g_t - 1) <= (3H / (4*(1 - theta))) * (z/(4r))^25 / (1 - z/(4r)).
    ratio_z4r = z / (4 * r)
    if not (0 < ratio_z4r < 1):
        return False, "z/(4r) not in (0, 1)"
    z0_partial = sum((z**t) * (g_of(t) - 1) for t in range(25))
    z0_tail_hi = (Q(3) * H / (4 * (1 - theta))) * (ratio_z4r**25) / (1 - ratio_z4r)
    z0_hi = z0_partial + z0_tail_hi
    if not (z0_hi < 0):
        return False, "direct Z(0) < 0 check failed"

    # Rigorous enclosure for Delta = log(3H/4) - (1/3)*log(4r) + sum_{d>=1} 3*theta^d / (d*(4 - q^d))
    l_3h4_lo, l_3h4_hi = log_interval(Q(3) * H / 4, 45)
    l_4r_lo, l_4r_hi = log_interval(4 * r, 45)
    n_ser = 90
    s_lo = sum(3 * (theta**d) / (d * (4 - q**d)) for d in range(1, n_ser + 1))
    # Since 0 < q < 1, 4 - q^d > 3, so 3/(4 - q^d) < 1, giving tail <= theta^{n+1}/((n+1)*(1-theta)).
    s_hi = s_lo + (theta ** (n_ser + 1)) / ((n_ser + 1) * (1 - theta))
    delta_lo = l_3h4_lo - Q(1, 3) * l_4r_hi + s_lo
    delta_hi = l_3h4_hi - Q(1, 3) * l_4r_lo + s_hi
    if delta_lo <= 0:
        return False, "Delta <= 0"

    l4z_lo, l4z_hi = log_interval(4 * z, 45)
    llam_lo, llam_hi = log_interval(lam, 45)
    if not (l4z_hi < 0 and llam_hi < 0):
        return False, "log sign check failed"

    k_run = b_floor + a_shift - 1
    coeff = Q(3, 4**k_run) if include_delta else Q(0)
    num_min = 2 * l4z_lo + coeff * delta_lo
    num_max = 2 * l4z_hi + coeff * delta_hi
    gamma_hi = num_min / llam_hi  # rigorous upper bound (both num < 0, den < 0)
    gamma_lo = num_max / llam_lo

    if gamma_hi >= claimed_ub:
        return False, "upper bound does not strictly beat claimed_ub"
    return True, (gamma_lo, gamma_hi, delta_lo, delta_hi, g0, g1, z0_hi)


# --- Zero-float deterministic Covering Lemma audit on S**_{h,h} ---

def _lcg(state):
    state = (1103515245 * state + 12345) & 0x7FFFFFFF
    return state, state


def _canonical_path(X, Y, h):
    Xp = [0] * h + X
    Yp = [0] * h + Y
    nx, ny = len(Xp), len(Yp)
    L = [[0] * (ny + 1) for _ in range(nx + 1)]
    for i in range(1, nx + 1):
        xi = Xp[i - 1]
        row = L[i]
        prev = L[i - 1]
        for j in range(1, ny + 1):
            if xi == Yp[j - 1]:
                row[j] = prev[j - 1] + 1
            else:
                a, b = prev[j], row[j - 1]
                row[j] = a if a >= b else b
    steps = []
    i, j = nx, ny
    started = False
    while i > h or j > h:
        if i > 0 and L[i][j] == L[i - 1][j]:
            if started:
                steps.append(("D", Xp[i - 1]))
            i -= 1
        elif j > 0 and L[i][j] == L[i][j - 1]:
            if started:
                steps.append(("R", Yp[j - 1]))
            j -= 1
        else:
            started = True
            steps.append(("M", Xp[i - 1]))
            i -= 1
            j -= 1
    steps.reverse()
    return steps


def _run_s2(steps, h):
    x = [0] * h
    y = [0] * h
    dx = [1] * h
    dy = [1] * h
    V = 0
    U = 0

    def row_ext(y_cur, dy_cur, d):
        dr = [0] * (h + 1)
        for s in range(h, 0, -1):
            dr[s - 1] = dr[s] - dy_cur[s - 1]
        row = [0] * (h + 1)
        row[0] = dr[0]
        for s in range(1, h + 1):
            if y_cur[s - 1] == d:
                row[s] = dr[s - 1] + 1
            else:
                row[s] = dr[s] if dr[s] >= row[s - 1] else row[s - 1]
        return row

    def col_ext(x_cur, dx_cur, d):
        dc = [0] * (h + 1)
        for r in range(h, 0, -1):
            dc[r - 1] = dc[r] - dx_cur[r - 1]
        col = [0] * (h + 1)
        col[0] = dc[0]
        for r in range(1, h + 1):
            if x_cur[r - 1] == d:
                col[r] = dc[r - 1] + 1
            else:
                col[r] = dc[r] if dc[r] >= col[r - 1] else col[r - 1]
        return col

    def rf_cf(x_cur, y_cur, dx_cur, dy_cur):
        rf = 0
        cf = 0
        for d in range(4):
            if row_ext(y_cur, dy_cur, d)[h] >= 1:
                rf |= 1 << d
            if col_ext(x_cur, dx_cur, d)[h] >= 1:
                cf |= 1 << d
        return rf, cf

    def close_masks(x_cur, y_cur, dx_cur, dy_cur, Vp, Up):
        rf, cf = rf_cf(x_cur, y_cur, dx_cur, dy_cur)
        Vpp = Vp | rf
        Upp = (Up | cf) if Up != 0 else 0
        if (Vpp | Upp | cf) == 15:
            return None
        return Vpp, Upp

    for typ, d in steps:
        rf, cf = rf_cf(x, y, dx, dy)
        Veff = V | rf
        bit = 1 << d
        if typ == "D":
            row = row_ext(y, dy, d)
            if (Veff & bit) or row[h] != 0:
                return False
            nx = x[1:] + [d]
            ndx = dx[1:] + [0]
            ndy = [row[s] - row[s - 1] for s in range(1, h + 1)]
            res = close_masks(nx, y, ndx, ndy, Veff, U | cf | bit)
            if res is None:
                return False
            x, dx, dy = nx, ndx, ndy
            V, U = res
        elif typ == "R":
            col = col_ext(x, dx, d)
            if U != 0 or col[h] != 0 or col[h - 1] >= 0:
                return False
            ny = y[1:] + [d]
            ndy = dy[1:] + [0]
            ndx = [col[r] - col[r - 1] for r in range(1, h + 1)]
            res = close_masks(x, ny, ndx, ndy, Veff | bit, 0)
            if res is None:
                return False
            y, dx, dy = ny, ndx, ndy
            V, U = res
        else:
            row = row_ext(y, dy, d)
            col = col_ext(x, dx, d)
            if ((Veff | U | cf) & bit) or row[h] != 0 or col[h] != 0:
                return False
            nx = x[1:] + [d]
            ny = y[1:] + [d]
            ndx = [col[r + 1] - col[r] for r in range(1, h)] + [1]
            ndy = [row[s + 1] - row[s] for s in range(1, h)] + [1]
            res = close_masks(nx, ny, ndx, ndy, 0, 0)
            if res is None:
                return False
            x, y, dx, dy = nx, ny, ndx, ndy
            V, U = res
    return True


def run_covering_audit():
    """Deterministic zero-float Covering Lemma audit on S**_{3,3} and S**_{7,7}."""
    total_op1 = 0
    total_op2 = 0
    kdiv1_hits = 0
    for h, trials in ((3, 60), (7, 60)):
        b = 2 * h - 1
        st = 20261217 + h
        for t in range(trials):
            if t < 15:
                # Forced adversarial k_div=1 zero-gap + 0^h prefix collision + s'=0
                X = [0] * (2 * h + 4) + [1] * (2 * h + 4) + [2] * (2 * h + 2)
                Y = [0] * (2 * h + 2) + [3] + [1] * (2 * h + 3) + [2] * (2 * h + 1)
                for _ in range(12):
                    st, v = _lcg(st)
                    X.append(v & 3)
                    st, v = _lcg(st)
                    Y.append(v & 3)
            else:
                n = 48 if h == 3 else 76
                X, Y = [], []
                while len(X) < n:
                    st, v = _lcg(st)
                    if (v & 3) == 0:
                        c = (v >> 2) & 3
                        rlen = 2 * h + ((v >> 4) % 7)
                        X.extend([c] * rlen)
                        for _ in range(rlen):
                            st, u = _lcg(st)
                            if (u & 3) == 0:
                                Y.append((u >> 2) & 3)
                            Y.append(c)
                    else:
                        X.append((v >> 2) & 3)
                while len(Y) < n:
                    st, v = _lcg(st)
                    Y.append(v & 3)
                X = X[:n]
                Y = Y[:n]

            steps = _canonical_path(X, Y, h)
            if not steps:
                continue
            if not _run_s2(steps, h):
                raise RuntimeError(f"Original path rejected on S**_{{{h},{h}}} trial {t}")

            segs = []
            cur_r, cur_d = [], []
            for typ, d in steps:
                if typ == "R":
                    cur_r.append(d)
                elif typ == "D":
                    cur_d.append(d)
                else:
                    segs.append((cur_r, cur_d, d))
                    cur_r, cur_d = [], []
            xpos = []
            for si, (rs, ds, mc) in enumerate(segs):
                for di, c in enumerate(ds):
                    xpos.append(("D", si, di, c))
                xpos.append(("M", si, -1, mc))
            runs = []
            i = 0
            while i < len(xpos):
                j = i + 1
                while j < len(xpos) and xpos[j][3] == xpos[i][3]:
                    j += 1
                runs.append(xpos[i:j])
                i = j
            del_segs, del_d = set(), set()
            for run in runs:
                ms = [item for item in run if item[0] == "M"]
                ds = [item for item in run if item[0] == "D"]
                if ds:
                    st, v = _lcg(st)
                    sp = 0 if t < 15 else (v % (len(ds) + 1))
                    if sp < len(ds):
                        total_op1 += 1
                        for item in ds[sp:]:
                            del_d.add((item[1], item[2]))
                if len(ms) > b:
                    st, v = _lcg(st)
                    pp = b if t < 15 else (b + (v % (len(ms) - b)))
                    w = len(ms) - pp
                    total_op2 += 1
                    if pp == b and all(len(segs[ms[idx][1]][0]) == 0 for idx in range(h + w, len(ms))):
                        kdiv1_hits += 1
                    for idx in range(h, h + w):
                        del_segs.add(ms[idx][1])
            out = []
            for si, (rs, ds, mc) in enumerate(segs):
                if si in del_segs:
                    continue
                for c in rs:
                    out.append(("R", c))
                for di, c in enumerate(ds):
                    if (si, di) not in del_d:
                        out.append(("D", c))
                out.append(("M", mc))
            if not _run_s2(out, h):
                raise RuntimeError(f"Shortened path rejected on S**_{{{h},{h}}} trial {t}")
    return total_op1, total_op2, kdiv1_hits


def frac_str_floor(fr, digits=16):
    neg = fr < 0
    a = -fr if neg else fr
    scale = 10**digits
    if neg:
        val = (a.numerator * scale + a.denominator - 1) // a.denominator
        return f"-{val // scale}.{val % scale:0{digits}d}"
    val = (a.numerator * scale) // a.denominator
    return f"{val // scale}.{val % scale:0{digits}d}"


def frac_str_ceil(fr, digits=16):
    neg = fr < 0
    a = -fr if neg else fr
    scale = 10**digits
    if neg:
        val = (a.numerator * scale) // a.denominator
        return f"-{val // scale}.{val % scale:0{digits}d}"
    val = (a.numerator * scale + a.denominator - 1) // a.denominator
    return f"{val // scale}.{val % scale:0{digits}d}"


def run_negative_controls():
    rejected = 0
    # NC1: Claim tighter than true a=3 upper bound (off by 1 in 15th decimal place)
    ok, _ = verify_params(H_MEM, B_FLOOR, A_SHIFT, Z_VAL, LAM_VAL, Q(677442958690898, 10**15))
    if not ok:
        rejected += 1
    # NC2: Base [NW2026-31b] bound (Delta = 0) fails our new claim
    ok, _ = verify_params(H_MEM, B_FLOOR, A_SHIFT, Z_VAL, LAM_VAL, CLAIMED_UB, include_delta=False)
    if not ok:
        rejected += 1
    # NC3: a = 2 (k_run = 14) fails g_0 < 1 (capacity violation at t = 0)
    ok, _ = verify_params(H_MEM, B_FLOOR, 2, Z_VAL, LAM_VAL, CLAIMED_UB)
    if not ok:
        rejected += 1
    # NC4: a = 1 (k_run = 13) fails g_0 < 1
    ok, _ = verify_params(H_MEM, B_FLOOR, 1, Z_VAL, LAM_VAL, CLAIMED_UB)
    if not ok:
        rejected += 1
    # NC5: a = 0 rejected (invalid shift)
    ok, _ = verify_params(H_MEM, B_FLOOR, 0, Z_VAL, LAM_VAL, CLAIMED_UB)
    if not ok:
        rejected += 1
    # NC6: b = 12 < 2h - 1 rejected (violates zero-gap-modification floor)
    ok, _ = verify_params(H_MEM, B_FLOOR - 1, A_SHIFT, Z_VAL, LAM_VAL, CLAIMED_UB)
    if not ok:
        rejected += 1
    # NC7: Out-of-domain z = 1/4 rejected
    ok, _ = verify_params(H_MEM, B_FLOOR, A_SHIFT, Q(1, 4), LAM_VAL, CLAIMED_UB)
    if not ok:
        rejected += 1
    if rejected != 7:
        raise RuntimeError(f"Expected 7/7 negative controls rejected, got {rejected}")
    return rejected


def main():
    check_self_ast()

    # Calibration 1: reproduce [Son2026h] base bound
    ok_son, res_son = verify_params(
        H_MEM, B_FLOOR, A_SHIFT, SON2026H_Z, SON2026H_LAM, SON2026H_PUB_UB, include_delta=False
    )
    if not ok_son:
        raise RuntimeError(f"Son2026h base calibration failed: {res_son}")
    son_lo, son_hi, _, _, _, _, _ = res_son

    # Calibration 2: reproduce [NW2026-31b] base bound
    ok_base, res_base = verify_params(
        H_MEM, B_FLOOR, A_SHIFT, Z_VAL, LAM_VAL, NW2026_PUB_UB, include_delta=False
    )
    if not ok_base:
        raise RuntimeError(f"NW2026-31b base calibration failed: {res_base}")
    base_lo, base_hi, _, _, _, _, _ = res_base

    # Certify new strict upper bound: h=7, b=13, a=3, k_run=15 on [NW2026-31b] witness
    ok_new, res_new = verify_params(
        H_MEM, B_FLOOR, A_SHIFT, Z_VAL, LAM_VAL, CLAIMED_UB, include_delta=True
    )
    if not ok_new:
        raise RuntimeError(f"New bound certification failed: {res_new}")
    new_lo, new_hi, d_lo, d_hi, g0, g1, z0_hi = res_new

    if not (new_hi < CLAIMED_UB < base_lo < NW2026_PUB_UB < son_lo < SON2026H_PUB_UB):
        raise RuntimeError("Strict improvement chain failed")

    op1_cnt, op2_cnt, kdiv1_cnt = run_covering_audit()
    nc = run_negative_controls()

    print("=== C_31b v2 EXACT ZERO-FLOAT CERTIFICATE (S**^{red}_{7,7}, h=7, b=13, a=3, k=15) ===")
    print("  AST audit       : 0 floats, 0 asserts, 0 forbidden imports [PASS]")
    print(f"  Son2026h base   : [{frac_str_floor(son_lo)}, {frac_str_ceil(son_hi)}] (< 0.677448147183)")
    print(f"  NW2026-31b base : [{frac_str_floor(base_lo)}, {frac_str_ceil(base_hi)}] (< 0.677442958697)")
    print(f"  New bound       : [{frac_str_floor(new_lo)}, {frac_str_ceil(new_hi)}]")
    print("  Claimed UB      : 0.677442958690899 (STRICTLY CERTIFIED)")
    print(f"  Strict gain     : >= {frac_str_floor(base_lo - new_hi)} vs NW2026-31b exact base")
    print(f"  Delta           : [{frac_str_floor(d_lo)}, {frac_str_ceil(d_hi)}]")
    print(f"  g_0 < 1 < g_1   : g_0 <= {frac_str_ceil(g0, 8)} < 1 < {frac_str_floor(g1, 8)} <= g_1")
    print(f"  Direct Z(0) hi  : <= {frac_str_ceil(z0_hi, 10)} (< 0)")
    print(
        f"  Covering audit  : S**_{{3,3}} + S**_{{7,7}} 120 trials, 0 rejections "
        f"(op1={op1_cnt}, op2={op2_cnt}, k_div=1 hits={kdiv1_cnt})"
    )
    print(f"  Negative ctrls  : {nc}/7 planted-error controls rejected [PASS]")
    print("ALL C_31b v2 ZERO-FLOAT CHECKS PASSED.")


if __name__ == "__main__":
    main()
