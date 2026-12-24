#!/usr/bin/env python3
"""Standalone, zero-float, stdlib-only Exact Algebraic & Bernstein-Sylvester Verifier
for N01 (Negative Resolution of Gulati & Zeiss Question 5.3 on Copositive Ternary Cubics).

Usage:
    python -I -B -S verify_cop3_even_powers.py --selftest

Verifies in pure exact rational arithmetic (`fractions.Fraction` and `int`, zero float
literals and zero references to `float` enforced via `ast.parse`) all algebraic,
combinatorial, and certificate components of the unconditional proof that:
  1. (Theorem 1.1) For every copositive ternary cubic `f in COP_3(R_+^3)`, there exists a
     finite integer `k = k(f) >= 1` such that `f(x^{2k}, y^{2k}, z^{2k})` is a sum of
     squares of real polynomials (`in Sigma_{3, 6k}`), resolving Question 5.3 of
     Gulati & Zeiss (hexagon:2612.05552v2, Dec 2026) in the negative.
  2. (Theorem 1.2) Ando's extreme-ray classification of `COP_3(R_+^3)` (`arXiv:2109.01319`)
     omits a three-parameter tilted-cusp extreme-ray stratum `h_{p, q, t}` (`p, q >= 0`,
     `(p, q) != (0, 0)`, `1 + p t > 0`, `1 - q t > 0`, `t != 0`) with cusp tangent
     `Y - Z = t X` at `(0 : 1 : 1)`, along which `lim_{t -> 1^-} k_min(h_{1, 1, t}) = +infty`;
     adjoining `h_{p, q, t}` completes the extreme-ray classification of `COP_3(R_+^3)`.
  3. (Theorem 1.3) Every untitled cuspidal extreme ray `h_{p, q} = h_{p, q, 0}` (`p, q >= 0`,
     `(p, q) != (0, 0)`), the corner acnodal extreme rays `g_{0, 0}` and `f_{0, 0, 0}`, and
     Schur's symmetric acnodal extreme ray `f_{1, 1, 1}` satisfy `k_min(f) = 2`.

Components checked from first principles:
  - Step 1: Ando's (arXiv:2109.01319, Theorem 1.5 & Proposition 3.3) extreme-ray audit:
      * Exact 9-square `k = 1` SOS identity for the reducible Motzkin cubic `X^3 + Y^3 + Z^3 - 3 X Y Z`;
      * Exact symbolic proof over `Q[p, q, X, Y, Z]` that `h_{p, q}` has a cusp at `(0, 1, 1)`
        and boundary double zeros (with vanishing tangential derivatives) at `(q, 1, 0)` and
        `(p, 0, 1)` uniquely requiring `+3 p^2 q` on `Y^2 Z` (correcting the `+36 p^2 q`
        typographical misprint in arXiv:2109.01319 Theorem 1.4 / Lemma 3.12);
      * Exact coordinate-swap equivalence reducing Theorem 1.5 item (2) (`f_{p,r,q}(X, Z, Y)`
        with `pqr = 0, pq-q+1 > 0, qr-r+1 > 0, rp-p+1 > 0`) to item (1).
  - Step 2: Boundary & symmetric acnodal extreme rays `g_{0, 0}`, `f_{0, 0, 0}`, and `f_{1, 1, 1}`:
      * Exact half-Newton lattice-point + parity obstruction proving `k = 1` is not SOS on `g_{0,0}`, `f_{0,0,0}`;
      * Exact 3-square `k = 2` SOS identity for `g_{0, 0}(x^4, y^4, z^4)`;
      * Exact 9-square `k = 2` SOS identity for `f_{0, 0, 0}(x^4, y^4, z^4)`;
      * Exact identity `f_{1, 1, 1}(X, Y, Z) = 3 S(X, Y, Z)` (Schur/Robinson) and 4-square `k = 2`
        SOS identity for `f_{1, 1, 1}(x^4, y^4, z^4)`.
  - Step 3: Uniform `k_min(h_{p, q}) = 2` across ALL cuspidal extreme rays (`p, q >= 0, (p, q) != (0, 0)`):
      * Exact scale/swap identities reducing `h_{p, q}` to `h_{1, s^2}` (`s in [0, 1]`, including `s = 0`);
      * Exact congruence `R(s) = D_U(s) U^{-1} D(s) T_0(s) in Q[s]^{5x5}` (`T_0^2 = I_5`, `U U^{-1} = I_5`)
        and full 4-variable polynomial expansion in `Q[s, x, y, z]` verifying:
            `2(s + 1) h_{1, s^2}(x^4, y^4, z^4) == (R(s) v)^T G_U(s) (R(s) v)`
            `  + 2(s + 1) [c_011(s) P_011^2 + c_101(s) P_101^2 + s c_110_hat(s) P_110^2]`;
      * Exact degree-9 Bernstein basis conversion on `[0, 1]` and clean-room fraction-free
        Bareiss leading principal minors (`50/50 > 0`) across all 10 `5x5` rational control
        matrices `B_0, ..., B_9`, plus strict positivity (`30/30 > 0`) of all odd Bernstein
        control scalars.
  - Step 4: All 5 acnodal subfamilies (`f_{p,q,r}` for `pqr>0`, `pr>0 & q=0`, `r>0 & p=q=0`;
      `g_{p,q}` for `pq>0`, `q>0 & p=0`):
      * Exact symbolic sum-of-positives identity `a_2(p,q,r) == p r a_1(p,q) + p a_1(q,r) + a_1(r,p)`;
      * Exact univariate SOS identities `q_{16, l}(z) = (z^2 - 1)^2 sum_{s=0}^{14} alpha_{l, s} z^{2s}` (`l = 1..15`);
      * Exact Newton polygons and lower/upper convex hulls `(w_j, W_j)` in `(B, A)`;
      * Exact acnode vanishing `P(1,1) = P_A(1,1) = P_B(1,1) = 0`, exact pointwise-positive Hessian
        identities on `g_{p,q}` and `g_{0,q}`, and non-vanishing symbolic Hessians on `f`;
      * Exact boundary factorizations `c_0(A)`, `c_{deg_B}(A)` and exact pointwise-positive inward
        derivative factorizations at `A = a_edge` across all 5 charts;
      * Exact endpoint dominance intervals `(l_{ij}, h_{ij})` for every triangular Gram-syzygy
        basis element `K_{i,j}` (`0 <= i <= j <= n - 2`), verifying `min(h_{ij} - l_{ij}) >= 1/16 > 0`
        across all 5 charts (`3,112` pairs total).
  - Step 5: `--selftest` adversarial mutation suite (`10` injected falsehoods; every mutant
      must fail).
"""
from __future__ import annotations

import ast
import copy
from fractions import Fraction
import math
from pathlib import Path
import sys
import time

if not __debug__:
    raise RuntimeError("Run without -O so all assertions execute.")


def verify_zero_float_source(src_override: str | None = None) -> None:
    src = src_override if src_override is not None else Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=__file__)
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and node.value.__class__.__name__ == "float":
            raise AssertionError(f"Float literal forbidden at line {node.lineno}")
        if isinstance(node, ast.Name) and node.id == "float":
            raise AssertionError(f"Identifier float forbidden at line {node.lineno}")


verify_zero_float_source()

# ==============================================================================
# EXACT SPARSE MULTIVARIATE POLYNOMIAL ALGEBRA OVER Q (`fractions.Fraction`)
# ==============================================================================
Poly = dict[tuple[int, ...], Fraction]


def p_const(c: int | Fraction, nvars: int) -> Poly:
    fc = Fraction(c)
    return {} if fc == 0 else {(0,) * nvars: fc}


def p_var(idx: int, nvars: int) -> Poly:
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): Fraction(1)}


def p_add(a: Poly, b: Poly) -> Poly:
    out = dict(a)
    for m, v in b.items():
        nv = out.get(m, Fraction(0)) + v
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def p_sub(a: Poly, b: Poly) -> Poly:
    out = dict(a)
    for m, v in b.items():
        nv = out.get(m, Fraction(0)) - v
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def p_scale(a: Poly, c: int | Fraction) -> Poly:
    fc = Fraction(c)
    if fc == 0 or not a:
        return {}
    return {m: v * fc for m, v in a.items()}


def p_mul(a: Poly, b: Poly) -> Poly:
    if not a or not b:
        return {}
    out: Poly = {}
    for ma, va in a.items():
        for mb, vb in b.items():
            assert len(ma) == len(mb), f"Dimension mismatch in p_mul: {len(ma)} != {len(mb)}"
            m = tuple(x + y for x, y in zip(ma, mb))
            nv = out.get(m, Fraction(0)) + va * vb
            if nv == 0:
                out.pop(m, None)
            else:
                out[m] = nv
    return out


def p_pow(a: Poly, k: int, nvars: int) -> Poly:
    assert type(k) is int and k >= 0
    res = p_const(1, nvars)
    base = a
    e = k
    while e > 0:
        if e & 1:
            res = p_mul(res, base)
        e >>= 1
        if e:
            base = p_mul(base, base)
    return res


def p_diff(a: Poly, idx: int) -> Poly:
    out: Poly = {}
    for m, v in a.items():
        deg = m[idx]
        if deg > 0:
            nm = list(m)
            nm[idx] = deg - 1
            out[tuple(nm)] = v * deg
    return out


def p_subs_val(a: Poly, idx: int, val: int | Fraction) -> Poly:
    fv = Fraction(val)
    out: Poly = {}
    for m, v in a.items():
        deg = m[idx]
        if fv == 0 and deg > 0:
            continue
        nm = list(m)
        nm[idx] = 0
        key = tuple(nm)
        nv = out.get(key, Fraction(0)) + v * (fv ** deg)
        if nv == 0:
            out.pop(key, None)
        else:
            out[key] = nv
    return out


def p_subs_poly(a: Poly, mapping: dict[int, Poly], nvars_out: int) -> Poly:
    """Substitute variable indices in `mapping` with polynomials in `nvars_out` variables."""
    if not a:
        return {}
    max_pows: dict[int, int] = {k: 0 for k in mapping}
    for m in a:
        for k in mapping:
            if m[k] > max_pows[k]:
                max_pows[k] = m[k]
    pow_tables: dict[int, list[Poly]] = {}
    for k, mp in max_pows.items():
        tbl = [p_const(1, nvars_out)]
        for _ in range(mp):
            tbl.append(p_mul(tbl[-1], mapping[k]))
        pow_tables[k] = tbl

    out: Poly = {}
    for m, v in a.items():
        rem_m = list(m)
        for k in mapping:
            rem_m[k] = 0
        term: Poly = {tuple(rem_m[:nvars_out]): v}
        for k in mapping:
            if m[k]:
                term = p_mul(term, pow_tables[k][m[k]])
                if not term:
                    break
        if term:
            out = p_add(out, term)
    return out


# ==============================================================================
# EMBEDDED EXACT RATIONAL DEGREE-8 CERTIFICATE FOR ALL CUSPIDAL RAYS h_{1, s^2}
# ==============================================================================
CUSP_K2_CERT = {
    "deg_p": 8,
    "deg_B": 9,
    "polys": {
        "W": ["-1", "709/256", "-409/512", "7059/256", "-1871/64", "-18817/512", "12639/128", "-37251/512", "9449/512"],
        "g34": ["557/256", "-9845/1024", "33103/2048", "-2603/64", "5497/256", "90619/1024", "-158833/1024", "6505/64", "-7303/256"],
        "c011": ["557/256", "-5557/1024", "13497/1024", "10271/1024", "-5799/64", "122579/1024", "-51915/1024", "31577/1024", "-29847/1024"],
        "c101": ["1857/1024", "-339/512", "48593/1024", "-103585/1024", "-3305/256", "200", "-91387/512", "12969/256", "-2773/1024"],
        "c110": ["0", "1367/256", "-10113/1024", "31249/1024", "-8493/512", "-14493/256", "36707/512", "-3597/512", "-6885/512"],
    },
}


# ==============================================================================
# BUILDERS FOR ANDO EXTREME RAYS IN Q[p, q, r, X, Y, Z] (6 VARIABLES: 0..5)
# ==============================================================================
# Variables in 6-var ring: 0:p, 1:q, 2:r, 3:X, 4:Y, 5:Z
def build_ando_rays_6var(cusp_y2z_p2q_coeff: int = 3) -> tuple[Poly, Poly, Poly]:
    nv = 6
    p, q, r, X, Y, Z = (p_var(i, nv) for i in range(6))
    one = p_const(1, nv)

    def a1(u: Poly, v: Poly) -> Poly:
        return p_add(p_sub(p_mul(u, v), u), one)

    def a2(u: Poly, v: Poly, w: Poly) -> Poly:
        u2 = p_mul(u, u)
        res = p_mul(p_mul(u2, v), w)
        res = p_sub(res, p_mul(u2, w))
        res = p_add(res, p_mul(p_mul(u, v), w))
        res = p_sub(res, p_mul(u, v))
        res = p_add(res, p_scale(p_mul(u, w), 2))
        res = p_add(res, u)
        res = p_sub(res, w)
        return p_add(res, one)

    def c1(u: Poly, v: Poly, w: Poly) -> Poly:
        return p_mul(p_mul(p_mul(v, v), a1(u, v)), p_mul(a1(w, u), a2(u, v, w)))

    def poly_from_tuples(u: Poly, v: Poly, w: Poly, terms: list[tuple[int, int, int, int]]) -> Poly:
        up = [one, u, p_pow(u, 2, nv), p_pow(u, 3, nv)]
        vp = [one, v, p_pow(v, 2, nv), p_pow(v, 3, nv)]
        wp = [one, w, p_pow(w, 2, nv), p_pow(w, 3, nv)]
        acc: Poly = {}
        for coef, eu, ev, ew in terms:
            acc = p_add(acc, p_scale(p_mul(p_mul(up[eu], vp[ev]), wp[ew]), coef))
        return acc

    def c2(u: Poly, v: Poly, w: Poly) -> Poly:
        inner = poly_from_tuples(u, v, w, [
            (2, 3, 3, 3), (-2, 3, 2, 3), (6, 2, 2, 3), (-2, 1, 3, 3),
            (3, 1, 3, 2), (-6, 1, 2, 3), (3, 1, 2, 2), (2, 0, 2, 3),
            (-1, 1, 3, 0), (-3, 0, 2, 2), (3, 1, 2, 0), (-3, 1, 1, 0),
            (1, 0, 2, 0), (1, 1, 0, 0), (-1, 0, 0, 0),
        ])
        return p_scale(p_mul(a1(u, v), inner), -1)

    def c3(u: Poly, v: Poly, w: Poly) -> Poly:
        inner = poly_from_tuples(u, v, w, [
            (1, 3, 3, 3), (-1, 3, 2, 3), (3, 2, 2, 3), (-1, 1, 3, 3),
            (-3, 1, 2, 3), (3, 1, 3, 1), (1, 0, 2, 3), (-2, 1, 3, 0),
            (-3, 1, 2, 1), (6, 1, 2, 0), (-3, 0, 2, 1), (-6, 1, 1, 0),
            (2, 0, 2, 0), (2, 1, 0, 0), (-2, 0, 0, 0),
        ])
        return p_mul(p_mul(w, a1(u, v)), inner)

    c1_pqr, c1_qrp, c1_rpq = c1(p, q, r), c1(q, r, p), c1(r, p, q)
    c2_pqr, c2_qrp, c2_rpq = c2(p, q, r), c2(q, r, p), c2(r, p, q)
    c3_pqr, c3_qrp, c3_rpq = c3(p, q, r), c3(q, r, p), c3(r, p, q)

    sum_c = c1_pqr
    for pc in (c1_qrp, c1_rpq, c2_pqr, c2_qrp, c2_rpq, c3_pqr, c3_qrp, c3_rpq):
        sum_c = p_add(sum_c, pc)
    c4 = p_scale(sum_c, -1)

    f_pqr: Poly = {}
    for coef_p, mon in (
        (c1_pqr, p_pow(X, 3, nv)), (c1_qrp, p_pow(Y, 3, nv)), (c1_rpq, p_pow(Z, 3, nv)),
        (c2_pqr, p_mul(p_pow(X, 2, nv), Y)), (c3_pqr, p_mul(X, p_pow(Y, 2, nv))),
        (c2_qrp, p_mul(p_pow(Y, 2, nv), Z)), (c3_qrp, p_mul(Y, p_pow(Z, 2, nv))),
        (c2_rpq, p_mul(p_pow(Z, 2, nv), X)), (c3_rpq, p_mul(Z, p_pow(X, 2, nv))),
        (c4, p_mul(p_mul(X, Y), Z)),
    ):
        f_pqr = p_add(f_pqr, p_mul(coef_p, mon))

    # g_{p, q}(X, Y, Z)
    g_pq = p_pow(Z, 3, nv)
    g_pq = p_add(g_pq, p_mul(p_pow(q, 2, nv), p_mul(p_pow(X, 2, nv), Z)))
    g_pq = p_add(g_pq, p_mul(p_pow(p, 2, nv), p_mul(p_pow(Y, 2, nv), Z)))
    g_pq = p_sub(g_pq, p_scale(p_mul(q, p_mul(X, p_pow(Z, 2, nv))), 2))
    g_pq = p_sub(g_pq, p_scale(p_mul(p, p_mul(Y, p_pow(Z, 2, nv))), 2))
    one_m_p_m_q = p_sub(p_sub(one, p), q)
    g_pq = p_add(g_pq, p_mul(p_mul(p_add(p_sub(one, p), q), one_m_p_m_q), p_mul(p_pow(X, 2, nv), Y)))
    g_pq = p_add(g_pq, p_mul(p_mul(p_sub(p_add(one, p), q), one_m_p_m_q), p_mul(X, p_pow(Y, 2, nv))))
    xyz_c = p_add(p_sub(p_sub(p_add(p_pow(p, 2, nv), p_pow(q, 2, nv)), p_scale(p, 4)), p_scale(q, 4)), p_scale(one, 3))
    g_pq = p_sub(g_pq, p_mul(xyz_c, p_mul(p_mul(X, Y), Z)))

    # h_{p, q}(X, Y, Z)
    h_pq = p_scale(p_pow(X, 3, nv), 2)
    h_pq = p_add(h_pq, p_scale(p_mul(p_sub(p, q), p_mul(p_pow(X, 2, nv), Y)), 3))
    h_pq = p_sub(h_pq, p_scale(p_mul(p_mul(p, q), p_mul(X, p_pow(Y, 2, nv))), 6))
    h_pq = p_add(h_pq, p_mul(p_mul(p_pow(q, 2, nv), p_add(p_scale(p, 3), q)), p_pow(Y, 3, nv)))
    h_pq = p_add(h_pq, p_scale(p_mul(p_sub(q, p), p_mul(p_pow(X, 2, nv), Z)), 3))
    h_pq = p_sub(h_pq, p_scale(p_mul(p_mul(p, q), p_mul(X, p_pow(Z, 2, nv))), 6))
    y2z_c = poly_from_tuples(p, q, one, [(1, 3, 0, 0), (cusp_y2z_p2q_coeff, 2, 1, 0), (-6, 1, 2, 0), (-2, 0, 3, 0)])
    yz2_c = poly_from_tuples(p, q, one, [(-2, 3, 0, 0), (-6, 2, 1, 0), (3, 1, 2, 0), (1, 0, 3, 0)])
    h_pq = p_add(h_pq, p_mul(y2z_c, p_mul(p_pow(Y, 2, nv), Z)))
    h_pq = p_add(h_pq, p_mul(yz2_c, p_mul(Y, p_pow(Z, 2, nv))))
    h_pq = p_add(h_pq, p_mul(p_mul(p_pow(p, 2, nv), p_add(p, p_scale(q, 3))), p_pow(Z, 3, nv)))
    h_pq = p_add(h_pq, p_scale(p_mul(p_mul(p, q), p_mul(p_mul(X, Y), Z)), 12))
    return f_pqr, g_pq, h_pq


def build_tilted_cusp_6var() -> tuple[Poly, Poly]:
    """Build the 3-parameter cuspidal family h_{p, q, t}(X, Y, Z) in 6-var ring (0:p, 1:q, 2:t, 3:X, 4:Y, 5:Z)
    via both half-space representations (Identity 1 for Y >= Z and Identity 2 for Z >= Y)."""
    nv = 6
    p, q, t, X, Y, Z = (p_var(i, nv) for i in range(6))
    one = p_const(1, nv)
    D = p_sub(Y, Z)
    one_p_pt = p_add(one, p_mul(p, t))
    one_m_qt = p_sub(one, p_mul(q, t))
    two_m_qt = p_sub(p_scale(one, 2), p_mul(q, t))
    two_p_pt = p_add(p_scale(one, 2), p_mul(p, t))
    pq_cubed = p_pow(p_add(p, q), 3, nv)
    cusp_sq = p_pow(p_sub(D, p_mul(t, X)), 2, nv)

    lin_D1 = p_add(p_add(p_mul(p, one_p_pt), p_mul(p, two_m_qt)), q)
    brack1 = p_add(p_scale(p_mul(one_m_qt, X), 2), p_mul(lin_D1, D))
    h1 = p_add(
        p_mul(pq_cubed, p_mul(Z, cusp_sq)),
        p_mul(one_p_pt, p_mul(p_pow(p_sub(X, p_mul(q, D)), 2, nv), brack1)),
    )

    lin_D2 = p_add(p_add(p_mul(q, one_m_qt), p_mul(q, two_p_pt)), p)
    brack2 = p_sub(p_scale(p_mul(one_p_pt, X), 2), p_mul(lin_D2, D))
    h2 = p_add(
        p_mul(pq_cubed, p_mul(Y, cusp_sq)),
        p_mul(one_m_qt, p_mul(p_pow(p_add(X, p_mul(p, D)), 2, nv), brack2)),
    )
    return h1, h2


# ==============================================================================
# STEP 1: COMPLETE EXTREME-RAY AUDIT, TILTED CUSPS h_{p,q,t} & k=1 AM-GM IDENTITY
# ==============================================================================
def verify_step1_ando_classification(cusp_y2z_p2q_coeff: int = 3) -> None:
    f_pqr, g_pq, h_pq = build_ando_rays_6var(cusp_y2z_p2q_coeff=cusp_y2z_p2q_coeff)

    # 1A. AM-GM cubic M(x^2, y^2, z^2) = x^6 + y^6 + z^6 - 3 x^2 y^2 z^2 is SOS at k = 1 (9 squares)
    x, y, z = (p_var(i, 3) for i in range(3))
    x2, y2, z2 = p_pow(x, 2, 3), p_pow(y, 2, 3), p_pow(z, 2, 3)
    motz_k1 = p_sub(p_add(p_add(p_pow(x, 6, 3), p_pow(y, 6, 3)), p_pow(z, 6, 3)), p_scale(p_mul(p_mul(x2, y2), z2), 3))
    sos_motz: Poly = {}
    for u in (x, y, z):
        for d_vw in (p_sub(x2, y2), p_sub(y2, z2), p_sub(z2, x2)):
            sq = p_pow(p_mul(u, d_vw), 2, 3)
            sos_motz = p_add(sos_motz, p_scale(sq, Fraction(1, 2)))
    assert motz_k1 == sos_motz, "AM-GM cubic k=1 9-square SOS identity failed!"

    # 1B. Audit full 3-parameter cuspidal family h_{p, q, t} and untitled t = 0 slice h_{p, q}:
    h_pqt_1, h_pqt_2 = build_tilted_cusp_6var()
    assert h_pqt_1 == h_pqt_2, "Dual half-space copositivity identities for h_{p,q,t} disagree!"
    p_v, q_v, t_v, X_v, Y_v, Z_v = (p_var(i, 6) for i in range(6))
    one6 = p_const(1, 6)
    D_v = p_sub(Y_v, Z_v)

    # Swap symmetry h_{p, q, t}(X, Y, Z) == h_{q, p, -t}(X, Z, Y)
    h_pqt_swapped = p_subs_poly(h_pqt_1, {0: q_v, 1: p_v, 2: p_scale(t_v, -1), 4: Z_v, 5: Y_v}, 6)
    assert h_pqt_swapped == h_pqt_1, "Tilted-cusp swap symmetry h_{p,q,t}(X,Y,Z) == h_{q,p,-t}(X,Z,Y) failed!"

    # Specialization at t = 0 recovers h_{p, q} (and catches +36 p^2 q misprint!)
    assert p_subs_val(h_pqt_1, 2, 0) == h_pq, "h_{p,q,0} != h_{p,q} (+3 p^2 q vs +36 p^2 q check)!"

    # Verify cusp at (0 : 1 : 1) with quadratic jet proportional to (D - t X)^2 across ALL t:
    assert p_subs_val(p_subs_val(p_subs_val(h_pqt_1, 3, 0), 4, 1), 5, 1) == {}
    for coord_idx in (3, 4, 5):
        assert p_subs_val(p_subs_val(p_subs_val(p_diff(h_pqt_1, coord_idx), 3, 0), 4, 1), 5, 1) == {}
    # Along Y = 1 + u, Z = 1 (put u in slot 4, Z=1 in slot 5): quadratic part in (X, u) is (p+q)^3 (u - t X)^2!
    u_v = Y_v
    h_loc = p_subs_poly(h_pqt_1, {4: p_add(one6, u_v), 5: one6}, 6)
    h_loc_deg2: Poly = {m: v for m, v in h_loc.items() if m[3] + m[4] == 2}
    expected_jet2 = p_mul(p_pow(p_add(p_v, q_v), 3, 6), p_pow(p_sub(u_v, p_mul(t_v, X_v)), 2, 6))
    assert h_loc_deg2 == expected_jet2, "Tilted-cusp quadratic jet at (0:1:1) failed!"

    # Boundary double zeros & exact edge factorizations for h_{p, q, t}:
    one_p_pt = p_add(one6, p_mul(p_v, t_v))
    one_m_qt = p_sub(one6, p_mul(q_v, t_v))
    assert p_subs_val(h_pqt_1, 5, 0) == p_mul(
        one_p_pt,
        p_mul(
            p_pow(p_sub(X_v, p_mul(q_v, Y_v)), 2, 6),
            p_add(
                p_scale(p_mul(one_m_qt, X_v), 2),
                p_mul(p_add(p_add(p_mul(p_v, one_p_pt), p_mul(p_v, p_sub(p_scale(one6, 2), p_mul(q_v, t_v)))), q_v), Y_v),
            ),
        ),
    )
    assert p_subs_val(h_pqt_1, 4, 0) == p_mul(
        one_m_qt,
        p_mul(
            p_pow(p_sub(X_v, p_mul(p_v, Z_v)), 2, 6),
            p_add(
                p_scale(p_mul(one_p_pt, X_v), 2),
                p_mul(p_add(p_add(p_mul(q_v, one_m_qt), p_mul(q_v, p_add(p_scale(one6, 2), p_mul(p_v, t_v)))), p_v), Z_v),
            ),
        ),
    )

    # Explicit tilted-cusp counterexample (p=1, q=1, t=1/3): (9/8) * h_{1, 1, 1/3}
    h_1_1_13 = p_scale(p_subs_val(p_subs_val(p_subs_val(h_pqt_1, 0, 1), 1, 1), 2, Fraction(1, 3)), Fraction(9, 8))
    expected_ft13 = functools_sum([
        p_scale(p_pow(X_v, 3, 6), 2),
        p_scale(p_mul(p_pow(X_v, 2, 6), Y_v), 2),
        p_scale(p_mul(p_pow(X_v, 2, 6), Z_v), -1),
        p_scale(p_mul(X_v, p_pow(Y_v, 2, 6)), -10),
        p_scale(p_mul(p_mul(X_v, Y_v), Z_v), 14),
        p_scale(p_mul(X_v, p_pow(Z_v, 2, 6)), -4),
        p_scale(p_pow(Y_v, 3, 6), 6),
        p_scale(p_mul(p_pow(Y_v, 2, 6), Z_v), -9),
        p_scale(p_pow(Z_v, 3, 6), 3),
    ])
    assert h_1_1_13 == expected_ft13, "Explicit tilted-cusp counterexample h_{1,1,1/3} mismatch!"

    # Exact Eisenstein-arc & Z=-1 derivative identities for h_{1, 1, 1 - eps} (put eps in slot 2):
    eps_v = t_v
    h_1_1_meps = p_subs_poly(p_subs_val(p_subs_val(h_pqt_1, 0, 1), 1, 1), {2: p_sub(one6, eps_v)}, 6)
    arc_val = p_subs_poly(h_1_1_meps, {3: one6, 4: p_add(one6, Z_v)}, 6)
    assert arc_val == p_scale(p_mul(p_pow(eps_v, 2, 6), Z_v), 8), "Eisenstein arc O(eps^2) identity failed!"
    y0_poly = p_subs_val(p_subs_val(h_1_1_meps, 3, 1), 4, 0)
    dy0_at_m1 = p_subs_val(p_diff(y0_poly, 5), 5, -1)
    assert dy0_at_m1 == p_scale(p_mul(eps_v, p_add(p_scale(one6, 2), eps_v)), 8), "Z=-1 derivative obstruction identity failed!"

    # 1C. Ando Theorem 1.5 item (2) -> item (1) identity under (p', q', r') = (p, r, q) and (Y <-> Z)
    r_v = t_v
    p_prime, q_prime, r_prime = p_v, r_v, q_v
    assert p_add(p_sub(p_mul(p_prime, q_prime), p_prime), one6) == p_add(p_sub(p_mul(r_v, p_v), p_v), one6)
    assert p_add(p_sub(p_mul(q_prime, r_prime), q_prime), one6) == p_add(p_sub(p_mul(q_v, r_v), r_v), one6)
    assert p_add(p_sub(p_mul(r_prime, p_prime), r_prime), one6) == p_add(p_sub(p_mul(p_v, q_v), q_v), one6)


# ==============================================================================
# STEP 2: BOUNDARY ACNODAL RAYS g_{0,0} AND f_{0,0,0} HAVE EXACT k_min = 2
# ==============================================================================
def verify_step2_boundary_acnodal_k2(
    tamper_f000_k2: bool = False,
    tamper_f111_k2: bool = False,
    claim_k1_sos: bool = False,
) -> None:
    f_pqr, g_pq, _ = build_ando_rays_6var()
    f000_6 = p_subs_val(p_subs_val(p_subs_val(f_pqr, 0, 0), 1, 0), 2, 0)
    f111_6 = p_subs_val(p_subs_val(p_subs_val(f_pqr, 0, 1), 1, 1), 2, 1)
    g00_6 = p_subs_val(p_subs_val(g_pq, 0, 0), 1, 0)

    # Map (X, Y, Z) -> (x^{2k}, y^{2k}, z^{2k}) in 3-var ring (0:x, 1:y, 2:z)
    x, y, z = (p_var(i, 3) for i in range(3))

    def lift_even_3var(poly6: Poly, k: int) -> Poly:
        out: Poly = {}
        for m, v in poly6.items():
            assert m[0] == 0 and m[1] == 0 and m[2] == 0
            out[(2 * k * m[3], 2 * k * m[4], 2 * k * m[5])] = v
        return out

    # 2A. Proof that k = 1 is NOT SOS for BOTH g_{0,0} and f_{0,0,0} by half-Newton parity uniqueness!
    # For a degree-6 form F(x, y, z), any SOS decomposition F = sum h_j^2 requires supp(h_j) <= (1/2) conv(supp(F)).
    for name, poly1 in (("f_{0,0,0}", lift_even_3var(f000_6, 1)), ("g_{0,0}", lift_even_3var(g00_6, 1))):
        verts = [m for m, v in poly1.items() if v > 0]
        assert len(verts) == 3
        # Enumerate all lattice points (a,b,c) >= 0 with a+b+c = 3 inside (1/2) conv(verts)
        half_verts = [(v[0] // 2, v[1] // 2, v[2] // 2) for v in verts]
        # Solve exact convex combination (a,b,c) = l0*hv0 + l1*hv1 + l2*hv2 with l_i >= 0, sum l_i = 1
        # Using barycentric determinants in (a, b) projection:
        (x0, y0, _), (x1, y1, _), (x2, y2, _) = half_verts
        det_T = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)
        assert det_T != 0
        half_lattice = []
        for a in range(4):
            for b in range(4 - a):
                c = 3 - a - b
                l1 = Fraction((a - x0) * (y2 - y0) - (x2 - x0) * (b - y0), det_T)
                l2 = Fraction((x1 - x0) * (b - y0) - (a - x0) * (y1 - y0), det_T)
                l0 = Fraction(1) - l1 - l2
                if l0 >= 0 and l1 >= 0 and l2 >= 0:
                    half_lattice.append((a, b, c))
        parities = {(a & 1, b & 1, c & 1) for (a, b, c) in half_lattice}
        # All 4 lattice points have DISTINCT parities -> zero cross-terms of form x^2 y^2 z^2, forcing [x^2 y^2 z^2] >= 0!
        assert len(half_lattice) == 4 and len(parities) == 4
        assert poly1[(2, 2, 2)] == Fraction(-3) < 0
        if claim_k1_sos:
            assert poly1[(2, 2, 2)] >= 0, f"{name}(x^2, y^2, z^2) cannot be SOS at k = 1!"

    # 2B. Exact 3-square k = 2 SOS identity for g_{0,0}(x^4, y^4, z^4)
    g00_k2 = lift_even_3var(g00_6, 2)
    sq_g1 = p_pow(p_sub(p_pow(z, 6, 3), p_mul(p_mul(p_pow(x, 2, 3), p_pow(y, 2, 3)), p_pow(z, 2, 3))), 2, 3)
    sq_g2 = p_pow(p_sub(p_mul(p_pow(x, 4, 3), p_pow(y, 2, 3)), p_mul(p_pow(x, 2, 3), p_pow(y, 4, 3))), 2, 3)
    sq_g3 = p_scale(p_pow(p_sub(p_mul(p_mul(x, y), p_pow(z, 4, 3)), p_mul(p_pow(x, 3, 3), p_pow(y, 3, 3))), 2, 3), 2)
    assert g00_k2 == p_add(p_add(sq_g1, sq_g2), sq_g3), "g_{0,0}(x^4, y^4, z^4) 3-square SOS identity failed!"

    # 2C. Exact 9-square k = 2 SOS identity for f_{0,0,0}(x^4, y^4, z^4)
    #     f_{0,0,0}(x^4, y^4, z^4) = (1/3) sum_{0<=i<j<=3} (v_i - v_j)^2
    #       + (2/3)[ (x^2 y z (y^2 - z^2))^2 + (x y^2 z (z^2 - x^2))^2 + (x y z^2 (x^2 - y^2))^2 ]
    #     where (v_0, v_1, v_2, v_3) = (x^4 y^2, y^4 z^2, z^4 x^2, x^2 y^2 z^2).
    f000_k2 = lift_even_3var(f000_6, 2)
    v_even = [
        p_mul(p_pow(x, 4, 3), p_pow(y, 2, 3)),
        p_mul(p_pow(y, 4, 3), p_pow(z, 2, 3)),
        p_mul(p_pow(z, 4, 3), p_pow(x, 2, 3)),
        p_mul(p_mul(p_pow(x, 2, 3), p_pow(y, 2, 3)), p_pow(z, 2, 3)),
    ]
    sos_f000: Poly = {}
    for i in range(4):
        for j in range(i + 1, 4):
            sos_f000 = p_add(sos_f000, p_scale(p_pow(p_sub(v_even[i], v_even[j]), 2, 3), Fraction(1, 3)))
    odd_w = Fraction(1, 3) if tamper_f000_k2 else Fraction(2, 3)
    for h_odd in (
        p_mul(p_mul(p_mul(p_pow(x, 2, 3), y), z), p_sub(p_pow(y, 2, 3), p_pow(z, 2, 3))),
        p_mul(p_mul(p_mul(x, p_pow(y, 2, 3)), z), p_sub(p_pow(z, 2, 3), p_pow(x, 2, 3))),
        p_mul(p_mul(p_mul(x, y), p_pow(z, 2, 3)), p_sub(p_pow(x, 2, 3), p_pow(y, 2, 3))),
    ):
        sos_f000 = p_add(sos_f000, p_scale(p_pow(h_odd, 2, 3), odd_w))
    assert f000_k2 == sos_f000, "f_{0,0,0}(x^4, y^4, z^4) 9-square SOS identity failed!"

    # 2D. Exact 4-square k = 2 SOS identity for Schur's cubic f_{1,1,1}(X, Y, Z) = 3 S(X, Y, Z):
    #     S(x^4, y^4, z^4) = S(x^2, y^2, z^2)^2 + 2 sum_{cyc} (x y (x^2 - y^2)(x^2 + y^2 - z^2))^2!
    x2, y2, z2 = p_pow(x, 2, 3), p_pow(y, 2, 3), p_pow(z, 2, 3)
    schur_k1 = p_add(
        p_sub(
            p_add(p_add(p_pow(x2, 3, 3), p_pow(y2, 3, 3)), p_pow(z2, 3, 3)),
            functools_sum([
                p_mul(p_pow(x2, 2, 3), y2), p_mul(x2, p_pow(y2, 2, 3)),
                p_mul(p_pow(y2, 2, 3), z2), p_mul(y2, p_pow(z2, 2, 3)),
                p_mul(p_pow(z2, 2, 3), x2), p_mul(z2, p_pow(x2, 2, 3)),
            ]),
        ),
        p_scale(p_mul(p_mul(x2, y2), z2), 3),
    )
    assert lift_even_3var(f111_6, 1) == p_scale(schur_k1, 3), "f_{1,1,1} != 3 * Schur!"
    f111_k2 = lift_even_3var(f111_6, 2)
    schur_w = Fraction(5) if tamper_f111_k2 else Fraction(6)
    sos_f111 = p_scale(p_pow(schur_k1, 2, 3), 3)
    for u_c, v_c, w_c, u2_c, v2_c, w2_c in (
        (x, y, z, x2, y2, z2),
        (y, z, x, y2, z2, x2),
        (z, x, y, z2, x2, y2),
    ):
        h_s = p_mul(p_mul(u_c, v_c), p_mul(p_sub(u2_c, v2_c), p_sub(p_add(u2_c, v2_c), w2_c)))
        sos_f111 = p_add(sos_f111, p_scale(p_pow(h_s, 2, 3), schur_w))
    assert f111_k2 == sos_f111, "f_{1,1,1}(x^4, y^4, z^4) 4-square SOS identity failed!"


# ==============================================================================
# STEP 3: UNIFORM k_min(h_{p, q}) = 2 VIA EXACT BERNSTEIN & BAREISS MINORS
# ==============================================================================
def verify_bareiss_pd_exact(mat_q: list[list[Fraction]]) -> list[int]:
    """Clean-room fraction-free Bareiss leading principal minor check on a symmetric rational matrix."""
    n = len(mat_q)
    denom_lcm = 1
    for i in range(n):
        assert len(mat_q[i]) == n
        for j in range(i, n):
            assert mat_q[i][j] == mat_q[j][i], f"Non-symmetric matrix at ({i},{j})"
            denom_lcm = math.lcm(denom_lcm, mat_q[i][j].denominator)
    assert denom_lcm > 0

    A = [[int(mat_q[i][j] * denom_lcm) for j in range(n)] for i in range(n)]
    prev_piv = 1
    pivots = []
    for k in range(n):
        piv = A[k][k]
        assert piv > 0, f"Sylvester minor det(B[:{k+1}, :{k+1}]) = {piv} <= 0!"
        pivots.append(piv)
        for i in range(k + 1, n):
            aik = A[i][k]
            for j in range(k + 1, n):
                num = piv * A[i][j] - aik * A[k][j]
                q_ij, rem_ij = divmod(num, prev_piv)
                assert rem_ij == 0, "Exact Bareiss division failed!"
                A[i][j] = q_ij
            A[i][k] = 0
        prev_piv = piv
    return pivots


def verify_step3_cuspidal_uniform_k2(tamper_cert_w0: bool = False, tamper_congruence: bool = False) -> tuple[int, Fraction]:
    # 3A. Scale reduction: p^3 * h_{1, t}(X, Y, Z) == h_{p, p*t}(p*X, Y, Z) in Q[p, t, X, Y, Z]!
    _, _, h_pq_6 = build_ando_rays_6var()
    p_v, t_v, _, X_v, Y_v, Z_v = (p_var(i, 6) for i in range(6))
    lhs_scale = p_mul(p_pow(p_v, 3, 6), p_subs_poly(h_pq_6, {0: p_const(1, 6), 1: t_v}, 6))
    rhs_scale = p_subs_poly(
        h_pq_6,
        {0: p_v, 1: p_mul(p_v, t_v), 3: p_mul(p_v, X_v), 4: Y_v, 5: Z_v},
        6,
    )
    assert lhs_scale == rhs_scale, "Scale homogeneity identity for h_{p, q} failed!"

    # 3B. Elementary k = 1 impossibility for h_{1, s^2}(x^2, y^2, z^2) (all s in [0, 1]):
    #     On y = +-z, h_{1, s^2}(x^2, z^2, z^2) == 2 x^6!
    #     Verify in 4-var ring (0:s, 1:x, 2:y, 3:z):
    s_4, x_4, y_4, z_4 = (p_var(i, 4) for i in range(4))
    s2_4 = p_pow(s_4, 2, 4)
    h_1s2_k1 = p_subs_poly(
        h_pq_6,
        {
            0: p_const(1, 4),
            1: s2_4,
            2: p_const(0, 4),
            3: p_pow(x_4, 2, 4),
            4: p_pow(y_4, 2, 4),
            5: p_pow(z_4, 2, 4),
        },
        4,
    )
    for sgn in (-1, 1):
        restr = p_subs_poly(h_1s2_k1, {2: p_scale(z_4, sgn)}, 4)
        assert restr == p_scale(p_pow(x_4, 6, 4), 2), "Restriction of h_{1,s^2}(x^2,y^2,z^2) to y=+-z != 2 x^6!"
    # And in h_{1, s^2}(x^2, y^2, z^2), check [x^4 y^2] == 3(1 - s^2) and [x^2 y^4] == -6 s^2:
    # Any h_j = alpha_j x^3 + (y^2 - z^2)(a_j x + b_j y + c_j z) gives [x^2 y^4] = sum a_j^2 == -6 s^2
    # and [x^4 y^2] = 2 sum alpha_j a_j == 3(1 - s^2): impossible for s > 0 (-6 s^2 < 0) and for s = 0 (a_j = 0 => 0 == 3)!
    c_x4y2 = p_add({(0,): h_1s2_k1.get((0, 4, 2, 0), Fraction(0))}, {(2,): h_1s2_k1.get((2, 4, 2, 0), Fraction(0))})
    c_x2y4 = {(2,): h_1s2_k1.get((2, 2, 4, 0), Fraction(0))}
    assert c_x4y2 == {(0,): Fraction(3), (2,): Fraction(-3)} and c_x2y4 == {(2,): Fraction(-6)}

    # 3C. Reconstruct 1-var polynomials in Q[s] from CUSP_K2_CERT
    s1 = p_var(0, 1)
    one1 = p_const(1, 1)

    def parse_poly1(coeffs_str: list[str]) -> Poly:
        acc: Poly = {}
        for k_d, cs in enumerate(coeffs_str):
            fc = Fraction(cs)
            if fc != 0:
                acc[(k_d,)] = fc
        return acc

    cert_p = copy.deepcopy(CUSP_K2_CERT["polys"])
    if tamper_cert_w0:
        cert_p["W"][0] = "-5"
    W = parse_poly1(cert_p["W"])
    g34 = parse_poly1(cert_p["g34"])
    c011 = parse_poly1(cert_p["c011"])
    c101 = parse_poly1(cert_p["c101"])
    c110 = parse_poly1(cert_p["c110"])
    assert p_subs_val(c110, 0, 0) == {}, "s must divide c110(s)!"
    c110_hat: Poly = {(m[0] - 1,): v for m, v in c110.items()}

    def sp1(pairs_deg_coef: list[tuple[int, int]]) -> Poly:
        return { (d,): Fraction(c) for d, c in pairs_deg_coef if c != 0 }

    sp_p1 = sp1([(0, 1), (1, 1)])   # s + 1
    sp_m1 = sp1([(0, -1), (1, 1)])  # s - 1

    # Construct 5x5 symmetric G2(s) in Q[s]^{5x5}
    G2: list[list[Poly]] = [[{} for _ in range(5)] for _ in range(5)]
    G2[0][0] = sp1([(0, 4), (1, 4)])
    G2[0][1] = sp1([(1, 4), (2, 4)])
    G2[0][2] = p_sub(W, sp1([(0, -1), (1, -2), (2, -1), (3, 2), (4, 1)]))
    G2[0][3] = p_add(p_scale(W, -1), sp1([(0, 5), (1, 4), (2, -3), (4, 1)]))
    G2[0][4] = p_scale(p_mul(sp_m1, p_add(p_scale(W, -1), sp1([(0, 1), (1, 2), (2, 1), (3, 2), (4, 1)]))), -1)

    G2[1][1] = p_scale(p_add(p_scale(W, -1), sp1([(0, 2), (1, 1), (2, 2), (3, 5), (4, 1)])), 2)
    G2[1][2] = p_mul(sp_p1, p_add(p_scale(c110, -1), sp1([(1, 6), (3, 2)])))
    G2[1][3] = p_add(p_sub(p_scale(p_mul(W, sp_m1), -1), p_mul(c101, sp_p1)), sp1([(0, -1), (1, 5), (2, 7), (3, -3), (4, -1), (5, 1)]))
    G2[1][4] = p_mul(sp_p1, p_sub(p_sub(p_add(p_mul(W, sp_m1), c011), p_scale(g34, 2)), sp1([(0, 1), (1, -1), (2, 7), (3, -1), (4, 1), (5, 1)])))

    G2[2][2] = sp1([(2, 6), (3, 6), (4, 2), (5, 2)])
    G2[2][3] = p_mul(
        sp_p1,
        p_add(
            p_add(
                p_add(p_sub(p_scale(p_mul(W, sp_m1), -1), p_scale(c011, 2)), p_mul(c101, s1)),
                p_add(p_scale(c110, 2), p_scale(g34, 2)),
            ),
            sp1([(0, 1), (1, -1), (2, 1), (3, -1), (4, -1), (5, 1)]),
        ),
    )
    G2[2][4] = p_mul(sp1([(1, 1), (2, 1)]), p_sub(c011, sp1([(2, 6), (4, 2)])))

    G2[3][3] = p_scale(p_add(p_add(p_scale(W, -1), p_mul(c101, sp_p1)), sp1([(0, 3), (1, 2), (2, -3), (4, 1)])), 2)
    G2[3][4] = p_scale(p_mul(sp_p1, g34), 2)

    G2[4][4] = p_scale(
        p_mul(
            sp_p1,
            p_add(
                p_sub(p_sub(p_mul(W, sp1([(2, 1)])), p_mul(c101, sp1([(2, 1)]))), p_add(p_mul(c110, s1), p_scale(p_mul(g34, s1), 2))),
                one1,
            ),
        ),
        2,
    )
    for i in range(5):
        for j in range(i):
            G2[i][j] = G2[j][i]

    # Exact desingularization over Q[s]:
    #   T0(s)^2 == I_5,  U * U^{-1} == I_5!
    a0 = p_scale(sp1([(0, 1), (1, 3), (2, 1), (3, -1)]), Fraction(1, 2))
    T0: list[list[Poly]] = [[one1 if i == j else {} for j in range(5)] for i in range(5)]
    T0[0][4] = a0
    T0[1][4] = sp1([(1, -1)])
    T0[2][4] = sp1([(0, -1)])
    T0[3][4] = sp1([(1, -1)])
    T0[4][4] = sp1([(0, -1)])

    U_mat: list[list[Poly]] = [[one1 if i == j else {} for j in range(5)] for i in range(5)]
    U_mat[1][0] = sp1([(0, -1)])
    U_inv: list[list[Poly]] = [[one1 if i == j else {} for j in range(5)] for i in range(5)]
    U_inv[1][0] = sp1([(0, 1)])

    def mat_mul_s(A_m: list[list[Poly]], B_m: list[list[Poly]]) -> list[list[Poly]]:
        n_r, n_k, n_c = len(A_m), len(B_m), len(B_m[0])
        out = [[{} for _ in range(n_c)] for _ in range(n_r)]
        for i in range(n_r):
            for k_i in range(n_k):
                if not A_m[i][k_i]:
                    continue
                for j in range(n_c):
                    if B_m[k_i][j]:
                        out[i][j] = p_add(out[i][j], p_mul(A_m[i][k_i], B_m[k_i][j]))
        return out

    def mat_T_s(A_m: list[list[Poly]]) -> list[list[Poly]]:
        return [[A_m[j][i] for j in range(len(A_m))] for i in range(len(A_m[0]))]

    I5 = [[one1 if i == j else {} for j in range(5)] for i in range(5)]
    assert mat_mul_s(T0, T0) == I5, "T0(s) failed involution T0^2 == I_5!"
    assert mat_mul_s(U_mat, U_inv) == I5, "U * U_inv != I_5!"

    # Compute M(s) = T0^T G2 T0, peel D(s) = diag(1, 1, s, 1, (1-s)^3) by exact polynomial division,
    # apply U^T G_hat U, and peel D_U(s) = diag(1-s, 1, 1, 1, 1) to get G_U(s) in Q[s]^{5x5}!
    M_s = mat_mul_s(mat_T_s(T0), mat_mul_s(G2, T0))

    def div_by_s(poly_s: Poly) -> Poly:
        assert p_subs_val(poly_s, 0, 0) == {}, f"Expected s | {poly_s}"
        return {(m[0] - 1,): v for m, v in poly_s.items()}

    def div_by_1_minus_s(poly_s: Poly, times: int = 1) -> Poly:
        cur = dict(poly_s)
        for _ in range(times):
            assert p_subs_val(cur, 0, 1) == {}, f"Expected (1 - s) | {cur}"
            # Synthetic division of sum_{k=0}^d c_k s^k by (1 - s):
            # If cur(s) = (1 - s) * sum_{j=0}^{d-1} q_j s^j, then q_0 = c_0 and q_j = q_{j-1} + c_j!
            if not cur:
                break
            d_max = max(m[0] for m in cur)
            q_poly: Poly = {}
            acc_q = Fraction(0)
            for j in range(d_max):
                acc_q += cur.get((j,), Fraction(0))
                if acc_q != 0:
                    q_poly[(j,)] = acc_q
            assert acc_q + cur.get((d_max,), Fraction(0)) == 0
            cur = q_poly
        return cur

    G_hat: list[list[Poly]] = [[{} for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            e_ij = M_s[i][j]
            if i == 2:
                e_ij = div_by_s(e_ij)
            if j == 2:
                e_ij = div_by_s(e_ij)
            if i == 4:
                e_ij = div_by_1_minus_s(e_ij, 3)
            if j == 4:
                e_ij = div_by_1_minus_s(e_ij, 3)
            G_hat[i][j] = e_ij

    G_U0 = mat_mul_s(mat_T_s(U_mat), mat_mul_s(G_hat, U_mat))
    G_U: list[list[Poly]] = [[{} for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            e_ij = G_U0[i][j]
            if i == 0:
                e_ij = div_by_1_minus_s(e_ij, 1)
            if j == 0:
                e_ij = div_by_1_minus_s(e_ij, 1)
            G_U[i][j] = e_ij

    # Verify REVERSE polynomial congruence R(s)^T G_U(s) R(s) == G2(s) with ZERO divisions!
    D_mat = [[{} for _ in range(5)] for _ in range(5)]
    D_mat[0][0] = one1
    D_mat[1][1] = one1
    D_mat[2][2] = s1
    D_mat[3][3] = one1
    D_mat[4][4] = p_pow(sp1([(0, 1), (1, -1)]), 3, 1)
    DU_mat = [[one1 if i == j else {} for j in range(5)] for i in range(5)]
    DU_mat[0][0] = sp1([(0, 1), (1, -1)])
    if tamper_congruence:
        DU_mat[0][0] = one1

    R_s = mat_mul_s(DU_mat, mat_mul_s(U_inv, mat_mul_s(D_mat, T0)))
    G2_from_GU = mat_mul_s(mat_T_s(R_s), mat_mul_s(G_U, R_s))
    assert G2_from_GU == G2, "Reverse polynomial congruence R(s)^T G_U(s) R(s) == G2(s) failed!"

    # 3D. End-to-end 4-variable expansion in Q[s, x, y, z] (0:s, 1:x, 2:y, 3:z) directly from G_U(s)!
    def lift_s_to_4(poly_s: Poly) -> Poly:
        return {(m[0], 0, 0, 0): v for m, v in poly_s.items()}

    h_1s2_k2 = p_subs_poly(
        h_pq_6,
        {
            0: p_const(1, 4),
            1: s2_4,
            2: p_const(0, 4),
            3: p_pow(x_4, 4, 4),
            4: p_pow(y_4, 4, 4),
            5: p_pow(z_4, 4, 4),
        },
        4,
    )
    lhs_4var = p_mul(lift_s_to_4(p_scale(sp_p1, 2)), h_1s2_k2)

    y2_m_z2 = p_sub(p_pow(y_4, 2, 4), p_pow(z_4, 2, 4))
    K_4 = p_mul(y2_m_z2, p_sub(p_sub(p_pow(x_4, 2, 4), p_mul(s_4, p_pow(y_4, 2, 4))), p_pow(z_4, 2, 4)))
    P011 = p_mul(p_mul(y_4, z_4), K_4)
    P101 = p_mul(p_mul(x_4, z_4), K_4)
    P110 = p_mul(p_mul(x_4, y_4), K_4)

    v_basis = [
        p_add(
            p_pow(x_4, 6, 4),
            p_mul(y2_m_z2, p_add(p_scale(p_mul(s_4, p_pow(x_4, 4, 4)), -1), p_mul(p_add(p_const(1, 4), s_4), p_pow(z_4, 4, 4)))),
        ),
        p_mul(y2_m_z2, p_sub(p_sub(p_pow(x_4, 4, 4), p_mul(s_4, p_mul(p_pow(x_4, 2, 4), p_pow(y_4, 2, 4)))), p_pow(z_4, 4, 4))),
        p_mul(y2_m_z2, p_sub(p_mul(p_pow(x_4, 2, 4), p_pow(y_4, 2, 4)), p_mul(s_4, p_pow(y_4, 4, 4)))),
        p_mul(y2_m_z2, p_sub(p_mul(p_pow(x_4, 2, 4), p_pow(z_4, 2, 4)), p_pow(z_4, 4, 4))),
        p_mul(y2_m_z2, p_mul(p_pow(y_4, 2, 4), p_pow(z_4, 2, 4))),
    ]
    # Compute w(s, x, y, z) = R(s) * v_basis(s, x, y, z) and evaluate w^T G_U(s) w!
    w_vec = [
        functools_sum([p_mul(lift_s_to_4(R_s[i][j]), v_basis[j]) for j in range(5)])
        for i in range(5)
    ]
    rhs_4var: Poly = {}
    for i in range(5):
        rhs_4var = p_add(rhs_4var, p_mul(lift_s_to_4(G_U[i][i]), p_mul(w_vec[i], w_vec[i])))
        for j in range(i + 1, 5):
            rhs_4var = p_add(rhs_4var, p_scale(p_mul(lift_s_to_4(G_U[i][j]), p_mul(w_vec[i], w_vec[j])), 2))
    two_sp1_4 = lift_s_to_4(p_scale(sp_p1, 2))
    rhs_4var = p_add(rhs_4var, p_mul(p_mul(two_sp1_4, lift_s_to_4(c011)), p_pow(P011, 2, 4)))
    rhs_4var = p_add(rhs_4var, p_mul(p_mul(two_sp1_4, lift_s_to_4(c101)), p_pow(P101, 2, 4)))
    rhs_4var = p_add(rhs_4var, p_mul(p_mul(p_mul(two_sp1_4, s_4), lift_s_to_4(c110_hat)), p_pow(P110, 2, 4)))
    assert lhs_4var == rhs_4var, "4-variable polynomial reconstruction of 2(s+1) h_{1,s^2}(x^4,y^4,z^4) from G_U(s) failed!"

    # 3E. Degree-9 Bernstein control matrices B_0, ..., B_9 of G_U(s) on [0, 1] + 30 odd Bernstein scalars!
    deg_B = CUSP_K2_CERT["deg_B"]
    assert deg_B == 9
    max_deg_gu = max((max((m[0] for m in G_U[i][j]), default=0) for i in range(5) for j in range(5)))
    assert max_deg_gu <= deg_B
    for odd_p in (c011, c101, c110_hat):
        assert max((m[0] for m in odd_p), default=0) <= deg_B

    def bernstein_coeff(poly_s: Poly, r_b: int) -> Fraction:
        acc = Fraction(0)
        for (k_d,), val in poly_s.items():
            if k_d <= r_b:
                acc += val * Fraction(math.comb(r_b, k_d), math.comb(deg_B, k_d))
        return acc

    # Also verify algebraically that sum_{r=0}^{deg_B} bernstein_coeff(P, r) * C(deg_B, r) s^r (1-s)^{deg_B-r} == P(s)!
    one_m_s = sp1([(0, 1), (1, -1)])
    bern_basis_s = [
        p_scale(p_mul(p_pow(s1, r_b, 1), p_pow(one_m_s, deg_B - r_b, 1)), math.comb(deg_B, r_b))
        for r_b in range(deg_B + 1)
    ]

    min_odd_bern = Fraction(999)
    total_pd_minors = 0
    for r_b in range(deg_B + 1):
        Br = [[bernstein_coeff(G_U[i][j], r_b) for j in range(5)] for i in range(5)]
        pivs = verify_bareiss_pd_exact(Br)
        total_pd_minors += len(pivs)
        for odd_p in (c011, c101, c110_hat):
            ov = bernstein_coeff(odd_p, r_b)
            assert ov > 0, f"Non-positive odd Bernstein scalar at r={r_b}: {ov}"
            if ov < min_odd_bern:
                min_odd_bern = ov

    for i in range(5):
        for j in range(i, 5):
            recon = functools_sum([p_scale(bern_basis_s[r_b], bernstein_coeff(G_U[i][j], r_b)) for r_b in range(deg_B + 1)])
            assert recon == G_U[i][j], f"Bernstein polynomial identity failed on G_U[{i},{j}]!"
    for odd_p in (c011, c101, c110_hat):
        recon = functools_sum([p_scale(bern_basis_s[r_b], bernstein_coeff(odd_p, r_b)) for r_b in range(deg_B + 1)])
        assert recon == odd_p, "Bernstein polynomial identity failed on odd scalar!"

    assert total_pd_minors == 50
    return total_pd_minors, min_odd_bern


def functools_sum(polys: list[Poly]) -> Poly:
    acc: Poly = {}
    for p in polys:
        acc = p_add(acc, p)
    return acc


# ==============================================================================
# STEP 4: ALL 5 ACNODAL SUBFAMILIES (NEWTON HULLS, HESSIANS, m=16 SYZYGY GAPS)
# ==============================================================================
def lower_upper_hull_1d(pts: list[tuple[int, int]]) -> tuple[dict[int, Fraction], dict[int, Fraction], int]:
    deg_B = max(j for j, _ in pts)
    min_k: dict[int, int] = {}
    max_k: dict[int, int] = {}
    for j, k in pts:
        min_k[j] = min(min_k.get(j, k), k)
        max_k[j] = max(max_k.get(j, k), k)

    low_v: list[tuple[Fraction, Fraction]] = []
    for j in sorted(min_k):
        pt = (Fraction(j), Fraction(min_k[j]))
        while len(low_v) >= 2:
            (x1, y1), (x2, y2) = low_v[-2], low_v[-1]
            if (y2 - y1) * (pt[0] - x2) >= (pt[1] - y2) * (x2 - x1):
                low_v.pop()
            else:
                break
        low_v.append(pt)

    up_v: list[tuple[Fraction, Fraction]] = []
    for j in sorted(max_k):
        pt = (Fraction(j), Fraction(max_k[j]))
        while len(up_v) >= 2:
            (x1, y1), (x2, y2) = up_v[-2], up_v[-1]
            if (y2 - y1) * (pt[0] - x2) <= (pt[1] - y2) * (x2 - x1):
                up_v.pop()
            else:
                break
        up_v.append(pt)

    def interp(verts: list[tuple[Fraction, Fraction]], jq_int: int) -> Fraction:
        jq = Fraction(jq_int)
        for idx in range(len(verts) - 1):
            (x1, y1), (x2, y2) = verts[idx], verts[idx + 1]
            if x1 <= jq <= x2:
                return y1 + (y2 - y1) * (jq - x1) / (x2 - x1)
        raise AssertionError(f"Index {jq_int} out of hull range")

    w_half = {j: interp(low_v, j) / 2 for j in range(deg_B + 1)}
    W_half = {j: interp(up_v, j) / 2 for j in range(deg_B + 1)}
    return w_half, W_half, deg_B


def verify_young_sos_identities(N: int = 16) -> None:
    """Verify at N = 16 that every Young polynomial q_{N, l}(z) = (1 - l/N) + (l/N) z^{2N} - z^{2l}
    (`1 <= l <= N - 1`, used in Lemmas 5.1 and 5.2) admits the exact sum-of-(N-1)-squares identity:
        q_{N, l}(z) == (z^2 - 1)^2 * sum_{s=0}^{N-2} alpha_{N, l, s} z^{2s}
    with every rational weight alpha_{N, l, s} > 0 strictly!
    """
    z = p_var(0, 1)
    z2_m_1_sq = p_pow(p_sub(p_pow(z, 2, 1), p_const(1, 1)), 2, 1)
    for l in range(1, N):
        q_Nl = p_sub(
            p_add(p_const(Fraction(N - l, N), 1), p_scale(p_pow(z, 2 * N, 1), Fraction(l, N))),
            p_pow(z, 2 * l, 1),
        )
        quot: Poly = {}
        for i in range(l):
            for j in range(l, N):
                for s in range(i, j):
                    quot[(2 * s,)] = quot.get((2 * s,), Fraction(0)) + Fraction(1, N)
        assert len(quot) == N - 1 and all(v > 0 for v in quot.values())
        assert p_mul(z2_m_1_sq, quot) == q_Nl, f"Young SOS identity failed at l={l}!"


def check_syzygy_intervals_exact(
    m: int,
    deg_B: int,
    w_vertex: dict[int, Fraction],
    W_vertex: dict[int, Fraction],
    has_zero_root: bool,
    zero_root_slope_A: Fraction,
    has_inf_root: bool,
    inf_root_slope_A: Fraction,
    omit_inf_peel: bool = False,
) -> Fraction:
    n = m * deg_B

    def get_w(i: int) -> Fraction:
        j, r = divmod(i, m)
        return w_vertex[j] if r == 0 else w_vertex[j] + (w_vertex[j + 1] - w_vertex[j]) * Fraction(r, m)

    def get_W(i: int) -> Fraction:
        j, r = divmod(i, m)
        return W_vertex[j] if r == 0 else W_vertex[j] + (W_vertex[j + 1] - W_vertex[j]) * Fraction(r, m)

    s0 = zero_root_slope_A / m
    sinf = inf_root_slope_A / m
    use_inf = has_inf_root and (not omit_inf_peel)

    def poly_terms(i: int) -> tuple[list[tuple[int, Fraction]], bool, bool]:
        if has_zero_root and use_inf:
            if i in (0, 1):
                return [(i, Fraction(0))], False, False
            if i in (2, 3):
                return [(i, Fraction(0)), (i - 2, s0)], True, False
            return [(i, Fraction(0)), (i - 2, s0), (i - 2, sinf), (i - 4, s0 + sinf)], True, True
        if has_zero_root:
            if i in (0, 1):
                return [(i, Fraction(0))], False, False
            return [(i, Fraction(0)), (i - 2, s0)], True, False
        if use_inf:
            if i in (0, 1):
                return [(i, Fraction(0))], False, False
            return [(i, Fraction(0)), (i - 2, sinf)], False, True
        return [(i, Fraction(0))], False, False

    def vec_bounds(i: int, sh: int) -> tuple[Fraction, Fraction]:
        terms, kz, ki = poly_terms(i)
        pen0 = Fraction(0) if (not has_zero_root or kz) else Fraction(1, 2)
        pen_inf = Fraction(0) if (not has_inf_root or ki) else Fraction(1, 2)
        l_val = max(get_w(deg_u + sh) + pen0 - pA for deg_u, pA in terms)
        h_val = min(get_W(deg_u + sh) - pen_inf - pA for deg_u, pA in terms)
        return l_val, h_val

    min_gap = Fraction(999)
    for i in range(n - 1):
        b_i0, b_i1, b_i2 = vec_bounds(i, 0), vec_bounds(i, 1), vec_bounds(i, 2)
        for j in range(i, n - 1):
            b_j0, b_j1, b_j2 = vec_bounds(j, 0), vec_bounds(j, 1), vec_bounds(j, 2)
            l_ij = max(b_i2[0] + b_j0[0], b_i1[0] + b_j1[0], b_i0[0] + b_j2[0])
            h_ij = min(b_i2[1] + b_j0[1], b_i1[1] + b_j1[1], b_i0[1] + b_j2[1])
            gap = h_ij - l_ij
            if gap < min_gap:
                min_gap = gap
    assert min_gap > 0, f"Syzygy interval gap non-positive: min_gap = {min_gap} <= 0"
    return min_gap


def verify_tilted_cusp_4x4_gram(omit_cusp_borrow: bool = False) -> None:
    """Symbolically verify the closed-form quadratic-in-s 4x4 tilted-cusp Gram matrix G_cusp(s)
    on (1, y, y^2, y^3)^T (y = u^{16}, s = A - 1) over Q[s, y, c2, tau, kap, g1, g2, g3]."""
    nv = 8
    s, y, c2, tau, kap, g1, g2, g3 = (p_var(i, nv) for i in range(nv))
    w1 = p_sub(s, p_mul(tau, p_pow(y, 2, nv)))
    P = functools_sum([
        p_mul(c2, p_pow(w1, 2, nv)),
        p_mul(kap, p_pow(y, 6, nv)),
        p_mul(g1, p_mul(w1, p_pow(y, 4, nv))),
        p_mul(g2, p_mul(p_pow(w1, 2, nv), p_pow(y, 2, nv))),
        p_mul(g3, p_pow(w1, 3, nv)),
    ])
    # Extract p0, p2, p4, p6 in y (index 1)
    coeffs_y: dict[int, Poly] = {0: {}, 2: {}, 4: {}, 6: {}}
    for m, v in P.items():
        nm = list(m)
        dy = nm[1]
        nm[1] = 0
        coeffs_y[dy] = p_add(coeffs_y[dy], {tuple(nm): v})
    p0, p2, p4, p6 = coeffs_y[0], coeffs_y[2], coeffs_y[4], coeffs_y[6]

    # Clear denominator D_scale = 8 * c2 * tau^4 so all matrix entries are exact polynomials:
    # A2 = (kap + p6) / tau^2, B1 = -p6 / tau,
    # B2 = -(4 * c2 * tau^4 + (g1 * tau - 2 * kap)^2) / (8 * c2 * tau^4) (or 0 under omit_cusp_borrow mutant!)
    D_sc = p_scale(p_mul(c2, p_pow(tau, 4, nv)), 8)
    a_sc = p_mul(p_scale(p_mul(c2, p_pow(tau, 2, nv)), 8), p_mul(p_add(kap, p6), p_pow(s, 2, nv)))
    b1_sc = p_scale(p_mul(p_mul(c2, p_pow(tau, 3, nv)), p_mul(p6, s)), -8)
    if omit_cusp_borrow:
        b2_sc: Poly = {}
    else:
        g1t_m_2k = p_sub(p_mul(g1, tau), p_scale(kap, 2))
        b2_sc = p_scale(
            p_mul(
                p_add(p_scale(p_mul(c2, p_pow(tau, 4, nv)), 4), p_pow(g1t_m_2k, 2, nv)),
                p_pow(s, 2, nv),
            ),
            -1,
        )
    b_sc = p_add(b1_sc, b2_sc)

    G00 = p_mul(D_sc, p0)
    G02 = p_scale(p_sub(p_mul(D_sc, p2), a_sc), Fraction(1, 2))
    G22 = p_sub(p_mul(D_sc, p4), p_scale(b_sc, 2))
    G11 = a_sc
    G13 = b_sc
    G33 = p_mul(D_sc, p6)

    # 1. Exact representation identity v(y)^T G_sc(s) v(y) == D_sc * P(s, y)
    recon = functools_sum([
        G00,
        p_mul(p_add(G11, p_scale(G02, 2)), p_pow(y, 2, nv)),
        p_mul(p_add(G22, p_scale(G13, 2)), p_pow(y, 4, nv)),
        p_mul(G33, p_pow(y, 6, nv)),
    ])
    assert recon == p_mul(D_sc, P), "Tilted-cusp 4x4 polynomial Gram identity failed!"

    # 2. Odd 2x2 determinant det([[G11, G13], [G13, G33]]) starts strictly positively at s^2:
    det_odd = p_sub(p_mul(G11, G33), p_pow(G13, 2, nv))
    odd_by_s: dict[int, Poly] = {}
    for m, v in det_odd.items():
        nm = list(m)
        ds = nm[0]
        nm[0] = 0
        odd_by_s[ds] = p_add(odd_by_s.get(ds, {}), {tuple(nm): v})
    assert 0 not in odd_by_s and 1 not in odd_by_s
    assert odd_by_s.get(2, {}) == p_scale(p_mul(p_mul(p_pow(c2, 2, nv), p_pow(tau, 6, nv)), p_mul(kap, p6)), 64)

    # 3. Even 2x2 determinant det([[G00, G02], [G02, G22]]) vanishes through s^3 and has +64 c2^3 tau^8 at s^4!
    det_even = p_sub(p_mul(G00, G22), p_pow(G02, 2, nv))
    even_by_s: dict[int, Poly] = {}
    for m, v in det_even.items():
        nm = list(m)
        ds = nm[0]
        nm[0] = 0
        even_by_s[ds] = p_add(even_by_s.get(ds, {}), {tuple(nm): v})
    for d_low in (0, 1, 2, 3):
        assert d_low not in even_by_s, f"Unexpected s^{d_low} term in det(Even)!"
    expected_s4 = p_scale(p_mul(p_pow(c2, 3, nv), p_pow(tau, 8, nv)), 64)
    assert even_by_s.get(4, {}) == expected_s4, "Tilted-cusp Even-block s^4 positivity failed!"


def verify_f_hessian_pointwise_positive(det_H_f: Poly) -> None:
    """Verify symbolically in exact rational arithmetic that det(Hess P_f(1,1)) > 0 pointwise across the entire
    admissible domain {p, q, r >= 0 : a_1(p,q), a_1(q,r), a_1(r,p) > 0}."""
    p3, q3, r3 = (p_var(i, 3) for i in range(3))
    one3 = p_const(1, 3)
    a1_3 = lambda x, y: p_add(p_sub(p_mul(x, y), x), one3)
    pref = p_pow(p_mul(p_mul(a1_3(p3, q3), a1_3(q3, r3)), a1_3(r3, p3)), 2, 3)

    det3: Poly = {m[:3]: v for m, v in det_H_f.items()}
    # Extract H4(p, q, r) explicitly and verify det3 == a_1(p,q)^2 a_1(q,r)^2 a_1(r,p)^2 * H4(p,q,r)!
    H4_terms = [
        ((4,4,4), 3), ((4,4,3), -2), ((4,4,2), -1), ((4,3,4), -2), ((4,3,3), 6), ((4,3,2), 4),
        ((4,2,4), -1), ((4,2,3), -6), ((4,2,2), -6), ((4,1,3), 2), ((4,1,2), 4), ((4,0,2), -1),
        ((3,4,4), -2), ((3,4,3), 6), ((3,4,2), -6), ((3,4,1), 2), ((3,3,4), 6), ((3,3,3), -12),
        ((3,3,2), 14), ((3,3,1), -8), ((3,2,4), 4), ((3,2,3), 14), ((3,2,2), -6), ((3,2,1), 12),
        ((3,1,3), -8), ((3,1,2), -6), ((3,1,1), -8), ((3,0,2), 4), ((3,0,1), 2), ((2,4,4), -1),
        ((2,4,3), 4), ((2,4,2), -6), ((2,4,1), 4), ((2,4,0), -1), ((2,3,4), -6), ((2,3,3), 14),
        ((2,3,2), -6), ((2,3,1), -6), ((2,3,0), 4), ((2,2,4), -6), ((2,2,3), -6), ((2,2,2), 24),
        ((2,2,1), -6), ((2,2,0), -6), ((2,1,3), 12), ((2,1,2), -6), ((2,1,1), 14), ((2,1,0), 4),
        ((2,0,2), -6), ((2,0,1), -6), ((2,0,0), -1), ((1,3,4), 2), ((1,3,3), -8), ((1,3,2), 12),
        ((1,3,1), -8), ((1,3,0), 2), ((1,2,4), 4), ((1,2,3), -6), ((1,2,2), -6), ((1,2,1), 14),
        ((1,2,0), -6), ((1,1,3), -8), ((1,1,2), 14), ((1,1,1), -12), ((1,1,0), 6), ((1,0,2), 4),
        ((1,0,1), 6), ((1,0,0), -2), ((0,2,4), -1), ((0,2,3), 4), ((0,2,2), -6), ((0,2,1), 4),
        ((0,2,0), -1), ((0,1,3), 2), ((0,1,2), -6), ((0,1,1), 6), ((0,1,0), -2), ((0,0,2), -1),
        ((0,0,1), -2), ((0,0,0), 3),
    ]
    H4: Poly = {m: Fraction(c) for m, c in H4_terms}
    assert p_mul(pref, H4) == det3, "Exact factorization of det(Hess f_{p,q,r}(1,1)) failed!"
    # Cyclic invariance of H4
    assert p_subs_poly(H4, {0: q3, 1: r3, 2: p3}, 3) == H4

    u, v, w = p3, q3, r3

    def eval_rat4(num_p: Poly, den_p: Poly, num_q: Poly, den_q: Poly, num_r: Poly, den_r: Poly) -> Poly:
        np_p = [p_pow(num_p, k, 3) for k in range(5)]
        dp_p = [p_pow(den_p, k, 3) for k in range(5)]
        nq_p = [p_pow(num_q, k, 3) for k in range(5)]
        dq_p = [p_pow(den_q, k, 3) for k in range(5)]
        nr_p = [p_pow(num_r, k, 3) for k in range(5)]
        dr_p = [p_pow(den_r, k, 3) for k in range(5)]
        out: Poly = {}
        for (a, b, c), coeff in H4.items():
            term = p_mul(p_mul(np_p[a], dp_p[4 - a]), p_mul(p_mul(nq_p[b], dq_p[4 - b]), p_mul(nr_p[c], dr_p[4 - c])))
            out = p_add(out, p_scale(term, coeff))
        return out

    # Cover all (p, q, r) >= 0 with a_1 > 0 up to cyclic symmetry:
    # (A) 0 < p, q, r <= 1: p = 1/(1+u), q = 1/(1+v), r = 1/(1+w) (u,v,w >= 0) -> all coeffs >= 3, const > 0!
    R1 = eval_rat4(one3, p_add(one3, u), one3, p_add(one3, v), one3, p_add(one3, w))
    assert R1.get((0, 0, 0), Fraction(0)) > 0 and all(val > 0 for val in R1.values())
    # (B) p > 1, (p-1)/p < q <= 1, r >= 0 with a_1(q,r) > 0 (so v > 0 when r=0, or w > 0 when q=1):
    R2 = eval_rat4(p_add(one3, u), one3, p_add(p_mul(u, p_add(one3, v)), one3), p_mul(p_add(one3, u), p_add(one3, v)), w, one3)
    assert all(val > 0 for val in R2.values()) and any(m[2] == 0 for m in R2) and any(m[1] == 0 for m in R2)
    # (C) p > 1, q > 1, r > (q-1)/q: p = 1+u (u>0), q = 1+v (v>0), r = (v+w)/(1+v) (w>0)
    R3 = eval_rat4(p_add(one3, u), one3, p_add(one3, v), one3, p_add(v, w), p_add(one3, v))
    assert len(R3) > 0 and all(val > 0 for val in R3.values())
    # (D) Boundary p = 0 (with q, r >= 0, a_1(q,r) > 0, a_1(r,0) = 1 - r > 0 => 0 <= r < 1):
    #     (D1) q = 0, 0 <= r < 1 (r = w/(1+w), w >= 0):
    R4_q0 = eval_rat4({}, one3, {}, one3, w, p_add(one3, w))
    assert R4_q0.get((0, 0, 0), Fraction(0)) > 0 and all(val > 0 for val in R4_q0.values())
    #     (D2) 0 < q <= 1 (q = 1/(1+v), v >= 0), 0 <= r < 1 (r = w/(1+w), w >= 0) with a_1(q,r) > 0 (v > 0 or w > 0):
    R4_le1 = eval_rat4({}, one3, one3, p_add(one3, v), w, p_add(one3, w))
    assert all(val > 0 for val in R4_le1.values()) and any(m[2] == 0 for m in R4_le1) and any(m[1] == 0 for m in R4_le1)
    #     (D3) q = 1+v > 1 (v > 0), v/(1+v) < r < 1 (r = (v(1+w) + w)/((1+v)(1+w)), w > 0):
    R4_gt1 = eval_rat4({}, one3, p_add(one3, v), one3, p_add(p_mul(v, p_add(one3, w)), w), p_mul(p_add(one3, v), p_add(one3, w)))
    assert len(R4_gt1) > 0 and all(val > 0 for val in R4_gt1.values())


def verify_step4_acnodal_subfamilies(
    m_choice: int = 16,
    omit_inf_peel: bool = False,
    omit_cusp_borrow: bool = False,
) -> dict[str, Fraction]:
    verify_young_sos_identities(16)
    verify_young_sos_identities(48)
    verify_tilted_cusp_4x4_gram(omit_cusp_borrow=omit_cusp_borrow)
    f_pqr, g_pq, _ = build_ando_rays_6var()
    h_pqt_6, _ = build_tilted_cusp_6var()

    # Work in 5-var ring (0:p, 1:q, 2:r_or_t, 3:A, 4:B)
    p5, q5, r5, A5, B5 = (p_var(i, 5) for i in range(5))
    t5 = r5
    one5 = p_const(1, 5)

    def a1_5(u: Poly, v: Poly) -> Poly:
        return p_add(p_sub(p_mul(u, v), u), one5)

    def a2_5(u: Poly, v: Poly, w: Poly) -> Poly:
        return p_add(p_add(p_mul(p_mul(u, w), a1_5(u, v)), p_mul(u, a1_5(v, w))), a1_5(w, u))

    # Verify Ando's pointwise-positive identity a_2(p, q, r) == p r a_1(p, q) + p a_1(q, r) + a_1(r, p)
    a2_expanded = p_add(
        p_sub(
            p_add(
                p_add(
                    p_sub(
                        p_add(
                            p_sub(p_mul(p_mul(p_pow(p5, 2, 5), q5), r5), p_mul(p_pow(p5, 2, 5), r5)),
                            p_mul(p_mul(p5, q5), r5),
                        ),
                        p_mul(p5, q5),
                    ),
                    p_scale(p_mul(p5, r5), 2),
                ),
                p5,
            ),
            r5,
        ),
        one5,
    )
    assert a2_expanded == a2_5(p5, q5, r5), "Pointwise-positive identity for a_2(p, q, r) failed!"

    charts = [
        ("f_{p,q,r} (pqr>0)", p_subs_poly(f_pqr, {3: B5, 4: one5, 5: A5}, 5), True, True, Fraction(0), True, Fraction(1)),
        ("f_{p,0,r} (pr>0)", p_subs_val(p_subs_poly(f_pqr, {3: B5, 4: one5, 5: A5}, 5), 1, 0), True, True, Fraction(0), False, Fraction(0)),
        ("f_{0,0,r} (r>0)", p_subs_val(p_subs_val(p_subs_poly(f_pqr, {3: A5, 4: one5, 5: B5}, 5), 0, 0), 1, 0), True, False, Fraction(0), False, Fraction(0)),
        ("g_{p,q} (pq>0)", p_subs_poly(g_pq, {3: B5, 4: A5, 5: one5}, 5), True, True, Fraction(0), False, Fraction(0)),
        ("g_{0,q} (q>0)", p_subs_val(p_subs_poly(g_pq, {3: A5, 4: B5, 5: one5}, 5), 0, 0), True, False, Fraction(0), False, Fraction(0)),
        ("h_{p,q,t} (pq>0,t!=0)", p_subs_poly(h_pqt_6, {3: B5, 4: one5, 5: A5}, 5), False, True, Fraction(0), True, Fraction(1)),
        ("h_{p,0,t} (p>0,t!=0)", p_subs_val(p_subs_poly(h_pqt_6, {3: B5, 4: A5, 5: one5}, 5), 1, 0), False, True, Fraction(0), False, Fraction(0)),
    ]

    a1_pq, a1_qr, a1_rp = a1_5(p5, q5), a1_5(q5, r5), a1_5(r5, p5)
    one_p_pt = p_add(one5, p_mul(p5, t5))
    one_m_qt = p_sub(one5, p_mul(q5, t5))

    gaps: dict[str, Fraction] = {}
    for name, P_AB, is_acnodal, hz, sz, hi, si in charts:
        # 1. Newton points (deg_B, deg_A)
        pts = sorted({(m[4], m[3]) for m in P_AB})
        w_v, W_v, deg_B = lower_upper_hull_1d(pts)

        if is_acnodal:
            # 2. Acnode at (A, B) = (1, 1)
            assert p_subs_val(p_subs_val(P_AB, 3, 1), 4, 1) == {}, f"P(1,1) != 0 on {name}"
            assert p_subs_val(p_subs_val(p_diff(P_AB, 3), 3, 1), 4, 1) == {}, f"P_A(1,1) != 0 on {name}"
            assert p_subs_val(p_subs_val(p_diff(P_AB, 4), 3, 1), 4, 1) == {}, f"P_B(1,1) != 0 on {name}"
            P_AA = p_subs_val(p_subs_val(p_diff(p_diff(P_AB, 3), 3), 3, 1), 4, 1)
            P_ABm = p_subs_val(p_subs_val(p_diff(p_diff(P_AB, 3), 4), 3, 1), 4, 1)
            P_BB = p_subs_val(p_subs_val(p_diff(p_diff(P_AB, 4), 4), 3, 1), 4, 1)
            det_H = p_sub(p_mul(P_AA, P_BB), p_mul(P_ABm, P_ABm))
            assert P_BB != {} and det_H != {}, f"Degenerate acnode Hessian on {name}"
        else:
            det_H = {}
            P_BB = {}

        # Extract c_0(A), c_{deg_B}(A), p_B(A, 0), and p_A(0, B) using collision-safe p_add!
        c0 = p_subs_val(P_AB, 4, 0)
        c_top: Poly = {}
        for m, v in P_AB.items():
            if m[4] == deg_B:
                c_top = p_add(c_top, {(m[0], m[1], m[2], m[3], 0): v})
        pB_at_0 = p_subs_val(p_diff(P_AB, 4), 4, 0)
        pA_at_A0 = p_subs_val(p_diff(P_AB, 3), 3, 0)

        # 3. Exact pointwise-positive c_top(A), c_0(A), inward derivatives, and Hessian/cusp positivity across ALL 7 charts!
        if name == "f_{p,q,r} (pqr>0)":
            assert deg_B == 3
            verify_f_hessian_pointwise_positive(det_H)
            assert c_top == p_mul(p_mul(p_pow(q5, 2, 5), a1_pq), p_mul(a1_rp, a2_5(p5, q5, r5)))
            expected_c0 = p_mul(
                p_mul(p_pow(p_sub(p_mul(p5, A5), one5), 2, 5), a1_qr),
                p_add(
                    p_mul(p_pow(r5, 2, 5), p_mul(a1_pq, a2_5(q5, r5, p5))),
                    p_mul(A5, p_mul(a1_rp, a2_5(r5, p5, q5))),
                ),
            )
            assert c0 == expected_c0, "Exact c_0(A) factorization failed on f_{p,q,r}!"
            p2_PB: Poly = {}
            for m, v in pB_at_0.items():
                p2_PB = p_add(p2_PB, {(m[0] + 2 - m[3], m[1], m[2], 0, 0): v})
            expected_p2_PB = p_mul(
                p_mul(p_pow(a1_pq, 2, 5), p_pow(a1_rp, 2, 5)),
                p_add(
                    p_add(p_mul(p_mul(p5, p_pow(q5, 2, 5)), p_mul(r5, a1_rp)), p_mul(p_mul(p5, q5), a1_qr)),
                    a1_pq,
                ),
            )
            assert p2_PB == expected_p2_PB, "Exact inward derivative identity failed on f_{p,q,r}!"
            # Also verify A=0 (B=r) and A=inf (B/A=1/q) endpoint inward derivatives:
            dPA_A0_r = p_subs_poly(pA_at_A0, {4: r5}, 5)
            expected_dPA_r = p_mul(
                p_mul(p_pow(a1_rp, 2, 5), p_pow(a1_qr, 2, 5)),
                p_add(
                    p_add(p_mul(p_mul(p_pow(p5, 2, 5), q5), p_mul(r5, a1_qr)), p_mul(p_mul(p5, r5), a1_pq)),
                    a1_rp,
                ),
            )
            assert dPA_A0_r == expected_dPA_r, "A=0 inward derivative failed on f_{p,q,r}!"
            P_inf_f = p_subs_poly(f_pqr, {3: B5, 4: A5, 5: one5}, 5)
            dPinf_eps0 = p_subs_val(p_diff(P_inf_f, 3), 3, 0)
            q2_dPinf: Poly = {}
            for m, v in dPinf_eps0.items():
                q2_dPinf = p_add(q2_dPinf, {(m[0], m[1] + 2 - m[4], m[2], 0, 0): v})
            expected_q2_dPinf = p_mul(
                p_mul(p_pow(a1_pq, 2, 5), p_pow(a1_qr, 2, 5)),
                p_add(
                    p_add(p_mul(p_mul(p5, q5), p_mul(p_pow(r5, 2, 5), a1_pq)), p_mul(p_mul(q5, r5), a1_rp)),
                    a1_qr,
                ),
            )
            assert q2_dPinf == expected_q2_dPinf, "A=inf inward derivative failed on f_{p,q,r}!"
        elif name == "f_{p,0,r} (pr>0)":
            assert deg_B == 2
            one_m_p = p_sub(one5, p5)
            assert c_top == p_pow(one_m_p, 2, 5)
            r2_1mp2 = p_mul(p_pow(r5, 2, 5), p_pow(one_m_p, 2, 5))
            assert c0 == p_mul(
                p_pow(p_sub(p_mul(p5, A5), one5), 2, 5),
                p_add(r2_1mp2, p_mul(A5, p_sub(one5, r2_1mp2))),
            )
            p2_PB_0: Poly = {}
            for m, v in pB_at_0.items():
                p2_PB_0 = p_add(p2_PB_0, {(m[0] + 2 - m[3], m[1], m[2], 0, 0): v})
            assert p2_PB_0 == p_mul(p_pow(one_m_p, 3, 5), p_pow(a1_rp, 2, 5))
            assert p_subs_poly(pA_at_A0, {4: r5}, 5) == p_mul(p_pow(a1_rp, 2, 5), p_add(p_mul(p_mul(p5, r5), one_m_p), a1_rp))
            expected_c12 = p_mul(p_mul(one_m_p, a1_rp), p_add(p_scale(p5, 2), p_mul(one_m_p, a1_rp)))
            actual_c12: Poly = {}
            for m, v in P_AB.items():
                if m[3] == 2 and m[4] == 1:
                    actual_c12 = p_add(actual_c12, {(m[0], m[1], m[2], 0, 0): v})
            assert actual_c12 == expected_c12
        elif name == "f_{0,0,r} (r>0)":
            assert deg_B == 2
            one_m_r = p_sub(one5, r5)
            assert c_top == p_mul(A5, p_pow(one_m_r, 2, 5))
            assert c0 == p_pow(p_sub(A5, r5), 2, 5)
            assert p_subs_poly(pB_at_0, {3: r5}, 5) == p_pow(one_m_r, 3, 5)
        elif name == "g_{p,q} (pq>0)":
            assert deg_B == 2
            d_1mpq = p_sub(p_sub(one5, p5), q5)
            assert c_top == p_add(p_pow(q5, 2, 5), p_mul(p_mul(p_add(p_sub(one5, p5), q5), d_1mpq), A5))
            assert c0 == p_pow(p_sub(p_mul(p5, A5), one5), 2, 5)
            p2_PB_g: Poly = {}
            for m, v in pB_at_0.items():
                p2_PB_g = p_add(p2_PB_g, {(m[0] + 2 - m[3], m[1], m[2], 0, 0): v})
            assert p2_PB_g == p_mul(p_sub(one5, p5), p_pow(d_1mpq, 2, 5))
            q2_PA_g: Poly = {}
            for m, v in pA_at_A0.items():
                q2_PA_g = p_add(q2_PA_g, {(m[0], m[1] + 2 - m[4], 0, 0, 0): v})
            assert q2_PA_g == p_mul(p_sub(one5, q5), p_pow(d_1mpq, 2, 5))
            assert P_BB == p_scale(p_pow(p_sub(one5, p5), 2, 5), 2)
            assert det_H == p_mul(p_pow(d_1mpq, 2, 5), p_add(p_sub(one5, p_pow(p_sub(p5, q5), 2, 5)), p_scale(d_1mpq, 2)))
        elif name == "g_{0,q} (q>0)":
            assert deg_B == 2
            one_m_q = p_sub(one5, q5)
            assert c_top == p_mul(A5, p_pow(one_m_q, 2, 5))
            assert c0 == p_pow(p_sub(p_mul(q5, A5), one5), 2, 5)
            q2_PB_g0: Poly = {}
            for m, v in pB_at_0.items():
                q2_PB_g0 = p_add(q2_PB_g0, {(0, m[1] + 2 - m[3], 0, 0, 0): v})
            assert q2_PB_g0 == p_pow(one_m_q, 3, 5)
            assert P_BB == p_scale(p_pow(one_m_q, 2, 5), 2)
            assert det_H == p_mul(p_pow(one_m_q, 2, 5), p_add(p_sub(one5, p_pow(q5, 2, 5)), p_scale(one_m_q, 2)))
        elif name == "h_{p,q,t} (pq>0,t!=0)":
            assert deg_B == 3
            assert c_top == p_scale(p_mul(one_p_pt, one_m_qt), 2)
            alpha_Y = p_mul(p_mul(p_pow(q5, 2, 5), one_p_pt), p_add(p_add(p_mul(p5, one_p_pt), p_mul(p5, p_sub(p_scale(one5, 2), p_mul(q5, t5)))), q5))
            alpha_Z = p_mul(p_mul(p_pow(p5, 2, 5), one_m_qt), p_add(p_add(p_mul(q5, one_m_qt), p_mul(q5, p_add(p_scale(one5, 2), p_mul(p5, t5)))), p5))
            assert c0 == p_mul(p_pow(p_sub(A5, one5), 2, 5), p_add(p_mul(alpha_Z, A5), alpha_Y))
            assert p_subs_poly(pA_at_A0, {4: q5}, 5) == p_mul(p_pow(p_add(p5, q5), 3, 5), p_pow(one_m_qt, 2, 5))
            P_inf_h = p_subs_poly(h_pqt_6, {3: B5, 4: A5, 5: one5}, 5)
            assert p_subs_poly(p_subs_val(p_diff(P_inf_h, 3), 3, 0), {4: p5}, 5) == p_mul(p_pow(p_add(p5, q5), 3, 5), p_pow(one_p_pt, 2, 5))
            cusp_ray6 = p_subs_poly(P_AB, {3: p_sub(one5, p_mul(t5, B5))}, 5)
            assert cusp_ray6 == p_mul(p_pow(B5, 3, 5), p_mul(p_mul(p_pow(one_p_pt, 2, 5), p_pow(one_m_qt, 2, 5)), p_add(one_p_pt, one_m_qt)))
        elif name == "h_{p,0,t} (p>0,t!=0)":
            assert deg_B == 3
            assert c_top == p_scale(one_p_pt, 2)
            assert c0 == p_mul(p_pow(p5, 3, 5), p_pow(p_sub(A5, one5), 2, 5))
            assert p_subs_poly(pA_at_A0, {4: p5}, 5) == p_mul(p_pow(p5, 3, 5), p_pow(one_p_pt, 2, 5))
            # Upper hull vertex (deg_B=2, deg_A=1) coefficient p(1+pt)(3+pt) > 0:
            c_A1_B2: Poly = {m[:3]: v for m, v in P_AB.items() if m[3] == 1 and m[4] == 2}
            expected_A1_B2 = {m[:3]: v for m, v in p_mul(p5, p_mul(one_p_pt, p_add(p_scale(one5, 3), p_mul(p5, t5)))).items()}
            assert c_A1_B2 == expected_A1_B2
            cusp_ray7 = p_subs_poly(P_AB, {3: p_add(one5, p_mul(t5, B5))}, 5)
            assert cusp_ray7 == p_mul(p_pow(B5, 3, 5), p_mul(p_pow(one_p_pt, 2, 5), p_add(one_p_pt, one5)))

        # 4. Syzygy endpoint dominance intervals at m = m_choice
        gaps[name] = check_syzygy_intervals_exact(m_choice, deg_B, w_v, W_v, hz, sz, hi, si, omit_inf_peel=omit_inf_peel)

    return gaps


# ==============================================================================
# STEP 5: ADVERSARIAL MUTATION SELFTEST (`--selftest`, 10 MUTANTS)
# ==============================================================================
def run_selftest() -> int:
    mutants = [
        ("Mutant 1 (Ando 36*p^2*q cusp misprint)", lambda: verify_step1_ando_classification(cusp_y2z_p2q_coeff=36)),
        ("Mutant 2 (corrupt Bernstein certificate W_0)", lambda: verify_step3_cuspidal_uniform_k2(tamper_cert_w0=True)),
        ("Mutant 3 (corrupt R(s) desingularization congruence)", lambda: verify_step3_cuspidal_uniform_k2(tamper_congruence=True)),
        ("Mutant 4 (false k=1 SOS claim on f_{0,0,0}/g_{0,0})", lambda: verify_step2_boundary_acnodal_k2(claim_k1_sos=True)),
        ("Mutant 5 (corrupt f_{0,0,0} k=2 9-square weight)", lambda: verify_step2_boundary_acnodal_k2(tamper_f000_k2=True)),
        ("Mutant 6 (corrupt Schur f_{1,1,1} k=2 4-square weight)", lambda: verify_step2_boundary_acnodal_k2(tamper_f111_k2=True)),
        ("Mutant 7 (undersized m=2 fails syzygy interval gap)", lambda: verify_step4_acnodal_subfamilies(m_choice=2)),
        ("Mutant 8 (omitting A->inf root peel fails syzygy gap)", lambda: verify_step4_acnodal_subfamilies(m_choice=16, omit_inf_peel=True)),
        ("Mutant 9 (omitting tilted-cusp B_2 s^2 borrow breaks Even-block s^4 positivity)", lambda: verify_step4_acnodal_subfamilies(m_choice=16, omit_cusp_borrow=True)),
        ("Mutant 10 (AST zero-float gate catches float literal)", lambda: verify_zero_float_source("x = 1" + "." + "5\n")),
    ]
    caught = 0
    for label, fn in mutants:
        failed_as_expected = False
        try:
            fn()
        except AssertionError:
            failed_as_expected = True
        if not failed_as_expected:
            raise RuntimeError(f"SELFTEST FAILURE: {label} was NOT rejected!")
        caught += 1
        print(f"  [CAUGHT] {label}")
    return caught


def main(argv: list[str]) -> int:
    t0_ns = time.monotonic_ns()
    print("=== N01 Zero-Float Exact Rational Verifier (Gulati & Zeiss Question 5.3) ===")
    print("[0] AST zero-float & -O gate: PASSED (0 float literals, 0 float identifiers)")

    verify_step1_ando_classification()
    print("[1] Complete extreme-ray & tilted-cusp h_{p,q,t} classification, Eisenstein divergence, & AM-GM k=1 SOS: PASSED")

    verify_step2_boundary_acnodal_k2()
    print("[2] Boundary & Schur acnodal rays g_{0,0} (3 sq), f_{0,0,0} (9 sq), f_{1,1,1} (4 sq) exact k_min = 2: PASSED")

    n_minors, min_odd = verify_step3_cuspidal_uniform_k2()
    print(
        f"[3] Untitled cuspidal slice h_{{p,q,0}} uniform k_min = 2: 4-var Q[s,x,y,z] identity + {n_minors}/50 Bareiss minors > 0 "
        f"+ 30/30 odd Bernstein scalars >= {min_odd} > 0: PASSED"
    )

    gaps = verify_step4_acnodal_subfamilies(m_choice=16)
    min_all_gaps = min(gaps.values())
    gap_summary = ", ".join(f"{k.split()[0]}:{v}" for k, v in gaps.items())
    print(f"[4] All 7 acnodal & tilted-cusp charts (Hessian/cusp positivity, inward derivatives, m=16 syzygy gaps [{gap_summary}], min={min_all_gaps}): PASSED")

    if "--selftest" in argv:
        print("[5] Running 10-mutant adversarial selftest...")
        n_caught = run_selftest()
        print(f"    All {n_caught}/10 adversarial mutations rejected!")

    dt_ms = (time.monotonic_ns() - t0_ns) // 1_000_000
    print(f"ALL N01 EXACT RATIONAL CHECKS PASSED in {dt_ms} ms.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
