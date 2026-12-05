#!/usr/bin/env python3
"""Deterministic w=7 (|S_A|=4, |S_B|=3, D=8) F8-Ideal BB Finder (0 randomness, 0 asserts)."""
from c34_deterministic_f4_bb_finder import build_bb, pivots_gf2, is_connected_and_girth6, det_isd_ub

QPU = False
CLAY_PROOF = 0

if __name__ == "__main__":
    # Exact Algebraic Identity: 1 + y^2 + y^3 + y^4 = (1 + y)(1 + y + y^3) | (y^7 - 1),
    # paired with weight-3 B(1, y) = 1 + y + y^3 (NO Frobenius squaring!).
    hits = []
    # Family 1: (14, 7), n = 196, w = 7 (|S_A|=4, |S_B|=3)
    ell, m = 14, 7
    for x1 in (0, 2, 4, 6, 7):
        for x2 in (1, 3, 5):
            for x3 in (0, 2, 6, 8):
                sa = [(0, 0), (x1, 2), (x2, 3), (x3, 4)]
                for b1 in (0, 1, 2, 3, 7):
                    for b2 in (0, 2, 4, 6, 7):
                        sb = [(0, 0), (b1, 1), (b2, 3)]
                        n, hx, hz = build_bb(ell, m, sa, sb)
                        px, pz = pivots_gf2(hx), pivots_gf2(hz)
                        k = n - len(px) - len(pz)
                        if k < 12 or not is_connected_and_girth6(n, hx, hz):
                            continue
                        d_ub = min(det_isd_ub(n, hx, pz), det_isd_ub(n, hz, px))
                        if d_ub >= 12:
                            hits.append((k * d_ub * d_ub / n, n, k, d_ub, sa, sb))

    # Family 2: (15, 6), n = 180, w = 7 using (1+x)(1+x+x^4) = 1 + x^2 + x^4 + x^5 (weight 4, deg 5 | x^15-1!)
    ell, m = 15, 6
    for y1 in range(6):
        for y2 in range(6):
            for y3 in range(6):
                sa = [(0, 0), (2, y1), (4, y2), (5, y3)]
                for by1 in (1, 2, 3):
                    for by2 in (0, 2, 4):
                        sb = [(0, 0), (1, by1), (4, by2)]
                        n, hx, hz = build_bb(ell, m, sa, sb)
                        px, pz = pivots_gf2(hx), pivots_gf2(hz)
                        k = n - len(px) - len(pz)
                        if k < 14 or not is_connected_and_girth6(n, hx, hz):
                            continue
                        d_ub = min(det_isd_ub(n, hx, pz), det_isd_ub(n, hz, px))
                        if d_ub >= 12:
                            hits.append((k * d_ub * d_ub / n, n, k, d_ub, sa, sb))

    hits.sort(reverse=True)
    for sc, n, k, dub, sa, sb in hits[:6]:
        print(f"W=7 HIT [[{n}, {k}, <={dub}]] comp=1 4C=False | kd^2/n<={sc:.2f} | SA={sa} SB={sb}")
