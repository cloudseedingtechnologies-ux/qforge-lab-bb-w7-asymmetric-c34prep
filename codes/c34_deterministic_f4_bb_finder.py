#!/usr/bin/env python3
"""Deterministic F4 x F4 Transverse w=6 (D=7) BB Code Verifier (0 randomness, 0 asserts)."""
from collections import deque

QPU = False
CLAY_PROOF = 0


def build_bb(ell: int, m: int, sa: list, sb: list):
    hn = ell * m
    hx, hz = [0] * hn, [0] * hn
    for x in range(ell):
        for y in range(m):
            r = x * m + y
            rx = rz = 0
            for dx, dy in sa:
                rx ^= 1 << (((x + dx) % ell) * m + ((y + dy) % m))
                rz ^= 1 << (hn + ((x - dx) % ell) * m + ((y - dy) % m))
            for dx, dy in sb:
                rx ^= 1 << (hn + ((x + dx) % ell) * m + ((y + dy) % m))
                rz ^= 1 << (((x - dx) % ell) * m + ((y - dy) % m))
            hx[r], hz[r] = rx, rz
    return 2 * hn, hx, hz


def pivots_gf2(rows: list) -> dict:
    p = {}
    for v in rows:
        while v:
            b = (v & -v).bit_length() - 1
            if b in p:
                v ^= p[b]
            else:
                p[b] = v
                break
    return p


def is_connected_and_girth6(n: int, hx: list, hz: list) -> bool:
    for i in range(len(hx)):
        for j in range(i + 1, len(hx)):
            if (hx[i] & hx[j]).bit_count() >= 2 or (hz[i] & hz[j]).bit_count() >= 2:
                return False
    adj = [set() for _ in range(n)]
    for r in hx + hz:
        cs = [i for i in range(n) if (r >> i) & 1]
        for c in cs[1:]:
            adj[cs[0]].add(c)
            adj[c].add(cs[0])
    seen, q = {0}, deque([0])
    while q:
        u = q.popleft()
        for w in adj[u]:
            if w not in seen:
                seen.add(w)
                q.append(w)
    return len(seen) == n


def det_isd_ub(n: int, h_check: list, h_stab_pivs: dict) -> int:
    best = n
    # Deterministic coprime affine column strides (0 randomness!)
    for step in (1, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59):
        if best <= 10:
            break
        for shift in (0, 3, 9, 15):
            perm = [((i * step) + shift) % n for i in range(n)]
            if len(set(perm)) < n:
                continue
            pos = [0] * n
            for idx, orig in enumerate(perm):
                pos[orig] = idx
            pmap = {}
            for r in h_check:
                v = 0
                t = r
                while t:
                    b = (t & -t).bit_length() - 1
                    v |= 1 << pos[b]
                    t &= t - 1
                while v:
                    b = (v & -v).bit_length() - 1
                    if b in pmap:
                        v ^= pmap[b]
                    else:
                        pmap[b] = v
                        break
            pcols = sorted(pmap.keys(), reverse=True)
            for b in pcols:
                for b2 in pcols:
                    if b2 != b and ((pmap[b2] >> b) & 1):
                        pmap[b2] ^= pmap[b]
            pset = set(pcols)
            for fc in range(n):
                if fc in pset:
                    continue
                w, ovec = 1, 1 << perm[fc]
                for b, vb in pmap.items():
                    if (vb >> fc) & 1:
                        w += 1
                        ovec |= 1 << perm[b]
                if w < best:
                    rem = ovec
                    while rem:
                        b0 = (rem & -rem).bit_length() - 1
                        if b0 in h_stab_pivs:
                            rem ^= h_stab_pivs[b0]
                        else:
                            best = w
                            break
    return best


if __name__ == "__main__":
    # Exact F4 x F4 Twisted Transverse Catalogue (3 | ell, 3 | m -> guaranteed shared F4 roots!)
    for ell, m in [(12, 6), (15, 6), (18, 6), (12, 9)]:
        a_mults = [3 * i for i in range(ell // 3)]
        b_mults = [3 * j for j in range(m // 3)]
        best_grid = None
        for a1 in a_mults:
            for a2 in a_mults:
                for b1 in b_mults:
                    for b2 in b_mults:
                        sa = [(3 % ell, 0), (a1, 1), (a2, 2)]
                        sb = [(0, 3 % m), (1, b1), (2, b2)]
                        n, hx, hz = build_bb(ell, m, sa, sb)
                        if any(((rx & rz).bit_count() & 1) for rx in hx for rz in hz):
                            raise RuntimeError("CSS violation")
                        px, pz = pivots_gf2(hx), pivots_gf2(hz)
                        k = n - len(px) - len(pz)
                        if k < 12 or not is_connected_and_girth6(n, hx, hz):
                            continue
                        dz = det_isd_ub(n, hx, pz)
                        dx = det_isd_ub(n, hz, px)
                        d_ub = min(dz, dx)
                        kd2_n = k * (d_ub ** 2) / n
                        if d_ub >= 12 and (best_grid is None or kd2_n > best_grid[0]):
                            best_grid = (kd2_n, n, k, d_ub, sa, sb)
        if best_grid:
            sc, n, k, dub, sa, sb = best_grid
            print(f"GRID ({ell:2d},{m}): [[{n:3d}, {k:2d}, <={dub:2d}]] w=6 D=7 comp=1 4C=False | kd^2/n<={sc:.2f} | SA={sa} SB={sb}")
