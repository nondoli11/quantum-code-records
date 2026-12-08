#!/usr/bin/env python3
"""
Standalone zero-dependency verifier for binary qubit stabilizer code certificates.

Uses Python standard library only. For every JSON certificate, checks:
  1. Matrix dimensions len(H_X_hex) == len(H_Z_hex) == n - k and bit bounds < 2^n.
  2. Exact symplectic commutativity: H_X H_Z^T + H_Z H_X^T == 0 (mod 2).
  3. Exact GF(2) rank([H_X | H_Z]) == n - k.
  4. Explicit GF(4)-linearity: for every row (x, z), its omega-scaled row (z, x ^ z)
     lies in rowspace_{GF(2)}(H).
  5. Exact shift automorphism T(S) == S on the m blocks of length L (cyclic if
     consta == 0, omega-constacyclic if consta == 1; fixing the border qubit for
     e == 1 and swapping the two border qubits for e == 2 with even L).
  6. Generator consistency: rebuilding the stabilizer span from generators_gf4
     yields the exact same GF(2) rowspace as [H_X | H_Z].
  7. Explicit weight-d logical Pauli witness (w_x, w_z): commutes with every
     stabilizer row, does not lie in rowspace_{GF(2)}(H), and has weight d.

Usage:
  python3 verify.py codes/
  python3 verify.py codes/qecc_44_4_11.json
"""
import glob
import json
import os
import re
import sys


def popcount(x):
    if hasattr(x, "bit_count"):
        return x.bit_count()
    return bin(x).count("1")


class GF2Basis:
    """Incremental GF(2) row-echelon basis over arbitrary-width integers."""

    def __init__(self):
        self.pivots = {}

    def reduce(self, vec):
        pivots = self.pivots
        while vec:
            bit = vec.bit_length() - 1
            piv = pivots.get(bit)
            if piv is None:
                return vec
            vec ^= piv
        return 0

    def add(self, vec):
        rem = self.reduce(vec)
        if rem:
            self.pivots[rem.bit_length() - 1] = rem
            return True
        return False

    def contains(self, vec):
        return self.reduce(vec) == 0

    def rank(self):
        return len(self.pivots)


def symp_inner(ax, az, bx, bz):
    return (popcount(ax & bz) + popcount(az & bx)) & 1


def omega_mul(x, z):
    """Multiply (x + z*w) by w in GF(4) = GF(2)[w]/(w^2 + w + 1)."""
    return z, x ^ z


def shift_block(px, pz, L, steps, consta):
    mask = (1 << L) - 1
    steps %= L
    if steps == 0:
        return px & mask, pz & mask
    lx = (px << steps) & mask
    lz = (pz << steps) & mask
    hx = px >> (L - steps)
    hz = pz >> (L - steps)
    if consta == 0:
        return lx | hx, lz | hz
    return lx | hz, lz | (hx ^ hz)


def apply_shift_T(rx, rz, L, m, e, consta):
    """Apply one step of the block shift automorphism T."""
    mask_L = (1 << L) - 1
    tx = 0
    tz = 0
    for b in range(m):
        bx = (rx >> (b * L)) & mask_L
        bz = (rz >> (b * L)) & mask_L
        sx, sz = shift_block(bx, bz, L, 1, consta)
        tx |= sx << (b * L)
        tz |= sz << (b * L)
    if e == 1:
        b0 = m * L
        tx |= rx & (1 << b0)
        tz |= rz & (1 << b0)
    elif e == 2:
        b0 = m * L
        b1 = m * L + 1
        if (rx >> b0) & 1:
            tx |= 1 << b1
        if (rz >> b0) & 1:
            tz |= 1 << b1
        if (rx >> b1) & 1:
            tx |= 1 << b0
        if (rz >> b1) & 1:
            tz |= 1 << b0
    return tx, tz


def rebuild_from_generators(n, L, m, e, consta, generators_gf4):
    """Rebuild all GF(2) stabilizer rows from the GF(4) generator polynomials."""
    basis = GF2Basis()
    for gi, gen in enumerate(generators_gf4):
        if len(gen) != m:
            raise ValueError(f"generator {gi} has {len(gen)} blocks, expected {m}")
        polys = []
        for entry in gen:
            xh, zh = entry.split(":")
            px, pz = int(xh, 16), int(zh, 16)
            if px < 0 or pz < 0 or px >= (1 << L) or pz >= (1 << L):
                raise ValueError(f"generator polynomial {entry} exceeds L={L} bits")
            polys.append((px, pz))
        with_border = (gi == 0)
        for sh in range(L):
            rx = 0
            rz = 0
            for b in range(m):
                sx, sz = shift_block(polys[b][0], polys[b][1], L, sh, consta)
                rx |= sx << (b * L)
                rz |= sz << (b * L)
            if with_border:
                if e == 1:
                    rx |= 1 << (m * L)
                elif e == 2:
                    rx |= 1 << (m * L + (sh & 1))
            basis.add(rx | (rz << n))
            wx, wz = omega_mul(rx, rz)
            basis.add(wx | (wz << n))
    return basis


def verify_code(path):
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)

    n = int(obj["n"])
    k = int(obj["k"])
    d = int(obj["d"])
    r = n - k

    if r <= 0 or k < 0 or d < 1:
        raise ValueError(f"invalid parameters [[{n},{k},{d}]]")

    hx_list = obj["H_X_hex"]
    hz_list = obj["H_Z_hex"]
    if len(hx_list) != r or len(hz_list) != r:
        raise ValueError(f"expected {r} stabilizer rows, got ({len(hx_list)}, {len(hz_list)})")

    limit = 1 << n
    rows = []
    for i in range(r):
        xi = int(hx_list[i], 16)
        zi = int(hz_list[i], 16)
        if xi < 0 or xi >= limit or zi < 0 or zi >= limit:
            raise ValueError(f"row {i} out of {n}-bit range")
        rows.append((xi, zi))

    # 1. Exact symplectic commutativity: H_X H_Z^T + H_Z H_X^T == 0 (mod 2)
    for i in range(r):
        ax, az = rows[i]
        for j in range(i, r):
            bx, bz = rows[j]
            if symp_inner(ax, az, bx, bz) != 0:
                raise ValueError(f"stabilizer rows {i} and {j} do not commute")

    # 2. Exact GF(2) rank == n - k
    basis = GF2Basis()
    for xi, zi in rows:
        basis.add(xi | (zi << n))
    if basis.rank() != r:
        raise ValueError(f"GF(2) rank is {basis.rank()}, expected {r}")

    # 3. Explicit GF(4)-linearity: omega * (x, z) = (z, x ^ z) in rowspace_{GF(2)}(H)
    for i, (xi, zi) in enumerate(rows):
        wx, wz = omega_mul(xi, zi)
        if not basis.contains(wx | (wz << n)):
            raise ValueError(f"row {i} fails GF(4)-linearity (omega-closure)")

    # 4. Exact shift automorphism T(S) == S
    L = int(obj["L"])
    m = int(obj["m"])
    e = int(obj["e"])
    consta = int(obj["consta"])
    ngen = int(obj["ngen"])
    gens = obj["generators_gf4"]

    if m * L + e != n:
        raise ValueError(f"m*L + e = {m}*{L} + {e} != {n}")
    if e not in (0, 1, 2) or consta not in (0, 1):
        raise ValueError(f"unsupported (e={e}, consta={consta})")
    if e >= 1 and consta != 0:
        raise ValueError("bordered codes require cyclic shift (consta == 0)")
    if e == 2 and (L % 2 != 0):
        raise ValueError("2-bordered codes require even block length L")
    if len(gens) != ngen:
        raise ValueError(f"len(generators_gf4)={len(gens)} != ngen={ngen}")

    for i, (xi, zi) in enumerate(rows):
        tx, tz = apply_shift_T(xi, zi, L, m, e, consta)
        if not basis.contains(tx | (tz << n)):
            raise ValueError(f"row {i} fails shift invariance T(S) == S")

    # 5. Algebraic generator rebuild matches exact rowspace of H
    rebuilt = rebuild_from_generators(n, L, m, e, consta, gens)
    if rebuilt.rank() != r:
        raise ValueError(f"rebuilt generator rank {rebuilt.rank()} != {r}")
    for i, (xi, zi) in enumerate(rows):
        if not rebuilt.contains(xi | (zi << n)):
            raise ValueError(f"row {i} not in rebuilt generator span")

    # 6. Explicit weight-d logical Pauli witness
    wx = int(obj["witness_x_hex"], 16)
    wz = int(obj["witness_z_hex"], 16)
    wwt = int(obj["witness_weight"])
    if wx < 0 or wx >= limit or wz < 0 or wz >= limit:
        raise ValueError("witness mask out of n-bit range")
    actual_wt = popcount(wx | wz)
    if actual_wt != d or wwt != d:
        raise ValueError(f"witness weight {actual_wt} (field {wwt}) != d={d}")
    for i, (xi, zi) in enumerate(rows):
        if symp_inner(wx, wz, xi, zi) != 0:
            raise ValueError(f"witness fails to commute with stabilizer row {i}")
    if basis.contains(wx | (wz << n)):
        raise ValueError("witness lies inside stabilizer group S (not a logical operator)")

    return n, k, d, r


def _sort_key(path):
    m = re.search(r"qecc_(\d+)_(\d+)_(\d+)\.json$", os.path.basename(path))
    if m:
        return (0, int(m.group(1)), int(m.group(2)), int(m.group(3)), path)
    return (1, 0, 0, 0, path)


def collect_paths(args):
    if not args:
        args = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "codes")]
    paths = []
    for arg in args:
        if os.path.isdir(arg):
            paths.extend(sorted(glob.glob(os.path.join(arg, "*.json")), key=_sort_key))
        else:
            paths.append(arg)
    return paths


def main(argv):
    paths = collect_paths(argv[1:])
    if not paths:
        print("ERROR: no code JSON files found.", file=sys.stderr)
        return 1

    passed = 0
    failed = 0
    for path in paths:
        name = os.path.basename(path)
        try:
            n, k, d, r = verify_code(path)
            passed += 1
            print(f"[PASS {passed:2d}/{len(paths)}] {name:22s} [[{n:3d}, {k:2d}, {d:2d}]]_2  rank={r:2d}  comm=0  GF4=OK  T(S)=S  gen=OK  wit=wt-{d}")
        except Exception as exc:
            failed += 1
            print(f"[FAIL] {name}: {exc}", file=sys.stderr)

    print(f"\nSUMMARY: {passed}/{len(paths)} PASS, {failed} FAIL")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
