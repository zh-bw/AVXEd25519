#!/usr/bin/env python3
"""Check all four lanes of each AVX2 DSM against public Edwards points.

Adapted from SAC2025_DSM_check.py. Run with Python 3.9+ and Clang on AVX2.
The only signature inputs are RFC 8032 section 7.1 tests 1–3.
"""
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

CASES = [
    (1, "d75a980182b10ab7d54bfed3c964073a0ee172f3daa62325af021a68f707511a",
     "e5564300c360ac729086e2cc806e828a84877f1eb8e5d974d873e06522490155"
     "5fb8821590a33bacc61e39701cf9b46bd25bf5f0595bbe24655141438e7a100b", ""),
    (2, "3d4017c3e843895a92b70aa74d1b7ebc9c982ccf2ec4968cc0cd55f12af4660c",
     "92a009a9f0d4cab8720e820b5f642540a2b27b5416503f8fb3762223ebdb69da"
     "085ac1e43e15996e458f3613d0f11d8c387b2eaeb4302aeeb00d291612bb0c00", "72"),
    (3, "fc51cd8e6218a1a38da47ed00230f0580816ed13ba3303ac5deb911548908025",
     "6291d657deec24024827e69c3abe01a30ce548a284743a445e3680d7db5ac3ac"
     "18ff9b538d16f290ae67f760984dc6594a7c15e9716ed28dc027beceea1ec40a", "af82"),
]

p = 2**255 - 19
L = 2**252 + 27742317777372353535851937790883648493
d = -121665 * pow(121666, -1, p) % p


def decode(s):
    y = int.from_bytes(s, "little") % (1 << 255)
    x2 = (y*y - 1) * pow(d*y*y + 1, -1, p) % p
    x = pow(x2, (p + 3) // 8, p)
    if x*x % p != x2:
        x = x * pow(2, (p - 1) // 4, p) % p
    if x*x % p != x2:
        raise ValueError("Invalid test point")
    if x % 2 != s[31] >> 7:
        x = p - x
    return x, y


def add(P, Q):
    x, y = P
    u, v = Q
    t = d*x*u*y*v % p
    return ((x*v + y*u) * pow(1 + t, -1, p) % p,
            (y*v + x*u) * pow(1 - t, -1, p) % p)


def mul(n, P):
    R = (0, 1)
    for bit in bin(n)[2:]:
        R = add(R, R)
        if bit == "1":
            R = add(R, P)
    return R


B = decode(bytes.fromhex("58" + "66" * 31))


def vectors():
    rows = []
    for number, key, signature, message in CASES:
        pk, sig, msg = map(bytes.fromhex, (key, signature, message))
        s = int.from_bytes(sig[32:], "little")
        h = int.from_bytes(hashlib.sha512(sig[:32] + pk + msg).digest(), "little") % L
        rows.append((f"RFC {number}", decode(pk), s, h, 1, decode(sig[:32])))
    rows.append(rows[0])  # Same lane layout as the original checker.

    def arithmetic_case(name, A, s, h, z=1):
        expected = add(mul(s, B), mul(h, (-A[0] % p, A[1])))
        rows.append((name, A, s, h, z, expected))

    # Exercise both ladder exceptions together with ordinary lanes. Also vary
    # projective scale and the lengths of the JSF representations.
    A = rows[0][1]
    for i, (s, h) in enumerate([(0, 0), (1, 1), (2, L-1), (L-1, 3),
                                (0, 1), (9, 2), (2**252, 7), (L-1, 2**252)]):
        arithmetic_case(f"boundary {i}", A, s, h, i+1)
    for h in (0, 1, 7, L-1):
        arithmetic_case(f"identity h={h}", (0, 1), 7, h)

    # The leading 256 makes the accumulator nonidentity when adding j*B,
    # so this checks all three coordinates of every odd wNAF table entry.
    for j in range(1, 64, 2):
        arithmetic_case(f"wNAF {j}B", A, 256+j, 1)
    return rows


def pack(row):
    _, (x, y), s, h, z, _ = row
    coords = [(x*z % p, 29, 9), (y*z % p, 29, 9), (z, 29, 9)]
    scalars = [(s, 32, 8), (h, 32, 8)]
    return " ".join(str((a >> (i*bits)) % (1 << bits))
                    for a, bits, size in coords + scalars for i in range(size))


def check(binary, rows):
    data = "\n".join(map(pack, rows)) + "\n"
    output = subprocess.check_output([binary], input=data, text=True, timeout=30)
    lines = output.splitlines()
    methods = ("separate", "JSF", "wNAF")
    if len(lines) != len(rows) * len(methods):
        raise ValueError("Unexpected number of DSM results")
    results = iter(lines)
    for start in range(0, len(rows), 4):
        for method in methods:
            for lane, row in enumerate(rows[start:start+4]):
                limbs = list(map(int, next(results).split()))
                if len(limbs) != 27:
                    raise ValueError("Expected three 9-limb coordinates")
                x, y, z = [sum(t << (29*i) for i, t in enumerate(limbs[j:j+9])) % p
                           for j in (0, 9, 18)]
                u, v = row[-1]
                if not z or x != u*z % p or y != v*z % p:
                    raise AssertionError(f"{method} lane {lane} failed {row[0]}")


def main():
    tests = Path(__file__).resolve().parent
    src = tests.parent / "src"
    files = [src / (name + ".c") for name in
             ("gfparith", "jsf", "montcurve", "tedarith", "utils", "wnaf")]
    arch = ["-arch", "x86_64"] if sys.platform == "darwin" else []
    rows = vectors()
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "test_dsm"
        for opt in ("-O0", "-O2"):
            subprocess.run(["clang", *arch, "-mavx2", opt, "-fwrapv", "-funroll-loops",
                            "-I", src, tests / "dsm.c", *files, "-o", binary], check=True)
            check(binary, rows)
            print(f"{opt} passed {len(rows)} cases each for separate, JSF and wNAF")


if __name__ == "__main__":
    main()
