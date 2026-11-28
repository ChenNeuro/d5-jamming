"""Exact integer cross-checks for finite motif and modular-line certificates.
This script checks only finite assertions; it is not a substitute for Lean or
the infinite geometric, rigidity, and probabilistic arguments.

The paper allows any even cavity period L >= 4; the modular certificates are
checked for several such L (L = 8 is the instance mirrored in D5Jamming.lean).
"""
from itertools import product

bits = list(product(range(2), repeat=4))
even = [b for b in bits if sum(b) % 2 == 0]
odd = [b for b in bits if sum(b) % 2 == 1]
assert len(even) == len(odd) == 8
assert len([(b, t) for b in odd for t in (-1, 1)]) == 16
for b in bits:
    for t, expected in [(0, 4), (1, 8), (-1, 8)]:
        assert sum((2*x-1)**2 for x in b)+(2*t)**2 == expected
print('Motif counts and doubled squared distances: PASS')

for L in (4, 6, 8, 10, 12):
    safe4 = lambda r: r % L not in (0, 1)
    safe5 = lambda r: r % L != 0
    # residue of -1 is safe (used in the saturation proof) and safe values exist
    assert safe4(-1) and safe5(1) and safe5(-1)
    # exactly one safe coordinate j <= 4: line e_j + e_5
    for a in range(L):
        if safe4(a):
            assert all(safe4(a+n) or safe5(n) for n in range(L))
            assert any(safe4(a+n) and safe5(n) for n in range(L))
    # only the fifth coordinate safe: one sign of e_5 +- e_i gives an intact
    # line, and that line contains a point with two safe coordinates
    for s, b in product(range(L), repeat=2):
        if safe5(s) and not safe4(b):
            good = [sign for sign in (1, -1)
                    if all(safe5(s+n) or safe4(b+sign*n) for n in range(L))]
            assert good
            for sign in good:
                assert any(safe5(s+n) and safe4(b+sign*n) for n in range(L))
    print(f'Modulo-{L} intact-line certificates: PASS')
