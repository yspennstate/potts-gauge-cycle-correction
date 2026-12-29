"""Small exact tests of the finite rank bound and the first cube correction.

Run under Python 3.10 or later with no dependencies. All checks are finite.
Cells are pairs (lower corner, tuple of active axes).
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import json


def facets(cell):
    v, axes = cell
    for i, a in enumerate(axes):
        for high in (0, 1):
            u = list(v)
            u[a] += high
            yield (tuple(u), axes[:i] + axes[i+1:]), (-1)**(i+1-high)


def subcells(box, j):
    ans = set()
    for axes in combinations(range(len(box)), j):
        for v in product(*(range(m + (i not in axes)) for i, m in enumerate(box))):
            ans.add((v, axes))
    return sorted(ans)


def matrix(cols):
    fac = [dict(facets(f)) for f in cols]
    rows = sorted(set().union(*fac))
    return [[a.get(u, 0) for u in rows] for a in fac]


def census(box, j, p):
    # A modular basis is extended on each include branch, never on exclusion.
    d = len(box)
    cells = subcells(box, j)
    mat = matrix(cells)
    lookup = {c: 1 << i for i, c in enumerate(cells)}
    expected = {sum(lookup[f] for f, _ in facets(c)) for c in subcells(box, j+1)}
    counters = Counter()
    equal = set()
    critical = (2*j+1)*d-2*j*(j+1)

    def walk(i, piv, mask, size):
        if i == len(mat):
            counters['families'] += 1
            r = len(piv)
            defect = d*r - j*size
            if size:
                assert defect >= d-j
            if size > r:
                counters['dependent'] += 1
                assert defect >= critical
                if defect == critical:
                    equal.add(mask)
            return
        walk(i+1, piv, mask, size)
        v = [a % p for a in mat[i]]
        lead = None
        for h in range(len(v)):
            if not v[h]:
                continue
            if h not in piv:
                scale = pow(v[h], -1, p)
                piv[h] = [(b*scale) % p for b in v]
                lead = h
                break
            v = [(a-v[h]*b) % p for a,b in zip(v, piv[h])]
        walk(i+1, piv, mask | (1 << i), size+1)
        if lead is not None:
            del piv[lead]

    walk(0, {}, 0, 0)
    assert equal == expected and expected
    assert counters['families'] == 2**len(cells)
    return dict(box=box, j=j, p=p, cells=len(cells),
                equality=len(equal), **counters)


def cube_check(j, q):
    # Exhaust all coefficient vectors once. For any subfamily, count vectors
    # in the kernel with support contained in that subfamily.
    cols = subcells((1,)*(j+1), j)
    n = len(cols)
    mat = matrix(cols)
    zero = (0,)*len(mat[0])
    ker = Counter()
    for a in product(range(q), repeat=n):
        # Stop at the first ridge that does not cancel.
        if all(sum(a[i]*mat[i][r] for i in range(n)) % q == 0 for r in range(len(zero))):
            ker[sum(1 << i for i, v in enumerate(a) if v)] += 1
    full = 2**n-1
    assert ker == {0:1, full:q-1}
    image = {}
    for mask in range(full+1):
        order = sum(v for u,v in ker.items() if u & mask == u)
        image[mask] = q**mask.bit_count() // order
    for lam in (F(1, 3), F(1), F(7, 3)):
        weights = {m: lam**m.bit_count()/image[m] for m in image}
        Z = sum(weights.values())
        marked = sum(v for m,v in weights.items() if m & 1)/Z
        p = lam/(q+lam)
        exact = weights[full]*(q-1)/((q+lam)*Z)
        assert marked-p == exact
        assert Z == (1+lam/q)**n + (q-1)*(lam/q)**n
        # Negative control. Omitting the conditional factor gives a false excess.
        assert marked-p != weights[full]/Z
    return dict(j=j,q=q,vectors=q**n,subsets=len(image),orders=len(ker),
                identity_checks=3,negative_controls=3)


def first_orders():
    # Numerator of the integrated cube term on either side.
    entries = []
    for d in range(3, 13):
        for k in range(2, d):
            degree = lambda j: (2*j+1)*d-2*j*(j+1)
            J = max(k,d-k)
            assert degree(d-J)-degree(J) == 2*(2*J-d)
            c = F(2*(d-J),2*J+2)*((k>d-k)-(k<d-k))
            assert c == F(comb(d,J+1),comb(d,J))*((k>d-k)-(k<d-k))
            if d==3:
                assert F(1,3)-1+c == F(-1,3)
            entries.append([d,k,degree(J),str(c)])
    return entries


def main():
    tests = [((2,2),1),((1,1,1),1),((2,1,1),2),((1,1,1,1),3)]
    ranks = [census(box,j,p) for box,j in tests for p in (2,3,5,7)]
    cubes = [cube_check(j,q) for j,q in ((1,4),(1,6),(1,8),(2,4),(2,6),(3,4))]
    result = dict(rank_tests=ranks, cube_tests=cubes, coefficients=first_orders(),
                  family_prime_pairs=sum(t['families'] for t in ranks),
                  kernel_vectors=sum(t['vectors'] for t in cubes))
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that assertions are enabled.')
    main()
