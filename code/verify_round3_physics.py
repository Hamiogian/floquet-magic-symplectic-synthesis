#!/usr/bin/env python3
"""Astra, Round 3. Exact integer computations. Run with python3 -B."""
from itertools import combinations, permutations, product
from collections import Counter
import math
import numpy as np
import sympy as sp


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            p = x.bit_length()
            if p not in basis:
                basis[p] = x
                break
            x ^= basis[p]
    return len(basis)


def v2(x):
    if x == 0:
        return math.inf
    return (abs(int(x)) & -abs(int(x))).bit_length() - 1


def phase(n, edges):
    masks = [sum(1 << i for i in e) for e in edges]
    return np.array([(-1)**sum((x & e) == e for e in masks)
                     for x in range(1 << n)], dtype=np.int64)


def walsh(a):
    a = a.copy()
    w = 1
    while w < a.shape[-1]:
        b = a.reshape(-1, 2, w)
        b[:, 0], b[:, 1] = b[:, 0]+b[:, 1], b[:, 0]-b[:, 1]
        w *= 2
    return a


def profile(n, edges):
    d = phase(n, edges)
    x = np.arange(len(d))
    hats = walsh(d[x ^ x[:, None]] * d)
    ranks = [int(k).bit_length()-1 for k in np.count_nonzero(hats, axis=1)]
    s = max(ranks)
    nu = n - (ranks.count(0).bit_length()-1)
    assert all(h % 2 == 0 and np.all(np.abs(row[row != 0]) == 1 << (n-h//2))
               for h, row in zip(ranks, hats))
    top = {a: np.flatnonzero(hats[a]).tolist() for a,h in enumerate(ranks) if h == s}
    print("profile", n, len(edges), "s,nu,det", s, nu, int(d.prod()), "hist", sorted(Counter(ranks).items()),
          "max", len(top), "trace", sum(0 in c for c in top.values())%2)
    return s, nu, top


def powers(n, top, steps=8):
    N = 1 << n
    # Columns indexed by (a,b). Each bit in a Python int is an output label.
    col = [0]*(N*N)
    for b, cs in top.items():
        for a in range(N):
            col[a*N+b] = sum(1 << (b*N+(a^c)) for c in cs)
    out = sum(1 << (a*N+b) for a, cs in top.items() for b in cs)
    fp = [out if a in top.get(b,[]) else 0 for a in range(N) for b in range(N)]
    p = col
    rs = []
    for t in range(1, steps+1):
        rs.append(rank(p))
        print(t, rs[-1], sum(x.bit_count() for x in p), end=" | ")
        if not any(p):
            break
        def times(x):
            y = 0
            while x:
                y ^= p[(x & -x).bit_length()-1]
                x &= x-1
            return y
        q = [times(x) for x in col]
        if q == p:
            assert p == fp
            print("fixed outer product", end=" ")
            break
        p = q
    print()
    return rs


def spectral(n, edges):
    A = phase(n, edges)[:, None] * walsh(np.eye(1 << n, dtype=np.int64))
    coeffs = sp.Matrix(A.tolist()).charpoly().all_coeffs()
    from fractions import Fraction
    beta = min(Fraction(v2(x),j) for j,x in enumerate(coeffs) if x and j)
    print("beta", beta, "slope", 2*n-4*beta, "witness", [j for j,x in enumerate(coeffs) if x and j and v2(x)==j*beta])
    return 2*n-4*beta


def triangle(w,h,periodic=False):
    def p(i,j):
        return (i%w)+w*(j%h)
    for i,j in product(range(w-1+periodic),range(h-1+periodic)):
        a,b,c,d = p(i,j),p(i+1,j),p(i,j+1),p(i+1,j+1)
        yield (a,b,c)
        yield (b,c,d)


def chain(n):
    return [(i,i+1,i+2) for i in range(n-2)]

def least(a):
    return v2(np.bitwise_or.reduce(a.ravel()))


def ptm_v(B):
    # All two-sided shifts of the vectorized real operator, then a Walsh transform.
    x = np.arange(B.size)
    best = 100
    for group in x.reshape(-1, 64):
        C = walsh(B.ravel()[x ^ group[:, None]] * B.ravel())
        if np.any(C):
            best = min(best, least(C))
    return best


def signed(n, edges):
    return phase(n, edges)[:, None] * walsh(np.eye(1 << n, dtype=np.int64))

def check5():
    A=signed(5,chain(5))
    B=np.eye(32,dtype=np.int64)*4
    seen={}
    for t in range(13):
        # B=4(A/4)^t, PTM numerator divided by 128 yields 4*2^t R_t.
        x=np.arange(1024)
        assert np.max(abs(B)) < 1024
        C=walsh(B.ravel()[x ^ x[:,None]]*B.ravel())
        assert least(C)==(9 if t==0 else 8 if t==1 else 7), t
        print("n5",t,"sde",2*(t+9-least(C)))
        key=(C%1024).astype(np.uint16).tobytes()
        if key in seen:
            assert (seen[key],t)==(6,12)
            print("period certificate", seen[key],t)
            break
        seen[key]=t
        B=B@A
        assert not np.any(B%4)
        B//=4
    else:
        raise AssertionError("period certificate missing")

def seven():
    A = signed(7,chain(7))
    B = np.eye(128,dtype=np.int64)
    b = 0
    x = np.arange(128)
    for j in range(1, 9):
        B = B @ A
        b += least(B)
        B >>= least(B)
        assert np.max(abs(B)) < 1024
        # Work in Z/(2^16) for autocorrelations. A minimum <16 is exact.
        D = B.astype(np.uint16)
        v = 16
        for a in x:
            C = walsh(D[x^a][:,x^x[:,None]]*D[:,None,:])
            C = walsh(C.transpose(1,2,0).copy())
            if np.any(C):
                v = min(v,least(C))
        assert v < 16
        s = 2*((j+1)*7-2*b-v)
        print("n7",j,b,v,s)
        assert s == (6 if j==1 else 4*j+4)


def four():
    for edges, seq in [(chain(4),[2,4,6,6,6,6,6,6,6,4,2,0]),
                       (list(combinations(range(4),3)),[2,4,6,4,2,0])]:
        A = signed(4,edges)
        B = np.eye(16,dtype=np.int64)
        for j, s in enumerate(seq,1):
            B = B @ A
            assert 2*(4*(j+1)-ptm_v(B)) == s
        assert np.array_equal(B,np.eye(16,dtype=np.int64)*(4**len(seq)))
        print("n4",len(edges),seq,"identity")


def induced(faces, chosen, count):
    selected = [f for f in faces if chosen.issuperset(f)]
    assert len(selected) == count and len(chosen) == 3*count
    assert set().union(*selected) == chosen
    print("packing",len(faces),len(chosen),count)


def packings():
    w,h = 12,15
    def keep(i,j):
        return j%5 in (0,3) or (j%5==1 and i%2==0) or (j%5==2 and i%2==1)
    chosen = {i+j*w for i,j in product(range(w),range(h)) if keep(i,j)}
    for wrap in [False,True]:
        induced(list(triangle(w,h,wrap)),chosen,w*h//5)
    faces = []
    kept = set()
    for i,j in product(range(w),range(h)):
        center = w*h+i+w*j
        if j%3 != 1:
            kept.add(i+w*j)
            if i%2==0:
                kept.add(center if j%3==0 else center-w)
        corners = [i+w*j,(i+1)%w+w*j,(i+1)%w+w*((j+1)%h),i+w*((j+1)%h)]
        faces.extend((center,corners[k-1],corners[k]) for k in range(4))
    induced(faces,kept,w*h//3)
    # Freudenthal triangulation. Reflect x to match triangle().
    faces = set()
    w,h,l = 6,5,4
    def idx(x,y,z):
        return (-x)%w+w*((y%h)+h*(z%l))
    for xyz in product(range(w), range(h), range(l)):
        for perm in permutations(range(3)):
            p = list(xyz)
            vertices = [idx(*p)]
            for j in perm:
                p[j] += 1
                vertices.append(idx(*p))
            faces.update(map(frozenset,combinations(vertices,3)))
    kept = {idx(i,j,k) for i,j,k in product(range(w),range(h),range(0,l,2))
            if keep((-i)%w,j)}
    induced(faces,kept,w*h*l//10)


def run():
    cases = {3:([14,7,1],2),4:([56,25,2,0],0),5:([32,9,0],2),
             6:([196,77,21,9,1],4),7:([64,11,0],4)}
    for n,(ranks,slope) in cases.items():
        s,nu,top = profile(n,chain(n))
        assert all(0 in cs for cs in top.values())
        assert powers(n,top) == ranks
        assert spectral(n,chain(n)) == slope
        if n==6:
            for a,b in product(range(64),repeat=2):
                u = a ^ ((a&8)>>3) ^ ((a&4)<<3)
                v = b ^ ((b&1)<<3) ^ ((b&32)>>3)
                assert (b in top.get(a,[])) == all(
                    (u&mask)!=0 and (u&mask&v).bit_count()%2==0 for mask in (7,56))
    four()
    check5()
    packings()
    for w,h,wrap,s,nu,det in [(2,3,0,4,6,1),(3,3,0,8,9,1),(3,3,1,4,6,1),(3,4,0,10,12,1)]:
        edges = list(triangle(w,h,wrap))
        assert profile(w*h,edges)[:2] == (s,nu)
        assert int(phase(w*h,edges).prod()) == det
    seven()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    run()

