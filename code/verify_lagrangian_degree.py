#!/usr/bin/env python3
"""Exact Q-ATG checks. Python >=3.10 + numpy. Run without -O.
Certificate assertions use exact integer/rational arithmetic; spectral diagnostic summaries use floating-point."""
import itertools as it
import math
import random
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
import numpy as np

def bit(x): return x.bit_count() & 1
def form(x,y,n): return bit((((x>>n)&y)^((y>>n)&x))&((1<<n)-1))
def span(rows):
    v=[0]
    for x in rows: v += [y^x for y in v]
    return v
def basis(rows):
    d={}
    for x in rows:
        while x:
            p=x.bit_length()-1
            if p not in d:
                d[p]=x
                break
            x ^= d[p]
    return list(d.values())
def rank(rows): return len(basis(rows))
def kernel(rows,width):
    d={}
    for i in range(width):
        x=sum(((r>>i)&1)<<j for j,r in enumerate(rows))
        w=1<<i
        while x:
            p=x.bit_length()-1
            if p not in d:
                d[p]=(x,w)
                break
            a,b=d[p]
            x^=a
            w^=b
        if not x: yield w
def image(x,rows): return sum(bit(x&r)<<j for j,r in enumerate(rows))
def combine(z,v):
    y=0
    while z:
        j=z & -z
        y ^= v[j.bit_length()-1]
        z ^= j
    return y
def paths(ps,n):
    t=len(ps)
    L=[sum(form(p,q,n)<<i for i,q in enumerate(ps[:j])) for j,p in enumerate(ps)]
    D=[((p>>n)|((p%(1<<n))<<n)) | (l<<(2*n)) for p,l in zip(ps,L)]
    K=list(kernel(D,2*n+t))
    def end(w):
        x=w%(1<<(2*n))
        return x | ((x^combine(w>>(2*n),ps))<<(2*n))
    lag=basis(map(end,K))
    k=len(K)-2*n
    assert len(lag)==2*n and k==t-rank([p | (image(1<<i,L)<<(2*n)) for i,p in enumerate(ps)])
    assert all(form(x,y,n)==form(x>>(2*n),y>>(2*n),n) for x in lag for y in lag)
    return lag,k
def wt(p,n): return ((p>>n)&p).bit_count()
def flip_phase(p,x,n):
    # -i H_p H_x / H_{p+x}
    return (wt(p,n)+wt(x,n)-wt(p^x,n)-1+2*bit((p>>n)&x))%4
@lru_cache(None)
def perm(p,n):
    a=np.array([x for x in range(4**n) if form(x,p,n)])
    b=a^p
    c=np.array([x for x in range(4**n) if not form(x,p,n)])
    sign=np.array([1-flip_phase(p,int(x),n) for x in b],dtype=np.int64)
    return a,b,c,sign
def rot(M,p,n):
    # M[0]+sqrt(2)*M[1], multiply PTM by sqrt(2) R_p
    a,b,c,sg=perm(p,n)
    out=np.empty_like(M)
    out[:,a]=M[:,a]+sg[None,:,None]*M[:,b]
    out[0,c]=2*M[1,c]
    out[1,c]=M[0,c]
    return out
def normalize(M,s):
    while s and not np.any(M[0]&1):
        M=np.stack((M[1],M[0]//2))
        s-=1
    return M,s
def diag_sign(n,edges):
    # Independent Boolean diagonal PTM, denominator 2^n
    D=1<<n
    H=np.array([[1-2*bit(i&j) for i in range(D)] for j in range(D)])
    v=np.array([1-2*(sum((i&e)==e for e in edges)%2) for i in range(D)])
    M=np.zeros((2,D*D,D*D),dtype=np.int64)
    for a in range(D):
        vals=H@(v*v[np.arange(D)^a])
        for b in range(D):
            for c in range(D):
                u=a+(b<<n)
                y=u^(c<<n)
                M[0,y,u]=vals[c]*(1-((wt(u,n)-wt(y,n))%4))
    return normalize(M,2*n)
def sym_group():
    # permutations of nonzero axes preserving Z, generated here as a full group
    group=[]
    for v in it.permutations(range(1,8),3):
        a=span(v)
        if len(set(a))!=8: continue
        b=[image(i,v) for i in range(8)]
        for z in range(64):
            s=[0]*3
            for j,(l,r) in enumerate(it.combinations_with_replacement(range(3),2)):
                if z>>j&1:
                    s[l]|=1<<r
                    s[r]|=1<<l
            group.append([a[x]+8*(b.index(y)^image(a[x],s)) for y in range(8) for x in range(8)])
    return np.array(group,dtype=np.uint8)
def ccz_search(full=False):
    G=[None] if full else sym_group()
    assert full or len(G)==10752
    mask=np.array([[bool(form(p,x,3)) for x in range(64)] for p in range(64)])
    indices=np.arange(64)[:,None]^np.arange(64)[None,:]
    nodes=Counter()
    hit=Counter()
    def walk(M,s,ps,g):
        j=len(ps)
        nodes[j,s]+=1
        if not s:
            hit[j,paths(ps,3)[1],rank(ps),all(form(a,b,3)==0 for a in ps for b in ps)]+=1
            return
        if full and s+j>=6:
            # pack each top row into one uint64; a nonzero difference increases s
            A=np.packbits(M[0]&1,axis=1).view(np.uint64).ravel()
            bad=mask & (A[indices]!=A)
            if s+j==7: bad |= (~mask & (A!=0))
            cand=np.flatnonzero(~bad.any(axis=1)).tolist()
            if 0 in cand: cand.remove(0)
        elif s+j==7:
            # A drop requires that every odd row anticommute and is translated to an identical odd row.
            A=M[0]&1
            rows=np.flatnonzero(A.any(axis=1)).tolist()
            cand=[p for p in range(1,64) if all(form(x,p,3) for x in rows)
                  and np.array_equal(A[rows],A[np.array(rows)^p])]
        else:
            cand=range(1,64)
        seen=set()
        for p in cand:
            if p in seen or (ps and p==ps[-1]): continue
            if len(g)>1:
                col=g[:,p]
                seen.update(col.tolist())
                sub=g[col==p]
            else: sub=g
            N,h=normalize(rot(M,p,3),s+1)
            if h+j+1<=7: walk(N,h,ps+[p],sub)
    walk(*diag_sign(3,[7]),[],G)
    print("CCZ states (depth,s)",sorted(nodes.items()),"terminal (t,k,rank,commute)",hit,flush=True)
    assert hit==Counter({(7,4,3,True):5040 if full else 30})


def gauss():
    cases=odd=tight=zero=0
    for h in range(1,5):
        pairs=[(1<<u)+(1<<v) for u,v in it.combinations(range(h),2)]
        for lin in it.product(range(4),repeat=h):
            ph=[sum(lin[j] for j in range(h) if z>>j&1) for z in range(1<<h)]
            for quad in range(1<<len(pairs)):
                c=Counter((a+2*sum((z&p)==p for j,p in enumerate(pairs) if quad>>j&1))%4
                          for z,a in enumerate(ph))
                norm=(c[0]-c[2])**2+(c[1]-c[3])**2
                assert norm%(1<<h)==0
                cases+=1
                odd+=any(i%2 for i in lin)
                zero+=not norm
                tight+=norm==(1<<h)
    print("Gauss total, odd linear, tight, zero",cases,odd,tight,zero)
def eye(n):
    A=np.zeros((2,4**n,4**n),dtype=np.int64)
    A[0]=np.eye(4**n,dtype=np.int64)
    return A
def direct(ps,n):
    # explicit sum over Weyl paths, independent of the Hermitian PTM recurrence
    d=4**n
    W=np.zeros((2,2,d,d),dtype=np.int64)
    for x in range(d):
        work=[(x,0,0)]
        for p in ps:
            z=[]
            for y,j,l in work:
                if form(y,p,n):
                    z.extend(((y,j,l),(y^p,j,l+wt(p,n)-1+2*bit((p>>n)&y))))
                else: z.append((y,j+1,l))
            work=z
        for y,j,l in work: W[l%2,j%2,y,x]+=(1-l%4//2*2)*(1<<(j//2))
    return W
def all_subspaces(w):
    layer={()}
    for q in range(w+1):
        yield from layer
        nxt=set()
        for z in layer:
            for i in range(1,1<<w):
                if any(x&i for x in [a&-a for a in z]): continue
                if any(x&(i&-i) for x in z): continue
                nxt.add(tuple(sorted(z+(i,))))
        layer=nxt
def divisible(X,h):
    # last two axes flattened to four coordinates A,B,C,D of A+pi B+i(C+pi D)
    a,b,c,d=map(int,X)
    return not ((a*a+c*c)%(1<<h) or (b*b+d*d)%(1<<max(h-1,0)))
def verify_paths():
    rng=random.Random(868)
    total=planes=mixed=tight=0
    fail=None
    for n in (1,2,3):
        d=4**n
        subs=list(all_subspaces(2*n)) if n<3 else []
        if n<3: assert len(subs)==(5 if n==1 else 67)
        words=[ps for t in range(5 if n==1 else 3 if n==2 else 1)
               for ps in it.product(range(1,d),repeat=t)]
        for j in range(45):
            p=rng.randrange(1,d)
            words.append(tuple(rng.choice([rng.randrange(1,d),p]) for _ in range(rng.randrange(4,11))))
        if n==3: words.extend([tuple(8*i for i in range(1,8)),(8,16,24,8,16,24,32,40,48,56)])
        for ps in words:
            lag,k=paths(ps,n)
            M=eye(n)
            for p in ps: M=rot(M,p,n)
            W=direct(ps,n)
            for y,x in zip(*np.where(np.any(M!=0,axis=0)|np.any(W!=0,axis=(0,1)))):
                l=(wt(int(y),n)-wt(int(x),n))%4
                assert np.array_equal(W[l%2,:,y,x],(1-2*(l//2))*M[:,y,x]) and not W[1-l%2,:,y,x].any()
            A,s=normalize(M,len(ps))
            assert (k==0)==(s==len(ps))
            V=W.reshape(4,-1).T
            Z=M.reshape(2,-1).T
            total+=1
            if n<3:
                flat=([combine(i,lag) for i in sub] for sub in subs)
            else:
                def sample():
                    for q in range(7):
                        for _ in range(14):
                            yield basis(combine(rng.randrange(d),lag) for _ in range(q))
                flat=sample()
            for f in flat:
                q=len(f)
                if n==3: starts=[rng.randrange(d*d) for _ in range(8)]
                else:
                    starts=[]
                    remaining=set(range(d*d))
                    space=span(f)
                    while remaining:
                        a=next(iter(remaining))
                        starts.append(a)
                        remaining.difference_update([i^a for i in space])
                ix=np.array(starts)[:,None]^np.array(span(f))
                sums=V[ix].sum(axis=1)
                planes+=len(ix)
                for X in sums:
                    assert divisible(X,q+k)
                    tight+=not divisible(X,q+k+1)
                    mixed+=int(bool((X[0] or X[1]) and (X[2] or X[3])))
                if fail is None:
                    for a,(b,c) in zip(starts,Z[ix].sum(axis=1)):
                        if not divisible([b,c,0,0],q+k):
                            fail=(n,ps,k,a,f,int(b),int(c))
                            break
    print("Weyl words, planes (incl. samples), mixed, tight",total,planes,mixed,tight,"Hermitian failure",fail)


def lagrangians(n):
    for L in all_subspaces(2*n):
        if len(L)==n and all(not form(x,y,n) for x in L for y in L): yield L
def degree(table):
    # Nonnegative sentinel convention: returns 0 for the identically zero polynomial
    # (mathematical degree -infinity); all callers take a max over tables containing nonzero slices.
    t=list(table)
    for j in range((len(t)-1).bit_length()):
        for i in range(len(t)):
            if i>>j&1: t[i]^=t[i^(1<<j)]
    return max([0]+[i.bit_count() for i,a in enumerate(t) if a])
def cosdeg(tab,L):
    space=span(L)
    left=set(range(len(tab)))
    best=0
    while left:
        z=next(iter(left))
        best=max(best,degree([tab[z^x] for x in space]))
        left.difference_update([z^x for x in space])
    return best
def local(x):
    a=x&7
    return int(bool(a))^bit(a&(x>>3))
def blockfun(x,m):
    return math.prod(local(((x>>(3*i))&7)+8*((x>>(3*m+3*i))&7)) for i in range(m))
def hm(h):
    A=eye(1)
    for _ in range(h):
        A=rot(A,2,1)[:,[0,2,1,3]]
        A[:,3]*=-1
    return normalize(A,h)
def nullity(M,s):
    cols=(M[0]**2+2*M[1]**2!=0).sum(axis=0)
    count=int(np.sum(cols==1))
    assert count&(count-1)==0
    return (len(cols)//count).bit_length()-1
def locals_check():
    hist_135=Counter(cosdeg([local(x) for x in range(64)],L) for L in lagrangians(3))
    assert hist_135==Counter({1:15,2:56,3:64}), f"Unexpected CCZ 135-Lagrangian histogram: {hist_135}"
    print("CCZ reduced all 135",hist_135)

    for r in (3,4,5):
        M,s=diag_sign(r,[(1<<r)-1])
        assert s==2*r-4 and nullity(M,s)==r
        for x in range(4**r):
            a=x%2**r
            assert set(np.flatnonzero(M[0,:,x]&1))=={x^(c<<r) for c in range(1<<r) if a and not bit(a&c)}
        print("C^(r-1)Z",r,s,nullity(M,s))
    for m in (1,2,3,4,5,6,10):
        A,h=hm(m+2)
        support=np.flatnonzero((A[0]&1).flatten()).tolist()
        D=basis(x^support[0] for x in support)
        assert h==m+2 and nullity(A,h)==2 and len(D)==2 and len(support)==4
        assert all(form(x,y,1)==form(x>>2,y>>2,1) for x in D for y in D)
        print("m,s,nu,d (tensor theorem),bound",m,2*m+h,3*m+nullity(A,h),m,3*m+h+1)
    for m in (1,2):
        n=2*m+1
        M,s=diag_sign(n,[1|(6<<(2*j)) for j in range(m)])
        assert s==2*m and nullity(M,s)==n
        for x in range(4**n):
            a=x%2**n
            assert set(np.flatnonzero(M[0,:,x]&1))=={x^(c<<n) for c in range(1<<n)
                                if (a&1 if m>1 else a) and not bit(a&c)}
        print("fan m,s,nu",m,s,nullity(M,s))
def scramble(L,n,rng,steps):
    for _ in range(steps):
        v=rng.randrange(1,4**n)
        L=[x^v if form(x,v,n) else x for x in L]
    return L
def attacks():
    rng=random.Random(331)
    stats=Counter()
    for m in range(2,7):
        n=3*m
        for trial in range(60):
            kind=trial%5
            if kind==0:
                # full graph of a dense symmetric matrix
                cols=[1<<(i+n) for i in range(n)]
                for i,j in it.combinations_with_replacement(range(n),2):
                    if rng.random()<0.82:
                        cols[i]|=1<<j
                        cols[j]|=1<<i
            elif kind==1:
                # one global X direction shared by all blocks
                cols=[2**n-1]+[(1+2**i)<<n for i in range(1,n)]
            elif kind==2:
                # Bell pairs across blocks, with random local Clifford changes
                h=n//2
                cols=[((1<<i)^(1<<(h+i)))<<r for i in range(h) for r in (0,n)]
                if n%2: cols.append(1<<(n-1))
                for _ in range(n*4):
                    j=3*rng.randrange(m)
                    v=(rng.randrange(8)|(rng.randrange(8)<<n))<<j
                    cols=[x^v if form(x,v,n) else x for x in cols]
            elif kind==3:
                # lift: ambient coordinates X=(a, auxiliary), Z=(c, garbage).
                # auxiliary=0 is the coisotropic condition (including HT in adapted coords).
                w=2*n+2
                full=scramble([1<<j for j in range(w)],w,rng,6*w)
                ker=list(kernel([image(1<<j,full) for j in range(n,w)],w))
                cols=basis((x&(2**n-1)) | (((x>>w)&(2**n-1))<<n)
                           for x in [combine(y,full) for y in ker])
            else:
                # strong projection degeneracies: two independent GHZ directions
                X=[sum(1<<(3*i+j) for i in range(m)) for j in range(2)]
                cols=X+[x<<n for x in kernel(X,n)]
            assert len(cols)==rank(cols)==n and all(not form(x,y,n) for x in cols for y in cols)
            R=[image(1<<j,cols) for j in range(2*n)]
            groups=[[3*i+j+z for z in (0,n) for j in range(3) if R[3*i+j+z]] for i in range(m)]
            for mask in range(1,1<<m):
                assert rank(R[j] for i,g in enumerate(groups) if mask>>i&1 for j in g)>=3*mask.bit_count()
            def choose(i,G,budget):
                if i==m: return G
                for p in groups[i]:
                    cost=int(p>=n)
                    if cost<=budget and rank(R[j] for j in G+[p])>i:
                        u=choose(i+1,G+[p],budget-cost)
                        if u: return u
            for b in range(m+1):
                pick=choose(0,[],b)
                if pick: break
            A=[R[j] for j in pick]
            B=span(A)
            edges={i:set() for i,p in enumerate(pick) if p>=n}
            for i in edges:
                for j in range(3):
                    code=B.index(R[3*i+j])
                    assert not code>>i&1
                    edges[i].update(r for r in edges if code>>r&1)
            while edges:
                leaf=next(i for i,v in edges.items() if not v)
                del edges[leaf]
                for v in edges.values(): v.discard(leaf)
            # linear right inverse of the chosen coordinates
            E={}
            for j,x in enumerate(cols):
                t=image(x,[1<<p for p in pick])
                while t:
                    l=t & -t
                    if l not in E:
                        E[l]=(t,x)
                        break
                    u,v=E[l]
                    t^=u
                    x^=v
            def solve(t):
                x=0
                while t:
                    u,v=E[t&-t]
                    x^=v
                    t^=u
                return x
            S=span([solve(1<<i) for i in range(m)])
            shifts=span([1<<((p+n)%(2*n)) for p in pick])
            T=[[blockfun(x^z,m) for x in S] for z in shifts]
            assert sum(sum(col)%2 for col in zip(*T))==1
            assert max(map(degree,T))==m
            stats[kind,b]+=1
    for m in range(2,11):
        # nonmaximal selection, all c, bidirectional matching. Shortest 2-cycle pivot.
        n=3*m
        L=[1<<(n+i) for i in range(n)]
        for i in range(0,m-1,2):
            L[3*i]|=1<<(3*i+3)
            L[3*i+3]|=1<<(3*i)
        assert all(not form(x,y,n) for x in L for y in L)
        assert rank(image(1<<p,L) for p in [0,3]+[n+3*i for i in range(2,m)])==m
        # abstract digraph cycle, with arbitrary coefficients outside its vertices
        C=[(1<<((i+1)%m)) | (rng.randrange(8)<<m) for i in range(m)]
        assert rank(C+[1<<j for j in range(m,m+3)])==m+3
    print("attacks (type, #c selected)",sorted(stats.items()))


def product(A,B):
    return np.stack((A[0]@B[0]+2*(A[1]@B[1]),A[0]@B[1]+A[1]@B[0]))
def kron(A,B):
    return np.stack((np.kron(A[0],B[0])+2*np.kron(A[1],B[1]),np.kron(A[0],B[1])+np.kron(A[1],B[0])))
def reorder(M,n,l):
    # group output and input by site, A first
    r=n-l
    ids=[(x%(2**l)) + ((x>>l)<<n) + ((y%(2**r))<<l) + ((y>>r)<<(n+l))
         for x in range(4**l) for y in range(4**r)]
    return M[:,ids,:][:,:,ids]
def uk(k):
    CZ,s=diag_sign(2,[3])
    assert not s
    C=reorder(CZ,2,1)
    W,h=hm(k)
    B=kron(eye(1),W).astype(object)
    M=product(product(C,B),product(C,B.transpose(0,2,1)))
    assert M[0,0,0]==2**h and M[1,0,0]==0
    return normalize(M,2*h)
def qmul(a,b):
    x,y=a
    z,w=b
    return (x*z+2*y*w,x*w+y*z)
def norm(a): return abs(a[0]**2-2*a[1]**2)
def det(A):
    if len(A)==1: return A[0][0]
    x=y=0
    for j,a in enumerate(A[0]):
        if a==(0,0): continue
        b,c=qmul(a,det(tuple(r[:j]+r[j+1:] for r in A[1:])))
        x+=b*(-1)**j
        y+=c*(-1)**j
    return x,y
def compress(rows):
    D=Counter()
    for row in rows:
        row=tuple(row)
        if any(x or y for x,y in row):
            D[max(row,tuple((-x,-y) for x,y in row))]+=1
    return D
def spectra(tag,M,s,l,r,expected=None):
    R=M.reshape(2,4**l,4**r,4**l,4**r).transpose(1,3,2,4,0).reshape(16**l,16**r,2)
    rows=compress([[(int(x),int(y)) for x,y in row] for row in R])
    cols=compress(zip(*rows))
    A=list(zip(*cols))
    u=list(rows.values())
    v=list(cols.values())
    print(tag,"s",s,"compressed",len(u),len(v),"order: count, rhs, norm sum, lhs, ratio, height, single minors")
    for k in range(1,min(5,len(u),len(v))+1):
        count=rhs=B=x=y=0
        small=None
        for I in it.combinations(range(len(u)),k):
            for J in it.combinations(range(len(v)),k):
                a=det(tuple(tuple(A[i][j] for j in J) for i in I))
                h=norm(a)
                if not h: continue
                w=math.prod(u[i] for i in I)*math.prod(v[j] for j in J)
                count+=w
                rhs+=w*(h&-h)
                B+=w*h
                small=h if small is None else min(small,h)
                c,d=qmul(a,a)
                x+=w*c
                y+=w*d
        if k==5:
            assert not count
            break
        assert count and norm((x,y))>=B**2>=rhs**2
        den=2**(s*k)
        if k==1: assert x==4**(l+r)*den and y==0
        if expected is not None and k==4:
            assert F(norm((x,y)),den**2)==expected
        lhs=math.sqrt(norm((x,y)))/den
        print(k,count,F(rhs,den),F(B,den),f"{lhs:.9g}",f"{rhs/den/lhs:.7g}",
              f"{math.log2(count/lhs)/k:.5f}",f"{math.log2(den/small)/k:.5f}")
def all_spectra():
    for k in (1,2,3,4,6,11,33):
        W,h=hm(k)
        a,b=map(int,W[:,2,2])
        D=2**h
        # Product of four squared PTM singular values = 256 (1-r^2)^4 for 2 qubits.
        # Each squared singular value is 16 lambda_i lambda_j.
        val=256**2*F(norm((D-a*a-2*b*b,-2*a*b)),D**2)**4
        spectra("U"+str(k),*uk(k),1,1,val)
    for n,l in [(3,1),(4,2)]:
        M,s=diag_sign(n,[2**n-1])
        # det of the normalized Choi reduced state on its support
        p=F(4*(2**l-1)*(2**(n-l)-1),4**n)
        spectra("projector"+str(n),reorder(M,n,l),s,l,n-l,(4**n*p)**8)
        M,s=normalize(rot(eye(n),((1<<n)-1)<<n,n),1)
        spectra("Ising"+str(n),reorder(M,n,l),s,l,n-l,F(4**n,8)**8)


def hpauli(n,p):
    # integer Gaussian components of H_p = i^wt W_p
    d=1<<n
    H=np.zeros((2,d,d),dtype=np.int64)
    for x in range(d):
        H[wt(p,n)%2,x^(p%d),x]=(-1)**(wt(p,n)//2+bit(x&(p>>n)))
    return H
def cyclo(A,B):
    C=np.zeros_like(A)
    for j,k in it.product(range(4),repeat=2):
        C[(j+k)%4]+=(-1)**((j+k)//4)*(A[j]@B[k])
    return C
def dagger(A):
    return np.stack([A[0].T,-A[3].T,-A[2].T,-A[1].T])
def exact_unitary_check(ps,n,M,s):
    # independent Z[zeta_8] computation. Caller uses even s
    assert s%2==0
    d=1<<n
    H=np.zeros((d*d,4,d,d),dtype=np.int64)
    for x in range(d*d):
        H[x,0],H[x,2]=hpauli(n,x)
    U=H[0]
    for p in ps:
        G=H[0]+H[p]
        G[1]=H[0,0]-H[p,0]
        G[3]=-H[p,2]
        U=cyclo(G,U)
    assert np.array_equal(cyclo(U,dagger(U)),4**len(ps)*H[0])
    for x in range(d*d):
        Q=cyclo(cyclo(U,H[x]),dagger(U))
        a,b,c,e=np.einsum("yij,kji->ky",H[:,0],Q)
        f,g,h,j=np.einsum("yij,kji->ky",H[:,2],Q)
        assert not np.any(c+f) and not np.any(b-j+e+g)
        assert np.array_equal((a-h)*2**(s//2),M[0,:,x]*d*4**len(ps))
        assert np.array_equal((b-j)*2**(s//2),M[1,:,x]*d*4**len(ps))
def witness():
    ps=[2,8,3,1,11,12,8,15]
    M=eye(2)
    for p in ps: M=rot(M,p,2)
    exact_unitary_check(ps,2,M,8)
    A=reorder(M,2,1).reshape(2,4,4,4,4).transpose(0,1,3,2,4).reshape(2,16,16)
    counts=Counter(map(int,abs(A[0]**2-2*A[1]**2).flat))
    B=A[:,[10,14]][:,:,[11,14]]
    assert min(set(counts)-{0})==4 and B.tolist()==[[[8,-5],[-3,2]],[[0,0],[0,0]]]
    print("witness norm histogram, 16*tile",sorted(counts.items()),B[0].tolist())
    # standard CCZ phase identity
    ps=[8,16,32,56,-24,-40,-48]
    N=eye(3)
    for p in ps:
        before=N
        N=rot(N,abs(p),3)
        if p<0:
            a,b,c,sg=perm(-p,3)
            N[:,a]=2*before[:,a]-N[:,a]
    assert np.array_equal(normalize(N,7)[0],diag_sign(3,[7])[0])
    assert paths(list(map(abs,ps)),3)[1]==4
def chain():
    for n in range(3,13):
        def Hess(a):
            cols=[0]*n
            for i in range(n-2):
                for j in range(i,i+3):
                    if a>>j&1:
                        u,v=[z for z in range(i,i+3) if z!=j]
                        cols[u]^=1<<v
                        cols[v]^=1<<u
            return cols
        ranks=[rank(Hess(a)) for a in range(1<<n)]
        assert max(ranks)==ranks[-1]==n-2+n%2
        assert ranks.count(0)==(2 if n==4 else 1)
        if n<=5:
            M,s=diag_sign(n,[7<<i for i in range(n-2)])
            assert s==ranks[-1]
            assert all(set(np.abs(M[0,:,a]))-{0}=={1<<((s-h)//2)} for a,h in enumerate(ranks))
        print("chain n,s,nu,#max",n,ranks[-1],n-int(n==4),ranks.count(ranks[-1]))
    # Under a single all-ones relation every even initial D is available.
    for t in range(5,14):
        for i in range(t):
            for col in range(1<<(i+1),1<<t,1<<(i+1)):
                if bit(col): continue
                assert any(2<(col^(1<<i)^(1<<j)).bit_count()<t for j in range(t) if j!=i)
def physics():
    # exact partial SWAP with cos=4/5, sin=3/5. Compare all off-diagonal Pauli pairs.
    for m in (1,2,3):
        d=1<<m
        S=np.eye(d*d,dtype=np.int64).reshape(d,d,d,d).transpose(1,0,2,3).reshape(d*d,d*d)
        U=np.zeros((4,d*d,d*d),dtype=np.int64)
        U[0]=4*np.eye(d*d,dtype=np.int64)
        U[2]=-3*S
        P=np.zeros_like(U)
        P[0]=np.kron(hpauli(m,d)[0],np.eye(d,dtype=np.int64))
        X=cyclo(cyclo(U,P),dagger(U))
        sub=[p for p in range(d*d) if p&1]
        A=np.stack([hpauli(m,p) for p in sub])
        T=A[:,0].reshape(len(A),-1)
        W=A[:,1].reshape(len(A),-1)
        Y,Z=[X[j].T.reshape(d,d,d,d).transpose(0,2,1,3).reshape(d*d,d*d) for j in (0,2)]
        B=T@Y@T.T-W@Y@W.T-T@Z@W.T-W@Z@T.T
        idx_sub={p:i for i,p in enumerate(sub)}
        B_exp=np.zeros_like(B)
        for q in sub:
            # Column q = Q, row p = q^d = tilde{Q}; Prop 5.3 sign eps(Q_1)=-1 for X, +1 for Y
            sgn=-1 if ((q>>m)&1)==0 else 1
            B_exp[idx_sub[q^d],idx_sub[q]]=24*d*sgn
        assert np.array_equal(B,B_exp)
        assert np.array_equal(B@B.T,(24*d)**2*np.eye(len(A),dtype=np.int64))
        print("partial SWAP m,R,absolute coefficient",m,len(sub),F(24,25*d))
    # ZZ... ladder, B has an extra site. Frobenius norm squared of column = 1.
    for m in range(1,11):
        edges=[(1<<i)|(3<<(m+i)) for i in range(m)]
        P=(1<<m)-1
        assert all(bit(P&p) for p in edges)
        assert rank(x&P for x in edges)==rank(x>>(m) for x in edges)==m
        if m<=3:
            n=2*m+1
            # explicit column recurrence
            amplitudes={P:1}
            for e in edges:
                for x,v in list(amplitudes.items()):
                    q=e<<n
                    assert form(q,x,n) and (x^q) not in amplitudes
                    amplitudes[x^q]=v*(1-flip_phase(q,x,n))
            assert len(amplitudes)==2**m and all(abs(x)==1 for x in amplitudes.values())
    # measured sites break a cubic chain into triples plus known degree <=2 phases
    for n in range(3,17):
        centers=sum(1<<j for j in range(3,n,4))
        left=[7<<i for i in range(n-2) if not (7<<i)&centers]
        assert len(left)==(n+1)//4 and sum(left)==combine(2**len(left)-1,left)
    print("ladder 1..10 and measured triple chain 3..16 OK")
    for m in (2,4,8,16):
        for j in (3,7,11):
            R=2**(2*m-1)
            delta=F(1,2**j)
            eta=delta/4
            r=R-math.floor(R*(eta/delta)**2)
            rhs=F(r,1)/(delta+eta)
            lb=(math.ceil(rhs)-1).bit_length()
            print("exchange m,j,r,LB",m,j,r,lb)
if __name__=="__main__":
    if not __debug__: raise RuntimeError("run without -O")
    gauss()
    verify_paths()
    locals_check()
    attacks()
    ccz_search()
    ccz_search(True)
    witness()
    all_spectra()
    chain()
    physics()
    print("ALL CHECKS PASSED")

