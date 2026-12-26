"""Exact projective incidence checks, local interpolation ranks and Jacobian ranks.
Run with Python 3 and NumPy. Independent finite checks only, not used in the proof.
"""
from collections import Counter
from itertools import combinations
from math import gcd, comb, isqrt
from random import Random
import numpy as np

rng=Random(261221035)
p=1000003
assert not any(p%j==0 for j in range(2,isqrt(p)+1))

def rnd():
    return rng.randrange(-10**8,10**8)

def canonical(P):
    d=gcd(*P)
    if not d: raise ValueError("Repeated element")
    if next(x for x in P if x)<0: d=-d
    return tuple(x//d for x in P)

def cross(U,V):
    x,y,z=U
    a,b,c=V
    return canonical((y*c-z*b,z*a-x*c,x*b-y*a))

def rank(A):
    A=A%p
    r=0
    for j in range(A.shape[1]):
        row=np.flatnonzero(A[r:,j])
        if len(row)==0: continue
        i=r+int(row[0])
        A[[r,i]]=A[[i,r]]
        A[r,j:]=A[r,j:]*pow(int(A[r,j]),-1,p)%p
        S=np.flatnonzero(A[r+1:,j])+r+1
        A[S,j:]=(A[S,j:]-A[S,j,None]*A[r,j:])%p
        r+=1
        if r==len(A): break
    return r

def jet_rank(P,u,N=None,edges=None):
    # Local equations. The coefficients in the binary form at order h
    # vanish in the vertical and slope-u_i directions, leaving h variables.
    if N is None: N=len(P)
    if edges is None: edges=list(combinations(range(N),2))
    G=len(edges)
    dim=N*G+len(P)*comb(N-1,2)
    assert dim==len(P)*(N-1)**2
    A=np.zeros((dim,dim),dtype=np.int64)
    r=0
    for e,(i,j) in enumerate(edges):
        for a,b in ((i,j),(j,i)):
            x=(P[b][0]-P[a][0])%p
            y=(P[b][1]-P[a][1])%p
            assert x
            for h in range(N-1):
                if a==i:
                    A[r,e*N+h]=1
                else:
                    for q in range(h,N):
                        A[r,e*N+q]=(-1)**(h+1)*comb(q,h)
                start=N*G+a*comb(N-1,2)+comb(h,2)
                for t in range(h):
                    A[r,start+t]= -x*(y-u[a]*x)*pow(x,h-1-t,p)*pow(y,t,p)%p
                r+=1
    assert r==dim and rank(A)==dim
    return dim

def jac_rank(lines,k):
    # Direct test of AR(f)_{d-k-1}=0, without any local interpolation.
    f={(0,0):1}
    for line in lines:
        g=Counter()
        for (i,j),v in f.items():
            for a,(di,dj) in zip(line,((1,0),(0,1),(0,0))):
                g[i+di,j+dj]+=v*a
        f={ij:v%p for ij,v in g.items()}
    d=len(lines)
    m=d-k-1
    mon=lambda q:[(i,j) for i in range(q+1) for j in range(q+1-i)]
    source=mon(m)
    target={ij:t for t,ij in enumerate(mon(m+d-1))}
    A=np.zeros((len(target),3*len(source)),dtype=np.int64)
    for (i,j),v in f.items():
        for axis,(di,dj,h) in enumerate(((1,0,i),(0,1,j),(0,0,d-i-j))):
            if h:
                for t,(a,b) in enumerate(source):
                    A[target[i-di+a,j-dj+b],axis*len(source)+t]=v*h
    assert rank(A)==A.shape[1]
    return A.shape[1]

def incidences(lines,k,expected):
    assert len(set(lines))==len(lines)
    C=Counter(cross(L,M) for L,M in combinations(lines,2))
    assert {P:v for P,v in C.items() if v>1}=={canonical(P):comb(v,2) for P,v in expected.items()}
    assert sum(comb(v-1,2) for v in expected.values())==(k-2)*(len(lines)-k)

for k in range(5,13):
    N=k-2
    a=[rnd() for _ in range(N)]
    b=[rnd() for _ in range(N)]
    initial=[(a[i],b[i],1) for i in range(N)]+[(1,0,0),(0,1,0)]
    expected={P:N+1 for P in initial}
    lines=[cross(P,Q) for P,Q in combinations(initial,2)]
    incidences(lines,k,expected)
    jets=[]
    jacs=[]
    if N<=8: jets.append(jet_rank(initial[:N],[0]*N))
    if k<=8: jacs.append((len(lines),jac_rank(lines,k)))
    rounds=2 if k<=11 else 1
    for turn in range(rounds):
        u=[rnd() for _ in range(N)]
        for i in range(N):
            expected[(a[i],b[i],1)]+=1
            lines.append(canonical((u[i],-1,b[i]-u[i]*a[i])))
        for s in range(1,N):
            Q=[(a[(i+s)%N],b[i]+u[i]*(a[(i+s)%N]-a[i]),1) for i in range(N)]
            for P in Q:
                assert P not in expected
                expected[P]=N+1
            lines.extend(cross(P,R) for P,R in combinations(Q,2))
            if N<=8: jets.append(jet_rank(Q,u))
            if k<=6 and turn==0 and s==1: jacs.append((len(lines),jac_rank(lines,k)))
        b=[Q[(i+1)%N][1] for i in range(N)]
        incidences(lines,k,expected)
    print(f'k={k} rounds={rounds} d={len(lines)} incidence=OK local_ranks={jets} Jacobian(d,rank)={jacs}',flush=True)

def graph_checks():
    global p
    for h in range(2,12):
        prime=next(a for a in range(h+1,2*h+2) if all(a%b for b in range(2,isqrt(a)+1)))
        q=prime*(1+h%2)
        p=next(a for a in range(1+q*1000,1+q*3000,q) if all(a%b for b in range(2,isqrt(a)+1)))
        w=next(b for b in range(2,p) if pow(b,q,p)==1 and all(pow(b,j,p)!=1 for j in range(1,q)))
        D=[(1+h%2)*j for j in range(1,h//2+1)]+([q//2] if h%2 else [])
        W=[pow(w,j,p) for j in D]
        # Independently check every value of b in the polynomial system.
        for b in range(q):
            rows=[]
            for z in W:
                for a in range(h+1):
                    if z==p-1 and (b-a)%2==0: continue
                    rows.append([pow(a,i,p)*(pow(z,j,p)-pow(z,b-a-j,p)) for i in range(h) for j in range(h-i)])
            A=np.array(rows,dtype=np.int64)
            assert A.shape==(comb(h+1,2),comb(h+1,2))
            assert rank(A)==A.shape[1]
        G=list((i,j) for i,j in combinations(range(q),2) if (j-i) in D or q-(j-i) in D)
        points=[(pow(w,i,p),pow(w,-i,p),1) for i in range(q)]
        dim=jet_rank(points,[0]*q,h+1,G) if h<=7 else 'skipped'
        print(f'cyclic h={h} prime={prime} q={q} reduction={p} P=all-{q}-OK local_rank={dim}',flush=True)
graph_checks()

def forest_check():
    # Test only the incidence part, independently of the prime graph.
    # All 16 available edges of the auxiliary graph over F_2 are used.
    pts=[(rnd(),rnd(),1) for _ in range(32)]
    Z=[]
    for i in range(16):
        r,s=divmod(i,4)
        x,y=divmod(r,2)
        v,t=divmod(s,2)
        l=(x*v-y)%2
        z=(x*x*v-t)%2
        a,b=4*x+2*y+z,8+4*v+2*l+t
        Z.append(cross(cross(pts[a],pts[b]),cross(pts[16+a],pts[16+b])))
    lines=[cross(U,V) for U,V in combinations(pts,2)]+[cross(U,V) for U,V in combinations(Z,2)]
    assert len(set(lines))==len(lines)
    C=Counter(cross(L,M) for L,M in combinations(lines,2))
    expected={canonical(P):comb(31,2) for P in pts}
    expected.update({P:comb(17,2) for P in Z})
    assert {P:v for P,v in C.items() if v>1}==expected
    print('Wenger F_2: 32 original + 16 marked points, 616 lines, all incidences OK')
forest_check()

