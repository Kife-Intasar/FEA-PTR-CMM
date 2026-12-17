
from fractions import Fraction as Q
from dataclasses import dataclass
from itertools import combinations, product
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog

def q(x): return x if isinstance(x,Q) else Q(str(x))
def vec(x): return tuple(map(q,x))
def mat(A): return tuple(map(vec,A))
def dot(a,b):
    if len(a)!=len(b): raise ValueError('dot dimension mismatch')
    return sum((x*y for x,y in zip(a,b)),Q(0))
def eye(n): return tuple(tuple(Q(i==j) for j in range(n)) for i in range(n))
def transpose(A): return tuple(zip(*A))
def mm(A,B): return tuple(tuple(dot(a,b) for b in transpose(B)) for a in A)
def mv(A,x): return tuple(dot(a,x) for a in A)
def vadd(*vs): return tuple(sum(z,Q(0)) for z in zip(*vs))
def sub(A,B): return tuple(tuple(a-b for a,b in zip(x,y)) for x,y in zip(A,B))
def gauss(A,b):
    n=len(b); T=[list(r)+[v] for r,v in zip(A,b)]
    for k in range(n):
        p=next((i for i in range(k,n) if T[i][k]),None)
        if p is None: return None
        T[k],T[p]=T[p],T[k]; z=T[k][k]; T[k]=[v/z for v in T[k]]
        for i in range(n):
            if i!=k and T[i][k]:
                z=T[i][k]; T[i]=[a-z*b for a,b in zip(T[i],T[k])]
    return tuple(r[-1] for r in T)

@dataclass(frozen=True)
class LPResult:
    status:str
    x:tuple=()
    dual:tuple=()
    value:Q|None=None
    method:str=''
    def export(self):
        return {'status':self.status,'primal':list(map(str,self.x)), 'dual':list(map(str,self.dual)), 'value':None if self.value is None else str(self.value),'method':self.method}

def check(A,b,c,r):
    if r.status not in ('OPTIMAL','INFEASIBLE'): return False
    if len(r.dual)!=len(b) or any(y<0 for y in r.dual): return False
    aty=tuple(dot(a,r.dual) for a in transpose(A)) if A else (Q(0),)*len(c)
    if r.status=='INFEASIBLE': return aty==(Q(0),)*len(c) and dot(b,r.dual)<0
    return (len(r.x)==len(c) and all(dot(a,r.x)<=v for a,v in zip(A,b)) and aty==c
            and dot(c,r.x)==r.value==dot(b,r.dual))

def _simplex(A,b,c,max_pivots=20000):
    n=len(c); m=len(b); art=[i for i,z in enumerate(b) if z<0]; ai={i:2*n+m+k for k,i in enumerate(art)}
    N=2*n+m+len(art); T=[]; basis=[]
    for i,(a,v) in enumerate(zip(A,b)):
        s=Q(1 if v>=0 else -1); row=[s*x for x in a]+[-s*x for x in a]+[Q(0)]*(m+len(art)); row[2*n+i]=s
        if i in ai: row[ai[i]]=Q(1); basis.append(ai[i])
        else: basis.append(2*n+i)
        T.append(row+[s*v])
    pivots=0
    def pivot(i,j):
        nonlocal pivots
        pivots+=1
        if pivots>max_pivots: raise RuntimeError('exact pivot limit')
        z=T[i][j]; T[i]=[v/z for v in T[i]]; row=T[i]
        for k,r in enumerate(T):
            if k!=i and r[j]:
                z=r[j]; T[k]=[a-z*b for a,b in zip(r,row)]
        basis[i]=j
    def optimize(obj,allowed):
        while True:
            cb=[obj[j] for j in basis]; bs=set(basis)
            entering=next((j for j in allowed if j not in bs and obj[j]>sum((a*r[j] for a,r in zip(cb,T) if a),Q(0))),None)
            if entering is None: return cb
            possible=[i for i,r in enumerate(T) if r[entering]>0]
            if not possible: return None
            leaving=min(possible,key=lambda i:(T[i][-1]/T[i][entering],basis[i])); pivot(leaving,entering)
    def dual(cb): return tuple(sum((z*r[2*n+j] for z,r in zip(cb,T) if z),Q(0)) for j in range(m))
    if art:
        obj=[Q(0)]*(2*n+m)+[Q(-1)]*len(art); cb=optimize(obj,range(N))
        if cb is None: raise RuntimeError('unexpected phase I unboundedness')
        if sum((z*r[-1] for z,r in zip(cb,T)),Q(0))<0:
            return LPResult('INFEASIBLE',dual=dual(cb),method='rational simplex Farkas')
        i=0
        while i<len(basis):
            if basis[i]>=2*n+m:
                j=next((j for j in range(2*n+m) if j not in basis and T[i][j]),None)
                if j is None: T.pop(i);basis.pop(i);continue
                pivot(i,j)
            i+=1
    obj=list(c)+[-v for v in c]+[Q(0)]*(m+len(art)); cb=optimize(obj,range(2*n+m))
    if cb is None: return LPResult('UNBOUNDED',method='rational simplex')
    x=[Q(0)]*(2*n)
    for j,r in zip(basis,T):
        if j<2*n: x[j]=r[-1]
    z=tuple(x[j]-x[n+j] for j in range(n))
    return LPResult('OPTIMAL',z,dual(cb),dot(c,z),'rational simplex')

def solve(A,b,c,accelerate=True):
    A,b,c=mat(A),vec(b),vec(c)
    if len(A)!=len(b) or not c or any(len(a)!=len(c) for a in A): raise ValueError('LP dimensions')
    if accelerate and A:
        try:
            p=linprog(-np.array(c,float),A_ub=np.array(A,float),b_ub=np.array(b,float),bounds=[(None,None)]*len(c),method='highs')
            if p.success:
                for cap in (10**6,10**9,10**12):
                    x=tuple(Q(float(v)).limit_denominator(cap) for v in p.x)
                    y=tuple(Q(float(-v)).limit_denominator(cap) for v in p.ineqlin.marginals)
                    r=LPResult('OPTIMAL',x,y,dot(c,x),'HiGHS proposal, exact primal/dual check')
                    if check(A,b,c,r): return r
        except (ValueError,OverflowError,RuntimeError): pass
    try: r=_simplex(A,b,c)
    except RuntimeError as e: return LPResult('UNRESOLVED',method=str(e))
    if r.status in ('OPTIMAL','INFEASIBLE') and not check(A,b,c,r): raise ArithmeticError('internal exact LP certificate failure')
    return r

@dataclass(frozen=True)
class Poly:
    A:tuple
    b:tuple
    dim:int
    box_bounds:tuple|None=None
    @classmethod
    def make(cls,A,b):
        A,b=mat(A),vec(b)
        if not A or not A[0] or len(A)!=len(b) or any(len(a)!=len(A[0]) for a in A): raise ValueError('polytope dimensions')
        return cls(A,b,len(A[0]))
    @classmethod
    def box(cls,lo,hi):
        lo,hi=vec(lo),vec(hi);n=len(lo)
        if not n or len(hi)!=n or any(a>b for a,b in zip(lo,hi)):raise ValueError('box bounds')
        A=eye(n)+tuple(tuple(-v for v in row) for row in eye(n));return cls(A,hi+tuple(-v for v in lo),n,(lo,hi))
    @classmethod
    def sym(cls,d): return cls.box([-q(v) for v in d],d)
    @classmethod
    def point(cls,x): return cls.box(x,x)
    def contains(self,x):
        x=vec(x);return len(x)==self.dim and all(dot(a,x)<=b for a,b in zip(self.A,self.b))
    @lru_cache(maxsize=16384)
    def support(self,c):
        c=vec(c)
        if len(c)!=self.dim:raise ValueError('support dimension')
        if self.box_bounds is not None:
            lo,hi=self.box_bounds; x=tuple(b if a>=0 else l for a,l,b in zip(c,lo,hi)); y=tuple(max(a,0) for a in c)+tuple(max(-a,0) for a in c)
            return LPResult('OPTIMAL',x,y,dot(c,x),'exact box support')
        return solve(self.A,self.b,c)
    def shifted(self,d):
        d=vec(d)
        if len(d)!=self.dim:raise ValueError('translation dimension')
        if self.box_bounds:return Poly.box(vadd(self.box_bounds[0],d),vadd(self.box_bounds[1],d))
        return Poly(self.A,tuple(b+dot(a,d) for a,b in zip(self.A,self.b)),self.dim)
    def vertices(self):
        if self.box_bounds:return tuple(sorted(set(product(*zip(*self.box_bounds)))))
        out=set()
        for I in combinations(range(len(self.b)),self.dim):
            x=gauss([self.A[i] for i in I],[self.b[i] for i in I])
            if x is not None and self.contains(x):out.add(x)
        return tuple(sorted(out))
    def export(self):return {'A':[list(map(str,a)) for a in self.A],'b':list(map(str,self.b)),'box':None if self.box_bounds is None else [list(map(str,z)) for z in self.box_bounds]}
    @classmethod
    def load(cls,o):return cls.box(*o['box']) if o.get('box') is not None else cls.make(o['A'],o['b'])

def subset(P,R):
    rs=[P.support(a) for a in R.A]
    return all(r.status=='OPTIMAL' and r.value<=b for r,b in zip(rs,R.b))
def intersects(P,R):
    if P.dim!=R.dim:raise ValueError('intersection dimension')
    if P.box_bounds and R.box_bounds:
        l,h=P.box_bounds;L,H=R.box_bounds;return all(max(a,b)<=min(c,d) for a,b,c,d in zip(l,L,h,H))
    r=solve(P.A+R.A,P.b+R.b,(Q(0),)*P.dim)
    if r.status not in ('OPTIMAL','INFEASIBLE'):raise ArithmeticError('intersection unresolved')
    return r.status=='OPTIMAL'
