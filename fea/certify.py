
from dataclasses import dataclass
from functools import lru_cache
from .exact import *

@dataclass(frozen=True)
class Mode:
    name:str; A:tuple; B:tuple; W:Poly
    @classmethod
    def make(cls,name,A,B,W):
        A,B=mat(A),mat(B);n=W.dim
        if len(A)!=n or any(len(a)!=n for a in A) or len(B)!=n or not B[0] or any(len(b)!=len(B[0]) for b in B):raise ValueError('mode dimensions')
        return cls(name,A,B,W)
    def successor(self,x,u):return self.W.shifted(vadd(mv(self.A,x),mv(self.B,u)))
    def export(self):return {'name':self.name,'A':[list(map(str,a)) for a in self.A],'B':[list(map(str,a)) for a in self.B],'W':self.W.export()}

@lru_cache(maxsize=1024)
def validate_poly(P):
    for a in eye(P.dim)+tuple(tuple(-v for v in a) for a in eye(P.dim)):
        if P.support(a).status!='OPTIMAL':raise ValueError('expected nonempty compact rational polytope')

@dataclass(frozen=True)
class System:
    modes:tuple; X0:Poly; X:Poly; U:Poly
    def __post_init__(self):
        if not self.modes or len({m.name for m in self.modes})!=len(self.modes):raise ValueError('nonempty unique mode family')
        if self.X0.dim!=self.X.dim or any(m.W.dim!=self.X.dim or len(m.B[0])!=self.U.dim for m in self.modes):raise ValueError('system dimensions')
        for p in (self.X0,self.X,self.U)+tuple(m.W for m in self.modes):validate_poly(p)
        if not subset(self.X0,self.X):raise ValueError('X0 must be a subset of X')
    @property
    def byname(self):return {m.name:m for m in self.modes}
    def export(self):return {'modes':[m.export() for m in self.modes],'X0':self.X0.export(),'X':self.X.export(),'U':self.U.export()}
    @classmethod
    def load(cls,o):return cls(tuple(Mode.make(m['name'],m['A'],m['B'],Poly.load(m['W'])) for m in o['modes']),*(Poly.load(o[k]) for k in ('X0','X','U')))

class Domain:
    
    def __init__(self,blocks,extra=(),rhs=()):
        self.blocks=tuple(blocks); self.dim=sum(p.dim for p in blocks); self.slices=[]; self.A=[]; self.b=[];k=0
        for P in blocks:
            self.slices.append(slice(k,k+P.dim)); self.A.extend((Q(0),)*k+a+(Q(0),)*(self.dim-k-P.dim) for a in P.A);self.b.extend(P.b);k+=P.dim
        self.extra=tuple(extra);self.rhs=tuple(rhs);self.A=tuple(self.A)+self.extra;self.b=tuple(self.b)+self.rhs
        self.product=True
        for a,b in zip(self.extra,self.rhs):
            r=self.product_support(a)
            if r.status!='OPTIMAL' or r.value>b:self.product=False;break
    def product_support(self,c):
        rs=[P.support(tuple(c[s])) for P,s in zip(self.blocks,self.slices)]
        if any(r.status!='OPTIMAL' for r in rs):return LPResult('UNRESOLVED')
        return LPResult('OPTIMAL',tuple(z for r in rs for z in r.x),tuple(z for r in rs for z in r.dual)+(Q(0),)*len(self.extra),sum((r.value for r in rs),Q(0)),'exact separable support')
    def support(self,c):
        c=vec(c)
        r=self.product_support(c) if self.product else solve(self.A,self.b,c)
        if r.status in ('OPTIMAL','INFEASIBLE') and not check(self.A,self.b,c,r):raise ArithmeticError('domain witness failed')
        return r
    def feasible(self):return self.support((Q(0),)*self.dim)

def row_map(a,M):return tuple(dot(a,b) for b in transpose(M))
def padmap(M,dim,start):return tuple((Q(0),)*start+row+(Q(0),)*(dim-start-len(row)) for row in M)
def addmat(*Ms):return tuple(tuple(sum(z,Q(0)) for z in zip(*rows)) for rows in zip(*Ms))

@lru_cache(maxsize=512)
def prefix(sys,i,t,explicit=False):
    """x_t safe, outgoing u_t,w_t free. x_{t+1} is eliminated, never clipped."""
    if t<0:raise ValueError('t>=0')
    n,m=sys.X.dim,sys.U.dim
    if not explicit:
        blocks=[sys.X0]+[z for _ in range(t+1) for z in (sys.U,i.W)]
        N=sum(p.dim for p in blocks);xm=padmap(eye(n),N,0);extra=[];rhs=[]
        for s in range(t+1):
            extra.extend(row_map(a,xm) for a in sys.X.A);rhs.extend(sys.X.b)
            um=padmap(eye(m),N,n+s*(m+n));wm=padmap(eye(n),N,n+s*(m+n)+m)
            if s<t:xm=addmat(mm(i.A,xm),mm(i.B,um),wm)
        return Domain(blocks,extra,rhs),xm,um,wm
    # Explicit state predecessor variables, affine dynamics represented as paired rows.
    blocks=[sys.X0]+[sys.X]*t+[z for _ in range(t+1) for z in (sys.U,i.W)]
    N=sum(p.dim for p in blocks);extra=[];rhs=[]
    for s in range(t+1):
        xm=padmap(eye(n),N,s*n);um=padmap(eye(m),N,(t+1)*n+s*(m+n));wm=padmap(eye(n),N,(t+1)*n+s*(m+n)+m)
        if s<t:
            nxt=padmap(eye(n),N,(s+1)*n);eq=sub(nxt,addmat(mm(i.A,xm),mm(i.B,um),wm))
            extra.extend(eq);extra.extend(tuple(-v for v in a) for a in eq);rhs.extend([Q(0)]*(2*n))
    return Domain(blocks,extra,rhs),xm,um,wm

def obligation(dom,c,b,kind):
    r=dom.support(c)
    status='PASS' if r.status=='INFEASIBLE' or (r.status=='OPTIMAL' and r.value<=b) else ('POSITIVE' if r.status=='OPTIMAL' else 'UNRESOLVED')
    return {'kind':kind,'status':status,'margin':None if r.value is None else str(r.value-b),'rhs':str(b),'objective':list(map(str,c)),'certificate':r.export(),'domain':{'A':[list(map(str,a)) for a in dom.A],'b':list(map(str,dom.b))}}

def residual_map(i,j,xm,um,wm):return addmat(mm(sub(i.A,j.A),xm),mm(sub(i.B,j.B),um),wm)

def finite(sys,i,j,H,explicit=False,stop_on_failure=False):
    if type(H)!=int or H<1:raise ValueError('positive integer horizon required')
    rows=[]
    for t in range(H):
        dom,xm,um,wm=prefix(sys,i,t,explicit);D=residual_map(i,j,xm,um,wm)
        for r,(a,b) in enumerate(zip(j.W.A,j.W.b)):
            z=obligation(dom,row_map(a,D),b,'finite');z.update(t=t,facet=r);rows.append(z)
            if stop_on_failure and z['status']!='PASS':return ('R' if z['status']=='POSITIVE' else 'U'),rows
    status='R' if any(r['status']=='POSITIVE' for r in rows) else ('U' if any(r['status']=='UNRESOLVED' for r in rows) else 'PASS')
    return status,rows

def counterhistory(sys,i,j,states0,controls,disturbances):
    x=vec(states0)
    if not sys.X0.contains(x) or not sys.X.contains(x) or not controls or len(controls)!=len(disturbances):return False
    for u,w in zip(controls,disturbances):
        u,w=vec(u),vec(w)
        if not sys.X.contains(x) or not sys.U.contains(u) or not i.W.contains(w):return False
        y=vadd(mv(i.A,x),mv(i.B,u),w);r=tuple(a-b for a,b in zip(y,vadd(mv(j.A,x),mv(j.B,u))))
        if not j.W.contains(r):return True
        x=y
    return False

def guard(sys,i,j,C,terminal_H=None):
    validate_poly(C)
    n,m=sys.X.dim,sys.U.dim;N=2*n+m;xm=padmap(eye(n),N,0);um=padmap(eye(m),N,n);wm=padmap(eye(n),N,n+m)
    dom=Domain([C,sys.U,i.W]);ym=addmat(mm(i.A,xm),mm(i.B,um),wm)
    rows=[]
    if terminal_H is None:
        P=Domain([sys.X0]);rows.extend(obligation(P,a,b,'initial_capture') for a,b in zip(C.A,C.b))
    else:
        P,xt,_,_=prefix(sys,i,terminal_H);rows.extend(obligation(P,row_map(a,xt),b,'terminal_capture') for a,b in zip(C.A,C.b))
    P=Domain([C]);rows.extend(obligation(P,a,b,'guard_inside_X') for a,b in zip(sys.X.A,sys.X.b))
    full=[obligation(dom,row_map(a,ym),b,'full_closure') for a,b in zip(C.A,C.b)]
    if all(r['status']=='PASS' for r in full):rows.extend(full)
    else:
        sd=Domain([C,sys.U,i.W],[row_map(a,ym) for a in sys.X.A],sys.X.b)
        rows.extend(obligation(sd,row_map(a,ym),b,'safe_closure') for a,b in zip(C.A,C.b))
    D=residual_map(i,j,xm,um,wm);rows.extend(obligation(dom,row_map(a,D),b,'residual') for a,b in zip(j.W.A,j.W.b))
    return all(r['status']=='PASS' for r in rows),rows

def box_lp_data(sys,sources):
    """Exact B10 coefficient construction from fixed rational polyhedral data."""
    n=sys.X.dim; A=[];b=[];e=eye(n)
    for k in range(n):
        a=e[k];an=tuple(-v for v in a);r0=max(sys.X0.support(a).value,sys.X0.support(an).value)
        A.append(an);b.append(-r0)
        for i in sources:
            p=i.B[k];w=e[k];pn=tuple(-z for z in p)
            beta=max(sys.U.support(p).value+i.W.support(w).value,sys.U.support(pn).value+i.W.support(an).value)
            A.append(tuple(abs(v)-a[l] for l,v in enumerate(i.A[k])));b.append(-beta)
    A.extend(tuple(abs(v) for v in a) for a in sys.X.A);b.extend(sys.X.b)
    return tuple(A),tuple(b),(-Q(1),)*n

def generate_box(sys,sources):
    A,b,c=box_lp_data(sys,sources);r=solve(A,b,c);z=r.export()
    z.update(A=[list(map(str,a)) for a in A],b=list(map(str,b)),objective=list(map(str,c)))
    return (Poly.sym(r.x) if r.status=='OPTIMAL' else None),z

def residual_possible(sys,i,j,C):
    """Cheap exact necessary check for a direct/terminal candidate. A failed
    check rejects this candidate only, never the pair. Accepted candidates
    still receive the complete guard certificate."""
    DA,DB=sub(i.A,j.A),sub(i.B,j.B)
    for a,b in zip(j.W.A,j.W.b):
        r=(C.support(row_map(a,DA)),sys.U.support(row_map(a,DB)),i.W.support(a))
        if any(z.status!='OPTIMAL' for z in r) or sum((z.value for z in r),Q(0))>b:return False
    return True

def verify_pair(sys,i,j,H,initial=(),terminal=()):
    if type(H)!=int or H<1:raise ValueError('positive integer horizon required')
    for C in initial:
        if not residual_possible(sys,i,j,C):continue
        ok,rows=guard(sys,i,j,C)
        if ok:return {'status':'D','H':H,'guard':C.export(),'evidence':rows}
    status,rows=finite(sys,i,j,H,stop_on_failure=True)
    if status!='PASS':return {'status':status,'H':H,'finite':rows}
    dom,*_=prefix(sys,i,H);f=dom.feasible()
    if f.status=='INFEASIBLE':return {'status':'E','H':H,'finite':rows,'terminal_feasibility':f.export()}
    if f.status!='OPTIMAL':return {'status':'U','H':H,'finite':rows,'terminal_feasibility':f.export()}
    for C in terminal:
        if not residual_possible(sys,i,j,C):continue
        ok,tail=guard(sys,i,j,C,H)
        if ok:return {'status':'T','H':H,'finite':rows,'guard':C.export(),'terminal_feasibility':f.export(),'evidence':tail}
    return {'status':'U','H':H,'finite':rows,'terminal_feasibility':f.export()}

ACCEPT={'D','T','E'}
def select(names,ledger):
    names=tuple(names);R=set(names)
    for i in names:
        Rp=R-{i}
        if Rp and all(any(ledger.get((k,j),{}).get('status') in ACCEPT for j in Rp) for k in set(names)-Rp):R=Rp
    rho={k:next(j for j in names if j in R and ledger.get((k,j),{}).get('status') in ACCEPT) for k in names if k not in R}
    return [j for j in names if j in R],rho

def construct(sys,H=2,initial=None,terminal=None,auto=True,common=False):
    initial=initial or {};terminal=terminal or {};gen={};cand={}
    if auto and common:
        C,cert=generate_box(sys,sys.modes);gen['common']=cert
        for i in sys.modes:cand[i.name]=[C] if C else []
    elif auto:
        for i in sys.modes:
            C,cert=generate_box(sys,(i,));gen[i.name]=cert;cand[i.name]=[C] if C else []
    ledger={}
    for i in sys.modes:
        for j in sys.modes:
            if i.name==j.name:continue
            h=H if isinstance(H,int) else H[i.name,j.name]
            if type(h)!=int or h<1:raise ValueError('positive integer horizon required')
            guards=cand.get(i.name,[])+list(initial.get(i.name,[]));tail=list(terminal.get(i.name,[]));z=None
            for C in guards:
                if not residual_possible(sys,i,j,C):continue
                ok,rows=guard(sys,i,j,C)
                if ok:z={'status':'D','H':h,'guard':C.export(),'evidence':rows};break
            if z is None:
                z=verify_pair(sys,i,j,h,(),tail)
            ledger[i.name,j.name]=z
    R,rho=select([m.name for m in sys.modes],ledger)
    out={'system':sys.export(),'R':R,'rho':rho,'q_U':len(R),'generation':gen,'all_ordered_pairs':True,'pairs':[dict(source=i,representative=j,**z) for (i,j),z in ledger.items()]}
    return out

def _verify_upper(sys,cert,c=1):
    """Independently replay all assigned acceptance conditions from the same model data.
    Original retained affine modes have convex nonempty successors, hence Q_c for c>=1."""
    if type(c)!=int or c<1 or cert.get('system')!=sys.export():return False
    R=cert.get('R',[]);rho=cert.get('rho',{});names=set(sys.byname)
    if not R or len(R)!=len(set(R)) or not set(R)<=names or (type(cert.get('q_U')) is not int or cert['q_U']!=len(R)) or set(rho)!=names-set(R):return False
    pairs={(z['source'],z['representative']):z for z in cert.get('pairs',[])}
    if len(pairs)!=len(cert.get('pairs',[])):return False
    for i,j in rho.items():
        z=pairs.get((i,j),{});s=z.get('status')
        if j not in R or s not in ACCEPT:return False
        C=Poly.load(z['guard']) if s in ('D','T') else None
        replay=verify_pair(sys,sys.byname[i],sys.byname[j],z['H'],[C] if s=='D' else [],[C] if s=='T' else [])
        if replay['status']!=s:return False
        if not replay_evidence(sys,sys.byname[i],sys.byname[j],z,replay):return False
    return True


def parse_result(p):
    return LPResult(p['status'],vec(p.get('primal',[])),vec(p.get('dual',[])),None if p.get('value') is None else q(p['value']),p.get('method',''))

def replay_evidence(sys,i,j,z,replay):
    try:
        for key in ('finite','evidence'):
            if key not in replay:continue
            old=z.get(key,[]);new=replay[key]
            if len(old)!=len(new):return False
            for a,b in zip(old,new):
                for field in ('kind','status','margin','rhs','objective','domain','t','facet'):
                    if a.get(field)!=b.get(field):return False
                r=parse_result(a['certificate']);A=mat(a['domain']['A']);v=vec(a['domain']['b']);c=vec(a['objective'])
                if a['status']=='UNRESOLVED':continue
                if not check(A,v,c,r):return False
                if r.status=='INFEASIBLE':
                    if a['status']!='PASS' or a['margin'] is not None:return False
                else:
                    if str(r.value-q(a['rhs']))!=a['margin'] or (r.value<=q(a['rhs']))!=(a['status']=='PASS'):return False
        if 'terminal_feasibility' in replay:
            dom,*_=prefix(sys,i,z['H']);r=parse_result(z['terminal_feasibility'])
            if r.status!=replay['terminal_feasibility']['status']:return False
            if r.status in ('OPTIMAL','INFEASIBLE') and not check(dom.A,dom.b,(Q(0),)*dom.dim,r):return False
        return True
    except (KeyError,ValueError,TypeError,ArithmeticError):return False

def replay_ledger(cert):
    sys=System.load(cert['system']); seen=set()
    for key,z in cert.get('generation',{}).items():
        A,b,c=box_lp_data(sys,sys.modes if key=='common' else (sys.byname[key],))
        if mat(z['A'])!=A or vec(z['b'])!=b or vec(z['objective'])!=c:return False
        r=parse_result(z)
        if r.status not in ('OPTIMAL','INFEASIBLE','UNRESOLVED'):return False
        if r.status in ('OPTIMAL','INFEASIBLE') and not check(A,b,c,r):return False
    for z in cert['pairs']:
        a,b=z['source'],z['representative'];i,j=sys.byname[a],sys.byname[b];s=z['status']
        if a==b or (a,b) in seen:return False
        seen.add((a,b));C=Poly.load(z['guard']) if s in ('D','T') else None
        r=verify_pair(sys,i,j,z['H'],[C] if s=='D' else [],[C] if s=='T' else [])
        if r['status']!=s or not replay_evidence(sys,i,j,z,r):return False
    return verify_upper(sys,cert)


def replay_screening(cert):
    sys=System.load(cert['system']);counts=[0,0];seen=set()
    if sys.export()!=cert['system']:return False
    for z in cert['pairs']:
        i,j=sys.byname[z['source']],sys.byname[z['representative']]
        if i==j or (i.name,j.name) in seen or z['H']!=2:return False
        seen.add((i.name,j.name));_,rows=finite(sys,i,j,z['H'])
        if not replay_evidence(sys,i,j,z,{'finite':rows}):return False
        for k,H in enumerate((1,2)):counts[k]+=all(r['status']=='PASS' for r in rows if r['t']<H)
    return len(seen)==len(sys.modes)*(len(sys.modes)-1) and counts==[cert['accepted_H1'],cert['accepted_H2']]


def verify_upper(sys,cert,c=1):
    try:return _verify_upper(sys,cert,c)
    except (KeyError,TypeError,ValueError,ArithmeticError,AttributeError):return False
