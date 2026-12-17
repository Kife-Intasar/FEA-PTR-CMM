from itertools import combinations,product
from .certify import *

def probe(sys,states,controls,u):
    states=tuple(map(vec,states));controls=tuple(map(vec,controls));u=vec(u)
    if not states or len(states)!=len(controls)+1 or not sys.X0.contains(states[0]) or not all(sys.X.contains(x) for x in states) or not all(sys.U.contains(v) for v in controls+(u,)):raise ValueError('inadmissible history or action')
    compatible=[i for i in sys.modes if all(i.successor(x,v).contains(y) for x,v,y in zip(states,controls,states[1:]))]
    if not compatible:raise ValueError('history incompatible with every fixed mode')
    return {'x':states[-1],'u':u,'states':states,'controls':controls,'posterior':[i.name for i in compatible],'sets':tuple(i.successor(states[-1],u) for i in compatible)}

def components(shapes):
    adj=[set() for _ in shapes]; edges=0
    for i,j in combinations(range(len(shapes)),2):
        if intersects(shapes[i],shapes[j]):adj[i].add(j);adj[j].add(i);edges+=1
    unseen=set(range(len(shapes)));parts=[]
    while unseen:
        seen=set();todo=[min(unseen)]
        while todo:
            j=todo.pop()
            if j in seen:continue
            seen.add(j);todo.extend(adj[j]-seen)
        parts.append(sorted(seen));unseen-=seen
    return len(parts),edges,parts

def difference(A,B):
  
    for P in A:
        if any(subset(P,R) for R in B):continue
        for x in P.vertices():
            if not any(R.contains(x) for R in B):return x
        unique=[]
        for R in B:
            if R not in unique:unique.append(R)
        targets=[R for j,R in enumerate(unique) if not any(j!=k and subset(R,T) and (not subset(T,R) or k<j) for k,T in enumerate(unique))]
        for facets in product(*(tuple(zip(R.A,R.b)) for R in targets)):
            A1=[a+(Q(0),) for a in P.A]+[tuple(-v for v in a)+(Q(1),) for a,b in facets];b1=list(P.b)+[-b for a,b in facets]
            r=solve(A1,b1,(Q(0),)*P.dim+(Q(1),))
            if r.status=='INFEASIBLE':continue
            if r.status!='OPTIMAL':raise ArithmeticError('set distinctness unresolved')
            if r.value>0:
                x=r.x[:-1]
                if not P.contains(x) or any(R.contains(x) for R in B):raise ArithmeticError('invalid distinctness witness')
                return x
    return None

def distinct(A,B):
    x=difference(A,B)
    if x is not None:return {'side':'left','point':list(map(str,x))}
    x=difference(B,A)
    return None if x is None else {'side':'right','point':list(map(str,x))}

def bound(sys,probes,upper,c=1):
    if type(c)!=int or c<1:raise ValueError('positive integer component budget')
    if not verify_upper(sys,upper,c):return {'status':'UPPER_UNVERIFIED'}
    lc=lh=1;rows=[];groups={};witnesses=[]
    for states,controls,u in probes:
        try:p=probe(sys,states,controls,u)
        except ValueError as e:rows.append({'status':'UNRESOLVED','reason':str(e)});continue
        try:
            k,edges,parts=components(p['sets']);lc=max(lc,(k+c-1)//c)
        except ArithmeticError:k=edges=None
        groups.setdefault((p['x'],p['u']),[]).append(p)
        rows.append({'status':'VERIFIED','x':list(map(str,p['x'])),'u':list(map(str,p['u'])),'states':[list(map(str,x)) for x in p['states']],'controls':[list(map(str,x)) for x in p['controls']],'posterior':p['posterior'],'beta0':k,'edges':edges,'sets':[P.export() for P in p['sets']]})
    for (x,u),ps in groups.items():
        representatives=[];proofs=[]
        for p in ps:
            candidate=[];different=True
            for j,R in enumerate(representatives):
                try:w=distinct(p['sets'],R['sets'])
                except ArithmeticError:w=None 
                if w is None:different=False;break
                candidate.append({'previous':j,'new':len(representatives),**w})
            if different:representatives.append(p);proofs.extend(candidate)
        K=len(representatives);lh=max(lh,K.bit_length());witnesses.append({'x':list(map(str,x)),'u':list(map(str,u)),'K_certified':K,'distinctness':proofs})
    L=max(lc,lh);qU=upper['q_U'];status='INCONSISTENT' if L>qU else ('GLOBAL_MINIMUM_CERTIFIED' if L==qU else 'GAP_OPEN')
    return {'status':status,'L_comp':lc,'L_hist':lh,'L':L,'q_U':qU,'c':c,'probes':rows,'history_groups':witnesses}

def identity(sys):return {'system':sys.export(),'R':[m.name for m in sys.modes],'rho':{},'q_U':len(sys.modes),'pairs':[]}


def replay_bound(data):
    try:
        sys=System.load(data['system']);r=bound(sys,data['input_probes'],data['upper'],data['c'])
        return r==data['result']
    except (ValueError,KeyError,TypeError,ArithmeticError):return False
