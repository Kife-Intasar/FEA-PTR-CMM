from collections import Counter
from itertools import permutations, product
from pathlib import Path
import csv,json,platform,sys as pysys
import numpy as np
import scipy
from .fixtures import *
from .history import *
from .mpc import portfolio,summarize
from .finite_state import experiment as finite_state

def write_json(path,o):path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(o,indent=2,default=str)+'\n',encoding='utf-8')
def write_csv(path,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    if not rows:return
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def check_eq(a,b,msg=''):
    if a!=b:raise AssertionError(f'{msg}: actual {a!r}, expected {b!r}')

def upper_from_pairs(sys,pairs,C,H=2):
    records=[dict(source=i.name,representative=j.name,**verify_pair(sys,i,j,H,[C])) for i,j in pairs]
    if not all(z['status'] in ACCEPT for z in records):raise AssertionError('assigned upper failed')
    rho={z['source']:z['representative'] for z in records};R=[m.name for m in sys.modes if m.name not in rho];out={'system':sys.export(),'R':R,'rho':rho,'q_U':len(R),'pairs':records}
    assert verify_upper(sys,out);return out

def screening(sys,out):
    rows=[];ledger=[];counts=[0,0]
    for i,j in permutations(sys.modes,2):
        _,e=finite(sys,i,j,2);ledger.append(dict(source=i.name,representative=j.name,H=2,finite=e));p=[all(z['status']=='PASS' for z in e if z['t']<H) for H in (1,2)]
        for k in range(2):counts[k]+=p[k]
        for z in e:rows.append(dict(source=i.name,representative=j.name,t=z['t'],facet=z['facet'],status=z['status'],exact_margin=z['margin'],method=z['certificate']['method']))
    check_eq(len(rows),1456,'facet obligations');check_eq(counts,[72,12],'finite screen counts');assert all(z['status']!='UNRESOLVED' for z in rows)
    write_csv(out/'exact_facet_screening.csv',rows);write_json(out/'certificates'/'finite_screening.json',{'system':sys.export(),'pairs':ledger,'accepted_H1':counts[0],'accepted_H2':counts[1]});return counts

def direct_margins(sys,C):
    
    n=sys.X.dim;e=eye(n);closure={};res={}
    for i in sys.modes:
        closure[i.name]=tuple(max(C.support(tuple(i.A[k])).value+sys.U.support(i.B[k]).value+i.W.support(e[k]).value,C.support(tuple(-v for v in i.A[k])).value+sys.U.support(tuple(-v for v in i.B[k])).value+i.W.support(tuple(-v for v in e[k])).value)-C.box_bounds[1][k] for k in range(n))
    for i,j in assigned(sys):
        dA=sub(i.A,j.A);dB=sub(i.B,j.B)
        res[i.name]=tuple(max(C.support(dA[k]).value+sys.U.support(dB[k]).value+i.W.support(e[k]).value-j.W.box_bounds[1][k],C.support(tuple(-v for v in dA[k])).value+sys.U.support(tuple(-v for v in dB[k])).value+i.W.support(tuple(-v for v in e[k])).value+j.W.box_bounds[0][k]) for k in range(n))
    return closure,res

def guard_table(sys,out):
    cl,re=direct_margins(sys,C0);rows=[dict(obligation='Representative closure, coordinate 1',margin=str(max(z[0] for k,z in cl.items() if k.startswith('R')))),dict(obligation='Source closure, coordinate 1',margin=str(max(z[0] for k,z in cl.items() if k.startswith('I')))),dict(obligation='All-mode closure, coordinate 2',margin=str(max(z[1] for z in cl.values()))),dict(obligation='Pairwise residual, coordinate 1',margin=str(max(z[0] for z in re.values()))),dict(obligation='Pairwise residual, coordinate 2',margin=str(max(z[1] for z in re.values())))]
    check_eq([r['margin'] for r in rows],['-7/1000','-91/10000','-7/2000','-21/10000','0'],'D3');write_csv(out/'guard_margins.csv',rows)
    C,A,b=envelope(sys);cl,re=direct_margins(sys,C);closure=tuple(max(z[k] for z in cl.values()) for k in range(2));res=tuple(max(z[k] for z in re.values()) for k in range(2))
    check_eq(C.box_bounds[1],vec(['231/400','751/4800']));check_eq(closure,vec(['-283/12000',0]));check_eq(res,vec(['-17/12000',0]))
    edges={}
    for i,j in permutations(sys.modes,2):
        ok,ev=guard(sys,i,j,C)
        if ok:edges[i.name,j.name]={'status':'D','H':2,'guard':C.export(),'evidence':ev}
    R,rho=select([m.name for m in sys.modes],edges);check_eq(len(edges),12);check_eq(set(R),{'R-','R+'})
    write_json(out/'automatic_envelope.json',{'d':C.box_bounds[1],'Abar':A,'bbar':b,'closure_margins':closure,'residual_margins':res,'direct_pairs':len(edges),'R':R,'rho':rho})
    
    counter=[];x=vec([1,1]);u=vec([0,0]);w=vec(['1/200',0]);
    for i,j in assigned(sys):
        r=vadd(mv(sub(i.A,j.A),x),mv(sub(i.B,j.B),u),w);margin=r[0]-j.W.box_bounds[1][0];assert margin>=Q(17,1000) and sys.X.contains(x) and not C0.contains(x) and sys.U.contains(u) and i.W.contains(w) and not j.W.contains(r);counter.append(dict(source=i.name,representative=j.name,x='(1,1)',u='(0,0)',w='(1/200,0)',residual_x1=str(r[0]),margin=str(margin)))
    write_csv(out/'whole_X_counterwitnesses.csv',counter)
    for i in sys.modes:
        P=i.successor(vec([0,0]),vec(['1/10',0]));lo,hi=P.box_bounds;assert (lo[0]>=Q(1,20) or hi[0]<=-Q(1,20)) and lo[1]>=0 and subset(P,C0)
    assert all(max(v)<=0 for v in direct_margins(sys,C0)[0].values())
    return rows

def strictness(out):
    data=[]
    for e in (Q(1,10000),Q(1,1000)):
        s,C=viable(e);i,j=s.modes;z=verify_pair(s,i,j,2,(),[C]);check_eq(z['status'],'T');check_eq(len(z['finite']),8)
        x0=vec([1,0]);u0=vec([-1,-1]);zero=vec([0,0]);x1=vadd(mv(i.A,x0),mv(i.B,u0));x2=mv(i.A,x1);p=vec(['9/10',0]);y=vadd(mv(i.A,p),mv(i.B,vec([-1,1])));assert x1==vec(['9/10','9/10']) and x2==zero and y==vec(['4/5',1]) and s.X.contains(y)
        residual=mv(sub(i.A,j.A),y);gap=residual[0]-j.W.box_bounds[1][0];check_eq(gap,Q(1,400)-Q(41,40)*e);assert gap>0
        G=Poly.sym(['1/10']*2)
        for m in s.modes:
            P=m.successor(x0,u0);assert subset(P,s.X)
            for k,a in enumerate(G.A):
                assert P.support(row_map(a,m.A)).value+m.W.support(a).value<=G.b[k]
                assert G.support(row_map(a,mm(m.A,m.A))).value+m.W.support(row_map(a,m.A)).value+m.W.support(a).value<=G.b[k]
            for a,b in zip(s.X.A,s.X.b):assert G.support(row_map(a,m.A)).value+m.W.support(a).value<=b
  
        P1=Poly.box([Q(9,10)-e]*2,[1,1]);P2=hull2(vadd(mv(i.A,p),mv(i.B,u),w) for p,u,w in product(P1.vertices(),s.U.vertices(),i.W.vertices()))
        row={'epsilon':str(e),'gap':str(gap),'residual_at_y':str(residual[0]),'Wj_upper':str(j.W.box_bounds[1][0]),'finite_facets':len(z['finite']),'terminal_status':z['status'],'terminal_guard_vertices':[list(map(str,v)) for v in hull2(C.vertices())],'safe_terminal_vertices':[list(map(str,v)) for v in P2],'forced_z':list(map(str,p)),'forced_y':list(map(str,y)),'x0':list(map(str,x0)),'x1':list(map(str,x1)),'x2':list(map(str,x2)),'robust_reach_continue':True}
        data.append(row);write_json(out/'certificates'/f'strictness_{e.denominator}.json',{'system':s.export(),'source':i.name,'representative':j.name,'certificate':z})
    check_eq([r['gap'] for r in data],['959/400000','59/40000']);write_json(out/'strictness.json',data);return data

def exit_experiments(out):
    rows=[]
    for H in (1,2,3,5,10):
        s=first_exit(H);i,j=s.modes;d=Q(2,2*H+1);x=[(k*d,k*d) for k in range(H+2)];u=s.U.box_bounds[0];w=(Q(0),Q(0))
        assert all(s.X.contains(p) for p in x[:-1]) and not s.X.contains(x[-1]);assert all(vadd(mv(i.A,p),mv(i.B,u),w)==z for p,z in zip(x,x[1:]))
        a,ev=finite(s,i,j,H);b,ev2=finite(s,i,j,H+1);check_eq((a,b),('PASS','R'));margin=max(q(z['margin']) for z in ev2 if z['status']=='POSITIVE');check_eq(margin,Q(1,2*H+1))
        assert counterhistory(s,i,j,x[0],[u]*(H+1),[w]*(H+1));rows.append(dict(H=H,pass_through_H=a,at_H_plus_1=b,first_exit_time=H+1,exact_violation=str(margin)))
    write_csv(out/'first_exit_witnesses.csv',rows);return rows

def sensitivity(out):
    rows=[]
    for k in range(41):
        s=principal(Q(k,20));cl,loc=direct_margins(s,C0);_,glob=direct_margins(s,s.X);valid=all(max(v)<=0 for v in cl.values());l=sum(max(z)<=0 for z in loc.values());g=sum(max(z)<=0 for z in glob.values())
        rows.append(dict(k=k,theta=str(Q(k,20)),local=l,global_all_X=g,guard_valid=valid,certified=l if valid else 0))
    check_eq(sum(r['guard_valid'] for r in rows),28);check_eq(sum(r['guard_valid'] and r['local']>r['global_all_X'] for r in rows),20);check_eq(sum(r['certified']==12 for r in rows),22);write_csv(out/'perturbation_data.csv',rows);return rows

def structural(sys,cert,out):
    rows=[];p=probe(sys,[[0,0]],[],['1/10',0]);k,edges,_=components(p['sets']);check_eq((k,edges),(2,42));assert len(p['sets'])==14
    reps=[sys.byname[n].successor([Q(0)]*2,vec(['1/10',0])) for n in ('R-','R+')];left,right=reps
    check_eq(left.box_bounds,(vec(['-13/100','1/200']),vec(['-7/100','3/200'])));check_eq(right.box_bounds,(vec(['7/100','1/200']),vec(['13/100','3/200'])))
    assert all(any(subset(P,R) for R in reps) for P in p['sets']);names=p['posterior'];ends=[(left.box_bounds[0][0],Q(1,100)),(right.box_bounds[1][0],Q(1,100))];masks=[sum((1<<j) for j,P in enumerate(p['sets']) if P.contains(x)) for x in ends];assert all(m.bit_count()==1 for m in masks)
    win=[];subset_count=0;subset_rows=[]
    for mask in range(1,1<<len(names)):
        passes=all(mask&m for m in masks);subset_count+=passes
        if passes and mask.bit_count()==2:win.append([names[j] for j in range(len(names)) if mask>>j&1])
        subset_rows.append(dict(mask=mask,size=mask.bit_count(),exact_successor_equality=bool(passes)))
    check_eq(win,[['R-','R+']]);check_eq(len(subset_rows),16383);write_csv(out/'subset_audit.csv',subset_rows)
    for t in range(-10,11):
        p1=probe(sys,[[0,0]],[],[Q(t,100),0]);k,_,_=components(p1['sets']);gap=max(Q(0),Q(2*abs(t)-6,100));rows.append(dict(k=t,u1=str(Q(t,100)),components=k,separation=str(gap),sharp_connected_outer_penalty=str(gap/2)))
    check_eq(Counter(r['components'] for r in rows),{1:7,2:14});write_csv(out/'action_geometry.csv',rows)
    principal_bound=bound(sys,[([[0,0]],[],['1/10',0])],cert,1);check_eq(principal_bound['L'],2);check_eq(principal_bound['status'],'GLOBAL_MINIMUM_CERTIFIED')
  
    sc=scalar_history();ps=[([[0],['3/2'],[0]],[[1],[0]],[1]),([[0],['-3/2'],[0]],[[1],[0]],[1])];scalar=[]
    for c in (1,2,3,7,100,10**20):
        b=bound(sc,ps,identity(sc),c);check_eq((b['L_comp'],b['L_hist'],b['L'],b['q_U'],b['status']),(1,2,2,2,'GLOBAL_MINIMUM_CERTIFIED'));scalar.append(b)

    late=later_family();rep=[late.byname['-0'],late.byname['+0']];assert all(m.B==rep[0].B and subset(m.W,rep[0].W) for m in late.modes) and rep[0].W==rep[1].W
    pairs=[(m,late.byname[m.name[0]+'0']) for m in late.modes if m.name[-1]!='0'];uc=upper_from_pairs(late,pairs,late.X)
    pb=bound(late,[([[0,0]],[],['1/4',0]),([[0,0],['1/4','1/32']],[['1/4',0]],[0,0])],uc,1);check_eq([z['beta0'] for z in pb['probes']],[1,2]);check_eq(pb['status'],'GLOBAL_MINIMUM_CERTIFIED')
    G=Poly.box(['1/8','-1/8'],['3/8','1/8']);u0=vec(['1/4',0]);zero=vec([0,0]);assert all(subset(m.successor(zero,u0),G) for m in late.modes)
    for m in late.modes:
        for a,b in zip(late.X.A,late.X.b):assert late.X.support(row_map(a,m.A)).value+m.W.support(a).value<=b

    th=three_family();assert all(m.B==th.byname['b'].B and subset(m.W,th.byname['b'].W) for m in th.modes)
    a=['1/4','1/32'];hs=[([[0,0],[0,0],a],[[0,0],['1/4',0]],[0,0]),([[0,0],[0,'1/5'],a],[['-8/315','64/315'],['307/1260','-31/630']],[0,0]),([[0,0],['1/4','5/16']],[['1/4','1/4']],[0,0])]
    tb=bound(th,hs,identity(th),1);check_eq([z['beta0'] for z in tb['probes']],[1,2,3]);check_eq([z['posterior'] for z in tb['probes']],[['-','+','b'],['-','+'],['-','+','b']]);check_eq(tb['L'],3)
    G=Poly.box(['1/32','7/32'],['17/32','11/32']);u0=vec(['1/4','1/4']);assert all(subset(m.successor(zero,u0),G) for m in th.modes)
    for m in th.modes:
        if m.name=='b':
      
            C=Poly.sym(['15/16','1/16']);D2=Poly.sym(['3/8','1/16'])
            for P,R in ((G,C),(C,D2),(D2,D2)):
                for a,b in zip(R.A,R.b):assert P.support(row_map(a,m.A)).value+m.W.support(a).value<=b
        else:
            for a,b in zip(th.X.A,th.X.b):assert th.X.support(row_map(a,m.A)).value+m.W.support(a).value<=b

    x=vec(['1/5','2/5','1/10']);u=vec(['1/3','1/7']);center=(x[0]*x[1]+u[0]*u[1],x[1]**2+u[1],x[2]+x[0]*x[2]+u[0]**2);W=Poly.sym(['1/10']*3);sets=[W.shifted((center[0]+c,center[1],center[2])) for c in (0,3,6)];check_eq(components(sets)[0],3)
    nonlinear={'center_without_offset':center,'offsets':[0,3,6],'component_lower':3,'identity_upper':3,'q_min_Q1':3,'scope':'explicit nonlinear C10 fixture; identity upper, no generic nonlinear synthesis'}
    gap=right.box_bounds[0][0]-left.box_bounds[1][0];check_eq(gap/2,Q(7,100))
    outdata={'principal':principal_bound,'scalar':scalar,'scalar_all_c_argument':'Each interval contains 0 for every |u|<=1; the verified same-state pair has K=2; identity upper 2 for all integer c>=1.', 'Proposition_4_3':pb,'Proposition_4_6':tb,'nonlinear':nonlinear,'subset_count':len(subset_rows),'passing_subsets':subset_count,'unique_two_subset':win,'action_counts':dict(Counter(r['components'] for r in rows)),'sharp_cost_gap':str(gap/2),'rectangles':[P.export() for P in reps]}
    write_json(out/'structural.json',outdata);write_json(out/'certificates'/'prop43_upper.json',uc)
    for name,s,probes,upper,c,result in [
        ('principal_minimum',sys,[([[0,0]],[],['1/10',0])],cert,1,principal_bound),
        ('scalar_minimum',sc,ps,identity(sc),1,scalar[0]),
        ('prop43_minimum',late,[([[0,0]],[],['1/4',0]),([[0,0],['1/4','1/32']],[['1/4',0]],[0,0])],uc,1,pb),
        ('prop46_minimum',th,hs,identity(th),1,tb)]:
        write_json(out/'certificates'/f'{name}.json',{'system':s.export(),'input_probes':probes,'upper':upper,'c':c,'result':result})
    return outdata

def auxiliary(out):
    D=[set(j for j in range(3) if mask>>j&1) for mask in range(8)]
    count=0
    for a,b in product(D,D):
        assert ((a&b)==a)==a.issubset(b);count+=1
    S=System(tuple(Mode.make(n,[[0]],[[0]],Poly.point([0])) for n in ('1','2')),Poly.point([0]),Poly.sym([1]),Poly.point([0]));z=construct(S);assert z['q_U']==1 and verify_upper(S,z)
    original_decisions={'1'}&{'2'};retained_decisions={z['R'][0]};assert not original_decisions and retained_decisions
    S=System((Mode.make('i',[[0,0],[1,0]],[[0],[0]],Poly.point([0,0])),Mode.make('j',[[0,1],[1,0]],[[0],[0]],Poly.point([0,0]))),Poly.point([1,0]),Poly.sym([1,1]),Poly.point([0]));i,j=S.modes
    assert finite(S,i,j,1)[0]=='PASS' and finite(S,i,j,2)[0]=='R' and verify_pair(S,i,j,1)['status']=='U'
    assert counterhistory(S,i,j,[1,0],[[0],[0]],[[0,0],[0,0]])
    result={'A2_set_algebra_cases':count,'A4_identical_trace_quotient':1,'original_label_robust_decision_count':len(original_decisions),'retained_label_robust_decision_count':len(retained_decisions),'B4_finite_H1':'PASS','B4_finite_H2':'R','B4_indefinite_without_continuation':'U'}
    write_json(out/'auxiliary_examples.json',result);return result

def d2_audit(sys,out):
    """D.1 within-method LP correctness audit, without wall-clock measurements.
    Exact explicit and condensed formulations must have identical facet optima.
    A verified direct guard logically entails the finite obligations.
    """
    pairs=assigned(sys);summary=[];details=[]
    for H in (2,3):
        n=0;identical=0
        for i,j in pairs:
            sa,ea=finite(sys,i,j,H,True);sb,eb=finite(sys,i,j,H,False)
            check_eq((sa,sb),('PASS','PASS'))
            check_eq([(z['t'],z['facet'],z['margin']) for z in ea],[(z['t'],z['facet'],z['margin']) for z in eb])
            n+=len(ea);identical+=1
            for a,b in zip(ea,eb):
                details.append(dict(source=i.name,representative=j.name,H=H,t=a['t'],facet=a['facet'],
                                    explicit_margin=a['margin'],condensed_margin=b['margin']))
        summary.append(dict(implementation='Condensed LP',H=H,pairs=len(pairs),
                            certified_pairs=identical,finite_facet_obligations=n,
                            obligations_evaluated=n,obligations_entailed_by_guard=0,
                            evidence='Identical exact optima to explicit LP'))
    H=2;n=0;accepted=0
    for i,j in pairs:
        z=verify_pair(sys,i,j,H,[C0]);check_eq(z['status'],'D')
        check_eq(len(z.get('finite',[])),0);n+=H*len(j.W.A);accepted+=1
    summary.append(dict(implementation='Guard-first',H=H,pairs=len(pairs),certified_pairs=accepted,
                        finite_facet_obligations=n,obligations_evaluated=0,
                        obligations_entailed_by_guard=n,evidence='Verified direct guard (Theorem 3.3)'))
    write_csv(out/'D2_exact_facet_data.csv',details)
    return summary


def environment():
    import os
    return {'python':pysys.version,'numpy':np.__version__,'scipy':scipy.__version__,
            'platform':platform.platform(),'solver':'SciPy HiGHS numerical proposals; Fraction-certified LP; rational simplex fallback; numerical HiGHS for MPC',
            'thread_environment':{k:os.environ.get(k) for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS')},
            'mpc_comparison_tolerance':1e-8,'joint_objective_tolerance':1e-9}


def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);data=out/'evidence';data.mkdir(exist_ok=True)
    sys=principal();report={}
    print('C1: all 1,456 exact facet obligations',flush=True)
    report['screen_counts']=screening(sys,data);report['exit']=exit_experiments(data)
    print('C2: automatic construction, certificate replay',flush=True)
    cert=construct(sys,H=2,common=True);check_eq(set(cert['R']),{'R-','R+'});assert replay_ledger(cert)
    write_json(data/'certificates'/'quotient.json',cert)
    report['quotient']={'R':cert['R'],'q_U':cert['q_U'],'status_counts':dict(Counter(z['status'] for z in cert['pairs'])),'generation':cert['generation'],'replay':True}
    guard_table(sys,data)
    local=construct(sys,H=2,common=False);check_eq(set(local['R']),{'R-','R+'});assert verify_upper(sys,local)
    write_json(data/'certificates'/'source_local_quotient.json',local)
    print('C3: strict terminal certificate and 41 perturbations',flush=True)
    report['strictness']=strictness(data);report['perturbations']=sensitivity(data)
    print('C4: both structural bounds, all specific examples',flush=True)
    report['structural']=structural(sys,cert,data);report['auxiliary']=auxiliary(data)
    print('Table 2: original/tightened 60+60 physical-control preservation tasks',flush=True)
    table2=[]
    for label,xb in [('original',(1.,1.)),('tightened',(.075,.020))]:
        rows=portfolio(sys,cert['R'],xb);summary=summarize(rows)
        write_csv(data/f'MPC_{label}_tasks.csv',rows);total=summary[-1]
        check_eq((total['full_cert_matches'],total['common_optimal_first_input']),(60,60))
        if label=='tightened':check_eq(total['active_stage'],48)
        report['MPC_'+label]=summary
        table2.extend(dict(constraints=label,**r) for r in summary)
    write_csv(out/'Table_2.csv',table2)
    print('Table D1: proposed exact stopped-prefix enumeration',flush=True)
    f=finite_state();check_eq(len(f),14)
    d1=[dict(task='Ordered mode pairs',H=H,tests=6,accepted=sum(r['accepted'] for r in f if r['task']=='ordered' and r['H']==H)) for H in (1,2)]
    d1.append(dict(task='Exit sensitive pair',H='1,2',tests=2,accepted=sum(r['accepted'] for r in f if r['task']=='exit_sensitive')))
    for r in d1:r['rejected']=r['tests']-r['accepted']
    check_eq([r['accepted'] for r in d1],[4,1,0]);assert all(r['witness']['first_unsafe_successor'] for r in f if r['task']=='exit_sensitive')
    write_csv(out/'Table_D1.csv',d1);write_json(data/'finite_state_decisions.json',f);report['D1']=d1
    print('Table D2: exact within-method obligation audit (no timings)',flush=True)
    report['D2']=d2_audit(sys,data);write_csv(out/'Table_D2.csv',report['D2'])
    write_json(data/'environment.json',environment());write_json(data/'report.json',report)
    return report
