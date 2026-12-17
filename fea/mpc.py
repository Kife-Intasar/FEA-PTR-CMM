from itertools import product
import numpy as np
from scipy.optimize import linprog
TARGETS=list(product([-.12,-.06,0,.06,.12],[-.02,0,.02]));TOL=1e-8;JOINT_TOL=1e-9

def assemble(modes,N,r,xbar):
    n=4*N+1;c=np.zeros(n);c[2*N:4*N]=.05;c[-1]=1;rows=[];rhs=[];stage=[]
    for k in range(2*N):
        for sign in (-1,1):
            a=np.zeros(n);a[k]=sign;a[2*N+k]=-1;rows.append(a);rhs.append(0.)
    for mo in modes:
        A=np.array(mo.A,float);B=np.array(mo.B,float);w=np.array(mo.W.box_bounds[1],float)
        if not np.allclose(np.array(mo.W.box_bounds[0],float),-w):raise ValueError('D3 requires centered disturbance boxes')
        for t in range(1,N+1):
            G=np.hstack([np.linalg.matrix_power(A,t-1-k)@B for k in range(t)])
            d=sum((np.abs(np.linalg.matrix_power(A,k))@w for k in range(t)),np.zeros(2))
            for sign in (-1,1):
                for k in range(2):
                    a=np.zeros(n);a[:2*t]=sign*G[k];stage.append(len(rows));rows.append(a);rhs.append(xbar[k]-d[k])
                    if t==N:
                        a=a.copy();a[-1]=-1;rows.append(a);rhs.append(sign*r[k]-d[k])
    return c,np.array(rows),np.array(rhs),[(-.1,.1)]*(2*N)+[(0,None)]*(2*N+1),stage

def solve_problem(p):
    c,A,b,bounds,stage=p;res=linprog(c,A_ub=A,b_ub=b,bounds=bounds,method='highs')
    if not res.success:raise RuntimeError(res.message)
    if np.max(A@res.x-b)>TOL:raise ArithmeticError('numerical MPC feasibility')
    return res

def joint(p,a,r,b):
    c,A,d,bounds,_=p;C,B,e,bbounds,_=r;n=len(c);m=len(C)
    M=np.block([[A,np.zeros((len(d),m))],[np.zeros((len(e),n)),B]])
    M=np.vstack([M,np.r_[c,np.zeros(m)],np.r_[np.zeros(n),C]]);rhs=np.r_[d,e,a.fun+JOINT_TOL,b.fun+JOINT_TOL]
    E=np.zeros((2,n+m));E[0,0]=E[1,1]=1;E[0,n]=E[1,n+1]=-1
    z=linprog(np.zeros(n+m),A_ub=M,b_ub=rhs,A_eq=E,b_eq=np.zeros(2),bounds=bounds+bbounds,method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    return 'COMMON' if z.success else ('DISJOINT' if z.status==2 else 'UNRESOLVED')

def portfolio(sys,R,xb=(1.,1.)):
    full=sys.modes;kept=tuple(sys.byname[n] for n in R);out=[]
    for N in range(1,5):
        for r in TARGETS:
            p=assemble(full,N,r,xb);a=solve_problem(p)
            reduced=assemble(kept,N,r,xb);b=solve_problem(reduced)
            cost_gap=abs(a.fun-b.fun);first_gap=float(np.max(np.abs(a.x[:2]-b.x[:2])))
            active=any(abs(p[2][k]-p[1][k]@a.x)<=TOL for k in p[4])
            jr=joint(p,a,reduced,b)
            out.append(dict(N=N,r1=r[0],r2=r[1],full_cost=a.fun,cert_cost=b.fun,
                full_u0_1=a.x[0],full_u0_2=a.x[1],cert_u0_1=b.x[0],cert_u0_2=b.x[1],
                full_cert_match=bool(cost_gap<=TOL and first_gap<=TOL),
                absolute_cost_difference=cost_gap,first_input_inf_difference=first_gap,
                active_stage=bool(active),joint_first_input=jr))
    return out


def summarize(rows):
    return [dict(N=N,tasks=len(s),full_cert_matches=sum(r['full_cert_match'] for r in s),
                 max_absolute_cost_difference=max(r['absolute_cost_difference'] for r in s),
                 max_first_input_inf_difference=max(r['first_input_inf_difference'] for r in s),
                 active_stage=sum(r['active_stage'] for r in s),
                 common_optimal_first_input=sum(r['joint_first_input']=='COMMON' for r in s))
            for N in (1,2,3,4,'Total') for s in [[r for r in rows if N=='Total' or r['N']==N]]]
