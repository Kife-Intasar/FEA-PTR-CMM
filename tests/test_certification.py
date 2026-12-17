import copy,unittest
from fea.exact import *
from fea.certify import *
from fea.fixtures import *
from fea.history import *
from fea.finite_state import experiment

def simple(A=0,J=0,w=0,v=0,X0=0,U=0):
    return System((Mode.make('i',[[A]],[[0]],Poly.point([w])),Mode.make('j',[[J]],[[0]],Poly.point([v]))),Poly.point([X0]),Poly.sym([1]),Poly.point([U]))

def status_cases():
    a=simple();b=verify_pair(a,*a.modes,1,[a.X]);s,C=viable();t=verify_pair(s,*s.modes,2,(),[C]);e=simple(w=2,v=2);z=verify_pair(e,*e.modes,1);r=simple(w='1/1000000000');q1=verify_pair(r,*r.modes,1);u=simple();q2=verify_pair(u,*u.modes,1)
    results=[(b,'D','Verified direct guard'),(t,'T','Finite tests and nonempty verified terminal guard'),(z,'E','Finite tests pass; safe terminal set exactly empty'),(q1,'R','Exact positive facet violation'),(q2,'U','No verified continuation; unresolved')]
    for observed,expected,_ in results:
        if observed['status']!=expected:raise AssertionError((expected,observed['status']))
    return [dict(status=expected,verified_outcome=observed['status'],description=desc) for observed,expected,desc in results]

class ExactLP(unittest.TestCase):
    def test_exact_simplex_optimal(self):
        A=mat([[1,1],[-1,0],[0,-1]]);b=vec([1,0,0]);c=vec([1,2]);r=solve(A,b,c,accelerate=False);self.assertEqual(r.value,2);self.assertTrue(check(A,b,c,r))
    def test_farkas(self):
        A=mat([[1],[-1]]);b=vec([0,-1]);c=vec([0]);r=solve(A,b,c,False);self.assertEqual(r.status,'INFEASIBLE');self.assertTrue(check(A,b,c,r))
    def test_negative_rhs(self):
        r=solve([[1],[-1]],[-2,3],[1],False);self.assertEqual(r.value,-2)
    def test_exact_simplex_against_vertex_enumeration(self):
        from random import Random
        rng=Random(437)
        for _ in range(60):
            A=mat([[1,0],[-1,0],[0,1],[0,-1]]+[[rng.randint(-4,4),rng.randint(-4,4)] for _ in range(4)])
            b=vec([2]*4+[rng.randint(-4,5) for _ in range(4)]);c=vec([rng.randint(-4,4),rng.randint(-4,4)]);P=Poly.make(A,b);v=P.vertices();r=solve(A,b,c,False)
            self.assertTrue(check(A,b,c,r))
            if v:self.assertEqual((r.status,r.value),('OPTIMAL',max(dot(c,x) for x in v)))
            else:self.assertEqual(r.status,'INFEASIBLE')
    def test_horizon_validation(self):
        s=simple()
        for h in (0,-1,True):
            with self.assertRaises(ValueError):verify_pair(s,*s.modes,h,[s.X])
    def test_exact_sub_tolerance_sign(self):
        for w in ('1/1000000000','1/1000000000000000','1/100000000000000000000'):
            s=simple(w=w);z=verify_pair(s,*s.modes,1);self.assertEqual(z['status'],'R');self.assertEqual(q(z['finite'][-1]['margin']),q(w))
    def test_zero_margin(self):
        s=simple(w='1/1000000000',v='1/1000000000');self.assertEqual(finite(s,*s.modes,1)[0],'PASS')
    def test_general_h_polytope(self):
        P=Poly.make([[1,1],[-1,1],[1,-1],[-1,-1]],[1]*4);self.assertEqual(P.support(vec([1,1])).value,1);self.assertEqual(len(P.vertices()),4)
    def test_three_state_one_input(self):
        W=Poly.sym(['1/20']*3);A=[[0,0,0],[0,0,0],[0,0,0]];B=[[1],[0],[1]];s=System(tuple(Mode.make(n,A,B,W) for n in ('a','b')),Poly.point([0]*3),Poly.sym([1]*3),Poly.sym(['1/10']));self.assertEqual(finite(s,*s.modes,3)[0],'PASS');self.assertEqual(construct(s)['q_U'],1)
    def test_exact_correlated_reachable_set(self):
        s=System((Mode.make('i',[[1,-1],[1,-1]],[[1],[1]],Poly.point([0,0])),Mode.make('j',[[0,0],[0,0]],[[1],[1]],Poly.point([0,0]))),Poly.point([0,0]),Poly.sym([1,1]),Poly.sym([1]));a=finite(s,*s.modes,2);b=finite(s,*s.modes,2,True);self.assertEqual(a[0],'PASS');self.assertEqual([z['margin'] for z in a[1]],[z['margin'] for z in b[1]])
    def test_invalid_dimension(self):
        with self.assertRaises(ValueError):Mode.make('x',[[0]],[[0,0],[0,0]],Poly.point([0]))
    def test_unbounded_input_rejected(self):
        with self.assertRaises(ValueError):System((Mode.make('i',[[0]],[[1]],Poly.point([0])),),Poly.point([0]),Poly.sym([1]),Poly.make([[1]],[1]))

class Algorithms(unittest.TestCase):
    def test_all_statuses(self):self.assertEqual({r['status'] for r in status_cases()},set('DTERU'))
    def test_invalid_initial_witness(self):
        s=simple(A=1,J=0);self.assertFalse(counterhistory(s,*s.modes,[1],[[0]],[[0]]))
    def test_first_exit_included(self):
        s=simple(w=2);self.assertTrue(counterhistory(s,*s.modes,[0],[[0]],[[2]]));self.assertEqual(verify_pair(s,*s.modes,1)['status'],'R')
    def test_no_post_exit_steps(self):
        s=simple(w=2,v=2);st,ev=finite(s,*s.modes,3);self.assertEqual(st,'PASS');self.assertTrue(all(z['certificate']['status']=='INFEASIBLE' for z in ev if z['t']>=1));self.assertEqual(verify_pair(s,*s.modes,3)['status'],'E')
    def test_delayed_first_exit(self):
        s=first_exit(3);self.assertEqual(finite(s,*s.modes,3)[0],'PASS');self.assertEqual(finite(s,*s.modes,4)[0],'R')
    def test_direct_without_full_invariance(self):
        s=simple(w=2,v=2);self.assertEqual(verify_pair(s,*s.modes,1,[s.X])['status'],'D')
    def test_infeasible_box_is_not_refutation(self):
        s=System(tuple(Mode.make(n,[[1]],[[0]],Poly.point([0])) for n in ('a','b')),Poly.point([1]),Poly.box([1],[2]),Poly.point([0]));C,r=generate_box(s,s.modes);self.assertIsNone(C);self.assertEqual(r['status'],'INFEASIBLE');self.assertEqual(verify_pair(s,*s.modes,1,[s.X])['status'],'D')
    def test_automatic_principal(self):
        s=principal();C,r=generate_box(s,s.modes);self.assertEqual(C.box_bounds[1],vec(['34/65','79/520']));self.assertEqual(r['status'],'OPTIMAL');z=construct(s,common=True);self.assertEqual(set(z['R']),{'R-','R+'});self.assertTrue(verify_upper(s,z));self.assertEqual(len(z['pairs']),182)
    def test_certificate_tamper(self):
        s=simple();z=construct(s);self.assertTrue(verify_upper(s,z));b=copy.deepcopy(z);b['q_U']=3;self.assertFalse(verify_upper(s,b));b=copy.deepcopy(z);p=next(r for r in b['pairs'] if r['source'] in b['rho']);p['evidence'][0]['certificate']['dual'][0]='-1';self.assertFalse(verify_upper(s,b))
    def test_ledger_system_mismatch(self):
        s=simple();z=construct(s);self.assertFalse(verify_upper(simple(w=1,v=1),z))
    def test_no_memory_switching(self):
        s=scalar_history();self.assertEqual(probe(s,[[0],['3/2'],[0]],[[1],[0]],[1])['posterior'],['+']);self.assertEqual(probe(s,[[0],['-3/2'],[0]],[[1],[0]],[1])['posterior'],['-'])
    def test_all_probe_admissibility(self):
        s=scalar_history();bad=[([[1]],[],[0]),([[0],[3]],[[1]],[0]),([[0],[0]],[[2]],[0]),([[0]],[],[2]),([[0],[2]],[[0]],[0])]
        for states,controls,u in bad:
            with self.subTest(states=states,controls=controls,u=u),self.assertRaises(ValueError):probe(s,states,controls,u)
    def test_scalar_history(self):
        s=scalar_history();p=[([[0],['3/2'],[0]],[[1],[0]],[1]),([[0],['-3/2'],[0]],[[1],[0]],[1])]
        for c in (1,2,10,10**20):
            b=bound(s,p,identity(s),c);self.assertEqual((b['L_comp'],b['L_hist'],b['L'],b['status']),(1,2,2,'GLOBAL_MINIMUM_CERTIFIED'))
    def test_distinct_posterior_same_union(self):
        large=Poly.box([0],[2]);small=Poly.box([0],[1]);self.assertIsNone(distinct([large],[large,small]));self.assertIsNone(distinct([large],[small,Poly.box([1],[2])]))
    def test_interior_gap_not_vertex_gap(self):
        A=Poly.box([0],[2]);B=[Poly.box([0],['1/2']),Poly.box(['3/2'],[2])];w=distinct([A],B);self.assertEqual(w['side'],'left');self.assertTrue(Q(1,2)<q(w['point'][0])<Q(3,2))
    def test_gap_status(self):
        s=scalar_history();z=bound(s,[([[0]],[],[0])],identity(s));self.assertEqual(z['status'],'GAP_OPEN')
    def test_inadmissible_probe_not_counted(self):
        s=simple();z=bound(s,[([[0]],[],[1])],identity(s));self.assertEqual(z['L'],1);self.assertEqual(z['probes'][0]['status'],'UNRESOLVED')
    def test_invalid_upper_rejected(self):
        s=scalar_history();b=identity(s);b['q_U']=1;self.assertEqual(bound(s,[([[0]],[],[0])],b)['status'],'UPPER_UNVERIFIED')
    def test_finite_state_d1(self):
        z=experiment();self.assertEqual(len(z),14);self.assertEqual([sum(r['accepted'] for r in z if r['task']=='ordered' and r['H']==h) for h in (1,2)],[4,1]);self.assertTrue(all(not r['accepted'] and r['witness']['first_unsafe_successor'] for r in z if r['task']=='exit_sensitive'))

if __name__=='__main__':unittest.main()
