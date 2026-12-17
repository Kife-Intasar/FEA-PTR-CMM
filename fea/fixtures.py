from .certify import *
from itertools import product
A0=mat([['1/2','4/5'],['1/20','2/5']]);D=mat([['3/100','1/25'],[0,0]])
LAM=vec(['3/5','17/25','19/25','21/25','23/25',1]);C0=Poly.sym(['11/20','4/25'])
def principal(theta=Q(1)):
    M=[]
    for s,tag in [(-1,'-'),(1,'+')]:
        B=mat([[s,'1/10'],['1/10','1/2']]);M.append(Mode.make('R'+tag,A0,B,Poly.sym(['3/100','1/200'])))
        for k,l in enumerate(LAM):M.append(Mode.make(f'I{tag}_{k+1}',addmat(A0,tuple(tuple(theta*l*a for a in r) for r in D)),B,Poly.sym(['1/200']*2)))
    return System(tuple(M),Poly.point([0,0]),Poly.sym([1,1]),Poly.sym(['1/10']*2))
def assigned(sys):return [(m,sys.byname['R'+m.name[1]]) for m in sys.modes if m.name.startswith('I')]
def envelope(sys):
    n=sys.X.dim;e=eye(n);A=tuple(tuple(max(abs(m.A[k][l]) for m in sys.modes) for l in range(n)) for k in range(n));b=[]
    for k in range(n):
        b.append(max(max(sys.U.support(m.B[k]).value+m.W.support(e[k]).value,sys.U.support(tuple(-v for v in m.B[k])).value+m.W.support(tuple(-v for v in e[k])).value) for m in sys.modes))
    d=gauss(sub(e,A),tuple(b));return Poly.sym(d),A,tuple(b)
def hull2(points):
    points=sorted(set(points));cross=lambda a,b,c:(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);lo=[];hi=[]
    for p in points:
        while len(lo)>=2 and cross(lo[-2],lo[-1],p)<=0:lo.pop()
        lo.append(p)
    for p in reversed(points):
        while len(hi)>=2 and cross(hi[-2],hi[-1],p)<=0:hi.pop()
        hi.append(p)
    return tuple(lo[:-1]+hi[:-1]) if len(points)>1 else tuple(points)
def poly2(points):
    v=hull2(points)
    if len(v)<3:raise ValueError('full dimensional polygon required')
    A=[];b=[]
    for a,z in zip(v,v[1:]+v[:1]):
        r=(z[1]-a[1],a[0]-z[0]);A.append(r);b.append(dot(r,a))
    return Poly.make(A,b)
def viable(e=Q(1,10000)):
    e=q(e);A=mat([[1,-1],[1,-1]]);J=mat([['41/40','-21/20'],[1,-1]]);B=mat([['1/10',0],[0,'1/10']]);W=Poly.sym([e,e]);V=Poly.box([-Q(1,40)-e,-e],[Q(11,400)+Q(41,40)*e,e]);U=Poly.sym([1,1]);sys=System((Mode.make('i',A,B,W),Mode.make('j',J,B,V)),Poly.point([1,0]),Poly.sym([1,1]),U)
    assert mm(A,A)==mat([[0,0],[0,0]])
    C=poly2(vadd(mv(B,u),mv(mm(A,B),v),w,mv(A,z)) for u,v,w,z in product(U.vertices(),U.vertices(),W.vertices(),W.vertices()))
    return sys,C

def first_exit(H):
    d=Q(2,2*H+1);a=(H-Q(1,2))*d
    A=mat([['3/4','1/4'],['1/4','3/4']]);J=mat([['1/2','-1/2'],['-1/2','1/2']]);B=mat([[1,'1/5'],['1/5',1]])
    W=Poly.make([[1,0],[-1,0],[1,-1],[-1,1]],[a,0,0,0]);return System((Mode.make('i',A,B,Poly.point([0,0])),Mode.make('j',J,B,W)),Poly.point([0,0]),Poly.sym([1,1]),Poly.point([5*d/6]*2))

def scalar_history():
    return System(tuple(Mode.make(s,[[0]],[[b]],Poly.sym([1])) for s,b in [('+',1),('-',-1)]),Poly.point([0]),Poly.sym([2]),Poly.sym([1]))
def later_family():
    M=[];B=mat([[1,'1/8'],['1/8',1]])
    for s,tag in [(-1,'-'),(1,'+')]:
        for k in range(7):M.append(Mode.make(f'{tag}{k}',[[Q(3*s,4),Q(1,16)+Q(k,256)],[Q(1,16)+Q(k,256),Q(1,4)]],B,Poly.sym([Q(1,16) if k==0 else Q(1,32)]*2)))
    return System(tuple(M),Poly.point([0,0]),Poly.sym([1,1]),Poly.sym(['1/4']*2))
def three_family():
    B=mat([[1,'1/8'],['1/8',1]]);M=[Mode.make(s,[[Q(3*k,4),'1/16'],['1/16','1/4']],B,Poly.sym(['1/16']*2)) for s,k in [('-',-1),('+',1)]];M.append(Mode.make('b',[[0,2],[0,0]],B,Poly.sym(['1/4','1/16'])))
    return System(tuple(M),Poly.point([0,0]),Poly.sym([1,1]),Poly.sym(['1/4']*2))
