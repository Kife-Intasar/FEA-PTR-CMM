from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from .exact import Poly

plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'figure.dpi':160})
def f(x):return float(Q(x))
def xy(xs):return np.array([[f(x) for x in p] for p in xs])
def save(fig,out,name):
    out.mkdir(exist_ok=True,parents=True)
    for ext in ('svg','pdf','png'):fig.savefig(out/f'{name}.{ext}',dpi=300,bbox_inches='tight',pad_inches=.05)
    plt.close(fig)

def figure1(report,out):
    z=report['strictness'][0];fig,axs=plt.subplots(1,2,figsize=(10,4.1),layout='constrained');a,b=axs
    a.add_patch(Rectangle((-1,-1),2,2,fill=False,edgecolor='#637580',linestyle='--',linewidth=1));a.text(-.98,.92,r'$X=[-1,1]^2$',fontsize=9)
    a.add_patch(Polygon(xy(z['terminal_guard_vertices']),closed=True,facecolor='#9cd5c0',edgecolor='#17815f',alpha=.5,label=r'Continuation guard $C$'))
    a.add_patch(Polygon(xy(z['safe_terminal_vertices']),closed=True,facecolor='#83aedb',edgecolor='#2266a5',alpha=.6,label=r'Safe terminal set $S_{i,2}$'))
    x0,x1,x2=[xy([z[k]])[0] for k in ('x0','x1','x2')];forced=xy([z['forced_z'],z['forced_y']]);a.plot(*np.array([x0,x1,x2]).T,'o-',color='#27689d',label='Safe witness trajectory');a.plot(*np.array([x2,forced[0],x0]).T,'--',color='#d28a28');a.plot(*forced.T,'--',color='#ba4443');a.scatter(*forced[0],color='#d28a28',marker='s',zorder=8);a.scatter(*forced[1],color='#ba4443',zorder=8)
    for name,p,off in [(r'$x_0$',x0,(4,-13)),(r'$x_1$',x1,(4,4)),(r'$0$',x2,(-17,-12)),(r'$z$',forced[0],(-10,-16)),(r'$y$',forced[1],(-8,7))]:a.annotate(name,p,xytext=off,textcoords='offset points')
    a.set(xlim=(-1.08,1.12),ylim=(-1.08,1.13),xlabel='State component 1',ylabel='State component 2',title='(a) Terminal capture and convex-guard obstruction');a.set_aspect('equal');a.legend(loc='lower left',fontsize=8)
    z2=report['strictness'][1];e1,e2=f(z['epsilon']),f(z2['epsilon']);b1,b2=f(z['Wj_upper']),f(z2['Wj_upper']);slope=(b2-b1)/(e2-e1);intercept=b1-slope*e1;eps=np.linspace(0,e2,201);res=f(z['residual_at_y']);upper=intercept+slope*eps;b.fill_between(eps,upper,res,color='#d56868',alpha=.16,label=r'Positive gap $\gamma(\varepsilon)$');b.plot(eps,upper,color='#266aa7',label='Upper representative disturbance facet');b.axhline(res,color='#ba4443',label='Residual at forced point $y$');b.scatter([e1,e2],[b1,b2],color='#266aa7',zorder=5)
    b.set(xlabel=r'$\varepsilon$',ylabel='First residual coordinate',title='(b) Exact strict-separation margin');b.ticklabel_format(axis='x',style='sci',scilimits=(-3,-3));b.legend(fontsize=8,loc='lower right');b.grid(alpha=.15);save(fig,out,'Figure_1')

def figure2(report,out):
    left,right=[Poly.load(z) for z in report['structural']['rectangles']];l,h=left.box_bounds;L,H=right.box_bounds;a0,b0,y0,y1=map(float,(L[0],H[0],l[1],h[1]));fig,axs=plt.subplots(1,2,figsize=(9.5,3.8),layout='constrained');a,b=axs
    a.add_patch(Rectangle((-b0,y0),2*b0,y1-y0,facecolor='#f6dba2',edgecolor='#c5902a',linestyle='--',alpha=.6,label=r'$\operatorname{conv}(\mathcal{S}_\star)$'))
    for P,col,ec,name in [(left,'#a8c9eb','#27689d',r'$R_-$'),(right,'#9cd5c0','#17815f',r'$R_+$')]:
        lo,hi=P.box_bounds;a.add_patch(Rectangle(tuple(map(float,lo)),float(hi[0]-lo[0]),float(hi[1]-lo[1]),facecolor=col,edgecolor=ec,linewidth=1.5));a.text(float((lo[0]+hi[0])/2),float((lo[1]+hi[1])/2),name,ha='center',va='center')
    a.scatter([0],[(y0+y1)/2],marker='x',color='#ba4443');a.annotate(r'$z^\star$',(0,(y0+y1)/2),xytext=(5,6),textcoords='offset points');a.set(xlim=(-.15,.15),ylim=(.002,.018),xlabel='State component 1',ylabel='State component 2',title='(a) Exact two-component successor union');a.legend(fontsize=8,loc='upper center');a.grid(alpha=.1)
    x=np.array([-b0,-a0,0,a0,b0]);y=np.maximum(0,a0-np.abs(x));b.plot(x,y,'o-',color='#ba4443');b.fill_between(x,y,alpha=.12,color='#ba4443');b.annotate(report['structural']['sharp_cost_gap'],(0,a0),xytext=(10,-8),textcoords='offset points',color='#ba4443');b.set(xlabel=r'$z_1$ at $z_2=1/100$',ylabel=r'$d_\infty(z,\mathcal{S}_\star)$',title='(b) Sharp connected-outer cost penalty',ylim=(0,a0*1.17));b.grid(alpha=.15);save(fig,out,'Figure_2')

def plot_all(report,out):
    out=Path(out)/'figures';figure1(report,out);figure2(report,out)
