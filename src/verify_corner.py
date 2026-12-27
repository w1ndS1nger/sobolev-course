"""L-domain singular manufactured solution; f=0 and nonzero outer trace."""
import json
from pathlib import Path
import numpy as np
from mesh_domain import Polygon,mesh_polygon,merge_mesh,validate_mesh,residual_estimator,refine_marked
from fem import solve_poisson,error_norms,BARY,WEIGHTS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]

def exact(x):
    r=np.linalg.norm(x,axis=-1);theta=np.mod(np.arctan2(x[...,1],x[...,0]),2*np.pi)
    return r**(2/3)*np.sin(2*theta/3)

def gradient(x):
    r=np.linalg.norm(x,axis=-1);theta=np.mod(np.arctan2(x[...,1],x[...,0]),2*np.pi)
    return (2/3)*r[...,None]**(-1/3)*np.stack([np.sin(-theta/3),np.cos(-theta/3)],axis=-1)

def singular_error_norms(p,t,sol,depth=10):
    """Replace origin-touching cells by graded composite integration only."""
    l2,h1=error_norms(p,t,sol,exact,gradient)
    totals=np.array([l2*l2,h1*h1])
    def integrate(vertices,origin,value,grad):
        q=BARY@vertices
        area=abs(np.cross(vertices[1]-vertices[0],vertices[2]-vertices[0]))/2
        uh=value+(q-origin)@grad
        return area*np.array([np.dot(WEIGHTS,(uh-exact(q))**2),np.dot(WEIGHTS,np.sum((grad-gradient(q))**2,axis=1))])
    def leaves(v,n):
        if n==0 or not np.any(np.linalg.norm(v,axis=1)<1e-14):return [v]
        a,b,c=v;ab=(a+b)/2;bc=(b+c)/2;ca=(c+a)/2
        children=[np.array(z) for z in [(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)]]
        return [leaf for child in children for leaf in leaves(child,n-1)]
    for k in np.flatnonzero(np.any(np.linalg.norm(p[t],axis=2)<1e-14,axis=1)):
        vertices=p[t[k]];grad=sol.values[t[k]]@sol.gradients[k]
        origin=vertices[0];value=sol.values[t[k,0]]
        totals-=integrate(vertices,origin,value,grad)
        for leaf in leaves(vertices,depth):totals+=integrate(leaf,origin,value,grad)
    return tuple(np.sqrt(totals))

def run():
    domain=Polygon([(0,0),(1,0),(1,1),(-1,1),(-1,-1),(0,-1)])
    records={};last={}
    for mode in ['uniform','adaptive']:
        pieces=mesh_polygon(domain,.04);rows=[]
        for level in range(5 if mode=='uniform' else 9):
            if mode=='uniform' and level:pieces=mesh_polygon(domain,.04/4**level)
            p,t,b=merge_mesh(pieces);checks=validate_mesh(p,t,b,domain)
            sol=solve_poisson(p,t,b,source=0,boundary_value=exact)
            l2,h1=singular_error_norms(p,t,sol,depth=10)
            if mode=='uniform' and level==0:
                sensitivity={str(depth):list(singular_error_norms(p,t,sol,depth)) for depth in [0,6,10,14]}
            eta2=residual_estimator(p,t,sol,source=0)
            rows.append(dict(level=level,dofs=len(sol.free),triangles=len(t),l2=l2,h1=h1,estimator=float(np.sqrt(eta2.sum()))))
            if mode=='adaptive':pieces,count=refine_marked(pieces,eta2,.5);rows[-1]['marked']=count
        records[mode]=rows;last[mode]=(p,t)
    out=ROOT/'experiments/results/corner_validation';out.mkdir(parents=True,exist_ok=True)
    report={'problem':'L-shaped domain [-1,1]^2 minus fourth quadrant; exact r^(2/3) sin(2 theta/3), theta in [0,3pi/2]; f=0; exact nodal Dirichlet trace, generally nonzero.',
            'limitations':'Not the research f=1 zero-boundary problem. Error quadrature is numerical: degree-four rule plus ten recursive subdivisions of origin-touching subtriangles. Other cells are not subdivided. Estimator omits nonzero Dirichlet-data oscillation and is used as a refinement indicator, not a certified bound.',
            'initial_mesh_quadrature_sensitivity_depth_to_L2_H1':sensitivity,
            'marking_theta':.5,'records':records}
    (out/'metrics.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    fig,ax=plt.subplots(1,3,figsize=(13,4))
    for mode,rows in records.items():ax[0].loglog([r['dofs'] for r in rows],[r['h1'] for r in rows],'o-',label=mode)
    ax[0].set(xlabel='Free DOFs',ylabel='H1 seminorm error',title='Singular L-domain validation');ax[0].legend();ax[0].grid(alpha=.2)
    for a,mode in zip(ax[1:],['uniform','adaptive']):
        p,t=last[mode];a.triplot(p[:,0],p[:,1],t,lw=.2);a.set_aspect('equal');a.set_title(mode+' final mesh')
    fig.tight_layout();fig.savefig(out/'corner_convergence.png',dpi=180);plt.close(fig)
    print(json.dumps(records))
    return report

if __name__=='__main__':run()
