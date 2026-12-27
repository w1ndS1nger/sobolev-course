"""Reproducible heart/rectangular-digit P1 finite-element study."""
import json
from pathlib import Path
import numpy as np
import scipy
from geometry import heart_polygon
from hole_geometry import digit_holes
from mesh_domain import Polygon,mesh_polygon,merge_mesh,validate_mesh,residual_estimator,refine_marked
import triangle,shapely
from fem import solve_poisson
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation,LinearTriInterpolator
ROOT=Path(__file__).resolve().parents[1]

def setup(params,samples=128):
    boundary,meta=heart_polygon(params['alpha'],samples_per_curve=samples)
    outer=Polygon(boundary)
    holes=digit_holes(params['digits'],params['size'],params['thickness'],params['center'])
    if holes is not None and (not outer.contains(holes) or outer.boundary.distance(holes)<1e-5):
        raise ValueError(f'Holes not strictly interior: {params}')
    domain=outer if holes is None else outer.difference(holes)
    return domain,meta,0. if holes is None else holes.area

def analyze(params,area=.0006,samples=128,pieces=None):
    domain,meta,hole_area=setup(params,samples)
    if pieces is None:pieces=mesh_polygon(domain,area)
    p,t,b=merge_mesh(pieces);checks=validate_mesh(p,t,b,domain)
    sol=solve_poisson(p,t,b)
    eta2=residual_estimator(p,t,sol)
    integral=float(np.dot(sol.areas,sol.values[t].mean(axis=1)))
    energy=float(sol.values@(sol.stiffness@sol.values))
    # Diagnostic along interior angle bisector; radius kept within true straight portion.
    radii=np.geomspace(.025,.10,20)*meta['normalization_scale']
    corner=np.asarray(meta['top_corner']);xy=corner+np.column_stack([np.zeros_like(radii),-radii])
    interp=LinearTriInterpolator(Triangulation(p[:,0],p[:,1],t),sol.values)
    vals=np.asarray(interp(xy[:,0],xy[:,1]))
    valid=np.isfinite(vals)&(vals>0)
    slope,intercept=np.polyfit(np.log(radii[valid]),np.log(vals[valid]),1)
    expected=180/params['alpha']
    fit={'expected_exponent':expected,'fitted_exponent':float(slope),'fitted_coefficient':float(np.exp(intercept)),
         'fixed_exponent_coefficient':float(np.dot(radii[valid]**expected,vals[valid])/np.dot(radii[valid]**expected,radii[valid]**expected)),
         'r_range':[float(radii.min()),float(radii.max())],
         'note':'Diagnostic finite-radius fit only; includes regular terms and interpolation error, not verified asymptotic coefficient.'}
    metrics=dict(dofs=len(sol.free),triangles=len(t),area=domain.area,hole_area=hole_area,components=checks['components'],
                 max=float(sol.values.max()),max_location=p[np.argmax(sol.values)].tolist(),T=integral,mean=integral/domain.area,
                 energy=energy,energy_identity_relative_residual=abs(energy-integral)/integral,
                 estimator=float(np.sqrt(eta2.sum())),corner_fit=fit,
                 algebraic_residual=float(np.linalg.norm((sol.stiffness@sol.values-sol.load)[sol.free])))
    sample_r=.08*meta['normalization_scale'];sample=corner+np.array([0.,-sample_r])
    finder=Triangulation(p[:,0],p[:,1],t).get_trifinder();cell=int(finder(*sample))
    grad=sol.values[t[cell]]@sol.gradients[cell]
    metrics['fixed_distance_gradient']={'point':sample.tolist(),'radius':float(sample_r),'gradient':grad.tolist(),'norm':float(np.linalg.norm(grad)),
                                         'note':'Piecewise-constant P1 gradient at a fixed distance; not a global maximum or asymptotic limit.'}
    assert metrics['energy_identity_relative_residual']<1e-8
    return dict(params=params,metrics=metrics,geometry=meta,mesh_checks=checks), (p,t,sol.values),pieces,eta2

def run():
    config=json.loads((ROOT/'experiments/configs/research.json').read_text())
    if config['target_curved_area']!=1.:
        raise ValueError('This research protocol fixes outer continuous area to 1.')
    out=ROOT/config['output_directory'];(out/'cases').mkdir(parents=True,exist_ok=True)
    specs=[]
    for alpha in config['angles_deg']:
        for digits in ['',*config['digits']]:
            specs.append((f'a{alpha}_{digits or "none"}',dict(alpha=alpha,digits=digits,size=config['digit_size'],thickness=config['digit_thickness'],center=config['digit_center'])))
    for digits in config['digits']:
        for size in config['variant_sizes']:
            specs.append((f'a{config["variant_angle"]}_{digits}_s{int(size*100)}',dict(alpha=config['variant_angle'],digits=digits,size=size,thickness=config['digit_thickness'],center=config['digit_center'])))
        for cx,cy in config['variant_centers']:
            specs.append((f'a{config["variant_angle"]}_{digits}_x{int(cx*100)}',dict(alpha=config['variant_angle'],digits=digits,size=config['digit_size'],thickness=config['digit_thickness'],center=[cx,cy])))
    ref=digit_holes('1314',config['digit_size'],config['digit_thickness']).area;other=digit_holes('520',config['digit_size'],config['digit_thickness']).area
    equal_size=config['digit_size']*np.sqrt(ref/other)
    specs.append((f'a{config["variant_angle"]}_520_equal_area',dict(alpha=config['variant_angle'],digits='520',size=float(equal_size),thickness=config['digit_thickness'],center=config['digit_center'])))
    records=[];fields={}
    for name,params in specs:
        record,field,_,_=analyze(params,config['max_triangle_area'],config['samples_per_curve'])
        record['id']=name;records.append(record);fields[name]=field
        p,t,u=field
        np.savez_compressed(out/'cases'/f'{name}.npz',points=p,triangles=t,u=u)
        print(name,record['metrics']['dofs'],record['metrics']['T'],flush=True)
    convergence=[]
    for name in ['a240_none','a240_520']:
        params=next(r['params'] for r in records if r['id']==name)
        for area in config['convergence_triangle_areas']:
            rec,_,_,_=analyze(params,area,config['samples_per_curve']);rec.update(id=name,max_triangle_area=area);convergence.append(rec)
    for name in [f'a{a}_none' for a in config['angles_deg']]+['a240_1314','a240_520','a240_520_equal_area']:
        params=next(r['params'] for r in records if r['id']==name)
        for area in config['confirmation_triangle_areas']:
            if any(r['id']==name and r['max_triangle_area']==area for r in convergence):continue
            rec,_,_,_=analyze(params,area,config['samples_per_curve']);rec.update(id=name,max_triangle_area=area);convergence.append(rec)
    # Boundary sampling effect at fixed fine mesh-area target.
    geometry_checks=[]
    for samples in config['boundary_check_samples']:
        rec,_,_,_=analyze(specs[3][1],.00015,samples);rec['samples_per_curve']=samples;geometry_checks.append(rec)
    adaptive=[];params=next(r['params'] for r in records if r['id']=='a270_520');pieces=None
    for step in range(config['adaptive_steps']):
        rec,field,pieces,eta=analyze(params,.0024,128,pieces)
        rec['step']=step;adaptive.append(rec)
        if step<config['adaptive_steps']-1:pieces,count=refine_marked(pieces,eta,config['marking_theta']);rec['marked']=count
    comparisons=[]
    for row in records:
        if not row['params']['digits']:continue
        p,t,u=fields[row['id']];bp,bt,bu=fields[f'a{row["params"]["alpha"]}_none']
        base=LinearTriInterpolator(Triangulation(bp[:,0],bp[:,1],bt),bu)(p[:,0],p[:,1])
        comparisons.append({'id':row['id'],'max_nodal_hole_minus_baseline':float(np.max(u-base)),
                            'T_below_baseline':bool(row['metrics']['T']<next(r['metrics']['T'] for r in records if r['id']==f'a{row["params"]["alpha"]}_none'))})
    report=dict(config=config,cases=records,convergence=convergence,geometry_checks=geometry_checks,adaptive=adaptive,discrete_comparison_checks=comparisons,
                package_versions={'numpy':np.__version__,'scipy':scipy.__version__,'triangle':triangle.__version__,'shapely':shapely.__version__},
                interpretation='P1 FEM on constrained polygon mesh. T/max differences require mesh-convergence interpretation. Outer smooth heart has area 1; inscribed/sample polygon has small area discrepancy. Every digit-stroke complement island is retained and solved. Residual indicator is not a calibrated certified error bound.',
                equal_area_comparison={'reference':'a240_1314','matched':'a240_520_equal_area','matched_size':float(equal_size)})
    (out/'metrics.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    fig,axs=plt.subplots(3,4,figsize=(13,9))
    for i,digits in enumerate(['','1314','520']):
        for j,alpha in enumerate(config['angles_deg']):
            name=f'a{alpha}_{digits or "none"}';p,t,u=fields[name];ax=axs[i,j]
            im=ax.tripcolor(p[:,0],p[:,1],t,u,shading='gouraud',cmap='magma',vmin=0,vmax=max(v[2].max() for v in fields.values()))
            ax.set_aspect('equal');ax.set_title(f'{alpha} deg / {digits or "no hole"}');ax.set_axis_off()
    fig.colorbar(im,ax=axs.ravel().tolist(),label='Computed u_h',shrink=.7)
    fig.savefig(out/'solution_gallery.png',dpi=170,bbox_inches='tight');plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(10,4))
    for digits in ['','1314','520']:
        rows=[r for r in records if r['id'] in [f'a{a}_{digits or "none"}' for a in config['angles_deg']]]
        for ax,key in zip(axs,['T','max']):ax.plot([r['params']['alpha'] for r in rows],[r['metrics'][key] for r in rows],'o-',label=digits or 'No hole')
    for ax,key in zip(axs,['T','max']):ax.set(xlabel='Interior angle (degrees)',ylabel=key);ax.legend();ax.grid(alpha=.2)
    fig.tight_layout();fig.savefig(out/'angle_metrics.png',dpi=180);plt.close(fig)
    return report

if __name__=='__main__':run()
