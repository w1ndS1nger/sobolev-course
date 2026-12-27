"""Run geometric checks and draw geometry only, not a PDE result."""
from pathlib import Path
import argparse
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from geometry import heart_polygon, is_simple_polygon, segments, evaluate


def main():
    root=Path(__file__).resolve().parents[1]
    parser=argparse.ArgumentParser()
    parser.add_argument('--config',type=Path,default=root/'experiments/configs/heart_geometry.json')
    args=parser.parse_args()
    cfg=json.loads(args.config.read_text(encoding='utf-8'))
    out=root/cfg['output_dir'];out.mkdir(parents=True,exist_ok=True)
    fig,axs=plt.subplots(2,2,figsize=(9,8),layout='constrained')
    reports=[]
    for ax,alpha in zip(axs.flat,cfg['angles_deg']):
        p,meta=heart_polygon(alpha,cfg['samples_per_curve'],cfg['target_area'],cfg['straight_length'])
        symmetry=float(np.max(cKDTree(p).query(p*[-1,1])[0]))
        idx=int(np.argmin(np.linalg.norm(p-meta['top_corner'],axis=1)))
        a=p[idx-1]-p[idx]; b=p[(idx+1)%len(p)]-p[idx]
        measured=360-np.rad2deg(np.arccos(np.clip(a@b/np.linalg.norm(a)/np.linalg.norm(b),-1,1)))
        curves=segments(alpha,cfg['straight_length'])
        joins=[]
        for k in (0,1,3,4):
            d1=evaluate(curves[k],np.array([1.]))[1][0]
            d2=evaluate(curves[k+1],np.array([0.]))[1][0]
            joins.append(float(np.linalg.norm(d1/np.linalg.norm(d1)-d2/np.linalg.norm(d2))))
        area_errors=[]
        for n in cfg['area_check_resolutions']:
            _,m=heart_polygon(alpha,n,cfg['target_area'],cfg['straight_length'])
            area_errors.append({'samples_per_curve':n,'absolute_area_error':abs(m['polygon_area']-cfg['target_area'])})
        assert is_simple_polygon(p), f'self intersection at alpha={alpha}'
        assert symmetry<1e-12 and abs(measured-alpha)<1e-10
        assert max(joins)<1e-12
        assert all(v['absolute_area_error']>w['absolute_area_error'] for v,w in zip(area_errors,area_errors[1:]))
        meta.update({'simple_polygon':True,'symmetry_error':symmetry,'measured_angle_deg':float(measured),
                     'max_tangent_join_error':max(joins),'area_convergence':area_errors})
        reports.append(meta)
        ax.fill(p[:,0],p[:,1],color='#f8dce5',ec='#99354f',lw=1.5)
        # Mark exact straight boundary pieces, with their true extent.
        scale=meta['normalization_scale']
        for c in (curves[0],curves[-1]):
            ax.plot(c[:,0]*scale,c[:,1]*scale,color='#275d92',lw=3)
        ax.plot(*meta['top_corner'],'o',color='#275d92',ms=4)
        ax.set_title(rf'$\alpha={alpha}^\circ$, $\lambda=\pi/\alpha={180/alpha:.3f}$')
        ax.set_aspect('equal');ax.set_xlim(-.85,.85);ax.set_ylim(-.85,.7)
        ax.set_xlabel('x');ax.set_ylabel('y')
    fig.suptitle('Heart geometry only (not a PDE solution)\nExact curved area = 1; blue segments define the true corner')
    fig.savefig(out/'heart_family.png',dpi=170)
    data={'config':cfg,'normalization':'Exact curved area via Green formula and Gaussian polynomial quadrature',
          'note':'Sampled polygon area approaches one; it is NOT renormalized separately.',
          'checks':reports}
    (out/'verification.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':'PASS','angles':cfg['angles_deg'],'max_polygon_area_error':max(abs(x['polygon_area']-1) for x in reports), 'output_dir':str(out)},indent=2))


if __name__=='__main__': main()
