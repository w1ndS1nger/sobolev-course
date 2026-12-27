"""Generate one compact teaching comparison from saved, audited FEM fields."""
from pathlib import Path
import json,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
from geometry import heart_polygon
plt.rcParams['font.sans-serif']=['Microsoft YaHei','DejaVu Sans']
plt.rcParams['axes.unicode_minus']=False
OUT=Path(__file__).parent/'figures'; OUT.mkdir(exist_ok=True)
fields=[np.load(ROOT/f'experiments/results/research/cases/a240_{name}.npz') for name in ['none','1314','520']]
vmax=max(d['u'].max() for d in fields)
fig,axs=plt.subplots(1,3,figsize=(11,3.7))
for ax,d,title in zip(axs,fields,['No hole','1314 holes','520 holes']):
    p,t,u=d['points'],d['triangles'],d['u']
    im=ax.tripcolor(p[:,0],p[:,1],t,u,shading='gouraud',vmin=0,vmax=vmax,cmap='magma')
    ax.set_aspect('equal');ax.set_title(title,fontsize=15);ax.axis('off')
fig.subplots_adjust(left=.01,right=.90,top=.88,bottom=.04,wspace=.05)
bar=fig.colorbar(im,cax=fig.add_axes([.92,.18,.018,.60]));bar.set_label('u_h',fontsize=13)
fig.savefig(OUT/'three_fields.png',dpi=180);plt.close(fig)

disk=json.loads((ROOT/'experiments/results/disk_validation/metrics.json').read_text())['records']
fig,ax=plt.subplots(figsize=(5.7,4))
h=[r['hmax'] for r in disk]
ax.loglog(h,[r['l2_error_on_polygon'] for r in disk],'o-',lw=2,label=r'$L^2$ 误差')
ax.loglog(h,[r['h1_seminorm_error_on_polygon'] for r in disk],'s-',lw=2,label=r'$H^1$ 半范数误差')
ax.set_xticks(h,labels=[f'{x:.3f}' for x in h]);ax.tick_params(axis='x',which='minor',labelbottom=False)
ax.set(xlabel='网格最大边长 h',ylabel='误差');ax.grid(alpha=.25);ax.legend(fontsize=12)
fig.tight_layout();fig.savefig(OUT/'disk_errors.png',dpi=180);plt.close(fig)

corner=json.loads((ROOT/'experiments/results/corner_validation/metrics.json').read_text())['records']
fig,ax=plt.subplots(figsize=(5.7,4))
for key,label,marker in [('uniform','均匀加密','o'),('adaptive','自适应加密','s')]:
    rows=corner[key];ax.loglog([r['dofs'] for r in rows],[r['h1'] for r in rows],marker+'-',lw=2,label=label)
ax.set(xlabel='内部自由度',ylabel=r'$H^1$ 半范数误差');ax.grid(alpha=.25);ax.legend(fontsize=12)
fig.tight_layout();fig.savefig(OUT/'corner_errors.png',dpi=180);plt.close(fig)

p,meta=heart_polygon(240)
fig,ax=plt.subplots(figsize=(5,4))
ax.fill(p[:,0],p[:,1],color='#f6dce5');ax.plot(*np.vstack([p,p[0]]).T,color='#8c3454',lw=2)
cx,cy=meta['top_corner'];ax.add_patch(Arc((cx,cy),.23,.23,theta1=150,theta2=390,color='#173f48',lw=2))
ax.text(cx,cy-.17,r'$\alpha=240^\circ$',ha='center',fontsize=15)
ax.text(0,-.14,r'$\Omega_\alpha$',ha='center',fontsize=21)
ax.text(0,.65,r'$\beta=120^\circ$',ha='center',fontsize=14)
ax.set_aspect('equal');ax.axis('off');fig.tight_layout();fig.savefig(OUT/'heart_angle.png',dpi=180);plt.close(fig)
