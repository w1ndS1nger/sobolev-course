"""Disk benchmark: errors integrate on the inscribed polygon, not missing slivers."""
import argparse
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.spatial import Delaunay
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fem import solve_poisson, error_norms

ROOT = Path(__file__).resolve().parents[1]


def disk_mesh(n, radius, nodes_per_ring_unit):
    rings = [np.zeros((1, 2))]
    for k in range(1, n+1):
        theta = np.arange(nodes_per_ring_unit*k)*2*np.pi/(nodes_per_ring_unit*k)
        rings.append(radius*k/n*np.column_stack([np.cos(theta), np.sin(theta)]))
    points = np.concatenate(rings)
    triangles = Delaunay(points).simplices
    boundary = np.arange(len(points)-nodes_per_ring_unit*n, len(points))
    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    if not np.all(np.isin(counts, [1, 2])):
        raise AssertionError('Nonmanifold edges')
    if not np.array_equal(np.unique(unique[counts == 1]), boundary):
        raise AssertionError('Unexpected boundary nodes')
    if len(points)-len(unique)+len(triangles) != 1:
        raise AssertionError('Mesh Euler characteristic is not one')
    hmax = np.max(np.linalg.norm(points[unique[:, 0]]-points[unique[:, 1]], axis=1))
    return points, triangles, boundary, float(hmax)


def run(config):
    radius = float(config['radius'])
    exact = lambda x: (radius**2-np.sum(x*x, axis=-1))/4
    exact_gradient = lambda x: -x/2
    records = []
    patch_error = None
    for n in config['radial_levels']:
        points, triangles, boundary, hmax = disk_mesh(n, radius, config['nodes_per_ring_unit'])
        sol = solve_poisson(points, triangles, boundary)
        if patch_error is None:
            linear = lambda x: 1+2*x[..., 0]-3*x[..., 1]
            patch = solve_poisson(points, triangles, boundary, source=0, boundary_value=linear)
            patch_error = float(np.max(np.abs(patch.values-linear(points))))
            assert patch_error < 1e-10, patch_error
        l2, h1 = error_norms(points, triangles, sol, exact, exact_gradient)
        integral = float(np.sum(sol.areas*np.mean(sol.values[triangles], axis=1)))
        energy = float(sol.values@(sol.stiffness@sol.values))
        area = float(sol.areas.sum())
        polygon_area = .5*len(boundary)*radius**2*np.sin(2*np.pi/len(boundary))
        assert abs(area-polygon_area) < 1e-11*radius**2
        residual = float(np.linalg.norm((sol.stiffness@sol.values-sol.load)[sol.free]))
        row = dict(radial_level=n, vertices=len(points), triangles=len(triangles), free_dofs=len(sol.free),
                   hmax=hmax, polygon_area=area, missing_disk_area=float(np.pi*radius**2-area),
                   boundary_sagitta=float(radius*(1-np.cos(np.pi/len(boundary)))),
                   l2_error_on_polygon=l2, h1_seminorm_error_on_polygon=h1,
                   maximum=float(sol.values.max()), maximum_location=points[np.argmax(sol.values)].tolist(),
                   torsion_integral=integral, mean=integral/area, energy=energy,
                   energy_identity_relative_residual=abs(integral-energy)/integral,
                   linear_system_residual_l2=residual)
        for key in ['l2_error_on_polygon', 'h1_seminorm_error_on_polygon']:
            row[key+'_rate'] = None if not records else float(np.log(records[-1][key]/row[key])/np.log(records[-1]['hmax']/hmax))
        assert row['energy_identity_relative_residual'] < 1e-9
        records.append(row)
        print(f"n={n:3d} dofs={len(sol.free):6d} L2={l2:.6e} H1={h1:.6e} max={row['maximum']:.9f}")
    assert all(records[i+1]['l2_error_on_polygon'] < records[i]['l2_error_on_polygon'] for i in range(len(records)-1))
    assert all(records[i+1]['h1_seminorm_error_on_polygon'] < records[i]['h1_seminorm_error_on_polygon'] for i in range(len(records)-1))
    out = ROOT/config['output_directory']
    out.mkdir(parents=True, exist_ok=True)
    report = dict(config=config, mesh='Concentric rings: m*k equally spaced nodes on ring k; scipy Delaunay; inscribed polygon.',
                  package_versions=dict(numpy=np.__version__, scipy=scipy.__version__, matplotlib=matplotlib.__version__),
                  interpretation='Errors are measured against the disk exact solution on the inscribed polygon only. They combine discretization and polygon-domain effects; omitted circular slivers are not integrated. No separate exact polygon solution is available.',
                  quadrature='Degree-4 six-point Dunavant; exact for squared error against this quadratic solution.',
                  exact_disk=dict(area=float(np.pi*radius**2), maximum=radius**2/4, torsion_integral=float(np.pi*radius**4/8)),
                  linear_patch_max_error=patch_error, records=records)
    (out/'metrics.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    hs = [r['hmax'] for r in records]
    axs[0].loglog(hs, [r['l2_error_on_polygon'] for r in records], 'o-', label='L2 error')
    axs[0].loglog(hs, [r['h1_seminorm_error_on_polygon'] for r in records], 's-', label='H1 seminorm error')
    axs[0].set(xlabel='Maximum triangle edge h', ylabel='Error on polygon', title='Disk benchmark: combined error')
    axs[0].set_xticks(hs, labels=[f'{h:.3f}' for h in hs])
    axs[0].tick_params(axis='x', which='minor', labelbottom=False)
    axs[0].grid(True, which='both', alpha=.25); axs[0].legend()
    field=axs[1].tripcolor(points[:, 0], points[:, 1], triangles, sol.values, shading='gouraud', cmap='magma')
    axs[1].set_aspect('equal'); axs[1].set(xlabel='x', ylabel='y', title='Computed P1 FEM solution (finest mesh)')
    fig.colorbar(field, ax=axs[1], label='u_h')
    fig.tight_layout(); fig.savefig(out/'convergence.png', dpi=180); plt.close(fig)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--config', type=Path, default=ROOT/'experiments/configs/disk_validation.json')
    args = parser.parse_args()
    run(json.loads(args.config.read_text(encoding='utf-8')))
