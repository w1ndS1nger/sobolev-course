"""Small conforming P1 FEM kernel; NumPy/SciPy, no mesh package required."""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

# Degree-four Dunavant rule: weights sum to one (multiply by triangle area).
_a, _b = 0.445948490915965, 0.091576213509771
BARY = np.array([[1-2*_a, _a, _a], [_a, 1-2*_a, _a], [_a, _a, 1-2*_a],
                 [1-2*_b, _b, _b], [_b, 1-2*_b, _b], [_b, _b, 1-2*_b]])
WEIGHTS = np.array([0.223381589678011]*3 + [0.109951743655322]*3)


@dataclass
class Solution:
    values: np.ndarray
    stiffness: object
    load: np.ndarray
    areas: np.ndarray
    gradients: np.ndarray
    free: np.ndarray


def element_geometry(points, triangles):
    p = points[triangles]
    determinant = ((p[:, 1, 0]-p[:, 0, 0])*(p[:, 2, 1]-p[:, 0, 1])
                   -(p[:, 2, 0]-p[:, 0, 0])*(p[:, 1, 1]-p[:, 0, 1]))
    if np.any(np.abs(determinant) < 1e-15):
        raise ValueError('Degenerate triangle')
    gradients = np.stack([p[:, [1, 2, 0], 1]-p[:, [2, 0, 1], 1],
                          p[:, [2, 0, 1], 0]-p[:, [1, 2, 0], 0]], axis=2)
    gradients /= determinant[:, None, None]
    return np.abs(determinant)/2, gradients


def solve_poisson(points, triangles, boundary_nodes, source=1.0, boundary_value=0.0):
    """Solve -Delta u=f with strong Dirichlet values on boundary_nodes."""
    areas, gradients = element_geometry(points, triangles)
    local = areas[:, None, None]*np.einsum('tik,tjk->tij', gradients, gradients)
    rows = np.broadcast_to(triangles[:, :, None], local.shape).ravel()
    cols = np.broadcast_to(triangles[:, None, :], local.shape).ravel()
    matrix = coo_matrix((local.ravel(), (rows, cols)), shape=(len(points), len(points))).tocsr()
    if callable(source):
        quadrature_points = np.einsum('qi,tij->tqj', BARY, points[triangles])
        f = np.broadcast_to(source(quadrature_points), quadrature_points.shape[:-1])
        local_load = areas[:, None]*np.einsum('tq,q,qi->ti', f, WEIGHTS, BARY)
    else:
        local_load = np.broadcast_to(areas[:, None]*float(source)/3, triangles.shape)
    load = np.zeros(len(points))
    np.add.at(load, triangles.ravel(), local_load.ravel())
    values = np.zeros(len(points))
    values[boundary_nodes] = boundary_value(points[boundary_nodes]) if callable(boundary_value) else boundary_value
    free = np.setdiff1d(np.arange(len(points)), boundary_nodes)
    values[free] = spsolve(matrix[free][:, free], load[free]-matrix[free]@values)
    return Solution(values, matrix, load, areas, gradients, free)


def error_norms(points, triangles, solution, exact, exact_gradient):
    qpoints = np.einsum('qi,tij->tqj', BARY, points[triangles])
    uq = np.einsum('qi,ti->tq', BARY, solution.values[triangles])
    grad = np.einsum('ti,tij->tj', solution.values[triangles], solution.gradients)
    l2sq = np.einsum('t,q,tq->', solution.areas, WEIGHTS, (uq-exact(qpoints))**2)
    h1sq = np.einsum('t,q,tq->', solution.areas, WEIGHTS,
                     np.sum((grad[:, None, :]-exact_gradient(qpoints))**2, axis=-1))
    return float(np.sqrt(l2sq)), float(np.sqrt(h1sq))
