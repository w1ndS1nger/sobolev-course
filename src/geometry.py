"""A symmetric, unit-area heart with a true straight-sided reentrant corner.

Angles are domain INTERIOR angles in degrees. Coordinates are dimensionless.
The returned polygon is counterclockwise and does not repeat its first vertex.
"""
from __future__ import annotations

import numpy as np
from numpy.polynomial.legendre import leggauss


def segments(alpha_deg: float, straight_length: float = 0.25) -> list[np.ndarray]:
    """Clockwise line/cubic segments of the unscaled boundary.

    P=(0,.45), B=(0,-1), R=(1,.30), d=(sin(beta/2),cos(beta/2)).
    Right half: P--Q; cubic (Q,Q+.4d,R+(0,.35),R);
    cubic (R,R+(0,-.5),B+(.35,.35),B). Mirror for left half.
    Q=P+straight_length*d. Joins have matching tangent directions.
    """
    if not 180.0 < alpha_deg < 360.0:
        raise ValueError("alpha_deg must lie strictly between 180 and 360")
    if not 0.0 < straight_length <= 0.4:
        raise ValueError("straight_length must lie in (0, 0.4]")
    b = np.deg2rad((360.0 - alpha_deg) / 2.0)
    d = np.array([np.sin(b), np.cos(b)])
    p, r, bottom = np.array([0., .45]), np.array([1., .30]), np.array([0., -1.])
    q = p + straight_length*d
    right = [np.array([p, q]), np.array([q, q+.4*d, r+[0., .35], r]),
             np.array([r, r+[0., -.5], bottom+[.35, .35], bottom])]
    left = [s[::-1]*[-1., 1.] for s in right[::-1]]
    return right + left


def evaluate(control: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    t = np.asarray(t)[:, None]
    if len(control) == 2:
        return (1-t)*control[0]+t*control[1], np.broadcast_to(control[1]-control[0], (len(t),2))
    p0,p1,p2,p3 = control
    xy=(1-t)**3*p0+3*(1-t)**2*t*p1+3*(1-t)*t**2*p2+t**3*p3
    derivative=3*((1-t)**2*(p1-p0)+2*(1-t)*t*(p2-p1)+t**2*(p3-p2))
    return xy,derivative


def curved_area(curves: list[np.ndarray]) -> float:
    """Green's formula; 4-point Gaussian rule is exact for cubic segments."""
    nodes, weights = leggauss(4)
    total=0.
    for control in curves:
        p,d=evaluate(control,(nodes+1)/2)
        total+=np.dot(weights,(p[:,0]*d[:,1]-p[:,1]*d[:,0]))/4
    return abs(float(total))


def polygon_area(points: np.ndarray) -> float:
    q=np.roll(points,-1,axis=0)
    return float(np.sum(points[:,0]*q[:,1]-points[:,1]*q[:,0])/2)


def heart_polygon(alpha_deg: float, samples_per_curve: int = 64,
                  target_area: float = 1., straight_length: float = .25) -> tuple[np.ndarray, dict]:
    if samples_per_curve < 2 or target_area <= 0:
        raise ValueError("samples_per_curve >= 2 and target_area > 0 are required")
    curves=segments(alpha_deg, straight_length)
    raw_area=curved_area(curves)
    scale=np.sqrt(target_area/raw_area)
    # Keep the true line whole: no rounded or Bezier approximation of the notch.
    pieces=[evaluate(c,np.linspace(0,1,2 if len(c)==2 else samples_per_curve+1)[:-1])[0] for c in curves]
    points=np.concatenate(pieces)*scale
    points=points[::-1].copy()
    return points, {"alpha_deg":float(alpha_deg), "target_curved_area":target_area,
                   "unscaled_curved_area":raw_area, "normalization_scale":float(scale),
                   "polygon_area":polygon_area(points), "top_corner":[0.,float(.45*scale)],
                   "straight_length_scaled":float(straight_length*scale),
                   "samples_per_curve":samples_per_curve}


def is_simple_polygon(points: np.ndarray, tolerance: float = 1e-12) -> bool:
    """Detect nonadjacent crossings/touches, including collinear overlap."""
    q=np.roll(points,-1,axis=0)
    def cross(a,b): return a[...,0]*b[...,1]-a[...,1]*b[...,0]
    n=len(points)
    for i in range(n):
        ids=np.arange(i+2,n)
        if i==0: ids=ids[ids!=n-1]
        if not len(ids): continue
        a,b=points[i],q[i]; c,d=points[ids],q[ids]
        o1=cross(b-a,c-a); o2=cross(b-a,d-a)
        o3=cross(d-c,a-c); o4=cross(d-c,b-c)
        boxes=np.all(np.maximum(np.minimum(a,b),np.minimum(c,d)) <=
                     np.minimum(np.maximum(a,b),np.maximum(c,d))+tolerance,axis=1)
        if np.any(boxes & (o1*o2<=tolerance**2) & (o3*o4<=tolerance**2)):
            return False
    return True
