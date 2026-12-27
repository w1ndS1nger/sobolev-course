"""Constrained PSLG meshing and residual estimators, preserving all islands."""
import triangle
import numpy as np
from shapely.geometry import Polygon
from fem import element_geometry

def components(domain):
    return [domain] if domain.geom_type=='Polygon' else list(domain.geoms)

def mesh_polygon(domain,max_area=.0008):
    pieces=[]
    for poly in components(domain):
        vertices=[]; segments=[]; holes=[]
        for ring in [poly.exterior,*poly.interiors]:
            p=np.asarray(ring.coords)[:-1]; offset=len(vertices)
            vertices.extend(p); segments.extend([[offset+i,offset+(i+1)%len(p)] for i in range(len(p))])
        for ring in poly.interiors:
            holes.append(list(Polygon(ring).representative_point().coords)[0])
        data={'vertices':np.asarray(vertices),'segments':np.asarray(segments)}
        if holes:data['holes']=np.asarray(holes)
        pieces.append(triangle.triangulate(data,f'pq28a{max_area:.12f}Q'))
    return pieces

def merge_mesh(pieces):
    points=[];triangles=[];boundary=[];offset=0
    for m in pieces:
        points.extend(m['vertices']);triangles.extend(m['triangles']+offset)
        boundary.extend(np.flatnonzero(m['vertex_markers'].ravel()!=0)+offset)
        offset+=len(m['vertices'])
    return np.asarray(points),np.asarray(triangles),np.asarray(boundary)

def validate_mesh(points,triangles,boundary,domain):
    areas,_=element_geometry(points,triangles)
    edges=np.sort(np.concatenate([triangles[:,[0,1]],triangles[:,[1,2]],triangles[:,[2,0]]]),axis=1)
    unique,counts=np.unique(edges,axis=0,return_counts=True)
    assert np.all(np.isin(counts,[1,2]))
    assert np.array_equal(np.unique(unique[counts==1]),np.sort(boundary))
    assert abs(areas.sum()-domain.area)<1e-9
    return {'area_error':float(abs(areas.sum()-domain.area)), 'components':len(components(domain)),
            'boundary_nodes':len(boundary),'triangles':len(triangles),'min_area':float(areas.min())}

def residual_estimator(points,triangles,solution,source=1.):
    # P1 element Laplacian is zero. eta_K^2 = h_K² ||f||²_K + half sum h_e ||jump||²_e.
    p=points[triangles]
    lengths=np.stack([np.linalg.norm(p[:,1]-p[:,0],axis=1),np.linalg.norm(p[:,2]-p[:,1],axis=1),np.linalg.norm(p[:,0]-p[:,2],axis=1)],axis=1)
    eta2=lengths.max(axis=1)**2*solution.areas*float(source)**2
    grad=np.einsum('ti,tij->tj',solution.values[triangles],solution.gradients)
    adjacency={}
    for k,tri in enumerate(triangles):
        for i,j in [(0,1),(1,2),(2,0)]:
            edge=tuple(sorted((int(tri[i]),int(tri[j]))))
            if edge in adjacency:
                other=adjacency.pop(edge)
                tangent=points[edge[1]]-points[edge[0]]
                length=np.linalg.norm(tangent); normal=np.array([-tangent[1],tangent[0]])/length
                term=.5*length**2*float(np.dot(grad[k]-grad[other],normal))**2
                eta2[k]+=term;eta2[other]+=term
            else:adjacency[edge]=k
    return eta2

def refine_marked(pieces,eta2,theta=.5):
    order=np.argsort(eta2)[::-1]
    count=int(np.searchsorted(np.cumsum(eta2[order]),theta*eta2.sum()))+1
    marked=set(order[:count].tolist());offset=0;new=[]
    for m in pieces:
        areas,_=element_geometry(m['vertices'],m['triangles'])
        limits=areas*1.001
        local=[i for i in range(len(areas)) if i+offset in marked]
        limits[local]=areas[local]/2.1
        data=dict(m);data['triangle_max_area']=limits
        new.append(triangle.triangulate(data,'rpq28aQ'))
        offset+=len(areas)
    return new,count
