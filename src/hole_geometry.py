"""Seven-segment rectangular-stroke holes, matching the interactive viewer."""
from shapely.geometry import box
from shapely.ops import unary_union
from shapely.affinity import translate, scale

SEGMENTS = {'0':'abcdef','1':'bc','2':'abged','3':'abgcd','4':'fgbc','5':'afgcd'}

def digit_holes(text, size=.25, thickness=.12, center=(0.,-.10)):
    if not text:
        return None
    t=thickness
    shapes={'a':box(0,.5-t/2,.6,.5+t/2),'g':box(0,-t/2,.6,t/2),
            'd':box(0,-.5-t/2,.6,-.5+t/2),'b':box(.6-t/2,0,.6+t/2,.5),
            'c':box(.6-t/2,-.5,.6+t/2,0),'f':box(-t/2,0,t/2,.5),
            'e':box(-t/2,-.5,t/2,0)}
    if size<=0 or not 0<t<.3:
        raise ValueError('size>0 and 0<thickness<.3 required')
    union=unary_union([translate(shapes[s],xoff=.85*i) for i,d in enumerate(text) for s in SEGMENTS[d]])
    x0,y0,x1,y1=union.bounds
    union=translate(union,xoff=-(x0+x1)/2,yoff=-(y0+y1)/2)
    return translate(scale(union,xfact=size,yfact=size,origin=(0,0)),xoff=center[0],yoff=center[1])
