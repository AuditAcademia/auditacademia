"""Independent regression and deterministic sensitivity checks. Python 3.10+, no network or packages."""
from pathlib import Path
from statistics import mean
from itertools import product
from math import log10, sqrt, hypot
import json, sys

def fit(x,y):
    x0,y0=mean(x),mean(y)
    b=sum((u-x0)*(v-y0) for u,v in zip(x,y))/sum((u-x0)**2 for u in x)
    return b,y0-b*x0

def r2(x,y,b):
    pred=[mean(y)+b*(u-mean(x)) for u in x]
    return 1-sum((u-v)**2 for u,v in zip(pred,y))/sum((v-mean(y))**2 for v in y)

def omitted(x,y):
    vals=[fit(x[:i]+x[i+1:],y[:i]+y[i+1:])[0] for i in range(len(x))]
    return [min(vals),max(vals)]

def corner_floor(x,y,dx,dy):
    # For a positive candidate b, the OLS numerator minus b times the denominator
    # is concave in x for fixed y, linear in y for fixed x. Its minimum over
    # an axis-aligned box is attained at a corner. Minimize y analytically.
    assert x[-1]-x[0]>2*dx
    best=float('inf')
    for shifts in product((-dx,dx),repeat=len(x)):
        u=[p+q for p,q in zip(x,shifts)]
        center=mean(u)
        v=[p+dy if q<center else p-dy for p,q in zip(y,u)]
        best=min(best,fit(u,v)[0])
    assert best>0
    return best

def panel(a):
    # Axis tilt: x' = column - lean*(row - reference row), likewise y'.
    lean=fit(*zip(*a['vertical']))[0]
    tilt=fit(*zip(*a['horizontal']))[0]
    sx,cx=fit(a['xt'],[1.4+.1*i for i in range(6)])
    sy,cy=fit(a['yt'],range(4))
    assert sx>0>sy
    row,col=a['slice']
    u,v,r=map(list,zip(*a['dots']))
    rawx=[cx+sx*i for i in u]
    rawy=[cy+sy*i for i in v]
    x=[p-sx*lean*(j-row) for p,j in zip(rawx,v)]
    y=[p-sy*tilt*(i-col) for p,i in zip(rawy,u)]
    age=[72.5-5*i for i in reversed(range(len(x)))]
    mid=list(map(log10,age))
    b=fit(mid,y)[0]
    centered=[z-mean(mid) for z in mid]
    bound=abs(sy)*sum(map(abs,centered))/sum(z*z for z in centered)
    tab=a['table']
    d=dict(label=a['label'],table=tab,who=a['who'],ages=age,log_age=x,log_rate=y,
           pixels_per_decade=-1/sy,raw_xy=fit(rawx,rawy)[0],plotted=fit(x,y)[0],midpoint=b,
           r2=r2(mid,y,b),r2_six=r2(mid,y,6),r2_table=r2(mid,y,tab) if tab else None,
           omit_one=omitted(mid,y),core_px=max(r),per_px=bound,min_at_radius=b-bound*max(r),
           px_to_table=abs(b-tab)/bound if tab else None)
    if a['label']=='Rectum M':
        # Any simultaneous displacement in a disk in *native* pixel coordinates.
        # C is the centering operator. Test F = x'C(y - target*x) at the upper
        # rounding boundary. C is an orthogonal projection with norm 1.
        target=5.625
        xx=[z-mean(x) for z in x]
        yy=[z-mean(y) for z in y]
        A,B=(sx,-sx*lean),(-sy*tilt,sy)
        radius=max(r)
        start=sum(i*(j-target*i) for i,j in zip(xx,yy))
        linear=radius*sum(hypot(*[(j-2*target*i)*u+i*v for u,v in zip(A,B)])
                          for i,j in zip(xx,yy))
        dx=sqrt(len(x))*radius*hypot(*A)
        dy=sqrt(len(x))*radius*hypot(*B)
        quadratic=dx*(dy+target*dx)
        margin=start-linear-quadratic
        denom=(sqrt(sum(i*i for i in xx))+dx)**2
        assert margin>0
        d['disk']=dict(target=target,start=start,linear=linear,quadratic=quadratic,
                       margin=margin,denominator_upper=denom,slope_lower=target+margin/denom)
        d.update(box_2=corner_floor(x,y,2*sx,-2*sy),
                 box_core=corner_floor(x,y,max(r)*sx,-max(r)*sy),
                 omit_plotted=omitted(x,y),doubling=[2**k for k in (tab,d['plotted'],b)])
    return d

def calculate():
    panels=list(map(panel,json.loads(Path(__file__).with_name('marks.json').read_text())))
    assert len(panels)==17 and sum(len(a['ages']) for a in panels)==168
    men=panels[7]
    assert men['label']=='Rectum M'
    # Independent check of the ten log readings supplied as leads.
    given_x=[1.440332,1.509576,1.572217,1.631853,1.683066,1.720354,1.761297,1.802719,1.830230,1.864006]
    given_y=[.456505,.984850,1.282354,1.640259,1.879599,2.165978,2.442313,2.682850,2.911151,3.115043]
    mid=list(map(log10,men['ages']))
    xbar=mean(mid)
    per_px=sum(abs(z-xbar) for z in mid)/sum((z-xbar)**2 for z in mid)/234.49
    m=fit(mid,given_y)[0]
    supplied=dict(plotted=fit(given_x,given_y)[0],midpoint=m,omit_one=omitted(mid,given_y),
                  radius_floor=m-14.3178211*per_px,px_to_table=(m-5.62)/per_px)
    # Table II. The controls are a selected series of patients with other tumors.
    odds=[(p/q)/(93/125) for p,q in zip([0,2,5,93],[18,4,7,125])]
    pred=[1-(1-t/53)**6 for t in [3,11.5,26.5,44.5]]
    assert [round(x,2) for x in odds]==[0,.67,.96,1]
    assert [round(x,2) for x in pred]==[.30,.77,.98,1]
    assert [round(men[k],1) for k in ('midpoint','plotted')]==[6.2,6.1]
    assert men['min_at_radius']>5.62
    return dict(panels=panels,lead_check=supplied,table_II_odds=odds,appendix=pred,
                last_lung_change=10**(panels[9]['log_rate'][-1]-panels[9]['log_rate'][-2])-1,
                sixth_power_change=(72.5/67.5)**6-1)

if __name__=='__main__':
    result=calculate()
    if '--json' in sys.argv:
        print(json.dumps(result,allow_nan=False))
    else:
        print('Panel              N    Table     Plot      Mid    R2-mid    R2-six   Drop low  Drop high')
        for p in result.pop('panels'):
            print(f"{p['label']:17} {len(p['ages']):2d} {str(p['table'] or '-'):>8} {p['plotted']:8.4f} {p['midpoint']:8.4f} {p['r2']:9.5f} {p['r2_six']:9.5f} {p['omit_one'][0]:10.4f} {p['omit_one'][1]:10.4f}")
            if p['label']=='Rectum M':
                result['rectum_m']={k:v for k,v in p.items() if k not in ['log_age','ages','log_rate']}
        for k,v in result.items(): print(k,v)
