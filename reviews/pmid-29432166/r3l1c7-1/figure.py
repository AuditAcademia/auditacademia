"""Separate check from vector plots in Figure S11. No registry records required."""
import csv
from hashlib import sha256
from pathlib import Path
import sys

import fitz
import numpy as np
from scipy.optimize import minimize_scalar


def read(path):
    content = Path(path).read_bytes()
    print(Path(path).name, sha256(content).hexdigest(), file=sys.stderr)
    return content


def plots(doc):
    row = 1
    for page in doc:
        paths = page.get_drawings()
        parts = page.get_text().strip().replace('−','-').split('Incidence\n')
        starts = [j for j,v in enumerate(paths) if v['color']==(0.,1.,0.)]
        assert len(starts) == len(parts)-1
        for k,i in enumerate(starts):
            row += 1
            # Three fit lines, 84 blue dots, 84 error bars and 84 outlines.
            marks = paths[i+3:i+87]
            assert all(v['fill']==(0.,0.,1.) and len(v['items'])==4 for v in marks)
            xy = np.array([[(v['rect'].x0+v['rect'].x1)/2,
                            (v['rect'].y0+v['rect'].y1)/2] for v in marks])
            ticks = []
            for j in range(i+256,i+266):
                u = paths[j]['rect']
                if u.width > 20:
                    break
                if u.height < .1:
                    ticks.append(u.y0)
            age0, age90 = paths[j+1]['rect'].x0, paths[j+3]['rect'].x0
            age = (xy[:,0]-age0)*90/(age90-age0)
            assert max(abs(age-np.arange(84))) < .01
            y = xy[:,1]
            off = y >= paths[i+255]['rect'].y1-.004
            labels = list(map(float,parts[k].strip().splitlines()[int(k>0):-4]))
            assert len(ticks)==len(labels)
            title = parts[k+1].splitlines()[0]
            if len(ticks)>1:
                scale = np.polyfit(np.log(labels),ticks,1)[0]
            else:
                # Three panels give a single y tick. Use vertical span of
                # the IM-I line over 67 years only to calibrate their scale.
                assert row in (73,74,82)
                scale = -paths[i+2]['rect'].height/(67*.044)
            rates = np.round(labels[0]*np.exp((y-ticks[0])/scale),1)
            rates[off] = 0
            yield row,title,np.arange(84),rates
    assert row == 102


def models(t,y,alpha=.044):
    # Least squares on natural log rates. Profile out the additive intercept.
    u, x, z = np.log(y), np.log(t), np.exp(-alpha*t)
    total = np.var(u)

    def loss(b):
        resid = u+np.log(abs(np.expm1(z*b))) if b else u-alpha*t
        return np.var(resid)/total

    grid = [-2000,-800,-300,-100,-50,-20,-10,-5,-2,-1,0,1,5,10,15,20,25,35,50,80]
    i = np.argmin([loss(b) for b in grid])
    lo,hi = grid[max(0,i-1)],grid[min(len(grid)-1,i+1)]
    opt = minimize_scalar(loss,method='bounded',bounds=(lo,hi))
    return 1-loss(0),1-opt.fun,np.corrcoef(u,x)[0,1]**2


def combined(t,y,alpha):
    u, x, z = np.log(y), np.log(t), np.exp(-alpha*t)

    def fit(b):
        v = u+np.log(abs(np.expm1(z*b))) if b else u-alpha*t
        gamma = np.polyfit(x,v,1)[0]
        return np.var(v-gamma*x)/np.var(u), gamma+1

    # Positive local solution compared to one explicit feasible negative B.
    b = minimize_scalar(lambda b:fit(b)[0], bounds=(.001,25),method='bounded').x
    for candidate in (b,-1000.):
        err, count = fit(candidate)
        print('CRC starting at', t[0], 'alpha', alpha, 'B',round(candidate,4),
              'gamma+1',round(count,5),'R2',round(1-err,7))


if __name__=='__main__':
    panels = list(plots(fitz.open(stream=read(sys.argv[1]),filetype='pdf')))
    if '--ages' in sys.argv:
        print('row,excluded_ages_within_16_to_83')
        for j,name,t,rates in panels:
            print(str(j)+','+' '.join(map(str,t[(t>=16)&(rates==0)])))
        sys.exit()
    ref = list(csv.DictReader(read(Path(__file__).with_name('results.csv')).decode().splitlines()))
    assert len(ref)==len(panels)
    for start in (16,18,19):
        fits = []
        for (j,name,t,rates),row in zip(panels,ref):
            assert row['site'].startswith(name) and int(row['row'])==j
            m = (t>=start)&(rates>0)
            if start==16:
                assert sum(m)==int(row['n'])
            fits.append(models(t[m],rates[m]))
            if j==17:
                combined(t[m],rates[m],.044)
                if start==18:
                    combined(t[m],rates[m],.033)
        v = np.array(fits)
        print('Start',start,'above .95 for IM-I, IM-II, PLM', (v>.95).sum(axis=0).tolist(),
              'both IM-II and PLM',sum(np.minimum(v[:,1],v[:,2])>.95))
        print('CRC',np.round(v[15],7).tolist())
        if start==16:
            for i,k in enumerate(('standard','IM_II','PLM')):
                diff = abs(v[:,i]-np.array([float(x[k]) for x in ref]))
                print('Max absolute difference from',k,format(max(diff),'.4g'))
                assert max(diff)<.0001
