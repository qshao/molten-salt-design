"""Quality gates and paired model comparisons over matching enthalpy offsets."""
import argparse
from collections import Counter
import numpy as np
from pathlib import Path
from vapors import HERE,OUT,read,save
from window_design import LABELS,CP,SE,COLD,DS,array
from joint_grid import CENTER,SCALE,HEADER

def original_name(key):
    if '_' in key:
        tag,m,n=key.split('_')
        return f'{tag}_Li17.75_K36.75_m{m}_n{n}'
    return {'inverse':'inverse_square','closed1':'closed_F','closed2':'closed_two'}[key]

def check(data,size=21,pilot=None):
    assert len(data)==size*size*len(LABELS)
    matrix={(r['name'],int(r['i']),int(r['j'])):r for r in data}
    assert set(matrix)=={(name,i,j) for name in LABELS for i in range(size) for j in range(size)}
    original={r['case']:r for p in ['vibration','coordination'] for r in read(HERE.parent/'ordering'/f'{p}_scores.csv')}
    for r in data:
        assert set(r)==set(HEADER)
        coords=[float(r['z1176']),float(r['z1360'])]
        assert np.allclose(coords,np.linspace(-1,1,size)[[int(r['i']),int(r['j'])]])
        h=CENTER+SCALE*coords
        assert np.allclose(h,[float(r['H1176']),float(r['H1360'])])
        assert abs(float(r['hot'])-(h[1]-h[0])/184)<1.e-10
        if r['state']!='ok':
            assert r['state'] in ['no_unique_root','nonpositive_increment']
            continue
        for f in HEADER[10:]:
            if r['name']=='inverse' and f in ['h','J']:continue
            assert np.isfinite(float(r[f]))
        assert float(r['min_CpE'])>0
        for x,y in [('phi_rms','phi_max'),('H_rms','H_max'),('db_rms','db_max'),
                    ('act_rms983','act_max983'),('delta_cp_rms','delta_cp_max'),('cp_anl_rms','cp_anl_max')]:
            assert 0<=float(r[x])<=float(r[y])
    for name in LABELS:
        a=matrix[name,size//2,size//2]
        b=original[original_name(name)]
        for x,y in zip('phi_rms phi_max H_rms H_max h_fus ANL_K direct_Cp pooled_excess window_diff'.split(),
                       'LiK_RMS LiK_worst H1121_RMS H1121_worst Hfus ANL_K direct_Cp pooled_CpE difference'.split()):
            assert abs(float(a[x])-float(b[y]))<1.e-5,(name,x,a[x],b[y])
    if pilot:
        small=read(pilot)
        assert len(small)==9*len(LABELS)
        for a in small:
            b=matrix[a['name'],int(a['i'])*(size//2),int(a['j'])*(size//2)]
            assert a['state']==b['state']
            for k in HEADER[3:]:
                if k=='state' or a[k]==b[k]:continue
                assert np.isclose(float(a[k]),float(b[k]),rtol=1.e-7,atol=1.e-6,equal_nan=True)
    return matrix

def summarize(rows,size=21,pilot=None,write=True):
    matrix=check(rows,size,pilot)
    summary=[]
    ranges=[]
    wins=[]
    metrics=['phi_rms','phi_max','H_rms','H_max','db_rms','db_max',
             'cp_anl_rms','cp_anl_max','delta_cp_rms','delta_cp_max','act_rms983','act_max983']
    print('status',Counter(r['state'] for r in rows))
    print('name ok direct pooled both single_peak >1turn fusion_closer phase_better H_better both_better')
    for key in LABELS:
        valid=[r for r in rows if r['name']==key and r['state']=='ok']
        other=[matrix['inverse',int(r['i']),int(r['j'])] for r in valid]
        assert all(r['state']=='ok' for r in other)
        direct=abs(array(valid,'direct_Cp')-CP)<=SE
        pooled=abs(array(valid,'pooled_excess')-COLD)<=DS
        heat=abs(array(valid,'h_fus')-18051)
        anl=abs(array(valid,'ANL_K')-749.05)<=2.1
        diff=heat-abs(array(other,'h_fus')-18051)
        center=matrix[key,size//2,size//2]
        turn=array(valid,'turns')
        better={}
        for f in metrics:
            d=array(valid,f)-array(other,f)
            better[f]=d< -1.e-7
            wins.append([key,f,len(d),sum(better[f]),sum(abs(d)<=1.e-7),d.min(),np.median(d),d.max()])
        phase=better['phi_rms']&better['phi_max']
        H=better['H_rms']&better['H_max']
        row=[key,len(valid),sum(direct),sum(pooled),sum(direct&pooled),sum(turn==1),sum(turn>1),
             sum(diff< -1.e-7),sum(phase),sum(H),sum(phase&H),sum(anl),sum(diff< -1.e-7)-sum((diff< -1.e-7)&~pooled)]
        summary.append(row)
        print(*row)
        for f in HEADER[12:]:
            v=array(valid,f)
            ranges.append([key,f,float(center[f]),min(v),np.median(v),max(v)])
        ranges.append([key,'abs_fusion_error',abs(float(center['h_fus'])-18051),min(heat),np.median(heat),max(heat)])
    if write:
        save('grid_summary.csv','name valid direct pooled both single_turn multi_turn closer_fusion better_phase better_H better_phase_and_H ANL_inside closer_fusion_and_pooled',summary)
        save('grid_ranges.csv','name metric center min median max',ranges)
        save('grid_paired.csv','name metric n wins ties min_delta median_delta max_delta',wins)
    return summary

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--pilot',type=Path)
    args=parser.parse_args()
    summarize(read(OUT/'joint_21.csv'),pilot=args.pilot)
