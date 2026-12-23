"""Recompute the key comparisons from saved outputs. No simulation engine required."""
import csv
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent
T=R/'transport_static'
def rows(f):
    with open(f,encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))
def dump(path):
    x=np.loadtxt(path,skiprows=9)
    x=x[x[:,0].argsort()]
    assert (x[:,0]==np.arange(1,len(x)+1)).all()
    return x
def gap(x,d,s):
    return x[d,2].mean()-x[s,2].mean()
def group(name):
    return np.array([int(i)-1 for l in (T/'groups.inc').read_text().splitlines()
                       if l.startswith('group '+name+' id ') for i in l.split()[3:]])
def coord(label,typ,xyz,cell):
    # Intramaterial neighbours of contact atoms. Count distances in 3D
    # with in-plane periodic images. Initial structures only.
    z=xyz[:,2]
    di=np.where((typ==1)&(z<z[typ==1].min()+0.15))[0]
    si=np.where((typ==3)&(z>z[typ!=1].max()-0.15))[0]
    counts=[]
    for ids,near,rc in [(di,(typ==1)&(z<z[di].mean()+2.0),1.85),
                         (si,(typ==2)&(z>z[si].mean()-2.4),2.25)]:
        v=(xyz[near][None,:,:]-xyz[ids][:,None,:])@np.linalg.inv(cell)
        v[:,:,:2]-=np.rint(v[:,:,:2])
        length=np.linalg.norm(v@cell,axis=2)
        counts.append(np.unique(((length>1e-5)&(length<rc)).sum(axis=1)).tolist())
    print(label,'initial contact C / Si counts',len(di),len(si),'same-material coordination',counts)
    return di,si
def slab(f,label):
    a=dump(f)
    v=np.array([l.split() for l in f.read_text().splitlines()[5:8]],float)
    m=np.diag(v[:,1]-v[:,0])
    m[0,0]-=v[0,2]
    m[1,0]=v[0,2]
    d,s=coord(label,a[:,1],a[:,2:5]@m,m)
    return a,m,d,s
print('Spacing in A, traction in GPa, force in eV/A, resistance in m2 K/GW.')
e=np.loadtxt(R/'frozen_Top/energies.csv',skiprows=1,delimiter=',')
assert len(e)==22
for j in (1,2):
    i=e[:,j].argmin()
    a,b,c=np.polyfit(e[i-1:i+2,0],e[i-1:i+2,j],2)
    print('Frozen Top',('DFT' if j==1 else 'Morse+C6'),-b/(2*a))
slab(R/'frozen_Top/initial_1p46.dump','Top')
rig=np.loadtxt(T/'rigid_detail.csv',skiprows=1,delimiter=',')
i,=np.where(np.diff(np.sign(rig[:,1]))<0)
assert len(i)==1
j=i[0]
d0=np.interp(0,rig[j:j+2,1][::-1],rig[j:j+2,0][::-1])
x=dump(T/'relaxed.dump')
f0=T/'20nm.morse.data'
a=np.loadtxt(f0,skiprows=17)
assert (x[:,:2]==a[:,:2]).all()
box=np.diag([float(l.split()[1])-float(l.split()[0]) for l in f0.read_text().splitlines()[5:8]])
area=box[0,0]*box[1,1]
d,s=coord('Transport',a[:,1],a[:,2:5],box)
assert set(d)==set(group('PlaneDiamond')) and set(s)==set(group('PlaneSiC'))
f=x[:,5:].copy()
f[np.r_[group('fixed_L'),group('fixed_R')],:2]=0
assert np.linalg.norm(f)<1e-6
df=gap(x[:,2:5],d,s)
print('Transport rigid root, relaxed d, decrease',d0,df,d0-df)
print('Relaxed max free force and traction',np.linalg.norm(f,axis=1).max(),x[x[:,1]==1,7].sum()*160.2176634/area)
print('Contact-plane z SDs (C,Si)',x[d,4].std(),x[s,4].std())
coarse=np.loadtxt(T/'rigid.csv',skiprows=1,delimiter=',')
assert min(abs(coarse[:,0]-df))<1e-7
print('Rigid d and traction close to relaxed d',coarse[abs(coarse[:,0]-df).argmin(),:2])
for groupname in ('nn196','top196'):
    sub=R/'diagnostic'/groupname
    a,m,d,s=slab(sub/'initial.dump',groupname)
    b=dump(sub/'final.dump')
    forces=b[:,5:].copy()
    forces[np.array((sub/'anchors.inc').read_text().split()[3:],int)-1,:2]=0
    fmax=np.linalg.norm(forces,axis=1).max()
    print(groupname,'maximum free force',fmax,'d',gap(b[:,2:5]@m,d,s) if fmax<.01 else 'EXCLUDED - failed convergence')
g=[float(r['gap_mean_A']) for r in rows(R/'NEMD/Fig6_gap_traction_three_seeds.csv') if r['stage']=='NEMD']
print('Fig. 6 NEMD range',min(g),max(g))
s=rows(R/'NEMD/Table2_seed_results.csv')
for case in ['free','fixed0p8','fixed3p6']:
    a=np.array([[float(r[k]) for k in ('gap_NEMD_tail_A','traction_NEMD_tail_GPa','R_m2K_GW')] for r in s
                if r['case']==case and r['model']=='morse' and r['status']=='ok'])
    assert len(a)==3
    print(case,'d / traction / R, mean',a.mean(axis=0),'sample SD',a.std(axis=0,ddof=1))

print('Checking each seed against the archived stage averages')
fig=rows(R/'NEMD/Fig6_gap_traction_three_seeds.csv')
assert len(fig)==10
for row in fig:
    temp,stage=int(row['T0_K']),row['stage']
    label={'NPT':'npt','NEMD':'production'}[stage]
    values=[]
    for seed in range(1,4):
        path=R/'NEMD/raw'/f'T{temp}K'/f'seed{seed}'/f'interface_{label}.dat'
        fields=path.read_text().splitlines()[1].split()[1:]
        a=np.loadtxt(path)
        assert len(a)==50 and np.allclose(np.diff(a[:,fields.index('Time_ps')]),5.0)
        x=a[-25:,[fields.index('PlaneGap_A'),fields.index('Pnormal_GPa')]].mean(axis=0)
        assert np.allclose(x,[float(row[f'gap_seed{seed}_A']),float(row[f'traction_on_diamond_seed{seed}_GPa'])],atol=1e-9,rtol=0)
        values.append(x)
    a=np.asarray(values)
    for stat,val in [('mean',a.mean(axis=0)),('sample_SD',a.std(axis=0,ddof=1))]:
        assert np.allclose(val,[float(row[f'gap_{stat}_A']),float(row[f'traction_on_diamond_{stat}_GPa'])],atol=1e-9,rtol=0)
    print(temp,stage,'mean spacing and traction',a.mean(axis=0),'SD',a.std(axis=0,ddof=1))
print('All 30 stage records match Fig. 6(c,d) data.')
