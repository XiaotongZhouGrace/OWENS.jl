"""Compare blade 1 in rotor coordinates over turns 150 through 183."""
from pathlib import Path
import csv, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from study_typography import apply_typography
apply_typography()
from scipy.interpolate import interp1d

root = Path(__file__).resolve().parents[1]/'results'/'diagnostics'
test = '--test' in sys.argv
cases = [(35,60)] if test else [(35,60),(70,60),(140,60),(70,120),(140,120)]
angles = np.arange(360)
stations = np.array([5,10,25,50,75,90,92.5,95])/100
colors = ['#0072B2','#D55E00','#009973','#D55E00','#009973']
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig, axes = plt.subplots(2,2,figsize=(9,7),layout='constrained')
summary, spatial, profiles, cycles = [],[],[],[]
def save(name,header,rows):
    with (root/(('test_' if test else '')+name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split(','))
        w.writerows(rows)
def amp(y):
    return 2*abs(np.fft.rfft(y,axis=0)[1])/len(y)
def rms(y):
    return np.sqrt(np.mean(y*y,axis=0))
for j,(s,e) in enumerate(cases):
    p=root/f'S{s}_E{e}_{2 if test else 300}s'
    b=np.loadtxt(p/'baseline.csv',delimiter=',',skiprows=1)
    m=np.loadtxt(p/'mesh.csv',delimiter=',')
    h=np.loadtxt(p/'slices.csv')
    z=m[:,1]
    mid=(z[1:]+z[:-1])/2
    raw=np.fromfile(p/'raw.bin').reshape(-1,2+2*s)
    k=np.fromfile(p/'curvature.bin').reshape(len(raw),-1)
    nod=np.fromfile(p/'nodes.bin').reshape(len(raw),len(z),6)
    assert len(b)==(160 if test else 24000)
    b=b[-len(raw):]
    np.testing.assert_allclose(raw[:,0]+.0125,b[:,0],atol=1e-8)
    np.testing.assert_allclose(k[:,-6],b[:,5],atol=1e-12)
    a=b[:,1]/(2*np.pi)
    assert np.all(np.diff(a)>0)
    turns=np.array([0]) if test else np.arange(149,183)
    grid=turns[:,None]+angles/360
    if test: grid=grid+.01
    def phase(y):
        return interp1d(a,y,axis=0,bounds_error=True)(grid).mean(axis=0)
    n,t=np.split(phase(raw[:,2:]),2,axis=1)
    f=phase(nod)
    cur=phase(k)*1e6
    y=interp1d(mid,cur,axis=1)(stations)
    # Reconstruct a midpoint estimate on the piecewise-linear blade centreline.
    # Blade 1 lies in x-z. Local normal projects along (dz,0,-dx).
    xyz=m[:,2:5]-m[0,2:5]
    edges=np.linspace(0,1,s+1)
    pts=interp1d(z,xyz,axis=0)(edges)
    np.testing.assert_allclose(h,(edges[1:]+edges[:-1])/2,atol=1e-7)
    d=np.diff(pts,axis=0)
    force=np.stack([n*d[:,2],-t*np.linalg.norm(d,axis=1),-n*d[:,0]],axis=-1)
    F=force.sum(axis=1)
    M=np.cross((pts[1:]+pts[:-1])/2,force).sum(axis=1)
    G=f[:,:,:3].sum(axis=1)
    L=(np.cross(xyz,f[:,:,:3])+f[:,:,3:]).sum(axis=1)
    print(s,e,'Fx/M_y 1P',amp(F)[0],amp(G)[0],amp(M)[1],amp(L)[1], 'curvature',np.std(y,axis=0))
    mask=(a>=149)&(a<183) if not test else a>0
    ta,tb=np.interp([149,183],a,b[:,0]) if not test else b[[0,-1],0]
    stamps=np.r_[ta,b[mask,0],tb]
    power=np.trapezoid(np.interp(stamps,b[:,0],b[:,-1]),stamps)/(tb-ta)
    summary.append([s,e,len(mid),power,amp(F)[0],amp(G)[0],amp(M)[1],amp(L)[1],
        rms(G-F)[0],rms(L-M)[1],np.std(y[:,6]),amp(y)[6],np.max(abs(raw[:,1]-b[:,1]))])
    for u,v in zip(stations,y.T):
        spatial.append([s,e,100*u,v.mean(),v.std(),np.ptp(v),amp(v),v.argmin(),v.argmax()])
    for deg in [0,90,107,180,270]:
        for kind,zz,v in [('normal_N_per_m',h,n),('tangential_N_per_m',h,t),('node_Fx_N',z,f[:,:,0]),('node_Fy_N',z,f[:,:,1]),('node_Fz_N',z,f[:,:,2]),('kappa_y_micro_per_m',mid,cur)]:
            profiles.extend([s,e,deg,kind,100*u,w] for u,w in zip(zz,v[deg]))
    cycles.extend([s,e,i,*F[i],*G[i],*M[i],*L[i],*y[i]] for i in angles)
    kw=dict(label=f'{s} / {e}',color=colors[j],lw=1.55,ls='-' if e==60 else '--')
    if e==60:
        axes[0,0].plot(n[107]/1000,h*100,**kw)
        axes[0,1].plot(f[107,:,0]/1000,z*100,**kw)
    axes[1,0].plot(cur.std(axis=0),mid*100,**kw)
    axes[1,1].plot(angles,y[:,6],**kw)
save('summary','slices,nbelem,actual_elements,mean_power_kW,raw_Fx_1P_N,node_Fx_1P_N,raw_My_1P_Nm,node_My_1P_Nm,Fx_difference_rms_N,My_difference_rms_Nm,kappa92p5_std_micro_per_m,kappa92p5_1P_micro_per_m,max_angle_gap_rad',summary)
save('stations','slices,nbelem,height_pct,mean_micro_per_m,std_micro_per_m,range_micro_per_m,1P_micro_per_m,min_deg,max_deg',spatial)
save('profiles','slices,nbelem,deg,channel,height_pct,value',profiles)
save('cycles','slices,nbelem,deg,'+','.join(kind+'_'+q for kind in ('raw_F_N','node_F_N','raw_M_Nm','node_M_Nm') for q in 'xyz')+','+','.join(f'kappa_{u*100:g}pct_micro_per_m' for u in stations),cycles)
for ax,title,xlabel in zip(axes.flat,['(a) Normal Load at 107°','(b) Nodal Load at 107°','(c) Cyclic Curvature','(d) Curvature at 92.5% Height'],['Normal Load (kN/m)','Nodal Force, $F_x$ (kN)',r'Curvature STD ($10^{-6}$ m$^{-1}$)','Rotor Azimuth (°)']):
    ax.set_title(title,loc='left',fontsize=11)
    ax.set_xlabel(xlabel)
    ax.grid(alpha=.18)
    if ax!=axes[1,1]:
        ax.set_ylabel('Blade Height (%)')
        ax.set_ylim(0,100)
axes[1,1].set_ylabel(r'$\kappa_y$ ($10^{-6}$ m$^{-1}$)')
axes[1,1].set_xticks(np.arange(0,361,90))
axes[1,1].set_xlim(0,360)
axes[1,1].legend(title='Slices / nbelem',frameon=False,fontsize=8,ncol=2)
fig.savefig(root/('test.png' if test else 'diagnostics.png'),dpi=350)
