"""Summarise synchronized rotor and generator signals over complete revolutions."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

out = Path(__file__).resolve().parents[1]/'results'
# Projected area from the SNL34m curved blade profile integrated in aerodynamic_sweep.jl.
area, radius, density, wind = 965.2302635279799, 17.1, 1.225, 10.
def equivalent(y, seconds):
    """Unbinned rainflow ranges, m=3 and one reference cycle per second."""
    y=y[np.r_[True,np.diff(y)!=0]]
    if len(y)<2: return 0.
    stack=[]
    damage=0.
    for v in y[np.r_[True,np.diff(y)[:-1]*np.diff(y)[1:]<0,True]]:
        stack.append(v)
        while len(stack)>=3:
            r=abs(stack[-2]-stack[-3])
            if abs(stack[-1]-stack[-2])<r: break
            if len(stack)==3:
                damage+=r**3/2
                stack.pop(0)
            else:
                damage+=r**3
                del stack[-3:-1]
    return np.cbrt((damage+sum(abs(np.diff(stack))**3)/2)/seconds)

def evaluate(rpm):
    x=np.genfromtxt(out/f'rpm_{rpm}'/'baseline.csv',names=True,delimiter=',')
    assert len(x)==24000 and all(np.isfinite(x[k]).all() for k in x.dtype.names)
    t,z,r=x['time_s'],x['azimuth_rad']/(2*np.pi),x['actual_rpm']
    assert np.allclose(t,np.arange(1,24001)*.0125) and np.all(np.diff(z)>0)
    assert np.allclose(x['target_rpm'],rpm)
    pa,pg=x['aerodynamic_power_kW'],x['generator_mechanical_power_kW']
    assert np.allclose(pg,x['generator_torque_kNm']*x['generator_rpm']*np.pi/30)
    assert np.allclose(pa,x['aerodynamic_torque_kNm']*r*np.pi/30)
    n=int(z[-1])
    prev,a,mid,b=np.interp([n-68,n-34,n-17,n],z,t)
    def window(y,start=a,end=b):
        ts=np.r_[start,t[(t>start)&(t<end)],end]
        return ts,np.interp(ts,t,y)
    def mean(y,start=a,end=b):
        ts,v=window(y,start,end)
        return np.trapezoid(v,ts)/(end-start)
    def proxy(key):
        return equivalent(window(x[key])[1],b-a)
    return dict(target_rpm=rpm,mean_rpm=mean(r),max_full_rpm=r.max(),
        max_last60_rpm=r[t>=240].max(),within_38_full=bool(r.max()<=38),
        within_38_last60=bool(r[t>=240].max()<=38),first_rev=n-33,last_rev=n,
        start_s=a,stop_s=b,rotor_kW=mean(pa),generator_shaft_kW=mean(pg),
        rotor_minus_shaft_kW=mean(pa-pg),cp=1000*mean(pa)/(.5*density*area*wind**3),
        tsr=mean(r)*np.pi/30*radius/wind,rotor_torque_kNm=mean(x['aerodynamic_torque_kNm']),
        generator_torque_kNm=mean(x['generator_torque_kNm']),
        shaft_DEL_kNm=proxy('driveshaft_torque_kNm'),
        equivalent_curvature_per_m=proxy('blade1_flapwise_curvature_per_m'),
        split_difference_kW=abs(mean(pg,a,mid)-mean(pg,mid,b)),
        previous_window_difference_kW=abs(mean(pg,prev,a)-mean(pg)),
        max_tracking_error_rpm=max(abs(r-rpm)))

def report(rows):
    with (out/'power_summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    plt.rcParams.update({'font.family':'serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(2,2,figsize=(9,6.2),layout='constrained')
    specs=[('rotor_kW','(a) Rotor Aerodynamic Power','Power (kW)','#0072B2'),
           ('generator_shaft_kW','(b) Generator Shaft Power','Power (kW)','#D55E00'),
           ('cp','(c) Power Coefficient',r'$C_P$','#008B73'),
           ('rotor_minus_shaft_kW','(d) Rotor Minus Shaft Power','Power Difference (kW)','#8651A3')]
    for ax,(key,title,unit,c) in zip(axs.flat,specs):
        xx='tsr' if key=='cp' else 'target_rpm'
        for valid in (True,False):
            pts=[r for r in rows if r['within_38_full']==valid]
            ax.scatter([r[xx] for r in pts],[r[key] for r in pts],s=40,
                       marker='o' if valid else 'X',color=c if valid else '#676767',
                       label='Within 38 rpm' if valid else 'Exceeded 38 rpm')
        ax.set_title(title,loc='left',fontsize=11)
        ax.set_xlabel('Tip Speed Ratio' if xx=='tsr' else 'Target Rotor Speed (rpm)')
        ax.set_ylabel(unit)
        ax.ticklabel_format(useOffset=False,style='plain')
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.grid(alpha=.18)
        ax.set_axisbelow(True)
    axs[0,1].legend(frameon=False,fontsize=8)
    fig.savefig(out/'power_comparison.png',dpi=450)
if __name__=='__main__':
    report([evaluate(rpm) for rpm in np.arange(36,38.01,.25)])
