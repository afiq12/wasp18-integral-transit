import json, numpy as np, batman
from astropy.io import fits
from scipy.optimize import minimize_scalar
H=json.load(open("hasil_wasp18.json"))
P=H["P_day"]["median"]; T0=H["T0_BJD_TDB"]["median"]-2457000
p=H["Rp_Rs"]["median"]; aR=H["a_Rs"]["median"]; inc=H["inc_deg"]["median"]; u=[H["u1"]["median"],H["u2"]["median"]]
d=fits.open("data/wasp18_s02_lc.fits")[1].data
t,f,q=d["TIME"],d["PDCSAP_FLUX"],d["QUALITY"]; m=(q==0)&np.isfinite(t)&np.isfinite(f)
t,f=t[m].astype(float),f[m].astype(float); f/=np.median(f)
n=np.round((t-T0)/P); dt=t-(T0+n*P)
prm=batman.TransitParams(); prm.t0,prm.per,prm.rp,prm.a,prm.inc,prm.ecc,prm.w,prm.limb_dark,prm.u=0,P,p,aR,inc,0,90,"quadratic",u
rows=[]; TT=[];FF=[]
for k in np.unique(n):
    s=(n==k)&(np.abs(dt)<0.20); oot=s&(np.abs(dt)>0.065)
    if (dt[oot]<0).sum()<25 or (dt[oot]>0).sum()<25 or (s&(np.abs(dt)<=0.065)).sum()<40: continue
    c=np.polyfit(dt[oot],f[oot],2); y=f[s]/np.polyval(c,dt[s]); x=dt[s]
    def chi(sh):
        prm.t0=sh; return np.sum((y-batman.TransitModel(prm,x,supersample_factor=5,exp_time=2/1440).light_curve(prm))**2)
    r=minimize_scalar(chi,bounds=(-0.01,0.01),method="bounded",options={"xatol":1e-7})
    rows.append((int(k), T0+k*P+r.x)); TT.append(x-r.x); FF.append(y)
rows=np.array(rows); n0=rows[0,0]
ep=rows[:,0]-n0; tm=rows[:,1]
A=np.vstack([np.ones_like(ep),ep]).T; c,res,_,_=np.linalg.lstsq(A,tm,rcond=None)
sd=np.std(tm-A@c,ddof=2); cov=sd**2*np.linalg.inv(A.T@A)
print("n transits",len(ep),"P_lin=",c[1],"+-",np.sqrt(cov[1,1]),"scatter s",sd*86400)
np.savetxt("bahan/waktu_tengah_transit.csv",np.c_[ep.astype(int),tm],delimiter=",",header="epoch,t_mid_BTJD",comments="",fmt=["%d","%.6f"])
x=np.concatenate(TT)*24; y=np.concatenate(FF)
bins=np.arange(-4.5,4.5+1e-9,5/60); idx=np.digitize(x,bins)
bx=[];by=[];be=[]
for j in range(1,len(bins)):
    s=idx==j
    if s.sum()>5: bx.append(x[s].mean()); by.append(y[s].mean()); be.append(y[s].std(ddof=1)/np.sqrt(s.sum()))
np.savetxt("bahan/kurva_cahaya_terlipat_5menit.csv",np.c_[bx,by,be],delimiter=",",header="waktu_jam,fluks_ternormal,galat_fluks",comments="",fmt="%.5f")
np.savetxt("bahan/kurva_cahaya_terlipat_2menit.csv",np.c_[x,y],delimiter=",",header="waktu_jam,fluks_ternormal",comments="",fmt="%.6f")
print(len(bx),"bins; min flux",min(by))
