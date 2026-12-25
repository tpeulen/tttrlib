import sys,time,numpy as np
sys.path.insert(0,'test/python/photonmle')
from test_fit23_photon_fit import _fixture
for obj in ['poisson_mle','p2s_mle']:
 for fixed in (True,False):
  pm, fit, problem, con, x0, micro, pol, off, dense=_fixture(obj,False,fixed,(20,112),3)
  rep=40; m=np.tile(micro,rep); p=np.tile(pol,rep); widths=np.diff(off); offsets=np.r_[0,np.cumsum(np.tile(widths,rep))].astype(np.int64); rows=np.tile(dense,(rep,1)); times=[]
  for label, fn in [('fit23',lambda:fit.fit_many(problem,rows.ravel().tolist(),len(rows),rows.shape[1],x0,con)),('photon',lambda:pm.fit_photons(m,p,offsets))]:
   vals=[]
   for _ in range(3):
    t=time.process_time(); fn(); vals.append(time.process_time()-t)
   times.append(min(vals))
  print(obj,'fixed_gamma',fixed,'fit23_s',round(times[0],4),'photon_s',round(times[1],4),'speedup',round(times[0]/times[1],3),flush=True)
