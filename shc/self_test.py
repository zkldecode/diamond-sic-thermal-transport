#!/usr/bin/env python3
"""Fast tests of SHC sign, one-sided normalization and physical-unit conversion."""
import numpy as np
from shc_core import cospectrum, EV_A2_PS_TO_GW_M2

def main():
    dt=0.0025;n=2000;t=np.arange(n)*dt
    f=np.zeros((n,2,3));v=np.zeros_like(f)
    f[:,0,2]=np.cos(2*np.pi*10*t);f[:,1,2]=-f[:,0,2]
    v[:,0,2]=f[:,0,2];v[:,1,2]=f[:,0,2]
    freq,q,p,wp=cospectrum(f,v,np.array([1,3]),dt)
    df=freq[1]-freq[0]
    assert abs(p-0.5)<1e-12
    assert abs(q.sum()*df-wp)<1e-12
    assert abs(freq[np.argmax(q[:,2])]-10)<1e-12
    assert np.allclose(q[:,:2],0)
    # 0.5 eV/ps / (500 A^2 * 20 K) = 0.801088317 GW m^-2 K^-1.
    assert abs(p*EV_A2_PS_TO_GW_M2/500/20-0.801088317)<1e-12
    _,qreverse,_,_=cospectrum(f,-v,np.array([1,3]),dt)
    assert np.allclose(qreverse,-q)
    print('PASS: heat-flow sign, Parseval integral, 10 THz peak, direction split and SI units')

if __name__=='__main__':main()
