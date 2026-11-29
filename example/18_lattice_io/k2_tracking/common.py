import numpy as np
def tune_fft(sig):
    sig=np.asarray(sig,float); n=len(sig); s=(sig-sig.mean())*np.hanning(n)
    f=np.abs(np.fft.rfft(s,8*n)); k=int(np.argmax(f[1:])+1)
    a,b,c=np.log(f[k-1]),np.log(f[k]),np.log(f[k+1]); d=0.5*(a-c)/(a-2*b+c)
    return (k+d)/(8*n)
DPS=(-2e-3,2e-3); NT=2048; AMP=1e-5
