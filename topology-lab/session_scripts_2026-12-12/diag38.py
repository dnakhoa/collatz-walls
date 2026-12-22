import numpy as np
for J in range(10,25,2):
    n=np.arange(2**J,dtype=np.int64); y=n; k=np.zeros(2**J,dtype=np.int8)
    for t in range(J):
        o=(y&1).astype(np.int8); k+=o; y=np.where(o==1,(3*y+1)>>1,y>>1)
    row=[]
    for eta in [0.5,0.6,0.7,0.79]:
        m=round(eta*J); c=np.bincount(y&(2**m-1),minlength=2**m)/2**J
        row.append(f"eta={eta}(m={m}):{0.5*np.abs(c-2.0**-m).sum():.3f}")
    print(J," ".join(row),flush=True)
