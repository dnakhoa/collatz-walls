import numpy as np, math
tg=np.array([1,5,7,10,17,25,34,37,41,55,61,68,82,91,136],dtype=np.int64)
def run3m1(K):
    n=np.arange(1,2**K,dtype=np.int64); v=n.copy()
    alive=~np.isin(v,tg); t=0; f1=f2=None
    basin=np.full(len(n),-1)
    while alive.any():
        t+=1
        w=v[alive]; odd=(w&1)==1
        w=np.where(odd,(3*w-1)//2,w//2); v[alive]=w
        arr=np.isin(w,tg); idx=np.nonzero(alive)[0]
        alive[idx[arr]]=False
        R=int(alive.sum())
        if f1 is None and R<2**(0.915*K): f1=t
        if f2 is None and R<2**(0.84*K): f2=t
    # basin: iterate final v to classify
    c1=np.isin(v,[1]); c5=np.isin(v,[5,7,10]); 
    return f1/K,f2/K,t/K,t,c1.mean(),c5.mean(),1-c1.mean()-c5.mean(), int(v.max())
for K in (10,14,16,18,20,22):
    r=run3m1(K); print("3x-1 K=%d  0.915:%.2f  0.84:%.2f  all:%.2f (t=%d)  basin1 %.4f basin5 %.4f basin17 %.4f  notbasin1 %.4f"%(K,*r[:4],r[4],r[5],r[6],1-r[4]))
# 5x+1
tg5={1,3,8,4,2,13,33,83,208,104,52,26,17,43,108,54,27,68,34}
for K in (12,14,16):
    na=0; big=0
    for n in range(1,2**K):
        v=n; ok=v in tg5
        for t in range(400):
            if ok: break
            v=(5*v+1)//2 if v&1 else v//2
            ok = v in tg5
        if not ok:
            na+=1; big+= v.bit_length()>58
    N=2**K-1; print("5x+1 K=%d not arrived at 400: %.3f  beyond 58 bits: %.3f"%(K,na/N,big/N))
