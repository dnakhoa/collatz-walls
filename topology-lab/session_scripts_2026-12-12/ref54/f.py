tg5={1,3,8,4,2,13,33,83,208,104,52,26,17,43,108,54,27,68,34}
for K in (12,14,16):
    res={'final>=2^58':0,'ever>=2^58':0,'final>=2^57':0,'final>2^(58) among not arrived':0}; na=0
    for n in range(1,2**K):
        v=n; ok=v in tg5; ever=False
        for t in range(400):
            if ok: break
            v=(5*v+1)//2 if v&1 else v//2
            ever|= v>=2**58
            ok = v in tg5
        res['ever>=2^58']+=ever
        if not ok:
            na+=1; res['final>=2^58']+=v>=2**58; res['final>=2^57']+=v>=2**57
    N=2**K-1
    print(K,{k:round(x/N,3) for k,x in res.items()}, "cond on not arrived %.3f"%(res['final>=2^58']/na))
