import numpy as np, random
J=20; J1=12; J2=6   # blocks: [0,J), [J,J+J1), [J+J1, J+J1+J2)
random.seed(1)
for trial in range(3):
    h=random.getrandbits(200)
    hi=h<<J
    # use python ints via object arrays is slow; do the high part symbolically:
    # T^t(n + 2^J h) = T^t(n) + 3^{K} h for t<=J ; afterwards we need full ints -> use python ints but only 2^J starts
    cnt1=np.zeros(2**J1); cnt2=np.zeros(2**J2)
    for n in range(2**J):
        x=n+hi
        for _ in range(J): x = x>>1 if not x&1 else (3*x+1)>>1
        cnt1[x % 2**J1]+=1
        for _ in range(J1): x = x>>1 if not x&1 else (3*x+1)>>1
        cnt2[x % 2**J2]+=1
    tv1=0.5*np.abs(cnt1/2**J-2.0**-J1).sum(); tv2=0.5*np.abs(cnt2/2**J-2.0**-J2).sum()
    print("h trial",trial,"TV block1 (12 parities) %.4f"%tv1,"TV block2 (6 parities) %.4f"%tv2,
          "sampling scale block2 ~ %.4f"%(0.5*np.sqrt(2**J2/2**J)*0.8))
