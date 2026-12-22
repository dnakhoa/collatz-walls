import numpy as np, sys
from core import lift_SK, amin
for K in map(int,sys.argv[1:]):
    n,y,a=lift_SK(K); P=n.size; I=125
    Y=np.full((I+5,P),-1,np.int64); alive=np.ones(P,bool); Y[0]=y
    for s in range(1,I+5):
        o=(y&1)==1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; alive&=a>=amin[K+s]; Y[s]=np.where(alive,y,-1)
    for d in (1,2,3,4):
        st=[];dv=[]
        for i in range(0,I+1,5):
            A=np.unique(Y[i][Y[i]>=0]); B=Y[i+d][Y[i+d]>=0]; Bu=np.unique(B)
            st.append(np.isin(B,A).mean()); dv.append(np.isin(Bu,A).mean())
        st=np.array(st); dv=np.array(dv)
        print("K",K,"d",d,"by starts: %.3f-%.3f (mean %.3f) | by distinct values: %.3f-%.3f (mean %.3f)"%(st.min(),st.max(),st.mean(),dv.min(),dv.max(),dv.mean()))
