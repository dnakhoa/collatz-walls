from p2 import blocks
import numpy as np
for j in [6,10]:
  for sign in [1,-1]:
    zs=[]
    for K in range(8,21):
        W,_,_=blocks(K,j,sign); z=(W[0]-W.mean())/W.std(); zs.append(z)
    print(j,sign,' '.join('%.2f'%z for z in zs),' mean %.2f'%np.mean(zs))
  for sign in [1,-1]:
    zs=[]
    for K in range(8,25):
        W,_,_=blocks(K,j,sign); zs.append((W[0]-W.mean())/W.std())
    print('K8-24',j,sign,'mean %.2f'%np.mean(zs))
