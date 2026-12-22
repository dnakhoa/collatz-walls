def T(y): return y//2 if y%2==0 else (3*y+1)//2
def ispow2(y): return y>0 and y&(y-1)==0
def w0(y):
    if ispow2(y): return 0
    t=T(y)
    if t%2==0:
        p=1
        while p<t: p*=2
        return (p-t)//2
    return 0 if t%4==1 else 1
def G0(y): return T(y)+2*w0(y)
N=10**5
bad=0; maxsteps=0; maxpow=0
for y in range(1,N+1):
    assert w0(y)>=0
    if not ispow2(y):
        t=T(y); 
        if t%2==0: assert (2**(t-1).bit_length()-t)%2==0
    z=y; s=0; firstpow=None
    while z not in (1,2):
        if firstpow is None and ispow2(z): firstpow=s
        z=G0(z); s+=1
        if s>200: bad+=1; break
    if firstpow is None: firstpow=s
    maxsteps=max(maxsteps,s); maxpow=max(maxpow,firstpow)
print("bad",bad,"max steps to {1,2}",maxsteps,"max steps to first pow2",maxpow)
# halting branch
def GM(y,s): return T(y)+2*(y if y>=s else w0(y))
for s in range(0,40):
    # check G(y)>y for all y>=max(s,1) up to 1e4
    ok=all(GM(y,s)>y for y in range(max(s,1),10001))
    y0=max(s,3); z=y0; esc=True
    for _ in range(60):
        z=GM(z,s)
        if z<=2: esc=False;break
    if not ok or not esc: print("s",s,ok,esc)
# which y<3 with y>=s
for s in (0,1,2):
    for y in (1,2):
        if y>=s: print("s",s,"y",y,"G",GM(y,s))
# 1972 check
s=37; cnt=0; small=0
for y in range(1,2000):
    z=y; hit=False
    for _ in range(400):
        if z>=37: hit=True;break
        if z in (1,2) and _>0 and z<37: 
            pass
        z=GM(z,s)
    if hit: cnt+=1; small+= (y<37)
print("reach>=37 among 1..1999:",cnt,"of which start<37:",small, "(1..1999 includes", 1999-36,"starts >=37)")
