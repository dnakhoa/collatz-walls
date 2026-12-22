def orbit(n):
    a=0;t=0;v=n;vals=[v]
    while True:
        t+=1
        if v&1: v=(3*v+1)//2; a+=1
        else: v//=2
        vals.append(v)
        if 3**a<2**t: return t,vals
xs=[14500812391,12235060455,21751218587,24470120911,2788008987,63728127]
O={x:orbit(x) for x in xs}
for x in xs: print(x,"tau",O[x][0],"bits %.2f"%(x.bit_length()),"mod3",x%3,"max %.3g"%max(O[x][1]))
a,b=O[14500812391][1],O[12235060455][1]
ia={v:i for i,v in enumerate(a)}
for i,v in enumerate(b):
    if v in ia: print("12235060455 step",i,"meets 14500812391 step",ia[v],"value",v); break
print("T(14500812391)=",(3*14500812391+1)//2)
c=O[24470120911][1]
for x in (14500812391,12235060455):
    ia={v:i for i,v in enumerate(O[x][1])}
    for i,v in enumerate(c):
        if v in ia: print("24470120911 step",i,"meets",x,"step",ia[v]); break
