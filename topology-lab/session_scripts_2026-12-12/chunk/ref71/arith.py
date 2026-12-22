NI=None
def amul(A,B):
    n=len(A);m=len(B[0]);K=len(B)
    out=[]
    for i in range(n):
        row=[]
        for j in range(m):
            best=None
            for k in range(K):
                if A[i][k] is not None and B[k][j] is not None:
                    s=A[i][k]+B[k][j]
                    if best is None or s>best: best=s
            row.append(best)
        out.append(row)
    return out
def word(I,s,d):
    M=[[0 if i==j else None for j in range(d)] for i in range(d)]
    for a in s:  # left to right: M = M * I[a]
        M=amul(M,I[a])
    return M
def ge(x,y): return y is None or (x is not None and x>=y)
def gg(x,y): return (x is None and y is None) or (x is not None and (y is None or x>y))
