"""Fixed-space counts by inner Fourier walks, using only integer operations."""
from itertools import product

Q = ((0,0,0),(0,1,0),(0,0,2))  # ignore commuting scalar phases after balance

def reduced(i,r):
    for delta in (1,2):
        for a,b in product(range(3),repeat=2):
            w=[]
            for j,x,y in zip(i,r,r[1:]):
                u=(a+j)%3
                v=(u-delta)%3
                x=(x+b)%3
                y=(y+b)%3
                for z in (Q[u][x],-Q[v][x],Q[v][y],-Q[u][y]):
                    if not z: continue
                    if w and w[-1]==-z: w.pop()
                    else: w.append(z)
            if w:return False
    return True

def balanced(i,r):
    e=[0]*9
    for j,x,y in zip(i,r,r[1:]):
        e[3*j+x]+=1
        e[3*j+y]-=1
    return not any(e)

def moments(n):
    same=distinct=0
    representatives=[(0,)+a for a in product(range(3),repeat=n-1)]
    for i in representatives:
        for rr in representatives:
            r=rr+(0,)
            if balanced(i,r):
                same+=1
                distinct+=reduced(i,r)
    return same,distinct

if __name__=="__main__":
    for n in range(1,7):
        a,b=moments(n)
        print("degree",n,"coincident",a,"distinct",b,"gap",a-b)
        assert (a==b)==(n<=5)
