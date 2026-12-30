"""Numerical checks of the signed table model. Run with NumPy and assertions."""
from itertools import product,combinations
import numpy as np

def close(x,y):
    np.testing.assert_allclose(x,y,atol=2e-12,rtol=0)


def operator_table(m,dephased,t):
    # A single parameter curve inside the product of independent tori.
    I=np.eye(2); W=np.array([[1,1],[1,-1]])/np.sqrt(2)
    Q=np.zeros((m,m,2,2),complex)
    for a in range(m):
        for b in range(a,m):
            z=t*(1+a*m+b)
            D=np.diag(np.exp(1j*np.array([z,-z/2])))
            if dephased and a==0: D=I
            elif a==m-1: D=W@D@W
            elif b==m-1: D=np.exp(1j*z)*I
            Q[a,b]=Q[b,a]=D
    F=np.array([[np.exp(2j*np.pi*(a*j-i*b)/m)*Q[i,j]/m
                 for j,b in product(range(m),repeat=2)]
                for i,a in product(range(m),repeat=2)])
    for row in list(F)+list(F.swapaxes(0,1)):
        for x,y in combinations(row,2): close(x@y,y@x)
    asmat=lambda f:f.transpose(0,2,1,3).reshape((2*m*m,)*2)
    U=asmat(F)
    for V in [U,asmat(F.swapaxes(0,1))]:
        close(V@V.conj().T,np.eye(len(V)))
    for row in F:
        for x in row: close(m*m*x@x.conj().T,I)
    if dephased: close(m*F[0],np.array([I]*len(F)));close(F[:,0],F[0])
    x,y=Q[m-2,m-2],Q[m-1,m-1]
    assert np.linalg.norm(x@y-y@x)>.001
    return U



def order_nine():
    I=np.eye(2)
    A=np.diag([1,-1])
    B=np.array([[0,1],[1,0]])
    close(A@B,-B@A)
    Q=np.array([[I,I,I],[I,A,I],[I,I,B]])
    indices=list(product(range(3),repeat=2))
    H=np.array([[np.exp(2j*np.pi*(a*j-i*b)/3)*Q[i,j]
                 for j,b in indices] for i,a in indices])
    U=H.transpose(0,2,1,3).reshape((18,18))/3
    close(U@U.conj().T,np.eye(18))
    close(np.linalg.matrix_power(H,6),np.broadcast_to(I,H.shape))
    close(U@operator_table(3,True,.31),operator_table(3,True,.31)@U)
    for i,X in [(3,A),(6,B)]:
        Z=(H[i]@H[0].conj().transpose(0,2,1)).reshape(18,2)
        P=Z@Z.conj().T/9
        close(P@P,P)
        close(9*P[2*i:2*i+2,:2],X)
    print("Order 9: sixth powers, commutation and recovery passed.")
    W=np.array([[1,1],[1,-1]])/np.sqrt(2)
    total=0
    for a,b,c,d,z in product((-1,1),repeat=5):
        X=np.diag([a,b])
        Y=W@np.diag([c,d])@W
        D=X@Y-Y@X
        total+=np.trace(D.conj().T@D)/2
    close(total/32,1)
    print("Mean squared commutator on the sign grid: 1.")

def fixed_spaces():
    # Keep both coefficient indices when multiplying the rectangular isometries.
    I=np.eye(2)
    W=np.array([[1,1],[1,-1]])/np.sqrt(2)
    ind=list(product(range(3),repeat=2))
    for which in ('scalar','common','Walsh'):
        graph=np.zeros((81,81),dtype=bool)
        for a,b,c,d,z in product((-1,1),repeat=5):
            if which=='scalar' and (a!=b or c!=d): continue
            X,Y=np.diag([a,b]),np.diag([c,d])
            if which=='Walsh': Y=W@Y@W
            Q=np.array([[I,I,I],[I,X,z*I],[I,z*I,Y]])
            H=np.array([[np.exp(2j*np.pi*(a*j-i*b)/3)*Q[i,j]
                         for j,b in ind] for i,a in ind])
            v=(H[:,None]@H[None,:].conj().swapaxes(-2,-1)).reshape(81,18,2)/3
            overlaps=(v.conj().transpose(0,2,1)[:,None]@v[None,:])
            nz=np.max(np.abs(overlaps),axis=(2,3))>2e-12
            graph |= nz.reshape(9,9,9,9).transpose(0,2,1,3).reshape(81,81)
        for k in range(81):
            graph |= graph[:,k,None] & graph[None,k,:]
        sizes=sorted(list(map(int,np.unique(graph,axis=0).sum(axis=1))))
        assert sizes==[9,9,9,27,27]
        print(which, "components", sizes)


if __name__=="__main__":
    for m,b in [(2,False),(3,True),(4,False),(4,True)]:
        U,V=(operator_table(m,b,t) for t in (.139,.311))
        close(U@V,V@U)
        print('Side',m,'dephased',b,'passed.')
    order_nine()
    fixed_spaces()
