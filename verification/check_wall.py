"""Finite checks for exact positive-wall stabilization. Python 3, NumPy, SciPy."""
import numpy as np
from scipy import sparse as sp
from scipy.linalg import expm, norm, eigvalsh
from scipy.sparse.linalg import expm_multiply


def path(n, eps):
    a, g = np.sqrt(2*eps/((n-1)*(1-eps))), np.sqrt(eps)/n
    w = np.ones(n+1)
    w[[0, -1]] = a
    d = 1/w
    d /= norm(d)
    B = -np.diff(np.diag(w), axis=0)
    S = np.diag((-1.)**np.arange(n))
    H, K = B.T@S@B, B.T@B
    return a, g, d, B, H, K


def path_check(n, eps):
    a, g, d, B, H, K = path(n, eps)
    A = -1j*H-g*K/2
    Q = np.eye(n+1)-np.outer(d,d)
    S = np.diag((-1.)**np.arange(n))
    R = np.eye(n)[np.arange(n)^1]
    U = np.linalg.pinv(B).T
    L = 1j*g*U.T@R@S@U
    J = np.eye(n+1)
    for j in range(1,n,2):
        J[j,j] = -1
        J[j,j-1] = a if j == 1 else 1
        J[j,j+1] = a if j == n-1 else 1
    assert norm(B@J-R@B) < 1e-12
    assert norm(1j*(H@L-L@H)/g-Q@J-J.T@Q) < 2e-6
    assert norm(L,2) <= 1/np.sqrt(2)+1e-8 and norm(B@L,2) <= .50000001
    M = np.eye(n+1)-L/3
    assert eigvalsh(-(A.conj().T@M+M@A)/g-.35*Q)[0] > -2e-6
    sv2 = norm(expm(8*A/g)@Q,2)**2
    assert sv2 < .18
    return sv2


def chain(n, eps):
    a, g, d, B, H0, K0 = path(n,eps)
    dim = 2**n
    H = sp.csr_matrix((dim,dim))
    jumps, charges = [], np.zeros(n)
    def lift(start, target, coeff):
        end = start+len(target)
        assert 0 <= start < end <= n and len(target) <= 4
        X = np.zeros((2**len(target),)*2)
        for source, weight in coeff.items():
            X[int(target,2),int(source,2)] = weight
        return sp.kron(sp.eye(2**start),sp.kron(X,sp.eye(2**(n-end))),format='csr')
    for r in range(0,n,2):
        left = '11' if r else ''
        right = '00' if r+2 < n else ''
        for sign, start, out, coeff in [
                (1,r-len(left),left+'01',{left+'00':1 if left else a,left+'10':-1}),
                (-1,r,'01'+right,{'10'+right:1,'11'+right:-1 if right else -a})]:
            T = lift(start,out,coeff)
            H = H + sign*(T.T@T)
            jumps.append(np.sqrt(g)*T)
            charges[start:start+len(out)] += (1+g)*sum(v*v for v in coeff.values())
    def rewrite(start,source,out,rate):
        jumps.append(np.sqrt(rate)*lift(start,out,{source:1}))
        charges[start:start+len(source)] += rate
    rewrite(0,'01','00',2)
    for r in range(0,n-2,2):
        for xy in ('00','01','10','11'):
            rewrite(r,xy+'01','0100',2)
        rewrite(r,'011','111',4)
        rewrite(r+1,'01','11',2)
    assert charges.max() <= 36
    K = sum(X.T@X for X in jumps)
    walls = [dim-2**(n-j) for j in range(n+1)]
    returns = [int('1'*r+'01'+'0'*(n-2-r),2) for r in range(0,n,2)]
    E = np.eye(dim)[:,walls]
    psi = E@d
    assert norm(H@E-E@H0) < 1e-12 and norm(K@E-g*E@K0) < 1e-12
    for j,X in enumerate(jumps):
        expected = np.zeros_like(E)
        if j < n:
            expected[returns[j//2],:] = np.sqrt(g)*B[j,:]
        assert norm(X@E-expected) < 1e-12
        assert norm(X@psi) < 1e-12
    assert norm(H@psi) < 1e-12
    good = walls+returns
    F = np.ones(dim)
    F[good] = 0
    V = np.array([1+format(j,'0%db'%n).rfind('01') for j in range(dim)])
    W = sp.diags(F*V)
    A = -1j*H - K/2
    drift = A.getH()@W+W@A+sum(X.T@W@X for X in jumps)
    assert eigvalsh((drift+(2-4*n*g)*sp.diags(F)).toarray())[-1] < 1e-11
    for i in range(dim):
        if i in good:
            for X in jumps:
                assert norm(F*X[:,i].toarray().ravel()) < 1e-12
    # Column stacking gives vec(A rho + rho A*) = (I x A + conj(A) x I) vec(rho).
    I = sp.eye(dim)
    gen = sp.kron(I,A)+sp.kron(A.conjugate(),I)
    for X in jumps:
        gen += sp.kron(X.conjugate(),X)
    return gen.tocsr(), np.outer(psi,psi), walls, returns, charges, g


def full_check(n,eps):
    gen,P,walls,ret,charges,g = chain(n,eps)
    dim = 2**n
    vec = lambda X: X.reshape(-1,order='F')
    mat = lambda v: v.reshape((dim,dim),order='F')
    assert norm(gen@vec(P)) < 1e-12 and norm(gen.getH()@vec(np.eye(dim))) < 1e-12
    def ket(bits):
        return np.eye(dim)[int(bits,2)]
    outside = [i for i in range(dim) if i not in walls+ret]
    time = 8/g
    loss = mat(expm_multiply(time*gen.getH(),vec(np.eye(dim)-P)))
    assert norm(loss-loss.conj().T) < 1e-10
    print('n =',n,'per-site working charges',charges)
    print('time (working)',time,'time (physical)',36*time)
    for name,indices in [('all',list(range(dim))),('off path',[j for j in range(dim) if j not in walls]),
                         ('outside path and returns',outside)]:
        if not indices:
            continue
        val = eigvalsh(loss[np.ix_(indices,indices)])[-1]
        print(name,'worst infidelity %.12g, D upper %.12g'%(val,np.sqrt(val)))
        assert val < 1/16
    if n!=6:
        return
    for label,state in [('010101',ket('010101')),('011111',ket('011111')),
                        ('outside superposition',(ket('010101')+1j*ket('101011'))/np.sqrt(2)),
                        ('wall/exterior coherence',(ket('000000')+1j*ket('010101'))/np.sqrt(2)),
                        ('GHZ minus',(ket('000000')-ket('111111'))/np.sqrt(2))]:
        rho = mat(expm_multiply(time*gen,vec(np.outer(state,state.conj()))))
        assert abs(np.trace(rho)-1)<2e-10 and eigvalsh(rho)[0]>-1e-10
        infid = (1-np.trace(P@rho)).real
        assert abs(infid-state.conj()@loss@state)<2e-10
        print(label,'infidelity %.12g, D %.12g'%(infid,sum(abs(eigvalsh(rho-P)))/2))


if __name__=='__main__':
    print('n=6, eps=1/11 squared norm %.15g'%path_check(6,1/11))
    print('max squared norm on sample grid',max(path_check(n,e)
           for n in (2,4,6,8,16,32,64,128) for e in (1/8,1/11,1e-3,1e-6)))
    for size in (2,4,6):
        full_check(size,1/11)
