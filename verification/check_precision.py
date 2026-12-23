"""Independent six-qubit benchmark. Diagonalize the squared propagator at 65 digits."""
import mpmath as mp

mp.mp.dps = 65
g, a = 1/(6*mp.sqrt(11)), mp.mpf(1)/5
B = mp.matrix(6, 7)
v = mp.matrix([1,a,a,a,a,a,1])
for k in range(6):
    B[k,k], B[k,k+1] = 1, -1
B[0,0], B[5,6] = a, -a
P = v*v.T/(v.T*v)[0]
for name, S in (("alternating", mp.diag([1,-1]*3)), ("positive", mp.eye(6))):
    A = -mp.j*B.T*S*B-g*B.T*B/2
    U = mp.expm(A*8/g) - P
    value = mp.eighe(U.H*U, eigvals_only=True)[6]
    print(name, value)
    if name == "alternating":
        assert abs(value - mp.mpf("0.0002332687891305569")) < mp.mpf("1e-19")
    else:
        gap = mp.eigsy(B*B.T, eigvals_only=True)[0]
        assert abs(value-mp.exp(-8*gap)) < mp.mpf("1e-55")
