"""Check the finite inequalities in PROOF.md for the complex 4 x 6 state.

Python 3.10+ and NumPy. No solver. Candidate inverse coefficients are
proposed in floating point and then checked entirely as integers.
Complex arrays have separate real and imaginary parts. The unrounded
data below use Python integers. All int64 products have a proved bound.
"""
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from math import isqrt
from collections import Counter
import json
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions. They implement the certificate.")
DATA = Path(__file__).with_name("example.json")
S = 1 << 52
A_SCALE = 1 << 26
B_SCALE = 1 << 18
m, n, r, N = 4, 6, 8, 24
I = np.triu_indices(N, 1)


def read(raw, shape):
    a = np.asarray(raw, dtype=object)
    assert a.shape == (*shape, 2) and all(type(v) is int for v in a.flat)
    return a[..., 0], a[..., 1]


def adj(A):
    return A[0].T, -A[1].T


def mm(A, B):
    return (A[0]@B[0]-A[1]@B[1], A[0]@B[1]+A[1]@B[0])


def kron(A, B):
    def k(a, b):
        return np.kron(a, b)
    return (k(A[0], B[0])-k(A[1], B[1]), k(A[0], B[1])+k(A[1], B[0]))


def pt(H):
    return tuple(q.reshape(m, n, m, n).transpose(0, 3, 2, 1).reshape(N, N) for q in H)


def outer(p):
    p = tuple(q[:, None] for q in p)
    return mm(p, adj(p))


def pack(H):
    assert np.array_equal(H[0], H[0].T) and np.array_equal(H[1], -H[1].T)
    return np.r_[H[0].diagonal(), H[0][I], H[1][I]]


def normsq(A):
    assert all(q.dtype == object and all(type(v) is int for v in q.flat) for q in A)
    return sum(v**2 for q in A for v in q.flat)


def normsq64(x):
    # All entries are first promoted to Python integers.
    assert x.dtype == np.int64 and x.ndim == 2
    return sum(int(v)**2 for v in x.flat)


def quant(A, scale):
    # Round each exact component with error <= 1/(2*A_SCALE).
    out = []
    for q in A:
        assert q.dtype == object and all(type(v) is int for v in q.flat)
        p = (q * A_SCALE + scale//2)//scale
        out.append(np.array(p, dtype=np.int64))
    return tuple(out)


def proposal(A):
    """Only this function relies on numerical linear algebra."""
    T = A[0].astype(float)/A_SCALE
    if len(A) == 2:
        T = T + (1j/A_SCALE)*A[1].astype(float)
    H = T.conj().T
    L = np.linalg.solve(H@T, H)
    C = (L.real, L.imag) if len(A) == 2 else (L,)
    result = []
    for B in C:
        assert np.all(np.isfinite(B)) and np.max(abs(B)) < 128
        result.append(np.ascontiguousarray(np.rint(B_SCALE*B).astype(np.int64)))
    return tuple(result)


def left(A, name, verbose=True):
    """Prove a left inverse norm below 256 for the original matrix.
    The int64 matrix A here contains the rounded numerator(s).
    """
    M, k = A[0].shape
    assert M >= k and len(A) in [1, 2] and M*k <= 2880*792
    assert all(q.shape == (M, k) for q in A)
    B = proposal(A)
    aa = sum(map(normsq64, A))
    bb = sum(map(normsq64, B))
    assert aa < (512*A_SCALE)**2 and bb < (128*B_SCALE)**2
    # Cauchy bounds each absolute dot sum by 512*128*2^44 = 2^60.
    # Adding two such products and the identity is safe in signed int64.
    # A contiguous copy of each column avoids a strided inner loop.
    A = tuple(np.ascontiguousarray(q.T).T for q in A)
    E = B[0] @ A[0] - np.eye(k, dtype=np.int64)*(A_SCALE*B_SCALE)
    if len(A) == 2:
        E -= B[1] @ A[1]
        F = B[0] @ A[1] + B[1] @ A[0]
        err = normsq64(E) + normsq64(F)
    else:
        err = normsq64(E)
    assert 256*err < (A_SCALE*B_SCALE)**2, (name, err)
    # The exact original differs in Frobenius norm by < 2^-14.
    assert len(A)*M*k*(1 << 28) < A_SCALE**2
    if verbose:
        print(name, A[0].shape, "integer checks PASS",
              "preconditioner norm <", isqrt(bb)//B_SCALE+1,
              "residual (millionths) <", isqrt(10**12*err)//(A_SCALE*B_SCALE)+1,
              flush=True)


def jac_columns(Z, first):
    # Real and imaginary parts of the variation in lexicographic order.
    for off in (0, 1):
        for a, j in product(range(r), range(N)):
            # U = Z^* dZ. Its column j is i^off times conj(row a of Z).
            R, T = np.zeros((2, N, N), dtype=object)
            R[:, j], T[:, j] = (Z[0][a], -Z[1][a]) if not off else (Z[1][a], Z[0][a])
            H = R+R.T, T-T.T
            yield pack(pt(H)) if first else -pack(H)


def root_checks(X, Y, a, b):
    data = []
    jacs = 0
    for i in range(56):
        u = (a[0][i], a[1][i])
        v = (b[0][i], b[1][i])
        w = (v[0], -v[1])
        for x in [u, v]:
            assert S**2 < 4*normsq(x) and 64*normsq(x) < 81*S**2
        def complement(x):
            k = len(x[0])
            j = max(range(k), key=lambda j: x[0][j]**2+x[1][j]**2)
            E = np.eye(k, dtype=object)[:, np.arange(k) != j]
            return E, 0*E
        for Z, t in [(X, v), (Y, w)]:
            z = kron(u, t)
            h = mm(Z, z)
            assert normsq(h)*(1 << 78) < S**6
            U = kron(complement(u), tuple(y[:, None] for y in t))
            V = kron(tuple(y[:, None] for y in u), complement(t))
            D = mm(Z, tuple(np.column_stack((x, y)) for x, y in zip(U, V)))
            left(quant(D, S**2), "root", False)
            jacs += 1
        data.append(outer(kron(u, w)))
    assert jacs == 112
    print("112 product charts, norms and residuals PASS")
    pairs = np.array([[v.ravel() for v in P] for P in data], dtype=object)
    G = sum(T@T.T for T in [pairs[:, 0], pairs[:, 1]])
    left(quant((G,), S**8), "product Gram")
    return data


def differential(X, Y, data):
    j = np.asarray(list(jac_columns(X, True))+list(jac_columns(Y, False)), dtype=object)
    p = np.asarray([-pack(P) for P in data], dtype=object)
    # J^T is tall. Rows use two different scales before rounding.
    K = np.vstack((quant((j,), S)[0], quant((p,), S**4)[0]))
    assert K.shape == (824, 576)
    left((K,), "augmented derivative transpose")


def uniqueness(Z, a, b, name):
    # Matrix of H -> (trace H, (R_i^* H S_i)_{i=1}^8).
    # H is arbitrary complex and vectorized row by row.
    eye = np.eye(8, dtype=object)
    rows = [(eye.reshape(1, 64)*S**4, 0*eye.reshape(1, 64))]
    for i in range(8):
        u, v = [tuple(h[i, :, None] for h in w) for w in (a, b)]
        def identity(d):
            I = np.eye(d, dtype=object)
            return I, 0*I
        R = mm(Z, kron(identity(4), v))
        T = mm(Z, kron(u, identity(6)))
        rows.append(kron(adj(R), (T[0].T, T[1].T)))
    W = tuple(np.vstack(x) for x in zip(*rows))
    assert W[0].shape == (193, 64)
    left(quant(W, S**4), name+" uniqueness")


def macaulay(Z, name):
    # Each 3-minor is a homogeneous cubic in eight indeterminates.
    # Form all coefficients exactly, including repeated exponents.
    cubics = list(combinations_with_replacement(range(8), 3))
    index = {t: i for i, t in enumerate(cubics)}
    perms = [(p, (-1)**sum(i > j for i, j in combinations(p, 2)))
             for p in permutations(range(3))]
    polys = []
    for L in combinations(range(m), 3):
        for C in combinations(range(n), 3):
            R = np.zeros((2, len(cubics)), dtype=object)
            for p, sgn in perms:
                j0, j1, j2 = [L[i]*n+C[p[i]] for i in range(3)]
                # One term for every assignment of the three variables.
                for i, j in product(range(8), repeat=2):
                    a = Z[0][i, j0]*Z[0][j, j1]-Z[1][i, j0]*Z[1][j, j1]
                    b = Z[0][i, j0]*Z[1][j, j1]+Z[1][i, j0]*Z[0][j, j1]
                    for k in range(8):
                        h = index[tuple(sorted((i, j, k)))]
                        x, y = Z[0][k, j2], Z[1][k, j2]
                        R[0, h] += sgn*(a*x-b*y)
                        R[1, h] += sgn*(a*y+b*x)
            polys.append(R)
    H = np.asarray(polys, dtype=object)
    R, T = quant((H[:, 0], H[:, 1]), S**3)
    fifth = {t: i for i, t in enumerate(combinations_with_replacement(range(8), 5))}
    out = np.zeros((2, 36, 80, len(fifth)), dtype=np.int64)
    for i, z in enumerate(combinations_with_replacement(range(8), 2)):
        cols = [fifth[tuple(sorted(z+w))] for w in cubics]
        assert len(set(cols)) == 120
        out[0, i][:, cols] = R
        out[1, i][:, cols] = T
    assert out.size == 2*2880*792
    left(tuple(out.reshape(2, 2880, 792)), name+" quintic minors")


def verify(real=False):
    f = json.loads(DATA.read_text())
    assert S == 2**f["binary_exponent"]
    X, Y = (read(f[key], (r, N)) for key in ["X", "Y"])
    a, b = (read(f[key], (56, k)) for key, k in [("a", m), ("b", n)])
    if real:
        assert not np.any(X[1]) and not np.any(Y[1])
        z = [tuple((x,y) for x,y in u+v) for u,v in zip(f["a"], f["b"], strict=True)]
        assert Counter(z)==Counter(tuple((x,-y) for x,y in row) for row in z)
        assert sum(all(y==0 for x,y in row) for row in z)==8
        print("Real factors and conjugation closure, 8 fixed pairs PASS")
    for Z, name in [(X, "X"), (Y, "Y")]:
        assert 7*S**2 < normsq(Z) < 9*S**2
        R, T = mm(Z, adj(Z))
        assert 64*normsq((R-np.eye(8, dtype=object)*S**2, T)) < S**4
        left(quant(adj(Z), S), name+" adjoint")
    G = pt(mm(adj(X), X))
    F = tuple(x-y for x, y in zip(G, mm(adj(Y), Y)))
    assert normsq(F)*(1 << 90) < S**4
    print("Gram mismatch below 2^-45 in Frobenius norm")
    info = root_checks(X, Y, a, b)
    differential(X, Y, info)
    uniqueness(X, a, b, "X")
    uniqueness(Y, a, (b[0], -b[1]), "Y")
    macaulay(X, "X")
    macaulay(Y, "Y")
    print("PASS. All finite inequalities in PROOF.md hold.")


if __name__ == "__main__":
    if sys.argv[1:]==["--real"]:
        DATA=DATA.with_name("real.json")
        verify(real=True)
    elif not sys.argv[1:]:
        verify()
    else:
        raise SystemExit("Usage: verify.py [--real]")
