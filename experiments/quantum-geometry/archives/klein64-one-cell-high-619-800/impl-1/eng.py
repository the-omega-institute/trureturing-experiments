# 约化模型（5x5）数值引擎。第一份 = 坐标 0..3，第二份 = e5；态按 S55 = 1 归一。
import numpy as np
I4 = np.eye(4)
H4 = np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]], float) / 2


def cayley(k6):
    K = np.zeros((4, 4)); iu = np.triu_indices(4, 1)
    K[iu] = k6; K = K - K.T
    return np.linalg.solve(I4 - K, I4 + K)


def house(v):
    e = np.array([1.0, 0, 0, 0]); w = v - e
    n = np.linalg.norm(w)
    if n < 1e-14: return I4.copy()
    w = w / n
    return I4 - 2 * np.outer(w, w)


def flat_frame(ah):
    return house(ah) @ H4.T


def first(z0, c, F, a0=None):
    """纯初态 psi=(a0,1)，|a0|^2=z0，第一拍。返回 (S, L)。"""
    if a0 is None: a0 = np.array([1.0, 0, 0, 0]) * np.sqrt(z0)
    psi = np.concatenate([a0, [1.0]])
    R = np.outer(psi, psi)
    return dephase(R, c, F), z0 - 4


def dephase(R, c, F):
    out = c * R.copy()
    A = R[:4, :4]
    d = np.einsum('ik,ij,jk->k', F, A, F)
    out[:4, :4] += (1 - c) * (F * d) @ F.T
    out[4, 4] = R[4, 4]
    return out / out[4, 4]


def coords(S, L):
    A = S[:4, :4]; b = S[:4, 4]
    a = 1 + L / 4
    X = A - np.trace(A) / 4 * I4
    u = b @ b; x = np.sqrt(u) / 2
    ah = b / np.sqrt(u)
    m = ah @ X @ ah / 3
    T = 4 * np.outer(ah, ah) - I4
    xt = X - m * T
    P = I4 - np.outer(ah, ah)
    w = P @ X @ ah
    tau = P @ X @ P; tau -= np.trace(tau) / 3 * P
    Q = (X * X).sum() - 3 * u
    return dict(L=L, l=L / 4, a=a, u=u, x=x, m=m, yt=np.sqrt((xt * xt).sum()), om=np.linalg.norm(w),
                t=np.sqrt((tau * tau).sum()), Q=Q, X=X, b=b, ah=ah)


def step(S, L, c, F):
    """一拍：S -> E_F(S^2)，L' 由 (F1) 精确算。"""
    d = coords(S, L)
    Lp = (2 * L + L * L / 4 + d['Q']) / (1 + d['u'])
    Y = S @ S
    return dephase(Y, c, F), Lp


def xplus(c):
    return (3 * c + np.sqrt(9 * c * c + 32 * c - 16)) / 8


def perron(c):
    xp = xplus(c)
    M = np.array([[2, 1], [6 * c * xp * xp, c * (2 + xp)]]) / (c * (2 + 3 * xp))
    ev, V = np.linalg.eig(M)
    i = np.argmax(ev.real)
    lam = ev[i].real
    evl, U = np.linalg.eig(M.T)
    j = np.argmax(evl.real)
    left = U[:, j].real; left = left / left[0]
    right = V[:, i].real; right = right / right[0]
    return xp, lam, M, left, right


def rQ(c):
    A = 12 - 21 * c * c; B = 48 - 30 * c * c
    return (B + np.sqrt(B * B + 36 * c * c * A)) / (2 * A)
