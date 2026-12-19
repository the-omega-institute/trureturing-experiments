# 定理 U 的窗口（约化模型，按 Tr D = 1 归一）。只是工具函数。
#   omega_c(U) = 2c s + (1-c) s^2 - (1+c) U，s = (1-U)^2/4 + U^2；U_c(c) 是它在 (0,1/5) 里的唯一零点。
#   反设第一份不胜出，则对每个 n >= 0：
#     (W1) lambda_max(S_n) <= 1/U(rho_n) <= 1/U_c(c)
#     (W2) lambda_max(S_n)^2 <= nu_n / U_c(c)        （U(rho_{n+1}) = nu_n / lambda_max(S_n)^2）
#   lambda_max(S_n) >= lam_plus = S 在 span(e, f5) 上的 2x2 块 [[w+3m, 2x],[2x, 1]] 的大本征值。
import numpy as np
from fractions import Fraction as Fr


def varsigma(U):
    return (1 - U) ** 2 / 4 + U * U


def omega_c(c, U):
    s = varsigma(U)
    return 2 * c * s + (1 - c) * s * s - (1 + c) * U


def Uc(c):
    lo, hi = 0.0, 0.2
    for _ in range(200):
        mid = (lo + hi) / 2
        if omega_c(c, mid) > 0: lo = mid
        else: hi = mid
    return lo


def LamW(c):
    return 1 / Uc(c)


def lam_plus(a3, b):
    """[[a3, b],[b, 1]] 的大本征值；a3 = w + 3m，b = 2x。"""
    return 0.5 * (a3 + 1 + np.sqrt((a3 - 1) ** 2 + 4 * b * b))


def lam3(a3, r, d2, b):
    """[[a3, r, b],[r, d2, 0],[b, 0, 1]] 的最大本征值（span(e, r_hat, f5) 的压缩）。"""
    M = np.zeros(np.shape(a3) + (3, 3))
    M[..., 0, 0] = a3; M[..., 0, 1] = M[..., 1, 0] = r; M[..., 0, 2] = M[..., 2, 0] = b
    M[..., 1, 1] = d2; M[..., 2, 2] = 1
    return np.linalg.eigvalsh(M)[..., -1]


def omega_exact(c, U):
    """omega_c(U)，c、U 为 Fraction。"""
    s = (1 - U) ** 2 / 4 + U * U
    return 2 * c * s + (1 - c) * s * s - (1 + c) * U


def LamW_dyadic(ca, den=4096):
    """不小于 1/U_c(ca) 的二进有理数 n/den，并用精确有理数核对 omega_{ca}(1/LamW) >= 0。"""
    n = int(np.ceil(LamW(float(ca)) * den))
    while True:
        L = Fr(n, den)
        if L > 5 and omega_exact(Fr(ca), 1 / L) >= 0: return L
        n += 1
