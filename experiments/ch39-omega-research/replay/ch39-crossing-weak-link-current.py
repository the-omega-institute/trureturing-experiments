"""两支希格斯平面波对独立弱链及完整双钟接线的一阶变分差。"""

from pathlib import Path
from runpy import run_path

from flint import arb

previous = run_path(str(Path(__file__).with_name("ch39-clock-torque-jump.py")))


def verify():
    a,b,h,c,single,root = previous["crossing"]()
    p = a.sin()*b.sin()
    y = 2*single-3-2*p*p*(1-c*c)
    # 第二向 V 的自旋轴分量。相位 e^{ib n·σ}，用三元实向量表述。
    pole = [arb(0),arb(0),arb(1)]
    other = [(1-c*c).sqrt(),arb(0),c]
    spin_k = pole
    spin_l = [(a.sin()*x+b.sin()*v)/root for x,v in zip(pole,other)]
    def cross(x,y):
        return [x[(j+1)%3]*y[(j+2)%3]-x[(j+2)%3]*y[(j+1)%3] for j in range(3)]
    def current(angle,spin):
        # 采用 e^{-ik·x}。两条正向链的最优本征线见同一符号约定。
        perp = cross(other,spin)
        return [y*(b.sin()*v*angle.cos()-angle.sin()*(b.cos()*s-b.sin()*w))
                for v,s,w in zip(other,spin,perp)]
    jk, jl = current(arb(0),spin_k),current(h,spin_l)
    mismatch = sum((x-z)**2 for x,z in zip(jk,jl)).sqrt()
    # δV=i(n·σ)V 的单位方向；标量边能量的一阶梯度为该向量的二倍。
    assert mismatch > arb(".36353641")
    print("第二条正向弱链两支的标量梯度差范数及最坏支下界",
          (2*mismatch).str(15), mismatch.str(15))
    # 若在齐次双钟族中移动第二钟角，同时改变 V、V 逆与闭合链。
    per_angle = 4*y*(b.sin()*(1-h.cos()) +
                      h.sin()*b.cos()*(b.sin()+c*a.sin())/root)
    assert per_angle > 1
    print("完整双钟接线沿第二钟角的每胞斜率跳跃",per_angle.str(15))
    # 不同平移的单支纯平面波有一致的局域流，不产生 ±(L−K) 的源。
    # 对已知分支内任意 K,-K 自旋叠加，跨两支的频率与 0、±2K、±2L 不同。
    K=(1,0,-1,0)
    L=(1,1,-1,-1)
    diff=tuple((v-u)%16 for u,v in zip(K,L))
    for wave in (K,L):
        available={tuple((k*v)%16 for v in wave) for k in (0,2,-2)}
        assert diff not in available and tuple((-v)%16 for v in diff) not in available


if __name__ == "__main__":
    verify()
