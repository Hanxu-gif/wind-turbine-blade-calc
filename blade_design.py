# blade_design.py
# 三种方法的叶片气动外形设计（Betz / Glauert / Wilson）与叶素动量回代核算
# 依赖：numpy
import numpy as np

# ---------------- 1. 总体参数 ----------------
P_elec, V0, n_rpm = 6.03e3, 7.0, 72.0     # 额定电功率 W、设计风速 m/s、风轮转速 r/min
Cp_des, eta_m, eta_g, rho, B = 0.43, 0.92, 0.95, 1.225, 3

P_rotor = P_elec / (eta_m * eta_g)            # 风轮轴功率
A = P_rotor / (0.5 * rho * V0 ** 3 * Cp_des)  # 扫掠面积
R = np.sqrt(A / np.pi)                        # 风轮半径
omega = n_rpm * 2 * np.pi / 60
lam = omega * R / V0                          # 设计叶尖速比

# ---------------- 2. 翼型极曲线（S825） ----------------
alpha_tab = np.array([-5, 0, 5, 8, 10, 12, 14, 16, 20], float)
cl_tab = np.array([-0.00377, 0.55762, 1.07934, 1.34045, 1.48357,
                   1.54505, 1.53367, 1.43254, 1.19127])
cd_tab = np.array([0.01419, 0.01552, 0.01931, 0.02519, 0.03225,
                   0.04626, 0.07241, 0.11992, 0.22460])


def foil(a):
    """按攻角插值得到升力、阻力系数"""
    return (float(np.interp(a, alpha_tab, cl_tab)),
            float(np.interp(a, alpha_tab, cd_tab)))


alpha_des = float(alpha_tab[np.argmax(cl_tab / cd_tab)])   # 升阻比最大处
Cl_des, Cd_des = foil(alpha_des)


# ---------------- 3. 基础函数 ----------------
def prandtl(rr, phi):
    """Prandtl 叶尖损失因子"""
    f = 0.5 * B * (1 - rr) / (rr * max(np.sin(phi), 1e-5))
    F = (2 / np.pi) * np.arccos(min(max(np.exp(-min(f, 60)), -1), 1))
    return max(F, 0.05)      # 叶尖下限截断


def glauert_consistent(phi, rr, use_tip):
    """给定入流角，解出相容的 a、a'、c"""
    lam_r, r = lam * rr, rr * R
    CT = Cl_des * np.cos(phi) + Cd_des * np.sin(phi)
    CQ = Cl_des * np.sin(phi) - Cd_des * np.cos(phi)
    k = CQ / (CT * lam_r)
    a = (1 - lam_r * np.tan(phi)) / (1 + k)
    ap = (1 - a) / (lam_r * np.tan(phi)) - 1
    F = prandtl(rr, phi) if use_tip else 1.0
    c = 8 * np.pi * F * r * a * np.sin(phi) ** 2 / (B * CT * (1 - a))
    return a, ap, c, F


def design(method, rr):
    """单截面设计：method = 'betz' / 'glauert' / 'wilson'"""
    lam_r = lam * rr
    if method == 'betz':                     # a=1/3, a'=0, Cd=0
        phi = np.arctan(2 / (3 * lam_r))
        a, ap, F = 1 / 3, 0.0, 1.0
        c = 4 * np.pi * rr * R * np.sin(phi) * np.tan(phi) / (B * Cl_des)
    else:                                    # 局部功率系数最大寻优
        best = -1e18
        best_var = None
        lim = np.arctan(1 / lam_r) * 0.999   # a>0 的可行上界
        for phi in np.linspace(np.radians(0.5), lim, 2000):
            a, ap, c, F = glauert_consistent(phi, rr, method == 'wilson')
            if not np.isfinite(c) or a <= 1e-3 or a >= 0.95:
                continue
            CQ = Cl_des * np.sin(phi) - Cd_des * np.cos(phi)
            dcpl = B * (1 - a) ** 2 * CQ * c * lam_r / (np.pi * R * np.sin(phi) ** 2)
            if dcpl > best:
                best, best_var = dcpl, (a, ap, c, F, phi)
        a, ap, c, F, phi = best_var
    return phi, a, ap, c, F


# ---------------- 4. 展向分布计算 ----------------
rrs = np.round(np.arange(0.20, 1.0001, 0.05), 2)

print('总体参数：')
print('  风轮半径 R = %.3f m' % R)
print('  设计叶尖速比 lam = %.3f' % lam)
print('  设计攻角 alpha = %.1f deg' % alpha_des)
print()
print('r/R    betz_c   betz_b   glau_c   glau_b   wils_c   wils_b')
for rr in rrs:
    row = [rr]
    for m in ('betz', 'glauert', 'wilson'):
        phi, a, ap, c, F = design(m, rr)
        row += [c, np.degrees(phi) - alpha_des]
    print('%4.2f   ' % row[0] + '    '.join('%6.3f' % v for v in row[1:]))


# ---------------- 5. 几何回代：叶素动量求 Cp ----------------
def bem_cp(rrs_in, cs, betas, lam_op):
    """给定几何（各截面弦长 c 与扭角 beta），回代叶素动量程序求 Cp"""
    cp = 0.0
    for rr, c, beta in zip(rrs_in, cs, betas):
        lam_r, r = lam_op * rr, rr * R
        a = ap = 0.10                        # 诱导因子初值
        for _ in range(500):                 # 欠松弛迭代，防止高诱导区振荡
            phi = np.arctan((1 - a) / ((1 + ap) * lam_r))
            Cl, Cd = foil(np.degrees(phi) - beta)
            CT = Cl * np.cos(phi) + Cd * np.sin(phi)
            CQ = Cl * np.sin(phi) - Cd * np.cos(phi)
            sig = B * c / (2 * np.pi * r)
            F = prandtl(rr, phi)
            a_t = min(sig * CT / (4 * F * np.sin(phi) ** 2 + sig * CT), 0.60)
            den = 4 * F * lam_r * np.sin(phi) ** 2 - sig * CQ
            ap_t = sig * CQ / den if den > 1e-9 else 0.0
            a += 0.25 * (a_t - a)
            ap += 0.25 * (min(max(ap_t, -0.5), 2.0) - ap)
        # 每段展向宽度 0.05
        cp += 0.05 * B * (1 - a) ** 2 * CQ * c * lam_r / (np.pi * R * np.sin(phi) ** 2)
    return cp


# 叶尖截面(r/R=1.00)处 F 趋于零、叶素理论失效，积分取 r/R=0.20~0.95 共 16 个截面
rrs_bem = rrs[:-1]
print()
print('几何回代核算：')
for m in ('betz', 'glauert', 'wilson'):
    res = [design(m, rr) for rr in rrs_bem]
    cs = [x[3] for x in res]
    bts = [np.degrees(x[0]) - alpha_des for x in res]
    print('  %-8s Cp(%.3f) = %.3f' % (m, lam, bem_cp(rrs_bem, cs, bts, lam)))