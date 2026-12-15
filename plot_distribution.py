# plot_distribution.py -- 绘制三种方法的弦长与扭角展向分布
# 依赖：numpy, matplotlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from blade_design import design, rrs, R, lam, alpha_des

methods = [('betz', 'Betz', 'tab:blue'),
           ('glauert', 'Glauert', 'tab:orange'),
           ('wilson', 'Wilson', 'tab:green')]

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for key, label, color in methods:
    res = [design(key, rr) for rr in rrs]
    c = [x[3] for x in res]
    beta = [np.degrees(x[0]) - alpha_des for x in res]
    ax[0].plot(rrs, c, 'o-', ms=3, color=color, label=label)
    ax[1].plot(rrs, beta, 'o-', ms=3, color=color, label=label)

ax[0].set_xlabel('r/R'); ax[0].set_ylabel('chord c (m)')
ax[0].set_title('Chord distribution')
ax[1].set_xlabel('r/R'); ax[1].set_ylabel('twist angle (deg)')
ax[1].set_title('Twist distribution')
for a in ax:
    a.grid(alpha=.3); a.legend()
fig.suptitle('Blade geometry: Betz vs Glauert vs Wilson  (R=%.2f m, tip speed ratio=%.2f)' % (R, lam))
fig.tight_layout()
fig.savefig('chord_twist_distribution.png', dpi=160)
print('saved chord_twist_distribution.png')
