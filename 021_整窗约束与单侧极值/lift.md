# 反向构造不要求最短行长

## 1　三组矩阵

从 (Y5) 取目标非负的表，并作第 04 节的截断。记 $\kappa=C_*\varepsilon$，常数最后选，先按 $0\le\kappa\le1$ 作统一估计。用第 03 节的 $t=T-(x-\kappa)\varepsilon^3,\ S,u,Y_i,M_i$，有
$$
 M_i=\mu+q_i\varepsilon^3+O(\varepsilon^4),
             \qquad(q_1,q_2,q_3)=(2x,-x,-x).
$$
置 $p=S^{1/2}e_1/\sqrt{M_1}$，$d_1$ 为 $-(I_3-pp^\top)Sp$ 的单位方向。构造全用实数。第一组沿 $p,d_1$ 所张平面拆分，另两组暂不动。

## 2　逐行放置

左右各从外往里放一行一个矩阵。记 $s$ 为两表总长度，$B_0'$ 为两表 $B$ 的末值之和，$R=M_1-\varepsilon s>0$。记 $[v]=vv^\top$，各行和唯一中间格的矩阵分别为
$$
 \varepsilon a_j[p+\sqrt2\varepsilon v_j d_1],\qquad
 R[p-\sqrt2\varepsilon^2 B_0'd_1/R].
$$
第一组之和恰为 $M_1[p]+(\varepsilon^3H+2\varepsilon^4(B_0')^2/R)[d_1]$。由柯西不等式 $B_0'$ 有界。临时总和 $\tilde S=S+O(\varepsilon^3)$，对每格同时作 $Y\mapsto CYC^\top$，$C=S^{1/2}\tilde S^{-1/2}=I_3+O(\varepsilon^3)$，精确恢复总和。

第一组连续放置，取 $b$ 为其格数，另外两组各一格，组间留至少 $b$ 个空位。每组的任一前缀、后缀或全组均可单独取到。其余位置被全空窗口覆盖。