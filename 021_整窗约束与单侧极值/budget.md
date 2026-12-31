# 把未进入两张表的能量留作误差预算

## 1　主段之外

令 $R=I_3-\sum_i(1-k_i)v_iv_i^*$，$P$ 为 $S$ 的前两轴投影。附录 W 的 (W13) 后证明小段费用和为 $O(E)$。小段总质量为 $O(K)$。逐段用
$\operatorname{tr}(PX_J)\le 2d(X_J)+O(\operatorname{tr}X_J\,d(X_J)/t)$，相加得 $\operatorname{tr}(PR)=O(\varepsilon^2)$。利用 $\operatorname{tr}R=K$，
$$
 \sum_i Q_i=2tK+O(\varepsilon^4),\qquad
                   \sum_i q_i=6R_0+O(\varepsilon).
$$
第一式对 $S-\mu I_3$ 取迹，使用了 $\sum k_i Q_i=O(\varepsilon^4)$。

## 2　每个主段的最小根

在 $y^*(I_3-F_i)y/(y^*S^{-1}y)$ 中，以 $v_i$ 为试向量。分母为 $\mu^{-1}+O(\varepsilon^3)$，故最小值为 $O(k_i)$。最小方向在 $v_i$ 外的分量为 $O(k_i T)$，由正交补上 $I_3-N_i$ 的固定谱隙及 $S^{-1}=\mu^{-1}I_3+O(T)$ 直接得到。于是最小根至少 $k_i(\mu-O(\varepsilon^3))$。

代入 $d(X_i)=\operatorname{tr}X_i+\lambda_{\min}(S-X_i)-c$，用 $\operatorname{tr}(SN_i)\ge e_i$ 和小段费用非负，得
$$
 \begin{aligned}
 E/\varepsilon^3&\ge 6R_0+\sum_i e_i/\varepsilon^3-O(\varepsilon),\\
 f_b^+/\rho&\le2\mu-4T+4x\varepsilon^3-E .
 \end{aligned}                                                        \tag{Y6}
$$
第二行用差分方案的 $1-c-D$。另有主段质量 $a_i=\mu-r_i\varepsilon+O(\varepsilon^3)$。