# 先确定接近最坏值的输入形状

## 1　可沿用的部分

为证明统一上界，只需考虑任意 $\varepsilon\to0,\ b$ 可变且 $f_b^+/\rho\ge2\mu-4T$ 的序列。令 $S$ 的谱为
$$
 (A,B,c)=(\mu+t+h,\mu+t-h,\mu-2t),\quad 0\le h\le3t.
$$
写 $X_i=S^{1/2}F_iS^{1/2},\ \sum F_i=I_3$，必要时在一格补核空间投影。对 $0\preceq Y\preceq S$，记 $d(Y)=K_2(S)-K_2(S-Y)$。把支撑所在整数段分成长度至多 $b$ 的连续段，使 $D=\sum_J d(X_J)$ 最小。

附录 W 的分层方案和差分方案均满足 $f_b^+$ 的轴限制。它们以及换轴估计只使用整窗条件。沿用其中 (W9) 至 (W14)、第 12 至 13 节，得到三个主段，其余段总质量趋零。这里和下文 $i=1,2,3$ 改指主段。记
$$
 \begin{gathered}
 F_i=(1-k_i)v_iv_i^*+N_i,\quad N_i v_i=0,\quad
 p_i=S^{1/2}v_i/\|S^{1/2}v_i\|,\\
 Q_i=v_i^*(S-\mu I_3)v_i,\quad e_i=\operatorname{tr}((I_3-p_ip_i^*)X_i).
 \end{gathered}
$$
$v_i$ 为首单位特征向量。置 $E=D-6t,\ K=\sum k_i$。

## 2　不取子列极限的参数

有 $h=o(t),\ t=T-O(\varepsilon^3),\ K=O(\varepsilon)$，且 $E,Q_i,\operatorname{tr}N_i=O(\varepsilon^3)$。使用有界变量
$$
 x=(T-t)/\varepsilon^3,\quad q_i=Q_i/\varepsilon^3,\quad
 r_i=\mu k_i/\varepsilon,\quad R_0=\sum_i r_i,\quad q_1\ge q_2\ge q_3 .
$$