# 有多少质量可以离开主段

## 1　精确记账

以下 $i=1,2,3$ 表示三个主段，$X_i,F_i,a_i,d_i$ 改指段总量。令 $P_i=v_iv_i^*$ 为 $F_i$ 的首特征投影，写
$$
 \begin{gathered}
 F_i=(1-k_i)P_i+N_i,\qquad N_i P_i=0,\qquad \nu_i=\operatorname{tr}N_i,\\
 K=\sum k_i,\quad R=I_3-\sum(1-k_i)P_i,\quad
 Q_i=v_i^*(S-\mu I_3)v_i,\quad E=D-6t .
 \end{gathered}
$$
有 $K=\operatorname{tr}R=o(1)$，$Q_i=o(t)$，$|v_{i3}|^2\to1/3$。这里第三坐标指 $S$ 的末特征方向。主段的 (W11) 方向与 $v_i$ 渐近平行。

对所有分段，$d(X_J)-\operatorname{tr}((S-cI_3)F_J)=c(\operatorname{tr}F_J-1)+\lambda_{\min}(S-X_J)\ge0$，因 $S-X_J\succeq(1-\|F_J\|)S$。对主段用最小方向估计，得到
$$
       c\sum\nu_i+(2+o(1))tK\le E\le4(T-t)=o(t).                   \tag{W13}
$$
三个主段各有 $d_i=2t+o(t)$，所以小段费用之和为 $o(t)$。小段最小方向因此一致趋近末轴，由 (W11) 其方向外总迹至多为小段费用。更精确地，所有小段的方向外迹为 $O(E)$，因为对小段有 $d(X_J)\le O(E_J)+o(1)d(X_J)$，其中 $E_J$ 为上述非负差。

## 2　小段朝向末轴的后果

为核实最后一句，记 $P$ 为前两轴投影。由 (W11) 有 $\operatorname{tr}(P X_J)\le 2d(X_J)+O(a_J d(X_J)/t)$，故 $\operatorname{tr}((S-cI_3)F_J)=O(t+a_J)d(X_J)$。于是 $\operatorname{tr}(PR)=o(K)+O(E)$。对 $S-\mu I_3$ 取迹，利用 $Q_i=o(t)$，得
$$
        \sum Q_i=(2+o(1))tK+O(tE).                                \tag{W14}
$$