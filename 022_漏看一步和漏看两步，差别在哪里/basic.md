# 两个可以直接使用的分配

## 1　谱分层与分段

记 $S$ 的降序谱为
$$
       (A,B,c)=(\mu+t+h,\mu+t-h,\mu-2t),\quad 0\le h\le3t .
$$
写 $X_i=S^{1/2}F_iS^{1/2}$，$F_i\succeq0$，$\sum F_i=I_3$。若 $S$ 奇异，把核空间的单位阵补到一格。记 $P_r$ 为前 $r$ 轴投影，$\lambda=(A,B,c,0)$。把每格质量 $a_i=\operatorname{tr}X_i$ 分成三层 $(\lambda_r-\lambda_{r+1})\operatorname{tr}(P_r F_i)$。取 $w=(A,B,c)$，第 $r$ 层只放到编号至少 $r$ 的坐标。

对 $S-X_I$ 用同谱矩阵 $(I_3-F_I)^{1/2} S (I_3-F_I)^{1/2}$。前 $j$ 层用全迹上界，后面各层用 $j(\lambda_r-\lambda_{r+1})$。所以前 $j$ 轴的扣量合法。从末层向前填容量，溢出量为各后缀供给减容量的最大值 $\max(B,2c)$。于是
$$
                          f_b/\rho\le\max(B,2c).                       \tag{W9}
$$

## 2　只在末两轴分配

令 $d(Y)=K_2(S)-K_2(S-Y)$，$0\preceq Y\preceq S$。它单调且不超过 $\operatorname{tr}Y$。取 $w_3=c,c\le w_2\le B,w_1=1-c-w_2$。若只在末两轴保留，满足总量及容量后只需
$$
                  \min(z_{I2},w_2-c+z_{I3})\le d(X_I).              \tag{W10}
$$
将支撑所在整数段分成长度至多 $b$ 的连续段，使 $D=\sum d(X_J)$ 最小。各前缀的最小费用非减，相邻差不超过该格质量。差分在任意长至多 $b$ 的段内之和至多为该段费用，因为可将其作为最后一段。先把差分给第二轴，超过容量时裁到 $B$。从各格剩余质量中填满第三轴。取 $w_2=B$，在 $D\le B$ 时得到 $f_b/\rho\le1-c-D$。若 $D>B$，同理可保留 $B+c$，得到 $f_b/\rho\le A$。