# 附录 W　主段结构与换轴估计

以下保留原节号。W1、W2 在本稿分别按 (Y3) 和第 02 节读取。用受限最小值时，所有构造都能指定第一轴。第 10 和 11 节的单步精确值不在本证明的依赖链中，故略去。

## 06　两个可以直接使用的分配
### 1　谱分层与分段

记 $S$ 的降序谱为
$$
       (A,B,c)=(\mu+t+h,\mu+t-h,\mu-2t),\quad 0\le h\le3t .
$$
写 $X_i=S^{1/2}F_iS^{1/2}$，$F_i\succeq0$，$\sum F_i=I_3$。若 $S$ 奇异，把核空间的单位阵补到一格。记 $P_r$ 为前 $r$ 轴投影，$\lambda=(A,B,c,0)$。把每格质量 $a_i=\operatorname{tr}X_i$ 分成三层 $(\lambda_r-\lambda_{r+1})\operatorname{tr}(P_r F_i)$。取 $w=(A,B,c)$，第 $r$ 层只放到编号至少 $r$ 的坐标。

对 $S-X_I$ 用同谱矩阵 $(I_3-F_I)^{1/2} S (I_3-F_I)^{1/2}$。前 $j$ 层用全迹上界，后面各层用 $j(\lambda_r-\lambda_{r+1})$。所以前 $j$ 轴的扣量合法。从末层向前填容量，溢出量为各后缀供给减容量的最大值 $\max(B,2c)$。于是
$$
                          f_b/\rho\le\max(B,2c).                       \tag{W9}
$$

### 2　只在末两轴分配

令 $d(Y)=K_2(S)-K_2(S-Y)$，$0\preceq Y\preceq S$。它单调且不超过 $\operatorname{tr}Y$。取 $w_3=c,c\le w_2\le B,w_1=1-c-w_2$。若只在末两轴保留，满足总量及容量后只需
$$
                  \min(z_{I2},w_2-c+z_{I3})\le d(X_I).              \tag{W10}
$$
将支撑所在整数段分成长度至多 $b$ 的连续段，使 $D=\sum d(X_J)$ 最小。各前缀的最小费用非减，相邻差不超过该格质量。差分在任意长至多 $b$ 的段内之和至多为该段费用，因为可将其作为最后一段。先把差分给第二轴，超过容量时裁到 $B$。从各格剩余质量中填满第三轴。取 $w_2=B$，在 $D\le B$ 时得到 $f_b/\rho\le1-c-D$。若 $D>B$，同理可保留 $B+c$，得到 $f_b/\rho\le A$。

## 07　接近最坏值的分配必须满足什么
### 1　只需分析接近均匀的谱

以下对任意 $\rho\to0$ 及任意缺口长度，考虑满足 $f_b/\rho\ge2\mu-4T$ 的输入列。由 (W9)，最终 $t\le T$。第 06 节给出 $D\le2t+4T$。取子列令 $t/T\to p,\ h/T\to h_0$。用 $w_2=c$，按累计质量先给第二轴 $c$，空出 $c$，再给第三轴 $c$。步内允许分割。若同时碰到两块，缺口总质量至少为 $c$ 加扣量，故 (W10) 成立。平方代价为 $9t^2-h^2$，所以 $p\ge1/3$。

按质量降序排列最优分段，逐项取极限。对一段 $J$ 记 $a=\operatorname{tr}X_J$，$\alpha=3a$，取 $S-X_J$ 的最小单位特征向量 $u$，令 $q=u^*(S-\mu I_3)u/T$。有
$$
 d(X_J)=\operatorname{tr}((I_3-uu^*)X_J)+2t+Tq .                    \tag{W11}
$$
右侧方向外的迹全体之和为 $O(T)$。任一质量有正极限的段都渐近秩一，$\lim\alpha\le1$。下段 $\alpha,q$ 均指该段的极限。

### 2　对每个大段单独尝试换轴

断言 $q\le p-\alpha/\sqrt{2-\alpha}$。若 $q=-2p$ 已成立。否则取 $w_2=\min(B,\mu+T(q-\sigma))$，$\sigma>0$ 足够小。在本段两端各裁去很小的固定质量后，给第二轴密度 $\theta<\alpha/(2-\alpha)$。

以三倍质量为单位，在段外两侧各跳过 $L$，不够则全部跳过，其余给第三轴，至多取 $c$。取 $L<(2-\alpha)/2$ 且 $(1-\theta)L>1-\alpha$。剩余质量足以填满。缺口一旦扣到第二轴，因本段长至多 $b$，所取的本段部分必为前缀、后缀或全段，其质量有固定正下界。由 (W11)，这部分的 $d$ 至少为 $2t+T(q-o(1))$。

## 08　为什么恰好剩下三个大段
### 1　补上混合缺口的比较

若还扣到第三轴，仍以三倍质量计。本段部分的矩阵为 $a uu^*+o(1)$，$a$ 有正下界。外部矩阵 $Y$ 有 $M=\operatorname{tr}Y\ge L$、$e=u^*Yu\le1-\alpha+o(1)$。令 $l=\min(\theta a,M-L)$，则
$$
 (a-l)(M-l)\ge a(1-\theta)L>ae,\qquad
                    \lambda_{\max}(a uu^*+Y)<a+M-l .
$$
后一式将 $\lambda=a+M-l$ 代入
$u^*(\lambda I_3-Y)^{-1}u\le(1+e/(\lambda-M))/\lambda$ 即得，余量一致为正，足以吸收 $3(w_2-c)=O(T)$。故由 $d(Z)\ge\operatorname{tr}Z-\lambda_{\max}(Z)$ 得 (W10)。令各裁剪和 $\sigma$ 趋零，$\theta$ 取上限。平方代价除以 $\rho$ 至少要补偿 $\theta\alpha/3$。因平方代价恰为 $(\mu+t-w_2)^2-h^2$，得到断言。

### 2　所有正质量段都必须达到上限

对 $-2p\le q\le p-f,\ f=\alpha/\sqrt{2-\alpha}$ 有
$$
 (1-\alpha)(2p+q)\ge
          \tfrac23\alpha[2(1-p)+(3/p-1)q].                          \tag{W12}
$$
检验两个端点即可。左端严格。右端先用 $(1-\alpha)/\alpha\ge(2/3)(1/f-1)$，再用凸函数 $(1/f-1)(3p-f)$ 在 $f=p$ 的切线。取等要求 $\alpha=p=1,q=0$。

把左端的 $2p+q$ 改用 $d(X_J)/T$。对 $\alpha\to0$ 的段，若除以 $\alpha$ 的差有界于上，则 (W11) 迫使 $q\to-2p$，仍有严格正差。因而全部小段有统一的正余量乘 $\alpha$。对固定正质量段至多有 $o(1)$ 误差。由 (W11) 及柯西不等式，$\sum\alpha q=o(1)$，因为各段用 $a uu^*$ 替换的核范数总误差为 $O(\sqrt T)$。相加得 $D/T\ge6p+4(1-p)+o(1)$，恰达上界。故小段总质量趋零，余下恰有三个主段，$p=1$，各 $q=0$。上节代价再给 $h_0=0$。

## 09　有多少质量可以离开主段
### 1　精确记账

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

### 2　小段朝向末轴的后果

为核实最后一句，记 $P$ 为前两轴投影。由 (W11) 有 $\operatorname{tr}(P X_J)\le 2d(X_J)+O(a_J d(X_J)/t)$，故 $\operatorname{tr}((S-cI_3)F_J)=O(t+a_J)d(X_J)$。于是 $\operatorname{tr}(PR)=o(K)+O(E)$。对 $S-\mu I_3$ 取迹，利用 $Q_i=o(t)$，得
$$
        \sum Q_i=(2+o(1))tK+O(tE).                                \tag{W14}
$$


## 12　换轴时如何处理跨段的缺口
### 1　矩阵误差的量级

记 $p_i=S^{1/2}v_i/\|S^{1/2}v_i\|$，主段在 $p_i$ 外的迹为 $e_i$。由 $N_iv_i=0$ 与第 09 节，
$$
 \begin{gathered}
 e_i\le(\mu+O(t))\nu_i,\quad
 a_i=\mu+O(t)-\mu k_i+O(E),\\
 |\langle p_i,p_j\rangle|=O(K+t)\quad(i\ne j),\qquad
 p_i^*(S-\mu I_3)p_i=Q_i+O(t^2).
 \end{gathered}
$$
夹角估计来自 $\sum(1-k_i)P_i=I_3-R$，其列矩阵的两个格拉姆矩阵距单位阵同样近。以下记 $d_0=T+K^2+E$。

### 2　可以同时保留两类量

给一个主段的中间部分分配第二轴，另两个主段给第三轴。后两段从两端各剪去固定小质量，密度不超过 $0.7$，足以填满第三轴。分配也可对调，让两个主段以同样方式填第二轴，一个主段给第三轴。剩余小段一律不用。

若缺口两类都扣到，记单独那段的截取质量为 $a$，另两段合计为 $M$，有 $M$ 一致离零。由 (W11) 或最大特征值界，$d$ 至少为 $\min(a,M)-O(\sqrt{d_0})$。若 $a\ge0.8M$，足够支付低密度那一类及 $w_2-c=O(T)$。

若 $a<0.8M$，记双段截取矩阵为 $Y$，它不超过两整段之和，故 $p_i^*Yp_i=O((K+t)^2+E)$。沿单段方向及其正交补分块，两对角块上界为 $a+O(d_0)$、$M+O(d_0)$，交叉块为 $O(\sqrt{d_0})$。由固定谱隙，最大根至多 $M+O(d_0)$，所以 $d\ge a-O(d_0)$。只需在单段两端再各裁去足够大的常数乘 $d_0$ 的保留量，即可满足 (W10)。每个非空截取是前缀、后缀或全段，故此裁剪有效。其余只扣第二轴的情形将在下两节处理。

## 13　为什么端点的尺度是平方根
### 1　任意较长的截取都能换轴

设 $Y$ 是主段 $i$ 内一段的矩阵，质量 $a\ge\varepsilon$。在 $p_i$ 方向外的迹至多 $e_i$。将 $S-Y$ 按这个方向分块，首项与其余谱的间距至少 $a-O(T+E)$，交叉块范数至多 $O(T)+\sqrt{ae_i}$。由最小根的下界
$$
      d(Y)\ge2t+Q_i-O(T^{3/2}+E).              \tag{W16}
$$
这里直接配方给出 $O(T^2/a+T\sqrt{e_i/a}+e_i)$，其中混合项也可由其余两项吸收。

### 2　强迫参数接近到下一阶

记 $\Delta=(T-t)/T=o(1)$。若 $\Delta/\varepsilon\to\infty$，由 (W13) 有 $K=O(\Delta),\ E=O(T\Delta)$。此时 (W16) 的粗界还不够。改用 (W11)，最小单位方向偏离 $p_i$ 至多
$$
                    O(T/a+\sqrt{e_i/a}) .
$$
舍去方向外的非负迹，得到 $d(Y)\ge2t+Q_i-o(T\Delta)$，因为 $\sqrt{T\Delta/\varepsilon}=o(\Delta)$。

取 $Q_i$ 最大段，按第 12 节的单段方式，两端另各剪去 $\varepsilon$。令 $w_2=\mu+Q_i-o(T\Delta)$，负向调整足以用上式。第一轴与第三轴仍按第 06 节选取。由 (W14) 有 $Q_i\ge-o(T\Delta)$。得到 $\gamma\le\mu+\mu K+o(\Delta)$，平方代价除以 $\rho$ 至多 $\mu-2\Delta/3+o(\Delta)$。若 $K$ 接近 $2\Delta$，还需保留 $Q_i\ge(2/3+o(1))tK-o(T\Delta)$ 带来的 $-4K/9$。于是总成本除以 $\rho$ 至多 $2\mu-2\Delta/3-K/9+o(\Delta)$，矛盾。

故 $\Delta=O(\varepsilon),K=O(\varepsilon),E=O(\varepsilon^3)$。再次使用同一单段方式及方向估计，若 $\max Q_i/\varepsilon^3\to\infty$，谱代价的下降将超过 $O(\varepsilon)$，仍矛盾。由 (W14) 得全部 $Q_i=O(\varepsilon^3)$。
