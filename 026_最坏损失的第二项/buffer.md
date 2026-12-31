# 一段质量如何强迫换轴

## 1　两侧各留一段空白

选 (R5) 中任一段，沿子列 $\alpha_I\to\alpha>0$，$s_I\to s$，$u$ 收敛。沿切开后的直线，以 $na_i$ 计质量，允许步内分割。固定小 $\tau>0$，在段内两端各去掉质量 $\tau$，余下按比例 $\theta$ 留给倒数第二轴。段外两侧各空出质量 $B$，不足则该侧全空，其余取 $1-\tau$ 给末轴。这里
$$
 0<\theta<\theta_0=1-\frac{2(1-\alpha)}{n-1-\alpha},\quad
 B<(n-1-\alpha)/2,\qquad (1-\theta)B>1-\alpha .
$$
各量换回原单位并乘 $1-Ch$。总量和容量足够。若 $s>-(n-1)m$，在 (R8) 取 $t=\min(z,s-\sigma)$，$\sigma>0$ 充分小。

## 2　核查混合的缺口

缺口若碰到段内保留量，因段长至多 $g$，它在段内至少取走质量 $\tau$。记这部分质量为 $a$，则 $nX_{G\cap I}=auu^*+o(1)$。由 (R7) 的最小化形式，$d_p(G)\ge\epsilon(d_0+s_I-o(1))$，因为只计段内部分时最小向量已趋于 $u$ 的方向。故只碰到这一类时 (R3) 成立。

若还碰到末轴保留量，设 $Y=nX_{G\setminus I}$，$M=\operatorname{tr}Y\ge B$，$e=u^*Yu\le1-\alpha+o(1)$。令 $l=\min(\theta a,M-B)$。则
$$
 (a-l)(M-l)\ge a(1-\theta)B>ae,\quad
 \lambda_{\max}(auu^*+Y)<a+M-l .
$$
后式因 $\lambda>M$ 时 $u^*(\lambda I-Y)^{-1}u\le(1+e/(\lambda-M))/\lambda$。乘积差至少为 $\tau[(1-\theta)B-(1-\alpha)]/2$，故严格余量一致，故 $nd_p(G)\ge l$ 且可再吸收 $O(\epsilon)$，满足 (R3)。未碰段内保留量时自动成立。

令 $\tau,\sigma\downarrow0$，$\theta\uparrow\theta_0$。由 (R4)、(R8)，改谱代价至少为 $\alpha\theta_0/n$，故 $s\le m-L\sqrt{\alpha\theta_0}$。若 $s=-(n-1)m$，由 $nx\ge1$ 结论仍成立。