# 两个方向的实际代价

## 1　上界的最后一步

窗口的第 $j$ 轴归一化平方亏损至少为 $\sigma w'_j-(1-C''a)z_{Ij}$，因为指数亏损函数的导数至多为 1。故真前缀由上节的余量保证，全和由迹界保证。全程对角迹至少为
$\sum_j\sqrt{1-2a\sigma w'_j}-\eta\sum_j R_j$，其中 $\sum R_j\le a(\gamma+O(\xi))$。另一方面 $V$ 至多为把根号内 $w'$ 换为 $\lambda'$ 后的总和。

两向量和相等，$\lambda'=\lambda(S)+O(\xi)$。将根号展开至二阶，三阶余项之差为 $O(a^3\|w'-\lambda'\|)$。用 $\|w-\mu\mathbf1\|=O(t+T)$，这是因为 $f_g^+\le\rho$。比较两平方范数时先减均值，替换向量的误差至多 $O(\xi(t+T+\xi))$。由 $a/\xi\le1+O(\xi)$ 和 $3/D=1+O(\xi)$ 得
$$
 \frac{3(V/D-1)}{\rho\xi^2}\le
       f_g^+/\rho+O(\xi+\xi(t+T+\xi)/\rho).                          \tag{Y19}
$$
先用 $f_g^+/\rho\le\max(B,2c)$。若左侧至少 $2\mu-4T$，则 $B\le1/2$ 被排除，故 $t=O(T)$。此时误差为 $O(\varepsilon^4)$，用第 11 节即可。

## 2　下界的输入

取第 12 节的三组，第一组长 $b\le g$，相邻组间两段短空弧各恰好 $g$ 步，余下空位组成一段长空弧。放 $e^{-\xi X_i}$，空位放单位阵，矩形多出的部分补零。在最后一个非空位右乘 $I_3+O(\xi^2)$ 的极分解校正，使从长空弧开始的全积 $P$ 正定。取全部实际窗口预算，$V\ge\operatorname{tr}P=3-\xi+\xi^2\operatorname{tr}S^2/2+O(\xi^3)$。