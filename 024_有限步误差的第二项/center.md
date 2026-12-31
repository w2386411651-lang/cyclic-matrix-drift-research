# 截掉两端仍能保留完整代价

## 1　中心区间下界

取 $I=[a_0,a_1]\subset[1,r]$，$\ell=\log(a_1/a_0)\ge L/2$。按行末 $t=T(s)$ 在开区间中的位置切分。合并各表有 $n$ 段，逐表切分共 $M$ 段。对 (B6) 的序列有
$$
 r\int_I S(t)\frac{dt}{t^2}
 \ge\frac{r\ell^2}{2n}+\frac{rm\ell^2}{2M}-O(\epsilon^{7/2}).         \tag{B7}
$$
在 $\overline s$ 与目标之间插入阶梯函数 $\overline P$。合并后每段的阶梯高度至少是右端目标。按对数长度 $h$ 积分，代价至少为 $e^h-1-h\ge h^2/2$，给出第一项。

逐表的对数段长记为 $h_j$，总和为 $m\ell$。由前稿 L 第 10 至 11 节的分段积分，$\sum h_j^2=O(\epsilon^2)$，所以 $M\gtrsim G$。单表差值相加并除以 $m$ 后，乘 $r$ 至少得
$$
 \frac r{2m}\sum h_j^2-C\sum h_j^3
                        -C\sqrt{\overline Q\sum h_j^3}.
$$

## 2　为何不会占用第三阶的能量

最后一项的绝对值至多为 $\epsilon^{1/2}\overline Q+C'\epsilon^{-1/2}\sum h_j^3$。置 $\bar h=m\ell/M$，有
$$
 \sum h_j^3\le2\bar h^2 m\ell+2(\max h_j)\sum(h_j-\bar h)^2.
$$
右端第一项为 $O(\epsilon^4)$，第二项中的最大长度为 $O(\epsilon)$。乘 $\epsilon^{-1/2}$ 后，离均差平方和的系数趋于零，可由正的平方和吸收。再用 (B6) 即得 (B7)。所有估计允许截断点切过行的内部。