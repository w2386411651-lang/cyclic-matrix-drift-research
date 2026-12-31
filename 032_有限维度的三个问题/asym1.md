# 单一正秩所需的最小信号代价

## 1　精确到常数项

沿用 (H1) 至 (H6) 的循环收缩模型。固定 $k,d$ 且 $2d\ge k+2$。每段都限制总范数，在固定的非空位置集合额外限制同一个正秩 $m<n$ 的误差。记 $V,D$ 为一般与非负对角最优值，$n$ 为最小维度，取自然对数。

对目标倍率 $s$，在 $V/D\ge s$ 下取 $B=\log(n/V)$ 的下确界 $B_*(s)$，允许维度和预算变化。下式在固定 $m$ 或允许 $m$ 变化时均成立，
$$
 \frac{B_*(s)}{s^2}=\log s+\frac32\log\log s+
             \frac32(1+\log 2)+o(1)\qquad(s\to\infty).
$$
证明中先给出达到这个代价的构造，再对每个实际倍率 $R=V/D$ 证明相应下界。因右侧主表达式递增，即可对 $R\ge s$ 取下确界。

## 2　控制构造的两个损失

选一处有秩 $m$ 约束的段，再选一处补路与它不交的段测总量。令 $L_s=\log s$，在 (H7) 取两条补路和参数
$$
 \delta=(2L_s)^{-1/2},\quad x=1+2L_s s,\quad
 r=\left\lceil\frac{s^2}{(1-\delta^2)^3}\right\rceil,\quad
 n=mr,\quad t=(x/\delta)^{1-r}.
$$
沿用 (H8) 的秩误差上限。总量一端的段乘积为 $tU$，其中 $U=(1-\delta)(I-\delta S)^{-1}$，$S$ 为上移矩阵。逐条对角线求平方和，得 $\|tU\|_F^2\le nt^2(1-\delta)^2/(1-\delta^2)$。用此界设置总量预算，其余未指定预算取 $n$。

整圈迹为 $nt(1-\delta)$。将对角解的前 $m$ 项和余项分别用柯西不等式估计，如 (H9)，
$$
 \frac{D}{V}\le\frac1{\sqrt{r(1-\delta^2)}}+\frac1{x-1}
            \le\frac{1-\delta^2}{s}+\frac{\delta^2}{s}=\frac1s .
$$
故 $B_*(s)\le(r-1)\log(x/\delta)-\log(1-\delta)$。因 $r/s^2=1+3/(2L_s)+O(L_s^{-2})$ 且 $\log(x/\delta)=L_s+\tfrac32\log(2L_s)+o(1)$，得到所需上界。
