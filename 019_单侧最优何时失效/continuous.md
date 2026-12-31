# 用一个单调量衡量连续覆盖的成本

## 1　为什么可以用连续斜率

允许每侧斜率为非负平方可积函数。写
$$
 M(s)=\frac{1+B(s)}s,\qquad \delta(s)=Z(s)+s-X,\qquad T=X+m .
$$
对 $0<s<T$ 取 $z=X-s$。由有限表的前缀性质，再由连续性令 $s\uparrow T$，在 $0<s\le T$ 处至少有一侧满足 $\delta(s)\ge0$。称这一侧覆盖 $s$。

反向给两侧在 $[0,T]$ 上使用相同网格，格宽至多为 $h<X$，每格换成平均斜率并删去尾部。节点上 $B$ 不变，$H$ 不增，故 $Z$ 不减。两侧最小能量降至 $m'\le m$。取 $X'=X-h$。若 $z>-m'$ 且 $u=X'-z>0$，在不小于 $u$ 的首个节点 $s$ 选覆盖该节点的一侧。因 $s-u<h$，该侧有 $Z_{\rm new}(s)\ge X-s>z$，长度足够。只用一侧时保留另一侧为空。因此求不限制行数的上确界时，两种表述相同。

## 2　覆盖区间上的下界

置 $v=M-V$。由 $M'=-v/s,\ \delta'=1-v^2$，有
$$
 \frac{d}{ds}\left(M-\frac{\delta}{2s}+\log s\right)
       =\frac{(v-1)^2}{2s}+\frac{\delta}{2s^2}.                       \tag{P4}
$$
若一侧覆盖 $[1,S]$，括号内的量不减。由柯西不等式 $Z\le2M-1/s$，在 1 处该量至少为 $X/2$。因此 $M(S)\ge X/2-\log S+\delta(S)/(2S)$。

记 $R=e^{X/2-1}$。当 $1\le S\le R$ 时，$X/2-\log S\ge1$，代入 $H(S)=SM(S)^2-X+S-\delta(S)$ 得
$$
 E\ge H(S)\ge A(X,S):=S\left[1+(X/2-\log S)^2\right]-X.            \tag{P5}
$$
