# 附录 B　端点代价与达到下界的构造

以下沿用原节号和该附录自身的记号。仅采用单表版本。请将 m 取 1，r 取 7/3，L 取 log r，A 取 1，k 取 L，步长参数取 G 的负二分之一次方。X 的基准是 2+2L，能量基准是 2(r−1−L)。D 为 (r−1)X−E，D_G 为其上确界。此处 (B3) 只需门槛为正时单表可用长度至少为 X−z。构造本身满足更强的条件。
 
原稿关于矩阵问题系数的解释已经撤回，此处只复用局部分析和构造。稳定性、上界先行的顺序及 (B6) 的来源见修订稿第 18 至 19 节。附录末段 (B4) 的公式见修订稿第 19 节。

## 03　连续长度与实际长度之差
### 1　逐表使用前稿 L 的恒等式

令 $T(s)=X_*-Z(s)$，则 $T'=(p-V)^2$。以 $s_i(t)$ 记第 $i$ 张表的反函数，在 $[1,r]$ 的固定小邻域都有定义。置 $\theta=X-X_*$，记 $S(t)=\overline{s(t)}-t-\theta$。由 (B3) 有
$$
     \overline{s(t)}\ge\overline{P(X_*-t)}\ge t+\theta .
$$
对单表用 $d=s(1),\ c=s(r)$。记 $\sigma$ 为 $V$ 在 $[0,d]$ 上减去该段均值后的平方积分，$N$ 为 $p$ 在 $[d,c]$ 上正变差的两倍。用 $z=\log(r/t)$ 置 $u=t/s(t),\ v=u\sqrt{s'(t)},\ \alpha^2=r/c$。有 $u'=v^2-u,\ u(0)=\alpha^2$，导数对 $z$ 取。记
$$
 \begin{aligned}
 R&=\int_0^L[(v-1)^2-(u-1)(1-\alpha^2/u)]\,dz,\\
 Q_i&=E-H(c)+c[(p(c)-1)^2+\sigma+2N+R].
 \end{aligned}
$$
由 (L8) 至 (L11)，$R\ge0$，并且
$$
 \Delta=2rL-D=\overline Q+r\int_1^r S(t)\frac{dt}{t^2}.             \tag{B5}
$$

### 2　取接近最优的表

以下取 $D_G-D=o(\epsilon^3)$。由修订稿第 19 节所述的构造及 (L12)、(L13) 在全区间的结论，
$$
 \Delta=rAL^2\epsilon^2+O(\epsilon^3),\qquad Q_i=O(\epsilon^3),
 \quad \sup_{[1,r]}|s_i-t|^2+\int_1^r(\sqrt{s_i'}-1)^2dt=O(\epsilon^3).
                                                                    \tag{B6}
$$
表数固定，所以平均代价的界适用于每张表。

## 04　截掉两端仍能保留完整代价
### 1　中心区间下界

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

### 2　为何不会占用第三阶的能量

最后一项的绝对值至多为 $\epsilon^{1/2}\overline Q+C'\epsilon^{-1/2}\sum h_j^3$。置 $\bar h=m\ell/M$，有
$$
 \sum h_j^3\le2\bar h^2 m\ell+2(\max h_j)\sum(h_j-\bar h)^2.
$$
右端第一项为 $O(\epsilon^4)$，第二项中的最大长度为 $O(\epsilon)$。乘 $\epsilon^{-1/2}$ 后，离均差平方和的系数趋于零，可由正的平方和吸收。再用 (B6) 即得 (B7)。所有估计允许截断点切过行的内部。

## 05　在两个端点附近放大
### 1　选择局部坐标

用 $b=1,r$ 标记两端，$\kappa_1=1,\ \kappa_r=-1$。统一取 $x>0$ 为主区间内侧，$x<0$ 为外侧。定义
$$
 t=b+\kappa_b\epsilon x,\qquad
 \phi_{b,G}(x)=S(t)/\epsilon^2,\qquad
 h_{ib,G}(x)=\frac{\kappa_b}{\epsilon}\bigl(\sqrt{s_i'(t)}-1\bigr).
                                                                    \tag{B8}
$$
下文的局部估计都在固定 $|x|\le H$ 上进行。固定 $H$ 后令 $G$ 增大，两端不会重叠。这里的截断参数 $H$ 与累计能量函数 $H(s)$ 由自变量区分。

将 (B7) 用在 $[1+\epsilon,r-\epsilon]$ 上。用 $n\le G,\ M\le G+m-1$，得下界 $rAL^2\epsilon^2-O(\epsilon^3)$。由 (B5)、(B6) 及 $S\ge0$，两端各自内侧宽 $\epsilon$ 的区间上 $\int S\,dt=O(\epsilon^3)$。

### 2　端点的余量

由 (B6)，每张表在内侧宽 $H\epsilon$ 的小段上满足
$$
 \int |s_i'-1|\,dt
 \le 2\sqrt{H\epsilon}\,\|\sqrt{s_i'}-1\|_2
                      +\|\sqrt{s_i'}-1\|_2^2=O_H(\epsilon^2).
$$
用 $H=1$，将上述积分平均界传到端点，得 $\phi_{b,G}(0)=O(1)$。而且 $h_{ib,G}$ 在 $[0,H]$ 的平方积分一致有界。

外侧缺少 (B6) 的导数界。下一节将从 $V$ 本身的能量恢复它。这样可以容许斜率在很短的区间内突然变大。

## 06　外侧的能量怎样转成导数界
### 1　先看实际长度

固定一张表。在左端外侧写 $\zeta_1=V-\bar V_d$，其中 $\bar V_d$ 为 $[0,d]$ 上的平均斜率。在右端外侧写 $\zeta_r=V$。由 $Q_i$ 的非负分解，两侧各有 $\int\zeta_b^2\,ds=O(\epsilon^3)$。在端点外侧固定小邻域内，
$$
 D_0(s)=p(s)-V(s)=b/s-\zeta_b(s)+O(\epsilon^{3/2}).
$$
左侧把 $V$ 减去均值后的积分用柯西不等式控制。右侧用 $cp(c)=r+O(\epsilon^{3/2})$，再控制 $\int_c^sV$。

因 $T'=D_0^2$，距端点长度为 $l$ 时，$T$ 的变化量为
$$
 \left|\int_{s(b)}^s (b/v)^2\,dv\right|
      +O(\epsilon^{3/2}\sqrt l+\epsilon^3).
$$
先取 $l=3H\epsilon$，知外侧 $|t-b|\le H\epsilon$ 的原像 $I_b$ 长 $O_H(\epsilon)$。再用 $s(b)=b+O(\epsilon^{3/2})$，得其上 $T(s)-s=O_H(\epsilon^{3/2})$。

### 2　换元时保留绝对值

由严格下降表示，在外侧这段有
$$
 \begin{aligned}
 \int(\sqrt{s'}-t/b)^2dt
 &=\int_{I_b}(1-T|D_0|/b)^2ds\\
 &\le\int_{I_b}(1-TD_0/b)^2ds
 \le\int_{I_b}\zeta_b^2ds+O_H(\epsilon^{7/2}).                      \tag{B9}
 \end{aligned}
$$
最后一步用 $1-TD_0/b=(1+O_H(\epsilon))\zeta_b+O_H(\epsilon^{3/2})$。代回 (B8)，(B9) 最左边等于 $\epsilon^3\int_{-H}^0(h_{ib,G}-x/b)^2dx$，因此外侧也有平方积分界。

## 07　内侧的代价不能被中部抵消
### 1　局部提取平方项

将两端内侧各宽 $H\epsilon$ 的 $t$ 区间在 $z$ 坐标下的像合记为 $I$。将 $v$ 在 $I$ 上改成 1，以相同初值重算 $\tilde u$。由 (B6) 有 $\|u-1\|_\infty=O(\epsilon^{3/2})$ 及 $\int(v-1)^2=O(\epsilon^3)$。故
$$
 \|u-\tilde u\|_\infty\le\int_I |v^2-1|\,dz=O_H(\epsilon^2).
$$
在这两条曲线之间，$(u-1)(1-\alpha^2/u)$ 对 $u$ 的导数为 $O(\epsilon^{3/2})$。新曲线仍满足 (L10)，因为该式只需微分方程和 $\alpha\ge1/2$。所以 $R\ge\int_I(v-1)^2dz-O_H(\epsilon^{7/2})$。

把 $v=u\sqrt{s'}$ 换成 $\sqrt{s'}$，平方积分误差也是 $O_H(\epsilon^{7/2})$，因为$\|v-\sqrt{s'}\|_{L^2(I,dz)}=O_H(\epsilon^2)$。乘 $c$ 换回 $t$，每端的系数为 $r/b+O_H(\epsilon)$。与 (B9) 相加，令 $x_-=\min(x,0)$，得
$$
 \frac{\overline Q}{\epsilon^3}\ge
 \sum_b\frac r{bm}\sum_i\int_{-H}^H(h_{ib,G}-x_-/b)^2dx-o_H(1).
                                                                    \tag{B10}
$$

### 2　通过极限

每张表的 $(s_i(t)-t-s_i(b)+b)/\epsilon^2$ 对 $x$ 的导数为 $2h_{ib,G}+\kappa_b\epsilon h_{ib,G}^2$。后项的绝对积分趋零。前项取在局部 $L^2$ 中弱收敛的子列，原函数由柯西不等式局部一致收敛。结合端点有界性并取对角子列，有 $\phi_{b,G}\to\phi_b\ge0$ 局部一致，$2\overline h_{b,G}$ 弱收敛至 $\phi_b'$，且 $\phi_b$ 局部绝对连续。

## 08　每一小段至少需要多少行
### 1　两种切分

固定 $x$ 轴上的有界开区间 $J$，对应的 $t$ 区间为 $I$，长度 $l=\epsilon |J|$。记 $K_J$ 为端点落在开区间 $I$ 内的实际行数，重合照数。以下证明
$$
           \liminf \epsilon K_J\ \ge\ A\int_J \frac{dx}{\phi_b(x)} .
                                                                    \tag{B11}
$$
仍在 $S$ 中插入平均阶梯长度。合并后至多有 $K_J+1$ 段。因此阶梯高出直线的面积至少为 $l^2/[2(K_J+1)]$。

再看一张表的无跳点小段 $(a,d_1)$。在这一段上，$P_i(X_*-t)\le s_i(a)$。又 $s_i-P_i$ 至多为 $mS(t)=O_J(\epsilon^2)$，这里省略了 $P_i$ 的自变量。于是 $s_i(d_1)-s_i(a)=O_J(\epsilon^2)$。第 07 节中逐表的缩放偏移有界，所以 $d_1-a=O_J(\epsilon^2)$。

### 2　由面积推出密度

这些短段在 $x$ 轴上的长度都趋于零。逐表偏移局部一致收敛到连续函数，故每段上一致有 $s_i(t)-s_i(a)=t-a+o_J(\epsilon^2)$。逐表分段共至多 $K_J+m$ 段，总长度为 $ml$。相加取平均得
$$
 \epsilon^3\int_J\phi_{b,G}\,dx
 \ge\frac{l^2}{2(K_J+1)}+\frac{ml^2}{2(K_J+m)}-o_J(\epsilon^3).
$$
所以左侧计数的下极限至少为 $A|J|^2/\int_J\phi_b$。对 $J$ 作任意有限等分，开段相加不会重复计数。令分割加细，用连续性和法图引理即得 (B11)，约定 $1/0=+\infty$。

## 09　一行放在端点要付出多少代价
### 1　中心少了一行

取两端各自的 $|x|<H$，共含 $K$ 行。中心剩下 $[1+H\epsilon,r-H\epsilon]$，对数长度为 $\ell=L-H(1+1/r)\epsilon+O_H(\epsilon^2)$。在 (B7) 中可用
$$
 n\le G-K,\qquad M\le G+m-1-K.
$$
先用 (B6)、(B7) 得 $K=O_H(1/\epsilon)$。具体地，中心代价至少为 $rA\ell^2/(G+m-1-K)$，允许 $O(\epsilon^{7/2})$ 的误差。展开得中心代价至少为
$$
 rAL^2\epsilon^2+\epsilon^3
 \left[rAL^2\epsilon K-2rkH\left(1+\frac1r\right)\right]
 +o_H(\epsilon^3).
$$

### 2　合并三笔代价

由 (B11)，方括号中计数项在极限中至少贡献各端的 $rk^2\int_{-H}^H dx/\phi_b$。还须加上内侧被截掉的积分 $r\int_0^H\phi_b\,dx/b^2$ 和 (B10) 中的能量。用平均平方不小于平均的平方及弱下半连续性，将各端的常数扣回内侧后得到非负平方。令 $H\to\infty$，有
$$
 \liminf\frac{\Delta-rAL^2\epsilon^2}{\epsilon^3}
   \ge\sum_{b=1,r}\mathcal I_b(\phi_b),                              \tag{B12}
$$
$$
 \frac{\mathcal I_b(\phi)}r=
 \int_{\mathbb R}\frac{(\phi'-2x_-/b)^2}{4b}\,dx
 +\int_{-\infty}^0\frac{k^2}{\phi}\,dx
 +\int_0^\infty\frac{(\phi/b-k)^2}{\phi}\,dx .
$$
先沿达到左侧下极限的子列提取第 07 节的局部极限。此处只放宽约束，尚未要求每条曲线都能生成可行表。

## 10　两个端点服从同一条曲线
### 1　消去参数

置 $x=b\sqrt k\,y$，$\phi(x)=bk f(y)$。则 $\mathcal I_b=rk^{3/2}\mathcal J(f)$，其中
$$
 \mathcal J(f)=\int_{-\infty}^0\left[\frac{(f'-2y)^2}4+\frac1f\right]dy
       +\int_0^\infty\left[\frac{f'^2}4+\frac{(f-1)^2}f\right]dy .
                                                                    \tag{B13}
$$
在局部绝对连续、非负的函数上取下确界。有限代价允许在零测集上取零。

对正的光滑试探函数，两段的欧拉方程相同，均为 $f''=2-2/f^2$。右侧趋近常数 1 的递减解满足 $f'=-2(f-1)/\sqrt f$。以 $w=\sqrt f$ 解此方程，再令左侧导数渐近 $2y$，可得候选解 $F$，它由下式确定。
$$
  y=\operatorname{atanh}(1/w)-w,\qquad w>1,\qquad F(y)=w^2 .         \tag{B14}
$$
右端作为 $w$ 的函数从正无穷严格降到负无穷，因此每个实数 $y$ 唯一确定一个 $w$。下一节直接证明极小性。

### 2　两端的行为

由 $dy/dw=-w^2/(w^2-1)$，有 $F'=2(1/w-w)$。当 $y$ 趋于正无穷，$F-1$ 和 $F'$ 均为 $O(e^{-2y})$。当 $Y\to\infty$，
$$
 w(-Y)=Y+1/Y+O(Y^{-3}),\quad F(-Y)=Y^2+2+O(Y^{-2}).
$$
在 $y<0$ 有 $F'-2y=2/w-2\operatorname{atanh}(1/w)<0$，且其量级为 $O(|y|^{-3})$。故 (B13) 有限。特别地，$g(y)=F(y)-1-\min(y,0)^2$ 从 1 严格递减到 0。

## 11　每个端点的最小代价恰为三分之四
### 1　用平方差验证唯一性

设 $\mathcal J(f)<\infty$。置 $q=(F'-2\min(y,0))/2$，则 $q$ 在零处连续，且 $q'=\mathbf 1_{\{y>0\}}-1/F^2$ 几乎处处成立。展开导数平方和倒数项，线性项合成 $(q(f-F))'$，所以
$$
 \mathcal J(f)-\mathcal J(F)=
  \int_{\mathbb R}\left\{\frac{(f'-F')^2}4+
                        \frac{(f-F)^2}{f F^2}\right\}dy .           \tag{B15}
$$
确切地说，先在有限区间分部积分。因 $f'-F'$ 平方可积，$f-F=O(1+\sqrt{|y|})$。第 10 节的衰减保证两端边界项都趋于零。有限代价保证 $f>0$ 几乎处处，故分母不引起额外项。取等要求 $f=F$ 处处成立。

### 2　积分的精确值

若在整个 $[-Y,\infty)$ 上先用 (B13) 的内侧公式，则 $F'^2/4=(F-1)^2/F$。令 $W=w(-Y)$，按 $w$ 换元，积分为
$$
        2\int_1^W(w^2-1)dw=\frac23 W^3-2W+\frac43 .
$$
在负半段应补回 $-(yF)'+y^2+2$ 的积分，等于 $-YW^2+Y^3/3+2Y$。两项相加得到
$$
  \frac43+\frac{(W-Y)^2(2W+Y)}3-2(W-Y)\longrightarrow\frac43 .
$$
由 (B12)，两端合计至少为 $8rk^{3/2}/3$。这给出了 (B4) 所需的下界。上界要解决有限节点、非负斜率和总行数三项限制。

## 12　从目标余量反推一条辅助曲线
### 1　倒数长度上的扰动

取常数 $K_0$，令 $h=L\epsilon^2(1+K_0\epsilon)$。用前稿 L 第 12 节的基线，写
$$
 \lambda^{-1}=\frac1m\sum_{j=1}^m e^{-jh},\quad
 p_r=\frac{1}{\lambda}+\frac{X_*-1-1/\lambda}{2}-\frac{L}{\sqrt\lambda}.
$$
在 $t=X_*-Z$ 坐标中，基线倒数长度为
$$
 Y_0(t)=\begin{cases}
 1+1/\lambda-t,&t<1,\\
 1/(\lambda t),&1\le t\le r,\\
 1/(\lambda r)-(t-r)/(\lambda r p_r)^2,&t>r.
 \end{cases}
$$
选非负、连续、分段光滑且导数有界的 $\psi_b(x)$。在 $x\le-H_0$ 为常数，在 $x\ge H_0$ 为零，$H_0>0$ 固定。用第 05 节的坐标 $x_b=\kappa_b(t-b)/\epsilon$，对 $t\le t_e=r+H_0\epsilon$ 置
$$
 Y(t)=Y_0(t)-\epsilon^2\sum_b\psi_b(x_b)/b^2,\qquad s(t)=1/Y(t).
                                                                    \tag{B16}
$$
对小 $\epsilon$，$Y>0,\ Y'<0$ 几乎处处。后文所有展开均先固定 $\psi_b,H_0,K_0$。

### 2　逆向恢复斜率

最左常值修正段取 $p=(X_*-t+Y)/2$，即 $V=p-Y$ 为常数。其后连续接续 $p$，按 $t$ 取 $p'=-\sqrt{-Y'}$，令 $V(s(t))=p(t)-Y(t)/\sqrt{-Y'(t)}$。由微分有 $(sp)'=Vs'$ 和 $(sp^2-X_*+t)'=V^2s'$，所以该曲线确有 $Z=X_*-t$。超过 $s(t_e)$ 后取 $V=0$。暂允许有符号斜率，第 14 节再消去负值。

## 13　调整两端需要多少能量
### 1　局部展开

令 $E$ 为辅助曲线的总能量。由 $\lambda=1+Ah+O(h^2)$ 和 (B16)，在每个有界 $x$ 区间一致有
$$
 (s(t)-t)/\epsilon^2=\phi_b(x)+o(1),\qquad
 \phi_b(x)=bk+x_-^2/b+\psi_b(x).                                   \tag{B17}
$$
这一式在 $t>t_e$ 的有界缩放范围也成立。事实上 $p$ 与基线的差一致为 $O(\epsilon^2)$，因为初值差为该量级，导数差为 $O(\epsilon)$ 且只在宽 $O(\epsilon)$ 的区间非零。续接 $V=0$ 后 $Y$ 斜率为 $-1/(s(t_e)p(t_e))^2$，与右基线斜率相差 $O(\epsilon^2)$。

### 2　用 (B5) 分项计算

对一条连续长度曲线取 $X=X_*$。(B5) 的恒等式部分只用积分，适用于这里的分段光滑曲线，左端为 $E-E_*$。在 $[1,r]$ 内 $s-t=(\lambda-1)t$ 加上两个局部扰动，扰动由 (B16) 给出 $\epsilon^2\psi_b+O(\epsilon^3)$。又 $u-1,\alpha^2-1,p(c)-1$ 都是 $O(\epsilon^2)$，$N=0$。内侧小段有 $v=t\sqrt{-Y'}=1+\kappa_b\epsilon\psi_b'/2+O(\epsilon^2)$，其余内段 $v-1=O(\epsilon^2)$。

左外段 $V$ 减去起始常数后为 $\epsilon\psi_1'/2+O(\epsilon^2)$，右外段 $V=-\epsilon\psi_r'/2+O(\epsilon^2)$，均只需在宽 $H_0\epsilon$ 的段内计算。两段上 $s'=1+O(\epsilon)$，左段改用实际均值只改变平方积分 $O(\epsilon^4)$。合计
$$
 E-E_*=rALh+\epsilon^3\sum_b\left[
 \frac r{b^2}\int_0^\infty\psi_b\,dx+
 \frac r{4b}\int_{\mathbb R}(\psi_b')^2dx\right]+o(\epsilon^3).       \tag{B18}
$$

## 14　用这条曲线轮流填表
### 1　递推与停止

对 $0\le t<X_*+E$ 仍用 $s(t)$ 表示曲线的长度。设 $U=4m+4$，$t_U=T(U)$。初始各表末端长度为零。第 $j$ 次操作前取最近 $m$ 个长度的平均
$$
 M_{j-1}=\frac1m\sum_{i=1}^m s_{j-i},\qquad s_l=0\ (l\le0).
$$
若 $M_{j-1}\ge X_*+E$ 则停止。否则令 $t_j=\min(M_{j-1},t_U)$，在轮到的表上增加一行到 $s_j=s(t_j)$。当 $s_j=U$ 立即停止，此时新的平均长度至少为 $U/m>X_*+E$。第一节点 $t_1=0$，其后截断前节点严格递增，因为每次都替换最旧的长度。

### 2　可行性

先用辅助曲线的门槛。在 $z=X_*-t_j$ 处，新行还不计入，可用长度的平均恰为 $M_{j-1}\ge t_j$。两门槛之间的平均可用长度固定，目标在较低的门槛处最大，故中间也成立。最后一个门槛以下由停止条件保证。

每行先把辅助曲线的负斜率改为零，再取该行的平均斜率。这样 $B$ 只增、$H$ 只减，且原来的 $1+B=sp>0$，所以各节点的 $Z$ 只升。各表总能量至多为 $E$，故 (B3) 要检查的区间也只缩小。可以取 $X=X_*$，于是所得表的 $\Delta\le E-E_*$。

### 3　可以一直前进

在 $0\le t\le t_U$ 上，有 $s(t)-t\ge c_0[\epsilon^2+\operatorname{dist}(t,[1,r])^2]$，其中 $c_0>0$ 与 $G$ 无关。主段由 $\lambda>1,\ \psi_b\ge0$ 得到，局部由 (B17) 得到。外侧远处的验证和实际行数见下节。

## 15　中心按比例前进，两端按余量前进
### 1　外侧和局部计数

两外侧基线在 $\lambda=1$ 时 $s_0-t$ 分别为 $(1-t)^2/(2-t)$ 和 $(t-r)^2/(2r-t)$。在所用范围分母远离零，因为右端封顶为 $U$。改变 $\lambda$、加扰动和续接零斜率共引起 $O(\epsilon^2)$ 误差。距端点至少 $H\epsilon$ 时取足够大的固定 $H$ 即得上节下界，余下范围用 (B17)。

未截断时 $s_j-s_{j-m}\ge s_j-t_j$。区间内 $s'$ 有统一正上下界。故递推有限终止。停止时平均长度至少为 $X_*+E\to2r$，而 $s(r)=r+O(\epsilon^2)$，所以递推穿过两端。距主段 $[d,2d]$ 的外侧节点按下标模 $m$ 分组，每组至多 $O(1+1/d)$ 个。由 $d=H\epsilon$ 倍增加和，两外尾合计 $O(1/(H\epsilon))$ 个。

对固定局部区间 $J$，(B17) 给出 $O_J(1/\epsilon)$ 个节点的上界。因 $t_{j+1}\le s_j$，局部间距为 $O_J(\epsilon^2)$。进入区间时也不会跳过一大段，因为 $s$ 递增且区间左端的 $s-t=O_J(\epsilon^2)$。记 $\delta_j=t_j-t_{j-1}$。递推给出
$$
 \sum_{l=0}^{m-1}\frac{m-l}{m}\delta_{j-l}
 =\frac1m\sum_{i=1}^m(s_{j-i}-t_{j-i})
 =\epsilon^2[\phi_b(x_j)+o_J(1)] .
$$
两侧除以 $\epsilon\phi_b(x_j)$ 再求和。每个移位至多差固定个端点，连续权重的位移误差趋零。左侧为黎曼和，得 $\epsilon K_J\to A\int_J dx/\phi_b$。

### 2　中心计数

中心 $[1+H\epsilon,r-H\epsilon]$ 内 $s=\lambda t$。首 $m$ 个参数距入口 $O_H(\epsilon^2)$。其后递推是正系数线性的，而 $e^{jh}$ 恰为解。用首 $m$ 项比值的最大、最小值夹住全段，并用出口的步长界，得中心行数为 $\ell/h+O_H(1)$，其中 $\ell$ 如第 09 节。

## 16　从有限的扰动取到精确上界
### 1　收紧行数预算

定义
$$
 B_\psi=A\sum_{b=1,r}\int_{\mathbb R}
       \left(\frac1{\phi_b(x)}-\frac{\mathbf1_{\{x>0\}}}{bk}\right)dx .
$$
正半轴的差在远端为零，负半轴尾积分为 $O(1/H)$。第 15 节三部分相加，先在固定 $H>H_0$ 上展开 $\ell/h$，再令 $H\to\infty$，总行数为
$$
            G+\epsilon^{-1}(B_\psi-K_0+o(1)).
$$
其中中心截掉的 $H(1+1/r)/(L\epsilon)$ 正好对应积分里的减项。固定任意 $K_0>B_\psi$，对充分大的 $G$ 就能留出至少一行，满足 $G-1$ 的限制。

### 2　逐次取极限

把 (B18) 代入所得可行上界，取上极限，再让 $K_0\downarrow B_\psi$。来自 $h$ 的第三阶项为 $rAL^2 B_\psi$。在每个内侧，把倒数项、减项及 $\psi_b/b^2$ 合并，恰得 $(\phi_b/b-k)^2/\phi_b$。所以
$$
 \limsup_{G\to\infty}
 \frac{2rL-D_G-rAL^2\epsilon^2}{\epsilon^3}
           \le\sum_b\mathcal I_b(\phi_b).                            \tag{B19}
$$
最后用第 10 节的 $g$。令 $g_j=g$ 于 $[-j,j]$，左边延伸为常数 $g(-j)$，右边在 $[j,j+1]$ 线性降到零，此后恒为零。取 $\psi_b(x)=bk\,g_j(x/(b\sqrt k))$。由该节尾部估计，负侧倒数尾积分 $O(1/j)$，导数平方尾积分趋零，正侧误差指数衰减。于是每端代价趋于 $4rk^{3/2}/3$。合并 (B12) 和 (B19) 即证 (B4)。

## 17　接近最优时，节点只能这样分配
### 1　极限曲线和密度

对第 03 节的任意近最优序列，由 (B4)、(B12)、(B15)，每条收敛子列的两个端点曲线都必须为
$$
      \phi_b^*(x)=bk F(x/(b\sqrt k)).
$$
于是 $\phi_{b,G}$ 在紧区间上一致趋于此函数。进一步，对任意固定有界开区间 $J$，
$$
       \epsilon K_J\longrightarrow A\int_J dx/\phi_b^*(x).           \tag{B20}
$$
下界由 (B11) 给出。若有子列超出右侧固定量 $\eta>0$，则在第 09 节取足够大且包含 $J$ 的截断。分别对 $J$ 和剩余开段计数，中心代价至少额外增加 $rAL^2\eta$ 个第三阶单位。令截断增大，与 (B4) 冲突。

### 2　没有逃到远处的外侧行

同样的推理适用于截断之外的外侧行。若存在 $H_j\to\infty$ 和 $G_j\to\infty$，使得 $x<-H_j$ 的行数乘 $\epsilon$ 仍超过 $\eta$，对每个固定 $H$ 最终都可从第 09 节中心预算中再扣除这些行，仍导致上述矛盾。这里每行都按实际右端点的 $T$ 归类，即使远处某些阈值不再需要检查也占预算。

因此每个端点在主区间以外的行数 $N_b$ 满足
$$
 \epsilon N_b\longrightarrow\sqrt{A/L}\int_{-\infty}^0\frac{dy}{F(y)}
 =\sqrt{A/L}\int_{w_0}^\infty\frac{dw}{w^2-1}
 =\sqrt{A/L}\,w_0 .
$$
最后一步用了 (B14) 在 $y=0$ 处的等式。严格端点本身各表至多一行，不改变极限。
