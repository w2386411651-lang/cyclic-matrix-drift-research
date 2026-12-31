# 附录丙　大权重下的双表最优值与切换位置

## 1　问题和结论

保留双表模型的负门槛，允许任意有限行。只将目标中 $X$ 的权重改为任意 $\Gamma=r-1>0$。记双表上确界为 $D_2(\Gamma)$，要求一表为空的上确界为 $D_1(\Gamma)$，两者均按 $\Gamma X-E_A-E_B$ 计，不乘 $\sqrt3$。下文的对数均为自然对数。

当 $\Gamma\to\infty$ 时，
$$
 \begin{aligned}
 D_2(\Gamma)&=\frac{4}{3\sqrt3}\Gamma^{3/2}+\Gamma\log\Gamma
     +\left(\frac23\log 2-\log 3\right)\Gamma
     +O(\sqrt\Gamma\log^2\Gamma),\\
 D_1(\Gamma)&=\frac{4}{3\sqrt3}\Gamma^{3/2}+\frac23\Gamma\log\Gamma
     +\frac43\log(2/\sqrt3)\,\Gamma
     +O(\sqrt\Gamma\log^2\Gamma).
 \end{aligned}
$$
故双表相对单表的绝对增益为
$$
 D_2(\Gamma)-D_1(\Gamma)
   =\frac{\Gamma}{3}\log(\Gamma/12)+O(\sqrt\Gamma\log^2\Gamma).
$$
只要权重充分大，这个增益就严格为正。式中 12 来自渐近系数，不能据此断言临界权重是 12。这里先对行数取上确界，结论也不直接适用于预先固定的行数。

证明先固定 $X$，求覆盖所需的最小总能量。对充分大的 $X$，可用只切换一次的连续方案取得最小值。下界允许任意次数的交替。

## 2　覆盖条件与一个单调量

每侧 $c$ 的非负斜率 $V_c$ 为平方可积函数。有限表在每行取常数，表尾延零。记
$$
 \begin{gathered}
 B_c(s)=\int_0^s V_c,\qquad H_c(s)=\int_0^s V_c^2,\qquad
 E_c=H_c(\infty),\\
 m_c(s)=\frac{1+B_c(s)}s,\quad
 Z_c(s)=s m_c(s)^2-H_c(s),\quad
 \delta_c(s)=Z_c(s)+s-X .
 \end{gathered}
$$
取 $e=\min(E_A,E_B)$ 和 $L=X+e$。有限表要求对每个 $z>-e$，至少一侧右端点满足 $Z_c>z$ 的各行总长不小于 $X-z$。因 $Z_c'=-(m_c-V_c)^2$ 几乎处处成立，计入的行形成前缀。令 $z=X-s$ 再由连续性处理末端，得到连续放宽条件
$$
 \max(\delta_A(s),\delta_B(s))\ge0\qquad (0<s\le L).
$$
称 $\delta_c(s)\ge0$ 为该侧覆盖 $s$。这样写保留了 $X<s\le L$ 的约束。第 7 节会将构造还原为有限表。

暂略下标。由柯西不等式，
$$
 Z(s)\le 2m(s)-1/s,\qquad
 m(s)\le1/s+\sqrt{E/s}.
$$
记 $v=m-V$。由 $m'=-v/s$ 和 $\delta'=1-v^2$，函数
$$
 F(s)=m(s)-\frac{\delta(s)}{2s}+\log s
$$
在远离零的紧区间上绝对连续，且
$$
 F'(s)=\frac{(v(s)-1)^2}{2s}+\frac{\delta(s)}{2s^2}.
$$
故在本侧始终覆盖的区间 $[a,b]$ 上，$F$ 不减。若 $a\ge1$，由初点的 $Z$ 上界得
$$
 m(s)\ge M_a(s)+\frac{\delta(s)}{2s},\qquad
 M_a(s)=\frac{X-a+1/a}{2}-\log(s/a),\quad a\le s\le b .
$$
以后反复使用如下推论。覆盖点上若 $m(s)\ge M+\delta(s)/(2s)$ 且 $M\ge1$，则
$$
 H(s)=s m(s)^2-X+s-\delta(s)
 \ge sM^2-X+s .
$$
这是因为展开后余下 $(M-1)\delta(s)+\delta(s)^2/(4s)$ 非负。

## 3　一个可达到的能量函数

以下假设 $X$ 充分大。定义
$$
 \begin{aligned}
 A_X(s)&=s(X/2-\log s)^2-X+s,\\
 T_X(s)&=s\exp\!\left(\frac{X-s+1/s}{2}-1\right),\\
 J_X(s)&=A_X(s)+2T_X(s)-X .
 \end{aligned}
$$
单表必须覆盖 $[1,X]$，所以总能量至少为 $A_X(X)$。取 $V=X/2-1$ 于 $[0,1]$，随后取 $V=X/2-1-\log s$ 直至 $X$，其余为零。前段有 $\delta=(s-1)^2/s$，后段有 $m=X/2-\log s$、$\delta=0$，达到该界。

双表取 $S\in[X/2,X-2]$，记 $T=T_X(S)$，则 $T\ge S$。令 $A$ 侧使用上述单表斜率，到 $S$ 后即为零。令
$$
 V_B(s)=
 \begin{cases}
 (X-S-1/S)/2,&0<s\le S,\\
 \log(T/s),&S<s\le T,\\
 0,&s>T .
 \end{cases}
$$
于是 $A$ 覆盖至 $S$，且 $E_A=A_X(S)$。另一侧在 $S$ 有 $\delta_B(S)=0$。从 $S$ 至 $T$，有 $m_B(s)=1+\log(T/s)$ 和 $\delta_B(s)=0$，故 $E_B=2T-X$。在 $s\ge T$ 时 $\delta_B(s)=(s-T)^2/s\ge0$。因此负门槛也满足，总能量恰为 $J_X(S)$。

取 $S_0=X-2\log X$ 作比较，直接展开得到
$$
 J_X(S_0)=X^3/4-\tfrac32 X^2\log X+O(X^2)<X^3/4 .
$$
以下求下界时只需考虑 $E_A+E_B\le X^3/4$ 的方案。

## 4　定位两侧可能交替的区间

将覆盖 $x=X/2$ 的一侧称作 $A$，另一侧称作 $B$。由第 2 节，
$$
 m_A(x)\ge X/4,\qquad
 H_A(x)\ge x(m_A(x)-1/x)^2>X^3/40,\qquad \delta_A(x)=O(X).
$$
若 $A$ 在 $y\ge x$ 也覆盖，则不需要中间连续覆盖。直接积分 $m'$ 并用柯西不等式可得
$$
 m_A(y)\ge m_A(x)-
 \sqrt{(y-x+\delta_A(x)-\delta_A(y))(1/x-1/y)} .
$$
对 $64X\le y\le X^3/256$，根号内至多为 $X^2/128+O(1)$，所以 $m_A(y)\ge X/7$。这导致 $H_A(y)\ge y(X/7-1/y)^2>X^3/4$，矛盾。因此这一整段都不能由 $A$ 覆盖。

令 $a$ 为 $B$ 在 $[1,L]$ 内最早的覆盖点。下面证明它存在且
$$
 X-O(\log X)\le a\le 64X .
$$
各估计中的常数与方案无关。

* 若 $L\le64X$，则 $e\le63X$，由 $H_A(x)>X^3/40$ 知 $E_B=e$。此时 $\delta_B(L)\ge0$，故 $a$ 存在。因 $X-a\le 1/a+2\sqrt{63X/a}$，先得 $a\ge X/2$，再得 $a\ge X-O(1)$。
* 若 $L>64X$，记 $b=64X$ 和 $y_0=\min(L,X^3/256)$。$B$ 必覆盖 $[b,y_0]$。若 $y_0=L$，则 $e<X^3/40$，故 $E_B=e$。若 $y_0=X^3/256$，用总能量界。两种情形均有 $m_B(y_0)=O(1)$。由 $F_B(b)\le F_B(y_0)$、$\delta_B(b)\le 2m_B(b)+b$，得
$$
 (1-1/b)m_B(b)\le m_B(y_0)+\log(y_0/b)+1/2=O(\log X).
$$
再对 $a,b$ 用上面的两点积分估计，不要求 $B$ 在中间始终覆盖，得到
$$
 \frac{X-a}{2}\le m_B(a)
 \le O(\log X)+\sqrt{(b+2m_B(a))/a}.
$$
由 $a\ge1$ 先得 $m_B(a)=O(\sqrt X)$，故 $a\ge X/2$。代回即得 $m_B(a)=O(\log X)$，从而得到所需下界。

由最早覆盖点的定义和连续性，$A$ 覆盖 $[1,a]$。于是
$$
 E_A\ge A_X(a)\ge X^3/4-O(X^2\log X).
$$
最后一步用 $a\ge X-O(\log X)$ 和 $A'_X(s)=(X/2-\log s-1)^2\ge0$。这就迫使 $E_B=O(X^2\log X)$，因此 $e=E_B$ 且 $L<X^3/256$。

令 $S$ 为 $A$ 在 $[a,L]$ 的最后覆盖点，故 $a\le S\le64X$。$B$ 覆盖 $[S,L]$。若 $S<L$，这来自连续性；若 $S=L$，用 $H_B(L)\le E_B=e$。中间的 $[a,S]$ 可以出现任意多次切换。

## 5　跨过未必连续覆盖的部分

令 $\Delta=S-a$。当某侧在 $a,S$ 都覆盖时，由两点积分估计和平方根的切线界，
$$
 m(S)\ge m(a)-\frac{\Delta}{\sqrt{aS}}
            -\frac{\delta(a)-\delta(S)}{2\sqrt{aS}} .
$$
当 $\Delta=0$ 直接取等号。因 $1\le a\le S$，将两侧在 $a$ 的下界分别代入，可得
$$
 \begin{aligned}
 m_A(S)&\ge X/2-\log S-\omega+\delta_A(S)/(2S),\\
 m_B(S)&\ge (X-S+1/S)/2+\theta+\delta_B(S)/(2S),\\
 \omega&=\frac{\Delta}{\sqrt{aS}}-\log(S/a),\qquad
 \theta=\frac{\Delta}{2}\left(1-\frac1{\sqrt{aS}}\right)^2 .
 \end{aligned}
$$
第一行使用 $A$ 在 $[1,a]$ 的单调量，第二行使用 $Z_B(a)\le 2m_B(a)-1/a$。令 $t=\log(S/a)$，则 $\omega=2\sinh(t/2)-t$。因 $S/a\le128$，有 $0\le\omega\le C\Delta^3/X^3$，其中 $C$ 为绝对常数。同时 $\theta\ge\Delta/4$。故
$$
 E_A\ge A_X(S)-O(\Delta^3/X).
$$
这里 $X/2-\log S-\omega>1$，可使用第 2 节的能量推论。

若 $S\ge X-2$，则 $\Delta=O(X)$，上式给出
$$
 E_A\ge A_X(X-2)-O(X^2)
     =X^3/4-X^2\log X-O(X^2)>J_X(S_0).
$$
此类方案不能更优。只余 $X-O(\log X)\le a\le S<X-2$，所以 $\Delta=O(\log X)$。

记 $T'=T_X(S)e^\theta$。在 $[S,L]$ 使用 $F_B$ 的单调性可得
$$
 m_B(s)\ge 1+\log(T'/s)+\frac{\delta_B(s)}{2s}.
$$
有 $T'\ge S$。若 $T'>L$，在 $L$ 处的能量推论将给出 $H_B(L)>L-X=e$，矛盾。故 $T'\le L$。在 $T'$ 处再用该推论可得
$$
 E_B\ge 2T'-X\ge 2T_X(S)-X+2T_X(S)\theta .
$$
由于 $T_X(S)\ge S\ge X/2$，最后的额外项至少是 $X\Delta/4$，足以补偿 $O(\Delta^3/X)$ 的损失。$\Delta>0$ 时补偿后还有严格余量。结合第 3 节的构造，证明了充分大的 $X$ 下连续双表最小总能量为
$$
 \mathcal E_2(X)=\min_{X/2\le S\le X-2} J_X(S).
$$
这一步不需要事先假设出现交替的次数有限。

## 6　最优切换位置与能量展开

求导得
$$
 J'_X(S)=(X/2-\log S-1)^2-
 (S-2+1/S)\exp\!\left(\frac{X-S+1/S}{2}-1\right).
$$
第二个正项除以第一个正项，其比值的对数导数为
$$
 \frac{1-1/S^2}{S-2+1/S}-\frac12-\frac{1}{2S^2}
       +\frac{2}{S(X/2-\log S-1)}=-\frac12+O(1/X)
$$
且在整个区间上一致成立。比值在左端趋于无穷大，在右端趋于零。因此极小点 $S_X$ 唯一且在内部。将导数等于零的方程取对数，先得 $X-S_X=2\log X+O(1)$。再代入 $S_X=X-O(\log X)$ 得
$$
 X-S_X=2\log X+2-2\log4+O(\log X/X).
$$
由同一方程可得 $2T_X(S_X)=X^2/2+O(X\log X)$。令 $Y=X-S_X$，则
$$
 A_X(S_X)=X^3/4-X^2\log X-YX^2/4+O(X\log^2 X).
$$
合并两侧，连同第 3 节的单表结果，
$$
 \begin{aligned}
 \mathcal E_2(X)&=X^3/4-\tfrac32 X^2\log X+X^2\log2+O(X\log^2 X),\\
 \mathcal E_1(X)&=X(X/2-\log X)^2 .
 \end{aligned}
$$
最优方案留给第二侧的正门槛区间宽度增长如 $2\log X$，在总长度 $X$ 中的占比却趋于零。

## 7　还原严格门槛与任意有限行

单表构造在 $[0,X]$ 分格。双表构造将 $A$ 侧分到 $S_X$，将 $B$ 侧分到 $2T_X(S_X)$，后者的节点包括 $S_X$ 和 $T_X(S_X)$。末端足够长，因为 $X+e\le X+E_B=2T_X(S_X)$。令所有格长至多为 $h>0$，每格改取平均斜率。节点处 $B_c$ 不变，$H_c$ 不增，故 $Z_c$ 不减，总能量与最小能量均不增加。

把目标长度改为 $X'=X-h>0$，记新的最小能量为 $e'$。对任意 $z>-e'$，若 $u=X'-z>0$，则 $u<X+e$。在覆盖 $u$ 的指定区间内取首个不小于 $u$ 的节点 $s_i$。双表在 $u=S_X$ 处选 $A$ 侧。于是 $s_i-u<h$，从而
$$
 Z_c^{\rm new}(s_i)\ge X-s_i>z .
$$
该前缀的长度至少是 $u$，这正是严格门槛要求。$u\le0$ 时无需额外条件。

对每个充分大的固定目标长度 $X$，也可先在 $X+h$ 作连续构造，再用上述步骤还原为长度 $X$ 的有限表。两种最小能量随 $X$ 连续，双表情形可由第 6 节唯一内点方程及非零导数推出。令 $h\downarrow0$ 可知两式亦给出任意有限行在固定 $X$ 下的能量下确界，无须断言有限行一定取等。

## 8　回到大权重

对两种情形统一写
$$
 \Gamma X-\mathcal E_i(X)
 =f(X)+\alpha X^2\log X+\beta X^2+O(X\log^2 X),
 \qquad f(X)=\Gamma X-X^3/4 .
$$
双表的 $(\alpha,\beta)=(3/2,-\log2)$，单表为 $(1,0)$。固定有界的 $X$ 至多给出 $O(\Gamma)$，而试探点 $X_0=2\sqrt{\Gamma/3}$ 已有正的 $\Gamma^{3/2}$ 阶目标值。又因大 $X$ 时 $\mathcal E_i(X)\ge X^3/8$，可排除 $X\ge4\sqrt\Gamma$。

在剩下的区间上，显式修正项的导数为 $O(\sqrt\Gamma\log\Gamma)$，且有精确恒等式
$$
 f(X_0)-f(X)=\frac14(X-X_0)^2(X+2X_0).
$$
因此偏离 $X_0$ 最多使显式部分增加 $O(\sqrt\Gamma\log^2\Gamma)$，这可由对 $|X-X_0|$ 的二次式配方直接得到。余项在同一区间也有该上界。代入 $X_0$ 即得
$$
 D_i(\Gamma)
 =\frac{4}{3\sqrt3}\Gamma^{3/2}
  +\frac{2\alpha}{3}\Gamma\log\Gamma
  +\frac43\bigl(\alpha\log(2/\sqrt3)+\beta\bigr)\Gamma
  +O(\sqrt\Gamma\log^2\Gamma).
$$
取两组参数即得第 1 节的结论。以上是双表变权问题的数学推导，不涉及将一般权重解释为原三维矩阵模型的物理参数。
