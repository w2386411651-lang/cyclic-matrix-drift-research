# 第一项指数修正的符号与系数

本节沿用 (H1) 至 (H7)。用两条完整尾相加，替代正中截开再拼合，可以把精度再提高一层。记
$$
 T=(k-1)\theta+\phi,\qquad \epsilon=e^{-2T}.
$$
则
$$
 \boxed{\displaystyle
 D_k=D^\circ(N)+\frac{32\beta h^3}{(1+h)^2}\epsilon
                     +O_r(N^2\epsilon^2).} \tag{I1}
$$
因 $h=\sqrt{\ell/N}+1/N+O_r(N^{-3/2})$，有 $T=\sqrt{\ell N}+1+O_r(N^{-1/2})$。所以 $D_k-D^\circ$ 最终严格为正，且
$$
 \lim_{N\to\infty}N^{3/2}e^{2\sqrt{\ell N}}\big(D_{N-1}-D^\circ(N)\big)
    =32r\ell^{3/2}e^{-2}.
$$
任何固定数量的幂次项都不能测出这一差别。下证 (I1)。

## 1　两条尾在同一位置的乘积

写 $\rho=(1-h)/(1+h)=e^{-2\theta}$，令
$$
 l_i=z_i-h,\qquad y_i=b_{k+1-i}-h,\qquad p_i=2h\rho^i.
$$
在第 $k$ 格以后再延伸一格。令 $x_1=1$，$x_i=h+l_i+y_i$ 对 $2\le i\le k$。有
$$
 l_i=\frac{2h\rho^i}{1-\rho^i},\qquad
 y_i=\frac{2h}{e^{2(\phi+(k-i)\theta)}-1}.
$$
于是 $l_k,l_{k+1},y_1,y_2=O_r(h\epsilon)$，且对 $1\le i\le k$，
$$
 l_i y_i=O_r(\epsilon),\qquad
 l_i-p_i=\frac{l_i^2}{2h+l_i}.
 \tag{I2}
$$
第一式因为两个指数相加是 $T+\theta$，分母分别有常数倍 $h$ 的下界。对 $i\ge2$，$0<h<x_i<1$，且上界与 1 一致分离。这可从 $z_i\le z_2\to1/2,\ b_{k+1-i}\le w\to1-t_0<1/2$ 直接看出。常数允许依赖 $r$。

## 2　得分归约为局部函数

写 $P(z)=a\log(1-z^2)$，对实向量 $u=(u_i)$ 定义
$$
 J(u)=2\sum_{i=1}^{k-1}u_i u_{i+1}
         +\sum_{i=2}^k P(u_i)+u_k^2/t .
$$
第一坐标不在对数内，故暂可超过 1。令 $q_i=x_i^2$，$A=A(q)$，$S=S(q)$，并置
$$
 M=J(x)-\big(2S_0-a\log(aX)+w^2/t\big),\qquad
 \gamma=\log(A/(aX)).
$$
我们先证明
$$
 D_k=D^\circ+\beta M+O_r(N^2\epsilon^2). \tag{I3}
$$

先作粗估计，$M,\gamma=O_r(N\epsilon)$。事实上将任一局部项分别在 $h+l,\ h+y$ 处求值，再扣除常数 $h$ 处的值，与在 $h+l+y$ 处的差由有界二阶导控制，至多为 $O_r(\epsilon)$。对相邻位置也成立，因为非零相邻偏差的比有界。单独两条尾的和扣去常数项后，(H4) 里的乘积与求和望远镜分别只留下 $O_r(h\epsilon)$ 的端点误差，详见下节。把第一坐标改回 1 也仅花费 $O_r(h\epsilon)$。

固定 $t,\lambda$，对任意可行点照 (H5) 上界推导。现在强凹函数在 $q$ 处的偏导记为 $d_i$，$2\le i\le k$。它们等于 $t(\partial_i J)(x)/(2x_i)$。两尾与常数 $h$ 都满足 (H3)，因而
$$
 \max_{2\le i\le k}|(\partial_i J)(x)|=O_r(\epsilon).
$$
内点只剩 $P'$ 的混合差分，有界三阶导数与 (I2) 给出断言。第二格另有调回首坐标的 $O_r(h\epsilon)$ 误差。末格用 $b_0=w/t$ 后只剩 $l_k,l_{k-1}$ 量级的扰动。故 $\sum d_i^2=O_r(N\epsilon^2/h^2)=O_r(N^2\epsilon^2)$。得到
$$
 2\sqrt{\lambda D_k}
 \le 2\lambda X+tM+O_r(N^2\epsilon^2).
$$
平方整理即为 (I3) 的上界。

对下界取 $g=X+A/X-2S-2t$。由 $M,\gamma$ 的界及 $x_k-w=l_k$ 可知 $g=O_r(N\epsilon)$。把 (S1) 的成本比取作 $(t+g/2)^2-x_k^2$，它最终落在 $(0,c)$，且约束取等。其得分减去 $D^\circ$ 恰为
$$
 X\big(x_k^2-w^2-tg-g^2/4\big)
 =\beta M-X\big[ta(e^\gamma-1-\gamma)+g^2/4\big].
$$
最后的误差是 $O_r(N^2\epsilon^2)$，(I3) 得证。

## 3　先分别求和，再扣掉两条尾的共同部分

把常数 $h$ 也视为长度 $k$ 的向量。分开两尾，先算 $J(h+l)+J(h+y)-J(h)$ 相对 $2S_0-a\log(aX)+w^2/t$ 的差 $M_0$。利用 (H3) 的望远镜求和，
$$
 \begin{aligned}
 M_0={}&-2l_k-2y_1+\frac{2h l_k+l_k^2}{t}\\
 &+a\log\big[(1+l_k/(1+h))(1+y_2/(1+h))\big]\\
 ={}&2h(1/t-1)l_k-2y_1+2(1-h)y_2+O_r(\epsilon^2).
 \end{aligned} \tag{I4}
$$
这里左尾乘积含 $z_2,\ldots,z_k$，右尾乘积含 $b_1,\ldots,b_{k-1}$。前者等于 $(1-U)^{k-1}(1+z_k)/2$，后者等于 $(1-U)^{k-2}(1-w)(1+b_{k-1})$，还要除以常数尾的乘积 $(1-U)^{k-1}$。

再计算混合差分 $J(h+l+y)-J(h+l)-J(h+y)+J(h)$。令
$$
 \kappa=\rho+1/\rho=2(1+U)/(1-U).
$$
在第 $i$ 格记 $l=l_i,\ y=y_i$。局部对数项的混合差分为
$$
 \begin{aligned}
 &P(h+l+y)-P(h+l)-P(h+y)+P(h)\\
 &\ =y[P'(h+l)-P'(h)]\\
 &\quad+l[P'(h+y)-P'(h)-P''(h)y]+O_r(l^2 y^2).
 \end{aligned} \tag{I5}
$$
余量界来自对 $P''(h+u+v)-P''(h+u)-P''(h+v)+P''(h)$ 在矩形 $[0,l]\times[0,y]$ 上积分，有界四阶导数即可。

由 (H3) 与 $P''(h)=-2\kappa$，(I5) 中两个方括号依次等于
$$
 -2(l_{i-1}+l_{i+1}),\qquad
 -2(y_{i-1}+y_{i+1}-\kappa y_i).
$$
将第一项求和，再加 $2\sum_{i<k}(l_i y_{i+1}+y_i l_{i+1})$，只余 $2l_2y_1-2l_{k+1}y_k$。混合差分还包括末项 $2l_ky_k/t$。最后把首坐标从 $1+y_1$ 调回 1，需扣掉 $2(h+l_2+y_2)y_1$。

## 4　一次线性递推的边界项

第二个方括号为 $O_r(y_i^2)$。其外的 $l_i$ 可用 $p_i$ 代替，由 (I2)，总误差至多为 $O_r(N\epsilon^2/h)$。由于 $p_{i-1}+p_{i+1}=\kappa p_i$，
$$
 \sum_{i=2}^k p_i(y_{i-1}+y_{i+1}-\kappa y_i)
   =p_2y_1-p_1y_2+p_ky_{k+1}-p_{k+1}y_k.
$$
与上节计算相加，得
$$
 \begin{aligned}
 M={}&M_0-2h y_1-2l_{k+1}y_k+2l_ky_k/t\\
     &-2(p_2y_1-p_1y_2+p_ky_{k+1}-p_{k+1}y_k)
       +O_r(N\epsilon^2/h).
 \end{aligned}
$$
在末端 $l_k,l_{k+1}$ 可以同精度换成 $p_k,p_{k+1}$。由 $y_{k+1}=y_k/t+h(1/t-1)$，所有右端项抵消。左端因 $y_1=\rho y_2+O_r(\epsilon^2)$，也有 $-2(1+h)y_1+2(1-h)y_2=O_r(\epsilon^2)$。故
$$
 \begin{aligned}
 M&=2(p_1y_2-p_2y_1)+O_r(N\epsilon^2/h)\\
  &=4h\rho(1-\rho^2)y_2+O_r(N\epsilon^2/h)\\
  &=\frac{32h^3}{(1+h)^2}\epsilon+O_r(N\epsilon^2/h).
 \end{aligned}
$$
末步用 $y_2=2h\epsilon/(\rho-\epsilon)$。因 $h^{-1}=O_r(\sqrt N)$，代回 (I3) 即证 (I1)。
