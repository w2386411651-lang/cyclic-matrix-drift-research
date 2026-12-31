# 刚越过分界时，收益为什么特别小

## 1　先固定目标长度

只看 $X=X_0+\epsilon$，$\epsilon>0$ 充分小。此时 $R<X$。令 $s=s(X)$ 为 (P11) 的极小点。在 $(X_0,r_0)$ 处 $F_{ss}>0$，故这一支向右光滑延拓。因 $h=c-w=O(\epsilon)$，由 $F_s=0$ 有
$$
 w(d_s-2c)=h^2,\qquad w=O(\epsilon^2),\qquad s=s_++O(\epsilon^2).
$$
设 $\alpha=r_0/2-1/(1-1/r_0^2)>0$，则 $R-s=\alpha\epsilon+O(\epsilon^2)$。把第一侧节省的能量减去第二侧的成本，得
$$
 \begin{aligned}
 E_1(X)-J(X)
   &=\int_s^R\log^2(R/y)\,dy-sw^2\\
   &=\frac{\alpha^3}{3r_0^2}\epsilon^3+O(\epsilon^4).
 \end{aligned}
$$
节省的区间宽度与 $\epsilon$ 同阶，但这段内原有斜率也与 $\epsilon$ 同阶，能量需要对斜率平方积分。

## 2　再优化目标长度

设 $\eta=r-r_0>0$。单表最优长度为 $X_1=2+2\log r=X_0+2\eta/r_0+O(\eta^2)$。上一小节的展开来自光滑函数，故两条成本曲线的导数之差为 $O(\epsilon^2)$。又 $E_1''(X_0)=r_0/2>0$，因此 (P12) 的最优长度为 $X_1+O(\eta^2)$，相对固定 $X_1$ 只多得 $O(\eta^4)$。于是
$$
 \boxed{U_\infty-V_\infty=
 \frac{(1-2/(r_0-1/r_0))^3}{3r_0^2}\,\eta^3+O(\eta^4).}             \tag{P13}
$$
三次项系数约为 $0.00265203351845$。$r=5.04$ 时，增益为 $6.91597902\ldots\times10^{-10}$。
