# 从目标余量反推一条辅助曲线

## 1　倒数长度上的扰动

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

## 2　逆向恢复斜率

最左常值修正段取 $p=(X_*-t+Y)/2$，即 $V=p-Y$ 为常数。其后连续接续 $p$，按 $t$ 取 $p'=-\sqrt{-Y'}$，令 $V(s(t))=p(t)-Y(t)/\sqrt{-Y'(t)}$。由微分有 $(sp)'=Vs'$ 和 $(sp^2-X_*+t)'=V^2s'$，所以该曲线确有 $Z=X_*-t$。超过 $s(t_e)$ 后取 $V=0$。暂允许有符号斜率，第 14 节再消去负值。