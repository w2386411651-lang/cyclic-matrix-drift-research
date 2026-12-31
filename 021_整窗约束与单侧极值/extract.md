# 从矩阵到表的两处边界

## 1　禁段很短或越过截点

取 $-m<z<3x$。在给定输入序列上，$H$ 和 $x$ 有固定上界，可先取 $B_0>2x+2H/3+1$ 一致成立。记 $\beta=h/\varepsilon^2=o(1)$。对一侧所记录的前缀，长度为 $s$，门槛为 $L_j$。足够小的固定 $s_0>0$ 以下，$L_j\ge2/s-H>3x$，无需展开。

对 $s_0\le s\le B_0$，沿 $p$ 分块。令 $b'=(I_3-P_1)Yp/\varepsilon^2$，$g=(I_3-P_1)Sp/\varepsilon^2$，$H'=\operatorname{tr}((I_3-P_1)Y)/\varepsilon^3$。有 $\|g\|=\sqrt2+O(\beta+\varepsilon)$，因为 $Q_1=O(\varepsilon^3)$ 给出 $|v_{13}|^2=1/3+O(\beta+\varepsilon)$。最小根距正交补的两根为 $\varepsilon s+O(\varepsilon^2)$，分块消元得
$$
 \begin{aligned}
 d(Y)&=2t+\varepsilon^3(q_1+H'-\|g-b'\|^2/s)+O(\varepsilon^4)\\
     &\ge2t+\varepsilon^3(q_1-L_j-C(\beta+\varepsilon)).
 \end{aligned}                                                       \tag{Y12}
$$
最后用 $\|b'\|\le\sqrt2 B_j,\ H'\ge H_j$。若禁段超过截点，由 $d$ 单调，截短到 $B_0\varepsilon$ 后仍满足 (Y10)。

## 2　提前碰到中间格

若该侧未到截点就碰到中间格，则截取质量至少 $a_1/2$。在 (Y8) 中保留这一侧全部记录的方向外迹。方向变化角 $\theta=O(\varepsilon^2+\varepsilon^{3/2}\sqrt{R_1})$，已记录部分的迹误差至多 $O(\varepsilon^2\theta+\varepsilon\theta^2)$。故 (Y8) 的 $q_i$ 可以改为 $q_1+H_{\rm side}$。