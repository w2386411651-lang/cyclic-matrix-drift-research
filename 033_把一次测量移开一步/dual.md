# 对角最优值控制一个积分

## 1　截断函数

对非负数列 $v$ 令 $H_q(v,x)=\sum_j\min(1,e^{qx}v_j^q)$，并置
$$
 \begin{gathered}
 H_C(x)=\min_{r\in A_C\cup\{n\}}\left(r+e^{q_Cx}\sum_{j>r}c_{C,j}^{q_C}\right),
 \qquad M_*(x)=\min\{n,\min_C\gamma_C H_C(x)\} .                 \tag{H18}
 \end{gathered}
$$
因 $c_{C,j}$ 非增，有 $H_C(x)\ge H_{q_C}(c_C,x)$，测了全部秩时等号成立。固定 $0<\eta<1/2$。单段圈取 $\gamma_C=1$。其余圈取
$$
   \gamma_C=\lambda_C(\eta/N)^{q_C/(q_C-1)}
                        \frac{\eta(q_C-1)}{Nq_C} .
$$
本章证明
$$
       \int_0^\infty e^{-x} M_*(x)\,dx
          \le\left(\frac{2}{\lambda(1-\eta)^2}+\eta\right)D .    \tag{H19}
$$

## 2　最优点的乘子

在 (H15) 中先删去零预算强迫为零的后缀，再去掉恒成立的约束。余下变量可全取充分小的正数，严格可行。将 $u^q$ 延拓为一阶连续可微的 $|u|^q$，在零点导数为 0。凸优化的 KKT 条件适用。取降序最优解 $u$，优化问题本身不含排序约束。令 $\beta_{C,j}$ 为该圈在 $r<j$ 各尾约束的非负乘子之和。保留位置上 $u_j>0$，因为所有 $q_C>1$，零点不可能满足驻点条件。于是
$$
    \sum_C q_C\beta_{C,j}u_j^{q_C-1}\le1,\qquad
                       u_j<1\ \text{时取等号}.                 \tag{H20}
$$
固定 $x>0$，置 $t=e^{-x}$，取第一个 $u_j\le t$ 的位置。若不存在或已到强制零后缀，直接用 $M_*\le H_2(u,x)$，后一情形使用强制截断的秩。

## 3　按主导乘子选择一个约束

其余情形把 (H20) 的 $u_j$ 换为 $t$ 后，左边至少为 1。若单段圈的合计贡献至少为 $1-\eta$，在这些圈所有 $r<j$ 且乘子为正的约束中取最大的 $r$，记该圈为 $C$。对 $r<l<j$，单段圈的累计乘子与位置 $j$ 相同。由 (H20) 有 $u_l\le t/(1-\eta)$。该尾约束取等，代入 (H18) 得 $M_*\le H_2(u,x)/(\lambda(1-\eta)^2)$。

否则有一个 $q_C<2$ 的圈贡献至少 $\eta/N$。对该圈取最大的正乘子位置 $r<j$，同理在 $r<l<j$ 有 $u_l\le t(N/\eta)^{1/(q_C-1)}$。故
$$
       M_*\le\frac{\gamma_C}{\lambda_C}(N/\eta)^{q_C/(q_C-1)}
                               H_{q_C}(u,x) .
$$
把第一种界与所有后一种界相加。利用 $\int_{\mathbb R}e^{-x}H_q(u,x)dx=q\sum u_j/(q-1)$ 及 (H16) 即得 (H19)。