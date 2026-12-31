# 长观测段的上界

## 1　一个圈如何限制整圈特征值

固定一组实现 $V$ 的矩阵。取 $z_j$ 为整圈特征值的模，降序排列至 $n$，不足补零。取 $b_{ij}=\sigma_j(P_i)$，也只取前 $n$ 项。定义 $c_{C,j}=c_C(b_{\cdot j})$。任一圈从顶点 $v$ 出发，其各弧矩阵乘积是 $T_v^{w_C}$，故
$$
     \prod_{j\le l} z_j\le\prod_{j\le l} c_{C,j}\quad(1\le l\le n).
                                                                  \tag{L5}
$$
这是对第 $l$ 外幂取算子范数。由奇异值分解，外幂范数为前 $l$ 个奇异值的乘积。由三角化，它不小于前 $l$ 个特征值模的乘积。再用范数次乘性并将单步弧按 1 估计即可。

对数取到零时记为负无穷。对 (L5) 取对数并减去 $lu$，再对所有 $l$ 含零取最大，得
$$
   \sum_j(\log z_j-u)_+\le\sum_j(\log c_{C,j}-u)_+ .                \tag{L6}
$$
乘以 $q^2 e^{qu}$ 在实轴积分即可比较 $q>0$ 次幂和。若 $p_C>0$，取 $q=1/\alpha_C$，由 Hölder 不等式
$$
      \sum_j z_j^q\le\sum_j c_{C,j}^q
                \le\prod_{i\in C}^{\rm obs} L_i^{2/p_C}.           \tag{L7}
$$
这里没有把不同圈的上界逐项取最小，后者一般不成立。

## 2　当 $2d\ge k$ 时有 $R\le\sqrt{n/m}$

若有 $L_i<\sqrt m$，对 $L_i/\sqrt m$ 这一列权重取 (L3) 中最小的圈。该段加补足一圈的单步给出严格小于 1 的值，故最小圈有观测弧。由 (L2) 有 $1\le q\le2$。前 $m$ 个位置取相同权重，结合 (L7)，
$$
   \sum_j z_j^q\le m(D/m)^q,\qquad
   V\le\sum_j z_j\le(n/m)^{1-1/q}D .                             \tag{L8}
$$

若全部 $L_i\ge\sqrt m$，令 $\tau=\min(n,\min_{i,a}(a+B_{ia}))\ge m$。在前 $\lfloor\tau\rfloor$ 个坐标取所有因子为 1，若有余数 $\eta$，下一坐标全取 $\eta^{1/(2d)}$，余处填零。各段平方尾和恰为 $(\tau-a)_+$。因 $\eta^{k/(2d)}\ge\eta$，有 $D\ge\tau$。若 $\tau=n$ 则结论显然。否则某一段前 $n$ 个奇异值平方和至多为 $\tau$，用该段补单步的圈和 (L5) 得 $V\le\sqrt{n\tau}$。