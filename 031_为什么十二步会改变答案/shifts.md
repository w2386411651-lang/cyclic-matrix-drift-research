# 让所有需要的尺度同时出现

## 1　反设上界不成立

固定 $k,d$，反设有一列问题及其中的可行预算，使 $R=V/D$ 满足 $R/\Gamma\to\infty$。取
$$
 P=\sqrt{R\Gamma},\quad L=\log P,\quad
 \epsilon=\sqrt{P/R},\quad \nu=1/(4k) .
$$
则 $P\to\infty,\ \epsilon\to0,\ P/(\epsilon R)\to0,\ \Gamma/P\to0$。取下列可数个平移 $a$，同时注明权重 $f_a$。重合时允许重复列出。
$$
 \begin{array}{c|c}
 a & f_a\\ \hline
 -(r-1)L+j,\ r=q/(q-1),\ q\text{ 为任一圈的指数},\ j=0,1,\ldots
   &e^{\nu j}\\
 a\in\mathbb Z & e^{\nu|a|}\\
 -L-\log(1+L)&1
 \end{array}
$$
权重倒数之和受只依赖 $k,d$ 的常数控制。置 $b_a=\epsilon f_a e^a/P$。

## 2　在同一个位置同时取到小值

存在 $x\ge2L$ 满足
$$
 F=F(x)\ge ne^{-B+x/2},\qquad
 M(x+a)< b_a F\quad\text{对所有满足 }x+a\ge0\text{ 的平移}.        \tag{G10}
$$
事实上 $\int_{\mathbb R}e^{-x}F(x)\,dx=2\sum_j z_j\ge2V$。由 (G8) 和 $\min(1,u^2)\le u^{3/2}$，$x<2L$ 部分至多为 $6PD$。在 $x\ge2L$ 而第一个要求失败时，积分至多为 $2V/P$。若其余每点总有一个平移不满足第二个严格不等式，就用
$$
 e^{-x}F(x)\le \frac{P}{\epsilon}
          \sum_{a:x+a\ge0} f_a^{-1} e^{-(x+a)} M(x+a)
$$
并积分。由 (G8)，右边积分为 $O(PD/\epsilon)=o(V)$，矛盾。

## 3　记号

对每个可用的平移，记达到最小值的圈、指数、秩为 $C_a,q_a,u_a$。定义
$$
 h_a=u_a/F,\quad D_a=b_a e^{-q_a a},\qquad
 h_a<b_a,\quad e^{q_a x}\sum_{j>u_a}c_{C_a,j}^{q_a}<D_a F .     \tag{G11}
$$
当 $b_a F<n$ 时，$u_a$ 一定是该圈某个观测起点的实际测量秩。这里 $D_a$ 仅为尾项的系数。