# 两个主段何时可以一起换轴

## 1　统一参数

取子列使下列极限存在，重排三个主段让 $q_1\ge q_2\ge q_3$。这里 $q_i$ 是在更细尺度上重新定义的量。
$$
 x=\lim(T-t)/\varepsilon^3,\quad q_i=\lim Q_i/\varepsilon^3,\quad
 r_i=\lim\mu k_i/\varepsilon,\quad r=\sum r_i,\quad
 E_*=\lim E/\varepsilon^3 .
$$
由 (W13)、(W14) 及第 06 节有
$$
 \begin{gathered}
 \sum q_i=6r,\qquad 6r+\limsup\sum e_i/\varepsilon^3\le E_*\le4x,\\
 \limsup\frac{f_b/\rho-2\mu+4T}{\varepsilon^3}\le4x-E_* .
 \end{gathered}                                                      \tag{W17}
$$
以下只需考虑 $x>0$。取 $w_2=\mu+y\varepsilon^3$，$y$ 固定。平方代价除以 $\rho$ 满足
$$
       \frac{(t-y\varepsilon^3)^2-h^2}{\rho}
          \le\mu-\tfrac23(x+y)\varepsilon+o(\varepsilon).
$$
所以每个可行保留方案必须有 $\liminf(\gamma-\mu)/\varepsilon\ge 2(x+y)/3$。

## 2　排除用两个主段补足的可能性

取主段 $i,j$ 各以至多 $0.7$ 的密度共同填满第二轴，剩下主段 $k$ 给第三轴。按第 12 节裁剪，$\gamma\le\mu+r_k\varepsilon+o(\varepsilon)$。只扣第二轴时，至少有一段被截取的质量有固定正下界。由第 13 节的方向估计，其 $d$ 至少为 $2t+Q_i-o(\varepsilon^3)$ 或对应的 $j$ 量。故 $y<\min(q_i,q_j)$ 时确实可行。

分别选 $1,2$ 和 $1,3$，得到 $x+q_2\le3r_3/2$，$x+q_3\le3r_2/2$。于是
$$
                       q_1\ge2x+6r_1+9(r_2+r_3)/2 .                 \tag{W18}
$$