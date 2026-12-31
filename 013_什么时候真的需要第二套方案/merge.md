# 每一对异组端点的损失上界

设 $P_C(t)=\sum_{i\in C,r_i\le t}u_i$，所有组相加记为 $P(t)$。对去均值平方积分求导，得到
$$
 D_y(W_C)=\int_0^y\frac{(P(t)-P_C(t))^2}{t^2}\,dt .
$$
因为 $D_y'(W)=(W(y)-\int_0^y W/y)^2$，而阶梯斜率的均值与末值之差正好是已累积降幅除以位置。又由 (U3) 相消，
$$
 \sum_{j\in C,r_j>t}\lambda_j^C
 =\frac{\sum_{j\in C,r_j>t}u_j}{1+P_C(t)}.
$$
把分母降到 1，再用 $(P-P_C)^2\le P(P-P_C)$。交换求和与积分，(U4) 中的扣除项至多是
$$
 \sum_{\substack{i<j\\ i,j\text{ 异组}}}u_i u_j
          \int_{r_i}^{r_j}P(t)\,\frac{dt}{t^2}.
$$
## 1　只用一次单表求解的判据

设全部位置不超过 $b$，令 $v=V(0+)$，$\gamma=\int V=\sum_i u_i$。把积分范围扩大到 $(0,b)$，恰得 $v-\gamma/b$。所以
$$
 \sum_C E_C-\|V\|_2^2
 \ge \frac{2-bv+\gamma}{b}
 \sum_{\substack{i<j\\ i,j\text{ 异组}}}u_i u_j. \tag{U5}
$$
只要 $bv-\gamma\le2$，分给任意多张表都不能便宜。这个判据允许门槛任意给定，与端点数无关。