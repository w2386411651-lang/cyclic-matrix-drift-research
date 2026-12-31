# 两种资源的共同限制

## 1　原指标的三条下界

用 (G2) 上界，考虑任一 (G4) 可行选择，记 $z=N/m_1$。只须处理有 $c\ge2$ 个正秩且圈类型给出指数 $4a>1$ 的情形，$a=1-1/q$ 是本次选择的指数。由第 12 章及两个单段圈选择，
$$
       \Phi^2\gtrsim\sqrt z,\quad
       \Phi^2\gtrsim z/(m_c/m_1),\quad
       \Phi^2\gtrsim\min(z,B/\log n).                           \tag{G23}
$$
第二条只取秩 $m_1$，有效维度用 $\lfloor m_1N/m_c\rfloor$。终点不大于 $K(N)$，末项费用由 (G4) 原末项支付，多出的 $\log(4z)$ 由首项支付。若 $N/m_c<2$，直接用 $\Phi\ge1$。

第三条令 $y=\min(z,B/(8\log n))$。若 $y<2$ 直接用常数。否则取有效维度 $\lfloor m_1 y\rfloor$，只测 $m_1$，(G5) 不超过 $\log(2n)+y\log(2+2\sqrt n)\le B$。

## 2　各层秩值不能同时长得过快

只考虑 $z^a>\Phi$ 且 $z$ 足够大。令 $v_j=m_j/m_1$。由 (G23)，$v_c\gtrsim z^{1-2a}$。设
$$
             A=\sum_{j=1}^{c-1}\frac{\log(2v_{j+1})}{v_j}.
$$
有 $v_1=1,\ v_{j+1}\le e^{A v_j}$。因此 $A\gtrsim L_{c-1}(z)$。具体地，$v_c$ 趋于无穷迫使 $A$ 趋于无穷。若 $E_j$ 表示取 $j$ 次指数，从 $v_2\le e^A$ 归纳得 $v_j\le E_{j-1}((j-1)A)$，因为 $E_i(u+A)\ge e^A E_i(u)$ 对 $i\ge1,u\ge0$ 且 $A$ 足够大成立。取回对数即得。

故 $B\gtrsim zL_{c-1}(z)$，从而 $z\lesssim U_c=B/L_{c-1}(B)$，分 $z\le\sqrt B$ 和反面即可。由 (G23)，
$$
 \frac{z^a}{\Phi}\lesssim1+\min\{U_c^{a-1/4},U_c^a\sqrt{\log n/B}\}.
$$
若 $a=\alpha$，有 $c\le b$。若 $a<\alpha$，固定正幂的差足以压过对数因子，两项分别受对应的 $U,\alpha$ 表达式控制。只有有限种类型，故得 (G22) 上界。