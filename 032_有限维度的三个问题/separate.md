# 两个相交的圈不能在相距太远的尺度上失败

## 1　确定一条可以选总量的补路

本章只考虑 $x<8P^2(1+L)$。记 $v=-\log(1+L)$。若 $q_v<2$，则 $q_v\le2-2/k$。由 (H23) 的单圈版本，同第 08 章最后一步，
$$
  1\le (1+2x)b_v+2P^{q_v} e^{-q_v v} b_v
  \le 17\varepsilon+2\varepsilon(1+L)e^{-2L/k}<1 .
$$
最后用了 $(1+L)e^{-2L/k}\le 1+k$。故 $C_v$ 为单段圈，顶点就是其起点的 $J$ 集合。

若 $0\le r\le L$ 的某个圈与它相交，由 (H27) 取 $T=0$ 得
$$
 1\le k^2\left[(1+2x)b_v+
        (1+2(L-v))b_r+2e^{q_r(L-r)}b_r\right] <1 .
$$
此处 (H27) 只用两个平移量有序、较早者至多为 $L$ 及 (F13)。三项分别不超过 $17\varepsilon,4\varepsilon,2\varepsilon$，后两项用 $(1+4L)e^{-L/2}<4$ 和 $q_r\le2$。故各圈均与 $C_v$ 不交。由前稿第 11 章的补路论证，它们也全是单段圈。可以把 $C_v$ 的起点用于总量。

## 2　保留较早的真实秩

设 $0\le i<j\le L$ 为整数，两圈相交。令 $s_l=\min(c_{i,l},c_{j,l})$，取 $T=j/8$。因两圈均为单段圈，(H23) 给出
$$
             (1+j/4)F\le\sum_l\psi(x+T+\log s_l).
$$
前 $u_i$ 项每项至多 $1+2x+j/4$。若 $u_i<l\le u_j$，由 $\psi$ 斜率至多为 2，这一项至多为
$$
         1+2(L+T-i)+(e^{y_i}s_l)^2 .
$$
这里用了 $2(\log t)_+\le t^2$。剩下 $l>\max(u_i,u_j)$ 的项用指数上界。由 (F13) 并除以 $F$ 得
$$
  1+j/4\le 3x u_i/F+(1+3L)b_j+b_i+\varepsilon e^{-j/4} .
$$
后三项之和至多 $6\varepsilon$。只在第 $j$ 个圈使用同一论证，直接由前 $u_j$ 项和指数尾项也能得到后一条界。因此
$$
   C_i\cap C_j\ne\varnothing\ \Longrightarrow\
           u_i>\frac{(1+j)F}{16x},\qquad
           u_j>\frac{(1+j)F}{16x}\ \text{总成立}.              \tag{F15}
$$