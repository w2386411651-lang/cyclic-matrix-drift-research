# 为什么只需跟踪最后进入一档的那一行

## 1　用一个最大值满足每个圈

对每个 $j$ 取
$$
 t_j=\max_C\big(\operatorname{gm}_C(w_{ij})u_j^{q_C}\big),
 \qquad b_{ij}=t_j/w_{ij}.
$$
则 (P3) 第一式成立，总价为 $k\sum_j t_j$。跳过 $u_j=0$ 的列。固定其余任一列，选取达到最大值的圈 $C$，写 $p=|O_C|,\ q=q_C$。对 $i\in O_C$，令
$$
 d_{ij}=\lfloor\log_2 w_{ij}\rfloor,\quad
 s_i=\min\{l:d_{il}=d_{ij}\},\qquad
 s=\max_{i\in O_C}s_i .
$$
选一个满足 $s_{i_*}=s$ 的行。若 $s>1$，这一行的价格在 $s$ 处上升，因此 $s-1$ 是该行的被测秩。$s=1$ 时秩 0 也被测。置 $U_q(s)=\sum_{j'\ge s}u_{j'}^q$。因 $s\le j$，该数为正。用 (P2) 得
$$
 t_j\le\sum_{l\ge s}
      \operatorname{gm}_C(w_{ij}a_{il}^2)\frac{u_j^q}{U_q(s)}.    \tag{P4}
$$

## 2　固定一个付出预算的坐标

固定 $l\ge s$，记 $h=d_{i_*l}-d_{i_*j}\ge0$。圈内各行在 $l$ 处都已到达或超过 $j$ 所在档，故 $w_{ij}\le2w_{il}$。在 $i_*$ 行还可多乘 $2^{-h}$。由算术几何平均不等式，
$$
  \operatorname{gm}_C(w_{ij}a_{il}^2)
       \le\frac{2}{p}\,2^{-h/p}\sum_{i=0}^{k-1}w_{il}a_{il}^2 .
$$
固定 $l,i_*,h,p$ 后，$s$ 已确定，它是该行首次到达档 $d_{i_*l}-h$ 的下标。$q$ 也已确定，因为单步数 $kw_C-dp$ 属于 $[0,k-p]$，其中至多容许一个整数绕数。因此同组的 $u_j^q/U_q(s)$ 求和至多为 1。这里允许 $l<j$，同档内的顺序无关紧要。

## 3　对所有档差求和

有 $\sum_{h\ge0}(2/p)2^{-h/p}=2/[p(1-2^{-1/p})]\le4$，末步用 $1-2^{-1/p}\ge1/(2p)$。行 $i_*$ 和弧数 $p$ 各有至多 $k$ 种。故 $\sum_j t_j\le4k^2\sum_{il}w_{il}a_{il}^2$。乘回 $k$ 即证 (P3)。

沿用 F 稿第 07 章第三节对 (P2) 最优解的紧约束论证，令 $q_{\min}=2d/k$，得到 (G8) 的积分常数可取 $4k^3 q_{\min}/(q_{\min}-1)\le4k^4$。