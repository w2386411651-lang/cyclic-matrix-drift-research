# 两个观测圈相交时的共同限制

## 1　两条路径从同一顶点出发

令 $C,C'$ 共用顶点 $v$，允许两个圈相同。定义 $s_j=\min(c_{C,j},c_{C',j})$。设 $K=1$ 当两者都是单段圈，其余取 $K=k^2$。则
$$
              \prod_{j\le l}z_j\le
              \prod_{j\le l}s_{\lceil j/K\rceil}\qquad (1\le l\le n).
                                                                  \tag{H21}
$$

若两者都是单段圈，$T_v$ 对每个圈都可写成该段前后乘收缩，故 $\sigma_j(T_v)\le s_j$。使用外幂即可。其余情形令 $a=w_Cw_{C'}$。从 $v$ 出发，把 $C$ 重复 $w_{C'}$ 次或把 $C'$ 重复 $w_C$ 次，所得都是 $T_v^a$。

在第一种路径上，每次出现观测段，就把它的前 $r$ 个奇异方向删去。单步保持不变。逐项相减可知，新旧乘积之差秩至多为 $p_Cw_{C'}r\le k^2r$，新乘积的算子范数至多为 $c_{C,r+1}^a$。另一种路径同理。故
$$
              \sigma_{k^2 r+1}(T_v^a)\le s_{r+1}^a
                     \qquad(0\le r<n) .
$$
对 $T_v^a$ 取外幂再开 $a$ 次方根，得到 (H21)。

## 2　既能用对数也能用平方的比较函数

取
$$
  \psi(u)=\begin{cases} e^{2u},&u\le0,\\1+2u,&u\ge0.\end{cases}
  \qquad F(x)=H_2(z,x) .                                       \tag{H22}
$$
令 $\psi(-\infty)=0$。它非减且凸。与 (H11) 相同，(H21) 给出所有正部和的比较。再用 $\psi(u)=\int_{-\infty}^0 4e^{2a}(u-a)_+\,da$，得到对所有 $T\ge0$ 和 $x\in\mathbb R$，
$$
  (1+2T)F(x)\le\sum_j\psi(x+T+\log z_j)
                 \le K\sum_j\psi(x+T+\log s_j).                \tag{H23}
$$
第一步对 $x+\log z_j\ge0$ 直接成立。若该量为负，函数 $\psi(u)e^{-2u}$ 在实轴上非增，取 $u=x+T+\log z_j\le T$ 即得。单独使用一个圈时，(H6) 允许取 $K=1,\ s_j=c_{C,j}$。

后面还要用 $\psi(u)\le K_q e^{qu}$，其中 $1<q\le2$。负半轴可取系数 1，正半轴取 $(1+2u)e^{-qu}$ 的最大值。因此可取 $K_q=2$，而 $K_2=1$。