# 将额外成本压到首项以下

## 1　端点附近怎样变细

用权重 $u_i$ 设定 $d_i=L u_i/\sum_j u_j$。一般取 $u_i=1$。若 A 的 $c>0$，只在右端收窄。若 B 有对数段，只在左端收窄。记 $m_0=\lfloor\sqrt n\rfloor$，从需收窄的一端向内，依次改为
$$
 u_i=\left(\frac{j+\lambda}{m_0+\lambda}\right)^2,
 \quad j=0,\ldots,m_0-1 .                                         \tag{Q23}
$$
$\lambda>0$ 固定，A 收窄时取 $\lambda>1/c$。由 (Q21)，行左端的 $m$ 至少为连续最优的对应值，因而至少为 $m_*$。若 $q_i$ 不减，(Q20) 非负。若 A 的 $q_i$ 递减，由 $(1-e^{-d})/d$ 递减可知
$$
 \sqrt{q_{i-1}/q_i}\le\sqrt{d_{i-1}/d_i}\le1+1/\lambda<1+c .
$$
因此全部斜率可行。

## 2　收窄只占少量行

$\sum u_i=n+O(\sqrt n)$，$\sum u_i^2=n+O(\sqrt n)$。故 $\max d_i=O(1/n)$，收窄一端的最外行 $q_i=O(n^{-2})$。函数 $x\mapsto\sqrt{1-e^{-x^2}}$ 在零的右侧导数有界，所以相邻 $\sqrt{q_i}$ 之差至多 $O(1/n)$，且只有 $O(\sqrt n)$ 处变化。于是
$$
 \xi=\frac12\sum_i d_i^2+O(n^{-3/2})
     =\frac{L^2}{2n}+O(n^{-3/2}).
$$
起点系数 $a-1$ 非零或终点系数 $m_*-1$ 非零时，相应端点都已收窄。由 (Q22)，这一侧的能量增量为 $b m_* L^2/n+O(n^{-3/2})$。
