# 把这些秩排成一条可用的序列

## 1　固定第一项与维度

取 $m_1=u_0,\ N=P^2m_1$。由 (F12) 和 (F14)，
$$
 N<\varepsilon F,\qquad
 \log(2n/N)\le B-x/2+\log(6x/P^2)\le B-3x/8.
$$
若 $x\ge8P^2(1+L)$，只用这一个正秩和一条与它不交的总量补路即可。因为 $k\ge2(g+1)$，这种补路总能找到。取 $W=N$，附加费用不超过 $P^2(\log4+L)\le x/4$，已得 $\Psi\ge P$。

## 2　按需要增加平移量

现在使用第 09 章。先选 $C_v$ 的总量和 $C_0$ 的正秩。若刚选到的正秩为 $m_a=u_i$，考虑下一个整数
$$
                  j=\lceil16xm_a/F\rceil .
$$
由 (F14)、(F15)，$j>i$。若 $j\le L$，则 $C_j$ 与已选各圈均不相交，否则 (F15) 迫使先前某个秩大于 $m_a$。同式给出 $u_j>m_a$。若 $u_j<N$ 就追加该项，否则以 $N$ 结束。若 $j>L$ 也直接以 $N$ 结束。平移量严格增加，故过程终止。

当 $j\le L$，即使以 $N$ 结束也有 $m_{a+1}\le u_j$。于是
$$
             m_{a+1}/m_1\le(3\varepsilon x/P^2)e^{3j/2}.
$$
由 $\log(2+2\sqrt z)\le\log4+\tfrac12\log z$ 对 $z\ge1$ 成立，本项费用至多为
$$
 \frac{N}{m_a}\left(\log4+\frac{3\varepsilon x}{2P^2}
                     +\frac34+12xm_a/F\right)
              \le 23\varepsilon x .
$$
若 $j>L$，有 $16xm_a/F>L-1$。最后一项至多为
$16\varepsilon x(\log4+L)/(L-1)<32\varepsilon x$。项数不超过 $k$，合计小于 $3x/8$。故 (F7) 费用足够，且 $\sqrt{N/m_1}=P$。

取 $P=\max(55,\lfloor\Psi\rfloor+1)$ 即得 (F8) 的倍率上界。