# 原指标要取多少次幂才够

## 1　一个只涉及整数的公式

在下列有限集合上取最大值，空集合时只保留 1，
$$
 \begin{gathered}
 \beta(k,d)=\max\left(\{1\}\cup
   \left\{\frac{2(p-2t)}{p-t}:(p,t)\in\mathcal T\right\}\right),\\
 \mathcal T=\{(p,t)\in\mathbb Z_{>0}^2:\gcd(p,t)=1,\
     gp\ge kt,\quad 3((g+1)p-kt)\le k\}.
 \end{gathered}                                                 \tag{G19}
$$
则 $\mathcal M\le C_{k,d}'\Phi^{\beta(k,d)}$，且任何更小的指数都不能对全部尺寸、秩表和信号代价成立。指数超过 1 当且仅当存在上述整数对满足 $p>3t$。因为 $3p\le k$，只需试 $p\le\lfloor k/3\rfloor$，并取 $t=\lfloor gp/k\rfloor$。

## 2　从多段圈回到单段圈

只须对 (G4) 中 $E\le B$ 的选择控制 $Z$。设 $z=N/m_1$。若均为单段圈，(G5) 给出 $Z\le\Phi$。若只有一个正秩，把该圈换成在同一测量位置的单段圈，另选一条与之不交的总量补路。(G5) 仍然可行且 $\sqrt z\ge Z$。

其他选择至少有三个多段圈，故 $(p,t)\in\mathcal T$。我们证明 $\Phi$ 至少是 $z^{1/4}$ 的常数倍。取 $N'=\lfloor m_1\sqrt z\rfloor$，只用第一个正秩和与之不交的总量补路。只需考虑 $z\to\infty$，此时 $N'>m_1$。

若末秩 $m_b\ge N'$，则 $K(N')\le m_b<N$，(G5) 除 $\log(n/N)$ 外的费用为 $O(\sqrt z\log z)=o(z)$。原费用中第一项已至少为 $16k^2 z\log2$。若 $m_b<N'$，则 $N/m_b>\sqrt z$ 且 $K(N')\le K(N)$，由
$$
 (\lceil N'/m_1\rceil-1)\log(2+2\sqrt{K(N')/m_1})
      \le 2(N/m_b)\log(2K(N)/m_1)
$$
知原末项足够，换维度多出的对数仍由首项支付。

故 $Z=z^\alpha\lesssim\Phi^{4\alpha}$，其中 $4\alpha=2(p-2t)/(p-t)$。结合 (G2) 得所需上界。