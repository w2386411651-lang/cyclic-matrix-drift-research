# 近处收尾者首次出现较晚时

若 $S\le2t$ 且 $j$ 的首点 $a>p$，取 $L_0=S$，对 $j$ 即使零长度也保留，规定 $b_j=S$。(F9) 对它由 $\delta_j(S)=0$ 成立。因 $c\le p$，它在右组。令 $\alpha=\log a$，$x$ 为其新起点对数，$\rho=\log S-x-\ell_j$。因 $2t<p^3$，有 $x-\alpha+\rho<2\alpha$。积分 $D'(\alpha)\ge\omega'(x-\alpha+\rho)$ 得
$$
 D(x)-D(\alpha)\ge\omega(x-\alpha+\rho)-\omega(\rho).
$$
由 (F5)、(F12)，记 $V=P(S)-D(x)-\omega(\rho)$，则 $E_j+X\ge SG(V)$。由 (F10) 有
$$
 S F(V)\ge C(e^x,S e^{-\rho})+X.                                \tag{F13}
$$
若 $j$ 最后，$\rho=0$，用 (F6) 即可。否则末块起点对数记为 $s$，令 $W=P(S)-D(s)$。若 $W\le1$，末块费用已足以收尾。若 $W>1$，其预算加 $X$ 至少为 $SF(W)$。当 $V\ge W$，用 $G-F$ 不减即可把额外费用移给末块。

## 1　只剩 $V<W$ 且 $W>1$

取 $D(d)=D(x)+\omega(\rho)$，则 $s<d\le x+\rho$。把 $j$ 块延长 $\eta=d-s$ 个对数单位，中间块全部右移 $\eta$，费用不增。末侧从 $e^d$ 起收尾，由 $SG(V)$ 支付含 $X$ 的费用。

令 $I(v)=\omega^{-1}(D(x+v)-D(x))$。由 $\omega(2(x+v))=2D(x+v)$ 得 $I(v)<2(x+v)$，故 $I'(v)>1$ 对 $v>0$ 成立。于是 $I(s-x)\le I(d-x)-\eta=\rho-\eta$。所以 $W\ge P(S)-D(x)-\omega(\rho-\eta)$，由 (F13) 的同一估计，$SF(W)$ 可支付延长后的块和 $X$。
