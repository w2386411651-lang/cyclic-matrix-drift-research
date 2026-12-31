# 为什么临界值按四次方逼近 3

由 (U8) 和 $T_{a_+}(X)=X-1/X$ 得
$$
 \cos^2\theta=\frac{s^2(s+1)}{4(s-1)(2s-1)},\qquad
 \sin\psi=s\sin\theta,\quad 0<\psi<\pi/2 .
$$
对 $2<s\le2.278$，第一式的对数导数为 $2(s-1)/(s(2s-1))-2/(s^2-1)<0$，故两角都随 $X$ 严格递增，从 0 出发。第 11 节在 $X=3.02$ 以内验证了九个位置就能失败。因此对于每个 $k\ge9$，临界值由
$$
                  \psi+(k+1)\theta=\pi \tag{U11}
$$
唯一确定。等号处仍能合并。本文只在 $X\le3.02$ 内断言 (U9) 与失败例存在等价，确定首次失败的下确界只需这段范围。

## 1　角度展开

令 $z=s-2$。由上述有理式得
$$
 \sin^2\theta=\frac{z(4+z-z^2)}{4(1+z)(3+2z)},\qquad
 z=3\theta^2+\tfrac{47}4\theta^4+O(\theta^6).
$$
代回 (U8) 和 $\sin\psi$ 得
$$
 \begin{aligned}
 X&=3+3\theta^4+\tfrac{29}2\theta^6+O(\theta^8),\\
 \psi&=2\theta+4\theta^3+O(\theta^5).
 \end{aligned}
$$
于是 $N=k+3$ 时，$\theta=\pi/N-4\pi^3/N^4+O(N^{-6})$。代入即得 (U1)。若只看首项，制造例外所需的最少位置数与 $\pi(3/(X-3))^{1/4}$ 之比趋于 1。