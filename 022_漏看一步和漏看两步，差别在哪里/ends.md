# 小端点如何决定一个阈值

## 1　只向第一主段要第二轴

给定实数 $z$，取 $y=q_1-z$。从第一主段两端各自找最长前缀或后缀，使其矩阵 $Y$ 满足
$$
                     d(Y)<2t+y\varepsilon^3 .                      \tag{W19}
$$
若两端截去的总质量除以 $\varepsilon$ 有有限极限 $s$，裁去这些部分后就可以给第二轴。任何碰到保留量的缺口，其交集不会满足 (W19)。按第 12 节有 $\gamma\le\mu+(s+r_1)\varepsilon+o(\varepsilon)$。故由 (W18)
$$
             s\ge\tfrac23(x+q_1-z)-r_1\ge2x-2z/3.                  \tag{W20}
$$

## 2　缩放后保留哪些信息

沿 $p=p_1$ 及其正交补分块，$P=pp^*$。设一侧截取质量为 $s'\varepsilon+o(\varepsilon)$，$0<s'<\infty$。取子列令
$$
 \begin{gathered}
 H'=\lim\operatorname{tr}((I_3-P)Y)/\varepsilon^3,\quad
 b'=\lim(I_3-P)Yp/\varepsilon^2,\\
 g=\lim(I_3-P)Sp/\varepsilon^2,\qquad \|g\|^2=2 .
 \end{gathered}
$$
最后一式由 $h=o(t)$、$|v_{13}|^2\to1/3$ 得到，$g$ 的平方范数就是极限谱 $1,1,-2$ 在相应方向的方差。分块消去正交补，最小根与该块谱相距 $s'\varepsilon+o(\varepsilon)$，故
$$
       d(Y)=2t+\varepsilon^3(q_1+H'-\|g-b'\|^2/s')+o(\varepsilon^3).
                                                                     \tag{W21}
$$
若截取质量远大于 $\varepsilon$，第 13 节的方向误差为 $o(\varepsilon)$。由 (W11)，方向外迹至少为其中任一已知 $O(\varepsilon)$ 质量前缀的方向外迹减 $o(\varepsilon^3)$。确实，改变方向对该小块的影响至多为交叉块范数乘角度的两倍再加质量乘角度平方。