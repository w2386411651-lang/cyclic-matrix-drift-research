# 一步、两步和任意固定步数

## 1　主要结论

令 $\mu=1/3$，$T=\sqrt{\rho/3}$，$\varepsilon=\sqrt T$。当 $\rho\downarrow0$，在实数和复数两域均有
$$
 \boxed{F_{3,G}(\rho)=\rho\left(2\mu-4T+C_G T^{3/2}
                                        +o(T^{3/2})\right).}          \tag{W3}
$$
第 03 节给出与矩阵无关的有限表公式。它满足
$$
 \begin{gathered}
 0=C_1<C_2<C_3<\cdots<C_\infty=\sup_{G<\infty} C_G<\infty,\\
 C_2=\frac{11x_*}2-\frac94 x_*^3-\frac{1}{4x_*}
      =3.036470843\ldots,\quad x_*=\sqrt{(11+2\sqrt{37})/27}.
 \end{gathered}                                                       \tag{W4}
$$
特别地，每对固定整数 $G<G'$ 在充分小的正比值下都有严格差距。这里的小量门槛可以依赖这一对整数。对任意变化的 $G$，(W3) 的余项也可统一，由单调性和 $C_G\uparrow C_\infty$ 即得。

## 2　只漏看一步有更精确的答案

存在 $\rho_0>0$，使 $0<\rho<\rho_0$ 时
$$
 F_{3,1}(\rho)=2\rho(\mu-2t_*),\qquad
 t_*=\sqrt{4\rho^2+\rho/3}-2\rho .                                 \tag{W5}
$$
前稿 R 的 (R13) 求出了这个例子的值。这里再给出全体输入的上界。其展开在共同前两项之后为 $8\rho^2+O(\rho^{5/2})$。从两步开始，更早出现正的 $\rho^{7/4}$ 项。

原因在于一个主段可以有很小的端点。单独漏掉这个端点时，第二轴要承担多少量受到新的约束。完整主段的谱不足以恢复这项约束。