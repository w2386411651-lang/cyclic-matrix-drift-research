# 两种损失出现在同一个例子中

## 1　带小旋转的两次缩放

固定 $0<r<1/2$，此节令 $q=1-r$，$t=q-r$，$p=\sqrt{qr}$，$a=\xi/2$，$s=1-a$。选
$$
 \begin{gathered}
 P_\pm=\begin{pmatrix}q&\pm p\\\pm p&r\end{pmatrix},\quad
 u=3tpa^2/2,\qquad (\alpha,\beta)=\frac{(1-u^2,2u)}{1+u^2},\\
 A=I-aP_+,\quad B=(I-aP_-)\begin{pmatrix}\alpha&\beta\\-\beta&\alpha\end{pmatrix}.
 \end{gathered}
$$
用第 09 节的记号。$P_\pm$ 是秩一投影。直接相乘得
$$
 \begin{aligned}
 H&=2s^2+(1-s^2)^2t^2,\qquad H_R=\|R\|_F^2=2s^2+(1-s^2)^2(t\alpha+2p\beta)^2,\\
 T_2&=\operatorname{tr}Q=(2s+t^2a^2)\alpha+2tpa^2\beta\ge2-\xi,\\
 Q_{12}-Q_{21}&=(2s+t^2a^2)\beta-2tpa^2\alpha .
 \end{aligned}
$$
迹的不等式对充分小的 $\xi$ 成立。此例的 $h=-2\log s=\xi+O(\xi^2)$。令 $\gamma=tp/2$，$N=\|Q\|_*$。有 $H_R-H=12\gamma^2\xi^4+O(\xi^5)$。因 $N^2-T_2^2=(Q_{12}-Q_{21})^2$，得 $N-T_2=\gamma^2\xi^4+O(\xi^5)$。

## 2　精确解如何给出下界

两乘积行列式同为 $s^2$，故 $l,l_0=1-q\xi+O(\xi^2)$，由
$$
 H_R-H=(l_0^2-l^2)\left(\frac{s^4}{l^2l_0^2}-1\right)
$$
得 $l_0-l\sim3\gamma^2\xi^3/t$。当 $c$ 有界，$m\eta\to1$，故 $v-l=cr\xi^4+o(\xi^4)$，$x=1-r\xi+O(\xi^2)$。且 $x^2\le H_R-l^2$，(J7) 条件全部成立。

令 $x_0=\sqrt{H-l^2}$。于是 $N-l-x_0=(l_0-l)[1-(l_0+l)/(\sigma_1(Q)+x_0)]\sim3\gamma^2\xi^4$。再用 $x_0-x=(v^2-l^2)/(x_0+x)$，得到
$$
 nM\ge T_2-l-x=(cr+P(r)/2+o(1))\xi^4 .                       \tag{J8}
$$