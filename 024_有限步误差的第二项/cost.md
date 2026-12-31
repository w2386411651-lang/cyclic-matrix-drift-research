# 调整两端需要多少能量

## 1　局部展开

令 $E$ 为辅助曲线的总能量。由 $\lambda=1+Ah+O(h^2)$ 和 (B16)，在每个有界 $x$ 区间一致有
$$
 (s(t)-t)/\epsilon^2=\phi_b(x)+o(1),\qquad
 \phi_b(x)=bk+x_-^2/b+\psi_b(x).                                   \tag{B17}
$$
这一式在 $t>t_e$ 的有界缩放范围也成立。事实上 $p$ 与基线的差一致为 $O(\epsilon^2)$，因为初值差为该量级，导数差为 $O(\epsilon)$ 且只在宽 $O(\epsilon)$ 的区间非零。续接 $V=0$ 后 $Y$ 斜率为 $-1/(s(t_e)p(t_e))^2$，与右基线斜率相差 $O(\epsilon^2)$。

## 2　用 (B5) 分项计算

对一条连续长度曲线取 $X=X_*$。(B5) 的恒等式部分只用积分，适用于这里的分段光滑曲线，左端为 $E-E_*$。在 $[1,r]$ 内 $s-t=(\lambda-1)t$ 加上两个局部扰动，扰动由 (B16) 给出 $\epsilon^2\psi_b+O(\epsilon^3)$。又 $u-1,\alpha^2-1,p(c)-1$ 都是 $O(\epsilon^2)$，$N=0$。内侧小段有 $v=t\sqrt{-Y'}=1+\kappa_b\epsilon\psi_b'/2+O(\epsilon^2)$，其余内段 $v-1=O(\epsilon^2)$。

左外段 $V$ 减去起始常数后为 $\epsilon\psi_1'/2+O(\epsilon^2)$，右外段 $V=-\epsilon\psi_r'/2+O(\epsilon^2)$，均只需在宽 $H_0\epsilon$ 的段内计算。两段上 $s'=1+O(\epsilon)$，左段改用实际均值只改变平方积分 $O(\epsilon^4)$。合计
$$
 E-E_*=rALh+\epsilon^3\sum_b\left[
 \frac r{b^2}\int_0^\infty\psi_b\,dx+
 \frac r{4b}\int_{\mathbb R}(\psi_b')^2dx\right]+o(\epsilon^3).       \tag{B18}
$$