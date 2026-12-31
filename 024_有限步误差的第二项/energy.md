# 内侧的代价不能被中部抵消

## 1　局部提取平方项

将两端内侧各宽 $H\epsilon$ 的 $t$ 区间在 $z$ 坐标下的像合记为 $I$。将 $v$ 在 $I$ 上改成 1，以相同初值重算 $\tilde u$。由 (B6) 有 $\|u-1\|_\infty=O(\epsilon^{3/2})$ 及 $\int(v-1)^2=O(\epsilon^3)$。故
$$
 \|u-\tilde u\|_\infty\le\int_I |v^2-1|\,dz=O_H(\epsilon^2).
$$
在这两条曲线之间，$(u-1)(1-\alpha^2/u)$ 对 $u$ 的导数为 $O(\epsilon^{3/2})$。新曲线仍满足 (L10)，因为该式只需微分方程和 $\alpha\ge1/2$。所以 $R\ge\int_I(v-1)^2dz-O_H(\epsilon^{7/2})$。

把 $v=u\sqrt{s'}$ 换成 $\sqrt{s'}$，平方积分误差也是 $O_H(\epsilon^{7/2})$，因为$\|v-\sqrt{s'}\|_{L^2(I,dz)}=O_H(\epsilon^2)$。乘 $c$ 换回 $t$，每端的系数为 $r/b+O_H(\epsilon)$。与 (B9) 相加，令 $x_-=\min(x,0)$，得
$$
 \frac{\overline Q}{\epsilon^3}\ge
 \sum_b\frac r{bm}\sum_i\int_{-H}^H(h_{ib,G}-x_-/b)^2dx-o_H(1).
                                                                    \tag{B10}
$$

## 2　通过极限

每张表的 $(s_i(t)-t-s_i(b)+b)/\epsilon^2$ 对 $x$ 的导数为 $2h_{ib,G}+\kappa_b\epsilon h_{ib,G}^2$。后项的绝对积分趋零。前项取在局部 $L^2$ 中弱收敛的子列，原函数由柯西不等式局部一致收敛。结合端点有界性并取对角子列，有 $\phi_{b,G}\to\phi_b\ge0$ 局部一致，$2\overline h_{b,G}$ 弱收敛至 $\phi_b'$，且 $\phi_b$ 局部绝对连续。