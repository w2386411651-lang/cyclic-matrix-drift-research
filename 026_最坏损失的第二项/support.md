# 把每个短段的限制相加

## 1　把未知段数消去

取 $k_0=(n-1)/n$。对上一节的任意正质量极限，令 $f=\sqrt{\alpha\theta_0}$。有
$$
 \frac{1-\alpha}{\alpha}\ge k_0(1/f-1).
$$
若 $n\ge4$，由 $\theta_0\ge\alpha$ 即得。若 $n=3$，$f=\alpha/\sqrt{2-\alpha}$，用 $\sqrt{2-\alpha}\le1+(1-\alpha)/2$。两种情形在 $0<\alpha<1$ 均严格。

写 $y=s/L$，则 $-(n-1)x\le y\le x-f$。断言
$$
 \left(\frac1\alpha-1\right)((n-1)x+y)
 \ge k_0[(n-1)(1-x)+(n/x-1)y].                                \tag{R9}
$$
左右对 $y$ 都是一次函数，只需检查两端。左端点处右边为 $-k_0(n-1)^2$。右端点处只需用凸函数
$$
                     (1/f-1)(nx-f)
$$
在 $f=x$ 处的切线。这也说明 (R9) 取等需要 $\alpha=1,\ x=1,\ y=0$，因为切线只在接触点取等，且 $nx-f>0$ 在接触点成立。

## 2　小段不会破坏不等式

将 (R9) 左边替换为 $(1/\alpha_I-1)D(I)/(\epsilon L)$，右边取 $y=s_I/L$，不等式仍成立到一致 $o(1)$。否则取违反量有正下界的段。若质量极限为正，用 (R7) 和 $h=o(\epsilon)$ 即可，$\alpha_I>1$ 的微小偏差由 $F=O(\epsilon)$ 控制。若质量趋零，由 $(d_0+s_I)/L\le D(I)/(\epsilon L)+O(h/\epsilon)$，左侧有界迫使 $s_I/L\to-(n-1)x$，右侧严格为负，矛盾。

按 $\alpha_I$ 加权。由 (R7) 与各段方向外总迹为 $O(\epsilon)$，有
$$
 \sum\alpha_I=n+o(1),\quad \sum\alpha_I s_I=n\operatorname{tr}(HS)+o(1)=o(1).
$$
最后一步可用 $\|X_I-(\operatorname{tr}X_I)uu^*\|_*\le 2\sqrt{a_I e_I}+2e_I$，其中 $e_I$ 是方向外迹，$a_I=\operatorname{tr}X_I$，再用柯西不等式。零质量段不计。