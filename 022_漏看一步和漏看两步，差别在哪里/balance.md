# 为什么恰好剩下三个大段

## 1　补上混合缺口的比较

若还扣到第三轴，仍以三倍质量计。本段部分的矩阵为 $a uu^*+o(1)$，$a$ 有正下界。外部矩阵 $Y$ 有 $M=\operatorname{tr}Y\ge L$、$e=u^*Yu\le1-\alpha+o(1)$。令 $l=\min(\theta a,M-L)$，则
$$
 (a-l)(M-l)\ge a(1-\theta)L>ae,\qquad
                    \lambda_{\max}(a uu^*+Y)<a+M-l .
$$
后一式将 $\lambda=a+M-l$ 代入
$u^*(\lambda I_3-Y)^{-1}u\le(1+e/(\lambda-M))/\lambda$ 即得，余量一致为正，足以吸收 $3(w_2-c)=O(T)$。故由 $d(Z)\ge\operatorname{tr}Z-\lambda_{\max}(Z)$ 得 (W10)。令各裁剪和 $\sigma$ 趋零，$\theta$ 取上限。平方代价除以 $\rho$ 至少要补偿 $\theta\alpha/3$。因平方代价恰为 $(\mu+t-w_2)^2-h^2$，得到断言。

## 2　所有正质量段都必须达到上限

对 $-2p\le q\le p-f,\ f=\alpha/\sqrt{2-\alpha}$ 有
$$
 (1-\alpha)(2p+q)\ge
          \tfrac23\alpha[2(1-p)+(3/p-1)q].                          \tag{W12}
$$
检验两个端点即可。左端严格。右端先用 $(1-\alpha)/\alpha\ge(2/3)(1/f-1)$，再用凸函数 $(1/f-1)(3p-f)$ 在 $f=p$ 的切线。取等要求 $\alpha=p=1,q=0$。

把左端的 $2p+q$ 改用 $d(X_J)/T$。对 $\alpha\to0$ 的段，若除以 $\alpha$ 的差有界于上，则 (W11) 迫使 $q\to-2p$，仍有严格正差。因而全部小段有统一的正余量乘 $\alpha$。对固定正质量段至多有 $o(1)$ 误差。由 (W11) 及柯西不等式，$\sum\alpha q=o(1)$，因为各段用 $a uu^*$ 替换的核范数总误差为 $O(\sqrt T)$。相加得 $D/T\ge6p+4(1-p)+o(1)$，恰达上界。故小段总质量趋零，余下恰有三个主段，$p=1$，各 $q=0$。上节代价再给 $h_0=0$。