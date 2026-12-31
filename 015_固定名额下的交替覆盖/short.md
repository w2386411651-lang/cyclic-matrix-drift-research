# 被删区间止于前半段

设 $d\le t/2$。写 $u=u(d)$，$V=P(d)$，则 $u\le z\le V$，且 $P(t)-k(d)\ge t/4-\log2>1$。由 (F6) 的等号展开，$w^2=\rho(1+z^2)$，且
$$
 R=(1-\rho)(1+z^2)+t^{-2}-u^2+2(z-u)\log\rho .
$$
去掉末项再减 $[w-2]_+^2$，所得表达式对 $z$ 不减，因为 $1-\rho\ge\rho$。只须代入 $V$。令 $W=\sqrt{\rho(1+V^2)}$，需要证明
$$
 W^2+[W-2]_+^2\ge k(d)(2V-k(d))+1+t^{-2}.                       \tag{F17}
$$
当 $13.45\le t\le40$ 时见第 13 节。

## 1　其余范围只需一条对数界

若 $t\ge40$，则
$$
 (1-\rho)\log d+1/(2d)\ge2\sqrt{\rho}.
$$
当 $d\ge20$ 时用 $\frac12\log20>\sqrt2$。其余取最坏值 $\rho=d/40$，令 $f(d)=(1-d/40)\log d+1/(2d)-\sqrt{d/10}$。在 $[1,2]$ 有 $df'(d)>0$，在 $[2,20]$ 有 $d^2 f''(d)=-1-d/40+1/d+\sqrt{d/10}/4<0$，且 $f(1),f(20)>0$。

所以 $\rho V-k(d)=(1-\rho)\log d+1/(2d)+\rho/(2t)\ge2\sqrt\rho$。又 $V\ge0.425t,\ W>2$。从而
$$
 2W^2-2Vk(d)\ge4\sqrt\rho V,\qquad
 4(W-\sqrt\rho V)\le2\sqrt\rho/V<1 .
$$
展开 $W^2+(W-2)^2$ 即得 (F17)。
