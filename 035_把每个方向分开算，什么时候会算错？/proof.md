# 为什么其他矩阵无法超过这个值

## 1　接近上界迫使两个特征值同向靠拢

记 $T=T_0$，$X=T^w$ 是偶数圈乘积，$z=|\operatorname{tr}T|$，$u=|\det T|$，$v=1-u$。只需考虑 $z\ge2\cos\theta$。因 $X$ 是收缩，$T$ 两特征值可写为 $\lambda_1=r_1 e^{i(\chi+\varphi)},\lambda_2=r_2 e^{i(\chi-\varphi)}$，其中 $r_i\le1$，$0\le\varphi\le\pi/2$。由 $z\le r_1+r_2\le1+u$，有 $v\le\theta^2$，而 $\alpha<0.17$，故 $u>0.99$。由 $z^2=r_1^2+r_2^2+2u\cos(2\varphi)>2$，得 $\cos(2\varphi)>0$，故 $z\le2\cos\varphi$，即 $\varphi\le\theta$。于是
$$
 4\cos^2\varphi-z^2=2-r_1^2-r_2^2+2v\cos(2\varphi)\ge3.8v .
$$
这里 $2-r_1^2-r_2^2\ge1-u^2$。故 $\cos\varphi-\cos\theta\ge0.475v$。当 $0\le t\le\theta$ 时，$\cos(wt)$ 对 $\cos t$ 的导数为 $w\sin(wt)/\sin t\ge0.98w^2$，端点取极限。记 $a=\cos\alpha$。取去掉公共相位后的实部，用 $u^{w/2}\ge1-wv/2$，得
$$
 |\operatorname{tr}X|/2\ge u^{w/2}\cos(w\varphi)
 \ge a+(0.475\cdot0.98w^2-w/2)v\ge a+0.2w^2 v .              \tag{Cy14}
$$

## 2　用另一个圈限制相似变换

记 $\Delta$ 为两奇异值之差。将 $T$ 酉三角化，记非对角元为 $c$。由平方范数减去行列式模的两倍，
$$
 \Delta(T)^2=(r_1-r_2)^2+|c|^2,\quad
 \Delta(X)^2=(r_1^w-r_2^w)^2+|c|^2\left|\sum_{j=0}^{w-1}\lambda_1^j\lambda_2^{w-1-j}\right|^2 .
$$
和式去掉公共相位后实部至少为 $wu^{w-1}a$，因 $r_i\ge u$。又 $|r_1^w-r_2^w|\ge wu^{w-1}|r_1-r_2|$。由 $wv\le\alpha^2/w<0.015$，置 $s=\|T\|_{\rm op}$，得
$$
 s-u/s=\Delta(T)\le\frac{\Delta(X)}{wu^{w-1}a}
 \le\frac{1-u^w}{wu^{w-1}a}\le\frac{v}{(1-wv)a}\le1.04v\le1/u-u^2 .
$$
故 $s\le1/u$。由 $A_0^{-1}=A_1 P_2 T^{-1}$，有 $\kappa=\|A_0\|_{\rm op}\|A_0^{-1}\|_{\rm op}\le H^2/u^2$。奇数圈乘积 $Y=A_0^{-1}XA_0$ 满足 $\sigma_2(Y)\le1/b$，故 $\Delta(Y)\ge bu^w-1/b>0$。正性来自 $bu^w-1/b\ge q-bwv$ 及 $\alpha\le2q/\sqrt C$，其中 $C=(H^2-H^{-2})^2\ge79$。

## 3　迫使行列式的模等于一

在 $A_0$ 的左奇异向量基中记 $X=(x_{ij})$，奇异值按降序。由 $\Delta(X)^2=\|X\|_F^2-2u^w$，
$$
 \Delta(Y)^2=\Delta(X)^2+(\kappa-\kappa^{-1})^2|x_{21}|^2
                +(1-\kappa^{-2})(|x_{21}|^2-|x_{12}|^2).
$$
$X$ 的行列平方范数都在 $[u^{2w},1]$，末项至多为 $1-u^{2w}$。两个对角元模长都至多为 $\sqrt{1-|x_{21}|^2}$。由 (Cy14) 及 $\Delta(X)\le1-u^w$，
$$
 (bu^w-1/b)^2\le 2(1-u^w)+(\kappa-\kappa^{-1})^2(1-(a+0.2w^2 v)^2).
                                                                    \tag{Cy15}
$$
因 $H^4-1\ge80$ 和 $1-u^4\le4v$，$(\kappa-\kappa^{-1})^2/C\le(1-v)^{-4}(1+v/20)^2\le1+6v$，末步用 $[0,0.01]$ 上的凸性和两端点。在 (Cy15) 两边减去 $2(1-u^w)$，利用 $C(1-a^2)=q^2$ 及 $a>0.98$，得到
$$
 q^2-2b^2 wv\le q^2-b^2(1-u^{2w})\le q^2+(6q^2-0.39Cw^2)v .
$$
因 $0.39Cw^2>2b^2w+6q^2$，必有 $v=0$。于是 (Cy15) 两端相等，(Cy14) 也必须取等，迫使 $\varphi=\theta$。此时 $r_1=r_2=1$，故 $z=2\cos\theta$。