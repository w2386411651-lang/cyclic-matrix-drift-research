# 不逐行累加误差

## 1　统一移动一次门槛

设 $z'=z+C_0(\omega+\beta)$。固定 $C_0$ 足够大，最后有 $z'-z<1$，故先前所有有界参数估计可在扩大 1 的范围上取常数。由第 10 节末段，若未到截点，禁段不可能触及中间格，因为 $z>-m\ge-H_{\rm side}$。

每个非空禁段截到记录范围内后都满足 $L_j>z$。长至截点时已经够用，否则取 (Y11)。合并两种情形，用
$\beta^2/\varepsilon-C\beta\ge-C^2\varepsilon/4$，得
$$
 \max(P_l(z),P_r(z))\ge 2x-2z/3-C_1\omega .                          \tag{Y13}
$$
这里的常数不依赖行数。取 $z\ge3x$ 时右侧自动非正。

## 2　把剩余能量扣回

用 $x'=(x-C_1\omega/2)_+$，若 $x'>0$ 则两表满足 (Y5)。若 $x'=0$，在负门槛处仍须检查，此时直接改用空表及零目标。无论哪一种情形都有 $\widehat C_G\ge4x-H-2C_1\omega$。由 (Y6)，
$$
 \frac{f_b^+/\rho-2\mu+4T}{\varepsilon^3}
 \le\widehat C_G-R_1+O(\varepsilon+\sqrt{\varepsilon R_1})
 \le\widehat C_G+O(\varepsilon).
$$
最后一步配方即可。若不存在统一常数，可取误差除以 $\varepsilon^4$ 趋于正无穷的反例序列，再按第 05 节提取子列，上式给出矛盾。这也解释了为什么固定子列上选取截点足以给出统一估计。