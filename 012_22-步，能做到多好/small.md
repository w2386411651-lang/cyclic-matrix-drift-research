# 较小的乘子会给出冲突的长度界

## 1　先给出下界

设 $1<\beta\le12/5$。用 (M11)、柯西不等式及 $\Delta_i/p_i\le\log(p_i/p_{i-1})$，
$$
 \frac{p+1}{Y}
 =\sum_{i<k}\sqrt{\frac{\Delta_i}{p_i}
                         \frac{\Delta_{i+1}}{p_{i+1}}}
 \le\sqrt{\log p\,\log\beta}.
$$
由对数在 2 处的切线，
$$
 \log p\le\log 2+(p-2)/2<5(p+1)^2/64 .
$$
最后一步用 $\log 2<0.694$，右侧减去切线上界的二次式在 $p=2.2$ 处最小，仍有 $0.006$。又 $\log(12/5)<0.876$，故 $Y>3.82$。

## 2　再从最后一行读取上界

因 $Y>\beta$，取首个 $z_i\ge\beta/Y$。在 $t=\beta$ 处末行取最小值。比较末行与第 $i$ 行，消去共同的 $-\beta^2\tau$，得
$$
 z_{k-1}+\beta^2/Y^2
 \le z_{i-1}+\frac{\beta^2}{Y^2z_i}\le2\beta/Y .
$$
用 $p\le\beta$ 和 $X\ge Y$ 代入 (M13)，
$$
 1\le\frac2Y+\frac{2\beta+2}{Y^2},\qquad
 Y\le 1+\sqrt{3+2\beta}<3.8 .
$$
与第一步矛盾。这一段只用了 $H=1$ 和端点、尺度的极值条件，尚未用到得分对 $X$ 的驻点式。
