# 截点之后还有多少投入

对 (F8) 中任一侧，设
$$
 h=H(t)+X,\quad e=H(S)-H(t),\quad q=\sqrt{S/t-1}\ge1 .
$$
从 (F7) 知 $H(t)\le t^3/4$，因此 $(1+\sqrt{tH(t)})^2\le th$。分开对两段使用柯西不等式，结合 $S$ 处达标，得到
$$
 S(h+e-S)\le \left(1+\int_0^S V\right)^2
 \le\left(\sqrt{th}+\sqrt{(S-t)e}\right)^2 .
$$
移项后是 $(\sqrt{(S-t)h}-\sqrt{te})^2\le S^2$，故
$$
 \sqrt{e/t}\ge q\sqrt{h/t}-q^2-1 .                               \tag{F15}
$$

## 1　两个下界只取较大者

对 (F8) 中的 $i$ 侧，还知道 $h+e\ge2S$。因此
$$
 \sqrt{e_i/t}\ge q-1.
$$
否则 $h/t>2(1+q^2)-(q-1)^2=(q+1)^2$，代入 (F15) 即矛盾。

对重排后较早的一侧，记作 $r$。由该块费用不超过 $H_r(t)$，得到 $\sqrt{e_r/t}\ge qw-q^2-1$。当 $q\le w-1$ 时，
$$
 qw-q^2-1-(w-2)=(q-1)(w-q-1)\ge0 .
$$
当 $q>w-1$ 时，$q-1>w-2$。于是
$$
 \sum_s(E_s-H_s(t))\ge\max(e_i,e_r)\ge t[w-2]_+^2.               \tag{F16}
$$
即便 $i=r$，也没有把同一笔投入加两次。这里的 $E_s$ 指在 $\tau$ 清零后保留的总能量，已经不超过原方案。
