# 让下界达到系数一

## 1　分配单步缩放的代价

令 $L=L_{h-1}$，$\delta=1/L$，给第 03 章构造分配总的对数缩放量
$$
      B'=B+\log(1-\delta),\qquad
      \theta_1=1-(h-2)/\sqrt L,\qquad
      \theta_j=1/\sqrt L \quad(2\le j<h).
$$
当 $B$ 足够大时，各份额为正，和为 1。依次取
$$
    x_j=1+\sqrt{L_{h-1-j}},\qquad
    r_j=\left\lfloor\frac{\theta_j B'}{\log(x_j/\delta)}\right\rfloor
          \quad(1\le j<h),\qquad r_h=1 .                        \tag{H13}
$$
每项 $\log(x_j/\delta)\sim L_{h-j}/2$，这是因为 $\log L=o(L_{h-j})$。所有 $r_j$ 在 $j<h$ 时均趋于无穷，且相邻之比 $r_j/r_{j+1}$ 趋于无穷。因此取整后仍严格递减，按第 03 章总能选择适合的共同维度。

由 (H13) 可见
$$
         -\log t=\sum_{j=1}^{h-1}(r_j-1)\log(x_j/\delta)\le B' .
$$
因此 $V/n\ge t(1-\delta)\ge e^{-B}$。选取这些参数没有超出允许的信号范围。

## 2　比较各个坐标组

在 (H9) 中，首项为
$$
                  \frac1{\sqrt{r_1}}\sim\sqrt{\frac{L}{2B}} .
$$
对于 $1\le j<h-1$，$(x_j-1)^2=L_{h-1-j}$，而 $r_{j+1}\sim 2B/(\sqrt L\, L_{h-1-j})$。因此这几项各为 $O(L^{1/4}/\sqrt B)$。最后一项为 $(1-\delta)/\sqrt B$。项数固定，除首项外其余项的和是首项的低阶量。$h=2$ 时中间项为空，结论不变。

代入 (H9)，并用 $V\ge nt(1-\delta)$，得
$$
         \liminf_{B\to\infty}M(B)\sqrt{L_{h-1}/(2B)}\ge1 .      \tag{H14}
$$

## 3　为何会反复取对数

每增加一个可以独立选取的正秩，就能把后面的坐标分成更多组。在 (H9) 中，前一个段的误差与后一组的长度共同决定这一组的代价。把该长度取为 (H13) 的值，上一次留下的对数因子进入下一次的平方根，随后在缩放代价里再取一次对数。还需证明任何安排都无法利用比 $h$ 更多的有效位置，以下各章解决这一点。