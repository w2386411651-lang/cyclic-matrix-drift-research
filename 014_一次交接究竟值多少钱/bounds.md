# 返回一次至少要花多少

记 $[x]_+=\max(x,0)$。柯西不等式给出 $H(y)\ge y(m(y)-1/y)^2$，从而 $Z(y)\le 2m(y)-1/y$。在 $Z(y)\ge h$ 的条件下，
$$
 H(y)\ge S(y,h):=\tfrac y4[h-1/y]_+^2. \tag{D6}
$$
取常斜率 $[h-1/y]_+/2$ 可取等。$S$ 对 $y$ 和 $h$ 均不减。

## 1　同一张表上的两点

设 $a<c$，$Z(a)=h+u$，$u\ge0$，且 $Z(c)\ge h-v$，$v\ge0$。记 $D=1/a-1/c$。积分第 02 节的导数并用柯西不等式，
$$
 \begin{aligned}
 |m(c)-m(a)|^2&\le D\bigl(Z(a)-Z(c)\bigr),\\
 2m(c)&\ge h+u+1/a-2\sqrt{D(v+u)}.
 \end{aligned} \tag{D7}
$$
把右边配成平方，取 $u\ge0$ 的最小值，得到
$$
 2m(c)\ge h-v+1/c+[\sqrt v-\sqrt D]_+^2. \tag{D8}
$$
若 $v\ge D$，右端等于 $h+1/a-2\sqrt{vD}$。无论 $v$ 多小，都有 $m(c)\ge h/2-\sqrt{v/a}$。

## 2　三行的记号

以下用 $a<b<c$ 表示 $ABA$ 的三个位置。对 $A$ 取 $h=X,v=b$。必有 $E_A\ge F:=S(a,X)$ 和 $E_B\ge G:=S(b,X-a)$。