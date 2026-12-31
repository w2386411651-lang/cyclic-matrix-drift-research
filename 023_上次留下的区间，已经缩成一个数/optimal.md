# 精确极限由同一条曲线达到

## 1　不对称表的统一上界

令 $D=(r-1)X-\sum_i E_i/m$ 为一份具体输入的目标。由 (L9)，
$$
 \begin{aligned}
  m(2rL-D)&=\sum_i Q_i+r\,\mathcal A,\\
  \mathcal A&=\int_1^r\frac{\sum_i s_i(t)-m(t+X-X_*)}{t^2}\,dt .
 \end{aligned}                                                       \tag{L11}
$$
两项非负。后一项使用 $\sum_i s_i\ge\sum_i P_i^*\ge m(t+X-X_*)$，其中 $X_*-t>0$。这一步没有对各表施加对称条件。

## 2　达到上界

在每张表上先取连续斜率，写
$$
 V_*(s)=\begin{cases}
 L,&0<s\le1,\\
 \log(r/s),&1<s<r,\\
 0,&s\ge r .
 \end{cases}
$$
在 $s\le1$ 时，$Z(s)+s=1/s+2L+s\ge X_*$。在 $1\le s\le r$，$p-V_*=1$，故 $Z(s)+s=X_*$。之后 $p=r/s$，由 (L7) 知 $Z(s)+s$ 不再减小。总能量恰为 $E_*$。

在 $U>X_*+E_*$ 截止，取网格长度至多 $\delta$，每格用平均斜率。节点 $B$ 不变，累计能量只减，故节点阈值只升。对每个 $z>-\min E_i$，所有严格小于 $X_*-z$ 的节点都会计入，保留长度至少 $X_*-z-\delta$。取 $X=X_*-\delta$ 已足够。令 $\delta\to0$，得 $D_\infty=2rL$。

下一步需要知道逼近这个值有多贵。仅将上述曲线等分并在各表使用相同节点，会浪费一部分行数。