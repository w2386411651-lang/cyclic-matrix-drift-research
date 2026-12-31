# 附录　同时约束六张矩阵的全部尾误差

## 1　精确保迹会失败，损失有统一上界

在实数域或复数域上取 $A,B,C$，尺寸依次为 $p\times q,q\times s,s\times p$。记 $\rho=|\operatorname{tr}(ABC)|$，$n=\min(p,q,s)$。各矩阵的奇异值按非增顺序排列，不足补零，定义
$$
 e_m(U)^2=\sum_{j>m}\sigma_j(U)^2,\qquad
                       U\in\{A,B,C,BC,CA,AB\}.
$$
在原尺寸上用非负实对角矩阵替换三个因子，每张只在前 $n$ 个对角位置取值。要求上述六张矩阵的 $e_m$ 对所有整数 $m\ge0$ 都不增加。特别地，$m=0$ 约束各自的 Frobenius 范数。记这类替换所能达到的最大迹为 $\rho_{\rm d}$。零矩阵可行，三个范数上界保证最大值存在。

**定理。** 对一切尺寸和输入都有
$$
                    \rho_{\rm d}\ge \rho/6 .                      \tag{Si1}
$$
存在二阶实整数矩阵使 $\rho>(401/400)\rho_{\rm d}$。因此即使只增加少数尾误差约束，精确保迹也可能失败。以下不主张常数 $6$ 最优。

## 2　二阶有理反例

取
$$
 B=\frac1{18}\begin{pmatrix}18&0\\0&13\end{pmatrix},\qquad
 C=\frac1{85}\begin{pmatrix}13&-84\\84&13\end{pmatrix}B,
 \qquad A=(BC)^\top .
$$
置 $u=(13/18)^2$，$\delta=(1-u)^2(84/85)^2$，$x=\sqrt{1-\delta}$。$B,C$ 的奇异值均为 $1,\sqrt u$。直接相乘得
$$
 \begin{aligned}
 \ell&=\rho=\|A\|_F^2=\|BC\|_F^2=x^2+u^2,\\
 k&=\|AB\|_F^2=\|CA\|_F^2=1+u^3-(1+u)\delta .
 \end{aligned}                                                     \tag{Si2}
$$
设替换后的三个对角序列为 $a_i,b_i,c_i$，$i=1,2$。记 $d_i=b_i c_i$，$T=\sum_i a_i d_i$。只需用六个总范数以及 $B,C$ 的 $e_1$ 上界。

若 $b,c$ 的最小值可取在不同坐标，交换坐标后令 $v=b_2^2\le u$，$w=c_1^2\le u$。由两个总范数界，
$$
 \sum_i d_i^2\le(1+u)(v+w)-2vw\le2u,\qquad T^2\le2u\ell .
$$
第二个不等号用到中间式在 $[0,u]^2$ 上对两个变量均递增。

否则设 $b_2,c_2$ 同为各自的最小值。此时 $d_2\le u$，$\sum_i d_i^2\le\ell$。由 $2b_ic_i\le b_i^2+c_i^2$，有 $\sum_i a_i^2d_i\le k$。令 $v_0=3/2$，用带权柯西得
$$
 T^2\le(k+v_0\ell)\sum_i\frac{d_i^2}{d_i+v_0}
 \le(k+v_0\ell)\left(\frac{x^2}{x+v_0}+\frac{u^2}{u+v_0}\right).
                                                                    \tag{Si3}
$$
末步用 $f(z)=z/(\sqrt z+v_0)$ 在非负轴上递增且凹。先把第一项的平方变量增到 $\ell-d_2^2$，再用 $f(z)+f(\ell-z)$ 在 $0\le z\le\ell/2$ 上递增，以及 $d_2^2\le u^2\le\ell/2$。

为便于核算，取 $x_0=88118/100000$。将 (Si2) 代入，通分可得
$$
 \begin{gathered}
 x^2>x_0^2,\qquad 2u\ell<199\ell^2/200,\\
 (k+v_0\ell)\left(\frac{x^2}{x_0+v_0}+\frac{u^2}{u+v_0}\right)
          <199\ell^2/200<(400\ell/401)^2 .
 \end{gathered}                                                     \tag{Si4}
$$
这里 $x^2=1-\delta$ 是有理数。两种情形均给出所需严格差距。将 $A,B,C$ 分别乘 $27540,18,1530$ 即得整数例。各约束和迹按各自的乘积比例缩放，故比值不变。

## 3　把迹分成一列非负数

为证明 (Si1)，先把三个矩阵在右侧和下方补零到 $N=\max(p,q,s)$ 阶。这保持六张矩阵的全部奇异值和循环迹，忽略新增的零。用奇异向量基把 $B$ 化为 $D=\operatorname{diag}(y_j)$。具体地，若 $B=U D V^*$，则同时把 $A,C$ 换成 $AU,V^*C$，以下仍写 $A,C$。记
$$
 \begin{gathered}
 x_i=\sigma_i(A),\quad y_i=\sigma_i(B),\quad z_i=\sigma_i(C),\\
 d_i=\sigma_i(BC),\quad e_i=\sigma_i(CA),\quad f_i=\sigma_i(AB).
 \end{gathered}
$$
本节以后的 $e_i$ 单独出现时指 $CA$ 的奇异值，带矩阵参数的 $e_m(U)$ 仍指尾误差。令 $M=CA$，$Z=DMD$。对 $a>0$ 取
$$
 w(v)=
 \begin{cases}
 \min(1,1/v),&1/10\le v\le10,\\
 0,&\text{其余},
 \end{cases}
 \qquad W_a=\operatorname{diag}\bigl(w(y_j/a)\bigr).
$$
有 $\|W_a\|_{\rm op}\le1$，$\|DW_a\|_{\rm op}\le a$。分段积分给出
$$
 \begin{aligned}
 \int_0^\infty w(v)^2\,dv&=9/5,\\
 \int_0^\infty w(v)^2\,\frac{dv}{v}
 =\int_0^\infty w(v)^2 v\,dv&=\log 10+99/200<14/5 .
 \end{aligned}                                                     \tag{Si5}
$$
末步可用 $\sum_{j=0}^8(461/200)^j/j!>10$ 核对。以下记 $L=14/5$，定义
$$
 T_j=\int_0^\infty \sigma_j(W_a Z W_a)\,\frac{da}{a^2},
 \qquad t_i=\sum_{j=4i-3}^{4i}T_j\quad(1\le i\le n).
$$
若 $j>N$，令 $T_j=0$。事实上 $Z=(BC)(AB)$ 的秩至多为 $n$，故 $j>n$ 时 $T_j=0$。上述分组已包含所有非零项。以 $\|\cdot\|_*$ 表示奇异值之和。由迹的绝对值至多为核范数，逐个对角位置用 (Si5) 换元 $v=y_j/a$，得
$$
 \sum_i t_i=\int_0^\infty\|W_a Z W_a\|_*\,\frac{da}{a^2}
 \ge\left|\frac95\sum_j y_j M_{jj}\right|=\frac95\rho .          \tag{Si6}
$$
$y_j=0$ 时该位置的贡献恒为零。

## 4　三种逐项界

乘积的第 $h+k-1$ 个奇异值至多为两因子的第 $h,k$ 个奇异值之积。确实，将两因子分别去掉前 $h-1,k-1$ 个奇异方向后相乘，所得与原乘积之差秩至多为 $h+k-2$，再用算子范数的最佳低秩逼近公式。该公式由截断奇异值分解及低秩近似在前若干右奇异方向上必有核向量得到。

对 $j\ge4i-3$，反复使用这个估计，得到
$$
 \begin{aligned}
 \sigma_j(W_a Z W_a)
 &\le\min\{a^2e_i,\ d_i f_i,\ y_i^2e_i,\ a^2 x_i z_i,\ y_i^2x_i z_i\}.
 \end{aligned}                                                     \tag{Si7}
$$
五项依次对应中间部分 $M$、$(BC)(AB)$、$D M D$、$CA$、$D C A D$。第一项和第四项把两端的 $W_aD$ 都用算子范数 $a$ 控制。其余各项只需用 $\|W_a\|_{\rm op}\le1$。最多四个因子，故 $4i-3$ 足够。

对 $b,c\ge0$ 有 $\int_0^\infty\min(a^2b,c)\,da/a^2=2\sqrt{bc}$，零值也成立。将 (Si7) 的第一项分别与第三、第二项配对，再将第四、第五项配对。每组至多四个 $j$，故
$$
         t_i\le8\min\{y_i e_i,\sqrt{d_i e_i f_i},x_i y_i z_i\}.
                                                                    \tag{Si8}
$$

## 5　另外两种界对所有尾和成立

任意矩阵 $R$ 都满足
$$
 \int_0^\infty\|W_a R D W_a\|_*\,\frac{da}{a^2}\le L\|R\|_*,
 \qquad
 \int_0^\infty\|W_a D R W_a\|_*\,\frac{da}{a^2}\le L\|R\|_* .
                                                                    \tag{Si9}
$$
按奇异值分解只需证明第一式中 $R=u v^*$ 的情形，$u,v$ 均为单位向量。核范数为 $\|W_a u\|\|D W_a v\|$。用柯西和 (Si5)，
$$
 \int_0^\infty\|W_a u\|^2\,\frac{da}{a}\le L,\qquad
 \int_0^\infty\|DW_a v\|^2\,\frac{da}{a^3}\le L .
$$
第二式取共轭转置即可。

固定整数 $0\le m\le n$，将 $DM=(BC)A$ 的两个因子分别去掉前 $m$ 个奇异方向后相乘，得 $R$。则 $\operatorname{rank}(DM-R)\le2m$，且
$$
                      \|R\|_*\le\sum_{i>m}d_i x_i .
$$
后一式使用 $\|PQ\|_*\le\sum_j\sigma_j(P)\sigma_j(Q)$。可把核范数写成对酉矩阵 $U$ 的 $\max|\operatorname{tr}(UPQ)|$，展开两个奇异值分解后，系数的绝对值由两个酉矩阵对应元素的模之积给出。由柯西，其每行每列和至多为 $1$，故两个降序数列的同序配对给出上界。最后一步也可把数列分解成前缀指示的非负组合，每个矩形内的系数和至多为较短的边长。

矩阵 $W_a Z W_a-W_a R D W_a$ 的秩至多为 $2m$，故原矩阵去掉前 $2m$ 个奇异值后的和至多为 $\|W_a R D W_a\|_*$。这里用到秩至多 $h$ 的扰动使第 $j+h$ 个奇异值至多为扰动前的第 $j$ 个，可由算子范数逼近公式直接得到。由 (Si9)，并对 $MD=C(AB)$ 同样处理，得到
$$
 \sum_{i>m}t_i=\sum_{j>4m}T_j
 \le L\sum_{i>m}d_i x_i,\qquad
 \sum_{i>m}t_i\le L\sum_{i>m}z_i f_i .                            \tag{Si10}
$$
两次使用的低秩近似可以不同。右边求到 $n$ 即止，因为三个两因子乘积的秩都至多为 $n$。

## 6　由尾和分配出六组上限

由 (Si10) 可取 $\lambda_{ij}\ge0$，只在 $1\le i\le j\le n$ 非零，使
$$
 \sum_i\lambda_{ij}\le1,\qquad
                \sum_{j\ge i}\lambda_{ij}x_jd_j=t_i/L .
$$
从 $i=n$ 倒序处理，依次用 $j\ge i$ 的剩余量填满 $t_i/L$。第 $i$ 步开始时只用掉了 $\sum_{k>i}t_k/L$，故由 (Si10) 取 $m=i-1$，剩余量充足。若 $x_jd_j=0$，该列全部取零。

定义非负上限
$$
 X_i^2=\frac{8x_i^2+L\sum_{j\ge i}\lambda_{ij}x_j^2}{8+L},
 \qquad
 D_i^2=\frac{8d_i^2+L\sum_{j\ge i}\lambda_{ij}d_j^2}{8+L}.
$$
由柯西，$X_iD_i\ge t_i/(8+L)$。又因只允许从 $j\ge i$ 分配，且每列总比例至多为 $1$，对每个 $m$ 有 $\sum_{i>m} X_i^2\le\sum_{j>m}x_j^2$，$D_i$ 同理。用另一组分配系数对 $z_i f_i$ 构造 $Z_i,F_i$，再取 $Y_i=y_i,E_i=e_i$。六组上限的平方尾和分别受原序列控制。

令 $r_i=t_i/(8+L)$。由 $X_i,D_i,Z_i,F_i$ 各至少为原值的 $\sqrt{8/(8+L)}$ 倍，结合 (Si8)，
$$
 r_i\le\min\{X_iD_i,Y_iE_i,Z_iF_i,
                      X_iY_iZ_i,\sqrt{D_iE_iF_i}\}.             \tag{Si11}
$$

## 7　取对角元并恢复原尺寸

若 $r_i=0$，三个对角元都取零。若 $r_i>0$，(Si11) 中的六个上限都为正。取
$$
 a_i\in[r_i/D_i,X_i],\qquad b_i\in[r_i/E_i,Y_i],\qquad
 c_i\in[r_i/F_i,Z_i],\qquad a_ib_ic_i=r_i .
$$
三个区间非空，左端点之积至多为 $r_i$，右端点之积至少为 $r_i$。同时从左端点连续移向右端点即可取到所需乘积。由下端点的限制，$b_i c_i\le D_i$、$c_i a_i\le E_i$、$a_i b_i\le F_i$。

只把前 $n$ 个位置写入原尺寸的三个矩形对角矩阵，其余位置填零。第 03 节已证明全部 $T_j$ 都在这些分组内，第 05 节的分配也只需前 $n$ 项。截去单因子可能多出的奇异方向只会降低尾和。新序列即使未排序，其最佳秩 $m$ 误差也至多为直接删去前 $m$ 个坐标后余下的范数。因此六张矩阵的所有尾误差都满足要求。最后由 (Si6)，
$$
                \sum_{i=1}^n a_ib_ic_i
                   \ge\frac{9/5}{8+14/5}\rho=\rho/6 .
$$
这就证明了 (Si1)。
