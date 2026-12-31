# 解压后怎样复算

在完整材料目录内，用 Python 3.12 运行 `python -I -B verify.py`。只用标准库，保留断言。程序校验文件摘要后，按以下顺序独立重算，逐一与随附记录核对。

* [有限步验证](prefix.py) 从 [候选点](trials.json) 直接检查 402 个上下界，无须重复搜索。[完整结果](prefix-results.json) 中的 k 是行数，G 是 k 加 1。若需重新搜索，可在单独的副本内给 prefix.py 加上 `--search`，该选项会重写候选点。
* [增量与常数](scaled.py) 逐项比较原始差值、乘以步数平方后的差值与平移量，检查证明中的数值常数。[比较记录](scaled-results.json) 使用有理数。
* [拟合检验](moments.py) 以分数检查 5 次矩阵消元、整数多项式证据和第 46 阶差分。[消元记录](moments-results.json) 中 direction 为 1 时给二次型上界，为负 1 时给下界。
* [大步数求解](large.py) 使用两参数方程，以有理数包围根，并用第 07 节的误差界得到 [8 组大步数证书](large-results.json)。在本地运行 `python -I -B large.py 1000000000000` 可单独求万亿步。接受 10000 至 10 的 18 次方之间的整数。逐次输出前检查上下界，未逐一遍历全部输入。
* [形式幂级数核验](series.py) 与 [结果](series-results.json) 核对附录 A 的解析展开，另设故意写错系数的对照。
* [指数修正交叉核算](overlap.py) 与 [结果](overlap-results.json) 使用 185 位十进制数。它检验附录 B 的公式和数值表现，不提供严格区间证明。

若要保留区间所有位数，请按文本读取 CSV。排版源文件 paper.tex 另需本机的微软雅黑常规和粗体字体文件，使用 localcn.ttc 与 localbd.ttc 这两个文件名。字体未随包分发，阅读成品无需额外安装。
